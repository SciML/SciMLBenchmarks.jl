module CUTEstWorkerTests

using CUTEst
using Pkg
using Test

include("cutest_benchmark_utils.jl")

struct LinearQualityModel{M}
    meta::M
    slope::Vector{Float64}
end

NLPModels.obj(model::LinearQualityModel, x) = sum(model.slope .* (x .- model.meta.x0))
NLPModels.grad(model::LinearQualityModel, x) = copy(model.slope)

# Keep the solver budget unchanged while testing deliberate hangs.
hard_timeout_seconds(::Float32) = 25.0

function child_running(pid)
    status = read(ignorestatus(`ps -o stat= -p $pid`), String)
    return !isempty(strip(status)) && !startswith(strip(status), "Z")
end

function start_controller(script, args...; env = Pair{String, String}[])
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $script $args`
    return run(pipeline(detach(addenv(cmd, env...)); stdout, stderr); wait = false)
end

const HUNG_CONTROLLER = raw"""
using CUTEst
include(ARGS[1])
worker = ensure_benchmark_worker()
remotecall_fetch(
    Core.eval, worker, Main, quote
        function run_single_solve(problem::String, solver::String; maxtime)
            child = run(`sleep 600`; wait = false)
            write($(ARGS[2] * ".tmp"), string(getpid(), " ", getpid(child)))
            mv($(ARGS[2] * ".tmp"), $(ARGS[2]))
            ccall(:sleep, Cuint, (Cuint,), 600)
        end
        nothing
    end
)
run_single_solve_guarded("ROSENBR", "LBFGS"; maxtime = 600.0)
"""

try
    @testset "CUTEst worker harness" begin
        @testset "Harness loads and catalog discovery omits PRIMA" begin
            @test isdefined(@__MODULE__, :discover_solvers)
            names = discover_solvers(
                WARMUP_UNCONSTRAINED_PROBLEM;
                include_derivative_free = true, print_summary = false,
            )
            @test !isempty(names)
            @test all(n -> solver_spec(n).provider != :prima, names)
        end

        @testset "Shared starts for box-constrained problems" begin
            for name in ("GENROSEB", "MINSURF", "HATFLDB", "HS21")
                nlp = CUTEstModel(name)
                try
                    meta = nlp.meta
                    raw = copy(meta.x0)
                    projected = clamp.(raw, meta.lvar, meta.uvar)
                    expected = name in ("GENROSEB", "MINSURF") ? projected : raw
                    if name in ("GENROSEB", "MINSURF", "HS21")
                        @test raw != projected
                    end
                    @test build_problem(nlp, "LBFGS").u0 == expected
                    @test build_problem(nlp, "Ipopt").u0 == expected
                    @test meta.x0 == raw
                finally
                    finalize(nlp)
                end
            end
        end

        @testset "Projected gradient at large coordinates" begin
            x = [1.0e16, 1.0e16, 1.0e16, -1.0e16]
            meta = (;
                x0 = x, ncon = 0,
                lvar = [-Inf, x[2], x[3], -Inf],
                uvar = [Inf, Inf, x[3], x[4]],
            )
            quality = solution_quality(LinearQualityModel(meta, [0.125, 0.5, 10.0, -2.0]), x)
            @test quality.grad_norm == 0.125
            @test quality.cons_viol == 0.0
            stationary = solution_quality(LinearQualityModel(meta, [0.0, 0.5, 10.0, -2.0]), x)
            @test stationary.grad_norm == 0.0
        end

        @testset "Worker startup from a document module" begin
            worker = ensure_benchmark_worker()
            @test worker > 1
            @test remotecall_fetch(getpid, worker) == BENCHMARK_WORKER_PGID[]
            @test remotecall_fetch(Core.eval, worker, Main, :(ccall(:getpgrp, Cint, ()))) ==
                BENCHMARK_WORKER_PGID[]
            @test remotecall_fetch(Core.eval, worker, Main, :(Threads.nthreads())) == Threads.nthreads()
            @test run_single_solve_guarded("ROSENBR", "LBFGS").status == "OK"
        end

        @testset "Warm-up survives a mid-list hang" begin
            worker = ensure_benchmark_worker()
            warmup_solvers(["LBFGS"]; hard_timeout = true)
            @test solver_warmed_here("LBFGS")
            remotecall_fetch(
                Core.eval, worker, Main, quote
                    function run_single_solve(problem::String, solver::String; maxtime)
                        @assert solver == "ConjugateGradient"
                        sleep(120)
                    end
                    nothing
                end
            )
            rows = warmup_solvers(
                ["LBFGS", "ConjugateGradient", "NelderMead"];
                hard_timeout = true, maxtime = Float32(90),
            )
            @test rows.retcode[1] == "HARD_TIMEOUT"
            @test rows.status[2] == "OK"
            @test BENCHMARK_WORKER[] != worker
            @test WARMED_SOLVERS == Set(["NelderMead"])
            @test WARMUP_FAILED_SOLVERS == Set(["ConjugateGradient"])
            ensure_solver_warmed!("LBFGS")
            @test solver_warmed_here("LBFGS")
            @test nrow(warmup_solvers(["ConjugateGradient"]; hard_timeout = true)) == 0
        end

        @testset "Non-yielding solve timeout kills descendants" begin
            worker = ensure_benchmark_worker()
            mktemp() do pidfile, _
                remotecall_fetch(
                    Core.eval, worker, Main, quote
                        function run_single_solve(problem::String, solver::String; maxtime)
                            child = run(`sleep 120`; wait = false)
                            write($pidfile, string(getpid(child)))
                            ccall(:sleep, Cuint, (Cuint,), 120)
                        end
                        nothing
                    end
                )
                rows = run_benchmarks(
                    "worker test", fill("ROSENBR", 5), ["LBFGS"];
                    warmup = false, maxtime = Float32(90),
                )
                @test rows.retcode[1] == "HARD_TIMEOUT"
                @test rows.status[2:end] == fill("OK", 4)
                @test BENCHMARK_WORKER[] != worker
                @test isempty(WARMED_SOLVERS)
                pid = parse(Int, read(pidfile, String))
                @test timedwait(() -> !child_running(pid), 5.0) == :ok
            end
        end

        @testset "A failed load leaves the solver unwarmed" begin
            reset_warmup_state!()
            worker = ensure_benchmark_worker()
            rows = warmup_solvers(["LBFGS"]; problem = "NOSUCHSIF", hard_timeout = true)
            @test rows.status == ["LOAD_FAILED"]
            @test !solver_warmed_here("LBFGS")
            rows = warmup_solvers(["LBFGS"]; problem = "ROSENBR", hard_timeout = true)
            @test nrow(rows) == 1 && only(rows.status) == "OK"
            @test solver_warmed_here("LBFGS")
            rows = warmup_solvers(["NLopt LD_SLSQP"]; hard_timeout = true)
            @test rows.status == ["SKIPPED"]
            @test !solver_warmed_here("NLopt LD_SLSQP")
            @test nrow(warmup_solvers(["NLopt LD_SLSQP"]; hard_timeout = true)) == 0
            @test BENCHMARK_WORKER[] == worker
        end

        @testset "Compile summaries cover the rows with a recorded timing" begin
            function row(solver, compile_secs; status = "OK", retcode = "Success")
                solve = synthetic_solve_row("ROSENBR", solver; secs = 1.0, retcode, status)
                return merge((category = "summary test",), solve, (; compile_secs))
            end
            results = DataFrame(
                [
                    row.("LBFGS", [1.0, 2.0, 3.0, 7.0]);
                    row("LBFGS", NaN; status = "TIMEOUT", retcode = "HARD_TIMEOUT");
                    row("BFGS", NaN; status = "FAILED", retcode = "WORKER_FAILED")
                ]
            )
            summary = summarize_results(results)
            lbfgs = only(eachrow(filter(:solver => ==("LBFGS"), summary)))
            @test isequal(lbfgs.median_compile_secs, 2.5)
            @test isequal(lbfgs.total_compile_secs, 13.0)
            @test (lbfgs.completed_runs, lbfgs.total_runs) == (4, 5)
            bfgs = only(eachrow(filter(:solver => ==("BFGS"), summary)))
            @test isnan(bfgs.median_compile_secs)
            @test isnan(bfgs.total_compile_secs)
        end

        @testset "Failed initialization removes the worker" begin
            kill_benchmark_worker(BENCHMARK_WORKER[])
            previous_project = Base.active_project()
            previous_load_path = copy(LOAD_PATH)
            mktempdir() do empty_project
                try
                    # Distributed hands the live LOAD_PATH to workers, so a fallback entry
                    # that provides CUTEst must be absent at launch.
                    push!(LOAD_PATH, dirname(previous_project))
                    Pkg.activate(empty_project)
                    append!(empty!(LOAD_PATH), ["@", "@stdlib"])
                    @test_throws TaskFailedException ensure_benchmark_worker()
                    @test nprocs() == 1
                    @test BENCHMARK_WORKER[] == 0
                    @test BENCHMARK_WORKER_PGID[] == 0
                finally
                    append!(empty!(LOAD_PATH), previous_load_path)
                    Pkg.activate(dirname(previous_project))
                end
            end
        end

        @testset "Worker starts with only the declared dependencies" begin
            script = "using CUTEst; include(ARGS[1]); ensure_benchmark_worker()"
            env = ["JULIA_LOAD_PATH" => "@"]
            @test success(start_controller(script, HARNESS_FILE; env))
        end

        @testset "Killing the controller stops the worker group" begin
            mktempdir() do dir
                pidfile = joinpath(dir, "pids")
                controller = start_controller(HUNG_CONTROLLER, HARNESS_FILE, pidfile)
                controller_group = getpid(controller)
                pids = Int[]
                try
                    timedwait(() -> isfile(pidfile) || process_exited(controller), 600.0; pollint = 0.5)
                    @test isfile(pidfile)
                    pids = parse.(Int, split(read(pidfile, String)))
                    @test all(child_running, pids)
                    # `timeout` and job cancellation signal the controller's whole group.
                    @test kill_process_group(controller_group)
                    @test timedwait(() -> !any(child_running, pids), 10.0) == :ok
                finally
                    kill_process_group(controller_group)
                    isempty(pids) || kill_process_group(first(pids))
                end
            end
        end
    end
finally
    for worker in filter(!=(1), workers())
        if worker == BENCHMARK_WORKER[]
            kill_benchmark_worker(worker)
        else
            rmprocs(worker; waitfor = 60)
        end
    end
end

end
