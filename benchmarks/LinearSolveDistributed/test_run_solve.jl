# Run with the LinearSolveDistributed benchmark project active.
using MPI
using Test

if isempty(ARGS)
    @testset "Distributed benchmark samples" begin
        cmd = `$(mpiexec()) -launcher fork -n 2 $(Base.julia_cmd()) --project=$(Base.active_project()) $(@__FILE__)`
        @test success(`$cmd valid`)
        for failure in ("warmup", "sample", "sample_status")
            out = IOBuffer()
            err = IOBuffer()
            proc = run(pipeline(ignorestatus(`$cmd $failure`); stdout = out, stderr = err))
            @test proc.exitcode == 2
            @test isempty(take!(out))
            @test occursin("SOLVE FAILURE on rank 1", String(take!(err)))
        end
    end
else
    include("run_solve.jl")

    # A * ones(2) == b independently of the benchmark solver.
    A = sparse([4.0 -1.0; -1.0 4.0])
    b = [3.0, 3.0]
    mode = only(ARGS)
    calls = Ref(0)
    delta = ldexp(1.0, -22)
    best = measure_solves(A, b, 1.0e-6, 5.0, 2) do
        calls[] += 1
        i = calls[]
        failed = RANK == 1 && (
            (mode == "warmup" && i == 1) ||
                (mode == "sample_status" && i == 2)
        )
        u = ones(2)
        if RANK == 1
            if mode == "sample" && i == 2
                fill!(u, 0.0)
            elseif i == 3
                u .+= delta
            end
        end
        retcode = failed ? SciMLBase.ReturnCode.Failure : SciMLBase.ReturnCode.Success
        RANK == 1 && i == 2 && sleep(0.25)
        return (; u, retcode, iters = i)
    end

    @test mode == "valid"
    @test MPI.Allgather(calls[], COMM) == [3, 3]
    @test best.time < 0.25
    @test best.iters == 3
    @test best.residual == delta
    @test SciMLBase.successful_retcode(best.retcode)
end
