using SciMLBenchmarks
using Test

include("footer_legacy.jl")

@testset "MultiLanguage managed language setup" begin
    setup = joinpath(
        dirname(@__DIR__), "benchmarks", "MultiLanguage", "setup.sh"
    )
    mktemp() do environment_file, io
        close(io)
        run(setenv(`bash $setup`, "BENCHMARK_ENV_FILE" => environment_file))
        @test read(environment_file, String) ==
            "export PYTHON=\"\"\n" *
            "export R_HOME=\"*\"\n" *
            "export CONDA_JL_HOME=\"\${CONDA_JL_HOME:-\${HOME}/.julia/conda/SciMLBenchmarks/MultiLanguage}\"\n" *
            "export LD_LIBRARY_PATH=\"\${CONDA_JL_HOME}/lib\${LD_LIBRARY_PATH:+:\${LD_LIBRARY_PATH}}\"\n"
    end
end

@testset "IJulia extension" begin
    fallback_method = which(SciMLBenchmarks.open_notebooks, Tuple{})
    @test fallback_method.module === SciMLBenchmarks

    @eval using IJulia
    extension = Base.get_extension(SciMLBenchmarks, :SciMLBenchmarksIJuliaExt)
    @test extension !== nothing
    @test fallback_method in methods(SciMLBenchmarks.open_notebooks)
    @test which(SciMLBenchmarks.open_notebooks, Tuple{}).module === extension
end

@testset "benchmark priority" begin
    mktempdir() do directory
        prioritized = joinpath(directory, "prioritized.jmd")
        write(prioritized, "---\ntitle: Prioritized\npriority: 42\n---\n")
        @test SciMLBenchmarks._benchmark_priority(prioritized) == 42

        unprioritized = joinpath(directory, "unprioritized.jmd")
        write(unprioritized, "---\ntitle: Unprioritized\n---\n")
        @test SciMLBenchmarks._benchmark_priority(unprioritized) == 0

        no_header = joinpath(directory, "no_header.jmd")
        write(no_header, "# No front matter\n")
        @test SciMLBenchmarks._benchmark_priority(no_header) == 0
    end
end

module MarkdownPages
    include(joinpath(@__DIR__, "..", "docs", "markdown_pages.jl"))
end

@testset "docs page titles" begin
    page(text) = MarkdownPages.benchmark_page(split(text, '\n'), "fallback")

    @test page("---\nauthor: \"A\"\ntitle: \"T\"\n---\nbody")[1] == "T"
    @test page("---\ntitle: \"T\"\nauthor: \"A\"\n---\nbody") == ("T", ["body"])
    @test page("---\npriority: 80\nauthor: \"A\"\ntitle: \"A — B: C?\"\n---\n")[1] ==
        "A — B: C?"
    @test page("---\ntitle: \"Say \\\"hi\\\"\"\n---\n")[1] == "Say \"hi\""
    @test page("---\nauthor: \"A\"\n---\nbody") == ("fallback", ["body"])
    @test page("no front matter") == ("fallback", ["no front matter"])

    _, body = page("---\ntitle: \"T\"\n---\n\n# T\n\ntext\n## Sub")
    @test body == ["", "text", "## Sub"]

    _, body = page(
        "---\ntitle: \"T\"\n---\n# Setup\n```julia\n# comment\n```\n## Sub\n###### Deep"
    )
    @test body == ["## Setup", "```julia", "# comment", "```", "### Sub", "###### Deep"]

    _, body = page("---\ntitle: \"T\"\n---\n## Setup\n#hashtag")
    @test body == ["## Setup", "#hashtag"]
end

function benchmark_assignment(path, variable)
    prefix = string(variable, " = ")
    line = only(line for line in eachline(path) if startswith(strip(line), prefix))
    return Meta.parse(strip(split(line, "="; limit = 2)[2]))
end

function workflow_job(workflow, name)
    return match(Regex("(?ms)^  $(name):\\n(?<body>.*?)(?=^  [a-zA-Z][a-zA-Z0-9_-]*:\\n|\\z)"), workflow)
end

@testset "AdaptiveSDE plot labels" begin
    benchmark = joinpath(
        dirname(@__DIR__), "benchmarks", "AdaptiveSDE", "AdaptiveEfficiencyTests.jmd"
    )
    assignment = only(
        line for line in eachline(benchmark) if startswith(strip(line), "leg=") ||
            startswith(strip(line), "leg =")
    )
    labels = Core.eval(@__MODULE__, Meta.parse(split(assignment, "="; limit = 2)[2]))
    @test size(labels) == (1, 3)
    @test vec(labels) == ["RSwM1", "RSwM2", "RSwM3"]
end

@testset "DiffEqGPU singleton parameter grids" begin
    benchmarks_dir = joinpath(dirname(@__DIR__), "benchmarks", "DiffEqGPU")

    crn_path = joinpath(benchmarks_dir, "crn_sde.jmd")
    for variable in ("S_grid", "D_grid")
        crn_expression = benchmark_assignment(crn_path, variable)
        crn_grid = Core.eval(@__MODULE__, :((N, T) -> $crn_expression))
        @test Base.invokelatest(crn_grid, 1, Float32) == Float32[0.1]
        @test Base.invokelatest(crn_grid, 2, Float32) == Float32[0.1, 100]
    end

    lorenz_path = joinpath(benchmarks_dir, "lorenz_ensemble.jmd")
    lorenz_expression = benchmark_assignment(lorenz_path, "plist")
    lorenz_grid = Core.eval(@__MODULE__, :((n, T) -> $lorenz_expression))
    @test collect(Base.invokelatest(lorenz_grid, 1, Float32)) == Float32[0]
    @test collect(Base.invokelatest(lorenz_grid, 4, Float32)) == Float32[0, 7, 14, 21]
end

@testset "IntervalNonlinearProblem accuracy_digits NaN guard" begin
    source = read(
        joinpath(
            dirname(@__DIR__), "benchmarks", "IntervalNonlinearProblem", "suite.jmd"
        ),
        String,
    )
    definition = match(
        r"(?ms)^accuracy_digits\(err\) = .*?(?=\n\n|\nfunction )",
        source,
    )
    @test !isnothing(definition)
    # Eval into a fresh module so the short-form definition does not collide with
    # any existing binding in the test module.
    scratch = Module()
    Core.eval(scratch, Meta.parse(definition.match))
    accuracy_digits = scratch.accuracy_digits
    # A non-throwing NaN residual must not poison the combined score / sort.
    @test accuracy_digits(NaN) == 0.0
    @test accuracy_digits(Inf) == 0.0
    @test accuracy_digits(eps()) == 1.0
    @test accuracy_digits(1.0) == 0.0
    @test 0.0 < accuracy_digits(1.0e-8) < 1.0
end

@testset "subprocess" begin
    process = SciMLBenchmarks.@subprocess exit()
    @test success(process)
end

@testset "benchmark publication" begin
    workflow = read(joinpath(dirname(@__DIR__), ".github", "workflows", "benchmarks.yml"), String)
    benchmark_job = workflow_job(workflow, "benchmark")
    @test !isnothing(benchmark_job)
    if !isnothing(benchmark_job)
        @test occursin("- name: Publish to SciMLBenchmarksOutput", benchmark_job[:body])
        @test occursin("if: success() && github.ref == 'refs/heads/master'", benchmark_job[:body])
    end
end

@testset "persistent depot detection" begin
    script = joinpath(dirname(@__DIR__), ".github", "scripts", "detect-persistent-depot.sh")
    mktempdir() do home
        function detect(depot_path = nothing)
            output = joinpath(home, "github_output")
            rm(output; force = true)
            withenv("HOME" => home, "GITHUB_OUTPUT" => output, "JULIA_DEPOT_PATH" => depot_path) do
                run(`bash $script`)
            end
            return read(output, String)
        end

        mkpath(joinpath(home, ".julia"))
        @test detect() == "persistent=false\n"
        mkpath(joinpath(home, ".julia", "compiled"))
        @test detect() == "persistent=true\n"

        custom_depot = joinpath(home, "depot")
        @test detect("$custom_depot:$(joinpath(home, ".julia"))") == "persistent=false\n"
        mkpath(joinpath(custom_depot, "compiled"))
        @test detect("$custom_depot:") == "persistent=true\n"
    end
end

@testset "publish output without sshd" begin
    script = joinpath(dirname(@__DIR__), ".github", "scripts", "test-publish-benchmark-output.sh")
    mktemp() do probe, io
        write(
            io, raw"""
            command() {
                if [[ "$#" == 2 && "$1" == -v && ( "$2" == sshd || "$2" == /usr/sbin/sshd ) ]]; then
                    return 1
                fi
                builtin command "$@"
            }
            """
        )
        close(io)
        output = IOBuffer()
        cmd = addenv(`bash $script`, "BASH_ENV" => probe)
        process = run(pipeline(ignorestatus(cmd); stdout = output))
        @test process.exitcode == 0
        @test String(take!(output)) == """
            Published on attempt 4.
            Failed to push to SciMLBenchmarksOutput after 2 attempts.
            Retried concurrent publishes from one clone and kept every page.
            Skipping publish output test: sshd is unavailable.
            """
    end
end

@testset "publish output with sshd on a relative PATH" begin
    script = joinpath(dirname(@__DIR__), ".github", "scripts", "test-publish-benchmark-output.sh")
    mktempdir() do directory
        shim_dir = "path shims"
        mkdir(joinpath(directory, shim_dir))
        sshd = joinpath(directory, shim_dir, "sshd")
        write(sshd, "#!/bin/sh\necho 'Relative PATH sshd was invoked.' >&2\nexit 1\n")
        chmod(sshd, 0o755)

        cmd = addenv(Cmd(`bash $script`; dir = directory), "PATH" => "$(shim_dir):$(ENV["PATH"])")
        output = IOBuffer()
        process = run(pipeline(ignorestatus(cmd); stderr = output))
        @test process.exitcode == 128
        @test "Relative PATH sshd was invoked." in split(String(take!(output)), '\n')
    end
end

@testset "root test workflow" begin
    workflow = read(joinpath(dirname(@__DIR__), ".github", "workflows", "test.yml"), String)
    test_job = match(r"(?ms)^  test:\n(?<body>.*?)(?=^  [a-zA-Z][a-zA-Z0-9_-]*:\n|\z)", workflow)
    @test occursin("      - 'test/**'", workflow)
    for event in ("push", "pull_request")
        section = match(Regex("(?ms)^  " * event * ":\n(.*?)(?=^  [a-z_]+:\n|^concurrency:)"), workflow)
        @test !isnothing(section) && occursin("      - 'benchmarks/Testing/**'", section[1])
    end
    @test occursin("      - '.github/workflows/test.yml'", workflow)
    @test !isnothing(test_job)
    if !isnothing(test_job)
        @test occursin("runs-on: ubuntu-latest", test_job[:body])
        @test !occursin("self-hosted", test_job[:body])
    end
end

@testset "superseded pull request cancellation" begin
    workflow = read(joinpath(dirname(@__DIR__), ".github", "workflows", "benchmarks.yml"), String)
    @test occursin("types: [opened, synchronize, reopened, closed]", workflow)
    @test occursin("format('pr-{0}', github.event.pull_request.number)", workflow)
    @test occursin("github.event_name == 'pull_request' || github.ref != 'refs/heads/master'", workflow)
    @test occursin("github.event.action != 'closed'", workflow)
    pull_request_trigger = match(
        r"(?ms)^  pull_request:\n(?<body>.*?)^  workflow_dispatch:", workflow
    )
    @test !isnothing(pull_request_trigger)
    if !isnothing(pull_request_trigger)
        @test !occursin("paths:", pull_request_trigger[:body])
    end

    benchmark_job = workflow_job(workflow, "benchmark")
    @test !isnothing(benchmark_job)
    if !isnothing(benchmark_job)
        @test occursin(
            "format('pr-{0}', github.event.pull_request.number) || github.ref",
            benchmark_job[:body],
        )
        @test occursin("\${{ matrix.target }}", benchmark_job[:body])
        @test occursin("cancel-in-progress: true", benchmark_job[:body])
    end

    cancellation_path = joinpath(
        dirname(@__DIR__), ".github", "workflows", "cancel-superseded-benchmarks.yml"
    )
    @test isfile(cancellation_path)
    if isfile(cancellation_path)
        cancellation = read(cancellation_path, String)
        @test occursin("workflow_run:", cancellation)
        @test occursin("workflows: [Benchmarks]", cancellation)
        @test occursin("types: [requested]", cancellation)
        @test occursin("actions: write", cancellation)
        @test occursin("run.run_number >= source.run_number", cancellation)
        @test occursin("run.pull_requests", cancellation)
        @test occursin("/force-cancel", cancellation)
    end
end

@testset "weave_file" begin
    benchmarks_dir = joinpath(dirname(@__DIR__), "benchmarks")
    caller_project = Base.active_project()
    SciMLBenchmarks.weave_file(joinpath(benchmarks_dir, "Testing"), "test.jmd")
    @test Base.active_project() == caller_project

    output = joinpath(dirname(@__DIR__), "markdown", "Testing", "test.md")
    @test isfile(output)
    @test occursin("To locally run this benchmark", read(output, String))
end

include("weave_worker.jl")
