using SciMLBenchmarks
using Test
using Libdl: dlpath
using Weave: tangle

include("footer_legacy.jl")

@testset "documentation workflow consistency" begin
    repository_root = dirname(@__DIR__)
    @test !isfile(joinpath(repository_root, ".github", "workflows", "DocPreviewCleanup.yml"))
end

@testset "MultiLanguage managed language setup" begin
    setup = joinpath(
        dirname(@__DIR__), "benchmarks", "MultiLanguage", "setup.sh"
    )
    mktempdir() do root
        dir = mkpath(joinpath(root, "builds"))
        if Sys.islinux()
            alias = joinpath(root, "alias")
            symlink(dir, alias)
            dir = alias
        end
        bench = mkpath(joinpath(dir, "benchmark"))
        setup_copy = cp(setup, joinpath(bench, "setup.sh"))
        shared_depot = joinpath(dir, "shared")
        artifact = mkpath(joinpath(dir, "site-artifact"))
        hash = repeat("1", 40)
        overrides = mkpath(joinpath(shared_depot, "artifacts"))
        write(joinpath(overrides, "Overrides.toml"), "$hash = \"$(escape_string(artifact))\"\n")
        conda_uuid = "38a46c69-8dd1-465a-85c3-49213845dce2"
        registry = mkpath(joinpath(shared_depot, "registries", "Fixture"))
        write(
            joinpath(registry, "Registry.toml"), """
            name = "Fixture"
            uuid = "74f52246-0cf2-4628-b2f4-88e272b81e87"
            [packages]
            $conda_uuid = {name = "Conda", path = "Conda"}
            """
        )
        entry = mkpath(joinpath(registry, "Conda"))
        write(joinpath(entry, "Package.toml"), "name = \"Conda\"\nuuid = \"$conda_uuid\"\n")
        write(joinpath(entry, "Versions.toml"), "[\"1.0.0\"]\ngit-tree-sha1 = \"$hash\"\n")

        slug = Base.version_slug(Base.UUID(conda_uuid), Base.SHA1(hash))
        conda = joinpath(shared_depot, "packages", "Conda", slug)
        deps = mkpath(joinpath(conda, "deps"))
        src = mkpath(joinpath(conda, "src"))
        artifacts_uuid = "56f22d72-fd6d-98f1-02f0-08ddc0907c33"
        write(
            joinpath(conda, "Project.toml"), """
            name = "Conda"
            uuid = "$conda_uuid"
            version = "1.0.0"
            [deps]
            Artifacts = "$artifacts_uuid"
            """
        )
        write(joinpath(src, "Conda.jl"), "module Conda\nadd(args...; kwargs...) = nothing\nend\n")
        write(joinpath(bench, "Project.toml"), "[deps]\nConda = \"$conda_uuid\"\n")
        write(
            joinpath(bench, "Manifest.toml"), """
            julia_version = "$VERSION"
            manifest_format = "2.0"
            [[deps.Artifacts]]
            uuid = "$artifacts_uuid"
            [[deps.Conda]]
            deps = ["Artifacts"]
            git-tree-sha1 = "$hash"
            uuid = "$conda_uuid"
            version = "1.0.0"
            """
        )
        artifact_probe = raw"""
        using Artifacts
        @assert artifact_path(Base.SHA1(ENV["TEST_ARTIFACT_HASH"])) == ENV["TEST_ARTIFACT_PATH"]
        """
        write(
            joinpath(deps, "build.jl"), artifact_probe * raw"""
                write("conda-root", ENV["CONDA_JL_HOME"])
                """
        )
        shared_config = joinpath(deps, "conda-root")
        write(shared_config, "other-benchmark\n")

        configure = raw"""
        julia() { "$TEST_JULIA" --startup-file=no "$@"; }
        source "$1"
        """
        inspect = raw"""
        source "$1"
        printf '%s\n' "$CONDA_JL_HOME" "$PYTHON" "$R_HOME"
        "$TEST_JULIA" --startup-file=no --project="$2" -e "$3"
        if [[ $(uname -s) == Linux ]]; then
            [[ "$PATH" == "$CONDA_JL_HOME/bin:"* ]]
            grep -F -- "$(realpath -- "$CONDA_JL_HOME/lib/libstdc++.so.6")" /proc/self/maps >/dev/null
        fi
        """
        private_config = artifact_probe * raw"""
            using Conda
            source = pkgdir(Conda)
            @assert source == joinpath(first(DEPOT_PATH), "packages", "Conda", basename(source))
            println(readchomp(joinpath(source, "deps", "conda-root")))
            """
        separator = Sys.iswindows() ? ";" : ":"
        env = Dict(
            "JULIA_DEPOT_PATH" => shared_depot * separator, "PYTHON" => "existing",
            "JULIA_LOAD_PATH" => "@" * separator * "@stdlib",
            "TEST_JULIA" => joinpath(Sys.BINDIR, Base.julia_exename()),
            "TEST_ARTIFACT_PATH" => artifact, "TEST_ARTIFACT_HASH" => hash,
        )
        builds = Tuple{String, String}[]
        for name in ("first prefix", "second prefix")
            prefix = joinpath(dir, name)
            libstdcxx = joinpath(prefix, "lib", "libstdc++.so.6")
            if Sys.islinux()
                mkpath(dirname(libstdcxx))
                cp(realpath(dlpath("libstdc++.so.6")), libstdcxx)
            end
            env_file = joinpath(dir, "$name.sh")
            run(
                addenv(
                    `bash -ec $configure -- $setup_copy`, env...,
                    "BENCHMARK_ENV_FILE" => env_file, "CONDA_JL_HOME" => prefix,
                )
            )
            push!(builds, (prefix, env_file))
        end
        @test readchomp(shared_config) == "other-benchmark"
        for (prefix, env_file) in builds
            probe = addenv(`bash -ec $inspect -- $env_file $bench $private_config`, env)
            output = IOBuffer()
            @test success(pipeline(probe; stdout = output))
            @test readlines(seekstart(output)) == [prefix, "", joinpath(prefix, "lib", "R"), prefix]
        end
    end
end

@testset "MultiLanguage Windows interpreter paths" begin
    setup = joinpath(dirname(@__DIR__), "benchmarks", "MultiLanguage", "setup.sh")
    mktempdir() do dir
        env_file = joinpath(dir, "exports.sh")
        configure = raw"""
        uname() { printf '%s\n' MINGW64_NT; }
        cygpath() {
            case "$1" in
                -aw) printf 'C:\\%s\n' "${2##*/}" ;;
                -u) printf '/c/conda/Library/bin\n' ;;
            esac
        }
        julia() {
            if [[ "$*" == *"join(DEPOT_PATH"* ]]; then
                printf '%s' "$JULIA_DEPOT_PATH"
                return
            fi
            [[ "$CONDA_JL_HOME" == 'C:\conda' ]] || return 1
            [[ "$JULIA_DEPOT_PATH" == 'C:\depot;D:\runner-cache;E:\site-cache' ]] || return 1
            if [[ "$*" == *Pkg.instantiate* ]]; then
                [[ "$TEMP" == 'C:\tmp' ]]
            else
                [[ "$R_HOME" == 'C:\conda\lib\R' && "$PATH" == *:/c/conda/Library/bin ]]
            fi
        }
        source "$1"
        source "$BENCHMARK_ENV_FILE"
        [[ "$JULIA_DEPOT_PATH" == 'C:\depot;D:\runner-cache;E:\site-cache' ]]
        """
        probe = addenv(
            `bash -ec $configure -- $setup`, "BENCHMARK_ENV_FILE" => env_file,
            "CONDA_JL_HOME" => "C:/conda", "JULIA_DEPOT_PATH" => raw"D:\runner-cache;E:\site-cache",
        )
        @test success(probe)
    end
end

@testset "MultiLanguage work-precision SVG" begin
    renderer = mktempdir() do output
        page = joinpath(dirname(@__DIR__), "benchmarks", "MultiLanguage", "ode_wrapper_packages.jmd")
        tangle(page; out_path = output)
        script = only(readdir(output; join = true))
        source = read(script, String)
        _, next = Meta.parse(source, 1)
        sandbox = Module(:PublishedBenchmark)
        definition = SubString(source, 1, prevind(source, next))
        return Base.include_string(sandbox, definition, script).WorkPrecisionSVG
    end
    curve(name, errors, times) =
        (; name, error_estimate = :final, errors = (; final = errors), times)
    wp = (;
        error_estimate = :final,
        wps = [
            curve("A & <B>", [1.0e-4, 1.0e-3, 1.0e-2], [1.0e-1, 1.0e-2, 1.0e-3]),
            curve("gap", [1.0e-4, 1.0e-3, NaN, 1.0e-2], [1.0e-2, 1.0e-2, NaN, 1.0e-2]),
            curve("zero error", [0.0, 1.0e-3], [1.0e-2, 1.0e-2]),
        ],
    )
    plot = Base.invokelatest(renderer, wp; title = "Test", colors = [:Red, :Blue, :Purple])
    svg = Base.invokelatest(repr, MIME("image/svg+xml"), plot)
    @test startswith(svg, "<svg ") && endswith(svg, "</svg>")
    for label in ("A &amp; &lt;B&gt;", "gap", "zero error")
        @test occursin("<title>$label</title>", svg)
        @test occursin(">$label</text>", svg)
    end

    curves = [m[:d] for m in eachmatch(r"<path d=\"(?<d>[^\"]*)\" fill=\"none\" stroke=\"[A-Z]", svg)]
    @test length(curves) == 3
    coordinates(d) = [parse.(Float64, split(p, ",")) for p in split(d, r"[ML]"; keepempty = false)]
    decades = coordinates(curves[1])
    @test length(decades) == 3
    @test decades[2] - decades[1] ≈ decades[3] - decades[2]
    @test decades[1][1] < decades[2][1] && decades[1][2] < decades[2][2]
    @test count(==('M'), curves[2]) == 2
    @test coordinates(curves[3]) == [coordinates(curves[2])[2]]

    @test_throws DimensionMismatch Base.invokelatest(
        renderer, wp; title = "Test", colors = [:Red]
    )
end

@testset "ModelingToolkit benchmark imports are declared" begin
    folder = joinpath(dirname(@__DIR__), "benchmarks", "ModelingToolkit")
    project = read(joinpath(folder, "Project.toml"), String)
    deps_section = match(r"(?ms)^\[deps\]\n(?<body>.*?)(?=^\[|\z)", project)
    @test !isnothing(deps_section)

    if !isnothing(deps_section)
        dependencies = Set(
            match.captures[1] for
                match in eachmatch(r"(?m)^([A-Za-z][A-Za-z0-9_]*)\s*=", deps_section[:body])
        )
        standard_libraries = Set(readdir(Sys.STDLIB))

        for path in filter(endswith(".jmd"), readdir(folder; join = true))
            lines = collect(eachline(path))
            line_number = 1
            while line_number <= length(lines)
                statement = strip(lines[line_number])
                if startswith(statement, "using ") || startswith(statement, "import ")
                    while endswith(statement, ',') && line_number < length(lines)
                        line_number += 1
                        statement *= " " * strip(lines[line_number])
                    end
                    imported = split(statement; limit = 2)[2]
                    imported = first(split(imported, ':'; limit = 2))
                    for module_name in split(imported, ',')
                        package = first(split(strip(module_name), '.'; limit = 2))
                        @test package in dependencies || package in standard_libraries
                    end
                end
                line_number += 1
            end
        end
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

@testset "Turing differential equation time slices" begin
    models_dir = joinpath(
        dirname(@__DIR__), "benchmarks", "AutomaticDifferentiationTuring", "models"
    )
    for model_name in ("ordinarydiffeq", "delaydiffeq")
        model = read(joinpath(models_dir, model_name * ".jl"), String)
        @test occursin("axes(predicted, 2)", model)
        @test occursin("predicted[:, i]", model)
        @test !occursin("eachindex(predicted)", model)
        @test !occursin("predicted.u", model)
    end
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

@testset "HybridJumps Hawkes specialization" begin
    benchmark = read(
        joinpath(dirname(@__DIR__), "benchmarks", "HybridJumps", "MultivariateHawkes.jmd"),
        String,
    )
    uses_vector_jump_sets =
        length(findall("JumpSet(; variable_jumps = hawkes_jump", benchmark)) == 2
    defaults_to_wrapped_direct = occursin("vr_agg = VR_DirectFW()", benchmark)
    splats_jumps = occursin("jumps...", benchmark)
    interpolates_benchmark_inputs = occursin("solve(\$jump_prob, \$_stepper)", benchmark)
    caps_callback_specialization =
        occursin("vr_agg isa VR_FRM ? Gs[Vs .<= 40] : Gs", benchmark)
    widens_performance_plots = length(findall("size = (800, 400)", benchmark)) == 2
    @test uses_vector_jump_sets
    @test defaults_to_wrapped_direct
    @test !splats_jumps
    @test interpolates_benchmark_inputs
    @test caps_callback_specialization
    @test widens_performance_plots
end

@testset "DiffEqGPU singleton parameter grids" begin
    benchmarks_dir = joinpath(dirname(@__DIR__), "benchmarks", "DiffEqGPU")

    crn_path = joinpath(benchmarks_dir, "crn_sde.jmd")
    crn_source = read(crn_path, String)
    @test occursin("ps = crn_parameters(2)", crn_source)
    @test !occursin("ps = crn_parameters(1)", crn_source)
    @test occursin("GPUEM(), KERNEL; trajectories = 2", crn_source)
    @test !occursin("GPUEM(), KERNEL; trajectories = 1", crn_source)
    @test occursin("crn_parameters(N; T = Float64)", crn_source)
    for variable in ("S_grid", "D_grid")
        crn_expression = benchmark_assignment(crn_path, variable)
        crn_grid = Core.eval(@__MODULE__, :((N, T) -> $crn_expression))
        @test Base.invokelatest(crn_grid, 1, Float32) == Float32[0.1]
        @test Base.invokelatest(crn_grid, 2, Float32) == Float32[0.1, 100]
    end

    lorenz_path = joinpath(benchmarks_dir, "lorenz_ensemble.jmd")
    lorenz_source = read(lorenz_path, String)
    @test occursin("make_ensemble(2)", lorenz_source)
    @test !occursin("make_ensemble(1)", lorenz_source)
    lorenz_expression = benchmark_assignment(lorenz_path, "plist")
    lorenz_grid = Core.eval(@__MODULE__, :((n, T) -> $lorenz_expression))
    @test collect(Base.invokelatest(lorenz_grid, 1, Float32)) == Float32[0]
    @test collect(Base.invokelatest(lorenz_grid, 4, Float32)) == Float32[0, 7, 14, 21]
end

@testset "StiffBVP dependency stack" begin
    project = read(
        joinpath(dirname(@__DIR__), "benchmarks", "StiffBVP", "Project.toml"), String
    )
    @test occursin("SciMLBenchmarks = \"0.2\"", project)
    @test !occursin("SciMLBenchmarks = \"0.1\"", project)
end

@testset "ParameterEstimation ModelingToolkit imports" begin
    benchmarks_dir = joinpath(dirname(@__DIR__), "benchmarks", "ParameterEstimation")
    filenames = (
        "FitzHughNagumoParameterEstimation.jmd",
        "LorenzParameterEstimation.jmd",
        "LotkaVolterraParameterEstimation.jmd",
    )
    for filename in filenames
        source = read(joinpath(benchmarks_dir, filename), String)
        imports = match(r"(?ms)^```julia\n(?<code>.*?)^```", source)
        @test !isnothing(imports)
        @test occursin("using ModelingToolkit: @mtkbuild", imports[:code])
        @test occursin("using SciCompDSL", imports[:code])
        @test occursin("@mtkmodel", source)
    end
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

@testset "Julia depot cache only on runners without a persistent depot" begin
    workflow = read(joinpath(dirname(@__DIR__), ".github", "workflows", "benchmarks.yml"), String)
    benchmark_job = workflow_job(workflow, "benchmark")
    @test !isnothing(benchmark_job)
    if !isnothing(benchmark_job)
        detection = findfirst("run: .github/scripts/detect-persistent-depot.sh", benchmark_job[:body])
        cache = findfirst(
            "- uses: julia-actions/cache@v3\n        if: steps.depot.outputs.persistent != 'true'\n",
            benchmark_job[:body],
        )
        @test !isnothing(detection) && !isnothing(cache) && first(detection) < first(cache)
    end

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
        @test String(take!(output)) == "Skipping publish output test: sshd is unavailable.\n"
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
    @test occursin("      - '.github/workflows/test.yml'", workflow)
    @test !isnothing(test_job)
    if !isnothing(test_job)
        @test occursin("runs-on: ubuntu-latest", test_job[:body])
        @test !occursin("self-hosted", test_job[:body])
    end
end

@testset "NeuralNetworks V100 environment" begin
    folder = joinpath(dirname(@__DIR__), "benchmarks", "NeuralNetworks")
    preferences_path = joinpath(folder, "LocalPreferences.toml")
    project = read(joinpath(folder, "Project.toml"), String)
    manifest = read(joinpath(folder, "Manifest.toml"), String)
    python_dependencies = read(joinpath(folder, "CondaPkg.toml"), String)
    benchmark = read(joinpath(folder, "simple_networks.jmd"), String)

    @test isfile(preferences_path)
    if isfile(preferences_path)
        preferences = read(preferences_path, String)
        @test occursin(
            "[CUDA_Runtime_jll]\n__clear__ = [\"local\"]\nversion = \"12.8\"", preferences
        )
        @test occursin(
            "[Reactant_jll]\ncuda_version = \"12.8\"\ngpu = \"cuda\"", preferences
        )
    end
    @test occursin(
        "CUDA_Runtime_jll = \"76a88914-d11a-5bdc-97e0-2f5a05c973a2\"", project
    )
    @test occursin(
        "Reactant_jll = \"0192cb87-2b54-54ad-80e0-3be72ad8a3c0\"", project
    )
    @test occursin("CUDNN_jll = \"62b44479-cb7b-5706-934f-f13b2eb2e645\"", project)
    @test occursin("CUDNN_jll = \"=9.10.0\"", project)
    @test occursin("CUDA = \"5\"", project)
    @test occursin("cuDNN = \"=1.4.4\"", project)
    @test occursin("Reactant = \"=0.2.171\"", project)
    @test occursin(
        r"(?s)\[\[deps\.CUDNN_jll\]\].*?version = \"9\.10\.0\+0\"", manifest
    )
    @test occursin(
        r"(?s)\[\[deps\.Reactant\]\].*?version = \"0\.2\.171\"", manifest
    )
    @test occursin(
        r"(?s)\[\[deps\.Reactant_jll\]\].*?version = \"0\.0\.251\+0\"", manifest
    )
    @test occursin(
        r"(?s)\[\[deps\.GPUCompiler\]\].*?pinned = true.*?version = \"1\.9\.1\"", manifest
    )
    @test occursin("torch = \">=2.0,<2.11\"", python_dependencies)
    @test occursin(
        "ENV[\"XLA_REACTANT_GPU_MEM_FRACTION\"] = \"0.25\"\n" *
            "ENV[\"XLA_REACTANT_GPU_PREALLOCATE\"] = \"false\"\n" *
            "ENV[\"XLA_PYTHON_CLIENT_PREALLOCATE\"] = \"false\"",
        benchmark
    )
    worker_call = findfirst("python_output = read(", benchmark)
    cuda_import = findfirst("using CUDA, LuxCUDA", benchmark)
    @test !isnothing(worker_call)
    @test !isnothing(cuda_import)
    if !isnothing(worker_call) && !isnothing(cuda_import)
        @test first(worker_call) < first(cuda_import)
    end
    @test occursin("delete!(python_env, \"LD_LIBRARY_PATH\")", benchmark)
    @test occursin("PythonCall.python_executable_path()", benchmark)
    @test !occursin("pyimport(", benchmark)
    @test !occursin("nn_utils.", benchmark)

    python_helper = read(joinpath(folder, "nn_benchmark_utils.py"), String)
    @test occursin("if __name__ == \"__main__\":", python_helper)
    @test occursin("TIMING\\t{framework}\\t{model}\\t{operation}", python_helper)
    @test occursin("require_jax_gpu()", python_helper)
    @test occursin("require_torch_cuda()", python_helper)
    reactant_steps = (
        ("reactant_step", "ts"),
        ("reactant_gelu_step", "ts_gelu"),
        ("reactant_bn_step", "ts_bn"),
        ("reactant_lenet_step", "ts_lenet"),
        ("reactant_resnet_step", "ts_resnet"),
    )
    for (step, state) in reactant_steps
        @test occursin("$state, _ = $step($state, x_ra, y_ra)", benchmark)
    end
    @test occursin(
        r"Training\.TrainState\(\s*lux_mlp_bn,\s*ps_bn_ra,\s*st_bn_train_ra", benchmark
    )
    @test occursin(
        r"Training\.TrainState\(\s*lux_resnet,\s*ps_resnet_ra,\s*st_resnet_train_ra",
        benchmark,
    )
    @test !occursin("REACTANT_TRAINING_COMPILE_OPTIONS", benchmark)
    @test !occursin("compile_options=", benchmark)
    @test count("sync=true", benchmark) == 5
    @test count(r"@benchmark \$reactant_", benchmark) == 5
    @test !occursin("compiled_reactant_step", benchmark)
    @test !occursin(r"@compile reactant_", benchmark)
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

@testset "StiffODE work-precision names" begin
    benchmark = read(
        joinpath(dirname(@__DIR__), "benchmarks", "StiffODE", "Bruss.jmd"), String
    )
    checked = 0
    for chunk in eachmatch(r"(?ms)^```julia[^\n]*\n(?<code>.*?)^```", benchmark)
        code = join(
            (first(split(line, "#"; limit = 2)) for line in eachline(IOBuffer(chunk[:code]))),
            "\n"
        )
        setups = match(r"(?ms)setups = \[(?<values>.*?)\]", code)
        names = match(r"(?ms)names = \[(?<values>.*?)\]", code)
        if !isnothing(setups) && !isnothing(names) && occursin("WorkPrecisionSet", code)
            @test count("Dict(", setups[:values]) == count("\"", names[:values]) ÷ 2
            checked += 1
        end
    end
    @test checked == count("names = names", benchmark)
end

@testset "StiffODE RingModulator rodas tolerance coverage" begin
    benchmark = read(
        joinpath(dirname(@__DIR__), "benchmarks", "StiffODE", "RingModulator.jmd"), String
    )
    high_tolerances = match(r"(?ms)## High Tolerances(?<body>.*?)### Low Tolerances", benchmark)
    low_tolerances = match(r"(?ms)### Low Tolerances(?<body>.*)", benchmark)
    @test !isnothing(high_tolerances)
    @test !isnothing(low_tolerances)
    if !isnothing(high_tolerances) && !isnothing(low_tolerances)
        @test !occursin("Dict(:alg=>rodas())", high_tolerances[:body])
        @test occursin("Dict(:alg=>rodas())", low_tolerances[:body])
    end
end

@testset "StiffSDE timing matrix initialization" begin
    benchmark = joinpath(
        dirname(@__DIR__), "benchmarks", "StiffSDE", "Oval2Timings.jmd"
    )
    @test benchmark_assignment(benchmark, "fails") == :(fill(-1, length(dts), 3))
    @test benchmark_assignment(benchmark, "times") == :(fill(NaN, length(dts), 3))
end

@testset "Enright-Pryce initial conditions" begin
    source = read(
        joinpath(
            dirname(@__DIR__), "benchmarks", "NonStiffODE", "enright_pryce.jl"
        ),
        String,
    )
    @test occursin("y = @nonamespace system.y", source)
    @test occursin("return [y => [values; zeros(length(y) - length(values))]]", source)
    @test count("enright_initial_conditions(", source) == 11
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
