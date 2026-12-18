using Test

module SuiteHelperTest
    include(joinpath(@__DIR__, "..", "benchmarks", "workprecision_suite.jl"))
end

module MockSolverEnv
    struct AitkenNeville
        options::NamedTuple
    end
    struct ExtrapolationMidpointDeuflhard
        options::NamedTuple
    end
    struct ExtrapolationMidpointHairerWanner
        options::NamedTuple
    end
    AitkenNeville(; kwargs...) = AitkenNeville((; kwargs...))
    function ExtrapolationMidpointDeuflhard(; sequence = :harmonic, kwargs...)
        return ExtrapolationMidpointDeuflhard((; kwargs..., sequence))
    end
    function ExtrapolationMidpointHairerWanner(; sequence = :harmonic, kwargs...)
        return ExtrapolationMidpointHairerWanner((; kwargs..., sequence))
    end
end

@testset "extrapolation tuning configurations" begin
    midpoint_solvers = (
        MockSolverEnv.ExtrapolationMidpointDeuflhard,
        MockSolverEnv.ExtrapolationMidpointHairerWanner,
    )
    expected = Set(
        (
            (midpoint_solvers[1], true, :harmonic, 1, 4, 9),
            (midpoint_solvers[1], false, :harmonic, 1, 9, 9),
            (midpoint_solvers[2], false, :harmonic, 2, 4, 11),
            (midpoint_solvers[2], true, :harmonic, 2, 4, 11),
            (midpoint_solvers[2], true, :romberg, 2, 4, 11),
            (midpoint_solvers[2], true, :bulirsch, 2, 4, 11),
            (midpoint_solvers[2], true, :harmonic, 2, 10, 11),
            (midpoint_solvers[2], true, :harmonic, 5, 10, 11),
            (midpoint_solvers[2], true, :harmonic, 2, 10, 15),
            (midpoint_solvers[2], true, :harmonic, 5, 6, 7),
        )
    )
    equal_tols = 1.0 ./ 10.0 .^ (8:13)
    for tolerances in (nothing, (abstols = equal_tols, reltols = equal_tols))
        tuning = SuiteHelperTest.extrapolation_tuning_setups(
            MockSolverEnv; tolerances = tolerances,
        )
        midpoint = filter(setup -> typeof(setup[:alg]) in midpoint_solvers, tuning)
        configurations = map(midpoint) do setup
            alg = setup[:alg]
            options = alg.options
            return (typeof(alg), options.threading, options.sequence, options.min_order, options.init_order, options.max_order)
        end
        @test length(configurations) == length(expected)
        @test Set(configurations) == expected
        @test allunique(setup[:name] for setup in tuning)
        @test all(setup -> setup[:lanes] == (:endpoint,), tuning)
        @test all(setup -> :extrapolation_tuning in setup[:tags], tuning)
        for setup in tuning, tolerance in (:abstols, :reltols)
            @test get(setup, tolerance, nothing) == (tolerances === nothing ? nothing : equal_tols)
        end
    end
end


@testset "fixed-step order with a partial final step" begin
    for (dts, accepted) in (([0.22, 0.11, 0.055], (5, 10, 19)), (prevfloat.([0.2, 0.1, 0.05]), (5, 10, 20)))
        wp = (
            name = "RK4", prob = (tspan = (0.0, 1.0),), times = ones(3),
            errors = (final = dts .^ 4,), tags = [:adaptive], dts, N = 3,
            stats = [(nf = 4n, nf2 = 0, naccept = n, nreject = 0) for n in accepted],
        )
        table = SuiteHelperTest.work_table_markdown([wp], 0.0; setups = [Dict(:adaptive => false)])
        row = last(split(chomp(table), '\n'))
        @test strip.(split(row, '|'; keepempty = false))[4:5] == ["4.00", "—"]
    end
end

@testset "workprecision_suite fixture" begin
    SuiteHelperTest.assert_work_table_markdown_fixture()
    @test SuiteHelperTest._format_lane_heading(:endpoint) == "Endpoint Error Suite"
    @test SuiteHelperTest._format_lane_heading(:dense_output) == "Dense Interpolation Suite"
end


@testset "work_table_markdown pairs time and counters with best error" begin
    wp = (
        name = "TwoPoint",
        prob = (tspan = (0.0, 1.0),),
        times = [2.0, 4.0],
        errors = (final = [0.1, 1.0e-4],),
        tags = [:adaptive, :explicit_rk],
        dts = nothing,
        N = 2,
        stats = [
            (nf = 10, nf2 = 0, naccept = 3, nreject = 0),
            (nf = 40, nf2 = 0, naccept = 12, nreject = 1),
        ],
    )
    table = SuiteHelperTest.work_table_markdown([wp], 0.0)
    lines = split(chomp(table), '\n')
    @test occursin("| Time at best error (s) |", lines[1])
    cols = strip.(split(lines[3], '|'; keepempty = false))
    @test cols[6] == "0.0001"
    @test cols[7] == "4"
    @test cols[8] == "40"
    @test cols[9] == "12"
end

module MockDevTools
    struct MockWPSet
        wps::Vector{Any}
        error_estimate::Symbol
    end
    Base.getindex(s::MockWPSet, ::Colon) = s.wps
    function autoplot(s::MockWPSet; kwargs...)
        return Dict{String, Any}(
            "best_of_families" => s,
            "family_explicit_rk" => s,
            "all" => s,
        )
    end
    filter_by_tags(s::MockWPSet, tag::Symbol) = s
end

@testset "render_workprecision_report labels plot titles by lane and view" begin
    wp = (
        name = "Tsit5",
        prob = (tspan = (0.0, 1.0),),
        times = [0.1, 0.2],
        errors = (final = [1.0e-4, 1.0e-8],),
        tags = [:adaptive, :explicit_rk],
        dts = nothing,
        N = 2,
        stats = [
            (nf = 10, nf2 = 0, naccept = 3, nreject = 0),
            (nf = 20, nf2 = 0, naccept = 6, nreject = 0),
        ],
    )
    ep_set = MockDevTools.MockWPSet([wp], :final)
    dense_set = MockDevTools.MockWPSet([wp], :final)
    report = (
        lane_order = [:endpoint, :dense_output],
        lanes = Dict(:endpoint => ep_set, :dense_output => dense_set),
        skipped = Any[],
    )
    titles = String[]
    SuiteHelperTest.render_workprecision_report(
        report, 0.0;
        show_exclusions = false,
        plot_fn = (_subset; title = "", kwargs...) -> push!(titles, title),
    )
    @test titles == [
        "Endpoint Error Suite: Best of Families",
        "Endpoint Error Suite: Family: Explicit Runge-Kutta",
        "Dense Interpolation Suite: Best of Families",
        "Dense Interpolation Suite: Family: Explicit Runge-Kutta",
    ]
end
