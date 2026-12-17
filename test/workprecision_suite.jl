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

@testset "workprecision setup entries" begin
    alg = MockSolverEnv.ExtrapolationMidpointDeuflhard(threading = true)
    setup = SuiteHelperTest.workprecision_setup(
        alg; name = "tuned", tags = [:extrapolation_tuning], prob_choice = 2,
        abstols = [1.0e-8], reltols = [1.0e-8], maxiters = 10,
    )
    @test setup[:alg] === alg
    @test setup[:name] == "tuned"
    @test setup[:tags] == [:extrapolation_tuning]
    @test setup[:prob_choice] == 2
    @test setup[:abstols] == [1.0e-8] && setup[:reltols] == [1.0e-8]
    @test setup[:maxiters] == 10
    @test collect(keys(SuiteHelperTest.workprecision_setup(alg))) == [:alg]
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
