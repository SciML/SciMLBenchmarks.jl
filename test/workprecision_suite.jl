using Test

module SuiteHelperTest
    include(joinpath(@__DIR__, "..", "benchmarks", "workprecision_suite.jl"))
end

module MockSolverEnv
    struct DP5
        _::Int
    end
    struct Tsit5
        _::Int
    end
    struct BS5
        _::Int
    end
    struct Vern6
        _::Int
    end
    struct DP8
        _::Int
    end
    struct Vern7
        _::Int
    end
    struct Vern8
        _::Int
    end
    struct Vern9
        _::Int
    end
    struct VCABM
        _::Int
    end
    struct AitkenNeville
        _::Int
    end
    struct ExtrapolationMidpointDeuflhard
        options::NamedTuple
    end
    struct ExtrapolationMidpointHairerWanner
        options::NamedTuple
    end
    struct IRKGL16
        _::Int
    end
    struct MER5v2
        _::Int
    end
    struct MER6v2
        _::Int
    end
    struct RK6v4
        _::Int
    end
    struct dopri5
        _::Int
    end
    struct dop853
        _::Int
    end
    struct odex
        _::Int
    end
    struct ddeabm
        _::Int
    end
    struct CVODE_Adams
        _::Int
    end
    struct lsoda
        _::Int
    end
    module Sundials
        struct Explicit end
        const DORMAND_PRINCE_7_4_5 = :dp5
    end
    struct ARKODE
        _::Int
    end
    DP5(; kwargs...) = DP5(0)
    Tsit5(; kwargs...) = Tsit5(0)
    BS5(; kwargs...) = BS5(0)
    Vern6(; kwargs...) = Vern6(0)
    DP8(; kwargs...) = DP8(0)
    Vern7(; kwargs...) = Vern7(0)
    Vern8(; kwargs...) = Vern8(0)
    Vern9(; kwargs...) = Vern9(0)
    VCABM(; kwargs...) = VCABM(0)
    AitkenNeville(; kwargs...) = AitkenNeville(0)
    function ExtrapolationMidpointDeuflhard(; sequence = :harmonic, kwargs...)
        return ExtrapolationMidpointDeuflhard((; kwargs..., sequence))
    end
    function ExtrapolationMidpointHairerWanner(; sequence = :harmonic, kwargs...)
        return ExtrapolationMidpointHairerWanner((; kwargs..., sequence))
    end
    IRKGL16(; kwargs...) = IRKGL16(0)
    MER5v2(; kwargs...) = MER5v2(0)
    MER6v2(; kwargs...) = MER6v2(0)
    RK6v4(; kwargs...) = RK6v4(0)
    dopri5(; kwargs...) = dopri5(0)
    dop853(; kwargs...) = dop853(0)
    odex(; kwargs...) = odex(0)
    ddeabm(; kwargs...) = ddeabm(0)
    CVODE_Adams(; kwargs...) = CVODE_Adams(0)
    lsoda(; kwargs...) = lsoda(0)
    ARKODE(args...; kwargs...) = ARKODE(0)
    module SDCSweeper
        const FE = :fe
    end
    struct SDC
        _::Int
    end
    SDC(; kwargs...) = SDC(0)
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
        setups = SuiteHelperTest.nonstiff_ode_setups(
            MockSolverEnv; include_extrapolation_tuning = true, extrapolation_tolerances = tolerances,
        )
        tuning = filter(setup -> :extrapolation_tuning in setup[:tags], setups)
        midpoint = filter(setup -> typeof(setup[:alg]) in midpoint_solvers, tuning)
        configurations = map(midpoint) do setup
            alg = setup[:alg]
            options = alg.options
            return (typeof(alg), options.threading, options.sequence, options.min_order, options.init_order, options.max_order)
        end
        @test length(configurations) == length(expected)
        @test Set(configurations) == expected
        @test allunique(setup[:name] for setup in tuning)
        @test !haskey(only(setup for setup in setups if setup[:alg] isa MockSolverEnv.Tsit5), :abstols)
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

@testset "workprecision_suite fixture and setup builder" begin
    SuiteHelperTest.assert_work_table_markdown_fixture()

    setups = SuiteHelperTest.nonstiff_ode_setups(
        MockSolverEnv; static_prob_choice = 2, include_simd = true, include_sdc = true,
    )
    @test !isempty(setups)
    names = [get(s, :name, string(nameof(typeof(s[:alg])))) for s in setups]
    identities = [(n, s[:tags]) for (n, s) in zip(names, setups)]
    @test allunique(identities)
    @test "IRKGL16" in names
    @test "IRKGL16 SIMD" in names
    @test "Tsit5 Static" in names
    @test "MER5v2 Static" in names
    @test "SDC-FE (4 nodes, 4 sweeps)" in names
    sdc4 = only(s for s in setups if get(s, :name, "") == "SDC-FE (4 nodes, 4 sweeps)")
    @test sdc4[:auto_tags] === false
    @test :explicit in sdc4[:tags]
    @test :sdc in sdc4[:tags]

    dense_setups = SuiteHelperTest.nonstiff_ode_setups(
        MockSolverEnv; dense = true, static_prob_choice = 2,
    )
    dense_names = [get(s, :name, string(nameof(typeof(s[:alg])))) for s in dense_setups]
    @test "dopri5" ∉ dense_names
    @test "CVODE_Adams" ∉ dense_names
    @test "MER5v2 Static" ∉ dense_names
    @test "Tsit5 Static" in dense_names
    @test "IRKGL16" in dense_names
end
