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
        _::Int
    end
    struct ExtrapolationMidpointHairerWanner
        _::Int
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
    ExtrapolationMidpointDeuflhard(; kwargs...) = ExtrapolationMidpointDeuflhard(0)
    ExtrapolationMidpointHairerWanner(; kwargs...) = ExtrapolationMidpointHairerWanner(0)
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
