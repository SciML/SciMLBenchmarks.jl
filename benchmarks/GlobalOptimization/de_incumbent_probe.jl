using Random
using BlackBoxOptimizationBenchmarking: bbob_suite
using Optimization: OptimizationProblem, solve
using OptimizationEvolutionary: DE
using OptimizationOptimJL: NelderMead

mutable struct BestObserved{F}
    f::F
    best::Float64
    count::Int
end

function (tracked::BestObserved)(u)
    value = tracked.f(u)
    tracked.best = min(tracked.best, value)
    tracked.count += 1
    return value
end

function run_stage(method, f, budget; u0, lb = nothing, ub = nothing)
    tracked = BestObserved(f, Inf, 0)
    problem = OptimizationProblem((u, _) -> tracked(u), u0; lb, ub)
    sol = solve(problem, method; maxiters = budget)
    fresh = f(sol.u)
    println("stage = ", method)
    println("budget = ", budget)
    println("reported objective = ", sol.objective)
    println("fresh objective at returned point = ", fresh)
    println("best observed objective = ", tracked.best)
    println("objective evaluations = ", tracked.count)
    return sol, tracked.count, fresh, tracked.best
end

Random.seed!(4471)
f = bbob_suite(Val(3))[3]
u0 = [1.0, -1.0, 0.5]
de_sol, de_count, de_fresh, de_best = run_stage(
    DE(), f, 9; u0, lb = fill(-5.5, length(u0)), ub = fill(5.5, length(u0))
)
de_matches_point = de_sol.objective ≈ de_fresh
de_matches_best = de_sol.objective ≈ de_best
println("DE objective matches returned point = ", de_matches_point)
println("DE objective matches best observation = ", de_matches_best)

nm_sol, nm_count, nm_fresh, nm_best = run_stage(NelderMead(), f, 1; u0 = de_sol.u)
@assert nm_sol.objective ≈ nm_fresh
@assert nm_sol.objective ≈ nm_best
println("final objective = ", nm_sol.objective)
println("total objective evaluations = ", de_count + nm_count)

@assert de_matches_point
@assert de_matches_best
@assert nm_fresh <= de_fresh "Nelder–Mead worsened the fresh DE objective"
