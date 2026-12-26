using ForwardDiff, LinearAlgebra

# Independent high-precision reference optima. A damped Newton iteration in BigFloat solves
# the KKT system of `min f(x)` with the stated active constraints and bounds held as
# equalities; the result is then checked for stationarity, multiplier signs, feasibility of
# everything left inactive, and a positive definite reduced Hessian. No solver under
# comparison takes part, so the seed only has to lie in the basin of attraction.

function bigfloat_cons(prob, x)
    res = zeros(eltype(x), length(prob.lcons))
    prob.f.cons(res, x, prob.p)
    return res
end

function kkt_reference(
        prob; seed = prob.u0, active_cons = Int[], active_bounds = Dict{Int, Symbol}(),
        precision_bits = 256, maxiters = 100, tol = 1.0e-40
    )
    return setprecision(BigFloat, precision_bits) do
        n = length(prob.u0)
        fixedval = Dict(i => BigFloat(side === :lower ? prob.lb[i] : prob.ub[i]) for (i, side) in active_bounds)
        consval(j) = BigFloat(isfinite(prob.ucons[j]) ? prob.ucons[j] : prob.lcons[j])
        free = [i for i in 1:n if !haskey(fixedval, i)]
        nf, na = length(free), length(active_cons)
        function expand(z)
            x = zeros(eltype(z), n)
            x[free] .= view(z, 1:nf)
            for (i, v) in fixedval
                x[i] = v
            end
            return x
        end
        cact(x) = [bigfloat_cons(prob, x)[j] - consval(j) for j in active_cons]
        lagrangian(x, λ) = prob.f.f(x, prob.p) + (na == 0 ? zero(eltype(x)) : dot(λ, cact(x)))
        function kkt(z)
            x, λ = expand(z), z[(nf + 1):end]
            g = ForwardDiff.gradient(y -> lagrangian(y, λ), x)
            return vcat(g[free], cact(x))
        end
        z = vcat(BigFloat.(seed[free]), zeros(BigFloat, na))
        if na > 0
            x = expand(z)
            Jf = ForwardDiff.jacobian(cact, x)[:, free]
            z[(nf + 1):end] .= -((Jf * Jf') \ (Jf * ForwardDiff.gradient(y -> prob.f.f(y, prob.p), x)[free]))
        end
        res = norm(kkt(z))
        for _ in 1:maxiters
            res <= tol && break
            dz = -(ForwardDiff.jacobian(kkt, z) \ kkt(z))
            t = one(BigFloat)
            while t > 1.0e-12 && norm(kkt(z .+ t .* dz)) >= (1 - t / 4) * res
                t /= 2
            end
            z .+= t .* dz
            res = norm(kkt(z))
        end
        x, λ = expand(z), z[(nf + 1):end]
        return (; x, λ, residual = res, fstar = prob.f.f(x, prob.p), active_cons, active_bounds, free)
    end
end

# Throws unless `ref` is a KKT point of `prob` whose reduced Hessian is positive definite.
function validate_reference(prob, ref; feas_tol = 1.0e-30)
    return setprecision(BigFloat, 256) do
        x, λ = ref.x, ref.λ
        ref.residual <= 1.0e-30 || error("KKT residual $(Float64(ref.residual)) too large")
        for i in eachindex(x)
            lo = prob.lb === nothing ? -Inf : prob.lb[i]
            hi = prob.ub === nothing ? Inf : prob.ub[i]
            (x[i] >= lo - feas_tol && x[i] <= hi + feas_tol) || error("bound $i violated")
        end
        c = prob.lcons === nothing ? BigFloat[] : bigfloat_cons(prob, x)
        for j in eachindex(c)
            (c[j] >= prob.lcons[j] - feas_tol && c[j] <= prob.ucons[j] + feas_tol) ||
                error("constraint $j violated by reference")
        end
        L(y) = prob.f.f(y, prob.p) + (isempty(ref.active_cons) ? zero(eltype(y)) : dot(λ, [bigfloat_cons(prob, y)[j] - (isfinite(prob.ucons[j]) ? prob.ucons[j] : prob.lcons[j]) for j in ref.active_cons]))
        g = ForwardDiff.gradient(L, x)
        for (k, j) in enumerate(ref.active_cons)
            prob.lcons[j] == prob.ucons[j] || λ[k] >= -feas_tol || error("negative inequality multiplier $j")
        end
        for (i, side) in ref.active_bounds
            side === :lower ? (g[i] >= -feas_tol || error("lower bound $i multiplier sign")) :
                (g[i] <= feas_tol || error("upper bound $i multiplier sign"))
        end
        nf = length(ref.free)
        if nf > 0
            H = ForwardDiff.hessian(L, x)[ref.free, ref.free]
            if isempty(ref.active_cons)
                Hr = H
            else
                J = ForwardDiff.jacobian(y -> [bigfloat_cons(prob, y)[j] for j in ref.active_cons], x)[:, ref.free]
                Q = qr(Matrix(J')).Q * Matrix{BigFloat}(I, nf, nf)
                Z = Q[:, (length(ref.active_cons) + 1):end]
                Hr = Z' * H * Z
            end
            size(Hr, 1) == 0 || isposdef(Symmetric(Hr)) || error("reduced Hessian is not positive definite")
        end
        return ref
    end
end
