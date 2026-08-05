# Birge-Qi-Wei Algorithm 1 (TR 97-11 / Appl. Math. Optim. 41 (2000) 309-330).
#
# Direction subproblem (2.1), with H_k = I:
#     min  v + (1/2) d'd
#     s.t. grad_f0' d           <= c0 * v
#          f_i + grad_fi' d     <= c_i * v ,  i in I
#
# The QP's KKT multipliers (u0, uI) satisfy c0*u0 + sum(cI .* uI) = 1 exactly
# (stationarity in v), i.e. they ARE the normalized Fritz-John multipliers of
# (2.6) — bounded on a weighted simplex by construction. The KKT-style
# multiplier estimate is uI ./ u0, which must blow up when the iterates
# approach an FJ-not-KKT point (u0 -> 0).
#
# Step 3 is the paper's feasibility-preserving Armijo rule (2.2)-(2.3).

using JuMP, Clarabel, LinearAlgebra

function bqw_solve(p::RawProblem;
                   c0::Float64 = 1.0,
                   cI::Union{Nothing,Vector{Float64}} = nothing,
                   sigma::Float64 = 0.25,
                   rho::Float64 = 0.5,
                   tol::Float64 = 1e-9,
                   max_iter::Int = 2000,
                   max_backtracks::Int = 60,
                   feastol::Float64 = 1e-12)
    x = copy(p.x0)
    m = length(p.fI(x))
    c = cI === nothing ? fill(1.0, m) : copy(cI)

    hist = NamedTuple[]
    status = :max_iter

    for k in 1:max_iter
        g0  = p.g0(x)
        fIx = p.fI(x)
        J   = p.JI(x)

        sub = Model(Clarabel.Optimizer)
        set_silent(sub)
        @variable(sub, d[1:3])
        @variable(sub, v)
        @objective(sub, Min, v + 0.5 * sum(d[j]^2 for j in 1:3))
        @constraint(sub, objcon, sum(g0[j] * d[j] for j in 1:3) <= c0 * v)
        @constraint(sub, con[i = 1:m],
                    fIx[i] + sum(J[i, j] * d[j] for j in 1:3) <= c[i] * v)
        optimize!(sub)

        dk = value.(d)
        vk = value(v)
        # JuMP duals of <=-constraints are nonpositive in a Min problem
        u0 = max(-dual(objcon), 0.0)
        uI = max.(-dual.(con), 0.0)
        chi = c0 * u0 + sum(c .* uI)          # should be 1 (v-stationarity)
        ykkt = u0 > 1e-14 ? maximum(uI) / u0 : Inf

        push!(hist, (iter = k, x = copy(x), f0 = p.f0(x), v = vk,
                     dnorm = norm(dk), u0 = u0, uI = copy(uI),
                     ykkt = ykkt, chi = chi, maxfeas = maximum(fIx)))

        if max(norm(dk), abs(vk)) <= tol
            status = :fj_point
            break
        end

        # Step 3: Armijo + feasibility backtracking
        slope = dot(g0, dk)
        t = 1.0
        ok = false
        for _ in 0:max_backtracks
            xt = x .+ t .* dk
            if p.f0(xt) - p.f0(x) <= sigma * t * slope &&
               maximum(p.fI(xt)) <= feastol
                ok = true
                break
            end
            t *= rho
        end
        if !ok
            status = :linesearch_failure
            break
        end
        x .+= t .* dk
    end

    return (x = x, status = status, history = hist)
end
