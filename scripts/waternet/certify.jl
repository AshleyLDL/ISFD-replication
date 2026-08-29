# Regenerate the certificate cells of the paper's drinking-water table from a
# fresh ISMFD run (paper config, see recorders.jl): iterations, max dual,
# |h1 - h1*|, the unscaled stationarity residual ||grad f + J'y - z||_inf with
# recovered bound multipliers z, the absolute residuals of the analytic
# optimality system (y4+y5=1, y1+y2+a*y4=0, y1+y3+a*y5=0), complementarity,
# and strict complementarity. Also regenerates the two IPOPT rows of the table
# (default and bound_relax_factor=0) from single uncapped solves, evaluating
# R_stat at IPOPT's own terminal point with IPOPT's own multipliers, so every
# cell of the paper table comes from this one script. Writes a provenance log
# next to the CSVs.
#
# Run:  julia --project=scripts scripts/waternet/certify.jl
include(joinpath(@__DIR__, "recorders.jl"))
using Printf

const OUT = joinpath(@__DIR__, "..", "..", "results", "waternet", "certify.log")

const THETA_ = 1.8
const H1STAR = 0.5^THETA_

"Constraint Jacobian of the waternet equalities at v = [x1,x2,x3,h1,h2,h3]
(rows in model order: 3 flow-balance rows, then 3 friction rows)."
function waternet_J(v)
    dp(t) = THETA_ * abs(t)^(THETA_ - 1)
    x1, x2, x3 = v[1], v[2], v[3]
    return [ 1.0     1.0     0.0     0.0  0.0  0.0;
             1.0     0.0     1.0     0.0  0.0  0.0;
             0.0     1.0     0.0     0.0  0.0  0.0;
             dp(x1)  0.0     0.0    -1.0  1.0  0.0;
             0.0     dp(x2)  0.0    -1.0  0.0  1.0;
             0.0     0.0     dp(x3)  0.0 -1.0  1.0 ]
end

# ipopt_cells (below): one uncapped IPOPT solve (authors' options; see
# recorders.jl) and the paper cells evaluated at IPOPT's terminal point with
# IPOPT's OWN multipliers: R_stat = ||grad f + s*J'y - zL + zU||_inf,
# s in {+1,-1} chosen to favor IPOPT. Variable/constraint order of the raw
# inner problem matches waternet_jump().

"Shared certificate residual for the table: r_fp(x, 1, y) of eq. (10),
evaluated with the SOLVER'S OWN residual machinery (prox-based stationarity,
so the nonnegativity bounds are handled by the projection --- no bound
multipliers are reconstructed). y = equality multipliers as returned
(ISMFD: KKT-rescaled; IPOPT: its mult_g), better of the two sign
conventions."
function shared_rkkt(v, y)
    nlp = waternet_nlp()
    sol = ISMFDSolver(nlp; verbose = false, print_iter_details = false,
        max_iter = 1, ε = 1e-6, termination = :kkt,
        subproblem_solver  = ClarabelSolver(),
        restoration_solver = ProxLinearSolver(),
        M_lower = 1e-1, adaptive_M = true, β = 1e-3, θ = 500.0)
    return minimum(s -> ISMFD.raw_residual(sol, v, 1.0, Float64[], s .* y),
                   (1.0, -1.0))
end

function ipopt_cells(; perturb::Bool)
    m = waternet_jump()
    set_optimizer(m, Ipopt.Optimizer)
    set_silent(m)
    set_optimizer_attribute(m, "max_iter", 5000)   # harmonized with ISMFD's cap; never active
    set_optimizer_attribute(m, "tol", 1e-6)
    set_optimizer_attribute(m, "acceptable_iter", 99999)
    perturb || set_optimizer_attribute(m, "bound_relax_factor", 0.0)
    try
        optimize!(m)
    catch
        # keep whatever point the inner problem holds (mirrors recorders.jl)
    end
    inner = unsafe_backend(m).inner
    v  = collect(inner.x)                     # [x1,x2,x3,h1,h2,h3]
    y  = collect(inner.mult_g)                # equality multipliers, IPOPT sign
    zL = collect(inner.mult_x_L)
    zU = collect(inner.mult_x_U)
    gradf = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
    Jt = waternet_J(v)'
    stat, s = findmin(s -> maximum(abs, gradf .+ s .* (Jt * y) .- zL .+ zU),
                      (1.0, -1.0))
    # Table cell: equality multipliers (mult_g) only -- the same block the
    # ISMFD row reports. The max over (mult_g, z_L, z_U) stays as a diagnostic.
    ynorm  = maximum(abs, y)
    ynormB = max(ynorm, maximum(abs, zL), maximum(abs, zU))
    return (status = raw_status(m),
            iters  = Int(MOI.get(m, MOI.BarrierIterations())),
            ynorm  = ynorm,
            ynormB = ynormB,
            h1err  = abs(v[4] - H1STAR),
            rstat  = stat,
            rkkt   = shared_rkkt(v, y),
            s      = (1.0, -1.0)[s])
end

function main()
    it, ynorm, extra = record_ismfd()
    res = extra.result
    v = res.x
    h = res.history[end]
    lam = vcat(collect(h.lambdaI_bar), collect(h.lambdaE_bar))
    y = lam ./ h.lambda0_bar               # KKT-normalized multipliers

    θ = 1.8
    h1s = 0.5^θ
    a = θ * 0.5^(θ - 1)
    gradf = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
    x1, x2, x3 = v[1], v[2], v[3]
    dp(t) = θ * abs(t)^(θ - 1)
    J = [ 1.0     1.0     0.0     0.0  0.0  0.0;
          1.0     0.0     1.0     0.0  0.0  0.0;
          0.0     1.0     0.0     0.0  0.0  0.0;
          dp(x1)  0.0     0.0    -1.0  1.0  0.0;
          0.0     dp(x2)  0.0    -1.0  0.0  1.0;
          0.0     0.0     dp(x3)  0.0 -1.0  1.0 ]

    # Sign convention: try grad f + s*J'y for s = ±1; recover the bound
    # multipliers as z = (grad f + s*J'y)_+ (z >= 0), so the stationarity
    # residual is the negative part left over. Pick the better s.
    best = nothing
    for s in (1.0, -1.0)
        r = gradf .+ s .* (J' * y)
        z = max.(r, 0.0)
        stat = maximum(abs, r .- z)                       # = ||min(r,0)||_inf
        ys = s .* y
        eqres = max(abs(ys[4] + ys[5] - 1),
                    abs(ys[1] + ys[2] + a * ys[4]),
                    abs(ys[1] + ys[3] + a * ys[5]))
        cand = (s = s, z = z, stat = stat, eqres = eqres)
        (best === nothing || cand.stat + cand.eqres < best.stat + best.eqres) && (best = cand)
    end
    z = best.z
    comp = maximum(abs, v .* z)
    strict = minimum(v .+ z)

    open(OUT, "w") do io
        for o in (stdout, io)
            # Platform stamp: IPOPT's terminal behavior on this MFCQ-degenerate
            # problem is floating-point-environment sensitive (the ISMFD cells are
            # not); the paper's IPOPT rows are the Linux x86_64 values.
            @printf(o, "platform: %s  julia %s  Ipopt.jl %s\n\n",
                    Sys.MACHINE, string(VERSION),
                    string(pkgversion(Ipopt)))
            @printf(o, "status=%s  iterations=%d\n", res.status, length(it))
            @printf(o, "max dual (tail 20%%)      = %.6f\n",
                    maximum(@view ynorm[max(1, ceil(Int, 0.8 * length(ynorm))):end]))
            @printf(o, "|h1 - h1*|               = %.3e\n", abs(v[4] - h1s))
            @printf(o, "sign convention s        = %+d\n", Int(best.s))
            @printf(o, "stationarity ||.||_inf   = %.3e   (grad f + s J'y - z, z = positive part)\n", best.stat)
            @printf(o, "r_KKT (eq. 10, shared)   = %.3e\n", shared_rkkt(v, best.s .* y))
            @printf(o, "eq-system max residual   = %.3e   (y4+y5-1, y1+y2+a*y4, y1+y3+a*y5)\n", best.eqres)
            @printf(o, "complementarity max|v.z| = %.3e\n", comp)
            @printf(o, "strict comp min(v+z)     = %.6f\n", strict)
            @printf(o, "lambda0_bar              = %.6f   ||y||_inf = %.6f\n",
                    h.lambda0_bar, maximum(abs, y))
        end
    end

    # ---- IPOPT rows of the paper table (single uncapped solves) ----
    open(OUT, "a") do io
        for (label, perturb) in (("IPOPT bound_relax_factor=0", false),
                                 ("IPOPT default", true))
            c = ipopt_cells(perturb = perturb)
            for o in (stdout, io)
                @printf(o, "\n[%s]\n", label)
                @printf(o, "status                   = %s\n", c.status)
                @printf(o, "iterations               = %d\n", c.iters)
                @printf(o, "||lambda_E||_inf (mult_g)= %.3e\n", c.ynorm)
                @printf(o, "||y||_inf (incl. bounds) = %.3e\n", c.ynormB)
                @printf(o, "|h1 - h1*|               = %.3e\n", c.h1err)
                @printf(o, "R_stat ||.||_inf         = %.3e   (grad f + s J'y - zL + zU, s = %+d, IPOPT's own multipliers)\n",
                        c.rstat, Int(c.s))
                @printf(o, "r_KKT (eq. 10, shared)   = %.3e\n", c.rkkt)
            end
        end
    end
    println("Wrote ", abspath(OUT))
end

main()
