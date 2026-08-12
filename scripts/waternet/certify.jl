# Regenerate the certificate cells of the paper's drinking-water table from a
# fresh ISMFD run (paper config, see recorders.jl): iterations, max dual,
# |h1 - h1*|, the unscaled stationarity residual ||grad f + J'y - z||_inf with
# recovered bound multipliers z, the absolute residuals of the analytic
# optimality system (y4+y5=1, y1+y2+a*y4=0, y1+y3+a*y5=0), complementarity,
# and strict complementarity. Writes a provenance log next to the CSVs.
#
# Run:  julia --project=scripts scripts/waternet/certify.jl
include(joinpath(@__DIR__, "recorders.jl"))
using Printf

const OUT = joinpath(@__DIR__, "..", "..", "results", "waternet", "certify.log")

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
            @printf(o, "status=%s  iterations=%d\n", res.status, length(it))
            @printf(o, "max dual (tail 20%%)      = %.6f\n",
                    maximum(@view ynorm[max(1, ceil(Int, 0.8 * length(ynorm))):end]))
            @printf(o, "|h1 - h1*|               = %.3e\n", abs(v[4] - h1s))
            @printf(o, "sign convention s        = %+d\n", Int(best.s))
            @printf(o, "stationarity ||.||_inf   = %.3e   (grad f + s J'y - z, z = positive part)\n", best.stat)
            @printf(o, "eq-system max residual   = %.3e   (y4+y5-1, y1+y2+a*y4, y1+y3+a*y5)\n", best.eqres)
            @printf(o, "complementarity max|v.z| = %.3e\n", comp)
            @printf(o, "strict comp min(v+z)     = %.6f\n", strict)
            @printf(o, "lambda0_bar              = %.6f   ||y||_inf = %.6f\n",
                    h.lambda0_bar, maximum(abs, y))
        end
    end
    println("Wrote ", abspath(OUT))
end

main()
