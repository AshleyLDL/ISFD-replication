# Machine-checkable criterion for the "objective-orphaned direction" and the
# permanent-trap prediction, evaluated at the known solution of every
# instance.
#
# Definitions (all at x*, ACT_TOL for activity, numerical tolerances below):
#   healthy rows   : active constraint rows with ||grad c_i(x*)|| > GRAD_TOL,
#                    plus active bound rows (+-e_j, never vanishing).
#   blind direction: unit d with J_healthy d = 0 (dying rows impose nothing).
#   ORPHANED direction: blind d such that, along x* + t d (t in a grid,
#                    inside the box),
#                      (i)  feasibility stays <= FEAS_INSENS  (all orders), and
#                      (ii) f moves: max_t |f(x*+td) - f(x*)| >= F_MOVE.
#   TRAP prediction: orphaned direction exists AND there are NO healthy rows
#                    (nothing anchors lambda0) => permanent lambda0-collapse.
#   (Tier III instances collapse regardless -- forced by Corollary 1.)
#
#   julia --project=scripts scripts/degenerate/orphan_criterion.jl

using Printf, LinearAlgebra

include(joinpath(@__DIR__, "families.jl"))
include(joinpath(@__DIR__, "harness.jl"))
include(joinpath(@__DIR__, "validation.jl"))
include(joinpath(@__DIR__, "extra_families.jl"))
include(joinpath(@__DIR__, "extra20_families.jl"))

const GRAD_TOL    = 1e-8
const FEAS_INSENS = 1e-10
const F_MOVE      = 1e-8
const TGRID       = [-0.2, -0.1, -0.05, 0.05, 0.1, 0.2]

wrap(t) = t
REG = vcat(
    Any[product_redundant(1, 1.0), product_redundant(2, 1.0),
        product_redundant(3, 1.0), opposing_inequalities(4),
        tangent_circles(1.0, 1.0), water_network(1.0, 1.852),
        water_network(1.0, 2.0), redundant_equalities(3, :ones)],
    Any[f for f in EXTRA_FAMILIES()],
    Any[f for f in BREADTH20()],
    Any[(name = "c37_kkt_empty_nonvanish", params = "x1=0;x1-x2^2=0",
         build = z -> ADNLPModel(x -> x[2], z, fill(-2.0, 2), fill(2.0, 2),
                                 x -> [x[1], x[1] - x[2]^2], zeros(2), zeros(2)),
         starts = [[0.5, 0.5]], xstar = [0.0, 0.0], eq_rows = [1, 2],
         notes = "")])

"Healthy active rows (constraints with nonvanishing gradients + active bounds)."
function healthy_rows(nlp, xs)
    J = Matrix(jac(nlp, xs)); m = eq_mask(nlp); cv = cons(nlp, xs)
    n = nlp.meta.nvar
    rows = Vector{Vector{Float64}}(); nact = 0; ndying = 0
    for i in 1:nlp.meta.ncon
        act = m[i] || cv[i] - nlp.meta.ucon[i] >= -ACT_TOL
        act || continue
        nact += 1
        if norm(J[i, :]) > GRAD_TOL
            push!(rows, J[i, :])
        else
            ndying += 1
        end
    end
    for j in 1:n
        isfinite(nlp.meta.lvar[j]) && xs[j] - nlp.meta.lvar[j] <= ACT_TOL &&
            (push!(rows, -Matrix(1.0I, n, n)[j, :]); nact += 1)
        isfinite(nlp.meta.uvar[j]) && nlp.meta.uvar[j] - xs[j] <= ACT_TOL &&
            (push!(rows, Matrix(1.0I, n, n)[j, :]); nact += 1)
    end
    return rows, nact, ndying
end

"Search the blind space for an orphaned direction; return it or nothing."
function orphaned_direction(nlp, xs, rows)
    n = nlp.meta.nvar
    N = isempty(rows) ? Matrix(1.0I, n, n) : nullspace(reduce(hcat, rows)')
    size(N, 2) == 0 && return nothing
    f0 = obj(nlp, xs)
    cands = [N[:, k] for k in 1:size(N, 2)]
    size(N, 2) > 1 && append!(cands,
        [normalize(N * randn(size(N, 2))) for _ in 1:8])
    for d in cands
        nd = normalize(d)
        insens = true; fmove = 0.0
        for t in TGRID
            x = xs .+ t .* nd
            all(nlp.meta.lvar .- 1e-12 .<= x .<= nlp.meta.uvar .+ 1e-12) || continue
            feas_norm(nlp, x) <= FEAS_INSENS || (insens = false; break)
            fmove = max(fmove, abs(obj(nlp, x) - f0))
        end
        insens && fmove >= F_MOVE && return nd
    end
    return nothing
end

# Observed outcomes (from pilot / conclusion / breadth / sweep data)
OBS = Dict(
    "product_redundant#q=1,a=1.0" => "certified (bounded y)",
    "product_redundant#q=2,a=1.0" => "PERMANENT collapse",
    "product_redundant#q=3,a=1.0" => "PERMANENT collapse",
    "e6_kkt_empty#h=x1^2"         => "collapse (Tier III)",
    "b_cubic_empty#h=x1^3"        => "collapse (Tier III)",
    "b_sqmanifold#h=(x1+x2^2)^2"  => "collapse (Tier III)",
    "c37_kkt_empty_nonvanish#x1=0;x1-x2^2=0" => "collapse (Tier III)",
    "e5_eq_redundant_ineq#h:x1=0;g:-x1<=0"   => "TRANSIENT (27k it) then certified",
)

open(joinpath(@__DIR__, "..", "..", "results", "degenerate",
              "orphan_criterion.md"), "w") do io
    println(io, "# Orphaned-direction criterion at x\\*, all 37 instances\n")
    println(io, "Trap prediction: orphaned direction AND zero healthy rows.")
    println(io, "Tier III collapses regardless (Corollary 1).\n")
    println(io, "| instance | healthy rows | dying rows | orphaned dir | trap predicted | observed |")
    println(io, "|---|---|---|---|---|---|")
    for fam in REG
        nlp = fam.build(copy(fam.starts[1]))
        rows, nact, ndying = healthy_rows(nlp, fam.xstar)
        d = orphaned_direction(nlp, fam.xstar, rows)
        orphan = d !== nothing
        trap = orphan && isempty(rows)
        key = fam.name * "#" * fam.params
        obs = get(OBS, key, "certified (bounded y)")
        ds = orphan ? "yes " * string(round.(d, digits = 2)) : "no"
        @printf(io, "| %s(%s) | %d | %d | %s | %s | %s |\n",
                fam.name, fam.params, length(rows), ndying, ds,
                trap ? "**TRAP**" : "no", obs)
        @printf("%-28s healthy=%d dying=%d orphan=%-3s trap=%s obs=%s\n",
                fam.name * "(" * fam.params * ")", length(rows), ndying,
                orphan ? "yes" : "no", trap ? "TRAP" : "no", obs)
    end
end
println("ORPHAN-CRITERION-DONE")
