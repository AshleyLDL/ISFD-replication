# Minimal pilot for the degenerate-multiplier experiment.
#
#   julia --project=scripts scripts/degenerate/pilot.jl
#
# Produces results/degenerate/pilot/{runs.csv, traj/*.csv,
# validation_report.md}. Plots come from scripts/degenerate/plots.py.
# This is the pilot ONLY - the full parameter sweep is a separate,
# deliberately unimplemented step.

using Printf

include(joinpath(@__DIR__, "families.jl"))
include(joinpath(@__DIR__, "harness.jl"))
include(joinpath(@__DIR__, "validation.jl"))

const OUTDIR  = joinpath(@__DIR__, "..", "..", "results", "degenerate", "pilot")
const TRAJDIR = joinpath(OUTDIR, "traj")
mkpath(TRAJDIR)

# ------------------------------------------------------------ validation
println("== validation ==")
npass, nfail = run_validation(joinpath(OUTDIR, "validation_report.md"))
println("validation: $npass passed, $nfail failed -> validation_report.md")

# ------------------------------------------------------------ pilot grid
PILOT = [
    product_redundant(1, 1.0),
    product_redundant(2, 1.0),
    product_redundant(3, 1.0),
    opposing_inequalities(4),
    tangent_circles(1.0, 1.0),
    water_network(1.0, 1.852),
    water_network(1.0, 2.0),        # smooth control
    redundant_equalities(3, :ones),
]
TOLS = [1e-4, 1e-6]

println("== solver-sign calibration ==")
signs = (ismfd = calibrate_ismfd_sign(), ipopt = calibrate_ipopt_sign())
println("multiplier sign: ISMFD $(signs.ismfd > 0 ? "+" : "-")1, " *
        "IPOPT $(signs.ipopt > 0 ? "+" : "-")1  (convention L = f + y'c)")

println("== pilot runs ==")
open(joinpath(OUTDIR, "runs.csv"), "w") do io
    write(io, RUNS_HDR)
    for fam in PILOT, (si, x0) in enumerate(fam.starts), tol in TOLS
        @printf("%s(%s)  start %d  tol %.0e\n", fam.name, fam.params, si, tol)
        run_cell!(io, TRAJDIR, fam, si, x0, tol, signs)
        flush(io)
    end
end
println("PILOT-DONE -> $(abspath(OUTDIR))")
