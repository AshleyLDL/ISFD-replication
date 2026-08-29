# Preregistered stress test of the pilot's conclusion (C1/C2/C3).
#
#   julia --project=scripts scripts/degenerate/conclusion_test.jl
#
# For each probe instance the PREDICTION below was fixed before running.
# The script then (i) verifies the instance's multiplier-set geometry with
# the validation LPs, (ii) runs ISMFD / IPOPT / IPOPT_brf0 through the
# unmodified harness at tol = 1e-6, and (iii) writes a
# prediction-vs-outcome report.

using Printf

include(joinpath(@__DIR__, "families.jl"))
include(joinpath(@__DIR__, "harness.jl"))
include(joinpath(@__DIR__, "validation.jl"))
include(joinpath(@__DIR__, "extra_families.jl"))

const CT_OUT = joinpath(@__DIR__, "..", "..", "results", "degenerate",
                        "conclusion_test")
const CT_TRAJ = joinpath(CT_OUT, "traj")
mkpath(CT_TRAJ)

BOUND_OK   = 1e2    # ||y|| below this counts as a bounded certificate
BOUND_BLOW = 1e4    # above this counts as blow-up (between: gray, flagged)

# Preregistered predictions: (set_unbounded, ismfd_bounded, ipopt_bounded)
#   set_unbounded : recession direction exists at x*        (C1 instrument)
#   ismfd_bounded : ISMFD returns ||lambda/lambda0|| <= 1e2 (C2/C3)
#   ipopt_bounded : IPOPT (default) returns mult <= 1e2     (refined C2)
PRED = Dict(
    "e1_rotated_opposing"  => (true,  true,  false),  # emergent (empty interior)
    "e2_threefold"         => (true,  true,  false),  # emergent, 3-term
    "e3_extreme_scale"     => (true,  true,  true),   # constant eq degeneracy
    "e4_tangent_spheres"   => (true,  true,  false),  # emergent, R^3
    "e5_eq_redundant_ineq" => (true,  true,  false),  # constant BUT barrier slack==0
    "e6_kkt_empty"         => (true,  false, false),  # KKT set EMPTY: nobody can
    "e7_partial_vanishing" => (true,  true,  false),  # healthy row covers grad f
    "e8_control_bounded"   => (false, true,  true),   # MFCQ holds: negative control
)

signs = (ismfd = 1.0, ipopt = 1.0)   # calibrated in the pilot (both +1)

rows = String[]
open(joinpath(CT_OUT, "runs.csv"), "w") do io
    write(io, RUNS_HDR)
    for fam in EXTRA_FAMILIES()
        nlp = fam.build(copy(fam.starts[1]))
        rec = unbounded_mult_direction(nlp, fam.xstar)
        t   = mfcq_lp(nlp, fam.xstar)
        set_unb = rec > 1e-6
        outs = Dict{String,Any}()
        for (label, go) in [
            ("ISMFD",      () -> run_ismfd(fam.build(copy(fam.starts[1])), 1e-6, signs.ismfd)),
            ("IPOPT",      () -> run_ipopt(fam.build(copy(fam.starts[1])), 1e-6, signs.ipopt; brf0=false, lm=false)),
            ("IPOPT_brf0", () -> run_ipopt(fam.build(copy(fam.starts[1])), 1e-6, signs.ipopt; brf0=true,  lm=false))]
            out = go()
            outs[label] = out
            rid = replace(join([fam.name, label, "1e-06"], "_"), "," => "-", "=" => "")
            println(io, runs_csv_row(rid, fam, 1, label, 1e-6, out))
            write_traj(joinpath(CT_TRAJ, rid * ".csv"), out.rows)
        end
        ism = outs["ISMFD"]; ipo = outs["IPOPT"]
        ism_y = ism.rows[end].kkt_rescaled_norm
        ipo_y = max(ipo.rows[end].cons_mult_norm, ipo.rows[end].bound_mult_norm)
        p = PRED[fam.name]
        verdict(v, pred) = (v ? "bounded" : "BLOWS") *
                           ((v == pred) ? " = pred ✓" : " ≠ pred ✗")
        push!(rows, @sprintf("| %s | rec-LP %.1e → %s%s | %.2e (λ̄0=%.3f) %s | %.2e %s |",
            fam.name, rec,
            set_unb ? "unbounded" : "bounded",
            (set_unb == p[1]) ? " ✓" : " ✗",
            ism_y, ism.lambda0_terminal, verdict(ism_y <= BOUND_OK, p[2]),
            ipo_y, verdict(ipo_y <= BOUND_OK, p[3])))
        @printf("%-22s recLP=%.1e  ISMFD ‖y‖=%.2e λ̄0=%.3f (%s)  IPOPT ‖y‖=%.2e (%s)\n",
                fam.name, rec, ism_y, ism.lambda0_terminal, ism.status,
                ipo_y, ipo.status)
    end
end

open(joinpath(CT_OUT, "report.md"), "w") do io
    println(io, "# Conclusion stress test -- prediction vs outcome\n")
    println(io, "Preregistered predictions in `conclusion_test.jl` (PRED); ")
    println(io, "bounded means ‖y‖ ≤ $(BOUND_OK), blow-up means ≥ $(BOUND_BLOW).\n")
    println(io, "| instance | multiplier set (C1) | ISMFD (C2/C3) | IPOPT |")
    println(io, "|---|---|---|---|")
    foreach(l -> println(io, l), rows)
end
println("CONCLUSION-TEST-DONE -> $(abspath(CT_OUT))")
