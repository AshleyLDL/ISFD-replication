# Ipopt on the 60 stable-core instances, under the same conditions as the
# full60 ISMFD campaign: same frozen instances, same frozen start, same
# tolerance 1e-6. Two arms: Ipopt default and bound_relax_factor = 0.
# The 300-iteration Ipopt cap matches the pilot/breadth harness; the run
# reports whether it was ever active.
#
#   julia --project=scripts scripts/degenerate/stable_core_ipopt.jl
#
# Writes results/degenerate/stable_core/full60/ipopt_runs.csv.
include(joinpath(@__DIR__, "harness.jl"))
include(joinpath(@__DIR__, "stable_core_families.jl"))
using Printf

const OUT = joinpath(@__DIR__, "..", "..", "results", "degenerate",
                     "stable_core", "full60", "ipopt_runs.csv")
const TOL = 1e-6

open(OUT, "w") do io
    write(io, RUNS_HDR)
    capped = String[]
    for t in ALL_STABLE_CORE()
        for (label, brf0) in (("IPOPT", false), ("IPOPT_brf0", true))
            nlp = t.build(copy(t.starts[1]))
            out = try
                run_ipopt(nlp, TOL, 1.0; brf0 = brf0, lm = false)
            catch e
                (rows = NamedTuple[], status = "REJECTED: " * sprint(showerror, e)[1:min(end,60)],
                 iters = -1, time = 0.0, lambda0_terminal = NaN, lambda0_min = NaN)
            end
            if isempty(out.rows)
                println(io, join([t.id * "_" * label, t.name,
                    replace(t.params, "," => ";"), 1, label, fmt(TOL),
                    out.status, out.iters, "0.00"], ","))
                @printf("%-14s %-11s %s\n", t.id, label, out.status)
            else
                println(io, runs_csv_row(t.id * "_" * label, t, 1, label, TOL, out))
                out.iters >= IPOPT_MAX_ITER && push!(capped, t.id * "/" * label)
                last = out.rows[end]
                @printf("%-14s %-11s status=%-22s iters=%-4d ||y||=%.3e ||z||=%.3e\n",
                        t.id, label, out.status, out.iters,
                        last.cons_mult_norm, last.bound_mult_norm)
            end
            flush(io)
        end
    end
    println(isempty(capped) ? "IPOPT cap (300) never active." :
            "IPOPT cap (300) ACTIVE on: " * join(capped, " "))
end
println("STABLE-CORE-IPOPT-DONE -> ", abspath(OUT))
