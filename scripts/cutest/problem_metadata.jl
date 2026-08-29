# Structural metadata of the 344 benchmark problems, in the solver's own
# constraint convention (see split_constraint_values in src/solver.jl):
#
#   equality row      lcon_i == ucon_i          -> one cE row
#   one-sided range   exactly one bound finite  -> one cI row
#   two-sided range   both bounds finite, lcon < ucon -> TWO cI rows
#
# so `n_cI` is the number of inequality rows the solver actually forms, not the
# number of CUTEst constraint indices. Bounds are counted the same way: each
# finite lvar/uvar entry is one bound.
#
# `infeas_x0` is the initial infeasibility ||[cI_+(x0); cE(x0)]||_2 at the
# problem's own starting point -- the quantity an infeasible-start method has to
# remove, and 0 exactly when x0 is already feasible.
#
# Usage: julia --project=scripts scripts/cutest/problem_metadata.jl [OUTFILE]
using CUTEst, NLPModels, Printf, LinearAlgebra

const LIST = joinpath(@__DIR__, "..", "..", "data", "tasks_cutest_344.txt")
outfile = length(ARGS) >= 1 ? ARGS[1] :
          joinpath(@__DIR__, "..", "..", "data", "cutest_problems.csv")

names = filter(!isempty, strip.(readlines(LIST)))
open(outfile, "w") do io
    println(io, "problem,n,n_cI,n_cE,n_bounds,has_bounds,free_vars,fixed_vars,infeas_x0,x0_feasible")
    for name in names
        nlp = nothing
        try
            nlp = CUTEstModel{Float64}(name; decode = false)
            m = nlp.meta
            n_cE = 0; n_cI = 0
            for i in 1:m.ncon
                if m.lcon[i] == m.ucon[i]
                    n_cE += 1
                else
                    isfinite(m.ucon[i]) && (n_cI += 1)
                    isfinite(m.lcon[i]) && (n_cI += 1)
                end
            end
            nb = count(isfinite, m.lvar) + count(isfinite, m.uvar)
            fixed = count(i -> m.lvar[i] == m.uvar[i], 1:m.nvar)
            free = count(i -> !isfinite(m.lvar[i]) && !isfinite(m.uvar[i]), 1:m.nvar)

            # initial infeasibility in the solver's convention
            inf0 = 0.0
            if m.ncon > 0
                c = cons(nlp, m.x0)
                s = 0.0
                for i in 1:m.ncon
                    if m.lcon[i] == m.ucon[i]
                        s += (c[i] - m.ucon[i])^2
                    else
                        isfinite(m.ucon[i]) && (s += max(c[i] - m.ucon[i], 0.0)^2)
                        isfinite(m.lcon[i]) && (s += max(m.lcon[i] - c[i], 0.0)^2)
                    end
                end
                inf0 = sqrt(s)
            end
            @printf(io, "%s,%d,%d,%d,%d,%s,%d,%d,%.6e,%s\n",
                name, m.nvar, n_cI, n_cE, nb, nb > 0, free, fixed,
                inf0, inf0 <= 1e-8)
            @printf("%-12s n=%-6d cI=%-5d cE=%-5d bounds=%-6d infeas(x0)=%.2e\n",
                    name, m.nvar, n_cI, n_cE, nb, inf0)
        catch e
            @printf(io, "%s,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN\n", name)
            println("ERROR $name: $e")
        finally
            nlp !== nothing && finalize(nlp)
        end
    end
end
println("\nwrote ", abspath(outfile))
