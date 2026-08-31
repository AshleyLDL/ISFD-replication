# A-posteriori check of LCPG stepsize constants: ARPACK L_i (the routine of [Boob2025],
# tol=1e-3, |largest-magnitude Ritz value|) vs exact spectral norm from a dense
# symmetric eigendecomposition, over ALL 550 matrices of one frozen QCQP
# instance set (2 variants x 5 sizes x 5 seeds x 11 matrices).
# ISMFD_LMAX_SET=paper checks the paper-text instances (pcvx/pncvx) ->
# lmax_check_paper.csv; unset or "code" checks the code-setting instances
# (cvx/ncvx, the generator of [Boob2025]) -> lmax_check_code.csv.
using LinearAlgebra, SparseArrays, Arpack, MAT, Printf

instset = get(ENV, "ISMFD_LMAX_SET", "code")
sets = instset == "paper" ?
    (("pcvx", "instances_paper_cvx"), ("pncvx", "instances_paper_ncvx")) :
    (("cvx", "instances_boob"), ("ncvx", "instances_boob_ncvx"))
root = joinpath(@__DIR__, "..", "..", "data", "qcqp_instances")
csv  = joinpath(@__DIR__, "..", "..", "results", "qcqp", "lmax_check_$(instset).csv")

open(csv, "w") do out
    println(out, "setting,n,k,i,L_arpack,L_exact,relgap")
    for (setting, dir) in sets
        for n in (500, 1000, 2000, 3000, 4000), k in 0:4
            vars = matread(joinpath(root, dir, "inst_n$(n)_k$(k).mat"))
            mm = Int(vars["m"])
            worst = 0.0
            for i in 0:mm
                Q = sparse(vars["Q$(i)"])
                La = try
                    abs(Arpack.eigs(Q; nev = 1, which = :LM, tol = 1e-3)[1][1])
                catch
                    NaN
                end
                ev = eigvals(Symmetric(Matrix(Q)))
                Lx = max(abs(ev[1]), abs(ev[end]))
                rg = (La - Lx) / Lx
                worst = max(worst, abs(rg))
                @printf(out, "%s,%d,%d,%d,%.12e,%.12e,%.3e\n", setting, n, k, i, La, Lx, rg)
            end
            flush(out)
            @printf("%s n=%d k=%d  max|relgap|=%.2e\n", setting, n, k, worst)
            flush(stdout)
        end
    end
end
println("LMAX-CHECK-DONE")
