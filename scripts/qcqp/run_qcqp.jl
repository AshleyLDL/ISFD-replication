# QCQP comparison with LCPG (paper: Tables "Convex QCQP comparison" and
# "Nonconvex QCQP comparison"). Runs one instance cell: both ISMFD and LCPG
# on the same Boob-style instance with the shared KKT residual, and writes a
# per-cell CSV. Instances are the .mat files under data/qcqp_instances/
# (generated following Boob, Deng and Lan, Section 8.1; see data/README.md).
#
# Usage: julia --project=scripts scripts/qcqp/run_qcqp.jl SETTING N SEED OUTFILE
#        SETTING in {cvx, ncvx}; N in {500,1000,2000,3000,4000}; SEED in 1..5
include(joinpath(@__DIR__, "qcqp_lib.jl"))
using MAT, Printf

function main()
    setting = ARGS[1]
    n       = parse(Int, ARGS[2])
    seed    = parse(Int, ARGS[3])
    outfile = ARGS[4]
    matdir = joinpath(@__DIR__, "..", "..", "data",
                      setting == "cvx" ? "qcqp_instances/instances_boob" :
                                         "qcqp_instances/instances_boob_ncvx")
    vars = matread(joinpath(matdir, "inst_n$(n)_k$(seed-1).mat"))
    mm = Int(vars["m"])
    Q = [vars["Q$(i)"] for i in 0:mm]
    bmat = vars["b"]; b = [vec(bmat[i+1, :]) for i in 0:mm]
    c = vec(vars["c"])
    α = 1.0

    res = run_cell(Q, b, c, α; ε=1e-4, ismfd_maxit=1000, lcpg_maxit=1000)
    open(outfile, "w") do io
        println(io, "setting,n,seed,method,obj,kkt,iters,time,certified")
        for (m, r) in (("ISMFD", res.ismfd), ("LCPG", res.lcpg))
            @printf(io, "%s,%d,%d,%s,%.10e,%.6e,%d,%.1f,%s\n",
                setting, n, seed, m, r.obj, r.kkt, r.iters, r.time,
                r.kkt <= 1e-4)
        end
    end
    println("DONE $setting n=$n seed=$seed")
end
main()
