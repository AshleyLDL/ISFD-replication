# QCQP comparison with LCPG (paper: Tables "Convex QCQP comparison" and
# "Nonconvex QCQP comparison"). Runs one instance cell: both ISMFD and LCPG
# on the same Boob-style instance with the shared KKT residual, and writes a
# per-cell CSV. Instances are the .mat files under data/qcqp_instances/
# (generated following Boob, Deng and Lan, Section 8.1; see data/README.md).
#
# Usage: julia --project=scripts scripts/qcqp/run_qcqp.jl SETTING N SEED OUTFILE [MAXIT]
#        SETTING in {cvx, ncvx, pcvx, pncvx}; N in {500,...,4000}; SEED in 1..5
#        (pcvx/pncvx = paper-text instance settings, see below)
#        MAXIT (optional, default 1000) caps BOTH solvers; used by the
#        cap-5000 budget-sensitivity probe.
include(joinpath(@__DIR__, "qcqp_lib.jl"))
using MAT, Printf

function main()
    setting = ARGS[1]
    n       = parse(Int, ARGS[2])
    seed    = parse(Int, ARGS[3])
    outfile = ARGS[4]
    maxit   = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 1000
    # pcvx/pncvx = the PAPER tables: instances generated per the TEXT of
    # Boob et al. Sec. 8.1 (m=10 both variants, D ~ U[0,100]) by
    # scripts/qcqp/dump_paper_exact_instances.py in this repo.
    # cvx/ncvx = companion instances from the authors' released generator.
    dirs = Dict("cvx"   => "instances_boob",
                "ncvx"  => "instances_boob_ncvx",
                "pcvx"  => "instances_paper_cvx",
                "pncvx" => "instances_paper_ncvx")
    haskey(dirs, setting) || error("unknown setting $(setting); use cvx|ncvx|pcvx|pncvx")
    matdir = joinpath(@__DIR__, "..", "..", "data", "qcqp_instances", dirs[setting])
    vars = matread(joinpath(matdir, "inst_n$(n)_k$(seed-1).mat"))
    mm = Int(vars["m"])
    Q = [vars["Q$(i)"] for i in 0:mm]
    bmat = vars["b"]; b = [vec(bmat[i+1, :]) for i in 0:mm]
    c = vec(vars["c"])
    α = 1.0

    res = run_cell(Q, b, c, α; ε=1e-4, ismfd_maxit=maxit, lcpg_maxit=maxit)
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
