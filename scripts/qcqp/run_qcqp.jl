# One cell of the paper's QCQP table: ISFD and LCPG on one instance, written as a two-row CSV.
#
# Usage: julia --project=scripts scripts/qcqp/run_qcqp.jl SETTING N SEED OUTFILE [MAXIT]
#        SETTING is pcvx (convex) or pncvx (nonconvex), N in {500,...,4000}, SEED in 1..5,
#        MAXIT (optional, default 1000) caps both methods.
# Instances are read from data/qcqp_instances (see data/README.md).
include(joinpath(@__DIR__, "qcqp_lib.jl"))
using MAT, Printf

function main()
    setting = ARGS[1]
    n       = parse(Int, ARGS[2])
    seed    = parse(Int, ARGS[3])
    outfile = ARGS[4]
    maxit   = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 1000
    dirs = Dict("pcvx"  => "instances_paper_cvx",
                "pncvx" => "instances_paper_ncvx")
    haskey(dirs, setting) || error("unknown setting $(setting), use pcvx or pncvx")
    matdir = joinpath(@__DIR__, "..", "..", "data", "qcqp_instances", dirs[setting])
    vars = matread(joinpath(matdir, "inst_n$(n)_k$(seed-1).mat"))
    mm = Int(vars["m"])
    Q = [vars["Q$(i)"] for i in 0:mm]
    bmat = vars["b"]; b = [vec(bmat[i+1, :]) for i in 0:mm]
    c = vec(vars["c"])
    α = 1.0

    res = run_cell(Q, b, c, α; ε=1e-4, isfd_maxit=maxit, lcpg_maxit=maxit)
    open(outfile, "w") do io
        println(io, "setting,n,seed,method,obj,kkt,iters,time,certified")
        for (m, r) in (("ISFD", res.isfd), ("LCPG", res.lcpg))
            @printf(io, "%s,%d,%d,%s,%.10e,%.6e,%d,%.1f,%s\n",
                setting, n, seed, m, r.obj, r.kkt, r.iters, r.time,
                r.kkt <= 1e-4)
        end
    end
    println("DONE $setting n=$n seed=$seed")
end
main()
