# LCPG at the tightened subproblem tolerance (paper: the same-tolerance LCPG
# comparison rows). `run_qcqp.jl` runs LCPG with Clarabel's default subproblem
# tolerance (~1e-8); ISMFD solves its own subproblems at 1e-10, so a like-for-
# like comparison needs LCPG's subproblem tolerance set to 1e-10 as well. This
# driver runs exactly that and writes one cell per instance.
#
# Usage: julia --project=. scripts/qcqp/run_qcqp_subtol.jl SETTING N SEED OUTFILE [SUBTOL]
#        SETTING in {cvx, ncvx}; N in {500,1000,2000,3000,4000}; SEED in 1..5
include(joinpath(@__DIR__, "qcqp_lib.jl"))
using MAT, Printf

function main()
    setting = ARGS[1]
    n       = parse(Int, ARGS[2])
    seed    = parse(Int, ARGS[3])
    outfile = ARGS[4]
    subtol  = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : 1e-10
    matdir = joinpath(@__DIR__, "..", "..", "data",
                      setting == "cvx" ? "qcqp_instances/instances_boob" :
                                         "qcqp_instances/instances_boob_ncvx")
    vars = matread(joinpath(matdir, "inst_n$(n)_k$(seed-1).mat"))
    mm = Int(vars["m"])
    Q = [vars["Q$(i)"] for i in 0:mm]
    bmat = vars["b"]; b = [vec(bmat[i+1, :]) for i in 0:mm]
    c = vec(vars["c"])
    α = 1.0

    t = @elapsed lc = lcpg_clarabel(Q, b, c, α; max_iter=1000, ε=1e-4, subtol=subtol)
    res = shared_residual(Q, b, c, α, lc.x, lc.λ)
    open(outfile, "w") do io
        println(io, "setting,n,m,seed,method,subtol,obj,kkt,R1,comp,feas,iters,grad,time,tbuild,tsolve,status,iters_rel,nat_obj,nat_kkt")
        println(io, join(string.((setting, n, mm, seed, "LCPG", subtol,
            qcqp_obj(Q, b, c, lc.x, α), res.kkt, res.R1, res.comp, res.feas,
            lc.iters, lc.ngrad, t, lc.tbuild, lc.tsolve, lc.stop, lc.iters_rel,
            lc.nat_obj, lc.nat_kkt)), ","))
    end
    println("DONE subtol $setting n=$n seed=$seed iters=$(lc.iters) kkt=$(res.kkt)")
end
main()
