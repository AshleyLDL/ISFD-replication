# Run ISFD and LCPG on one QCQP instance with a stopping rule of your choice.
#
#   julia --project=scripts scripts/qcqp/custom_stopping_example.jl [SETTING N SEED]
#
# Defaults: SETTING = pcvx, N = 500, SEED = 1. The script runs both methods
# twice, once with the paper's stopping rule and once with the rule `my_rule`
# below, and prints both results. Nothing is written to results/.
#
# A rule is a function of one argument `st`, a NamedTuple that both methods
# fill in after every iteration (see `run_cell` in qcqp_lib.jl and
# scripts/qcqp/README.md). It returns `true` to stop. Some alternatives:
#
#   st -> st.kkt <= 1e-6 && st.feas <= 1e-5          tighter residual (neither method reaches it
#                                                    within 1000 iterations on pcvx n = 500, seed 1)
#   st -> st.native_stop || st.iter >= 200           the paper's rule, at most 200 iterations
#   st -> st.method == "LCPG" ? st.boob_resi <= 1e-4 : st.native_stop
#                                                    LCPG stops on its native rule of [Boob2025]
include(joinpath(@__DIR__, "qcqp_lib.jl"))
using MAT, Printf

my_rule = st -> st.kkt <= 1e-3 && st.feas <= 1e-5    # looser residual

setting = length(ARGS) >= 1 ? ARGS[1] : "pcvx"
n       = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 500
seed    = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 1
dirs = Dict("cvx" => "instances_boob", "ncvx" => "instances_boob_ncvx",
            "pcvx" => "instances_paper_cvx", "pncvx" => "instances_paper_ncvx")
vars = matread(joinpath(@__DIR__, "..", "..", "data", "qcqp_instances", dirs[setting], "inst_n$(n)_k$(seed-1).mat"))
m = Int(vars["m"])
Q = [vars["Q$(i)"] for i in 0:m]
b = [vec(vars["b"][i+1, :]) for i in 0:m]
c = vec(vars["c"])

@printf("%s, n = %d, seed %d\n", setting, n, seed)
@printf("%-13s %-6s %6s %12s %10s %10s %8s  %s\n", "rule", "method", "iters", "obj", "r_fp", "||c+||", "time", "stop")
for (name, rule) in (("paper", nothing), ("my_rule", my_rule))
    res = run_cell(Q, b, c, 1.0; stop_callback = rule)
    for (meth, r, stop) in (("ISFD", res.isfd, res.isfd.status), ("LCPG", res.lcpg, res.lcpg.stop))
        @printf("%-13s %-6s %6d %12.6f %10.2e %10.2e %7.1fs  %s\n", name, meth, r.iters, r.obj, r.kkt, r.feas, r.time, stop)
    end
end
