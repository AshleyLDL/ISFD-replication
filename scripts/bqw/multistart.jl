# Start-independence check: random strictly feasible starts for P1/P2.
# The qualitative conclusions must not depend on the (hand-picked) x0.
#   Run:  julia --project=scripts scripts/bqw/multistart.jl

using LinearAlgebra, Printf, Random
include(joinpath(@__DIR__, "problems.jl"))
include(joinpath(@__DIR__, "bqw.jl"))
using ISMFD, JuMP, Ipopt

# sample strictly feasible points (interval shrunk 10% each side)
function sample_start(rng, name)
    if name == "P1"
        x2 = 1.0 + 2.0 * rand(rng)               # x2 in [1,3]
        x3 = 0.6 * rand(rng) - 0.3               # x3 in [-0.3,0.3]
        lo, hi = -x2^5, -5x3^2
        x1 = lo + (0.1 + 0.8 * rand(rng)) * (hi - lo)
        return [x1, x2, x3]
    else
        x2 = 1.05 + 0.95 * rand(rng)             # x2 in [1.05,2]
        lo, hi = -x2^5, -x2^2
        x1 = lo + (0.1 + 0.8 * rand(rng)) * (hi - lo)
        return [x1, x2, 0.0]
    end
end

function run_ipopt(p; perturb)
    m, xv = jump_model(p)
    set_optimizer(m, Ipopt.Optimizer); set_silent(m)
    set_optimizer_attribute(m, "tol", 1e-8)
    set_optimizer_attribute(m, "acceptable_iter", 99999)
    perturb || set_optimizer_attribute(m, "bound_relax_factor", 0.0)
    optimize!(m)
    inner = unsafe_backend(m).inner
    return value.(xv), termination_status(m), norm(inner.mult_g, Inf)
end

rng = MersenneTwister(2026)
for base in (P1, P2), trial in 1:5
    x0 = sample_start(rng, base.name)
    @assert maximum(base.fI(x0)) < 0
    p = RawProblem(base.name, base.f0, base.g0, base.fI, base.JI, x0, base.xstar)

    b = bqw_solve(p; max_iter = 1000)
    hb = b.history[end]

    nlp = adnlp(p)
    s = ISMFDSolver(nlp; verbose=false, print_iter_details=false,
        max_iter=1000, ε=1e-8, termination=:kkt,
        subproblem_solver=ClarabelSolver(), restoration_solver=ProxLinearSolver(),
        M_lower=1e-6, β=1e-3, θ=1000.0, κ=1e-1)
    r = solve!(s)
    hi = r.history[end]
    yi = hi.lambda0_bar > 1e-14 ? maximum(abs, hi.lambdaI_bar ./ hi.lambda0_bar) : Inf

    xI, stI, yI = run_ipopt(p; perturb = false)

    @printf("%s #%d x0=(%6.2f,%5.2f,%5.2f) | BQW x2=%9.3g tau=%8.2e y=%8.3g %s | ISMFD x2=%9.3g tau=%8.2e y=%8.3g %s | Ipopt x=(%6.3g,%9.3g) y=%8.3g %s\n",
            p.name, trial, x0..., b.x[2], hb.u0, hb.ykkt, b.status,
            r.x[2], hi.lambda0_bar, yi, r.status,
            xI[1], xI[2], yI, stI)
end
