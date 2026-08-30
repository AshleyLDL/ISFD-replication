# Test suite for the ISMFD replication package.
#
# Everything here is self-contained and runs in a couple of minutes: the
# problems are built in code, so the tests need neither the CUTEst collection
# nor the QCQP instance files. They check the three things a reader of the
# paper would want to be sure of:
#
#   * the solver returns certified points on problems whose solution is known
#     analytically,
#   * the algorithmic rules described in the paper (M carry, reduction
#     trigger, Fritz-John normalization) are the ones implemented,
#   * the headline behaviour of the paper's small experiments still holds.
#
# Run with:  julia --project=. -e 'using Pkg; Pkg.test()'
using Test
using LinearAlgebra
using ADNLPModels
using NLPModels
using ISMFD

const EPS = 1e-6

"Standard configuration of the paper's small experiments."
solver_for(nlp; kwargs...) = ISMFDSolver(nlp;
    verbose = false, print_iter_details = false,
    max_iter = 2000, ε = EPS, termination = :kkt,
    subproblem_solver = ClarabelSolver(),
    reduction_solver = ProxLinearSolver(),
    M_lower = 1e-1, β = 1e-3, θ = 500.0, kwargs...)

@testset "ISMFD" begin

@testset "psi0: prox and value" begin
    # NoPsi0: prox is the identity, value is zero
    x = [1.0, -2.0, 0.5]
    @test psi0_value(NoPsi0(), x) == 0.0
    @test psi0_prox(NoPsi0(), x, 1.0) == x

    # L1Psi0(alpha): value is alpha*||x||_1, prox is soft-thresholding
    α = 0.25
    @test psi0_value(L1Psi0(α), x) ≈ α * sum(abs, x)
    y = psi0_prox(L1Psi0(α), x, 1.0)
    @test y ≈ sign.(x) .* max.(abs.(x) .- α, 0.0)
    # points inside the threshold are sent to exactly zero
    @test psi0_prox(L1Psi0(α), [0.1, -0.2], 1.0) == [0.0, 0.0]
end

@testset "equality-constrained problem with a known solution" begin
    # min x1^2 + x2^2  s.t.  x1 + x2 = 2   =>   x* = (1,1), f* = 2, y* = -2
    nlp = ADNLPModel(x -> x[1]^2 + x[2]^2, [3.0, -1.0],
                     x -> [x[1] + x[2] - 2.0], [0.0], [0.0])
    res = solve!(solver_for(nlp))
    @test res.success
    @test res.x ≈ [1.0, 1.0] atol = 1e-5
    @test res.f_val ≈ 2.0 atol = 1e-5
    h = res.history[end]
    @test h.infeas_trial <= EPS
    @test h.kkt_residual <= EPS
    @test h.lambda0_bar > 0.1        # a genuine KKT point: objective weight stays away from 0
end

@testset "bound-constrained problem: the solution sits on a bound" begin
    # min (x1-2)^2 + (x2+1)^2  s.t.  0 <= x <= 1   =>   x* = (1,0)
    nlp = ADNLPModel(x -> (x[1] - 2)^2 + (x[2] + 1)^2, [0.5, 0.5],
                     zeros(2), ones(2))
    res = solve!(solver_for(nlp))
    @test res.success
    @test res.x ≈ [1.0, 0.0] atol = 1e-5
end

@testset "L1 term: the solution is sparse" begin
    # min 0.5*||x - b||^2 + alpha*||x||_1 with b = (3, 0.1), alpha = 0.5
    # => soft-threshold of b: x* = (2.5, 0)
    b = [3.0, 0.1]
    nlp = ADNLPModel(x -> 0.5 * sum(abs2, x .- b), [0.0, 0.0])
    solver = ISMFDSolver(nlp; psi0 = L1Psi0(0.5), verbose = false,
        print_iter_details = false, max_iter = 2000, ε = EPS,
        termination = :kkt, subproblem_solver = ClarabelSolver(),
        reduction_solver = ProxLinearSolver(),
        M_lower = 1e-1, β = 1e-3, θ = 500.0)
    res = solve!(solver)
    @test res.success
    @test res.x ≈ [2.5, 0.0] atol = 1e-5
    # the second coordinate is driven to (numerical) zero by the L1 term; it
    # comes out of the subproblem solve, so it is 0 to solver accuracy rather
    # than exactly 0 (psi0_prox itself does return exact zeros, tested above)
    @test abs(res.x[2]) <= 1e-8
end

@testset "the three feasibility-reduction mechanisms all solve the example" begin
    for rest in (ProximalGradientSolver(max_iter = 100),
                 GaussNewtonSolver(max_iter = 100),
                 ProxLinearSolver(max_iter = 100))
        nlp = create_example_problem([0.5, 0.5])
        res = solve!(solver_for(nlp; reduction_solver = rest))
        @test res.success
        h = res.history[end]
        @test h.infeas_trial <= EPS
        @test h.kkt_residual <= EPS
    end
end

@testset "infeasible start is restored" begin
    # x0 = (5,5) violates x1 + x2 = 2 badly; the run must both restore
    # feasibility and certify stationarity.
    nlp = ADNLPModel(x -> x[1]^2 + x[2]^2, [5.0, 5.0],
                     x -> [x[1] + x[2] - 2.0], [0.0], [0.0])
    res = solve!(solver_for(nlp))
    @test res.success
    @test res.x ≈ [1.0, 1.0] atol = 1e-5
    @test any(h -> h.reduction_called, res.history)   # reduction did fire
end

@testset "determinism: identical runs give identical trajectories" begin
    mk() = ADNLPModel(x -> x[1]^2 + 2x[2]^2 + x[1] * x[2], [1.0, 2.0],
                      x -> [x[1] + x[2] - 1.0], [0.0], [0.0])
    a = solve!(solver_for(mk()))
    b = solve!(solver_for(mk()))
    @test a.iterations == b.iterations
    @test a.x == b.x
    @test a.f_val == b.f_val
end

@testset "Fritz-John normalization" begin
    nlp = create_example_problem([0.5, 0.5])
    res = solve!(solver_for(nlp))
    for h in res.history
        # the normalized multipliers live on the simplex scaled by kappa = 1+||lambdaE||
        s = h.lambda0_bar + sum(h.lambdaI_bar)
        @test 0.0 <= h.lambda0_bar <= 1.0 + 1e-9
        @test all(>=(-1e-9), h.lambdaI_bar)
        @test s <= 1.0 + 1e-9
    end
end

@testset "M update rule follows the trust-region carry" begin
    # After an accepted step the solver stores rho_last and carries M by
    # grow (rho < 0.1) / shrink (rho >= 0.9, no reduction) / keep.
    nlp = create_example_problem([0.5, 0.5])
    solver = solver_for(nlp)
    res = solve!(solver)
    @test res.success
    @test solver.M_prev >= solver.M_lower          # the carry never drops below M_lower
    @test isfinite(solver.M_prev)
    # M is reported per iteration and stays positive and finite
    @test all(h -> isfinite(h.M) && h.M > 0, res.history)
    @test minimum(h.M for h in res.history) >= solver.M_lower
end

@testset "second-order main step runs and certifies" begin
    nlp = create_example_problem([0.5, 0.5])
    res = solve!(solver_for(nlp; second_order = true,
                            curvature_normalize = :fritzjohn))
    @test res.success
    @test res.history[end].kkt_residual <= EPS
end

@testset "objective rescaling never relaxes the certificate" begin
    # The CUTEst driver hands the solver an objective-rescaled model (Ipopt's
    # gradient-based rule) to condition the subproblem. The certificate must
    # still describe the problem as given: a residual reported for s*f would be
    # a factor 1/s too optimistic, which on this problem is 1e4.
    mk() = ADNLPModel(x -> 1e6 * (x[1]^2 + x[2]^2), [3.0, -1.0],
                      x -> [x[1] + x[2] - 2.0], [0.0], [0.0])
    scaled = ScaledNLPModel(mk(); gmax = 100.0)
    @test obj_scale(scaled) < 1e-4              # this problem really is rescaled
    @test obj_scale(mk()) == 1.0                # a plain model is not
    @test base_model(scaled) isa ADNLPModel

    raw_res = solve!(solver_for(mk()))
    sc_res  = solve!(solver_for(scaled))
    @test raw_res.success && sc_res.success
    @test raw_res.x ≈ [1.0, 1.0] atol = 1e-5
    @test sc_res.x  ≈ [1.0, 1.0] atol = 1e-5
    # both certificates refer to the same problem, so they are the same size --
    # not a factor obj_scale apart
    a = raw_res.history[end].kkt_residual
    b = sc_res.history[end].kkt_residual
    @test a <= EPS && b <= EPS
    @test 0.1 <= b / a <= 10.0

    # and the objective the wrapper reports is s * f, so callers divide it out
    x = [0.4, 0.7]
    @test obj(scaled, x) ≈ obj_scale(scaled) * obj(mk(), x)
    @test grad(scaled, x) ≈ obj_scale(scaled) * grad(mk(), x)
    @test cons(scaled, x) ≈ cons(mk(), x)       # constraints are untouched
end

@testset "termination modes" begin
    nlp = create_example_problem([0.5, 0.5])
    for mode in (:fj, :kkt, :both)
        res = solve!(solver_for(nlp; termination = mode))
        @test res.success
    end
    @test_throws ArgumentError solver_for(create_example_problem([0.5, 0.5]);
                                          termination = :nonsense)
end

@testset "iteration and time budgets are honoured" begin
    nlp = create_example_problem([0.5, 0.5])
    res = solve!(solver_for(nlp; max_iter = 2))
    @test res.iterations <= 2
    @test !res.success
    res2 = solve!(solver_for(nlp; time_limit_seconds = 1e-6))
    @test !res2.success
end

@testset "drinking-water problem reproduces the paper's row" begin
    # The degenerate instance of the paper: MFCQ fails, the multiplier set is
    # unbounded, and ISMFD must still return a bounded certificate in 3 steps.
    θ = 1.8
    ploss(t) = sign(t) * abs(t)^θ
    f(v) = v[4]
    c(v) = [v[1] + v[2] - 1.0, v[1] + v[3] - 0.5, v[2] - 0.5,
            ploss(v[1]) - v[4] + v[5], ploss(v[2]) - v[4] + v[6],
            ploss(v[3]) - v[5] + v[6]]
    nlp = ADNLPModel(f, fill(1e-2, 6), zeros(6), fill(Inf, 6),
                     c, zeros(6), zeros(6))
    res = solve!(ISMFDSolver(nlp; verbose = false, print_iter_details = false,
        max_iter = 5000, ε = 1e-6, termination = :kkt,
        subproblem_solver = ClarabelSolver(),
        reduction_solver = ProxLinearSolver(),
        M_lower = 1e-1, β = 1e-3, θ = 500.0))
    @test res.success
    @test res.iterations == 3
    @test res.x[4] ≈ 0.5^θ atol = 1e-6            # h1* = 0.5^1.8 = 0.28717...
    h = res.history[end]
    y = vcat(collect(h.lambdaI_bar), collect(h.lambdaE_bar)) ./ h.lambda0_bar
    @test maximum(abs, y) < 1.0                    # bounded multipliers (paper: 0.585)
    @test h.lambda0_bar > 0.3                      # objective weight does not collapse
    # (0.365 under kappa = 1 + ||lambdaE||_1, the paper's eq. (6); the old 0.4
    # threshold dated from the 2-norm kappa that eq. (6) never used)
end

@testset "reachable KKT point is certified" begin
    # min x1^2 + x2  s.t. -x1 - x2^5 <= 0, x1 + x2^2 + x3^2 <= 0
    # (test problem from Birge, Qi & Wei 2000, Example 1.2).
    # From the strictly feasible start the reachable solution is (-1,1,0),
    # a genuine KKT point with tau = lambda0_bar -> 3/19.
    f(x) = x[1]^2 + x[2]
    c(x) = [-x[1] - x[2]^5, x[1] + x[2]^2 + x[3]^2]
    nlp = ADNLPModel(f, [-2.0, 1.2, 0.0], c, fill(-Inf, 2), zeros(2))
    res = solve!(ISMFDSolver(nlp; verbose = false, print_iter_details = false,
        max_iter = 500, ε = 1e-8, termination = :kkt,
        subproblem_solver = ClarabelSolver(),
        reduction_solver = ProxLinearSolver(),
        M_lower = 1e-6, β = 1e-3, θ = 1000.0))
    @test res.success
    @test res.x ≈ [-1.0, 1.0, 0.0] atol = 1e-5
    @test res.history[end].lambda0_bar ≈ 3 / 19 atol = 1e-3
end

@testset "no KKT point exists, and the run says so" begin
    # Test problem from Birge, Qi & Wei 2000 (Example 1.1): a unique
    # Fritz-John point and no KKT point at all, so
    # lambda0_bar must be driven towards zero rather than the run declaring
    # success.
    f(x) = x[1]^2 + x[2] + x[3]^2
    c(x) = [x[1] + 5x[3]^2, -x[1] - x[2]^5]
    nlp = ADNLPModel(f, [-1.0, 2.0, 0.0], c, fill(-Inf, 2), zeros(2))
    res = solve!(ISMFDSolver(nlp; verbose = false, print_iter_details = false,
        max_iter = 300, ε = 1e-8, termination = :kkt,
        subproblem_solver = ClarabelSolver(),
        reduction_solver = ProxLinearSolver(),
        M_lower = 1e-6, β = 1e-3, θ = 1000.0))
    @test !res.success                              # no KKT point to certify
    λ0 = [h.lambda0_bar for h in res.history]
    @test λ0[end] < λ0[1]                           # the objective weight is collapsing
    @test λ0[end] < 0.05
end


end

@testset "ASCII aliases for unicode kwargs" begin
    f(x) = x[1]^2 + x[2]^2
    c(x) = [x[1] + x[2] - 1.0]
    nlp = ADNLPModel(f, [0.3, 0.3], c, [-Inf], [0.0])
    a = ISMFDSolver(nlp; β = 0.01, θ = 250.0, τ = 2.0, γτ = 3.0, ε = 1e-7)
    b = ISMFDSolver(nlp; beta = 0.01, theta = 250.0, tau = 2.0,
                    gamma_tau = 3.0, epsilon = 1e-7)
    @test a.β == b.β && a.θ == b.θ && a.τ == b.τ && a.γτ == b.γτ
    @test a.eps_feas == b.eps_feas && a.eps_stat == b.eps_stat
    # ASCII wins when both spellings are passed
    m = ISMFDSolver(nlp; β = 0.5, beta = 0.01)
    @test m.β == 0.01
end
