# Stable-core degeneracy suite: generic "stable core + degenerate block"
# construction (see results/degenerate/stable_core/PLAN.md).
#
# Variables x = (u, v, w): u pinned by core equalities, v >= 0 with active
# lower bounds at x*, w free (H-quadratic). Core rows
#     h_j(x) = s_j * u_j * (1 + phi_j(x)^2),   phi_j(0) = 0,
# have exact gradients s_j * e_{u_j} at x* = 0 (rotated variants use
# s_j * R[:, j]). Objective
#     f = a' h_core + b' v + 0.5 w' diag(H) w + rho/2 ||h_core||^2
# reduces on the feasible set to b'v + 0.5 w'Hw, so x* is a strict local
# minimizer in the (v, w) block and pinned in u: analytic, not numerical.
# Bounded KKT branch (repo convention L = f + y'c, z on active lower
# bounds): y_core = -a, z_v = b, every degenerate-row multiplier 0.
#
# All data are exact small rationals or exact-form rotations; "seed" fields
# are recorded for the manifest but no randomness is used anywhere.

using ADNLPModels, LinearAlgebra

# ---------------------------------------------------------------- helpers
rot2(th) = [cos(th) -sin(th); sin(th) cos(th)]

"Block-diagonal orthogonal rotation of size k from deterministic 2x2 Givens."
function givens_block(k::Int, th::Float64)
    R = Matrix(1.0I, k, k)
    for i in 1:2:k-1
        R[i:i+1, i:i+1] = rot2(th + 0.1 * i)
    end
    return R
end

"""
Assemble one instance. Rows = core equalities followed by degenerate rows.
`deg` is a vector of (fun, kind) with kind in (:eq, :ineq); `ray_deg` gives
the abnormal-ray coefficients on the degenerate rows, `ray_core` on the
core rows (both in the order given).
"""
function assemble(id, template, params, seed;
                  nu, nv, nw, a, b, Hd, rho = 0.0,
                  s = ones(nu), R = nothing, phi_p = 0.25,
                  deg = Any[], ray_core = zeros(nu), ray_deg = Float64[],
                  expected_tier = 2, mechanism = "", notes = "",
                  x0_offset = 0.4)
    n = nu + nv + nw
    Rm = R === nothing ? Matrix(1.0I, nu, nu) : R
    ublk(x) = @view x[1:nu]
    vblk(x) = @view x[nu+1:nu+nv]
    wblk(x) = @view x[nu+nv+1:n]
    # phi_j(x) = phi_p * (x_{j+1 mod n} - x_{j+2 mod n}) : linear, phi(0)=0
    phi(x, j) = phi_p * (x[mod1(j + 1, n)] - x[mod1(j + 2, n)])
    hcore(x, j) = s[j] * dot(Rm[:, j], ublk(x)) * (1.0 + phi(x, j)^2)
    hvec(x) = [hcore(x, j) for j in 1:nu]
    wquad(x) = nw == 0 ? 0.0 : 0.5 * sum(Hd[i] * wblk(x)[i]^2 for i in 1:nw)
    f(x) = dot(a, hvec(x)) + dot(b, vblk(x)) + wquad(x) +
           0.5 * rho * sum(abs2, hvec(x))
    rows = Any[[(x -> hcore(x, j)) for j in 1:nu]...]
    kinds = fill(:eq, nu)
    for (fun, kind) in deg
        push!(rows, fun); push!(kinds, kind)
    end
    ncon = length(rows)
    lcon = [k === :eq ? 0.0 : -Inf for k in kinds]
    ucon = zeros(ncon)
    lvar = vcat(fill(-2.0, nu), zeros(nv), fill(-2.0, nw))
    uvar = fill(2.0, n)
    c(x) = [rows[i](x) for i in 1:ncon]
    build(z) = ADNLPModel(f, z, lvar, uvar, c, lcon, ucon)
    xstar = zeros(n)
    x0 = clamp.(xstar .+ x0_offset .* [(-1.0)^i for i in 1:n],
                lvar .+ 0.05, uvar .- 0.05)
    branch_y = vcat(-a, zeros(ncon - nu))
    branch_zL = vcat(zeros(nu), b, zeros(nw))
    ray_y = vcat(ray_core, ray_deg)
    (id = id, template = template, params = params, seed = seed, n = n,
     nu = nu, nv = nv, nw = nw, build = build, starts = [x0],
     xstar = xstar, ncon = ncon, row_kind = kinds, lcon = lcon, ucon = ucon,
     lvar = lvar, uvar = uvar,
     branch_y = branch_y, branch_zL = branch_zL, branch_zU = zeros(n),
     ray_y = ray_y, ray_zL = zeros(n), ray_zU = zeros(n),
     core_rows = collect(1:nu), core_bounds = collect(nu+1:nu+nv),
     expected_tier = expected_tier, mechanism = mechanism, notes = notes,
     # kept for harness compatibility
     name = id, eq_rows = [i for i in 1:ncon if kinds[i] === :eq],
     hvec = hvec)
end

rth(inst_hvec, r) = x -> dot(r, inst_hvec(x))

# ---------------------------------------------------------------- P1..P8
"P1: zero-gradient redundant equality (r'h)^p, p in {2,3,4}."
function P1()
    out = Any[]
    cfg = [(2, 2, 1, 1, [1.0, 0.5]), (3, 2, 1, 1, [1.0, 0.5]),
           (4, 2, 1, 1, [1.0, 0.5]), (2, 3, 2, 1, [1.0, -0.5, 0.25]),
           (3, 3, 2, 1, [0.5, 1.0, 0.5]), (4, 2, 2, 2, [-1.0, 1.0])]
    for (i, (p, nu, nv, nw, r)) in enumerate(cfg)
        a = [1.0 + 0.5j for j in 1:nu]; b = fill(1.0, nv); Hd = fill(2.0, nw)
        base = assemble("tmp", "t", "t", 0; nu, nv, nw, a, b, Hd)
        degfun = let hv = base.hvec, r = r, p = p
            x -> dot(r, hv(x))^p
        end
        push!(out, assemble("P1_$i", "P1_zero_grad_redundant", "p=$p,nu=$nu,r=$r",
            100 + i; nu, nv, nw, a, b, Hd, deg = Any[(degfun, :eq)],
            ray_deg = [1.0], expected_tier = 2,
            mechanism = "zero-gradient row (r'h)^$p: free equality multiplier at x*"))
    end
    out
end

"P2: nonvanishing dependent equality a'h + eta (a'h)^3 (one variant with two)."
function P2()
    out = Any[]
    cfg = [(0.5, 2, [1.0, 1.0], 1), (1.0, 2, [1.0, -0.5], 1),
           (2.0, 3, [1.0, 0.5, -0.25], 1), (0.5, 3, [0.25, 1.0, 0.5], 1),
           (1.0, 2, [2.0, 1.0], 2), (2.0, 3, [1.0, 1.0, 1.0], 2)]
    for (i, (eta, nu, alpha, nrows)) in enumerate(cfg)
        nv, nw = 2, 1
        a = fill(1.0, nu); b = [1.0, 0.5]; Hd = [2.0]
        base = assemble("tmp", "t", "t", 0; nu, nv, nw, a, b, Hd)
        degs = Any[]; rays = Float64[]
        for k in 1:nrows
            al = k == 1 ? alpha : reverse(alpha)
            push!(degs, (let hv = base.hvec, al = al, eta = eta
                x -> dot(al, hv(x)) + eta * dot(al, hv(x))^3
            end, :eq))
        end
        # ray: (alpha on core, -1 on first deg row, 0 on others)
        inst = assemble("P2_$i", "P2_dependent_nonvanishing",
            "eta=$eta,alpha=$alpha,rows=$nrows", 200 + i;
            nu, nv, nw, a, b, Hd, deg = degs,
            ray_core = Vector{Float64}(alpha),
            ray_deg = vcat([-1.0], zeros(nrows - 1)),
            expected_tier = 2,
            mechanism = "dependent row grad = J_core'alpha: explicit null vector (alpha,-1)")
        push!(out, inst)
    end
    out
end

"P3: opposing inequalities +-phi(r'h), phi(s)=s(1+eta s^2)."
function P3()
    out = Any[]
    cfg = [(0.3, 2, [1.0, 0.5], 1), (1.0, 2, [1.0, -1.0], 1),
           (0.3, 3, [1.0, 0.5, 0.25], 1), (1.0, 3, [0.5, -1.0, 0.5], 1),
           (0.3, 2, [1.0, 0.0], 2), (1.0, 3, [1.0, 1.0, -0.5], 2)]
    for (i, (eta, nu, r, npairs)) in enumerate(cfg)
        nv, nw = 2, 1
        a = [1.0 for _ in 1:nu]; b = [1.0, 2.0]; Hd = [1.0]
        base = assemble("tmp", "t", "t", 0; nu, nv, nw, a, b, Hd)
        degs = Any[]; rays = Float64[]
        for k in 1:npairs
            rk = k == 1 ? r : circshift(r, 1)
            gp = let hv = base.hvec, rk = rk, eta = eta
                x -> (t = dot(rk, hv(x)); t * (1 + eta * t^2))
            end
            gm = let hv = base.hvec, rk = rk, eta = eta
                x -> (t = dot(rk, hv(x)); -t * (1 + eta * t^2))
            end
            push!(degs, (gp, :ineq)); push!(degs, (gm, :ineq))
            append!(rays, [1.0, 1.0])
        end
        push!(out, assemble("P3_$i", "P3_opposing_inequalities",
            "eta=$eta,r=$r,pairs=$npairs", 300 + i;
            nu, nv, nw, a, b, Hd, deg = degs, ray_deg = rays,
            expected_tier = 2,
            mechanism = "opposing pair(s): nonnegative abnormal ray (1,1) per pair"))
    end
    out
end

"P4: equality-inequality cross-type pair r'h = 0 and -r'h <= 0."
function P4()
    out = Any[]
    cfg = [(2, [1.0, 0.5], false), (2, [1.0, -1.0], false),
           (3, [1.0, 0.5, 0.25], false), (3, [0.25, -0.5, 1.0], false),
           (2, [2.0, 1.0], true), (3, [1.0, 1.0, 1.0], true)]
    for (i, (nu, r, both)) in enumerate(cfg)
        nv, nw = 2, 1
        a = [1.0 + 0.25j for j in 1:nu]; b = [1.5, 0.5]; Hd = [1.0]
        base = assemble("tmp", "t", "t", 0; nu, nv, nw, a, b, Hd)
        hr = let hv = base.hvec, r = r; x -> dot(r, hv(x)) end
        gr = let hv = base.hvec, r = r; x -> -dot(r, hv(x)) end
        degs = Any[(hr, :eq), (gr, :ineq)]
        rays = [1.0, 1.0]                # y_hr = t (eq, free), mu_gr = t >= 0
        if both
            gp = let hv = base.hvec, r = r; x -> dot(r, hv(x)) end
            push!(degs, (gp, :ineq)); push!(rays, 0.0)
        end
        push!(out, assemble("P4_$i", "P4_cross_type", "nu=$nu,r=$r,both=$both",
            400 + i; nu, nv, nw, a, b, Hd, deg = degs, ray_deg = rays,
            expected_tier = 2,
            mechanism = "cross-type ray: +t on redundant equality, +t on its negated inequality"))
    end
    out
end

"P5: rank-deficient bundles h_deg = D h + Psi(h), Psi quadratic, D Psi(0)=0."
function P5()
    out = Any[]
    # (nu, D, beta rows for Psi, left-null xi of D)
    cfg = [
        (3, [1.0 0.5 0.25; 2.0 1.0 0.5], [[0.5, 0.0, 0.5]], [ -2.0, 1.0]),
        (3, [1.0 -1.0 0.0; -2.0 2.0 0.0], [[1.0, 0.5, 0.0]], [2.0, 1.0]),
        (3, [1.0 0.0 1.0; 0.5 0.0 0.5; 1.5 0.0 1.5], [[0.0,1.0,0.0]], [1.0, 1.0, -1.0]),
        (2, [1.0 2.0; 0.5 1.0; 2.0 4.0], [[1.0, -0.5]], [1.0, -2.0, 0.0]),
        (2, [1.0 2.0; 0.5 1.0; 2.0 4.0], [[0.5, 0.5]], [0.0, 4.0, -1.0]),
        (3, [1.0 1.0 1.0; 2.0 2.0 2.0], [[1.0, 0.0, -1.0]], [-2.0, 1.0]),
    ]
    for (i, (nu, D, betas, xi)) in enumerate(cfg)
        nv, nw = 2, 1
        a = fill(1.0, nu); b = [1.0, 1.0]; Hd = [2.0]
        base = assemble("tmp", "t", "t", 0; nu, nv, nw, a, b, Hd)
        m_deg = size(D, 1)
        degs = Any[]
        for irow in 1:m_deg
            push!(degs, (let hv = base.hvec, D = D, irow = irow, betas = betas
                x -> (h = hv(x);
                      dot(D[irow, :], h) + sum((dot(bb, h))^2 for bb in betas))
            end, :eq))
        end
        push!(out, assemble("P5_$i", "P5_rank_deficient_bundle",
            "nu=$nu,mdeg=$m_deg,rankD=$(rank(D))", 500 + i;
            nu, nv, nw, a, b, Hd, deg = degs,
            ray_deg = Vector{Float64}(xi), expected_tier = 2,
            mechanism = "left-null xi of D: xi' J_deg(x*) = (xi'D) J_core = 0"))
    end
    out
end

"P6: bound-anchored cores (certificate mostly via box normals) + P3/P1 block."
function P6()
    out = Any[]
    cfg = [(2, 0, :pair, 0.3, [1.0, 0.5]), (3, 0, :pair, 1.0, [2.0, 1.0, 0.5]),
           (4, 0, :pow2, 0.0, [1.0, 0.5, 0.25, 2.0]),
           (2, 1, :pair, 0.3, [0.5, 1.5]), (3, 1, :pow2, 0.0, [1.0, 1.0, 1.0]),
           (4, 1, :pair, 1.0, [1.0, 2.0, 0.5, 0.25])]
    for (i, (nv, nw, blk, eta, b)) in enumerate(cfg)
        nu = 1
        a = [0.5]; Hd = fill(1.0, nw)
        base = assemble("tmp", "t", "t", 0; nu, nv, nw, a, b, Hd)
        if blk === :pair
            gp = let hv = base.hvec, eta = eta
                x -> (t = hv(x)[1]; t * (1 + eta * t^2)) end
            gm = let hv = base.hvec, eta = eta
                x -> (t = hv(x)[1]; -t * (1 + eta * t^2)) end
            degs = Any[(gp, :ineq), (gm, :ineq)]; rays = [1.0, 1.0]
            mech = "bound-anchored core; opposing pair on phi(h1)"
        else
            degs = Any[(let hv = base.hvec; x -> hv(x)[1]^2 end, :eq)]
            rays = [1.0]
            mech = "bound-anchored core; zero-gradient row h1^2"
        end
        push!(out, assemble("P6_$i", "P6_bound_anchored",
            "nv=$nv,nw=$nw,block=$blk", 600 + i;
            nu, nv, nw, a, b, Hd, deg = degs, ray_deg = rays,
            expected_tier = 2, mechanism = mech,
            notes = "grad f certified chiefly by active box normals (z=b)"))
    end
    out
end

"P7: rotated / scaled / block-coupled embeddings, n in {4,8,16,20}."
function P7()
    out = Any[]
    mk = function (i, nu, nv, nw, th, s, blk)
        a = [1.0 + 0.1j for j in 1:nu]; b = fill(1.0, nv); Hd = fill(2.0, nw)
        R = givens_block(nu, th)
        base = assemble("tmp", "t", "t", 0; nu, nv, nw, a, b, Hd, s = s, R = R)
        alpha = [1.0 for _ in 1:nu]
        if blk === :P2
            degs = Any[(let hv = base.hvec, al = alpha
                x -> dot(al, hv(x)) + 0.5 * dot(al, hv(x))^3 end, :eq)]
            rc = alpha; rd = [-1.0]
        elseif blk === :P4
            hr = let hv = base.hvec, al = alpha; x -> dot(al, hv(x)) end
            gr = let hv = base.hvec, al = alpha; x -> -dot(al, hv(x)) end
            degs = Any[(hr, :eq), (gr, :ineq)]; rc = zeros(nu); rd = [1.0, 1.0]
        else # :P3
            gp = let hv = base.hvec, al = alpha
                x -> (t = dot(al, hv(x)); t * (1 + 0.3t^2)) end
            gm = let hv = base.hvec, al = alpha
                x -> (t = dot(al, hv(x)); -t * (1 + 0.3t^2)) end
            degs = Any[(gp, :ineq), (gm, :ineq)]; rc = zeros(nu); rd = [1.0, 1.0]
        end
        assemble("P7_$i", "P7_embedding",
            "n=$(nu+nv+nw),th=$(round(th,digits=3)),s=$(extrema(s)),blk=$blk",
            700 + i; nu, nv, nw, a, b, Hd, s = s, R = R, deg = degs,
            ray_core = rc, ray_deg = rd, expected_tier = 2,
            mechanism = "embedded $(blk) block under rotation/scaling")
    end
    push!(out, mk(1, 2, 1, 1, pi/6, [1.0, 1.0], :P2))              # n=4
    push!(out, mk(2, 3, 3, 2, pi/5, [1.0, 1.0, 1.0], :P4))          # n=8
    push!(out, mk(3, 6, 6, 4, pi/7, ones(6), :P3))                  # n=16
    push!(out, mk(4, 8, 6, 6, pi/9, ones(8), :P2))                  # n=20
    push!(out, mk(5, 3, 2, 1, pi/6, [1e-3, 1e-3, 1e-3], :P4))       # small scale
    push!(out, mk(6, 3, 2, 1, pi/6, [1e-3, 1.0, 1e3], :P2))         # mixed scale
    out
end

"P8: incidence/cycle networks: A q = A q*, q >= 0, strictly convex objective."
function P8()
    out = Any[]
    # 4-node, 5-edge (edges: 1->2, 2->3, 3->4, 4->1, 1->3), redundant row sum=0
    A4 = [ 1.0  0.0  0.0 -1.0  1.0;
          -1.0  1.0  0.0  0.0  0.0;
           0.0 -1.0  1.0  0.0 -1.0;
           0.0  0.0 -1.0  1.0  0.0]
    # 5-node, 7-edge (1->2,2->3,3->4,4->5,5->1,1->3,2->5)
    A5 = [ 1.0  0.0  0.0  0.0 -1.0  1.0  0.0;
          -1.0  1.0  0.0  0.0  0.0  0.0  1.0;
           0.0 -1.0  1.0  0.0  0.0 -1.0  0.0;
           0.0  0.0 -1.0  1.0  0.0  0.0  0.0;
           0.0  0.0  0.0 -1.0  1.0  0.0 -1.0]
    # rev2 (documented construction repair, pre-solver): the v1 active sets
    # {3,4} / {4,5,7} coincided with the support of the dropped redundant
    # node row, making the certifying core column-deficient (recorded in
    # invalid_table_prefreeze_v1.md). Active sets moved off that support.
    cfg = [(A4, [1.0,0.0,1.0,0.0,1.0], [3.0,2.0,1.0,0.0], [2,4], 0.5),
           (A4, [2.0,0.0,1.0,0.0,1.0], [2.0,1.0,0.5,0.0], [2,4], 1.0),
           (A4, [1.0,0.0,0.0,1.0,1.0], [1.0,2.0,3.0,0.0], [2,3], 0.5),
           (A5, [1.0,1.0,1.0,1.0,0.0,1.0,0.0], [4.0,3.0,2.0,1.0,0.0], [5,7], 0.5),
           (A5, [1.0,0.0,1.0,0.0,1.0,1.0,1.0], [2.0,3.0,1.0,0.5,0.0], [2,4], 1.0),
           (A5, [2.0,1.0,1.0,1.0,1.0,1.0,0.0], [1.0,0.5,2.0,1.5,0.0], [7], 0.5)]
    for (i, (A, qstar, piv, act, eps)) in enumerate(cfg)
        nn, ne = size(A)
        d = A * qstar
        # cost c = A'pi + z, z >= 0 supported on act, chosen so c stays > 0
        z = zeros(ne)
        cAp = A' * piv
        for e in act
            z[e] = max(1.0 - cAp[e], 0.5)
        end
        cvec = cAp .+ z
        f = let cvec = cvec, eps = eps, qstar = qstar
            q -> dot(cvec, q) + 0.5 * eps * sum(abs2, q .- qstar)
        end
        crows = let A = A, d = d
            q -> A * q .- d
        end
        lvar = zeros(ne); uvar = fill(10.0, ne)
        build = let f = f, crows = crows, lvar = lvar, uvar = uvar, nn = nn
            z0 -> ADNLPModel(f, z0, lvar, uvar, crows, zeros(nn), zeros(nn))
        end
        x0 = clamp.(qstar .+ 0.3, lvar .+ 0.05, uvar .- 0.05)
        # certificate: y = -pi (last component 0 by construction), z as built
        branch_y = -Vector{Float64}(piv)
        branch_zL = z
        core = [j for j in 1:nn if j < nn]          # independent node rows
        inst = (id = "P8_$i", template = "P8_network_cycle",
            params = "nodes=$nn,edges=$ne,act=$act,eps=$eps", seed = 800 + i,
            n = ne, nu = 0, nv = ne, nw = 0, build = build, starts = [x0],
            xstar = Vector{Float64}(qstar), ncon = nn,
            row_kind = fill(:eq, nn), lcon = zeros(nn), ucon = zeros(nn),
            lvar = lvar, uvar = uvar,
            branch_y = branch_y, branch_zL = branch_zL, branch_zU = zeros(ne),
            ray_y = ones(nn), ray_zL = zeros(ne), ray_zU = zeros(ne),
            core_rows = core, core_bounds = collect(act),
            expected_tier = 2,
            mechanism = "incidence rank deficiency: A'1 = 0 gives node-potential ray",
            notes = "strictly convex via eps; certificate uses node rows 1..$(nn-1) + active bounds",
            name = "P8_$i", eq_rows = collect(1:nn), hvec = crows)
        push!(out, inst)
    end
    out
end

# ---------------------------------------------------------------- controls
"Tier-I controls: same stable cores, degenerate block removed."
function CTRL_I()
    out = Any[]
    push!(out, assemble("ctrl_I_1", "CTRL_I", "P2 core, no deg", 901;
        nu = 2, nv = 2, nw = 1, a = [1.0, 1.0], b = [1.0, 0.5], Hd = [2.0],
        expected_tier = 1, mechanism = "core only: LICQ at x*"))
    push!(out, assemble("ctrl_I_2", "CTRL_I", "bound-anchored core, no deg", 902;
        nu = 1, nv = 3, nw = 0, a = [0.5], b = [1.0, 0.5, 2.0], Hd = Float64[],
        expected_tier = 1, mechanism = "core + bounds only"))
    push!(out, assemble("ctrl_I_3", "CTRL_I", "rotated core n=8, no deg", 903;
        nu = 3, nv = 3, nw = 2, a = [1.1, 1.2, 1.3], b = ones(3), Hd = [2.0, 2.0],
        R = givens_block(3, pi/5), expected_tier = 1,
        mechanism = "rotated core only"))
    # network with the redundant row removed (independent rows 1..3 of A4)
    A = [ 1.0  0.0  0.0 -1.0  1.0;
         -1.0  1.0  0.0  0.0  0.0;
          0.0 -1.0  1.0  0.0 -1.0]
    qstar = [1.0, 0.0, 1.0, 0.0, 1.0]; piv = [3.0, 2.0, 1.0]   # rev2: act {2,4}
    d = A * qstar
    z = zeros(5); cAp = A' * piv
    for e in (2, 4); z[e] = max(1.0 - cAp[e], 0.5); end
    cvec = cAp .+ z
    f = let cvec = cvec, qstar = qstar
        q -> dot(cvec, q) + 0.25 * sum(abs2, q .- qstar) end
    crows = let A = A, d = d; q -> A * q .- d end
    build = let f = f, crows = crows
        z0 -> ADNLPModel(f, z0, zeros(5), fill(10.0, 5), crows, zeros(3), zeros(3)) end
    push!(out, (id = "ctrl_I_4", template = "CTRL_I",
        params = "network, redundant row removed", seed = 904, n = 5,
        nu = 0, nv = 5, nw = 0, build = build,
        starts = [clamp.(qstar .+ 0.3, 0.05, 9.95)], xstar = qstar, ncon = 3,
        row_kind = fill(:eq, 3), lcon = zeros(3), ucon = zeros(3),
        lvar = zeros(5), uvar = fill(10.0, 5),
        branch_y = -piv, branch_zL = z, branch_zU = zeros(5),
        ray_y = zeros(3), ray_zL = zeros(5), ray_zU = zeros(5),
        core_rows = [1, 2, 3], core_bounds = [2, 4], expected_tier = 1,
        mechanism = "full-row-rank incidence subset", notes = "",
        name = "ctrl_I_4", eq_rows = [1, 2, 3], hvec = crows))
    out
end

"Tier-II trap-like negative controls (stable core absent/incompatible)."
function CTRL_TRAP()
    out = Any[]
    mkprod = function (id, seed, p, aa; rotate = false, withv = false)
        n = withv ? 3 : 2
        R = rotate ? rot2(pi/6) : Matrix(1.0I, 2, 2)
        f = let p = p, aa = aa, R = R, withv = withv
            x -> (uu = R' * x[1:2];
                  aa * uu[1]^p + 0.5 * uu[2]^2 + (withv ? 1.0 * x[3] : 0.0))
        end
        c = let p = p, R = R
            x -> (uu = R' * x[1:2]; [uu[1]^p, uu[2] * uu[1]^p])
        end
        lvar = withv ? [-2.0, -2.0, 0.0] : fill(-2.0, n)
        build = let f = f, c = c, lvar = lvar, n = n
            z -> ADNLPModel(f, z, lvar, fill(2.0, n), c, zeros(2), zeros(2))
        end
        x0 = withv ? [0.5, 0.5, 0.4] : [0.5, 0.5]
        (id = id, template = "CTRL_TRAP", params = "p=$p,a=$aa,rot=$rotate,v=$withv",
         seed = seed, n = n, nu = 2, nv = withv ? 1 : 0, nw = 0,
         build = build, starts = [x0], xstar = zeros(n), ncon = 2,
         row_kind = [:eq, :eq], lcon = zeros(2), ucon = zeros(2),
         lvar = lvar, uvar = fill(2.0, n),
         branch_y = zeros(2),
         branch_zL = withv ? [0.0, 0.0, 1.0] : zeros(n), branch_zU = zeros(n),
         ray_y = [1.0, 0.0], ray_zL = zeros(n), ray_zU = zeros(n),
         core_rows = Int[], core_bounds = withv ? [3] : Int[],
         expected_tier = 2,
         mechanism = withv ? "trap block + bound anchor probe (tests hypothesis (T))" :
                             "orphaned direction + zero healthy rows: permanent-collapse prediction",
         notes = "KKT set = R^2 (all gradients vanish; grad f(x*)=0 in u,s)",
         name = id, eq_rows = [1, 2], hvec = c)
    end
    push!(out, mkprod("ctrl_trap_1", 911, 2, 2.0))
    push!(out, mkprod("ctrl_trap_2", 912, 3, 0.5))
    push!(out, mkprod("ctrl_trap_3", 913, 2, 1.0; rotate = true))
    push!(out, mkprod("ctrl_trap_4", 914, 2, 1.0; withv = true))
    out
end

"Tier-III controls: no KKT multiplier exists (analytic witnesses recorded)."
function CTRL_III()
    out = Any[]
    mk = function (id, seed, n, fdef, cdef, xstar, mech, notes)
        build = let fdef = fdef, cdef = cdef, n = n
            z -> ADNLPModel(fdef, z, fill(-2.0, n), fill(2.0, n),
                            cdef, zeros(1), zeros(1))
        end
        (id = id, template = "CTRL_III", params = notes, seed = seed, n = n,
         build = build, starts = [clamp.(xstar .+ 0.4, -1.95, 1.95)],
         xstar = xstar, ncon = 1, row_kind = [:eq],
         lcon = zeros(1), ucon = zeros(1),
         lvar = fill(-2.0, n), uvar = fill(2.0, n),
         nu = 0, nv = 0, nw = n,
         branch_y = Float64[], branch_zL = zeros(n), branch_zU = zeros(n),
         ray_y = [1.0], ray_zL = zeros(n), ray_zU = zeros(n),
         core_rows = Int[], core_bounds = Int[], expected_tier = 3,
         mechanism = mech, notes = notes, name = id, eq_rows = [1],
         hvec = cdef)
    end
    l1(x) = x[1] + 0.5 * x[2]
    push!(out, mk("ctrl_III_1", 921, 2,
        x -> 0.8 * l1(x) + 0.5 * (x[1]^2 + x[2]^2),
        x -> [l1(x)^2], [0.0, 0.0],
        "grad h = 2*l*grad l = 0 on manifold; grad f(0)=0.8*grad l not in {0}",
        "squared linear form, rotated direction"))
    push!(out, mk("ctrl_III_2", 922, 2,
        x -> -0.6 * (x[1] - 0.5 * x[2]) + 0.5 * sum(abs2, x),
        x -> [(x[1] - 0.5 * x[2])^3], [0.0, 0.0],
        "cubic: grad h(0)=0, grad f(0) = -0.6*grad l /= 0",
        "cubic vanishing row"))
    # c37-generalized: parallel nonvanishing rows pinning a direction
    f3 = x -> x[2] + 0.5 * x[1]^2
    c3 = x -> [x[1], 2.0 * x[1] - 3.0 * x[2]^2]
    build3 = z -> ADNLPModel(f3, z, fill(-2.0, 2), fill(2.0, 2), c3,
                             zeros(2), zeros(2))
    push!(out, (id = "ctrl_III_3", template = "CTRL_III",
        params = "parallel nonvanishing rows (c37-generalized)", seed = 923,
        n = 2, nu = 0, nv = 0, nw = 2, build = build3, starts = [[0.5, 0.4]],
        xstar = [0.0, 0.0], ncon = 2, row_kind = [:eq, :eq],
        lcon = zeros(2), ucon = zeros(2), lvar = fill(-2.0, 2),
        uvar = fill(2.0, 2), branch_y = Float64[], branch_zL = zeros(2),
        branch_zU = zeros(2), ray_y = [2.0, -1.0], ray_zL = zeros(2),
        ray_zU = zeros(2), core_rows = Int[], core_bounds = Int[],
        expected_tier = 3,
        mechanism = "rows (1,0) and (2,0) parallel nonvanishing; grad f=(0,1) outside span",
        notes = "", name = "ctrl_III_3", eq_rows = [1, 2], hvec = c3))
    push!(out, mk("ctrl_III_4", 924, 2,
        x -> x[1] + x[2]^2 + 0.5 * (x[2] - 1.0)^2,
        x -> [(x[1] + x[2]^2)^2], [-1.0, 1.0],
        "grad h = 0 on the whole curved manifold; grad f(x*) = (1,2) not in {0}",
        "squared curved manifold, x* off origin"))
    out
end

ALL_POSITIVES() = vcat(P1(), P2(), P3(), P4(), P5(), P6(), P7(), P8())
ALL_CONTROLS()  = vcat(CTRL_I(), CTRL_TRAP(), CTRL_III())
ALL_STABLE_CORE() = vcat(ALL_POSITIVES(), ALL_CONTROLS())
