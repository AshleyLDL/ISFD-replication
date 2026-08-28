# Breadth test: 20 further instances spanning the taxonomy
#   {representational | geometric | vanishing} x {collective | pointwise}
#   x {constant | emergent} x dimension x curvature,
# plus embedded controls. Known solutions are stated per instance; the
# breadth driver verifies feasibility and the multiplier-set geometry
# (recession LP / MFCQ LP) at x* before running any solver.

using ADNLPModels, LinearAlgebra

include(joinpath(@__DIR__, "families.jl"))   # water_network, signed_pow, ...

_mk(name, params, f, c, lv, uv, lc, uc, x0, xs, eq; lm = false, note = "") =
    (name = name, params = params,
     build = z -> ADNLPModel(f, z, lv, uv, c, lc, uc),
     starts = [x0], xstar = xs, eq_rows = eq, lm = lm, notes = note)

function BREADTH20()
    F = Any[]

    # -- representational / constant ---------------------------------------
    for d in (10, 20)   # B1, B2: opposing pairs, dimension sweep
      let d = d, a = [(-1.0)^(i+1)/d for i in 1:d]
        push!(F, _mk("b_opp_d$d", "d=$d",
            x -> dot(a, x), x -> vcat(x, -x),
            fill(-2.0, d), fill(2.0, d), fill(-Inf, 2d), zeros(2d),
            fill(0.5, d), zeros(d), Int[]))
      end
    end
    let   # B3: opposing pairs under a fixed rotation in R^5
        th = pi/6; R = Matrix(1.0I, 5, 5)
        R[1:2, 1:2] = [cos(th) -sin(th); sin(th) cos(th)]
        R[3:4, 3:4] = [cos(2th) -sin(2th); sin(2th) cos(2th)]
        a5 = collect(0.1:0.1:0.5) ./ 5
        push!(F, _mk("b_rotopp_r5", "th=30/60deg",
            x -> dot(a5, x), x -> vcat([dot(R[:, i], x) for i in 1:5],
                                      [-dot(R[:, i], x) for i in 1:5]),
            fill(-2.0, 5), fill(2.0, 5), fill(-Inf, 10), zeros(10),
            fill(0.4, 5), zeros(5), Int[]))
    end
    let   # B4: six redundant equalities, geometric scale spread
        al = [2.0^(1 - j) for j in 1:6]
        push!(F, _mk("b_red_m6geo", "m=6,geo",
            x -> x[1] + 0.5*(x[2]-1.0)^2, x -> [al[j]*x[1] for j in 1:6],
            fill(-2.0, 2), fill(2.0, 2), zeros(6), zeros(6),
            [0.5, 0.0], [0.0, 1.0], collect(1:6)))
    end
    let   # B5: redundant NONLINEAR equalities (same curve, 3 copies)
        al = [1.0, 2.0, 4.0]
        push!(F, _mk("b_rednl_m3", "alpha=1;2;4",
            x -> x[1] + 0.5*(x[2]-1.0)^2,
            x -> [al[j]*(x[1] + x[1]^3) for j in 1:3],
            fill(-2.0, 2), fill(2.0, 2), zeros(3), zeros(3),
            [0.5, 0.0], [0.0, 1.0], [1, 2, 3]))
    end
    # B6 control: SAME-direction nonlinear duplicate inequalities (MFCQ holds)
    push!(F, _mk("b_ctrl_samedir", "g,2g",
        x -> -x[1], x -> [x[1] + x[2]^2, 2.0*(x[1] + x[2]^2)],
        fill(-2.0, 2), fill(2.0, 2), fill(-Inf, 2), zeros(2),
        [-0.5, 0.5], [0.0, 0.0], Int[];
        note = "control: bounded multiplier set"))
    # B7: equality duplicated in nonlinear disguise
    push!(F, _mk("b_eq_disguise", "x1;x1(1+x2^2)",
        x -> x[1] + 0.5*(x[2]-1.0)^2,
        x -> [x[1], x[1]*(1.0 + x[2]^2)],
        fill(-2.0, 2), fill(2.0, 2), zeros(2), zeros(2),
        [0.5, 0.0], [0.0, 1.0], [1, 2]))

    # -- geometric tangency / emergent --------------------------------------
    # B8: externally tangent circles of different radii (touch at (1,0))
    push!(F, _mk("b_tan_diffr", "r1=1,r2=2",
        x -> -(x[1]-1.0)^2 + x[2]^2,
        x -> [x[1]^2 + x[2]^2 - 1.0, (x[1]-3.0)^2 + x[2]^2 - 4.0],
        fill(-6.0, 2), fill(6.0, 2), fill(-Inf, 2), zeros(2),
        [0.4, 0.4], [1.0, 0.0], Int[]))
    # B9: ellipse-circle external tangency at (2,0)
    push!(F, _mk("b_ellipse_circle", "tangent(2,0)",
        x -> -x[1],
        x -> [x[1]^2/4 + x[2]^2 - 1.0, (x[1]-3.0)^2 + x[2]^2 - 1.0],
        fill(-6.0, 2), fill(6.0, 2), fill(-Inf, 2), zeros(2),
        [1.0, 0.5], [2.0, 0.0], Int[]))
    # B10: parabola vs half-plane, second-order point contact at origin
    push!(F, _mk("b_parab_line", "order2",
        x -> x[2] + 0.5*x[1]^2,
        x -> [x[1]^2 - x[2], x[2]],
        fill(-2.0, 2), fill(2.0, 2), fill(-Inf, 2), zeros(2),
        [0.5, 0.3], [0.0, 0.0], Int[]))
    # B11: INTERNAL tangency, full-dimensional feasible set (new cell:
    # Slater holds globally, MFCQ still fails at the solution)
    push!(F, _mk("b_internal_tan", "fulldim",
        x -> -x[1],
        x -> [x[1]^2 + x[2]^2 - 4.0, 1.0 - ((x[1]-1.0)^2 + x[2]^2)],
        fill(-4.0, 2), fill(4.0, 2), fill(-Inf, 2), zeros(2),
        [-1.0, 0.5], [2.0, 0.0], Int[]))
    # B12: quartic point contact (4th-order geometry, PL still holds)
    push!(F, _mk("b_quartic", "order4",
        x -> x[2] + 0.5*x[1]^2,
        x -> [x[1]^4 - x[2], x[2]],
        fill(-2.0, 2), fill(2.0, 2), fill(-Inf, 2), zeros(2),
        [0.5, 0.3], [0.0, 0.0], Int[]))

    # -- vanishing gradients ------------------------------------------------
    # B13: cubic KKT-empty (grad h = 0 at x*, grad f outside its span)
    push!(F, _mk("b_cubic_empty", "h=x1^3",
        x -> 0.5*((x[1]-1.0)^2 + (x[2]-1.0)^2), x -> [x[1]^3],
        fill(-2.0, 2), fill(2.0, 2), zeros(1), zeros(1),
        [0.5, 0.5], [0.0, 1.0], [1];
        note = "KKT set empty; honest FJ expected"))
    # B14: squared curved manifold, KKT-empty at the unique minimizer
    push!(F, _mk("b_sqmanifold", "h=(x1+x2^2)^2",
        x -> x[1] + x[2]^2 + 0.5*(x[2]-1.0)^2, x -> [(x[1] + x[2]^2)^2],
        fill(-4.0, 2), fill(4.0, 2), zeros(1), zeros(1),
        [0.0, 0.5], [-1.0, 1.0], [1];
        note = "grad h == 0 on the whole feasible manifold"))

    # B15 control: degenerate crossing en route, REGULAR at the solution
    push!(F, _mk("b_axes_cross", "h=x1*x2",
        x -> x[1] + x[2] + 0.5*(x[1]^2 + x[2]^2), x -> [x[1]*x[2]],
        fill(-3.0, 2), fill(3.0, 2), zeros(1), zeros(1),
        [0.7, 0.4], [-1.0, 0.0], [1];
        note = "control: LICQ holds at the minimizers (+-)"))

    # -- cross-type cancellation (E5 pattern) --------------------------------
    # B16: curved E5: h = x1+x2^2 = 0 against g = -(x1+x2^2) <= 0
    push!(F, _mk("b_curved_e5", "curved",
        x -> -x[1], x -> [x[1] + x[2]^2, -(x[1] + x[2]^2)],
        fill(-2.0, 2), fill(2.0, 2), [0.0, -Inf], [0.0, 0.0],
        [0.3, 0.4], [0.0, 0.0], [1]))
    # B17: E5 doubled: equality against BOTH inequality directions
    push!(F, _mk("b_e5_doubled", "x1=0;+-x1<=0",
        x -> x[1] + 0.5*(x[2]-1.0)^2, x -> [x[1], -x[1], x[1]],
        fill(-2.0, 2), fill(2.0, 2), [0.0, -Inf, -Inf], [0.0, 0.0, 0.0],
        [0.5, 0.0], [0.0, 1.0], [1]))

    # -- real-world cell: water variants -------------------------------------
    let w = water_network(2.0, 1.852)
        push!(F, (name = "b_water_a2", params = "a=2,p=1.852", build = w.build,
                  starts = [fill(0.8, 6)], xstar = w.xstar, eq_rows = w.eq_rows,
                  lm = true, notes = "demand scaled"))
    end
    let w = water_network(1.0, 1.5)
        push!(F, (name = "b_water_p15", params = "a=1,p=1.5", build = w.build,
                  starts = [fill(0.5, 6)], xstar = w.xstar, eq_rows = w.eq_rows,
                  lm = true, notes = "stronger nonsmoothness"))
    end

    # B20: hybrid: tangency in (x1,x2) + opposing pair in x3 + regular x4
    push!(F, _mk("b_hybrid_r4", "tan+opp",
        x -> -(x[1]-1.0)^2 + x[2]^2 + 0.1*x[3] + 0.5*x[4]^2,
        x -> [x[1]^2 + x[2]^2 - 1.0, (x[1]-2.0)^2 + x[2]^2 - 1.0,
              x[3], -x[3]],
        fill(-4.0, 4), fill(4.0, 4), fill(-Inf, 4), zeros(4),
        [0.4, 0.3, 0.2, 0.5], [1.0, 0.0, 0.0, 0.0], Int[]))

    return F
end
