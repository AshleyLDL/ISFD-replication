# Orphaned-direction criterion at x\*, all 37 instances

Trap prediction: orphaned direction AND zero healthy rows.
Tier III collapses regardless (Corollary 1).

| instance | healthy rows | dying rows | orphaned dir | trap predicted | observed |
|---|---|---|---|---|---|
| product_redundant(q=1,a=1.0) | 1 | 1 | yes [0.0, 1.0] | no | certified (bounded y) |
| product_redundant(q=2,a=1.0) | 0 | 2 | yes [0.0, 1.0] | **TRAP** | PERMANENT collapse |
| product_redundant(q=3,a=1.0) | 0 | 2 | yes [0.0, 1.0] | **TRAP** | PERMANENT collapse |
| opposing_inequalities(d=4) | 8 | 0 | no | no | certified (bounded y) |
| tangent_circles(r=1.0,gamma=1.0) | 2 | 0 | no | no | certified (bounded y) |
| water_network(a=1.0,p=1.852) | 9 | 0 | no | no | certified (bounded y) |
| water_network(a=1.0,p=2.0) | 9 | 0 | no | no | certified (bounded y) |
| redundant_equalities(m=3,pattern=ones) | 3 | 0 | yes [0.0, 1.0] | no | certified (bounded y) |
| e1_rotated_opposing(th=30deg) | 4 | 0 | no | no | certified (bounded y) |
| e2_threefold(120deg) | 3 | 0 | no | no | certified (bounded y) |
| e3_extreme_scale(alpha=1;1e6) | 2 | 0 | yes [0.0, 1.0] | no | certified (bounded y) |
| e4_tangent_spheres(r=1,R3) | 2 | 0 | no | no | certified (bounded y) |
| e5_eq_redundant_ineq(h:x1=0;g:-x1<=0) | 2 | 0 | yes [0.0, 1.0] | no | TRANSIENT (27k it) then certified |
| e6_kkt_empty(h=x1^2) | 0 | 1 | yes [0.0, 1.0] | **TRAP** | collapse (Tier III) |
| e7_partial_vanishing(h1=x1+x2;h2=x1^2) | 1 | 1 | no | no | certified (bounded y) |
| e8_control_bounded(x1<=0 twice) | 2 | 0 | yes [0.0, 1.0] | no | certified (bounded y) |
| b_opp_d10(d=10) | 20 | 0 | no | no | certified (bounded y) |
| b_opp_d20(d=20) | 40 | 0 | no | no | certified (bounded y) |
| b_rotopp_r5(th=30/60deg) | 10 | 0 | no | no | certified (bounded y) |
| b_red_m6geo(m=6,geo) | 6 | 0 | yes [0.0, 1.0] | no | certified (bounded y) |
| b_rednl_m3(alpha=1;2;4) | 3 | 0 | yes [0.0, 1.0] | no | certified (bounded y) |
| b_ctrl_samedir(g,2g) | 2 | 0 | no | no | certified (bounded y) |
| b_eq_disguise(x1;x1(1+x2^2)) | 2 | 0 | yes [0.0, 1.0] | no | certified (bounded y) |
| b_tan_diffr(r1=1,r2=2) | 2 | 0 | no | no | certified (bounded y) |
| b_ellipse_circle(tangent(2,0)) | 2 | 0 | no | no | certified (bounded y) |
| b_parab_line(order2) | 2 | 0 | no | no | certified (bounded y) |
| b_internal_tan(fulldim) | 2 | 0 | no | no | certified (bounded y) |
| b_quartic(order4) | 2 | 0 | no | no | certified (bounded y) |
| b_cubic_empty(h=x1^3) | 0 | 1 | yes [0.0, 1.0] | **TRAP** | collapse (Tier III) |
| b_sqmanifold(h=(x1+x2^2)^2) | 0 | 1 | no | no | collapse (Tier III) |
| b_axes_cross(h=x1*x2) | 1 | 0 | yes [1.0, 0.0] | no | certified (bounded y) |
| b_curved_e5(curved) | 2 | 0 | no | no | certified (bounded y) |
| b_e5_doubled(x1=0;+-x1<=0) | 3 | 0 | yes [0.0, 1.0] | no | certified (bounded y) |
| b_water_a2(a=2,p=1.852) | 9 | 0 | no | no | certified (bounded y) |
| b_water_p15(a=1,p=1.5) | 9 | 0 | no | no | certified (bounded y) |
| b_hybrid_r4(tan+opp) | 4 | 0 | yes [0.0, 0.0, 0.0, 1.0] | no | certified (bounded y) |
| c37_kkt_empty_nonvanish(x1=0;x1-x2^2=0) | 2 | 0 | no | no | collapse (Tier III) |
