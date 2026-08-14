# Stable-core suite — frozen manifest (60 instances)

| id | template | params | n | ncon | tier | mechanism |
|---|---|---|---|---|---|---|
| P1_1 | P1_zero_grad_redundant | p=2,nu=2,r=[1.0, 0.5] | 4 | 3 | 2 | zero-gradient row (r'h)^2: free equality multiplier at x* |
| P1_2 | P1_zero_grad_redundant | p=3,nu=2,r=[1.0, 0.5] | 4 | 3 | 2 | zero-gradient row (r'h)^3: free equality multiplier at x* |
| P1_3 | P1_zero_grad_redundant | p=4,nu=2,r=[1.0, 0.5] | 4 | 3 | 2 | zero-gradient row (r'h)^4: free equality multiplier at x* |
| P1_4 | P1_zero_grad_redundant | p=2,nu=3,r=[1.0, -0.5, 0.25] | 6 | 4 | 2 | zero-gradient row (r'h)^2: free equality multiplier at x* |
| P1_5 | P1_zero_grad_redundant | p=3,nu=3,r=[0.5, 1.0, 0.5] | 6 | 4 | 2 | zero-gradient row (r'h)^3: free equality multiplier at x* |
| P1_6 | P1_zero_grad_redundant | p=4,nu=2,r=[-1.0, 1.0] | 6 | 3 | 2 | zero-gradient row (r'h)^4: free equality multiplier at x* |
| P2_1 | P2_dependent_nonvanishing | eta=0.5,alpha=[1.0, 1.0],rows=1 | 5 | 3 | 2 | dependent row grad = J_core'alpha: explicit null vector (alpha,-1) |
| P2_2 | P2_dependent_nonvanishing | eta=1.0,alpha=[1.0, -0.5],rows=1 | 5 | 3 | 2 | dependent row grad = J_core'alpha: explicit null vector (alpha,-1) |
| P2_3 | P2_dependent_nonvanishing | eta=2.0,alpha=[1.0, 0.5, -0.25],rows=1 | 6 | 4 | 2 | dependent row grad = J_core'alpha: explicit null vector (alpha,-1) |
| P2_4 | P2_dependent_nonvanishing | eta=0.5,alpha=[0.25, 1.0, 0.5],rows=1 | 6 | 4 | 2 | dependent row grad = J_core'alpha: explicit null vector (alpha,-1) |
| P2_5 | P2_dependent_nonvanishing | eta=1.0,alpha=[2.0, 1.0],rows=2 | 5 | 4 | 2 | dependent row grad = J_core'alpha: explicit null vector (alpha,-1) |
| P2_6 | P2_dependent_nonvanishing | eta=2.0,alpha=[1.0, 1.0, 1.0],rows=2 | 6 | 5 | 2 | dependent row grad = J_core'alpha: explicit null vector (alpha,-1) |
| P3_1 | P3_opposing_inequalities | eta=0.3,r=[1.0, 0.5],pairs=1 | 5 | 4 | 2 | opposing pair(s): nonnegative abnormal ray (1,1) per pair |
| P3_2 | P3_opposing_inequalities | eta=1.0,r=[1.0, -1.0],pairs=1 | 5 | 4 | 2 | opposing pair(s): nonnegative abnormal ray (1,1) per pair |
| P3_3 | P3_opposing_inequalities | eta=0.3,r=[1.0, 0.5, 0.25],pairs=1 | 6 | 5 | 2 | opposing pair(s): nonnegative abnormal ray (1,1) per pair |
| P3_4 | P3_opposing_inequalities | eta=1.0,r=[0.5, -1.0, 0.5],pairs=1 | 6 | 5 | 2 | opposing pair(s): nonnegative abnormal ray (1,1) per pair |
| P3_5 | P3_opposing_inequalities | eta=0.3,r=[1.0, 0.0],pairs=2 | 5 | 6 | 2 | opposing pair(s): nonnegative abnormal ray (1,1) per pair |
| P3_6 | P3_opposing_inequalities | eta=1.0,r=[1.0, 1.0, -0.5],pairs=2 | 6 | 7 | 2 | opposing pair(s): nonnegative abnormal ray (1,1) per pair |
| P4_1 | P4_cross_type | nu=2,r=[1.0, 0.5],both=false | 5 | 4 | 2 | cross-type ray: +t on redundant equality, +t on its negated inequality |
| P4_2 | P4_cross_type | nu=2,r=[1.0, -1.0],both=false | 5 | 4 | 2 | cross-type ray: +t on redundant equality, +t on its negated inequality |
| P4_3 | P4_cross_type | nu=3,r=[1.0, 0.5, 0.25],both=false | 6 | 5 | 2 | cross-type ray: +t on redundant equality, +t on its negated inequality |
| P4_4 | P4_cross_type | nu=3,r=[0.25, -0.5, 1.0],both=false | 6 | 5 | 2 | cross-type ray: +t on redundant equality, +t on its negated inequality |
| P4_5 | P4_cross_type | nu=2,r=[2.0, 1.0],both=true | 5 | 5 | 2 | cross-type ray: +t on redundant equality, +t on its negated inequality |
| P4_6 | P4_cross_type | nu=3,r=[1.0, 1.0, 1.0],both=true | 6 | 6 | 2 | cross-type ray: +t on redundant equality, +t on its negated inequality |
| P5_1 | P5_rank_deficient_bundle | nu=3,mdeg=2,rankD=1 | 6 | 5 | 2 | left-null xi of D: xi' J_deg(x*) = (xi'D) J_core = 0 |
| P5_2 | P5_rank_deficient_bundle | nu=3,mdeg=2,rankD=1 | 6 | 5 | 2 | left-null xi of D: xi' J_deg(x*) = (xi'D) J_core = 0 |
| P5_3 | P5_rank_deficient_bundle | nu=3,mdeg=3,rankD=1 | 6 | 6 | 2 | left-null xi of D: xi' J_deg(x*) = (xi'D) J_core = 0 |
| P5_4 | P5_rank_deficient_bundle | nu=2,mdeg=3,rankD=1 | 5 | 5 | 2 | left-null xi of D: xi' J_deg(x*) = (xi'D) J_core = 0 |
| P5_5 | P5_rank_deficient_bundle | nu=2,mdeg=3,rankD=1 | 5 | 5 | 2 | left-null xi of D: xi' J_deg(x*) = (xi'D) J_core = 0 |
| P5_6 | P5_rank_deficient_bundle | nu=3,mdeg=2,rankD=1 | 6 | 5 | 2 | left-null xi of D: xi' J_deg(x*) = (xi'D) J_core = 0 |
| P6_1 | P6_bound_anchored | nv=2,nw=0,block=pair | 3 | 3 | 2 | bound-anchored core; opposing pair on phi(h1) |
| P6_2 | P6_bound_anchored | nv=3,nw=0,block=pair | 4 | 3 | 2 | bound-anchored core; opposing pair on phi(h1) |
| P6_3 | P6_bound_anchored | nv=4,nw=0,block=pow2 | 5 | 2 | 2 | bound-anchored core; zero-gradient row h1^2 |
| P6_4 | P6_bound_anchored | nv=2,nw=1,block=pair | 4 | 3 | 2 | bound-anchored core; opposing pair on phi(h1) |
| P6_5 | P6_bound_anchored | nv=3,nw=1,block=pow2 | 5 | 2 | 2 | bound-anchored core; zero-gradient row h1^2 |
| P6_6 | P6_bound_anchored | nv=4,nw=1,block=pair | 6 | 3 | 2 | bound-anchored core; opposing pair on phi(h1) |
| P7_1 | P7_embedding | n=4,th=0.524,s=(1.0, 1.0),blk=P2 | 4 | 3 | 2 | embedded P2 block under rotation/scaling |
| P7_2 | P7_embedding | n=8,th=0.628,s=(1.0, 1.0),blk=P4 | 8 | 5 | 2 | embedded P4 block under rotation/scaling |
| P7_3 | P7_embedding | n=16,th=0.449,s=(1.0, 1.0),blk=P3 | 16 | 8 | 2 | embedded P3 block under rotation/scaling |
| P7_4 | P7_embedding | n=20,th=0.349,s=(1.0, 1.0),blk=P2 | 20 | 9 | 2 | embedded P2 block under rotation/scaling |
| P7_5 | P7_embedding | n=6,th=0.524,s=(0.001, 0.001),blk=P4 | 6 | 5 | 2 | embedded P4 block under rotation/scaling |
| P7_6 | P7_embedding | n=6,th=0.524,s=(0.001, 1000.0),blk=P2 | 6 | 4 | 2 | embedded P2 block under rotation/scaling |
| P8_1 | P8_network_cycle | nodes=4,edges=5,act=[2, 4],eps=0.5 | 5 | 4 | 2 | incidence rank deficiency: A'1 = 0 gives node-potential ray |
| P8_2 | P8_network_cycle | nodes=4,edges=5,act=[2, 4],eps=1.0 | 5 | 4 | 2 | incidence rank deficiency: A'1 = 0 gives node-potential ray |
| P8_3 | P8_network_cycle | nodes=4,edges=5,act=[2, 3],eps=0.5 | 5 | 4 | 2 | incidence rank deficiency: A'1 = 0 gives node-potential ray |
| P8_4 | P8_network_cycle | nodes=5,edges=7,act=[5, 7],eps=0.5 | 7 | 5 | 2 | incidence rank deficiency: A'1 = 0 gives node-potential ray |
| P8_5 | P8_network_cycle | nodes=5,edges=7,act=[2, 4],eps=1.0 | 7 | 5 | 2 | incidence rank deficiency: A'1 = 0 gives node-potential ray |
| P8_6 | P8_network_cycle | nodes=5,edges=7,act=[7],eps=0.5 | 7 | 5 | 2 | incidence rank deficiency: A'1 = 0 gives node-potential ray |
| ctrl_I_1 | CTRL_I | P2 core, no deg | 5 | 2 | 1 | core only: LICQ at x* |
| ctrl_I_2 | CTRL_I | bound-anchored core, no deg | 4 | 1 | 1 | core + bounds only |
| ctrl_I_3 | CTRL_I | rotated core n=8, no deg | 8 | 3 | 1 | rotated core only |
| ctrl_I_4 | CTRL_I | network, redundant row removed | 5 | 3 | 1 | full-row-rank incidence subset |
| ctrl_trap_1 | CTRL_TRAP | p=2,a=2.0,rot=false,v=false | 2 | 2 | 2 | orphaned direction + zero healthy rows: permanent-collapse prediction |
| ctrl_trap_2 | CTRL_TRAP | p=3,a=0.5,rot=false,v=false | 2 | 2 | 2 | orphaned direction + zero healthy rows: permanent-collapse prediction |
| ctrl_trap_3 | CTRL_TRAP | p=2,a=1.0,rot=true,v=false | 2 | 2 | 2 | orphaned direction + zero healthy rows: permanent-collapse prediction |
| ctrl_trap_4 | CTRL_TRAP | p=2,a=1.0,rot=false,v=true | 3 | 2 | 2 | trap block + bound anchor probe (tests hypothesis (T)) |
| ctrl_III_1 | CTRL_III | squared linear form, rotated direction | 2 | 1 | 3 | grad h = 2*l*grad l = 0 on manifold; grad f(0)=0.8*grad l not in {0} |
| ctrl_III_2 | CTRL_III | cubic vanishing row | 2 | 1 | 3 | cubic: grad h(0)=0, grad f(0) = -0.6*grad l /= 0 |
| ctrl_III_3 | CTRL_III | parallel nonvanishing rows (c37-generalized) | 2 | 2 | 3 | rows (1,0) and (2,0) parallel nonvanishing; grad f=(0,1) outside span |
| ctrl_III_4 | CTRL_III | squared curved manifold, x* off origin | 2 | 1 | 3 | grad h = 0 on the whole curved manifold; grad f(x*) = (1,2) not in {0} |

Counts: total 60; positive Tier-II 48; Tier-I controls 4; Tier-II negative controls 4; Tier-III controls 4.
