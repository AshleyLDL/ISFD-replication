# Degenerate-families validation report

Conventions: inequality rows c(x) <= 0; L = f + y'c;
ACT_TOL = 1.0e-6, RANK_TOL = 1.0e-8.

| result | test | detail |
|---|---|---|
| PASS | exact solution: redundant_equalities(m=3,pattern=ones) | feas=0.00e+00, stationarity with analytic y*=0.00e+00 |
| PASS | exact solution: product_redundant(q=2,a=1.0) | feas=0.00e+00, stationarity with analytic y*=0.00e+00 |
| PASS | exact solution: product_redundant(q=1,a=1.0) | feas=0.00e+00, stationarity with analytic y*=0.00e+00 |
| PASS | exact solution: tangent_circles(r=1.0,gamma=1.0) | feas=0.00e+00, stationarity with analytic y*=0.00e+00 |
| PASS | exact solution: opposing_inequalities(d=4) | feas=0.00e+00, stationarity with analytic y*=0.00e+00 |
| PASS | exact solution: product_redundant(q=3,a=1.0) | feas=0.00e+00, stationarity with analytic y*=0.00e+00 |
| PASS | exact solution: water_network(a=1.0,p=1.852) | feas=0.00e+00, stationarity with analytic y*=0.00e+00 |
| PASS | MFCQ fails: redundant_equalities(m=3,pattern=ones) | rank(J_eq)=1 of 3 rows; MFCQ-LP t*=1.00e+00 |
| PASS | MFCQ fails: product_redundant(q=2,a=1.0) | rank(J_eq)=0 of 2 rows; MFCQ-LP t*=1.00e+00 |
| PASS | MFCQ fails: product_redundant(q=1,a=1.0) | rank(J_eq)=1 of 2 rows; MFCQ-LP t*=1.00e+00 |
| PASS | MFCQ fails: tangent_circles(r=1.0,gamma=1.0) | rank(J_eq)=0 of 0 rows; MFCQ-LP t*=3.11e-10 |
| PASS | MFCQ fails: opposing_inequalities(d=4) | rank(J_eq)=0 of 0 rows; MFCQ-LP t*=-1.24e-08 |
| PASS | MFCQ fails: product_redundant(q=3,a=1.0) | rank(J_eq)=0 of 2 rows; MFCQ-LP t*=1.00e+00 |
| PASS | MFCQ fails: water_network(a=1.0,p=1.852) | rank(J_eq)=5 of 6 rows; MFCQ-LP t*=-1.57e-10 |
| PASS | unbounded multiplier direction: redundant_equalities(m=3,pattern=ones) | recession-LP objective=1.000e+00 (0 would mean bounded) |
| PASS | unbounded multiplier direction: product_redundant(q=2,a=1.0) | recession-LP objective=1.000e+00 (0 would mean bounded) |
| PASS | unbounded multiplier direction: product_redundant(q=1,a=1.0) | recession-LP objective=1.000e+00 (0 would mean bounded) |
| PASS | unbounded multiplier direction: tangent_circles(r=1.0,gamma=1.0) | recession-LP objective=2.000e+00 (0 would mean bounded) |
| PASS | unbounded multiplier direction: opposing_inequalities(d=4) | recession-LP objective=8.000e+00 (0 would mean bounded) |
| PASS | unbounded multiplier direction: product_redundant(q=3,a=1.0) | recession-LP objective=1.000e+00 (0 would mean bounded) |
| PASS | unbounded multiplier direction: water_network(a=1.0,p=1.852) | recession-LP objective=1.000e+00 (0 would mean bounded) |
| PASS | PL ratio, q=1 (s=0 slice) | rho(u,0)=[1.0, 1.0, 1.0, 1.0]; rho(1e-2,0.5)=1.2500 >= 1 |
| PASS | PL decay, q=2 (slope 2q-2 = 2) | log-log slope=2.0000, rho(1e-4)=4.00e-08 |
| PASS | PL decay, q=3 (slope 2q-2 = 4) | log-log slope=4.0000, rho(1e-4)=9.00e-16 |
| PASS | PL decay, tangent circles (rho ~ 8 x2^2) | slope=2.0000, rho/x2^2 at 1e-4 = 8.0000 |
| PASS | water network exact solution | feas=0.00e+00, obj=1.000000000000 (= a^p) |

**26 passed, 0 failed.**
