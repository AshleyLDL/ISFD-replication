# Runs satisfying feas <= 1e-06 and independent stationarity <= 0.0001

48 of 96 pilot runs qualify.

| family | params | start_id | solver | tol | status | iters | feas | stat | kkt_mult_norm | lambda0_bar_terminal |
|---|---|---|---|---|---|---|---|---|---|---|
| product_redundant | q=1;a=1.0 | 1 | IPOPT_brf0 | 1.00e-04 | first_order | 3 | 4.21e-10 | 3.60e-05 | 9.76e+06 | nan |
| product_redundant | q=1;a=1.0 | 1 | ISMFD | 1.00e-06 | KKT_success | 38 | 7.12e-13 | 7.34e-08 | 2.41e+01 | 3.98e-02 |
| product_redundant | q=1;a=1.0 | 1 | IPOPT_brf0 | 1.00e-06 | first_order | 3 | 4.21e-10 | 3.60e-05 | 9.76e+06 | nan |
| product_redundant | q=1;a=1.0 | 2 | ISMFD | 1.00e-06 | KKT_success | 37 | 1.79e-12 | 3.02e-07 | 5.54e+01 | 1.77e-02 |
| product_redundant | q=2;a=1.0 | 1 | ISMFD | 1.00e-06 | KKT_success | 223 | 1.00e-06 | 3.16e-08 | 5.11e+05 | 1.77e-06 |
| product_redundant | q=2;a=1.0 | 2 | ISMFD | 1.00e-06 | KKT_success | 121 | 9.98e-07 | 8.98e-08 | 2.82e+06 | 2.82e-07 |
| product_redundant | q=2;a=1.0 | 2 | IPOPT | 1.00e-06 | first_order | 11 | 4.30e-07 | 0.00e+00 | 9.44e+06 | nan |
| product_redundant | q=2;a=1.0 | 2 | IPOPT_brf0 | 1.00e-06 | first_order | 11 | 4.30e-07 | 5.16e-10 | 9.44e+06 | nan |
| product_redundant | q=3;a=1.0 | 1 | IPOPT | 1.00e-06 | first_order | 10 | 7.29e-07 | 7.72e-13 | 7.67e+05 | nan |
| product_redundant | q=3;a=1.0 | 1 | IPOPT_brf0 | 1.00e-06 | first_order | 10 | 7.29e-07 | 4.54e-12 | 7.67e+05 | nan |
| product_redundant | q=3;a=1.0 | 2 | IPOPT | 1.00e-06 | first_order | 12 | 8.25e-07 | 1.32e-10 | 4.91e+06 | nan |
| product_redundant | q=3;a=1.0 | 2 | IPOPT_brf0 | 1.00e-06 | first_order | 12 | 8.25e-07 | 4.35e-14 | 4.91e+06 | nan |
| opposing_inequalities | d=4 | 1 | IPOPT | 1.00e-04 | first_order | 27 | 3.85e-09 | 0.00e+00 | 8.18e+02 | nan |
| opposing_inequalities | d=4 | 1 | IPOPT_brf0 | 1.00e-04 | first_order | 52 | 3.62e-07 | 9.09e-13 | 6.15e+03 | nan |
| opposing_inequalities | d=4 | 1 | ISMFD | 1.00e-06 | KKT_success | 5 | 1.42e-07 | 2.58e-10 | 7.61e-01 | 2.47e-01 |
| opposing_inequalities | d=4 | 1 | IPOPT | 1.00e-06 | first_order | 18 | 6.95e-09 | 0.00e+00 | 9.28e+00 | nan |
| opposing_inequalities | d=4 | 1 | IPOPT_brf0 | 1.00e-06 | first_order | 36 | 2.14e-12 | 0.00e+00 | 5.44e+05 | nan |
| opposing_inequalities | d=4 | 2 | ISMFD | 1.00e-04 | KKT_success | 6 | 5.53e-10 | 1.65e-09 | 1.88e+00 | 9.12e-02 |
| opposing_inequalities | d=4 | 2 | IPOPT | 1.00e-04 | first_order | 37 | 3.10e-09 | 0.00e+00 | 8.10e+02 | nan |
| opposing_inequalities | d=4 | 2 | IPOPT_brf0 | 1.00e-04 | first_order | 37 | 3.81e-14 | 0.00e+00 | 4.77e+08 | nan |
| opposing_inequalities | d=4 | 2 | ISMFD | 1.00e-06 | KKT_success | 6 | 5.53e-10 | 1.65e-09 | 1.88e+00 | 9.12e-02 |
| opposing_inequalities | d=4 | 2 | IPOPT | 1.00e-06 | first_order | 26 | 2.75e-10 | 0.00e+00 | 9.22e+00 | nan |
| opposing_inequalities | d=4 | 2 | IPOPT_brf0 | 1.00e-06 | first_order | 35 | 1.01e-16 | 0.00e+00 | 6.07e+10 | nan |
| tangent_circles | r=1.0;gamma=1.0 | 1 | ISMFD | 1.00e-04 | KKT_success | 9 | 9.33e-08 | 9.74e-05 | 3.45e-05 | 1.00e+00 |
| tangent_circles | r=1.0;gamma=1.0 | 1 | IPOPT | 1.00e-04 | first_order | 13 | 6.41e-09 | 1.03e-05 | 3.88e+02 | nan |
| tangent_circles | r=1.0;gamma=1.0 | 1 | ISMFD | 1.00e-06 | KKT_success | 15 | 1.26e-10 | 7.02e-07 | 7.95e-01 | 3.86e-01 |
| tangent_circles | r=1.0;gamma=1.0 | 1 | IPOPT | 1.00e-06 | first_order | 14 | 5.48e-11 | 1.31e-08 | 9.09e+00 | nan |
| tangent_circles | r=1.0;gamma=1.0 | 1 | IPOPT_brf0 | 1.00e-06 | first_order | 33 | 0.00e+00 | 2.22e-16 | 4.32e+09 | nan |
| tangent_circles | r=1.0;gamma=1.0 | 2 | ISMFD | 1.00e-04 | KKT_success | 10 | 5.88e-10 | 7.92e-05 | 1.16e+00 | 3.01e-01 |
| tangent_circles | r=1.0;gamma=1.0 | 2 | IPOPT | 1.00e-04 | first_order | 12 | 1.59e-10 | 1.04e-05 | 8.80e+02 | nan |
| tangent_circles | r=1.0;gamma=1.0 | 2 | IPOPT | 1.00e-06 | first_order | 11 | 1.12e-09 | 2.80e-07 | 9.09e+00 | nan |
| water_network | a=1.0;p=1.852 | 1 | IPOPT | 1.00e-04 | first_order | 10 | 1.62e-11 | 8.41e-05 | 9.40e+01 | nan |
| water_network | a=1.0;p=1.852 | 1 | ISMFD | 1.00e-06 | KKT_success | 43 | 2.15e-07 | 1.42e-07 | 8.03e-01 | 4.75e-01 |
| water_network | a=1.0;p=1.852 | 1 | IPOPT | 1.00e-06 | first_order | 18 | 1.98e-08 | 9.72e-06 | 1.57e+04 | nan |
| water_network | a=1.0;p=1.852 | 1 | IPOPT_brf0 | 1.00e-06 | first_order | 15 | 6.34e-11 | 2.09e-06 | 3.33e+04 | nan |
| water_network | a=1.0;p=1.852 | 2 | IPOPT | 1.00e-04 | first_order | 18 | 2.51e-09 | 1.64e-05 | 4.93e+03 | nan |
| water_network | a=1.0;p=1.852 | 2 | ISMFD | 1.00e-06 | KKT_success | 39 | 9.56e-07 | 8.86e-07 | 7.37e-01 | 4.61e-01 |
| water_network | a=1.0;p=1.852 | 2 | IPOPT | 1.00e-06 | first_order | 20 | 1.02e-15 | 3.05e-05 | 9.94e+10 | nan |
| water_network | a=1.0;p=2.0 | 1 | IPOPT | 1.00e-04 | first_order | 50 | 6.66e-16 | 1.82e-05 | 7.21e+05 | nan |
| water_network | a=1.0;p=2.0 | 1 | IPOPT_brf0 | 1.00e-04 | first_order | 21 | 5.60e-13 | 1.82e-05 | 5.53e+05 | nan |
| water_network | a=1.0;p=2.0 | 1 | ISMFD | 1.00e-06 | KKT_success | 34 | 7.40e-07 | 4.08e-08 | 9.33e-01 | 4.36e-01 |
| water_network | a=1.0;p=2.0 | 1 | IPOPT_brf0 | 1.00e-06 | first_order | 35 | 3.60e-11 | 1.82e-07 | 7.16e+04 | nan |
| water_network | a=1.0;p=2.0 | 2 | IPOPT | 1.00e-04 | first_order | 17 | 7.72e-09 | 2.49e-05 | 1.50e+04 | nan |
| water_network | a=1.0;p=2.0 | 2 | IPOPT_brf0 | 1.00e-04 | first_order | 8 | 1.18e-10 | 1.81e-05 | 8.55e+06 | nan |
| water_network | a=1.0;p=2.0 | 2 | ISMFD | 1.00e-06 | KKT_success | 43 | 1.98e-07 | 8.23e-08 | 8.67e-01 | 4.64e-01 |
| water_network | a=1.0;p=2.0 | 2 | IPOPT_brf0 | 1.00e-06 | first_order | 8 | 3.73e-11 | 1.36e-07 | 8.55e+06 | nan |
| redundant_equalities | m=3;pattern=ones | 1 | ISMFD | 1.00e-06 | KKT_success | 19 | 8.89e-07 | 8.07e-09 | 3.33e-01 | 6.34e-01 |
| redundant_equalities | m=3;pattern=ones | 2 | ISMFD | 1.00e-06 | KKT_success | 20 | 8.27e-07 | 2.41e-09 | 3.33e-01 | 6.34e-01 |
