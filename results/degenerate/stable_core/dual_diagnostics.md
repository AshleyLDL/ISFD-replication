# Offline dual diagnostics (smoke runs)

m_rep = 1/λ̄0 - 1; m_min = min certificate functional; Q = m_rep / max(m_min, 1e-14); λ̄0_max from D1.

## P1_1  (KKT_success, 14 it)

| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 5.7e-01 | 0.242 | 3.13e+00 | 1.000 | 0.536 | 8.65e-01 | 3.62 | tracks-min-branch |
| 4 | 8.8e-06 | 0.000 | 5.53e+04 | NaN | NaN | Inf | 0.00 | diag-LP-failed(prox-nonlinear regime) |
| 8 | 3.0e-06 | 0.010 | 1.02e+02 | NaN | NaN | Inf | 0.00 | diag-LP-failed(prox-nonlinear regime) |
| 11 | 3.6e-06 | 0.224 | 3.46e+00 | NaN | NaN | Inf | 0.00 | diag-LP-failed(prox-nonlinear regime) |
| 14 | 1.9e-07 | 0.224 | 3.46e+00 | NaN | NaN | Inf | 0.00 | diag-LP-failed(prox-nonlinear regime) |

## P2_1  (KKT_success, 14 it)

| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 5.7e-01 | 0.549 | 8.20e-01 | 1.000 | 1.000 | 1.33e-10 | 6148659997.13 | other-branch |
| 4 | 3.9e-03 | 0.551 | 8.16e-01 | 1.000 | 0.549 | 8.10e-01 | 1.01 | tracks-min-branch |
| 8 | 7.7e-05 | 0.551 | 8.16e-01 | 1.000 | 0.550 | 8.16e-01 | 1.00 | tracks-min-branch |
| 11 | 6.0e-06 | 0.551 | 8.16e-01 | 1.000 | 0.550 | 8.16e-01 | 1.00 | tracks-min-branch |
| 14 | 7.1e-07 | 0.551 | 8.16e-01 | 1.000 | 0.550 | 8.16e-01 | 1.00 | tracks-min-branch |

## P3_1  (MAX_ITER, 5000 it)

| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 6.6e-01 | 0.000 | 1.30e+06 | 0.676 | 0.194 | 4.11e+00 | 317402.50 | other-branch |
| 1251 | 4.1e-01 | 0.227 | 3.41e+00 | 0.410 | 0.410 | 5.00e-01 | 6.82 | tracks-min-branch |
| 2500 | 4.1e-01 | 0.227 | 3.41e+00 | 0.410 | 0.410 | 5.00e-01 | 6.82 | tracks-min-branch |
| 3750 | 4.1e-01 | 0.227 | 3.41e+00 | 0.410 | 0.410 | 5.00e-01 | 6.82 | tracks-min-branch |
| 5000 | 4.1e-01 | 0.227 | 3.41e+00 | 0.410 | 0.410 | 5.00e-01 | 6.82 | tracks-min-branch |

## P4_1  (MAX_ITER, 5000 it)

| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 7.2e-01 | 0.000 | 1.17e+05 | 0.993 | 0.335 | 1.98e+00 | 59079.92 | other-branch |
| 1251 | 1.2e-06 | 0.000 | 1.34e+06 | 0.000 | 0.000 | Inf | 0.00 | no-bounded-branch(delta) |
| 2500 | 1.2e-06 | 0.000 | 1.33e+06 | 0.000 | 0.000 | Inf | 0.00 | no-bounded-branch(delta) |
| 3750 | 1.2e-06 | 0.000 | 1.31e+06 | 0.000 | 0.000 | Inf | 0.00 | no-bounded-branch(delta) |
| 5000 | 1.2e-06 | 0.000 | 1.30e+06 | 0.000 | 0.000 | Inf | 0.00 | no-bounded-branch(delta) |

## P5_1  (KKT_success, 21 it)

| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 8.6e-01 | 0.436 | 1.29e+00 | 1.000 | 1.000 | 8.78e-11 | 14712828245.32 | other-branch |
| 6 | 1.1e-01 | 0.479 | 1.09e+00 | 1.000 | 0.567 | 7.63e-01 | 1.43 | tracks-min-branch |
| 11 | 2.2e-03 | 0.484 | 1.07e+00 | 1.000 | 0.504 | 9.82e-01 | 1.09 | tracks-min-branch |
| 16 | 1.7e-05 | 0.484 | 1.07e+00 | 1.000 | 0.503 | 9.87e-01 | 1.08 | tracks-min-branch |
| 21 | 1.4e-07 | 0.484 | 1.07e+00 | 1.000 | 0.503 | 9.88e-01 | 1.08 | tracks-min-branch |

## P6_1  (MAX_ITER, 5000 it)

| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 6.0e-01 | 0.000 | 4.67e+05 | 1.000 | 0.996 | 6.14e-11 | 7599451824599596.00 | other-branch |
| 1251 | 2.9e-01 | 0.286 | 2.50e+00 | 0.583 | 0.582 | Inf | 0.00 | no-bounded-branch(delta) |
| 2500 | 2.9e-01 | 0.286 | 2.50e+00 | 0.583 | 0.582 | Inf | 0.00 | no-bounded-branch(delta) |
| 3750 | 2.9e-01 | 0.286 | 2.50e+00 | 0.583 | 0.582 | Inf | 0.00 | no-bounded-branch(delta) |
| 5000 | 2.9e-01 | 0.286 | 2.50e+00 | 0.583 | 0.582 | Inf | 0.00 | no-bounded-branch(delta) |

## P7_4  (KKT_success, 27 it)

| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 7.5e+00 | 0.578 | 7.30e-01 | 1.000 | 1.000 | 3.01e-11 | 24239984629.29 | other-branch |
| 8 | 2.1e-01 | 0.376 | 1.66e+00 | 1.000 | 0.455 | 1.20e+00 | 1.38 | tracks-min-branch |
| 14 | 1.9e-02 | 0.376 | 1.66e+00 | 1.000 | 0.404 | 1.47e+00 | 1.13 | tracks-min-branch |
| 20 | 1.3e-04 | 0.376 | 1.66e+00 | 1.000 | 0.398 | 1.51e+00 | 1.10 | tracks-min-branch |
| 27 | 9.3e-07 | 0.376 | 1.66e+00 | 1.000 | 0.398 | 1.51e+00 | 1.10 | tracks-min-branch |

## P7_6  (MAX_ITER, 5000 it)

| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 3.3e+07 | 0.205 | 3.88e+00 | 1.000 | 0.999 | Inf | 0.00 | no-bounded-branch(delta) |
| 1251 | 6.9e-01 | 0.470 | 1.13e+00 | 1.000 | 0.534 | 8.72e-01 | 1.29 | tracks-min-branch |
| 2500 | 6.9e-01 | 0.470 | 1.13e+00 | 1.000 | 0.533 | 8.72e-01 | 1.29 | tracks-min-branch |
| 3750 | 6.9e-01 | 0.470 | 1.13e+00 | 1.000 | 0.533 | 8.72e-01 | 1.29 | tracks-min-branch |
| 5000 | 6.8e-01 | 0.470 | 1.13e+00 | 1.000 | 0.533 | 8.73e-01 | 1.29 | tracks-min-branch |

## P8_1  (KKT_success, 18 it)

| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 4.2e-01 | 0.293 | 2.41e+00 | 1.000 | 0.469 | 1.13e+00 | 2.13 | tracks-min-branch |
| 5 | 1.5e-02 | 0.308 | 2.24e+00 | 1.000 | 0.313 | 2.19e+00 | 1.03 | tracks-min-branch |
| 10 | 2.0e-04 | 0.309 | 2.24e+00 | 1.000 | 0.305 | 2.24e+00 | 1.00 | tracks-min-branch |
| 14 | 1.5e-05 | 0.309 | 2.24e+00 | 1.000 | 0.309 | 2.24e+00 | 1.00 | tracks-min-branch |
| 18 | 8.6e-07 | 0.309 | 2.24e+00 | 1.000 | 0.309 | 2.24e+00 | 1.00 | tracks-min-branch |

## ctrl_I_1  (KKT_success, 14 it)

| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 5.7e-01 | 0.413 | 1.42e+00 | 1.000 | 1.000 | 5.89e-11 | 24096964064.52 | other-branch |
| 4 | 2.9e-03 | 0.414 | 1.41e+00 | NaN | NaN | Inf | 0.00 | diag-LP-failed(prox-nonlinear regime) |
| 8 | 5.8e-05 | 0.414 | 1.41e+00 | NaN | NaN | Inf | 0.00 | diag-LP-failed(prox-nonlinear regime) |
| 11 | 3.0e-06 | 0.414 | 1.41e+00 | NaN | NaN | Inf | 0.00 | diag-LP-failed(prox-nonlinear regime) |
| 14 | 1.6e-07 | 0.414 | 1.41e+00 | NaN | NaN | Inf | 0.00 | diag-LP-failed(prox-nonlinear regime) |

## ctrl_trap_1  (KKT_success, 223 it)

| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 2.8e-01 | 0.309 | 2.24e+00 | 1.000 | 0.437 | 1.29e+00 | 1.73 | tracks-min-branch |
| 56 | 3.9e-06 | 0.000 | 1.46e+05 | 1.000 | 0.000 | 1.46e+05 | 1.00 | tracks-min-branch |
| 112 | 2.0e-06 | 0.000 | 2.87e+05 | 1.000 | 0.000 | 2.87e+05 | 1.00 | tracks-min-branch |
| 168 | 1.3e-06 | 0.000 | 4.26e+05 | 1.000 | 0.000 | 4.26e+05 | 1.00 | tracks-min-branch |
| 223 | 1.0e-06 | 0.000 | 5.64e+05 | 1.000 | 0.000 | 5.64e+05 | 1.00 | tracks-min-branch |

## ctrl_III_1  (KKT_success, 198 it)

| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 3.6e-01 | 0.484 | 1.07e+00 | 1.000 | 0.693 | 4.42e-01 | 2.42 | tracks-min-branch |
| 50 | 3.9e-06 | 0.005 | 2.04e+02 | 1.000 | 0.005 | 2.04e+02 | 1.00 | tracks-min-branch |
| 100 | 2.0e-06 | 0.003 | 2.86e+02 | 1.000 | 0.003 | 2.86e+02 | 1.00 | tracks-min-branch |
| 149 | 1.3e-06 | 0.003 | 3.48e+02 | 1.000 | 0.003 | 3.48e+02 | 1.00 | tracks-min-branch |
| 198 | 1.0e-06 | 0.002 | 4.01e+02 | 1.000 | 0.002 | 4.01e+02 | 1.00 | tracks-min-branch |

