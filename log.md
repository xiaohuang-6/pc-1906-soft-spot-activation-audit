# Work Log — PC-1906 Audit, Repair, and Re-Analysis

1. **Duplicate check:** Queried `OpenRSI-Foundation/physics-commons` issues for `"PC-1906"` (0 matching issues).
2. **Archive audit (`512` replicas, `4` shards, `L=48`, `t_max_recorded=53729`):**
   - Confirmed shared `fam06` `solve.cpp` (`yielding()` branch) with `PC-1861` (`#7383`), adapted to imposed shear rate (`loading = 10^{-5 + (idx%6)*0.5}`, `T = sh * 0.006`, `mean(s) == t*loading - eps`).
   - Found critical line 58 bug (`un() >= -expm1(-pow(gap, 1.5)/T)`): all 384 finite-`T` replicas saturate (`17,694,719,996/17,694,720,000` at `T=0.006, 0.012`; `17,694,719,963/17,694,720,000` at `T=0.018`; only 4, 4, and 37 missed events, exclusively in smallest gap bins `1..6`), final block `ne=13,264,128`, `mech=0`, `maxact=276,336`, collapsing `sigma_end` to `1.25 * rate` (`max rel err = 1.265e-09`).
   - Found `[-3,3]` truncated Eshelby kernel bug (`G(0,0)=-1.164758`, `L1_off=1.7170` vs `7.1860` Picard, `G_hat(1,0)-G_hat(1,1)=-0.001665` vs `+1.572190` Picard — 944x smaller, wrong sign), insufficient strain at `rate=1e-5` (`gamma_end=0.537 < sigma_c`), unnormalized block `max_activity`, `dt=1` sweep mixing, unlogged tail `53729..60000`, `gap==0` bin boundary mismatch, and missing `:-inf` check.
3. **Repair & validation (`submission/solve_fixed.cpp.gz`):**
   - Built exact event-driven inhomogeneous-Poisson continuous-time KMC using scaled upper incomplete gamma `exp(z)*Gamma(2/3, z)` (series for `z<1.5`, Legendre continued fraction for `z>=1.5`, 8-pt Gauss-Legendre for `Delta z < 0.05`) + progressive-bracket safeguarded Newton-Raphson + exact competing-process site selection + instantaneous athermal avalanches + exact strain-rate unloading `G_sr = G - 1/N`.
   - Caught and fixed two bugs via `--mode selftest` during development (missing `z^a` factor in Legendre CF and `term=1/a` initialization in lower-gamma series), then verified `q_seg` to `1.8e-16..5.4e-15` relative error against smooth `u=x^2` quadrature.
   - Compiled cleanly with `g++ -O3 -std=c++17 -Wall -Wextra -fopenmp` (zero warnings).
   - Verified archive parity (`sh0_rep0`, `sh0_rep1`, `sh3_rep0` exact bit-for-bit; `sh1_rep0` exact on `samples`, `events`, 81/82 trace rows, `8.13e-20` at `t=1`).
   - Validated `isolated` KMC against analytical `P_mech = exp(-Lambda_inf)` and exact `E[x_act]` across 15 `(T, rate)` points (`max_abs_err_f = 0.00419`, `max_rel_err_xact = 0.00849`).
4. **Production runs (`258` datasets, `1,488` replicas, `max_kmc_stress_err = 1.069e-13`, `max_stress_err = 4.017e-12`):**
   - Suite A: `sweep` `buggy` vs `arrhenius` (`sync`/`async`), `trunc` vs `picard`, `age=0` & `0.45`.
   - Suite B: `isolated` exact theory validation (`T=0.006, 0.018`, `Lambda_inf in [0.094, 2980.8]`).
   - Suite C: `picard` `(T, gamma_dot)` phase diagram (`T=0..0.050`, `rate=1e-7..3.16e-1`).
   - Suite D: 5-kernel comparison (`picard`, `picard_cont`, `trunc`, `trunc_matched`, `isolated`) at `age=0.0` & `0.45`.
   - Suite E: aging series (`age=0.00, 0.15, 0.30, 0.45`) and `sigma_peak` JS/CCL check.
   - Suite F: finite-size scaling (`L=24, 32, 48, 64, 96`).
   - Suite G: sensitivity controls (`mech_order=extremal`, `drop_frac=1.0`).
   - Suite H: individual soft-spot trajectories (`kicks`, `life`, `S_gap`, `S_lnT`, `dr_dx`).
5. **Literature verification:** All 13 cited references verified directly via arXiv API and Crossref API (`2404.08220`, `2204.07545`, `2610.09619`, `10.1103/physrevmaterials.4.113609`, `10.1017/jfm.2025.11095`, `cond-mat/0508534`, `10.1103/PhysRevLett.95.195501`, `1005.1179`, `1407.8014`, `1708.09194`, `cond-mat/0403647`, `1403.6735`, `1803.11502`).
6. **Verification & tamper tests:** `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` passed 536/536 checks byte-identical across consecutive runs; `tests/tamper_test.py` caught 8/8 independent tampers.
