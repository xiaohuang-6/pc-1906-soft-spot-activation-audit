# PC-1906: Thermal and mechanical activation of individual soft spots under shear

Audit and repair of the archived 512-replica `PC-1906` (`fam06`) 2D sheared elastoplastic lattice study (original `solve.cpp` and all four raw shard outputs now included in [`archive/`](archive/)), exact periodic Eshelby upgrade, exact event-driven inhomogeneous-Poisson continuous-time kinetic Monte Carlo (KMC) solver, and quantitative comparison against the prior analytical activation-gap, avalanche, and flow-stress laws of Korchinski & Rottler ([arXiv:2404.08220](https://arxiv.org/abs/2404.08220), *Soft Matter* **20**, 7891–7913 (2024)) in a lattice model where the `3/2` barrier exponent is a model input.

> **Revision 2 notice (addressing `#7452` review, `issuecomment-8077398310`):**
> 1. **Initial Gaussian site-stress noise (`s_noise = 0.2`) & Picard null space:** Every Revision 0/1 run (and archived `archive/solve.cpp`) starts from Gaussian site-stress noise `s_i(0) = 0.2 * N(0, 1) - mean` (`std = 0.2`). Because the periodic Picard propagator satisfies `G_hat(0, ky) = G_hat(kx, 0) = 0` identically (`max_y |sum_x G| = 2.75e-15`, `max_x |sum_y G| = 3.47e-15` at `L = 48`), the row-averaged and column-averaged deviations of this initial noise (`std = 0.2 / sqrt(48) = 0.0289` each; combined frozen field `std = 0.0404`) are **strictly conserved invariants** of the dynamics. Consequently, `sigma_ss`, `sigma_c(0)`, `f_mech_tot`, `mean_S`, and unaged `band_ipr_ss` depend on preparation: at `(T = 0.006, rate = 1e-3)` out to **strain 15** (4 seeds), `s_noise = 0.2` stays at `sigma_ss = 0.57500`, `f_mech_tot = 0.4357`, `mean_S = 1.775`, `band_ipr_ss = 4.44`, vs **`0.60595`, `0.3068`, `1.436`, `1.07`** with `s_noise = 0.0` (and **`0.60657`, `0.3152`, `1.453`, `1.08`** when ONLY row/column means of the `s_noise = 0.2` noise are removed, proving causality).
> 2. **Zero-noise (`s_noise = 0.0`) & row/column-mean-removed controls (Section 5):** Repeated the `T = 0` AQS reference (`sigma_c(0): 0.61523 -> 0.64592`, `+0.03069`; `strip_rc = 0.64296`), strain-15 persistence, **all 5 Suite H points**, **34 representative Suite C softening points** (all 7 `T`, rates `1e-7..1e-2`), and aged Suite D. `x_act` reductions and `|dr/dx|` ratios across Suite H change little (`(0.006, 1e-2)` stays null: `+0.48%, 0.980x`), and `sigma_c(0) - sigma_ss` changes little on average (`mean = +0.00254`, `RMSE = 0.00578`, `max |diff| = 0.01323` at `(0.050, 1e-2)`). What **does** change: `f_mech_tot` drops to `0.310x–0.696x` at slower/warmer points (`-30%` to `-69%`), the avalanche slope `ln(S)` vs `ln(x_a Eq. 70/72)` flattens from `-0.5606` to **`-0.4351`**, and on the matched 34-point set the softening-fit ranking shifts in favor of **KR24 Eq. (13) exact mean + Eq. (24) (`R^2 = 0.999598`, `RMSE = 0.001663`, 2 params)** and **JS/CCL fine grid (`R^2 = 0.999744`, `RMSE = 0.001325`, 3 params)** over Eq. (70)/(72) mode (`0.998084`) and printed Eq. (14) (`0.997029`).
> 3. **Isotropic shear-band measure `band_ipr = max(row_ipr, col_ipr)`:** Added `col_ipr_*` and `band_ipr_* = max(row_ipr_*, col_ipr_*)` to `submission/solve_fixed.cpp.gz` (plus `--s-noise` and `--strip-rc-means`) and re-ran **104 exact same-seed datasets** (Suites A, D, E, F, G; bit-exact match `0.000e+00` on `stress_ss`, `row_ipr_*`, `f_mech_tot_ss`). For `D_picard_age045_T006_1p000em03`, 5/8 replicas are column bands (`col_ipr_pk = 20.58–44.62`), raising `15.29` to **`band_ipr_pk = 38.52`** (`band_ipr_ss = 39.87`); for `D_picard_cont_age045_T006_1p000em03`, 3/8 are column bands, raising `18.64` to **`29.36`** (`band_ipr_ss = 26.65`). Updated Suite A (`5.26 -> 19.66`), Suite E aging, Suite F finite-size (`L = 24..96`: `21.50..54.45`, **`54.45` at `L = 96`**), and Suite G (`27.10 -> 41.27`). `trunc` (`1.00`) and `trunc_matched` (`1.01`) remain completely unbanded in both orientations.
>
> **Revision 1 notice (addressing `#7452` review, `issuecomment-8073178079`):**
> 1. **Prior-literature credit & direct comparison (`arXiv:2404.08220`):** Credits Korchinski & Rottler (2024) for deriving, for a general barrier exponent `alpha`, **Eq. (13)** (single-site activation-gap distribution `P(x_a | x_0)`), **Eq. (14)** (Lambert-`W` mean/mode activation-gap scale `<x_a>`, whose stationarity condition at `alpha = 3/2, omega_0 = 1` is the saddle law), **Eq. (17)** (temperature-truncated avalanche-size scaling `<s> ~ x_a^{-theta}`; see sign-typo note below), and **Eq. (24)** (intermittent flow-stress reduction `Sigma(T, gamma_dot) = Sigma_c - K x_a`). Directly compares our 68 selected softening points against Eqs. (14) and (24): **printed Eq. (14) + Eq. (24) achieves `R^2 = 0.997991` (`RMSE = 0.004425`, 2 fitted parameters)** and the **exact Eq. (70)/(72) stationarity solution + Eq. (24) achieves `R^2 = 0.998285` (`RMSE = 0.004089`, 2 fitted parameters)**, both outperforming the originally submitted 3-parameter JS/CCL grid fit (`R^2 = 0.995423`, `RMSE = 0.006679`). Likewise, `ln(S)` vs `ln(x_a)` gives `R^2 = 0.960256`, slope `-0.5550` (Eq. 70/72 exact mode) and `R^2 = 0.963121`, slope `-0.5565` (printed Eq. 14), close to Korchinski & Rottler's `-theta = -0.57`. Limits our claim strictly to what this work adds.
> 2. **Complete Suite H & matched Suite B/C reporting:** Replaces the previous blanket "27–32% / 57x" statements with the exact values at **all five Suite H points** and **all 13 matched Suite B vs. Suite C `(T, gamma_dot)` points**. Both effects are **absent** at `(T, gamma_dot) = (0.006, 1e-2)` (`Lambda_inf = 2.98`: `Delta x_act = +0.30%`, `|dr/dx|` ratio `= 0.971x`), hold only in the thermally dominated slow-driving regime (`Lambda_inf >= 6.2`), and **reverse sign** in the fast mechanically dominated regime (`Lambda_inf < 2.0`: `Delta x_act = +10.7% to +44.8%`, `|dr/dx|` ratio `= 0.901x–0.940x`).
> 3. **Archived 512-replica outputs & original `solve.cpp` included:** Adds [`archive/solve.cpp`](archive/solve.cpp), [`archive/results_0.json.gz`](archive/results_0.json.gz)–[`archive/results_3.json.gz`](archive/results_3.json.gz), [`archive/manifest.json`](archive/manifest.json), and [`archive/README.md`](archive/README.md) with explicit provenance and SHA-256 checksums. `verify.py` now recomputes the archive audit counts directly from `archive/results_0..3.json.gz` and checks the audited bug lines in `archive/solve.cpp` (631/631 checks, 12/12 tamper tests).
>
> **Shared `fam06` lineage disclosure:** `PC-1906` shares a byte-identical `solve.cpp` (`yielding()` branch) with [`PC-1861` (#7383)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7383), which audited the constant-stress creep branch (`pc == 1861`). This repository audits the **imposed-strain-rate** branch (`pc == 1906`: `loading = 10^{-5 + (idx%6)*0.5}`, `T = sh * 0.006`, mean-stress conservation `mean(s) == gamma_dot * t - eps`) and adapts `PC-1861`'s repaired solver with an exact event-driven upper-incomplete-gamma hazard integrator for continuous shear ramping.

## What Is Prior Literature vs. What This Work Adds

Korchinski & Rottler ([arXiv:2404.08220](https://arxiv.org/abs/2404.08220), *Soft Matter* **20**, 7891–7913 (2024), DOI: `10.1039/D4SM00619D`, hereafter **KR24**) **already derived**, for a general local barrier exponent `alpha` in `lambda(x) = omega_0 exp[-max(x, 0)^alpha / T]` (a model input, not derived atomistically):

- **KR24 Eq. (13):** Single-site activation-gap probability distribution `P(x_a | x_0) = (1 / gamma_dot) * lambda(x_a) * exp[-(1 / gamma_dot) * int_{x_a}^{x_0} lambda(x') dx']` (with the incomplete-gamma integral evaluated in Appendix B Eq. (68) / `eq:ni_soln_0` and the `x_0 -> inf` escape/thermal normalization `f = int_0^inf P(x_a) dx_a = 1 - exp(-Lambda_inf)` discussed in Appendix C).
- **KR24 Eq. (14) (`eq:xaavg`):** Closed-form Lambert-`W` approximation for the typical activation gap `<x_a>` from the stationarity condition `partial_{x_a} ln P(x_a) = 0` (`alpha * x_a^{alpha - 1} * gamma_dot / (omega_0 * T) = exp(-x_a^alpha / T)`, Appendix B Eq. (70)/(72)). At `alpha = 3/2, omega_0 = 1`, taking logarithms gives `x_a^{3/2} / T = ln(2T / (3 * gamma_dot * x_a^{1/2}))` — identically the saddle law tested in this work. *(Note on preprint algebra: Eq. (14) prints prefactor `1/(alpha - 1)` inside `W(...)`, whereas solving Appendix B Eq. (70) exactly gives `alpha/(alpha - 1)` as printed in Appendix B Eq. (72). Both forms are evaluated separately below; at `alpha = 3/2` they differ by a factor of `3/2` inside `W`.)*
- **KR24 Eq. (17) (`eq:s_avg_T_scaling_regime`, with Eqs. (16), (19), and Sec. IV.C):** Temperature-truncated intermittent avalanche-size scaling `<s> ~ x_a^{-theta}` (note: Eq. (17) prints `x_a^{theta}`, a sign typo relative to the expansion of Eq. (16), Eq. (19) `s_c ~ x_a^{-theta/(2-tau)}`, and Sec. IV.C `<s> ~ x_a^{-theta}`).
- **KR24 Eq. (24) (`eq:stress_response_intermittent`):** Linear intermittent flow-stress reduction `Sigma(T, gamma_dot) = Sigma_c - K * x_a`. *(KR24 Eq. (25) also recalls the Chattoraj–Caroli–Lemaître (2010) form `Sigma = Sigma_athermal(gamma_dot) - [-T ln(C * gamma_dot / T^{5/6})]^{2/3}`.)*

Accordingly, we **do not claim** to derive new activation-gap, saddle, avalanche-size, or flow-stress scaling laws. What this submission specifically adds — within a 2D scalar lattice elastoplastic model where the `x^{3/2}` barrier is a model input — is:

1. **Full reproducible audit and repair of the 512-replica `PC-1906` archive** (now included verbatim in `archive/` with provenance and SHA-256 manifest): proving that Bug 1 invalidates all 384/384 finite-`T` runs and quantifying Bug 2 (truncated Eshelby kernel) plus four secondary defects, with bit-for-bit parity verification.
2. **Exact continuous-time inhomogeneous-Poisson KMC integrator** for continuous linear shear ramping using scaled upper incomplete gamma `exp(z) Gamma(2/3, z)` (avoiding `dt = 1` sweep bias, `max_kmc_stress_err = 1.069e-13`), numerically validating KR24 Eq. (13) (`isolated` KMC) and verifying direct exposure-weighted conditional hazard recovery of the input `x^{3/2}/T` barrier law in the interacting 2D Picard solid.
3. **Direct quantitative test of KR24 Eqs. (14), (17), (24), and Appendix B Eqs. (70)/(72)** on the interacting 2D Picard solid (`n = 68` softening points, `n = 34` avalanche points), confirming that KR24's 2-parameter `Sigma_c - K x_a` outperforms the originally submitted 3-parameter JS/CCL grid fit (`R^2 = 0.9980` printed Eq. 14 / `0.9983` exact Eq. 70/72 vs `0.9954`), and that `ln(S) vs ln(x_a)` yields slope `-0.555` (`R^2 = 0.960`, close to KR24's `-theta = -0.57`) while `Lambda_inf` shows no avalanche collapse (`R^2 = 0.015–0.018`).
4. **State-point-resolved quantification of interacting Eshelby kicks vs. isolated spots** across all five Suite H points and all 13 matched Suite B/C points, mapping where kicks lower `x_act` and amplify `|dr/dx|` (`Lambda_inf >= 6.2`), where both effects vanish (`Lambda_inf ~ 3`), and where both reverse (`Lambda_inf < 2.0`), alongside the kernel-truncation comparison (`picard`, `picard_cont`, `trunc`, `trunc_matched`, `isolated`) at `age = 0.45`, aging, finite-size (`L = 24..96`), and update-order/stress-drop controls.

## Summary of Archive Audit (512 Replicas, `L = 48`, `t_max_recorded = 53729`)

The audited source ([`archive/solve.cpp`](archive/solve.cpp), SHA-256 `af94f812...e7a`) and raw 512-replica outputs ([`archive/results_0.json.gz`](archive/results_0.json.gz)–[`archive/results_3.json.gz`](archive/results_3.json.gz)) come from the author's own exploratory batch run (`PC-1906`, `fam06` `yielding()` branch, 4 shards x 128 replicas, generated 2026-12-18 to 2026-12-19 prior to the audit; full provenance and reproduction commands in [`archive/README.md`](archive/README.md)).

Parity reproduction (`--mode parity`) using `submission/solve_fixed.cpp.gz` against `archive/results_{0,1,3}.json.gz` matches `sh0_rep0`, `sh0_rep1`, and `sh3_rep0` bit-for-bit across `samples`, `events`, and all 82 `trace` rows, and matches `sh1_rep0` exactly on `samples`, `events`, and 81/82 `trace` rows (row `t = 1` differs by `8.13e-20` in `eps` and `block/(t-prev)`, floating-point cancellation at `mean(s) ~ 0`).

All **384 / 512** finite-temperature archive runs (`T in {0.006, 0.012, 0.018}`) are **completely invalidated** by Bug 1, collapsing the glass into a trivial Newtonian dashpot (`sigma_ss = 1.25 * gamma_dot`, independent of `T` and `age`), and all **512 / 512** runs suffer from severe Eshelby kernel truncation (Bug 2):

| # | Severity | Location (`archive/solve.cpp`) | Finding |
|---|---|---|---|
| 1 | **Critical** | line 58 | **Inverted thermal activation probability.** `un()>=-expm1(-pow(gap,1.5)/T)` skips when `u >= 1 - exp(-gap^{3/2}/T)`, so sites fire with probability `1 - exp(-gap^{3/2}/T)` instead of Arrhenius `exp(-gap^{3/2}/T)`. Across **17,694,720,000** trials per shard, `sh1 (T=0.006)` fires **17,694,719,996** times (`0.9999999998`, **4** missed, bins `1, 2, 4`), `sh2 (T=0.012)` fires **17,694,719,996** times (**4** missed, bins `1, 2, 4, 5`), and `sh3 (T=0.018)` fires **17,694,719,963** times (**37** missed, bins `1, 2, 3, 4, 6`). In every final log block (`dt = 5757`), `ne = 13,264,128 = 48^2 * 5757`, `mech = 0`, `maxact = 276,336 = 48 * 5757`, and `sigma_end = 1.25 * gamma_dot` to relative error **`1.265e-09`**. |
| 2 | **High** | lines 62–66 | **Truncated `[-3, 3]` Eshelby kernel.** Cutting `cos(4*theta)/r^2` to `j,l in [-3,3]` with `w0 = 0.08` yields zero-sum equivalent `G(0,0) = -1.164758`, omits 76% of off-site `L1` redistribution (`1.7170` vs `7.1860` for periodic Picard), and collapses `G_hat(1,0) - G_hat(1,1)` from `+1.572190` to `-0.001665` (wrong sign, **944x smaller**). |
| 3 | **Medium** | lines 44, 53 | **Insufficient strain at lowest rate (`T = 0`).** At `gamma_dot = 1e-5`, `t_max_recorded = 53729` yields `gamma_end = 0.537`, which never reaches yielding (`peak_s = 0.5119–0.5372 < sigma_c`, `tot_ev = 0.5–164`); at `gamma_dot = 3.162e-5` (`gamma_end = 1.699`), `age = 0.45` has not fully relaxed past overshoot (`s_end = 0.5759` vs steady `0.555`). |
| 4 | **Medium** | line 73 | **Unnormalized block row activity.** `max_element(activity)` sums over exponentially growing log-time blocks (`next = 1 + int(1.12*t)`), reaching `276,336 = 48 * 5757` in the final block at constant firing. |
| 5 | **Medium** | lines 53, 56, 58 | **Discrete-time `dt = 1` sweep mixing & unlogged tail.** At `T = 0.006, gamma_dot = 1e-3`, repaired `picard` sweep (`dt = 1`) gives `f_mech = 0.3089` (`sync`) / `0.3105` (`async`) vs exact continuous-time KMC `f_mech_tot = 0.4022` (23% undercount), and `t <= 60000` stops logging at `t = 53729` (10.5% unlogged). |
| 6 | **Low** | lines 27, 57 | **Boundary/guard bugs.** `gap == 0` maps to histogram bin `1` (positive) instead of bin `0` (unstable); `has_bad_num` omits `:-inf`. |

## Exact Formulation & Repairs in `submission/solve_fixed.cpp.gz`

Between plastic rearrangements, imposed shear rate `gamma_dot` ramps every site uniformly: `s_i(t + tau) = s_i(t) + gamma_dot * tau`. For Arrhenius hazard `r(x, T) = exp(-x^{3/2}/T)` (`nu_0 = 1`, model input), the exact cumulative thermal hazard over gap interval `[a, b]` uses the closed-form upper incomplete gamma integral (cf. KR24 Appendix B Eq. (68) for general `alpha`):

```text
Q(x, T) = int_x^inf exp(-u^{3/2}/T) du = (2/3) T^{2/3} Gamma(2/3, x^{3/2}/T)
```

implemented via scaled `exp(z) Gamma(2/3, z)` (series for `z < 1.5`, Legendre continued fraction for `z >= 1.5`, 8-point Gauss–Legendre for `Delta z < 0.05`, verified to `~1e-15` relative error against smooth `u = x^2` Simpson quadrature; `z = 1.5` boundary jump `2.33e-7` from `selftest`), solved via progressive-bracket safeguarded Newton–Raphson with exact competing-process site selection at `tau*`, instantaneous athermal avalanches (`random` and `extremal`), and exact uniform unloading `G_sr(r) = G(r) - 1/N` so `sum(G_sr) = -1` and `mean(s) == gamma - eps`.

Across **258 Revision 0/1 datasets (1,488 replicas, `L in {24, 32, 48, 64, 96}`)**, maximum mean-stress conservation error is **`1.069e-13`** across all KMC datasets (`4.017e-12` including the 60,000-sweep `buggy` trunc control). Across **163 Revision 2 datasets (1,006 replicas, `submission/revision2_metrics.json.gz`)**, maximum KMC mean-stress error is **`1.986e-13`**.

> **Initial preparation disclosure (every Revision 0/1 run and `archive/solve.cpp`):** All baseline runs initialize site stresses as `s_i(0) = 0.2 * N(0, 1) - mean` (`s_noise = 0.2`, Gaussian standard deviation `0.2` with global mean subtracted) and yield thresholds `y_i(0) = 0.7 + 0.6 * U(0, 1) + age`. Because the periodic Picard kernel has an exact null space at `kx = 0` and `ky = 0` (`G_hat(0, ky) = G_hat(kx, 0) = 0`), it **cannot relax row-averaged or column-averaged stress deviations** (`R_y - mean(s)` and `C_x - mean(s)`). Revision 2 updates `submission/solve_fixed.cpp.gz` (`7750866b...`, preserving Revision 0/1 SHA-256 `6f80821e...` in metadata) with `--s-noise`, `--strip-rc-means`, and `band_ipr = max(row_ipr, col_ipr)`, and leaves `submission/raw_metrics.json.gz` (`bdc2f07f...`) unchanged byte-for-byte. See **Section 5** below for full preparation-dependence controls.

## Key Physics Results

### 1. Isolated-Spot Verification of KR24 Eq. (13) & Hazard Recovery (Suite B, 15 `(T, gamma_dot)` points)

From KR24 Eq. (13) (and Appendix C) at `alpha = 3/2, omega_0 = 1` for an isolated soft spot starting far from instability (`x_0^{3/2} >> T`), the total thermal hazard accumulated before reaching mechanical instability `x = 0` is:

```text
Lambda_inf(T, gamma_dot) = (2/3) Gamma(2/3) T^{2/3} / gamma_dot  ~= 0.902745 * T^{2/3} / gamma_dot
P_th(T, gamma_dot)   = 1 - exp(-Lambda_inf)
P_mech(T, gamma_dot) = exp(-Lambda_inf)
```

Across `T in {0.006, 0.018}` and `Lambda_inf in [0.094, 2980.8]`, `isolated` KMC reproduces KR24 Eq. (13) with **`max |f_trig_mech - exp(-Lambda_inf)| = 0.00419`** and **`max rel err E[x_act] = 0.00849`**:

| `T` | `gamma_dot` | `Lambda_inf` | `f_trig_mech` (sim) | `exp(-Lambda_inf)` | `E[x_act]` (sim) | `E[x_act]` (exact) |
|---:|---:|---:|---:|---:|---:|---:|
| `0.006` | `3.16e-1` | `0.094` | `0.9060` | `0.9100` | `0.02204` | `0.02223` |
| `0.006` | `1.00e-1` | `0.298` | `0.7420` | `0.7422` | `0.02336` | `0.02323` |
| `0.006` | `5.00e-2` | `0.596` | `0.5522` | `0.5509` | `0.02471` | `0.02472` |
| `0.006` | `3.16e-2` | `0.943` | `0.3938` | `0.3896` | `0.02643` | `0.02646` |
| `0.006` | `1.00e-2` | `2.981` | `0.0501` | `0.0508` | `0.03609` | `0.03616` |
| `0.006` | `1.00e-3` | `29.808` | `0.0000` | `0.0000` | `0.07086` | `0.07089` |
| `0.006` | `1.00e-5` | `2980.799` | `0.0000` | `0.0000` | `0.12693` | `0.12688` |
| `0.018` | `3.16e-1` | `0.196` | `0.8222` | `0.8220` | `0.04718` | `0.04728` |
| `0.018` | `1.00e-1` | `0.620` | `0.5388` | `0.5379` | `0.05173` | `0.05167` |
| `0.018` | `3.16e-2` | `1.961` | `0.1371` | `0.1408` | `0.06576` | `0.06552` |
| `0.018` | `1.00e-2` | `6.200` | `0.0019` | `0.0020` | `0.09779` | `0.09801` |
| `0.018` | `1.00e-3` | `62.003` | `0.0000` | `0.0000` | `0.16801` | `0.16822` |

In the full interacting 2D Picard solid, direct exposure-weighted conditional hazards `N_fire(b) / t_exp(b)` reproduce the input Arrhenius barrier law `-ln r = x^{3/2}/T` with `R^2 = 0.99951–0.99994` and recovered `1/T` errors of **`0.48%–1.50%`** (`T=0.006, 1e-3`: `164.22` vs `166.67`; `T=0.012, 1e-4`: `82.93` vs `83.33`, fitted `beta = 1.5063`; `T=0.018, 1e-3`: `55.28` vs `55.56`).

### 2. Interacting 2D Picard Solid: Comparison with KR24 Eqs. (14), (17), (24) & Suite H / B–C Eshelby Effects

At `T = 0`, Picard KMC yields rate-independent AQS flow stress `sigma_c(0) = 0.61523` (`rate = 1e-3`, `mean_S = 12.70`). Across **7 temperatures (`T = 0.001..0.050`) and 6.5 decades of shear rate (`1e-7..3.16e-1`)**:

#### 2a. Flow-stress softening (`n = 68`, `sigma_ss < sigma_c(0) - 0.005`, `f_trig_mech < 0.2`)

Comparing `Delta_sigma = sigma_c(0) - sigma_ss` directly against KR24 Eqs. (14) and (24) (`Sigma_c - Sigma = K * x_a`, with `sigma_c(0)` fixed at `0.61522949`) confirms that KR24's closed-form Lambert-`W` activation scale **beats** the originally submitted JS/CCL grid fit with **fewer fitted parameters** (2 vs. 3, and even 1-parameter through the origin beats it):

| Model for `Delta_sigma = sigma_c(0) - sigma_ss` (`n = 68`) | Fitted params | `R^2` | `RMSE` | Slope / `K` | Intercept | Extra param |
|---|---:|---:|---:|---:|---:|---|
| **KR24 Eq. (70)/(72) exact mode + Eq. (24)** (`3` inside `W`) | 2 | **`0.998285`** | **`0.004089`** | `0.592314` | `+0.002583` | none |
| **KR24 Eq. (14) printed + Eq. (24)** (`2` inside `W`) | 2 | **`0.997991`** | **`0.004425`** | `0.596090` | `+0.003842` | none |
| **KR24 Eq. (70)/(72) exact mode + Eq. (24), origin** | 1 | `0.997974` | `0.004444` | `0.600037` | `0` | none |
| **KR24 Eq. (14) printed + Eq. (24), origin** | 1 | `0.997295` | `0.005135` | `0.607664` | `0` | none |
| KR24 Eq. (13) exact conditional mean + Eq. (24) | 2 | `0.996502` | `0.005839` | `0.578019` | `-0.001780` | none |
| KR24 Eq. (13) exact conditional mean + Eq. (24), origin | 1 | `0.996361` | `0.005956` | `0.572845` | `0` | none |
| JS/CCL `[T ln(c T^{2/3}/gamma_dot)]^{2/3}` (fine grid) | 3 | `0.996169` | `0.006111` | `0.546747` | `-0.001127` | `c = 1.0868` |
| CCL Eq. (25) `[T ln(c T^{5/6}/gamma_dot)]^{2/3}` (fine grid) | 3 | `0.995688` | `0.006483` | `0.541319` | `+0.001079` | `c = 1.8999` |
| Original submitted JS/CCL coarse `logc` grid | 3 | `0.995423` | `0.006679` | `0.543510` | `-0.002938` | `c = 1.2840` |
| Linear barrier (`beta = 1`): `T ln(c T / gamma_dot)` | 3 | `0.962799` | `0.019042` | `0.629247` | `+0.034151` | `c = 4.4817` |
| Eyring `T ln(1 / gamma_dot)` | 2 | `0.962446` | `0.019132` | `0.564942` | `+0.020016` | none |
| Pure `T^{2/3}` (no rate) | 2 | `0.543626` | `0.066696` | `1.743371` | `-0.000271` | none |
| Pure `ln(gamma_dot)` (no `T`) | 2 | `0.213218` | `0.087573` | `-0.011811` | `+0.003363` | none |

*(Why the coarse `logc` grid gave `c = 1.2840` instead of `c ~ 1`: at `C_pic_T030_1p000em01`, `T^{2/3}/gamma_dot = 0.9655 < 1`, so the `arg > 1.01` filter rejected `logc = 0.00`, forcing the coarse grid to step to `logc = 0.25`. KR24's Lambert-`W` form has no such logarithm cutoff.)*

Against measured microscopic `xact_mean` on the same 68 points, KR24 Eq. (13) exact mean gives `R^2 = 0.98989` (slope `0.9250`, intercept `-0.0146`), Eq. (70)/(72) exact mode gives `R^2 = 0.98101` (slope `0.9428`, intercept `-0.0067`), and printed Eq. (14) gives `R^2 = 0.97877` (slope `0.9478`, intercept `-0.0045`).

#### 2b. Deviation from isolated KR24 Eq. (70) stationarity & avalanche scaling (`n = 34`)

- **Stationarity (saddle) slope:** Isolated soft spots follow KR24's `alpha = 3/2` stationarity condition `x_act^{3/2}/T = ln(2T / (3 * gamma_dot * x_act^{1/2})) + const` with **`slope = 1.0260`, `intercept = +0.3473`, `R^2 = 0.99993`** (the positive intercept reflects the right tail of `E[x_act]` relative to the mode `argmax P(x_a)`). In the interacting 2D Picard solid (`n = 68`), elastic Eshelby kicks pull the slope down to **`0.7122` (`intercept = +0.2078`, `R^2 = 0.85890`)** and sustain avalanche-induced mechanical events even where isolated theory predicts zero (`f_mech_tot = 0.4022` at `Lambda_inf = 29.8`, `0.1239` at `Lambda_inf = 2981`, `0.0465` at `Lambda_inf = 298,080` for `T = 0.006`).
- **Avalanche size (`n = 34` thermally triggered points, `f_trig_mech < 0.02`, `1.02 < mean_S < 6.0`):**

| Predictor `X` | `ln(S)` vs `ln(X)`: `R^2` | slope | `ln(S - 1)` vs `ln(X)`: `R^2` | slope |
|---|---:|---:|---:|---:|
| KR24 Eq. (14) printed `x_a` | **`0.963121`** | **`-0.5565`** | `0.921624` | `-1.9558` |
| KR24 Eq. (70)/(72) exact mode `x_a` | **`0.960256`** | **`-0.5550`** | `0.916551` | `-1.9480` |
| `sigma_c(0) - sigma_ss` | `0.884815` | `-0.5496` | `0.896387` | `-1.9877` |
| Simulated `xact_mean` | `0.894215` | `-0.4870` | `0.864060` | `-1.7200` |
| Isolated `Lambda_inf` | `0.015339` | `-0.0149` | `0.017564` | `-0.0571` |

The `ln(S)` vs `ln(x_a)` slope (`-0.555` to `-0.557`) agrees closely with KR24 Table 1's `-theta = -0.57` (Eq. (17)/(19)), confirming that `x_a` — not `Lambda_inf` — governs thermally triggered avalanche truncation.

#### 2c. Soft-spot activation-gap shift and thermal sensitivity across ALL 5 Suite H points and 13 matched Suite B/C points

For `r(x, T) = exp(-x^{3/2}/T)`, absolute susceptibilities peak sharply at finite gap: `|dr/dx|` peaks at `x_s* = (T/3)^{2/3}` and `dr/dT` peaks at `x_T* = T^{2/3}`. **Suite H** (`6,000` sampled spots per dataset, `L = 48`, `picard` vs. `isolated`) shows that Eshelby-kick reduction of `x_act` and amplification of `|dr/dx|` are **state-point dependent, not universal** — both are **absent at `(0.006, 1e-2)`**:

| `(T, rate)` | `Lambda_inf` | `x_s*` | `x_act` (`pic`/`iso`) | `Delta x_act` | `|dr/dx|` (`pic`/`iso`) | `|dr/dx|` ratio | `S_gap` (`pic`/`iso`) | `S_lnT` (`pic`/`iso`) | `kicks_th` (spot / rep) | `f_mech_tot` (`pic`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `(0.003, 1e-3)` | `18.78` | `0.01000` | `0.02870 / 0.04041` | **`-28.98%`** | `18.163 / 8.895` | **`2.042x`** | `80.38 / 99.57` | `1.829 / 2.784` | `1,825 / 1,923` | `0.5551` |
| `(0.006, 1e-2)` | `2.98` | `0.01587` | `0.03637 / 0.03626` | **`+0.30%`** | `13.946 / 14.362` | **`0.971x`** | `44.77 / 45.45` | `1.338 / 1.288` | `2,127 / 2,158` | `0.6958` |
| `(0.006, 1e-3)` | `29.81` | `0.01587` | `0.04894 / 0.07101` | **`-31.08%`** | `10.545 / 3.932` | **`2.682x`** | `52.55 / 66.15` | `2.027 / 3.221` | `1,677 / 1,942` | `0.3930` |
| `(0.006, 1e-5)` | `2980.80` | `0.01587` | `0.08589 / 0.12690` | **`-32.32%`** | `4.319 / 0.076` | **`56.916x`** | `70.79 / 88.93` | `4.522 / 7.567` | `1,571 / 1,831` | `0.1100` |
| `(0.018, 1e-3)` | `62.00` | `0.03302` | `0.12429 / 0.16837` | **`-26.18%`** | `3.781 / 1.060` | **`3.569x`** | `28.36 / 34.03` | `2.644 / 3.895` | `1,651 / 1,885` | `0.0829` |

*(Here `spot` is the mean kick count over the 6,000 individually recorded thermally activated spots in `spot_summaries`, and `rep` is the replica-wide `mean_kicks_th` across all thermal activations.)*

Matching **all 13 overlapping `(T, gamma_dot)` points between Suite B (`isolated`) and Suite C (`picard`)** defines the exact regime of validity:

| `(T, rate)` | `Lambda_inf` | `x_act` (`pic`/`iso`) | `Delta x_act` | `|dr/dx|` (`pic`/`iso`) | `|dr/dx|` ratio | `f_trig_mech` (`pic`/`iso`) | Regime |
|---|---:|---:|---:|---:|---:|---:|---|
| `(0.006, 1.000e-5)` | `2980.80` | `0.08434 / 0.12693` | `-33.56%` | `4.582 / 0.076` | `60.614x` | `0.0000 / 0.0000` | slow / thermal |
| `(0.006, 1.000e-4)` | `298.08` | `0.06613 / 0.10065` | `-34.30%` | `6.899 / 0.589` | `11.724x` | `0.0003 / 0.0000` | slow / thermal |
| `(0.006, 1.000e-3)` | `29.81` | `0.04866 / 0.07086` | `-31.33%` | `10.587 / 3.956` | `2.677x` | `0.0060 / 0.0000` | slow / thermal |
| `(0.006, 3.162e-3)` | `9.43` | `0.04185 / 0.05395` | `-22.44%` | `12.464 / 8.808` | `1.415x` | `0.0198 / 0.0001` | slow / thermal |
| `(0.006, 1.000e-2)` | `2.98` | `0.03621 / 0.03609` | `+0.33%` | `14.070 / 14.411` | `0.976x` | `0.0703 / 0.0501` | **crossover (null)** |
| `(0.006, 3.162e-2)` | `0.94` | `0.03390 / 0.02643` | `+28.26%` | `14.680 / 16.292` | `0.901x` | `0.2335 / 0.3938` | **fast (reversed)** |
| `(0.006, 1.000e-1)` | `0.30` | `0.03213 / 0.02336` | `+37.52%` | `15.109 / 16.582` | `0.911x` | `0.5166 / 0.7420` | **fast (reversed)** |
| `(0.006, 3.162e-1)` | `0.09` | `0.03170 / 0.02204` | `+43.81%` | `15.142 / 16.714` | `0.906x` | `0.7810 / 0.9060` | **fast (reversed)** |
| `(0.018, 1.000e-3)` | `62.00` | `0.12707 / 0.16801` | `-24.37%` | `3.596 / 1.070` | `3.361x` | `0.0006 / 0.0000` | slow / thermal |
| `(0.018, 1.000e-2)` | `6.20` | `0.08487 / 0.09779` | `-13.21%` | `6.188 / 5.371` | `1.152x` | `0.0166 / 0.0019` | slow / thermal |
| `(0.018, 3.162e-2)` | `1.96` | `0.07280 / 0.06576` | `+10.71%` | `6.979 / 7.422` | `0.940x` | `0.0648 / 0.1371` | **fast (reversed)** |
| `(0.018, 1.000e-1)` | `0.62` | `0.06877 / 0.05173` | `+32.96%` | `7.251 / 7.931` | `0.914x` | `0.2154 / 0.5388` | **fast (reversed)** |
| `(0.018, 3.162e-1)` | `0.20` | `0.06832 / 0.04718` | `+44.81%` | `7.337 / 8.040` | `0.913x` | `0.4959 / 0.8222` | **fast (reversed)** |

Summary of conditions: kick-induced `x_act` reduction (`-13%` to `-34%`) and `|dr/dx|` amplification (`1.15x` to `60.6x` across matched B/C; `2.04x` to `56.92x` in the 4 slow Suite H points) hold **only** when driving is slow enough that `Lambda_inf >= 6.2` (isolated spots are overwhelmingly thermal, `f_trig_mech_iso < 0.002`, and `x_act_iso` lies well above `x_s*`). Both effects vanish near `Lambda_inf ~ 3` (`T = 0.006, rate = 1e-2`) and reverse (`x_act` increases by `+10.7%` to `+44.8%`, `|dr/dx|` ratio `0.90x–0.94x`) for `Lambda_inf < 2.0`.

### 3. Eshelby Kernel Truncation Eliminates Shear Banding & Suppresses Avalanches (Suite D, `L = 48`)

*(Revision 2 fix: `row_ipr` detects only horizontal row bands, reading `1.00` on vertical column bands. All values below report the isotropic per-replica measure **`band_ipr = max(row_ipr, col_ipr)`** from exact same-seed reruns with `submission/solve_fixed.cpp.gz` — bit-exact `0.000e+00` match on `stress_ss`, `row_ipr_*`, and `f_mech_tot_ss` — alongside the old `row_ipr` in parentheses for Picard kernels.)*

| Kernel (`age = 0.45, T = 0.006, rate = 1e-3`) | `G(0,0)` | `L1` off | `G_hat(1,0)-G_hat(1,1)` | `sigma_ss` | `sigma_pk` | `f_mech_tot` | `mean_S` | `x_act` | `band_ipr_pk` (`row`) | `band_ipr_ss` (`row`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `picard` (`5/8` col bands) | `-1.000000` | `7.1860` | `+1.572190` | `0.6027` | `0.8281` | `0.7291` | `3.72` | `0.0345` | **`38.52`** (`15.29`) | **`39.87`** (`15.96`) |
| `picard_cont` (`3/8` col bands) | `-1.000000` | `8.0329` | `+1.754051` | `0.5972` | `0.8143` | `0.6609` | `3.04` | `0.0354` | **`29.36`** (`18.64`) | **`26.65`** (`15.74`) |
| `trunc` | `-1.164758` | `1.7170` | `-0.001665` | `0.5184` | `0.9330` | `0.0167` | `1.02` | `0.0642` | `1.00` (`1.00`) | `1.00` (`1.00`) |
| `trunc_matched` | `-1.000000` | `2.0106` | `-0.002969` | `0.5895` | `0.9413` | `0.1243` | `1.14` | `0.0627` | `1.01` (`1.01`) | `1.00` (`1.00`) |
| `isolated` | `-1.000000` | `0.0000` | `0.000000` | `0.5775` | `0.9595` | `0.0000` | `1.00` | `0.0709` | `1.00` (`1.00`) | `1.00` (`1.00`) |

In `D_picard_age045_T006_1p000em03`, 5 of 8 replicas formed vertical column bands (`row_ipr_pk = 1.00`, `col_ipr_pk = 20.58–44.62`), and in `D_picard_cont_age045_T006_1p000em03`, 3 of 8 replicas formed column bands (`row_ipr_pk = 1.00`, `col_ipr_pk = 19.35–45.10`). Across all four aged `picard` / `picard_cont` Suite D state points (`T = 0, 1e-3`; `T = 0.006, rate = 1e-2, 1e-3, 1e-5`), `band_ipr_pk = 28.63–42.29` and `band_ipr_ss = 24.53–44.89` (old `row_ipr_pk = 12.48–25.73`). In the Suite A aged sweep control (`age = 0.45, T = 0.006, rate = 1e-3`), `picard` rises from `row_ipr_ss = 5.26` to **`band_ipr_ss = 19.66`** (`col_ipr_ss = 15.40`) while `trunc` stays at `1.00`. Both `trunc` and `trunc_matched` completely abolish shear banding in **both** orientations (`band_ipr = 1.00–1.01` vs **`29.36–38.52`** peak / **`26.65–39.87`** steady state), suppress `f_mech_tot` by **44x** (`trunc`) and **5.9x** (`trunc_matched`), inflate peak stress by `+0.105` to `+0.113`, and nearly double `x_act` (`0.063–0.064` vs `0.0345`).

### 4. Aging, Finite-Size Scaling & Controls (Suites E, F, G) — Updated `band_ipr`

- **Aging (Suite E, `L = 48`):** Increasing `age = 0.00 -> 0.15 -> 0.30 -> 0.45` raises `sigma_peak` and drives strong shear-band localization under `band_ipr = max(row_ipr, col_ipr)`:
  - `T = 0, rate = 1e-3`: `band_ipr_pk` **`1.55 -> 10.77 -> 24.44 -> 36.73`** (`band_ipr_ss`: `3.07 -> 8.67 -> 20.47 -> 32.72`; old `row_ipr_pk`: `1.36 -> 8.93 -> 15.49 -> 20.44`).
  - `T = 0.006, rate = 1e-3`: `band_ipr_pk` **`1.61 -> 8.88 -> 21.70 -> 43.53`** (`band_ipr_ss`: `2.84 -> 5.54 -> 19.44 -> 42.36`; old `row_ipr_pk`: `1.42 -> 7.69 -> 16.67 -> 29.22`).
  - Across all `T in {0.006, 0.018}, rate in {1e-5..1e-1}`: `age = 0.00`: `1.24–1.92` (`row`: `1.20–1.90`); `age = 0.15`: `2.91–11.30` (`row`: `2.45–11.30`); `age = 0.30`: `14.41–31.10` (`row`: `4.07–24.76`); `age = 0.45`: **`27.97–43.53`** (`row`: `5.09–29.22`).
  - Aged peak softening (`pk0 = 0.87172`, `age = 0.45`) fits JS/CCL (`R^2 = 0.96267`, `RMSE = 0.01374`) closely alongside `free_beta = 1.1` (`R^2 = 0.96931`) — weaker separation than steady-state `sigma_ss` because shear-band nucleation is governed by extreme-value weakest-link statistics and stress-overshoot dynamics.
- **Finite-size scaling (Suite F, `L = 24, 32, 48, 64, 96`):** At `T = 0`, `mean_S` grows with `L` (`8.65 -> 18.72`, `S_max: 83 -> 439`) and `sigma_ss` converges slowly upward (`0.6006 -> 0.6235`). At `T = 0.006, rate = 1e-3`, `x_act` is nearly size-independent (`0.0479 -> 0.0499`) and `f_mech_tot` stabilizes (`0.454 -> 0.344`). At `age = 0.45, T = 0.006, rate = 1e-3`, isotropic `band_ipr_pk` increases monotonically across every `L` (old `row_ipr_pk` in parentheses): `L = 24`: **`21.50`** (`11.51`, `6/12` col bands); `L = 32`: **`26.80`** (`6.89`, `9/12` col bands); `L = 48`: **`39.85`** (`22.33`, `4/8` col bands); `L = 64`: **`49.69`** (`29.52`, `3/6` col bands); `L = 96`: **`54.45`** (`26.98`, `2/4` col bands; `band_ipr_ss = 34.28`).
- **Controls (Suite G):** `mech_order = extremal` reproduces `random` closely (`T=0.006, 1e-3`: `sigma_ss = 0.5748` vs `0.5751`, `x_act = 0.0486` vs `0.0487`, `f_mech_tot = 0.4053` vs `0.4022`, `mean_S = 1.70` vs `1.67`); at `age = 0.45`, `G_ext_age045_T006_1p000em03` updates from `row_ipr_pk = 27.10` (`ss = 24.53`) to **`band_ipr_pk = 41.27`** (`ss = 39.16`). Setting `drop_frac = 1.0` shifts `sigma_c(0)` downward from `0.6152` to `0.5176` while preserving `x_act = 0.0492` vs `0.0487` and `f_mech_tot = 0.4351` vs `0.4022`.

### 5. Initial Stress Noise (`s_noise = 0.2`), Picard Null Space & Preparation Controls (Revision 2)

Every Revision 0/1 run (and `archive/solve.cpp`) starts from Gaussian site-stress noise `s_i(0) = 0.2 * N(0, 1) - mean` (`std = 0.2`). In Fourier space, the periodic Picard propagator has `G_hat(0, ky) = G_hat(kx, 0) = 0` identically (`verify.py` confirms `max_y |sum_x G| = 2.75e-15`, `max_x |sum_y G| = 3.47e-15` at `L = 48` for `picard`, `3.28e-15` / `3.25e-15` for `picard_cont`). Under `G_sr = G - 1/N`, every plastic drop shifts all row means and all column means by the same `-Delta eps`, so the row-mean and column-mean deviations `R_y - mean(s)` and `C_x - mean(s)` (`std = 0.2 / sqrt(L) = 0.0289` each at `L = 48`; combined frozen field `std = 0.0404`) are **exact conserved invariants** that shear can never relax. These frozen pre-stressed rows/columns concentrate yielding into slightly favored bands (raising even unaged `band_ipr_ss` to `4.44` vs `1.07` without noise), lowering `sigma_ss` and `sigma_c(0)` by `~0.031` and elevating `f_mech_tot` and `mean_S`.

#### 5a. Strain-15 persistence & causal isolation (`T = 0.006, rate = 1e-3, L = 48`, 4 seeds)

| Preparation | `s[2, 6]` | `s[6, 10]` | `s[10, 15]` | `f_mech_tot [10, 15]` | `mean_S [10, 15]` | `x_act [10, 15]` | `band_ipr_ss` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `s_noise = 0.2` (baseline) | `0.57468` | `0.57439` | **`0.57500`** | **`0.4357`** | `1.775` | `0.04818` | `4.44` |
| `s_noise = 0.2, strip_rc_means = 1` | `0.60279` | `0.60638` | **`0.60657`** | **`0.3152`** | `1.453` | `0.05009` | `1.08` |
| `s_noise = 0.0` (zero noise) | `0.60627` | `0.60619` | **`0.60595`** | **`0.3068`** | `1.436` | `0.05017` | `1.07` |

The `0.031` stress offset persists unchanged to strain 15, and subtracting **only** the initial row and column means (`strip_rc_means = 1`) collapses the run directly onto `s_noise = 0.0` across `stress_ss`, `f_mech_tot`, `mean_S`, `x_act`, and `band_ipr_ss` (and identically at `(0.006, 1e-2)`, `(0.006, 1e-5)`, and `(0.018, 1e-3)` in `results_summary.json`).

#### 5b. `T = 0` AQS reference (`L = 48`, 8 seeds) & aged Suite D sanity check

- **`T = 0` AQS:** `sigma_c(0)` rises from `0.61523` to **`0.64592`** (`+0.03069`) at `rate = 1e-3` (`mean_S: 12.70 -> 11.08`), from `0.61530` to `0.64557` at `1e-1`, and from `0.60940` to `0.64629` at `1e-5`; `strip_rc_means = 1` at `1e-3` gives `0.64296` (`mean_S = 11.14`).
- **Aged Suite D (`age = 0.45, T = 0.006, rate = 1e-3`, 8 seeds):** Removing initial noise preserves the sharp `picard` vs `trunc` shear-banding contrast (`picard`: `band_ipr_pk = 16.90`, `band_ipr_ss = 11.99`, `sigma_pk = 1.0440`, `sigma_ss = 0.6286`, `f_mech_tot = 0.5786`; `trunc`: `band_ipr_pk = 1.00`, `band_ipr_ss = 1.00`, `sigma_pk = 1.0675`, `sigma_ss = 0.5187`, `f_mech_tot = 0.0161`), though peak stress jumps by `+0.135` to `+0.216` because initial stress noise weakens initial gaps `y_i - |s_i(0)|`, and aged Picard banding is stronger with noise (`38.52` vs `16.90`).

#### 5c. All 5 Suite H points (`s_noise = 0.2` vs `s_noise = 0.0`, paired seeds)

| `(T, rate)` | `Delta x_act` (`0.2` / `0.0`) | `|dr/dx|` ratio (`0.2` / `0.0`) | `sigma_ss` (`0.2` / `0.0`) | `f_mech_tot` (`0.2` / `0.0`) | `mean_S` (`0.2` / `0.0`) |
|---|---:|---:|---:|---:|---:|
| `(0.003, 1e-3)` | `-28.98%` / **`-27.62%`** | `2.042x` / **`1.996x`** | `0.5966` / `0.6254` | `0.5551` / `0.5061` | `2.225` / `2.006` |
| `(0.006, 1e-2)` | `+0.30%` / **`+0.48%`** | `0.971x` / **`0.980x`** | `0.5978` / `0.6270` | `0.6958` / `0.6329` | `3.042` / `2.558` |
| `(0.006, 1e-3)` | `-31.08%` / **`-29.33%`** | `2.682x` / **`2.596x`** | `0.5761` / `0.6076` | `0.3930` / `0.3201` | `1.640` / `1.464` |
| `(0.006, 1e-5)` | `-32.32%` / **`-29.49%`** | `56.916x` / **`50.756x`** | `0.5488` / `0.5734` | `0.1100` / `0.0729` | `1.124` / `1.079` |
| `(0.018, 1e-3)` | `-26.18%` / **`-21.99%`** | `3.569x` / **`3.147x`** | `0.5182` / `0.5478` | `0.0829` / `0.0354` | `1.091` / `1.036` |

All qualitative Suite H conclusions survive intact: the slow-regime `x_act` reduction (`-22.0%` to `-29.5%`) and `|dr/dx|` amplification (`2.00x` to `50.76x`) change modestly, and `(0.006, 1e-2)` remains null (`+0.48%, 0.980x`). With `strip_rc_means = 1`, `(0.006, 1e-3)` gives `-28.45%, 2.545x, f_mech = 0.3049` and `(0.006, 1e-5)` gives `-29.94%, 51.052x, f_mech = 0.0756`.

#### 5d. Representative Suite C softening points (`n = 34`, all 7 `T`, rates `1e-7..1e-2`) — what changes and what holds

Across the exact same **34 matched `(T, rate)` points** (`sigma_c(0) = 0.61523` for `s_noise = 0.2`, `0.64592` for `s_noise = 0.0`):

- **Nearly unchanged:** `sigma_c(0) - sigma_ss` shifts by `mean = +0.00254`, `RMSE = 0.00578` (`max |diff| = 0.01323` at `(0.050, 1e-2)`). Stationarity (saddle) slope remains well below `1.0` (`0.6375` with noise vs **`0.7029`**, `R^2 = 0.8567` without noise).
- **Changed materially:**
  - `f_mech_tot` drops to **`0.310x–0.948x`** across the 25 points with `f_mech_tot(0.2) > 0.01` — falling by **`30%–69%` at the slower/warmer points** (e.g., `(0.006, 1e-5)`: `0.1239 -> 0.0743`, `0.600x`; `(0.006, 1e-7)`: `0.0465 -> 0.0171`, `0.367x`; `(0.012, 1e-4)`: `0.0638 -> 0.0239`, `0.375x`; `(0.018, 1e-3)`: `0.0558 -> 0.0362`, `0.648x`; `(0.018, 1e-4)`: `0.0103 -> 0.0032`, `0.310x`).
  - **Avalanche scaling slope** `ln(S)` vs `ln(x_a Eq. 70/72)` keeps high correlation (`R^2 = 0.9572 -> 0.9615`), but flattens from **`-0.5606`** (`s_noise = 0.2`, `n = 19`) to **`-0.4351`** (`s_noise = 0.0`, `n = 18`; printed Eq. 14: `-0.5611 -> -0.4368`).
  - **Softening-fit ranking shifts on the matched 34 points:** removing frozen row/column bands eliminates avalanche-induced scatter, lifting **KR24 Eq. (13) exact mean + Eq. (24)** and **JS/CCL fine grid** sharply above the Lambert-`W` approximations:

| Model (`n = 34` matched Suite C points) | Params | `s_noise = 0.2`: `R^2` / `RMSE` | `s_noise = 0.0`: `R^2` / `RMSE` | `s_noise = 0.0` `K` / extra |
|---|---:|---:|---:|---|
| JS/CCL fine grid `[T ln(c T^{2/3}/rate)]^{2/3}` | 3 | `0.998561` / `0.003044` (`c = 0.6112`) | **`0.999744` / `0.001325`** | `K = 0.5683`, `c = 0.9812` |
| **KR24 Eq. (13) exact mean + Eq. (24)** | 2 | `0.997630` / `0.003907` | **`0.999598` / `0.001663`** | `K = 0.5958` (`1p: 0.999400`) |
| CCL Eq. (25) `[T ln(c T^{5/6}/rate)]^{2/3}` | 3 | `0.997953` / `0.003631` (`c = 1.2872`) | `0.999562` / `0.001735` | `K = 0.5627`, `c = 1.6472` |
| KR24 Eq. (70)/(72) exact mode + Eq. (24) | 2 | **`0.998520` / `0.003087`** | `0.998084` / `0.003630` | `K = 0.6193` (`1p: 0.998083`) |
| KR24 Eq. (14) printed + Eq. (24) | 2 | `0.998432` / `0.003177` | `0.997029` / `0.004520` | `K = 0.6253` (`1p: 0.996976`) |

### Scope Limits & Caveats

- Mesoscale 2D scalar lattice model without particle inertia, finite relaxation time (`tau_rel -> 0` instantaneous avalanches), convection, or thermal softening; the `x^{3/2}` barrier law is a model input rather than derived from atomistic coordinates.
- Baseline Revision 0/1 runs use `s_noise = 0.2` Gaussian initial site-stress noise whose row/column means lie in the exact null space of the Picard propagator; absolute `sigma_ss`, `sigma_c(0)`, `sigma_peak`, `f_mech_tot`, `mean_S`, and the avalanche exponent (`-0.561` vs `-0.435` on 34 points) depend on this preparation (see Section 5).
- At high `T` and very low `gamma_dot` (`T = 0.050, gamma_dot = 1e-7`), `x_act = 0.714` becomes comparable to `y_i in [0.7, 1.3]`, leaving the asymptotic small-gap regime.
- Aged brittle `sigma_peak` softening is noisier across `beta` (`R^2 = 0.963` vs `0.969` for `beta = 1.1`) than steady-state `Delta_sigma_ss`.
- Empirical hazard fits from fixed-width `0.025` bins show slight Jensen curvature at small `T = 0.003` (`beta_app = 1.28–1.34`), disappearing as `T` widens the populated range (`beta_app = 1.506` at `T = 0.012, rate = 1e-4`).

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 tests/tamper_test.py
```

`verify.py` uses pure Python 3 stdlib only, recomputing **6,320 independent checks** directly from `archive/solve.cpp`, `archive/results_0..3.json.gz`, `archive/manifest.json`, `submission/raw_metrics.json.gz` (preserved byte-for-byte from Revision 0), `submission/revision2_metrics.json.gz`, `submission/results_summary.json`, and `submission/solve_fixed.cpp.gz` with byte-identical output (`check_output.txt`); `tests/tamper_test.py` catches **15/15** independent tampers. See [`archive/README.md`](archive/README.md) for the exact parity reproduction commands against `archive/results_{0,1,3}.json.gz`.

## Verified References

- D. Richard, M. Ozawa, S. Patinet, E. Stanifer, B. Shang et al., *Phys. Rev. Mater.* **4**, 113609 (2020), DOI: `10.1103/physrevmaterials.4.113609`.
- D. J. Korchinski, J. Rottler, *Soft Matter* **20**, 7891–7913 (2024), [arXiv:2404.08220](https://arxiv.org/abs/2404.08220), DOI: `10.1039/D4SM00619D`.
- D. Korchinski, J. Rottler, *Phys. Rev. E* **106**, 034103 (2022), [arXiv:2204.07545](https://arxiv.org/abs/2204.07545), DOI: `10.1103/PhysRevE.106.034103`.
- M. Suda, E. Lerner, E. Bouchbinder, [arXiv:2610.09619](https://arxiv.org/abs/2610.09619) (2026).
- M. Jannesari Ghomsheh, A. Roy, D. L. Koch, S. Hormozi, *J. Fluid Mech.* **1027**, A32 (2026), DOI: `10.1017/jfm.2025.11095`.
- C. E. Maloney, D. J. Lacks, *Phys. Rev. E* **73**, 061106 (2006), [arXiv:cond-mat/0508534](https://arxiv.org/abs/cond-mat/0508534), DOI: `10.1103/PhysRevE.73.061106`.
- W. L. Johnson, K. Samwer, *Phys. Rev. Lett.* **95**, 195501 (2005), DOI: `10.1103/PhysRevLett.95.195501`.
- J. Chattoraj, C. Caroli, A. Lemaître, *Phys. Rev. Lett.* **105**, 266001 (2010), [arXiv:1005.1179](https://arxiv.org/abs/1005.1179), DOI: `10.1103/PhysRevLett.105.266001`.
- E. E. Ferrero, K. Martens, J.-L. Barrat, *Phys. Rev. Lett.* **113**, 248301 (2014), [arXiv:1407.8014](https://arxiv.org/abs/1407.8014), DOI: `10.1103/PhysRevLett.113.248301`.
- A. Nicolas, E. E. Ferrero, K. Martens, J.-L. Barrat, *Rev. Mod. Phys.* **90**, 045006 (2018), [arXiv:1708.09194](https://arxiv.org/abs/1708.09194), DOI: `10.1103/RevModPhys.90.045006`.
- G. Picard, A. Ajdari, F. Lequeux, L. Bocquet, *Eur. Phys. J. E* **15**, 371–381 (2004), [arXiv:cond-mat/0403647](https://arxiv.org/abs/cond-mat/0403647), DOI: `10.1140/epje/i2004-10054-8`.
- J. Lin, E. Lerner, A. Rosso, M. Wyart, *Proc. Natl. Acad. Sci. USA* **111**, 14382–14387 (2014), [arXiv:1403.6735](https://arxiv.org/abs/1403.6735), DOI: `10.1073/pnas.1406391111`.
- M. Ozawa, L. Berthier, G. Biroli, A. Rosso, G. Tarjus, *Proc. Natl. Acad. Sci. USA* **115**, 6656–6661 (2018), [arXiv:1803.11502](https://arxiv.org/abs/1803.11502), DOI: `10.1073/pnas.1806156115`.
