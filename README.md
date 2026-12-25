# PC-1906: Thermal and mechanical activation of individual soft spots under shear

Deep audit, bug repair, exact periodic Eshelby upgrade, and exact event-driven inhomogeneous-Poisson continuous-time kinetic Monte Carlo (KMC) analysis of the archived 512-replica `PC-1906` (`fam06`) 2D sheared elastoplastic lattice study.

> **Shared `fam06` lineage disclosure:** `PC-1906` shares a byte-identical `solve.cpp` (`yielding()` branch) with [`PC-1861` (#7383)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7383), which audited the constant-stress creep branch (`pc == 1861`). This repository audits the **imposed-strain-rate** branch (`pc == 1906`: `loading = 10^{-5 + (idx%6)*0.5}`, `T = sh * 0.006`, mean-stress conservation `mean(s) == gamma_dot * t - eps`) and adapts `PC-1861`'s repaired solver with an exact event-driven upper-incomplete-gamma hazard integrator for continuous shear ramping.

## Summary of Archive Audit (512 Replicas, `L = 48`, `t_max_recorded = 53729`)

Parity reproduction (`--mode parity`) against the archived `solve.cpp` matches `sh0_rep0`, `sh0_rep1`, and `sh3_rep0` bit-for-bit across `samples`, `events`, and all 82 `trace` rows, and matches `sh1_rep0` exactly on `samples`, `events`, and 81/82 `trace` rows (row `t = 1` differs by `8.13e-20`, floating-point cancellation at `mean(s) ~ 0`).

All **384 / 512** finite-temperature archive runs (`T in {0.006, 0.012, 0.018}`) are **completely invalidated** by Bug 1, collapsing the glass into a trivial Newtonian dashpot (`sigma_ss = 1.25 * gamma_dot`, independent of `T` and `age`), and all **512 / 512** runs suffer from severe Eshelby kernel truncation (Bug 2):

| # | Severity | Location (`solve.cpp`) | Finding |
|---|---|---|---|
| 1 | **Critical** | line 58 | **Inverted thermal activation probability.** `un() >= -expm1(-pow(gap, 1.5)/T)` skips when `u >= 1 - exp(-gap^{3/2}/T)`, so sites fire with probability `1 - exp(-gap^{3/2}/T)` instead of Arrhenius `exp(-gap^{3/2}/T)`. Across all **17,694,720,000** trials per shard, `sh1 (T=0.006)` fires **17,694,719,996** times (`0.9999999998`, **4** missed, all in bins `1, 2, 4`), `sh2 (T=0.012)` fires **17,694,719,996** times (**4** missed, bins `1, 2, 4, 5`), and `sh3 (T=0.018)` fires **17,694,719,963** times (**37** missed, bins `1, 2, 3, 4, 6`; bin `1` fires only `1/24`!). In every final log block (`dt = 5757`), `ne = 13,264,128 = 48^2 * 5757`, `mech = 0`, `maxact = 276,336 = 48 * 5757`, and `sigma_end = 1.25 * gamma_dot` to relative error **`1.265e-09`**. |
| 2 | **High** | lines 62–66 | **Truncated `[-3, 3]` Eshelby kernel.** Cutting `cos(4*theta)/r^2` to `j,l in [-3,3]` with `w0 = 0.08` yields zero-sum equivalent `G(0,0) = -1.164758`, omits 76% of off-site `L1` redistribution (`1.7170` vs `7.1860` for periodic Picard), and collapses `G_hat(1,0) - G_hat(1,1)` from `+1.572190` to `-0.001665` (wrong sign, **944x smaller**). |
| 3 | **Medium** | lines 44, 53 | **Insufficient strain at lowest rate (`T = 0`).** At `gamma_dot = 1e-5`, `t_max_recorded = 53729` yields `gamma_end = 0.537`, which never reaches yielding (`peak_s = 0.5119–0.5372 < sigma_c`, `tot_ev = 0.5–164`); at `gamma_dot = 3.162e-5` (`gamma_end = 1.699`), `age = 0.45` has not fully relaxed past overshoot (`s_end = 0.5759` vs steady `0.555`). |
| 4 | **Medium** | line 73 | **Unnormalized block row activity.** `max_element(activity)` sums over exponentially growing log-time blocks (`next = 1 + int(1.12*t)`), reaching `276,336 = 48 * 5757` in the final block at constant firing. |
| 5 | **Medium** | lines 53, 56, 58 | **Discrete-time `dt = 1` sweep mixing & unlogged tail.** At `T = 0.006, gamma_dot = 1e-3`, repaired `picard` sweep (`dt = 1`) gives `f_mech = 0.3089` (`sync`) / `0.3105` (`async`) vs exact continuous-time KMC `f_mech_tot = 0.4022` (23% undercount), and `t <= 60000` stops logging at `t = 53729` (10.5% unlogged). |
| 6 | **Low** | lines 27, 57 | **Boundary/guard bugs.** `gap == 0` maps to histogram bin `1` (positive) instead of bin `0` (unstable); `has_bad_num` omits `:-inf`. |

## Exact Formulation & Repairs in `submission/solve_fixed.cpp.gz`

Between plastic rearrangements, imposed shear rate `gamma_dot` ramps every site uniformly: `s_i(t + tau) = s_i(t) + gamma_dot * tau`. For Arrhenius hazard `r(x, T) = exp(-x^{3/2}/T)` (`nu_0 = 1`), the exact cumulative thermal hazard over gap interval `[a, b]` is a closed-form upper incomplete gamma integral:

```text
Q(x, T) = int_x^inf exp(-u^{3/2}/T) du = (2/3) T^{2/3} Gamma(2/3, x^{3/2}/T)
```

implemented via scaled `exp(z) Gamma(2/3, z)` (series for `z < 1.5`, Legendre continued fraction for `z >= 1.5`, 8-point Gauss–Legendre for `Delta z < 0.05`, verified to `~1e-15` relative error against smooth `u = x^2` Simpson quadrature; `z = 1.5` boundary jump `2.33e-7` from `selftest`), solved via progressive-bracket safeguarded Newton–Raphson with exact competing-process site selection at `tau*`, instantaneous athermal avalanches (`random` and `extremal`), and exact uniform unloading `G_sr(r) = G(r) - 1/N` so `sum(G_sr) = -1` and `mean(s) == gamma - eps`.

Across **258 datasets (1,488 new replicas, `L in {24, 32, 48, 64, 96}`)**, maximum mean-stress conservation error is **`1.069e-13`** across all KMC datasets (`4.017e-12` including the 60,000-sweep `buggy` trunc control).

## Key Physics Results

### 1. Exact Isolated-Spot Activation Law & Validation (Suite B, 15 `(T, gamma_dot)` points)

For an isolated soft spot starting far from instability (`x_0^{3/2} >> T`), the exact total thermal hazard accumulated before reaching mechanical instability `x = 0` is:

```text
Lambda_inf(T, gamma_dot) = (2/3) Gamma(2/3) T^{2/3} / gamma_dot  ~= 0.902745 * T^{2/3} / gamma_dot
P_th(T, gamma_dot)   = 1 - exp(-Lambda_inf)
P_mech(T, gamma_dot) = exp(-Lambda_inf)
```

Across `T in {0.006, 0.018}` and `Lambda_inf in [0.094, 2980.8]`, `isolated` KMC matches exact analytical predictions with **`max |f_trig_mech - exp(-Lambda_inf)| = 0.00419`** and **`max rel err E[x_act] = 0.00849`**:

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

In the full interacting 2D Picard solid, direct exposure-weighted conditional hazards `N_fire(b) / t_exp(b)` reproduce the exact Arrhenius barrier law `-ln r = x^{3/2}/T` with `R^2 = 0.99951–0.99994` and recovered `1/T` errors of **`0.48%–1.50%`** (`T=0.006, 1e-3`: `164.22` vs `166.67`; `T=0.012, 1e-4`: `82.93` vs `83.33`, fitted `beta = 1.5063`; `T=0.018, 1e-3`: `55.28` vs `55.56`).

### 2. Thermal-vs-Mechanical Phase Diagram, Rheology Collapse & Avalanche Control (Suite C, `L = 48`)

At `T = 0`, Picard KMC yields rate-independent AQS flow stress `sigma_c(0) = 0.61523` (`rate = 1e-3`, `mean_S = 12.70`). Across **7 temperatures (`T = 0.001..0.050`) and 6.5 decades of shear rate (`1e-7..3.16e-1`)**:

1. **Macroscopic flow-stress softening (`n = 68`, `f_trig_mech < 0.2`)** collapses tightly onto the Johnson–Samwer / Chattoraj–Caroli–Lemaître fold-catastrophe law `[T ln(c T^{2/3}/gamma_dot)]^{2/3}` (`R^2 = 0.99542`, `RMSE = 0.00668`, `c = 1.284`, `slope = 0.5435`, `intercept = -0.00294`; through origin `R^2 = 0.99504`), decisively outperforming linear-barrier `beta = 1` (`R^2 = 0.96280`, `RMSE = 0.01904`), Eyring `T ln(1/gamma_dot)` (`R^2 = 0.96245`), pure `T^{2/3}` (`R^2 = 0.54363`), and pure `ln(gamma_dot)` (`R^2 = 0.21322`).
2. **Microscopic deviation from isolated saddle law:** Isolated soft spots follow `x_act^{3/2}/T = ln(2T / (3 gamma_dot x_act^{1/2})) + const` with **`slope = 1.0260`, `R^2 = 0.99993`**. In the interacting 2D Picard solid, Eshelby kicks (`1,571–2,127` kicks per soft-spot lifetime in Suite H) pull the slope down to **`0.7122` (`R^2 = 0.85890`)**, shifting `x_act` downward by **27–32%** (`0.0487` vs `0.0709` at `T = 0.006, gamma_dot = 1e-3`) and maintaining a substantial **avalanche-induced mechanical event fraction** even when isolated theory predicts zero (`f_mech_tot = 0.4022` at `Lambda_inf = 29.8`, `0.1239` at `Lambda_inf = 2981`, `0.0465` at `Lambda_inf = 298,080` for `T = 0.006`).
3. **Avalanche size collapses on activation stress/gap, NOT `Lambda_inf`:** Across `n = 34` thermally triggered state points (`f_trig_mech < 0.02`, `1.02 < mean_S < 6.0`), `ln(mean_S - 1)` correlates with `ln(sigma_c0 - sigma_ss)` (**`R^2 = 0.89639`, slope `-1.988`**) and `ln(x_act)` (**`R^2 = 0.86406`, slope `-1.720`**), whereas `ln(Lambda_inf)` has **`R^2 = 0.01756`** (no collapse), consistent with the activation stress scale `x_a(T, gamma_dot)` framework of Korchinski & Rottler (`2404.08220`).
4. **Soft-spot thermal sensitivity as stability evolves (Suite H):** For `r(x, T) = exp(-x^{3/2}/T)`, log-sensitivities vanish as the fold is approached (`|d ln r/dx| = (3/2) x^{1/2}/T`, `d ln r/d ln T = x^{3/2}/T`), while absolute susceptibilities peak sharply at finite gap: `|dr/dx|` peaks at `x_s* = (T/3)^{2/3}` and `dr/dT` peaks at `x_T* = T^{2/3}`. Because elastic Eshelby kicks drive soft spots closer to `x_s*`, mean `|dr/dx|` of activating spots at `T = 0.006, gamma_dot = 1e-5` rises **57x** relative to isolated spots (`4.319` vs `0.076`).

### 3. Eshelby Kernel Truncation Eliminates Shear Banding & Suppresses Avalanches (Suite D, `L = 48`)

| Kernel (`age = 0.45, T = 0.006, rate = 1e-3`) | `G(0,0)` | `L1` off | `G_hat(1,0)-G_hat(1,1)` | `sigma_ss` | `sigma_pk` | `f_mech_tot` | `mean_S` | `x_act` | `row_ipr_pk` | `row_ipr_ss` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `picard` | `-1.000000` | `7.1860` | `+1.572190` | `0.6027` | `0.8281` | `0.7291` | `3.72` | `0.0345` | **`15.29`** | **`15.96`** |
| `picard_cont` | `-1.000000` | `8.0329` | `+1.754051` | `0.5972` | `0.8143` | `0.6609` | `3.04` | `0.0354` | **`18.64`** | **`15.74`** |
| `trunc` | `-1.164758` | `1.7170` | `-0.001665` | `0.5184` | `0.9330` | `0.0167` | `1.02` | `0.0642` | `1.00` | `1.00` |
| `trunc_matched` | `-1.000000` | `2.0106` | `-0.002969` | `0.5895` | `0.9413` | `0.1243` | `1.14` | `0.0627` | `1.01` | `1.00` |
| `isolated` | `-1.000000` | `0.0000` | `0.000000` | `0.5775` | `0.9595` | `0.0000` | `1.00` | `0.0709` | `1.00` | `1.00` |

Both `trunc` and `trunc_matched` completely abolish shear banding (`row_ipr = 1.00–1.01` vs `15.29–18.64`), suppress `f_mech_tot` by **44x** (`trunc`) and **5.9x** (`trunc_matched`), inflate peak stress by `+0.105` to `+0.113`, and nearly double `x_act` (`0.063–0.064` vs `0.0345`).

### 4. Aging, Finite-Size Scaling & Controls (Suites E, F, G)

- **Aging (Suite E):** Increasing `age = 0.00 -> 0.45` raises `sigma_peak` and drives shear-band localization (`row_ipr_pk`: `~1.3 -> 20.4` at `T=0`, `1.2–2.3 -> 15–29` at `T=0.006, 1e-3`). Aged peak softening (`pk0 = 0.87172`, `age = 0.45`) fits JS/CCL (`R^2 = 0.96267`, `RMSE = 0.01374`) closely alongside `free_beta = 1.1` (`R^2 = 0.96931`) — weaker separation than steady-state `sigma_ss` because shear-band nucleation is governed by extreme-value weakest-link statistics and stress-overshoot dynamics.
- **Finite-size scaling (Suite F, `L = 24, 32, 48, 64, 96`):** At `T = 0`, `mean_S` grows with `L` (`8.65 -> 18.72`, `S_max: 83 -> 439`) and `sigma_ss` converges slowly upward (`0.6006 -> 0.6235`). At `T = 0.006, rate = 1e-3`, `x_act` is nearly size-independent (`0.0479 -> 0.0499`) and `f_mech_tot` stabilizes (`0.454 -> 0.344`), while at `age = 0.45` strong shear banding persists across all `L` (`row_ipr_pk = 6.89–29.52`, `26.98` at `L = 96`).
- **Controls (Suite G):** `mech_order = extremal` reproduces `random` closely (`T=0.006, 1e-3`: `sigma_ss = 0.5748` vs `0.5751`, `x_act = 0.0486` vs `0.0487`, `f_mech_tot = 0.4053` vs `0.4022`, `mean_S = 1.70` vs `1.67`). Setting `drop_frac = 1.0` shifts `sigma_c(0)` downward from `0.6152` to `0.5176` while preserving `x_act = 0.0492` vs `0.0487` and `f_mech_tot = 0.4351` vs `0.4022`.

### Scope Limits & Caveats

- Mesoscale 2D scalar lattice model without particle inertia, finite relaxation time (`tau_rel -> 0` instantaneous avalanches), convection, or thermal softening; the `x^{3/2}` barrier law is a model input rather than derived from atomistic coordinates.
- At high `T` and very low `gamma_dot` (`T = 0.050, gamma_dot = 1e-7`), `x_act = 0.714` becomes comparable to `y_i in [0.7, 1.3]`, leaving the asymptotic small-gap regime.
- Aged brittle `sigma_peak` softening is noisier across `beta` (`R^2 = 0.963` vs `0.969` for `beta = 1.1`) than steady-state `Delta_sigma_ss` (`R^2 = 0.9954`).
- Empirical hazard fits from fixed-width `0.025` bins show slight Jensen curvature at small `T = 0.003` (`beta_app = 1.28–1.34`), disappearing as `T` widens the populated range (`beta_app = 1.506` at `T = 0.012, rate = 1e-4`).

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 tests/tamper_test.py
```

`verify.py` uses pure Python 3 stdlib only, recomputing **536 independent checks** directly from `submission/raw_metrics.json.gz`, `submission/results_summary.json`, and `submission/solve_fixed.cpp.gz` with byte-identical output (`check_output.txt`); `tests/tamper_test.py` catches **8/8** independent tampers.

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
