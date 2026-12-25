# Archived `PC-1906` Baseline (`solve.cpp` and 512-Replica Outputs)

This directory contains the unmodified original source code and raw JSON outputs (gzipped reproducibly at level 9 with `mtime=0`) audited in this repository:

- **Provenance:** Generated in the author's own private exploratory 2D elastoplastic batch run (`PC-1906`, `fam06` `yielding()` branch shared with `PC-1861` #7383, 4 shards x 128 replicas = 512 replicas, `L = 48`, `t_max_recorded = 53729`, compiled with `g++ -O3 -march=znver3 -std=c++17 -fopenmp`, run 2026-12-18 to 2026-12-19 prior to the audit). These files are **not** taken from an external third-party repository. They are redistributed here (code under Apache-2.0, data under CC BY 4.0) so reviewers can independently verify every audit count, bug location, and parity check directly from the original artifacts.
- **No modifications:** `solve.cpp` is byte-identical to the original 174-line source file. Each `results_<shard>.json.gz` decompresses byte-identically to the original `results_<shard>.json`. Exact sizes and SHA-256 checksums are recorded in `manifest.json` and checked by `verify.py`.

## Files

| File | Shard | `T` | Replicas | Compressed bytes | Uncompressed bytes | Uncompressed SHA-256 |
|---|---:|---:|---:|---:|---:|---|
| `solve.cpp` | — | — | — | — | 7,449 | `af94f81234a916395d8bdd66b11a7e0496d6cf30611d9e6bee5b8c1976658e7a` |
| `results_0.json.gz` | 0 | `0.000` | 128 | 121,505 | 456,628 | `8ce41e34836e965fd50ff23df28b3922580104ae2debf17efee029065722208e` |
| `results_1.json.gz` | 1 | `0.006` | 128 | 24,016 | 619,314 | `c6b7f47e0acba96663271f8462548a3957a632d58492af0dc178531246cc175a` |
| `results_2.json.gz` | 2 | `0.012` | 128 | 24,376 | 619,536 | `98dfc8ebae5e8e76a30814074c427abe9e4e67d12e776ac89829def3d2a75ef2` |
| `results_3.json.gz` | 3 | `0.018` | 128 | 26,793 | 619,942 | `b28ac5b32c0922721219c5d9b81fd4148acaf016a0ab338147966ebe98263020` |

Each shard covers `age in {0.0, 0.15, 0.30, 0.45}` and `rate = 10^{-5 + (idx % 6) * 0.5}` across `L = 48` (`N = 2,304` sites).

## Reproducing the Parity Check

To reproduce the parity comparison between `submission/solve_fixed.cpp.gz` and the archived outputs:

```bash
gunzip -c submission/solve_fixed.cpp.gz > /tmp/solve_fixed.cpp
g++ -O3 -std=c++17 -Wall -Wextra -fopenmp /tmp/solve_fixed.cpp -o /tmp/solve_fixed
/tmp/solve_fixed --mode parity --pc 1906 --shard 0 --rep-start 0 --reps 2 --L 48 --max-steps 60000 --threads 1 --out /tmp/p0.json
/tmp/solve_fixed --mode parity --pc 1906 --shard 1 --rep-start 0 --reps 1 --L 48 --max-steps 60000 --threads 1 --out /tmp/p1.json
/tmp/solve_fixed --mode parity --pc 1906 --shard 3 --rep-start 0 --reps 1 --L 48 --max-steps 60000 --threads 1 --out /tmp/p3.json
```

Compare `samples`, `events`, and `trace` against `archive/results_0.json.gz`, `archive/results_1.json.gz`, and `archive/results_3.json.gz`. Expected result: `sh0_rep0`, `sh0_rep1`, and `sh3_rep0` match bit-for-bit across all fields; `sh1_rep0` matches exactly on `samples`, `events`, and 81/82 `trace` rows, with row `t = 1` differing by `8.13e-20` in `eps` and `block/(t-prev)` (floating-point cancellation near `mean(s) ~ 0`).

To compile `archive/solve.cpp` itself: `g++ -O3 -march=znver3 -std=c++17 -fopenmp archive/solve.cpp -o /tmp/solve_orig` (run as `/tmp/solve_orig 1906 <shard> <out.json>`).
