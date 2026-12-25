#!/usr/bin/env python3
"""Run 15 independent tamper tests against verify.py in isolated temp copies."""

import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile


def make_copy(src_repo, dst_repo):
    os.makedirs(os.path.join(dst_repo, "submission"), exist_ok=True)
    shutil.copy2(os.path.join(src_repo, "verify.py"), os.path.join(dst_repo, "verify.py"))
    for fn in ["solve_fixed.cpp.gz", "raw_metrics.json.gz", "revision2_metrics.json.gz", "results_summary.json"]:
        shutil.copy2(os.path.join(src_repo, "submission", fn), os.path.join(dst_repo, "submission", fn))
    shutil.copytree(os.path.join(src_repo, "archive"), os.path.join(dst_repo, "archive"))


def run_verify(repo_dir):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    return subprocess.run(
        [sys.executable, os.path.join(repo_dir, "verify.py")],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, env=env
    )


def rewrite_raw_and_rehash(repo_dir, mutate_fn):
    raw_gz = os.path.join(repo_dir, "submission", "raw_metrics.json.gz")
    sum_p = os.path.join(repo_dir, "submission", "results_summary.json")
    raw = json.loads(gzip.open(raw_gz, "rb").read().decode("utf-8"))
    summary = json.load(open(sum_p))
    mutate_fn(raw, summary)
    raw_bytes = (json.dumps(raw, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")
    with open(raw_gz, "wb") as fraw:
        with gzip.GzipFile(filename="raw_metrics.json", mode="wb", fileobj=fraw, mtime=0) as gz:
            gz.write(raw_bytes)
    summary["raw_metrics_uncompressed_sha256"] = hashlib.sha256(raw_bytes).hexdigest()
    open(sum_p, "w").write(json.dumps(summary, indent=2, sort_keys=True) + "\n")


def main():
    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    results = []

    def t_case(name, mutate):
        with tempfile.TemporaryDirectory() as td:
            cp = os.path.join(td, "r")
            make_copy(repo, cp)
            mutate(cp)
            p = run_verify(cp)
            ok = (p.returncode != 0)
            msg = (p.stderr or p.stdout).strip().splitlines()[-1][:140] if (p.stderr or p.stdout).strip() else ""
            results.append((name, ok, p.returncode, msg))

    # 1. Flip parity flag (rehashed so physics check catches it)
    t_case("flip_parity_flag", lambda cp: rewrite_raw_and_rehash(cp, lambda r, s: r["parity"]["sh3_rep0"].update(trace_exact=False)))

    # 2. Perturb stress_ss in raw data without updating summary
    def m2(cp):
        raw_gz = os.path.join(cp, "submission", "raw_metrics.json.gz")
        raw = json.loads(gzip.open(raw_gz, "rb").read().decode("utf-8"))
        raw["datasets"]["C_pic_T006_1p000em03"]["replicas"][0]["stress_ss"] *= 1.05
        with open(raw_gz, "wb") as fraw:
            with gzip.GzipFile(filename="raw_metrics.json", mode="wb", fileobj=fraw, mtime=0) as gz:
                gz.write((json.dumps(raw, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8"))
    t_case("perturb_raw_stress_ss_5pct", m2)

    # 3. Corrupt kernel sum_G conservation (rehashed)
    t_case("corrupt_kernel_sum_G", lambda cp: rewrite_raw_and_rehash(cp, lambda r, s: r["kernel_diagnostics"]["picard"].update(sum_G=1e-3)))

    # 4. Corrupt empirical hazard histogram (rehashed)
    def m4(raw, s):
        raw["datasets"]["C_pic_T012_1p000em04"]["fire_th_ss_sum"][5] *= 10
    t_case("corrupt_hazard_histogram", lambda cp: rewrite_raw_and_rehash(cp, m4))

    # 5. Perturb JS/CCL R2 in summary only
    def m5(cp):
        sp = os.path.join(cp, "submission", "results_summary.json")
        s = json.load(open(sp))
        s["scaling_analysis"]["delta_sigma_ss_th_models"]["js_ccl_2_3"]["r2"] -= 0.01
        open(sp, "w").write(json.dumps(s, indent=2, sort_keys=True) + "\n")
    t_case("perturb_js_ccl_r2", m5)

    # 6. Inject excessive KMC stress conservation error (rehashed)
    t_case("exceed_kmc_stress_err", lambda cp: rewrite_raw_and_rehash(
        cp, lambda r, s: r["datasets"]["C_pic_T006_1p000em03"]["replicas"][0].update(max_stress_err=1e-5)))

    # 7. Revert Arrhenius fix marker inside solve_fixed.cpp.gz
    def m7(cp):
        cg = os.path.join(cp, "submission", "solve_fixed.cpp.gz")
        txt = gzip.open(cg, "rb").read().decode("utf-8").replace("exp(-gap * sqrt(gap) / cfg.T)", "(-expm1(-pow(gap, 1.5) / cfg.T))")
        with open(cg, "wb") as fraw:
            with gzip.GzipFile(filename="solve_fixed.cpp", mode="wb", fileobj=fraw, mtime=0) as gz:
                gz.write(txt.encode("utf-8"))
    t_case("revert_cpp_arrhenius_fix", m7)

    # 8. Inject NaN into results_summary.json
    def m8(cp):
        sp = os.path.join(cp, "submission", "results_summary.json")
        txt = open(sp).read().replace('"max_kmc_stress_err":', '"_inj": NaN, "max_kmc_stress_err":', 1)
        open(sp, "w").write(txt)
    t_case("inject_nan_summary", m8)

    # 9. Tamper one shard output in archive/results_1.json.gz
    def m9(cp):
        p = os.path.join(cp, "archive", "results_1.json.gz")
        d = json.loads(gzip.open(p, "rb").read().decode("utf-8"))
        d["replicas"][0]["events"][1] += 1
        with open(p, "wb") as fout:
            with gzip.GzipFile(filename="results_1.json", mode="wb", fileobj=fout, compresslevel=9, mtime=0) as gz:
                gz.write(json.dumps(d).encode("utf-8"))
    t_case("tamper_archive_results_gz", m9)

    # 10. Tamper archive/solve.cpp line 58 bug marker
    def m10(cp):
        p = os.path.join(cp, "archive", "solve.cpp")
        txt = open(p).read().replace("un()>=-expm1(-pow(gap,1.5)/T)", "un()>=exp(-pow(gap,1.5)/T)")
        open(p, "w").write(txt)
    t_case("tamper_archive_solve_cpp", m10)

    # 11. Perturb KR24 Eq.(70,72)+Eq.(24) R2 in summary only
    def m11(cp):
        sp = os.path.join(cp, "submission", "results_summary.json")
        s = json.load(open(sp))
        s["scaling_analysis"]["kr24_comparison"]["kr24_eq70_72_exact_mode_eq24_2param"]["r2"] -= 0.001
        open(sp, "w").write(json.dumps(s, indent=2, sort_keys=True) + "\n")
    t_case("perturb_kr24_eq70_72_r2", m11)

    # 12. Perturb Suite H crossover (0.006, 1e-2) dr_dx_ratio in summary
    def m12(cp):
        sp = os.path.join(cp, "submission", "results_summary.json")
        s = json.load(open(sp))
        for row in s["suite_h_comparison"]:
            if row["tag_suffix"] == "T006_1p000em02":
                row["dr_dx_ratio"] = 2.5
        open(sp, "w").write(json.dumps(s, indent=2, sort_keys=True) + "\n")
    t_case("perturb_suite_h_crossover_ratio", m12)

    # 13. Corrupt band_ipr_pk in revision2_metrics.json.gz (rehashed so max(row,col) check catches it)
    def m13(cp):
        r2_gz = os.path.join(cp, "submission", "revision2_metrics.json.gz")
        sp = os.path.join(cp, "submission", "results_summary.json")
        r2 = json.loads(gzip.open(r2_gz, "rb").read().decode("utf-8"))
        s = json.load(open(sp))
        r2["band_ipr_reruns"]["D_picard_age045_T006_1p000em03"]["replicas"][3]["band_ipr_pk"] = 1.0
        rb = (json.dumps(r2, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")
        with open(r2_gz, "wb") as fout:
            with gzip.GzipFile(filename="revision2_metrics.json", mode="wb", fileobj=fout, compresslevel=9, mtime=0) as gz:
                gz.write(rb)
        s["revision2_metrics_uncompressed_sha256"] = hashlib.sha256(rb).hexdigest()
        open(sp, "w").write(json.dumps(s, indent=2, sort_keys=True) + "\n")
    t_case("corrupt_rev2_band_ipr_pk", m13)

    # 14. Perturb quoted Suite D band_ipr_pk in results_summary.json
    def m14(cp):
        sp = os.path.join(cp, "submission", "results_summary.json")
        s = json.load(open(sp))
        s["revision2"]["band_ipr_updates"]["suite_d_age045_T006_1e3"]["picard"]["mean_band_ipr_pk"] = 15.29
        open(sp, "w").write(json.dumps(s, indent=2, sort_keys=True) + "\n")
    t_case("perturb_rev2_suite_d_band_ipr", m14)

    # 15. Perturb N0 34-pt KR24 Eq.(13)+Eq.(24) R2 in results_summary.json
    def m15(cp):
        sp = os.path.join(cp, "submission", "results_summary.json")
        s = json.load(open(sp))
        s["revision2"]["suite_c_34pt_noise_comparison"]["fits_s00_same_34pts"]["kr24_eq13_exact_mean_eq24_2param"]["r2"] -= 0.005
        open(sp, "w").write(json.dumps(s, indent=2, sort_keys=True) + "\n")
    t_case("perturb_rev2_n0_kr24_eq13_r2", m15)

    passed = sum(1 for _, ok, _, _ in results if ok)
    for name, ok, rc, msg in results:
        print("[%s] %s (rc=%d): %s" % ("PASS" if ok else "FAIL", name, rc, msg))
    print("TAMPER_SUITE: %d/%d caught" % (passed, len(results)))
    sys.exit(0 if passed == len(results) else 1)


if __name__ == "__main__":
    main()
