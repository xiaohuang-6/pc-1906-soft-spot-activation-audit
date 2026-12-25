#!/usr/bin/env python3
"""Pure Python 3 stdlib independent verifier for PC-1906 submission."""

import gzip
import hashlib
import json
import math
import os
import sys

C_LAMBDA = (2.0 / 3.0) * math.gamma(2.0 / 3.0)


def check_no_nan_inf(obj, path="root"):
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise AssertionError("Non-finite float at %s: %r" % (path, obj))
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_no_nan_inf(v, "%s.%s" % (path, k))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_no_nan_inf(v, "%s[%d]" % (path, i))


def ols_fit(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = my - slope * mx
    sst = sum((y - my) ** 2 for y in ys)
    sse = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
    return slope, intercept, (1.0 - sse / sst if sst > 0 else 1.0), math.sqrt(sse / n)


def ref_Q(x, T):
    if x < 0.0:
        x = 0.0
    x0 = math.sqrt(x)
    x1 = math.sqrt(max(x + 1.0, (50.0 * T) ** (2.0 / 3.0) if T > 0 else 1.0))
    N = 400
    h = (x1 - x0) / N
    s = 0.0
    for k in range(N + 1):
        t = x0 + k * h
        z = (t * t * t) / T
        f = 2.0 * t * math.exp(-z) if z < 700.0 else 0.0
        wt = 1.0 if (k == 0 or k == N) else (4.0 if (k % 2 == 1) else 2.0)
        s += wt * f
    return s * h / 3.0


def iso_exact_Ex(T, rate):
    xmax = max(0.3, (40.0 * T) ** (2.0 / 3.0))
    N = 400
    dx = xmax / N
    ex = 0.0
    pth = 0.0
    for k in range(N + 1):
        x = k * dx
        z = (x ** 1.5) / T
        r = (math.exp(-z) / rate) if z < 700.0 else 0.0
        q = ref_Q(x, T) / rate
        pdf = r * math.exp(-q) if q < 700.0 else 0.0
        wt = 1.0 if (k == 0 or k == N) else (4.0 if (k % 2 == 1) else 2.0)
        ex += wt * x * pdf
        pth += wt * pdf
    ex *= dx / 3.0
    pth *= dx / 3.0
    return ex / pth


def main():
    repo = os.path.dirname(os.path.abspath(__file__))
    sub = os.path.join(repo, "submission")
    raw_gz = os.path.join(sub, "raw_metrics.json.gz")
    sum_p = os.path.join(sub, "results_summary.json")
    cpp_gz = os.path.join(sub, "solve_fixed.cpp.gz")

    checks = 0

    def ok(cond, msg):
        nonlocal checks
        if not cond:
            raise AssertionError("CHECK FAILED: " + msg)
        checks += 1

    # 1. File existence & strict JSON (reject NaN/Infinity tokens)
    def reject_const(c):
        raise ValueError("Invalid JSON constant: " + c)

    raw_bytes = gzip.open(raw_gz, "rb").read()
    raw = json.loads(raw_bytes.decode("utf-8"), parse_constant=reject_const)
    summary = json.loads(open(sum_p, "r").read(), parse_constant=reject_const)
    cpp_bytes = gzip.open(cpp_gz, "rb").read()
    cpp_txt = cpp_bytes.decode("utf-8")
    ok(raw["problem"] == "PC-1906" and summary["problem"] == "PC-1906", "problem id mismatch")

    # 2. Finite numbers everywhere
    check_no_nan_inf(raw, "raw")
    check_no_nan_inf(summary, "summary")
    ok(True, "all values finite")

    # 3. SHA-256 integrity
    raw_sha = hashlib.sha256(raw_bytes).hexdigest()
    cpp_sha = hashlib.sha256(cpp_bytes).hexdigest()
    ok(raw_sha == summary["raw_metrics_uncompressed_sha256"], "raw_metrics SHA-256 mismatch")
    ok(cpp_sha == summary["solve_fixed_cpp_sha256"], "solve_fixed.cpp SHA-256 mismatch")

    # 4. Source repair markers inside solve_fixed.cpp.gz
    ok("exp(-gap * sqrt(gap) / cfg.T)" in cpp_txt, "missing Arrhenius sweep fix marker")
    ok("scaled_upper_gamma_2_3" in cpp_txt, "missing exact incomplete-gamma KMC hazard")
    ok("-4.0 * qx * qx * qy * qy / (q2 * q2)" in cpp_txt, "missing exact Picard Eshelby propagator")
    ok("G_sr[i] = K.G[i] - inv_n" in cpp_txt, "missing strain-rate zero-mean unloading")

    # 5. Archive audit invariants (512 replicas, 384 finite-T saturated)
    arc = raw["archive_audit"]
    ok(sum(arc["sh%d" % i]["n_reps"] for i in range(4)) == 512, "archive replica count != 512")
    ok(arc["sh0"]["T"] == 0.0 and arc["sh0"]["fire_frac"] < 0.01, "archive shard 0 unexpected")
    for i in [1, 2, 3]:
        sh = arc["sh%d" % i]
        ok(sh["fire_frac"] > 0.99999999, "archive sh%d not saturated" % i)
        ok(sh["max_rel_err_1p25_rate"] < 1e-8, "archive sh%d s_end != 1.25*rate" % i)
        ok(sh["last_ne_set"] == [13264128] and sh["last_mech_set"] == [0] and sh["last_maxact_set"] == [276336],
           "archive sh%d last block counts mismatch" % i)
        ok(all(b[0] <= 6 for b in sh["missed_bins"]), "archive sh%d missed events not in smallest bins" % i)
    ok(arc["sh1"]["missed_events"] == 4 and arc["sh2"]["missed_events"] == 4 and arc["sh3"]["missed_events"] == 37,
       "archive missed event counts mismatch")

    # 6. Parity checks
    par = raw["parity"]
    ok(par["sh0_rep0"]["samples_exact"] and par["sh0_rep0"]["events_exact"] and par["sh0_rep0"]["trace_exact"],
       "sh0_rep0 parity failed")
    ok(par["sh0_rep1"]["samples_exact"] and par["sh0_rep1"]["events_exact"] and par["sh0_rep1"]["trace_exact"],
       "sh0_rep1 parity failed")
    ok(par["sh3_rep0"]["samples_exact"] and par["sh3_rep0"]["events_exact"] and par["sh3_rep0"]["trace_exact"],
       "sh3_rep0 parity failed")
    ok(par["sh1_rep0"]["samples_exact"] and par["sh1_rep0"]["events_exact"]
       and par["sh1_rep0"]["trace_diff_rows"] <= 1 and par["sh1_rep0"]["max_trace_abs_diff"] < 1e-18,
       "sh1_rep0 parity failed")

    # 7. Kernel invariants
    kd = raw["kernel_diagnostics"]
    ok(abs(kd["picard"]["sum_G"]) < 1e-13 and abs(kd["picard"]["sum_G_sr"] + 1.0) < 1e-13, "picard sum_G invalid")
    ok(abs(kd["picard"]["g00"] + 1.0) < 1e-13, "picard g00 != -1")
    ok(kd["picard"]["q_aniso_k1"] > 1.5 and kd["trunc"]["q_aniso_k1"] < 0.0, "kernel q_aniso sign/magnitude invalid")
    ok(abs(kd["picard"]["q_aniso_k1"] / kd["trunc"]["q_aniso_k1"]) > 900.0, "q_aniso ratio != >900x")
    ok(abs(kd["trunc"]["g00"] + 1.16475829711) < 1e-6, "trunc g00 mismatch")
    ok(abs(kd["picard_cont"]["sum_G"]) < 1e-13 and abs(kd["trunc_matched"]["sum_G"]) < 1e-13, "aux kernel sum_G invalid")

    # 8. Stress conservation & dataset summary consistency across ALL 258 datasets
    dss = raw["datasets"]
    sds = summary["datasets"]
    ok(len(dss) == summary["n_datasets"] == 258, "dataset count mismatch")
    max_err_all = 0.0
    max_err_kmc = 0.0
    tot_reps = 0
    for tag, d in dss.items():
        reps = d["replicas"]
        tot_reps += len(reps)
        mse = max(r["max_stress_err"] for r in reps)
        max_err_all = max(max_err_all, mse)
        if d["mode"] == "kmc":
            max_err_kmc = max(max_err_kmc, mse)
        sd = sds[tag]
        mean_ss = sum(r["stress_ss"] for r in reps) / len(reps)
        ok(abs(mean_ss - sd["mean_stress_ss"]) < 1e-9, "mean_stress_ss mismatch in " + tag)
        if d["mode"] == "kmc":
            mean_fm = sum(r["f_mech_tot_ss"] for r in reps) / len(reps)
            ok(abs(mean_fm - sd["mean_f_mech_tot_ss"]) < 1e-9, "mean_f_mech_tot_ss mismatch in " + tag)
    ok(tot_reps == summary["total_new_replicas"] == 1488, "total replica count mismatch")
    ok(max_err_all < 1e-11 and abs(max_err_all - summary["max_stress_err_all_datasets"]) < 1e-15, "max_stress_err mismatch")
    ok(max_err_kmc < 1e-12 and abs(max_err_kmc - summary["max_kmc_stress_err"]) < 1e-15, "max_kmc_stress_err mismatch")

    # 9. Suite A: buggy sweep collapses to 1.25*rate and wipes out age, fixed restores yielding & banding
    ok(abs(sds["A_sw_bug_sync_trunc_1em03_T006"]["mean_stress_ss"] - 0.00125) < 1e-7, "Suite A buggy stress_ss")
    ok(sds["A_sw_bug_sync_trunc_1em03_T006"]["mean_fire_frac"] > 0.999999, "Suite A buggy fire_frac")
    ok(abs(sds["A_sw_buggy_sync_picard_1em3_T006_age045"]["mean_stress_peak"] - 0.00125) < 1e-7, "Suite A buggy wipes age")
    ok(sds["A_sw_arrhenius_sync_picard_1em3_T006_age045"]["mean_stress_peak"] > 0.75, "Suite A arrhenius peak")
    ok(sds["A_sw_arrhenius_sync_picard_1em3_T006_age045"]["mean_row_ipr_ss"] > 3.0
       and sds["A_sw_arrhenius_sync_trunc_1em3_T006_age045"]["mean_row_ipr_ss"] < 1.05,
       "Suite A sweep banding contrast")

    # 10. Suite B: isolated KMC exact analytical validation across all 15 points
    b_tags = sorted(t for t in dss if t.startswith("B_iso_"))
    ok(len(b_tags) == 15, "Suite B point count != 15")
    max_ef = 0.0
    max_rx = 0.0
    iso_sad_x, iso_sad_y = [], []
    for t in b_tags:
        reps = dss[t]["replicas"]
        T = dss[t]["T"]
        rt = dss[t]["rate"]
        lam = C_LAMBDA * (T ** (2.0 / 3.0)) / rt
        fm_sim = sum(r["f_trig_mech_ss"] for r in reps) / len(reps)
        xa_sim = sum(r["xact_mean"] for r in reps) / len(reps)
        fm_thy = math.exp(-lam)
        xa_thy = iso_exact_Ex(T, rt)
        max_ef = max(max_ef, abs(fm_sim - fm_thy))
        max_rx = max(max_rx, abs(xa_sim - xa_thy) / xa_thy)
        if fm_sim < 0.05:
            iso_sad_x.append(math.log(2.0 * T / (3.0 * rt * math.sqrt(xa_sim))))
            iso_sad_y.append((xa_sim ** 1.5) / T)
    ok(max_ef < 0.01, "isolated f_trig_mech deviates > 0.01 from exp(-lambda_inf)")
    ok(max_rx < 0.02, "isolated E[x_act] deviates > 2% from exact integral")
    sl_is, _, r2_is, _ = ols_fit(iso_sad_x, iso_sad_y)
    ok(abs(sl_is - 1.0) < 0.06 and r2_is > 0.999, "isolated saddle law check failed")

    # 11. Empirical hazard Arrhenius 1/T recovery directly from raw histograms in interacting Picard
    haz_ok = 0
    for tag in ["C_pic_T006_1p000em03", "C_pic_T012_1p000em03", "C_pic_T012_1p000em04", "C_pic_T018_1p000em03"]:
        d = dss[tag]
        T = d["T"]
        eb = d["exp_bin_ss_sum"]
        fb = d["fire_th_ss_sum"]
        u15, mlnr = [], []
        for k in range(1, 35):
            if fb[k] >= 25 and eb[k] > 0:
                gm = (k - 0.5) * 0.025
                re = float(fb[k]) / float(eb[k])
                if 0.0 < re < 0.99:
                    u15.append(gm ** 1.5)
                    mlnr.append(-math.log(re))
        sl_it, _, r2_it, _ = ols_fit(u15, mlnr)
        err_it = abs(sl_it - 1.0 / T) * T
        ok(r2_it > 0.999 and err_it < 0.03, "hazard Arrhenius check failed on " + tag)
        haz_ok += 1
    ok(haz_ok == 4, "not all 4 hazard checks ran")

    # 12. Suite C: JS/CCL scaling collapse + interacting saddle distortion + avalanche collapse
    sigma_c0 = sum(r["stress_ss"] for r in dss["C_pic_T000_1p000em03"]["replicas"]) / len(dss["C_pic_T000_1p000em03"]["replicas"])
    c_tags = sorted(t for t in dss if t.startswith("C_pic_") and dss[t]["T"] > 0)
    ds_th_pts = []
    pic_sad_x, pic_sad_y = [], []
    av_x, av_ds, av_l, av_y = [], [], [], []
    for t in c_tags:
        reps = dss[t]["replicas"]
        T = dss[t]["T"]
        rt = dss[t]["rate"]
        ss = sum(r["stress_ss"] for r in reps) / len(reps)
        xa = sum(r["xact_mean"] for r in reps) / len(reps)
        ftr = sum(r["f_trig_mech_ss"] for r in reps) / len(reps)
        S = sum(r["mean_S_ss"] for r in reps) / len(reps)
        lam = reps[0]["lambda_inf"]
        if ss < sigma_c0 - 0.005 and ftr < 0.2:
            ds_th_pts.append((T, rt, sigma_c0 - ss))
        if ftr < 0.2:
            pic_sad_x.append(math.log(2.0 * T / (3.0 * rt * math.sqrt(xa))))
            pic_sad_y.append((xa ** 1.5) / T)
        if ftr < 0.02 and 1.02 < S < 6.0:
            av_x.append(math.log(xa))
            av_ds.append(math.log(max(1e-4, sigma_c0 - ss)))
            av_l.append(math.log(lam))
            av_y.append(math.log(S - 1.0))
    c_fit = summary["scaling_analysis"]["delta_sigma_ss_th_models"]["js_ccl_2_3"]["c"]
    xs_js = [(T * math.log(c_fit * (T ** (2.0 / 3.0)) / rt)) ** (2.0 / 3.0) for T, rt, _ in ds_th_pts]
    ys_js = [y for _, _, y in ds_th_pts]
    _, _, r2_js, rmse_js = ols_fit(xs_js, ys_js)
    ok(abs(r2_js - summary["scaling_analysis"]["delta_sigma_ss_th_models"]["js_ccl_2_3"]["r2"]) < 1e-6,
       "JS/CCL R2 recomputation mismatch")
    ok(r2_js > 0.994 and rmse_js < 0.008, "JS/CCL R2 below threshold")

    sl_ps, _, r2_ps, _ = ols_fit(pic_sad_x, pic_sad_y)
    ok(abs(sl_ps - summary["scaling_analysis"]["picard_saddle_law"]["slope"]) < 1e-6, "picard saddle slope mismatch")
    ok(sl_ps < 0.85 and sl_is > 0.97, "expected interacting vs isolated saddle slope separation")

    _, _, r2_av_x, _ = ols_fit(av_x, av_y)
    _, _, r2_av_ds, _ = ols_fit(av_ds, av_y)
    _, _, r2_av_l, _ = ols_fit(av_l, av_y)
    ok(r2_av_ds > 0.88 and r2_av_x > 0.84 and r2_av_l < 0.05, "avalanche collapse contrast failed")

    # 13. Suite D: truncation suppresses shear banding and avalanche fraction at age=0.45
    dp = sds["D_picard_age045_T006_1p000em03"]
    dt = sds["D_trunc_age045_T006_1p000em03"]
    dtm = sds["D_trunc_matched_age045_T006_1p000em03"]
    ok(dp["mean_row_ipr_pk"] > 10.0 and dt["mean_row_ipr_pk"] < 1.05 and dtm["mean_row_ipr_pk"] < 1.05,
       "Suite D banding contrast failed")
    ok(dp["mean_f_mech_tot_ss"] > 30.0 * dt["mean_f_mech_tot_ss"], "Suite D trunc f_mech collapse failed")

    # 14. Suite E: aging increases overshoot & localization
    ok(sds["E_pic_age045_T006_1p000em03"]["mean_overshoot"] > 5.0 * sds["C_pic_T006_1p000em03"]["mean_overshoot"],
       "Suite E aging overshoot failed")

    # 15. Suite F: finite-size L=24..96 checks
    ok(sds["F_L96_age000_T000_1p000em03"]["mean_S_ss"] > sds["F_L24_age000_T000_1p000em03"]["mean_S_ss"],
       "Suite F AQS avalanche scaling failed")
    ok(sds["F_L96_age045_T006_1p000em03"]["mean_row_ipr_pk"] > 15.0, "Suite F L=96 aged banding failed")

    # 16. Suite G & H checks
    ok(abs(sds["G_ext_age000_T006_1p000em03"]["mean_xact"] - sds["C_pic_T006_1p000em03"]["mean_xact"]) < 0.002,
       "Suite G extremal order consistency failed")
    ok(sds["G_df10_T000_1p000em03"]["mean_stress_ss"] < sds["C_pic_T000_1p000em03"]["mean_stress_ss"] - 0.08,
       "Suite G drop_frac=1.0 shift failed")
    ok(sds["H_spot_picard_T006_1p000em05"]["mean_dr_dx"] > 20.0 * sds["H_spot_isolated_T006_1p000em05"]["mean_dr_dx"],
       "Suite H susceptibility amplification failed")

    verdict = {
        "checks_passed": checks,
        "isolated_max_abs_err_f": round(max_ef, 6),
        "isolated_max_rel_err_xact": round(max_rx, 6),
        "js_ccl_r2_delta_sigma_th": round(r2_js, 6),
        "max_kmc_stress_err": float("%.6e" % max_err_kmc),
        "max_stress_err": float("%.6e" % max_err_all),
        "n_datasets": len(dss),
        "problem": "PC-1906",
        "r2_avalanche_vs_delta_sigma": round(r2_av_ds, 6),
        "r2_avalanche_vs_lambda_inf": round(r2_av_l, 6),
        "raw_metrics_sha256": raw_sha,
        "saddle_slope_isolated": round(sl_is, 4),
        "saddle_slope_picard": round(sl_ps, 4),
        "solve_fixed_cpp_sha256": cpp_sha,
        "status": "PASS",
        "total_new_replicas": tot_reps,
    }
    print(json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
