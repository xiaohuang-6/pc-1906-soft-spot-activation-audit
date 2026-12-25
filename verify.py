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


def lambert_w0(z):
    if z == 0.0:
        return 0.0
    if z < 1.0:
        w = z
    else:
        L = math.log(z)
        w = L - math.log(L) if L > 1.0 else L
    for _ in range(100):
        ew = math.exp(w)
        f = w * ew - z
        dw = f / (ew * (w + 1.0) - (w + 2.0) * f / (2.0 * w + 2.0))
        w -= dw
        if abs(dw) < 1e-14 * (1.0 + abs(w)):
            break
    return w


def kr24_xa_eq14_printed(T, rate, alpha=1.5):
    arg = (1.0 / (alpha - 1.0)) * (T / ((alpha * rate) ** alpha)) ** (1.0 / (alpha - 1.0))
    return (((alpha - 1.0) / alpha) * T * lambert_w0(arg)) ** (1.0 / alpha)


def kr24_xa_eq70_72_mode(T, rate, alpha=1.5):
    arg = (alpha / (alpha - 1.0)) * (T / ((alpha * rate) ** alpha)) ** (1.0 / (alpha - 1.0))
    return (((alpha - 1.0) / alpha) * T * lambert_w0(arg)) ** (1.0 / alpha)


def kr24_eq13_exact_mean_fast(T, rate):
    tmax = math.sqrt(max(0.5, (40.0 * T) ** (2.0 / 3.0)))
    N = 1600
    h = tmax / N
    ts = [k * h for k in range(N + 1)]
    gs = [2.0 * t * math.exp(-(t * t * t) / T) if (t * t * t) / T < 700.0 else 0.0 for t in ts]
    Q = [0.0] * (N + 1)
    for k in range(N - 2, -1, -2):
        Q[k] = Q[k + 2] + (h / 3.0) * (gs[k] + 4.0 * gs[k + 1] + gs[k + 2])
        Q[k + 1] = Q[k + 2] + (h / 12.0) * (-gs[k] + 8.0 * gs[k + 1] + 5.0 * gs[k + 2])
    ex = 0.0
    pth = 0.0
    for k in range(N + 1):
        t = ts[k]
        q = Q[k] / rate
        pdf_t = (gs[k] / rate) * math.exp(-q) if q < 700.0 else 0.0
        wt = 1.0 if (k == 0 or k == N) else (4.0 if (k % 2 == 1) else 2.0)
        ex += wt * (t * t) * pdf_t
        pth += wt * pdf_t
    ex *= h / 3.0
    pth *= h / 3.0
    return (ex / pth) if pth > 0.0 else 0.0


def ols_origin(xs, ys):
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    A = sxy / sxx
    my = sum(ys) / len(ys)
    sst = sum((y - my) ** 2 for y in ys)
    sse = sum((y - A * x) ** 2 for x, y in zip(xs, ys))
    return A, (1.0 - sse / sst if sst > 0 else 1.0), math.sqrt(sse / len(ys))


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
    ok("col_ipr_pk" in cpp_txt and "band_ipr_pk" in cpp_txt, "missing isotropic band_ipr=max(row,col) fix")
    ok('"--s-noise"' in cpp_txt and '"--strip-rc-means"' in cpp_txt, "missing initial-noise control flags")
    ok(summary["solve_fixed_r01_cpp_sha256"] == "6f80821e134923cbe0175af092c27fc25061302b21089e45802b67514ce4de27",
       "historical r0/r1 solve_fixed SHA-256 mismatch")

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

    # 5b. Direct raw archive verification (archive/manifest.json, archive/solve.cpp, archive/results_0..3.json.gz)
    arch_dir = os.path.join(repo, "archive")
    man_path = os.path.join(arch_dir, "manifest.json")
    man_bytes = open(man_path, "rb").read()
    man = json.loads(man_bytes.decode("utf-8"), parse_constant=reject_const)
    ok(hashlib.sha256(man_bytes).hexdigest() == summary["archive_manifest_sha256"], "archive manifest SHA-256 mismatch")
    orig_cpp_bytes = open(os.path.join(repo, man["source_file"]["path"]), "rb").read()
    orig_cpp_sha = hashlib.sha256(orig_cpp_bytes).hexdigest()
    ok(len(orig_cpp_bytes) == man["source_file"]["bytes"]
       and orig_cpp_sha == man["source_file"]["sha256"] == summary["archive_solve_cpp_sha256"],
       "archive/solve.cpp SHA-256 or byte count mismatch")
    orig_lines = orig_cpp_bytes.decode("utf-8").splitlines()
    ok("un()>=-expm1(-pow(gap,1.5)/T)" in orig_lines[57], "archive/solve.cpp line 58 bug marker missing")
    ok("for(int j=-3;j<=3;j++)for(int l=-3;l<=3;l++)" in orig_lines[61], "archive/solve.cpp line 62 trunc loop missing")
    ok('s.find(":nan")' in orig_lines[26] and ":-inf" not in orig_lines[26], "archive/solve.cpp line 27 guard check failed")
    ok("clamp(int(floor(gap*40))+1,0,41)" in orig_lines[56], "archive/solve.cpp line 57 bin check failed")
    ok("*max_element(activity.begin(),activity.end())" in orig_lines[72], "archive/solve.cpp line 73 maxact check failed")

    arch_rep_total = 0
    for sm in man["shards"]:
        gz_bytes = open(os.path.join(repo, sm["path"]), "rb").read()
        ok(len(gz_bytes) == sm["compressed_bytes"]
           and hashlib.sha256(gz_bytes).hexdigest() == sm["compressed_sha256"],
           "archive shard compressed SHA-256 mismatch: " + sm["path"])
        un_bytes = gzip.decompress(gz_bytes)
        ok(len(un_bytes) == sm["uncompressed_bytes"]
           and hashlib.sha256(un_bytes).hexdigest() == sm["uncompressed_sha256"],
           "archive shard uncompressed SHA-256 mismatch: " + sm["path"])
        sd = json.loads(un_bytes.decode("utf-8"), parse_constant=reject_const)
        reps = sd["replicas"]
        sh_i = sm["shard"]
        ash = arc["sh%d" % sh_i]
        arch_rep_total += len(reps)
        ok(len(reps) == sm["n_reps"] == ash["n_reps"], "archive shard replica count mismatch sh%d" % sh_i)
        tot_tr = sum(sum(r["samples"]) for r in reps)
        tot_fi = sum(sum(r["events"]) for r in reps)
        t_max_r = max(r["trace"][-1][0] for r in reps)
        max_bal = max(abs(r["trace"][-1][1] - (r["trace"][-1][0] * r["rate"] - r["trace"][-1][2])) for r in reps)
        ok(tot_tr == ash["tot_tries"] and tot_fi == ash["tot_fires"] and (tot_tr - tot_fi) == ash["missed_events"],
           "archive raw recomputation tries/fires mismatch sh%d" % sh_i)
        ok(t_max_r == ash["t_max_recorded"] and abs(max_bal - ash["max_balance_err"]) < 1e-15,
           "archive raw recomputation t_max/balance mismatch sh%d" % sh_i)
        if sh_i >= 1:
            mb = [
                [b, sum(r["samples"][b] for r in reps), sum(r["events"][b] for r in reps)]
                for b in range(42)
                if sum(r["samples"][b] for r in reps) != sum(r["events"][b] for r in reps)
            ]
            mre = max(abs(r["trace"][-1][1] - 1.25 * r["rate"]) / (1.25 * r["rate"]) for r in reps)
            ok(mb == ash["missed_bins"], "archive raw missed_bins mismatch sh%d" % sh_i)
            ok(abs(mre - ash["max_rel_err_1p25_rate"]) < 1e-15, "archive raw max_rel_err mismatch sh%d" % sh_i)
            ok(sorted(set(r["trace"][-1][4] for r in reps)) == ash["last_ne_set"]
               and sorted(set(r["trace"][-1][5] for r in reps)) == ash["last_mech_set"]
               and sorted(set(r["trace"][-1][6] for r in reps)) == ash["last_maxact_set"],
               "archive raw last-block sets mismatch sh%d" % sh_i)
    ok(arch_rep_total == man["total_replicas"] == 512, "archive raw total replica count != 512")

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

    # 12b. Direct KR24 (arXiv:2404.08220) Eqs. (13), (14), (17), (24), (25), (70), (72) recomputation
    kr = summary["scaling_analysis"]["kr24_comparison"]
    ok(len(ds_th_pts) == kr["n_points"] == 68, "KR24 point count != 68")
    xa_th_pts = [
        sum(r["xact_mean"] for r in dss[t]["replicas"]) / len(dss[t]["replicas"])
        for t in c_tags
        if (sum(r["stress_ss"] for r in dss[t]["replicas"]) / len(dss[t]["replicas"])) < sigma_c0 - 0.005
        and (sum(r["f_trig_mech_ss"] for r in dss[t]["replicas"]) / len(dss[t]["replicas"])) < 0.2
    ]
    for key, fn, is_orig in [
        ("kr24_eq14_printed_eq24_2param", kr24_xa_eq14_printed, False),
        ("kr24_eq14_printed_eq24_origin", kr24_xa_eq14_printed, True),
        ("kr24_eq70_72_exact_mode_eq24_2param", kr24_xa_eq70_72_mode, False),
        ("kr24_eq70_72_exact_mode_eq24_origin", kr24_xa_eq70_72_mode, True),
        ("kr24_eq13_exact_mean_eq24_2param", kr24_eq13_exact_mean_fast, False),
        ("kr24_eq13_exact_mean_eq24_origin", kr24_eq13_exact_mean_fast, True),
    ]:
        xs_k = [fn(T, rt) for T, rt, _ in ds_th_pts]
        if is_orig:
            A_k, r2_k, rmse_k = ols_origin(xs_k, ys_js)
            ok(abs(r2_k - kr[key]["r2"]) < 1e-6 and abs(A_k - kr[key]["A"]) < 1e-6 and abs(rmse_k - kr[key]["rmse"]) < 1e-6,
               "KR24 origin fit mismatch: " + key)
        else:
            sl_k, ic_k, r2_k, rmse_k = ols_fit(xs_k, ys_js)
            ok(abs(r2_k - kr[key]["r2"]) < 1e-6 and abs(sl_k - kr[key]["slope"]) < 1e-6
               and abs(ic_k - kr[key]["intercept"]) < 1e-6 and abs(rmse_k - kr[key]["rmse"]) < 1e-6,
               "KR24 2-param fit mismatch: " + key)
    r2_kr_printed = kr["kr24_eq14_printed_eq24_2param"]["r2"]
    r2_kr_exact = kr["kr24_eq70_72_exact_mode_eq24_2param"]["r2"]
    ok(r2_kr_printed > 0.9979 and r2_kr_exact > r2_kr_printed > r2_js,
       "KR24 Eq.(14)/Eq.(70,72)+Eq.(24) should outperform submitted JS/CCL")
    # Also check fine-grid JS/CCL & CCL Eq. (25)
    c_jf = kr["js_ccl_2_3_fine_grid_3param"]["c"]
    _, _, r2_jf, _ = ols_fit([(T * math.log(c_jf * (T ** (2.0 / 3.0)) / rt)) ** (2.0 / 3.0) for T, rt, _ in ds_th_pts], ys_js)
    ok(abs(r2_jf - kr["js_ccl_2_3_fine_grid_3param"]["r2"]) < 1e-6, "JS/CCL fine-grid R2 mismatch")
    c_25 = kr["ccl_eq25_T5_6_fine_grid_3param"]["c"]
    _, _, r2_25, _ = ols_fit([(T * math.log(c_25 * (T ** (5.0 / 6.0)) / rt)) ** (2.0 / 3.0) for T, rt, _ in ds_th_pts], ys_js)
    ok(abs(r2_25 - kr["ccl_eq25_T5_6_fine_grid_3param"]["r2"]) < 1e-6, "CCL Eq.(25) R2 mismatch")
    # Check xact vs KR24
    for key, fn in [
        ("xact_sim_vs_kr24_eq14_printed", kr24_xa_eq14_printed),
        ("xact_sim_vs_kr24_eq70_72_exact_mode", kr24_xa_eq70_72_mode),
        ("xact_sim_vs_kr24_eq13_exact_mean", kr24_eq13_exact_mean_fast),
    ]:
        _, _, r2_xk, _ = ols_fit([fn(T, rt) for T, rt, _ in ds_th_pts], xa_th_pts)
        ok(abs(r2_xk - kr[key]["r2"]) < 1e-6, "KR24 xact fit mismatch: " + key)
    # Check KR24 Eq.(17)/(19) avalanche collapse (S and S-1)
    av_pairs = [
        (dss[t]["T"], dss[t]["rate"],
         sum(r["mean_S_ss"] for r in dss[t]["replicas"]) / len(dss[t]["replicas"]))
        for t in c_tags
        if (sum(r["f_trig_mech_ss"] for r in dss[t]["replicas"]) / len(dss[t]["replicas"])) < 0.02
        and 1.02 < (sum(r["mean_S_ss"] for r in dss[t]["replicas"]) / len(dss[t]["replicas"])) < 6.0
    ]
    avc = summary["scaling_analysis"]["avalanche_collapse"]
    sl_s_km, _, r2_s_km, _ = ols_fit([math.log(kr24_xa_eq70_72_mode(T, rt)) for T, rt, _ in av_pairs], [math.log(S) for _, _, S in av_pairs])
    ok(abs(r2_s_km - avc["S_vs_kr24_eq70_72_mode"]["r2"]) < 1e-6
       and abs(sl_s_km - avc["S_vs_kr24_eq70_72_mode"]["slope"]) < 1e-6, "avalanche S vs KR24 mode mismatch")
    sl_s_kp, _, r2_s_kp, _ = ols_fit([math.log(kr24_xa_eq14_printed(T, rt)) for T, rt, _ in av_pairs], [math.log(S) for _, _, S in av_pairs])
    ok(abs(r2_s_kp - avc["S_vs_kr24_eq14_printed"]["r2"]) < 1e-6
       and abs(sl_s_kp - avc["S_vs_kr24_eq14_printed"]["slope"]) < 1e-6, "avalanche S vs KR24 printed mismatch")
    ok(r2_s_km > 0.95 and abs(sl_s_km + 0.57) < 0.05, "avalanche S vs KR24 mode slope far from -theta")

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

    # 16b. Complete Suite H (5 points) and Suite B vs C (13 matched points) recomputation
    sh_tbl = summary["suite_h_comparison"]
    ok(len(sh_tbl) == 5, "suite_h_comparison count != 5")
    for row in sh_tbl:
        dp = sds["H_spot_picard_" + row["tag_suffix"]]
        di = sds["H_spot_isolated_" + row["tag_suffix"]]
        pct = 100.0 * (dp["mean_xact"] - di["mean_xact"]) / di["mean_xact"]
        rat = dp["mean_dr_dx"] / di["mean_dr_dx"]
        ok(abs(pct - row["xact_pct_change"]) < 1e-6, "Suite H xact_pct_change mismatch " + row["tag_suffix"])
        ok(abs(rat - row["dr_dx_ratio"]) < 1e-6, "Suite H dr_dx_ratio mismatch " + row["tag_suffix"])
        if row["tag_suffix"] == "T006_1p000em02":
            ok(abs(pct) < 1.0 and 0.95 < rat < 1.05, "Suite H crossover point not null")
        else:
            ok(pct < -25.0 and rat > 2.0, "Suite H slow point missing reduction/amplification: " + row["tag_suffix"])

    sbc_tbl = summary["suite_bc_comparison"]
    ok(len(sbc_tbl) == 13, "suite_bc_comparison count != 13")
    for row in sbc_tbl:
        db = sds[row["tag_isolated"]]
        dc = sds[row["tag_picard"]]
        pct = 100.0 * (dc["mean_xact"] - db["mean_xact"]) / db["mean_xact"]
        rat = dc["mean_dr_dx"] / db["mean_dr_dx"]
        ok(abs(pct - row["xact_pct_change"]) < 1e-6 and abs(rat - row["dr_dx_ratio"]) < 1e-6,
           "Suite B vs C mismatch " + row["tag_picard"])
        if row["lambda_inf"] < 2.0:
            ok(pct > 10.0 and rat < 0.95, "Suite B vs C fast-rate reversal failed " + row["tag_picard"])
        elif row["lambda_inf"] >= 6.0:
            ok(pct < -12.0 and rat > 1.1, "Suite B vs C slow-rate effect failed " + row["tag_picard"])

    # 17. Revision 2 verification: parity v2, Picard null space, 104 band_ipr reruns,
    #     strain-15 persistence, T=0 & Suite H & 34-pt Suite C zero-noise / strip_rc controls.
    r2_gz = os.path.join(sub, "revision2_metrics.json.gz")
    r2_bytes = gzip.open(r2_gz, "rb").read()
    r2_raw = json.loads(r2_bytes.decode("utf-8"), parse_constant=reject_const)
    check_no_nan_inf(r2_raw, "revision2_metrics")
    r2_sha = hashlib.sha256(r2_bytes).hexdigest()
    ok(r2_sha == summary["revision2_metrics_uncompressed_sha256"], "revision2_metrics SHA-256 mismatch")
    ok(r2_raw["solve_fixed_cpp_sha256"] == cpp_sha, "revision2 solve_fixed SHA-256 mismatch")
    ok(r2_raw["raw_metrics_r01_sha256"] == raw_sha, "revision2 raw_metrics r0/r1 SHA-256 mismatch")

    p2 = r2_raw["parity_v2"]
    for pk in ["sh0_rep0", "sh0_rep1", "sh3_rep0"]:
        ok(p2[pk]["samples_exact"] and p2[pk]["events_exact"] and p2[pk]["trace_exact"],
           "v2 parity failed on " + pk)
    ok(p2["sh1_rep0"]["samples_exact"] and p2["sh1_rep0"]["events_exact"]
       and p2["sh1_rep0"]["trace_diff_rows"] <= 1 and p2["sh1_rep0"]["max_trace_abs_diff"] < 1e-18,
       "v2 parity failed on sh1_rep0")

    # 17b. Independent Picard kernel null-space proof (row/col mean stress deviations strictly conserved)
    def check_picard_null(L, cont_k=False):
        half = L // 2
        Gq = [[0.0] * L for _ in range(L)]
        for mx in range(L):
            kx = mx if mx <= half else mx - L
            qx = float(kx) if cont_k else 2.0 * math.sin(math.pi * kx / L)
            for my in range(L):
                ky = my if my <= half else my - L
                if kx == 0 and ky == 0:
                    continue
                qy = float(ky) if cont_k else 2.0 * math.sin(math.pi * ky / L)
                q2 = qx * qx + qy * qy
                Gq[my][mx] = -4.0 * qx * qx * qy * qy / (q2 * q2)
        ctab = [[math.cos(2.0 * math.pi * a * b / L) for b in range(L)] for a in range(L)]
        Tmat = [[sum(Gq[my][mx] * ctab[mx][dx] for mx in range(L)) for dx in range(half + 1)] for my in range(L)]
        rg = [[0.0] * L for _ in range(L)]
        for dy in range(half + 1):
            for dx in range(half + 1):
                val = sum(Tmat[my][dx] * ctab[my][dy] for my in range(L)) / (L * L)
                rg[dy][dx] = rg[dy][(L - dx) % L] = rg[(L - dy) % L][dx] = rg[(L - dy) % L][(L - dx) % L] = val
        sc = 1.0 / (-rg[0][0])
        G = [[rg[dy][dx] * sc for dx in range(L)] for dy in range(L)]
        mrs = max(abs(sum(G[dy])) for dy in range(L))
        mcs = max(abs(sum(G[dy][dx] for dy in range(L))) for dx in range(L))
        mkx = max(abs(Gq[my][0]) for my in range(L))
        mky = max(abs(Gq[0][mx]) for mx in range(L))
        return mrs, mcs, mkx, mky

    for L_chk, ck_chk in [(48, False), (48, True)]:
        mrs, mcs, mkx, mky = check_picard_null(L_chk, ck_chk)
        ok(mrs < 1e-13 and mcs < 1e-13 and mkx == 0.0 and mky == 0.0,
           "Picard null space check failed L=%d cont=%s" % (L_chk, ck_chk))

    # 17c. All 104 same-seed B1 band_ipr reruns match raw_metrics bit-exact and satisfy band=max(row,col)
    r2s = summary["revision2"]
    b1 = r2_raw["band_ipr_reruns"]
    ok(len(b1) == r2s["n_band_rerun_datasets"] == 104, "band_ipr rerun count != 104")
    max_r2_err_kmc = 0.0
    for tag, d2 in b1.items():
        d1 = dss[tag]
        ok(len(d2["replicas"]) == len(d1["replicas"]), "B1 replica count mismatch " + tag)
        for rr2, rr1 in zip(d2["replicas"], d1["replicas"]):
            ok(rr2["seed"] == rr1["seed"], "B1 seed mismatch " + tag)
            ok(abs(rr2["stress_ss"] - rr1["stress_ss"]) == 0.0, "B1 stress_ss drift " + tag)
            ok(abs(rr2["row_ipr_ss"] - rr1["row_ipr_ss"]) == 0.0, "B1 row_ipr_ss drift " + tag)
            ok(abs(rr2["band_ipr_ss"] - max(rr2["row_ipr_ss"], rr2["col_ipr_ss"])) < 1e-12,
               "B1 band_ipr_ss != max(row,col) " + tag)
            if d2["mode"] == "kmc":
                ok(abs(rr2["row_ipr_pk"] - rr1["row_ipr_pk"]) == 0.0, "B1 row_ipr_pk drift " + tag)
                ok(abs(rr2["f_mech_tot_ss"] - rr1["f_mech_tot_ss"]) == 0.0, "B1 f_mech drift " + tag)
                ok(abs(rr2["band_ipr_pk"] - max(rr2["row_ipr_pk"], rr2["col_ipr_pk"])) < 1e-12,
                   "B1 band_ipr_pk != max(row,col) " + tag)
                max_r2_err_kmc = max(max_r2_err_kmc, rr2["max_stress_err"])

    def mean_f(rs, k):
        return sum(r[k] for r in rs) / len(rs)

    # Check quoted Suite D, Suite A, Suite E, Suite F, Suite G band_ipr updates
    biu = r2s["band_ipr_updates"]
    for kern in ["picard", "picard_cont", "trunc", "trunc_matched", "isolated"]:
        tag = "D_%s_age045_T006_1p000em03" % kern
        rs = b1[tag]["replicas"]
        ok(abs(mean_f(rs, "band_ipr_pk") - biu["suite_d_age045_T006_1e3"][kern]["mean_band_ipr_pk"]) < 1e-6,
           "Suite D band_ipr_pk mismatch " + kern)
        ok(abs(mean_f(rs, "band_ipr_ss") - biu["suite_d_age045_T006_1e3"][kern]["mean_band_ipr_ss"]) < 1e-6,
           "Suite D band_ipr_ss mismatch " + kern)
    ok(biu["suite_d_age045_T006_1e3"]["picard"]["n_col_band_pk"] == 5, "D_picard col band count != 5")
    ok(biu["suite_d_age045_T006_1e3"]["picard_cont"]["n_col_band_pk"] == 3, "D_picard_cont col band count != 3")
    ok(biu["suite_d_age045_T006_1e3"]["picard"]["mean_band_ipr_pk"] > 35.0
       and biu["suite_d_age045_T006_1e3"]["picard_cont"]["mean_band_ipr_pk"] > 25.0
       and biu["suite_d_age045_T006_1e3"]["trunc"]["mean_band_ipr_pk"] < 1.05
       and biu["suite_d_age045_T006_1e3"]["trunc_matched"]["mean_band_ipr_pk"] < 1.05,
       "Suite D band_ipr contrast failed")
    ok(abs(mean_f(b1["A_sw_arrhenius_sync_picard_1em3_T006_age045"]["replicas"], "band_ipr_ss")
           - biu["suite_a_sweep"]["A_sw_arrhenius_sync_picard_1em3_T006_age045"]["mean_band_ipr_ss"]) < 1e-6,
       "Suite A sweep band_ipr mismatch")
    for L_f in [24, 32, 48, 64, 96]:
        rs = b1["F_L%02d_age045_T006_1p000em03" % L_f]["replicas"]
        ok(abs(mean_f(rs, "band_ipr_pk") - biu["suite_f_age045_T006_1e3"]["L%02d" % L_f]["mean_band_ipr_pk"]) < 1e-6,
           "Suite F band_ipr_pk mismatch L=%d" % L_f)
    ok(biu["suite_f_age045_T006_1e3"]["L96"]["mean_band_ipr_pk"] > 50.0, "Suite F L96 band_ipr_pk unexpected")
    ok(abs(mean_f(b1["E_pic_age045_T006_1p000em03"]["replicas"], "band_ipr_pk")
           - biu["suite_e_aging_T006_1e3"]["age045"]["mean_band_ipr_pk"]) < 1e-6,
       "Suite E age045 band_ipr_pk mismatch")
    ok(abs(mean_f(b1["E_pic_age045_T000_1p000em03"]["replicas"], "band_ipr_pk")
           - biu["suite_e_aging_T000_1e3"]["age045"]["mean_band_ipr_pk"]) < 1e-6,
       "Suite E T=0 age045 band_ipr_pk mismatch")
    ok(abs(mean_f(b1["G_ext_age045_T006_1p000em03"]["replicas"], "band_ipr_pk")
           - biu["suite_g_extremal"]["G_ext_age045_T006_1p000em03"]["mean_band_ipr_pk"]) < 1e-6,
       "Suite G age045 band_ipr_pk mismatch")

    # 17d. Noise controls (59 datasets): max_stress_err, strain-15 persistence, T=0, Suite H, 34-pt Suite C
    nds = r2_raw["noise_control_datasets"]
    ok(len(nds) == r2s["n_noise_control_datasets"] == 59, "noise control dataset count != 59")
    for tag, d in nds.items():
        for rr in d["replicas"]:
            ok(abs(rr["band_ipr_pk"] - max(rr["row_ipr_pk"], rr["col_ipr_pk"])) < 1e-12,
               "noise ds band_ipr_pk mismatch " + tag)
            ok(abs(rr["band_ipr_ss"] - max(rr["row_ipr_ss"], rr["col_ipr_ss"])) < 1e-12,
               "noise ds band_ipr_ss mismatch " + tag)
            max_r2_err_kmc = max(max_r2_err_kmc, rr["max_stress_err"])
    ok(max_r2_err_kmc < 1e-12 and abs(max_r2_err_kmc - r2s["max_rev2_kmc_stress_err"]) < 1e-15,
       "rev2 max KMC stress error mismatch")

    s15 = r2s["strain15_persistence"]
    for t15 in ["N2_long15_T006_1p000em03", "NR_long15_T006_1p000em03", "N0_long15_T006_1p000em03"]:
        ok(abs(mean_f(nds[t15]["replicas"], "stress_ss") - s15[t15]["mean_s_10_15"]) < 1e-9,
           "strain15 stress mismatch " + t15)
    ok(s15["N0_long15_T006_1p000em03"]["mean_s_10_15"] - s15["N2_long15_T006_1p000em03"]["mean_s_10_15"] > 0.025,
       "strain-15 noise stress difference did not persist")
    ok(abs(s15["NR_long15_T006_1p000em03"]["mean_s_10_15"] - s15["N0_long15_T006_1p000em03"]["mean_s_10_15"]) < 0.003,
       "strip_rc_means=1 did not match s_noise=0 at strain 10..15")

    t0c = r2s["t0_aqs_comparison"]
    for t0t in ["C_pic_T000_1p000em01", "C_pic_T000_1p000em03", "C_pic_T000_1p000em05"]:
        ok(abs(mean_f(nds["N0_" + t0t]["replicas"], "stress_ss") - t0c[t0t]["sigma_c0_s00"]) < 1e-9,
           "T=0 zero-noise mismatch " + t0t)

    shn = r2s["suite_h_noise_comparison"]
    ok(len(shn) == 5, "suite_h_noise_comparison count != 5")
    for row in shn:
        suf = row["tag_suffix"]
        xa_p0 = mean_f(nds["N0_H_spot_picard_" + suf]["replicas"], "xact_mean")
        xa_i0 = mean_f(nds["N0_H_spot_isolated_" + suf]["replicas"], "xact_mean")
        dr_p0 = mean_f(nds["N0_H_spot_picard_" + suf]["replicas"], "mean_dr_dx")
        dr_i0 = mean_f(nds["N0_H_spot_isolated_" + suf]["replicas"], "mean_dr_dx")
        ok(abs(100.0 * (xa_p0 - xa_i0) / xa_i0 - row["xact_pct_s00"]) < 1e-6, "Suite H N0 xact pct mismatch " + suf)
        ok(abs(dr_p0 / dr_i0 - row["dr_dx_ratio_s00"]) < 1e-6, "Suite H N0 dr_dx ratio mismatch " + suf)

    # Recompute 34-point paired Suite C fits for both s_noise=0.2 and s_noise=0.0
    c34 = r2s["suite_c_34pt_noise_comparison"]
    ok(c34["n_points"] == 34 and len(c34["points"]) == 34, "Suite C 34-pt count mismatch")
    sc0_2 = mean_f(dss["C_pic_T000_1p000em03"]["replicas"], "stress_ss")
    sc0_0 = mean_f(nds["N0_C_pic_T000_1p000em03"]["replicas"], "stress_ss")
    pts34, ys2_34, ys0_34 = [], [], []
    av2_34, av0_34 = [], []
    for row in c34["points"]:
        tag = row["tag"]
        ss2 = mean_f(dss[tag]["replicas"], "stress_ss")
        ss0 = mean_f(nds["N0_" + tag]["replicas"], "stress_ss")
        ok(abs((sc0_2 - ss2) - row["delta_sigma_s02"]) < 1e-9, "c34 ds2 mismatch " + tag)
        ok(abs((sc0_0 - ss0) - row["delta_sigma_s00"]) < 1e-9, "c34 ds0 mismatch " + tag)
        pts34.append((row["T"], row["rate"]))
        ys2_34.append(sc0_2 - ss2)
        ys0_34.append(sc0_0 - ss0)
        ftr2 = mean_f(dss[tag]["replicas"], "f_trig_mech_ss")
        ftr0 = mean_f(nds["N0_" + tag]["replicas"], "f_trig_mech_ss")
        S2 = mean_f(dss[tag]["replicas"], "mean_S_ss")
        S0 = mean_f(nds["N0_" + tag]["replicas"], "mean_S_ss")
        if ftr2 < 0.02 and 1.02 < S2 < 6.0:
            av2_34.append((row["T"], row["rate"], S2))
        if ftr0 < 0.02 and 1.02 < S0 < 6.0:
            av0_34.append((row["T"], row["rate"], S0))
    for lbl, ys_t in [("fits_s02_same_34pts", ys2_34), ("fits_s00_same_34pts", ys0_34)]:
        for key, fn in [
            ("kr24_eq70_72_exact_mode", kr24_xa_eq70_72_mode),
            ("kr24_eq14_printed", kr24_xa_eq14_printed),
            ("kr24_eq13_exact_mean", kr24_eq13_exact_mean_fast),
        ]:
            xs_t = [fn(T, rt) for T, rt in pts34]
            _, _, r2_t, rmse_t = ols_fit(xs_t, ys_t)
            ok(abs(r2_t - c34[lbl][key + "_eq24_2param"]["r2"]) < 1e-6
               and abs(rmse_t - c34[lbl][key + "_eq24_2param"]["rmse"]) < 1e-6,
               "c34 fit mismatch %s %s" % (lbl, key))
    sl_av0, _, r2_av0, _ = ols_fit([math.log(kr24_xa_eq70_72_mode(T, rt)) for T, rt, _ in av0_34],
                                   [math.log(S) for _, _, S in av0_34])
    ok(abs(sl_av0 - c34["avalanche_S_vs_kr24_mode_s00"]["slope"]) < 1e-6
       and abs(r2_av0 - c34["avalanche_S_vs_kr24_mode_s00"]["r2"]) < 1e-6,
       "c34 N0 avalanche fit mismatch")

    d_zn = r2s["suite_d_age045_zero_noise"]
    ok(abs(mean_f(nds["N0_D_picard_age045_T006_1p000em03"]["replicas"], "band_ipr_pk")
           - d_zn["picard"]["band_ipr_pk_s00"]) < 1e-6, "aged D picard N0 band_ipr mismatch")
    ok(d_zn["picard"]["band_ipr_pk_s00"] > 10.0 and d_zn["trunc"]["band_ipr_pk_s00"] < 1.05,
       "aged D N0 banding contrast failed")

    verdict = {
        "archive_verified_replicas": arch_rep_total,
        "band_ipr_pk_D_picard": round(biu["suite_d_age045_T006_1e3"]["picard"]["mean_band_ipr_pk"], 2),
        "band_ipr_pk_D_picard_cont": round(biu["suite_d_age045_T006_1e3"]["picard_cont"]["mean_band_ipr_pk"], 2),
        "band_ipr_pk_F_L96": round(biu["suite_f_age045_T006_1e3"]["L96"]["mean_band_ipr_pk"], 2),
        "checks_passed": checks,
        "isolated_max_abs_err_f": round(max_ef, 6),
        "isolated_max_rel_err_xact": round(max_rx, 6),
        "js_ccl_r2_delta_sigma_th": round(r2_js, 6),
        "kr24_eq13_mean_r2_s00_34pt": round(c34["fits_s00_same_34pts"]["kr24_eq13_exact_mean_eq24_2param"]["r2"], 6),
        "kr24_eq14_printed_r2": round(r2_kr_printed, 6),
        "kr24_eq70_72_mode_r2": round(r2_kr_exact, 6),
        "kr24_eq70_72_mode_r2_s00_34pt": round(c34["fits_s00_same_34pts"]["kr24_eq70_72_exact_mode_eq24_2param"]["r2"], 6),
        "max_kmc_stress_err": float("%.6e" % max_err_kmc),
        "max_rev2_kmc_stress_err": float("%.6e" % max_r2_err_kmc),
        "max_stress_err": float("%.6e" % max_err_all),
        "n_band_rerun_datasets": len(b1),
        "n_datasets": len(dss),
        "n_noise_control_datasets": len(nds),
        "problem": "PC-1906",
        "r2_avalanche_S_vs_kr24_mode": round(r2_s_km, 6),
        "r2_avalanche_vs_delta_sigma": round(r2_av_ds, 6),
        "r2_avalanche_vs_lambda_inf": round(r2_av_l, 6),
        "raw_metrics_sha256": raw_sha,
        "revision2_metrics_sha256": r2_sha,
        "saddle_slope_isolated": round(sl_is, 4),
        "saddle_slope_picard": round(sl_ps, 4),
        "sigma_c0_s00": round(sc0_0, 6),
        "sigma_c0_s02": round(sc0_2, 6),
        "slope_avalanche_S_vs_kr24_mode": round(sl_s_km, 4),
        "slope_avalanche_S_vs_kr24_mode_s00_34pt": round(sl_av0, 4),
        "solve_fixed_cpp_sha256": cpp_sha,
        "status": "PASS",
        "total_new_replicas": tot_reps,
        "total_rev2_replicas": r2s["total_rev2_replicas"],
    }
    print(json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
