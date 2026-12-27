#!/usr/bin/env python3
"""
Comprehensive uncertainty, estimator-robustness, non-convergence, and multi-seed
analysis for PC-003915:
  Independent quenched Gaussian forcing (RF) vs simple shear (SH)
  in d->infinity overdamped harmonic-sphere DMFT.

Reads:
  - data_v2/block1.log, block2.log, block3.log   (original 82 runs; 48/82 conv=0)
  - data_v2/continued.log                        (continuation of all 48 conv=0 runs)
  - data_v2/continued_drift.log                  (iter-0 & tail-20 diagnostics, same seed)
  - data_v2/seeds.log                            (3 independent fresh seeds x 79 RF/SH points)
  - data_v2/seeds_tail.log                       (tail-20 diagnostics for fresh seeds)

Produces reproducible tables separating:
  1. Original non-convergence counts across all 3 blocks and per density.
  2. Original vs continued shifts (both sig_MR and sig_dir, OLS & WLS, plus p),
     separating total shift from pure same-seed relaxation drift (iter0 -> final).
  3. Multi-seed spread across 4 independent realizations (continued baseline + 3 fresh seeds).
  4. Estimator consistency (sig_dir vs sig_MR, Stein's lemma check across all runs).
  5. Combined conservative uncertainty budget on q_sig^RF, q_sig^SH, and Delta q_sig = q_sig^RF - q_sig^SH
     that does not rest on a single stress estimator or OLS fit scatter.
  6. Updated 4-seed phi=20 slow-driving summary (v0 = 0.1 down to 3e-4).
"""
import os
import re
import sys
import numpy as np


def parse_summaries(path):
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path) as fp:
        for line in fp:
            if not line.startswith("# SUMMARY "):
                continue
            kv = dict(re.findall(r"(\w+)=([^\s]+)", line))
            if "mode" not in kv or "phi" not in kv:
                continue

            def pv(key):
                s = kv.get(key, "nan")
                if "(" in s:
                    a, b = s.split("(")
                    return float(a), float(b.rstrip(")"))
                return float(s), np.nan

            c, c_se = pv("c")
            p, p_se = pv("p")
            e, e_se = pv("e")
            sdir, sdir_se = pv("sig_dir")
            rows.append({
                "src": os.path.basename(path),
                "mode": kv["mode"],
                "phi": float(kv["phi"]),
                "v0": float(kv["v0"]),
                "M": int(kv.get("M", "0")),
                "it": int(kv.get("it", "0")),
                "conv": int(kv.get("conv", "0")),
                "seed": kv.get("seed", "orig"),
                "c": c, "c_se": c_se,
                "p": p, "p_se": p_se,
                "e": e, "e_se": e_se,
                "sig_dir": sdir, "sig_dir_se": sdir_se,
                "sig_MR": float(kv.get("sig_MR", "nan")),
                "sig_PB": float(kv.get("sig_PB", "nan")),
                "sig_RF": float(kv.get("sig_RF", "nan")),
                "D_na_v": float(kv.get("D_na_v", "nan")),
                "zeta_eff": float(kv.get("zeta_eff", "nan")),
                "relM": float(kv.get("relM", "nan")),
                "relC": float(kv.get("relC", "nan")),
            })
    return rows


def parse_kv_log(path):
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path) as fp:
        for line in fp:
            if not line.strip() or line.startswith("==="):
                continue
            kv = dict(re.findall(r"(\w+)=([^\s]+)", line))
            if "mode" in kv and "phi" in kv:
                rows.append(kv)
    return rows


def fit_ols(vs, ys):
    lv = np.log(np.asarray(vs, dtype=float))
    ly = np.log(np.asarray(ys, dtype=float))
    coef, cov = np.polyfit(lv, ly, 1, cov=True)
    q = float(coef[0])
    se = float(np.sqrt(cov[0, 0]))
    rms = float(np.sqrt(np.mean((ly - (coef[1] + q * lv)) ** 2)))
    return q, se, rms


def fit_ols_mc_se(vs, ys, y_ses):
    lv = np.log(np.asarray(vs, dtype=float))
    ys = np.asarray(ys, dtype=float)
    y_ses = np.asarray(y_ses, dtype=float)
    sig_ly = y_ses / ys
    lv_c = lv - np.mean(lv)
    w = lv_c / np.sum(lv_c ** 2)
    return float(np.sqrt(np.sum((w * sig_ly) ** 2)))


def fit_wls(vs, ys, y_ses):
    lv = np.log(np.asarray(vs, dtype=float))
    ys = np.asarray(ys, dtype=float)
    ly = np.log(ys)
    sig_ly = np.asarray(y_ses, dtype=float) / ys
    w = 1.0 / (sig_ly ** 2)
    S = np.sum(w)
    Sx = np.sum(w * lv)
    Sy = np.sum(w * ly)
    Sxx = np.sum(w * lv * lv)
    Sxy = np.sum(w * lv * ly)
    det = S * Sxx - Sx * Sx
    q = float((S * Sxy - Sx * Sy) / det)
    se_mc = float(np.sqrt(S / det))
    a = (Sy - q * Sx) / S
    chi2_red = float(np.sum(w * (ly - (a + q * lv)) ** 2) / max(len(vs) - 2, 1))
    se_infl = se_mc * max(1.0, np.sqrt(chi2_red))
    return q, se_mc, se_infl


def main():
    datadir = sys.argv[1] if len(sys.argv) > 1 else "data_v2"
    blocks = ["block1.log", "block2.log", "block3.log"]
    orig_by_block = {b: parse_summaries(os.path.join(datadir, b)) for b in blocks}
    orig_rows = [r for b in blocks for r in orig_by_block[b]]
    orig = {(r["mode"], r["phi"], r["v0"]): r for r in orig_rows}

    cont_rows = parse_summaries(os.path.join(datadir, "continued.log"))
    cont = dict(orig)
    for r in cont_rows:
        cont[(r["mode"], r["phi"], r["v0"])] = r

    drift_rows = parse_kv_log(os.path.join(datadir, "continued_drift.log"))
    drift = {(r["mode"], float(r["phi"]), float(r["v0"])): r for r in drift_rows}

    seed_rows = parse_summaries(os.path.join(datadir, "seeds.log"))
    fresh_seeds = {}
    for r in seed_rows:
        fresh_seeds.setdefault(r["seed"], {})[(r["mode"], r["phi"], r["v0"])] = r
    fresh_seed_names = sorted(fresh_seeds.keys())

    tail_rows = parse_kv_log(os.path.join(datadir, "seeds_tail.log"))
    seed_tails = {(r["seed"], r["mode"], float(r["phi"]), float(r["v0"])): r for r in tail_rows}

    # Build the 4-realization ensemble: continued baseline + all fresh seeds
    all_ds = {"cont": cont}
    for s in fresh_seed_names:
        all_ds[s] = fresh_seeds[s]
    ds_names = ["cont"] + fresh_seed_names
    K = len(ds_names)

    phis = sorted({k[1] for k in orig if k[0] in ("RF", "SH")})

    # =========================================================================
    # 1. NON-CONVERGENCE AUDIT
    # =========================================================================
    print("================================================================================")
    print("1. NON-CONVERGENCE AUDIT (ORIGINAL block1-3.log vs CONTINUED & FRESH SEEDS)")
    print("================================================================================")
    tot_n0 = sum(1 for r in orig_rows if r["conv"] == 0)
    for b in blocks:
        rs = orig_by_block[b]
        n0 = sum(1 for r in rs if r["conv"] == 0)
        print(f"  Original {b:10s}: {n0:2d}/{len(rs):2d} conv=0")
    print(f"  Original TOTAL     : {tot_n0:2d}/{len(orig_rows):2d} conv=0 ({100.0*tot_n0/len(orig_rows):.1f}%)")
    cont_n1 = sum(1 for r in cont_rows if r["conv"] == 1)
    tot_cont_n0 = sum(1 for r in cont.values() if r["conv"] == 0)
    print(f"  Continued (48 runs): {cont_n1:2d}/{len(cont_rows):2d} reached conv=1 -> overall {len(cont)-tot_cont_n0:2d}/{len(cont):2d} conv=1 ({100.0*(len(cont)-tot_cont_n0)/len(cont):.1f}%), {tot_cont_n0} conv=0")
    for s in fresh_seed_names:
        n1 = sum(1 for r in fresh_seeds[s].values() if r["conv"] == 1)
        nt = len(fresh_seeds[s])
        print(f"  Fresh seed={s:7s} : {n1:2d}/{nt:2d} conv=1 ({nt-n1:2d} conv=0)")

    # Tail-20 CV of remaining conv=0 runs
    rem_tail_cvs_mr, rem_tail_cvs_dr = [], []
    for r in cont_rows:
        if r["conv"] == 0:
            d = drift[(r["mode"], r["phi"], r["v0"])]
            rem_tail_cvs_mr.append(100.0 * float(d["tail_smr_sd"]) / float(d["tail_smr_mean"]))
            rem_tail_cvs_dr.append(100.0 * float(d["tail_sdir_sd"]) / float(d["tail_sdir_mean"]))
    for r in tail_rows:
        if r["conv"] == "0":
            rem_tail_cvs_mr.append(100.0 * float(r["tail_smr_sd"]) / float(r["tail_smr_mean"]))
            rem_tail_cvs_dr.append(100.0 * float(r["tail_sdir_sd"]) / float(r["tail_sdir_mean"]))
    if rem_tail_cvs_mr:
        print(f"  Remaining conv=0 tail-20 CV (n={len(rem_tail_cvs_mr)}): sig_MR median={np.median(rem_tail_cvs_mr):.2f}% (90%={np.percentile(rem_tail_cvs_mr,90):.2f}%), "
              f"sig_dir median={np.median(rem_tail_cvs_dr):.2f}% (90%={np.percentile(rem_tail_cvs_dr,90):.2f}%)")

    # =========================================================================
    # 2. ORIGINAL LOGS: sig_MR vs sig_dir REFIT & NON-CONVERGENCE SHIFT
    # =========================================================================
    print("\n================================================================================")
    print("2. ORIGINAL LOGS (sig_MR vs sig_dir) AND SHIFT UPON CONTINUATION (CONT - ORIG)")
    print("================================================================================")
    print("phi  | unconv(O->C) | ORIG MR d(RF-SH)  ORIG DIR d(OLS/WLS) | CONT MR d   CONT DIR d | shift(C-O) MR / DIR | same-seed drift MR (RF, SH)")
    orig_shifts = {}
    for phi in phis:
        v_rf = {k[2] for k in orig if k[0] == "RF" and k[1] == phi and k[2] <= 0.101}
        v_sh = {k[2] for k in orig if k[0] == "SH" and k[1] == phi and k[2] <= 0.101}
        vs = sorted(v_rf & v_sh)
        uo = sum(1 for v in vs if orig[("RF", phi, v)]["conv"] == 0 or orig[("SH", phi, v)]["conv"] == 0)
        uc = sum(1 for v in vs if cont[("RF", phi, v)]["conv"] == 0 or cont[("SH", phi, v)]["conv"] == 0)

        omr_r, _, _ = fit_ols(vs, [orig[("RF", phi, v)]["sig_MR"] for v in vs])
        omr_s, _, _ = fit_ols(vs, [orig[("SH", phi, v)]["sig_MR"] for v in vs])
        odr_r, _, _ = fit_ols(vs, [orig[("RF", phi, v)]["sig_dir"] for v in vs])
        odr_s, _, _ = fit_ols(vs, [orig[("SH", phi, v)]["sig_dir"] for v in vs])
        ow_r, _, _ = fit_wls(vs, [orig[("RF", phi, v)]["sig_dir"] for v in vs], [orig[("RF", phi, v)]["sig_dir_se"] for v in vs])
        ow_s, _, _ = fit_wls(vs, [orig[("SH", phi, v)]["sig_dir"] for v in vs], [orig[("SH", phi, v)]["sig_dir_se"] for v in vs])

        cmr_r, _, _ = fit_ols(vs, [cont[("RF", phi, v)]["sig_MR"] for v in vs])
        cmr_s, _, _ = fit_ols(vs, [cont[("SH", phi, v)]["sig_MR"] for v in vs])
        cdr_r, _, _ = fit_ols(vs, [cont[("RF", phi, v)]["sig_dir"] for v in vs])
        cdr_s, _, _ = fit_ols(vs, [cont[("SH", phi, v)]["sig_dir"] for v in vs])

        # Pure same-seed relaxation drift (iter0 -> final at seed=12345 for continued points)
        it0_mr_r = [float(drift[("RF", phi, v)]["it0_sig_MR"]) if ("RF", phi, v) in drift else orig[("RF", phi, v)]["sig_MR"] for v in vs]
        it0_mr_s = [float(drift[("SH", phi, v)]["it0_sig_MR"]) if ("SH", phi, v) in drift else orig[("SH", phi, v)]["sig_MR"] for v in vs]
        imr_r, _, _ = fit_ols(vs, it0_mr_r)
        imr_s, _, _ = fit_ols(vs, it0_mr_s)

        dmr_o, ddr_o, dw_o = omr_r - omr_s, odr_r - odr_s, ow_r - ow_s
        dmr_c, ddr_c = cmr_r - cmr_s, cdr_r - cdr_s
        sh_mr = dmr_c - dmr_o
        sh_dr = ddr_c - ddr_o
        orig_shifts[phi] = (sh_mr, sh_dr, cmr_r - imr_r, cmr_s - imr_s)
        print(f"{phi:4.1f} |  {uo}/{len(vs)} -> {uc}/{len(vs)}   |     {dmr_o:+.3f}           {ddr_o:+.3f} / {dw_o:+.3f}     |  {dmr_c:+.3f}      {ddr_c:+.3f}   |   {sh_mr:+.3f}  /  {sh_dr:+.3f}   | ({cmr_r-imr_r:+.3f}, {cmr_s-imr_s:+.3f})")

    # =========================================================================
    # 3. STEIN'S LEMMA SUM-RULE CONSISTENCY (sig_dir vs sig_MR)
    # =========================================================================
    print("\n================================================================================")
    print("3. ESTIMATOR CONSISTENCY: z = (sig_dir - sig_MR) / SE(sig_dir)")
    print("================================================================================")
    z_groups = [
        ("Original (79 RF/SH, 48/82 conv=0)", [orig]),
        ("Continued (79 RF/SH, 5/82 conv=0)", [cont]),
    ]
    if "indep5" in fresh_seeds:
        z_groups.append(("Unique per-point seeds indep5 (79 runs)", [fresh_seeds["indep5"]]))
    z_groups.extend([
        (f"All fresh sweeps ({len(fresh_seed_names)} x 79 = {len(fresh_seed_names)*79} runs)", [fresh_seeds[s] for s in fresh_seed_names]),
        (f"All {K} realizations ({K*79} runs)", [all_ds[n] for n in ds_names]),
    ])
    for label, ds_list in z_groups:
        zs = []
        for ds in ds_list:
            for k, r in ds.items():
                if k[0] in ("RF", "SH"):
                    zs.append((r["sig_dir"] - r["sig_MR"]) / r["sig_dir_se"])
        zs = np.array(zs)
        print(f"  {label:42s}: mean={zs.mean():+.3f}, std={zs.std():.3f}, max|z|={np.max(np.abs(zs)):.2f}, frac(|z|>2)={np.mean(np.abs(zs)>2):.3f}")

    # Also check z on the K-seed pooled averages!
    zs_pool = []
    for k in sorted(k for k in orig if k[0] in ("RF", "SH")):
        sdir_avg = np.mean([all_ds[n][k]["sig_dir"] for n in ds_names])
        smr_avg = np.mean([all_ds[n][k]["sig_MR"] for n in ds_names])
        se_avg = np.sqrt(np.sum([all_ds[n][k]["sig_dir_se"] ** 2 for n in ds_names])) / K
        zs_pool.append((sdir_avg - smr_avg) / se_avg)
    zs_pool = np.array(zs_pool)
    print(f"  {f'{K}-seed pooled average (79 RF/SH)':42s}: mean={zs_pool.mean():+.3f}, std={zs_pool.std():.3f}, max|z|={np.max(np.abs(zs_pool)):.2f}, frac(|z|>2)={np.mean(np.abs(zs_pool)>2):.3f}")

    # =========================================================================
    # 4. MASTER MULTI-SEED & MULTI-ESTIMATOR EXPONENT TABLE (K REALIZATIONS)
    # =========================================================================
    print("\n================================================================================")
    print(f"4. MASTER EXPONENT & ERROR-BUDGET TABLE ({K} INDEPENDENT REALIZATIONS, M_eff={8*K}k-{10*K}k)")
    print("================================================================================")
    print("phi  | v_range (n)     | q_MR(RF/SH)    d_MR   | q_dir(RF/SH)   d_dir(OLS/WLS) | se_fit(M/D) se_sd_mn(M/D) se_mc_D | sd1_seed(M/D) | res_cv | d_mid ± sig_tot  | q_p d(RF-SH)")

    summary_rows = []
    for phi in phis:
        v_rf = {k[2] for k in orig if k[0] == "RF" and k[1] == phi and k[2] <= 0.101}
        v_sh = {k[2] for k in orig if k[0] == "SH" and k[1] == phi and k[2] <= 0.101}
        vs = sorted(v_rf & v_sh)
        vrange = f"{vs[0]:g}..{vs[-1]:g} ({len(vs)})"

        # Per-realization exponents
        q_mr_r_list, q_mr_s_list = [], []
        q_dr_r_list, q_dr_s_list = [], []
        q_p_r_list, q_p_s_list = [], []
        for dn in ds_names:
            ds = all_ds[dn]
            q_mr_r_list.append(fit_ols(vs, [ds[("RF", phi, v)]["sig_MR"] for v in vs])[0])
            q_mr_s_list.append(fit_ols(vs, [ds[("SH", phi, v)]["sig_MR"] for v in vs])[0])
            q_dr_r_list.append(fit_ols(vs, [ds[("RF", phi, v)]["sig_dir"] for v in vs])[0])
            q_dr_s_list.append(fit_ols(vs, [ds[("SH", phi, v)]["sig_dir"] for v in vs])[0])
            q_p_r_list.append(fit_ols(vs, [ds[("RF", phi, v)]["p"] for v in vs])[0])
            q_p_s_list.append(fit_ols(vs, [ds[("SH", phi, v)]["p"] for v in vs])[0])

        # Single-seed empirical SD (ddof=1):
        # (a) matched-seed across v0 (CRN across v0 within each fixed seed)
        # (b) independent-across-v0 analytical propagation from per-(phi,v0) seed variance (removes CRN across v0!)
        lv = np.log(np.asarray(vs, dtype=float))
        w_ols = (lv - lv.mean()) / np.sum((lv - lv.mean()) ** 2)

        def sd_indep_v0(mode_name, key):
            mat = np.array([[np.log(all_ds[dn][(mode_name, phi, v)][key]) for dn in ds_names] for v in vs])
            return float(np.sqrt(np.sum((w_ols ** 2) * np.var(mat, axis=1, ddof=1))))

        sd1_mr_r = max(float(np.std(q_mr_r_list, ddof=1)), sd_indep_v0("RF", "sig_MR"))
        sd1_mr_s = max(float(np.std(q_mr_s_list, ddof=1)), sd_indep_v0("SH", "sig_MR"))
        sd1_dr_r = max(float(np.std(q_dr_r_list, ddof=1)), sd_indep_v0("RF", "sig_dir"))
        sd1_dr_s = max(float(np.std(q_dr_s_list, ddof=1)), sd_indep_v0("SH", "sig_dir"))
        sd1_mr_d = float(np.hypot(sd1_mr_r, sd1_mr_s))
        sd1_dr_d = float(np.hypot(sd1_dr_r, sd1_dr_s))
        se_sd_mr_d = sd1_mr_d / np.sqrt(K)
        se_sd_dr_d = sd1_dr_d / np.sqrt(K)

        # K-seed averaged curves (effective 4*M trajectories per point)
        avg_mr_r = [float(np.mean([all_ds[dn][("RF", phi, v)]["sig_MR"] for dn in ds_names])) for v in vs]
        avg_mr_s = [float(np.mean([all_ds[dn][("SH", phi, v)]["sig_MR"] for dn in ds_names])) for v in vs]
        avg_dr_r = [float(np.mean([all_ds[dn][("RF", phi, v)]["sig_dir"] for dn in ds_names])) for v in vs]
        avg_dr_s = [float(np.mean([all_ds[dn][("SH", phi, v)]["sig_dir"] for dn in ds_names])) for v in vs]
        se_dr_r  = [float(np.sqrt(np.sum([all_ds[dn][("RF", phi, v)]["sig_dir_se"] ** 2 for dn in ds_names])) / K) for v in vs]
        se_dr_s  = [float(np.sqrt(np.sum([all_ds[dn][("SH", phi, v)]["sig_dir_se"] ** 2 for dn in ds_names])) / K) for v in vs]
        avg_p_r  = [float(np.mean([all_ds[dn][("RF", phi, v)]["p"] for dn in ds_names])) for v in vs]
        avg_p_s  = [float(np.mean([all_ds[dn][("SH", phi, v)]["p"] for dn in ds_names])) for v in vs]

        qmr_r, fmr_r, _ = fit_ols(vs, avg_mr_r)
        qmr_s, fmr_s, _ = fit_ols(vs, avg_mr_s)
        qdr_r, fdr_r, _ = fit_ols(vs, avg_dr_r)
        qdr_s, fdr_s, _ = fit_ols(vs, avg_dr_s)
        qw_r, wm_r, _ = fit_wls(vs, avg_dr_r, se_dr_r)
        qw_s, wm_s, _ = fit_wls(vs, avg_dr_s, se_dr_s)
        qp_r, fp_r, _ = fit_ols(vs, avg_p_r)
        qp_s, fp_s, _ = fit_ols(vs, avg_p_s)

        dmr = qmr_r - qmr_s
        ddr = qdr_r - qdr_s
        dw  = qw_r - qw_s
        dp  = qp_r - qp_s

        se_fit_mr = float(np.hypot(fmr_r, fmr_s))
        se_fit_dr = float(np.hypot(fdr_r, fdr_s))
        se_mc_dr  = float(np.hypot(fit_ols_mc_se(vs, avg_dr_r, se_dr_r), fit_ols_mc_se(vs, avg_dr_s, se_dr_s)))

        # Residual non-convergence sensitivity:
        # (a) replace conv=0 runs with their tail-20 means; (b) restrict to conv=1 runs where available
        def avg_with_mode(mode_flag, m_name, key):
            vals = []
            for v in vs:
                sub = []
                for dn in ds_names:
                    r = all_ds[dn][(m_name, phi, v)]
                    if mode_flag == "conv1":
                        if r["conv"] == 1:
                            sub.append(r[key])
                    elif mode_flag == "tail20":
                        if r["conv"] == 0:
                            if dn == "cont" and (m_name, phi, v) in drift:
                                tk = "tail_smr_mean" if key == "sig_MR" else "tail_sdir_mean"
                                sub.append(float(drift[(m_name, phi, v)][tk]))
                            elif (dn, m_name, phi, v) in seed_tails:
                                tk = "tail_smr_mean" if key == "sig_MR" else "tail_sdir_mean"
                                sub.append(float(seed_tails[(dn, m_name, phi, v)][tk]))
                            else:
                                sub.append(r[key])
                        else:
                            sub.append(r[key])
                if not sub:
                    sub = [all_ds[dn][(m_name, phi, v)][key] for dn in ds_names]
                vals.append(float(np.mean(sub)))
            return vals

        dmr_c1 = fit_ols(vs, avg_with_mode("conv1", "RF", "sig_MR"))[0] - fit_ols(vs, avg_with_mode("conv1", "SH", "sig_MR"))[0]
        ddr_c1 = fit_ols(vs, avg_with_mode("conv1", "RF", "sig_dir"))[0] - fit_ols(vs, avg_with_mode("conv1", "SH", "sig_dir"))[0]
        dmr_t20 = fit_ols(vs, avg_with_mode("tail20", "RF", "sig_MR"))[0] - fit_ols(vs, avg_with_mode("tail20", "SH", "sig_MR"))[0]
        ddr_t20 = fit_ols(vs, avg_with_mode("tail20", "RF", "sig_dir"))[0] - fit_ols(vs, avg_with_mode("tail20", "SH", "sig_dir"))[0]
        res_cv = max(abs(dmr_c1 - dmr), abs(ddr_c1 - ddr), abs(dmr_t20 - dmr), abs(ddr_t20 - ddr))

        # Also check fresh-3-seeds-only average vs 4-seed average
        f3_mr = fit_ols(vs, [np.mean([fresh_seeds[s][("RF", phi, v)]["sig_MR"] for s in fresh_seed_names]) for v in vs])[0] - \
                fit_ols(vs, [np.mean([fresh_seeds[s][("SH", phi, v)]["sig_MR"] for s in fresh_seed_names]) for v in vs])[0]
        f3_dr = fit_ols(vs, [np.mean([fresh_seeds[s][("RF", phi, v)]["sig_dir"] for s in fresh_seed_names]) for v in vs])[0] - \
                fit_ols(vs, [np.mean([fresh_seeds[s][("SH", phi, v)]["sig_dir"] for s in fresh_seed_names]) for v in vs])[0]

        # Conservative combined uncertainty (does NOT rest on one estimator or fit scatter!)
        d_mid = 0.5 * (dmr + ddr)
        est_gap = max(abs(dmr - ddr), abs(dmr - dw), abs(ddr - dw))
        sig_tot = float(np.sqrt(
            max(se_fit_mr, se_fit_dr) ** 2 +
            max(se_sd_mr_d, se_sd_dr_d, se_mc_dr) ** 2 +
            est_gap ** 2 +
            res_cv ** 2
        ))
        # Individual RF and SH combined uncertainties
        sig_rf = float(np.sqrt(
            max(fmr_r, fdr_r) ** 2 +
            max(sd1_mr_r / np.sqrt(K), sd1_dr_r / np.sqrt(K), fit_ols_mc_se(vs, avg_dr_r, se_dr_r)) ** 2 +
            max(abs(qmr_r - qdr_r), abs(qmr_r - qw_r)) ** 2
        ))
        sig_sh = float(np.sqrt(
            max(fmr_s, fdr_s) ** 2 +
            max(sd1_mr_s / np.sqrt(K), sd1_dr_s / np.sqrt(K), fit_ols_mc_se(vs, avg_dr_s, se_dr_s)) ** 2 +
            max(abs(qmr_s - qdr_s), abs(qmr_s - qw_s)) ** 2
        ))
        # Pressure combined uncertainty
        sd1_p_d = float(np.hypot(np.std(q_p_r_list, ddof=1), np.std(q_p_s_list, ddof=1)))
        sig_p_tot = float(np.hypot(np.hypot(fp_r, fp_s), sd1_p_d / np.sqrt(K)))

        # Cross-pair min/max over all K*K independent (RF seed, SH seed) pairs
        all_pairs_mr = [a - b for a in q_mr_r_list for b in q_mr_s_list]
        all_pairs_dr = [a - b for a in q_dr_r_list for b in q_dr_s_list]

        print(f"{phi:4.1f} | {vrange:15s} | {qmr_r:.3f}/{qmr_s:.3f} {dmr:+.3f} | {qdr_r:.3f}/{qdr_s:.3f} {ddr:+.3f}/{dw:+.3f} | "
              f"{se_fit_mr:.3f}/{se_fit_dr:.3f}   {se_sd_mr_d:.3f}/{se_sd_dr_d:.3f}   {se_mc_dr:.3f} | "
              f"{sd1_mr_d:.3f}/{sd1_dr_d:.3f} | {res_cv:.3f}  | {d_mid:+.3f} ± {sig_tot:.3f}    | {dp:+.3f}±{sig_p_tot:.3f}")

        summary_rows.append({
            "phi": phi, "vrange": vrange,
            "qmr_r": qmr_r, "qmr_s": qmr_s, "dmr": dmr,
            "qdr_r": qdr_r, "qdr_s": qdr_s, "ddr": ddr, "dw": dw,
            "d_mid": d_mid, "sig_tot": sig_tot, "sig_rf": sig_rf, "sig_sh": sig_sh,
            "se_fit_mr": se_fit_mr, "se_fit_dr": se_fit_dr,
            "sd1_mr_d": sd1_mr_d, "sd1_dr_d": sd1_dr_d,
            "se_sd_mr_d": se_sd_mr_d, "se_sd_dr_d": se_sd_dr_d, "se_mc_dr": se_mc_dr,
            "est_gap": est_gap, "res_cv": res_cv,
            "f3_mr": f3_mr, "f3_dr": f3_dr,
            "qp_r": qp_r, "qp_s": qp_s, "dp": dp, "sig_p_tot": sig_p_tot, "sd1_p_d": sd1_p_d,
            "pair_mr_min": min(all_pairs_mr), "pair_mr_max": max(all_pairs_mr),
            "pair_dr_min": min(all_pairs_dr), "pair_dr_max": max(all_pairs_dr),
        })

    print("\n--- Summary Envelope Across Densities ---")
    max_dmr_le8 = max(abs(r["dmr"]) for r in summary_rows if r["phi"] <= 8.0)
    max_ddr_le8 = max(abs(r["ddr"]) for r in summary_rows if r["phi"] <= 8.0)
    max_dw_le8  = max(abs(r["dw"])  for r in summary_rows if r["phi"] <= 8.0)
    max_dmr_all = max(abs(r["dmr"]) for r in summary_rows)
    max_ddr_all = max(abs(r["ddr"]) for r in summary_rows)
    max_dw_all  = max(abs(r["dw"])  for r in summary_rows)
    max_z_all   = max(abs(r["d_mid"]) / r["sig_tot"] for r in summary_rows)
    max_dp_all  = max(abs(r["dp"])  for r in summary_rows)
    max_sd1_le8 = max(max(r["sd1_mr_d"], r["sd1_dr_d"]) for r in summary_rows if r["phi"] <= 8.0)
    max_sd1_all = max(max(r["sd1_mr_d"], r["sd1_dr_d"]) for r in summary_rows)
    max_tot_le8 = max(r["sig_tot"] for r in summary_rows if r["phi"] <= 8.0)
    max_tot_all = max(r["sig_tot"] for r in summary_rows)
    max_upper_le8 = max(abs(r["d_mid"]) + r["sig_tot"] for r in summary_rows if r["phi"] <= 8.0)
    max_upper_all = max(abs(r["d_mid"]) + r["sig_tot"] for r in summary_rows)

    print(f"  {K}-seed avg |Delta q_sig| (phi<=8) : MR<={max_dmr_le8:.3f}, DIR_OLS<={max_ddr_le8:.3f}, DIR_WLS<={max_dw_le8:.3f}; max sig_tot={max_tot_le8:.3f}, max(|d|+sig_tot)={max_upper_le8:.3f}")
    print(f"  {K}-seed avg |Delta q_sig| (all 2-20): MR<={max_dmr_all:.3f}, DIR_OLS<={max_ddr_all:.3f}, DIR_WLS<={max_dw_all:.3f}; max sig_tot={max_tot_all:.3f}, max(|d|+sig_tot)={max_upper_all:.3f}")
    print(f"  {K}-seed avg max |d_mid|/sig_tot    : {max_z_all:.2f}")
    print(f"  Single-seed SD(Delta q_sig)       : phi<=8 up to {max_sd1_le8:.3f}; overall up to {max_sd1_all:.3f}")
    print(f"  {K}-seed avg |Delta q_p| (all 2-20) : <={max_dp_all:.3f}")

    print(f"\n--- Per-density K*K={K*K} independent seed-pair range & {len(fresh_seed_names)}-fresh-sweep check ---")
    for r in summary_rows:
        print(f"  phi={r['phi']:4.1f}: {K*K}-pair range MR=[{r['pair_mr_min']:+.3f}, {r['pair_mr_max']:+.3f}] DIR=[{r['pair_dr_min']:+.3f}, {r['pair_dr_max']:+.3f}] | "
              f"{len(fresh_seed_names)}-fresh avg d_MR={r['f3_mr']:+.3f} d_DIR={r['f3_dr']:+.3f} | q_RF={0.5*(r['qmr_r']+r['qdr_r']):.3f}±{r['sig_rf']:.3f}, q_SH={0.5*(r['qmr_s']+r['qdr_s']):.3f}±{r['sig_sh']:.3f}")

    # =========================================================================
    # 5. UPDATED 4-SEED SUMMARY AT phi=20 (v0 = 0.1 down to 0.0003) & RATIOS
    # =========================================================================
    print("\n================================================================================")
    print(f"5. phi=20.0 RF SLOW-DRIVING TABLE ({K}-SEED MEAN ± SD)")
    print("================================================================================")
    print("   v0   |     c (SD)     |     p (SD)     |    e (SD)     | sig_MR (SD)    | sig_dir (SD)   |  D_na_v (SD)   | zeta_eff (SD)  | sMR*Dv")
    for v0 in [0.1, 0.03, 0.01, 0.003, 0.001, 0.0003]:
        k = ("RF", 20.0, v0)
        if not all(k in all_ds[dn] for dn in ds_names):
            continue
        def ms(key):
            a = np.array([all_ds[dn][k][key] for dn in ds_names])
            return a.mean(), a.std(ddof=1)
        cm, cs = ms("c")
        pm, ps = ms("p")
        em, es = ms("e")
        mm, msd = ms("sig_MR")
        dm, dsd = ms("sig_dir")
        vm, vsd = ms("D_na_v")
        zm, zsd = ms("zeta_eff")
        print(f"{v0:7.4g} | {cm:6.3f} ({cs:.3f}) | {pm:6.3f} ({ps:.3f}) | {em:6.3f} ({es:.3f}) | {mm:6.4f} ({msd:.4f}) | {dm:6.4f} ({dsd:.4f}) | {vm:6.3f} ({vsd:.3f}) | {zm:7.2f} ({zsd:5.2f}) | {mm*vm:.2f}")

    # Check 4-seed regime ratios (p_SH/p_RF, c_SH/c_RF, sig_RF/sig_SH, D_na_v_RF/SH, zeta_eff_RF/SH)
    print("\n================================================================================")
    print(f"6. REGIME RATIOS ON {K}-SEED AVERAGES (BELOW vs ABOVE JAMMING)")
    print("================================================================================")
    for grp_name, phi_list in [("Below jamming (phi=2,3,4,5)", [2.0, 3.0, 4.0, 5.0]),
                               ("Near jamming  (phi=6)", [6.0]),
                               ("Above jamming (phi=8,10,14,20)", [8.0, 10.0, 14.0, 20.0])]:
        pr, cr, sr_mr, sr_dr, dr_v, zr = [], [], [], [], [], []
        for phi in phi_list:
            v_rf = {k[2] for k in orig if k[0] == "RF" and k[1] == phi and k[2] <= 0.101}
            v_sh = {k[2] for k in orig if k[0] == "SH" and k[1] == phi and k[2] <= 0.101}
            for v in sorted(v_rf & v_sh):
                def avgk(m, key):
                    return float(np.mean([all_ds[dn][(m, phi, v)][key] for dn in ds_names]))
                pr.append(avgk("SH", "p") / avgk("RF", "p"))
                cr.append(avgk("SH", "c") / avgk("RF", "c"))
                sr_mr.append(avgk("RF", "sig_MR") / avgk("SH", "sig_MR"))
                sr_dr.append(avgk("RF", "sig_dir") / avgk("SH", "sig_dir"))
                dr_v.append(avgk("RF", "D_na_v") / avgk("SH", "D_na_v"))
                zr.append(avgk("RF", "zeta_eff") / avgk("SH", "zeta_eff"))
        print(f"  {grp_name:32s}: p_SH/p_RF=[{min(pr):.3f},{max(pr):.3f}]  c_SH/c_RF=[{min(cr):.3f},{max(cr):.3f}]  "
              f"sMR_RF/SH=[{min(sr_mr):.3f},{max(sr_mr):.3f}]  sDir_RF/SH=[{min(sr_dr):.3f},{max(sr_dr):.3f}]  "
              f"Dv_RF/SH=[{min(dr_v):.3f},{max(dr_v):.3f}]  ze_RF/SH=[{min(zr):.3f},{max(zr):.3f}]")


if __name__ == "__main__":
    main()
