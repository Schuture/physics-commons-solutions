#!/usr/bin/env python3
"""Analyze Suite 1 (early cosmological RD triplets) and Suite 2 (early-halo binary-single
scattering) CSV outputs from pbh_3body into calibrated, reusable kernel tables for PC-012772
and downstream PC-009009.
"""
import csv
import glob
import json
import os
import re
import numpy as np
from scipy.stats import kstest


def read_csv_dict(path):
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        cols = {k: [] for k in reader.fieldnames}
        for row in reader:
            for k, v in row.items():
                cols[k].append(float(v))
    return {k: np.asarray(v) for k, v in cols.items()}


J_CDF_P = np.array([
    0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.25, 0.30,
    0.40, 0.50, 0.60, 0.70, 0.80, 0.85, 0.90, 0.95, 0.98, 0.99, 1.00
])


def fit_beta_low(j_vals, p_tail=0.10, min_k=15):
    """Truncated MLE for small-j tail F(j) = F(j_cut) * (j / j_cut)^beta on lowest p_tail fraction.
    Returns (beta_hat, se, j_cut, ks_p)."""
    jv = np.sort(j_vals[(j_vals > 0.0) & (j_vals <= 1.0)])
    n = len(jv)
    if n < 20:
        return np.nan, np.nan, np.nan, np.nan
    k = min(n - 1, max(min_k, int(round(p_tail * n))))
    jcut = float(jv[k])
    tail = np.clip(jv[:k], 1e-15, jcut)
    s = float(np.sum(np.log(jcut / tail)))
    if s <= 0.0:
        return np.nan, np.nan, jcut, np.nan
    beta = k / s
    se = beta / np.sqrt(k)
    ks = kstest(tail / jcut, lambda x: np.clip(x, 0.0, 1.0) ** beta)
    return float(beta), float(se), jcut, float(ks.pvalue)


def empirical_j_summary(j_vals):
    """Compute dense empirical j quantile grid and local small-j tail exponent."""
    jv = np.sort(np.clip(j_vals[(j_vals > 0.0) & (j_vals <= 1.0)], 1e-12, 1.0))
    if len(jv) < 10:
        return [], np.nan, np.nan, np.nan, np.nan
    jq = np.maximum.accumulate(np.clip(np.quantile(jv, J_CDF_P), 1e-12, 1.0))
    b_lo, b_lo_se, j_cut, b_ks_p = fit_beta_low(jv, p_tail=0.10, min_k=15)
    return [float(x) for x in jq], b_lo, b_lo_se, j_cut, b_ks_p


def fit_gamma_mle(j_vals):
    """MLE for P(j) = gamma * j^(gamma-1) on (0, 1]. Returns (gamma_hat, se, ks_D, ks_p)."""
    jv = j_vals[(j_vals > 0.0) & (j_vals <= 1.0)]
    if len(jv) < 10:
        return np.nan, np.nan, np.nan, np.nan
    s = -np.sum(np.log(np.clip(jv, 1e-12, 1.0)))
    if s <= 0:
        return np.nan, np.nan, np.nan, np.nan
    g = len(jv) / s
    se = g / np.sqrt(len(jv))
    ks = kstest(jv, lambda x: np.clip(x, 0.0, 1.0) ** g)
    return float(g), float(se), float(ks.statistic), float(ks.pvalue)


def bootstrap_se(arr, fn, n_boot=400, seed=42):
    if len(arr) < 5:
        return np.nan
    rng = np.random.default_rng(seed)
    vals = []
    n = len(arr)
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        vals.append(fn(arr[idx]))
    return float(np.nanstd(vals, ddof=1))


def fit_lambda_from_pej(m0, m1, m2, p0, p1, p2):
    """Fit single-parameter exponential ejection ansatz p_i propto exp(-lam * m_i / Mtot)
    (Raidal et al. 2024 Eq. 77) via weighted log-ratio least squares."""
    M = m0 + m1 + m2
    x = np.array([m0, m1, m2]) / M
    p = np.array([p0, p1, p2])
    mask = p > 0.005
    if mask.sum() < 2:
        return np.nan
    xm = x[mask]
    ym = np.log(p[mask])
    if np.var(xm) < 1e-10:
        return np.nan
    slope = np.cov(xm, ym, bias=True)[0, 1] / np.var(xm)
    return float(-slope)


def analyze_suite1_file(path, q, mu3, yt_lo=None, yt_hi=None):
    d = read_csv_dict(path)
    if yt_lo is not None and yt_hi is not None:
        m_yt = (d["yt"] >= yt_lo) & (d["yt"] < yt_hi)
        d = {k: v[m_yt] for k, v in d.items()}
    n_tot = len(d["outcome"])
    if n_tot == 0:
        return None
    esc = d["outcome"] == 0
    triple = d["outcome"] == 1
    badE = d["outcome"] == 2
    nobin = d["outcome"] == 3
    n_esc = int(esc.sum())

    m0 = 1.0 / (1.0 + q)
    m1 = q / (1.0 + q)
    m2 = mu3

    # Conditional ejection probabilities (among clean escaping binary outcomes)
    if n_esc > 0:
        ej = d["ej_idx"][esc].astype(int)
        p0 = np.mean(ej == 0)
        p1 = np.mean(ej == 1)
        p2 = np.mean(ej == 2)
        se_p0 = np.sqrt(p0 * (1 - p0) / n_esc)
        se_p1 = np.sqrt(p1 * (1 - p1) / n_esc)
        se_p2 = np.sqrt(p2 * (1 - p2) / n_esc)
        lam_fit = fit_lambda_from_pej(m0, m1, m2, p0, p1, p2)

        jf = d["j_fin"][esc]
        er = d["E_ratio"][esc]
        j12 = d["j12_est"][esc]
        gam, gam_se, ks_d, ks_p = fit_gamma_mle(jf)

        # Perturbation criterion: |log10(j_fin / j12_est)| > 0.3 (factor 2) OR |E_ratio - 1| > 0.2 OR swapped
        j_ratio = jf / np.maximum(j12, 1e-12)
        perturbed = (j_ratio > 2.0) | (j_ratio < 0.5) | (np.abs(er - 1.0) > 0.2) | (ej != 2)
        P_pert = float(np.mean(perturbed))
        P_pert_se = float(np.sqrt(P_pert * (1 - P_pert) / n_esc))

        # Per-channel E_ratio & K_eff = <r^(16/9)> (both uncapped and capped at 10, 100, 1000)
        # Also shift-exponential alpha fit on hard tail (er > 1)
        er_pos = er[er > 0]
        f_hard = float(np.mean(er > 1.0))
        er_hard = er[er >= 1.0]
        alpha_fit = float(1.0 / np.mean(er_hard - 1.0)) if (len(er_hard) >= 10 and np.mean(er_hard - 1.0) > 0) else np.nan
        alpha_se = bootstrap_se(er_hard, lambda a: 1.0 / np.maximum(1e-9, np.mean(a - 1.0)), n_boot=200) if len(er_hard) >= 10 else np.nan

        K_uncap = float(np.mean(er_pos ** (16.0 / 9.0))) if len(er_pos) > 0 else np.nan
        K_cap10 = float(np.mean(np.minimum(er_pos, 10.0) ** (16.0 / 9.0) * (er_pos <= 10.0))) if len(er_pos) > 0 else np.nan
        K_cap100 = float(np.mean((er_pos ** (16.0 / 9.0)) * (er_pos <= 100.0))) if len(er_pos) > 0 else np.nan
        K_cap1000 = float(np.mean((er_pos ** (16.0 / 9.0)) * (er_pos <= 1000.0))) if len(er_pos) > 0 else np.nan
        K_cap100_se = bootstrap_se(er_pos, lambda a: np.mean((a ** (16.0 / 9.0)) * (a <= 100.0)), n_boot=200) if len(er_pos) >= 10 else np.nan

        # Also per-ejection-channel (j_gamma, empirical j_cdf, beta_low, median E_ratio, K_cap100)
        j_cdf_vals, beta_low, beta_low_se, beta_low_jcut, beta_low_ks_p = empirical_j_summary(jf)
        chan = {}
        for k_ej in (0, 1, 2):
            mk = ej == k_ej
            nk = int(mk.sum())
            # For exact q=1 symmetry, pool channels 0 and 1 for empirical j CDF / beta_low
            mk_sym = ((ej == 0) | (ej == 1)) if (abs(q - 1.0) < 1e-6 and k_ej in (0, 1)) else mk
            if nk >= 10:
                gk, gsek, _, _ = fit_gamma_mle(jf[mk])
                erk = er[mk]
                erk_p = erk[erk > 0]
                jq_c, bl_c, bl_se_c, bl_jc_c, bl_kp_c = empirical_j_summary(jf[mk_sym]) if int(mk_sym.sum()) >= 20 else (j_cdf_vals, beta_low, beta_low_se, beta_low_jcut, beta_low_ks_p)
                er19_c = [float(x) for x in np.quantile(erk_p, np.linspace(0.025, 0.975, 19))] if len(erk_p) >= 20 else []
                chan[str(k_ej)] = {
                    "n": nk,
                    "p": float(nk / n_esc),
                    "gamma": gk,
                    "gamma_se": gsek,
                    "med_j": float(np.median(jf[mk])),
                    "med_E_ratio": float(np.median(erk_p)) if len(erk_p) > 0 else np.nan,
                    "q25_E_ratio": float(np.percentile(erk_p, 25)) if len(erk_p) > 0 else np.nan,
                    "q75_E_ratio": float(np.percentile(erk_p, 75)) if len(erk_p) > 0 else np.nan,
                    "K_cap100": float(np.mean((erk_p ** (16.0 / 9.0)) * (erk_p <= 100.0))) if len(erk_p) > 0 else np.nan,
                    "K_uncap": float(np.mean(erk_p ** (16.0 / 9.0))) if len(erk_p) > 0 else np.nan,
                    "j_cdf_vals": jq_c,
                    "beta_low": bl_c,
                    "beta_low_se": bl_se_c,
                    "beta_low_ks_p": bl_kp_c,
                    "er_quantiles_19": er19_c,
                }
            else:
                chan[str(k_ej)] = {"n": nk, "p": float(nk / n_esc)}

        # Fraction with close passage r_min < 1e-4 (GW-loss risk diagnostic)
        rmin_all = np.minimum(np.minimum(d["rmin01"][esc], d["rmin02"][esc]), d["rmin12"][esc])
        f_close_1e4 = float(np.mean(rmin_all < 1e-4))
        f_close_1e5 = float(np.mean(rmin_all < 1e-5))
        med_dE_post = float(np.median(d["dE_post"][esc]))
        p95_dE_post = float(np.percentile(d["dE_post"][esc], 95))
        # Empirical compact histograms for merger_rate.py exact resampling (log10(E_ratio) per channel)
        j_quantiles = [float(x) for x in np.quantile(jf, [0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95])]
        er_quantiles = [float(x) for x in np.quantile(er_pos, [0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95])] if len(er_pos) else []
    else:
        p0 = p1 = p2 = se_p0 = se_p1 = se_p2 = lam_fit = np.nan
        gam = gam_se = ks_d = ks_p = P_pert = P_pert_se = np.nan
        f_hard = alpha_fit = alpha_se = K_uncap = K_cap10 = K_cap100 = K_cap1000 = K_cap100_se = np.nan
        chan = {}
        f_close_1e4 = f_close_1e5 = med_dE_post = p95_dE_post = np.nan
        j_quantiles = er_quantiles = []
        j_cdf_vals = []
        beta_low = beta_low_se = beta_low_jcut = beta_low_ks_p = np.nan

    return {
        "q": q, "mu3": mu3, "n_tot": n_tot,
        "n_esc": n_esc, "f_esc": float(n_esc / n_tot),
        "f_triple": float(triple.sum() / n_tot),
        "f_badE": float(badE.sum() / n_tot),
        "f_nobin": float(nobin.sum() / n_tot),
        "p_ej0": float(p0), "p_ej0_se": float(se_p0),
        "p_ej1": float(p1), "p_ej1_se": float(se_p1),
        "p_ej2": float(p2), "p_ej2_se": float(se_p2),
        "lambda_fit": lam_fit,
        "P_pert": P_pert, "P_pert_se": P_pert_se,
        "gamma": gam, "gamma_se": gam_se, "ks_D_j": ks_d, "ks_p_j": ks_p,
        "f_hard": f_hard, "alpha_fit": alpha_fit, "alpha_se": alpha_se,
        "K_uncap": K_uncap, "K_cap10": K_cap10, "K_cap100": K_cap100,
        "K_cap100_se": K_cap100_se, "K_cap1000": K_cap1000,
        "f_close_1e4": f_close_1e4, "f_close_1e5": f_close_1e5,
        "med_dE_post": med_dE_post, "p95_dE_post": p95_dE_post,
        "j_quantiles": j_quantiles, "er_quantiles": er_quantiles,
        "j_cdf_p": [float(x) for x in J_CDF_P],
        "j_cdf_vals": j_cdf_vals,
        "beta_low": beta_low, "beta_low_se": beta_low_se,
        "beta_low_jcut": beta_low_jcut, "beta_low_ks_p": beta_low_ks_p,
        "channels": chan,
    }


def analyze_suite2_file(path, q, mu3, j0, v_inf, rp_min, rp_max, rp_mode):
    d = read_csv_dict(path)
    n_tot = len(d["outcome"])
    if n_tot == 0:
        return None
    esc = d["outcome"] == 0
    res = d["outcome"] == 1
    badE = d["outcome"] == 2
    ion = d["outcome"] == 3
    n_esc = int(esc.sum())
    Mtot = 1.0 + mu3
    b_max = np.sqrt(rp_max ** 2 + 2.0 * Mtot * rp_max / (v_inf ** 2))

    # Perturbation flags for all valid trajectories (esc or ion or res).
    # CRITICAL: do NOT count slow-receding unperturbed `res` (outcome==1) as perturbed unless
    # the orbit actually changed by the stated threshold!
    valid = esc | ion | res
    dv_j = np.abs(d["dj"])
    er = d["E_ratio"]
    sw = d["swap"] > 0.5
    # Definition 1 (GW-relevant): |Delta j| >= j0 OR |E_ratio - 1| >= 0.2 OR swap OR ion
    pert_j = valid & ((dv_j >= j0) | (np.abs(er - 1.0) >= 0.2) | sw | ion)
    # Definition 2 (strict 10x coalescence time shift: j_fin / j0 >= 10^(1/7) = 1.3895 OR <= 0.7197)
    j_rat = np.where(d["j_fin"] > 0, d["j_fin"] / j0, 0.0)
    pert_tau10 = valid & ((j_rat >= 10.0 ** (1.0 / 7.0)) | (j_rat <= 10.0 ** (-1.0 / 7.0)) | (np.abs(er - 1.0) >= 0.2) | sw | ion)
    # Definition 3 (strong thermalization: j_fin >= 10 * j0 OR swap OR ion)
    pert_strong = valid & ((j_rat >= 10.0) | sw | ion)

    if rp_mode == 1:
        # Uniform in b^2 on [0, b_max^2] -> sigma = pi * b_max^2 * mean(flag)
        area = np.pi * b_max ** 2
        sig_pert_j = float(area * np.mean(pert_j[valid])) if valid.sum() > 0 else np.nan
        sig_pert_j_se = float(area * np.sqrt(np.mean(pert_j[valid]) * (1 - np.mean(pert_j[valid])) / valid.sum())) if valid.sum() > 0 else np.nan
        sig_tau10 = float(area * np.mean(pert_tau10[valid])) if valid.sum() > 0 else np.nan
        sig_tau10_se = float(area * np.sqrt(np.mean(pert_tau10[valid]) * (1 - np.mean(pert_tau10[valid])) / valid.sum())) if valid.sum() > 0 else np.nan
        sig_strong = float(area * np.mean(pert_strong[valid])) if valid.sum() > 0 else np.nan
        sig_swap = float(area * np.mean((sw & esc)[valid])) if valid.sum() > 0 else np.nan
        w = np.ones(valid.sum())
    else:
        # Log-uniform in r_p on [rp_min, rp_max]: db^2 = (2 r_p + 2 Mtot / v_inf^2) * r_p d(ln r_p)
        lnw = np.log(rp_max / rp_min)
        rpv = d["rp"][valid]
        w = np.pi * lnw * rpv * (2.0 * rpv + 2.0 * Mtot / (v_inf ** 2))
        nv = len(rpv)
        sig_pert_j = float(np.sum(w * pert_j[valid]) / nv)
        sig_pert_j_se = float(np.sqrt(np.sum((w * pert_j[valid] - sig_pert_j) ** 2)) / nv)
        sig_tau10 = float(np.sum(w * pert_tau10[valid]) / nv)
        sig_tau10_se = float(np.sqrt(np.sum((w * pert_tau10[valid] - sig_tau10) ** 2)) / nv)
        sig_strong = float(np.sum(w * pert_strong[valid]) / nv)
        sig_swap = float(np.sum(w * (sw & esc)[valid]) / nv)

    # Analytic Raidal et al. 2024 Eq. (49) cross section (in units of a0=1, M12=1):
    # b_eq49 = [mu3 * (1 + mu3)]^(1/3) / (j0^(1/3) * v_inf)
    b_eq49 = (mu3 * Mtot) ** (1.0 / 3.0) / (j0 ** (1.0 / 3.0) * v_inf)
    sig_eq49 = float(np.pi * b_eq49 ** 2)

    # Stats for strongly perturbed/close encounters (rp < 2.0)
    close_esc = esc & (d["rp"] < 2.0)
    n_ce = int(close_esc.sum())
    if n_ce >= 10:
        gam_c, gam_c_se, _, _ = fit_gamma_mle(d["j_fin"][close_esc])
        ej_c = d["ej_idx"][close_esc].astype(int)
        p0_c = float(np.mean(ej_c == 0))
        p1_c = float(np.mean(ej_c == 1))
        p2_c = float(np.mean(ej_c == 2))
        dE_hard_c = float(np.mean(d["E_ratio"][close_esc] - 1.0))
        med_dE_c = float(np.median(d["E_ratio"][close_esc] - 1.0))
        med_dj_c = float(np.median(np.abs(d["dj"][close_esc])))
        p90_dj_c = float(np.percentile(np.abs(d["dj"][close_esc]), 90))
    else:
        gam_c = gam_c_se = p0_c = p1_c = p2_c = dE_hard_c = med_dE_c = med_dj_c = p90_dj_c = np.nan

    return {
        "q": q, "mu3": mu3, "j0": j0, "v_inf": v_inf, "rp_min": rp_min, "rp_max": rp_max,
        "rp_mode": rp_mode, "n_tot": n_tot, "n_esc": n_esc,
        "f_res": float(res.sum() / n_tot), "f_badE": float(badE.sum() / n_tot),
        "f_ion": float(ion.sum() / n_tot),
        "sigma_pert_j": sig_pert_j, "sigma_pert_j_se": sig_pert_j_se,
        "sigma_tau10": sig_tau10, "sigma_tau10_se": sig_tau10_se,
        "sigma_strong": sig_strong, "sigma_swap": sig_swap,
        "sigma_eq49": sig_eq49,
        "ratio_pert_j_to_eq49": float(sig_pert_j / sig_eq49) if sig_eq49 > 0 else np.nan,
        "ratio_tau10_to_eq49": float(sig_tau10 / sig_eq49) if sig_eq49 > 0 else np.nan,
        "ratio_strong_to_eq49": float(sig_strong / sig_eq49) if sig_eq49 > 0 else np.nan,
        "n_close_esc": n_ce,
        "p_ej0_close": p0_c, "p_ej1_close": p1_c, "p_ej2_close": p2_c,
        "gamma_close": gam_c, "gamma_close_se": gam_c_se,
        "mean_dE_rel_close": dE_hard_c, "med_dE_rel_close": med_dE_c,
        "med_abs_dj_close": med_dj_c, "p90_abs_dj_close": p90_dj_c,
        "med_dE_err": float(np.median(d["dE_err"][esc])) if n_esc > 0 else np.nan,
        "p95_dE_err": float(np.percentile(d["dE_err"][esc], 95)) if n_esc > 0 else np.nan,
    }


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--s1-dir", required=True)
    ap.add_argument("--s2-dir", default=None)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    s1_rows = []
    for p in sorted(glob.glob(os.path.join(args.s1_dir, "s1_q*_mu*.csv"))):
        m = re.search(r"s1_q([0-9eE.+-]+)_mu([0-9eE.+-]+)\.csv$", os.path.basename(p))
        if not m:
            continue
        q, mu3 = float(m.group(1)), float(m.group(2))
        rec_all = analyze_suite1_file(p, q, mu3)
        if rec_all:
            rec_all["yt_bin"] = "all_1.0_4.0"
            s1_rows.append(rec_all)
        rec_nh = analyze_suite1_file(p, q, mu3, 1.0, 1.5)
        if rec_nh:
            rec_nh["yt_bin"] = "nonhier_1.0_1.5"
            s1_rows.append(rec_nh)
        rec_hi = analyze_suite1_file(p, q, mu3, 1.5, 4.01)
        if rec_hi:
            rec_hi["yt_bin"] = "hier_1.5_4.0"
            s1_rows.append(rec_hi)

    s1_rows.sort(key=lambda r: (r["yt_bin"], r["q"], r["mu3"]))
    with open(os.path.join(args.out_dir, "kernels_suite1.json"), "w") as f:
        json.dump(s1_rows, f, indent=2)
    s1_fields = [
        "yt_bin", "q", "mu3", "n_tot", "n_esc", "f_esc", "f_triple", "f_badE", "f_nobin",
        "p_ej0", "p_ej0_se", "p_ej1", "p_ej1_se", "p_ej2", "p_ej2_se", "lambda_fit",
        "P_pert", "P_pert_se", "gamma", "gamma_se", "ks_D_j", "ks_p_j",
        "beta_low", "beta_low_se", "beta_low_ks_p",
        "f_hard", "alpha_fit", "alpha_se", "K_uncap", "K_cap10", "K_cap100", "K_cap100_se",
        "K_cap1000", "f_close_1e4", "f_close_1e5", "med_dE_post", "p95_dE_post",
    ]
    with open(os.path.join(args.out_dir, "kernels_suite1.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=s1_fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(s1_rows)

    s2_rows = []
    if args.s2_dir:
        for p in sorted(glob.glob(os.path.join(args.s2_dir, "s2_q*_mu*_j*_v*.csv"))):
            m = re.search(r"s2_q([0-9eE.+-]+)_mu([0-9eE.+-]+)_j([0-9eE.+-]+)_v([0-9eE.+-]+)_rp([0-9eE.+-]+)_([0-9eE.+-]+)_m([01])\.csv$", os.path.basename(p))
            if not m:
                continue
            q, mu3, j0, v_inf = float(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4))
            rp_min, rp_max, rp_mode = float(m.group(5)), float(m.group(6)), int(m.group(7))
            rec = analyze_suite2_file(p, q, mu3, j0, v_inf, rp_min, rp_max, rp_mode)
            if rec:
                s2_rows.append(rec)

        s2_rows.sort(key=lambda r: (r["j0"], r["v_inf"], r["q"], r["mu3"]))
        with open(os.path.join(args.out_dir, "kernels_suite2.json"), "w") as f:
            json.dump(s2_rows, f, indent=2)
        if s2_rows:
            s2_fields = list(s2_rows[0].keys())
            with open(os.path.join(args.out_dir, "kernels_suite2.csv"), "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=s2_fields)
                w.writeheader()
                w.writerows(s2_rows)
    print(f"Wrote {len(s1_rows)} Suite-1 rows and {len(s2_rows)} Suite-2 rows to {args.out_dir}")


if __name__ == "__main__":
    main()
