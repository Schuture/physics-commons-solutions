#!/usr/bin/env python3
"""Build complete final tables, JSON summaries, bootstrap/jackknife CIs,
exact FFT mixed/Casimir/Hamiltonian checks, and figures for PC-002433."""

import glob
import json
import math
import os
import sys
import zlib
import numpy as np
from scipy.special import j0
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sqg_analysis import khm_correction_integrals
from analyze_suite import local_slope, power_law_fit, ess_fit, block_indices


def block_jackknife_se(n, stat_fn, block_len=2):
    if n < 4:
        return float("nan")
    nb = max(3, min(n, n // max(1, block_len)))
    bs = n // nb
    if nb < 3 or bs < 1:
        return float("nan")
    vals = []
    for b in range(nb):
        lo = b * bs
        hi = n if b == nb - 1 else (b + 1) * bs
        keep = np.concatenate([np.arange(0, lo), np.arange(hi, n)])
        v = stat_fn(keep)
        if math.isfinite(v):
            vals.append(v)
    if len(vals) < 3:
        return float("nan")
    v = np.array(vals)
    return float(math.sqrt(((len(v) - 1.0) / len(v)) * np.sum((v - np.mean(v)) ** 2)))


def choose_fit_window(cfg, summ):
    """Objective inertial-range window in physical separation r."""
    N = cfg["N"]
    m = cfg["m_visc"]
    dx = cfg["L"] / N
    if m == 1:
        k_nu = summ["k_nu"]
        l_nu = 2.0 * math.pi / k_nu if (k_nu and math.isfinite(k_nu) and k_nu > 0) else 8 * dx
        r_lo = max(3.5 * dx, 0.7 * l_nu)
        r_hi = min(0.28, 0.14 * (2.0 * math.pi / max(summ["k_I"], 1.0)))
        if r_hi < 2.0 * r_lo:
            r_lo = max(3.0 * dx, 0.5 * l_nu)
            r_hi = min(0.35, 0.20 * (2.0 * math.pi / max(summ["k_I"], 1.0)))
    else:
        # m=4 (or m=2): clean flat-flux window from k ~ 10 to k ~ 0.5*k_diss (approx [1.1*l_diss, 0.20] scaled by N)
        k_d = summ["k_diss_m"]
        l_d = 2.0 * math.pi / k_d if (k_d and math.isfinite(k_d) and k_d > 0) else 4 * dx
        if N == 256:
            r_lo, r_hi = max(3.0 * dx, 0.85 * l_d), 0.22
        elif N == 512:
            r_lo, r_hi = max(3.0 * dx, 1.05 * l_d), 0.18
        else:
            r_lo, r_hi = max(3.0 * dx, 1.25 * l_d), 0.16
    return float(r_lo), float(r_hi)


def analyze_one(run_dir, n_boot=400, seed=2026):
    summ = json.load(open(os.path.join(run_dir, "summary.json")))
    cfg = summ["config"]
    sp = np.load(os.path.join(run_dir, "spec.npz"))
    kh = np.load(os.path.join(run_dir, "khm.npz"))
    sf = np.load(os.path.join(run_dir, "sf.npz"))
    rs = np.load(os.path.join(run_dir, "rss.npz"))
    dg = np.load(os.path.join(run_dir, "diag.npz"))

    r_lo, r_hi = choose_fit_window(cfg, summ)
    r_lo_s, r_hi_s = r_lo * 1.15, r_hi * 0.85
    r_lo_w, r_hi_w = max(2.5 * cfg["L"] / cfg["N"], r_lo * 0.80), r_hi * 1.25

    n_sn = sf["S_up"].shape[0]
    bl = max(1, min(3, n_sn // 6))
    rng = np.random.default_rng(seed + zlib.crc32(summ["name"].encode()) % 10000)
    b_idx = block_indices(n_sn, bl, n_boot, rng)

    def boot_se_ci(fn):
        vals = np.array([fn(idx) for idx in b_idx])
        ok = np.isfinite(vals)
        if np.sum(ok) < 20:
            return float("nan"), [float("nan"), float("nan")]
        v = vals[ok]
        return float(np.std(v, ddof=1)), [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]

    # --- Spectrum & flux ---
    k = sp["k"]
    Ek = np.mean(sp["E_k"], axis=0)
    Pi = np.mean(sp["Pi_k"], axis=0)
    eps_nu = summ["eps_nu_mean"]
    k_lo_sp = 8.0 if cfg["N"] >= 256 else 6.0
    k_hi_sp = min(0.55 * summ["k_diss_m"], cfg["N"] / 5.0)
    if cfg["m_visc"] == 1:
        k_hi_sp = min(0.25 * cfg["N"], max(16.0, 2.5 * summ["k_nu"]))
    spec_slope, spec_res, _ = power_law_fit(k, Ek, k_lo_sp, k_hi_sp)
    km = (k >= max(10.0, k_lo_sp)) & (k <= max(16.0, 0.7 * k_hi_sp))
    pi_plat = float(np.mean(Pi[km]) / eps_nu) if np.any(km) else float("nan")
    ck_med = float(np.median(Ek[km] * (k[km] ** (5.0 / 3.0)) * (eps_nu ** (-2.0 / 3.0)))) if np.any(km) else float("nan")

    # --- Window-halving stationarity ---
    tsd = float(dg["t_spin_done"])
    pm = dg["t"] >= tsd
    Ep = dg["E"][pm]; enp = dg["eps_nu"][pm]; eap = dg["eps_alpha"][pm]
    hp = max(1, len(Ep) // 2)
    wh = {
        "E_h1": float(np.mean(Ep[:hp])), "E_h2": float(np.mean(Ep[hp:])),
        "eps_nu_h1": float(np.mean(enp[:hp])), "eps_nu_h2": float(np.mean(enp[hp:])),
        "phi_h1": float(np.mean(enp[:hp]) / max(np.mean(enp[:hp] + eap[:hp]), 1e-12)),
        "phi_h2": float(np.mean(enp[hp:]) / max(np.mean(enp[hp:] + eap[hp:]), 1e-12)),
    }

    # --- KHM exact closure & Hamiltonian cubic law ---
    rk = kh["r"]
    s3_all = kh["S3_par"]
    s3_m = np.mean(s3_all, axis=0)
    ok_k = np.isfinite(rk) & np.isfinite(s3_m) & (rk > 0)
    D0 = float(np.mean(kh["D0"]))
    ek = cfg["nu"] * D0
    rr_k, CF, CA, CV, S3p = khm_correction_integrals(
        rk, np.mean(kh["Q_r"], axis=0), float(np.mean(kh["Q0"])),
        np.mean(kh["M_r"], axis=0), float(np.mean(kh["M0"])),
        np.mean(kh["D_r"], axis=0), D0, cfg["alpha"], cfg["nu"], ek,
    )
    y_obs = s3_m[ok_k] / (-2.0 * ek * rr_k)
    y_pr = S3p / (-2.0 * ek * rr_k)
    y_per = np.mean(kh["S3_per"], axis=0)[ok_k] / (2.0 * ek * rr_k)
    ik_in = (rr_k >= r_lo) & (rr_k <= r_hi)
    khm_err = float(np.mean(np.abs(y_obs[ik_in] - y_pr[ik_in]))) if np.any(ik_in) else float("nan")
    yag_mean = float(np.mean(y_obs[ik_in])) if np.any(ik_in) else float("nan")
    yag_pr_mean = float(np.mean(y_pr[ik_in])) if np.any(ik_in) else float("nan")
    per_mean = float(np.mean(np.abs(y_per[ik_in]))) if np.any(ik_in) else float("nan")
    ca_slp, _, _ = power_law_fit(rr_k, CA, r_lo, r_hi)
    cf_slp, _, _ = power_law_fit(rr_k, CF, r_lo, r_hi)
    i_10 = int(np.argmin(np.abs(rr_k - 0.10)))
    i_15 = int(np.argmin(np.abs(rr_k - 0.15)))

    # Damping-corrected Hamiltonian cubic law: (S_H(l) + gamma_nu l)/l^3 vs (chi - alpha chi_alpha)/8
    sh_m = np.mean(kh["SH_par"], axis=0)[ok_k]
    gn = summ["gamma_nu_mean"]
    La = np.zeros_like(k); nz = k > 0
    if cfg["damp_type"] == "band":
        La[(k > 0) & (k <= cfg["k_damp"] + 1e-12)] = 1.0
    elif cfg["damp_type"] == "ekman":
        La[nz] = 1.0
    elif cfg["damp_type"] == "hypo":
        La[nz] = 1.0 / (k[nz] ** 2)
    chi_a = float(np.sum(2.0 * Ek * k * La))
    chi_val = summ["exact_chi"]
    if not (isinstance(chi_val, (int, float)) and math.isfinite(chi_val)):
        K0 = float(np.mean(kh["K0"])); Kr = np.mean(kh["K_r"], axis=0)[ok_k]
        m_sm = (rr_k >= 2 * cfg["L"] / cfg["N"]) & (rr_k <= 0.15)
        chi_val = float(np.median(4.0 * (K0 - Kr[m_sm]) / (rr_k[m_sm] ** 2))) if np.any(m_sm) else float("nan")
    sh_bare = chi_val / 8.0 if math.isfinite(chi_val) else float("nan")
    sh_corr = (chi_val - cfg["alpha"] * chi_a) / 8.0 if math.isfinite(chi_val) else float("nan")
    m_sh = (rr_k >= max(0.05, r_lo)) & (rr_k <= min(0.18, r_hi))
    sh_obs_c = float(np.median((sh_m[m_sh] + gn * rr_k[m_sh]) / (rr_k[m_sh] ** 3))) if np.any(m_sh) else float("nan")
    sh_obs_raw = float(np.median(sh_m[m_sh] / (rr_k[m_sh] ** 3))) if np.any(m_sh) else float("nan")

    # --- Exact full-angle FFT mixed (S3, S5, S7), scalar (S2, S4, S6), and Casimir (ce2, ce4) ---
    fft_obs = {}
    has_fft_hi = "S5_par" in kh.files
    if has_fft_hi:
        def _fit_khm(key, lo=r_lo, hi=r_hi):
            arr = kh[key][:, ok_k]
            z = power_law_fit(rr_k, np.mean(arr, axis=0), lo, hi)[0]
            se, ci = boot_se_ci(lambda idx: power_law_fit(rr_k, np.mean(arr[idx], axis=0), lo, hi)[0])
            jk = block_jackknife_se(arr.shape[0], lambda idx: power_law_fit(rr_k, np.mean(arr[idx], axis=0), lo, hi)[0], bl)
            return {"val": z, "se": se, "ci": ci, "jk": jk}

        def _ess_khm(k2, kp, lo=r_lo, hi=r_hi):
            a2 = kh[k2][:, ok_k]; ap = kh[kp][:, ok_k]
            c = ess_fit(np.mean(a2, axis=0), np.mean(ap, axis=0), rr_k, lo, hi)[0]
            se, ci = boot_se_ci(lambda idx: ess_fit(np.mean(a2[idx], axis=0), np.mean(ap[idx], axis=0), rr_k, lo, hi)[0])
            jk = block_jackknife_se(a2.shape[0], lambda idx: ess_fit(np.mean(a2[idx], axis=0), np.mean(ap[idx], axis=0), rr_k, lo, hi)[0], bl)
            return {"val": c, "se": se, "ci": ci, "jk": jk}

        fft_obs = {
            "zeta_3": _fit_khm("S3_par"),
            "zeta_5": _fit_khm("S5_par"),
            "zeta_7": _fit_khm("S7_par"),
            "zeta_2_th": _fit_khm("S2_th"),
            "zeta_4_th": _fit_khm("S4_th_fft"),
            "zeta_6_th": _fit_khm("S6_th_fft"),
            "ce2": _fit_khm("ce2_fft"),
            "ce4": _fit_khm("ce4_fft"),
            "C4_th": _ess_khm("S2_th", "S4_th_fft"),
            "C6_th": _ess_khm("S2_th", "S6_th_fft"),
            "C5_over_C3": {
                "val": power_law_fit(rr_k, np.mean(kh["S5_par"][:, ok_k], axis=0), r_lo, r_hi)[0]
                       / power_law_fit(rr_k, np.mean(kh["S3_par"][:, ok_k], axis=0), r_lo, r_hi)[0]
            },
            "delta2_anom": (power_law_fit(rr_k, np.mean(kh["S5_par"][:, ok_k], axis=0), r_lo, r_hi)[0] - 1.0)
                           - power_law_fit(rr_k, np.mean(kh["S2_th"][:, ok_k], axis=0), r_lo, r_hi)[0],
            "z5_narrow": power_law_fit(rr_k, np.mean(kh["S5_par"][:, ok_k], axis=0), r_lo_s, r_hi_s)[0],
            "z5_wide": power_law_fit(rr_k, np.mean(kh["S5_par"][:, ok_k], axis=0), r_lo_w, r_hi_w)[0],
        }
        # Exact Casimir dissipation-to-S5 ratio in inertial range: S5_par / (-12 * r * ce2)
        s5m = np.mean(kh["S5_par"][:, ok_k], axis=0); ce2m = np.mean(kh["ce2_fft"][:, ok_k], axis=0)
        # Note ce2 uses nu_m |Lambda^m theta|^2 (for m=1 exact prefactor 12 = 2*q*(2q-1) with q=2 -> 4*2*3=24 -> div(F)= -24 ce2 -> S5 = -12 r ce2)
        fft_obs["casimir_q2_ratio_mid"] = float(np.median(s5m[ik_in] / (-12.0 * rr_k[ik_in] * ce2m[ik_in]))) if np.any(ik_in) else float("nan")

    # --- Multi-direction SF ESS, single-field local-slope drift, skewness, anisotropy ---
    r_sf = sf["r"]
    p_list = sf["p_list"]
    def pidx(p): return int(np.where(p_list == p)[0][0])
    i2 = pidx(2); i3 = pidx(3)
    m_in = (r_sf >= r_lo) & (r_sf <= r_hi)

    ess = {}
    for field, key in [("up", "S_up"), ("ut", "S_ut"), ("th", "S_th")]:
        arr = sf[key]
        am = np.mean(arr, axis=0)
        for p in [3, 4, 5, 6, 7]:
            pi = pidx(p)
            c = ess_fit(am[:, i2], am[:, pi], r_sf, r_lo, r_hi)[0]
            c_s = ess_fit(am[:, i2], am[:, pi], r_sf, r_lo_s, r_hi_s)[0]
            c_w = ess_fit(am[:, i2], am[:, pi], r_sf, r_lo_w, r_hi_w)[0]
            se, ci = boot_se_ci(lambda idx, arr=arr, pi=pi: ess_fit(np.mean(arr[idx, :, i2], axis=0), np.mean(arr[idx, :, pi], axis=0), r_sf, r_lo, r_hi)[0])
            jk = block_jackknife_se(n_sn, lambda idx, arr=arr, pi=pi: ess_fit(np.mean(arr[idx, :, i2], axis=0), np.mean(arr[idx, :, pi], axis=0), r_sf, r_lo, r_hi)[0], bl)
            # Local ESS slope spread
            _, slp = local_slope(r_sf, am[:, pi])
            _, sl2 = local_slope(r_sf, am[:, i2])
            ok_s = m_in & np.isfinite(slp) & np.isfinite(sl2) & (np.abs(sl2) > 0.05)
            c_std = float(np.std(slp[ok_s] / sl2[ok_s])) if np.any(ok_s) else float("nan")
            ess[f"C{p}_{field}"] = {"val": c, "se": se, "ci": ci, "jk": jk, "narrow": c_s, "wide": c_w, "local_std": c_std}

    # Single-field local slope drift (tests Valade "no plateau")
    sf_slopes = {}
    for field, key in [("th", "S_th"), ("up", "S_up"), ("ut", "S_ut")]:
        am = np.mean(sf[key], axis=0)
        z2, _, _ = power_law_fit(r_sf, am[:, i2], r_lo, r_hi)
        _, sl2 = local_slope(r_sf, am[:, i2])
        ok2 = m_in & np.isfinite(sl2)
        sf_slopes[f"z2_{field}"] = z2
        sf_slopes[f"z2_{field}_std"] = float(np.std(sl2[ok2])) if np.any(ok2) else float("nan")
        sf_slopes[f"z2_{field}_drift"] = float(sl2[ok2][-1] - sl2[ok2][0]) if np.sum(ok2) >= 2 else float("nan")
    # Also WG p=3 local slope std
    wg_m = np.mean(sf["S_wg"], axis=0)
    _, sl_wg3 = local_slope(r_sf, wg_m[:, i3])
    okw = m_in & np.isfinite(sl_wg3)
    sf_slopes["z3_wg_std"] = float(np.std(sl_wg3[okw])) if np.any(okw) else float("nan")
    sf_slopes["z3_wg_drift"] = float(sl_wg3[okw][-1] - sl_wg3[okw][0]) if np.sum(okw) >= 2 else float("nan")

    # Scale-dependent C4 (deep vs near-forcing!)
    r_deep_lo, r_deep_hi = max(3.0 * cfg["L"] / cfg["N"], 0.025), 0.10
    r_near_lo, r_near_hi = 0.12, 0.30
    scale_dep = {}
    for field, key in [("up", "S_up"), ("ut", "S_ut"), ("th", "S_th")]:
        am = np.mean(sf[key], axis=0)
        scale_dep[f"C4_{field}_deep"] = ess_fit(am[:, i2], am[:, pidx(4)], r_sf, r_deep_lo, r_deep_hi)[0]
        scale_dep[f"C4_{field}_near"] = ess_fit(am[:, i2], am[:, pidx(4)], r_sf, r_near_lo, r_near_hi)[0]

    # Skewness & anisotropy
    su_m = np.mean(sf["S_up"], axis=0); st_m = np.mean(sf["S_th"], axis=0); sut_m = np.mean(sf["S_ut"], axis=0)
    sk_u = float(np.mean(np.mean(sf["S3_up"], axis=0)[m_in] / (su_m[m_in, i2] ** 1.5))) if np.any(m_in) else float("nan")
    sk_t = float(np.mean(np.mean(sf["S3_th"], axis=0)[m_in] / (st_m[m_in, i2] ** 1.5))) if np.any(m_in) else float("nan")
    sk_ut = float(np.mean(np.mean(sf["S3_ut"], axis=0)[m_in] / (sut_m[m_in, i2] ** 1.5))) if np.any(m_in) else float("nan")
    # Bootstrap SE for sk_t and sk_u
    sk_u_se, _ = boot_se_ci(lambda idx: float(np.mean(np.mean(sf["S3_up"][idx], axis=0)[m_in] / (np.mean(sf["S_up"][idx, :, i2], axis=0)[m_in] ** 1.5))))
    sk_t_se, _ = boot_se_ci(lambda idx: float(np.mean(np.mean(sf["S3_th"][idx], axis=0)[m_in] / (np.mean(sf["S_th"][idx, :, i2], axis=0)[m_in] ** 1.5))))

    s2x = np.mean(sf["S2_th_x"], axis=0); s2y = np.mean(sf["S2_th_y"], axis=0)
    ok_a_d = (r_sf >= r_lo) & (r_sf <= min(0.12, r_hi)) & np.isfinite(s2x) & np.isfinite(s2y) & (s2y > 0)
    ok_a_n = (r_sf >= 0.15) & (r_sf <= 0.40) & np.isfinite(s2x) & np.isfinite(s2y) & (s2y > 0)
    aniso_deep = float(np.mean(s2x[ok_a_d] / s2y[ok_a_d])) if np.any(ok_a_d) else float("nan")
    aniso_near = float(np.mean(s2x[ok_a_n] / s2y[ok_a_n])) if np.any(ok_a_n) else float("nan")

    # Refined similarity (log-normal mu_62)
    ell = rs["ell"]; lmm = np.mean(rs["log_mean"], axis=0); lvm = np.mean(rs["log_var"], axis=0)
    rm = (ell >= r_lo) & (ell <= r_hi)
    mu_rm = mu_rv = float("nan")
    if np.sum(rm) >= 3:
        ll = np.log(ell[rm]); A = np.vstack([np.ones_like(ll), ll]).T
        mu_rm = float(np.linalg.lstsq(A, lmm[rm], rcond=None)[0][1])
        mu_rv = float(-0.5 * np.linalg.lstsq(A, lvm[rm], rcond=None)[0][1])
    # Fit mu_62 to C_p^{u_par} (p=2..7) using log-normal ratio formula C_p = [p/3 + mu*(p/3)(1-p/3)] / [2/3 + mu*(2/9)]
    ps = np.array([2, 3, 4, 5, 6, 7], dtype=np.float64)
    c_obs = np.array([1.0] + [ess[f"C{int(p)}_up"]["val"] for p in [3, 4, 5, 6, 7]])
    mu_grid = np.linspace(0.0, 0.40, 801)
    errs = []
    for mu in mu_grid:
        zp = ps / 3.0 + mu * (ps / 3.0) * (1.0 - ps / 3.0)
        cp = zp / zp[0]
        errs.append(float(np.mean((c_obs - cp) ** 2)))
    mu_ess_up = float(mu_grid[int(np.argmin(errs))])

    return {
        "name": summ["name"],
        "N": cfg["N"],
        "m_visc": cfg["m_visc"],
        "nu": cfg["nu"],
        "forcing": cfg["forcing"],
        "damp_type": cfg["damp_type"],
        "alpha": cfg["alpha"],
        "dtype": cfg["dtype"],
        "cfl_max": cfg["cfl_max"],
        "n_snaps": n_sn,
        "block_len": bl,
        "T_prod_over_tau_I": summ["T_prod_over_tau_I"],
        "E_mean": summ["E_mean"],
        "H_mean": summ["H_mean"],
        "I_inj_mean": summ["I_inj_mean"],
        "eps_nu_mean": eps_nu,
        "eps_alpha_mean": summ["eps_alpha_mean"],
        "phi_nu": summ["phi_nu"],
        "budget_err_rel": summ["budget_err_rel"],
        "k_I": summ["k_I"],
        "k_alpha": summ["k_alpha"],
        "k_nu": summ["k_nu"],
        "k_diss_m": summ["k_diss_m"],
        "k_max_over_k_diss": summ["k_max_over_k_diss"],
        "k_peak_D": summ["k_peak_D"],
        "Re_I": summ["Re_I"],
        "th_skew_1pt": summ["th_skew_mean"],
        "th_flat_1pt": summ["th_flat_mean"],
        "r_fit": [r_lo, r_hi],
        "r_decades": math.log10(r_hi / r_lo) if r_hi > r_lo else 0.0,
        "spec_fit": [k_lo_sp, k_hi_sp],
        "spec_slope": spec_slope,
        "pi_plateau": pi_plat,
        "C_K_med": ck_med,
        "window_halving": wh,
        "yag_mean": yag_mean,
        "yag_pred_mean": yag_pr_mean,
        "khm_err": khm_err,
        "s3_per_over_par": per_mean,
        "yag_r010_obs": float(y_obs[i_10]),
        "yag_r010_pred": float(y_pr[i_10]),
        "yag_r015_obs": float(y_obs[i_15]),
        "yag_r015_pred": float(y_pr[i_15]),
        "CA_slope": ca_slp,
        "CF_slope": cf_slp,
        "SH_bare_chi8": sh_bare,
        "SH_corr_chi8": sh_corr,
        "SH_obs_sub_gn": sh_obs_c,
        "SH_obs_raw": sh_obs_raw,
        "gamma_nu": gn,
        "fft_obs": fft_obs,
        "ess": ess,
        "sf_slopes": sf_slopes,
        "scale_dep": scale_dep,
        "sk_u": sk_u, "sk_u_se": sk_u_se,
        "sk_t": sk_t, "sk_t_se": sk_t_se,
        "sk_ut": sk_ut,
        "aniso_deep": aniso_deep,
        "aniso_near": aniso_near,
        "mu_ess_up": mu_ess_up,
        "mu_rss_mean": mu_rm,
        "mu_rss_var": mu_rv,
    }


def make_figs(run_map, runs, fig_dir):
    os.makedirs(fig_dir, exist_ok=True)
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: N=512 spectra, flux plateau, and exact KHM closure across forcing & damping
    r512 = [r for r in runs if r["N"] == 512 and r["m_visc"] == 4]
    if r512:
        fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
        ax = axes[0, 0]
        for r in r512:
            sp = np.load(os.path.join(run_map[r["name"]], "spec.npz"))
            k = sp["k"]; Ek = np.mean(sp["E_k"], axis=0); eps = r["eps_nu_mean"]
            ok = (k >= 1) & (k <= 170)
            ax.loglog(k[ok], Ek[ok] * (k[ok] ** (5.0 / 3.0)) * (eps ** (-2.0 / 3.0)), label=r["name"])
        ax.axhline(5.05, color="k", ls="--", lw=1, label=r"Valadão 2025 $C_K=5.05$")
        ax.set_xlabel(r"$k$"); ax.set_ylabel(r"$E(k)k^{5/3}\varepsilon_\nu^{-2/3}$")
        ax.set_ylim(0.3, 40); ax.set_title("Compensated Spectra ($N=512$, $m=4$)"); ax.legend(fontsize=6.5, ncol=2)

        ax = axes[0, 1]
        for r in r512:
            sp = np.load(os.path.join(run_map[r["name"]], "spec.npz"))
            k = sp["k"]; Pi = np.mean(sp["Pi_k"], axis=0); eps = r["eps_nu_mean"]
            ok = (k >= 1) & (k <= 170)
            ax.semilogx(k[ok], Pi[ok] / eps, label=r["name"])
        ax.axhline(1.0, color="k", ls="--", lw=0.8)
        ax.set_ylim(-0.5, 2.0); ax.set_xlabel(r"$k$"); ax.set_ylabel(r"$\Pi(k)/\varepsilon_\nu$")
        ax.set_title("Spectral SPE Flux ($N=512$, $m=4$)"); ax.legend(fontsize=6.5, ncol=2)

        ax = axes[1, 0]
        show_khm = [r for r in r512 if r["name"] in ("W512_m4_b01", "N512_m4_b01", "K512_m4_b01", "NG512_m4_b01", "W512_m4_ek008", "W512_m4_hy050")]
        for r in show_khm:
            kh = np.load(os.path.join(run_map[r["name"]], "khm.npz"))
            rk = kh["r"]; s3 = np.mean(kh["S3_par"], axis=0); D0 = float(np.mean(kh["D0"])); ek = r["nu"] * D0
            rr, CF, CA, CV, S3p = khm_correction_integrals(
                rk, np.mean(kh["Q_r"], axis=0), float(np.mean(kh["Q0"])),
                np.mean(kh["M_r"], axis=0), float(np.mean(kh["M0"])),
                np.mean(kh["D_r"], axis=0), D0, r["alpha"], r["nu"], ek,
            )
            ok = np.isfinite(rk) & np.isfinite(s3) & (rk > 0)
            ln, = ax.semilogx(rr, s3[ok] / (-2.0 * ek * rr), label=r["name"])
            ax.semilogx(rr, S3p / (-2.0 * ek * rr), ls="--", color=ln.get_color(), alpha=0.65)
        ax.axhline(1.0, color="k", ls=":", lw=0.8)
        ax.set_xlim(0.015, 0.8); ax.set_ylim(-0.2, 1.5)
        ax.set_xlabel(r"$\ell$"); ax.set_ylabel(r"$S_3^\parallel(\ell)/(-2\varepsilon_\nu\ell)$")
        ax.set_title("Yaglom Law & Exact KHM (dashed)"); ax.legend(fontsize=6.5)

        ax = axes[1, 1]
        for r in show_khm:
            kh = np.load(os.path.join(run_map[r["name"]], "khm.npz"))
            rk = kh["r"]; D0 = float(np.mean(kh["D0"])); ek = r["nu"] * D0
            rr, CF, CA, CV, _ = khm_correction_integrals(
                rk, np.mean(kh["Q_r"], axis=0), float(np.mean(kh["Q0"])),
                np.mean(kh["M_r"], axis=0), float(np.mean(kh["M0"])),
                np.mean(kh["D_r"], axis=0), D0, r["alpha"], r["nu"], ek,
            )
            ok = (rr >= 0.02) & (rr <= 0.5) & (CA > 1e-4)
            ax.loglog(rr[ok], CA[ok], label=f"{r['name']} (slp={r['CA_slope']:.2f})")
        rl = np.geomspace(0.04, 0.35, 20)
        ax.loglog(rl, 2.0 * rl ** 2, "k--", lw=1, label=r"$\propto \ell^2$ (band/hypo)")
        ax.loglog(rl, 1.5 * rl ** 0.85, "k:", lw=1, label=r"$\propto \ell^{0.85}$ (Ekman)")
        ax.set_xlabel(r"$\ell$"); ax.set_ylabel(r"$\mathfrak{C}_\alpha^+(\ell)$")
        ax.set_title(r"Damping Correction $\mathfrak{C}_\alpha^+(\ell)$ Scaling"); ax.legend(fontsize=6.5)

        fig.tight_layout()
        fig.savefig(os.path.join(fig_dir, "fig1_spectra_khm.png"), dpi=160)
        plt.close(fig)

    # Fig 2: ESS exponents C_p^{u_par}, C_p^{theta} and exact FFT mixed exponents across forcings & resolutions
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3))
    ps = np.array([2, 3, 4, 5, 6, 7])
    pd = np.linspace(2, 7, 50)
    z_ln = pd / 3.0 + 0.16 * (pd / 3.0) * (1 - pd / 3.0)
    z2_ln = 2.0 / 3.0 + 0.16 * (2.0 / 9.0)

    sel = [r for r in runs if (r["N"] == 512 and r["m_visc"] == 4) or (r["N"] == 1024 and r["m_visc"] == 4) or r["name"] == "C256_m4_b01"]
    ax = axes[0]
    for r in sel:
        y = [1.0] + [r["ess"][f"C{p}_up"]["val"] for p in [3, 4, 5, 6, 7]]
        ye = [0.0] + [r["ess"][f"C{p}_up"]["se"] for p in [3, 4, 5, 6, 7]]
        ls = "--" if r["N"] == 1024 else (":" if r["name"] == "C256_m4_b01" else "-")
        ax.errorbar(ps, y, yerr=ye, marker="o", ms=3, ls=ls, capsize=2, label=r["name"])
    ax.plot(pd, pd / 2.0, "k--", lw=0.9, label="K41 p/2")
    ax.plot(pd, z_ln / z2_ln, "r:", lw=1.3, label="Valade LN(0.16)")
    ax.set_xlabel("Order $p$"); ax.set_ylabel(r"$C_p^{u_\parallel} = \zeta_p^{u_\parallel}/\zeta_2^{u_\parallel}$")
    ax.set_title("Velocity ESS Exponents"); ax.legend(fontsize=6)

    ax = axes[1]
    for r in sel:
        y = [1.0] + [r["ess"][f"C{p}_th"]["val"] for p in [3, 4, 5, 6, 7]]
        ye = [0.0] + [r["ess"][f"C{p}_th"]["se"] for p in [3, 4, 5, 6, 7]]
        ls = "--" if r["N"] == 1024 else (":" if r["name"] == "C256_m4_b01" else "-")
        ax.errorbar(ps, y, yerr=ye, marker="s", ms=3, ls=ls, capsize=2, label=r["name"])
    ax.plot(pd, pd / 2.0, "k--", lw=0.9, label="K41 p/2")
    ax.plot(pd, z_ln / z2_ln, "r:", lw=1.3, label="Valade LN(0.16)")
    ax.set_xlabel("Order $p$"); ax.set_ylabel(r"$C_p^\theta = \zeta_p^\theta/\zeta_2^\theta$")
    ax.set_title("Scalar ESS Exponents"); ax.legend(fontsize=6)

    ax = axes[2]
    # Scale-dependent C_4^th(l) and C_4^{u_par}(l) showing K forcing crossover vs W/N vs C condensation!
    show_c = [r for r in runs if r["name"] in ("W512_m4_b01", "N512_m4_b01", "K512_m4_b01", "NG512_m4_b01", "C256_m4_b01", "W1024_m4_b01")]
    for r in show_c:
        sf = np.load(os.path.join(run_map[r["name"]], "sf.npz"))
        rf = sf["r"]; pl = sf["p_list"]; i2 = int(np.where(pl == 2)[0][0]); i4 = int(np.where(pl == 4)[0][0])
        st = np.mean(sf["S_th"], axis=0)
        _, s2 = local_slope(rf, st[:, i2]); _, s4 = local_slope(rf, st[:, i4])
        ok = (rf >= 0.02) & (rf <= 0.45) & np.isfinite(s2) & np.isfinite(s4) & (s2 > 0.05)
        ax.semilogx(rf[ok], s4[ok] / s2[ok], label=r["name"])
    ax.axhline(2.0, color="k", ls="--", lw=0.8, label="K41 / smooth (2.0)")
    ax.axhline(1.80, color="r", ls=":", lw=1.0, label="Valade LN (1.80)")
    ax.set_ylim(1.2, 2.3); ax.set_xlabel(r"$\ell$"); ax.set_ylabel(r"Local $C_4^\theta(\ell) = \zeta_4^\theta(\ell)/\zeta_2^\theta(\ell)$")
    ax.set_title(r"Scale-Dependent $C_4^\theta(\ell)$ Crossover"); ax.legend(fontsize=6.5)

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_exponents_ess.png"), dpi=160)
    plt.close(fig)

    # Fig 3: C256 coherent vortex runaway vs W256 stationary + Resolution convergence + Hamiltonian cubic law
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    ax = axes[0]
    for nm, lbl in [("W256_m4_b01", "W (white Gauss)"), ("N256_m4_b01", "N (narrow white)"), ("K256_m4_b01", "K (steady Kolm.)"), ("NG256_m4_b01", "NG (skew OU)"), ("C256_m4_b01", "C (const-power fbk)")]:
        if nm in run_map:
            dg = np.load(os.path.join(run_map[nm], "diag.npz"))
            ax.plot(dg["t"], dg["th_flat"], label=lbl)
    ax.set_xlabel("Time $t$"); ax.set_ylabel(r"Scalar flatness $\langle\theta^4\rangle/\langle\theta^2\rangle^2$")
    ax.set_title("Stationarity vs Feedback Runaway ($N=256$)"); ax.legend(fontsize=6.5)

    ax = axes[1]
    groups = {}
    for r in runs:
        if r["m_visc"] == 4 and r["damp_type"] == "band" and abs(r["alpha"] - 0.1) < 1e-6:
            groups.setdefault(r["forcing"], []).append(r)
    for F, rlist in sorted(groups.items()):
        rl = sorted(rlist, key=lambda x: x["N"])
        ax.errorbar([x["N"] for x in rl], [x["ess"]["C4_up"]["val"] for x in rl],
                    yerr=[x["ess"]["C4_up"]["se"] for x in rl], marker="o", capsize=3, label=f"F={F}")
    ax.set_xscale("log", base=2); ax.set_xticks([256, 512, 1024]); ax.set_xticklabels(["256", "512", "1024"])
    ax.axhline(2.0, color="k", ls="--", lw=0.8, label="K41 (2.0)")
    ax.axhline(1.80, color="r", ls=":", lw=1.0, label="LN(0.16) (1.80)")
    ax.set_ylim(1.6, 2.05); ax.set_xlabel("Grid resolution $N$"); ax.set_ylabel(r"$C_4^{u_\parallel}$")
    ax.set_title("Resolution Convergence ($256^2 \\to 1024^2$)"); ax.legend(fontsize=6.5)

    ax = axes[2]
    h_runs = [r for r in runs if r["forcing"] == "W" and r["m_visc"] == 4 and r["N"] in (256, 512) and math.isfinite(r["SH_corr_chi8"]) and math.isfinite(r["SH_obs_sub_gn"]) and r["damp_type"] in ("band", "hypo")]
    if h_runs:
        xs = [r["SH_corr_chi8"] for r in h_runs]; ys = [r["SH_obs_sub_gn"] for r in h_runs]
        xb = [r["SH_bare_chi8"] for r in h_runs]
        ax.scatter(xs, ys, s=45, label=r"Damping-corrected $(\chi-\alpha\chi_\alpha)/8$")
        ax.scatter(xb, ys, s=35, marker="x", label=r"Bare LLW2026 $\chi/8$")
        for r, x, y in zip(h_runs, xs, ys):
            ax.annotate(r["name"].replace("_m4_", " "), (x, y), fontsize=6, xytext=(3, 2), textcoords="offset points")
        lo = min(min(xs), min(ys), 0.0) - 0.02; hi = max(max(xb), max(ys)) + 0.03
        ax.plot([lo, hi], [lo, hi], "k--", lw=0.9, label="1:1 exact")
        ax.set_xlabel(r"Predicted coeff. of $\ell^3$"); ax.set_ylabel(r"DNS $(S_H(\ell)+\gamma_\nu\ell)/\ell^3$")
        ax.set_title("Hamiltonian Cubic Law (band & hypo)"); ax.legend(fontsize=6.5)

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_damping_hamiltonian_casimir.png"), dpi=160)
    plt.close(fig)


def main():
    roots = [r for r in [".tmp/PC-002433/wave1", ".tmp/PC-002433/wave2a", ".tmp/PC-002433/wave2b", ".tmp/PC-002433/wave3"] if os.path.isdir(r)]
    run_map = {}
    for rt in roots:
        for sd in sorted(glob.glob(os.path.join(rt, "*"))):
            if os.path.exists(os.path.join(sd, "summary.json")):
                nm = json.load(open(os.path.join(sd, "summary.json")))["name"]
                run_map[nm] = sd

    runs = [analyze_one(run_map[nm]) for nm in sorted(run_map.keys())]
    runs.sort(key=lambda r: (r["N"], -r["m_visc"], r["forcing"], r["damp_type"], r["alpha"], r["name"]))

    # Pairwise z-tests against W512_m4_b01 (and W256_m4_b01)
    def pw(ref_name):
        ref = next((r for r in runs if r["name"] == ref_name), None)
        if not ref:
            return []
        out = []
        for r in runs:
            if r["name"] == ref_name:
                continue
            row = {"name": r["name"], "diffs": {}}
            for key in ["C4_up", "C6_up", "C4_ut", "C4_th", "C6_th"]:
                d = r["ess"][key]["val"] - ref["ess"][key]["val"]
                se = math.sqrt(r["ess"][key]["se"] ** 2 + ref["ess"][key]["se"] ** 2)
                row["diffs"][key] = {"diff": d, "se": se, "z": d / se if se > 0 else float("nan")}
            out.append(row)
        return out

    out_dir = "submission/PC-002433"
    os.makedirs(out_dir, exist_ok=True)
    payload = {
        "n_runs": len(runs),
        "runs": runs,
        "pairwise_vs_W512_m4_b01": pw("W512_m4_b01"),
        "pairwise_vs_W256_m4_b01": pw("W256_m4_b01"),
    }
    with open(os.path.join(out_dir, "final_results.json"), "w") as f:
        json.dump(payload, f, indent=2)

    make_figs(run_map, runs, os.path.join(out_dir, "figures"))

    # Print compact tables
    print(f"=== FINAL SUMMARY ({len(runs)} runs) ===")
    print(f"{'name':16s} {'N':>4s} {'m':>1s} {'F':>2s} {'dmp':>5s} {'a':>4s} {'phi':>5s} {'budg':>6s} {'knu':>5s} {'T/tI':>5s} {'Ek':>5s} {'Pi/e':>5s} {'CK':>4s} {'Yag':>5s} {'Kerr':>5s} {'CA':>4s} {'C4u':>9s} {'C6u':>9s} {'C4t':>9s} {'C6t':>9s} {'sk_u':>5s} {'sk_t':>5s} {'fl1':>5s}")
    for r in runs:
        e = r["ess"]
        print(
            f"{r['name']:16s} {r['N']:4d} {r['m_visc']:1d} {r['forcing']:>2s} {r['damp_type']:>5s} {r['alpha']:4.2f} "
            f"{r['phi_nu']:5.3f} {r['budget_err_rel']:+6.3f} {r['k_nu']:5.1f} {r['T_prod_over_tau_I']:5.1f} "
            f"{r['spec_slope']:5.2f} {r['pi_plateau']:5.2f} {r['C_K_med']:4.2f} {r['yag_mean']:5.2f} {r['khm_err']:5.3f} {r['CA_slope']:4.2f} "
            f"{e['C4_up']['val']:.2f}±{e['C4_up']['se']:.2f} {e['C6_up']['val']:.2f}±{e['C6_up']['se']:.2f} "
            f"{e['C4_th']['val']:.2f}±{e['C4_th']['se']:.2f} {e['C6_th']['val']:.2f}±{e['C6_th']['se']:.2f} "
            f"{r['sk_u']:+5.2f} {r['sk_t']:+5.2f} {r['th_flat_1pt']:5.2f}"
        )

    print("\n=== EXACT FULL-ANGLE FFT MIXED & CASIMIR EXPONENTS ===")
    for r in runs:
        if r["fft_obs"]:
            fo = r["fft_obs"]
            print(
                f"{r['name']:16s} z3={fo['zeta_3']['val']:.2f}±{fo['zeta_3']['se']:.2f} "
                f"z5={fo['zeta_5']['val']:.2f}±{fo['zeta_5']['se']:.2f} "
                f"z7={fo['zeta_7']['val']:.2f}±{fo['zeta_7']['se']:.2f} "
                f"z2th={fo['zeta_2_th']['val']:.2f} ce2={fo['ce2']['val']:.2f}±{fo['ce2']['se']:.2f} "
                f"d2={fo['delta2_anom']:+.2f} C4th={fo['C4_th']['val']:.2f}±{fo['C4_th']['se']:.2f} "
                f"C6th={fo['C6_th']['val']:.2f}±{fo['C6_th']['se']:.2f} "
                f"SH_obs/bare/corr={r['SH_obs_sub_gn']:+.3f}/{r['SH_bare_chi8']:+.3f}/{r['SH_corr_chi8']:+.3f}"
            )


if __name__ == "__main__":
    main()
