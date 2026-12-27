#!/usr/bin/env python3
"""
Pillar 1 & Pillar 2 statistical analysis for PC-002784:
  1. Donato+2004 (25 galaxies, 14 SPARC overlap) step-by-step audit
  2. Parodi (2018/2021) T>=8 late-type/dwarf reconciliation
  3. Uniform SPARC fits across profiles (Burkert, pISO, NFW, DC14, coreNFW)
     & Upsilon/distance prescriptions + Li+2020 cross-audit
  4. coreNFW prior-anchoring bias test (R_D-independent log rc vs eta * R_eff)
  5. Exact bivariate correlated-error hierarchical MLE (Kelly-style) with
     distance-covariance & fitting-error variance budget decomposition,
     plus high-precision (TRGB/Ceph/UMa/SN) vs Hubble-flow split & angular ratio test
  6. Left/right-censored Tobit regression (accounting for rc > R_last & rc < R_min)
  7. Partial correlations at fixed (V_flat, M_*, M_bar, R_last, SB_disk) with bootstrap CIs
  8. Mass-bin & HSB/LSB stratified analysis (specifically testing massive spirals & LSBs)

Saves summary JSON and CSV tables to submission/PC-002784/results/.
"""
import os
import json
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize
from scipy.special import ndtr, log_ndtr

import halo_models as hm


def ols_summary(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    n = len(x)
    if n < 5:
        return dict(N=int(n), r=np.nan, p_r=np.nan, rho=np.nan, p_rho=np.nan,
                    slope=np.nan, se_slope=np.nan, intercept=np.nan, se_int=np.nan, rms=np.nan)
    res = stats.linregress(x, y)
    rho, p_rho = stats.spearmanr(x, y)
    resid = y - (res.slope * x + res.intercept)
    rms = float(np.sqrt(np.mean(resid ** 2)))
    return dict(
        N=int(n),
        r=float(res.rvalue),
        p_r=float(res.pvalue),
        rho=float(rho),
        p_rho=float(p_rho),
        slope=float(res.slope),
        se_slope=float(res.stderr),
        intercept=float(res.intercept),
        se_int=float(res.intercept_stderr),
        rms=rms,
    )


def bivariate_kelly_mle(x, y, sx_phot, sy_fit, s_logD, n_boot=400, seed=42):
    """
    Exact bivariate correlated measurement-error hierarchical linear regression:
      x_true ~ N(mu_x, tau_x^2)
      y_true | x_true ~ N(alpha + beta * x_true, sigma_int^2)
      Sigma_i = [[sx_phot^2 + s_logD_i^2,  s_logD_i^2],
                 [s_logD_i^2,              sy_fit_i^2 + s_logD_i^2]]
    Returns MLE estimates, bootstrap 1-sigma CIs, and exact variance-covariance budget.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    sy = np.asarray(sy_fit, dtype=float)
    sD = np.asarray(s_logD, dtype=float)
    sx2_p = np.full_like(x, float(sx_phot) ** 2)
    sD2 = sD ** 2
    sy2_f = sy ** 2

    def _fit_once(xv, yv, sx2p, sy2f, sd2):
        def nll(theta):
            alpha, beta, log_sig, mux, log_tau = theta
            sig2 = np.exp(2.0 * log_sig)
            tau2 = np.exp(2.0 * log_tau)
            c11 = tau2 + sx2p + sd2
            c22 = (beta ** 2) * tau2 + sig2 + sy2f + sd2
            c12 = beta * tau2 + sd2
            det = c11 * c22 - c12 ** 2
            if np.any(det <= 1e-18):
                return 1e30
            dx = xv - mux
            dy = yv - (alpha + beta * mux)
            quad = (c22 * dx**2 - 2.0 * c12 * dx * dy + c11 * dy**2) / det
            return 0.5 * float(np.sum(np.log(det) + quad))

        # Initial guess from OLS
        sl, ic = np.polyfit(xv, yv, 1)
        rms0 = max(np.std(yv - (sl * xv + ic)), 0.05)
        tau0 = max(np.std(xv), 0.1)
        x0 = [ic, sl, np.log(rms0), np.mean(xv), np.log(tau0)]
        bnds = [(-3.0, 3.0), (-2.0, 3.0), (np.log(1e-3), np.log(2.0)), (-2.0, 2.0), (np.log(0.05), np.log(2.0))]
        res = minimize(nll, x0, method="L-BFGS-B", bounds=bnds)
        alpha, beta, log_sig, mux, log_tau = res.x
        sig_int = float(np.exp(log_sig))
        tau_x = float(np.exp(log_tau))
        r_int = float((beta * tau_x) / np.sqrt((beta * tau_x)**2 + sig_int**2))
        return alpha, beta, sig_int, mux, tau_x, r_int

    alpha, beta, sig_int, mux, tau_x, r_int = _fit_once(x, y, sx2_p, sy2_f, sD2)

    # Bootstrap CIs
    rng = np.random.default_rng(seed)
    n = len(x)
    boots = []
    for _ in range(n_boot):
        ii = rng.integers(0, n, size=n)
        try:
            boots.append(_fit_once(x[ii], y[ii], sx2_p[ii], sy2_f[ii], sD2[ii]))
        except Exception:
            pass
    boots = np.array(boots)

    # Exact variance-covariance budget
    cov_tot = float(np.cov(x, y, ddof=0)[0, 1])
    var_y_tot = float(np.var(y, ddof=0))
    var_x_tot = float(np.var(x, ddof=0))
    mean_sD2 = float(np.mean(sD2))
    mean_sy2 = float(np.mean(sy2_f))
    mean_sx2p = float(np.mean(sx2_p))
    cov_int = float(beta * tau_x**2)
    var_y_signal = float((beta * tau_x)**2)
    var_y_int_scat = float(sig_int**2)

    return dict(
        N=int(n),
        alpha_int=float(alpha),
        se_alpha=float(np.std(boots[:, 0])),
        beta_int=float(beta),
        se_beta=float(np.std(boots[:, 1])),
        sigma_int=float(sig_int),
        se_sigma_int=float(np.std(boots[:, 2])),
        tau_x=float(tau_x),
        r_int=float(r_int),
        se_r_int=float(np.std(boots[:, 5])),
        # Variance-covariance decomposition
        cov_obs=cov_tot,
        cov_intrinsic=cov_int,
        cov_dist_err=mean_sD2,
        frac_cov_dist=float(mean_sD2 / max(cov_tot, 1e-12)),
        var_y_obs=var_y_tot,
        var_y_signal=var_y_signal,
        var_y_int_scat=var_y_int_scat,
        var_y_fit_err=mean_sy2,
        var_y_dist_err=mean_sD2,
        frac_vary_signal=float(var_y_signal / max(var_y_tot, 1e-12)),
        frac_vary_int_scat=float(var_y_int_scat / max(var_y_tot, 1e-12)),
        frac_vary_fit_err=float(mean_sy2 / max(var_y_tot, 1e-12)),
        frac_vary_dist_err=float(mean_sD2 / max(var_y_tot, 1e-12)),
        var_x_obs=var_x_tot,
        var_x_phot_err=mean_sx2p,
    )


def tobit_censored_regression(x, y, sy_fit, y_lo_bound, y_hi_bound, cens_lo, cens_hi,
                              n_boot=300, seed=42):
    """
    Left/right-censored Tobit regression accounting for galaxies whose core radius
    lies outside the observational radial window (rc < R_min left-censored;
    rc > R_last or hitting upper grid bound right-censored).
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    sy = np.asarray(sy_fit, dtype=float)
    ylo = np.asarray(y_lo_bound, dtype=float)
    yhi = np.asarray(y_hi_bound, dtype=float)
    clo = np.asarray(cens_lo, dtype=bool)
    chi = np.asarray(cens_hi, dtype=bool)
    unc = (~clo) & (~chi)

    def _fit_once(xv, yv, syv, ylov, yhiv, clov, chiv, uncv):
        def nll(theta):
            alpha, beta, log_sig = theta
            sig = np.exp(log_sig)
            mu = alpha + beta * xv
            ll = 0.0
            if np.any(uncv):
                tot_var = sig**2 + syv[uncv]**2
                ll += -0.5 * np.sum(np.log(2.0 * np.pi * tot_var) + (yv[uncv] - mu[uncv])**2 / tot_var)
            if np.any(chiv):
                # Right censored: y_true >= yhiv => P(Y >= yhiv) = Phi((mu - yhiv)/sig)
                z = (mu[chiv] - yhiv[chiv]) / sig
                ll += float(np.sum(log_ndtr(z)))
            if np.any(clov):
                # Left censored: y_true <= ylov => P(Y <= ylov) = Phi((ylov - mu)/sig)
                z = (ylov[clov] - mu[clov]) / sig
                ll += float(np.sum(log_ndtr(z)))
            return -ll

        x0 = [0.3, 0.6, np.log(0.35)]
        bnds = [(-3.0, 3.0), (-2.0, 3.0), (np.log(0.02), np.log(2.0))]
        res = minimize(nll, x0, method="L-BFGS-B", bounds=bnds)
        return float(res.x[0]), float(res.x[1]), float(np.exp(res.x[2]))

    a, b, s = _fit_once(x, y, sy, ylo, yhi, clo, chi, unc)
    rng = np.random.default_rng(seed)
    n = len(x)
    boots = []
    for _ in range(n_boot):
        ii = rng.integers(0, n, size=n)
        try:
            boots.append(_fit_once(x[ii], y[ii], sy[ii], ylo[ii], yhi[ii], clo[ii], chi[ii], unc[ii]))
        except Exception:
            pass
    boots = np.array(boots)
    return dict(
        N_total=int(n),
        N_uncens=int(np.sum(unc)),
        N_right_cens=int(np.sum(chi)),
        N_left_cens=int(np.sum(clo)),
        alpha=a, se_alpha=float(np.std(boots[:, 0])),
        beta=b, se_beta=float(np.std(boots[:, 1])),
        sigma_int=s, se_sigma_int=float(np.std(boots[:, 2])),
    )


def partial_corr_boot(x, y, Z, n_boot=2000, seed=42):
    """Partial Pearson r, Spearman rho, and OLS partial slope of y on x controlling for Z, with bootstrap CIs."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    Z = np.asarray(Z, dtype=float)
    if Z.ndim == 1:
        Z = Z[:, None]
    m = np.isfinite(x) & np.isfinite(y) & np.all(np.isfinite(Z), axis=1)
    x, y, Z = x[m], y[m], Z[m]
    n = len(x)
    A = np.column_stack([np.ones(n), Z])
    rx = x - A @ np.linalg.lstsq(A, x, rcond=None)[0]
    ry = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
    rp, pp = stats.pearsonr(rx, ry)
    rs, ps = stats.spearmanr(rx, ry)
    # Also partial regression slope b_x in y ~ 1 + x + Z
    Xfull = np.column_stack([np.ones(n), x, Z])
    coef = np.linalg.lstsq(Xfull, y, rcond=None)[0]
    bx = float(coef[1])

    rng = np.random.default_rng(seed)
    brp, brs, bbx = np.empty(n_boot), np.empty(n_boot), np.empty(n_boot)
    for k in range(n_boot):
        ii = rng.integers(0, n, size=n)
        Ai = np.column_stack([np.ones(n), Z[ii]])
        rxi = x[ii] - Ai @ np.linalg.lstsq(Ai, x[ii], rcond=None)[0]
        ryi = y[ii] - Ai @ np.linalg.lstsq(Ai, y[ii], rcond=None)[0]
        brp[k] = np.corrcoef(rxi, ryi)[0, 1]
        brs[k] = stats.spearmanr(rxi, ryi)[0]
        Xf = np.column_stack([np.ones(n), x[ii], Z[ii]])
        bbx[k] = np.linalg.lstsq(Xf, y[ii], rcond=None)[0][1]

    return dict(
        N=int(n),
        r=float(rp), p_r=float(pp),
        r_ci95=[float(np.percentile(brp, 2.5)), float(np.percentile(brp, 97.5))],
        rho=float(rs), p_rho=float(ps),
        rho_ci95=[float(np.percentile(brs, 2.5)), float(np.percentile(brs, 97.5))],
        slope_x=bx, se_slope_x=float(np.std(bbx)),
    )


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(base_dir, "data")
    res_dir = os.path.join(base_dir, "results")

    sp, mm = hm.load_sparc(data_dir)
    fits = pd.read_csv(os.path.join(res_dir, "sparc_uniform_fits.csv"))
    df = sp.merge(fits, on="Galaxy")

    # Merge Li+2020 Burkert & pISO & NFW & DC14 & coreNFW
    for mname in ["Burkert", "pISO", "NFW_Flat", "NFW_LCDM", "DC14_LCDM", "coreNFW_LCDM"]:
        lt = hm.load_li2020(data_dir, mname)
        lt = lt[["Galaxy", "rs", "e_rs", "D_fit", "Ydisk", "log_rhos", "log_M200", "Chi2_red"]].rename(
            columns={c: f"li_{mname}_{c}" for c in ["rs", "e_rs", "D_fit", "Ydisk", "log_rhos", "log_M200", "Chi2_red"]}
        )
        df = df.merge(lt, on="Galaxy", how="left")

    don = pd.read_csv(os.path.join(data_dir, "donato2004_table1.csv"))

    out = {}

    # =========================================================================
    # 1. DONATO+2004 AUDIT (All 25 + 14 SPARC overlap step-by-step)
    # =========================================================================
    d_all = ols_summary(np.log10(don["RD_D04"]), np.log10(don["RC_D04"]))
    ov = don.merge(df, on="Galaxy", how="inner")
    don_audit = {
        "Donato2004_all25": d_all,
        "Donato2004_overlap14_orig": ols_summary(np.log10(ov["RD_D04"]), np.log10(ov["RC_D04"])),
        "Overlap14_D04RC_vs_SPARCRD": ols_summary(np.log10(ov["Rdisk"]), np.log10(ov["RC_D04"])),
        "Overlap14_our_pISO_maxD": ols_summary(np.log10(ov["Rdisk"]), ov["piso_maxD_log_rc"]),
        "Overlap14_our_pISO_sps": ols_summary(np.log10(ov["Rdisk"]), ov["piso_sps_log_rc"]),
        "Overlap14_our_pISO_fixY": ols_summary(np.log10(ov["Rdisk"]), ov["piso_fixY_log_rc"]),
        "Overlap14_our_Burk_maxD": ols_summary(np.log10(ov["Rdisk"]), ov["burk_maxD_log_rc"]),
        "Overlap14_our_Burk_sps": ols_summary(np.log10(ov["Rdisk"]), ov["burk_sps_log_rc"]),
        "Overlap14_our_Burk_fixY": ols_summary(np.log10(ov["Rdisk"]), ov["burk_fixY_log_rc"]),
        "Overlap14_Li20_pISO_RdiskSPARC": ols_summary(np.log10(ov["Rdisk"]), np.log10(ov["li_pISO_rs"])),
        "Overlap14_Li20_pISO_RdiskDfit": ols_summary(np.log10(ov["Rdisk"] * ov["li_pISO_D_fit"] / ov["D"]), np.log10(ov["li_pISO_rs"])),
        "Overlap14_Li20_Burk_RdiskSPARC": ols_summary(np.log10(ov["Rdisk"]), np.log10(ov["li_Burkert_rs"])),
        "Overlap14_Li20_Burk_RdiskDfit": ols_summary(np.log10(ov["Rdisk"] * ov["li_Burkert_D_fit"] / ov["D"]), np.log10(ov["li_Burkert_rs"])),
    }
    out["donato_audit"] = don_audit
    ov[["Galaxy", "D04_type", "RD_D04", "Rdisk", "RC_D04", "piso_maxD_rc", "piso_sps_rc",
        "burk_sps_rc", "li_pISO_rs", "li_Burkert_rs", "Rlast", "Vflat", "Q"]].to_csv(
        os.path.join(res_dir, "donato_overlap14.csv"), index=False
    )

    # =========================================================================
    # 2. FULL SAMPLE MATRIX: PRESCRIPTIONS x SAMPLE CUTS (incl. Parodi T>=8)
    # =========================================================================
    clean_mask = (df["Q"] <= 2) & (df["Inc"] >= 30.0) & (df["Npts"] >= 6)
    q1_mask = (df["Q"] == 1) & (df["Inc"] >= 30.0) & (df["Npts"] >= 6)
    parodi_mask = (df["T"] >= 8) & (df["Npts"] >= 4) & (~df["Galaxy"].isin(["CamB", "PGC51017"]))
    spiral_mask = (df["T"] <= 7) & clean_mask
    d_highprec_mask = clean_mask & (df["f_D"].isin([2, 3, 4, 5]))
    d_hflow_mask = clean_mask & (df["f_D"] == 1)
    donato_like_mask = clean_mask & (df["Rlast"] >= 3.2 * df["Rdisk"])

    sample_matrix = []
    prescriptions = [
        ("Burk_fixY_fixD", "burk_fixY_log_rc", "burk_fixY_e_log_rc", "burk_fixY_rc_gt_rlast", "burk_fixY_hit_hi", "burk_fixY_hit_lo", "Rdisk"),
        ("Burk_spsY_fixD", "burk_sps_log_rc", "burk_sps_e_log_rc", "burk_sps_rc_gt_rlast", "burk_sps_hit_hi", "burk_sps_hit_lo", "Rdisk"),
        ("Burk_freeY_fixD", "burk_freeY_log_rc", "burk_freeY_e_log_rc", "burk_freeY_rc_gt_rlast", "burk_freeY_hit_hi", "burk_freeY_hit_lo", "Rdisk"),
        ("Burk_maxD_fixD", "burk_maxD_log_rc", "burk_maxD_e_log_rc", "burk_maxD_rc_gt_rlast", "burk_maxD_hit_hi", "burk_maxD_hit_lo", "Rdisk"),
        ("Burk_freeDi_RDorig", "burk_freeDi_log_rc", None, None, None, None, "Rdisk"),
        ("Burk_freeDi_RDfit", "burk_freeDi_log_rc", None, None, None, None, "Rdisk_burk_freeDi"),
        ("pISO_fixY_fixD", "piso_fixY_log_rc", "piso_fixY_e_log_rc", "piso_fixY_rc_gt_rlast", "piso_fixY_hit_hi", "piso_fixY_hit_lo", "Rdisk"),
        ("pISO_spsY_fixD", "piso_sps_log_rc", "piso_sps_e_log_rc", "piso_sps_rc_gt_rlast", "piso_sps_hit_hi", "piso_sps_hit_lo", "Rdisk"),
        ("pISO_freeY_fixD", "piso_freeY_log_rc", "piso_freeY_e_log_rc", "piso_freeY_rc_gt_rlast", "piso_freeY_hit_hi", "piso_freeY_hit_lo", "Rdisk"),
        ("pISO_maxD_fixD", "piso_maxD_log_rc", "piso_maxD_e_log_rc", "piso_maxD_rc_gt_rlast", "piso_maxD_hit_hi", "piso_maxD_hit_lo", "Rdisk"),
        ("pISO_freeDi_RDorig", "piso_freeDi_log_rc", None, None, None, None, "Rdisk"),
        ("pISO_freeDi_RDfit", "piso_freeDi_log_rc", None, None, None, None, "Rdisk_piso_freeDi"),
        ("Li20_Burk_RDorig", "li_Burkert_log_rs", None, None, None, None, "Rdisk"),
        ("Li20_Burk_RDfit", "li_Burkert_log_rs", None, None, None, None, "Rdisk_li_Burk"),
        ("Li20_pISO_RDorig", "li_pISO_log_rs", None, None, None, None, "Rdisk"),
        ("Li20_pISO_RDfit", "li_pISO_log_rs", None, None, None, None, "Rdisk_li_pISO"),
        ("coreNFW_free_rc_med", "cnfw_free_log_rc_med", "cnfw_free_e_log_rc", None, None, None, "Rdisk"),
        ("coreNFW_free_rc_MAP", "cnfw_free_log_rc_map", "cnfw_free_e_log_rc", None, None, None, "Rdisk"),
        ("coreNFW_etaReff_med", "cnfw_eta_log_rc_med", "cnfw_eta_e_log_rc", None, None, None, "Rdisk"),
        ("coreNFW_etaReff_MAP", "cnfw_eta_log_rc_map", "cnfw_eta_e_log_rc", None, None, None, "Rdisk"),
    ]
    df["Rdisk_burk_freeDi"] = df["Rdisk"] * (df["burk_freeDi_D_fit"] / df["D"])
    df["Rdisk_piso_freeDi"] = df["Rdisk"] * (df["piso_freeDi_D_fit"] / df["D"])
    df["Rdisk_li_Burk"] = df["Rdisk"] * (df["li_Burkert_D_fit"] / df["D"])
    df["Rdisk_li_pISO"] = df["Rdisk"] * (df["li_pISO_D_fit"] / df["D"])
    df["li_Burkert_log_rs"] = np.log10(np.maximum(df["li_Burkert_rs"], 1e-4))
    df["li_pISO_log_rs"] = np.log10(np.maximum(df["li_pISO_rs"], 1e-4))

    for pname, ycol, ecol, gtcol, hicol, locol, xcol in prescriptions:
        subsets = [
            ("All_175", np.ones(len(df), dtype=bool)),
            ("Clean_Q12_i30_N6", clean_mask),
            ("Q1_only", q1_mask),
            ("Parodi_Tge8", parodi_mask),
            ("Spirals_Tle7", spiral_mask),
            ("Dist_HighPrec", d_highprec_mask),
            ("Dist_HubbleFlow", d_hflow_mask),
            ("Extended_Rlast_ge_3p2RD", donato_like_mask),
        ]
        if ecol is not None and gtcol is not None:
            wc = clean_mask & (df[ecol] < 0.25) & (~df[gtcol]) & (~df[hicol]) & (~df[locol])
            wc_loose = clean_mask & (df[ecol] < 0.35) & (~df[hicol]) & (~df[locol])
            wc_tight = clean_mask & (df[ecol] < 0.15) & (~df[gtcol]) & (~df[hicol]) & (~df[locol])
            subsets.extend([
                ("WellConstr_e0p25_inRlast", wc),
                ("WellConstr_e0p35_noBnd", wc_loose),
                ("WellConstr_e0p15_inRlast", wc_tight),
            ])
        for sname, m in subsets:
            sub = df[m]
            st = ols_summary(np.log10(sub[xcol]), sub[ycol])
            st["prescription"] = pname
            st["subset"] = sname
            sample_matrix.append(st)

    smat_df = pd.DataFrame(sample_matrix)
    smat_df.to_csv(os.path.join(res_dir, "sparc_rc_rd_matrix.csv"), index=False)

    # =========================================================================
    # 3. EXACT CORRELATED-ERROR KELLY MLE & VARIANCE-COVARIANCE BUDGET
    # =========================================================================
    kelly_results = {}
    for prof, ptag in [("Burkert", "burk_sps"), ("pISO", "piso_sps"), ("Burkert_fixY", "burk_fixY"), ("Burkert_maxD", "burk_maxD")]:
        for sname, m in [
            ("Clean_all", clean_mask),
            ("Clean_noBnd", clean_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
            ("WellConstr_e0p25_inRlast", clean_mask & (df[f"{ptag}_e_log_rc"] < 0.25) & (~df[f"{ptag}_rc_gt_rlast"]) & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
            ("Dist_HighPrec_noBnd", d_highprec_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
            ("Dist_HubbleFlow_noBnd", d_hflow_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
            ("Parodi_Tge8_noBnd", parodi_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
            ("Spirals_Tle7_noBnd", spiral_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
        ]:
            sub = df[m]
            if len(sub) < 12:
                continue
            kres = bivariate_kelly_mle(
                np.log10(sub["Rdisk"].values),
                sub[f"{ptag}_log_rc"].values,
                sx_phot=0.04,
                sy_fit=np.minimum(sub[f"{ptag}_e_log_rc"].values, 0.8),
                s_logD=sub["sigma_logD"].values,
                n_boot=400,
                seed=42,
            )
            kelly_results[f"{prof}__{sname}"] = kres

    # Sensitivity of Kelly MLE to assumed photometric error sx_phot in {0.02, 0.04, 0.08}
    kelly_sx_sens = {}
    sub_fid = df[clean_mask & (~df["burk_sps_hit_hi"]) & (~df["burk_sps_hit_lo"])]
    for sxp in [0.02, 0.04, 0.08]:
        kelly_sx_sens[f"sx_phot_{sxp:.2f}"] = bivariate_kelly_mle(
            np.log10(sub_fid["Rdisk"].values), sub_fid["burk_sps_log_rc"].values,
            sx_phot=sxp, sy_fit=np.minimum(sub_fid["burk_sps_e_log_rc"].values, 0.8),
            s_logD=sub_fid["sigma_logD"].values, n_boot=300, seed=42
        )
    # Also test ZERO distance-error covariance (s_logD=0) to isolate exact distance-covariance impact!
    kelly_sx_sens["zero_s_logD_comparison"] = bivariate_kelly_mle(
        np.log10(sub_fid["Rdisk"].values), sub_fid["burk_sps_log_rc"].values,
        sx_phot=0.04, sy_fit=np.minimum(sub_fid["burk_sps_e_log_rc"].values, 0.8),
        s_logD=np.zeros(len(sub_fid)), n_boot=300, seed=42
    )
    out["kelly_mle"] = kelly_results
    out["kelly_sensitivity"] = kelly_sx_sens

    # =========================================================================
    # 4. DISTANCE-INVARIANT ANGULAR RATIO TEST: log10(rc / R_D)
    # =========================================================================
    ang_results = {}
    for prof, ptag in [("Burkert_sps", "burk_sps"), ("pISO_sps", "piso_sps")]:
        sub = df[clean_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])]
        ratio = sub[f"{ptag}_log_rc"].values - np.log10(sub["Rdisk"].values)
        ang_results[prof] = dict(
            N=int(len(sub)),
            median_log_rc_over_RD=float(np.median(ratio)),
            mean_log_rc_over_RD=float(np.mean(ratio)),
            std_log_rc_over_RD=float(np.std(ratio)),
            iqr_dex=float(np.percentile(ratio, 75) - np.percentile(ratio, 25)),
            # Compare against Donato+04 ratio std (0.16 dex!)
            corr_ratio_vs_logRD=ols_summary(np.log10(sub["Rdisk"].values), ratio),
            corr_ratio_vs_logSB=ols_summary(np.log10(sub["SBdisk"].values), ratio),
            corr_ratio_vs_logMstar=ols_summary(np.log10(sub["Mstar_fid"].values), ratio),
        )
    out["angular_ratio"] = ang_results

    # =========================================================================
    # 5. TOBIT LEFT/RIGHT-CENSORED REGRESSION (ALL CLEAN GALAXIES!)
    # =========================================================================
    tobit_results = {}
    for prof, ptag in [("Burkert_sps", "burk_sps"), ("pISO_sps", "piso_sps"), ("Burkert_fixY", "burk_fixY")]:
        sub = df[clean_mask]
        x = np.log10(sub["Rdisk"].values)
        y = sub[f"{ptag}_log_rc"].values
        sy = np.minimum(sub[f"{ptag}_e_log_rc"].values, 0.5)
        ylo = np.log10(sub["Rmin"].values)
        yhi = np.log10(sub["Rlast"].values)
        clo = sub[f"{ptag}_hit_lo"].values | sub[f"{ptag}_rc_lt_rmin"].values
        chi = sub[f"{ptag}_hit_hi"].values | sub[f"{ptag}_rc_gt_rlast"].values
        tobit_results[f"{prof}__window_Rmin_Rlast"] = tobit_censored_regression(x, y, sy, ylo, yhi, clo, chi)
        # Also grid-boundary-only censoring
        clo2 = sub[f"{ptag}_hit_lo"].values
        chi2 = sub[f"{ptag}_hit_hi"].values
        tobit_results[f"{prof}__grid_bounds_only"] = tobit_censored_regression(
            x, y, sy, np.full_like(y, -1.45), np.full_like(y, 1.95), clo2, chi2
        )
    out["tobit_censored"] = tobit_results

    # =========================================================================
    # 6. PARTIAL CORRELATIONS (FIXED Vflat, Mstar, Mbar, Rlast, SBdisk)
    # =========================================================================
    part_results = {}
    for prof, ptag in [("Burkert_sps", "burk_sps"), ("pISO_sps", "piso_sps"), ("Burkert_fixY", "burk_fixY")]:
        for sname, m in [
            ("Clean_noBnd_Vflat", clean_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"]) & (df["Vflat"] > 0)),
            ("WellConstr_Vflat", clean_mask & (df[f"{ptag}_e_log_rc"] < 0.25) & (~df[f"{ptag}_rc_gt_rlast"]) & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"]) & (df["Vflat"] > 0)),
            ("Clean_noBnd_Vmax", clean_mask & (~df[f"{ptag}_hit_hi"]) & (~df[f"{ptag}_hit_lo"])),
        ]:
            sub = df[m]
            x = np.log10(sub["Rdisk"].values)
            y = sub[f"{ptag}_log_rc"].values
            v = np.log10(sub["Vflat"].values if "Vflat" in sname else sub["Vmax"].values)
            ms = np.log10(sub["Mstar_fid"].values)
            mb = np.log10(sub["Mbar_fid"].values)
            rl = np.log10(sub["Rlast"].values)
            sb = np.log10(sub["SBdisk"].values)
            dlog = np.log10(sub["D"].values)
            res_p = {
                "raw": ols_summary(x, y),
                "fixed_V": partial_corr_boot(x, y, v),
                "fixed_Mstar": partial_corr_boot(x, y, ms),
                "fixed_Mbar": partial_corr_boot(x, y, mb),
                "fixed_Rlast": partial_corr_boot(x, y, rl),
                "fixed_D": partial_corr_boot(x, y, dlog),
                "fixed_SBdisk": partial_corr_boot(x, y, sb),
                "fixed_V_Mstar": partial_corr_boot(x, y, np.column_stack([v, ms])),
                "fixed_V_Mbar": partial_corr_boot(x, y, np.column_stack([v, mb])),
                "fixed_V_Rlast": partial_corr_boot(x, y, np.column_stack([v, rl])),
                "fixed_V_Mstar_Rlast": partial_corr_boot(x, y, np.column_stack([v, ms, rl])),
                "fixed_Mbar_Rlast": partial_corr_boot(x, y, np.column_stack([mb, rl])),
            }
            part_results[f"{prof}__{sname}"] = res_p
    out["partial_correlations"] = part_results

    # =========================================================================
    # 7. STRATIFICATION BY MASS BIN & HSB / LSB (Testing Question 2 Regime!)
    # =========================================================================
    strat_rows = []
    sub_all = df[clean_mask & (~df["burk_sps_hit_hi"]) & (~df["burk_sps_hit_lo"])].copy()
    sub_all["logMstar"] = np.log10(sub_all["Mstar_fid"])
    sub_all["dchi2_nfw_burk"] = sub_all["nfw_lcdm_chi2"] - sub_all["burk_sps_chi2"]
    sub_all["dchi2_nfwflat_burk"] = sub_all["nfw_flat_chi2"] - sub_all["burk_sps_chi2"]
    sub_all["dchi2_dc14_burk"] = sub_all["dc14_lcdm_chi2"] - sub_all["burk_sps_chi2"]
    sub_all["log_Sigma0_burk"] = sub_all["burk_sps_log_rho0"] + sub_all["burk_sps_log_rc"] + 3.0  # Msun/pc^2

    med_sb = float(np.median(sub_all["SBdisk"]))
    strata = [
        ("All_Clean_noBnd", np.ones(len(sub_all), dtype=bool)),
        ("LowMass_logMstar_lt_8p5", sub_all["logMstar"] < 8.5),
        ("IntMass_8p5_to_10p0", (sub_all["logMstar"] >= 8.5) & (sub_all["logMstar"] < 10.0)),
        ("HighMass_logMstar_ge_10p0", sub_all["logMstar"] >= 10.0),
        ("HighMass_logMstar_ge_10p3", sub_all["logMstar"] >= 10.3),
        ("HSB_mu0_lt_19p63", sub_all["mu0_36"] < 19.63),
        ("LSB_mu0_ge_19p63", sub_all["mu0_36"] >= 19.63),
        ("HSB_SB_gt_median", sub_all["SBdisk"] > med_sb),
        ("LSB_SB_le_median", sub_all["SBdisk"] <= med_sb),
        ("Massive_HSB", (sub_all["logMstar"] >= 10.0) & (sub_all["mu0_36"] < 19.63)),
        ("Massive_LSB", (sub_all["logMstar"] >= 9.0) & (sub_all["mu0_36"] >= 19.63)),
        ("Dwarf_LSB", (sub_all["logMstar"] < 9.0) & (sub_all["mu0_36"] >= 19.63)),
        ("Dwarf_HSB", (sub_all["logMstar"] < 9.0) & (sub_all["mu0_36"] < 19.63)),
    ]
    for sname, m in strata:
        s = sub_all[m]
        st_b = ols_summary(np.log10(s["Rdisk"]), s["burk_sps_log_rc"])
        st_p = ols_summary(np.log10(s["Rdisk"]), s["piso_sps_log_rc"])
        row = dict(
            stratum=sname,
            N=int(len(s)),
            burk_r=st_b["r"], burk_rho=st_b["rho"], burk_slope=st_b["slope"], burk_se=st_b["se_slope"],
            burk_int=st_b["intercept"], burk_rms=st_b["rms"],
            piso_r=st_p["r"], piso_slope=st_p["slope"], piso_rms=st_p["rms"],
            med_log_rc_over_RD=float(np.median(s["burk_sps_log_rc"] - np.log10(s["Rdisk"]))),
            std_log_rc_over_RD=float(np.std(s["burk_sps_log_rc"] - np.log10(s["Rdisk"]))),
            med_log_Sigma0=float(np.median(s["log_Sigma0_burk"])),
            std_log_Sigma0=float(np.std(s["log_Sigma0_burk"])),
            frac_prefer_burk_over_nfwLCDM_dchi4=float(np.mean(s["dchi2_nfw_burk"] > 4.0)),
            frac_prefer_burk_over_nfwFlat_dchi4=float(np.mean(s["dchi2_nfwflat_burk"] > 4.0)),
            frac_prefer_burk_over_dc14_dchi4=float(np.mean(s["dchi2_dc14_burk"] > 4.0)),
            med_dchi2_nfwLCDM_burk=float(np.median(s["dchi2_nfw_burk"])),
            med_chi2red_burk=float(np.median(s["burk_sps_chi2_red"])),
            med_chi2red_nfwLCDM=float(np.median(s["nfw_lcdm_chi2_red"])),
            med_chi2red_dc14=float(np.median(s["dc14_lcdm_chi2_red"])),
        )
        strat_rows.append(row)
    strat_df = pd.DataFrame(strat_rows)
    strat_df.to_csv(os.path.join(res_dir, "sparc_stratified_analysis.csv"), index=False)

    # =========================================================================
    # 8. coreNFW PRIOR-ANCHORING BIAS COMPARISON
    # =========================================================================
    cnfw_sub = df[clean_mask]
    cnfw_comp = {
        "free_rc_MAP_vs_RD": ols_summary(np.log10(cnfw_sub["Rdisk"]), cnfw_sub["cnfw_free_log_rc_map"]),
        "free_rc_Med_vs_RD": ols_summary(np.log10(cnfw_sub["Rdisk"]), cnfw_sub["cnfw_free_log_rc_med"]),
        "etaReff_MAP_vs_RD": ols_summary(np.log10(cnfw_sub["Rdisk"]), cnfw_sub["cnfw_eta_log_rc_map"]),
        "etaReff_Med_vs_RD": ols_summary(np.log10(cnfw_sub["Rdisk"]), cnfw_sub["cnfw_eta_log_rc_med"]),
        "free_rc_Med_vs_Reff": ols_summary(np.log10(cnfw_sub["Reff"]), cnfw_sub["cnfw_free_log_rc_med"]),
        "etaReff_Med_vs_Reff": ols_summary(np.log10(cnfw_sub["Reff"]), cnfw_sub["cnfw_eta_log_rc_med"]),
        "delta_chi2_median": float(np.median(cnfw_sub["cnfw_eta_chi2"] - cnfw_sub["cnfw_free_chi2"])),
        # Also restricted to weakly-constrained galaxies (e_log_rc_free > 0.35) vs well-constrained
        "weakly_constr_free_Med": ols_summary(
            np.log10(cnfw_sub[cnfw_sub["cnfw_free_e_log_rc"] > 0.35]["Rdisk"]),
            cnfw_sub[cnfw_sub["cnfw_free_e_log_rc"] > 0.35]["cnfw_free_log_rc_med"]
        ),
        "weakly_constr_eta_Med": ols_summary(
            np.log10(cnfw_sub[cnfw_sub["cnfw_free_e_log_rc"] > 0.35]["Rdisk"]),
            cnfw_sub[cnfw_sub["cnfw_free_e_log_rc"] > 0.35]["cnfw_eta_log_rc_med"]
        ),
    }
    out["corenfw_prior_anchoring"] = cnfw_comp

    # =========================================================================
    # 9. PARODI (2018/2021) DECOMPOSITION — WHY T>=8 GAVE "NO CORRELATION"
    # =========================================================================
    par_pub = pd.read_csv(os.path.join(data_dir, "parodi2021_tableB2.csv")).merge(
        df[["Galaxy", "Rdisk", "Rlast", "Q", "Inc", "burk_sps_log_rc", "burk_sps_e_log_rc",
            "burk_sps_rc_gt_rlast", "burk_sps_hit_hi", "burk_sps_hit_lo", "burk_freeY_log_rc", "piso_sps_log_rc"]],
        on="Galaxy", how="inner"
    )
    par_pub_in = par_pub[par_pub["r0_b"] <= par_pub["Rlast"]]
    par_df = df[parodi_mask]
    par_wc = par_df[(par_df["burk_sps_e_log_rc"] < 0.25) & (~par_df["burk_sps_rc_gt_rlast"]) & (~par_df["burk_sps_hit_hi"])]
    par_clean = par_df[(par_df["Q"] <= 2) & (par_df["Inc"] >= 30.0) & (~par_df["burk_sps_hit_hi"]) & (~par_df["burk_sps_hit_lo"])]
    out["parodi_reconciliation"] = {
        "Parodi_published_Burk_linear": ols_summary(par_pub["Rdisk"], par_pub["r0_b"]),
        "Parodi_published_pISO_linear": ols_summary(par_pub["Rdisk"], par_pub["r0_p"]),
        "Parodi_published_Burk_loglog": ols_summary(np.log10(par_pub["Rdisk"]), np.log10(par_pub["r0_b"])),
        "Parodi_published_pISO_loglog": ols_summary(np.log10(par_pub["Rdisk"]), np.log10(par_pub["r0_p"])),
        "Parodi_published_Burk_inRlast_loglog": ols_summary(np.log10(par_pub_in["Rdisk"]), np.log10(par_pub_in["r0_b"])),
        "Parodi_published_frac_r0_gt_Rlast": float(np.mean(par_pub["r0_b"] > par_pub["Rlast"])),
        "Parodi_all79_Burk_sps": ols_summary(np.log10(par_df["Rdisk"]), par_df["burk_sps_log_rc"]),
        "Parodi_all79_Burk_freeY": ols_summary(np.log10(par_df["Rdisk"]), par_df["burk_freeY_log_rc"]),
        "Parodi_all79_pISO_sps": ols_summary(np.log10(par_df["Rdisk"]), par_df["piso_sps_log_rc"]),
        "Parodi_clean_noBnd_Burk_sps": ols_summary(np.log10(par_clean["Rdisk"]), par_clean["burk_sps_log_rc"]),
        "Parodi_wellconstr_Burk_sps": ols_summary(np.log10(par_wc["Rdisk"]), par_wc["burk_sps_log_rc"]),
        "Parodi_std_logRD": float(np.std(np.log10(par_df["Rdisk"]))),
        "FullClean_std_logRD": float(np.std(np.log10(df[clean_mask]["Rdisk"]))),
        "Parodi_frac_rc_gt_Rlast": float(np.mean(par_df["burk_sps_rc_gt_rlast"])),
        "Spirals_frac_rc_gt_Rlast": float(np.mean(df[spiral_mask]["burk_sps_rc_gt_rlast"])),
    }

    with open(os.path.join(res_dir, "intrinsic_analysis_summary.json"), "w") as f:
        json.dump(out, f, indent=2)

    # Print key highlights
    print("=== DONATO+2004 14-GALAXY OVERLAP AUDIT ===")
    for k, v in don_audit.items():
        print(f"  {k:34s}: N={v['N']:2d} r={v['r']:+.3f} b={v['slope']:+.2f}+/-{v['se_slope']:.2f} a={v['intercept']:+.2f} rms={v['rms']:.3f}")

    print("\n=== CORRELATED-ERROR KELLY MLE (VARIANCE-COVARIANCE BUDGET) ===")
    for k, v in kelly_results.items():
        print(f"  {k:38s}: N={v['N']:3d} b_int={v['beta_int']:+.2f}+/-{v['se_beta']:.2f} "
              f"sig_int={v['sigma_int']:.3f}+/-{v['se_sigma_int']:.3f} r_int={v['r_int']:+.3f}+/-{v['se_r_int']:.3f} "
              f"f_covD={v['frac_cov_dist']*100:4.1f}% f_fit={v['frac_vary_fit_err']*100:4.1f}%")

    print("\n=== coreNFW PRIOR ANCHORING BIAS ===")
    for k, v in cnfw_comp.items():
        if isinstance(v, dict):
            print(f"  {k:28s}: N={v['N']:3d} r={v['r']:+.3f} rho={v['rho']:+.3f} b={v['slope']:+.2f}+/-{v['se_slope']:.2f} rms={v['rms']:.3f}")

    print("\n=== PARTIAL CORRELATIONS (Burkert_sps Clean_noBnd_Vflat) ===")
    pc = part_results["Burkert_sps__Clean_noBnd_Vflat"]
    for k, v in pc.items():
        if k == "raw":
            print(f"  {k:24s}: N={v['N']:3d} r={v['r']:+.3f} (p={v['p_r']:.2e}) rho={v['rho']:+.3f}")
        else:
            print(f"  {k:24s}: N={v['N']:3d} r={v['r']:+.3f} [{v['r_ci95'][0]:+.2f},{v['r_ci95'][1]:+.2f}] (p={v['p_r']:.2e}) "
                  f"rho={v['rho']:+.3f} bx={v['slope_x']:+.2f}+/-{v['se_slope_x']:.2f}")

    print("\n=== MASS & HSB/LSB STRATIFICATION ===")
    print(strat_df[["stratum", "N", "burk_r", "burk_slope", "burk_rms", "med_log_rc_over_RD",
                    "frac_prefer_burk_over_nfwLCDM_dchi4", "med_chi2red_burk", "med_chi2red_nfwLCDM", "med_chi2red_dc14"]].to_string(index=False))


if __name__ == "__main__":
    main()
