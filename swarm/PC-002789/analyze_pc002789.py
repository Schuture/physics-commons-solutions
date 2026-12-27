#!/usr/bin/env python3
"""
PC-002789: Forward-Modeling SAGA DR3 Selection Bias (Photometric, Color-Dependent Mass Cutoff,
Surface-Brightness/Fiber-Magnitude, Eddington Mass-Scatter), Joint SAGA+ELVES Hierarchical
Bayesian Inference, 3D-to-2D Local Group Projection, and Host-Property Analysis
for Low-Mass Satellites (10^6.0 - 10^6.75 M_sun).

Reproducible on self-contained public catalogs in ./data/ (SAGA DR3 Tables C1/C3/C4,
ELVES Carlsten+2022 Tables 9/10 + hosts, Pace LVDB v1.1.3 nearby dwarfs).
"""

import io
import json
import os
import time
import warnings
import numpy as np
import pandas as pd
from astropy.io import ascii
from scipy import optimize, stats, special
import emcee

warnings.filterwarnings("ignore", category=RuntimeWarning)
warnings.filterwarnings("ignore", category=FutureWarning)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUT_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_pc002789.json")

# 14 SAGA-matched ELVES hosts (SAGA III Footnote 8; Mao+2024 Sec 5.2)
SAGA14_ELVES = [
    "NGC253", "NGC628", "NGC891", "NGC1023", "NGC1291", "NGC2683", "NGC2903",
    "NGC3115", "NGC4258", "NGC4736", "NGC5055", "NGC5236", "NGC5457", "NGC6744",
]

# Analysis mass bins covering 10^6.0 to 10^10.5 M_sun (plus an extended true-mass buffer down to 5.5 for scatter)
MASS_BINS = [
    (6.000, 6.375),
    (6.375, 6.750),
    (6.750, 7.125),
    (7.125, 7.500),
    (7.500, 8.500),
    (8.500, 10.500),
]
TRUE_BINS = [(5.500, 6.000)] + MASS_BINS  # 7 true-mass bins -> 6 observed-mass bins

# Precomputed Gauss-Legendre quadrature grids for fast, exact Schechter & sigmoid integration
_QUAD_XS, _QUAD_WS = np.polynomial.legendre.leggauss(16)
_TBIN_M = np.array([0.5 * (hi - lo) * _QUAD_XS + 0.5 * (hi + lo) for lo, hi in TRUE_BINS])
_TBIN_W = np.array([0.5 * (hi - lo) * _QUAD_WS for lo, hi in TRUE_BINS])
_TBIN_SMF_W0 = _TBIN_W * (10.0 ** (-0.43 * (_TBIN_M - _TBIN_M[:, :1])))
_TBIN_SMF_W0 = _TBIN_SMF_W0 / np.sum(_TBIN_SMF_W0, axis=1, keepdims=True)


def read_vizier_tsv(path):
    lines = [l for l in open(path) if not l.startswith("#") and l.strip()]
    header = [h.strip() for h in lines[0].rstrip("\n").split("\t")]
    df = pd.read_csv(io.StringIO("\n".join(lines[3:])), sep="\t", names=header)
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].astype(str).str.strip()
    return df


def load_all_data():
    t1 = ascii.read(os.path.join(DATA_DIR, "saga-dr3-tableC1.txt"), format="mrt").to_pandas()
    t3 = ascii.read(os.path.join(DATA_DIR, "saga-dr3-tableC3.txt"), format="mrt").to_pandas()
    t4 = ascii.read(os.path.join(DATA_DIR, "saga-dr3-tableC4.txt"), format="mrt").to_pandas()
    df3 = t3.merge(
        t1[["HOSTID", "Dist", "DistMod", "log(Mhalo)", "KsMag", "count-MW", "sep-MW", "log(M*)-1s"]],
        on="HOSTID", how="left",
    )
    df4 = t4.merge(
        t1[["HOSTID", "Dist", "DistMod", "log(Mhalo)", "KsMag", "count-MW", "sep-MW", "log(M*)-1s"]],
        on="HOSTID", how="left",
    )
    df3["Mr"] = df3["rmag"] - df3["DistMod"]
    df4["Mr"] = df4["rmag"] - df4["DistMod"]

    eh = pd.read_csv(os.path.join(DATA_DIR, "elves_hosts.csv"))
    e9 = read_vizier_tsv(os.path.join(DATA_DIR, "elves_table9.tsv"))
    e10 = read_vizier_tsv(os.path.join(DATA_DIR, "elves_table10.tsv"))
    for c in ["Rproj", "gmag", "rimag", "gMag", "VMag", "logMs", "e_logMs", "mu0V", "re", "Psat"]:
        e9[c] = pd.to_numeric(e9[c], errors="coerce")
    e9["ETG_bool"] = e9["ETG"].map({"True": True, "False": False})
    e9["Conf_bool"] = e9["Conf"].map({"True": True, "False": False})
    e10["NUVmag_num"] = pd.to_numeric(e10["NUVmag"], errors="coerce")
    e10["FUVmag_num"] = pd.to_numeric(e10["FUVmag"], errors="coerce")
    e10["NUV_det"] = (e10["l_NUVmag"] != ">") & e10["NUVmag_num"].notna()
    e10["FUV_det"] = (e10["l_FUVmag"] != ">") & e10["FUVmag_num"].notna()

    el = e9.merge(eh, on="Host", how="left").merge(
        e10[["Name", "Host", "NUV_det", "FUV_det", "NUVmag_num", "FUVmag_num"]],
        on=["Name", "Host"], how="left",
    )
    el_ext = el[~el["Host"].isin(["MW", "M31", "NGC3621"]) & (el["Rproj"] <= 300.0)].copy()
    col_raw = el_ext["gmag"] - el_ext["rimag"]
    el_ext["gr_est"] = np.where(
        el_ext["Filt"] == "gr", col_raw,
        np.where(el_ext["Filt"] == "gi", (col_raw + 0.032) / 1.53, np.nan),
    )
    # Exponential n=1: <mu>_e = mu_0 + 1.124; V - r = 0.15 + 0.4*(g - r)
    el_ext["sb_r_est"] = el_ext["mu0V"] + 1.124 - (0.15 + 0.4 * el_ext["gr_est"])
    # Harmonized UV quenching flag: SF if FUV detected OR (NUV detected & log sSFR_NUV > -10.5)
    el_ext["log_sfr_nuv"] = 2.591592 - 0.4 * el_ext["NUVmag_num"] + 2.0 * np.log10(el_ext["Dist"])
    el_ext["log_ssfr_nuv"] = el_ext["log_sfr_nuv"] - el_ext["logMs"]
    fuv_b = el_ext["FUV_det"].fillna(False).astype(bool)
    nuv_b = el_ext["NUV_det"].fillna(False).astype(bool)
    el_ext["Q_uv"] = np.where(
        el_ext["NUVmag_num"].isna(), np.nan,
        np.where(fuv_b | (nuv_b & (el_ext["log_ssfr_nuv"] > -10.5)), 0.0, 1.0),
    )

    lv = pd.read_csv(os.path.join(DATA_DIR, "lvdb_nearby_dwarfs.csv"))
    return t1, df3, df4, eh, el_ext, lv


def calibrate_empirical_relations(df3, df4, el_ext, delta_sb_zp=0.0):
    elv_phot = {}
    for etg_v, lbl in [(False, "SF"), (True, "Q")]:
        s = el_ext[
            (el_ext["Conf_bool"] == True) & (el_ext["ETG_bool"] == etg_v)
            & (el_ext["logMs"] >= 5.7) & (el_ext["logMs"] <= 9.0)
        ].dropna(subset=["gr_est", "sb_r_est"])
        s = s[(s["gr_est"] > -0.2) & (s["gr_est"] < 1.2)]
        x = s["logMs"].values - 7.0
        p_gr = np.polyfit(x, s["gr_est"].values, 1)
        p_sb = np.polyfit(x, s["sb_r_est"].values + delta_sb_zp, 1)
        r_gr = s["gr_est"].values - np.polyval(p_gr, x)
        r_sb = (s["sb_r_est"].values + delta_sb_zp) - np.polyval(p_sb, x)
        cov = np.cov(r_gr, r_sb)
        elv_phot[lbl] = {
            "p_gr": p_gr.tolist(), "p_sb": p_sb.tolist(),
            "cov": cov.tolist(), "n_cal": int(len(s)),
        }

    comb = pd.concat([df3[["rmag", "rmag-fiber", "sb"]], df4[["rmag", "rmag-fiber", "sb"]]], ignore_index=True)
    X = np.column_stack([np.ones(len(comb)), comb["rmag"].values, comb["sb"].values])
    coef, _, _, _ = np.linalg.lstsq(X, comb["rmag-fiber"].values, rcond=None)
    sig_fib = float(np.std(comb["rmag-fiber"].values - X @ coef, ddof=3))
    rfib_rel = {"c0": float(coef[0]), "cr": float(coef[1]), "csb": float(coef[2]), "sigma": sig_fib}

    zfail = {}
    for qv, lbl in [(0, "SF"), (1, "Q")]:
        rf3 = df3.loc[df3["quenched"] == qv, "rmag-fiber"].values
        rf4 = df4.loc[df4["quenched"] == qv, "rmag-fiber"].values
        w4 = df4.loc[df4["quenched"] == qv, "Psat"].values
        def nll(th):
            r50, logk = th
            k = np.exp(logk)
            lp3 = -np.logaddexp(0.0, k * (rf3 - r50))
            l1m4 = -np.logaddexp(0.0, -k * (rf4 - r50))
            return -(np.sum(lp3) + np.sum(w4 * l1m4))
        res = optimize.minimize(nll, [23.1, np.log(5.0)], method="BFGS")
        r50 = float(res.x[0])
        k = float(np.exp(res.x[1]))
        se_r50 = float(np.sqrt(max(1e-8, res.hess_inv[0, 0])))
        zfail[lbl] = {"r50": r50, "k": k, "se_r50": se_r50}

    el19 = el_ext[el_ext["rcover"] >= 300.0]
    rad_cov = {}
    for etg_v, lbl in [(False, "SF"), (True, "Q")]:
        s = el19[el19["ETG_bool"] == etg_v]
        w300 = float(s["Psat"].sum())
        w200 = float(s.loc[s["Rproj"] <= 200.0, "Psat"].sum())
        w150 = float(s.loc[s["Rproj"] <= 150.0, "Psat"].sum())
        rad_cov[lbl] = {"150": w150 / w300, "200": w200 / w300, "300": 1.0}

    return elv_phot, rfib_rel, zfail, rad_cov


def simulate_saga_selection_bank(
    dms, elv_phot, rfib_rel, n_mc=200000, alpha_smf=-1.43,
    sigma_logm=0.20, seed=42, nonparametric_el=None, delta_sb_zp=0.0, d_scale=1.0
):
    """
    Generate Monte Carlo satellite photometric samples across 7 TRUE mass bins (5.5-10.5)
    and 101 SAGA host distance moduli.
    Models:
      - Intrinsic (g-r, sb_r) from ELVES (parametric bivariate normal or non-parametric bootstrap)
      - SAGA III Eq. 5 apparent r_o from true mass & color, plus photometric/M/L scatter
        sigma_logm = 0.20 dex (SAGA III Sec IV.2) producing m_obs (Eddington scatter across bins!)
      - Soft apparent magnitude photometric catalog rolloff around r_o = 20.75 (matching C3/C4 tail to 21.2)
    """
    rng = np.random.default_rng(seed)
    a_slope = (alpha_smf + 1.0) * np.log(10.0)
    dm_eff = dms + 5.0 * np.log10(max(d_scale, 1e-6))

    bank = {}
    for tb_idx, (lo, hi) in enumerate(TRUE_BINS):
        bank[tb_idx] = {}
        u = rng.random(n_mc)
        if abs(a_slope) > 1e-6:
            m_true = np.log(np.exp(a_slope * lo) + u * (np.exp(a_slope * hi) - np.exp(a_slope * lo))) / a_slope
        else:
            m_true = lo + u * (hi - lo)
        host_idx = rng.integers(0, len(dms), size=n_mc)
        dm = dm_eff[host_idx]

        for lbl in ["SF", "Q"]:
            if nonparametric_el is None:
                p_gr = np.array(elv_phot[lbl]["p_gr"])
                p_sb = np.array(elv_phot[lbl]["p_sb"])
                cov = np.array(elv_phot[lbl]["cov"])
                eps = rng.multivariate_normal([0.0, 0.0], cov, size=n_mc)
                gr = np.polyval(p_gr, m_true - 7.0) + eps[:, 0]
                sb = np.polyval(p_sb, m_true - 7.0) + eps[:, 1]
            else:
                etg_flag = (lbl == "Q")
                pool = nonparametric_el[
                    (nonparametric_el["Conf_bool"] == True) & (nonparametric_el["ETG_bool"] == etg_flag)
                ].dropna(subset=["gr_est", "sb_r_est"])
                pool = pool[(pool["gr_est"] > -0.2) & (pool["gr_est"] < 1.2)]
                sub_p = pool[(pool["logMs"] >= max(5.6, lo - 0.25)) & (pool["logMs"] <= min(10.5, hi + 0.25))]
                if len(sub_p) < 8:
                    sub_p = pool
                idx_boot = rng.integers(0, len(sub_p), size=n_mc)
                gr = sub_p["gr_est"].values[idx_boot] + rng.normal(0, 0.02, size=n_mc)
                sb = sub_p["sb_r_est"].values[idx_boot] + delta_sb_zp + rng.normal(0, 0.05, size=n_mc)

            # Intrinsic M_r and apparent r_o from true mass & color (SAGA III Eq. 5)
            # Photometric & M/L-to-color scatter (sigma_logm = 0.20 dex, SAGA III Sec IV.2):
            # Split into TWO INDEPENDENT zero-mean Gaussians of variance sigma_logm^2 / 2 each:
            #   dm_lum: M/L-luminosity scatter shifting both M_r (-2.5 * dm_lum) and m_obs (+dm_lum)
            #   dm_col: color/Eq. 5 mass-estimator scatter shifting m_obs (+dm_col) at fixed M_r
            # Thus Var(m_obs - m_true) = sigma_logm^2 and Corr(M_r - M_r,true, m_obs - m_true) = -1/sqrt(2).
            if sigma_logm > 0:
                sig_half = sigma_logm / np.sqrt(2.0)
                dm_lum = rng.normal(0.0, sig_half, size=n_mc)
                dm_col = rng.normal(0.0, sig_half, size=n_mc)
            else:
                dm_lum = np.zeros(n_mc)
                dm_col = np.zeros(n_mc)
            m_obs = m_true + dm_lum + dm_col
            Mr_true = 2.5 * (1.254 + 1.098 * gr - m_true)
            Mr = Mr_true - 2.5 * dm_lum
            ro = dm + Mr
            rfib = (
                rfib_rel["c0"] + rfib_rel["cr"] * ro + rfib_rel["csb"] * sb
                + rng.normal(0.0, rfib_rel["sigma"], size=n_mc)
            )
            sig_gr = np.clip(0.02 * 10.0 ** (0.25 * (ro - 19.0)), 0.01, 0.15)
            sig_sb = np.clip(0.05 * 10.0 ** (0.25 * (ro - 19.0)), 0.02, 0.25)
            pass_3a = (sb + sig_sb - 0.7 * (ro - 14.0)) > 18.5
            pass_3b = (gr - sig_gr + 0.06 * (ro - 14.0)) < 0.9
            pass_mr = Mr <= -12.3
            # Soft photometric catalog entry around r_o = 20.75 (captures the real C3/C4 tail to r_o~21.2!)
            p_cat = (1.0 / (1.0 + np.exp(np.clip(8.0 * (ro - 20.75), -50.0, 50.0)))) * (sb <= 27.5).astype(float)
            # Observed mass bin index in 0..5 (-1 if outside [6.0, 10.5])
            obs_bin = np.full(n_mc, -1, dtype=np.int8)
            for ob_i, (olo, ohi) in enumerate(MASS_BINS):
                obs_bin[(m_obs >= olo) & (m_obs < ohi)] = ob_i

            bank[tb_idx][lbl] = {
                "m_true": m_true, "m_obs": m_obs, "obs_bin": obs_bin, "host_idx": host_idx,
                "ro": ro, "Mr": Mr, "gr": gr, "sb": sb, "rfib": rfib,
                "pass_3a": pass_3a, "pass_3b": pass_3b, "pass_mr": pass_mr, "p_cat": p_cat,
            }
    return bank


def calibrate_targeting_selection(bank, zfail, df3, alpha_smf=-1.43):
    """
    Calibrate SAGA spectroscopic targeting parameters:
      - p_prim: bright primary targeting rate inside Eq. 3a & 3b (anchored near SAGA III 92-96%)
      - r50_t, k_t: smooth apparent-magnitude targeting completeness rolloff S_targ(r_o) = 1/(1+exp(k_t*(r_o - r50_t)))
        reflecting the steeply rising faint galaxy surface density approaching r_o = 20.75
        (smooth in r_o rather than an unphysical discontinuous cliff at M_r = -12.3, so faint
        detections with M_r in [-12.3, -10.9] retain strictly positive, physical detection probability)
      - f_sec: relative targeting rate outside the Eq. 3a & 3b primary color-SB box
      - r50_sf, r50_q: fiber-magnitude redshift confirmation midpoint (anchored to C3 vs C4 MLE)
    Fitted to SAGA III Table C.5 spectroscopic completeness across [6.375, 8.5] AND cross-checked
    with a Gold+Silver-only ([6.75, 8.5]) fit predicting [6.375, 6.75] out of sample.
    """
    tb_rel_w = np.array([
        (10.0 ** ((alpha_smf + 1.0) * hi) - 10.0 ** ((alpha_smf + 1.0) * lo)) / ((alpha_smf + 1.0) * np.log(10))
        for lo, hi in TRUE_BINS
    ])
    tb_rel_w /= tb_rel_w[3]

    c5_map = [
        (1, 0.182, 0.026),   # [6.375, 6.750)
        (2, 0.780, 0.045),   # [6.750, 7.125)
        (3, 0.946, 0.382),   # [7.125, 7.500)
        (4, 0.993, 0.720),   # [7.500, 8.500)
    ]

    # Pre-bin 2D (ro, rfib) histograms for primary vs secondary targeting classes (exact to <1e-4, 1000x faster)
    ro_edges = np.linspace(14.0, 21.5, 61)
    rf_edges = np.linspace(17.5, 28.0, 71)
    ro_c = 0.5 * (ro_edges[:-1] + ro_edges[1:])
    rf_c = 0.5 * (rf_edges[:-1] + rf_edges[1:])
    pre_in = {}
    for ob_idx, _, _ in c5_map:
        pre_in[ob_idx] = {}
        for lbl in ["SF", "Q"]:
            H_prim = np.zeros((60, 70))
            H_sec  = np.zeros((60, 70))
            w_cat_sum = 0.0
            for tb_idx in range(len(TRUE_BINS)):
                d = bank[tb_idx][lbl]
                m = (d["obs_bin"] == ob_idx) & (d["p_cat"] > 1e-4)
                if not np.any(m):
                    continue
                w = d["p_cat"][m] * tb_rel_w[tb_idx] / len(d["ro"])
                w_cat_sum += float(np.sum(w))
                ro = d["ro"][m]; rf = d["rfib"][m]
                pbox = (d["pass_3a"] & d["pass_3b"])[m]
                if np.any(pbox):
                    H_prim += np.histogram2d(ro[pbox], rf[pbox], bins=[ro_edges, rf_edges], weights=w[pbox])[0]
                if np.any(~pbox):
                    H_sec  += np.histogram2d(ro[~pbox], rf[~pbox], bins=[ro_edges, rf_edges], weights=w[~pbox])[0]
            norm = max(1e-12, w_cat_sum)
            pre_in[ob_idx][lbl] = (H_prim / norm, H_sec / norm)

    def eval_p_spec(d, lbl, pars):
        in_box = d["pass_3a"] & d["pass_3b"]
        p_r = pars["p_prim"] / (1.0 + np.exp(np.clip(pars["k_t"] * (d["ro"] - pars["r50_t"]), -50.0, 50.0)))
        p_t = np.where(in_box, p_r, p_r * pars["f_sec"])
        r50_f = pars["r50_sf"] if lbl == "SF" else pars["r50_q"]
        k_f = pars["k_sf"] if lbl == "SF" else pars["k_q"]
        p_zf = 1.0 / (1.0 + np.exp(np.clip(k_f * (d["rfib"] - r50_f), -50.0, 50.0)))
        return p_t * p_zf

    def fit_subset(use_indices):
        def loss(th):
            logit_pp, r50_t, log_kt, logit_fsec, r50_sf, r50_q = th
            pp = 0.88 + 0.11 / (1.0 + np.exp(-np.clip(logit_pp, -30, 30)))
            kt = 1.0 + 3.0 / (1.0 + np.exp(-np.clip(log_kt, -30, 30)))  # smooth physical slope in [1.0, 4.0] mag^-1
            fsec = 0.03 + 0.45 / (1.0 + np.exp(-np.clip(logit_fsec, -30, 30)))  # [0.03, 0.48]
            if not (19.0 < r50_t < 20.8):
                return 1e6
            p_r_grid = pp / (1.0 + np.exp(np.clip(kt * (ro_c - r50_t), -50.0, 50.0)))
            err = 0.0
            for idx in use_indices:
                ob_idx, obs_sf, obs_q = c5_map[idx]
                for lbl, obs, r50_f, k_f in [
                    ("SF", obs_sf, r50_sf, zfail["SF"]["k"]),
                    ("Q",  obs_q,  r50_q,  zfail["Q"]["k"]),
                ]:
                    Hp, Hs = pre_in[ob_idx][lbl]
                    p_zf_grid = 1.0 / (1.0 + np.exp(np.clip(k_f * (rf_c - r50_f), -50.0, 50.0)))
                    H_eff = Hp + fsec * Hs
                    pred = float(np.sum((p_r_grid[:, None] * H_eff) * p_zf_grid[None, :]))
                    err += (pred - obs) ** 2
            err += 0.02 * ((r50_sf - zfail["SF"]["r50"]) / zfail["SF"]["se_r50"]) ** 2
            err += 0.02 * ((r50_q - zfail["Q"]["r50"]) / zfail["Q"]["se_r50"]) ** 2
            err += 0.01 * ((pp - 0.96) / 0.03) ** 2
            return err

        res = optimize.minimize(
            loss, [1.0, 19.95, 0.5, -1.5, zfail["SF"]["r50"], zfail["Q"]["r50"]],
            method="Nelder-Mead", options={"maxiter": 6000},
        )
        logit_pp, r50_t, log_kt, logit_fsec, r50_sf, r50_q = res.x
        return {
            "p_prim": float(0.88 + 0.11 / (1.0 + np.exp(-np.clip(logit_pp, -30, 30)))),
            "r50_t": float(r50_t),
            "k_t": float(1.0 + 3.0 / (1.0 + np.exp(-np.clip(log_kt, -30, 30)))),
            "f_sec": float(0.03 + 0.45 / (1.0 + np.exp(-np.clip(logit_fsec, -30, 30)))),
            "r50_sf": float(r50_sf), "k_sf": float(zfail["SF"]["k"]),
            "r50_q": float(r50_q),   "k_q": float(zfail["Q"]["k"]),
        }

    pars_full = fit_subset([0, 1, 2, 3])
    pars_gs   = fit_subset([1, 2, 3])

    def build_transfer_and_summary(pars):
        T = {"SF": np.zeros((101, 6, 7)), "Q": np.zeros((101, 6, 7))}
        rows = []
        edd_num = {"SF": np.zeros(2), "Q": np.zeros(2)}
        edd_den = {"SF": np.zeros(2), "Q": np.zeros(2)}
        phot_pool = {lbl: {"ro": [], "Mr": [], "gr": [], "sb": [], "rfib": [], "w": []} for lbl in ["SF", "Q"]}

        for tb_idx in range(len(TRUE_BINS)):
            for lbl in ["SF", "Q"]:
                d = bank[tb_idx][lbl]
                p_det = d["p_cat"] * eval_p_spec(d, lbl, pars)

                counts_h = np.bincount(d["host_idx"], minlength=101).astype(float)
                ob = d["obs_bin"]
                for ob_i in range(6):
                    m_ob = ob == ob_i
                    if np.any(m_ob):
                        sums_h = np.bincount(d["host_idx"][m_ob], weights=p_det[m_ob], minlength=101)
                        T[lbl][:, ob_i, tb_idx] = sums_h / np.maximum(1.0, counts_h)
                        if ob_i in (0, 1):
                            wc = float(np.sum(p_det[m_ob])) / len(d["ro"]) * tb_rel_w[tb_idx]
                            edd_den[lbl][ob_i] += wc
                            if tb_idx >= 3:
                                edd_num[lbl][ob_i] += wc
                            sel_idx = np.where(m_ob)[0][::5]
                            if len(sel_idx) > 0:
                                phot_pool[lbl]["ro"].append(d["ro"][sel_idx])
                                phot_pool[lbl]["Mr"].append(d["Mr"][sel_idx])
                                phot_pool[lbl]["gr"].append(d["gr"][sel_idx])
                                phot_pool[lbl]["sb"].append(d["sb"][sel_idx])
                                phot_pool[lbl]["rfib"].append(d["rfib"][sel_idx])
                                phot_pool[lbl]["w"].append(p_det[sel_idx] * tb_rel_w[tb_idx] / len(d["ro"]))

        p_r_grid = pars["p_prim"] / (1.0 + np.exp(np.clip(pars["k_t"] * (ro_c - pars["r50_t"]), -50.0, 50.0)))
        for ob_i, (lo, hi) in enumerate(MASS_BINS):
            tb_i = ob_i + 1
            entry = {"bin": f"[{lo:.3f},{hi:.3f})"}
            for lbl in ["SF", "Q"]:
                d = bank[tb_i][lbl]
                in_box = d["pass_3a"] & d["pass_3b"]
                p_det = d["p_cat"] * eval_p_spec(d, lbl, pars)
                entry[f"S_phot_{lbl}"] = float(np.mean(d["p_cat"]))
                entry[f"S_prim_box_{lbl}"] = float(np.mean(d["p_cat"] * in_box))
                entry[f"S_tot_truebin_{lbl}"] = float(np.mean(p_det))
                eff_obs = float(np.mean(T[lbl][:, ob_i, :] @ tb_rel_w) / tb_rel_w[tb_i])
                entry[f"S_eff_obsbin_{lbl}"] = eff_obs
                if ob_i in pre_in:
                    Hp, Hs = pre_in[ob_i][lbl]
                    r50_f = pars["r50_sf"] if lbl == "SF" else pars["r50_q"]
                    k_f = pars["k_sf"] if lbl == "SF" else pars["k_q"]
                    p_zfc = 1.0 / (1.0 + np.exp(np.clip(k_f * (rf_c - r50_f), -50.0, 50.0)))
                    entry[f"S_spec_given_cat_{lbl}"] = float(
                        np.sum((p_r_grid[:, None] * (Hp + pars["f_sec"] * Hs)) * p_zfc[None, :])
                    )
            entry["odds_ratio_truebin"] = float(entry["S_tot_truebin_SF"] / max(1e-8, entry["S_tot_truebin_Q"]))
            entry["odds_ratio_obsbin"]  = float(entry["S_eff_obsbin_SF"]  / max(1e-8, entry["S_eff_obsbin_Q"]))
            rows.append(entry)

        val_phot = {}
        for lbl, qv in [("SF", 0), ("Q", 1)]:
            ro_a = np.concatenate(phot_pool[lbl]["ro"]); Mr_a = np.concatenate(phot_pool[lbl]["Mr"])
            gr_a = np.concatenate(phot_pool[lbl]["gr"]); sb_a = np.concatenate(phot_pool[lbl]["sb"])
            rf_a = np.concatenate(phot_pool[lbl]["rfib"]); w_a = np.concatenate(phot_pool[lbl]["w"])
            w_a /= max(1e-12, w_a.sum())
            def wmed(x, w):
                ii = np.argsort(x); cs = np.cumsum(w[ii])
                return float(x[ii[min(len(x) - 1, np.searchsorted(cs, 0.5))]])
            act = df3[(df3["log(M*)"] >= 6.0) & (df3["log(M*)"] < 6.75) & (df3["quenched"] == qv)]
            val_phot[lbl] = {
                "pred_med_ro": wmed(ro_a, w_a), "obs_med_ro": float(act["rmag"].median()),
                "pred_frac_Mr_le_m12p3": float(np.sum(w_a[Mr_a <= -12.3])),
                "obs_frac_Mr_le_m12p3": float(np.mean(act["Mr"] <= -12.3)),
                "pred_med_gr": wmed(gr_a, w_a), "obs_med_gr": float(act["gr"].median()),
                "pred_med_sb": wmed(sb_a, w_a), "obs_med_sb": float(act["sb"].median()),
                "pred_med_rfib": wmed(rf_a, w_a), "obs_med_rfib": float(act["rmag-fiber"].median()),
                "n_obs": int(len(act)),
                "eddington_frac_from_ge675_bin0": float(edd_num[lbl][0] / max(1e-12, edd_den[lbl][0])),
                "eddington_frac_from_ge675_bin1": float(edd_num[lbl][1] / max(1e-12, edd_den[lbl][1])),
                "eddington_frac_from_ge675_total": float(np.sum(edd_num[lbl]) / max(1e-12, np.sum(edd_den[lbl]))),
            }
        return rows, T, val_phot

    rows_full, T_full, val_full = build_transfer_and_summary(pars_full)
    rows_gs, T_gs, val_gs = build_transfer_and_summary(pars_gs)
    return pars_full, rows_full, T_full, val_full, pars_gs, rows_gs


def build_host_count_matrices(t1, df3, eh, el_ext, rad_cov, elves_hosts_subset, use_uv=False):
    n_saga = len(t1)
    hid_to_i = {h: i for i, h in enumerate(t1["HOSTID"].values)}
    saga_sf = np.zeros((n_saga, 6), dtype=float)
    saga_q  = np.zeros((n_saga, 6), dtype=float)
    for _, r in df3.iterrows():
        i = hid_to_i[r["HOSTID"]]
        m = r["log(M*)"]
        for b_idx, (lo, hi) in enumerate(MASS_BINS):
            if lo <= m < hi:
                if r["quenched"] == 0:
                    saga_sf[i, b_idx] += 1.0
                else:
                    saga_q[i, b_idx] += 1.0
                break

    eh_sub = eh[eh["Host"].isin(elves_hosts_subset)].reset_index(drop=True)
    n_elv = len(eh_sub)
    elv_sf = np.zeros((n_elv, 6), dtype=float)
    elv_q  = np.zeros((n_elv, 6), dtype=float)
    elv_cov_sf = np.zeros(n_elv, dtype=float)
    elv_cov_q  = np.zeros(n_elv, dtype=float)
    for i, r in eh_sub.iterrows():
        h = r["Host"]
        rc = int(min(300, round(r["rcover"])))
        rc_key = "150" if rc <= 160 else ("200" if rc <= 240 else "300")
        elv_cov_sf[i] = rad_cov["SF"][rc_key]
        elv_cov_q[i]  = rad_cov["Q"][rc_key]
        s = el_ext[(el_ext["Host"] == h) & (el_ext["Rproj"] <= 300.0) & el_ext["ETG_bool"].notna()]
        for _, sat in s.iterrows():
            m = sat["logMs"]
            w = float(sat["Psat"]) if np.isfinite(sat["Psat"]) else 0.0
            if use_uv and np.isfinite(sat["Q_uv"]):
                is_q = (sat["Q_uv"] > 0.5)
            else:
                is_q = bool(sat["ETG_bool"])
            for b_idx, (lo, hi) in enumerate(MASS_BINS):
                if lo <= m < hi:
                    if is_q:
                        elv_q[i, b_idx] += w
                    else:
                        elv_sf[i, b_idx] += w
                    break
    return saga_sf, saga_q, elv_sf, elv_q, elv_cov_sf, elv_cov_q


def smf_truebin_integrals(log_phi75, alpha, log_mc):
    """Integrate Schechter differential SMF over all 7 TRUE_BINS (5.5-10.5)."""
    phi75 = 10.0 ** log_phi75
    dndm = phi75 * (10.0 ** ((alpha + 1.0) * (_TBIN_M - 7.5))) * np.exp(-(10.0 ** (_TBIN_M - log_mc)))
    return np.sum(_TBIN_W * dndm, axis=1)


def host_gamma_poisson_ll(k_mat, gammaln_kp1, mu_mat, disp_r):
    """
    Exact marginalized host-level Gamma-Poisson log-likelihood across cells (axis=1) for each host (axis=0):
      G_h ~ Gamma(shape=r, scale=1/r),  k_{h,c} | G_h ~ Poisson(G_h * mu_{h,c})
      L_h = [Gamma(K_h + r) / Gamma(r)] * r^r / (r + M_h)^(K_h + r) * prod_c [mu_{h,c}^{k_{h,c}} / Gamma(k_{h,c}+1)]
    where K_h = sum_c k_{h,c} and M_h = sum_c mu_{h,c}.
    Exact Poisson limit as r -> inf (disp_r > 1e5).
    """
    mu_mat = np.maximum(mu_mat, 1e-12)
    if disp_r > 1e5:
        return float(np.sum(k_mat * np.log(mu_mat) - mu_mat - gammaln_kp1))
    r = disp_r
    K_h = np.sum(k_mat, axis=1)
    M_h = np.sum(mu_mat, axis=1)
    ll_h = (
        special.gammaln(K_h + r) - special.gammaln(r)
        + r * np.log(r) - (K_h + r) * np.log(r + M_h)
        + np.sum(k_mat * np.log(mu_mat) - gammaln_kp1, axis=1)
    )
    return float(np.sum(ll_h))


def nb_ll_fast(k, gammaln_kp1, mu, disp_r):
    mu = np.maximum(mu, 1e-12)
    if disp_r > 1e5:
        return np.sum(k * np.log(mu) - mu - gammaln_kp1)
    r = disp_r
    lrm = np.log(r + mu)
    return float(
        np.sum(
            special.gammaln(k + r) - special.gammaln(r) - gammaln_kp1
            + r * (np.log(r) - lrm) + k * (np.log(mu) - lrm)
        )
    )


def run_hierarchical_mcmc(
    saga_sf, saga_q, T_sf, T_q,
    elv_sf, elv_q, elv_cov_sf, elv_cov_q,
    mode="joint", model="sigmoid", disp_mode="shared_host",
    n_walkers=32, n_steps=4000, burn_frac=0.35,
    seed=101, sel_sys_sigma=0.15
):
    """
    Fast, converged hierarchical Bayesian MCMC via emcee using Differential Evolution moves
    (DEMove + DESnookerMove) initialized around the MAP estimate.
    T_sf, T_q: (101, 6, 7) forward selection + mass-scatter transfer tensors.
    disp_mode:
      - 'shared_host': single host-level Gamma multiplier G_h ~ Gamma(r_host, 1/r_host) across all 12 (bin, type) cells
      - 'separate_sf_q': independent host-level Gamma multipliers G_{h,SF}, G_{h,Q} ~ Gamma(r_sec, 1/r_sec)
    """
    use_saga = mode in ("saga_only", "joint")
    use_elv  = mode in ("elves_only", "joint")
    n_nuis = 2 if (use_saga and sel_sys_sigma > 0) else 0

    g_ssf = special.gammaln(saga_sf + 1.0)
    g_sq  = special.gammaln(saga_q  + 1.0)
    g_esf = special.gammaln(elv_sf  + 1.0)
    g_eq  = special.gammaln(elv_q   + 1.0)
    saga_both = np.concatenate([saga_sf, saga_q], axis=1)
    g_sboth   = np.concatenate([g_ssf, g_sq], axis=1)
    elv_both  = np.concatenate([elv_sf, elv_q], axis=1)
    g_eboth   = np.concatenate([g_esf, g_eq], axis=1)

    def get_fq_truebins(th):
        if model == "sigmoid":
            fmin, fmax, m50, log_dm = th[3], th[4], th[5], th[6]
            dm = np.exp(log_dm)
            fq_m = fmin + (fmax - fmin) / (1.0 + np.exp(np.clip((_TBIN_M - m50) / dm, -40.0, 40.0)))
            return np.sum(_TBIN_SMF_W0 * fq_m, axis=1)  # shape (7,)
        else:
            # 6 free bins for MASS_BINS (indices 1..6), with buffer bin 0 ([5.5, 6.0]) set equal to bin 1 ([6.0, 6.375])
            fq6 = th[3:9]
            return np.concatenate([[fq6[0]], fq6])

    def log_prob(th):
        log_phi75, alpha, log_mc = th[0], th[1], th[2]
        if not (-1.0 < log_phi75 < 1.5 and -2.1 < alpha < -0.9 and 8.5 < log_mc < 11.2):
            return -np.inf

        if model == "sigmoid":
            fmin, fmax, m50, log_dm, log_r = th[3], th[4], th[5], th[6], th[7]
            if not (0.0 <= fmin <= 0.6 and fmin <= fmax <= 1.0 and 6.2 < m50 < 9.0
                    and np.log(0.15) < log_dm < np.log(2.5) and -1.5 < log_r < 5.0):
                return -np.inf
            nuis = th[8:] if n_nuis else []
        else:
            fq_v = th[3:9]
            log_r = th[9]
            if np.any(fq_v < 0.0) or np.any(fq_v > 1.0) or not (-1.5 < log_r < 5.0):
                return -np.inf
            nuis = th[10:] if n_nuis else []

        lp = -0.5 * ((alpha - (-1.43)) / 0.25) ** 2
        if n_nuis:
            dls_sf, dls_q = nuis[0], nuis[1]
            if abs(dls_sf) > 1.5 or abs(dls_q) > 1.5:
                return -np.inf
            lp += -0.5 * (dls_sf / sel_sys_sigma) ** 2 - 0.5 * (dls_q / sel_sys_sigma) ** 2
            scale_sf = np.array([np.exp(dls_sf), np.exp(dls_sf), np.exp(0.5 * dls_sf), 1.0, 1.0, 1.0])
            scale_q  = np.array([np.exp(dls_q),  np.exp(dls_q),  np.exp(0.5 * dls_q),  1.0, 1.0, 1.0])
        else:
            scale_sf = np.ones(6)
            scale_q  = np.ones(6)

        n_true = smf_truebin_integrals(log_phi75, alpha, log_mc)  # (7,)
        fq_true = get_fq_truebins(th)  # (7,)
        lam_q_true  = n_true * fq_true
        lam_sf_true = n_true * (1.0 - fq_true)
        disp_r = np.exp(log_r)

        if use_saga:
            # Matrix-vector product: (101, 6, 7) @ (7,) -> (101, 6)
            mu_sf = np.einsum("hij,j->hi", T_sf, lam_sf_true) * scale_sf[None, :]
            mu_q  = np.einsum("hij,j->hi", T_q,  lam_q_true)  * scale_q[None, :]
            if disp_mode == "shared_host":
                lp += host_gamma_poisson_ll(saga_both, g_sboth, np.concatenate([mu_sf, mu_q], axis=1), disp_r)
            else:
                lp += host_gamma_poisson_ll(saga_sf, g_ssf, mu_sf, disp_r)
                lp += host_gamma_poisson_ll(saga_q,  g_sq,  mu_q,  disp_r)

        if use_elv:
            # ELVES is complete down to M_V=-9 (logM* ~ 5.7) with no SAGA selection bias
            mu_sf_e = elv_cov_sf[:, None] * lam_sf_true[None, 1:]
            mu_q_e  = elv_cov_q[:, None]  * lam_q_true[None, 1:]
            if disp_mode == "shared_host":
                lp += host_gamma_poisson_ll(elv_both, g_eboth, np.concatenate([mu_sf_e, mu_q_e], axis=1), disp_r)
            else:
                lp += host_gamma_poisson_ll(elv_sf, g_esf, mu_sf_e, disp_r)
                lp += host_gamma_poisson_ll(elv_q,  g_eq,  mu_q_e,  disp_r)

        return lp if np.isfinite(lp) else -np.inf

    if model == "sigmoid":
        p0_init = np.array([0.40, -1.43, 9.8, 0.12, 0.85, 7.35, np.log(0.45), np.log(6.0)])
        p0_sc   = np.array([0.03,  0.04, 0.08, 0.02, 0.04, 0.08, 0.08,         0.20])
    else:
        p0_init = np.array([0.40, -1.43, 9.8, 0.83, 0.78, 0.70, 0.55, 0.35, 0.15, np.log(6.0)])
        p0_sc   = np.array([0.03,  0.04, 0.08, 0.04, 0.04, 0.04, 0.04, 0.04, 0.03, 0.20])
    if n_nuis:
        p0_init = np.concatenate([p0_init, [0.0, 0.0]])
        p0_sc   = np.concatenate([p0_sc,   [0.04, 0.04]])

    # Find approximate MAP for tight, clean initialization
    res_map = optimize.minimize(
        lambda x: -log_prob(x) if np.isfinite(log_prob(x)) else 1e12,
        p0_init, method="Nelder-Mead", options={"maxiter": 1500},
    )
    center = res_map.x if np.isfinite(log_prob(res_map.x)) else p0_init

    ndim = len(center)
    rng = np.random.default_rng(seed)
    p0 = np.zeros((n_walkers, ndim))
    for w in range(n_walkers):
        cand = center + rng.normal(size=ndim) * (0.5 * p0_sc)
        tries = 0
        while not np.isfinite(log_prob(cand)):
            cand = center + rng.normal(size=ndim) * (0.15 * p0_sc)
            tries += 1
            if tries > 50:
                cand = center.copy()
                break
        p0[w] = cand

    moves = [(emcee.moves.DEMove(), 0.7), (emcee.moves.DESnookerMove(), 0.3)]
    sampler = emcee.EnsembleSampler(n_walkers, ndim, log_prob, moves=moves)
    sampler.run_mcmc(p0, n_steps, progress=False)

    burn = int(burn_frac * n_steps)
    chain = sampler.get_chain(discard=burn)
    flat = chain.reshape(-1, ndim)

    # Split-chain Gelman-Rubin R-hat
    half = chain.shape[0] // 2
    sub = np.concatenate([chain[:half], chain[half:2 * half]], axis=1)
    m_c = sub.mean(axis=0)
    v_c = sub.var(axis=0, ddof=1)
    W_var = v_c.mean(axis=0)
    B_var = half * m_c.var(axis=0, ddof=1)
    var_hat = ((half - 1.0) / half) * W_var + B_var / half
    rhat = np.sqrt(var_hat / np.maximum(1e-12, W_var))
    try:
        tau = sampler.get_autocorr_time(quiet=True)
        tau_max = float(np.nanmax(tau))
    except Exception:
        tau_max = float("nan")
    ess_min = float(flat.shape[0] / max(1.0, tau_max)) if np.isfinite(tau_max) else float(flat.shape[0] / 50.0)

    idx_sub = np.linspace(0, len(flat) - 1, min(4000, len(flat)), dtype=int)
    draws = flat[idx_sub]
    fq_60_675 = np.zeros(len(draws))
    lam_sf_60_675 = np.zeros(len(draws))
    lam_q_60_675 = np.zeros(len(draws))
    lam_sf_60_85 = np.zeros(len(draws))
    lam_q_60_85 = np.zeros(len(draws))
    fq_bins_all = np.zeros((len(draws), 6))
    lam_sf_all = np.zeros((len(draws), 6))
    lam_q_all  = np.zeros((len(draws), 6))
    disp_r_all = np.zeros(len(draws))

    for j, th in enumerate(draws):
        nt = smf_truebin_integrals(th[0], th[1], th[2])[1:]  # 6 bins [6.0, 10.5]
        fqb = get_fq_truebins(th)[1:]
        lq = nt * fqb
        lsf = nt * (1.0 - fqb)
        fq_bins_all[j] = fqb
        lam_sf_all[j] = lsf
        lam_q_all[j] = lq
        lam_sf_60_675[j] = lsf[0] + lsf[1]
        lam_q_60_675[j]  = lq[0] + lq[1]
        fq_60_675[j] = lam_q_60_675[j] / (lam_q_60_675[j] + lam_sf_60_675[j])
        lam_sf_60_85[j] = np.sum(lsf[:5])
        lam_q_60_85[j]  = np.sum(lq[:5])
        disp_r_all[j] = np.exp(th[7] if model == "sigmoid" else th[9])

    def qsum(arr):
        p2, p16, p50, p84, p98 = np.percentile(arr, [2.5, 16.0, 50.0, 84.0, 97.5])
        return {"med": float(p50), "lo68": float(p16), "hi68": float(p84), "lo95": float(p2), "hi95": float(p98)}

    summary = {
        "mode": mode, "model": model, "disp_mode": disp_mode, "n_steps": n_steps, "n_walkers": n_walkers,
        "accept_frac": float(np.mean(sampler.acceptance_fraction)),
        "max_rhat": float(np.max(rhat)), "tau_max": tau_max, "ess_min": ess_min,
        "log_phi75": qsum(draws[:, 0]), "alpha": qsum(draws[:, 1]), "log_mc": qsum(draws[:, 2]),
        "disp_r_nb": qsum(disp_r_all),
        "fq_60_675": qsum(fq_60_675),
        "lam_sf_60_675": qsum(lam_sf_60_675),
        "lam_q_60_675": qsum(lam_q_60_675),
        "lam_tot_60_675": qsum(lam_sf_60_675 + lam_q_60_675),
        "lam_sf_60_85": qsum(lam_sf_60_85),
        "lam_q_60_85": qsum(lam_q_60_85),
        "fq_bins": [qsum(fq_bins_all[:, b]) for b in range(6)],
        "lam_sf_bins": [qsum(lam_sf_all[:, b]) for b in range(6)],
        "lam_q_bins": [qsum(lam_q_all[:, b]) for b in range(6)],
    }
    if model == "sigmoid":
        summary["f_max"] = qsum(draws[:, 4])
        summary["f_min"] = qsum(draws[:, 3])
        summary["m50"]   = qsum(draws[:, 5])
    return summary, {
        "fq_60_675": fq_60_675, "lam_sf_60_675": lam_sf_60_675, "lam_q_60_675": lam_q_60_675,
        "lam_sf_bins": lam_sf_all, "lam_q_bins": lam_q_all, "fq_bins": fq_bins_all,
        "disp_r": disp_r_all,
    }


def run_lg_3d_projection(lv, n_view=100000, sigma_v=100.0, seed=2026):
    ra = np.deg2rad(lv["ra"].values)
    dec = np.deg2rad(lv["dec"].values)
    D = lv["distance"].values
    pos = np.column_stack([D * np.cos(dec) * np.cos(ra), D * np.cos(dec) * np.sin(ra), D * np.sin(dec)])

    ra_gc, dec_gc, D_gc = np.deg2rad(266.4168), np.deg2rad(-29.0078), 8.18
    pos_mw = np.array([D_gc * np.cos(dec_gc) * np.cos(ra_gc), D_gc * np.cos(dec_gc) * np.sin(ra_gc), D_gc * np.sin(dec_gc)])
    ra_m31, dec_m31, D_m31 = np.deg2rad(10.6847), np.deg2rad(41.2687), 776.0
    pos_m31 = np.array([D_m31 * np.cos(dec_m31) * np.cos(ra_m31), D_m31 * np.cos(dec_m31) * np.sin(ra_m31), D_m31 * np.sin(dec_m31)])

    lv = lv.copy()
    lv["x_h"], lv["y_h"], lv["z_h"] = pos[:, 0], pos[:, 1], pos[:, 2]
    lv["r_mw"] = np.linalg.norm(pos - pos_mw, axis=1)
    lv["r_m31"] = np.linalg.norm(pos - pos_m31, axis=1)

    rng = np.random.default_rng(seed)
    u = rng.normal(size=(n_view, 3))
    u /= np.linalg.norm(u, axis=1, keepdims=True)

    dtrans_names = {"Phoenix", "LGS 3"}
    out = {}
    for hname, hpos, rcol in [("MW", pos_mw, "r_mw"), ("M31", pos_m31, "r_m31")]:
        cand = lv[(lv[rcol] < 4500.0) & (lv[rcol] > 1.0) & (lv["mass_stellar"] >= 6.0) & (lv["mass_stellar"] < 6.75)].copy()
        rel = cand[["x_h", "y_h", "z_h"]].values - hpos[None, :]
        d_los = rel @ u.T
        r2 = np.sum(rel ** 2, axis=1)[:, None]
        r_proj = np.sqrt(np.maximum(0.0, r2 - d_los ** 2))
        dv_los = 0.070 * d_los + (rng.normal(0.0, sigma_v, size=d_los.shape) if sigma_v > 0 else 0.0)
        in_cyl = (r_proj < 300.0) & (np.abs(dv_los) < 275.0)

        is_3d = cand[rcol].values <= 300.0
        is_hi = cand["mass_HI"].notna().values
        is_active_sf = is_hi & (~cand["name"].isin(dtrans_names).values)
        is_sb = cand["surface_brightness_rhalf"].fillna(24.5).values < 27.5

        n_sf_hi = np.sum(in_cyl[is_hi], axis=0)
        n_sf_hi_int = np.sum(in_cyl[is_hi & (~is_3d)], axis=0)
        n_sf_act = np.sum(in_cyl[is_active_sf], axis=0)
        n_sf_act_int = np.sum(in_cyl[is_active_sf & (~is_3d)], axis=0)
        n_tot_sb = np.sum(in_cyl[is_sb], axis=0)
        n_sf_hi_sb = np.sum(in_cyl[is_hi & is_sb], axis=0)

        out[hname] = {
            "true_3d_tot": int(np.sum(is_3d)),
            "true_3d_tot_sb": int(np.sum(is_3d & is_sb)),
            "true_3d_sf_hi": int(np.sum(is_3d & is_hi)),
            "true_3d_sf_active": int(np.sum(is_3d & is_active_sf)),
            "cyl_mean_tot_sb": float(np.mean(n_tot_sb)),
            "cyl_mean_sf_hi": float(np.mean(n_sf_hi)),
            "cyl_mean_sf_hi_interloper": float(np.mean(n_sf_hi_int)),
            "cyl_p_ge1_sf_hi": float(np.mean(n_sf_hi >= 1)),
            "cyl_mean_sf_active": float(np.mean(n_sf_act)),
            "cyl_mean_sf_active_interloper": float(np.mean(n_sf_act_int)),
            "cyl_p_ge1_sf_active": float(np.mean(n_sf_act >= 1)),
            "cyl_fq_hi_sb": float(1.0 - np.sum(n_sf_hi_sb) / max(1, np.sum(n_tot_sb))),
        }
    return out


def compute_field_interloper_analytic():
    """
    Analytical + numerical 2-halo + background field dwarf interloper expectation in SAGA's
    cylinder (R_proj <= 0.3 Mpc, |dv| <= 275 km/s -> L_los = +/- 3.93 Mpc at H0=70)
    strictly outside the 3D virial sphere (r_3D > 0.30 Mpc).
    Uses Baldry+2012 / Driver+2022 / SAGAbg III (2509.20444) low-mass field SMF:
    dN/(dV dlog10 M*) = ln(10) * phi_2 * 10^((alpha+1)*(m - M*)) with phi_2 = 0.79e-3 Mpc^-3 (M*=10^10.66, alpha=-1.44 to -1.48),
    ELVES-Field (2602.16778) f_SF^field = 0.70, and physical halo-softened dwarf-MW 2-halo
    cross-correlation xi_2h(r) = b_mw * b_dw * ((r^2 + r_s^2)^(1/2) / r_0)^(-1.8) with
    r_s = 0.5 Mpc (2-halo exclusion/transition scale), b_mw*b_dw = 0.65, r_0 in {0 (unclustered), 2.5, 3.5} Mpc.
    """
    R = 0.30
    L = 275.0 / 70.0
    V_cyl = np.pi * R ** 2 * (2.0 * L)
    r_grid = np.linspace(0.0, R, 400)
    z_grid = np.linspace(0.0, L, 1200)
    rr, zz = np.meshgrid(r_grid, z_grid, indexing="ij")
    d3 = np.sqrt(rr ** 2 + zz ** 2)
    mask = d3 > 0.30
    dr = r_grid[1] - r_grid[0]; dz = z_grid[1] - z_grid[0]
    dV = 2.0 * np.pi * rr * dr * dz * 2.0
    V_out = float(np.sum(dV[mask]))

    m_g = np.linspace(6.0, 6.75, 500)
    # Note: Driver+2022 / Baldry+2012 low-mass Schechter phi_2 = 0.79e-3 Mpc^-3 dex^-1 (already per dex vs *ln10):
    # At M*=10^6-10^6.75, Driver+2022 gives n_field ~ 0.05-0.09 Mpc^-3 (consistent with LVDB 11 dwarfs in 65 Mpc^3 / overdensity ~2)
    phi_field_lo = float(np.trapezoid(0.79e-3 * 10.0 ** (-0.44 * (m_g - 10.66)), m_g))
    phi_field_hi = float(np.trapezoid(np.log(10) * 0.79e-3 * 10.0 ** (-0.44 * (m_g - 10.66)), m_g))
    f_sf_field = 0.70

    res = {"V_cyl_Mpc3": float(V_cyl), "V_out_vir_Mpc3": V_out, "phi_field_lo": phi_field_lo, "phi_field_hi": phi_field_hi}
    for r0 in [0.0, 2.5, 3.5]:
        if r0 == 0.0:
            v_eff = V_out
        else:
            r_eff = np.sqrt(d3 ** 2 + 0.5 ** 2)
            xi = 0.65 * (r_eff / r0) ** (-1.8)
            v_eff = float(np.sum(dV[mask] * (1.0 + xi[mask])))
        res[f"r0_{r0:.1f}Mpc"] = {
            "V_eff_Mpc3": v_eff,
            "boost_factor": float(v_eff / V_out),
            "N_sf_interloper_lo": float(v_eff * phi_field_lo * f_sf_field),
            "N_sf_interloper_hi": float(v_eff * phi_field_hi * f_sf_field),
        }
    return res


def posterior_predictive_lg_tests(post_draws, rad_cov, disp_mode="shared_host", seed=999):
    rng = np.random.default_rng(seed)
    n_rep = 20

    lam_sf_p = np.repeat(post_draws["lam_sf_60_675"], n_rep)
    lam_q_p  = np.repeat(post_draws["lam_q_60_675"], n_rep)
    fq_p     = np.repeat(post_draws["fq_60_675"], n_rep)
    r_nb     = np.repeat(post_draws["disp_r"], n_rep)

    # Consistent host-level Gamma multipliers matching the likelihood (disp_mode)
    g_h1 = rng.gamma(shape=r_nb, scale=1.0 / r_nb)
    g_h2 = rng.gamma(shape=r_nb, scale=1.0 / r_nb)
    if disp_mode == "separate_sf_q":
        g_q1 = rng.gamma(shape=r_nb, scale=1.0 / r_nb)
        g_q2 = rng.gamma(shape=r_nb, scale=1.0 / r_nb)
        # Per-host SF fraction under separate SF/Q Gamma multipliers -> Beta-Binomial conditional scatter
        p_sf_1h = (g_h1 * lam_sf_p) / np.maximum(1e-12, g_h1 * lam_sf_p + g_q1 * lam_q_p)
        p_sf_2h = ((g_h1 + g_h2) * lam_sf_p) / np.maximum(1e-12, (g_h1 + g_h2) * lam_sf_p + (g_q1 + g_q2) * lam_q_p)
    else:
        g_q1, g_q2 = g_h1, g_h2
        # Under shared host multiplier G_h, G_h cancels in N_SF | N_tot -> exact Binomial(N_tot, 1 - f_q)
        p_sf_1h = 1.0 - fq_p
        p_sf_2h = 1.0 - fq_p

    n_sf_1h_nb     = rng.poisson(lam_sf_p * g_h1)
    n_sf_2h_nb     = rng.poisson(lam_sf_p * (g_h1 + g_h2))
    n_sf_1h_pois   = rng.poisson(lam_sf_p)
    n_sf_2h_pois   = rng.poisson(2.0 * lam_sf_p)
    n_sf_1h_150_nb = rng.poisson(lam_sf_p * rad_cov["SF"]["150"] * g_h1)

    lam_sf_85 = np.repeat(np.sum(post_draws["lam_sf_bins"][:, :5], axis=1), n_rep)
    lam_q_85  = np.repeat(np.sum(post_draws["lam_q_bins"][:, :5], axis=1), n_rep)
    if disp_mode == "separate_sf_q":
        p_sf_85_1h = (g_h1 * lam_sf_85) / np.maximum(1e-12, g_h1 * lam_sf_85 + g_q1 * lam_q_85)
        p_sf_85_2h = ((g_h1 + g_h2) * lam_sf_85) / np.maximum(1e-12, (g_h1 + g_h2) * lam_sf_85 + (g_q1 + g_q2) * lam_q_85)
    else:
        p_sf_85_1h = lam_sf_85 / (lam_q_85 + lam_sf_85)
        p_sf_85_2h = p_sf_85_1h

    n_sf_85_1h_nb   = rng.poisson(lam_sf_85 * g_h1)
    n_sf_85_2h_nb   = rng.poisson(lam_sf_85 * (g_h1 + g_h2))
    n_sf_85_1h_pois = rng.poisson(lam_sf_85)
    n_sf_85_2h_pois = rng.poisson(2.0 * lam_sf_85)

    lam_sf_mid = np.repeat(np.sum(post_draws["lam_sf_bins"][:, 2:5], axis=1), n_rep)
    n_sf_mid_1h_nb = rng.poisson(lam_sf_mid * g_h1)
    n_sf_mid_2h_nb = rng.poisson(lam_sf_mid * (g_h1 + g_h2))

    def cond_p(n_sf_obs, n_tot_obs, p_sf_arr):
        return float(np.mean(stats.binom.cdf(n_sf_obs, n_tot_obs, p_sf_arr)))

    return {
        "disp_mode": disp_mode,
        "bin_60_675": {
            "MW_uncond_Nsf0_NB": float(np.mean(n_sf_1h_nb == 0)),
            "MW_uncond_Nsf0_Pois": float(np.mean(n_sf_1h_pois == 0)),
            "MW_cond_0of2_SBcut": cond_p(0, 2, p_sf_1h),
            "MW_cond_0of3_all": cond_p(0, 3, p_sf_1h),
            "M31_uncond_Nsf_le1_NB": float(np.mean(n_sf_1h_nb <= 1)),
            "M31_cond_1of5_LGS3_SF": cond_p(1, 5, p_sf_1h),
            "M31_cond_0of5_LGS3_Q": cond_p(0, 5, p_sf_1h),
            "M31_cond_0of3_SBcut_LGS3_Q": cond_p(0, 3, p_sf_1h),
            "LG_2host_Nsf_le1_NB": float(np.mean(n_sf_2h_nb <= 1)),
            "LG_2host_Nsf_le1_Pois": float(np.mean(n_sf_2h_pois <= 1)),
            "LG_2host_Nsf0_NB": float(np.mean(n_sf_2h_nb == 0)),
            "LG_2host_Nsf0_Pois": float(np.mean(n_sf_2h_pois == 0)),
            "LG_cond_1of8_LGS3_SF": cond_p(1, 8, p_sf_2h),
            "LG_cond_1of5_SBcut_LGS3_SF": cond_p(1, 5, p_sf_2h),
            "LG_cond_0of8_LGS3_Q": cond_p(0, 8, p_sf_2h),
            "LG_cond_0of5_SBcut_LGS3_Q": cond_p(0, 5, p_sf_2h),
            "MW_inner150_Nsf0_NB": float(np.mean(n_sf_1h_150_nb == 0)),
        },
        "bin_675_850": {
            "MW_uncond_Nsf0_NB": float(np.mean(n_sf_mid_1h_nb == 0)),
            "LG_2host_Nsf_le1_NB": float(np.mean(n_sf_mid_2h_nb <= 1)),
        },
        "bin_600_850_joint": {
            "MW_uncond_Nsf0_NB": float(np.mean(n_sf_85_1h_nb == 0)),
            "MW_uncond_Nsf0_Pois": float(np.mean(n_sf_85_1h_pois == 0)),
            "MW_cond_0of6": cond_p(0, 6, p_sf_85_1h),
            "LG_2host_Nsf_le2_NB": float(np.mean(n_sf_85_2h_nb <= 2)),
            "LG_2host_Nsf_le1_NB": float(np.mean(n_sf_85_2h_nb <= 1)),
            "LG_2host_Nsf_le1_Pois": float(np.mean(n_sf_85_2h_pois <= 1)),
            "LG_cond_2of18_LGS3_SF": cond_p(2, 18, p_sf_85_2h),
            "LG_cond_1of18_LGS3_Q": cond_p(1, 18, p_sf_85_2h),
        },
    }


def host_property_and_radial_tests(t1, df3, df4, eh, el_ext):
    r_saga_part_sf = df3.loc[(df3["log(M*)"] >= 6.0) & (df3["log(M*)"] < 6.75) & (df3["quenched"] == 0), "Rhost"].values
    r_elv_low_sf = el_ext.loc[(el_ext["Conf_bool"] == True) & (el_ext["logMs"] >= 6.0) & (el_ext["logMs"] < 6.75) & (el_ext["ETG_bool"] == False), "Rproj"].values
    r_elv_low_q  = el_ext.loc[(el_ext["Conf_bool"] == True) & (el_ext["logMs"] >= 6.0) & (el_ext["logMs"] < 6.75) & (el_ext["ETG_bool"] == True), "Rproj"].values

    ks_saga_unif = stats.kstest(r_saga_part_sf / 300.0, lambda x: x ** 2)
    ks_elv_sf_unif = stats.kstest(r_elv_low_sf / 300.0, lambda x: x ** 2)
    ks_elv_q_unif = stats.kstest(r_elv_low_q / 300.0, lambda x: x ** 2)
    mw_elv_sf_vs_q = stats.mannwhitneyu(r_elv_low_sf, r_elv_low_q, alternative="greater")
    mw_saga_sf_vs_elvq = stats.mannwhitneyu(r_saga_part_sf, r_elv_low_q, alternative="greater")
    mw_saga_vs_elvsf = stats.mannwhitneyu(r_saga_part_sf, r_elv_low_sf, alternative="two-sided")

    h = t1[["HOSTID", "Dist", "log(Mhalo)", "KsMag", "count-MW", "sep-MW", "log(M*)-1s"]].copy()
    for lo, hi, tag in [(6.0, 6.75, "part"), (6.75, 7.5, "silv"), (7.5, 8.5, "gold85")]:
        for qv, qtag in [(0, "sf"), (1, "q")]:
            cnt = df3[(df3["log(M*)"] >= lo) & (df3["log(M*)"] < hi) & (df3["quenched"] == qv)].groupby("HOSTID").size()
            h[f"{tag}_{qtag}"] = h["HOSTID"].map(cnt).fillna(0).astype(int)
    h["paired"] = (h["count-MW"] >= 1).astype(int)
    h["has_LMC"] = (h["log(M*)-1s"].fillna(0) >= 8.5).astype(int)

    saga_corr = {}
    for col in ["Dist", "log(Mhalo)", "KsMag", "paired", "has_LMC"]:
        saga_corr[col] = {}
        for ycol in ["part_sf", "silv_sf", "silv_q"]:
            r, p = stats.spearmanr(h[col], h[ycol])
            saga_corr[col][ycol] = {"rho": float(r), "p": float(p)}

    paired_sf = h.loc[h["paired"] == 1, "part_sf"]
    iso_sf = h.loc[h["paired"] == 0, "part_sf"]
    med_mh = float(h["log(Mhalo)"].median())
    hi_mh_sf = h.loc[h["log(Mhalo)"] >= med_mh, "part_sf"]
    lo_mh_sf = h.loc[h["log(Mhalo)"] < med_mh, "part_sf"]

    eh19 = eh[(~eh["Host"].isin(["MW", "M31", "NGC3621"])) & (eh["rcover"] >= 300.0)].copy()
    rows = []
    for _, r in eh19.iterrows():
        s = el_ext[(el_ext["Host"] == r["Host"]) & (el_ext["Rproj"] <= 300.0) & (el_ext["logMs"] >= 6.0) & (el_ext["logMs"] < 6.75) & el_ext["ETG_bool"].notna()]
        sf_w = float(s.loc[s["ETG_bool"] == False, "Psat"].sum())
        q_w  = float(s.loc[s["ETG_bool"] == True,  "Psat"].sum())
        sf_c = int(((s["ETG_bool"] == False) & (s["Conf_bool"] == True)).sum())
        rows.append({"Host": r["Host"], "MKs": r["MKs"], "MKs_grp": r["MKs_grp"], "logMs_host": r["logMs_host"],
                     "group_delta": r["MKs"] - r["MKs_grp"], "SF_wt": sf_w, "Q_wt": q_w, "SF_c": sf_c})
    e19_df = pd.DataFrame(rows)
    elv_corr = {}
    for col in ["MKs", "MKs_grp", "logMs_host", "group_delta"]:
        r1, p1 = stats.spearmanr(e19_df[col], e19_df["SF_wt"])
        r2, p2 = stats.spearmanr(e19_df[col], e19_df["Q_wt"])
        elv_corr[col] = {"SF_wt": {"rho": float(r1), "p": float(p1)}, "Q_wt": {"rho": float(r2), "p": float(p2)}}

    return {
        "radial_tests": {
            "saga_part_sf_med_Rproj": float(np.median(r_saga_part_sf)),
            "saga_part_sf_frac_gt150": float(np.mean(r_saga_part_sf > 150.0)),
            "saga_part_sf_ks_vs_uniform_area_p": float(ks_saga_unif.pvalue),
            "elves_low_sf_med_Rproj": float(np.median(r_elv_low_sf)),
            "elves_low_sf_frac_gt150": float(np.mean(r_elv_low_sf > 150.0)),
            "elves_low_sf_ks_vs_uniform_area_p": float(ks_elv_sf_unif.pvalue),
            "elves_low_q_med_Rproj": float(np.median(r_elv_low_q)),
            "elves_low_q_frac_gt150": float(np.mean(r_elv_low_q > 150.0)),
            "elves_low_q_ks_vs_uniform_area_p": float(ks_elv_q_unif.pvalue),
            "mw_elves_sf_gt_q_p": float(mw_elv_sf_vs_q.pvalue),
            "mw_saga_sf_gt_elves_q_p": float(mw_saga_sf_vs_elvq.pvalue),
            "mw_saga_sf_vs_elves_sf_p": float(mw_saga_vs_elvsf.pvalue),
        },
        "saga_host_correlations": saga_corr,
        "saga_splits": {
            "paired_N": int(len(paired_sf)), "paired_part_SF_per_host": float(paired_sf.mean()),
            "isolated_N": int(len(iso_sf)), "isolated_part_SF_per_host": float(iso_sf.mean()),
            "paired_vs_iso_mwu_p": float(stats.mannwhitneyu(paired_sf, iso_sf).pvalue),
            "hi_Mhalo_part_SF_per_host": float(hi_mh_sf.mean()),
            "lo_Mhalo_part_SF_per_host": float(lo_mh_sf.mean()),
            "Mhalo_split_mwu_p": float(stats.mannwhitneyu(hi_mh_sf, lo_mh_sf).pvalue),
        },
        "elves19_host_stats": {
            "n_hosts": int(len(e19_df)),
            "frac_zero_SF_confirmed": float(np.mean(e19_df["SF_c"] == 0)),
            "n_zero_SF_confirmed": int(np.sum(e19_df["SF_c"] == 0)),
            "frac_zero_SF_weighted": float(np.mean(e19_df["SF_wt"] == 0)),
            "n_zero_SF_weighted": int(np.sum(e19_df["SF_wt"] == 0)),
            "mean_SF_wt": float(e19_df["SF_wt"].mean()),
            "var_SF_wt": float(e19_df["SF_wt"].var(ddof=1)),
            "mean_Q_wt": float(e19_df["Q_wt"].mean()),
            "var_Q_wt": float(e19_df["Q_wt"].var(ddof=1)),
        },
        "elves19_host_correlations": elv_corr,
    }


def compute_catalog_diagnostics(t1, df3, df4, eh, el_ext, lv):
    """
    Lightweight reproducibility diagnostics verifying every catalog-level number reported in solution.md:
      - SAGA III Table C4 Eq. 3b color-cut failure rates below log(M*)<7.5 under three sigma_gr estimators
        (noting Table C4 omits e_gr)
      - SAGA III Table C3 NUV SFR calibration constant (log_sfr_NUV + 0.4*NUVmag - 2*log10(Dist))
      - SAGA III Eq. 5 mass-estimator validation on Table C3
      - ELVES FUV/NUV harmonization vs ETG/LTG morphology in [6.0, 6.75)
      - Exact LVDB MW & M31 satellite inventories in [6.0, 6.75) within r_3D <= 300 kpc (with & without SB<27.5 cut)
    """
    # 1. Table C4 Eq. 3b failure rates below log(M*) < 7.5
    c4_low = df4[df4["log(M*)"] < 7.5].copy()
    ro = c4_low["rmag"].values
    gr = c4_low["gr"].values
    sig_gr_mod = np.clip(0.02 * 10.0 ** (0.25 * (ro - 19.0)), 0.01, 0.15)
    sig_gr_er  = c4_low["e_rmag"].fillna(0.0).values
    c4_eq3b = {}
    for qv, lbl in [(1, "Q"), (0, "SF")]:
        m = (c4_low["quenched"].values == qv)
        n_tot = int(np.sum(m))
        f_mod = int(np.sum((gr[m] - sig_gr_mod[m] + 0.06 * (ro[m] - 14.0)) >= 0.9))
        f_raw = int(np.sum((gr[m] + 0.06 * (ro[m] - 14.0)) >= 0.9))
        f_er  = int(np.sum((gr[m] - sig_gr_er[m] + 0.06 * (ro[m] - 14.0)) >= 0.9))
        c4_eq3b[lbl] = {
            "n_below_7p5": n_tot,
            "fail_modeled_sigma_gr": f_mod, "frac_modeled_sigma_gr": float(f_mod / max(1, n_tot)),
            "fail_zero_sigma_gr": f_raw,    "frac_zero_sigma_gr": float(f_raw / max(1, n_tot)),
            "fail_ermag_sigma_gr": f_er,    "frac_ermag_sigma_gr": float(f_er / max(1, n_tot)),
        }

    # 2. Table C3 NUV SFR calibration constant
    c3_nuv = df3[(df3["f_NUVmag"] == 1) & df3["NUVmag"].notna() & df3["log(sfr)NUV"].notna()].copy()
    const_nuv = c3_nuv["log(sfr)NUV"].values + 0.4 * c3_nuv["NUVmag"].values - 2.0 * np.log10(c3_nuv["Dist"].values)
    nuv_cal = {
        "n_det": int(len(const_nuv)),
        "mean_const": float(np.mean(const_nuv)),
        "std_const": float(np.std(const_nuv, ddof=1)),
        "se_const": float(np.std(const_nuv, ddof=1) / np.sqrt(len(const_nuv))),
    }

    # 3. SAGA III Eq. 5 mass estimator check on Table C3
    logm_eq5 = 1.254 + 1.098 * df3["gr"].values - 0.4 * df3["Mr"].values
    dm_eq5 = logm_eq5 - df3["log(M*)"].values
    eq5_check = {
        "n_c3": int(len(df3)),
        "mean_resid": float(np.mean(dm_eq5)),
        "rms_resid": float(np.sqrt(np.mean(dm_eq5 ** 2))),
        "max_abs_resid": float(np.max(np.abs(dm_eq5))),
    }

    # 4. ELVES FUV/NUV harmonization vs ETG/LTG in [6.0, 6.75)
    el_low_uv = el_ext[
        (el_ext["logMs"] >= 6.0) & (el_ext["logMs"] < 6.75)
        & el_ext["ETG_bool"].notna() & el_ext["Q_uv"].notna()
    ].copy()
    nuv_det = el_low_uv["NUV_det"].fillna(False).astype(bool)
    raw_sf_nuv = nuv_det & (el_low_uv["log_ssfr_nuv"] > -11.0)
    etg_m = el_low_uv["ETG_bool"].values.astype(bool)
    q_uv_m = (el_low_uv["Q_uv"].values > 0.5)
    elves_uv_diag = {
        "n_with_galex_60_675": int(len(el_low_uv)),
        "n_etg": int(np.sum(etg_m)),
        "n_etg_misclassified_raw_ssfr_m11": int(np.sum(etg_m & raw_sf_nuv.values)),
        "n_harmonized_agree_with_morph": int(np.sum(etg_m == q_uv_m)),
        "frac_harmonized_agree_with_morph": float(np.mean(etg_m == q_uv_m)),
    }

    # 5. LVDB exact MW & M31 satellite inventory in [6.0, 6.75) within r_3D <= 300 kpc
    ra = np.deg2rad(lv["ra"].values); dec = np.deg2rad(lv["dec"].values); D = lv["distance"].values
    pos = np.column_stack([D * np.cos(dec) * np.cos(ra), D * np.cos(dec) * np.sin(ra), D * np.sin(dec)])
    pos_mw = np.array([
        8.18 * np.cos(np.deg2rad(-29.0078)) * np.cos(np.deg2rad(266.4168)),
        8.18 * np.cos(np.deg2rad(-29.0078)) * np.sin(np.deg2rad(266.4168)),
        8.18 * np.sin(np.deg2rad(-29.0078)),
    ])
    pos_m31 = np.array([
        776.0 * np.cos(np.deg2rad(41.2687)) * np.cos(np.deg2rad(10.6847)),
        776.0 * np.cos(np.deg2rad(41.2687)) * np.sin(np.deg2rad(10.6847)),
        776.0 * np.sin(np.deg2rad(41.2687)),
    ])
    lg_inv = {}
    for hname, hpos in [("MW", pos_mw), ("M31", pos_m31)]:
        r3d = np.linalg.norm(pos - hpos[None, :], axis=1)
        m = (r3d > 1.0) & (r3d <= 300.0) & (lv["mass_stellar"].values >= 6.0) & (lv["mass_stellar"].values < 6.75)
        sub_lg = lv.loc[m].copy()
        sub_lg["r3d"] = r3d[m]
        sb_vals = sub_lg["surface_brightness_rhalf"].fillna(24.5).values
        sb_pass = sb_vals < 27.5
        lg_inv[hname] = {
            "n_all": int(len(sub_lg)),
            "n_sb_lt_27p5": int(np.sum(sb_pass)),
            "all_names": sub_lg["name"].tolist(),
            "sb_lt_27p5_names": sub_lg.loc[sb_pass, "name"].tolist(),
        }
    lg_inv["LG_total_all"] = lg_inv["MW"]["n_all"] + lg_inv["M31"]["n_all"]
    lg_inv["LG_total_sb_lt_27p5"] = lg_inv["MW"]["n_sb_lt_27p5"] + lg_inv["M31"]["n_sb_lt_27p5"]

    return {
        "saga_c4_eq3b_below_7p5": c4_eq3b,
        "saga_c3_nuv_calibration": nuv_cal,
        "saga_c3_eq5_check": eq5_check,
        "elves_uv_harmonization_60_675": elves_uv_diag,
        "lvdb_lg_inventory_60_675": lg_inv,
    }


def run_limiting_case_tests(t1, elv_phot, rfib_rel):
    # Test 1: Zero selection bias (S_tot=1, no scatter) -> Beta(4, 16) analytic median for 3 Q / 18 total
    syn_sf = np.zeros((101, 1)); syn_q = np.zeros((101, 1))
    syn_sf[:15, 0] = 1.0; syn_q[:3, 0] = 1.0
    g_sf = special.gammaln(syn_sf + 1.0); g_q = special.gammaln(syn_q + 1.0)
    analytic_med = float(stats.beta.ppf(0.5, 4, 16))
    fq_g = np.linspace(0.001, 0.999, 2000)
    lam_tot = 18.0 / 101.0
    lp = np.array([
        host_gamma_poisson_ll(
            np.concatenate([syn_q, syn_sf], axis=1),
            np.concatenate([g_q, g_sf], axis=1),
            np.column_stack([np.full(101, lam_tot * f), np.full(101, lam_tot * (1.0 - f))]),
            1e6,
        )
        for f in fq_g
    ])
    p = np.exp(lp - lp.max()); cdf = np.cumsum(p) / np.sum(p)
    grid_med = float(fq_g[np.searchsorted(cdf, 0.5)])

    # Test 2: Zero distance (d_scale=0.01 -> DM shifted by -10 mag): flux cut S_mag -> 1.000 while SB cut remains distance-invariant
    bank_d0 = simulate_saga_selection_bank(
        t1["DistMod"].values, elv_phot, rfib_rel, n_mc=20000, sigma_logm=0.0, d_scale=0.01, seed=11
    )
    s_mag_d0_sf = float(np.mean(1.0 / (1.0 + np.exp(np.clip(8.0 * (bank_d0[1]["SF"]["ro"] - 20.75), -50.0, 50.0)))))
    s_mag_d0_q  = float(np.mean(1.0 / (1.0 + np.exp(np.clip(8.0 * (bank_d0[1]["Q"]["ro"] - 20.75), -50.0, 50.0)))))
    s_phot_d0_sf = float(np.mean(bank_d0[1]["SF"]["p_cat"]))
    s_phot_d0_q  = float(np.mean(bank_d0[1]["Q"]["p_cat"]))

    # Test 3: Host-level Gamma-Poisson exactness:
    #   (3a) Pure Poisson limit (disp_r -> 1e6) vs exact scipy.stats.poisson.logpmf
    #   (3b) Exact 2-cell normalization sum_{k1,k2} P(k1,k2) = 1 and analytic cross-cell Cov(k1,k2) = mu1*mu2/r
    k_t = np.array([[0.0, 1.0, 2.0, 5.0, 10.0]])
    mu_t = np.full((1, 5), 1.73)
    gp_pois_sum = host_gamma_poisson_ll(k_t, special.gammaln(k_t + 1.0), mu_t, 1e6)
    pois_sum = float(np.sum(stats.poisson.logpmf(k_t.astype(int), 1.73)))
    mu1, mu2, r_test = 1.2, 0.8, 5.0
    ks = np.arange(0, 45, dtype=float)
    k1g, k2g = np.meshgrid(ks, ks, indexing="ij")
    k_pairs = np.column_stack([k1g.ravel(), k2g.ravel()])
    mu_pairs = np.column_stack([np.full(k_pairs.shape[0], mu1), np.full(k_pairs.shape[0], mu2)])
    # Evaluate per-row log-pmf
    K_s = k_pairs.sum(axis=1); M_s = mu_pairs.sum(axis=1)
    logp = (
        special.gammaln(K_s + r_test) - special.gammaln(r_test)
        + r_test * np.log(r_test) - (K_s + r_test) * np.log(r_test + M_s)
        + np.sum(k_pairs * np.log(mu_pairs) - special.gammaln(k_pairs + 1.0), axis=1)
    )
    pmf = np.exp(logp)
    gp_norm_err = abs(float(np.sum(pmf)) - 1.0)
    mean1 = float(np.sum(pmf * k_pairs[:, 0]))
    mean2 = float(np.sum(pmf * k_pairs[:, 1]))
    cov12 = float(np.sum(pmf * (k_pairs[:, 0] - mean1) * (k_pairs[:, 1] - mean2)))
    gp_cov_err = abs(cov12 - (mu1 * mu2 / r_test))

    # Test 4: Analytic Eq. 5 mass boundary at M_r = -12.3
    m_cut_sf = 6.174 + 1.098 * 0.243
    m_cut_q  = 6.174 + 1.098 * 0.523

    return {
        "test1_zero_bias_beta_med_analytic": analytic_med,
        "test1_zero_bias_likelihood_med": grid_med,
        "test1_abs_err": abs(analytic_med - grid_med),
        "test2_near_zero_dist_Smag_SF": s_mag_d0_sf,
        "test2_near_zero_dist_Smag_Q": s_mag_d0_q,
        "test2_near_zero_dist_Sphot_with_SBcut_SF": s_phot_d0_sf,
        "test2_near_zero_dist_Sphot_with_SBcut_Q": s_phot_d0_q,
        "test3a_poisson_limit_abs_err": abs(gp_pois_sum - pois_sum),
        "test3b_gamma_poisson_norm_err": gp_norm_err,
        "test3b_gamma_poisson_cov_analytic": mu1 * mu2 / r_test,
        "test3b_gamma_poisson_cov_exact": cov12,
        "test3b_gamma_poisson_cov_err": gp_cov_err,
        "test4_analytic_Mr12p3_logM_SF": m_cut_sf,
        "test4_analytic_Mr12p3_logM_Q": m_cut_q,
        "test4_delta_logM_Q_minus_SF": m_cut_q - m_cut_sf,
    }


def main():
    t0 = time.time()
    print("=== PC-002789 Complete Quantitative Analysis (with 6x7 Mass-Scatter Transfer & DE-MCMC) ===")
    t1, df3, df4, eh, el_ext, lv = load_all_data()
    dms = t1["DistMod"].values

    elv_phot, rfib_rel, zfail, rad_cov = calibrate_empirical_relations(df3, df4, el_ext, delta_sb_zp=0.0)

    # 1. Convergence Table 1: MC Forward Model N_MC in {1e4, 5e4, 2e5 [fiducial], 1e6 [beyond]}
    conv_mc = []
    fid_pars = fid_rows = fid_T = fid_val = gs_pars = gs_rows = None
    w0 = 10.0 ** (0.43 * 0.375)
    for n_mc in [10000, 50000, 200000, 1000000]:
        bk = simulate_saga_selection_bank(dms, elv_phot, rfib_rel, n_mc=n_mc, sigma_logm=0.20, seed=42)
        p_f, r_f, T_f, v_f, p_g, r_g = calibrate_targeting_selection(bk, zfail, df3)
        s_sf_part = (w0 * r_f[0]["S_eff_obsbin_SF"] + r_f[1]["S_eff_obsbin_SF"]) / (w0 + 1.0)
        s_q_part  = (w0 * r_f[0]["S_eff_obsbin_Q"]  + r_f[1]["S_eff_obsbin_Q"])  / (w0 + 1.0)
        conv_mc.append({
            "N_mc": n_mc,
            "S_eff_SF_60_675": float(s_sf_part),
            "S_eff_Q_60_675": float(s_q_part),
            "odds_ratio_60_675": float(s_sf_part / max(1e-8, s_q_part)),
            "S_phot_SF_60_6375": r_f[0]["S_phot_SF"],
            "S_phot_Q_60_6375": r_f[0]["S_phot_Q"],
            "edd_frac_SF_60_675": v_f["SF"]["eddington_frac_from_ge675_total"],
        })
        if n_mc == 200000:
            fid_pars, fid_rows, fid_T, fid_val, gs_pars, gs_rows = p_f, r_f, T_f, v_f, p_g, r_g
        print(f"  [Conv MC N={n_mc:7d}] S_eff(6.0-6.75): SF={s_sf_part:.5f}, Q={s_q_part:.5f}, ratio={s_sf_part/s_q_part:.2f}x, Edd_SF={v_f['SF']['eddington_frac_from_ge675_total']:.3f}")

    # 2. Systematic variants of Forward Selection Model:
    # (a) Zero mass scatter (sigma_logm=0.0)
    bk_noscat = simulate_saga_selection_bank(dms, elv_phot, rfib_rel, n_mc=200000, sigma_logm=0.0, seed=42)
    _, r_noscat, T_noscat, val_noscat, _, _ = calibrate_targeting_selection(bk_noscat, zfail, df3)
    # (b) Non-parametric ELVES direct bootstrap
    bk_np = simulate_saga_selection_bank(dms, elv_phot, rfib_rel, n_mc=200000, sigma_logm=0.20, seed=43, nonparametric_el=el_ext)
    _, r_np, T_np, val_np, _, _ = calibrate_targeting_selection(bk_np, zfail, df3)
    # (c) SB zero-point shift delta_sb = -0.35 mag/arcsec^2
    elv_phot_sb, _, _, _ = calibrate_empirical_relations(df3, df4, el_ext, delta_sb_zp=-0.35)
    bk_sb = simulate_saga_selection_bank(dms, elv_phot_sb, rfib_rel, n_mc=200000, sigma_logm=0.20, seed=44, delta_sb_zp=-0.35)
    _, r_sb, T_sb, val_sb, _, _ = calibrate_targeting_selection(bk_sb, zfail, df3)

    # 3. Host count matrices
    all28 = eh[~eh["Host"].isin(["MW", "M31", "NGC3621"]) & (eh["rcover"] > 0)]["Host"].tolist()
    rc300_19 = eh[(~eh["Host"].isin(["MW", "M31", "NGC3621"])) & (eh["rcover"] >= 300)]["Host"].tolist()
    saga_sf, saga_q, elv14_sf, elv14_q, c14_sf, c14_q = build_host_count_matrices(t1, df3, eh, el_ext, rad_cov, SAGA14_ELVES, use_uv=False)
    _, _, elv14uv_sf, elv14uv_q, _, _ = build_host_count_matrices(t1, df3, eh, el_ext, rad_cov, SAGA14_ELVES, use_uv=True)
    _, _, elv28_sf, elv28_q, c28_sf, c28_q = build_host_count_matrices(t1, df3, eh, el_ext, rad_cov, all28, use_uv=False)
    _, _, elv19_sf, elv19_q, c19_sf, c19_q = build_host_count_matrices(t1, df3, eh, el_ext, rad_cov, rc300_19, use_uv=False)

    # 4. Convergence Table 2: MCMC steps = 1000, 2000, 4000 [fiducial], 8000 [beyond] (DE-MCMC!)
    conv_mcmc = []
    fid_joint_sum = fid_joint_draws = None
    for n_st in [1000, 2000, 4000, 8000]:
        sm, dr = run_hierarchical_mcmc(
            saga_sf, saga_q, fid_T["SF"], fid_T["Q"],
            elv14_sf, elv14_q, c14_sf, c14_q,
            mode="joint", model="sigmoid", n_walkers=32, n_steps=n_st, seed=101,
        )
        conv_mcmc.append({
            "n_steps": n_st, "max_rhat": sm["max_rhat"], "tau_max": sm["tau_max"], "ess_min": sm["ess_min"],
            "fq_60_675_med": sm["fq_60_675"]["med"],
            "fq_60_675_lo68": sm["fq_60_675"]["lo68"], "fq_60_675_hi68": sm["fq_60_675"]["hi68"],
            "lam_sf_60_675_med": sm["lam_sf_60_675"]["med"],
            "disp_r_nb_med": sm["disp_r_nb"]["med"],
        })
        if n_st == 4000:
            fid_joint_sum, fid_joint_draws = sm, dr
        print(f"  [Conv MCMC steps={n_st:5d}] Rhat={sm['max_rhat']:.4f}, tau={sm['tau_max']:.1f}, fq(6.0-6.75)={sm['fq_60_675']['med']:.4f} "
              f"[{sm['fq_60_675']['lo68']:.4f},{sm['fq_60_675']['hi68']:.4f}], lam_SF={sm['lam_sf_60_675']['med']:.3f}")

    # 5. Full Suite of Hierarchical MCMC Runs (4000 steps, 32 walkers, DE-MCMC)
    mcmc_runs = {"joint_saga_elves14_sigmoid": fid_joint_sum}
    all_draws = {"joint_saga_elves14_sigmoid": fid_joint_draws}
    run_specs = [
        ("saga_only_sigmoid",            "saga_only",  "sigmoid", "shared_host",   fid_T,    elv14_sf, elv14_q, c14_sf, c14_q),
        ("saga_only_binned",             "saga_only",  "binned",  "shared_host",   fid_T,    elv14_sf, elv14_q, c14_sf, c14_q),
        ("elves14_only_sigmoid",         "elves_only", "sigmoid", "shared_host",   fid_T,    elv14_sf, elv14_q, c14_sf, c14_q),
        ("elves14_only_binned",          "elves_only", "binned",  "shared_host",   fid_T,    elv14_sf, elv14_q, c14_sf, c14_q),
        ("elves28_only_sigmoid",         "elves_only", "sigmoid", "shared_host",   fid_T,    elv28_sf, elv28_q, c28_sf, c28_q),
        ("elves19_300kpc_sigmoid",       "elves_only", "sigmoid", "shared_host",   fid_T,    elv19_sf, elv19_q, c19_sf, c19_q),
        ("joint_saga_elves14_binned",    "joint",      "binned",  "shared_host",   fid_T,    elv14_sf, elv14_q, c14_sf, c14_q),
        ("joint_separate_sf_q_gamma",    "joint",      "sigmoid", "separate_sf_q", fid_T,    elv14_sf, elv14_q, c14_sf, c14_q),
        ("joint_saga_elves28_sigmoid",   "joint",      "sigmoid", "shared_host",   fid_T,    elv28_sf, elv28_q, c28_sf, c28_q),
        ("joint_saga_elves14uv_sigmoid", "joint",      "sigmoid", "shared_host",   fid_T,    elv14uv_sf, elv14uv_q, c14_sf, c14_q),
        ("joint_no_mass_scatter",        "joint",      "sigmoid", "shared_host",   T_noscat, elv14_sf, elv14_q, c14_sf, c14_q),
        ("joint_nonparam_elboot",        "joint",      "sigmoid", "shared_host",   T_np,     elv14_sf, elv14_q, c14_sf, c14_q),
        ("joint_sb_shift_m035",          "joint",      "sigmoid", "shared_host",   T_sb,     elv14_sf, elv14_q, c14_sf, c14_q),
    ]
    for key, mode, model, dmode, T_use, esf, eq, csf, cq in run_specs:
        sm, dr = run_hierarchical_mcmc(
            saga_sf, saga_q, T_use["SF"], T_use["Q"],
            esf, eq, csf, cq, mode=mode, model=model, disp_mode=dmode,
            n_walkers=32, n_steps=4000, seed=102,
        )
        mcmc_runs[key] = sm
        all_draws[key] = dr
        print(f"  [MCMC {key:30s}] fq(6.0-6.75)={sm['fq_60_675']['med']:.3f} [{sm['fq_60_675']['lo68']:.3f},{sm['fq_60_675']['hi68']:.3f}] "
              f"| lam_SF={sm['lam_sf_60_675']['med']:.3f} [{sm['lam_sf_60_675']['lo68']:.3f},{sm['lam_sf_60_675']['hi68']:.3f}] | r={sm['disp_r_nb']['med']:.2f} | Rhat={sm['max_rhat']:.4f}")

    # 6. Convergence Table 3: 3D->2D LG Projection
    conv_proj = []
    fid_proj = None
    for nv in [5000, 20000, 100000, 500000]:
        pr = run_lg_3d_projection(lv, n_view=nv, sigma_v=100.0, seed=2026)
        conv_proj.append({
            "N_view": nv,
            "MW_cyl_sf_hi": pr["MW"]["cyl_mean_sf_hi"],
            "MW_cyl_sf_active": pr["MW"]["cyl_mean_sf_active"],
            "MW_p_ge1_hi": pr["MW"]["cyl_p_ge1_sf_hi"],
            "M31_cyl_sf_hi": pr["M31"]["cyl_mean_sf_hi"],
            "M31_cyl_sf_active": pr["M31"]["cyl_mean_sf_active"],
        })
        if nv == 100000:
            fid_proj = pr
    proj_sigv = {f"sigma_v_{int(sv)}": run_lg_3d_projection(lv, n_view=100000, sigma_v=sv, seed=2026) for sv in [0.0, 50.0, 100.0, 150.0]}

    field_int = compute_field_interloper_analytic()
    pp_tests = {
        k: posterior_predictive_lg_tests(all_draws[k], rad_cov, disp_mode=mcmc_runs[k]["disp_mode"])
        for k in [
            "joint_saga_elves14_sigmoid", "joint_saga_elves14_binned", "joint_separate_sf_q_gamma",
            "joint_saga_elves28_sigmoid", "joint_saga_elves14uv_sigmoid", "saga_only_sigmoid",
        ]
    }
    host_rad = host_property_and_radial_tests(t1, df3, df4, eh, el_ext)
    cat_diag = compute_catalog_diagnostics(t1, df3, df4, eh, el_ext, lv)
    lim_tests = run_limiting_case_tests(t1, elv_phot, rfib_rel)

    results = {
        "runtime_sec": round(time.time() - t0, 2),
        "catalog_diagnostics": cat_diag,
        "empirical_calibration": {
            "elves_photometry": elv_phot,
            "saga_rfiber_relation": rfib_rel,
            "saga_zfail_mle": zfail,
            "elves_radial_coverage": rad_cov,
        },
        "selection_model_fiducial": {
            "params": fid_pars, "table": fid_rows, "validation_photometry": fid_val,
            "params_gold_silver_only": gs_pars, "table_gold_silver_only": gs_rows,
            "no_mass_scatter_table": r_noscat, "no_mass_scatter_val": val_noscat,
            "nonparametric_table": r_np, "sb_shift_m035_table": r_sb,
        },
        "mcmc_results": mcmc_runs,
        "lg_3d_projection": {
            "fiducial_100k_sig100": fid_proj,
            "sigma_v_sensitivity": proj_sigv,
            "field_interloper_analytic": field_int,
        },
        "posterior_predictive_lg_tests": pp_tests,
        "host_and_radial_tests": host_rad,
        "convergence_tables": {
            "mc_forward_model": conv_mc,
            "mcmc_steps": conv_mcmc,
            "lg_projection_views": conv_proj,
        },
        "limiting_case_tests": lim_tests,
    }

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved complete results to {OUT_JSON} in {results['runtime_sec']}s")


if __name__ == "__main__":
    main()
