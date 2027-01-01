#!/usr/bin/env python3
"""
Master Quantitative Analysis for PC-014657 (Pillars 1 & 2):
"Do shared cloud processes link aerosol forcing to cloud feedback?"

Combines:
- Zelinka et al. (2023, ACP) corrected APRP fixed-SST ERFaci/ERFari (CMIP5 + CMIP6)
- Smith et al. (2020, ACP) RFMIP decomposition (ALWP, ACLT, RFaci, ERF)
- Zelinka et al. (2020, GRL) ECS, ERF2x, SW/LW/Net cloud & non-cloud feedbacks (82 models)
- Zelinka et al. (2022) WCRP 6-regime cloud feedbacks + Klein (2013) cloud error metrics
- HadCRUT5 + CMIP5/CMIP6 historical warming & TOA net imbalance
- Direct GCS CMIP6 piControl base-state cloud & warm-rain diagnostics (40+ models,
  10/20/30/50-yr convergence windows, per-model clwvi ice-inclusion audit, 5 domains)
- Direct GCS CMIP6 piClim-aer minus piClim-control regional/hemispheric forcing (14 models)
- Direct GCS CMIP6 historical NH-SH warming asymmetry & Wang (2021)-style residual
  Delta R_c^aer on the exact same models!

Produces complete statistical, convergence, family-genealogy, mediation, and robustness
tables in data/ and prints a structured audit report.
"""
import os
import json
import numpy as np
import pandas as pd
from scipy import stats

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
RNG = np.random.default_rng(20261227)


# ---------------------------------------------------------------------------
# Robust statistical helpers (Bootstrap CIs, Permutation p-values, LOMO/LOFO, N_eff)
# ---------------------------------------------------------------------------
def corr_stats(x, y, n_boot=20000, n_perm=10000, families=None, rng=RNG):
    """Return Pearson r, Spearman rho, OLS slope, exact/perm p, bootstrap 95% CI, LOMO/LOFO range."""
    mask = np.isfinite(x) & np.isfinite(y)
    xv, yv = np.asarray(x[mask], dtype=float), np.asarray(y[mask], dtype=float)
    n = len(xv)
    if n < 4:
        return {"N": n, "r": np.nan, "p": np.nan, "rho": np.nan, "p_rho": np.nan}

    r, p = stats.pearsonr(xv, yv)
    rho, p_rho = stats.spearmanr(xv, yv)
    slope = np.cov(xv, yv, ddof=1)[0, 1] / np.var(xv, ddof=1)

    # Vectorized bootstrap (20,000 resamples)
    idx = rng.integers(0, n, size=(n_boot, n))
    xb = xv[idx]
    yb = yv[idx]
    xm = xb - xb.mean(axis=1, keepdims=True)
    ym = yb - yb.mean(axis=1, keepdims=True)
    den = np.sqrt((xm * xm).sum(axis=1) * (ym * ym).sum(axis=1))
    rb = np.where(den > 0, (xm * ym).sum(axis=1) / den, np.nan)
    ci_lo, ci_hi = np.nanpercentile(rb, [2.5, 97.5])

    # Permutation two-sided p-value
    xm0 = xv - xv.mean()
    ym0 = yv - yv.mean()
    denom0 = np.sqrt(np.sum(xm0**2) * np.sum(ym0**2))
    perm_r = np.empty(n_perm)
    for k in range(n_perm):
        yp = rng.permutation(ym0)
        perm_r[k] = np.dot(xm0, yp) / denom0
    p_perm = float((np.sum(np.abs(perm_r) >= abs(r)) + 1) / (n_perm + 1))

    # Leave-one-model-out jackknife range
    lomo = [stats.pearsonr(np.delete(xv, i), np.delete(yv, i))[0] for i in range(n)]
    out = {
        "N": n, "r": float(r), "r2": float(r**2), "p": float(p), "p_perm": p_perm,
        "ci_lo": float(ci_lo), "ci_hi": float(ci_hi),
        "rho": float(rho), "p_rho": float(p_rho),
        "slope": float(slope),
        "lomo_min": float(np.min(lomo)), "lomo_max": float(np.max(lomo)),
    }

    # Family-level statistics (if families provided)
    if families is not None:
        fam = np.asarray(families)[mask]
        uniq_f = sorted(set(fam))
        out["N_fam"] = len(uniq_f)
        if len(uniq_f) >= 4:
            fx = np.array([xv[fam == f].mean() for f in uniq_f])
            fy = np.array([yv[fam == f].mean() for f in uniq_f])
            rf, pf = stats.pearsonr(fx, fy)
            rhof, prhof = stats.spearmanr(fx, fy)
            # Family-cluster bootstrap
            fidx = rng.integers(0, len(uniq_f), size=(n_boot, len(uniq_f)))
            fxb, fyb = fx[fidx], fy[fidx]
            fxm = fxb - fxb.mean(axis=1, keepdims=True)
            fym = fyb - fyb.mean(axis=1, keepdims=True)
            fden = np.sqrt((fxm * fxm).sum(axis=1) * (fym * fym).sum(axis=1))
            frb = np.where(fden > 0, (fxm * fym).sum(axis=1) / fden, np.nan)
            fci_lo, fci_hi = np.nanpercentile(frb, [2.5, 97.5])
            # Leave-one-family-out jackknife on model-level r AND family-averaged r
            lofo_mod = [stats.pearsonr(xv[fam != f], yv[fam != f])[0] for f in uniq_f if np.sum(fam != f) >= 4]
            lofo_fam = [stats.pearsonr(np.delete(fx, i), np.delete(fy, i))[0] for i in range(len(uniq_f))]
            # Kish / intra-class correlation effective sample size N_eff
            # Compute one-way ANOVA ICC for x and y across families
            def icc_1way(vals, grp):
                groups = [vals[grp == g] for g in set(grp)]
                k_g = len(groups)
                N_tot = len(vals)
                if k_g <= 1 or N_tot <= k_g:
                    return 0.0
                grand = vals.mean()
                ss_b = sum(len(g) * (g.mean() - grand) ** 2 for g in groups)
                ss_w = sum(((g - g.mean()) ** 2).sum() for g in groups)
                ms_b = ss_b / (k_g - 1)
                ms_w = ss_w / (N_tot - k_g)
                # Average cluster size n0
                ns = np.array([len(g) for g in groups], dtype=float)
                n0 = (N_tot - np.sum(ns**2) / N_tot) / (k_g - 1)
                icc = (ms_b - ms_w) / (ms_b + (n0 - 1.0) * ms_w) if (ms_b + (n0 - 1.0) * ms_w) > 0 else 0.0
                return float(np.clip(icc, 0.0, 0.99))

            icc_x = icc_1way(xv, fam)
            icc_y = icc_1way(yv, fam)
            icc_xy = np.sqrt(icc_x * icc_y)
            ns = np.array([np.sum(fam == f) for f in uniq_f], dtype=float)
            # Design effect DEFF = sum(n_g * (1 + (n_g - 1)*icc)) / N
            deff = float(np.sum(ns * (1.0 + (ns - 1.0) * icc_xy)) / n)
            n_eff = n / max(deff, 1.0)
            # Effective-dof two-sided t-test p-value using N_eff
            if n_eff > 2.0 and abs(r) < 1.0:
                t_eff = r * np.sqrt((n_eff - 2.0) / (1.0 - r**2))
                p_neff = float(2.0 * stats.t.sf(abs(t_eff), df=n_eff - 2.0))
            else:
                p_neff = np.nan
            out.update({
                "r_fam": float(rf), "p_fam": float(pf), "rho_fam": float(rhof),
                "fam_ci_lo": float(fci_lo), "fam_ci_hi": float(fci_hi),
                "lofo_mod_min": float(np.min(lofo_mod)), "lofo_mod_max": float(np.max(lofo_mod)),
                "lofo_fam_min": float(np.min(lofo_fam)), "lofo_fam_max": float(np.max(lofo_fam)),
                "icc_x": icc_x, "icc_y": icc_y, "N_eff": float(n_eff), "p_neff": p_neff,
            })
    return out


def partial_corr(x, y, z):
    """Partial Pearson correlation r(x, y | z) with z as 1D or 2D array."""
    Z = np.asarray(z, dtype=float)
    if Z.ndim == 1:
        Z = Z[:, None]
    mask = np.isfinite(x) & np.isfinite(y) & np.all(np.isfinite(Z), axis=1)
    xv, yv, Zv = np.asarray(x[mask], float), np.asarray(y[mask], float), Z[mask]
    n, k = Zv.shape
    if n <= k + 3:
        return np.nan, np.nan, n
    Xmat = np.column_stack([np.ones(n), Zv])
    bx, *_ = np.linalg.lstsq(Xmat, xv, rcond=None)
    by, *_ = np.linalg.lstsq(Xmat, yv, rcond=None)
    rx = xv - Xmat @ bx
    ry = yv - Xmat @ by
    r = float(np.corrcoef(rx, ry)[0, 1])
    df = n - k - 2
    t = r * np.sqrt(df / max(1.0 - r**2, 1e-15))
    p = float(2.0 * stats.t.sf(abs(t), df=df))
    return r, p, n


def main():
    # -----------------------------------------------------------------------
    # 0. Load and Merge All Datasets
    # -----------------------------------------------------------------------
    z5 = pd.read_csv(os.path.join(DATA_DIR, "zelinka2023_erf_cmip5.csv")).drop_duplicates("model")
    z6_all = pd.read_csv(os.path.join(DATA_DIR, "zelinka2023_erf_cmip6.csv"))
    # Primary CMIP6 one-member-per-model (GISS r1i1p1f1; also check p3 sensitivity!)
    z6 = z6_all[
        ~((z6_all["model"] == "GISS-E2-1-G") & (z6_all["variant"] != "r1i1p1f1"))
        & ~((z6_all["model"] == "MIROC6") & (z6_all["variant"] != "r1i1p1f1"))
    ].drop_duplicates("model")
    s20 = pd.read_csv(os.path.join(DATA_DIR, "smith2020_erf_cmip6.csv"))
    s20_p1 = s20[s20["variant_tag"] == "p1"].copy()
    fbk = pd.read_csv(os.path.join(DATA_DIR, "cmip56_feedbacks_ecs.csv"))
    hist = pd.read_csv(os.path.join(DATA_DIR, "historical_warming_cmip56.csv"))
    obs_dT_wang = float(hist[hist["mip"] == "OBS"]["dT_wang_1990_2014"].iloc[0])
    obs_dT_50_00 = float(hist[hist["mip"] == "OBS"]["dT_1950_2000"].iloc[0])

    # Load GCS outputs
    base_path = os.path.join(DATA_DIR, "cmip6_picontrol_basestate.csv")
    aer_path  = os.path.join(DATA_DIR, "cmip6_piclim_aer_regional.csv")
    hw_path   = os.path.join(DATA_DIR, "cmip6_historical_wang_decomp.csv")
    df_base = pd.read_csv(base_path) if os.path.exists(base_path) else pd.DataFrame(columns=["model"])
    df_aer  = pd.read_csv(aer_path) if os.path.exists(aer_path) else pd.DataFrame(columns=["model"])
    df_hw   = pd.read_csv(hw_path) if os.path.exists(hw_path) else pd.DataFrame(columns=["model"])

    # Merge master CMIP6 table (all 53 Zelinka 2020 models + RFMIP + base-state + historical)
    m6_all = fbk[fbk["mip"] == "CMIP6"].copy()
    m6_all = m6_all.merge(z6.drop(columns=["variant", "family"]), on="model", how="left")
    m6_all = m6_all.merge(s20_p1.drop(columns=["variant_tag"]), on="model", how="left")
    m6_all = m6_all.merge(hist[hist["mip"] == "CMIP6"].drop(columns=["mip"]), on="model", how="left")
    if len(df_base):
        # Explicit CMIP6 unit-errata QA filter (verified via per-model inspection):
        # - IITM-ESM outputs clwvi & clivi in g/m^2 instead of kg/m^2 (1000x too large -> LWP=142,067 g/m^2)
        # - CIESM outputs pr & prc in m/s instead of kg/m^2/s (1000x too small -> pr=0.003 mm/day, tau=1540 h)
        # - CIESM (0.674) and FGOALS-f3-L (0.619) output clt in [0,1] fraction instead of [0,100]% (100x too small)
        df_base = df_base.copy()
        lwp_cols = [c for c in df_base.columns if any(c.startswith(p) for p in ["LWP_", "IWP_", "tau_", "PE_", "fliq_"])]
        pr_cols  = [c for c in df_base.columns if any(c.startswith(p) for p in ["pr_", "prc_", "prl_", "tau_", "PE_", "fconv_"])]
        clt_cols = [c for c in df_base.columns if c.startswith("clt_")]
        df_base.loc[df_base["LWP_glb"] > 500.0, lwp_cols] = np.nan
        df_base.loc[df_base["pr_mmday_glb"] < 0.5, pr_cols] = np.nan
        if "clt_glb" in df_base.columns and len(clt_cols):
            clt_frac_mask = df_base["clt_glb"] < 2.0
            df_base.loc[clt_frac_mask, clt_cols] = df_base.loc[clt_frac_mask, clt_cols] * 100.0
        m6_all = m6_all.merge(df_base, on="model", how="left")
    if len(df_aer):
        m6_all = m6_all.merge(df_aer.drop(columns=["member"], errors="ignore"), on="model", how="left")
    if len(df_hw):
        m6_all = m6_all.merge(df_hw, on="model", how="left")

    # Fill missing chrisroadmap dT_wang with GCS historical dT_glb_1990_2014_m_1880_1909!
    if "dT_glb_1990_2014_m_1880_1909" in m6_all.columns:
        m6_all["dT_wang_best"] = m6_all["dT_wang_1990_2014"].fillna(m6_all["dT_glb_1990_2014_m_1880_1909"])
    else:
        m6_all["dT_wang_best"] = m6_all["dT_wang_1990_2014"]
    m6_all["abserr_dT_wang_best"] = (m6_all["dT_wang_best"] - obs_dT_wang).abs()

    # Compute Wang (2021)-style historical residual Delta R_c^aer = hist_dNetCRE_50_00 - CLD * dT_50_00
    if "hist_dNetCRE_50_00_glb" in m6_all.columns and "dT_glb_1950_2000_m_1850_1900" in m6_all.columns:
        # Note: Wang (2021) uses kernel-adjusted Delta R_c^tot (which differs from Delta CRE by cloud masking ~ -0.15 * Delta T,
        # and subtracts lambda_c^{1pct} * dT_hist). We compute BOTH raw-CRE residual and masking-adjusted residual
        # (dNetCRE + 0.15*dT - CLD*dT) and also check SW-only residual (dSWCRE - SWCLD*dT)!
        dT50 = m6_all["dT_glb_1950_2000_m_1850_1900"]
        m6_all["wang_dRc_aer_raw"]    = m6_all["hist_dNetCRE_50_00_glb"] - m6_all["CLD"] * dT50
        m6_all["wang_dRc_aer_SW"]     = m6_all["hist_dSWCRE_50_00_glb"] - m6_all["SWCLD"] * dT50
        # Also test with constant-masking correction (~ +0.20 * dT following Soden et al. 2008 / Shell et al. 2008):
        m6_all["wang_dRc_aer_mask"]   = (m6_all["hist_dNetCRE_50_00_glb"] + 0.20 * dT50) - m6_all["CLD"] * dT50

    m6_all.to_csv(os.path.join(DATA_DIR, "master_cmip6_table.csv"), index=False)

    # Master CMIP5 table
    m5 = z5.merge(fbk[fbk["mip"] == "CMIP5"].drop(columns=["variant", "family"]), on="model", how="inner")
    m5 = m5.merge(hist[hist["mip"] == "CMIP5"].drop(columns=["mip"]), on="model", how="left")
    m5["dT_wang_best"] = m5["dT_wang_1990_2014"]
    m5["abserr_dT_wang_best"] = (m5["dT_wang_best"] - obs_dT_wang).abs()

    # RFMIP CMIP6 subset (Zelinka 2023 Table 2, N=19)
    m6_rf = m6_all[m6_all["Net_ACI"].notna()].copy()
    # Combined CMIP5+6 (with AIE, N=26; all, N=29)
    m56_all = pd.concat([m5.assign(mip="CMIP5"), m6_rf.assign(mip="CMIP6")], ignore_index=True)
    m56_aie = pd.concat([m5[m5["has_aie"]].assign(mip="CMIP5"), m6_rf.assign(mip="CMIP6")], ignore_index=True)

    # -----------------------------------------------------------------------
    # 1. AUDIT TABLE: CMIP6 clwvi Ice-Inclusion Check & Convergence Windows
    # -----------------------------------------------------------------------
    print("=" * 90)
    print("SECTION 1: CMIP6 clwvi ICE-INCLUSION AUDIT & AVERAGING WINDOW CONVERGENCE")
    print("=" * 90)
    if "clwvi_is_liquid_only" in m6_all.columns:
        aud = m6_all[m6_all["LWP_glb"].notna()][[
            "model", "family", "clwvi_raw_glb_gm2", "clivi_glb_gm2", "LWP_glb",
            "clwvi_lt_clivi_frac", "clwvi_lt_clivi_hl_frac", "clwvi_is_liquid_only", "clwvi_long_name"
        ]].sort_values("model")
        aud.to_csv(os.path.join(DATA_DIR, "audit_clwvi_ice_inclusion.csv"), index=False)
        n_liq = int((aud["clwvi_is_liquid_only"] == True).sum())
        print(f"Total CMIP6 models with GCS LWP: {len(aud)} (liquid-only clwvi detected: {n_liq})")
        if n_liq > 0:
            print("Models flagged as liquid-only clwvi:")
            print(aud[aud["clwvi_is_liquid_only"] == True].to_string(index=False))
        print("\nRFMIP models base-state LWP & warm-rain summary:")
        rf_aud = m6_rf[["model", "family", "clwvi_is_liquid_only", "LWP_glb", "IWP_glb", "fliq_glb",
                        "prl_mmday_glb", "tau_LWP_prl_h_glb", "SWCRE_glb", "LWP_nhmid", "LWP_so",
                        "tau_LWP_prl_h_so", "Net_ACI", "CLD", "SWCLD"]].sort_values("model")
        print(rf_aud.to_string(index=False, float_format=lambda x: f"{x:.2f}"))

        # Window convergence table (10y, 20y, 30y, 50y) for RFMIP models
        conv_rows = []
        for var_base in ["LWP_glb", "IWP_glb", "tau_LWP_prl_h_glb", "SWCRE_glb", "prl_mmday_glb"]:
            c50 = var_base + "_50y"
            if c50 not in m6_rf.columns:
                continue
            sub_c = m6_rf.dropna(subset=[var_base + "_10y", var_base + "_20y", var_base, c50])
            for w_lbl, col in [("10y", var_base + "_10y"), ("20y", var_base + "_20y"), ("30y", var_base), ("50y", c50)]:
                diff = (sub_c[col] - sub_c[c50]).abs()
                rel = diff / sub_c[c50].abs().clip(lower=1e-6)
                r_vs50 = stats.pearsonr(sub_c[col], sub_c[c50])[0]
                conv_rows.append({
                    "variable": var_base, "window": w_lbl, "N_models": len(sub_c),
                    "mean_val": sub_c[col].mean(), "max_abs_diff_vs_50y": diff.max(),
                    "median_rel_diff_pct": rel.median() * 100.0, "r_vs_50y": r_vs50,
                })
        df_wconv = pd.DataFrame(conv_rows)
        df_wconv.to_csv(os.path.join(DATA_DIR, "convergence_picontrol_windows.csv"), index=False)
        print("\n=== piControl Averaging Window Convergence (10y / 20y / 30y vs 50y, RFMIP models) ===")
        print(df_wconv.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    # Validate GCS piClim-aer ERF_aer against Zelinka 2023 & Smith 2020 + 10/20/30y convergence
    if "ERF_aer_glb" in m6_rf.columns:
        aer_val = m6_rf[m6_rf["ERF_aer_glb"].notna()][[
            "model", "ERF_aer_glb_10y", "ERF_aer_glb_20y", "ERF_aer_glb", "ERF_t5", "Net_tot",
            "dSW_CRE_glb", "SW_ACI_sum", "dSW_CRE_nhmid", "dSW_CRE_so", "dSW_CRE_trop"
        ]]
        aer_val.to_csv(os.path.join(DATA_DIR, "validation_piclim_aer_gcs.csv"), index=False)
        ok_s = aer_val.dropna(subset=["ERF_aer_glb", "ERF_t5"])
        r_s20 = stats.pearsonr(ok_s["ERF_aer_glb"], ok_s["ERF_t5"])[0]
        mae_s20 = (ok_s["ERF_aer_glb"] - ok_s["ERF_t5"]).abs().mean()
        r_cre_aci = stats.pearsonr(aer_val["dSW_CRE_glb"], aer_val["SW_ACI_sum"])[0]
        drift_20_30 = (aer_val["ERF_aer_glb_20y"] - aer_val["ERF_aer_glb"]).abs().median()
        print(f"\n=== GCS piClim-aer Validation (N={len(aer_val)} models) ===")
        print(f"  ERF_aer_glb vs Smith (2020) Table 5: r={r_s20:.4f}, MAE={mae_s20:.3f} W m^-2")
        print(f"  dSW_CRE_glb vs Zelinka (2023) SW_ACI_sum: r={r_cre_aci:.4f}")
        print(f"  Median |ERF_20y - ERF_30y| = {drift_20_30:.4f} W m^-2")

    # -----------------------------------------------------------------------
    # 2. PILLAR 1: Fixed-SST ERFaci vs Cloud Feedback + Berkson Conditioning
    #              + Wang (2021) Residual-Subtraction Audit
    # -----------------------------------------------------------------------
    print("\n" + "=" * 90)
    print("SECTION 2 (PILLAR 1): FIXED-SST ERFaci VS CLOUD FEEDBACK, BERKSON & WANG RESIDUAL AUDIT")
    print("=" * 90)
    p1_rows = []
    tests_p1 = [
        ("CMIP6 Z23 Net_ACI vs CLD",         m6_rf,   "Net_ACI",      "CLD",          True),
        ("CMIP6 Z23 Net_ACI vs SWCLD",       m6_rf,   "Net_ACI",      "SWCLD",        True),
        ("CMIP6 Z23 Net_ACI vs LWCLD",       m6_rf,   "Net_ACI",      "LWCLD",        True),
        ("CMIP6 Z23 Net_ACI vs ECS",         m6_rf,   "Net_ACI",      "ECS",          True),
        ("CMIP6 Z23 SW_ACI_sum vs CLD",      m6_rf,   "SW_ACI_sum",   "CLD",          True),
        ("CMIP6 Z23 SW_ACI_sum vs SWCLD",    m6_rf,   "SW_ACI_sum",   "SWCLD",        True),
        ("CMIP6 Z23 SW_ACI_scat vs SWCLD",   m6_rf,   "SW_ACI_scat",  "SWCLD",        True),
        ("CMIP6 Z23 SW_ACI_amt vs SWCLD",    m6_rf,   "SW_ACI_amt",   "SWCLD",        True),
        ("CMIP6 Z23 Net_tot vs CLD",         m6_rf,   "Net_tot",      "CLD",          True),
        ("CMIP6 Z23 Net_tot vs ECS",         m6_rf,   "Net_tot",      "ECS",          True),
        ("CMIP6 S20 ALWP vs CLD",            m6_all,  "ALWP_s6",      "CLD",          True),
        ("CMIP6 S20 ALWP vs SWCLD",          m6_all,  "ALWP_s6",      "SWCLD",        True),
        ("CMIP6 S20 RFaci_SW vs SWCLD",      m6_all,  "RFaci_SW_s20", "SWCLD",        True),
        ("CMIP6 S20 ACLT vs SWCLD",          m6_all,  "ACLT_s6",      "SWCLD",        True),
        ("CMIP6 S20 Net_ACI_t6 vs CLD",      m6_all,  "Net_ACI_t6",   "CLD",          True),
        ("CMIP6 S20 ERF_t5 vs CLD",          m6_all,  "ERF_t5",       "CLD",          True),
        ("CMIP5 Z23(all) Net_ACI vs CLD",    m5,      "Net_ACI",      "CLD",          True),
        ("CMIP5 Z23(AIE) Net_ACI vs CLD",    m5[m5["has_aie"]], "Net_ACI", "CLD",     True),
        ("CMIP5+6(all) Net_ACI vs CLD",      m56_all, "Net_ACI",      "CLD",          True),
        ("CMIP5+6(AIE) Net_ACI vs CLD",      m56_aie, "Net_ACI",      "CLD",          True),
        ("CMIP5+6(AIE) SW_ACI_sum vs SWCLD", m56_aie, "SW_ACI_sum",   "SWCLD",        True),
        ("CMIP5+6(AIE) Net_ACI vs ECS",      m56_aie, "Net_ACI",      "ECS",          True),
        # WCRP 6-regime feedbacks vs fixed-SST ERFaci (CMIP5+6 combined where available!)
        ("CMIP5+6 Net_ACI vs fbk_HilatTau",  m56_aie, "Net_ACI",      "fbk_HilatTau", True),
        ("CMIP5+6 Net_ACI vs fbk_MarineLo",  m56_aie, "Net_ACI",      "fbk_MarineLo", True),
        ("CMIP5+6 Net_ACI vs fbk_MidlatAmt", m56_aie, "Net_ACI",      "fbk_MidlatAmt",True),
        ("CMIP5+6 Net_ACI vs fbk_p4K_Total", m56_aie, "Net_ACI",      "fbk_p4K_Total",True),
        ("CMIP6 S20 ALWP vs fbk_HilatTau",   m6_all,  "ALWP_s6",      "fbk_HilatTau", True),
        ("CMIP6 S20 ALWP vs fbk_MarineLo",   m6_all,  "ALWP_s6",      "fbk_MarineLo", True),
        ("CMIP6 S20 ALWP vs fbk_MidlatAmt",  m6_all,  "ALWP_s6",      "fbk_MidlatAmt",True),
        # Regional piClim-aer forcing vs cloud feedback
        ("CMIP6 GCS dSW_CRE_nhmid vs SWCLD", m6_rf,   "dSW_CRE_nhmid","SWCLD",        True),
        ("CMIP6 GCS dSW_CRE_so vs SWCLD",    m6_rf,   "dSW_CRE_so",   "SWCLD",        True),
        ("CMIP6 GCS dSW_CRE_trop vs SWCLD",  m6_rf,   "dSW_CRE_trop", "SWCLD",        True),
    ]
    for label, df_t, xcol, ycol, use_fam in tests_p1:
        if xcol not in df_t.columns or ycol not in df_t.columns:
            continue
        res = corr_stats(df_t[xcol].values, df_t[ycol].values,
                         families=df_t["family"].values if use_fam else None)
        res["test"] = label
        p1_rows.append(res)
    df_p1 = pd.DataFrame(p1_rows)
    df_p1.to_csv(os.path.join(DATA_DIR, "pillar1_fixed_sst_correlations.csv"), index=False)
    print(df_p1[["test", "N", "r", "ci_lo", "ci_hi", "p_perm", "N_fam", "r_fam", "N_eff", "p_neff"]].to_string(
        index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 10 else f"{x:.1f}"
    ))

    # --- Historical-warming Berkson conditioning split (CMIP6 & CMIP5+6) ---
    print("\n=== Historical-Warming Berkson Conditioning vs Wang (2021) Residual Audit ===")
    berk_rows = []
    for ds_name, df_ds in [("CMIP6_RFMIP", m6_rf), ("CMIP5+6_AIE", m56_aie)]:
        sub = df_ds.dropna(subset=["Net_ACI", "CLD", "abserr_dT_wang_best"]).copy()
        med_err = sub["abserr_dT_wang_best"].median()
        in_b = sub[sub["abserr_dT_wang_best"] <= med_err]
        out_b = sub[sub["abserr_dT_wang_best"] > med_err]
        for grp_name, gdf in [("ALL", sub), ("IN-BAND (<=med err)", in_b), ("OUT-OF-BAND (>med err)", out_b)]:
            for xcol, ycol in [("Net_ACI", "CLD"), ("Net_ACI", "SWCLD"), ("SW_ACI_sum", "CLD"), ("Net_tot", "CLD")]:
                st = corr_stats(gdf[xcol].values, gdf[ycol].values, families=gdf["family"].values)
                berk_rows.append({
                    "dataset": ds_name, "group": grp_name, "pair": f"{xcol} vs {ycol}",
                    "med_err_K": med_err, **st
                })
        # Also continuous threshold sweep: top-k closest models to HadCRUT5 (k = 6, 8, 10, 12, 14, all)
        sub_s = sub.sort_values("abserr_dT_wang_best")
        if ds_name == "CMIP6_RFMIP":
            sweep_rows = []
            for k in [6, 8, 9, 10, 12, 14, 16, 17, len(sub_s)]:
                if k > len(sub_s):
                    continue
                sk = sub_s.iloc[:k]
                r_k, p_k = stats.pearsonr(sk["Net_ACI"], sk["CLD"])
                r_sw, p_sw = stats.pearsonr(sk["Net_ACI"], sk["SWCLD"])
                sweep_rows.append({
                    "k_closest": k, "last_model": sk["model"].iloc[-1],
                    "max_abs_dT_err_K": sk["abserr_dT_wang_best"].max(),
                    "r_NetACI_CLD": r_k, "p_NetACI_CLD": p_k,
                    "r_NetACI_SWCLD": r_sw, "p_NetACI_SWCLD": p_sw,
                })
            df_swp = pd.DataFrame(sweep_rows)
            df_swp.to_csv(os.path.join(DATA_DIR, "pillar1_berkson_threshold_sweep.csv"), index=False)
            print("\nCMIP6 Continuous Threshold Sweep (k models closest to observed HadCRUT5 warming):")
            print(df_swp.to_string(index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"))

    df_berk = pd.DataFrame(berk_rows)
    df_berk.to_csv(os.path.join(DATA_DIR, "pillar1_berkson_splits.csv"), index=False)
    print("\nBerkson In-Band vs Out-of-Band Splits (True Fixed-SST ERFaci):")
    print(df_berk[df_berk["pair"].isin(["Net_ACI vs CLD", "SW_ACI_sum vs CLD"])][
        ["dataset", "group", "pair", "N", "r", "r2", "ci_lo", "ci_hi", "p_perm"]
    ].to_string(index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"))

    # --- Direct Wang (2021) Residual-Subtraction Audit on the EXACT SAME CMIP6 MODELS ---
    if "wang_dRc_aer_raw" in m6_all.columns:
        wang_rows = []
        # A) Exact same models that have BOTH fixed-SST Net_ACI AND GCS historical CRE
        ov_w = m6_rf.dropna(subset=["Net_ACI", "CLD", "wang_dRc_aer_raw"]).copy()
        # B) Full CMIP6 ensemble with GCS historical CRE (like Wang 2021's N~30!)
        all_w = m6_all.dropna(subset=["CLD", "wang_dRc_aer_raw", "abserr_dT_wang_best"]).copy()
        for subset_lbl, dfw in [("RFMIP_Exact_Overlap", ov_w), ("All_CMIP6_GCS_Hist", all_w)]:
            med_w = dfw["abserr_dT_wang_best"].median()
            for grp, gdf in [("ALL", dfw), ("IN-BAND (<=med)", dfw[dfw["abserr_dT_wang_best"] <= med_w]), ("OUT-OF-BAND (>med)", dfw[dfw["abserr_dT_wang_best"] > med_w])]:
                for col in ["Net_ACI", "hist_dNetCRE_50_00_glb", "wang_dRc_aer_raw", "wang_dRc_aer_mask", "wang_dRc_aer_SW"]:
                    if col not in gdf.columns or gdf[col].notna().sum() < 5:
                        continue
                    ycol = "SWCLD" if col == "wang_dRc_aer_SW" else "CLD"
                    st = corr_stats(gdf[col].values, gdf[ycol].values, families=gdf["family"].values)
                    wang_rows.append({"subset": subset_lbl, "group": grp, "metric": f"{col} vs {ycol}", **st})
        df_wang = pd.DataFrame(wang_rows)
        df_wang.to_csv(os.path.join(DATA_DIR, "pillar1_wang_residual_audit.csv"), index=False)
        print("\n=== DIRECT SIDE-BY-SIDE: True Fixed-SST ERFaci vs Wang-Style Residual on EXACT SAME CMIP6 Models ===")
        print(df_wang[["subset", "group", "metric", "N", "r", "r2", "ci_lo", "ci_hi", "p_perm", "r_fam"]].to_string(
            index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"
        ))
        # Also test how tightly wang_dRc_aer_raw correlates with TRUE fixed-SST Net_ACI vs with -CLD*dT!
        if len(ov_w) >= 6:
            r_wt, p_wt = stats.pearsonr(ov_w["wang_dRc_aer_raw"], ov_w["Net_ACI"])
            r_cre_aci, _ = stats.pearsonr(ov_w["hist_dNetCRE_50_00_glb"], ov_w["Net_ACI"])
            r_cre_cld, _ = stats.pearsonr(ov_w["hist_dNetCRE_50_00_glb"], ov_w["CLD"])
            r_sub, _ = stats.pearsonr(-ov_w["CLD"] * ov_w["dT_glb_1950_2000_m_1850_1900"], ov_w["CLD"])
            # Also check NH-SH interhemispheric warming asymmetry vs Net_ACI and CLD!
            r_asym_aci, p_aa = stats.pearsonr(ov_w["dT_NHmSH_1950_2000"], ov_w["Net_ACI"])
            r_asym_cld, p_ac = stats.pearsonr(ov_w["dT_NHmSH_1950_2000"], ov_w["CLD"])
            print(f"\nDiagnostics on RFMIP_Exact_Overlap (N={len(ov_w)}):")
            print(f"  r(wang_dRc_aer_raw, true fixed-SST Net_ACI) = {r_wt:+.3f} (p={p_wt:.4f})")
            print(f"  r(raw hist_dNetCRE_50_00, true Net_ACI)     = {r_cre_aci:+.3f}")
            print(f"  r(raw hist_dNetCRE_50_00, CLD)              = {r_cre_cld:+.3f}")
            print(f"  r(subtracted term -CLD*dT50, CLD)           = {r_sub:+.3f}")
            print(f"  r(NH-SH asymmetry 1950-2000, true Net_ACI)  = {r_asym_aci:+.3f} (p={p_aa:.4f})")
            print(f"  r(NH-SH asymmetry 1950-2000, CLD)           = {r_asym_cld:+.3f} (p={p_ac:.4f})")

    # -----------------------------------------------------------------------
    # 3. PILLAR 2: Base-State Cloud & Warm-Rain Mediation Across CMIP6
    #              (Adjudicating Feng 2026 vs Gettelman 2024!)
    # -----------------------------------------------------------------------
    print("\n" + "=" * 90)
    print("SECTION 3 (PILLAR 2): BASE-STATE WARM-RAIN & CLOUD MEDIATION (FENG 2026 VS GETTELMAN 2024)")
    print("=" * 90)
    predictors = [
        "LWP_glb", "LWP_trop", "LWP_nhmid", "LWP_so", "LWP_ext",
        "IWP_glb", "fliq_glb", "fliq_so", "fliq_ext",
        "tau_LWP_prl_h_glb", "tau_LWP_prl_h_nhmid", "tau_LWP_prl_h_so", "tau_LWP_prl_h_ext",
        "PE_prl_LWP_inv_h_glb", "PE_prl_LWP_inv_h_so", "PE_prl_LWP_inv_h_ext",
        "fconv_glb", "SWCRE_glb", "SWCRE_trop", "SWCRE_nhmid", "SWCRE_so", "LWCRE_glb", "clt_glb",
        "E_NET_eq90", "E_SW_eq90",
    ]
    # Leg 1: Base-state -> Fixed-SST ERFaci components (RFMIP CMIP6)
    leg1_targets = ["Net_ACI", "SW_ACI_sum", "SW_ACI_scat", "ALWP_s6", "RFaci_SW_s20", "dSW_CRE_nhmid", "dSW_CRE_so"]
    leg1_rows = []
    for pred in predictors:
        if pred not in m6_rf.columns:
            continue
        for tgt in leg1_targets:
            if tgt not in m6_rf.columns or m6_rf[[pred, tgt]].dropna().shape[0] < 6:
                continue
            st = corr_stats(m6_rf[pred].values, m6_rf[tgt].values, families=m6_rf["family"].values)
            leg1_rows.append({"predictor": pred, "target": tgt, **st})
    df_leg1 = pd.DataFrame(leg1_rows)
    df_leg1.to_csv(os.path.join(DATA_DIR, "pillar2_leg1_basestate_to_erfaci.csv"), index=False)

    # Leg 2: Base-state -> Cloud feedbacks across BOTH Full CMIP6 (N~37-46!) AND RFMIP subset!
    leg2_targets = ["CLD", "SWCLD", "LWCLD", "ECS", "fbk_HilatTau", "fbk_MarineLo", "fbk_MidlatAmt", "fbk_p4K_Total"]
    leg2_rows = []
    for ds_lbl, df_ds in [("Full_CMIP6", m6_all), ("RFMIP_CMIP6", m6_rf)]:
        for pred in predictors:
            if pred not in df_ds.columns:
                continue
            for tgt in leg2_targets:
                if tgt not in df_ds.columns or df_ds[[pred, tgt]].dropna().shape[0] < 6:
                    continue
                st = corr_stats(df_ds[pred].values, df_ds[tgt].values, families=df_ds["family"].values)
                leg2_rows.append({"dataset": ds_lbl, "predictor": pred, "target": tgt, **st})
    df_leg2 = pd.DataFrame(leg2_rows)
    df_leg2.to_csv(os.path.join(DATA_DIR, "pillar2_leg2_basestate_to_feedback.csv"), index=False)

    # Print key headline comparisons testing Feng (2026) vs Gettelman (2024) predictions!
    key_preds = ["LWP_glb", "LWP_trop", "LWP_nhmid", "LWP_so", "fliq_so", "tau_LWP_prl_h_glb", "tau_LWP_prl_h_so", "PE_prl_LWP_inv_h_so", "SWCRE_glb", "SWCRE_trop", "SWCRE_nhmid", "SWCRE_so", "clt_glb"]
    print("\n--- LEG 1: Base-State -> Fixed-SST ERFaci (RFMIP CMIP6) ---")
    sub_l1 = df_leg1[df_leg1["predictor"].isin(key_preds) & df_leg1["target"].isin(["Net_ACI", "SW_ACI_scat", "ALWP_s6", "dSW_CRE_nhmid"])]
    print(sub_l1[["predictor", "target", "N", "r", "ci_lo", "ci_hi", "p_perm", "r_fam"]].to_string(
        index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"
    ))

    print("\n--- LEG 2: Base-State -> Cloud Feedback (FULL CMIP6 Ensemble, N up to 46!) ---")
    sub_l2 = df_leg2[(df_leg2["dataset"] == "Full_CMIP6") & df_leg2["predictor"].isin(key_preds) & df_leg2["target"].isin(["CLD", "SWCLD", "fbk_HilatTau", "fbk_MarineLo"])]
    print(sub_l2[["predictor", "target", "N", "r", "ci_lo", "ci_hi", "p_perm", "N_fam", "r_fam", "N_eff", "p_neff"]].to_string(
        index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"
    ))

    # --- Joint Mediation & Partial Correlation Analysis ---
    print("\n--- MEDIATION: Partial r(ERFaci, Cloud Feedback | Base-State Mediator) ---")
    med_rows = []
    for xcol, ycol in [("Net_ACI", "CLD"), ("Net_ACI", "SWCLD"), ("SW_ACI_scat", "SWCLD"), ("ALWP_s6", "SWCLD")]:
        for zcol in ["LWP_glb", "LWP_so", "tau_LWP_prl_h_glb", "tau_LWP_prl_h_so", "SWCRE_glb", "SWCRE_trop", "fliq_so", "dT_wang_best"]:
            if xcol not in m6_rf.columns or ycol not in m6_rf.columns or zcol not in m6_rf.columns:
                continue
            d = m6_rf[[xcol, ycol, zcol]].dropna()
            if len(d) < 7:
                continue
            r_raw, p_raw = stats.pearsonr(d[xcol], d[ycol])
            r_par, p_par, n_p = partial_corr(d[xcol].values, d[ycol].values, d[zcol].values)
            med_rows.append({
                "pair": f"{xcol} vs {ycol}", "mediator": zcol, "N": n_p,
                "r_raw": r_raw, "p_raw": p_raw, "r_partial": r_par, "p_partial": p_par,
                "delta_r": r_par - r_raw,
            })
    df_med = pd.DataFrame(med_rows)
    df_med.to_csv(os.path.join(DATA_DIR, "pillar2_mediation_partial_corr.csv"), index=False)
    print(df_med.to_string(index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"))

    # --- Sister-model Within-Family Comparison Table ---
    print("\n--- WITHIN-FAMILY SISTER-MODEL COMPARISONS (Same Atmospheric Lineage!) ---")
    fam_counts = m6_rf["family"].value_counts()
    multi_fams = sorted(fam_counts[fam_counts >= 2].index.tolist())
    sis_cols = ["family", "model", "Net_ACI", "SW_ACI_scat", "ALWP_s6", "CLD", "SWCLD", "ECS", "LWP_glb", "tau_LWP_prl_h_glb", "SWCRE_glb", "dT_wang_best"]
    sis_cols = [c for c in sis_cols if c in m6_rf.columns]
    df_sis = m6_rf[m6_rf["family"].isin(multi_fams)][sis_cols].sort_values(["family", "CLD"], ascending=[True, False])
    df_sis.to_csv(os.path.join(DATA_DIR, "pillar2_sister_models.csv"), index=False)
    print(df_sis.to_string(index=False, float_format=lambda x: f"{x:.2f}"))

    # --- Section 4: Dedicated Sensitivity & Robustness Audits ---
    sens_rows = []
    # 4a. GISS-E2-1-G p3 vs p1, and adding EC-Earth3 (N=20)
    giss_p3 = z6_all[(z6_all["model"] == "GISS-E2-1-G") & (z6_all["variant"] == "r1i1p3f1")]["Net_ACI"].iloc[0]
    rf_p3 = m6_rf.copy()
    rf_p3.loc[rf_p3["model"] == "GISS-E2-1-G", "Net_ACI"] = giss_p3
    sens_rows.append({"audit": "CMIP6 Net_ACI vs CLD (GISS p3 MATRIX)", **corr_stats(rf_p3["Net_ACI"].values, rf_p3["CLD"].values, families=rf_p3["family"].values)})
    m20 = m6_all[(m6_all["Net_ACI"].notna()) | (m6_all["model"] == "EC-Earth3")].copy()
    m20["Net_ACI_20"] = m20["Net_ACI"].fillna(m20["Net_ACI_t6"])
    sens_rows.append({"audit": "CMIP6 N=20 (incl EC-Earth3 S20) Net_ACI vs CLD", **corr_stats(m20["Net_ACI_20"].values, m20["CLD"].values, families=m20["family"].values)})
    # 4b. LOMO check on HilatTau excluding CESM2
    ht = m56_aie.dropna(subset=["Net_ACI", "fbk_HilatTau"])
    ht_no_c = ht[ht["model"] != "CESM2"]
    sens_rows.append({"audit": "CMIP5+6 Net_ACI vs fbk_HilatTau (excl CESM2)", **corr_stats(ht_no_c["Net_ACI"].values, ht_no_c["fbk_HilatTau"].values, families=ht_no_c["family"].values)})
    # 4c. Liquid-only clwvi exclusion sensitivity
    sub_no_lo = m6_all[(m6_all["LWP_glb"].notna()) & (m6_all["clwvi_is_liquid_only"] == False)]
    sens_rows.append({"audit": "CMIP6 (clwvi_is_liquid_only=False) LWP_glb vs SWCLD", **corr_stats(sub_no_lo["LWP_glb"].values, sub_no_lo["SWCLD"].values, families=sub_no_lo["family"].values)})
    sens_rows.append({"audit": "CMIP6 (clwvi_is_liquid_only=False) LWP_nhmid vs SWCLD", **corr_stats(sub_no_lo["LWP_nhmid"].values, sub_no_lo["SWCLD"].values, families=sub_no_lo["family"].values)})
    rf_no_lo = sub_no_lo.dropna(subset=["Net_ACI"])
    sens_rows.append({"audit": "RFMIP (clwvi_is_liquid_only=False) LWP_glb vs Net_ACI", **corr_stats(rf_no_lo["LWP_glb"].values, rf_no_lo["Net_ACI"].values, families=rf_no_lo["family"].values)})
    # 4d. Interactive-ACI vs Prescribed-aerosol decomposition of All 42 CMIP6 historical CRE models
    no_life_aie = {"MPI-ESM1-2-LR", "MPI-ESM1-2-HR", "AWI-CM-1-1-MR", "NESM3", "CAMS-CSM1-0", "INM-CM4-8", "INM-CM5-0", "FGOALS-g3", "BCC-CSM2-MR", "CIESM"}
    all_w = m6_all.dropna(subset=["CLD", "wang_dRc_aer_raw", "abserr_dT_wang_best"])
    w_aie = all_w[~all_w["model"].isin(no_life_aie)]
    w_no  = all_w[all_w["model"].isin(no_life_aie)]
    sens_rows.append({"audit": "Interactive-ACI CMIP6 (N=32) hist_dNetCRE vs CLD", **corr_stats(w_aie["hist_dNetCRE_50_00_glb"].values, w_aie["CLD"].values, families=w_aie["family"].values)})
    sens_rows.append({"audit": "Interactive-ACI CMIP6 (N=32) wang_resid vs CLD", **corr_stats(w_aie["wang_dRc_aer_raw"].values, w_aie["CLD"].values, families=w_aie["family"].values)})
    sens_rows.append({"audit": "Prescribed/weak-AIE CMIP6 (N=10) hist_dNetCRE vs CLD", **corr_stats(w_no["hist_dNetCRE_50_00_glb"].values, w_no["CLD"].values, families=w_no["family"].values)})
    # 4e. Window sensitivity of key correlations (10y vs 30y vs 50y piControl LWP vs Net_ACI)
    for w_lbl, col in [("10y", "LWP_glb_10y"), ("20y", "LWP_glb_20y"), ("30y", "LWP_glb"), ("50y", "LWP_glb_50y")]:
        if col in m6_rf.columns:
            sens_rows.append({"audit": f"Window {w_lbl}: RFMIP {col} vs Net_ACI", **corr_stats(m6_rf[col].values, m6_rf["Net_ACI"].values, families=m6_rf["family"].values)})
    # 4f. Alternative HadCRUT5 historical warming windows for Berkson split (1995-2014, 1980-2014, 1950-2000)
    for w_col, w_lbl in [
        ("abserr_dT_1995_2014", "HadCRUT5 1995-2014"),
        ("abserr_dT_1980_2014", "HadCRUT5 1980-2014"),
        ("abserr_dT_1950_2000", "HadCRUT5 1950-2000"),
    ]:
        if w_col in m6_rf.columns:
            sw = m6_rf.dropna(subset=["Net_ACI", "CLD", w_col])
            mw = sw[w_col].median()
            sin_w = sw[sw[w_col] <= mw]
            sout_w = sw[sw[w_col] > mw]
            sens_rows.append({"audit": f"Berkson IN-BAND ({w_lbl})", **corr_stats(sin_w["Net_ACI"].values, sin_w["CLD"].values, families=sin_w["family"].values)})
            sens_rows.append({"audit": f"Berkson OUT-OF-BAND ({w_lbl})", **corr_stats(sout_w["Net_ACI"].values, sout_w["CLD"].values, families=sout_w["family"].values)})
    # 4g. Family-level Berkson split (11 CMIP6 RFMIP families: 6 in-band / 5 out-of-band)
    rf_f11 = m6_rf.dropna(subset=["Net_ACI", "CLD", "abserr_dT_wang_best"]).groupby("family", as_index=False)[["Net_ACI", "CLD", "abserr_dT_wang_best"]].mean()
    f11_s = rf_f11.sort_values("abserr_dT_wang_best")
    sens_rows.append({"audit": "Family-level Berkson IN-BAND (6/11 fams)", **corr_stats(f11_s.iloc[:6]["Net_ACI"].values, f11_s.iloc[:6]["CLD"].values)})
    sens_rows.append({"audit": "Family-level Berkson OUT-OF-BAND (5/11 fams)", **corr_stats(f11_s.iloc[6:]["Net_ACI"].values, f11_s.iloc[6:]["CLD"].values)})
    df_sens = pd.DataFrame(sens_rows)
    df_sens.to_csv(os.path.join(DATA_DIR, "pillar12_sensitivity_audits.csv"), index=False)
    print("\n--- SECTION 4: SENSITIVITY & ROBUSTNESS AUDITS ---")
    print(df_sens[["audit", "N", "r", "ci_lo", "ci_hi", "p_perm", "r_fam", "p_neff"]].to_string(
        index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"
    ))

    # -----------------------------------------------------------------------
    # 5. DEDICATED REVIEW-REVISION AUDITS (separate RNG to preserve tables 1-4)
    #    5A: Side-by-side WITH vs WITHOUT MPI-ESM-1-2-HAM across all headline numbers
    #    5B: Quantitative 2x2x2 factorial, Shapley, covariance & residual-physics
    #        attribution of historical anticorrelation (N=42 & Interactive-ACI N=32)
    # -----------------------------------------------------------------------
    rng_rev = np.random.default_rng(20261231)

    # --- 5A: WITH vs WITHOUT MPI-ESM-1-2-HAM ---
    print("\n" + "=" * 90)
    print("SECTION 5A: COMPLETE WITH vs WITHOUT MPI-ESM-1-2-HAM SENSITIVITY AUDIT")
    print("=" * 90)
    m6_rf_no = m6_rf[m6_rf["model"] != "MPI-ESM-1-2-HAM"].copy()
    m56_aie_no = m56_aie[m56_aie["model"] != "MPI-ESM-1-2-HAM"].copy()
    rf_p3_no = rf_p3[rf_p3["model"] != "MPI-ESM-1-2-HAM"].copy()
    m20_no = m20[m20["model"] != "MPI-ESM-1-2-HAM"].copy()

    ham_rows = []
    def add_ham_pair(label, df_w, df_wo, xcol, ycol, use_fam=True):
        st_w = corr_stats(df_w[xcol].values, df_w[ycol].values,
                          families=df_w["family"].values if use_fam else None, rng=rng_rev)
        ham_rows.append({"test": label, "variant": "with_MPI_HAM", **st_w})
        # Reuse identical stats if removing MPI-ESM-1-2-HAM does not change the subset (e.g. IN-BAND)
        if len(df_w) == len(df_wo) and np.allclose(df_w[xcol].values, df_wo[xcol].values, equal_nan=True) and np.allclose(df_w[ycol].values, df_wo[ycol].values, equal_nan=True):
            st_wo = dict(st_w)
        else:
            st_wo = corr_stats(df_wo[xcol].values, df_wo[ycol].values,
                               families=df_wo["family"].values if use_fam else None, rng=rng_rev)
        ham_rows.append({"test": label, "variant": "without_MPI_HAM", **st_wo})

    add_ham_pair("CMIP6 Z23 Net_ACI vs CLD", m6_rf, m6_rf_no, "Net_ACI", "CLD")
    add_ham_pair("CMIP6 Z23 Net_ACI vs SWCLD", m6_rf, m6_rf_no, "Net_ACI", "SWCLD")
    add_ham_pair("CMIP6 Z23 Net_ACI vs ECS", m6_rf, m6_rf_no, "Net_ACI", "ECS")
    add_ham_pair("CMIP6 Z23 SW_ACI_sum vs SWCLD", m6_rf, m6_rf_no, "SW_ACI_sum", "SWCLD")
    add_ham_pair("CMIP6 Z23 SW_ACI_scat vs SWCLD", m6_rf, m6_rf_no, "SW_ACI_scat", "SWCLD")
    add_ham_pair("CMIP6 Z23 SW_ACI_amt vs SWCLD", m6_rf, m6_rf_no, "SW_ACI_amt", "SWCLD")
    add_ham_pair("CMIP6 (incl EC-Earth3) Net_ACI vs CLD", m20, m20_no, "Net_ACI_20", "CLD")
    add_ham_pair("CMIP6 Z23 (GISS p3 MATRIX) Net_ACI vs CLD", rf_p3, rf_p3_no, "Net_ACI", "CLD")
    add_ham_pair("CMIP5+6 AIE Net_ACI vs CLD", m56_aie, m56_aie_no, "Net_ACI", "CLD")
    add_ham_pair("CMIP5+6 AIE SW_ACI_sum vs SWCLD", m56_aie, m56_aie_no, "SW_ACI_sum", "SWCLD")

    # CMIP6 RFMIP Berkson splits (N=18 9/9 vs N=17 9/8)
    s18 = m6_rf.dropna(subset=["Net_ACI", "CLD", "abserr_dT_wang_best"])
    s17 = m6_rf_no.dropna(subset=["Net_ACI", "CLD", "abserr_dT_wang_best"])
    med18 = s18["abserr_dT_wang_best"].median()
    med17 = s17["abserr_dT_wang_best"].median()
    add_ham_pair("CMIP6 RFMIP Berkson ALL (Net_ACI vs CLD)", s18, s17, "Net_ACI", "CLD")
    add_ham_pair("CMIP6 RFMIP Berkson IN-BAND (Net_ACI vs CLD)",
                 s18[s18["abserr_dT_wang_best"] <= med18],
                 s17[s17["abserr_dT_wang_best"] <= med17], "Net_ACI", "CLD")
    add_ham_pair("CMIP6 RFMIP Berkson OUT-OF-BAND (Net_ACI vs CLD)",
                 s18[s18["abserr_dT_wang_best"] > med18],
                 s17[s17["abserr_dT_wang_best"] > med17], "Net_ACI", "CLD")

    # Direct family-level Berkson splits (11 -> 6/5 vs 10 -> 5/5 and 6/4)
    f11 = s18.groupby("family", as_index=False)[["Net_ACI", "CLD", "abserr_dT_wang_best"]].mean().sort_values("abserr_dT_wang_best")
    f10 = s17.groupby("family", as_index=False)[["Net_ACI", "CLD", "abserr_dT_wang_best"]].mean().sort_values("abserr_dT_wang_best")
    add_ham_pair("CMIP6 Family Berkson ALL (Net_ACI vs CLD)", f11, f10, "Net_ACI", "CLD", use_fam=False)
    add_ham_pair("CMIP6 Family Berkson IN-BAND (6/11 vs 5/10)", f11.iloc[:6], f10.iloc[:5], "Net_ACI", "CLD", use_fam=False)
    add_ham_pair("CMIP6 Family Berkson OUT-OF-BAND (5/11 vs 5/10)", f11.iloc[6:], f10.iloc[5:], "Net_ACI", "CLD", use_fam=False)
    add_ham_pair("CMIP6 Family Berkson OUT-OF-BAND (5/11 vs 4/10 fixed-6)", f11.iloc[6:], f10.iloc[6:], "Net_ACI", "CLD", use_fam=False)

    # Alternative HadCRUT5 windows with vs without MPI-ESM-1-2-HAM
    for w_col, w_lbl in [
        ("abserr_dT_1995_2014", "HadCRUT5 1995-2014"),
        ("abserr_dT_1980_2014", "HadCRUT5 1980-2014"),
        ("abserr_dT_1950_2000", "HadCRUT5 1950-2000"),
    ]:
        if w_col in m6_rf.columns:
            sw_w = m6_rf.dropna(subset=["Net_ACI", "CLD", w_col])
            sw_wo = m6_rf_no.dropna(subset=["Net_ACI", "CLD", w_col])
            mw_w, mw_wo = sw_w[w_col].median(), sw_wo[w_col].median()
            add_ham_pair(f"Berkson IN-BAND ({w_lbl})", sw_w[sw_w[w_col] <= mw_w], sw_wo[sw_wo[w_col] <= mw_wo], "Net_ACI", "CLD")
            add_ham_pair(f"Berkson OUT-OF-BAND ({w_lbl})", sw_w[sw_w[w_col] > mw_w], sw_wo[sw_wo[w_col] > mw_wo], "Net_ACI", "CLD")

    # CMIP5+6 AIE Berkson splits (N=25 13/12 vs N=24 12/12)
    s25 = m56_aie.dropna(subset=["Net_ACI", "CLD", "abserr_dT_wang_best"])
    s24 = m56_aie_no.dropna(subset=["Net_ACI", "CLD", "abserr_dT_wang_best"])
    med25, med24 = s25["abserr_dT_wang_best"].median(), s24["abserr_dT_wang_best"].median()
    for xcol in ["Net_ACI", "SW_ACI_sum"]:
        add_ham_pair(f"CMIP5+6 AIE Berkson ALL ({xcol} vs CLD)", s25, s24, xcol, "CLD")
        add_ham_pair(f"CMIP5+6 AIE Berkson IN-BAND ({xcol} vs CLD)",
                     s25[s25["abserr_dT_wang_best"] <= med25],
                     s24[s24["abserr_dT_wang_best"] <= med24], xcol, "CLD")
        add_ham_pair(f"CMIP5+6 AIE Berkson OUT-OF-BAND ({xcol} vs CLD)",
                     s25[s25["abserr_dT_wang_best"] > med25],
                     s24[s24["abserr_dT_wang_best"] > med24], xcol, "CLD")

    # Historical overlap & Interactive-ACI N=32 with vs without MPI-ESM-1-2-HAM
    if "wang_dRc_aer_raw" in m6_all.columns:
        ov18_w = m6_rf.dropna(subset=["Net_ACI", "CLD", "wang_dRc_aer_raw"])
        ov17_wo = m6_rf_no.dropna(subset=["Net_ACI", "CLD", "wang_dRc_aer_raw"])
        add_ham_pair("RFMIP Overlap raw hist_dNetCRE vs CLD", ov18_w, ov17_wo, "hist_dNetCRE_50_00_glb", "CLD")
        add_ham_pair("RFMIP Overlap wang_resid vs CLD", ov18_w, ov17_wo, "wang_dRc_aer_raw", "CLD")
        w_aie_no = w_aie[w_aie["model"] != "MPI-ESM-1-2-HAM"]
        add_ham_pair("Interactive-ACI CMIP6 raw hist_dNetCRE vs CLD", w_aie, w_aie_no, "hist_dNetCRE_50_00_glb", "CLD")
        add_ham_pair("Interactive-ACI CMIP6 wang_resid vs CLD", w_aie, w_aie_no, "wang_dRc_aer_raw", "CLD")

    df_ham = pd.DataFrame(ham_rows)
    df_ham.to_csv(os.path.join(DATA_DIR, "pillar1_mpi_ham_sensitivity.csv"), index=False)
    print(df_ham[["test", "variant", "N", "r", "ci_lo", "ci_hi", "p_perm", "N_fam", "r_fam", "p_neff"]].to_string(
        index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"
    ))

    # Pillar 2 mediation partial correlation with vs without MPI-ESM-1-2-HAM
    med_ham_rows = []
    for zcol in ["LWP_glb", "LWP_so", "tau_LWP_prl_h_glb", "tau_LWP_prl_h_so", "fliq_so", "SWCRE_trop", "clt_glb"]:
        for tag, df_u in [("with_MPI_HAM", m6_rf), ("without_MPI_HAM", m6_rf_no)]:
            if zcol not in df_u.columns:
                continue
            d = df_u[["Net_ACI", "CLD", zcol]].dropna()
            r_raw, p_raw = stats.pearsonr(d["Net_ACI"], d["CLD"])
            r_par, p_par, n_p = partial_corr(d["Net_ACI"].values, d["CLD"].values, d[zcol].values)
            med_ham_rows.append({
                "mediator": zcol, "variant": tag, "N": n_p,
                "r_raw": r_raw, "r_partial": r_par, "delta_r": r_par - r_raw,
                "delta_r2": r_par**2 - r_raw**2, "p_partial": p_par,
            })
    df_med_ham = pd.DataFrame(med_ham_rows)
    df_med_ham.to_csv(os.path.join(DATA_DIR, "pillar2_mediation_mpi_ham_sensitivity.csv"), index=False)

    # --- 5B: 2x2x2 Factorial, Shapley, Covariance & Residual-Physics Attribution (Point 2) ---
    if "wang_dRc_aer_raw" in m6_all.columns:
        from itertools import permutations
        print("\n" + "=" * 90)
        print("SECTION 5B: 3-FACTOR ATTRIBUTION OF HISTORICAL ANTICORRELATION (N=42 & INT-ACI N=32)")
        print("=" * 90)
        all_w42 = all_w.copy()
        all_w42["is_aie"] = ~all_w42["model"].isin(no_life_aie)
        med42_val = all_w42["abserr_dT_wang_best"].median()

        fac_rows = []
        shap_rows = []
        for mode_lbl, use_cmed, resid_col in [
            ("subset_median_raw_resid", False, "wang_dRc_aer_raw"),
            ("common_median_raw_resid", True,  "wang_dRc_aer_raw"),
            ("subset_median_mask_resid", False, "wang_dRc_aer_mask"),
        ]:
            vals_r, vals_r2, vals_rfam, vals_rfam2 = {}, {}, {}, {}
            for P in (0, 1):
                for R in (0, 1):
                    for S in (0, 1):
                        df_sub = all_w42 if P == 1 else all_w42[all_w42["is_aie"]]
                        if S == 1:
                            m_cut = med42_val if use_cmed else df_sub["abserr_dT_wang_best"].median()
                            df_sub = df_sub[df_sub["abserr_dT_wang_best"] <= m_cut]
                        col = resid_col if R == 1 else "hist_dNetCRE_50_00_glb"
                        st = corr_stats(df_sub[col].values, df_sub["CLD"].values,
                                        families=df_sub["family"].values, rng=rng_rev)
                        vals_r[(P, R, S)] = st["r"]
                        vals_r2[(P, R, S)] = st["r2"]
                        vals_rfam[(P, R, S)] = st["r_fam"]
                        vals_rfam2[(P, R, S)] = st["r_fam"] ** 2
                        fac_rows.append({
                            "mode": mode_lbl, "P_prescribed_incl": P, "R_resid_sub": R, "S_inband_sel": S,
                            "sample_desc": f"{'All42' if P else 'Int32'}|{'Resid' if R else 'RawCRE'}|{'InBand' if S else 'Uncond'}",
                            **st
                        })
            # Exact Shapley over all 3! = 6 orderings from (0,0,0) -> (1,1,1)
            fnames = ["P_prescribed_heterog", "R_resid_subtraction", "S_warming_selection"]
            for level_lbl, vr, vr2 in [("model_level", vals_r, vals_r2), ("family_level", vals_rfam, vals_rfam2)]:
                sh_r = {f: 0.0 for f in fnames}
                sh_r2 = {f: 0.0 for f in fnames}
                for perm in permutations([0, 1, 2]):
                    cur = [0, 0, 0]
                    for idx in perm:
                        prev = tuple(cur)
                        cur[idx] = 1
                        nxt = tuple(cur)
                        sh_r[fnames[idx]] += (vr[nxt] - vr[prev]) / 6.0
                        sh_r2[fnames[idx]] += (vr2[nxt] - vr2[prev]) / 6.0
                tot_dr = vr[(1, 1, 1)] - vr[(0, 0, 0)]
                tot_dr2 = vr2[(1, 1, 1)] - vr2[(0, 0, 0)]
                r2_full = vr2[(1, 1, 1)]
                for f in fnames:
                    shap_rows.append({
                        "mode": mode_lbl, "level": level_lbl, "factor": f,
                        "r_base_000": vr[(0, 0, 0)], "r2_base_000": vr2[(0, 0, 0)],
                        "r_full_111": vr[(1, 1, 1)], "r2_full_111": r2_full,
                        "shapley_dr": sh_r[f], "pct_of_dr_gain": 100.0 * sh_r[f] / tot_dr,
                        "shapley_dr2": sh_r2[f], "pct_of_dr2_gain": 100.0 * sh_r2[f] / tot_dr2,
                        "pct_of_total_r2": 100.0 * sh_r2[f] / r2_full,
                    })
                # Also 2-factor unconditioned (0,0,0) -> (1,1,0)
                dr2_u = vr2[(1, 1, 0)] - vr2[(0, 0, 0)]
                sh_p_u = 0.5 * ((vr2[(1, 0, 0)] - vr2[(0, 0, 0)]) + (vr2[(1, 1, 0)] - vr2[(0, 1, 0)]))
                sh_r_u = 0.5 * ((vr2[(0, 1, 0)] - vr2[(0, 0, 0)]) + (vr2[(1, 1, 0)] - vr2[(1, 0, 0)]))
                for f_u, val_u in [("Uncond_2fac_P_prescribed", sh_p_u), ("Uncond_2fac_R_resid_sub", sh_r_u)]:
                    shap_rows.append({
                        "mode": mode_lbl, "level": level_lbl, "factor": f_u,
                        "r_base_000": vr[(0, 0, 0)], "r2_base_000": vr2[(0, 0, 0)],
                        "r_full_111": vr[(1, 1, 0)], "r2_full_111": vr2[(1, 1, 0)],
                        "shapley_dr": np.nan, "pct_of_dr_gain": np.nan,
                        "shapley_dr2": val_u, "pct_of_dr2_gain": 100.0 * val_u / dr2_u,
                        "pct_of_total_r2": 100.0 * val_u / vr2[(1, 1, 0)],
                    })
                # Also 2-factor fixed-residual (0,1,0) -> (1,1,1): holding Wang residual fixed, decompose P and S!
                dr2_fr = vr2[(1, 1, 1)] - vr2[(0, 1, 0)]
                dr_fr  = vr[(1, 1, 1)] - vr[(0, 1, 0)]
                sh_p_fr_r2 = 0.5 * ((vr2[(1, 1, 0)] - vr2[(0, 1, 0)]) + (vr2[(1, 1, 1)] - vr2[(0, 1, 1)]))
                sh_s_fr_r2 = 0.5 * ((vr2[(0, 1, 1)] - vr2[(0, 1, 0)]) + (vr2[(1, 1, 1)] - vr2[(1, 1, 0)]))
                sh_p_fr_r  = 0.5 * ((vr[(1, 1, 0)] - vr[(0, 1, 0)]) + (vr[(1, 1, 1)] - vr[(0, 1, 1)]))
                sh_s_fr_r  = 0.5 * ((vr[(0, 1, 1)] - vr[(0, 1, 0)]) + (vr[(1, 1, 1)] - vr[(1, 1, 0)]))
                for f_fr, vr_f, vr2_f in [
                    ("FixedResid_2fac_P_prescribed", sh_p_fr_r, sh_p_fr_r2),
                    ("FixedResid_2fac_S_warming_sel", sh_s_fr_r, sh_s_fr_r2),
                ]:
                    shap_rows.append({
                        "mode": mode_lbl, "level": level_lbl, "factor": f_fr,
                        "r_base_000": vr[(0, 1, 0)], "r2_base_000": vr2[(0, 1, 0)],
                        "r_full_111": vr[(1, 1, 1)], "r2_full_111": r2_full,
                        "shapley_dr": vr_f, "pct_of_dr_gain": 100.0 * vr_f / dr_fr,
                        "shapley_dr2": vr2_f, "pct_of_dr2_gain": 100.0 * vr2_f / dr2_fr,
                        "pct_of_total_r2": 100.0 * vr2_f / r2_full,
                    })

        df_fac = pd.DataFrame(fac_rows)
        df_shap = pd.DataFrame(shap_rows)
        df_fac.to_csv(os.path.join(DATA_DIR, "pillar1_wang_3factor_factorial.csv"), index=False)
        df_shap.to_csv(os.path.join(DATA_DIR, "pillar1_wang_3factor_shapley.csv"), index=False)

        print("2x2x2 Factorial Table (subset_median_raw_resid):")
        print(df_fac[df_fac["mode"] == "subset_median_raw_resid"][
            ["sample_desc", "N", "r", "r2", "p_perm", "N_fam", "r_fam", "p_neff"]
        ].to_string(index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"))

        print("\nShapley Attribution (subset_median_raw_resid, model-level & family-level):")
        print(df_shap[df_shap["mode"] == "subset_median_raw_resid"][
            ["level", "factor", "shapley_dr", "shapley_dr2", "pct_of_dr2_gain", "pct_of_total_r2"]
        ].to_string(index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.1f}"))

        # Exact covariance decomposition + RFMIP-18 residual-subtraction physics diagnostic + Int32 LOFO
        cov_rows = []
        for grp_lbl, df_g in [("All42_Uncond", all_w42), ("All42_InBand", all_w42[all_w42["abserr_dT_wang_best"] <= med42_val])]:
            for metric in ["hist_dNetCRE_50_00_glb", "wang_dRc_aer_raw", "wang_dRc_aer_mask"]:
                x, y, g = df_g[metric].values, df_g["CLD"].values, df_g["is_aie"].values
                scp_tot = float(np.sum((x - x.mean()) * (y - y.mean())))
                scp_within = float(sum(np.sum((x[g == gv] - x[g == gv].mean()) * (y[g == gv] - y[g == gv].mean())) for gv in [False, True]))
                scp_between = float(sum(np.sum(g == gv) * (x[g == gv].mean() - x.mean()) * (y[g == gv].mean() - y.mean()) for gv in [False, True]))
                cov_rows.append({
                    "subset": grp_lbl, "metric": metric, "N": len(df_g),
                    "r": float(stats.pearsonr(x, y)[0]),
                    "scp_total": scp_tot, "scp_within": scp_within, "scp_between_AIE_vs_Prescr": scp_between,
                    "pct_within": 100.0 * scp_within / scp_tot, "pct_between": 100.0 * scp_between / scp_tot,
                })
        df_cov = pd.DataFrame(cov_rows)
        df_cov.to_csv(os.path.join(DATA_DIR, "pillar1_wang_covariance_decomp.csv"), index=False)
        print("\nExact Between-Group (Prescribed vs Interactive) vs Within-Group Covariance Decomposition:")
        print(df_cov[["subset", "metric", "N", "r", "pct_within", "pct_between"]].to_string(
            index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.1f}"
        ))

        # RFMIP-18 residual-subtraction physics diagnostic + Int32 alpha-attenuation & NCAR-CAM LOFO
        diag_rows = []
        for lbl_ov, d_ov in [("RFMIP18_withHAM", ov_w), ("RFMIP17_noHAM", ov_w[ov_w["model"] != "MPI-ESM-1-2-HAM"])]:
            X = np.column_stack([np.ones(len(d_ov)), d_ov["Net_ACI"].values,
                                 (d_ov["CLD"] * d_ov["dT_glb_1950_2000_m_1850_1900"]).values])
            y_raw = d_ov["hist_dNetCRE_50_00_glb"].values
            y_msk = y_raw + 0.20 * d_ov["dT_glb_1950_2000_m_1850_1900"].values
            for y_lbl, yv in [("raw_dNetCRE", y_raw), ("mask_adj_dNetCRE", y_msk)]:
                beta = np.linalg.lstsq(X, yv, rcond=None)[0]
                res_v = yv - X @ beta
                s2 = np.sum(res_v**2) / (len(d_ov) - 3)
                se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
                rmse_raw = float(np.sqrt(np.mean((y_raw - d_ov["Net_ACI"].values)**2)))
                rmse_wng = float(np.sqrt(np.mean((d_ov["wang_dRc_aer_raw"].values - d_ov["Net_ACI"].values)**2)))
                r_err, p_err = stats.pearsonr(d_ov["wang_dRc_aer_raw"].values - d_ov["Net_ACI"].values, d_ov["CLD"].values)
                diag_rows.append({
                    "sample": lbl_ov, "response": y_lbl, "N": len(d_ov),
                    "b0": beta[0], "b_NetACI": beta[1], "se_NetACI": se[1],
                    "b_CLDdT50": beta[2], "se_CLDdT50": se[2],
                    "rmse_raw_vs_NetACI": rmse_raw, "rmse_wang_vs_NetACI": rmse_wng,
                    "r_wang_minus_NetACI_vs_CLD": r_err, "p_wang_minus_NetACI_vs_CLD": p_err,
                })
        df_rdiag = pd.DataFrame(diag_rows)
        df_rdiag.to_csv(os.path.join(DATA_DIR, "pillar1_wang_residual_physics_diag.csv"), index=False)
        print("\nRFMIP Residual-Subtraction Physics Diagnostic:")
        print(df_rdiag[["sample", "response", "b_NetACI", "b_CLDdT50", "se_CLDdT50", "rmse_raw_vs_NetACI", "rmse_wang_vs_NetACI", "r_wang_minus_NetACI_vs_CLD"]].to_string(
            index=False, float_format=lambda x: f"{x:+.3f}"
        ))

        # Int32 alpha-attenuation, leave-one-family-out, and within/between-family decomposition
        int32_rows = []
        for alpha in [0.0, 0.25, 0.5, 0.75, 1.0]:
            est = w_aie["hist_dNetCRE_50_00_glb"] - alpha * w_aie["CLD"] * w_aie["dT_glb_1950_2000_m_1850_1900"]
            r_a, p_a = stats.pearsonr(est, w_aie["CLD"])
            int32_rows.append({"check": f"Int32_alpha_{alpha:.2f}", "N": len(w_aie), "r": r_a, "r2": r_a**2, "p": p_a})
        for fam_drop in sorted(w_aie["family"].unique()):
            sub_f = w_aie[w_aie["family"] != fam_drop]
            r_f, p_f = stats.pearsonr(sub_f["wang_dRc_aer_raw"], sub_f["CLD"])
            int32_rows.append({"check": f"Int32_drop_{fam_drop}", "N": len(sub_f), "r": r_f, "r2": r_f**2, "p": p_f})
        # Equal-family-weight WLS & within-family fixed effects (all 12 families and excl. NCAR-CAM)
        x32, y32, f32 = w_aie["wang_dRc_aer_raw"].values, w_aie["CLD"].values, w_aie["family"].values
        wts32 = np.array([1.0 / np.sum(f32 == f) for f in f32])
        mx32, my32 = np.average(x32, weights=wts32), np.average(y32, weights=wts32)
        r_wls32 = float(np.sum(wts32 * (x32 - mx32) * (y32 - my32)) / np.sqrt(np.sum(wts32 * (x32 - mx32)**2) * np.sum(wts32 * (y32 - my32)**2)))
        rx_fe = x32 - np.array([x32[f32 == f].mean() for f in f32])
        ry_fe = y32 - np.array([y32[f32 == f].mean() for f in f32])
        r_fe = float(np.corrcoef(rx_fe, ry_fe)[0, 1])
        df_fe = len(x32) - len(set(f32)) - 1
        p_fe = float(2.0 * stats.t.sf(abs(r_fe * np.sqrt(df_fe / (1.0 - r_fe**2))), df=df_fe))
        m_nc = f32 != "NCAR-CAM"
        rx_fe_nc = x32[m_nc] - np.array([x32[f32 == f].mean() for f in f32[m_nc]])
        ry_fe_nc = y32[m_nc] - np.array([y32[f32 == f].mean() for f in f32[m_nc]])
        r_fe_nc = float(np.corrcoef(rx_fe_nc, ry_fe_nc)[0, 1])
        df_fe_nc = int(np.sum(m_nc)) - len(set(f32[m_nc])) - 1
        p_fe_nc = float(2.0 * stats.t.sf(abs(r_fe_nc * np.sqrt(df_fe_nc / (1.0 - r_fe_nc**2))), df=df_fe_nc))
        int32_rows.append({"check": "Int32_equal_family_weight_WLS", "N": len(w_aie), "r": r_wls32, "r2": r_wls32**2, "p": np.nan})
        int32_rows.append({"check": "Int32_within_family_FE_all12", "N": len(w_aie), "r": r_fe, "r2": r_fe**2, "p": p_fe})
        int32_rows.append({"check": "Int32_within_family_FE_excl_NCAR", "N": int(np.sum(m_nc)), "r": r_fe_nc, "r2": r_fe_nc**2, "p": p_fe_nc})
        df_int32 = pd.DataFrame(int32_rows)
        df_int32.to_csv(os.path.join(DATA_DIR, "pillar1_wang_int32_checks.csv"), index=False)

        # Exact per-family within/between SCP decomposition inside Int32
        scp_tot32 = float(np.sum((x32 - x32.mean()) * (y32 - y32.mean())))
        fdec_rows = []
        for fam_u in sorted(set(f32)):
            mf = f32 == fam_u
            xf, yf = x32[mf], y32[mf]
            sw = float(np.sum((xf - xf.mean()) * (yf - yf.mean())))
            sb = float(len(xf) * (xf.mean() - x32.mean()) * (yf.mean() - y32.mean()))
            r_in_f = float(stats.pearsonr(xf, yf)[0]) if len(xf) >= 3 else np.nan
            fdec_rows.append({
                "family": fam_u, "n_models": int(len(xf)),
                "mean_CLD": float(yf.mean()), "mean_wang_resid": float(xf.mean()),
                "within_SCP": sw, "between_SCP": sb,
                "pct_total_SCP_between": 100.0 * sb / scp_tot32,
                "r_within_family": r_in_f,
            })
        df_fdec = pd.DataFrame(fdec_rows)
        df_fdec.to_csv(os.path.join(DATA_DIR, "pillar1_wang_int32_family_decomp.csv"), index=False)

        # 3-Factor Shapley robustness across warming quantiles, stricter aerosol set, warming windows & SW-only
        rob_rows = []
        prescr_strict = no_life_aie | {"IPSL-CM6A-LR", "CNRM-CM6-1", "CNRM-ESM2-1", "CNRM-CM6-1-HR"}
        all_w42["abserr_50_00_full"] = (all_w42["dT_glb_1950_2000_m_1850_1900"] - obs_dT_50_00).abs()
        rob_specs = [
            ("Primary_Int32_q40",       all_w42, no_life_aie,   "abserr_dT_wang_best", 0.40, "hist_dNetCRE_50_00_glb", "wang_dRc_aer_raw", "CLD"),
            ("Primary_Int32_q50",       all_w42, no_life_aie,   "abserr_dT_wang_best", 0.50, "hist_dNetCRE_50_00_glb", "wang_dRc_aer_raw", "CLD"),
            ("Primary_Int32_q60",       all_w42, no_life_aie,   "abserr_dT_wang_best", 0.60, "hist_dNetCRE_50_00_glb", "wang_dRc_aer_raw", "CLD"),
            ("Strict_Int28_q50",        all_w42, prescr_strict, "abserr_dT_wang_best", 0.50, "hist_dNetCRE_50_00_glb", "wang_dRc_aer_raw", "CLD"),
            ("Window_1995_2014_N33",    all_w42.dropna(subset=["abserr_dT_1995_2014"]), no_life_aie, "abserr_dT_1995_2014", 0.50, "hist_dNetCRE_50_00_glb", "wang_dRc_aer_raw", "CLD"),
            ("Window_1980_2014_N33",    all_w42.dropna(subset=["abserr_dT_1980_2014"]), no_life_aie, "abserr_dT_1980_2014", 0.50, "hist_dNetCRE_50_00_glb", "wang_dRc_aer_raw", "CLD"),
            ("Window_1950_2000_N42",    all_w42, no_life_aie,   "abserr_50_00_full",   0.50, "hist_dNetCRE_50_00_glb", "wang_dRc_aer_raw", "CLD"),
            ("SW_only_SWCLD_N42",       all_w42, no_life_aie,   "abserr_dT_wang_best", 0.50, "hist_dSWCRE_50_00_glb",  "wang_dRc_aer_SW",  "SWCLD"),
        ]
        for r_lbl, df_r, exc_s, wcol, qv, c_raw, c_res, ycol_r in rob_specs:
            vr2 = {}
            for P in (0, 1):
                for R in (0, 1):
                    for S in (0, 1):
                        sub = df_r if P == 1 else df_r[~df_r["model"].isin(exc_s)]
                        if S == 1:
                            sub = sub[sub[wcol] <= sub[wcol].quantile(qv)]
                        col = c_res if R == 1 else c_raw
                        vr2[(P, R, S)] = float(stats.pearsonr(sub[col], sub[ycol_r])[0] ** 2)
            sh = [0.0, 0.0, 0.0]
            for perm in permutations([0, 1, 2]):
                cur = [0, 0, 0]
                for idx in perm:
                    prev = tuple(cur); cur[idx] = 1; nxt = tuple(cur)
                    sh[idx] += (vr2[nxt] - vr2[prev]) / 6.0
            tot_g = vr2[(1, 1, 1)] - vr2[(0, 0, 0)]
            rob_rows.append({
                "spec": r_lbl, "N_all": len(df_r), "N_int": int((~df_r["model"].isin(exc_s)).sum()),
                "r2_base_000": vr2[(0, 0, 0)], "r2_int_resid_010": vr2[(0, 1, 0)], "r2_full_111": vr2[(1, 1, 1)],
                "shapley_S_dr2": sh[2], "pct_gain_S": 100.0 * sh[2] / tot_g,
                "shapley_P_dr2": sh[0], "pct_gain_P": 100.0 * sh[0] / tot_g,
                "shapley_R_dr2": sh[1], "pct_gain_R": 100.0 * sh[1] / tot_g,
            })
        df_rob = pd.DataFrame(rob_rows)
        df_rob.to_csv(os.path.join(DATA_DIR, "pillar1_wang_3factor_robustness.csv"), index=False)

        # Cook's distance, leverage, LOMO Hotelling P(rho0<=-0.5), dual-corner exclusion & rank-robust diagnostics
        from scipy import special as sp_special
        _trapz_lomo = getattr(np, "trapezoid", getattr(np, "trapz", None))
        def _hotelling_p_le_m05(r_obs, n_obs):
            rhos = np.linspace(-0.9999, 0.9999, 2001)
            ll = 0.5 * (n_obs - 1) * np.log(1.0 - rhos**2) - (n_obs - 1.5) * np.log(1.0 - rhos * r_obs) + np.log(sp_special.hyp2f1(0.5, 0.5, n_obs - 0.5, 0.5 * (1.0 + rhos * r_obs)))
            ll -= np.max(ll)
            pdf = np.exp(ll); pdf /= _trapz_lomo(pdf, rhos)
            return float(_trapz_lomo(pdf[rhos <= -0.5], rhos[rhos <= -0.5]))

        x19, y19 = m6_rf["CLD"].values, m6_rf["Net_ACI"].values
        X19 = np.column_stack([np.ones(len(x19)), x19])
        b19 = np.linalg.lstsq(X19, y19, rcond=None)[0]
        res19 = y19 - X19 @ b19
        h19 = np.diag(X19 @ np.linalg.inv(X19.T @ X19) @ X19.T)
        mse19 = float(np.sum(res19**2) / (len(x19) - 2))
        cooks19 = (res19**2 / (2.0 * mse19)) * (h19 / (1.0 - h19)**2)
        inf_rows = []
        for i in range(len(x19)):
            r_di, p_di = stats.pearsonr(np.delete(x19, i), np.delete(y19, i))
            inf_rows.append({
                "model": m6_rf["model"].iloc[i], "family": m6_rf["family"].iloc[i],
                "CLD": float(x19[i]), "Net_ACI": float(y19[i]),
                "leverage_h": float(h19[i]), "cooks_D": float(cooks19[i]),
                "r_drop_model": float(r_di), "p_drop_model": float(p_di),
                "hotelling_P_le_m05_drop": _hotelling_p_le_m05(float(r_di), len(x19) - 1),
            })
        df_inf = pd.DataFrame(inf_rows).sort_values("cooks_D", ascending=False)
        df_inf.to_csv(os.path.join(DATA_DIR, "pillar1_influence_diagnostics.csv"), index=False)

        # Dual-corner exclusion, rank-robust correlations & multi-realization averaging
        m6_no2 = m6_rf[~m6_rf["model"].isin(["MPI-ESM-1-2-HAM", "CESM2"])]
        z6_p1_all = z6_all[~((z6_all["model"] == "GISS-E2-1-G") & (z6_all["variant"] == "r1i1p3f1"))]
        z6_mavg = z6_p1_all.groupby("model", as_index=False)[["Net_ACI", "SW_ACI_sum"]].mean()
        m_mavg = m6_all[["model", "family", "CLD", "SWCLD"]].merge(z6_mavg, on="model", how="inner")
        m_mavg_no = m_mavg[m_mavg["model"] != "MPI-ESM-1-2-HAM"]
        rob_rank_rows = [
            {"check": "CMIP6_N19_Spearman_withHAM", "N": len(m6_rf), "stat": float(stats.spearmanr(m6_rf["Net_ACI"], m6_rf["CLD"])[0]), "p": float(stats.spearmanr(m6_rf["Net_ACI"], m6_rf["CLD"])[1])},
            {"check": "CMIP6_N18_Spearman_noHAM",   "N": len(m6_rf_no), "stat": float(stats.spearmanr(m6_rf_no["Net_ACI"], m6_rf_no["CLD"])[0]), "p": float(stats.spearmanr(m6_rf_no["Net_ACI"], m6_rf_no["CLD"])[1])},
            {"check": "CMIP6_N19_Kendall_withHAM",  "N": len(m6_rf), "stat": float(stats.kendalltau(m6_rf["Net_ACI"], m6_rf["CLD"])[0]), "p": float(stats.kendalltau(m6_rf["Net_ACI"], m6_rf["CLD"])[1])},
            {"check": "CMIP6_N18_Kendall_noHAM",    "N": len(m6_rf_no), "stat": float(stats.kendalltau(m6_rf_no["Net_ACI"], m6_rf_no["CLD"])[0]), "p": float(stats.kendalltau(m6_rf_no["Net_ACI"], m6_rf_no["CLD"])[1])},
            {"check": "CMIP6_N17_excl_MPIHAM_and_CESM2", "N": len(m6_no2), "stat": float(stats.pearsonr(m6_no2["Net_ACI"], m6_no2["CLD"])[0]), "p": float(stats.pearsonr(m6_no2["Net_ACI"], m6_no2["CLD"])[1])},
            {"check": "CMIP6_N19_multi_realization_avg_withHAM", "N": len(m_mavg), "stat": float(stats.pearsonr(m_mavg["Net_ACI"], m_mavg["CLD"])[0]), "p": float(stats.pearsonr(m_mavg["Net_ACI"], m_mavg["CLD"])[1])},
            {"check": "CMIP6_N18_multi_realization_avg_noHAM",   "N": len(m_mavg_no), "stat": float(stats.pearsonr(m_mavg_no["Net_ACI"], m_mavg_no["CLD"])[0]), "p": float(stats.pearsonr(m_mavg_no["Net_ACI"], m_mavg_no["CLD"])[1])},
        ]
        pd.DataFrame(rob_rank_rows).to_csv(os.path.join(DATA_DIR, "pillar1_robust_rank_checks.csv"), index=False)

        # Empirical collider calibration (dT_hist regression, continuous partial r, variance cancellation R_comp & Net_tot)
        cal_rows = []
        T0_cal = obs_dT_wang
        for lbl_c, df_c, xcol_c, ycol_c in [
            ("CMIP6_N18_withHAM_NetACI_CLD",    s18, "Net_ACI", "CLD"),
            ("CMIP6_N17_noHAM_NetACI_CLD",      s17, "Net_ACI", "CLD"),
            ("CMIP6_N18_withHAM_NetTot_CLD",    s18, "Net_tot", "CLD"),
            ("CMIP6_N17_noHAM_NetTot_CLD",      s17, "Net_tot", "CLD"),
            ("CMIP6_N18_withHAM_NetTot_NET",    s18, "Net_tot", "NET"),
            ("CMIP6_N17_noHAM_NetTot_NET",      s17, "Net_tot", "NET"),
            ("CMIP56_N25_withHAM_NetACI_CLD",   s25, "Net_ACI", "CLD"),
            ("CMIP56_N24_noHAM_NetACI_CLD",     s24, "Net_ACI", "CLD"),
            ("All42_wang_resid_CLD",            all_w42, "wang_dRc_aer_raw", "CLD"),
            ("Int32_wang_resid_CLD",            w_aie, "wang_dRc_aer_raw", "CLD"),
        ]:
            dc = df_c.dropna(subset=[xcol_c, ycol_c, "dT_wang_best"])
            xv, yv, dtv = dc[xcol_c].values, dc[ycol_c].values, dc["dT_wang_best"].values
            r_raw, p_raw = stats.pearsonr(xv, yv)
            r_par, p_par, _ = partial_corr(xv, yv, dtv)
            Xc = np.column_stack([np.ones(len(dtv)), xv, yv])
            bc = np.linalg.lstsq(Xc, dtv, rcond=None)[0]
            resc = dtv - Xc @ bc
            r2_dt = float(1.0 - np.sum(resc**2) / np.sum((dtv - dtv.mean())**2))
            sd_dt = float(np.std(resc, ddof=3))
            R_comp = float(np.var(xv + T0_cal * yv, ddof=1) / (np.var(xv, ddof=1) + (T0_cal**2) * np.var(yv, ddof=1)))
            cal_rows.append({
                "case": lbl_c, "N": len(dc), "r_raw": float(r_raw), "p_raw": float(p_raw),
                "r_partial_given_dT": float(r_par), "p_partial_given_dT": float(p_par),
                "R2_dT_given_xy": r2_dt, "sd_dT_resid_K": sd_dt,
                "beta_x": float(bc[1]), "beta_y": float(bc[2]), "R_comp_var_ratio": R_comp,
            })
        # Also record Net_tot / Net_ARI cross-model correlations with and without MPI-ESM-1-2-HAM
        for lbl_t, df_t, xcol_t, ycol_t in [
            ("CMIP6_N19_withHAM_NetTot_CLD", m6_rf, "Net_tot", "CLD"),
            ("CMIP6_N18_noHAM_NetTot_CLD",   m6_rf_no, "Net_tot", "CLD"),
            ("CMIP6_N19_withHAM_NetTot_NET", m6_rf, "Net_tot", "NET"),
            ("CMIP6_N18_noHAM_NetTot_NET",   m6_rf_no, "Net_tot", "NET"),
            ("CMIP6_N19_withHAM_NetARI_NetACI", m6_rf, "Net_ARI", "Net_ACI"),
            ("CMIP6_N18_noHAM_NetARI_NetACI",   m6_rf_no, "Net_ARI", "Net_ACI"),
            ("CMIP56_N26_withHAM_NetTot_CLD", m56_aie, "Net_tot", "CLD"),
            ("CMIP56_N25_noHAM_NetTot_CLD",   m56_aie_no, "Net_tot", "CLD"),
        ]:
            xv, yv = df_t[xcol_t].values, df_t[ycol_t].values
            r_t, p_t = stats.pearsonr(xv, yv)
            R_comp_t = float(np.var(xv + T0_cal * yv, ddof=1) / (np.var(xv, ddof=1) + (T0_cal**2) * np.var(yv, ddof=1)))
            cal_rows.append({
                "case": lbl_t, "N": len(df_t), "r_raw": float(r_t), "p_raw": float(p_t),
                "r_partial_given_dT": np.nan, "p_partial_given_dT": np.nan,
                "R2_dT_given_xy": np.nan, "sd_dT_resid_K": np.nan,
                "beta_x": np.nan, "beta_y": np.nan, "R_comp_var_ratio": R_comp_t,
            })
        df_cal = pd.DataFrame(cal_rows)
        df_cal.to_csv(os.path.join(DATA_DIR, "pillar1_empirical_collider_calibration.csv"), index=False)

        r_a05 = float(df_int32.loc[df_int32["check"] == "Int32_alpha_0.50", "r"].iloc[0])
        p_a05 = float(df_int32.loc[df_int32["check"] == "Int32_alpha_0.50", "p"].iloc[0])
        r_nocam = float(df_int32.loc[df_int32["check"] == "Int32_drop_NCAR-CAM", "r"].iloc[0])
        p_nocam = float(df_int32.loc[df_int32["check"] == "Int32_drop_NCAR-CAM", "p"].iloc[0])
        n_nocam = int(df_int32.loc[df_int32["check"] == "Int32_drop_NCAR-CAM", "N"].iloc[0])
        print(f"\nInt32 (N=32) checks: alpha=0.50 r={r_a05:+.3f} (p={p_a05:.4f}); excl 9 NCAR-CAM (N={n_nocam}) r={r_nocam:+.3f} (p={p_nocam:.4f}); equal-fam WLS r={r_wls32:+.3f}; within-fam FE r={r_fe:+.3f} (p={p_fe:.4f}); within-fam FE excl NCAR r={r_fe_nc:+.3f} (p={p_fe_nc:.4f})")
        print("\n3-Factor Shapley Robustness Across Cutoffs, Strict Aerosol Set, Windows & SW-only:")
        print(df_rob[["spec", "N_all", "N_int", "r2_base_000", "r2_full_111", "pct_gain_S", "pct_gain_P", "pct_gain_R"]].to_string(
            index=False, float_format=lambda x: f"{x:.3f}" if x < 1.5 else f"{x:.1f}"
        ))
        print("\nTop-5 Influence / Cook's D Models in CMIP6 RFMIP (N=19):")
        print(df_inf.head(5)[["model", "CLD", "Net_ACI", "leverage_h", "cooks_D", "r_drop_model"]].to_string(
            index=False, float_format=lambda x: f"{x:+.3f}"
        ))

        # -------------------------------------------------------------------
        # 5C. Non-Parametric Exhaustive Split Permutations, Exact Additive
        #     SW/LW Covariance Decomposition & Int32 Base-State Mediation
        # -------------------------------------------------------------------
        from itertools import combinations
        rng_5c = np.random.default_rng(20270101)

        def split_perm_test(x, y, err, n_in, exact=True, n_mc=50000):
            x = np.asarray(x, dtype=float)
            y = np.asarray(y, dtype=float)
            err = np.asarray(err, dtype=float)
            n = len(x)
            order = np.argsort(err)
            in_obs = order[:n_in]
            out_obs = order[n_in:]
            r_in_obs = float(np.corrcoef(x[in_obs], y[in_obs])[0, 1])
            r_out_obs = float(np.corrcoef(x[out_obs], y[out_obs])[0, 1])
            gap_obs = r_out_obs - r_in_obs

            def batch_corrs(idx_in, idx_out):
                xi, yi = x[idx_in], y[idx_in]
                xo, yo = x[idx_out], y[idx_out]
                xim = xi - xi.mean(axis=1, keepdims=True)
                yim = yi - yi.mean(axis=1, keepdims=True)
                xom = xo - xo.mean(axis=1, keepdims=True)
                yom = yo - yo.mean(axis=1, keepdims=True)
                ri = (xim * yim).sum(axis=1) / np.sqrt((xim * xim).sum(axis=1) * (yim * yim).sum(axis=1))
                ro = (xom * yom).sum(axis=1) / np.sqrt((xom * xom).sum(axis=1) * (yom * yom).sum(axis=1))
                return ri, ro

            if exact:
                in_mat = np.array(list(combinations(range(n), n_in)), dtype=np.int32)
                n_tot = in_mat.shape[0]
                mask = np.ones((n_tot, n), dtype=bool)
                mask[np.arange(n_tot)[:, None], in_mat] = False
                out_mat = np.broadcast_to(np.arange(n, dtype=np.int32), (n_tot, n))[mask].reshape(n_tot, n - n_in)
                ri, ro = batch_corrs(in_mat, out_mat)
                p_gap = float(np.mean((ro - ri) >= gap_obs - 1e-12))
                p_in = float(np.mean(ri <= r_in_obs + 1e-12))
                p_out = float(np.mean(ro >= r_out_obs - 1e-12))
                mode = "exact_exhaustive"
            else:
                # Vectorized Monte Carlo random splits via argpartition on random keys
                keys = rng_5c.random((n_mc, n))
                part = np.argpartition(keys, n_in, axis=1)
                in_mat = part[:, :n_in]
                out_mat = part[:, n_in:]
                ri, ro = batch_corrs(in_mat, out_mat)
                n_tot = n_mc
                p_gap = float((np.sum((ro - ri) >= gap_obs - 1e-12) + 1) / (n_mc + 1))
                p_in = float((np.sum(ri <= r_in_obs + 1e-12) + 1) / (n_mc + 1))
                p_out = float((np.sum(ro >= r_out_obs - 1e-12) + 1) / (n_mc + 1))
                mode = "mc_50k"
            return {
                "method": mode, "N": n, "n_in": n_in, "n_out": n - n_in, "n_splits": int(n_tot),
                "r_in": r_in_obs, "r_out": r_out_obs, "gap_out_minus_in": gap_obs,
                "p_in_1s": p_in, "p_out_1s": p_out, "p_gap_1s": p_gap,
            }

        sperm_rows = []
        for lbl_sp, df_sp, xcol_sp, nin_sp, is_ex in [
            ("CMIP6_N18_withHAM_9_9",   s18,     "Net_ACI",               9,  True),
            ("CMIP6_N17_noHAM_9_8",     s17,     "Net_ACI",               9,  True),
            ("CMIP6_Fam11_withHAM_6_5", f11,     "Net_ACI",               6,  True),
            ("CMIP6_Fam10_noHAM_5_5",   f10,     "Net_ACI",               5,  True),
            ("CMIP6_Fam10_noHAM_6_4",   f10,     "Net_ACI",               6,  True),
            ("CMIP56_N25_withHAM_13_12", s25,    "Net_ACI",               13, False),
            ("CMIP56_N24_noHAM_12_12",  s24,     "Net_ACI",               12, False),
            ("All42_wang_resid_21_21",  all_w42, "wang_dRc_aer_raw",      21, False),
            ("Int32_wang_resid_16_16",  w_aie,   "wang_dRc_aer_raw",      16, False),
            ("Int32_raw_dNetCRE_16_16", w_aie,   "hist_dNetCRE_50_00_glb", 16, False),
        ]:
            sp_res = split_perm_test(df_sp[xcol_sp].values, df_sp["CLD"].values,
                                     df_sp["abserr_dT_wang_best"].values, nin_sp, exact=is_ex)
            sperm_rows.append({"dataset": lbl_sp, **sp_res})
        df_sperm = pd.DataFrame(sperm_rows)
        df_sperm.to_csv(os.path.join(DATA_DIR, "pillar1_exact_split_permutations.csv"), index=False)

        # Exact additive 2x2 and 4x2 SW/LW covariance decomposition of r(Net_ACI, CLD)
        swlw_rows = []
        for lbl_sl, d_sl in [("with_MPI_HAM_N19", m6_rf), ("without_MPI_HAM_N18", m6_rf_no)]:
            x_tot = d_sl["Net_ACI"].values
            y_tot = d_sl["CLD"].values
            denom = float(np.sqrt(np.var(x_tot, ddof=1) * np.var(y_tot, ddof=1)))
            r_tot = float(np.cov(x_tot, y_tot, ddof=1)[0, 1] / denom)
            lw_aci = x_tot - d_sl["SW_ACI_sum"].values
            sw_res = d_sl["SW_ACI_sum"].values - d_sl["SW_ACI_scat"].values - d_sl["SW_ACI_amt"].values
            for scheme, x_parts in [
                ("2x2_SW_LW", [("SW_ACI_sum", d_sl["SW_ACI_sum"].values), ("LW_ACI", lw_aci)]),
                ("4x2_fine",  [("SW_ACI_scat", d_sl["SW_ACI_scat"].values), ("SW_ACI_amt", d_sl["SW_ACI_amt"].values),
                               ("SW_ACI_res", sw_res), ("LW_ACI", lw_aci)]),
            ]:
                for fx_n, fx_v in x_parts:
                    for fy_n, fy_v in [("SWCLD", d_sl["SWCLD"].values), ("LWCLD", d_sl["LWCLD"].values)]:
                        contrib = float(np.cov(fx_v, fy_v, ddof=1)[0, 1] / denom)
                        rp, pp = stats.pearsonr(fx_v, fy_v)
                        swlw_rows.append({
                            "variant": lbl_sl, "scheme": scheme, "N": len(d_sl),
                            "forcing_term": fx_n, "feedback_term": fy_n,
                            "total_r_NetACI_CLD": r_tot, "contrib_to_r": contrib,
                            "own_r": float(rp), "own_p": float(pp),
                        })
        # Also add exact 2x2 SW/LW additive covariance decomposition for coupled historical residuals (Int32, All42)
        all_w42["wang_dRc_aer_LW"] = all_w42["hist_dLWCRE_50_00_glb"] - all_w42["LWCLD"] * all_w42["dT_glb_1950_2000_m_1850_1900"]
        w_aie_lw = all_w42[all_w42["is_aie"]]
        for lbl_h, d_h in [
            ("Hist_Int32_withHAM_N32", w_aie_lw),
            ("Hist_Int32_noHAM_N31",   w_aie_lw[w_aie_lw["model"] != "MPI-ESM-1-2-HAM"]),
            ("Hist_Int23_noNCAR_N23",  w_aie_lw[w_aie_lw["family"] != "NCAR-CAM"]),
            ("Hist_All42_Uncond_N42",  all_w42),
            ("Hist_All42_InBand_N21",  all_w42[all_w42["abserr_dT_wang_best"] <= med42_val]),
        ]:
            xt_h, yt_h = d_h["wang_dRc_aer_raw"].values, d_h["CLD"].values
            den_h = float(np.sqrt(np.var(xt_h, ddof=1) * np.var(yt_h, ddof=1)))
            rt_h = float(np.cov(xt_h, yt_h, ddof=1)[0, 1] / den_h)
            for fx_n, fx_v in [("SW_resid", d_h["wang_dRc_aer_SW"].values), ("LW_resid", d_h["wang_dRc_aer_LW"].values)]:
                for fy_n, fy_v in [("SWCLD", d_h["SWCLD"].values), ("LWCLD", d_h["LWCLD"].values)]:
                    contrib = float(np.cov(fx_v, fy_v, ddof=1)[0, 1] / den_h)
                    rp, pp = stats.pearsonr(fx_v, fy_v)
                    swlw_rows.append({
                        "variant": lbl_h, "scheme": "2x2_hist_SW_LW", "N": len(d_h),
                        "forcing_term": fx_n, "feedback_term": fy_n,
                        "total_r_NetACI_CLD": rt_h, "contrib_to_r": contrib,
                        "own_r": float(rp), "own_p": float(pp),
                    })
        df_swlw = pd.DataFrame(swlw_rows)
        df_swlw.to_csv(os.path.join(DATA_DIR, "pillar1_sw_lw_cov_decomp.csv"), index=False)

        # Base-state mediation on Int32 (with/without MPI-HAM) + RFMIP clt_glb family mediation + drop2 clt check
        int32_med_rows = []
        w_aie_no_5c = w_aie[w_aie["model"] != "MPI-ESM-1-2-HAM"]
        for lbl_im, d_im, xcol_im in [
            ("Int32_withHAM", w_aie, "wang_dRc_aer_raw"),
            ("Int32_noHAM",   w_aie_no_5c, "wang_dRc_aer_raw"),
        ]:
            for zcol_im in ["LWP_glb", "LWP_so", "tau_LWP_prl_h_glb", "tau_LWP_prl_h_so",
                            "fliq_so", "SWCRE_glb", "SWCRE_trop", "clt_glb"]:
                d_sub = d_im[[xcol_im, "CLD", zcol_im]].dropna()
                r0, p0 = stats.pearsonr(d_sub[xcol_im], d_sub["CLD"])
                rp, pp, np_ = partial_corr(d_sub[xcol_im].values, d_sub["CLD"].values, d_sub[zcol_im].values)
                rxz, pxz = stats.pearsonr(d_sub[xcol_im], d_sub[zcol_im])
                ryz, pyz = stats.pearsonr(d_sub["CLD"], d_sub[zcol_im])
                int32_med_rows.append({
                    "subset": lbl_im, "mediator": zcol_im, "N": np_,
                    "r_raw": float(r0), "p_raw": float(p0),
                    "r_partial": float(rp), "p_partial": float(pp),
                    "delta_r": float(rp - r0),
                    "r_x_med": float(rxz), "p_x_med": float(pxz),
                    "r_y_med": float(ryz), "p_y_med": float(pyz),
                })
        # Also record family-level RFMIP clt_glb mediation & drop2 (CIESM/FGOALS-f3-L) Full-CMIP6 clt_glb checks
        for lbl_fm, df_fm in [("RFMIP_fam11_withHAM", m6_rf), ("RFMIP_fam10_noHAM", m6_rf_no)]:
            fg = df_fm.groupby("family", as_index=False)[["Net_ACI", "CLD", "clt_glb"]].mean().dropna()
            r0, p0 = stats.pearsonr(fg["Net_ACI"], fg["CLD"])
            rp, pp, np_ = partial_corr(fg["Net_ACI"].values, fg["CLD"].values, fg["clt_glb"].values)
            rxz, pxz = stats.pearsonr(fg["Net_ACI"], fg["clt_glb"])
            ryz, pyz = stats.pearsonr(fg["CLD"], fg["clt_glb"])
            int32_med_rows.append({
                "subset": lbl_fm, "mediator": "clt_glb", "N": np_,
                "r_raw": float(r0), "p_raw": float(p0),
                "r_partial": float(rp), "p_partial": float(pp),
                "delta_r": float(rp - r0),
                "r_x_med": float(rxz), "p_x_med": float(pxz),
                "r_y_med": float(ryz), "p_y_med": float(pyz),
            })
        df_int32_med = pd.DataFrame(int32_med_rows)
        df_int32_med.to_csv(os.path.join(DATA_DIR, "pillar2_int32_basestate_mediation.csv"), index=False)

        print("\nSection 5C — Exact/MC Non-Parametric Split-Permutation Tests:")
        print(df_sperm[["dataset", "method", "N", "r_in", "r_out", "gap_out_minus_in", "p_in_1s", "p_gap_1s"]].to_string(
            index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"
        ))
        print("\nSection 5C — Exact 4x2 Additive Covariance Decomposition of r(Net_ACI, CLD):")
        print(df_swlw[df_swlw["scheme"] == "4x2_fine"][["variant", "forcing_term", "feedback_term", "contrib_to_r", "own_r", "own_p"]].to_string(
            index=False, float_format=lambda x: f"{x:+.3f}"
        ))
        print("\nSection 5C — Base-State Mediation on Int32 & RFMIP Family clt_glb:")
        print(df_int32_med[["subset", "mediator", "N", "r_raw", "r_partial", "p_partial", "r_x_med", "r_y_med"]].to_string(
            index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"
        ))

        # 3-Factor Shapley sensitivity (without MPI-HAM, without NCAR-CAM, |r|, Fisher z)
        # + fast NumPy model-level and family-cluster bootstrap 95% CIs (2,000 resamples)
        def _fast_shapley(xr, xw, yc, er, aie, metric="r2"):
            vals = {}
            for P in (0, 1):
                for R in (0, 1):
                    for S in (0, 1):
                        m = np.ones(len(yc), dtype=bool) if P == 1 else aie
                        if S == 1:
                            em = er[m]
                            med = np.median(em)
                            m = m & (er <= med)
                        xv = xw[m] if R == 1 else xr[m]
                        yv = yc[m]
                        xm, ym = xv - xv.mean(), yv - yv.mean()
                        den = np.sqrt(np.dot(xm, xm) * np.dot(ym, ym))
                        r = np.dot(xm, ym) / den if den > 0 else np.nan
                        if metric == "r2":
                            v = r * r
                        elif metric == "abs_r":
                            v = -r
                        else:
                            v = np.arctanh(np.clip(-r, -0.9999, 0.9999))
                        vals[(P, R, S)] = v
            sh = [0.0, 0.0, 0.0]
            for perm in permutations([0, 1, 2]):
                cur = [0, 0, 0]
                for idx in perm:
                    prev = tuple(cur); cur[idx] = 1; nxt = tuple(cur)
                    sh[idx] += (vals[nxt] - vals[prev]) / 6.0
            tot = vals[(1, 1, 1)] - vals[(0, 0, 0)]
            return sh[2], sh[0], sh[1], tot, vals[(0, 0, 0)], vals[(1, 1, 1)]

        sboot_rows = []
        for s_lbl, d_sb, met_sb in [
            ("All42_r2_point",          all_w42, "r2"),
            ("All42_noMPIHAM_r2_point", all_w42[all_w42["model"] != "MPI-ESM-1-2-HAM"], "r2"),
            ("All42_noNCAR_r2_point",   all_w42[all_w42["family"] != "NCAR-CAM"], "r2"),
            ("All42_abs_r_point",       all_w42, "abs_r"),
            ("All42_fisher_z_point",    all_w42, "fisher_z"),
        ]:
            s_v, p_v, r_v, tot_v, v0_v, v1_v = _fast_shapley(
                d_sb["hist_dNetCRE_50_00_glb"].values, d_sb["wang_dRc_aer_raw"].values,
                d_sb["CLD"].values, d_sb["abserr_dT_wang_best"].values, d_sb["is_aie"].values, metric=met_sb
            )
            sboot_rows.append({
                "spec": s_lbl, "metric": met_sb, "n_resamples": 1,
                "base_000": v0_v, "full_111": v1_v,
                "S_pct": 100.0 * s_v / tot_v, "S_ci_lo": np.nan, "S_ci_hi": np.nan,
                "P_pct": 100.0 * p_v / tot_v, "P_ci_lo": np.nan, "P_ci_hi": np.nan,
                "R_pct": 100.0 * r_v / tot_v, "R_ci_lo": np.nan, "R_ci_hi": np.nan,
            })

        xr42 = all_w42["hist_dNetCRE_50_00_glb"].values
        xw42 = all_w42["wang_dRc_aer_raw"].values
        yc42 = all_w42["CLD"].values
        er42 = all_w42["abserr_dT_wang_best"].values
        aie42 = all_w42["is_aie"].values
        fams42 = sorted(all_w42["family"].unique())
        fam_idx42 = [np.where(all_w42["family"].values == f)[0] for f in fams42]
        n_fams42 = len(fams42)
        for btype in ["All42_r2_model_boot_2k", "All42_r2_family_cluster_boot_2k"]:
            arr_s, arr_p, arr_r = [], [], []
            for _ in range(2000):
                if btype == "All42_r2_model_boot_2k":
                    idx = rng_5c.integers(0, len(yc42), size=len(yc42))
                else:
                    pick = rng_5c.integers(0, n_fams42, size=n_fams42)
                    idx = np.concatenate([fam_idx42[k] for k in pick])
                a_b = aie42[idx]
                if a_b.sum() < 8 or (~a_b).sum() < 3:
                    continue
                s_v, p_v, r_v, tot_v, _, _ = _fast_shapley(xr42[idx], xw42[idx], yc42[idx], er42[idx], a_b, metric="r2")
                if np.isfinite(tot_v) and tot_v > 0.05:
                    arr_s.append(100.0 * s_v / tot_v)
                    arr_p.append(100.0 * p_v / tot_v)
                    arr_r.append(100.0 * r_v / tot_v)
            sboot_rows.append({
                "spec": btype, "metric": "r2", "n_resamples": len(arr_s),
                "base_000": np.nan, "full_111": np.nan,
                "S_pct": float(np.median(arr_s)), "S_ci_lo": float(np.percentile(arr_s, 2.5)), "S_ci_hi": float(np.percentile(arr_s, 97.5)),
                "P_pct": float(np.median(arr_p)), "P_ci_lo": float(np.percentile(arr_p, 2.5)), "P_ci_hi": float(np.percentile(arr_p, 97.5)),
                "R_pct": float(np.median(arr_r)), "R_ci_lo": float(np.percentile(arr_r, 2.5)), "R_ci_hi": float(np.percentile(arr_r, 97.5)),
            })
        df_sboot = pd.DataFrame(sboot_rows)
        df_sboot.to_csv(os.path.join(DATA_DIR, "pillar1_wang_shapley_bootstrap.csv"), index=False)
        print("\nSection 5C — 3-Factor Shapley Metric Invariance, Leave-Out & Bootstrap 95% CIs:")
        print(df_sboot[["spec", "n_resamples", "S_pct", "S_ci_lo", "S_ci_hi", "P_pct", "R_pct"]].to_string(
            index=False, float_format=lambda x: f"{x:.1f}"
        ))

        # Regional cloud-fraction (clt) spatial decoupling across Leg 1 vs Leg 2 (unit-QA'd)
        clt_reg_rows = []
        for col_c in ["clt_glb", "clt_trop", "clt_nhmid", "clt_so", "clt_ext"]:
            r_na, p_na = stats.pearsonr(m6_rf[col_c], m6_rf["Net_ACI"])
            r_na_no, p_na_no = stats.pearsonr(m6_rf_no[col_c], m6_rf_no["Net_ACI"])
            r_sw_a, p_sw_a = stats.pearsonr(m6_rf[col_c], m6_rf["SW_ACI_sum"])
            sub_nh = m6_rf[[col_c, "dSW_CRE_nhmid", "dSW_CRE_so"]].dropna()
            r_nh_f = float(stats.pearsonr(sub_nh[col_c], sub_nh["dSW_CRE_nhmid"])[0])
            r_par_no, p_par_no, _ = partial_corr(m6_rf_no["Net_ACI"].values, m6_rf_no["CLD"].values, m6_rf_no[col_c].values)
            st_cld = corr_stats(m6_all[col_c].values, m6_all["CLD"].values, families=m6_all["family"].values, rng=rng_5c)
            st_sw  = corr_stats(m6_all[col_c].values, m6_all["SWCLD"].values, families=m6_all["family"].values, rng=rng_5c)
            clt_reg_rows.append({
                "region": col_c,
                "Leg1_r_NetACI_withHAM": float(r_na), "Leg1_p_NetACI_withHAM": float(p_na),
                "Leg1_r_NetACI_noHAM": float(r_na_no), "Leg1_p_NetACI_noHAM": float(p_na_no),
                "Leg1_r_SWACI_withHAM": float(r_sw_a), "Leg1_r_dSWCRE_nhmid": r_nh_f,
                "Leg2_N": st_sw["N"], "Leg2_r_CLD": st_cld["r"], "Leg2_p_neff_CLD": st_cld["p_neff"],
                "Leg2_r_SWCLD": st_sw["r"], "Leg2_p_SWCLD": st_sw["p"],
                "Leg2_r_fam_SWCLD": st_sw["r_fam"], "Leg2_p_fam_SWCLD": st_sw["p_fam"],
                "Leg2_p_neff_SWCLD": st_sw["p_neff"],
                "Leg2_lofo_min_SWCLD": st_sw["lofo_mod_min"], "Leg2_lofo_max_SWCLD": st_sw["lofo_mod_max"],
                "Med_noHAM_r_partial_NetACI_CLD": float(r_par_no), "Med_noHAM_p_partial": float(p_par_no),
            })
        df_clt_reg = pd.DataFrame(clt_reg_rows)
        df_clt_reg.to_csv(os.path.join(DATA_DIR, "pillar2_clt_regional_decoupling.csv"), index=False)

        # CMIP5 vs CMIP6 Fisher-z correlation homogeneity check (appended to pillar1_robust_rank_checks.csv)
        m5_aie = m5[m5["has_aie"]].dropna(subset=["Net_ACI", "CLD"])
        r5_net = float(stats.pearsonr(m5_aie["Net_ACI"], m5_aie["CLD"])[0])
        r5_sw  = float(stats.pearsonr(m5_aie["SW_ACI_sum"], m5_aie["SWCLD"])[0])
        n5_aie = len(m5_aie)
        for lbl_h, r6_h, n6_h, r5_h in [
            ("CMIP6_vs_CMIP5_FisherZ_NetACI_CLD_withHAM", float(stats.pearsonr(m6_rf["Net_ACI"], m6_rf["CLD"])[0]), len(m6_rf), r5_net),
            ("CMIP6_vs_CMIP5_FisherZ_NetACI_CLD_noHAM",   float(stats.pearsonr(m6_rf_no["Net_ACI"], m6_rf_no["CLD"])[0]), len(m6_rf_no), r5_net),
            ("CMIP6_vs_CMIP5_FisherZ_SW_noHAM",           float(stats.pearsonr(m6_rf_no["SW_ACI_sum"], m6_rf_no["SWCLD"])[0]), len(m6_rf_no), r5_sw),
        ]:
            zh = float((np.arctanh(r6_h) - np.arctanh(r5_h)) / np.sqrt(1.0 / (n6_h - 3.0) + 1.0 / (n5_aie - 3.0)))
            ph = float(2.0 * stats.norm.sf(abs(zh)))
            rob_rank_rows.append({"check": lbl_h, "N": n6_h + n5_aie, "stat": zh, "p": ph})
        pd.DataFrame(rob_rank_rows).to_csv(os.path.join(DATA_DIR, "pillar1_robust_rank_checks.csv"), index=False)

        print("\nSection 5C — Regional clt Spatial Decoupling (Leg 1 vs Leg 2, Unit-QA'd):")
        print(df_clt_reg[["region", "Leg1_r_NetACI_withHAM", "Leg1_r_SWACI_withHAM", "Leg2_r_SWCLD", "Leg2_r_fam_SWCLD", "Leg2_p_neff_SWCLD", "Med_noHAM_r_partial_NetACI_CLD"]].to_string(
            index=False, float_format=lambda x: f"{x:+.3f}"
        ))


if __name__ == "__main__":
    main()
