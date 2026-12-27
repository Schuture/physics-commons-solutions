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
tables in submission/PC-014657/data/ and prints a structured audit report.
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
        df_base = df_base.copy()
        lwp_cols = [c for c in df_base.columns if any(c.startswith(p) for p in ["LWP_", "IWP_", "tau_", "PE_", "fliq_"])]
        pr_cols  = [c for c in df_base.columns if any(c.startswith(p) for p in ["pr_", "prc_", "prl_", "tau_", "PE_", "fconv_"])]
        df_base.loc[df_base["LWP_glb"] > 500.0, lwp_cols] = np.nan
        df_base.loc[df_base["pr_mmday_glb"] < 0.5, pr_cols] = np.nan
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
            for k in [6, 8, 9, 10, 12, 14, 16, len(sub_s)]:
                if k > len(sub_s):
                    continue
                sk = sub_s.iloc[:k]
                r_k, p_k = stats.pearsonr(sk["Net_ACI"], sk["CLD"])
                r_sw, p_sw = stats.pearsonr(sk["Net_ACI"], sk["SWCLD"])
                sweep_rows.append({
                    "k_closest": k, "max_abs_dT_err_K": sk["abserr_dT_wang_best"].max(),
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


if __name__ == "__main__":
    main()
