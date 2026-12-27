#!/usr/bin/env python3
"""
Step 4 for PC-005894: Complete, self-contained, offline-reproducible attribution analysis
for the historical shift toward Central-Pacific (CP) vs Eastern-Pacific (EP) El Nino events.

Reads ONLY local compact data in submission/PC-005894/data/:
  - obs_monthly_indices.csv, obs_trop_pac_sst.npz
  - cmip6_monthly_indices.csv.gz, cmip6_eofs.npz, cmip6_manifest.json
  - ts_vs_tos_validation.json (optional)

Outputs:
  - data/results_summary.json (all tables, CIs, convergence, jackknife, Gan et al. audit)
  - figures/fig1_obs_shift_sensitivity.png
  - figures/fig2_damip_attribution.png
  - figures/fig3_gradient_paradox_and_gan_audit.png
  - figures/fig4_convergence_and_jackknife.png
"""
import os, json, time, warnings
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA_DIR = os.path.join(ROOT, "data")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

RNG = np.random.default_rng(20261226)
STRIP_LAT = np.arange(-10.0, 10.1, 2.5)
STRIP_LON = np.arange(120.0, 280.1, 5.0)


# ---------------------------------------------------------------------------
# 1. Exact Takahashi EOF calculation for obs (identical to Step 2 for models)
# ---------------------------------------------------------------------------
def regrid_to_strip(sst, olat, olon):
    om = np.isfinite(np.nanmean(sst, axis=0))
    j = np.where((olat >= -16.0) & (olat <= 16.0))[0]
    i = np.where((olon >= 110.0) & (olon <= 290.0))[0]
    slat, slon = olat[j], olon[i]
    sub = np.where(om[None, j, :][:, :, i], sst[:, j, :][:, :, i], np.nan)
    j0 = np.clip(np.searchsorted(slat, STRIP_LAT) - 1, 0, len(slat) - 2)
    j1 = j0 + 1
    wy = np.clip((STRIP_LAT - slat[j0]) / np.maximum(slat[j1] - slat[j0], 1e-12), 0.0, 1.0)
    i0 = np.clip(np.searchsorted(slon, STRIP_LON) - 1, 0, len(slon) - 2)
    i1 = i0 + 1
    wx = np.clip((STRIP_LON - slon[i0]) / np.maximum(slon[i1] - slon[i0], 1e-12), 0.0, 1.0)
    c00 = sub[:, j0, :][:, :, i0]; c01 = sub[:, j0, :][:, :, i1]
    c10 = sub[:, j1, :][:, :, i0]; c11 = sub[:, j1, :][:, :, i1]
    w00 = (1 - wy)[None, :, None] * (1 - wx)[None, None, :]
    w01 = (1 - wy)[None, :, None] * wx[None, None, :]
    w10 = wy[None, :, None] * (1 - wx)[None, None, :]
    w11 = wy[None, :, None] * wx[None, None, :]
    T = sub.shape[0]
    num = np.zeros((T, len(STRIP_LAT), len(STRIP_LON)))
    den = np.zeros((T, len(STRIP_LAT), len(STRIP_LON)))
    for c, w in [(c00, w00), (c01, w01), (c10, w10), (c11, w11)]:
        ok = np.isfinite(c)
        num += np.where(ok, c, 0.0) * (w * ok)
        den += w * ok
    return np.where(den > 0.25, num / den, np.nan)


def compute_obs_ec_indices(obs_df, obs_npz):
    """Attach Takahashi E/C indices (linear_detrend, relative, raw_1951_1980) to obs_df."""
    olat = obs_npz["lat"]; olon = obs_npz["lon"]
    out_parts = []
    for ds_name, g in obs_df.groupby("dataset", sort=False):
        g = g.sort_values(["year", "month"]).copy()
        sst = obs_npz[f"{ds_name}_sst"]
        yr = obs_npz[f"{ds_name}_year"]
        mo = obs_npz[f"{ds_name}_month"]
        strip = regrid_to_strip(sst, olat, olon)
        # Fit EOF on 1950-2020 (or available overlap)
        sel = (yr >= 1950) & (yr <= 2020)
        T_f, ny, nx = strip[sel].shape
        anom_f = strip[sel].copy()
        mo_f = mo[sel]
        for m in range(1, 13):
            idx = (mo_f == m)
            anom_f[idx] -= np.nanmean(anom_f[idx], axis=0, keepdims=True)
        flat_f = anom_f.reshape(T_f, ny * nx)
        vc = np.all(np.isfinite(flat_f), axis=0)
        Xf = flat_f[:, vc]
        tc = np.arange(T_f) - (T_f - 1) / 2.0
        Xf = Xf - np.outer(tc, (tc @ Xf) / np.sum(tc ** 2))
        w = np.sqrt(np.cos(np.deg2rad(STRIP_LAT)))[:, None] * np.ones((1, nx))
        wf = w.reshape(-1)[vc]
        U, s, Vt = np.linalg.svd(Xf * wf[None, :], full_matrices=False)
        v1, v2 = Vt[0], Vt[1]
        sc1, sc2 = s[0] / np.sqrt(T_f - 1), s[1] / np.sqrt(T_f - 1)
        p1 = np.full(ny * nx, np.nan); p2 = np.full(ny * nx, np.nan)
        p1[vc] = (v1 * sc1) / wf; p2[vc] = (v2 * sc2) / wf
        p1 = p1.reshape(ny, nx); p2 = p2.reshape(ny, nx)
        m_n34 = (np.abs(STRIP_LAT)[:, None] <= 5.1) & ((STRIP_LON >= 190) & (STRIP_LON <= 240))[None, :]
        if np.nanmean(p1[m_n34]) < 0:
            v1 = -v1; p1 = -p1
        m_cp = (np.abs(STRIP_LAT)[:, None] <= 5.1) & ((STRIP_LON >= 160) & (STRIP_LON <= 210))[None, :]
        m_ep = (np.abs(STRIP_LAT)[:, None] <= 5.1) & ((STRIP_LON >= 210) & (STRIP_LON <= 270))[None, :]
        if (np.nanmean(p2[m_cp]) - np.nanmean(p2[m_ep])) < 0:
            v2 = -v2; p2 = -p2

        # Project full series under 3 modes: linear_detrend, relative (subtract global tropical-mean SST 20S-20N!), raw_1951_1980
        T = len(yr)
        trop_arr = g["trop_sst"].values
        for mode, col_e, col_c in [
            ("linear_detrend", "e_mod", "c_mod"),
            ("relative", "e_rel", "c_rel"),
            ("raw_1951_1980", "e_raw", "c_raw"),
        ]:
            an = strip.copy()
            if mode == "relative":
                an = an - trop_arr[:, None, None]
            bmask = (yr >= 1951) & (yr <= 1980) if mode == "raw_1951_1980" else ((yr >= 1950) & (yr <= 2019))
            for m in range(1, 13):
                idx = (mo == m)
                bidx = idx & bmask
                an[idx] -= np.nanmean(an[bidx], axis=0, keepdims=True)
            X = an.reshape(T, ny * nx)[:, vc]
            X = np.where(np.isfinite(X), X, 0.0)
            if mode == "linear_detrend":
                t_all = np.arange(T, dtype=np.float64)
                sel_d = (yr >= 1950) & (yr <= 2020)
                td = t_all[sel_d] - t_all[sel_d].mean()
                sl = (td @ X[sel_d]) / np.sum(td ** 2)
                X = X - np.outer(t_all - t_all[sel_d].mean(), sl)
            Xw = X * wf[None, :]
            pc1 = (Xw @ v1) / sc1
            pc2 = (Xw @ v2) / sc2
            g[col_e] = (pc1 - pc2) / np.sqrt(2.0)
            g[col_c] = (pc1 + pc2) / np.sqrt(2.0)
        out_parts.append(g)
    return pd.concat(out_parts, ignore_index=True)


def attach_cmip_trop_rel_ec(cmip_df, eof_npz):
    """
    Recompute exact tropical-mean-removed Takahashi E/C (e_rel, c_rel) for CMIP6 models
    using exact linear-algebra projection from saved model EOF1/EOF2 patterns in cmip6_eofs.npz:
      PC_k(SST - T_trop * 1) = PC_k(SST) - T_trop * ((w^2 * pat_k) . 1 / ||w * pat_k||^2)
    Because e_raw/c_raw are already un-detrended projections of (SST - clim_1951_1980) onto EOF1/EOF2,
    subtracting the exact constant projection of uniform 1K tropical-mean SST anomaly is exact!
    """
    slat = eof_npz["strip_lat"]
    ny, nx = len(slat), len(eof_npz["strip_lon"])
    w2 = (np.cos(np.deg2rad(slat))[:, None] * np.ones((1, nx))).reshape(-1)
    proj_const = {}
    for mod in cmip_df["model"].unique():
        k1, k2 = f"{mod}_pat1", f"{mod}_pat2"
        if k1 not in eof_npz or k2 not in eof_npz:
            proj_const[mod] = (0.0, 0.0)
            continue
        p1 = eof_npz[k1].astype(np.float64).reshape(-1)
        p2 = eof_npz[k2].astype(np.float64).reshape(-1)
        vc = np.isfinite(p1) & np.isfinite(p2)
        # Since pat_k = (v_k * scale_k) / w, we have v_k / scale_k = (w * pat_k) / ||w * pat_k||^2
        # Projection of uniform +1K onto PC_k = sum_i (w_i * 1) * (w_i * pat_k_i) / sum_i (w_i * pat_k_i)^2
        c_pc1 = float(np.sum(w2[vc] * p1[vc]) / np.sum(w2[vc] * (p1[vc] ** 2)))
        c_pc2 = float(np.sum(w2[vc] * p2[vc]) / np.sum(w2[vc] * (p2[vc] ** 2)))
        c_E = (c_pc1 - c_pc2) / np.sqrt(2.0)
        c_C = (c_pc1 + c_pc2) / np.sqrt(2.0)
        proj_const[mod] = (c_E, c_C)

    # Apply per (model, experiment, member_id) relative to 1951-1980 (matching e_raw/c_raw baseline)
    cE_col = cmip_df["model"].map(lambda m: proj_const[m][0]).values
    cC_col = cmip_df["model"].map(lambda m: proj_const[m][1]).values
    # Remove each realization's monthly trop_sst climatology over 1951-1980 (or full for piControl)
    cmip_df = cmip_df.copy()
    is_base = ((cmip_df["year"] >= 1951) & (cmip_df["year"] <= 1980)) | (cmip_df["experiment"] == "piControl")
    base_clim = cmip_df.loc[is_base].groupby(["model", "experiment", "member_id", "month"])["trop_sst"].transform("mean")
    # Faster exact merge of monthly trop_sst baseline
    bmean = cmip_df.loc[is_base].groupby(["model", "experiment", "member_id", "month"])["trop_sst"].mean().rename("trop_b").reset_index()
    cmip_df = cmip_df.merge(bmean, on=["model", "experiment", "member_id", "month"], how="left")
    trop_anom = (cmip_df["trop_sst"] - cmip_df["trop_b"]).fillna(0.0).values
    cmip_df["e_rel"] = cmip_df["e_raw"].values - cE_col * trop_anom
    cmip_df["c_rel"] = cmip_df["c_raw"].values - cC_col * trop_anom
    cmip_df.drop(columns=["trop_b"], inplace=True)
    return cmip_df


# ---------------------------------------------------------------------------
# 2. Seasonal Aggregation, Detrending & 5 Consistent CP/EP Definitions
# ---------------------------------------------------------------------------
def build_winter_series(df, season="DJF"):
    """
    Aggregate monthly rows of ONE realization/dataset into boreal winter (DJF or NDJ)
    indexed by El Nino year y (DJF(y) = mean of Dec(y), Jan(y+1), Feb(y+1);
    NDJ(y) = mean of Nov(y), Dec(y), Jan(y+1)). Keeps only complete 3-month winters.
    """
    if season == "DJF":
        sub = df[df["month"].isin([12, 1, 2])].copy()
        sub["ey"] = np.where(sub["month"] == 12, sub["year"], sub["year"] - 1)
    elif season == "NDJ":
        sub = df[df["month"].isin([11, 12, 1])].copy()
        sub["ey"] = np.where(sub["month"] == 1, sub["year"] - 1, sub["year"])
    else:
        raise ValueError(season)
    cnt = sub.groupby("ey")["month"].count()
    valid_ey = cnt[cnt == 3].index
    sub = sub[sub["ey"].isin(valid_ey)]
    num_cols = [c for c in ["nino12", "nino3", "nino4", "nino34", "emi_a", "emi_b", "emi_c",
                            "trop_sst", "gmsst", "wp_std", "ep_std", "wp_gan", "cp_gan1", "cp_gan2",
                            "natl_sst", "tpi_ipo", "e_mod", "c_mod", "e_obs_eof", "c_obs_eof",
                            "e_rel", "c_rel", "e_raw", "c_raw"] if c in sub.columns]
    wdf = sub.groupby("ey")[num_cols].mean().reset_index().sort_values("ey").reset_index(drop=True)
    wdf["emi"] = wdf["emi_a"] - 0.5 * wdf["emi_b"] - 0.5 * wdf["emi_c"]
    return wdf


def detrend_winter(wdf, mode="rel_sst", y_start=1950, y_end=2019, is_picontrol=False):
    """
    Produce winter anomaly DataFrame over [y_start, y_end] (or full series if is_picontrol)
    under one of 5 detrending/baseline modes:
      - 'rel_sst': subtract instantaneous tropical-mean SST (20S-20N), then remove period mean
      - 'lin_detrend': remove linear least-squares trend over window
      - 'quad_detrend': remove quadratic trend over window
      - 'run30_clim': remove centered 30-yr running mean (NOAA CPC style)
      - 'raw_1951_1980': subtract fixed 1951-1980 mean, NO detrending
    """
    if is_picontrol:
        sub = wdf.copy().reset_index(drop=True)
    else:
        # For run30_clim we need +/-15 yr context before slicing
        if mode == "run30_clim":
            sub_ctx = wdf[(wdf["ey"] >= y_start - 15) & (wdf["ey"] <= y_end + 15)].copy().reset_index(drop=True)
        sub = wdf[(wdf["ey"] >= y_start) & (wdf["ey"] <= y_end)].copy().reset_index(drop=True)
    if len(sub) < 20:
        return None

    out = pd.DataFrame({"ey": sub["ey"].values})
    t = np.arange(len(sub), dtype=np.float64)

    for col in ["nino3", "nino4", "nino34", "emi"]:
        vals = sub[col].values.astype(np.float64).copy()
        if mode == "rel_sst":
            if col != "emi":
                vals = vals - sub["trop_sst"].values
            else:
                # EMI = A - 0.5*B - 0.5*C is ALREADY invariant to uniform SST shift!
                pass
            vals = vals - np.nanmean(vals)
        elif mode == "lin_detrend":
            p = np.polyfit(t, vals, 1)
            vals = vals - np.polyval(p, t)
        elif mode == "quad_detrend":
            p = np.polyfit(t, vals, 2)
            vals = vals - np.polyval(p, t)
        elif mode == "run30_clim":
            if is_picontrol:
                s = pd.Series(vals)
                vals = vals - s.rolling(30, center=True, min_periods=15).mean().values
            else:
                s = pd.Series(sub_ctx[col].values, index=sub_ctx["ey"].values)
                rm = s.rolling(30, center=True, min_periods=15).mean()
                vals = sub[col].values - rm.loc[sub["ey"].values].values
        elif mode == "raw_1951_1980":
            bmask = (sub["ey"].values >= 1951) & (sub["ey"].values <= 1980)
            ref = np.nanmean(vals[bmask]) if np.sum(bmask) >= 10 else np.nanmean(vals)
            vals = vals - ref
        else:
            raise ValueError(mode)
        out[col] = vals

    # Takahashi E/C indices
    if mode == "rel_sst" and "e_rel" in sub.columns:
        e_v, c_v = sub["e_rel"].values.copy(), sub["c_rel"].values.copy()
        e_v -= np.nanmean(e_v); c_v -= np.nanmean(c_v)
    elif mode == "raw_1951_1980" and "e_raw" in sub.columns:
        e_v, c_v = sub["e_raw"].values.copy(), sub["c_raw"].values.copy()
        bmask = (sub["ey"].values >= 1951) & (sub["ey"].values <= 1980)
        if np.sum(bmask) >= 10:
            e_v -= np.nanmean(e_v[bmask]); c_v -= np.nanmean(c_v[bmask])
    elif "e_mod" in sub.columns:
        e_v, c_v = sub["e_mod"].values.copy(), sub["c_mod"].values.copy()
        if mode == "lin_detrend":
            e_v -= np.polyval(np.polyfit(t, e_v, 1), t)
            c_v -= np.polyval(np.polyfit(t, c_v, 1), t)
        elif mode == "quad_detrend":
            e_v -= np.polyval(np.polyfit(t, e_v, 2), t)
            c_v -= np.polyval(np.polyfit(t, c_v, 2), t)
        elif mode == "run30_clim":
            e_v -= pd.Series(e_v).rolling(30, center=True, min_periods=15).mean().values
            c_v -= pd.Series(c_v).rolling(30, center=True, min_periods=15).mean().values
    else:
        e_v = np.full(len(sub), np.nan); c_v = np.full(len(sub), np.nan)
    out["E"] = e_v
    out["C"] = c_v
    if "e_obs_eof" in sub.columns:
        eo, co = sub["e_obs_eof"].values.copy(), sub["c_obs_eof"].values.copy()
        if mode == "lin_detrend":
            eo -= np.polyval(np.polyfit(t, eo, 1), t)
            co -= np.polyval(np.polyfit(t, co, 1), t)
        out["E_obseof"] = eo
        out["C_obseof"] = co
    return out


def classify_events(anom_df, defn="D1_YehKug_05C", thresh_c=0.5, thresh_std=0.75, ref_stds=None):
    """
    Classify every winter year in anom_df as 'CP', 'EP', or 'N' (non-El Nino).
    Returns array of labels and continuous flavor index (positive = more CP-like).
    """
    n3 = anom_df["nino3"].values
    n4 = anom_df["nino4"].values
    n34 = anom_df["nino34"].values
    emi = anom_df["emi"].values
    E = anom_df["E"].values
    C = anom_df["C"].values

    if ref_stds is None:
        s3 = max(float(np.nanstd(n3, ddof=1)), 1e-6)
        s4 = max(float(np.nanstd(n4, ddof=1)), 1e-6)
        semi = max(float(np.nanstd(emi, ddof=1)), 1e-6)
        sE = max(float(np.nanstd(E, ddof=1)), 1e-6)
        sC = max(float(np.nanstd(C, ddof=1)), 1e-6)
    else:
        s3, s4, semi, sE, sC = ref_stds

    n3s = n3 / s3
    n4s = n4 / s4
    emis = emi / semi
    Es = E / sE
    Cs = C / sC

    if defn == "D1_YehKug_05C":
        is_en = np.maximum(n3, n4) >= thresh_c
        is_cp = n4 > n3
        cont = n4 - n3
    elif defn == "D2_YehKug_std":
        is_en = np.maximum(n3s, n4s) >= thresh_std
        is_cp = n4s > n3s
        cont = n4s - n3s
    elif defn == "D3_Takahashi_EC":
        is_en = np.maximum(Es, Cs) >= thresh_std
        is_cp = Cs > Es
        cont = Cs - Es
    elif defn == "D3_Takahashi_ObsEOF":
        Eo = anom_df["E_obseof"].values / max(float(np.nanstd(anom_df["E_obseof"].values, ddof=1)), 1e-6)
        Co = anom_df["C_obseof"].values / max(float(np.nanstd(anom_df["C_obseof"].values, ddof=1)), 1e-6)
        is_en = np.maximum(Eo, Co) >= thresh_std
        is_cp = Co > Eo
        cont = Co - Eo
    elif defn == "D4_RenJin_NWP_NCT":
        alpha = np.where(n3 * n4 > 0, 0.4, 0.0)
        n_ct = n3 - alpha * n4
        n_wp = n4 - alpha * n3
        sct = max(float(np.nanstd(n_ct, ddof=1)), 1e-6)
        swp = max(float(np.nanstd(n_wp, ddof=1)), 1e-6)
        n_cts = n_ct / sct
        n_wps = n_wp / swp
        is_en = np.maximum(n_cts, n_wps) >= thresh_std
        is_cp = n_wps > n_cts
        cont = n_wps - n_cts
    elif defn == "D5_Ashok_EMI":
        is_en = np.maximum(emis, n3s) >= thresh_std
        is_cp = emis > n3s
        cont = emis - n3s
    else:
        raise ValueError(defn)

    labels = np.where(~is_en, "N", np.where(is_cp, "CP", "EP"))
    return labels, cont


def epoch_shift_metrics(ey, labels, cont, e1_range, e2_range):
    """Compute CP/EP counts, rates/decade, f_CP, delta_fCP, log-odds shift, and continuous flavor shift."""
    m1 = (ey >= e1_range[0]) & (ey <= e1_range[1])
    m2 = (ey >= e2_range[0]) & (ey <= e2_range[1])
    L1 = int(np.sum(m1)); L2 = int(np.sum(m2))
    cp1 = int(np.sum(labels[m1] == "CP")); ep1 = int(np.sum(labels[m1] == "EP"))
    cp2 = int(np.sum(labels[m2] == "CP")); ep2 = int(np.sum(labels[m2] == "EP"))
    n1 = cp1 + ep1; n2 = cp2 + ep2
    f1 = cp1 / n1 if n1 > 0 else np.nan
    f2 = cp2 / n2 if n2 > 0 else np.nan
    df = f2 - f1
    r_cp1 = cp1 / (L1 / 10.0) if L1 > 0 else np.nan
    r_cp2 = cp2 / (L2 / 10.0) if L2 > 0 else np.nan
    r_ep1 = ep1 / (L1 / 10.0) if L1 > 0 else np.nan
    r_ep2 = ep2 / (L2 / 10.0) if L2 > 0 else np.nan
    # Haldane-Anscombe log-odds shift
    lor1 = np.log((cp1 + 0.5) / (ep1 + 0.5))
    lor2 = np.log((cp2 + 0.5) / (ep2 + 0.5))
    d_lor = lor2 - lor1
    # Fisher exact one-sided p-value (CP increase)
    _, p_fisher = stats.fisher_exact([[cp2, ep2], [cp1, ep1]], alternative="greater")
    # Continuous flavor index among El Nino years
    en1 = m1 & (labels != "N"); en2 = m2 & (labels != "N")
    c1 = float(np.nanmean(cont[en1])) if np.any(en1) else np.nan
    c2 = float(np.nanmean(cont[en2])) if np.any(en2) else np.nan
    d_cont = c2 - c1
    return {
        "n_yr1": L1, "n_yr2": L2,
        "cp1": cp1, "ep1": ep1, "cp2": cp2, "ep2": ep2,
        "f_cp1": float(f1) if np.isfinite(f1) else None,
        "f_cp2": float(f2) if np.isfinite(f2) else None,
        "d_fcp": float(df) if np.isfinite(df) else None,
        "d_rcp": float(r_cp2 - r_cp1) if np.isfinite(r_cp2 - r_cp1) else None,
        "d_rep": float(r_ep2 - r_ep1) if np.isfinite(r_ep2 - r_ep1) else None,
        "d_lor": float(d_lor),
        "p_fisher": float(p_fisher),
        "d_cont": float(d_cont) if np.isfinite(d_cont) else None,
    }


def model_weighted_stats(df_metrics, val_col, n_boot=2000):
    """
    Compute equal-model-weighted mean and vectorized hierarchical bootstrap 95% CI
    (resampling both models and members within models, plus fixed-model-set within-model bootstrap).
    """
    sub = df_metrics.dropna(subset=[val_col])
    if sub.empty:
        return None
    models = sorted(sub["model"].unique())
    per_mod = {m: sub[sub["model"] == m][val_col].values for m in models}
    mod_means = np.array([np.mean(per_mod[m]) for m in models])
    eq_mean = float(np.mean(mod_means))
    mem_mean = float(np.mean(sub[val_col].values))
    within_vars = [np.var(per_mod[m], ddof=1) for m in models if len(per_mod[m]) >= 2]
    within_sd = float(np.sqrt(np.mean(within_vars))) if within_vars else float(np.std(sub[val_col].values, ddof=1))

    K = len(models)
    # Vectorized within-model bootstrap means: shape (n_boot, K)
    boot_mat = np.empty((n_boot, K), dtype=np.float64)
    for k, m in enumerate(models):
        arr = per_mod[m]
        idx = RNG.integers(0, len(arr), size=(n_boot, len(arr)))
        boot_mat[:, k] = arr[idx].mean(axis=1)
    b_fixed = boot_mat.mean(axis=1)
    # Hierarchical: resample models across columns
    m_idx = RNG.integers(0, K, size=(n_boot, K))
    b_hier = boot_mat[np.arange(n_boot)[:, None], m_idx].mean(axis=1)

    return {
        "n_models": int(K),
        "n_members": int(len(sub)),
        "eq_mean": eq_mean,
        "mem_mean": mem_mean,
        "within_sd": within_sd,
        "ci95_fixed_models": [float(np.percentile(b_fixed, 2.5)), float(np.percentile(b_fixed, 97.5))],
        "ci95_hier": [float(np.percentile(b_hier, 2.5)), float(np.percentile(b_hier, 97.5))],
        "per_model_mean": {m: float(np.mean(per_mod[m])) for m in models},
        "per_model_n": {m: int(len(per_mod[m])) for m in models},
    }


def equal_model_exceedance(df_metrics, val_col, obs_val):
    """Equal-model-weighted empirical P(X >= obs_val) + smooth Gaussian-mixture P(X >= obs_val)."""
    sub = df_metrics.dropna(subset=[val_col])
    models = sorted(sub["model"].unique())
    emp_probs = []
    gauss_probs = []
    for m in models:
        arr = sub[sub["model"] == m][val_col].values
        emp_probs.append(float(np.mean(arr >= obs_val)))
        if len(arr) >= 3 and np.std(arr, ddof=1) > 1e-8:
            gauss_probs.append(float(1.0 - stats.norm.cdf(obs_val, loc=np.mean(arr), scale=np.std(arr, ddof=1))))
        else:
            gauss_probs.append(emp_probs[-1])
    return float(np.mean(emp_probs)), float(np.mean(gauss_probs))


def main():
    t0 = time.time()
    print("=== Step 4: Comprehensive PC-005894 Attribution Analysis ===", flush=True)

    # Load data
    obs_raw = pd.read_csv(os.path.join(DATA_DIR, "obs_monthly_indices.csv"))
    obs_npz = np.load(os.path.join(DATA_DIR, "obs_trop_pac_sst.npz"))
    obs_df = compute_obs_ec_indices(obs_raw, obs_npz)
    cmip_df = pd.read_csv(os.path.join(DATA_DIR, "cmip6_monthly_indices.csv.gz"))
    cmip_eof_npz = np.load(os.path.join(DATA_DIR, "cmip6_eofs.npz"))
    cmip_df = attach_cmip_trop_rel_ec(cmip_df, cmip_eof_npz)
    with open(os.path.join(DATA_DIR, "cmip6_manifest.json")) as f:
        manifest = json.load(f)
    ts_tos_path = os.path.join(DATA_DIR, "ts_vs_tos_validation.json")
    ts_tos_val = json.load(open(ts_tos_path)) if os.path.exists(ts_tos_path) else {}

    print(f"Loaded obs ({len(obs_df)} rows, {obs_df['dataset'].nunique()} products) & CMIP6 ({len(cmip_df)} rows, {cmip_df['model'].nunique()} models)", flush=True)

    DEFNS = ["D1_YehKug_05C", "D2_YehKug_std", "D3_Takahashi_EC", "D4_RenJin_NWP_NCT", "D5_Ashok_EMI"]
    MODES = ["rel_sst", "lin_detrend", "quad_detrend", "run30_clim", "raw_1951_1980"]
    OBS_DS = ["ERSSTv5", "HadISST1", "COBE2", "KaplanV2"]

    results = {"ts_vs_tos_validation": ts_tos_val}

    # -----------------------------------------------------------------------
    # PART 1: OBSERVATIONAL AUDIT & CANONICAL EVENT VALIDATION
    # -----------------------------------------------------------------------
    print("\n--- Part 1: Observational Audit (4 SST products x 5 definitions x 5 detrendings) ---", flush=True)
    obs_win = {ds: build_winter_series(obs_df[obs_df["dataset"] == ds], "DJF") for ds in OBS_DS}
    obs_win_ndj = {ds: build_winter_series(obs_df[obs_df["dataset"] == ds], "NDJ") for ds in OBS_DS}

    # 1A. Canonical historical event validation (ERSSTv5 & consensus across 4 datasets, rel_sst & lin_detrend)
    canonical_years = [1957, 1965, 1968, 1972, 1977, 1982, 1986, 1987, 1991, 1994, 1997, 2002, 2004, 2006, 2009, 2014, 2015, 2018, 2023]
    canon_table = {}
    for mode in ["rel_sst", "lin_detrend"]:
        canon_table[mode] = {}
        an_e5 = detrend_winter(obs_win["ERSSTv5"], mode=mode, y_start=1950, y_end=2024)
        for defn in DEFNS:
            labs, _ = classify_events(an_e5, defn=defn)
            ymap = dict(zip(an_e5["ey"].values, labs))
            canon_table[mode][defn] = {str(y): ymap.get(y, "NA") for y in canonical_years}
    results["canonical_events_ERSSTv5"] = canon_table

    # Print quick canonical sanity check
    print("Canonical Event Sanity Check (ERSSTv5, rel_sst):")
    for y in [1982, 1994, 1997, 2002, 2004, 2009, 2015, 2018, 2023]:
        row_s = " ".join(f"{d.split('_')[0]}:{canon_table['rel_sst'][d][str(y)]:2s}" for d in DEFNS)
        print(f"  {y}/{str(y+1)[-2:]}: {row_s}")

    # 1B. Full Observational Shift Matrix across epochs, datasets, definitions, detrendings
    EPOCHS = {
        "damip_35v35":  ((1950, 1984), (1985, 2019), 1950, 2019),  # Exact match to DAMIP end=2020
        "ext_30v45":    ((1950, 1979), (1980, 2024), 1950, 2024),  # Extended through 2024/25
        "post2000":     ((1960, 1999), (2000, 2024), 1960, 2024),  # Jia & Guo (2025) split
        "long_1900":    ((1900, 1979), (1980, 2019), 1900, 2019),  # 120-yr instrumental
    }
    obs_matrix = []
    for ep_name, (e1, e2, ys, ye) in EPOCHS.items():
        for ds in OBS_DS:
            wdf = obs_win[ds]
            # KaplanV2 ends in 2023 -> last full DJF is 2022
            ye_eff = min(ye, int(wdf["ey"].max()))
            e2_eff = (e2[0], min(e2[1], ye_eff))
            for mode in MODES:
                an = detrend_winter(wdf, mode=mode, y_start=ys, y_end=ye_eff)
                if an is None:
                    continue
                for defn in DEFNS:
                    labs, cont = classify_events(an, defn=defn)
                    m = epoch_shift_metrics(an["ey"].values, labs, cont, e1, e2_eff)
                    obs_matrix.append({"epoch": ep_name, "dataset": ds, "mode": mode, "defn": defn, **m})

    obs_mat_df = pd.DataFrame(obs_matrix)
    results["obs_shift_matrix"] = obs_matrix

    # Print key observational summary (damip_35v35 and ext_30v45, mean across 4 datasets)
    print("\nObservational Shift Summary (4-dataset mean d_fCP = f_CP(late) - f_CP(early)):")
    for ep_name in ["damip_35v35", "ext_30v45", "post2000", "long_1900"]:
        print(f"  Epoch [{ep_name}]:")
        for mode in ["rel_sst", "lin_detrend", "quad_detrend", "run30_clim", "raw_1951_1980"]:
            sub = obs_mat_df[(obs_mat_df["epoch"] == ep_name) & (obs_mat_df["mode"] == mode)]
            vals = [f"{d.split('_')[0]}:{sub[sub['defn']==d]['d_fcp'].mean():+.3f}" for d in DEFNS]
            print(f"    {mode:14s}: " + "  ".join(vals) + f"  | 5-def mean={sub['d_fcp'].mean():+.3f}")

    # NDJ seasonality sensitivity check on ERSSTv5
    ndj_sens = {}
    an_ndj = detrend_winter(obs_win_ndj["ERSSTv5"], mode="rel_sst", y_start=1950, y_end=2019)
    for defn in DEFNS:
        labs, cont = classify_events(an_ndj, defn=defn)
        ndj_sens[defn] = epoch_shift_metrics(an_ndj["ey"].values, labs, cont, (1950, 1984), (1985, 2019))
    results["obs_ndj_sensitivity_ERSSTv5_rel_sst"] = ndj_sens

    # -----------------------------------------------------------------------
    # PART 2: CMIP6 ENSO SKILL EVALUATION & ZERO-SHIFT piControl NULL
    # -----------------------------------------------------------------------
    print("\n--- Part 2: CMIP6 Model ENSO Skill Evaluation & piControl Null ---", flush=True)
    # Build winter series once for every (model, experiment, member_id)
    cmip_win = {}
    for (mod, exp, mid), g in cmip_df.groupby(["model", "experiment", "member_id"], sort=False):
        wdf = build_winter_series(g, "DJF")
        cmip_win[(mod, exp, mid)] = wdf
    print(f"Built winter series for {len(cmip_win)} CMIP6 realizations.", flush=True)

    # Observed reference ENSO skill targets (ERSSTv5 1950-2019, rel_sst)
    obs_e5_ref = detrend_winter(obs_win["ERSSTv5"], mode="rel_sst", y_start=1950, y_end=2019)
    obs_ref_stats = {
        "std_n34": float(np.std(obs_e5_ref["nino34"], ddof=1)),
        "std_n3": float(np.std(obs_e5_ref["nino3"], ddof=1)),
        "std_n4": float(np.std(obs_e5_ref["nino4"], ddof=1)),
        "ratio_n4_n3": float(np.std(obs_e5_ref["nino4"], ddof=1) / np.std(obs_e5_ref["nino3"], ddof=1)),
        "skew_n3": float(stats.skew(obs_e5_ref["nino3"])),
    }

    # Evaluate each model's historical ENSO realism
    skill_table = {}
    high_skill_models = []
    all_models = sorted(cmip_df["model"].unique())
    for mod in all_models:
        hist_keys = [k for k in cmip_win if k[0] == mod and k[1] in ("historical+ssp245", "historical")]
        if not hist_keys:
            continue
        s34_l, s3_l, s4_l, sk3_l, fcp_l = [], [], [], [], []
        for k in hist_keys:
            an = detrend_winter(cmip_win[k], mode="rel_sst", y_start=1950, y_end=2014)
            if an is None:
                continue
            s34_l.append(np.std(an["nino34"], ddof=1))
            s3_l.append(np.std(an["nino3"], ddof=1))
            s4_l.append(np.std(an["nino4"], ddof=1))
            sk3_l.append(stats.skew(an["nino3"]))
            labs, _ = classify_events(an, defn="D2_YehKug_std")
            cp = np.sum(labs == "CP"); ep = np.sum(labs == "EP")
            if cp + ep > 0:
                fcp_l.append(cp / (cp + ep))
        r1 = manifest["models"][mod].get("eof1_pat_corr_obs", np.nan)
        r2 = manifest["models"][mod].get("eof2_pat_corr_obs", np.nan)
        mean_s34 = float(np.mean(s34_l))
        mean_ratio = float(np.mean(s4_l) / max(np.mean(s3_l), 1e-6))
        mean_sk3 = float(np.mean(sk3_l))
        # High-ENSO-skill criteria: EOF1 pattern r>=0.85, EOF2 pattern r>=0.50, realistic amplitude 0.65<=std(N34)<=1.50, positive N3 skewness > 0.15
        is_high = bool((r1 >= 0.85) and (r2 >= 0.50) and (0.65 <= mean_s34 <= 1.50) and (mean_sk3 > 0.15))
        if is_high:
            high_skill_models.append(mod)
        skill_table[mod] = {
            "eof1_r": round(r1, 3), "eof2_r": round(r2, 3),
            "std_n34": round(mean_s34, 3), "ratio_n4_n3": round(mean_ratio, 3),
            "skew_n3": round(mean_sk3, 3), "mean_fcp_std": round(float(np.mean(fcp_l)), 3),
            "high_skill": is_high,
        }
        print(f"  Skill {mod:16s}: EOF1={r1:.3f}, EOF2={r2:.3f}, std(N34)={mean_s34:.2f}, N4/N3={mean_ratio:.2f}, skew(N3)={mean_sk3:+.2f} -> {'HIGH' if is_high else 'LOW/MED'}")
    results["obs_ref_enso_stats"] = obs_ref_stats
    results["model_enso_skill"] = skill_table
    results["high_skill_models"] = high_skill_models

    # piControl zero-shift null & internal multidecadal envelope (non-overlapping 70-yr chunks -> 35v35)
    pic_rows = []
    for (mod, exp, mid), wdf in cmip_win.items():
        if exp != "piControl":
            continue
        an_full = detrend_winter(wdf, mode="rel_sst", is_picontrol=True)
        if an_full is None or len(an_full) < 140:
            continue
        # Precompute full piControl stds for consistent standardized definitions
        ref_stds = (
            max(float(np.nanstd(an_full["nino3"], ddof=1)), 1e-6),
            max(float(np.nanstd(an_full["nino4"], ddof=1)), 1e-6),
            max(float(np.nanstd(an_full["emi"], ddof=1)), 1e-6),
            max(float(np.nanstd(an_full["E"], ddof=1)), 1e-6),
            max(float(np.nanstd(an_full["C"], ddof=1)), 1e-6),
        )
        # Non-overlapping 70-yr segments (and shifted by 35 yr for extra unforced pairs; keep flag for non-overlapping)
        ey_all = an_full["ey"].values
        for start_idx in range(0, len(an_full) - 69, 70):
            seg = an_full.iloc[start_idx:start_idx + 70]
            ey_s = seg["ey"].values
            e1 = (int(ey_s[0]), int(ey_s[34]))
            e2 = (int(ey_s[35]), int(ey_s[69]))
            for defn in DEFNS:
                labs, cont = classify_events(seg, defn=defn, ref_stds=ref_stds)
                m = epoch_shift_metrics(ey_s, labs, cont, e1, e2)
                pic_rows.append({"model": mod, "seg": start_idx // 70, "defn": defn, **m})
    pic_df = pd.DataFrame(pic_rows)
    pic_null_summary = {}
    print("\npiControl Zero-Shift Null Validation (35 yr vs 35 yr non-overlapping segments):")
    for defn in DEFNS:
        sub = pic_df[pic_df["defn"] == defn].dropna(subset=["d_fcp"])
        arr = sub["d_fcp"].values
        mu = float(np.mean(arr)); se = float(np.std(arr, ddof=1) / np.sqrt(len(arr)))
        sd = float(np.std(arr, ddof=1))
        p5, p95 = float(np.percentile(arr, 5)), float(np.percentile(arr, 95))
        pic_null_summary[defn] = {"n_segments": int(len(arr)), "mean_d_fcp": mu, "se": se, "sd_internal": sd, "p5": p5, "p95": p95}
        print(f"  {defn:18s}: N={len(arr):3d} segs, mean={mu:+.4f} +/- {se:.4f} (null ok={abs(mu)<2.5*se}), internal SD={sd:.3f}, [p5,p95]=[{p5:+.3f},{p95:+.3f}]")
    results["picontrol_null"] = pic_null_summary

    # -----------------------------------------------------------------------
    # PART 3: DIRECT MULTI-MODEL CMIP6 DAMIP ATTRIBUTION (ALL vs NAT vs GHG vs AER)
    # -----------------------------------------------------------------------
    print("\n--- Part 3: Direct Multi-Model CMIP6 DAMIP Attribution (1950-1984 vs 1985-2019) ---", flush=True)
    # Identify strictly matched DAMIP models covering 1950-2019 in ALL 4 experiments (ALL, hist-nat, hist-GHG, hist-aer)
    damip_models = []
    damip_models_2013 = []
    for mod in all_models:
        ok_2019 = True
        ok_2013 = True
        for req_e in ("historical+ssp245", "hist-nat", "hist-GHG", "hist-aer"):
            ks = [k for k in cmip_win if k[0] == mod and k[1] == req_e]
            has19 = any(int(cmip_win[k]["ey"].min()) <= 1950 and int(cmip_win[k]["ey"].max()) >= 2019 for k in ks)
            if not has19:
                ok_2019 = False
            # For 2013 cutoff, historical alone also qualifies
            ks13 = [k for k in cmip_win if k[0] == mod and (k[1] == req_e or (req_e == "historical+ssp245" and k[1] == "historical"))]
            has13 = any(int(cmip_win[k]["ey"].min()) <= 1950 and int(cmip_win[k]["ey"].max()) >= 2013 for k in ks13)
            if not has13:
                ok_2013 = False
        if ok_2019:
            damip_models.append(mod)
        if ok_2013:
            damip_models_2013.append(mod)
    print(f"Strictly matched 1950-2019 DAMIP models ({len(damip_models)}): {damip_models}", flush=True)
    print(f"Strictly matched 1950-2013 DAMIP models ({len(damip_models_2013)}): {damip_models_2013}", flush=True)
    results["damip_models"] = damip_models
    results["damip_models_2013"] = damip_models_2013

    # Compute metrics for every realization across all 5 definitions x key detrending modes
    cmip_metrics_rows = []
    for (mod, exp, mid), wdf in cmip_win.items():
        if exp == "piControl":
            continue
        exp_grp = "ALL" if exp == "historical+ssp245" else ("ALL_histonly" if exp == "historical" else exp)
        if exp_grp not in ("ALL", "ALL_histonly", "hist-nat", "hist-GHG", "hist-aer"):
            continue
        ymax = int(wdf["ey"].max())
        ymin = int(wdf["ey"].min())

        # 12-model 1950-1981 vs 1982-2013 check (includes CESM2 & GISS-E2-1-G whose DAMIP ends 2014)
        if ymin <= 1950 and ymax >= 2013 and mod in damip_models_2013:
            exp13 = "ALL" if exp_grp in ("ALL", "ALL_histonly") else exp_grp
            for mode in ["rel_sst", "lin_detrend"]:
                an13 = detrend_winter(wdf, mode=mode, y_start=1950, y_end=2013)
                if an13 is not None:
                    for defn in DEFNS:
                        labs, cont = classify_events(an13, defn=defn)
                        m = epoch_shift_metrics(an13["ey"].values, labs, cont, (1950, 1981), (1982, 2013))
                        cmip_metrics_rows.append({
                            "epoch": "damip12_32v32", "model": mod, "exp": exp13, "member_id": mid,
                            "mode": mode, "defn": defn,
                            "d_grad_we": np.nan, "d_grad_gan": np.nan, "d_amv": np.nan, "d_ipo": np.nan, "d_gmsst": np.nan,
                            **m
                        })

        if exp_grp == "ALL_histonly" or ymin > 1950 or ymax < 2019:
            continue

        # Compute equatorial Pacific zonal SST gradient & AMV/IPO changes for Part 4 (1950-1984 vs 1985-2019)
        w50 = wdf[(wdf["ey"] >= 1950) & (wdf["ey"] <= 2019)]
        m1 = w50["ey"] <= 1984; m2 = w50["ey"] >= 1985
        d_grad_we = float((w50.loc[m2, "wp_std"] - w50.loc[m2, "ep_std"]).mean() - (w50.loc[m1, "wp_std"] - w50.loc[m1, "ep_std"]).mean())
        d_grad_gan = float((w50.loc[m2, "wp_gan"] - w50.loc[m2, "cp_gan1"]).mean() - (w50.loc[m1, "wp_gan"] - w50.loc[m1, "cp_gan1"]).mean())
        d_amv = float((w50.loc[m2, "natl_sst"] - w50.loc[m2, "gmsst"]).mean() - (w50.loc[m1, "natl_sst"] - w50.loc[m1, "gmsst"]).mean())
        d_ipo = float(w50.loc[m2, "tpi_ipo"].mean() - w50.loc[m1, "tpi_ipo"].mean())
        d_gmsst = float(w50.loc[m2, "gmsst"].mean() - w50.loc[m1, "gmsst"].mean())

        for mode in ["rel_sst", "lin_detrend", "quad_detrend", "run30_clim", "raw_1951_1980"]:
            an = detrend_winter(wdf, mode=mode, y_start=1950, y_end=2019)
            if an is None:
                continue
            def_list = DEFNS + (["D3_Takahashi_ObsEOF"] if mode == "lin_detrend" else [])
            for defn in def_list:
                labs, cont = classify_events(an, defn=defn)
                m = epoch_shift_metrics(an["ey"].values, labs, cont, (1950, 1984), (1985, 2019))
                cmip_metrics_rows.append({
                    "epoch": "damip_35v35", "model": mod, "exp": exp_grp, "member_id": mid,
                    "mode": mode, "defn": defn,
                    "d_grad_we": d_grad_we, "d_grad_gan": d_grad_gan,
                    "d_amv": d_amv, "d_ipo": d_ipo, "d_gmsst": d_gmsst,
                    **m
                })

        # Long epoch 1900-1979 vs 1980-2019 (rel_sst, lin_detrend, quad_detrend, raw_1951_1980)
        if ymin <= 1900:
            for mode in ["rel_sst", "lin_detrend", "quad_detrend", "raw_1951_1980"]:
                an_l = detrend_winter(wdf, mode=mode, y_start=1900, y_end=2019)
                if an_l is None:
                    continue
                for defn in DEFNS:
                    labs, cont = classify_events(an_l, defn=defn)
                    m = epoch_shift_metrics(an_l["ey"].values, labs, cont, (1900, 1979), (1980, 2019))
                    cmip_metrics_rows.append({
                        "epoch": "long_1900", "model": mod, "exp": exp_grp, "member_id": mid,
                        "mode": mode, "defn": defn,
                        "d_grad_we": d_grad_we, "d_grad_gan": d_grad_gan,
                        "d_amv": d_amv, "d_ipo": d_ipo, "d_gmsst": d_gmsst,
                        **m
                    })

        # Extended epoch 1950-1979 vs 1980-2024 for ALL (historical+ssp245 reaching 2024)
        if exp_grp == "ALL" and ymax >= 2024:
            for mode in ["rel_sst", "lin_detrend", "quad_detrend", "run30_clim", "raw_1951_1980"]:
                an_e = detrend_winter(wdf, mode=mode, y_start=1950, y_end=2024)
                if an_e is None:
                    continue
                for defn in DEFNS:
                    labs, cont = classify_events(an_e, defn=defn)
                    m = epoch_shift_metrics(an_e["ey"].values, labs, cont, (1950, 1979), (1980, 2024))
                    cmip_metrics_rows.append({
                        "epoch": "ext_30v45", "model": mod, "exp": exp_grp, "member_id": mid,
                        "mode": mode, "defn": defn,
                        "d_grad_we": d_grad_we, "d_grad_gan": d_grad_gan,
                        "d_amv": d_amv, "d_ipo": d_ipo, "d_gmsst": d_gmsst,
                        **m
                    })

    cmip_m_df = pd.DataFrame(cmip_metrics_rows)
    print(f"Computed {len(cmip_m_df)} realization x mode x defn attribution records.", flush=True)

    # Build main DAMIP attribution summary across all 5 definitions x 5 detrendings (matched DAMIP models!)
    damip_summary = {}
    for ep_name in ["damip_35v35", "long_1900"]:
        damip_summary[ep_name] = {}
        modes_use = MODES if ep_name == "damip_35v35" else ["rel_sst", "lin_detrend", "quad_detrend", "raw_1951_1980"]
        for mode in modes_use:
            damip_summary[ep_name][mode] = {}
            for defn in DEFNS:
                sub = cmip_m_df[(cmip_m_df["epoch"] == ep_name) & (cmip_m_df["mode"] == mode) &
                                (cmip_m_df["defn"] == defn) & (cmip_m_df["model"].isin(damip_models))]
                obs_sub = obs_mat_df[(obs_mat_df["epoch"] == ep_name) & (obs_mat_df["mode"] == mode) &
                                     (obs_mat_df["defn"] == defn)]
                obs_mean_dfcp = float(obs_sub["d_fcp"].mean())
                obs_range_dfcp = [float(obs_sub["d_fcp"].min()), float(obs_sub["d_fcp"].max())]
                obs_mean_dcont = float(obs_sub["d_cont"].mean())

                exp_stats = {}
                for exp_grp in ["ALL", "hist-nat", "hist-GHG", "hist-aer"]:
                    es = model_weighted_stats(sub[sub["exp"] == exp_grp], "d_fcp", n_boot=2000)
                    es_rcp = model_weighted_stats(sub[sub["exp"] == exp_grp], "d_rcp", n_boot=500)
                    es_rep = model_weighted_stats(sub[sub["exp"] == exp_grp], "d_rep", n_boot=500)
                    es_cont = model_weighted_stats(sub[sub["exp"] == exp_grp], "d_cont", n_boot=1000)
                    exp_stats[exp_grp] = {
                        "d_fcp": es,
                        "d_rcp_mean": es_rcp["eq_mean"] if es_rcp else None,
                        "d_rep_mean": es_rep["eq_mean"] if es_rep else None,
                        "d_cont": es_cont,
                    }

                # Forced contrast ALL - NAT, GHG - NAT, AER - NAT, additivity check
                mu_all = exp_stats["ALL"]["d_fcp"]["eq_mean"]
                mu_nat = exp_stats["hist-nat"]["d_fcp"]["eq_mean"]
                mu_ghg = exp_stats["hist-GHG"]["d_fcp"]["eq_mean"]
                mu_aer = exp_stats["hist-aer"]["d_fcp"]["eq_mean"]
                sd_nat = exp_stats["hist-nat"]["d_fcp"]["within_sd"]
                forced_all = mu_all - mu_nat
                forced_ghg = mu_ghg - mu_nat
                forced_aer = mu_aer - mu_nat
                snr = forced_all / max(sd_nat, 1e-6)

                # Exceedance probabilities, PR, FAR (use None if empirical denominator == 0 to avoid 1e6 blowup; Gaussian PR always well-defined)
                p_all_emp, p_all_g = equal_model_exceedance(sub[sub["exp"] == "ALL"], "d_fcp", obs_mean_dfcp)
                p_nat_emp, p_nat_g = equal_model_exceedance(sub[sub["exp"] == "hist-nat"], "d_fcp", obs_mean_dfcp)
                pr_emp = (p_all_emp / p_nat_emp) if p_nat_emp > 1e-6 else None
                pr_g = p_all_g / max(p_nat_g, 1e-6)
                far_emp = (1.0 - 1.0 / pr_emp) if (pr_emp is not None and pr_emp > 1e-6) else None
                far_g = 1.0 - 1.0 / max(pr_g, 1e-6)
                af_direct = forced_all / obs_mean_dfcp if abs(obs_mean_dfcp) > 1e-4 else None

                # High-ENSO-skill model subset check
                hs_mods = [m for m in high_skill_models if m in damip_models]
                sub_hs = sub[sub["model"].isin(hs_mods)]
                hs_all = model_weighted_stats(sub_hs[sub_hs["exp"] == "ALL"], "d_fcp", n_boot=1000)
                hs_nat = model_weighted_stats(sub_hs[sub_hs["exp"] == "hist-nat"], "d_fcp", n_boot=1000)
                hs_ghg = model_weighted_stats(sub_hs[sub_hs["exp"] == "hist-GHG"], "d_fcp", n_boot=1000)
                hs_aer = model_weighted_stats(sub_hs[sub_hs["exp"] == "hist-aer"], "d_fcp", n_boot=1000)

                damip_summary[ep_name][mode][defn] = {
                    "obs_mean_d_fcp": obs_mean_dfcp,
                    "obs_range_d_fcp": obs_range_dfcp,
                    "obs_mean_d_cont": obs_mean_dcont,
                    "experiments": exp_stats,
                    "forced_all_minus_nat": float(forced_all),
                    "forced_ghg_minus_nat": float(forced_ghg),
                    "forced_aer_minus_nat": float(forced_aer),
                    "additivity_residual": float(forced_all - (forced_ghg + forced_aer)),
                    "internal_sd_nat": float(sd_nat),
                    "snr": float(snr),
                    "p_exceed_obs_all_emp": p_all_emp,
                    "p_exceed_obs_nat_emp": p_nat_emp,
                    "p_exceed_obs_all_gauss": p_all_g,
                    "p_exceed_obs_nat_gauss": p_nat_g,
                    "pr_emp": float(pr_emp) if pr_emp is not None else None,
                    "far_emp": float(far_emp) if far_emp is not None else None,
                    "pr_gauss": float(pr_g),
                    "far_gauss": float(far_g),
                    "direct_forced_fraction_of_obs": float(af_direct) if af_direct is not None else None,
                    "high_skill_subset": {
                        "models": hs_mods,
                        "ALL": hs_all["eq_mean"] if hs_all else None,
                        "NAT": hs_nat["eq_mean"] if hs_nat else None,
                        "GHG": hs_ghg["eq_mean"] if hs_ghg else None,
                        "AER": hs_aer["eq_mean"] if hs_aer else None,
                        "forced_all_minus_nat": float(hs_all["eq_mean"] - hs_nat["eq_mean"]) if (hs_all and hs_nat) else None,
                    },
                }

    results["damip_attribution"] = damip_summary

    print("\nKEY DAMIP ATTRIBUTION TABLE (1950-1984 vs 1985-2019, Equal-Model Weighted):")
    for mode in ["rel_sst", "lin_detrend", "raw_1951_1980"]:
        print(f"  Mode = {mode}:")
        for defn in DEFNS:
            r = damip_summary["damip_35v35"][mode][defn]
            pr_s = f"{r['pr_emp']:.2f}" if r['pr_emp'] is not None else f">{r['pr_gauss']:.2f}(g)"
            far_s = f"{r['far_emp']:+.2f}" if r['far_emp'] is not None else f"{r['far_gauss']:+.2f}(g)"
            print(f"    {defn:18s} | Obs={r['obs_mean_d_fcp']:+.3f} | ALL={r['experiments']['ALL']['d_fcp']['eq_mean']:+.3f} NAT={r['experiments']['hist-nat']['d_fcp']['eq_mean']:+.3f} GHG={r['experiments']['hist-GHG']['d_fcp']['eq_mean']:+.3f} AER={r['experiments']['hist-aer']['d_fcp']['eq_mean']:+.3f} | ALL-NAT={r['forced_all_minus_nat']:+.3f} | p_NAT={r['p_exceed_obs_nat_emp']:.3f} PR={pr_s} FAR={far_s}")

    # 12-model 1950-1981 vs 1982-2013 verification (includes CESM2 & GISS-E2-1-G)
    damip12_check = {}
    for mode in ["rel_sst", "lin_detrend"]:
        damip12_check[mode] = {}
        for defn in DEFNS:
            sub12 = cmip_m_df[(cmip_m_df["epoch"] == "damip12_32v32") & (cmip_m_df["mode"] == mode) & (cmip_m_df["defn"] == defn)]
            a12 = model_weighted_stats(sub12[sub12["exp"] == "ALL"], "d_fcp", n_boot=1000)
            n12 = model_weighted_stats(sub12[sub12["exp"] == "hist-nat"], "d_fcp", n_boot=1000)
            g12 = model_weighted_stats(sub12[sub12["exp"] == "hist-GHG"], "d_fcp", n_boot=1000)
            ae12 = model_weighted_stats(sub12[sub12["exp"] == "hist-aer"], "d_fcp", n_boot=1000)
            damip12_check[mode][defn] = {
                "n_models": a12["n_models"],
                "ALL": a12["eq_mean"], "NAT": n12["eq_mean"], "GHG": g12["eq_mean"], "AER": ae12["eq_mean"],
                "ALL_minus_NAT": float(a12["eq_mean"] - n12["eq_mean"]),
            }
    results["damip12_2013_check"] = damip12_check

    # Also check ALL-forcing including ALL 13 models (adding MPI-ESM1-2-LR SMILE) on damip_35v35 & ext_30v45
    smile_check = {}
    for ep_name in ["damip_35v35", "ext_30v45"]:
        smile_check[ep_name] = {}
        for mode in ["rel_sst", "lin_detrend", "quad_detrend", "run30_clim", "raw_1951_1980"]:
            sub = cmip_m_df[(cmip_m_df["epoch"] == ep_name) & (cmip_m_df["mode"] == mode) & (cmip_m_df["exp"] == "ALL")]
            smile_check[ep_name][mode] = {
                d: model_weighted_stats(sub[sub["defn"] == d], "d_fcp", n_boot=1000) for d in DEFNS
            }
    results["all13_smile_check"] = smile_check

    # -----------------------------------------------------------------------
    # PART 4: EQUATORIAL ZONAL-GRADIENT PARADOX & GAN ET AL. (2023) GROUND-TRUTH AUDIT
    # -----------------------------------------------------------------------
    print("\n--- Part 4: Equatorial Zonal-Gradient Paradox & Gan et al. (2023) Ground-Truth Audit ---", flush=True)

    # 4A. Compare observed vs CMIP6 DAMIP zonal gradient change (1950-1984 vs 1985-2019)
    obs_grad = {}
    for ds in OBS_DS:
        w = obs_win[ds]
        w50 = w[(w["ey"] >= 1950) & (w["ey"] <= 2019)]
        m1 = w50["ey"] <= 1984; m2 = w50["ey"] >= 1985
        obs_grad[ds] = {
            "d_grad_we": float((w50.loc[m2, "wp_std"] - w50.loc[m2, "ep_std"]).mean() - (w50.loc[m1, "wp_std"] - w50.loc[m1, "ep_std"]).mean()),
            "d_grad_gan": float((w50.loc[m2, "wp_gan"] - w50.loc[m2, "cp_gan1"]).mean() - (w50.loc[m1, "wp_gan"] - w50.loc[m1, "cp_gan1"]).mean()),
            "d_amv": float((w50.loc[m2, "natl_sst"] - w50.loc[m2, "gmsst"]).mean() - (w50.loc[m1, "natl_sst"] - w50.loc[m1, "gmsst"]).mean()),
            "d_ipo": float(w50.loc[m2, "tpi_ipo"].mean() - w50.loc[m1, "tpi_ipo"].mean()),
        }
    obs_dgrad_we_mean = float(np.mean([obs_grad[ds]["d_grad_we"] for ds in OBS_DS]))
    obs_dgrad_gan_mean = float(np.mean([obs_grad[ds]["d_grad_gan"] for ds in OBS_DS]))

    # Unique realization table for gradient statistics (take one mode/defn slice)
    real_df = cmip_m_df[(cmip_m_df["epoch"] == "damip_35v35") & (cmip_m_df["mode"] == "rel_sst") &
                        (cmip_m_df["defn"] == "D2_YehKug_std") & (cmip_m_df["model"].isin(damip_models))].copy()
    grad_damip = {}
    for gcol, obs_gval in [("d_grad_we", obs_dgrad_we_mean), ("d_grad_gan", obs_dgrad_gan_mean)]:
        grad_damip[gcol] = {"obs_mean": obs_gval, "obs_by_ds": {ds: obs_grad[ds][gcol] for ds in OBS_DS}}
        for exp_grp in ["ALL", "hist-nat", "hist-GHG", "hist-aer"]:
            st = model_weighted_stats(real_df[real_df["exp"] == exp_grp], gcol, n_boot=1000)
            p_ex, _ = equal_model_exceedance(real_df[real_df["exp"] == exp_grp], gcol, obs_gval)
            grad_damip[gcol][exp_grp] = {**st, "p_exceed_obs": p_ex}
    results["zonal_gradient_paradox"] = grad_damip
    print(f"Zonal Gradient Change (1985-2019 minus 1950-1984):")
    print(f"  Grad_WE (120-170E minus 170W-80W): Obs={obs_dgrad_we_mean:+.3f}C | ALL={grad_damip['d_grad_we']['ALL']['eq_mean']:+.3f}C (p_obs={grad_damip['d_grad_we']['ALL']['p_exceed_obs']:.3f}) | GHG={grad_damip['d_grad_we']['hist-GHG']['eq_mean']:+.3f}C | AER={grad_damip['d_grad_we']['hist-aer']['eq_mean']:+.3f}C | NAT={grad_damip['d_grad_we']['hist-nat']['eq_mean']:+.3f}C")
    print(f"  Grad_Gan (135-165E minus 175-145W): Obs={obs_dgrad_gan_mean:+.3f}C | ALL={grad_damip['d_grad_gan']['ALL']['eq_mean']:+.3f}C (p_obs={grad_damip['d_grad_gan']['ALL']['p_exceed_obs']:.3f}) | GHG={grad_damip['d_grad_gan']['hist-GHG']['eq_mean']:+.3f}C | AER={grad_damip['d_grad_gan']['hist-aer']['eq_mean']:+.3f}C | NAT={grad_damip['d_grad_gan']['hist-nat']['eq_mean']:+.3f}C")

    # 4B. Within-ensemble dynamical coupling beta = d(Delta f_CP) / d(Delta Grad) across ALL N=445 realizations (exact FE df=N-G-1 & model-clustered CR1 SE!)
    def fe_ols_and_cluster(sub_df, x_col, y_col, grp_cols=("model", "exp"), cluster_col="model"):
        x = sub_df[x_col].values
        y = sub_df[y_col].values
        N = len(sub_df)
        G = sub_df.groupby(list(grp_cols)).ngroups
        df_fe = max(N - G - 1, 1)
        beta = float(np.dot(x, y) / np.dot(x, x))
        resid = y - beta * x
        s2_fe = float(np.dot(resid, resid) / df_fe)
        se_fe = float(np.sqrt(s2_fe / np.dot(x, x)))
        t_fe = beta / max(se_fe, 1e-12)
        p_fe = float(2.0 * stats.t.sf(abs(t_fe), df=df_fe))
        r_val = float(np.corrcoef(x, y)[0, 1])
        # Cluster-robust (CR1) SE clustered by climate model (M clusters)
        clusters = sub_df[cluster_col].unique()
        M = len(clusters)
        meat = 0.0
        for cl in clusters:
            idx = (sub_df[cluster_col].values == cl)
            s_c = float(np.dot(x[idx], resid[idx]))
            meat += s_c * s_c
        bread = 1.0 / float(np.dot(x, x))
        cr1_scale = (M / max(M - 1, 1)) * ((N - 1) / df_fe)
        se_cl = float(np.sqrt(cr1_scale * (bread ** 2) * meat))
        p_cl = float(2.0 * stats.t.sf(abs(beta / max(se_cl, 1e-12)), df=max(M - 1, 1)))
        return {"slope": beta, "se_fe": se_fe, "p_fe": p_fe, "r": r_val, "df_fe": int(df_fe), "n_groups": int(G), "se_cluster": se_cl, "p_cluster": p_cl, "n_clusters": int(M)}

    coupling = {}
    for mode in ["rel_sst", "lin_detrend"]:
        coupling[mode] = {}
        for defn in DEFNS:
            sub = cmip_m_df[(cmip_m_df["epoch"] == "damip_35v35") & (cmip_m_df["mode"] == mode) &
                            (cmip_m_df["defn"] == defn)].dropna(subset=["d_fcp", "d_grad_we", "d_grad_gan"]).copy()
            grp_cols = ["model", "exp"]
            for col in ["d_fcp", "d_cont", "d_grad_we", "d_grad_gan", "d_amv", "d_ipo"]:
                sub[col + "_dm"] = sub[col] - sub.groupby(grp_cols)[col].transform("mean")
            sl_we = fe_ols_and_cluster(sub, "d_grad_we_dm", "d_fcp_dm")
            sl_gan = fe_ols_and_cluster(sub, "d_grad_gan_dm", "d_fcp_dm")
            sl_amv = fe_ols_and_cluster(sub, "d_amv_dm", "d_fcp_dm")
            sl_cont_we = fe_ols_and_cluster(sub, "d_grad_we_dm", "d_cont_dm")
            q85 = float(np.percentile(sub["d_grad_we"], 85))
            top_sub = sub[sub["d_grad_we"] >= q85]
            bot_sub = sub[sub["d_grad_we"] <= float(np.percentile(sub["d_grad_we"], 15))]
            coupling[mode][defn] = {
                "n_realizations": int(len(sub)),
                "n_groups": sl_we["n_groups"],
                "df_fe": sl_we["df_fe"],
                "beta_we_per_C": sl_we["slope"], "se_we_fe": sl_we["se_fe"], "se_we_cluster": sl_we["se_cluster"],
                "r_we": sl_we["r"], "p_we_fe": sl_we["p_fe"], "p_we_cluster": sl_we["p_cluster"],
                "beta_gan_per_C": sl_gan["slope"], "se_gan_fe": sl_gan["se_fe"], "r_gan": sl_gan["r"], "p_gan_fe": sl_gan["p_fe"],
                "beta_amv_per_C": sl_amv["slope"], "se_amv_fe": sl_amv["se_fe"], "r_amv": sl_amv["r"], "p_amv_fe": sl_amv["p_fe"],
                "beta_cont_we_per_C": sl_cont_we["slope"], "p_cont_we_fe": sl_cont_we["p_fe"],
                "top15pct_grad_mean_d_fcp": float(top_sub["d_fcp"].mean()),
                "bot15pct_grad_mean_d_fcp": float(bot_sub["d_fcp"].mean()),
                "thermostat_upper_bound_d_fcp_from_obs_grad_we": float(sl_we["slope"] * obs_dgrad_we_mean),
                "thermostat_upper_bound_d_fcp_from_obs_grad_gan": float(sl_gan["slope"] * obs_dgrad_gan_mean),
            }
    results["within_ensemble_gradient_coupling"] = coupling
    print("\nWithin-Ensemble Dynamical Coupling beta = d(d_fCP)/d(d_Grad) (N=445, exact FE df=N-G-1 & model-clustered SE):")
    for defn in DEFNS:
        c = coupling["rel_sst"][defn]
        print(f"  {defn:18s}: beta_WE={c['beta_we_per_C']:+.3f} +/- {c['se_we_fe']:.3f} (FE p={c['p_we_fe']:.2e}; cl_SE={c['se_we_cluster']:.3f}, cl_p={c['p_we_cluster']:.2e}) | beta_AMV={c['beta_amv_per_C']:+.3f} (p={c['p_amv_fe']:.2e}) | top15%={c['top15pct_grad_mean_d_fcp']:+.3f} vs bot15%={c['bot15pct_grad_mean_d_fcp']:+.3f}")

    # 4C. SYNTHETIC GROUND-TRUTH AUDIT OF GAN ET AL. (2023) GMSST-REGRESSION ATTRIBUTION (1871-2017)
    print("\n--- Part 4C: Synthetic Ground-Truth Audit of Gan et al. (2023) Estimator (1871-2017) ---", flush=True)
    # Build annual-mean GMSST & Gan zonal gradient (wp_gan - cp_gan1, and wp_std - ep_std) over 1871-2017
    ann = cmip_df[(cmip_df["year"] >= 1871) & (cmip_df["year"] <= 2017)].groupby(
        ["model", "experiment", "member_id", "year"]
    )[["gmsst", "wp_gan", "cp_gan1", "wp_std", "ep_std"]].mean().reset_index()
    ann["grad_gan"] = ann["wp_gan"] - ann["cp_gan1"]
    ann["grad_we"] = ann["wp_std"] - ann["ep_std"]

    # Compute DAMIP MMM GMSST series T_GHG(t), T_NAT(t), T_AER(t) across DAMIP models (1871-2017)
    yrs_gan = np.arange(1871, 2018)
    base_1901_2010 = (yrs_gan >= 1901) & (yrs_gan <= 2010)
    ep_1981_2017 = (yrs_gan >= 1981) & (yrs_gan <= 2017)

    def build_mmm_gmsst(exp_name):
        sub = ann[(ann["experiment"] == exp_name) & (ann["model"].isin(damip_models))]
        # Equal-model mean after removing each model's 1901-2010 mean
        m_series = []
        for m, g in sub.groupby("model"):
            s = g.groupby("year")["gmsst"].mean().reindex(yrs_gan)
            if s.isna().any():
                continue
            vals = s.values - np.mean(s.values[base_1901_2010])
            m_series.append(vals)
        return np.mean(m_series, axis=0)

    T_ghg = build_mmm_gmsst("hist-GHG")
    T_nat = build_mmm_gmsst("hist-nat")
    T_aer = build_mmm_gmsst("hist-aer")
    X_forc = np.column_stack([np.ones(len(yrs_gan)), T_ghg, T_nat, T_aer])

    def gan_estimator(gmsst_arr, grad_arr):
        """Exact Gan et al. (2023) Methods estimator:
           1) F_hat = OLS(gmsst ~ 1 + T_GHG + T_NAT + T_AER)
           2) G_EX_hat = OLS(grad ~ 1 + F_hat)
           Returns 1981-2017 mean anomaly (rel. 1901-2010) of total, EX_hat, and IV_hat."""
        g_anom = grad_arr - np.mean(grad_arr[base_1901_2010])
        gm_anom = gmsst_arr - np.mean(gmsst_arr[base_1901_2010])
        coef_f, _, _, _ = np.linalg.lstsq(X_forc, gm_anom, rcond=None)
        F_hat = X_forc @ coef_f
        Xf = np.column_stack([np.ones(len(F_hat)), F_hat])
        coef_g, _, _, _ = np.linalg.lstsq(Xf, g_anom, rcond=None)
        G_ex_hat = Xf @ coef_g
        G_iv_hat = g_anom - G_ex_hat
        return (
            float(np.mean(g_anom[ep_1981_2017])),
            float(np.mean(G_ex_hat[ep_1981_2017])),
            float(np.mean(G_iv_hat[ep_1981_2017])),
        )

    # First apply Gan et al. estimator to real observations (1871-2017) to verify reproduction!
    obs_ann = obs_df[(obs_df["year"] >= 1871) & (obs_df["year"] <= 2017)].groupby(["dataset", "year"])[
        ["gmsst", "wp_gan", "cp_gan1", "wp_std", "ep_std"]
    ].mean().reset_index()
    obs_gan_rep = {}
    for ds in OBS_DS:
        s = obs_ann[obs_ann["dataset"] == ds].set_index("year").reindex(yrs_gan)
        tot_g, ex_g, iv_g = gan_estimator(s["gmsst"].values, (s["wp_gan"] - s["cp_gan1"]).values)
        tot_w, ex_w, iv_w = gan_estimator(s["gmsst"].values, (s["wp_std"] - s["ep_std"]).values)
        obs_gan_rep[ds] = {
            "grad_gan_1981_2017": {"total": tot_g, "EX_hat": ex_g, "IV_hat": iv_g, "EX_frac": ex_g / tot_g if abs(tot_g) > 1e-4 else None},
            "grad_we_1981_2017":  {"total": tot_w, "EX_hat": ex_w, "IV_hat": iv_w, "EX_frac": ex_w / tot_w if abs(tot_w) > 1e-4 else None},
        }
    obs_gan_tot_mean = float(np.mean([obs_gan_rep[ds]["grad_gan_1981_2017"]["total"] for ds in OBS_DS]))
    obs_gan_ex_mean = float(np.mean([obs_gan_rep[ds]["grad_gan_1981_2017"]["EX_hat"] for ds in OBS_DS]))
    print(f"Gan et al. Estimator Applied to Real Obs (1981-2017 rel. 1901-2010, Grad_Gan): Total={obs_gan_tot_mean:+.3f}C, EX_hat={obs_gan_ex_mean:+.3f}C ({100*obs_gan_ex_mean/max(obs_gan_tot_mean,1e-6):.1f}% of total)")

    # Now run Gan et al.'s EXACT estimator on EVERY CMIP6 ALL-forcing realization from models with >=10 members (where true ensemble-mean forced signal G_EX^true is known!)
    gan_audit_rows = []
    all_ann = ann[ann["experiment"] == "historical+ssp245"]
    for mod, mg in all_ann.groupby("model"):
        mids = sorted(mg["member_id"].unique())
        # Keep only complete 1871-2017 members
        valid_m = {}
        for mid in mids:
            s = mg[mg["member_id"] == mid].set_index("year").reindex(yrs_gan)
            if not s["grad_gan"].isna().any() and not s["gmsst"].isna().any():
                valid_m[mid] = s
        if len(valid_m) < 10:
            continue
        # Ground-truth forced gradient for this model = ensemble mean across its M >= 10 members!
        ens_grad_gan = np.array([s["grad_gan"].values - np.mean(s["grad_gan"].values[base_1901_2010]) for s in valid_m.values()])
        ens_grad_we = np.array([s["grad_we"].values - np.mean(s["grad_we"].values[base_1901_2010]) for s in valid_m.values()])
        true_ex_gan_series = np.mean(ens_grad_gan, axis=0)
        true_ex_we_series = np.mean(ens_grad_we, axis=0)
        true_ex_gan = float(np.mean(true_ex_gan_series[ep_1981_2017]))
        true_ex_we = float(np.mean(true_ex_we_series[ep_1981_2017]))

        for mid, s in valid_m.items():
            tot_g, ex_g, iv_g = gan_estimator(s["gmsst"].values, s["grad_gan"].values)
            tot_w, ex_w, iv_w = gan_estimator(s["gmsst"].values, s["grad_we"].values)
            # Leave-one-out ensemble mean (eliminates 1/M self-inclusion)
            M_mod = len(valid_m)
            true_ex_gan_loo = float((M_mod * true_ex_gan - tot_g) / (M_mod - 1))
            gan_audit_rows.append({
                "model": mod, "member_id": mid, "n_ens_model": M_mod,
                "tot_gan": tot_g, "true_ex_gan": true_ex_gan, "true_iv_gan": tot_g - true_ex_gan,
                "true_ex_gan_loo": true_ex_gan_loo, "true_iv_gan_loo": tot_g - true_ex_gan_loo,
                "gan_ex_hat": ex_g, "gan_iv_hat": iv_g, "err_ex_gan": ex_g - true_ex_gan,
                "err_ex_gan_loo": ex_g - true_ex_gan_loo,
                "tot_we": tot_w, "true_ex_we": true_ex_we, "true_iv_we": tot_w - true_ex_we,
                "gan_ex_hat_we": ex_w, "err_ex_we": ex_w - true_ex_we,
            })

    gan_df = pd.DataFrame(gan_audit_rows)
    leak_gan = stats.linregress(gan_df["true_iv_gan"], gan_df["err_ex_gan"])
    leak_gan_loo = stats.linregress(gan_df["true_iv_gan_loo"], gan_df["err_ex_gan_loo"])
    leak_we = stats.linregress(gan_df["true_iv_we"], gan_df["err_ex_we"])
    q85_g = float(np.percentile(gan_df["tot_gan"], 85))
    obs_like = gan_df[gan_df["tot_gan"] >= q85_g]
    obs_like_neg = obs_like[obs_like["true_ex_gan"] <= 0]
    neg_models_df = gan_df[gan_df["true_ex_gan"] <= 0]
    q85_neg = float(np.percentile(neg_models_df["tot_gan"], 85))
    neg_top15 = neg_models_df[neg_models_df["tot_gan"] >= q85_neg]
    obs_like_strong = gan_df[gan_df["tot_gan"] >= 0.5 * obs_gan_tot_mean]
    gan_audit_summary = {
        "obs_reproduction": obs_gan_rep,
        "n_models_audited": int(gan_df["model"].nunique()),
        "models_audited": sorted(gan_df["model"].unique().tolist()),
        "per_model_true_ex_gan_C": {m: float(g["true_ex_gan"].iloc[0]) for m, g in gan_df.groupby("model")},
        "n_realizations_audited": int(len(gan_df)),
        "rmse_ex_hat_gan_C": float(np.sqrt(np.mean(gan_df["err_ex_gan"] ** 2))),
        "rmse_ex_hat_we_C": float(np.sqrt(np.mean(gan_df["err_ex_we"] ** 2))),
        "internal_to_forced_leakage_slope_gan": float(leak_gan.slope),
        "internal_to_forced_leakage_se_gan": float(leak_gan.stderr),
        "internal_to_forced_leakage_r_gan": float(leak_gan.rvalue),
        "internal_to_forced_leakage_p_gan": float(leak_gan.pvalue),
        "internal_to_forced_leakage_slope_gan_loo": float(leak_gan_loo.slope),
        "internal_to_forced_leakage_se_gan_loo": float(leak_gan_loo.stderr),
        "internal_to_forced_leakage_slope_we": float(leak_we.slope),
        "internal_to_forced_leakage_r_we": float(leak_we.rvalue),
        "sign_error_rate_overall_gan": float(np.mean(np.sign(gan_df["gan_ex_hat"]) != np.sign(gan_df["true_ex_gan"]))),
        "top15pct_strengthening_realizations": {
            "n": int(len(obs_like)),
            "threshold_tot_gan_C": q85_g,
            "mean_tot_gan_C": float(obs_like["tot_gan"].mean()),
            "mean_true_ex_gan_C": float(obs_like["true_ex_gan"].mean()),
            "mean_true_iv_gan_C": float(obs_like["true_iv_gan"].mean()),
            "mean_gan_ex_hat_C": float(obs_like["gan_ex_hat"].mean()),
            "mean_bias_ex_hat_C": float(obs_like["err_ex_gan"].mean()),
            "n_gan_ex_gt_0": int(np.sum(obs_like["gan_ex_hat"] > 0)),
            "frac_gan_ex_gt_0": float(np.mean(obs_like["gan_ex_hat"] > 0)),
            "n_strict_false_positive": int(np.sum((obs_like["gan_ex_hat"] > 0) & (obs_like["true_ex_gan"] <= 0))),
            "frac_false_positive_of_all_top15": float(np.mean((obs_like["gan_ex_hat"] > 0) & (obs_like["true_ex_gan"] <= 0))),
            "n_neg_truth_in_top15": int(len(obs_like_neg)),
            "frac_false_positive_among_neg_truth_in_top15": float(np.mean(obs_like_neg["gan_ex_hat"] > 0)) if len(obs_like_neg) else None,
        },
        "neg_truth_models_top15pct": {
            "n": int(len(neg_top15)),
            "models": sorted(neg_models_df["model"].unique().tolist()),
            "n_false_positive": int(np.sum(neg_top15["gan_ex_hat"] > 0)),
            "frac_false_positive": float(np.mean(neg_top15["gan_ex_hat"] > 0)),
            "mean_true_ex_gan_C": float(neg_top15["true_ex_gan"].mean()),
            "mean_gan_ex_hat_C": float(neg_top15["gan_ex_hat"].mean()),
        },
        "obs_like_half_obs_threshold": {
            "n": int(len(obs_like_strong)),
            "threshold_C": float(0.5 * obs_gan_tot_mean),
            "mean_true_ex_gan_C": float(obs_like_strong["true_ex_gan"].mean()) if len(obs_like_strong) else None,
            "mean_gan_ex_hat_C": float(obs_like_strong["gan_ex_hat"].mean()) if len(obs_like_strong) else None,
            "frac_gan_ex_gt_0": float(np.mean(obs_like_strong["gan_ex_hat"] > 0)) if len(obs_like_strong) else None,
        },
    }
    results["gan_2023_synthetic_audit"] = gan_audit_summary
    t15 = gan_audit_summary["top15pct_strengthening_realizations"]
    nt15 = gan_audit_summary["neg_truth_models_top15pct"]
    print(f"Gan et al. Ground-Truth Audit (N={len(gan_df)} realizations across {gan_df['model'].nunique()} models):")
    print(f"  Internal-to-forced leakage slope (Grad_Gan): {leak_gan.slope*100:.1f}% +/- {leak_gan.stderr*100:.1f}% (LOO: {leak_gan_loo.slope*100:.1f}% +/- {leak_gan_loo.stderr*100:.1f}%; r={leak_gan.rvalue:.3f}, p={leak_gan.pvalue:.2e})!")
    print(f"  In top-15% strengthening (N={t15['n']}): EX_hat>0 in {t15['n_gan_ex_gt_0']}/{t15['n']} ({t15['frac_gan_ex_gt_0']*100:.1f}%); strict false-positive sign flips: {t15['n_strict_false_positive']}/{t15['n']} ({t15['frac_false_positive_of_all_top15']*100:.1f}%) overall, {t15['n_strict_false_positive']}/{t15['n_neg_truth_in_top15']} ({t15['frac_false_positive_among_neg_truth_in_top15']*100:.1f}%) among neg-truth models (and {nt15['n_false_positive']}/{nt15['n']} = {nt15['frac_false_positive']*100:.1f}% in top-15% of neg-truth models alone)!")

    # -----------------------------------------------------------------------
    # PART 5: CONVERGENCE, JACKKNIFE & THRESHOLD SENSITIVITY TABLES
    # -----------------------------------------------------------------------
    print("\n--- Part 5: Ensemble-Size Convergence, Leave-One-Model-Out Jackknife & Threshold Sensitivity ---", flush=True)

    # 5A. Ensemble-size convergence (N/4 -> N/2 -> N) on largest ensembles & multi-model DAMIP
    conv_table = {}
    sub_primary = cmip_m_df[(cmip_m_df["epoch"] == "damip_35v35") & (cmip_m_df["mode"] == "rel_sst") &
                            (cmip_m_df["defn"] == "D2_YehKug_std") & (cmip_m_df["model"].isin(damip_models))]
    for target_name, mod_sel in [("CanESM5", ["CanESM5"]), ("MIROC6", ["MIROC6"]), ("MultiModel_DAMIP", damip_models)]:
        conv_table[target_name] = {}
        for frac_lbl, frac in [("N/4", 0.25), ("N/2", 0.50), ("3N/4", 0.75), ("N", 1.0)]:
            diffs = []
            for _ in range(500):
                m_all_list, m_nat_list = [], []
                for m in mod_sel:
                    a_arr = sub_primary[(sub_primary["model"] == m) & (sub_primary["exp"] == "ALL")]["d_fcp"].dropna().values
                    n_arr = sub_primary[(sub_primary["model"] == m) & (sub_primary["exp"] == "hist-nat")]["d_fcp"].dropna().values
                    if len(a_arr) == 0 or len(n_arr) == 0:
                        continue
                    ka = max(1, int(round(len(a_arr) * frac)))
                    kn = max(1, int(round(len(n_arr) * frac)))
                    m_all_list.append(np.mean(RNG.choice(a_arr, size=ka, replace=True)))
                    m_nat_list.append(np.mean(RNG.choice(n_arr, size=kn, replace=True)))
                diffs.append(np.mean(m_all_list) - np.mean(m_nat_list))
            conv_table[target_name][frac_lbl] = {
                "mean_ALL_minus_NAT": float(np.mean(diffs)),
                "mc_sd": float(np.std(diffs, ddof=1)),
            }
    results["ensemble_convergence"] = conv_table
    print("Ensemble-Size Convergence (d_fCP ALL-NAT, rel_sst, D2_YehKug_std):")
    for tname, d in conv_table.items():
        print(f"  {tname:18s}: " + "  ".join(f"{k}={v['mean_ALL_minus_NAT']:+.4f}(sd={v['mc_sd']:.4f})" for k, v in d.items()))

    # 5B. Leave-one-model-out jackknife across all DAMIP models
    jackknife = {}
    for drop_m in damip_models:
        keep_m = [m for m in damip_models if m != drop_m]
        sub_j = sub_primary[sub_primary["model"].isin(keep_m)]
        all_j = np.mean([sub_j[(sub_j["model"] == m) & (sub_j["exp"] == "ALL")]["d_fcp"].mean() for m in keep_m])
        nat_j = np.mean([sub_j[(sub_j["model"] == m) & (sub_j["exp"] == "hist-nat")]["d_fcp"].mean() for m in keep_m])
        ghg_j = np.mean([sub_j[(sub_j["model"] == m) & (sub_j["exp"] == "hist-GHG")]["d_fcp"].mean() for m in keep_m])
        aer_j = np.mean([sub_j[(sub_j["model"] == m) & (sub_j["exp"] == "hist-aer")]["d_fcp"].mean() for m in keep_m])
        jackknife[f"drop_{drop_m}"] = {
            "ALL_minus_NAT": float(all_j - nat_j),
            "GHG_minus_NAT": float(ghg_j - nat_j),
            "AER_minus_NAT": float(aer_j - nat_j),
        }
    j_vals = [v["ALL_minus_NAT"] for v in jackknife.values()]
    results["leave_one_model_out_jackknife"] = {
        "per_drop": jackknife,
        "min_ALL_minus_NAT": float(np.min(j_vals)),
        "max_ALL_minus_NAT": float(np.max(j_vals)),
        "jackknife_se": float(np.sqrt((len(j_vals) - 1) / len(j_vals) * np.sum((np.array(j_vals) - np.mean(j_vals)) ** 2))),
    }
    print(f"Leave-One-Model-Out Jackknife (ALL-NAT, rel_sst, D2_YehKug_std): range=[{np.min(j_vals):+.4f}, {np.max(j_vals):+.4f}], jackknife SE={results['leave_one_model_out_jackknife']['jackknife_se']:.4f}")

    # 5B2. Explicit 7-masked-DAMIP sensitivity (dropping all 3 unmasked DAMIP models simultaneously: BCC-CSM2-MR, CNRM-CM6-1, FGOALS-g3)
    masked_damip_models = [m for m in damip_models if manifest["models"][m].get("sftlf_url") is not None]
    sftlf_sens = {"masked_models": masked_damip_models, "dropped_unmasked": [m for m in damip_models if m not in masked_damip_models]}
    for mode in ["rel_sst", "lin_detrend"]:
        sftlf_sens[mode] = {}
        for defn in DEFNS:
            sub_mk = cmip_m_df[(cmip_m_df["epoch"] == "damip_35v35") & (cmip_m_df["mode"] == mode) &
                               (cmip_m_df["defn"] == defn) & (cmip_m_df["model"].isin(masked_damip_models))]
            am = float(np.mean([sub_mk[(sub_mk["model"] == m) & (sub_mk["exp"] == "ALL")]["d_fcp"].mean() for m in masked_damip_models]))
            nm = float(np.mean([sub_mk[(sub_mk["model"] == m) & (sub_mk["exp"] == "hist-nat")]["d_fcp"].mean() for m in masked_damip_models]))
            gm = float(np.mean([sub_mk[(sub_mk["model"] == m) & (sub_mk["exp"] == "hist-GHG")]["d_fcp"].mean() for m in masked_damip_models]))
            aem = float(np.mean([sub_mk[(sub_mk["model"] == m) & (sub_mk["exp"] == "hist-aer")]["d_fcp"].mean() for m in masked_damip_models]))
            sftlf_sens[mode][defn] = {"ALL": am, "NAT": nm, "GHG": gm, "AER": aem, "ALL_minus_NAT": float(am - nm)}
    results["sftlf_7masked_damip_sensitivity"] = sftlf_sens
    print("7-Masked DAMIP Sensitivity (rel_sst ALL-NAT):", {d: round(sftlf_sens["rel_sst"][d]["ALL_minus_NAT"], 3) for d in DEFNS})

    # 5C. Threshold sensitivity (0.4, 0.5, 0.6 C for D1; 0.5, 0.75, 1.0 sigma for D2 & D3)
    thresh_sens = {}
    for defn, param_key, grid in [
        ("D1_YehKug_05C", "thresh_c", [0.4, 0.5, 0.6]),
        ("D2_YehKug_std", "thresh_std", [0.5, 0.75, 1.0]),
        ("D3_Takahashi_EC", "thresh_std", [0.5, 0.75, 1.0]),
    ]:
        thresh_sens[defn] = {}
        for tv in grid:
            # Obs mean across 4 datasets (rel_sst, 1950-1984 vs 1985-2019)
            obs_vs = []
            for ds in OBS_DS:
                an = detrend_winter(obs_win[ds], mode="rel_sst", y_start=1950, y_end=2019)
                kw = {param_key: tv}
                labs, cont = classify_events(an, defn=defn, **kw)
                m = epoch_shift_metrics(an["ey"].values, labs, cont, (1950, 1984), (1985, 2019))
                if m["d_fcp"] is not None:
                    obs_vs.append(m["d_fcp"])
            # DAMIP ALL vs NAT (equal model weighted)
            all_by_m, nat_by_m = {}, {}
            for (mod, exp, mid), wdf in cmip_win.items():
                if mod not in damip_models or exp not in ("historical+ssp245", "hist-nat"):
                    continue
                if int(wdf["ey"].min()) > 1950 or int(wdf["ey"].max()) < 2019:
                    continue
                an = detrend_winter(wdf, mode="rel_sst", y_start=1950, y_end=2019)
                if an is None:
                    continue
                labs, cont = classify_events(an, defn=defn, **{param_key: tv})
                m = epoch_shift_metrics(an["ey"].values, labs, cont, (1950, 1984), (1985, 2019))
                if m["d_fcp"] is None:
                    continue
                if exp == "historical+ssp245":
                    all_by_m.setdefault(mod, []).append(m["d_fcp"])
                else:
                    nat_by_m.setdefault(mod, []).append(m["d_fcp"])
            common = sorted(set(all_by_m) & set(nat_by_m))
            mu_a = float(np.mean([np.mean(all_by_m[m]) for m in common]))
            mu_n = float(np.mean([np.mean(nat_by_m[m]) for m in common]))
            thresh_sens[defn][str(tv)] = {
                "obs_mean_d_fcp": float(np.mean(obs_vs)),
                "ALL_mean": mu_a, "NAT_mean": mu_n, "ALL_minus_NAT": float(mu_a - mu_n),
            }
    results["threshold_sensitivity_rel_sst"] = thresh_sens

    # Save complete JSON summary
    json_out = os.path.join(DATA_DIR, "results_summary.json")
    with open(json_out, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {json_out} ({os.path.getsize(json_out)/1e3:.1f} KB)", flush=True)

    # -----------------------------------------------------------------------
    # PART 6: PUBLICATION-QUALITY DIAGNOSTIC FIGURES
    # -----------------------------------------------------------------------
    make_figures(obs_mat_df, cmip_m_df, damip_summary, damip_models, grad_damip, coupling, gan_df, gan_audit_summary, conv_table, jackknife, pic_df)
    print(f"All figures saved to {FIG_DIR}. Total analysis time: {time.time()-t0:.1f}s", flush=True)


def make_figures(obs_mat_df, cmip_m_df, damip_summary, damip_models, grad_damip, coupling, gan_df, gan_audit_summary, conv_table, jackknife, pic_df):
    DEFNS = ["D1_YehKug_05C", "D2_YehKug_std", "D3_Takahashi_EC", "D4_RenJin_NWP_NCT", "D5_Ashok_EMI"]
    DEF_LABELS = ["Yeh/Kug\n(0.5°C)", "Yeh/Kug\n(std)", "Takahashi\n(E/C)", "Ren & Jin\n(NWP/NCT)", "Ashok\n(EMI)"]
    MODES = ["rel_sst", "lin_detrend", "quad_detrend", "run30_clim", "raw_1951_1980"]
    MODE_LABELS = ["Relative SST", "Linear Detrend", "Quad Detrend", "30-yr Running", "Raw (1951-80)"]

    # --- Figure 1: Observational Shift Sensitivity Heatmap (Detrending x Definition) & 4-Dataset Spread ---
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), dpi=160)
    mat = np.zeros((len(MODES), len(DEFNS)))
    for i, m in enumerate(MODES):
        for j, d in enumerate(DEFNS):
            sub = obs_mat_df[(obs_mat_df["epoch"] == "damip_35v35") & (obs_mat_df["mode"] == m) & (obs_mat_df["defn"] == d)]
            mat[i, j] = sub["d_fcp"].mean()
    im = axes[0].imshow(mat, cmap="RdBu_r", vmin=-0.45, vmax=0.45, aspect="auto")
    axes[0].set_xticks(range(len(DEFNS))); axes[0].set_xticklabels(DEF_LABELS, fontsize=8.5)
    axes[0].set_yticks(range(len(MODES))); axes[0].set_yticklabels(MODE_LABELS, fontsize=8.5)
    for i in range(len(MODES)):
        for j in range(len(DEFNS)):
            axes[0].text(j, i, f"{mat[i,j]:+.2f}", ha="center", va="center", fontsize=8.5, fontweight="bold")
    axes[0].set_title("(a) Obs 4-Dataset Mean $\\Delta f_{\\mathrm{CP}}$ (1985–2019 vs 1950–1984)", fontsize=10)
    plt.colorbar(im, ax=axes[0], label="$\\Delta f_{\\mathrm{CP}}$")

    # Right panel: 4 observational datasets side-by-side under rel_sst vs raw_1951_1980
    x = np.arange(len(DEFNS))
    colors_ds = {"ERSSTv5": "#1f77b4", "HadISST1": "#ff7f0e", "COBE2": "#2ca02c", "KaplanV2": "#9467bd"}
    for idx_ds, ds in enumerate(["ERSSTv5", "HadISST1", "COBE2", "KaplanV2"]):
        vals_rel = [obs_mat_df[(obs_mat_df["epoch"]=="damip_35v35")&(obs_mat_df["mode"]=="rel_sst")&(obs_mat_df["dataset"]==ds)&(obs_mat_df["defn"]==d)]["d_fcp"].values[0] for d in DEFNS]
        axes[1].plot(x + (idx_ds - 1.5) * 0.12, vals_rel, "o", color=colors_ds[ds], label=f"{ds} (rel-SST)", ms=6)
    vals_raw = [obs_mat_df[(obs_mat_df["epoch"]=="damip_35v35")&(obs_mat_df["mode"]=="raw_1951_1980")&(obs_mat_df["defn"]==d)]["d_fcp"].mean() for d in DEFNS]
    axes[1].plot(x, vals_raw, "s--", color="crimson", lw=1.5, ms=6, label="4-ds Mean (Raw 1951–80)")
    axes[1].axhline(0, color="k", lw=0.8, ls=":")
    axes[1].set_xticks(x); axes[1].set_xticklabels(DEF_LABELS, fontsize=8.5)
    axes[1].set_ylabel("$\\Delta f_{\\mathrm{CP}} = f_{\\mathrm{CP}}(\\mathrm{late}) - f_{\\mathrm{CP}}(\\mathrm{early})$")
    axes[1].set_title("(b) Dataset Spread (rel-SST) vs Non-Detrended Drift", fontsize=10)
    axes[1].legend(fontsize=7.5, loc="lower right")
    axes[1].grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig1_obs_shift_sensitivity.png"))
    plt.close()

    # --- Figure 2: Direct CMIP6 DAMIP Attribution (ALL vs NAT vs GHG vs AER) ---
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.0), dpi=160)
    x = np.arange(len(DEFNS))
    w = 0.18
    exps = [("ALL", "#d62728"), ("hist-nat", "#1f77b4"), ("hist-GHG", "#ff7f0e"), ("hist-aer", "#2ca02c")]
    for k, (eg, col) in enumerate(exps):
        means = [damip_summary["damip_35v35"]["rel_sst"][d]["experiments"][eg]["d_fcp"]["eq_mean"] for d in DEFNS]
        lo = [means[i] - damip_summary["damip_35v35"]["rel_sst"][d]["experiments"][eg]["d_fcp"]["ci95_hier"][0] for i, d in enumerate(DEFNS)]
        hi = [damip_summary["damip_35v35"]["rel_sst"][d]["experiments"][eg]["d_fcp"]["ci95_hier"][1] - means[i] for i, d in enumerate(DEFNS)]
        axes[0].bar(x + (k - 1.5) * w, means, width=w, color=col, alpha=0.85, label=eg, yerr=[lo, hi], capsize=2.5, error_kw={"lw": 0.9})
    obs_m = [damip_summary["damip_35v35"]["rel_sst"][d]["obs_mean_d_fcp"] for d in DEFNS]
    obs_lo = [obs_m[i] - damip_summary["damip_35v35"]["rel_sst"][d]["obs_range_d_fcp"][0] for i, d in enumerate(DEFNS)]
    obs_hi = [damip_summary["damip_35v35"]["rel_sst"][d]["obs_range_d_fcp"][1] - obs_m[i] for i, d in enumerate(DEFNS)]
    axes[0].errorbar(x, obs_m, yerr=[obs_lo, obs_hi], fmt="kD", ms=6, capsize=3, lw=1.4, label="Obs (4-ds mean & range)", zorder=5)
    axes[0].axhline(0, color="k", lw=0.8, ls=":")
    axes[0].set_xticks(x); axes[0].set_xticklabels(DEF_LABELS, fontsize=8.5)
    axes[0].set_ylabel("$\\Delta f_{\\mathrm{CP}}$ (1985–2019 minus 1950–1984)")
    axes[0].set_title("(a) CMIP6 DAMIP Forced vs Obs $\\Delta f_{\\mathrm{CP}}$ (Relative SST)", fontsize=10)
    axes[0].legend(fontsize=7.5, loc="upper right")
    axes[0].grid(alpha=0.25)

    # Right panel: Distribution of internal + ALL realizations vs Obs for D2_YehKug_std (rel_sst)
    sub_d2 = cmip_m_df[(cmip_m_df["epoch"]=="damip_35v35")&(cmip_m_df["mode"]=="rel_sst")&(cmip_m_df["defn"]=="D2_YehKug_std")&(cmip_m_df["model"].isin(damip_models))]
    bins = np.linspace(-0.85, 0.85, 22)
    axes[1].hist(sub_d2[sub_d2["exp"]=="hist-nat"]["d_fcp"].dropna(), bins=bins, density=True, alpha=0.45, color="#1f77b4", label=f"hist-nat (N={len(sub_d2[sub_d2['exp']=='hist-nat'])})")
    axes[1].hist(sub_d2[sub_d2["exp"]=="ALL"]["d_fcp"].dropna(), bins=bins, density=True, alpha=0.45, color="#d62728", label=f"historical+ssp245 (N={len(sub_d2[sub_d2['exp']=='ALL'])})")
    pic_d2 = pic_df[pic_df["defn"]=="D2_YehKug_std"]["d_fcp"].dropna()
    axes[1].hist(pic_d2, bins=bins, density=True, histtype="step", lw=2.0, color="k", ls="--", label=f"piControl null (N={len(pic_d2)})")
    obs_v = damip_summary["damip_35v35"]["rel_sst"]["D2_YehKug_std"]["obs_mean_d_fcp"]
    axes[1].axvline(obs_v, color="black", lw=2.2, label=f"Obs 4-ds mean ({obs_v:+.2f})")
    axes[1].set_xlabel("$\\Delta f_{\\mathrm{CP}}$ (Yeh/Kug std, Relative SST)")
    axes[1].set_ylabel("Probability Density")
    axes[1].set_title("(b) Realization Distributions vs Observed Shift", fontsize=10)
    axes[1].legend(fontsize=7.5)
    axes[1].grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig2_damip_attribution.png"))
    plt.close()

    # --- Figure 3: Equatorial Zonal Gradient Paradox & Gan et al. (2023) Ground-Truth Synthetic Audit ---
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), dpi=160)

    # (a) Zonal gradient change: Obs vs DAMIP ALL/GHG/AER/NAT
    exps_g = ["ALL", "hist-GHG", "hist-aer", "hist-nat"]
    cols_g = ["#d62728", "#ff7f0e", "#2ca02c", "#1f77b4"]
    means_g = [grad_damip["d_grad_we"][e]["eq_mean"] for e in exps_g]
    lo_g = [means_g[i] - grad_damip["d_grad_we"][e]["ci95_hier"][0] for i, e in enumerate(exps_g)]
    hi_g = [grad_damip["d_grad_we"][e]["ci95_hier"][1] - means_g[i] for i, e in enumerate(exps_g)]
    axes[0].bar(range(4), means_g, color=cols_g, alpha=0.85, yerr=[lo_g, hi_g], capsize=3)
    axes[0].axhline(grad_damip["d_grad_we"]["obs_mean"], color="k", lw=2.0, ls="--", label=f"Obs mean ({grad_damip['d_grad_we']['obs_mean']:+.2f}°C)")
    axes[0].axhline(0, color="gray", lw=0.8)
    axes[0].set_xticks(range(4)); axes[0].set_xticklabels(exps_g, fontsize=8.5)
    axes[0].set_ylabel("$\\Delta \\mathrm{Grad}_{W-E}$ (°C, 1985–2019 vs 1950–1984)")
    axes[0].set_title("(a) Equatorial Zonal SST Gradient Paradox", fontsize=9.5)
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.25)

    # (b) Within-ensemble scatter: demeaned d_Grad_WE vs demeaned d_fCP (D2_YehKug_std, rel_sst)
    sub_sc = cmip_m_df[(cmip_m_df["epoch"]=="damip_35v35")&(cmip_m_df["mode"]=="rel_sst")&(cmip_m_df["defn"]=="D2_YehKug_std")].dropna(subset=["d_fcp","d_grad_we"]).copy()
    sub_sc["g_dm"] = sub_sc["d_grad_we"] - sub_sc.groupby(["model","exp"])["d_grad_we"].transform("mean")
    sub_sc["f_dm"] = sub_sc["d_fcp"] - sub_sc.groupby(["model","exp"])["d_fcp"].transform("mean")
    axes[1].scatter(sub_sc["g_dm"], sub_sc["f_dm"], s=14, alpha=0.35, color="#1f77b4")
    c_d2 = coupling["rel_sst"]["D2_YehKug_std"]
    xs = np.linspace(sub_sc["g_dm"].min(), sub_sc["g_dm"].max(), 50)
    axes[1].plot(xs, c_d2["beta_we_per_C"] * xs, "r-", lw=2.0, label=f"$\\beta$={c_d2['beta_we_per_C']:+.2f}/°C (r={c_d2['r_we']:+.2f}, p={c_d2['p_we_fe']:.1e})")
    axes[1].axhline(0, color="gray", lw=0.7); axes[1].axvline(0, color="gray", lw=0.7)
    axes[1].set_xlabel("Internal $\\Delta \\mathrm{Grad}_{W-E}$ Anomaly (°C)")
    axes[1].set_ylabel("Internal $\\Delta f_{\\mathrm{CP}}$ Anomaly")
    axes[1].set_title(f"(b) Within-Ensemble Coupling (N={len(sub_sc)})", fontsize=9.5)
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.25)

    # (c) Gan et al. (2023) Ground-Truth Synthetic Audit: True Internal Gradient vs Error in Gan EX_hat
    axes[2].scatter(gan_df["true_iv_gan"], gan_df["err_ex_gan"], s=20, alpha=0.55, color="#9467bd", label=f"CMIP6 ALL members (N={len(gan_df)})")
    xg = np.linspace(gan_df["true_iv_gan"].min(), gan_df["true_iv_gan"].max(), 50)
    lk = gan_audit_summary["internal_to_forced_leakage_slope_gan"]
    axes[2].plot(xg, lk * xg, "crimson", lw=2.0, label=f"Leakage slope = {lk*100:.1f}% (r={gan_audit_summary['internal_to_forced_leakage_r_gan']:.2f})")
    axes[2].axhline(0, color="k", lw=0.9, ls="--", label="Ideal unbiased estimator (0%)")
    axes[2].set_xlabel("True Internal Gradient $\\Delta G_{\\mathrm{IV}}^{\\mathrm{true}}$ (°C, 1981–2017)")
    axes[2].set_ylabel("Gan Estimator Error $\\widehat{\\Delta G}_{\\mathrm{EX}}^{\\mathrm{Gan}} - \\Delta G_{\\mathrm{EX}}^{\\mathrm{true}}$ (°C)")
    axes[2].set_title("(c) Ground-Truth Audit of Gan et al. (2023)", fontsize=9.5)
    axes[2].legend(fontsize=7.5)
    axes[2].grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig3_gradient_paradox_and_gan_audit.png"))
    plt.close()

    # --- Figure 4: Ensemble-Size Convergence & Leave-One-Model-Out Jackknife ---
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), dpi=160)
    fracs = ["N/4", "N/2", "3N/4", "N"]
    for tname, col in [("MultiModel_DAMIP", "black"), ("CanESM5", "#d62728"), ("MIROC6", "#1f77b4")]:
        ms = [conv_table[tname][f]["mean_ALL_minus_NAT"] for f in fracs]
        sds = [conv_table[tname][f]["mc_sd"] for f in fracs]
        axes[0].errorbar(range(4), ms, yerr=sds, marker="o", lw=1.8, capsize=3, color=col, label=tname)
    axes[0].axhline(0, color="gray", lw=0.8, ls=":")
    axes[0].set_xticks(range(4)); axes[0].set_xticklabels(fracs)
    axes[0].set_xlabel("Subsampled Ensemble Size Fraction")
    axes[0].set_ylabel("Forced $\\Delta f_{\\mathrm{CP}}$ (ALL $-$ NAT)")
    axes[0].set_title("(a) Ensemble-Size Convergence ($\\pm 1$ MC SD)", fontsize=10)
    axes[0].legend(fontsize=8.5)
    axes[0].grid(alpha=0.25)

    j_keys = list(jackknife.keys())
    j_lbls = [k.replace("drop_", "") for k in j_keys]
    j_all = [jackknife[k]["ALL_minus_NAT"] for k in j_keys]
    j_ghg = [jackknife[k]["GHG_minus_NAT"] for k in j_keys]
    j_aer = [jackknife[k]["AER_minus_NAT"] for k in j_keys]
    y_pos = np.arange(len(j_lbls))
    axes[1].plot(j_all, y_pos, "ko-", label="ALL - NAT", ms=5)
    axes[1].plot(j_ghg, y_pos, "s--", color="#ff7f0e", label="GHG - NAT", ms=4.5)
    axes[1].plot(j_aer, y_pos, "^:", color="#2ca02c", label="AER - NAT", ms=4.5)
    axes[1].axvline(0, color="gray", lw=0.8)
    axes[1].set_yticks(y_pos); axes[1].set_yticklabels(j_lbls, fontsize=8)
    axes[1].set_xlabel("Forced $\\Delta f_{\\mathrm{CP}}$ (Leaving Out One Model)")
    axes[1].set_title("(b) Leave-One-Model-Out Jackknife Stability", fontsize=10)
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig4_convergence_and_jackknife.png"))
    plt.close()


if __name__ == "__main__":
    main()
