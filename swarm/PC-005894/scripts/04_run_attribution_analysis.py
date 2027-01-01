#!/usr/bin/env python3
"""
Step 4 for PC-005894: Complete, self-contained, offline-reproducible attribution analysis
for the historical shift toward Central-Pacific (CP) vs Eastern-Pacific (EP) El Nino events.

Reads ONLY local compact data in data/:
  - obs_monthly_indices.csv, obs_trop_pac_sst.npz
  - cmip6_monthly_indices.csv.gz, cmip6_eofs.npz, cmip6_manifest.json
  - cmip6_unmasked_3damip.csv.gz, cmip6_unmasked_3damip_eofs.npz (optional masking comparison)
  - ts_vs_tos_validation.json (optional)

Outputs:
  - data/results_summary.json (all tables, CIs, convergence, jackknife, Gan et al. audit)
  - figures/fig1_obs_shift_sensitivity.png
  - figures/fig2_damip_attribution.png
  - figures/fig3_gradient_paradox_and_gan_audit.png
  - figures/fig4_convergence_and_jackknife.png
"""
import os, json, time, warnings, itertools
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


def paired_contrast_stats(df_a, df_b, val_col, models, n_boot=10000):
    """
    Compute equal-model-weighted paired contrast (A - B) across a matched set of models,
    reporting:
      - ci95_model_boot: cluster bootstrap resampling the K per-model contrasts d_m (primary,
        unbiased for total between-model + finite-ensemble variance without double-counting)
      - ci95_t: Student-t_{K-1} interval on the K per-model contrasts d_m
      - ci95_fixed_models: within-model member bootstrap holding the K models fixed
      - ci95_hier: two-stage hierarchical bootstrap (models + members)
    """
    per_a = {}
    per_b = {}
    valid_models = []
    for m in sorted(models):
        aa = df_a[df_a["model"] == m][val_col].dropna().values
        bb = df_b[df_b["model"] == m][val_col].dropna().values
        if len(aa) > 0 and len(bb) > 0:
            per_a[m] = aa
            per_b[m] = bb
            valid_models.append(m)
    K = len(valid_models)
    if K == 0:
        return None
    diffs = np.array([float(np.mean(per_a[m]) - np.mean(per_b[m])) for m in valid_models], dtype=np.float64)
    eq_mean = float(np.mean(diffs))
    se_between = float(np.std(diffs, ddof=1) / np.sqrt(K)) if K >= 2 else 0.0
    t_crit = float(stats.t.ppf(0.975, df=K - 1)) if K >= 2 else 0.0
    ci_t = [eq_mean - t_crit * se_between, eq_mean + t_crit * se_between]

    # 1) Model-level cluster bootstrap (resampling K per-model contrasts)
    m_idx = RNG.integers(0, K, size=(n_boot, K))
    b_mod = diffs[m_idx].mean(axis=1)

    # 2) Within-model member bootstrap (fixed model set) & 3) Two-stage hierarchical bootstrap
    boot_mat = np.empty((n_boot, K), dtype=np.float64)
    for k, m in enumerate(valid_models):
        aa, bb = per_a[m], per_b[m]
        ia = RNG.integers(0, len(aa), size=(n_boot, len(aa)))
        ib = RNG.integers(0, len(bb), size=(n_boot, len(bb)))
        boot_mat[:, k] = aa[ia].mean(axis=1) - bb[ib].mean(axis=1)
    b_fixed = boot_mat.mean(axis=1)
    b_hier = boot_mat[np.arange(n_boot)[:, None], m_idx].mean(axis=1)

    # Exact 2^K paired sign-flip permutation p-value (when K <= 14)
    p_perm_two = None
    if 2 <= K <= 14:
        signs = np.array(list(itertools.product([-1.0, 1.0], repeat=K)), dtype=np.float64)
        perm_abs = np.abs((signs * diffs[None, :]).mean(axis=1))
        p_perm_two = float(np.mean(perm_abs >= abs(eq_mean) - 1e-12))

    return {
        "n_models": int(K),
        "eq_mean": eq_mean,
        "se_model": se_between,
        "p_perm_two_sided": p_perm_two,
        "ci95_model_boot": [float(np.percentile(b_mod, 2.5)), float(np.percentile(b_mod, 97.5))],
        "ci95_t": [float(ci_t[0]), float(ci_t[1])],
        "ci95_fixed_models": [float(np.percentile(b_fixed, 2.5)), float(np.percentile(b_fixed, 97.5))],
        "ci95_hier": [float(np.percentile(b_hier, 2.5)), float(np.percentile(b_hier, 97.5))],
        "per_model_diff": {m: float(d) for m, d in zip(valid_models, diffs)},
    }


def five_def_paired_summary(sub_ep_mode, obs_ep_mode, models, defns, n_boot=10000):
    """
    Compute paired 5-definition mean for ALL, NAT, GHG, AER and contrasts (ALL-NAT, GHG-NAT, AER-NAT)
    preserving cross-definition correlation within each model and realization.
    """
    obs_5 = float(np.mean([obs_ep_mode[obs_ep_mode["defn"] == d]["d_fcp"].mean() for d in defns]))
    # Average d_fcp across the 5 definitions for every individual realization (model, exp, member_id)
    piv = sub_ep_mode[sub_ep_mode["defn"].isin(defns)].pivot_table(
        index=["model", "exp", "member_id"], columns="defn", values="d_fcp", aggfunc="mean"
    )
    piv["d_fcp_5def"] = piv[defns].mean(axis=1)
    real_5 = piv.reset_index()

    out = {"obs_mean_d_fcp": obs_5, "experiments": {}}
    for eg in ["ALL", "hist-nat", "hist-GHG", "hist-aer"]:
        out["experiments"][eg] = model_weighted_stats(real_5[real_5["exp"] == eg], "d_fcp_5def", n_boot=n_boot)

    c_all = paired_contrast_stats(real_5[real_5["exp"] == "ALL"], real_5[real_5["exp"] == "hist-nat"], "d_fcp_5def", models, n_boot=n_boot)
    c_ghg = paired_contrast_stats(real_5[real_5["exp"] == "hist-GHG"], real_5[real_5["exp"] == "hist-nat"], "d_fcp_5def", models, n_boot=n_boot)
    c_aer = paired_contrast_stats(real_5[real_5["exp"] == "hist-aer"], real_5[real_5["exp"] == "hist-nat"], "d_fcp_5def", models, n_boot=n_boot)
    out["forced_all_minus_nat"] = c_all
    out["forced_ghg_minus_nat"] = c_ghg
    out["forced_aer_minus_nat"] = c_aer
    if c_all is not None and abs(obs_5) > 1e-4:
        out["forced_fraction_of_obs"] = {
            "point": float(c_all["eq_mean"] / obs_5),
            "ci95_model_boot": [float(c_all["ci95_model_boot"][0] / obs_5), float(c_all["ci95_model_boot"][1] / obs_5)],
            "ci95_t": [float(c_all["ci95_t"][0] / obs_5), float(c_all["ci95_t"][1] / obs_5)],
            "ci95_fixed_models": [float(c_all["ci95_fixed_models"][0] / obs_5), float(c_all["ci95_fixed_models"][1] / obs_5)],
            "ci95_hier": [float(c_all["ci95_hier"][0] / obs_5), float(c_all["ci95_hier"][1] / obs_5)],
        }
    else:
        out["forced_fraction_of_obs"] = None
    return out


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

                # Forced contrast ALL - NAT, GHG - NAT, AER - NAT WITH paired uncertainty intervals
                mu_all = exp_stats["ALL"]["d_fcp"]["eq_mean"]
                mu_nat = exp_stats["hist-nat"]["d_fcp"]["eq_mean"]
                mu_ghg = exp_stats["hist-GHG"]["d_fcp"]["eq_mean"]
                mu_aer = exp_stats["hist-aer"]["d_fcp"]["eq_mean"]
                sd_nat = exp_stats["hist-nat"]["d_fcp"]["within_sd"]
                forced_all = mu_all - mu_nat
                forced_ghg = mu_ghg - mu_nat
                forced_aer = mu_aer - mu_nat
                snr = forced_all / max(sd_nat, 1e-6)

                c_all_nat = paired_contrast_stats(sub[sub["exp"] == "ALL"], sub[sub["exp"] == "hist-nat"], "d_fcp", damip_models, n_boot=10000)
                c_ghg_nat = paired_contrast_stats(sub[sub["exp"] == "hist-GHG"], sub[sub["exp"] == "hist-nat"], "d_fcp", damip_models, n_boot=5000)
                c_aer_nat = paired_contrast_stats(sub[sub["exp"] == "hist-aer"], sub[sub["exp"] == "hist-nat"], "d_fcp", damip_models, n_boot=5000)

                # Exceedance probabilities, PR, FAR (use None if empirical denominator == 0 to avoid 1e6 blowup; Gaussian PR always well-defined)
                p_all_emp, p_all_g = equal_model_exceedance(sub[sub["exp"] == "ALL"], "d_fcp", obs_mean_dfcp)
                p_nat_emp, p_nat_g = equal_model_exceedance(sub[sub["exp"] == "hist-nat"], "d_fcp", obs_mean_dfcp)
                pr_emp = (p_all_emp / p_nat_emp) if p_nat_emp > 1e-6 else None
                pr_g = p_all_g / max(p_nat_g, 1e-6)
                far_emp = (1.0 - 1.0 / pr_emp) if (pr_emp is not None and pr_emp > 1e-6) else None
                far_g = 1.0 - 1.0 / max(pr_g, 1e-6)
                af_direct = forced_all / obs_mean_dfcp if abs(obs_mean_dfcp) > 1e-4 else None
                af_ci_mod = ([float(c_all_nat["ci95_model_boot"][0] / obs_mean_dfcp), float(c_all_nat["ci95_model_boot"][1] / obs_mean_dfcp)]
                             if (c_all_nat is not None and abs(obs_mean_dfcp) > 1e-4) else None)
                af_ci_t = ([float(c_all_nat["ci95_t"][0] / obs_mean_dfcp), float(c_all_nat["ci95_t"][1] / obs_mean_dfcp)]
                           if (c_all_nat is not None and abs(obs_mean_dfcp) > 1e-4) else None)

                # High-ENSO-skill model subset check
                hs_mods = [m for m in high_skill_models if m in damip_models]
                sub_hs = sub[sub["model"].isin(hs_mods)]
                hs_all = model_weighted_stats(sub_hs[sub_hs["exp"] == "ALL"], "d_fcp", n_boot=1000)
                hs_nat = model_weighted_stats(sub_hs[sub_hs["exp"] == "hist-nat"], "d_fcp", n_boot=1000)
                hs_ghg = model_weighted_stats(sub_hs[sub_hs["exp"] == "hist-GHG"], "d_fcp", n_boot=1000)
                hs_aer = model_weighted_stats(sub_hs[sub_hs["exp"] == "hist-aer"], "d_fcp", n_boot=1000)
                hs_all_nat = paired_contrast_stats(sub_hs[sub_hs["exp"] == "ALL"], sub_hs[sub_hs["exp"] == "hist-nat"], "d_fcp", hs_mods, n_boot=5000)

                damip_summary[ep_name][mode][defn] = {
                    "obs_mean_d_fcp": obs_mean_dfcp,
                    "obs_range_d_fcp": obs_range_dfcp,
                    "obs_mean_d_cont": obs_mean_dcont,
                    "experiments": exp_stats,
                    "forced_all_minus_nat": float(forced_all),
                    "forced_all_minus_nat_stats": c_all_nat,
                    "forced_ghg_minus_nat": float(forced_ghg),
                    "forced_ghg_minus_nat_stats": c_ghg_nat,
                    "forced_aer_minus_nat": float(forced_aer),
                    "forced_aer_minus_nat_stats": c_aer_nat,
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
                    "direct_forced_fraction_ci95_model_boot": af_ci_mod,
                    "direct_forced_fraction_ci95_t": af_ci_t,
                    "high_skill_subset": {
                        "models": hs_mods,
                        "ALL": hs_all["eq_mean"] if hs_all else None,
                        "NAT": hs_nat["eq_mean"] if hs_nat else None,
                        "GHG": hs_ghg["eq_mean"] if hs_ghg else None,
                        "AER": hs_aer["eq_mean"] if hs_aer else None,
                        "forced_all_minus_nat": float(hs_all["eq_mean"] - hs_nat["eq_mean"]) if (hs_all and hs_nat) else None,
                        "forced_all_minus_nat_stats": hs_all_nat,
                    },
                }

            # Add paired 5-definition mean summary with full uncertainty intervals!
            sub_em = cmip_m_df[(cmip_m_df["epoch"] == ep_name) & (cmip_m_df["mode"] == mode) &
                               (cmip_m_df["model"].isin(damip_models))]
            obs_em = obs_mat_df[(obs_mat_df["epoch"] == ep_name) & (obs_mat_df["mode"] == mode)]
            damip_summary[ep_name][mode]["five_def_mean"] = five_def_paired_summary(sub_em, obs_em, damip_models, DEFNS, n_boot=10000)

    results["damip_attribution"] = damip_summary

    print("\nKEY DAMIP ATTRIBUTION TABLE (1950-1984 vs 1985-2019, Equal-Model Weighted, with ALL-NAT 95% CI):")
    for mode in ["rel_sst", "lin_detrend", "quad_detrend", "run30_clim", "raw_1951_1980"]:
        print(f"  Mode = {mode}:")
        for defn in DEFNS:
            r = damip_summary["damip_35v35"][mode][defn]
            ci_m = r["forced_all_minus_nat_stats"]["ci95_model_boot"]
            ci_t = r["forced_all_minus_nat_stats"]["ci95_t"]
            print(f"    {defn:18s} | Obs={r['obs_mean_d_fcp']:+.3f} | ALL={r['experiments']['ALL']['d_fcp']['eq_mean']:+.3f} NAT={r['experiments']['hist-nat']['d_fcp']['eq_mean']:+.3f} | ALL-NAT={r['forced_all_minus_nat']:+.3f} boot95=[{ci_m[0]:+.3f},{ci_m[1]:+.3f}] t95=[{ci_t[0]:+.3f},{ci_t[1]:+.3f}]")
        r5 = damip_summary["damip_35v35"][mode]["five_def_mean"]
        c5 = r5["forced_all_minus_nat"]
        print(f"    {'5-DEF MEAN':18s} | Obs={r5['obs_mean_d_fcp']:+.3f} | ALL={r5['experiments']['ALL']['eq_mean']:+.3f} NAT={r5['experiments']['hist-nat']['eq_mean']:+.3f} | ALL-NAT={c5['eq_mean']:+.3f} boot95=[{c5['ci95_model_boot'][0]:+.3f},{c5['ci95_model_boot'][1]:+.3f}] t95=[{c5['ci95_t'][0]:+.3f},{c5['ci95_t'][1]:+.3f}] fixed95=[{c5['ci95_fixed_models'][0]:+.3f},{c5['ci95_fixed_models'][1]:+.3f}]")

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
            c12 = paired_contrast_stats(sub12[sub12["exp"] == "ALL"], sub12[sub12["exp"] == "hist-nat"], "d_fcp", damip_models_2013, n_boot=5000)
            damip12_check[mode][defn] = {
                "n_models": a12["n_models"],
                "ALL": a12["eq_mean"], "NAT": n12["eq_mean"], "GHG": g12["eq_mean"], "AER": ae12["eq_mean"],
                "ALL_minus_NAT": float(a12["eq_mean"] - n12["eq_mean"]),
                "ALL_minus_NAT_stats": c12,
            }
        sub12_em = cmip_m_df[(cmip_m_df["epoch"] == "damip12_32v32") & (cmip_m_df["mode"] == mode)]
        obs12_dummy = obs_mat_df[(obs_mat_df["epoch"] == "damip_35v35") & (obs_mat_df["mode"] == mode)]
        damip12_check[mode]["five_def_mean"] = five_def_paired_summary(sub12_em, obs12_dummy, damip_models_2013, DEFNS, n_boot=5000)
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
        grad_damip[gcol]["ALL_minus_NAT"] = paired_contrast_stats(
            real_df[real_df["exp"] == "ALL"], real_df[real_df["exp"] == "hist-nat"], gcol, damip_models, n_boot=10000
        )
        grad_damip[gcol]["GHG_minus_NAT"] = paired_contrast_stats(
            real_df[real_df["exp"] == "hist-GHG"], real_df[real_df["exp"] == "hist-nat"], gcol, damip_models, n_boot=5000
        )
        grad_damip[gcol]["AER_minus_NAT"] = paired_contrast_stats(
            real_df[real_df["exp"] == "hist-aer"], real_df[real_df["exp"] == "hist-nat"], gcol, damip_models, n_boot=5000
        )
    results["zonal_gradient_paradox"] = grad_damip
    print(f"Zonal Gradient Change (1985-2019 minus 1950-1984):")
    gw_an = grad_damip['d_grad_we']['ALL_minus_NAT']
    print(f"  Grad_WE (120-170E minus 170W-80W): Obs={obs_dgrad_we_mean:+.3f}C | ALL={grad_damip['d_grad_we']['ALL']['eq_mean']:+.3f}C (p_obs={grad_damip['d_grad_we']['ALL']['p_exceed_obs']:.3f}) | NAT={grad_damip['d_grad_we']['hist-nat']['eq_mean']:+.3f}C | ALL-NAT={gw_an['eq_mean']:+.3f}C boot95=[{gw_an['ci95_model_boot'][0]:+.3f},{gw_an['ci95_model_boot'][1]:+.3f}] | GHG={grad_damip['d_grad_we']['hist-GHG']['eq_mean']:+.3f}C | AER={grad_damip['d_grad_we']['hist-aer']['eq_mean']:+.3f}C")
    print(f"  Grad_Gan (135-165E minus 175-145W): Obs={obs_dgrad_gan_mean:+.3f}C | ALL={grad_damip['d_grad_gan']['ALL']['eq_mean']:+.3f}C (p_obs={grad_damip['d_grad_gan']['ALL']['p_exceed_obs']:.3f}) | GHG={grad_damip['d_grad_gan']['hist-GHG']['eq_mean']:+.3f}C | AER={grad_damip['d_grad_gan']['hist-aer']['eq_mean']:+.3f}C | NAT={grad_damip['d_grad_gan']['hist-nat']['eq_mean']:+.3f}C")

    # 4B. Within-ensemble dynamical coupling beta = d(Delta f_CP) / d(Delta Grad) across ALL realizations (exact FE df=N-G-1 & model-clustered CR1 SE!)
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
        clusters = sorted(sub_df[cluster_col].unique())
        M = len(clusters)
        meat = 0.0
        cl_sxx, cl_sxy = [], []
        for cl in clusters:
            idx = (sub_df[cluster_col].values == cl)
            xc, yc = x[idx], y[idx]
            s_c = float(np.dot(xc, resid[idx]))
            meat += s_c * s_c
            cl_sxx.append(float(np.dot(xc, xc)))
            cl_sxy.append(float(np.dot(xc, yc)))
        bread = 1.0 / float(np.dot(x, x))
        cr1_scale = (M / max(M - 1, 1)) * ((N - 1) / df_fe)
        se_cl = float(np.sqrt(cr1_scale * (bread ** 2) * meat))
        p_cl = float(2.0 * stats.t.sf(abs(beta / max(se_cl, 1e-12)), df=max(M - 1, 1)))
        return {
            "slope": beta, "se_fe": se_fe, "p_fe": p_fe, "r": r_val,
            "df_fe": int(df_fe), "n_groups": int(G), "se_cluster": se_cl, "p_cluster": p_cl,
            "n_clusters": int(M), "cl_sxx": np.array(cl_sxx), "cl_sxy": np.array(cl_sxy),
        }

    # Per-model ALL-NAT zonal gradient contrasts (same model order as damip_models)
    per_mod_dgrad_we = np.array([grad_damip["d_grad_we"]["ALL_minus_NAT"]["per_model_diff"][m] for m in sorted(damip_models)], dtype=np.float64)
    obs_grad_we_ds_vals = np.array([obs_grad[ds]["d_grad_we"] for ds in OBS_DS], dtype=np.float64)

    def linear_gradient_adjustment_calc(per_mod_dfcp, per_mod_dgrad, sl_info, obs_dfcp_val, obs_grad_mean, obs_grad_ds_arr, n_boot=10000):
        """
        Compute conditional linear gradient-adjusted forced shift under the assumption that
        100% of observed zonal SST gradient strengthening is externally forced:
            d_fCP_adj = (ALL - NAT)_fCP + beta_WE * (Delta G_obs - (ALL - NAT)_Grad)
        Propagates joint uncertainty in (ALL - NAT)_fCP, (ALL - NAT)_Grad (paired model-cluster
        bootstrap), and beta_WE (model-cluster bootstrap over M=13 models), reporting both
        fixed 4-dataset-mean obs gradient and including obs-dataset spread.
        """
        K = len(per_mod_dfcp)
        M = len(sl_info["cl_sxx"])
        f_an = float(np.mean(per_mod_dfcp))
        g_an = float(np.mean(per_mod_dgrad))
        beta = float(sl_info["slope"])
        grad_gap = obs_grad_mean - g_an
        adj_pt = f_an + beta * grad_gap

        m_idx = RNG.integers(0, K, size=(n_boot, K))
        f_an_b = per_mod_dfcp[m_idx].mean(axis=1)
        g_an_b = per_mod_dgrad[m_idx].mean(axis=1)
        c_idx = RNG.integers(0, M, size=(n_boot, M))
        beta_b = sl_info["cl_sxy"][c_idx].sum(axis=1) / np.maximum(sl_info["cl_sxx"][c_idx].sum(axis=1), 1e-12)
        adj_b = f_an_b + beta_b * (obs_grad_mean - g_an_b)

        # Also incorporate observational gradient spread across the 4 SST products
        o_idx = RNG.integers(0, len(obs_grad_ds_arr), size=(n_boot, len(obs_grad_ds_arr)))
        obs_g_b = obs_grad_ds_arr[o_idx].mean(axis=1)
        adj_b_obs = f_an_b + beta_b * (obs_g_b - g_an_b)

        # Range across the 4 individual observational SST products' gradient values (holding point model estimates fixed)
        adj_by_obs_g = [float(f_an + beta * (og - g_an)) for og in obs_grad_ds_arr]

        frac_pt = float(adj_pt / obs_dfcp_val) if abs(obs_dfcp_val) > 1e-4 else None
        frac_ci = [float(np.percentile(adj_b, 2.5) / obs_dfcp_val), float(np.percentile(adj_b, 97.5) / obs_dfcp_val)] if abs(obs_dfcp_val) > 1e-4 else None
        frac_ci_obs = [float(np.percentile(adj_b_obs, 2.5) / obs_dfcp_val), float(np.percentile(adj_b_obs, 97.5) / obs_dfcp_val)] if abs(obs_dfcp_val) > 1e-4 else None
        return {
            "all_minus_nat_d_fcp": f_an,
            "all_minus_nat_d_grad_we": g_an,
            "obs_minus_model_d_grad_we": float(grad_gap),
            "beta_times_obs_grad_only": float(beta * obs_grad_mean),
            "beta_times_grad_discrepancy": float(beta * grad_gap),
            "linear_adjusted_d_fcp": float(adj_pt),
            "linear_adjusted_ci95": [float(np.percentile(adj_b, 2.5)), float(np.percentile(adj_b, 97.5))],
            "linear_adjusted_ci95_with_obs_grad_spread": [float(np.percentile(adj_b_obs, 2.5)), float(np.percentile(adj_b_obs, 97.5))],
            "linear_adjusted_range_across_4obs_grad": [float(min(adj_by_obs_g)), float(max(adj_by_obs_g))],
            "obs_mean_d_fcp": float(obs_dfcp_val),
            "linear_adjusted_frac_of_obs": frac_pt,
            "linear_adjusted_frac_of_obs_ci95": frac_ci,
            "linear_adjusted_frac_of_obs_ci95_with_obs_grad_spread": frac_ci_obs,
        }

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

            d_an_stats = damip_summary["damip_35v35"][mode][defn]["forced_all_minus_nat_stats"]
            per_mod_f = np.array([d_an_stats["per_model_diff"][m] for m in sorted(damip_models)], dtype=np.float64)
            obs_f_val = damip_summary["damip_35v35"][mode][defn]["obs_mean_d_fcp"]
            lin_adj = linear_gradient_adjustment_calc(
                per_mod_f, per_mod_dgrad_we, sl_we, obs_f_val, obs_dgrad_we_mean, obs_grad_we_ds_vals, n_boot=10000
            )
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
                "linear_gradient_adjustment": lin_adj,
            }

        # Also compute 5-definition mean within-ensemble coupling & linear gradient adjustment
        sub_m = cmip_m_df[(cmip_m_df["epoch"] == "damip_35v35") & (cmip_m_df["mode"] == mode) &
                          (cmip_m_df["defn"].isin(DEFNS))]
        piv_m = sub_m.pivot_table(index=["model", "exp", "member_id"], columns="defn", values="d_fcp", aggfunc="mean")
        piv_m["d_fcp"] = piv_m[DEFNS].mean(axis=1)
        g_meta = sub_m.groupby(["model", "exp", "member_id"])[["d_grad_we", "d_grad_gan", "d_amv"]].first()
        sub5 = piv_m[["d_fcp"]].join(g_meta).reset_index().dropna(subset=["d_fcp", "d_grad_we"]).copy()
        for col in ["d_fcp", "d_grad_we", "d_amv"]:
            sub5[col + "_dm"] = sub5[col] - sub5.groupby(["model", "exp"])[col].transform("mean")
        sl5_we = fe_ols_and_cluster(sub5, "d_grad_we_dm", "d_fcp_dm")
        sl5_amv = fe_ols_and_cluster(sub5, "d_amv_dm", "d_fcp_dm")
        d5_an = damip_summary["damip_35v35"][mode]["five_def_mean"]["forced_all_minus_nat"]
        per_mod_f5 = np.array([d5_an["per_model_diff"][m] for m in sorted(damip_models)], dtype=np.float64)
        obs_f5 = damip_summary["damip_35v35"][mode]["five_def_mean"]["obs_mean_d_fcp"]
        lin_adj5 = linear_gradient_adjustment_calc(
            per_mod_f5, per_mod_dgrad_we, sl5_we, obs_f5, obs_dgrad_we_mean, obs_grad_we_ds_vals, n_boot=10000
        )
        coupling[mode]["five_def_mean"] = {
            "n_realizations": int(len(sub5)),
            "n_groups": sl5_we["n_groups"],
            "df_fe": sl5_we["df_fe"],
            "beta_we_per_C": sl5_we["slope"], "se_we_fe": sl5_we["se_fe"], "se_we_cluster": sl5_we["se_cluster"],
            "r_we": sl5_we["r"], "p_we_fe": sl5_we["p_fe"], "p_we_cluster": sl5_we["p_cluster"],
            "beta_amv_per_C": sl5_amv["slope"], "se_amv_fe": sl5_amv["se_fe"], "r_amv": sl5_amv["r"], "p_amv_fe": sl5_amv["p_fe"],
            "linear_gradient_adjustment": lin_adj5,
        }
    results["within_ensemble_gradient_coupling"] = coupling
    print("\nWithin-Ensemble Dynamical Coupling & Linear Gradient Adjustment (rel_sst, N=445):")
    for defn in DEFNS + ["five_def_mean"]:
        c = coupling["rel_sst"][defn]
        la = c["linear_gradient_adjustment"]
        ci = la["linear_adjusted_ci95"]
        f_s = f"{la['linear_adjusted_frac_of_obs']*100:.0f}%" if la["linear_adjusted_frac_of_obs"] is not None else "NA"
        print(f"  {defn:18s}: beta_WE={c['beta_we_per_C']:+.3f} (cl_SE={c['se_we_cluster']:.3f}, p_cl={c['p_we_cluster']:.2e}) | ALL-NAT={la['all_minus_nat_d_fcp']:+.3f} + beta*(obs-mod)={la['beta_times_grad_discrepancy']:+.3f} => adj={la['linear_adjusted_d_fcp']:+.3f} [{ci[0]:+.3f},{ci[1]:+.3f}] ({f_s} of obs {la['obs_mean_d_fcp']:+.3f})")

    # Also save cross-regime beta_WE transferability check (piControl, per-experiment within-ensemble, and cross-model forced slopes)
    beta_transfer = {"by_experiment_rel_sst": {}, "cross_model_forced_rel_sst": {}}
    sub_all_rel = cmip_m_df[(cmip_m_df["epoch"] == "damip_35v35") & (cmip_m_df["mode"] == "rel_sst") &
                            (cmip_m_df["defn"].isin(DEFNS))]
    piv_tr = sub_all_rel.pivot_table(index=["model", "exp", "member_id"], columns="defn", values="d_fcp", aggfunc="mean")
    piv_tr["five_def_mean"] = piv_tr[DEFNS].mean(axis=1)
    g_tr = sub_all_rel.groupby(["model", "exp", "member_id"])[["d_grad_we"]].first()
    tr_df = piv_tr.join(g_tr).reset_index().dropna(subset=["d_grad_we", "five_def_mean"])
    for exp_lbl in ["hist-nat", "ALL", "hist-GHG", "hist-aer"]:
        se_df = tr_df[tr_df["exp"] == exp_lbl].copy()
        se_df["g_dm"] = se_df["d_grad_we"] - se_df.groupby("model")["d_grad_we"].transform("mean")
        se_df["f_dm"] = se_df["five_def_mean"] - se_df.groupby("model")["five_def_mean"].transform("mean")
        sl_e = fe_ols_and_cluster(se_df, "g_dm", "f_dm", grp_cols=("model",))
        beta_transfer["by_experiment_rel_sst"][exp_lbl] = {
            "n": int(len(se_df)), "beta_we_5def": sl_e["slope"], "se_fe": sl_e["se_fe"], "p_fe": sl_e["p_fe"],
        }
    # Cross-model forced slopes across the 10 matched DAMIP models (ALL-NAT and AER-GHG)
    tr10 = tr_df[tr_df["model"].isin(damip_models)]
    for cname, e_hi, e_lo in [("ALL_minus_NAT", "ALL", "hist-nat"), ("AER_minus_GHG", "hist-aer", "hist-GHG")]:
        m_hi = tr10[tr10["exp"] == e_hi].groupby("model")[DEFNS + ["five_def_mean", "d_grad_we"]].mean()
        m_lo = tr10[tr10["exp"] == e_lo].groupby("model")[DEFNS + ["five_def_mean", "d_grad_we"]].mean()
        dm = m_hi - m_lo
        beta_transfer["cross_model_forced_rel_sst"][cname] = {}
        for col in DEFNS + ["five_def_mean"]:
            lr = stats.linregress(dm["d_grad_we"], dm[col])
            pred_obs = float(lr.intercept + lr.slope * obs_dgrad_we_mean) if cname == "ALL_minus_NAT" else None
            beta_transfer["cross_model_forced_rel_sst"][cname][col] = {
                "slope": float(lr.slope), "se": float(lr.stderr), "r": float(lr.rvalue), "p": float(lr.pvalue),
                "intercept": float(lr.intercept), "pred_at_obs_grad": pred_obs,
            }
    results["beta_we_transferability_check"] = beta_transfer
    print("\nCross-Regime beta_WE Transferability Check (rel_sst 5-def mean):")
    for e_lbl, ev in beta_transfer["by_experiment_rel_sst"].items():
        print(f"  Within {e_lbl:9s} (N={ev['n']:3d}): beta_WE={ev['beta_we_5def']:+.3f} +/- {ev['se_fe']:.3f} (p={ev['p_fe']:.2e})")
    for cname in ["ALL_minus_NAT", "AER_minus_GHG"]:
        cv = beta_transfer["cross_model_forced_rel_sst"][cname]["five_def_mean"]
        print(f"  Cross-model forced {cname:13s} (10 models): slope={cv['slope']:+.3f} +/- {cv['se']:.3f} (r={cv['r']:+.2f}, p={cv['p']:.3f})" + (f", pred@obs={cv['pred_at_obs_grad']:+.3f}" if cv["pred_at_obs_grad"] is not None else ""))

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
    per_model_leak = {}
    for mod, mg in gan_df.groupby("model"):
        lr_m = stats.linregress(mg["true_iv_gan"], mg["err_ex_gan"])
        per_model_leak[mod] = {
            "n": int(len(mg)), "true_ex_gan_C": float(mg["true_ex_gan"].iloc[0]),
            "leakage_slope": float(lr_m.slope), "leakage_se": float(lr_m.stderr), "r": float(lr_m.rvalue),
        }
    gan_audit_summary = {
        "obs_reproduction": obs_gan_rep,
        "n_models_audited": int(gan_df["model"].nunique()),
        "models_audited": sorted(gan_df["model"].unique().tolist()),
        "per_model_true_ex_gan_C": {m: float(g["true_ex_gan"].iloc[0]) for m, g in gan_df.groupby("model")},
        "per_model_leakage_gan": per_model_leak,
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
            "n_total": int(len(gan_df)),
            "obs_mean_tot_gan_C": float(obs_gan_tot_mean),
            "threshold_C": float(0.5 * obs_gan_tot_mean),
            "n_exceed_full_obs": int(np.sum(gan_df["tot_gan"] >= obs_gan_tot_mean)),
            "max_tot_gan_C": float(gan_df["tot_gan"].max()),
            "max_tot_gan_run": {
                "model": str(gan_df.loc[gan_df["tot_gan"].idxmax(), "model"]),
                "member_id": str(gan_df.loc[gan_df["tot_gan"].idxmax(), "member_id"]),
                "tot_gan": float(gan_df.loc[gan_df["tot_gan"].idxmax(), "tot_gan"]),
                "true_ex_gan": float(gan_df.loc[gan_df["tot_gan"].idxmax(), "true_ex_gan"]),
                "gan_ex_hat": float(gan_df.loc[gan_df["tot_gan"].idxmax(), "gan_ex_hat"]),
            },
            "runs": [
                {
                    "model": str(rw["model"]), "member_id": str(rw["member_id"]),
                    "tot_gan": float(rw["tot_gan"]), "true_ex_gan": float(rw["true_ex_gan"]),
                    "gan_ex_hat": float(rw["gan_ex_hat"]),
                }
                for _, rw in obs_like_strong.iterrows()
            ],
            "mean_true_ex_gan_C": float(obs_like_strong["true_ex_gan"].mean()) if len(obs_like_strong) else None,
            "mean_gan_ex_hat_C": float(obs_like_strong["gan_ex_hat"].mean()) if len(obs_like_strong) else None,
            "frac_gan_ex_gt_0": float(np.mean(obs_like_strong["gan_ex_hat"] > 0)) if len(obs_like_strong) else None,
        },
    }
    results["gan_2023_synthetic_audit"] = gan_audit_summary
    t15 = gan_audit_summary["top15pct_strengthening_realizations"]
    nt15 = gan_audit_summary["neg_truth_models_top15pct"]
    hobs = gan_audit_summary["obs_like_half_obs_threshold"]
    print(f"Gan et al. Synthetic Audit (N={len(gan_df)} realizations across {gan_df['model'].nunique()} models):")
    print(f"  Internal-to-forced leakage slope (Grad_Gan): {leak_gan.slope*100:.1f}% +/- {leak_gan.stderr*100:.1f}% (LOO: {leak_gan_loo.slope*100:.1f}% +/- {leak_gan_loo.stderr*100:.1f}%; r={leak_gan.rvalue:.3f}, p={leak_gan.pvalue:.2e})")
    print(f"  Realizations reaching >= 0.5x obs ({hobs['threshold_C']:+.3f}C): {hobs['n']}/{hobs['n_total']} (max run = {hobs['max_tot_gan_C']:+.3f}C; >= 1.0x obs = {hobs['n_exceed_full_obs']}/{hobs['n_total']})")
    print(f"  In top-15% strengthening (N={t15['n']}, mean tot={t15['mean_tot_gan_C']:+.3f}C): EX_hat>0 in {t15['n_gan_ex_gt_0']}/{t15['n']} ({t15['frac_gan_ex_gt_0']*100:.1f}%); strict false-positive sign flips: {t15['n_strict_false_positive']}/{t15['n']} ({t15['frac_false_positive_of_all_top15']*100:.1f}%) overall, {t15['n_strict_false_positive']}/{t15['n_neg_truth_in_top15']} ({t15['frac_false_positive_among_neg_truth_in_top15']*100:.1f}%) among neg-truth models (and {nt15['n_false_positive']}/{nt15['n']} = {nt15['frac_false_positive']*100:.1f}% in top-15% of neg-truth models alone)")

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

    # 5B2. Explicit Ocean-Masking vs Model-Removal Decomposition for the 3 formerly unmasked DAMIP models
    #      (BCC-CSM2-MR, CNRM-CM6-1, FGOALS-g3)
    formerly_unmasked = ["BCC-CSM2-MR", "CNRM-CM6-1", "FGOALS-g3"]
    subset7_models = [m for m in damip_models if m not in formerly_unmasked]
    mask_decomp = {
        "formerly_unmasked_models": formerly_unmasked,
        "subset7_models": subset7_models,
        "all10_sftlf_urls": {m: manifest["models"][m].get("sftlf_url") for m in sorted(damip_models)},
    }
    unm_csv = os.path.join(DATA_DIR, "cmip6_unmasked_3damip.csv.gz")
    unm_eof_path = os.path.join(DATA_DIR, "cmip6_unmasked_3damip_eofs.npz")
    unm_m_df = None
    if os.path.exists(unm_csv) and os.path.exists(unm_eof_path):
        unm_raw = pd.read_csv(unm_csv)
        unm_eof_npz = np.load(unm_eof_path)
        unm_raw = attach_cmip_trop_rel_ec(unm_raw, unm_eof_npz)
        unm_rows = []
        trop_warming_cmp = {}
        for (mod, exp, mid), g in unm_raw.groupby(["model", "experiment", "member_id"], sort=False):
            if exp == "piControl":
                continue
            exp_grp = "ALL" if exp == "historical+ssp245" else exp
            if exp_grp not in ("ALL", "hist-nat", "hist-GHG", "hist-aer"):
                continue
            wdf = build_winter_series(g, "DJF")
            if int(wdf["ey"].min()) > 1950 or int(wdf["ey"].max()) < 2019:
                continue
            w50 = wdf[(wdf["ey"] >= 1950) & (wdf["ey"] <= 2019)]
            m1 = w50["ey"] <= 1984; m2 = w50["ey"] >= 1985
            if exp_grp == "ALL":
                dt_unm = float(w50.loc[m2, "trop_sst"].mean() - w50.loc[m1, "trop_sst"].mean())
                w_mk = cmip_win[(mod, exp, mid)]
                wm50 = w_mk[(w_mk["ey"] >= 1950) & (w_mk["ey"] <= 2019)]
                dt_mk = float(wm50.loc[wm50["ey"] >= 1985, "trop_sst"].mean() - wm50.loc[wm50["ey"] <= 1984, "trop_sst"].mean())
                trop_warming_cmp.setdefault(mod, []).append((dt_unm, dt_mk))
            for mode in ["rel_sst", "lin_detrend"]:
                an = detrend_winter(wdf, mode=mode, y_start=1950, y_end=2019)
                if an is None:
                    continue
                for defn in DEFNS:
                    labs, cont = classify_events(an, defn=defn)
                    m = epoch_shift_metrics(an["ey"].values, labs, cont, (1950, 1984), (1985, 2019))
                    unm_rows.append({"model": mod, "exp": exp_grp, "member_id": mid, "mode": mode, "defn": defn, **m})
        unm_m_df = pd.DataFrame(unm_rows)
        mask_decomp["trop_sst_warming_ALL_1985_2019_vs_1950_1984"] = {
            m: {
                "unmasked_land_plus_ocean_C": float(np.mean([x[0] for x in vals])),
                "masked_ocean_only_C": float(np.mean([x[1] for x in vals])),
                "diff_masked_minus_unmasked_C": float(np.mean([x[1] - x[0] for x in vals])),
            }
            for m, vals in sorted(trop_warming_cmp.items())
        }

    for mode in ["rel_sst", "lin_detrend"]:
        mask_decomp[mode] = {"by_defn": {}, "per_formerly_unmasked_model": {}}
        all10_mk_5 = []; all10_unm_5 = []; sub7_5 = []
        for defn in DEFNS:
            sub_mk = cmip_m_df[(cmip_m_df["epoch"] == "damip_35v35") & (cmip_m_df["mode"] == mode) &
                               (cmip_m_df["defn"] == defn) & (cmip_m_df["model"].isin(damip_models))]
            per_mk = {}
            for m in damip_models:
                am = float(sub_mk[(sub_mk["model"] == m) & (sub_mk["exp"] == "ALL")]["d_fcp"].mean())
                nm = float(sub_mk[(sub_mk["model"] == m) & (sub_mk["exp"] == "hist-nat")]["d_fcp"].mean())
                per_mk[m] = am - nm
            v_all10_mk = float(np.mean([per_mk[m] for m in damip_models]))
            v_sub7 = float(np.mean([per_mk[m] for m in subset7_models]))
            all10_mk_5.append(v_all10_mk); sub7_5.append(v_sub7)

            v_all10_unm = None; pure_mask = None; mod_rem = float(v_sub7 - v_all10_mk)
            if unm_m_df is not None:
                per_unm = dict(per_mk)
                sub_u = unm_m_df[(unm_m_df["mode"] == mode) & (unm_m_df["defn"] == defn)]
                for m in formerly_unmasked:
                    au = float(sub_u[(sub_u["model"] == m) & (sub_u["exp"] == "ALL")]["d_fcp"].mean())
                    nu = float(sub_u[(sub_u["model"] == m) & (sub_u["exp"] == "hist-nat")]["d_fcp"].mean())
                    per_unm[m] = au - nu
                    mask_decomp[mode]["per_formerly_unmasked_model"].setdefault(m, {})[defn] = {
                        "unmasked_ALL_minus_NAT": float(au - nu),
                        "masked_ALL_minus_NAT": float(per_mk[m]),
                        "masking_diff": float(per_mk[m] - (au - nu)),
                    }
                v_all10_unm = float(np.mean([per_unm[m] for m in damip_models]))
                pure_mask = float(v_all10_mk - v_all10_unm)
                all10_unm_5.append(v_all10_unm)
            mask_decomp[mode]["by_defn"][defn] = {
                "all10_unmasked_ALL_minus_NAT": v_all10_unm,
                "all10_masked_ALL_minus_NAT": v_all10_mk,
                "subset7_ALL_minus_NAT": v_sub7,
                "pure_masking_effect": pure_mask,
                "model_removal_effect": mod_rem,
            }
        # 5-definition means
        m_all10_mk = float(np.mean(all10_mk_5))
        m_sub7 = float(np.mean(sub7_5))
        m_all10_unm = float(np.mean(all10_unm_5)) if all10_unm_5 else None
        mask_decomp[mode]["five_def_mean"] = {
            "all10_unmasked_ALL_minus_NAT": m_all10_unm,
            "all10_masked_ALL_minus_NAT": m_all10_mk,
            "subset7_ALL_minus_NAT": m_sub7,
            "pure_masking_effect": float(m_all10_mk - m_all10_unm) if m_all10_unm is not None else None,
            "model_removal_effect": float(m_sub7 - m_all10_mk),
        }
        if unm_m_df is not None:
            for m in formerly_unmasked:
                md = mask_decomp[mode]["per_formerly_unmasked_model"][m]
                md["five_def_mean"] = {
                    "unmasked_ALL_minus_NAT": float(np.mean([md[d]["unmasked_ALL_minus_NAT"] for d in DEFNS])),
                    "masked_ALL_minus_NAT": float(np.mean([md[d]["masked_ALL_minus_NAT"] for d in DEFNS])),
                    "masking_diff": float(np.mean([md[d]["masking_diff"] for d in DEFNS])),
                }
    results["sftlf_masking_vs_removal_decomposition"] = mask_decomp
    md5 = mask_decomp["rel_sst"]["five_def_mean"]
    print(f"Ocean-Masking vs Model-Removal Decomposition (rel_sst 5-def mean ALL-NAT): 10-mod unmasked={md5['all10_unmasked_ALL_minus_NAT']} -> 10-mod masked={md5['all10_masked_ALL_minus_NAT']:+.4f} (masking={md5['pure_masking_effect']}) -> 7-mod subset={md5['subset7_ALL_minus_NAT']:+.4f} (model removal={md5['model_removal_effect']:+.4f})")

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

    # --- Figure 2: Direct CMIP6 DAMIP Attribution (ALL - NAT with 95% CI, plus ALL/NAT/GHG/AER) ---
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.0), dpi=160)
    x = np.arange(len(DEFNS) + 1)
    x_labels = DEF_LABELS + ["5-Def\nMean"]
    w = 0.16
    # Plot ALL, hist-nat, ALL-NAT (paired 95% model-cluster bootstrap CI), hist-GHG, hist-aer
    def get_exp_vals(eg):
        ms, lo, hi = [], [], []
        for d in DEFNS:
            st = damip_summary["damip_35v35"]["rel_sst"][d]["experiments"][eg]["d_fcp"]
            ms.append(st["eq_mean"]); lo.append(st["eq_mean"] - st["ci95_hier"][0]); hi.append(st["ci95_hier"][1] - st["eq_mean"])
        st5 = damip_summary["damip_35v35"]["rel_sst"]["five_def_mean"]["experiments"][eg]
        ms.append(st5["eq_mean"]); lo.append(st5["eq_mean"] - st5["ci95_hier"][0]); hi.append(st5["ci95_hier"][1] - st5["eq_mean"])
        return ms, lo, hi
    exps = [("ALL", "#d62728"), ("hist-nat", "#1f77b4"), ("hist-GHG", "#ff7f0e"), ("hist-aer", "#2ca02c")]
    offsets = [-1.8, -0.9, 0.9, 1.8]
    for off, (eg, col) in zip(offsets, exps):
        means, lo, hi = get_exp_vals(eg)
        axes[0].bar(x + off * w, means, width=w, color=col, alpha=0.80, label=eg, yerr=[lo, hi], capsize=2.0, error_kw={"lw": 0.8})
    # Central highlighted bar: paired ALL - NAT with model-cluster bootstrap 95% CI
    an_m, an_lo, an_hi = [], [], []
    for d in DEFNS:
        st = damip_summary["damip_35v35"]["rel_sst"][d]["forced_all_minus_nat_stats"]
        an_m.append(st["eq_mean"]); an_lo.append(st["eq_mean"] - st["ci95_model_boot"][0]); an_hi.append(st["ci95_model_boot"][1] - st["eq_mean"])
    st5 = damip_summary["damip_35v35"]["rel_sst"]["five_def_mean"]["forced_all_minus_nat"]
    an_m.append(st5["eq_mean"]); an_lo.append(st5["eq_mean"] - st5["ci95_model_boot"][0]); an_hi.append(st5["ci95_model_boot"][1] - st5["eq_mean"])
    axes[0].bar(x, an_m, width=w * 1.15, color="#6a3d9a", edgecolor="k", lw=0.8, alpha=0.92, label="ALL $-$ NAT (95% CI)", yerr=[an_lo, an_hi], capsize=2.8, error_kw={"lw": 1.2, "ecolor": "k"}, zorder=4)

    obs_m = [damip_summary["damip_35v35"]["rel_sst"][d]["obs_mean_d_fcp"] for d in DEFNS] + [damip_summary["damip_35v35"]["rel_sst"]["five_def_mean"]["obs_mean_d_fcp"]]
    obs_lo = [obs_m[i] - damip_summary["damip_35v35"]["rel_sst"][d]["obs_range_d_fcp"][0] for i, d in enumerate(DEFNS)] + [0.0]
    obs_hi = [damip_summary["damip_35v35"]["rel_sst"][d]["obs_range_d_fcp"][1] - obs_m[i] for i, d in enumerate(DEFNS)] + [0.0]
    axes[0].errorbar(x[:5], obs_m[:5], yerr=[obs_lo[:5], obs_hi[:5]], fmt="kD", ms=6, capsize=3, lw=1.4, label="Obs (4-ds mean & range)", zorder=6)
    axes[0].plot(x[5], obs_m[5], "kD", ms=6.5, zorder=6)
    axes[0].axvline(4.5, color="gray", lw=0.8, ls="--")
    axes[0].axhline(0, color="k", lw=0.8, ls=":")
    axes[0].set_xticks(x); axes[0].set_xticklabels(x_labels, fontsize=8.5)
    axes[0].set_ylabel("$\\Delta f_{\\mathrm{CP}}$ (1985–2019 minus 1950–1984)")
    axes[0].set_title("(a) CMIP6 DAMIP Forced (ALL $-$ NAT) vs Obs $\\Delta f_{\\mathrm{CP}}$ (Rel-SST)", fontsize=9.8)
    axes[0].legend(fontsize=7.0, loc="upper right", ncol=2)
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

    # (c) Gan et al. (2023) CMIP6 Synthetic Audit: True Internal Gradient vs Error in Gan EX_hat
    hobs = gan_audit_summary["obs_like_half_obs_threshold"]
    axes[2].scatter(gan_df["true_iv_gan"], gan_df["err_ex_gan"], s=20, alpha=0.55, color="#9467bd",
                    label=f"CMIP6 ALL runs (N={len(gan_df)}; {hobs['n']}/{hobs['n_total']} $\\geq$ 0.5$\\times$ obs)")
    xg = np.linspace(gan_df["true_iv_gan"].min(), gan_df["true_iv_gan"].max(), 50)
    lk = gan_audit_summary["internal_to_forced_leakage_slope_gan"]
    axes[2].plot(xg, lk * xg, "crimson", lw=2.0, label=f"Leakage slope = {lk*100:.1f}% (r={gan_audit_summary['internal_to_forced_leakage_r_gan']:.2f})")
    axes[2].axhline(0, color="k", lw=0.9, ls="--", label="Zero-leakage reference (0%)")
    axes[2].set_xlabel("Model Internal Gradient $\\Delta G_{\\mathrm{IV}}^{\\mathrm{true}}$ (°C, 1981–2017)")
    axes[2].set_ylabel("GMSST Estimator Error $\\widehat{\\Delta G}_{\\mathrm{EX}}^{\\mathrm{Gan}} - \\Delta G_{\\mathrm{EX}}^{\\mathrm{true}}$ (°C)")
    axes[2].set_title("(c) CMIP6 Synthetic Audit of GMSST Regression", fontsize=9.5)
    axes[2].legend(fontsize=7.2)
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
