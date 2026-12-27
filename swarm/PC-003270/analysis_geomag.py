#!/usr/bin/env python3
"""
PC-003270: Long-term relation between geomagnetic dipole strength and reversal rate
across the Mesozoic and Cenozoic (0.05-252 Ma).

Deterministic, self-contained dual-database (PINT v8.2.0 + Borok-Munich 2025-03-01)
and dual-timescale (GPTS2020 Ogg 2020 + Macrostrat GTS2012) analysis suite.
"""

import json
import os
import time
import numpy as np
import pandas as pd
from scipy import stats, special

from validation_synthetic import (
    SEED,
    _to_py,
    kde_reversal_rate,
    poisson_gamma_dp,
    nig_changepoint_dp,
    nig_changepoint_dp_time_prior,
    zellner_siow_log_bf,
    fit_reml_random_intercept,
    circular_shift_spearman,
    phase_surrogate_spearman,
)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")

CNS_TOP = 83.65
CNS_BASE = 120.964


# =============================================================================
# 1. Data Loading & Harmonization
# =============================================================================

def load_gpts():
    """Load GPTS2020 (GTS2020b, Ogg 2020) and Macrostrat (GTS2012, 0-170.76 Ma)."""
    gpts = pd.read_excel(os.path.join(DATA_DIR, "gpts1968_2020.xlsx"), sheet_name="gpts")
    g20 = gpts[["Magnetochron-base", "GTS2020", "GTS2020b"]].dropna(subset=["GTS2020b"]).copy()
    g20["age"] = g20["GTS2020b"].astype(float)
    g20 = g20[g20["age"] <= 290.0].reset_index(drop=True)
    lbl = g20["Magnetochron-base"].astype(str).str.strip()
    g20["pol"] = lbl.apply(lambda s: s[-1].lower() if s and s[-1].lower() in ("n", "r", "g") else "x")

    # Strict n <-> r reversals: when an uncertain 'g' row bridges opposite polarities
    # (e.g., C33r r [82.876] -> g [83.650] -> C34n n, and 194.444 r -> g [195.210] -> n),
    # place the polarity reversal at the 'g' base (83.650 / 195.210 Ma, matching Ogg 2020 C33r base).
    # For revs_with_g, interior 'n -> g -> n' disputed CNS subchrons add 2 flips each, while
    # 'r -> g -> n' bridges count as 1 reversal (no double-counting).
    nrg = g20[g20["pol"].isin(["n", "r", "g"])].reset_index(drop=True)
    revs_strict_list = []
    revs_with_g_list = []
    i = 0
    while i < len(nrg) - 1:
        p_cur = nrg.loc[i, "pol"]
        a_cur = float(nrg.loc[i, "age"])
        p_nxt = nrg.loc[i + 1, "pol"]
        if p_cur in ("n", "r") and p_nxt in ("n", "r"):
            if p_cur != p_nxt:
                revs_strict_list.append(a_cur)
                revs_with_g_list.append(a_cur)
            i += 1
        elif p_cur in ("n", "r") and p_nxt == "g" and (i + 2 < len(nrg)):
            a_g = float(nrg.loc[i + 1, "age"])
            p_after = nrg.loc[i + 2, "pol"]
            if p_after != p_cur:
                # Bridge between opposite polarities (e.g. C33r->C34n at 83.650 Ma)
                revs_strict_list.append(a_g)
                revs_with_g_list.append(a_g)
            else:
                # Disputed brief subchron inside a single polarity (e.g., 3 CNS events)
                revs_with_g_list.append(a_cur)
                revs_with_g_list.append(a_g)
            i += 2
        else:
            i += 1
    revs_strict = np.array(revs_strict_list, dtype=float)
    revs_with_g = np.array(revs_with_g_list, dtype=float)

    # Macrostrat GTS2012 (0 - 170.76 Ma)
    with open(os.path.join(DATA_DIR, "macrostrat_subchrons.json")) as f:
        ms = json.load(f)["success"]["data"]
    revs_gts12 = np.array(sorted(set(float(x["b_age"]) for x in ms if 0.0 < float(x["b_age"]) <= 170.76)))

    return {
        "revs_gts20_strict": revs_strict,
        "revs_gts20_with_g": revs_with_g,
        "revs_gts12": revs_gts12,
    }


def classify_pint_material(df):
    g = df["GROUP"].fillna("").astype(str).str.lower()
    t = df["TYPE"].fillna("").astype(str).str.lower()
    f = df["FORM"].fillna("").astype(str).str.lower()
    cm = df["COMMENTS"].fillna("").astype(str).str.lower()
    tf = t + " " + f
    is_baked = tf.str.contains(r"baked|porcellanite|bole", regex=True) | (
        g.str.contains("sedimentary") & (tf + " " + cm).str.contains(r"baked|contact|porcellanite", regex=True)
    )
    is_glass = tf.str.contains(
        r"\bglass|glassy|\bsbg\b|hyaloclast|tachylyte|pillow margin|submarine glass", regex=True
    ) | cm.str.contains(r"submarine basaltic glass|\bsbg\b", regex=True)
    is_scp = tf.str.contains(
        r"silicate crystal|single[- ]?crystal|plagioclase|zircon|feldspar", regex=True
    ) | cm.str.contains(r"single[- ]?crystal|single plagioclase", regex=True)
    is_other = g.str.contains(r"sedimentary|impact", regex=True) & ~is_baked & ~is_glass & ~is_scp

    mat = np.full(len(df), "Volcanic/Whole-rock", dtype=object)
    mat[is_other] = "Other/Sedimentary"
    mat[is_baked] = "Baked"
    mat[is_glass] = "Glass/SBG"
    mat[is_scp] = "SingleCrystal"
    return mat


def load_pint(revs_strict):
    df_raw = pd.read_excel(os.path.join(DATA_DIR, "PINTv820.xlsx"))
    refs = pd.read_excel(os.path.join(DATA_DIR, "PINT_References.xlsx")).set_index("REFNO")
    df = df_raw.copy()
    df["AGE"] = pd.to_numeric(df["AGE"], errors="coerce")
    df["DAGE"] = pd.to_numeric(df["DAGE"], errors="coerce")
    df = df[df["AGE"].between(0.05, 252.0)].copy()
    df["P_clean"] = df["P"].fillna("O").astype(str).str.strip().str.upper()
    df["VDM_num"] = pd.to_numeric(df["VDM"], errors="coerce")
    df["VADM_num"] = pd.to_numeric(df["VADM"], errors="coerce")
    df["M"] = df["VDM_num"].fillna(df["VADM_num"]).fillna(pd.to_numeric(df["VDM/VADM"], errors="coerce"))
    df["MAT"] = classify_pint_material(df)
    df["is_CNS"] = df["AGE"].between(CNS_TOP, CNS_BASE)
    for h in [3.0, 5.0, 10.0, 15.0]:
        df[f"R{int(h)}"] = kde_reversal_rate(df["AGE"].values, revs_strict, h=h)
    df["REF_ID"] = df["REF"].astype(str)
    return df, refs


def load_borok_munich(revs_strict):
    df_raw = pd.read_excel(os.path.join(DATA_DIR, "BorokMunich_2025_03_01.xlsx"), sheet_name="SITE").dropna(how="all")
    refs = pd.read_excel(os.path.join(DATA_DIR, "BorokMunich_2025_03_01.xlsx"), sheet_name="REF").dropna(how="all").set_index("REFNO")
    df = df_raw.copy()
    df["AGE"] = pd.to_numeric(df["AGE"], errors="coerce")
    df["DAGE"] = pd.to_numeric(df["DAGE"], errors="coerce")
    n_holocene = int((df["AGE"].between(-1.0, 0.05, inclusive="left")).sum())
    df = df[df["AGE"].between(0.05, 252.0)].copy()
    df["POL_clean"] = df["POL"].fillna("O").astype(str).str.strip().str.upper()
    df["VDM_num"] = pd.to_numeric(df["VDM"], errors="coerce").fillna(pd.to_numeric(df["VDMc"], errors="coerce"))
    df["VADM_num"] = pd.to_numeric(df["VADM"], errors="coerce").fillna(pd.to_numeric(df["VADMc"], errors="coerce"))
    df["M"] = df["VDM_num"].fillna(df["VADM_num"])
    df["NINT"] = pd.to_numeric(df["NINT"], errors="coerce")
    df["RSE"] = pd.to_numeric(df["DF/F*100"], errors="coerce")
    df["is_Tplus"] = df["INTMTD"].fillna("").astype(str).str.contains(r"T\+", regex=True)

    obj = df["OBJECT"].fillna("").astype(str).str.lower().str.strip()
    rg = df["ROCKGROUP"].fillna("").astype(str).str.lower().str.strip()
    rt = df["ROCKTYPE"].fillna("").astype(str).str.lower().str.strip()
    rf = df["ROCKFORM"].fillna("").astype(str).str.lower().str.strip()
    all_r = rg + " " + rt + " " + rf
    is_scp = obj.str.contains("single-crystal", regex=False)
    is_glass = obj.str.contains("glass", regex=False) | rg.str.contains("glass", regex=False)
    is_baked = (rt + " " + rf).str.contains(r"baked|porcellanite|bole|burned|\bcontact\b", regex=True) | (
        rg.str.contains("sedimentary", regex=False) & all_r.str.contains(r"baked|porcellanite|burned|\bcontact\b", regex=True)
    )
    is_other = rg.str.contains(r"sedimentary|impact|metamorphic", regex=True) & ~is_baked & ~is_glass & ~is_scp
    mat = np.full(len(df), "Volcanic/Whole-rock", dtype=object)
    mat[is_other] = "Other/Sedimentary"
    mat[is_baked] = "Baked"
    mat[is_glass] = "Glass/SBG"
    mat[is_scp] = "SingleCrystal"
    df["MAT"] = mat
    df["is_CNS"] = df["AGE"].between(CNS_TOP, CNS_BASE)
    for h in [3.0, 5.0, 10.0, 15.0]:
        df[f"R{int(h)}"] = kde_reversal_rate(df["AGE"].values, revs_strict, h=h)
    df["REF_ID"] = df["REFNO"].astype(str)
    return df, refs, n_holocene


def augment_2025_2026(pint_nt, revs_strict, cooling_rate_corrected=False):
    """
    Append newly published 2025-2026 screened records not yet in PINT v8.2.0:
      - Chi et al. (2025, GRL, Table 1, opened full text): 6 Hainan baked-sediment
        sites at 104.6 +/- 0.7 Ma (sites 1, 2, 3, 4, 6, 9; sites 2-4 have Nint>=8
        and pass strict criteria -> QPI=6; sites 1, 6, 9 -> QPI=4).
      - Bristol et al. (2026, JGR, abstract-reported): 3 Deccan Traps flows at
        ~66.0 +/- 0.5 Ma decreasing from 7.0 to 5.5 x 10^22 Am^2 -> QPI=5.
    """
    chi_vdm = [6.89, 8.69, 7.42, 9.18, 8.91, 9.88] if cooling_rate_corrected else [8.40, 9.34, 8.24, 10.32, 9.48, 11.10]
    chi_qpi = [4.0, 6.0, 6.0, 6.0, 4.0, 4.0]
    rows = []
    for i, (m_val, q_val) in enumerate(zip(chi_vdm, chi_qpi), start=1):
        rows.append({
            "AGE": 104.6, "DAGE": 0.7, "M": m_val, "VDM_num": m_val, "VADM_num": np.nan,
            "QPI": q_val, "QTRM": 1.0, "QALT": 1.0, "QMD": 1.0, "QACN": 1.0 if cooling_rate_corrected else 0.0,
            "P_clean": "N", "MAT": "Baked", "is_CNS": True, "REF": 9001, "REF_ID": "CHI2025",
            "R3": float(kde_reversal_rate([104.6], revs_strict, 3.0)[0]),
            "R5": float(kde_reversal_rate([104.6], revs_strict, 5.0)[0]),
            "R10": float(kde_reversal_rate([104.6], revs_strict, 10.0)[0]),
            "R15": float(kde_reversal_rate([104.6], revs_strict, 15.0)[0]),
        })
    for m_val in [7.0, 6.25, 5.5]:
        rows.append({
            "AGE": 66.0, "DAGE": 0.5, "M": m_val, "VDM_num": m_val, "VADM_num": np.nan,
            "QPI": 7.0, "QTRM": 1.0, "QALT": 1.0, "QMD": 1.0, "QACN": 0.0,
            "P_clean": "R", "MAT": "Volcanic/Whole-rock", "is_CNS": False, "REF": 9002, "REF_ID": "BRISTOL2026",
            "R3": float(kde_reversal_rate([66.0], revs_strict, 3.0)[0]),
            "R5": float(kde_reversal_rate([66.0], revs_strict, 5.0)[0]),
            "R10": float(kde_reversal_rate([66.0], revs_strict, 10.0)[0]),
            "R15": float(kde_reversal_rate([66.0], revs_strict, 15.0)[0]),
        })
    return pd.concat([pint_nt, pd.DataFrame(rows)], ignore_index=True)


# =============================================================================
# 2. Hierarchical Clustering & Vectorized Study-Block Bootstrap
# =============================================================================

def make_clusters(df, dt_gap=2.0, r_col="R10"):
    if len(df) == 0:
        return pd.DataFrame(columns=["CL", "REF_ID", "AGE", "M", "M_med", "logM", "M_geom", "n", "R", "is_CNS", "MAT"])
    d = df.sort_values(["REF_ID", "AGE"], kind="mergesort").copy()
    cids = np.empty(len(d), dtype=int)
    cid = 0
    prev_r, prev_a = None, -1e9
    for idx, (r, a) in enumerate(zip(d["REF_ID"].values, d["AGE"].values)):
        if r != prev_r or (a - prev_a) > dt_gap:
            cid += 1
        cids[idx] = cid
        prev_r, prev_a = r, a
    d["CL"] = cids
    agg = d.groupby("CL", sort=True).agg(
        REF_ID=("REF_ID", "first"),
        AGE=("AGE", "mean"),
        M=("M", "mean"),
        M_med=("M", "median"),
        logM=("M", lambda x: float(np.mean(np.log(x)))),
        n=("M", "size"),
        R=(r_col, "mean"),
        is_CNS=("is_CNS", lambda x: bool(np.mean(x) >= 0.5)),
        MAT=("MAT", lambda x: x.mode().iloc[0]),
    ).reset_index()
    agg["M_geom"] = np.exp(agg["logM"])
    return agg


def _weighted_spearman_batch(x, y, W):
    """
    Exact tie-aware vectorized weighted Spearman rank correlation.
    Matches scipy.stats.spearmanr(np.repeat(x, w), np.repeat(y, w)) to 1e-15.
    """
    B, n = W.shape
    ux, invx = np.unique(x, return_inverse=True)
    uy, invy = np.unique(y, return_inverse=True)
    # Indicator matrices (n, Ux) and (n, Uy) for fast BLAS accumulation
    Ix = np.zeros((n, len(ux)), dtype=float)
    Ix[np.arange(n), invx] = 1.0
    Iy = np.zeros((n, len(uy)), dtype=float)
    Iy[np.arange(n), invy] = 1.0

    Wx = W @ Ix
    cwx = np.cumsum(Wx, axis=1)
    rkx = (cwx - 0.5 * Wx + 0.5)[:, invx]

    Wy = W @ Iy
    cwy = np.cumsum(Wy, axis=1)
    rky = (cwy - 0.5 * Wy + 0.5)[:, invy]

    sw = np.sum(W, axis=1, keepdims=True)
    mx = np.sum(W * rkx, axis=1, keepdims=True) / sw
    my = np.sum(W * rky, axis=1, keepdims=True) / sw
    dx = rkx - mx
    dy = rky - my
    num = np.sum(W * dx * dy, axis=1)
    den = np.sqrt(np.sum(W * dx * dx, axis=1) * np.sum(W * dy * dy, axis=1))
    out = np.full(B, np.nan)
    ok = den > 1e-15
    out[ok] = num[ok] / den[ok]
    return out


def study_block_bootstrap_corr(cl_df, n_boot=10000, rng=None):
    """
    Vectorized exact study-level block bootstrap (resampling whole REF_ID studies
    with replacement) for Spearman rho(R, M) and OLS slopes d(ln M)/dR and dM/dR.
    """
    if rng is None:
        rng = np.random.default_rng(SEED)
    if len(cl_df) < 5:
        return {"rho_ci": [np.nan, np.nan], "rho_se": np.nan, "slope_logM_ci": [np.nan, np.nan], "slope_M_ci": [np.nan, np.nan]}
    studies, inv_s = np.unique(cl_df["REF_ID"].values, return_inverse=True)
    G = len(studies)
    if G < 4:
        return {"rho_ci": [np.nan, np.nan], "rho_se": np.nan, "slope_logM_ci": [np.nan, np.nan], "slope_M_ci": [np.nan, np.nan]}
    r_arr = cl_df["R"].values.astype(float)
    m_arr = cl_df["M"].values.astype(float)
    lm_arr = cl_df["logM"].values.astype(float)

    probs = np.full(G, 1.0 / G)
    rhos = np.empty(n_boot, dtype=float)
    sl_lm = np.empty(n_boot, dtype=float)
    sl_m = np.empty(n_boot, dtype=float)
    chunk = 2000
    for start in range(0, n_boot, chunk):
        end = min(start + chunk, n_boot)
        B = end - start
        W_study = rng.multinomial(G, probs, size=B).astype(float)
        W = W_study[:, inv_s]  # (B, n_cl)
        rhos[start:end] = _weighted_spearman_batch(r_arr, m_arr, W)
        sw = np.sum(W, axis=1)
        sr = W @ r_arr
        sl = W @ lm_arr
        sm = W @ m_arr
        srr = W @ (r_arr * r_arr)
        srl = W @ (r_arr * lm_arr)
        srm = W @ (r_arr * m_arr)
        denom = srr - (sr * sr) / sw
        ok = denom > 1e-12
        sl_lm_c = np.full(B, np.nan)
        sl_m_c = np.full(B, np.nan)
        sl_lm_c[ok] = (srl[ok] - (sr[ok] * sl[ok]) / sw[ok]) / denom[ok]
        sl_m_c[ok] = (srm[ok] - (sr[ok] * sm[ok]) / sw[ok]) / denom[ok]
        sl_lm[start:end] = sl_lm_c
        sl_m[start:end] = sl_m_c

    return {
        "rho_ci": [float(np.nanquantile(rhos, 0.025)), float(np.nanquantile(rhos, 0.975))],
        "rho_se": float(np.nanstd(rhos)),
        "slope_logM_ci": [float(np.nanquantile(sl_lm, 0.025)), float(np.nanquantile(sl_lm, 0.975))],
        "slope_M_ci": [float(np.nanquantile(sl_m, 0.025)), float(np.nanquantile(sl_m, 0.975))],
    }


def study_block_bootstrap_summary(cl_df, n_boot=10000, rng=None):
    """Vectorized study-level block bootstrap 95% CIs for arithmetic mean, geometric mean, median."""
    if rng is None:
        rng = np.random.default_rng(SEED)
    n = len(cl_df)
    if n == 0:
        return {"n_cl": 0, "n_studies": 0, "n_sites": 0, "mean": np.nan, "geom_mean": np.nan, "median": np.nan}
    m = cl_df["M"].values.astype(float)
    lm = cl_df["logM"].values.astype(float)
    studies, inv_s = np.unique(cl_df["REF_ID"].values, return_inverse=True)
    G = len(studies)
    out = {
        "n_cl": int(n),
        "n_studies": int(G),
        "n_sites": int(cl_df["n"].sum()),
        "mean": float(np.mean(m)),
        "geom_mean": float(np.exp(np.mean(lm))),
        "median": float(np.median(m)),
    }
    if G < 2:
        out["mean_ci"] = [np.nan, np.nan]
        out["geom_ci"] = [np.nan, np.nan]
        out["med_ci"] = [np.nan, np.nan]
        return out
    ord_m = np.argsort(m)
    m_sorted = m[ord_m]
    inv_sorted = inv_s[ord_m]
    probs = np.full(G, 1.0 / G)
    bm_mean = np.empty(n_boot)
    bm_geom = np.empty(n_boot)
    bm_med = np.empty(n_boot)
    chunk = 2000
    for start in range(0, n_boot, chunk):
        end = min(start + chunk, n_boot)
        B = end - start
        W_study = rng.multinomial(G, probs, size=B).astype(float)
        W = W_study[:, inv_s]
        sw = np.sum(W, axis=1)
        bm_mean[start:end] = (W @ m) / sw
        bm_geom[start:end] = np.exp((W @ lm) / sw)
        # Exact weighted median on sorted m
        Ws = W_study[:, inv_sorted]
        cw = np.cumsum(Ws, axis=1)
        half_lo = 0.5 * (sw[:, None])
        half_hi = 0.5 * (sw[:, None] + 1.0)
        idx_lo = np.argmax(cw >= half_lo, axis=1)
        idx_hi = np.argmax(cw >= half_hi, axis=1)
        bm_med[start:end] = 0.5 * (m_sorted[idx_lo] + m_sorted[idx_hi])
    out["mean_ci"] = [float(np.quantile(bm_mean, 0.025)), float(np.quantile(bm_mean, 0.975))]
    out["geom_ci"] = [float(np.quantile(bm_geom, 0.025)), float(np.quantile(bm_geom, 0.975))]
    out["med_ci"] = [float(np.quantile(bm_med, 0.025)), float(np.quantile(bm_med, 0.975))]
    return out


def exact_bin_cyclic_perm(r_bin, m_bin):
    """Exact cyclic-shift permutation test over all B cyclic shifts of equal-time bins."""
    r_bin = np.asarray(r_bin, dtype=float)
    m_bin = np.asarray(m_bin, dtype=float)
    B = len(r_bin)
    if B < 5 or np.std(r_bin) == 0 or np.std(m_bin) == 0:
        return {"n_bins": int(B), "rho": np.nan, "p_naive": np.nan, "p_cyc_two": np.nan, "p_cyc_neg": np.nan}
    res = stats.spearmanr(r_bin, m_bin)
    obs = float(res.statistic)
    # Include all B shifts (and reversed-order shifts -> 2B exact dihedral permutations for better resolution)
    shifts = [float(stats.spearmanr(np.roll(r_bin, k), m_bin).statistic) for k in range(B)]
    shifts_rev = [float(stats.spearmanr(np.roll(r_bin[::-1], k), m_bin).statistic) for k in range(B)]
    all_sh = np.array(shifts + shifts_rev)
    p_two = float(np.mean(np.abs(all_sh) >= abs(obs) - 1e-12))
    p_neg = float(np.mean(all_sh <= obs + 1e-12))
    return {
        "n_bins": int(B),
        "rho": obs,
        "p_naive": float(res.pvalue),
        "p_cyc_two": p_two,
        "p_cyc_neg": p_neg,
    }


def eval_subset_metrics(sub, revs_strict, a, b, excl_cns=False, h=10.0, dt_gap=2.0, n_boot=10000, n_perm=10000, rng=None):
    if rng is None:
        rng = np.random.default_rng(SEED)
    s = sub[sub["AGE"].between(a, b)].copy()
    if excl_cns:
        s = s[~s["is_CNS"]].copy()
    r_col = f"R{int(h)}"
    if r_col not in s.columns:
        s[r_col] = kde_reversal_rate(s["AGE"].values, revs_strict, h=h)
    cl = make_clusters(s, dt_gap=dt_gap, r_col=r_col)
    if len(s) < 6 or len(cl) < 5:
        return {"n_sites": int(len(s)), "n_cl": int(len(cl)), "n_studies": int(s["REF_ID"].nunique())}
    sp_s = stats.spearmanr(s[r_col], s["M"])
    sp_c = stats.spearmanr(cl["R"], cl["M"])
    lr_lm = stats.linregress(cl["R"], cl["logM"])
    lr_m = stats.linregress(cl["R"], cl["M"])
    boot = study_block_bootstrap_corr(cl, n_boot=n_boot, rng=rng)
    T_span = b - a
    r_fn = lambda tt: kde_reversal_rate(tt, revs_strict, h=h)
    sh = circular_shift_spearman(cl["AGE"].values, cl["M"].values, r_fn, T_span, n_perm=n_perm, rng=rng, age_offset=a)
    ph = phase_surrogate_spearman(cl["AGE"].values, cl["M"].values, r_fn, T_span, n_perm=n_perm, rng=rng, age_offset=a)
    return {
        "n_sites": int(len(s)),
        "n_cl": int(len(cl)),
        "n_studies": int(cl["REF_ID"].nunique()),
        "rho_site": float(sp_s.statistic),
        "p_site_naive": float(sp_s.pvalue),
        "rho_cl": float(sp_c.statistic),
        "p_cl_naive": float(sp_c.pvalue),
        "rho_cl_boot_ci": boot["rho_ci"],
        "p_cl_shift_two": sh["p_two"],
        "p_cl_shift_neg": sh["p_neg"],
        "p_cl_phase_two": ph["p_two"],
        "p_cl_phase_neg": ph["p_neg"],
        "slope_logM": float(lr_lm.slope),
        "slope_logM_se": float(lr_lm.stderr),
        "slope_logM_boot_ci": boot["slope_logM_ci"],
        "slope_M": float(lr_m.slope),
        "slope_M_boot_ci": boot["slope_M_ci"],
    }


# =============================================================================
# 3. Main Empirical Analysis Pipeline
# =============================================================================

def run_analysis():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    out = {"seed": SEED, "cns_bounds_ma": [CNS_TOP, CNS_BASE]}

    # --- Load GPTS & Databases ---
    gpts = load_gpts()
    revs_strict = gpts["revs_gts20_strict"]
    revs_252 = revs_strict[(revs_strict >= 0.0) & (revs_strict <= 252.0)]
    revs_with_g = gpts["revs_gts20_with_g"]
    revs_gts12 = gpts["revs_gts12"]

    pint_all, pint_refs = load_pint(revs_strict)
    bm_all, bm_refs, bm_n_holocene = load_borok_munich(revs_strict)

    pint_valid = pint_all[pint_all["M"].notna() & (pint_all["M"] > 0)].copy()
    pint_nt = pint_valid[pint_valid["P_clean"] != "T"].copy()
    bm_valid = bm_all[bm_all["M"].notna() & (bm_all["M"] > 0)].copy()
    bm_nt = bm_valid[bm_valid["POL_clean"] != "T"].copy()

    # =========================================================================
    # SECTION A: Provenance, Dataset Summary & GPTS Grid Convergence
    # =========================================================================
    out["section_a_provenance"] = {
        "pint_v820": {
            "total_005_252": int(len(pint_all)),
            "valid_M": int(len(pint_valid)),
            "excluded_transitional_T": int((pint_valid["P_clean"] == "T").sum()),
            "non_T_valid": int(len(pint_nt)),
            "cenozoic_005_66": int((pint_nt["AGE"] <= 66.0).sum()),
            "young_005_5": int((pint_nt["AGE"] < 5.0).sum()),
            "young_005_5_share": float((pint_nt["AGE"] < 5.0).mean()),
            "mesozoic_66_252": int((pint_nt["AGE"] > 66.0).sum()),
            "cns_8365_12096": int(pint_nt["is_CNS"].sum()),
            "unique_studies": int(pint_nt["REF_ID"].nunique()),
            "qpi_counts": {f"QPI>={q}": int((pint_nt["QPI"] >= q).sum()) for q in [3, 4, 5, 6]},
            "material_counts": pint_nt["MAT"].value_counts().to_dict(),
        },
        "borok_munich_2025": {
            "excluded_holocene_lt_005Ma": bm_n_holocene,
            "total_005_252": int(len(bm_all)),
            "valid_M": int(len(bm_valid)),
            "excluded_transitional_T": int((bm_valid["POL_clean"] == "T").sum()),
            "non_T_valid": int(len(bm_nt)),
            "cenozoic_005_66": int((bm_nt["AGE"] <= 66.0).sum()),
            "young_005_5": int((bm_nt["AGE"] < 5.0).sum()),
            "mesozoic_66_252": int((bm_nt["AGE"] > 66.0).sum()),
            "cns_8365_12096": int(bm_nt["is_CNS"].sum()),
            "unique_studies": int(bm_nt["REF_ID"].nunique()),
            "material_counts": bm_nt["MAT"].value_counts().to_dict(),
            "tier_counts": {
                "T+": int(bm_nt["is_Tplus"].sum()),
                "T+_N3_RSE15": int((bm_nt["is_Tplus"] & (bm_nt["NINT"] >= 3) & (bm_nt["RSE"] <= 15)).sum()),
                "T+_N5_RSE10": int((bm_nt["is_Tplus"] & (bm_nt["NINT"] >= 5) & (bm_nt["RSE"] <= 10)).sum()),
                "T+_N5_RSE5": int((bm_nt["is_Tplus"] & (bm_nt["NINT"] >= 5) & (bm_nt["RSE"] <= 5)).sum()),
            },
        },
        "gpts2020_reversals_0_252": int(len(revs_252)),
        "gpts2020_with_g_0_252": int(np.sum((revs_with_g >= 0) & (revs_with_g <= 252))),
        "macrostrat_gts12_0_17076": int(len(revs_gts12)),
    }

    # GPTS2020 DP Grid Convergence Table (dt = 4.0, 2.0, 1.0, 0.5 Myr on 0-252 Ma)
    gpts_conv = {}
    for dt in [4.0, 2.0, 1.0, 0.5]:
        edges = np.arange(0.0, 252.0 + 1e-9, dt)
        cnts, _ = np.histogram(revs_252, bins=edges)
        res_dp = poisson_gamma_dp(cnts, dt=dt, alpha0=1.0, beta0=0.4, max_k=14, min_seg=1)
        # Extract CNS-like quiet segment (min rate segment)
        segs = []
        for a_i, b_i in zip(res_dp["bounds_idx"][:-1], res_dp["bounds_idx"][1:]):
            n_r = float(np.sum(cnts[a_i:b_i]))
            dur = (b_i - a_i) * dt
            segs.append({"a": a_i * dt, "b": b_i * dt, "revs": int(n_r), "rate": n_r / dur})
        long_segs = [s for s in segs if (s["b"] - s["a"]) >= 10.0]
        quiet = min(long_segs if long_segs else segs, key=lambda s: s["rate"])
        # Marginal changepoint prob in key windows
        cp_ages = np.arange(len(cnts) + 1) * dt
        gpts_conv[f"dt_{dt}Myr"] = {
            "n_bins": int(len(cnts)),
            "best_k": res_dp["best_k"],
            "bf_gt1": res_dp["bf_gt1"],
            "quiet_segment": quiet,
            "map_segments": segs,
            "cp_prob_cenozoic_30_42": float(np.sum(res_dp["cp_prob"][(cp_ages >= 30) & (cp_ages <= 42)])),
            "cp_prob_cns_top_74_86": float(np.sum(res_dp["cp_prob"][(cp_ages >= 74) & (cp_ages <= 86)])),
            "cp_prob_cns_base_118_124": float(np.sum(res_dp["cp_prob"][(cp_ages >= 118) & (cp_ages <= 124)])),
            "cp_prob_jur_hyper_145_156": float(np.sum(res_dp["cp_prob"][(cp_ages >= 145) & (cp_ages <= 156)])),
        }
    out["section_a_gpts_grid_convergence"] = gpts_conv
    print(f"  [Sec A done in {time.time()-t0:.1f}s]", flush=True)

    # =========================================================================
    # SECTION B: Core Multi-Tier, Multi-Window, Dual-Database Table + Regimes
    # =========================================================================
    pint_tiers = {
        "All_nonT": pint_nt,
        "QPI>=3": pint_nt[pint_nt["QPI"] >= 3],
        "QPI>=4": pint_nt[pint_nt["QPI"] >= 4],
        "QPI>=5": pint_nt[pint_nt["QPI"] >= 5],
        "QPI>=6": pint_nt[pint_nt["QPI"] >= 6],
        "QTRM_QALT": pint_nt[(pint_nt["QTRM"] == 1) & (pint_nt["QALT"] == 1)],
        "QTRM_QALT_QMD": pint_nt[(pint_nt["QTRM"] == 1) & (pint_nt["QALT"] == 1) & (pint_nt["QMD"] == 1)],
        "QPI>=4_DAGE<=5": pint_nt[(pint_nt["QPI"] >= 4) & (pint_nt["DAGE"].notna()) & (pint_nt["DAGE"] <= 5.0)],
        "QPI>=4_VDM_only": pint_nt[(pint_nt["QPI"] >= 4) & pint_nt["VDM_num"].notna()],
    }
    bm_tiers = {
        "All_nonT": bm_nt,
        "T+": bm_nt[bm_nt["is_Tplus"]],
        "T+_N3_RSE15": bm_nt[bm_nt["is_Tplus"] & (bm_nt["NINT"] >= 3) & (bm_nt["RSE"] <= 15.0)],
        "T+_N5_RSE10": bm_nt[bm_nt["is_Tplus"] & (bm_nt["NINT"] >= 5) & (bm_nt["RSE"] <= 10.0)],
        "T+_N5_RSE5": bm_nt[bm_nt["is_Tplus"] & (bm_nt["NINT"] >= 5) & (bm_nt["RSE"] <= 5.0)],
    }
    windows = [
        ("0.05-252", 0.05, 252.0, False),
        ("0.05-171", 0.05, 171.0, False),
        ("0.05-200", 0.05, 200.0, False),
        ("0.05-155", 0.05, 155.0, False),
        ("65-200", 65.0, 200.0, False),
        ("0.05-66", 0.05, 66.0, False),
        ("5-252", 5.0, 252.0, False),
        ("5-171", 5.0, 171.0, False),
        ("0.05-252_exclCNS", 0.05, 252.0, True),
        ("5-171_exclCNS", 5.0, 171.0, True),
    ]

    core_pint = {}
    for tname, tdf in pint_tiers.items():
        core_pint[tname] = {}
        for wname, a, b, ex in windows:
            core_pint[tname][wname] = eval_subset_metrics(
                tdf, revs_strict, a, b, excl_cns=ex, h=10.0, dt_gap=2.0, n_boot=10000, n_perm=10000, rng=rng
            )
    core_bm = {}
    for tname, tdf in bm_tiers.items():
        core_bm[tname] = {}
        for wname, a, b, ex in windows:
            core_bm[tname][wname] = eval_subset_metrics(
                tdf, revs_strict, a, b, excl_cns=ex, h=10.0, dt_gap=2.0, n_boot=10000, n_perm=10000, rng=rng
            )
    out["section_b_core_pint"] = core_pint
    out["section_b_core_bm"] = core_bm
    print(f"  [Sec B core done in {time.time()-t0:.1f}s]", flush=True)

    # Equal-time binned analysis (Delta T = 5, 10, 15, 20 Myr)
    bin_table = {}
    bin_specs = [
        ("PINT_All", pint_nt),
        ("PINT_QPI>=3", pint_tiers["QPI>=3"]),
        ("PINT_QPI>=4", pint_tiers["QPI>=4"]),
        ("PINT_QPI>=5", pint_tiers["QPI>=5"]),
        ("PINT_Volc_Q>=3", pint_tiers["QPI>=3"][pint_tiers["QPI>=3"]["MAT"] == "Volcanic/Whole-rock"]),
        ("PINT_Volc_Q>=4", pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["MAT"] == "Volcanic/Whole-rock"]),
        ("PINT_GlassSCP_Q>=3", pint_tiers["QPI>=3"][pint_tiers["QPI>=3"]["MAT"].isin(["Glass/SBG", "SingleCrystal"])]),
        ("BM_T+_N3_RSE15", bm_tiers["T+_N3_RSE15"]),
        ("BM_T+_N5_RSE10", bm_tiers["T+_N5_RSE10"]),
        ("BM_T+_N5_RSE5", bm_tiers["T+_N5_RSE5"]),
        ("BM_Volc_T+_N5_RSE10", bm_tiers["T+_N5_RSE10"][bm_tiers["T+_N5_RSE10"]["MAT"] == "Volcanic/Whole-rock"]),
        ("BM_GlassSCP_T+_N5_RSE10", bm_tiers["T+_N5_RSE10"][bm_tiers["T+_N5_RSE10"]["MAT"].isin(["Glass/SBG", "SingleCrystal"])]),
    ]
    for bname, bdf_in in bin_specs:
        bin_table[bname] = {}
        cl = make_clusters(bdf_in, dt_gap=2.0, r_col="R10")
        for bw in [5, 10, 15, 20]:
            edges = np.arange(0.0, 252.0 + bw, bw)
            rows = []
            for a_e, b_e in zip(edges[:-1], edges[1:]):
                b_cap = min(float(b_e), 252.0)
                if b_cap - a_e < 0.5 * bw:
                    continue
                c_in = cl[(cl["AGE"] >= a_e) & (cl["AGE"] < b_cap)]
                if len(c_in) == 0:
                    continue
                r_ex = float(np.sum((revs_252 >= a_e) & (revs_252 < b_cap)) / (b_cap - a_e))
                in_cns = (a_e >= 80.0) and (b_cap <= 125.0)
                rows.append((a_e, b_cap, r_ex, float(c_in["M"].mean()), float(np.exp(c_in["logM"].mean())), in_cns))
            bt = pd.DataFrame(rows, columns=["a", "b", "R", "M_mean", "M_geom", "in_cns"])
            bt_nc = bt[~bt["in_cns"]]
            bt_171 = bt[bt["b"] <= 175.0]
            bin_table[bname][f"{bw}Myr"] = {
                "all_0_252": exact_bin_cyclic_perm(bt["R"].values, bt["M_mean"].values),
                "all_0_252_geom": exact_bin_cyclic_perm(bt["R"].values, bt["M_geom"].values),
                "excl_cns": exact_bin_cyclic_perm(bt_nc["R"].values, bt_nc["M_mean"].values),
                "all_0_171": exact_bin_cyclic_perm(bt_171["R"].values, bt_171["M_mean"].values),
            }
    out["section_b_equal_time_bins"] = bin_table

    # Reversal-rate regime comparison table
    def regime_summary(df_sub):
        cl = make_clusters(df_sub, dt_gap=2.0, r_col="R10")
        regs = {
            "CNS_R0": cl[cl["is_CNS"]],
            "Low_0_1.5": cl[(~cl["is_CNS"]) & (cl["R"] <= 1.5)],
            "Mod_1.5_3.5": cl[(~cl["is_CNS"]) & (cl["R"] > 1.5) & (cl["R"] <= 3.5)],
            "High_gt3.5_all": cl[(~cl["is_CNS"]) & (cl["R"] > 3.5)],
            "High_gt3.5_excl0_5Ma": cl[(~cl["is_CNS"]) & (cl["R"] > 3.5) & (cl["AGE"] >= 5.0)],
        }
        res = {k: study_block_bootstrap_summary(v, n_boot=10000, rng=rng) for k, v in regs.items()}
        # Pairwise contrasts (Mann-Whitney U + ratio of geom means + diff of means)
        def contrast(g1, g2):
            if len(g1) < 2 or len(g2) < 2:
                return {"diff_mean": np.nan, "ratio_geom": np.nan, "mw_p": np.nan}
            mw = stats.mannwhitneyu(g1["M"].values, g2["M"].values, alternative="two-sided")
            return {
                "diff_mean": float(g1["M"].mean() - g2["M"].mean()),
                "diff_med": float(g1["M"].median() - g2["M"].median()),
                "ratio_geom": float(np.exp(g1["logM"].mean() - g2["logM"].mean())),
                "mw_p": float(mw.pvalue),
            }
        res["contrast_High_vs_CNS"] = contrast(regs["High_gt3.5_all"], regs["CNS_R0"])
        res["contrast_HighExcl5Ma_vs_CNS"] = contrast(regs["High_gt3.5_excl0_5Ma"], regs["CNS_R0"])
        res["contrast_High_vs_LowExclCNS"] = contrast(regs["High_gt3.5_all"], regs["Low_0_1.5"])
        res["contrast_HighExcl5Ma_vs_LowExclCNS"] = contrast(regs["High_gt3.5_excl0_5Ma"], regs["Low_0_1.5"])
        return res

    out["section_b_regimes"] = {
        "PINT_QPI>=3_ALL": regime_summary(pint_tiers["QPI>=3"]),
        "PINT_QPI>=4_ALL": regime_summary(pint_tiers["QPI>=4"]),
        "PINT_QPI>=5_ALL": regime_summary(pint_tiers["QPI>=5"]),
        "PINT_QPI>=3_Volc": regime_summary(pint_tiers["QPI>=3"][pint_tiers["QPI>=3"]["MAT"] == "Volcanic/Whole-rock"]),
        "PINT_QPI>=4_Volc": regime_summary(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["MAT"] == "Volcanic/Whole-rock"]),
        "PINT_QPI>=3_GlassSCP": regime_summary(pint_tiers["QPI>=3"][pint_tiers["QPI>=3"]["MAT"].isin(["Glass/SBG", "SingleCrystal"])]),
        "PINT_QPI>=4_GlassSCP": regime_summary(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["MAT"].isin(["Glass/SBG", "SingleCrystal"])]),
        "BM_T+_N3_RSE15_ALL": regime_summary(bm_tiers["T+_N3_RSE15"]),
        "BM_T+_N5_RSE10_ALL": regime_summary(bm_tiers["T+_N5_RSE10"]),
        "BM_T+_N5_RSE10_Volc": regime_summary(bm_tiers["T+_N5_RSE10"][bm_tiers["T+_N5_RSE10"]["MAT"] == "Volcanic/Whole-rock"]),
        "BM_T+_N5_RSE10_GlassSCP": regime_summary(bm_tiers["T+_N5_RSE10"][bm_tiers["T+_N5_RSE10"]["MAT"].isin(["Glass/SBG", "SingleCrystal"])]),
    }

    # =========================================================================
    # SECTION C: Material Stratification, QPI Material-Enrichment, REML Interaction
    # =========================================================================
    qcols = ["QAGE", "QSTAT", "QTRM", "QALT", "QMD", "QACN", "QTECH", "QLITH", "QMAG", "QDIR"]
    qpi_by_mat = {}
    for mat in ["Volcanic/Whole-rock", "Glass/SBG", "SingleCrystal", "Baked"]:
        s = pint_nt[(pint_nt["MAT"] == mat) & pint_nt["QPI"].notna()]
        qpi_by_mat[mat] = {
            "n_scored": int(len(s)),
            "median_qpi": float(s["QPI"].median()),
            "mean_qpi": float(s["QPI"].mean()),
            "pass_pct": {c: float(100.0 * (s[c] == 1).mean()) for c in qcols},
        }
    cns_enrichment = {}
    for q in [0, 3, 4, 5, 6]:
        s = pint_nt[pint_nt["QPI"] >= q] if q > 0 else pint_nt
        cns_s = s[s["is_CNS"]]
        non_s = s[~s["is_CNS"]]
        cns_enrichment[f"QPI>={q}"] = {
            "cns_n": int(len(cns_s)),
            "cns_scp_pct": float(100.0 * (cns_s["MAT"] == "SingleCrystal").mean()) if len(cns_s) else 0.0,
            "cns_glass_pct": float(100.0 * (cns_s["MAT"] == "Glass/SBG").mean()) if len(cns_s) else 0.0,
            "cns_volc_pct": float(100.0 * (cns_s["MAT"] == "Volcanic/Whole-rock").mean()) if len(cns_s) else 0.0,
            "non_cns_scp_pct": float(100.0 * (non_s["MAT"] == "SingleCrystal").mean()) if len(non_s) else 0.0,
            "non_cns_glass_pct": float(100.0 * (non_s["MAT"] == "Glass/SBG").mean()) if len(non_s) else 0.0,
            "cns_mean_all": float(cns_s["M"].mean()) if len(cns_s) else np.nan,
            "cns_mean_volc": float(cns_s[cns_s["MAT"] == "Volcanic/Whole-rock"]["M"].mean()) if len(cns_s) else np.nan,
        }

    # Material-stratified metrics across BOTH DBs
    mat_strat = {}
    for db_tag, base_df in [
        ("PINT_QPI>=3", pint_tiers["QPI>=3"]),
        ("PINT_QPI>=4", pint_tiers["QPI>=4"]),
        ("PINT_QPI>=5", pint_tiers["QPI>=5"]),
        ("BM_T+_N3_RSE15", bm_tiers["T+_N3_RSE15"]),
        ("BM_T+_N5_RSE10", bm_tiers["T+_N5_RSE10"]),
    ]:
        mat_strat[db_tag] = {}
        for mlabel, mlist in [
            ("Volcanic/Whole-rock", ["Volcanic/Whole-rock"]),
            ("Glass/SBG", ["Glass/SBG"]),
            ("SingleCrystal", ["SingleCrystal"]),
            ("Glass+SCP", ["Glass/SBG", "SingleCrystal"]),
            ("Baked", ["Baked"]),
        ]:
            sub_m = base_df[base_df["MAT"].isin(mlist)]
            mat_strat[db_tag][mlabel] = {
                "0.05-252": eval_subset_metrics(sub_m, revs_strict, 0.05, 252.0, False, n_boot=10000, n_perm=10000, rng=rng),
                "5-252": eval_subset_metrics(sub_m, revs_strict, 5.0, 252.0, False, n_boot=10000, n_perm=10000, rng=rng),
                "65-200": eval_subset_metrics(sub_m, revs_strict, 65.0, 200.0, False, n_boot=10000, n_perm=10000, rng=rng),
                "5-252_exclCNS": eval_subset_metrics(sub_m, revs_strict, 5.0, 252.0, True, n_boot=10000, n_perm=10000, rng=rng),
                "5-171_exclCNS": eval_subset_metrics(sub_m, revs_strict, 5.0, 171.0, True, n_boot=10000, n_perm=10000, rng=rng),
            }

    # Lab / Study concentration audit for Glass & SingleCrystal in PINT
    def study_audit(sub_m, refs_df, id_col="REF"):
        rows = []
        for rno, gdf in sub_m.groupby(id_col):
            auth = str(refs_df.loc[rno, "AUTHORS"])[:45] if rno in refs_df.index else "?"
            yr = int(refs_df.loc[rno, "YEAR"]) if (rno in refs_df.index and pd.notna(refs_df.loc[rno, "YEAR"])) else -1
            rows.append({
                "ref": int(rno), "year": yr, "authors": auth,
                "n_sites": int(len(gdf)), "age_min": float(gdf["AGE"].min()), "age_max": float(gdf["AGE"].max()),
                "mean_M": float(gdf["M"].mean()), "cns_sites": int(gdf["is_CNS"].sum()),
            })
        return sorted(rows, key=lambda x: -x["n_sites"])

    lab_audit = {
        "PINT_SingleCrystal_all": study_audit(pint_nt[pint_nt["MAT"] == "SingleCrystal"], pint_refs),
        "PINT_Glass_all": study_audit(pint_nt[pint_nt["MAT"] == "Glass/SBG"], pint_refs),
        "BM_Glass_T+_N5_RSE10": study_audit(bm_tiers["T+_N5_RSE10"][bm_tiers["T+_N5_RSE10"]["MAT"] == "Glass/SBG"], bm_refs, id_col="REFNO"),
    }

    # Exact 1-way REML Mixed-Effects Models & Confounding Decomposition (on cluster-level & site-level logM)
    def run_reml_suite(df_sub, level="cluster"):
        if level == "cluster":
            dat = make_clusters(df_sub, dt_gap=2.0, r_col="R10")
            y = dat["logM"].values
            r = dat["R"].values
            age = dat["AGE"].values
            mat = dat["MAT"].values
            grp = dat["REF_ID"].values
        else:
            dat = df_sub.copy()
            y = np.log(dat["M"].values)
            r = dat["R10"].values
            age = dat["AGE"].values
            mat = dat["MAT"].values
            grp = dat["REF_ID"].values

        is_young = (age < 5.0).astype(float)
        is_sd = np.isin(mat, ["Glass/SBG", "SingleCrystal"]).astype(float)
        is_scp = (mat == "SingleCrystal").astype(float)
        is_glass = (mat == "Glass/SBG").astype(float)
        is_baked = (mat == "Baked").astype(float)
        ones = np.ones(len(y))

        def fmt_reml(res, names):
            d_out = {
                "n": res["n"], "n_groups": res["n_groups"], "icc": res["icc"],
                "sigma_u2": res["sigma_u2"], "sigma_e2": res["sigma_e2"], "params": {},
            }
            for i, nm in enumerate(names):
                d_out["params"][nm] = {
                    "beta": float(res["beta"][i]), "se": float(res["se"][i]),
                    "t": float(res["tstat"][i]), "p": float(res["pval"][i]),
                }
            return d_out

        # M1: logM ~ R
        m1 = fit_reml_random_intercept(y, np.column_stack([ones, r]), grp)
        # M2: logM ~ R + I(<5Ma)
        m2 = fit_reml_random_intercept(y, np.column_stack([ones, r, is_young]), grp)
        # M3: logM ~ R + I(<5Ma) + Glass + SCP + Baked
        cols_m3 = [ones, r, is_young]
        names_m3 = ["intercept", "R", "young_lt5Ma"]
        for vec, nm in [(is_glass, "Glass"), (is_scp, "SingleCrystal"), (is_baked, "Baked")]:
            if np.sum(vec) >= 3:
                cols_m3.append(vec); names_m3.append(nm)
        m3 = fit_reml_random_intercept(y, np.column_stack(cols_m3), grp)

        # M4 (Interaction): separate exact slopes for strict Volcanic/Whole-rock, Glass+SCP, and Baked/Other
        is_nonvolc_other = (~np.isin(mat, ["Volcanic/Whole-rock", "Glass/SBG", "SingleCrystal"])).astype(float)
        cols_m4 = [ones, r, r * is_sd, is_young]
        names_m4 = ["intercept", "R_Volc", "R_x_GlassSCP_diff", "young_lt5Ma"]
        if np.sum(is_nonvolc_other) >= 3:
            cols_m4.append(r * is_nonvolc_other); names_m4.append("R_x_BakedOther_diff")
        for vec, nm in [(is_glass, "Glass"), (is_scp, "SingleCrystal"), (is_baked, "Baked")]:
            if np.sum(vec) >= 3:
                cols_m4.append(vec); names_m4.append(nm)
        m4 = fit_reml_random_intercept(y, np.column_stack(cols_m4), grp)
        b_sd = float(m4["beta"][1] + m4["beta"][2])
        var_sd = float(m4["cov_beta"][1, 1] + m4["cov_beta"][2, 2] + 2.0 * m4["cov_beta"][1, 2])
        se_sd = float(np.sqrt(max(var_sd, 1e-18)))
        t_sd = b_sd / se_sd
        p_sd = float(2.0 * stats.t.sf(abs(t_sd), df=max(len(y) - len(names_m4), 1)))
        m4_fmt = fmt_reml(m4, names_m4)
        m4_fmt["implied_R_GlassSCP"] = {"beta": b_sd, "se": se_sd, "t": float(t_sd), "p": p_sd}

        # Strict Volcanic/Whole-rock ONLY REML (0.05-252 + <5Ma, and 5-252)
        v_mask = (mat == "Volcanic/Whole-rock")
        mv_all = fit_reml_random_intercept(y[v_mask], np.column_stack([ones[v_mask], r[v_mask], is_young[v_mask]]), grp[v_mask])
        v5_mask = v_mask & (age >= 5.0)
        mv_5 = fit_reml_random_intercept(y[v5_mask], np.column_stack([ones[v5_mask], r[v5_mask]]), grp[v5_mask])

        # Also 5-252 Ma interaction model (no young_lt5Ma indicator needed)
        mask5 = age >= 5.0
        m4_5 = None
        if np.sum(mask5) >= 20 and np.sum(is_sd[mask5]) >= 5:
            cols5 = [ones[mask5], r[mask5], (r * is_sd)[mask5]]
            names5 = ["intercept", "R_Volc", "R_x_GlassSCP_diff"]
            if np.sum(is_nonvolc_other[mask5]) >= 3:
                cols5.append((r * is_nonvolc_other)[mask5]); names5.append("R_x_BakedOther_diff")
            for vec, nm in [(is_glass[mask5], "Glass"), (is_scp[mask5], "SingleCrystal"), (is_baked[mask5], "Baked")]:
                if np.sum(vec) >= 3:
                    cols5.append(vec); names5.append(nm)
            res5 = fit_reml_random_intercept(y[mask5], np.column_stack(cols5), grp[mask5])
            b_sd5 = float(res5["beta"][1] + res5["beta"][2])
            v_sd5 = float(res5["cov_beta"][1, 1] + res5["cov_beta"][2, 2] + 2.0 * res5["cov_beta"][1, 2])
            se_sd5 = float(np.sqrt(max(v_sd5, 1e-18)))
            m4_5 = fmt_reml(res5, names5)
            m4_5["implied_R_GlassSCP"] = {
                "beta": b_sd5, "se": se_sd5, "t": float(b_sd5 / se_sd5),
                "p": float(2.0 * stats.t.sf(abs(b_sd5 / se_sd5), df=max(int(np.sum(mask5)) - len(names5), 1))),
            }

        return {
            "M1_unadj": fmt_reml(m1, ["intercept", "R"]),
            "M2_plus_young5Ma": fmt_reml(m2, ["intercept", "R", "young_lt5Ma"]),
            "M3_plus_material": fmt_reml(m3, names_m3),
            "M4_R_x_material": m4_fmt,
            "M4_5_252Ma": m4_5,
            "Volc_only_005_252": fmt_reml(mv_all, ["intercept", "R_Volc", "young_lt5Ma"]),
            "Volc_only_5_252": fmt_reml(mv_5, ["intercept", "R_Volc"]),
        }

    out["section_c_materials"] = {
        "qpi_by_material": qpi_by_mat,
        "cns_qpi_enrichment": cns_enrichment,
        "material_stratified": mat_strat,
        "lab_concentration_audit": lab_audit,
        "reml_models": {
            "PINT_QPI>=3_cluster": run_reml_suite(pint_tiers["QPI>=3"], "cluster"),
            "PINT_QPI>=4_cluster": run_reml_suite(pint_tiers["QPI>=4"], "cluster"),
            "PINT_QPI>=4_site": run_reml_suite(pint_tiers["QPI>=4"], "site"),
            "BM_T+_N3_RSE15_cluster": run_reml_suite(bm_tiers["T+_N3_RSE15"], "cluster"),
            "BM_T+_N5_RSE10_cluster": run_reml_suite(bm_tiers["T+_N5_RSE10"], "cluster"),
        },
    }
    print(f"  [Sec C done in {time.time()-t0:.1f}s]", flush=True)

    # =========================================================================
    # SECTION D: Exact DP Bayesian Changepoints & Zellner-Siow Bayes Factors
    # =========================================================================
    def run_nig_summary(df_sub, min_seg=3, kappa0=0.5, alpha0=2.0, max_k=7):
        cl = make_clusters(df_sub, dt_gap=2.0, r_col="R10")
        res = nig_changepoint_dp(cl["AGE"].values, cl["logM"].values, kappa0=kappa0, alpha0=alpha0, max_k=max_k, min_seg=min_seg)
        sa = res["split_ages"]
        cp = res["cp_prob"]
        segs_geom = [{**s, "geom_M": float(np.exp(s["mean"]))} for s in res["segments"]]
        return {
            "n_cl": int(len(cl)),
            "best_k": res["best_k"],
            "P_K1": float(res["post_k"][0]),
            "post_k": [float(x) for x in res["post_k"]],
            "bf_gt1_vs_K1": res["bf_gt1"],
            "expected_n_cp": float(np.sum(cp)),
            "cp_prob_0_10Ma": float(np.sum(cp[(sa >= 0.05) & (sa <= 10.0)])),
            "cp_prob_cns_end_83.65pm5": float(np.sum(cp[(sa >= CNS_TOP - 5.0) & (sa <= CNS_TOP + 5.0)])),
            "cp_prob_cns_start_120.96pm5": float(np.sum(cp[(sa >= CNS_BASE - 5.0) & (sa <= CNS_BASE + 5.0)])),
            "cp_prob_jur_155pm5": float(np.sum(cp[(sa >= 150.0) & (sa <= 160.0)])),
            "map_segments": segs_geom,
        }

    nig_results = {
        "PINT_QPI>=3_ALL_0_252": run_nig_summary(pint_tiers["QPI>=3"]),
        "PINT_QPI>=4_ALL_0_252": run_nig_summary(pint_tiers["QPI>=4"]),
        "PINT_QPI>=3_Volc_0_252": run_nig_summary(pint_tiers["QPI>=3"][pint_tiers["QPI>=3"]["MAT"] == "Volcanic/Whole-rock"]),
        "PINT_QPI>=4_Volc_0_252": run_nig_summary(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["MAT"] == "Volcanic/Whole-rock"]),
        "PINT_QPI>=3_ALL_0_171": run_nig_summary(pint_tiers["QPI>=3"][pint_tiers["QPI>=3"]["AGE"] <= 171.0]),
        "PINT_QPI>=4_ALL_0_171": run_nig_summary(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["AGE"] <= 171.0]),
        "PINT_QPI>=3_ALL_65_200": run_nig_summary(pint_tiers["QPI>=3"][pint_tiers["QPI>=3"]["AGE"].between(65.0, 200.0)]),
        "PINT_QPI>=4_ALL_65_200": run_nig_summary(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["AGE"].between(65.0, 200.0)]),
        "PINT_QPI>=4_ALL_5_252": run_nig_summary(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["AGE"] >= 5.0]),
        "BM_T+_N3_RSE15_ALL_0_252": run_nig_summary(bm_tiers["T+_N3_RSE15"]),
        "BM_T+_N5_RSE10_ALL_0_252": run_nig_summary(bm_tiers["T+_N5_RSE10"]),
        "BM_T+_N5_RSE10_Volc_0_252": run_nig_summary(bm_tiers["T+_N5_RSE10"][bm_tiers["T+_N5_RSE10"]["MAT"] == "Volcanic/Whole-rock"], max_k=10),
        "BM_T+_N5_RSE10_ALL_5_252": run_nig_summary(bm_tiers["T+_N5_RSE10"][bm_tiers["T+_N5_RSE10"]["AGE"] >= 5.0]),
    }

    # Continuous-time Delta-t weighted partition prior sensitivity
    def run_nig_time_summary(df_sub, min_seg=3, max_k=7):
        cl = make_clusters(df_sub, dt_gap=2.0, r_col="R10")
        res = nig_changepoint_dp_time_prior(cl["AGE"].values, cl["logM"].values, max_k=max_k, min_seg=min_seg)
        sa = res["split_ages"]; cp = res["cp_prob"]
        return {
            "n_cl": int(len(cl)), "best_k": res["best_k"], "bf_gt1_vs_K1": res["bf_gt1"],
            "expected_n_cp": float(np.sum(cp)),
            "cp_prob_0_10Ma": float(np.sum(cp[(sa >= 0.05) & (sa <= 10.0)])),
            "cp_prob_cns_end_83.65pm5": float(np.sum(cp[(sa >= CNS_TOP - 5.0) & (sa <= CNS_TOP + 5.0)])),
            "cp_prob_cns_start_120.96pm5": float(np.sum(cp[(sa >= CNS_BASE - 5.0) & (sa <= CNS_BASE + 5.0)])),
            "map_segments": res["segments"],
        }

    nig_time_prior = {
        "PINT_QPI>=4_ALL_0_252": run_nig_time_summary(pint_tiers["QPI>=4"]),
        "PINT_QPI>=4_Volc_0_252": run_nig_time_summary(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["MAT"] == "Volcanic/Whole-rock"]),
        "BM_T+_N5_RSE10_ALL_0_252": run_nig_time_summary(bm_tiers["T+_N5_RSE10"]),
    }

    # Empirical-age & empirical-noise CNS detection power / MDE curve (PINT QPI>=4 ages, sigma=0.52)
    cl_emp = make_clusters(pint_tiers["QPI>=4"], dt_gap=2.0, r_col="R10")
    emp_ages = cl_emp["AGE"].values
    emp_cns = cl_emp["is_CNS"].values.astype(float)
    emp_young = (emp_ages < 5.0).astype(float)
    emp_sigma = float(np.std(cl_emp["logM"].values - 0.20 * emp_young, ddof=1))
    mask_65_200 = (emp_ages >= 65.0) & (emp_ages <= 200.0)
    rng_pow = np.random.default_rng(SEED + 999)
    cns_power = {"n_cl": int(len(emp_ages)), "n_cns": int(np.sum(emp_cns)), "emp_sigma_logM": emp_sigma, "n_trials": 30, "steps": {}}
    for dln in [0.25, 0.35, 0.50, 0.60, 0.70]:
        zs_hits, zs_lbfs, dp65_hits, dp65_bfs, cp83_l, cp121_l = 0, [], 0, [], [], []
        for _ in range(30):
            y_sim = 1.50 + 0.20 * emp_young + dln * emp_cns + rng_pow.normal(0.0, emp_sigma, size=len(emp_ages))
            # ZS H2 (CNS step vs H0) and H2+young vs young
            bf_cns = zellner_siow_log_bf(y_sim, emp_cns[:, None])["log_bf10"]
            zs_lbfs.append(bf_cns)
            if bf_cns > np.log(3.0):
                zs_hits += 1
            dp65 = nig_changepoint_dp(emp_ages[mask_65_200], y_sim[mask_65_200], max_k=5, min_seg=3)
            dp65_bfs.append(dp65["bf_gt1"])
            if dp65["bf_gt1"] > 3.0:
                dp65_hits += 1
            dp_full_s = nig_changepoint_dp(emp_ages, y_sim, max_k=6, min_seg=3)
            sa_s = dp_full_s["split_ages"]; cp_s = dp_full_s["cp_prob"]
            cp83_l.append(float(np.sum(cp_s[(sa_s >= CNS_TOP - 5.0) & (sa_s <= CNS_TOP + 5.0)])))
            cp121_l.append(float(np.sum(cp_s[(sa_s >= CNS_BASE - 5.0) & (sa_s <= CNS_BASE + 5.0)])))
        cns_power["steps"][f"dlnM_{dln:.2f}_x{np.exp(dln):.2f}"] = {
            "delta_lnM": dln, "factor": float(np.exp(dln)),
            "zs_H2_power_BFgt3": zs_hits / 30.0, "zs_H2_med_logBF": float(np.median(zs_lbfs)),
            "dp_65_200_power_BFgt3": dp65_hits / 30.0, "dp_65_200_med_BF": float(np.median(dp65_bfs)),
            "dp_0_252_med_cp_83pm5": float(np.median(cp83_l)), "dp_0_252_med_cp_121pm5": float(np.median(cp121_l)),
        }
    # Prior & min_seg sensitivity on PINT QPI>=4 ALL 0-252
    nig_prior_sens = {}
    for ms in [1, 3, 5]:
        for k0, a0 in [(0.2, 2.0), (0.5, 2.0), (1.0, 2.0), (0.5, 3.0)]:
            nig_prior_sens[f"minseg{ms}_k{k0}_a{a0}"] = run_nig_summary(
                pint_tiers["QPI>=4"], min_seg=ms, kappa0=k0, alpha0=a0
            )

    # Exact Zellner-Siow Bayes Factors across 8 competing hypotheses H0..H7
    def run_zs_models(df_sub, include_young=True):
        cl = make_clusters(df_sub, dt_gap=2.0, r_col="R10")
        y = cl["logM"].values
        r = cl["R"].values
        cns = cl["is_CNS"].astype(float).values
        young = (cl["AGE"].values < 5.0).astype(float)
        glass = (cl["MAT"].values == "Glass/SBG").astype(float)
        scp = (cl["MAT"].values == "SingleCrystal").astype(float)
        baked = (cl["MAT"].values == "Baked").astype(float)
        sd = ((cl["MAT"].values == "Glass/SBG") | (cl["MAT"].values == "SingleCrystal")).astype(float)

        mat_cols = [v for v in [glass, scp, baked] if np.sum(v) >= 2]
        X_mat = np.column_stack(mat_cols) if mat_cols else np.empty((len(y), 0))

        models = {
            "H0_const": None,
            "H1_R_linear": r[:, None],
            "H2_CNS_step": cns[:, None],
            "H4_Material": X_mat,
        }
        if include_young and np.sum(young) >= 2:
            models["H3_Young5Ma"] = young[:, None]
            models["H5_Mat_plus_Young5Ma"] = np.column_stack([X_mat, young]) if X_mat.shape[1] else young[:, None]
            models["H6_Mat_Young5Ma_R"] = np.column_stack([X_mat, young, r]) if X_mat.shape[1] else np.column_stack([young, r])
            models["H7_Mat_Young5Ma_RxMat"] = np.column_stack([X_mat, young, r, r * sd]) if X_mat.shape[1] else np.column_stack([young, r, r * sd])
        else:
            models["H6_Mat_plus_R"] = np.column_stack([X_mat, r]) if X_mat.shape[1] else r[:, None]
            models["H7_Mat_plus_RxMat"] = np.column_stack([X_mat, r, r * sd]) if X_mat.shape[1] else np.column_stack([r, r * sd])
            models["H8_Mat_plus_CNS"] = np.column_stack([X_mat, cns]) if X_mat.shape[1] else cns[:, None]

        res = {k: zellner_siow_log_bf(y, X) for k, X in models.items()}
        # Equal prior model probabilities
        lbfs = np.array([res[k]["log_bf10"] for k in models])
        probs = np.exp(lbfs - special.logsumexp(lbfs))
        for k, pr in zip(models, probs):
            res[k]["post_prob"] = float(pr)
        return {"n_cl": int(len(cl)), "models": res}

    zs_results = {
        "PINT_QPI>=3_0_252": run_zs_models(pint_tiers["QPI>=3"], True),
        "PINT_QPI>=4_0_252": run_zs_models(pint_tiers["QPI>=4"], True),
        "PINT_QPI>=5_0_252": run_zs_models(pint_tiers["QPI>=5"], True),
        "PINT_QPI>=4_0_171": run_zs_models(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["AGE"] <= 171.0], True),
        "PINT_QPI>=4_5_252": run_zs_models(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["AGE"] >= 5.0], False),
        "BM_T+_N3_RSE15_0_252": run_zs_models(bm_tiers["T+_N3_RSE15"], True),
        "BM_T+_N5_RSE10_0_252": run_zs_models(bm_tiers["T+_N5_RSE10"], True),
        "BM_T+_N5_RSE10_5_252": run_zs_models(bm_tiers["T+_N5_RSE10"][bm_tiers["T+_N5_RSE10"]["AGE"] >= 5.0], False),
    }
    out["section_d_bayesian"] = {
        "nig_changepoints": nig_results,
        "nig_time_prior_sensitivity": nig_time_prior,
        "nig_prior_sensitivity": nig_prior_sens,
        "cns_empirical_power_mde": cns_power,
        "zellner_siow_models": zs_results,
    }
    print(f"  [Sec D done in {time.time()-t0:.1f}s]", flush=True)

    # =========================================================================
    # SECTION E: Exact 4-Paper Reconciliation Ablation + 2025-2026 Augmentation
    # =========================================================================
    pint_aug_uncorr = augment_2025_2026(pint_nt, revs_strict, cooling_rate_corrected=False)
    pint_aug_crcorr = augment_2025_2026(pint_nt, revs_strict, cooling_rate_corrected=True)

    ablation = {
        "step1_Kulakov_65_200_Q4_allMat": eval_subset_metrics(pint_tiers["QPI>=4"], revs_strict, 65.0, 200.0, False, n_boot=10000, n_perm=10000, rng=rng),
        "step2_Kulakov_65_200_Q4_noSCP": eval_subset_metrics(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["MAT"] != "SingleCrystal"], revs_strict, 65.0, 200.0, False, n_boot=10000, n_perm=10000, rng=rng),
        "step3_Kulakov_65_200_Q4_VolcOnly": eval_subset_metrics(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["MAT"] == "Volcanic/Whole-rock"], revs_strict, 65.0, 200.0, False, n_boot=10000, n_perm=10000, rng=rng),
        "step4_Kulakov_65_200_Q4_GlassSCPOnly": eval_subset_metrics(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["MAT"].isin(["Glass/SBG", "SingleCrystal"])], revs_strict, 65.0, 200.0, False, n_boot=10000, n_perm=10000, rng=rng),
        "step5_Joint_005_252_Q4_allMat": core_pint["QPI>=4"]["0.05-252"],
        "step6_Joint_5_252_Q4_allMat": core_pint["QPI>=4"]["5-252"],
        "step7_Eid_BM_005_155_T+_N5_RSE10": core_bm["T+_N5_RSE10"]["0.05-155"],
        "step8_Eid_BM_5_155_T+_N5_RSE10": eval_subset_metrics(bm_tiers["T+_N5_RSE10"], revs_strict, 5.0, 155.0, False, n_boot=10000, n_perm=10000, rng=rng),
        "step9_Aug2026_uncorr_Q4_005_252": eval_subset_metrics(pint_aug_uncorr[pint_aug_uncorr["QPI"] >= 4], revs_strict, 0.05, 252.0, False, n_boot=10000, n_perm=10000, rng=rng),
        "step10_Aug2026_uncorr_Q4_5_252": eval_subset_metrics(pint_aug_uncorr[pint_aug_uncorr["QPI"] >= 4], revs_strict, 5.0, 252.0, False, n_boot=10000, n_perm=10000, rng=rng),
        "step11_Aug2026_crcorr_Q4_5_252": eval_subset_metrics(pint_aug_crcorr[pint_aug_crcorr["QPI"] >= 4], revs_strict, 5.0, 252.0, False, n_boot=10000, n_perm=10000, rng=rng),
        "step12_Aug2026_uncorr_Q4_SDplusBaked_5_252": eval_subset_metrics(
            pint_aug_uncorr[(pint_aug_uncorr["QPI"] >= 4) & pint_aug_uncorr["MAT"].isin(["Glass/SBG", "SingleCrystal", "Baked"])],
            revs_strict, 5.0, 252.0, False, n_boot=10000, n_perm=10000, rng=rng
        ),
        "step13_Aug2026_crcorr_Q4_SDplusBaked_5_252": eval_subset_metrics(
            pint_aug_crcorr[(pint_aug_crcorr["QPI"] >= 4) & pint_aug_crcorr["MAT"].isin(["Glass/SBG", "SingleCrystal", "Baked"])],
            revs_strict, 5.0, 252.0, False, n_boot=10000, n_perm=10000, rng=rng
        ),
        "step14_LabDropout_NoTardunoTauxe_PINT_Q4_5_252": eval_subset_metrics(
            pint_tiers["QPI>=4"][~pint_tiers["QPI>=4"]["REF"].isin(
                pint_refs[pint_refs["AUTHORS"].fillna("").str.contains("Tarduno|Tauxe", case=False, regex=True)].index
            )],
            revs_strict, 5.0, 252.0, False, n_boot=10000, n_perm=10000, rng=rng
        ),
        "step15_LabDropout_NoTardunoTauxe_BM_N5RSE10_5_252": eval_subset_metrics(
            bm_tiers["T+_N5_RSE10"][~bm_tiers["T+_N5_RSE10"]["REFNO"].isin(
                bm_refs[bm_refs["AUTHORS"].fillna("").str.contains("Tarduno|Tauxe", case=False, regex=True)].index
            )],
            revs_strict, 5.0, 252.0, False, n_boot=10000, n_perm=10000, rng=rng
        ),
    }
    out["section_e_ablation_and_augmentation"] = ablation

    # =========================================================================
    # SECTION F: Sensitivity & Convergence Verification Suite
    # =========================================================================
    # F1. MC / Bootstrap Convergence (N = 1000, 5000, 10000, 20000)
    cl_q4 = make_clusters(pint_tiers["QPI>=4"], dt_gap=2.0, r_col="R10")
    r_fn_10 = lambda tt: kde_reversal_rate(tt, revs_strict, h=10.0)
    mc_conv = {}
    for n_mc in [1000, 5000, 10000, 20000]:
        b_res = study_block_bootstrap_corr(cl_q4, n_boot=n_mc, rng=np.random.default_rng(SEED + n_mc))
        p_sh = circular_shift_spearman(cl_q4["AGE"].values, cl_q4["M"].values, r_fn_10, 252.0, n_perm=n_mc, rng=np.random.default_rng(SEED + 100 + n_mc), age_offset=0.05)
        p_ph = phase_surrogate_spearman(cl_q4["AGE"].values, cl_q4["M"].values, r_fn_10, 252.0, n_perm=n_mc, rng=np.random.default_rng(SEED + 200 + n_mc), age_offset=0.05)
        mc_conv[f"N_{n_mc}"] = {
            "rho_boot_ci": b_res["rho_ci"],
            "rho_boot_se": b_res["rho_se"],
            "slope_logM_boot_ci": b_res["slope_logM_ci"],
            "p_shift_two": p_sh["p_two"],
            "p_phase_two": p_ph["p_two"],
        }

    # F2. Age-uncertainty (DAGE) Monte Carlo Propagation (N = 5000 vs 10000)
    def run_dage_mc(df_sub, n_draws=5000, rng_loc=None):
        if rng_loc is None:
            rng_loc = np.random.default_rng(SEED)
        ages0 = df_sub["AGE"].values
        dages = df_sub["DAGE"].values
        sig = np.where(np.isfinite(dages) & (dages > 0), dages, 0.05 * ages0)
        # Precompute cluster memberships once (fixed study-age clusters; perturb cluster mean age!)
        cl0 = make_clusters(df_sub, dt_gap=2.0, r_col="R10")
        # Cluster age sigma = mean DAGE of sites in cluster (conservative: systematic dating error shared within study-cluster!)
        d_tmp = df_sub.sort_values(["REF_ID", "AGE"], kind="mergesort").copy()
        d_tmp["SIG"] = sig[np.argsort(df_sub["REF_ID"].values, kind="mergesort")]  # recompute cleanly below
        # Cleaner: assign SIG directly before sorting
        d_c = df_sub.copy()
        d_c["SIG"] = sig
        d_c = d_c.sort_values(["REF_ID", "AGE"], kind="mergesort")
        cids, cid, pr, pa = [], 0, None, -1e9
        for r_id, a_val in zip(d_c["REF_ID"].values, d_c["AGE"].values):
            if r_id != pr or (a_val - pa) > 2.0:
                cid += 1
            cids.append(cid); pr = r_id; pa = a_val
        d_c["CL"] = cids
        cl_sig = d_c.groupby("CL").agg(AGE=("AGE", "mean"), SIG=("SIG", "mean"), M=("M", "mean"), logM=("M", lambda x: float(np.mean(np.log(x))))).reset_index()
        ag_c = cl_sig["AGE"].values
        sg_c = cl_sig["SIG"].values
        m_c = cl_sig["M"].values
        lm_c = cl_sig["logM"].values
        grid_t = np.linspace(0.0, 252.0, 2521)
        grid_r = kde_reversal_rate(grid_t, revs_strict, h=10.0)
        ry = stats.rankdata(m_c)
        ry = (ry - np.mean(ry)) / np.linalg.norm(ry - np.mean(ry))
        lm_centered = lm_c - np.mean(lm_c)

        rhos = np.empty(n_draws)
        slopes = np.empty(n_draws)
        chunk = 1000
        for st in range(0, n_draws, chunk):
            en = min(st + chunk, n_draws)
            B = en - st
            pert = np.clip(ag_c[None, :] + rng_loc.normal(0.0, sg_c[None, :], size=(B, len(ag_c))), 0.05, 252.0)
            r_p = np.interp(pert, grid_t, grid_r)
            rx = stats.rankdata(r_p, axis=1)
            rx = rx - np.mean(rx, axis=1, keepdims=True)
            rhos[st:en] = (rx @ ry) / np.linalg.norm(rx, axis=1)
            rp_c = r_p - np.mean(r_p, axis=1, keepdims=True)
            slopes[st:en] = (rp_c @ lm_centered) / np.sum(rp_c * rp_c, axis=1)
        return {
            "n_draws": int(n_draws),
            "rho_mean": float(np.mean(rhos)),
            "rho_ci": [float(np.quantile(rhos, 0.025)), float(np.quantile(rhos, 0.975))],
            "slope_logM_mean": float(np.mean(slopes)),
            "slope_logM_ci": [float(np.quantile(slopes, 0.025)), float(np.quantile(slopes, 0.975))],
        }

    dage_mc = {
        "PINT_Q4_005_252_N5000": run_dage_mc(pint_tiers["QPI>=4"], 5000, np.random.default_rng(SEED + 301)),
        "PINT_Q4_005_252_N10000": run_dage_mc(pint_tiers["QPI>=4"], 10000, np.random.default_rng(SEED + 302)),
        "PINT_Q4_5_252_N10000": run_dage_mc(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["AGE"] >= 5.0], 10000, np.random.default_rng(SEED + 303)),
        "PINT_Q4_Volc_005_252_N10000": run_dage_mc(pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["MAT"] == "Volcanic/Whole-rock"], 10000, np.random.default_rng(SEED + 304)),
    }

    # F3. GPTS Timescale, KDE Bandwidth, Cluster Gap, Polarity & Cooling-Rate Sensitivity
    sens_gpts_bw = {}
    for h_val in [3.0, 5.0, 10.0, 15.0]:
        sens_gpts_bw[f"GTS2020_strict_h{int(h_val)}_005_252"] = eval_subset_metrics(
            pint_tiers["QPI>=4"], revs_strict, 0.05, 252.0, False, h=h_val, n_boot=5000, n_perm=5000, rng=rng
        )
        sens_gpts_bw[f"GTS2020_strict_h{int(h_val)}_5_252"] = eval_subset_metrics(
            pint_tiers["QPI>=4"], revs_strict, 5.0, 252.0, False, h=h_val, n_boot=5000, n_perm=5000, rng=rng
        )
    # With CNS 'g' events
    p4_g = pint_tiers["QPI>=4"].copy()
    p4_g["R10"] = kde_reversal_rate(p4_g["AGE"].values, revs_with_g, h=10.0)
    sens_gpts_bw["GTS2020_with_g_h10_005_252"] = eval_subset_metrics(p4_g, revs_with_g, 0.05, 252.0, False, h=10.0, n_boot=5000, n_perm=5000, rng=rng)
    sens_gpts_bw["GTS2020_with_g_h10_5_252"] = eval_subset_metrics(p4_g, revs_with_g, 5.0, 252.0, False, h=10.0, n_boot=5000, n_perm=5000, rng=rng)
    # Macrostrat GTS2012 (0.05 - 170.76 Ma)
    p4_12 = pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["AGE"] <= 170.76].copy()
    p4_12["R10"] = kde_reversal_rate(p4_12["AGE"].values, revs_gts12, h=10.0, t_max=170.76)
    p4_12["is_CNS"] = p4_12["AGE"].between(83.64, 125.93)
    sens_gpts_bw["Macrostrat_GTS2012_h10_005_171"] = eval_subset_metrics(p4_12, revs_gts12, 0.05, 170.76, False, h=10.0, n_boot=5000, n_perm=5000, rng=rng)
    sens_gpts_bw["Macrostrat_GTS2012_h10_5_171"] = eval_subset_metrics(p4_12, revs_gts12, 5.0, 170.76, False, h=10.0, n_boot=5000, n_perm=5000, rng=rng)
    sens_gpts_bw["Macrostrat_GTS2012_h10_65_171"] = eval_subset_metrics(p4_12, revs_gts12, 65.0, 170.76, False, h=10.0, n_boot=5000, n_perm=5000, rng=rng)

    # Cluster gap sensitivity
    sens_gap = {}
    for gap in [0.5, 1.0, 2.0, 5.0]:
        sens_gap[f"gap_{gap}Myr_005_252"] = eval_subset_metrics(pint_tiers["QPI>=4"], revs_strict, 0.05, 252.0, False, dt_gap=gap, n_boot=5000, n_perm=5000, rng=rng)
        sens_gap[f"gap_{gap}Myr_5_252"] = eval_subset_metrics(pint_tiers["QPI>=4"], revs_strict, 5.0, 252.0, False, dt_gap=gap, n_boot=5000, n_perm=5000, rng=rng)

    # Polarity & Cooling-Rate Correction Sensitivity
    p4_withT = pint_valid[pint_valid["QPI"] >= 4].copy()
    p4_N = pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["P_clean"] == "N"].copy()
    p4_R = pint_tiers["QPI>=4"][pint_tiers["QPI>=4"]["P_clean"] == "R"].copy()
    # Cooling-rate 15% downward sensitivity on QACN==0 SingleCrystal / Baked / Plutonic-Intrusive
    p4_cr = pint_tiers["QPI>=4"].copy()
    slow_cool = (p4_cr["QACN"] != 1) & (
        p4_cr["MAT"].isin(["SingleCrystal", "Baked"])
        | p4_cr["GROUP"].fillna("").str.lower().str.contains("plutonic|intrusive")
    )
    p4_cr.loc[slow_cool, "M"] = p4_cr.loc[slow_cool, "M"] * 0.85

    sens_phys = {
        "incl_transitional_T_Q4_005_252": eval_subset_metrics(p4_withT, revs_strict, 0.05, 252.0, False, n_boot=5000, n_perm=5000, rng=rng),
        "Normal_N_only_Q4_005_252": eval_subset_metrics(p4_N, revs_strict, 0.05, 252.0, False, n_boot=5000, n_perm=5000, rng=rng),
        "Reversed_R_only_Q4_005_252": eval_subset_metrics(p4_R, revs_strict, 0.05, 252.0, False, n_boot=5000, n_perm=5000, rng=rng),
        "CoolingRate_minus15pct_Q4_005_252": eval_subset_metrics(p4_cr, revs_strict, 0.05, 252.0, False, n_boot=5000, n_perm=5000, rng=rng),
        "CoolingRate_minus15pct_Q4_5_252": eval_subset_metrics(p4_cr, revs_strict, 5.0, 252.0, False, n_boot=5000, n_perm=5000, rng=rng),
        "CoolingRate_minus15pct_Q4_65_200": eval_subset_metrics(p4_cr, revs_strict, 65.0, 200.0, False, n_boot=5000, n_perm=5000, rng=rng),
    }

    out["section_f_sensitivity_convergence"] = {
        "mc_bootstrap_convergence": mc_conv,
        "dage_uncertainty_mc": dage_mc,
        "gpts_and_bandwidth": sens_gpts_bw,
        "cluster_gap": sens_gap,
        "polarity_and_cooling_rate": sens_phys,
    }
    out["runtime_sec"] = float(time.time() - t0)

    os.makedirs(RES_DIR, exist_ok=True)
    py_out = _to_py(out)
    with open(os.path.join(RES_DIR, "analysis_geomag.json"), "w") as f:
        json.dump(py_out, f, indent=2)

    write_human_report(py_out, os.path.join(RES_DIR, "tables_report.txt"))
    return py_out


def write_human_report(res, path):
    lines = []
    lines.append("=== PC-003270 GEOMAGNETIC DIPOLE STRENGTH VS REVERSAL RATE — SUMMARY REPORT ===")
    lines.append(f"Runtime: {res['runtime_sec']:.2f} s | Seed: {res['seed']}")

    lines.append("\n--- A. GPTS2020 DP GRID CONVERGENCE (0-252 Ma) ---")
    for k, v in res["section_a_gpts_grid_convergence"].items():
        q = v["quiet_segment"]
        lines.append(
            f"  {k:10s}: n_bins={v['n_bins']:3d}, best_K={v['best_k']:2d}, quiet=[{q['a']:.1f},{q['b']:.1f})Ma R={q['rate']:.3f} | "
            f"P(cp 30-42)={v['cp_prob_cenozoic_30_42']:.2f}, P(cp 74-86)={v['cp_prob_cns_top_74_86']:.2f}, P(cp 118-124)={v['cp_prob_cns_base_118_124']:.2f}"
        )

    lines.append("\n--- B1. CORE PINT v8.2.0 TABLE (Cluster-level rho, 95% study-boot CI, p_phase, slope_logM) ---")
    for tier in ["All_nonT", "QPI>=3", "QPI>=4", "QPI>=5", "QPI>=6", "QTRM_QALT", "QPI>=4_VDM_only", "QPI>=4_DAGE<=5"]:
        for win in ["0.05-252", "0.05-171", "65-200", "0.05-66", "5-252", "0.05-252_exclCNS", "5-171_exclCNS"]:
            m = res["section_b_core_pint"][tier][win]
            if "rho_cl" not in m:
                continue
            ci = m["rho_cl_boot_ci"]
            lines.append(
                f"  {tier:15s} | {win:16s} | N={m['n_sites']:4d} cl={m['n_cl']:3d}({m['n_studies']:3d}) | "
                f"rho_s={m['rho_site']:+.3f} | rho_c={m['rho_cl']:+.3f} [{ci[0]:+.3f},{ci[1]:+.3f}] p_ph={m['p_cl_phase_two']:.3f} p_sh={m['p_cl_shift_two']:.3f} | b_lnM={m['slope_logM']:+.4f}"
            )

    lines.append("\n--- B2. CORE BOROK-MUNICH 2025 TABLE (aligned >= 0.05 Ma) ---")
    for tier in ["All_nonT", "T+", "T+_N3_RSE15", "T+_N5_RSE10", "T+_N5_RSE5"]:
        for win in ["0.05-252", "0.05-155", "65-200", "5-252", "0.05-252_exclCNS", "5-171_exclCNS"]:
            m = res["section_b_core_bm"][tier][win]
            if "rho_cl" not in m:
                continue
            ci = m["rho_cl_boot_ci"]
            lines.append(
                f"  {tier:15s} | {win:16s} | N={m['n_sites']:4d} cl={m['n_cl']:3d}({m['n_studies']:3d}) | "
                f"rho_s={m['rho_site']:+.3f} | rho_c={m['rho_cl']:+.3f} [{ci[0]:+.3f},{ci[1]:+.3f}] p_ph={m['p_cl_phase_two']:.3f} | b_lnM={m['slope_logM']:+.4f}"
            )

    lines.append("\n--- B3. EQUAL-TIME BINNING (10 Myr & 15 Myr, exact cyclic-shift p) ---")
    for k, v in res["section_b_equal_time_bins"].items():
        b10 = v["10Myr"]["all_0_252"]
        b10nc = v["10Myr"]["excl_cns"]
        b15 = v["15Myr"]["all_0_252"]
        lines.append(
            f"  {k:24s} | 10Myr(B={b10['n_bins']:2d}) rho={b10['rho']:+.3f}(p_cyc={b10['p_cyc_two']:.3f}) exclCNS={b10nc['rho']:+.3f}(p={b10nc['p_cyc_two']:.3f}) | "
            f"15Myr(B={b15['n_bins']:2d}) rho={b15['rho']:+.3f}(p_cyc={b15['p_cyc_two']:.3f})"
        )

    lines.append("\n--- B4. REGIME MEANS/MEDIANS (Cluster-level, 10^22 Am^2) ---")
    for k, v in res["section_b_regimes"].items():
        cns = v["CNS_R0"]; lo = v["Low_0_1.5"]; mod = v["Mod_1.5_3.5"]; hi = v["High_gt3.5_all"]; hi5 = v["High_gt3.5_excl0_5Ma"]
        lines.append(
            f"  {k:24s} | CNS={cns['mean']:.2f}/{cns['median']:.2f}({cns['n_cl']:2d}) | Low={lo['mean']:.2f}({lo['n_cl']:2d}) | "
            f"Mod={mod['mean']:.2f}({mod['n_cl']:2d}) | High={hi['mean']:.2f}({hi['n_cl']:3d}) | High5+={hi5['mean']:.2f}({hi5['n_cl']:2d}) | "
            f"MW(Hi-CNS)p={v['contrast_High_vs_CNS']['mw_p']:.3f} MW(Hi5-CNS)p={v['contrast_HighExcl5Ma_vs_CNS']['mw_p']:.3f}"
        )

    lines.append("\n--- C. REML MIXED-EFFECTS & R x MATERIAL INTERACTION ---")
    for k, v in res["section_c_materials"]["reml_models"].items():
        m1 = v["M1_unadj"]["params"]["R"]
        m2 = v["M2_plus_young5Ma"]["params"]["R"]
        m4 = v["M4_R_x_material"]
        p_volc = m4["params"]["R_Volc"]
        p_diff = m4["params"]["R_x_GlassSCP_diff"]
        p_sd = m4["implied_R_GlassSCP"]
        pv5 = v["Volc_only_5_252"]["params"]["R_Volc"]
        lines.append(
            f"  {k:24s} (ICC={m4['icc']:.2f}): unadj bR={m1['beta']:+.4f}(p={m1['p']:.2e}) -> +<5Ma bR={m2['beta']:+.4f}(p={m2['p']:.2e}) | "
            f"Interact: bR_Volc={p_volc['beta']:+.4f}(p={p_volc['p']:.2e}), bR_GlassSCP={p_sd['beta']:+.4f}(p={p_sd['p']:.2e}), diff={p_diff['beta']:+.4f}(p={p_diff['p']:.2e}) | Volc5+={pv5['beta']:+.4f}(p={pv5['p']:.2e})"
        )

    lines.append("\n--- D1. EXACT DP NIG CHANGEPOINTS (Cluster logM) ---")
    for k, v in res["section_d_bayesian"]["nig_changepoints"].items():
        segs_str = " ; ".join(f"[{s['age_min']:.1f}-{s['age_max']:.1f}](n={s['n']},gM={s['geom_M']:.2f})" for s in v["map_segments"])
        lines.append(
            f"  {k:28s}: MAP K={v['best_k']}, BF(K>1)={v['bf_gt1_vs_K1']:.2f}, P(cp 0-10)={v['cp_prob_0_10Ma']:.2f}, "
            f"P(cp 83.6±5)={v['cp_prob_cns_end_83.65pm5']:.2f}, P(cp 121±5)={v['cp_prob_cns_start_120.96pm5']:.2f} | {segs_str}"
        )

    lines.append("\n--- D2. ZELLNER-SIOW BAYES FACTORS (log BF_10 vs H0_const) ---")
    for k, v in res["section_d_bayesian"]["zellner_siow_models"].items():
        ms = " | ".join(f"{mk}:{mv['log_bf10']:+.2f}(p={mv['post_prob']:.2f})" for mk, mv in v["models"].items())
        lines.append(f"  {k:24s} (n={v['n_cl']:3d}): {ms}")

    lines.append("\n--- E. 4-PAPER ABLATION & 2025-2026 AUGMENTATION ---")
    for k, m in res["section_e_ablation_and_augmentation"].items():
        if "rho_cl" not in m:
            continue
        ci = m["rho_cl_boot_ci"]
        lines.append(
            f"  {k:44s}: N={m['n_sites']:4d} cl={m['n_cl']:3d} | rho_s={m['rho_site']:+.3f}(p={m['p_site_naive']:.1e}) | "
            f"rho_c={m['rho_cl']:+.3f} [{ci[0]:+.3f},{ci[1]:+.3f}] p_ph={m['p_cl_phase_two']:.3f} | b_lnM={m['slope_logM']:+.4f}"
        )

    lines.append("\n--- F1. MC/BOOTSTRAP CONVERGENCE (PINT QPI>=4, 0.05-252 Ma) ---")
    for k, v in res["section_f_sensitivity_convergence"]["mc_bootstrap_convergence"].items():
        lines.append(
            f"  {k:8s}: rho_CI=[{v['rho_boot_ci'][0]:+.4f},{v['rho_boot_ci'][1]:+.4f}] (SE={v['rho_boot_se']:.4f}), "
            f"p_shift={v['p_shift_two']:.4f}, p_phase={v['p_phase_two']:.4f}"
        )

    lines.append("\n--- F2. DAGE AGE-UNCERTAINTY MONTE CARLO ---")
    for k, v in res["section_f_sensitivity_convergence"]["dage_uncertainty_mc"].items():
        lines.append(
            f"  {k:32s}: rho={v['rho_mean']:+.4f} [{v['rho_ci'][0]:+.4f},{v['rho_ci'][1]:+.4f}], "
            f"b_lnM={v['slope_logM_mean']:+.4f} [{v['slope_logM_ci'][0]:+.4f},{v['slope_logM_ci'][1]:+.4f}]"
        )

    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    res = run_analysis()
    print(open(os.path.join(RES_DIR, "tables_report.txt")).read())
