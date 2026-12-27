#!/usr/bin/env python3
"""Offline analysis for PC-014661:
Contribution of the changing forcing mix to time variation of historical climate feedback.

Reads ONLY local files inside data/ (zero network access, 1 CPU).
Outputs:
  - results_summary.json
  - fig1_agent_feedbacks_and_efficacies.png
  - fig2_exact_decomposition_timeseries.png
  - fig3_model_epoch_attribution.png
  - fig4_gf_mechanism_and_pattern.png
  - fig5_real_world_mc_and_convergence.png
  - fig6_salvi2023_mmm_and_volcanic_bridge.png
"""
import os, json, time, warnings
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.stats import pearsonr, spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore", category=RuntimeWarning, message="Mean of empty slice")

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
YEARS_HIST = np.arange(1850, 2015)  # 165 yr
N_HIST = len(YEARS_HIST)
AGENTS = ("hist-GHG", "hist-aer", "hist-nat")
VOLC_YEARS = {1883, 1884, 1885, 1902, 1903, 1904, 1963, 1964, 1965, 1982, 1983, 1984, 1991, 1992, 1993}
GFMIP_MAIN = ("cam4_warming", "cam5_both", "canesm5_both", "echam6_both", "gfdlam4_both", "hadcm3_both")
GFMIP_BRANCHES = ("cam5", "canesm5", "echam6", "gfdlam4", "hadcm3")
ZHOU_COMPS = ("NET", "PL", "LR", "WV", "CLD", "SWCLD", "LWCLD", "ALB", "RH", "TS")
OBS_SST_NAMES = ("ersst_v5", "cobe1", "cobe2", "hadisst", "kaplan")


# ---------------------------------------------------------------------------
# Grid & conservative regridding helpers (exact spherical area weights)
# ---------------------------------------------------------------------------
def sorted_cell_bounds(lat):
    mids = 0.5 * (lat[:-1] + lat[1:])
    b = np.empty((len(lat), 2), dtype=float)
    b[0, 0] = -90.0
    b[1:, 0] = mids
    b[:-1, 1] = mids
    b[-1, 1] = 90.0
    return np.clip(b, -90.0, 90.0)


def cell_area_frac(lat, lon):
    lb = sorted_cell_bounds(lat)
    w_lat = 0.5 * (np.sin(np.deg2rad(lb[:, 1])) - np.sin(np.deg2rad(lb[:, 0])))
    w = np.broadcast_to(w_lat[:, None], (len(lat), len(lon))) / float(len(lon))
    return w.copy()


def conservative_regrid_2d(src_lat, src_lon, src, tgt_lat, tgt_lon, min_valid_frac=0.5):
    sl = np.asarray(src_lat, float)
    so = np.asarray(src_lon, float)
    a = np.asarray(src, float)
    if sl[0] > sl[-1]:
        sl = sl[::-1]
        a = a[..., ::-1, :]
    so_w = np.mod(so, 360.0)
    ord_lon = np.argsort(so_w)
    so_w = so_w[ord_lon]
    a = a[..., :, ord_lon]

    sb = sorted_cell_bounds(sl)
    tb = sorted_cell_bounds(tgt_lat)
    ss, ts = np.sin(np.deg2rad(sb)), np.sin(np.deg2rad(tb))
    lo = np.maximum(ts[:, 0:1], ss[None, :, 0])
    hi = np.minimum(ts[:, 1:2], ss[None, :, 1])
    W_lat = np.maximum(0.0, hi - lo) / (ts[:, 1:2] - ts[:, 0:1])

    def lon_b(x):
        dl = np.median(np.diff(x))
        return np.column_stack([x - 0.5 * dl, x + 0.5 * dl])

    s_lb, t_lb = lon_b(so_w), lon_b(np.mod(tgt_lon, 360.0))
    W_lon = np.zeros((len(tgt_lon), len(so_w)), dtype=float)
    for sh in (-360.0, 0.0, 360.0):
        lo = np.maximum(t_lb[:, 0:1], (s_lb[:, 0] + sh)[None, :])
        hi = np.minimum(t_lb[:, 1:2], (s_lb[:, 1] + sh)[None, :])
        W_lon += np.maximum(0.0, hi - lo)
    W_lon /= (t_lb[:, 1:2] - t_lb[:, 0:1])

    ndim = a.ndim
    a3 = a[None] if ndim == 2 else a
    v = np.isfinite(a3).astype(float)
    z = np.where(np.isfinite(a3), a3, 0.0)
    num = np.einsum("ij,tjk,lk->til", W_lat, z, W_lon, optimize=True)
    den = np.einsum("ij,tjk,lk->til", W_lat, v, W_lon, optimize=True)
    out = np.where(den >= min_valid_frac, num / np.maximum(den, 1e-12), np.nan)
    return out[0] if ndim == 2 else out


def unpack_i16(arr, scale):
    a = np.asarray(arr, dtype=np.float32)
    out = a / float(scale)
    out[arr == -32768] = np.nan
    return out


# ---------------------------------------------------------------------------
# Exact Geoffroy 2-layer EBM solver (matrix exponential, linear per agent)
# ---------------------------------------------------------------------------
def run_2layer_ebm(F, cmix, cdeep, lamg, gamma_2l, eff, dt=1.0, n_sub=4):
    """Integrate:
      C * dT/dt   = F(t) + lamg * T - eff * gamma * (T - Td)
      Cd * dTd/dt = gamma * (T - Td)
    with piecewise-constant forcing F[i] over year i (step h = dt / n_sub).
    Note: feedback sign lamg < 0; TOA imbalance N = F + lamg*T - (eff - 1)*gamma*(T - Td).
    """
    A = np.array([
        [(lamg - eff * gamma_2l) / cmix, (eff * gamma_2l) / cmix],
        [gamma_2l / cdeep, -gamma_2l / cdeep],
    ], dtype=float)
    h = dt / float(n_sub)
    M = expm(A * h)
    # Exact particular integral for constant forcing f on step h: A^{-1}(M - I) B f
    B = np.array([1.0 / cmix, 0.0], dtype=float)
    p = np.linalg.solve(A, (M - np.eye(2)) @ B)
    x = np.zeros(2, dtype=float)
    n = len(F)
    T = np.empty(n, dtype=float)
    Td = np.empty(n, dtype=float)
    N = np.empty(n, dtype=float)
    for i in range(n):
        f = float(F[i])
        for _ in range(n_sub):
            x = M @ x + p * f
        T[i] = x[0]
        Td[i] = x[1]
        N[i] = f + lamg * x[0] - (eff - 1.0) * gamma_2l * (x[0] - x[1])
    return T, Td, N


# ---------------------------------------------------------------------------
# Statistical & decomposition helpers
# ---------------------------------------------------------------------------
def ols_slope(y, x):
    """Centered OLS slope Cov(y,x)/Var(x)."""
    xc = x - np.mean(x)
    denom = float(np.dot(xc, xc))
    if denom < 1e-18:
        return np.nan
    return float(np.dot(y - np.mean(y), xc) / denom)


def exact_ols_decomp(R_hist, T_hist, R_k, T_k, lam_bar, mask):
    """Exact closed-form OLS decomposition on window `mask`.
    Returns dict with exact closure |sum - lam_hist| < 1e-12 when Var(T_sum) > 0.
    """
    th = T_hist[mask]
    rh = R_hist[mask]
    ts = sum(T_k[a][mask] for a in AGENTS)
    rs = sum(R_k[a][mask] for a in AGENTS)
    tsc = ts - np.mean(ts)
    var_ts = float(np.dot(tsc, tsc))
    n = int(np.sum(mask))
    lam_hist = ols_slope(rh, th)
    if var_ts < 1e-14:
        return {"valid": False, "lam_hist": lam_hist, "var_ts": var_ts / max(n, 1)}
    lam_sum = float(np.dot(rs - np.mean(rs), tsc) / var_ts)
    s_w = {}
    lam_k = {}
    lam_mix = 0.0
    lam_intra = 0.0
    lam_intra_tot = 0.0
    for a in AGENTS:
        tk = T_k[a][mask]
        rk = R_k[a][mask]
        sk = float(np.dot(tk - np.mean(tk), tsc) / var_ts)
        lk = ols_slope(rk, tk)
        s_w[a] = sk
        lam_k[a] = lk
        lam_mix += sk * lam_bar[a]
        if np.isfinite(lk):
            lam_intra += sk * (lk - lam_bar[a])
        resid_k = rk - lam_bar[a] * tk
        lam_intra_tot += float(np.dot(resid_k - np.mean(resid_k), tsc) / var_ts)
    lam_cross = lam_intra_tot - lam_intra
    lam_nl = lam_hist - lam_sum
    err = abs((lam_mix + lam_intra + lam_cross + lam_nl) - lam_hist)
    return {
        "valid": True,
        "var_ts": var_ts / max(n, 1),
        "var_th": float(np.var(th)),
        "lam_hist": lam_hist,
        "lam_sum": lam_sum,
        "lam_mix": lam_mix,
        "lam_intra": lam_intra,
        "lam_cross": lam_cross,
        "lam_intra_tot": lam_intra_tot,
        "lam_nl": lam_nl,
        "s_w": s_w,
        "lam_k": lam_k,
        "s_sum": float(sum(s_w.values())),
        "closure_err": err,
    }


def exact_cum_decomp(R_hist, T_hist, R_k, T_k, lam_bar, m1, m0=None):
    """Exact cumulative-difference decomposition: mean(m1) - mean(m0) (or mean(m1) if m0 is None).
    Here lam_cross is identically 0!
    """
    def diff(x):
        return float(np.mean(x[m1]) - (np.mean(x[m0]) if m0 is not None else 0.0))

    dth, drh = diff(T_hist), diff(R_hist)
    dts = sum(diff(T_k[a]) for a in AGENTS)
    drs = sum(diff(R_k[a]) for a in AGENTS)
    if abs(dth) < 1e-6 or abs(dts) < 1e-6:
        return {"valid": False, "dT_hist": dth, "dT_sum": dts}
    lam_hist = drh / dth
    lam_sum = drs / dts
    omega = {}
    lam_k = {}
    lam_mix = 0.0
    lam_intra = 0.0
    for a in AGENTS:
        dtk, drk = diff(T_k[a]), diff(R_k[a])
        wk = dtk / dts
        omega[a] = wk
        lam_k[a] = (drk / dtk) if abs(dtk) > 1e-6 else np.nan
        lam_mix += wk * lam_bar[a]
        lam_intra += (drk - lam_bar[a] * dtk) / dts
    lam_nl = lam_hist - lam_sum
    err = abs((lam_mix + lam_intra + lam_nl) - lam_hist)
    return {
        "valid": True,
        "dT_hist": dth,
        "dT_sum": dts,
        "lam_hist": lam_hist,
        "lam_sum": lam_sum,
        "lam_mix": lam_mix,
        "lam_intra": lam_intra,
        "lam_nl": lam_nl,
        "omega": omega,
        "lam_k": lam_k,
        "omega_sum": float(sum(omega.values())),
        "closure_err": err,
    }


def smooth_nonvolc(x, years, win=5):
    """Boxcar smooth over non-volcanic years only; keeps volcanic years intact."""
    out = x.copy().astype(float)
    half = win // 2
    for i, y in enumerate(years):
        if int(y) in VOLC_YEARS:
            continue
        vals = [x[j] for j in range(max(0, i - half), min(len(x), i + half + 1)) if int(years[j]) not in VOLC_YEARS]
        if vals:
            out[i] = float(np.mean(vals))
    return out


def block_bootstrap_ci(x, block_len=5, n_boot=2000, rng=None, stat="mean"):
    """Circular moving-block bootstrap CI (5, 50, 95)."""
    if rng is None:
        rng = np.random.default_rng(14661)
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < block_len + 1:
        v = float(np.mean(x)) if n else np.nan
        return [v, v, v]
    nb = int(np.ceil(n / block_len))
    starts = rng.integers(0, n, size=(n_boot, nb))
    offsets = np.arange(block_len)[None, None, :]
    idx = (starts[:, :, None] + offsets) % n
    samp = x[idx.reshape(n_boot, nb * block_len)[:, :n]]
    if stat == "mean":
        vals = np.mean(samp, axis=1)
    elif stat == "std":
        vals = np.std(samp, axis=1, ddof=1)
    else:
        vals = np.median(samp, axis=1)
    return [float(q) for q in np.percentile(vals, [5, 50, 95])]


def split_normal_sample(best, p05, p95, size, rng):
    """Sample from asymmetric split-normal matching best (mode/median), p05, p95."""
    z = 1.6448536269514722
    sig_lo = (best - p05) / z
    sig_hi = (p95 - best) / z
    u = rng.standard_normal(size)
    return np.where(u < 0, best + u * sig_lo, best + u * sig_hi)


def gf_series(G_regrid, w_area, anom_3d, lat_mask=None):
    """Apply regridded intensive GF G (W m^-2 K^-1) to (T, nlat, nlon) SST anomalies."""
    m = np.isfinite(G_regrid) & np.isfinite(anom_3d[0])
    if lat_mask is not None:
        m = m & lat_mask
    # Handle time-varying NaNs cleanly without loop overhead when static
    Gw = np.where(m, G_regrid * w_area, 0.0)
    valid_t = np.isfinite(anom_3d) & m[None, :, :]
    a0 = np.where(valid_t, anom_3d, 0.0)
    dR = np.einsum("ij,tij->t", Gw, a0, optimize=True)
    # Also compute mean ocean SST over valid GF cells
    wt = np.where(valid_t, w_area[None, :, :], 0.0)
    denom_w = np.sum(wt, axis=(1, 2))
    dSST_mean = np.where(denom_w > 0, np.sum(wt * a0, axis=(1, 2)) / np.maximum(denom_w, 1e-12), np.nan)
    return dR, dSST_mean


def lookup_smith(df_smith, model, p_ref):
    """Return Smith et al. (2020) Table 2/4/5 row matching model and physics variant."""
    if model == "GISS-E2-1-G":
        key = f"GISS-E2-1-G {p_ref}"
        sub = df_smith[df_smith["model"] == key]
        if len(sub) == 0:
            sub = df_smith[df_smith["model"] == "GISS-E2-1-G p1"]
    else:
        sub = df_smith[df_smith["model"] == model]
    if len(sub) == 0:
        return None
    return sub.iloc[0].to_dict()


# ---------------------------------------------------------------------------
# Main analysis pipeline
# ---------------------------------------------------------------------------
def main():
    t_start = time.time()
    rng = np.random.default_rng(202614661)

    # Load offline bundle
    damip = np.load(os.path.join(DATA_DIR, "damip_bundle.npz"), allow_pickle=True)
    gf_raw = np.load(os.path.join(DATA_DIR, "gf_native.npz"))
    obs = np.load(os.path.join(DATA_DIR, "obs_sst_compact.npz"))
    df_ar6 = pd.read_csv(os.path.join(DATA_DIR, "AR6_ERF_1750-2019.csv"), index_col=0)
    df_eb = pd.read_csv(os.path.join(DATA_DIR, "ERF_best_1750-2024.csv"), index_col=0)
    df_eb.index = np.floor(df_eb.index).astype(int)
    df_p05 = pd.read_csv(os.path.join(DATA_DIR, "ERF_ssp245_pc05.csv"), index_col=0)
    df_p95 = pd.read_csv(os.path.join(DATA_DIR, "ERF_ssp245_pc95.csv"), index_col=0)
    df_2l = pd.read_csv(os.path.join(DATA_DIR, "cmip6_twolayer.csv"), index_col=0)
    df_smith = pd.read_csv(os.path.join(DATA_DIR, "smith2020_rfmip.csv"))

    models = [str(m) for m in damip["models"]]
    lat25 = damip["tgt_lat"].astype(float)
    lon25 = damip["tgt_lon"].astype(float)
    w25 = cell_area_frac(lat25, lon25)
    scale_d = float(damip["scale_2d"])
    print(f"Loaded {len(models)} DAMIP models: {models}", flush=True)

    # Regrid all GFs onto 2.5° grid once using exact conservative regridding
    G25 = {}
    G_lat_info = {}
    for gn in GFMIP_MAIN:
        G25[gn] = conservative_regrid_2d(gf_raw[f"{gn}_lat"], gf_raw[f"{gn}_lon"], gf_raw[f"{gn}_G"], lat25, lon25)
        G_lat_info[gn] = (gf_raw[f"{gn}_lat"], gf_raw[f"{gn}_lon"], gf_raw[f"{gn}_G"])
    for b in GFMIP_BRANCHES:
        for br in ("warming", "cooling"):
            k = f"{b}_{br}"
            G25[k] = conservative_regrid_2d(gf_raw[f"{k}_lat"], gf_raw[f"{k}_lon"], gf_raw[f"{k}_G"], lat25, lon25)
    for comp in ZHOU_COMPS:
        G25[f"zhou2020_{comp}"] = conservative_regrid_2d(
            gf_raw["zhou2020_lat"], gf_raw["zhou2020_lon"], gf_raw[f"zhou2020_{comp}_G"], lat25, lon25
        )
    # Non-cloud radiative sum for zhou2020 (PL + LR + WV + RH, in W m^-2 K^-1; excludes TS which has units K/K!)
    G25["zhou2020_NONCLD"] = (
        G25["zhou2020_PL"] + G25["zhou2020_LR"] + G25["zhou2020_WV"] + G25["zhou2020_RH"]
    )
    lat_masks_25 = {
        60: (np.abs(lat25)[:, None] <= 60.0) & np.ones((len(lat25), len(lon25)), dtype=bool),
        75: (np.abs(lat25)[:, None] <= 75.0) & np.ones((len(lat25), len(lon25)), dtype=bool),
        90: np.ones((len(lat25), len(lon25)), dtype=bool),
    }

    # AR6 forcing shapes (1850-2014, rel 1850)
    def ar6_rel(col_expr):
        s = col_expr.loc[1850:2014].values.astype(float)
        return s - s[0]

    F_ar6 = {
        "hist-GHG": ar6_rel(df_ar6["co2"] + df_ar6["nonco2_wmghg"]),
        "hist-aer": ar6_rel(df_ar6["aerosol"]),
        "hist-nat": ar6_rel(df_ar6["total_natural"]),
        "other": ar6_rel(df_ar6["total_anthropogenic"] - df_ar6["co2"] - df_ar6["nonco2_wmghg"] - df_ar6["aerosol"]),
        "total": ar6_rel(df_ar6["total"]),
    }
    F_ar6_2014 = {k: float(v[-1]) for k, v in F_ar6.items()}

    # Epoch masks (1850-2014)
    m_base30 = (YEARS_HIST >= 1850) & (YEARS_HIST <= 1879)
    m_base51 = (YEARS_HIST >= 1850) & (YEARS_HIST <= 1900)
    m_1900_49 = (YEARS_HIST >= 1900) & (YEARS_HIST <= 1949)
    m_1950_79 = (YEARS_HIST >= 1950) & (YEARS_HIST <= 1979)
    m_1980_14 = (YEARS_HIST >= 1980) & (YEARS_HIST <= 2014)
    m_1975_14 = (YEARS_HIST >= 1975) & (YEARS_HIST <= 2014)
    m_1985_14 = (YEARS_HIST >= 1985) & (YEARS_HIST <= 2014)
    m_1995_14 = (YEARS_HIST >= 1995) & (YEARS_HIST <= 2014)
    m_2005_14 = (YEARS_HIST >= 2005) & (YEARS_HIST <= 2014)
    m_2010_14 = (YEARS_HIST >= 2010) & (YEARS_HIST <= 2014)
    m_1955_74 = (YEARS_HIST >= 1955) & (YEARS_HIST <= 1974)
    m_all = np.ones(N_HIST, dtype=bool)
    m_novolc = np.array([int(y) not in VOLC_YEARS for y in YEARS_HIST])
    # Volcanic-forcing years (AR6 volcanic ERF < 0, matching Salvi, Gregory & Ceppi 2023 Fig. 1)
    m_volc_ar6 = (df_ar6.loc[1850:2014, "volcanic"].values.astype(float) < 0.0)

    # -----------------------------------------------------------------------
    # Loop over all DAMIP models
    # -----------------------------------------------------------------------
    model_audit = {}
    model_results = {}
    model_ts_store = {}  # keep compact series for plotting
    model_raw_series = {}  # keep global-mean series for MMM Salvi-2023 bridge

    max_closure_err = 0.0
    max_s_sum_err = 0.0

    for model in models:
        pfx = f"{model}__"
        # Check available experiments
        avail = [e for e in ("historical", "hist-GHG", "hist-aer", "hist-nat") if f"{pfx}{e}_tas_gm" in damip.files]
        has_all4 = all(e in avail for e in ("historical", "hist-GHG", "hist-aer", "hist-nat"))
        has_3 = all(e in avail for e in ("historical", "hist-GHG", "hist-aer"))
        if not has_3:
            continue

        # piControl linear drift
        piN = (damip[f"{pfx}piControl_rsdt_gm"] - damip[f"{pfx}piControl_rsut_gm"] - damip[f"{pfx}piControl_rlut_gm"]).astype(float)
        piT = damip[f"{pfx}piControl_tas_gm"].astype(float)
        t_pi = np.arange(len(piN), dtype=float)
        bN, iN = np.polyfit(t_pi, piN, 1)
        bT, iT = np.polyfit(t_pi, piT, 1)
        piN_dt = piN - (bN * t_pi + iN)
        piT_dt = piT - (bT * t_pi + iT)
        pi_mem = str(damip[f"{pfx}piControl_member"].item()) if f"{pfx}piControl_member" in damip.files else "N/A"

        # abrupt-4xCO2 Gregory regression (150 yr)
        ab_N = (damip[f"{pfx}abrupt-4xCO2_rsdt_gm"] - damip[f"{pfx}abrupt-4xCO2_rsut_gm"] - damip[f"{pfx}abrupt-4xCO2_rlut_gm"]).astype(float)
        ab_T = damip[f"{pfx}abrupt-4xCO2_tas_gm"].astype(float)
        dN4 = ab_N - float(np.mean(piN))
        dT4 = ab_T - float(np.mean(piT))
        lam4x, F4x = np.polyfit(dT4, dN4, 1)
        ecs_greg = -F4x / (2.0 * lam4x)
        ab_mem = str(damip[f"{pfx}abrupt-4xCO2_member"].item()) if f"{pfx}abrupt-4xCO2_member" in damip.files else "N/A"

        # Extract global-mean anomalies (1850-1879 base + piControl linear drift removed)
        t_h = np.arange(N_HIST, dtype=float)
        mem_info = {}
        dT_em, dN_em = {}, {}
        dT_mem, dN_mem = {}, {}
        dT_em_b51, dN_em_b51 = {}, {}
        dT_em_nodrift, dN_em_nodrift = {}, {}
        dSST_em_3d = {}
        p_refs = {}

        for exp in ("historical", "hist-GHG", "hist-aer", "hist-nat"):
            if exp not in avail:
                dT_em[exp] = np.zeros(N_HIST)
                dN_em[exp] = np.zeros(N_HIST)
                dT_em_b51[exp] = np.zeros(N_HIST)
                dN_em_b51[exp] = np.zeros(N_HIST)
                dT_em_nodrift[exp] = np.zeros(N_HIST)
                dN_em_nodrift[exp] = np.zeros(N_HIST)
                mem_info[exp] = {"n_gm": 0, "n_2d": 0, "members": []}
                continue
            mems = [str(x) for x in damip[f"{pfx}{exp}_members"]]
            n2d = int(damip[f"{pfx}{exp}_n_2d"].item())
            mem_info[exp] = {"n_gm": len(mems), "n_2d": n2d, "members": mems}
            p_refs[exp] = "p" + mems[0].split("p")[1].split("f")[0] if "p" in mems[0] else "p1"
            T_m = damip[f"{pfx}{exp}_tas_gm"].astype(float)
            N_m = (damip[f"{pfx}{exp}_rsdt_gm"] - damip[f"{pfx}{exp}_rsut_gm"] - damip[f"{pfx}{exp}_rlut_gm"]).astype(float)
            dTm = (T_m - T_m[:, :30].mean(axis=1, keepdims=True)) - bT * (t_h[None, :] - 14.5)
            dNm = (N_m - N_m[:, :30].mean(axis=1, keepdims=True)) - bN * (t_h[None, :] - 14.5)
            dT_mem[exp] = dTm
            dN_mem[exp] = dNm
            dT_em[exp] = dTm.mean(axis=0)
            dN_em[exp] = dNm.mean(axis=0)
            dT_em_b51[exp] = (T_m - T_m[:, :51].mean(axis=1, keepdims=True)).mean(axis=0) - bT * (t_h - 25.0)
            dN_em_b51[exp] = (N_m - N_m[:, :51].mean(axis=1, keepdims=True)).mean(axis=0) - bN * (t_h - 25.0)
            dT_em_nodrift[exp] = (T_m - T_m[:, :30].mean(axis=1, keepdims=True)).mean(axis=0)
            dN_em_nodrift[exp] = (N_m - N_m[:, :30].mean(axis=1, keepdims=True)).mean(axis=0)
            k2d = f"{pfx}{exp}_ts_2d_em_anom_i16"
            if k2d in damip.files:
                dSST_em_3d[exp] = unpack_i16(damip[k2d], scale_d)

        p_ref = p_refs.get("historical", "p1")
        sm = lookup_smith(df_smith, model, p_ref)

        # Direct Zarr RFMIP diagnostics
        rfmip_zarr = {}
        if f"{pfx}piClim-control_rsdt_gm" in damip.files:
            pc_N = float(np.mean(damip[f"{pfx}piClim-control_rsdt_gm"] - damip[f"{pfx}piClim-control_rsut_gm"] - damip[f"{pfx}piClim-control_rlut_gm"]))
            rfmip_zarr["piClim-control_member"] = str(damip[f"{pfx}piClim-control_member"].item())
            for rexp in ("piClim-4xCO2", "piClim-aer", "piClim-ghg", "piClim-histall"):
                if f"{pfx}{rexp}_rsdt_gm" in damip.files:
                    arr = (damip[f"{pfx}{rexp}_rsdt_gm"] - damip[f"{pfx}{rexp}_rsut_gm"] - damip[f"{pfx}{rexp}_rlut_gm"]).astype(float) - pc_N
                    rfmip_zarr[rexp] = {
                        "member": str(damip[f"{pfx}{rexp}_member"].item()),
                        "n_yr": int(len(arr)),
                        "mean": float(np.mean(arr)),
                        "end10_mean": float(np.mean(arr[-10:])) if len(arr) >= 10 else float(np.mean(arr)),
                    }
                    if rexp == "piClim-histall" and len(arr) == N_HIST:
                        rfmip_zarr["piClim-histall_series"] = arr

        # Method A1: Smith 2020 RFMIP-scaled AR6 shapes (fallback to unscaled AR6 if model absent, e.g. BCC-CSM2-MR)
        s_ghg = (float(sm["WMGHGs"]) / F_ar6_2014["hist-GHG"]) if (sm is not None and np.isfinite(sm.get("WMGHGs", np.nan))) else 1.0
        s_aer = (float(sm["Aerosols"]) / F_ar6_2014["hist-aer"]) if (sm is not None and np.isfinite(sm.get("Aerosols", np.nan))) else 1.0
        has_smith = (sm is not None and np.isfinite(sm.get("Aerosols", np.nan)) and np.isfinite(sm.get("WMGHGs", np.nan)))
        F_A1 = {
            "hist-GHG": F_ar6["hist-GHG"] * s_ghg,
            "hist-aer": F_ar6["hist-aer"] * s_aer,
            "hist-nat": F_ar6["hist-nat"].copy() if "hist-nat" in avail else np.zeros(N_HIST),
        }
        F_A1_hist = F_A1["hist-GHG"] + F_A1["hist-aer"] + F_A1["hist-nat"] + F_ar6["other"]
        # Subtract first 30 yr mean of forcing to match anomaly baseline!
        F_A1_a = {k: v - float(np.mean(v[:30])) for k, v in F_A1.items()}
        F_A1_hist_a = F_A1_hist - float(np.mean(F_A1_hist[:30]))
        F_A1_b51 = {k: v - float(np.mean(v[:51])) for k, v in F_A1.items()}
        F_A1_hist_b51 = F_A1_hist - float(np.mean(F_A1_hist[:51]))

        # Method A1-trop proxy (subtract Smith 2020 Table 4/5 land surface temperature adjustment ts!)
        if has_smith and np.isfinite(sm.get("WMGHGs_ts_adj", np.nan)) and np.isfinite(sm.get("Aerosols_ts_adj", np.nan)):
            s_ghg_tr = (float(sm["WMGHGs"]) - float(sm["WMGHGs_ts_adj"])) / F_ar6_2014["hist-GHG"]
            s_aer_tr = (float(sm["Aerosols"]) - float(sm["Aerosols_ts_adj"])) / F_ar6_2014["hist-aer"]
        else:
            s_ghg_tr, s_aer_tr = s_ghg, s_aer
        F_trop_a = {
            "hist-GHG": F_ar6["hist-GHG"] * s_ghg_tr - float(np.mean(F_ar6["hist-GHG"][:30] * s_ghg_tr)),
            "hist-aer": F_ar6["hist-aer"] * s_aer_tr - float(np.mean(F_ar6["hist-aer"][:30] * s_aer_tr)),
            "hist-nat": F_A1_a["hist-nat"],
        }

        # Method A2: Direct Zarr piClim-histall (smoothed non-volcanic + raw) & direct piClim-aer/ghg scaling
        has_A2_hist = "piClim-histall_series" in rfmip_zarr
        if has_A2_hist:
            fh_raw = rfmip_zarr["piClim-histall_series"]
            fh_raw_a = fh_raw - float(np.mean(fh_raw[:30]))
            fh_sm_a = smooth_nonvolc(fh_raw, YEARS_HIST, win=5)
            fh_sm_a = fh_sm_a - float(np.mean(fh_sm_a[:30]))
        else:
            fh_raw_a, fh_sm_a = F_A1_hist_a, F_A1_hist_a

        # Radiative responses R = dN - F (Method A1)
        R_A1 = {k: dN_em[k] - F_A1_a[k] for k in AGENTS}
        R_A1_hist = dN_em["historical"] - F_A1_hist_a
        R_A1_b51 = {k: dN_em_b51[k] - F_A1_b51[k] for k in AGENTS}
        R_A1_hist_b51 = dN_em_b51["historical"] - F_A1_hist_b51
        R_A1_nd = {k: dN_em_nodrift[k] - F_A1_a[k] for k in AGENTS}
        R_A1_hist_nd = dN_em_nodrift["historical"] - F_A1_hist_a
        R_A2_hist = dN_em["historical"] - fh_sm_a
        R_A2_hist_raw = dN_em["historical"] - fh_raw_a
        R_trop = {k: dN_em[k] - F_trop_a[k] for k in AGENTS}

        # AR6 unscaled check
        F_ar6_a = {k: F_ar6[k] - float(np.mean(F_ar6[k][:30])) for k in AGENTS}
        R_ar6 = {k: dN_em[k] - F_ar6_a[k] for k in AGENTS}
        R_ar6_hist = dN_em["historical"] - (F_ar6["total"] - float(np.mean(F_ar6["total"][:30])))

        # Method B: Model-internal regression dN_k = c_k * F_AR6 + lam_k * dT_k
        reg_B = {}
        for k in ("historical",) + AGENTS:
            fk = F_ar6["total"] - float(np.mean(F_ar6["total"][:30])) if k == "historical" else F_ar6_a[k]
            if k == "hist-nat" and k not in avail:
                reg_B[k] = {"c": np.nan, "lam": np.nan, "r2": np.nan, "corr_FT": np.nan}
                continue
            X = np.column_stack([fk, dT_em[k]])
            coef, *_ = np.linalg.lstsq(X, dN_em[k], rcond=None)
            pred = X @ coef
            ss_res = float(np.sum((dN_em[k] - pred) ** 2))
            ss_tot = float(np.sum((dN_em[k] - np.mean(dN_em[k])) ** 2))
            r2 = 1.0 - ss_res / max(ss_tot, 1e-12)
            corr_ft = float(np.corrcoef(fk, dT_em[k])[0, 1]) if np.std(dT_em[k]) > 1e-8 and np.std(fk) > 1e-8 else np.nan
            reg_B[k] = {"c": float(coef[0]), "lam": float(coef[1]), "r2": r2, "corr_FT": corr_ft}

        # Baseline feedbacks (Method A1): OLS 1850-2014, cum 1995-2014, cum 2005-2014, late 1975-2014, abrupt-4xCO2
        lam_bar_ols = {k: (ols_slope(R_A1[k], dT_em[k]) if (k in avail) else float(lam4x)) for k in AGENTS}
        lam_bar_cum20 = {}
        lam_bar_cum10 = {}
        lam_bar_cum5 = {}
        lam_bar_late = {}
        for k in AGENTS:
            if k not in avail:
                lam_bar_cum20[k] = lam_bar_cum10[k] = lam_bar_cum5[k] = lam_bar_late[k] = float(lam4x)
                continue
            dt20, dr20 = float(np.mean(dT_em[k][m_1995_14])), float(np.mean(R_A1[k][m_1995_14]))
            dt10, dr10 = float(np.mean(dT_em[k][m_2005_14])), float(np.mean(R_A1[k][m_2005_14]))
            dt5, dr5 = float(np.mean(dT_em[k][m_2010_14])), float(np.mean(R_A1[k][m_2010_14]))
            lam_bar_cum20[k] = (dr20 / dt20) if abs(dt20) > 0.05 else lam_bar_ols[k]
            lam_bar_cum10[k] = (dr10 / dt10) if abs(dt10) > 0.05 else lam_bar_ols[k]
            lam_bar_cum5[k] = (dr5 / dt5) if abs(dt5) > 0.05 else lam_bar_ols[k]
            lam_bar_late[k] = ols_slope(R_A1[k][m_1975_14], dT_em[k][m_1975_14])
        # Use GHG baseline for hist-nat in lam_mix when isolating GHG vs aerosol (original baseline),
        # AND retain each model's own hist-nat feedback in lam_bar_ols_natown (full GHG+aer+nat mix!)
        lam_bar_4x = {k: float(lam4x) for k in AGENTS}
        lam_bar_ols_natghg = dict(lam_bar_ols)
        lam_bar_ols_natghg["hist-nat"] = lam_bar_ols["hist-GHG"]
        lam_bar_ols_natown = dict(lam_bar_ols)
        if "hist-nat" not in avail:
            lam_bar_ols_natown["hist-nat"] = lam_bar_ols["hist-GHG"]
        lam_nat_volc_A1 = ols_slope(R_A1["hist-nat"][m_volc_ar6], dT_em["hist-nat"][m_volc_ar6]) if ("hist-nat" in avail) else np.nan
        lam_bar_ols_natvolc = dict(lam_bar_ols_natown)
        if np.isfinite(lam_nat_volc_A1):
            lam_bar_ols_natvolc["hist-nat"] = float(lam_nat_volc_A1)
        lam_bar_cum20_natghg = dict(lam_bar_cum20)
        lam_bar_cum20_natghg["hist-nat"] = lam_bar_cum20["hist-GHG"]

        # Store raw global-mean series for Multi-Model Mean (MMM) Salvi et al. (2023) bridge
        model_raw_series[model] = {
            "has_all4": bool(has_all4),
            "has_smith": bool(has_smith),
            "has_A2_hist": bool(has_A2_hist),
            "dT_hist": dT_em["historical"].copy(),
            "R_A1_hist": R_A1_hist.copy(),
            "R_A2_hist": R_A2_hist.copy() if has_A2_hist else None,
            "dT_k": {k: dT_em[k].copy() for k in AGENTS},
            "R_A1_k": {k: R_A1[k].copy() for k in AGENTS},
        }

        # Historical full-period feedbacks & efficacies (compare directly to Myhre et al. 2024 & Salvi et al. 2023!)
        eff_A1_ols = lam_bar_ols["hist-GHG"] / lam_bar_ols["hist-aer"]
        eff_A1_cum20 = lam_bar_cum20["hist-GHG"] / lam_bar_cum20["hist-aer"]
        eff_A1_cum10 = lam_bar_cum10["hist-GHG"] / lam_bar_cum10["hist-aer"]
        eff_A1_cum5 = lam_bar_cum5["hist-GHG"] / lam_bar_cum5["hist-aer"]
        eff_A1_vs4x = float(lam4x) / lam_bar_cum20["hist-aer"]
        eff_nat_A1_ols = (lam_bar_ols["hist-GHG"] / lam_bar_ols["hist-nat"]) if ("hist-nat" in avail and abs(lam_bar_ols["hist-nat"]) > 1e-6) else np.nan
        dlam_A1_ols = lam_bar_ols["hist-aer"] - lam_bar_ols["hist-GHG"]
        dlam_nat_A1_ols = (lam_bar_ols["hist-nat"] - lam_bar_ols["hist-GHG"]) if ("hist-nat" in avail) else np.nan
        dlam_nat_volc_A1_ols = (lam_nat_volc_A1 - lam_bar_ols["hist-GHG"]) if np.isfinite(lam_nat_volc_A1) else np.nan
        dlam_A1_cum20 = lam_bar_cum20["hist-aer"] - lam_bar_cum20["hist-GHG"]
        dlam_A1_trop_ols = ols_slope(R_trop["hist-aer"], dT_em["hist-aer"]) - ols_slope(R_trop["hist-GHG"], dT_em["hist-GHG"])
        dlam_ar6_ols = ols_slope(R_ar6["hist-aer"], dT_em["hist-aer"]) - ols_slope(R_ar6["hist-GHG"], dT_em["hist-GHG"])
        dlam_b51_ols = ols_slope(R_A1_b51["hist-aer"], dT_em_b51["hist-aer"]) - ols_slope(R_A1_b51["hist-GHG"], dT_em_b51["hist-GHG"])
        dlam_nd_ols = ols_slope(R_A1_nd["hist-aer"], dT_em_nodrift["hist-aer"]) - ols_slope(R_A1_nd["hist-GHG"], dT_em_nodrift["hist-GHG"])
        dlam_B = reg_B["hist-aer"]["lam"] - reg_B["hist-GHG"]["lam"]

        # Exact cumulative-difference epoch shift (both GHG+aer [lam_nat=lam_GHG] and full mix [lam_nat=own])
        cum_epochs_A1 = {}
        cum_epochs_A1_nat_own = {}
        for etag, m_e in [
            ("1950_1979", m_1950_79),
            ("1955_1974", m_1955_74),
            ("1980_2014", m_1980_14),
            ("1985_2014", m_1985_14),
            ("1995_2014", m_1995_14),
            ("2005_2014", m_2005_14),
        ]:
            dec = exact_cum_decomp(R_A1_hist, dT_em["historical"], R_A1, dT_em, lam_bar_ols_natghg, m_e)
            dec_n = exact_cum_decomp(R_A1_hist, dT_em["historical"], R_A1, dT_em, lam_bar_ols_natown, m_e)
            if dec["valid"]:
                max_closure_err = max(max_closure_err, dec["closure_err"])
                max_s_sum_err = max(max_s_sum_err, abs(dec["omega_sum"] - 1.0))
            if dec_n["valid"]:
                max_closure_err = max(max_closure_err, dec_n["closure_err"])
            cum_epochs_A1[etag] = dec
            cum_epochs_A1_nat_own[etag] = dec_n

        # Exact OLS epoch decomposition (both GHG+aer and full mix with own lam_nat)
        ols_epochs_A1 = {}
        ols_epochs_A1_nat_own = {}
        for etag, m_e in [
            ("1850_2014", m_all),
            ("1850_2014_novolc", m_novolc),
            ("1900_1949", m_1900_49),
            ("1950_1979", m_1950_79),
            ("1980_2014", m_1980_14),
            ("1980_2014_novolc", m_1980_14 & m_novolc),
            ("1975_2014", m_1975_14),
            ("1985_2014", m_1985_14),
        ]:
            dec = exact_ols_decomp(R_A1_hist, dT_em["historical"], R_A1, dT_em, lam_bar_ols_natghg, m_e)
            dec_n = exact_ols_decomp(R_A1_hist, dT_em["historical"], R_A1, dT_em, lam_bar_ols_natown, m_e)
            if dec["valid"]:
                max_closure_err = max(max_closure_err, dec["closure_err"])
                max_s_sum_err = max(max_s_sum_err, abs(dec["s_sum"] - 1.0))
            if dec_n["valid"]:
                max_closure_err = max(max_closure_err, dec_n["closure_err"])
            ols_epochs_A1[etag] = dec
            ols_epochs_A1_nat_own[etag] = dec_n

        # Also test baseline sensitivity on 1980-2014 - 1950-1979 cumulative shift
        cum_sens = {}
        for btag, lb in [("ols_1850_2014", lam_bar_ols_natghg), ("cum_1995_2014", lam_bar_cum20_natghg), ("ols_1975_2014", lam_bar_late)]:
            c1 = exact_cum_decomp(R_A1_hist, dT_em["historical"], R_A1, dT_em, lb, m_1995_14)
            c0 = exact_cum_decomp(R_A1_hist, dT_em["historical"], R_A1, dT_em, lb, m_1955_74)
            if c1["valid"] and c0["valid"]:
                cum_sens[btag] = {
                    "d_hist": c1["lam_hist"] - c0["lam_hist"],
                    "d_mix": c1["lam_mix"] - c0["lam_mix"],
                    "d_intra": c1["lam_intra"] - c0["lam_intra"],
                    "d_nl": c1["lam_nl"] - c0["lam_nl"],
                }

        # Rolling OLS windows W = 20, 30, 40, 50, 60 yr:
        #   - rolling_A1          : GHG+aer forcing mix (lam_nat = lam_GHG, original baseline)
        #   - rolling_A1_nat_own  : full GHG+aer+nat mix (hist-nat keeps its own 1850-2014 OLS feedback)
        #   - rolling_A1_nat_volc : full mix with volcanic-years-only hist-nat-volc feedback (W=30)
        #   - rolling_A1_salvi_eq9: Salvi et al. (2023) Eq. (9) R_rec = lam_GHG*T_GHG + lam_aer*T_aer + R_nat(t) (W=30)
        rolling_A1 = {}
        rolling_A1_nat_own = {}
        rolling_A1_nat_volc = {}
        rolling_A1_salvi_eq9 = {}
        var_thresh_sweep_30 = {}
        R_salvi_rec = (
            lam_bar_ols["hist-GHG"] * dT_em["hist-GHG"]
            + lam_bar_ols["hist-aer"] * dT_em["hist-aer"]
            + R_A1["hist-nat"]
        )
        T_sum_full = dT_em["hist-GHG"] + dT_em["hist-aer"] + dT_em["hist-nat"]

        for W in (20, 30, 40, 50, 60):
            end_yrs, l_h, l_s, l_m, l_i, l_c, l_n, s_aer_l, s_nat_l, v_ts_l = [], [], [], [], [], [], [], [], [], []
            l_m_own, l_i_own, l_c_own, l_m_volc, l_salvi = [], [], [], [], []
            l_h_A2 = []
            for j in range(W - 1, N_HIST):
                mk = np.zeros(N_HIST, dtype=bool)
                mk[j - W + 1 : j + 1] = True
                dec = exact_ols_decomp(R_A1_hist, dT_em["historical"], R_A1, dT_em, lam_bar_ols_natghg, mk)
                dec_n = exact_ols_decomp(R_A1_hist, dT_em["historical"], R_A1, dT_em, lam_bar_ols_natown, mk)
                dec_v = exact_ols_decomp(R_A1_hist, dT_em["historical"], R_A1, dT_em, lam_bar_ols_natvolc, mk)
                end_yrs.append(int(YEARS_HIST[j]))
                if dec["valid"]:
                    max_closure_err = max(max_closure_err, dec["closure_err"], dec_n["closure_err"])
                    l_h.append(dec["lam_hist"])
                    l_s.append(dec["lam_sum"])
                    l_m.append(dec["lam_mix"])
                    l_i.append(dec["lam_intra"])
                    l_c.append(dec["lam_cross"])
                    l_n.append(dec["lam_nl"])
                    l_m_own.append(dec_n["lam_mix"])
                    l_i_own.append(dec_n["lam_intra"])
                    l_c_own.append(dec_n["lam_cross"])
                    l_m_volc.append(dec_v["lam_mix"] if dec_v["valid"] else np.nan)
                    l_salvi.append(ols_slope(R_salvi_rec[mk], T_sum_full[mk]))
                    s_aer_l.append(dec["s_w"]["hist-aer"])
                    s_nat_l.append(dec["s_w"]["hist-nat"])
                    v_ts_l.append(dec["var_ts"])
                else:
                    for lst in (l_h, l_s, l_m, l_i, l_c, l_n, l_m_own, l_i_own, l_c_own, l_m_volc, l_salvi, s_aer_l, s_nat_l, v_ts_l):
                        lst.append(np.nan)
                l_h_A2.append(ols_slope(R_A2_hist[mk], dT_em["historical"][mk]) if has_A2_hist else np.nan)

            v_arr = np.array(v_ts_l, float)
            ey_arr = np.array(end_yrs)
            # Well-conditioned post-1900 subset: Var_w(T_sum) >= 0.015 K^2 (std >= 0.12 K)
            wc = np.isfinite(v_arr) & (v_arr >= 0.015) & (ey_arr >= 1900)
            # All historical windows including pre-1915 volcanic era (Var >= 0.002 K^2 to avoid 0/0)
            all_w = np.isfinite(v_arr) & (v_arr >= 0.002)

            def rms_sub(arr, msk):
                a = np.asarray(arr, float)[msk]
                a = a[np.isfinite(a)]
                return float(np.sqrt(np.mean((a - np.mean(a)) ** 2))) if len(a) >= 5 else np.nan

            def corr_sub(a1, a2, msk):
                x, y = np.asarray(a1, float)[msk], np.asarray(a2, float)[msk]
                ok = np.isfinite(x) & np.isfinite(y)
                if np.sum(ok) < 5 or np.std(x[ok]) < 1e-12 or np.std(y[ok]) < 1e-12:
                    return np.nan
                return float(np.corrcoef(x[ok], y[ok])[0, 1])

            def pack_roll(lm_arr, li_arr, lc_arr):
                r_h_wc = rms_sub(l_h, wc)
                r_s_wc = rms_sub(l_s, wc)
                r_m_wc = rms_sub(lm_arr, wc)
                r_a2_wc = rms_sub(l_h_A2, wc) if has_A2_hist else None
                r_h_all = rms_sub(l_h, all_w)
                r_s_all = rms_sub(l_s, all_w)
                r_m_all = rms_sub(lm_arr, all_w)
                return {
                    "end_years": end_yrs,
                    "n_wc": int(np.sum(wc)),
                    "n_all": int(np.sum(all_w)),
                    "rms_hist_wc": r_h_wc,
                    "rms_hist_A2_wc": r_a2_wc,
                    "rms_sum_wc": r_s_wc,
                    "rms_mix_wc": r_m_wc,
                    "rms_intra_wc": rms_sub(li_arr, wc),
                    "rms_cross_wc": rms_sub(lc_arr, wc),
                    "rms_intra_tot_wc": rms_sub(np.array(li_arr) + np.array(lc_arr), wc),
                    "rms_nl_wc": rms_sub(l_n, wc),
                    "ratio_rms_mix_to_hist": (r_m_wc / r_h_wc) if (r_h_wc and r_h_wc > 0) else np.nan,
                    "ratio_rms_mix_to_A2": (r_m_wc / r_a2_wc) if (r_a2_wc and r_a2_wc > 0) else None,
                    "ratio_rms_mix_to_sum": (r_m_wc / r_s_wc) if (r_s_wc and r_s_wc > 0) else np.nan,
                    "corr_mix_hist_wc": corr_sub(lm_arr, l_h, wc),
                    "corr_mix_sum_wc": corr_sub(lm_arr, l_s, wc),
                    "rms_hist_all": r_h_all,
                    "rms_sum_all": r_s_all,
                    "rms_mix_all": r_m_all,
                    "ratio_rms_mix_to_hist_all": (r_m_all / r_h_all) if (r_h_all and r_h_all > 0) else np.nan,
                    "ratio_rms_mix_to_sum_all": (r_m_all / r_s_all) if (r_s_all and r_s_all > 0) else np.nan,
                    "corr_mix_hist_all": corr_sub(lm_arr, l_h, all_w),
                    "corr_mix_sum_all": corr_sub(lm_arr, l_s, all_w),
                }

            rolling_A1[str(W)] = pack_roll(l_m, l_i, l_c)
            rolling_A1_nat_own[str(W)] = pack_roll(l_m_own, l_i_own, l_c_own)
            if W == 30:
                rolling_A1_nat_volc["30"] = pack_roll(l_m_volc, l_i_own, l_c_own)
                rolling_A1_salvi_eq9["30"] = pack_roll(l_salvi, l_i_own, l_c_own)
                for thr in (0.002, 0.005, 0.010, 0.015, 0.025, 0.040):
                    mt = np.isfinite(v_arr) & (v_arr >= thr) & (ey_arr >= 1900)
                    rh_t = rms_sub(l_h, mt)
                    rm_ga = rms_sub(l_m, mt)
                    rm_no = rms_sub(l_m_own, mt)
                    var_thresh_sweep_30[f"{thr:.3f}"] = {
                        "n": int(np.sum(mt)),
                        "ratio_ghg_aer": (rm_ga / rh_t) if (rh_t and rh_t > 0) else np.nan,
                        "ratio_nat_own": (rm_no / rh_t) if (rh_t and rh_t > 0) else np.nan,
                    }
                model_ts_store[model] = {
                    "end_years": end_yrs, "lam_hist": l_h, "lam_sum": l_s,
                    "lam_mix": l_m, "lam_mix_nat_own": l_m_own, "lam_salvi_eq9": l_salvi,
                    "lam_intra_tot": (np.array(l_i) + np.array(l_c)).tolist(),
                    "lam_intra_tot_nat_own": (np.array(l_i_own) + np.array(l_c_own)).tolist(),
                    "lam_nl": l_n, "s_aer": s_aer_l, "s_nat": s_nat_l, "var_ts": v_ts_l, "wc": wc.tolist(),
                }

        # Internal variability perturbation floor (non-overlapping piControl chunks scaled by 1/sqrt(M))
        iv_floor = {}
        iv_floor_nat_own = {}
        for W in (30, 40, 50):
            n_ch = len(piN_dt) // W
            if n_ch >= 4:
                # Perturb 1980-2014 (last W yr) forced signal with piControl chunks for hist, GHG, aer, nat
                m_end = np.zeros(N_HIST, dtype=bool)
                m_end[-W:] = True
                base_dec = exact_ols_decomp(R_A1_hist, dT_em["historical"], R_A1, dT_em, lam_bar_ols_natghg, m_end)
                lh_s, lm_s, lm_own_s, ls_s = [], [], [], []
                m_h = max(1, mem_info["historical"]["n_gm"])
                m_g = max(1, mem_info["hist-GHG"]["n_gm"])
                m_a = max(1, mem_info["hist-aer"]["n_gm"])
                m_n = max(1, mem_info["hist-nat"]["n_gm"])
                for ic in range(min(400, n_ch * 40)):
                    # draw independent random chunks per experiment
                    j0 = int(rng.integers(0, len(piN_dt) - W + 1))
                    jg = int(rng.integers(0, len(piN_dt) - W + 1))
                    ja = int(rng.integers(0, len(piN_dt) - W + 1))
                    jn = int(rng.integers(0, len(piN_dt) - W + 1))
                    rh_p = R_A1_hist[m_end] + piN_dt[j0:j0+W] / np.sqrt(m_h)
                    th_p = dT_em["historical"][m_end] + piT_dt[j0:j0+W] / np.sqrt(m_h)
                    rk_p = {
                        "hist-GHG": R_A1["hist-GHG"][m_end] + piN_dt[jg:jg+W] / np.sqrt(m_g),
                        "hist-aer": R_A1["hist-aer"][m_end] + piN_dt[ja:ja+W] / np.sqrt(m_a),
                        "hist-nat": (R_A1["hist-nat"][m_end] + piN_dt[jn:jn+W] / np.sqrt(m_n)) if "hist-nat" in avail else np.zeros(W),
                    }
                    tk_p = {
                        "hist-GHG": dT_em["hist-GHG"][m_end] + piT_dt[jg:jg+W] / np.sqrt(m_g),
                        "hist-aer": dT_em["hist-aer"][m_end] + piT_dt[ja:ja+W] / np.sqrt(m_a),
                        "hist-nat": (dT_em["hist-nat"][m_end] + piT_dt[jn:jn+W] / np.sqrt(m_n)) if "hist-nat" in avail else np.zeros(W),
                    }
                    d_p = exact_ols_decomp(rh_p, th_p, rk_p, tk_p, lam_bar_ols_natghg, np.ones(W, dtype=bool))
                    d_pn = exact_ols_decomp(rh_p, th_p, rk_p, tk_p, lam_bar_ols_natown, np.ones(W, dtype=bool))
                    if d_p["valid"] and np.isfinite(d_p["lam_hist"]) and abs(d_p["lam_hist"]) < 10:
                        lh_s.append(d_p["lam_hist"])
                        lm_s.append(d_p["lam_mix"])
                        lm_own_s.append(d_pn["lam_mix"])
                        ls_s.append(d_p["lam_sum"])
                iv_floor[str(W)] = {
                    "sigma_lam_hist_em": float(np.std(lh_s, ddof=1)) if len(lh_s) > 10 else np.nan,
                    "sigma_lam_sum_em": float(np.std(ls_s, ddof=1)) if len(ls_s) > 10 else np.nan,
                    "sigma_lam_mix_em": float(np.std(lm_s, ddof=1)) if len(lm_s) > 10 else np.nan,
                    "base_lam_hist_end": base_dec.get("lam_hist", np.nan),
                    "n_piC_blocks": int(n_ch),
                }
                iv_floor_nat_own[str(W)] = {
                    "sigma_lam_hist_em": iv_floor[str(W)]["sigma_lam_hist_em"],
                    "sigma_lam_mix_em": float(np.std(lm_own_s, ddof=1)) if len(lm_own_s) > 10 else np.nan,
                }

        # Direct ensemble member spread check (historical & hist-aer) on 1850-2014 & 1980-2014
        mem_spread = {}
        for exp, Fa in [("historical", F_A1_hist_a), ("hist-GHG", F_A1_a["hist-GHG"]), ("hist-aer", F_A1_a["hist-aer"])]:
            if mem_info[exp]["n_gm"] >= 3:
                lm_all, lm_end, l_sub_1, l_sub_2, l_sub_3 = [], [], [], [], []
                nm = mem_info[exp]["n_gm"]
                for im in range(nm):
                    Rm = dN_mem[exp][im] - Fa
                    Tm = dT_mem[exp][im]
                    lm_all.append(ols_slope(Rm, Tm))
                    lm_end.append(ols_slope(Rm[m_1980_14], Tm[m_1980_14]))
                # Subsampling convergence M = 1, 2, 3, nm
                sub_sd = {}
                for ms in [1, 2, 3, nm]:
                    if ms > nm:
                        continue
                    vals = []
                    for _ in range(min(60, 200)):
                        idx = rng.choice(nm, size=ms, replace=False) if ms < nm else np.arange(nm)
                        Rm_s = dN_mem[exp][idx].mean(axis=0) - Fa
                        Tm_s = dT_mem[exp][idx].mean(axis=0)
                        vals.append(ols_slope(Rm_s[m_1980_14], Tm_s[m_1980_14]))
                        if ms == nm:
                            break
                    sub_sd[str(ms)] = float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0
                mem_spread[exp] = {
                    "n_gm": nm,
                    "sd_1850_2014": float(np.std(lm_all, ddof=1)),
                    "sd_1980_2014": float(np.std(lm_end, ddof=1)),
                    "subsample_sd_1980_2014": sub_sd,
                }

        # 2-Layer EBM noise-free forcing-mix benchmark (per model!)
        ebm_res = {}
        if model in df_2l.index:
            p2 = df_2l.loc[model]
            Tg, _, Ng = run_2layer_ebm(F_A1["hist-GHG"], p2["cmix"], p2["cdeep"], p2["lamg"], p2["gamma_2l"], p2["eff"])
            Ta, _, Na = run_2layer_ebm(F_A1["hist-aer"], p2["cmix"], p2["cdeep"], p2["lamg"], p2["gamma_2l"], p2["eff"])
            Tn, _, Nn = run_2layer_ebm(F_A1["hist-nat"], p2["cmix"], p2["cdeep"], p2["lamg"], p2["gamma_2l"], p2["eff"])
            To, _, No = run_2layer_ebm(F_ar6["other"], p2["cmix"], p2["cdeep"], p2["lamg"], p2["gamma_2l"], p2["eff"])
            Ttot = Tg + Ta + Tn + To
            Ntot = Ng + Na + Nn + No
            Ftot = F_A1["hist-GHG"] + F_A1["hist-aer"] + F_A1["hist-nat"] + F_ar6["other"]
            Rtot = Ntot - Ftot
            # Pure forcing-mix shift under this model's dlam_A1_ols (and full mix with dlam_nat_A1_ols)
            s_aer_1950_79 = ols_slope(Ta[m_1950_79], (Tg + Ta + Tn)[m_1950_79])
            s_aer_1980_14 = ols_slope(Ta[m_1980_14], (Tg + Ta + Tn)[m_1980_14])
            s_nat_1950_79 = ols_slope(Tn[m_1950_79], (Tg + Ta + Tn)[m_1950_79])
            s_nat_1980_14 = ols_slope(Tn[m_1980_14], (Tg + Ta + Tn)[m_1980_14])
            w_aer_1955_74 = float(np.mean(Ta[m_1955_74]) / np.mean((Tg + Ta + Tn)[m_1955_74]))
            w_aer_1995_14 = float(np.mean(Ta[m_1995_14]) / np.mean((Tg + Ta + Tn)[m_1995_14]))
            w_nat_1955_74 = float(np.mean(Tn[m_1955_74]) / np.mean((Tg + Ta + Tn)[m_1955_74]))
            w_nat_1995_14 = float(np.mean(Tn[m_1995_14]) / np.mean((Tg + Ta + Tn)[m_1995_14]))
            lam_2l_1950_79 = ols_slope(Rtot[m_1950_79], Ttot[m_1950_79])
            lam_2l_1980_14 = ols_slope(Rtot[m_1980_14], Ttot[m_1980_14])
            dn_use = float(dlam_nat_A1_ols) if np.isfinite(dlam_nat_A1_ols) else 0.0
            ebm_res = {
                "params_source": "cmip6_twolayer.csv",
                "s_aer_ols_1950_79": s_aer_1950_79,
                "s_aer_ols_1980_14": s_aer_1980_14,
                "d_s_aer_ols": s_aer_1980_14 - s_aer_1950_79,
                "s_nat_ols_1950_79": s_nat_1950_79,
                "s_nat_ols_1980_14": s_nat_1980_14,
                "d_s_nat_ols": s_nat_1980_14 - s_nat_1950_79,
                "d_lam_mix_ols": (s_aer_1980_14 - s_aer_1950_79) * dlam_A1_ols,
                "d_lam_mix_ols_nat_own": (s_aer_1980_14 - s_aer_1950_79) * dlam_A1_ols + (s_nat_1980_14 - s_nat_1950_79) * dn_use,
                "w_aer_cum_1955_74": w_aer_1955_74,
                "w_aer_cum_1995_14": w_aer_1995_14,
                "d_w_aer_cum": w_aer_1995_14 - w_aer_1955_74,
                "w_nat_cum_1955_74": w_nat_1955_74,
                "w_nat_cum_1995_14": w_nat_1995_14,
                "d_w_nat_cum": w_nat_1995_14 - w_nat_1955_74,
                "d_lam_mix_cum": (w_aer_1995_14 - w_aer_1955_74) * dlam_A1_ols,
                "d_lam_mix_cum_nat_own": (w_aer_1995_14 - w_aer_1955_74) * dlam_A1_ols + (w_nat_1995_14 - w_nat_1955_74) * dn_use,
                "d_lam_2l_heat_efficacy_ols": lam_2l_1980_14 - lam_2l_1950_79,
                "lam_2l_1950_79": lam_2l_1950_79,
                "lam_2l_1980_14": lam_2l_1980_14,
            }

        # Method C: Forcing-free Green's functions (6 GFMIP GFs + warming/cooling + zhou2020)
        gf_res = {}
        if all(e in dSST_em_3d for e in ("historical", "hist-GHG", "hist-aer")):
            for gn in list(GFMIP_MAIN) + [f"{b}_{br}" for b in GFMIP_BRANCHES for br in ("warming", "cooling")] + [f"zhou2020_{c}" for c in ZHOU_COMPS] + ["zhou2020_NONCLD"]:
                Rgf, Sgf = {}, {}
                for e in ("historical", "hist-GHG", "hist-aer", "hist-nat"):
                    if e in dSST_em_3d:
                        dr, ds = gf_series(G25[gn], w25, dSST_em_3d[e], lat_masks_25[90])
                        Rgf[e] = dr
                        Sgf[e] = ds
                    else:
                        Rgf[e] = np.zeros(N_HIST)
                        Sgf[e] = np.zeros(N_HIST)
                lg_h = ols_slope(Rgf["historical"], dT_em["historical"])
                lg_g = ols_slope(Rgf["hist-GHG"], dT_em["hist-GHG"])
                lg_a = ols_slope(Rgf["hist-aer"], dT_em["hist-aer"])
                lg_n = ols_slope(Rgf["hist-nat"], dT_em["hist-nat"]) if ("hist-nat" in dSST_em_3d) else np.nan
                lg_nv = ols_slope(Rgf["hist-nat"][m_volc_ar6], dT_em["hist-nat"][m_volc_ar6]) if ("hist-nat" in dSST_em_3d) else np.nan
                # Cumulative 1995-2014 rel 1850-1879
                lc_g = float(np.mean(Rgf["hist-GHG"][m_1995_14]) / np.mean(dT_em["hist-GHG"][m_1995_14]))
                lc_a = float(np.mean(Rgf["hist-aer"][m_1995_14]) / np.mean(dT_em["hist-aer"][m_1995_14]))
                lc_a_sst = float(np.mean(Rgf["hist-aer"][m_1995_14]) / np.mean(Sgf["hist-aer"][m_1995_14]))
                lc_g_sst = float(np.mean(Rgf["hist-GHG"][m_1995_14]) / np.mean(Sgf["hist-GHG"][m_1995_14]))
                # Exact GF decomposition for 1995-2014 minus 1955-1974 (cum) and 1980-2014 vs 1950-1979 (OLS)
                lb_gf = {"hist-GHG": lg_g, "hist-aer": lg_a, "hist-nat": lg_g}
                c_end = exact_cum_decomp(Rgf["historical"], dT_em["historical"], Rgf, dT_em, lb_gf, m_1995_14)
                c_mid = exact_cum_decomp(Rgf["historical"], dT_em["historical"], Rgf, dT_em, lb_gf, m_1955_74)
                o_end = exact_ols_decomp(Rgf["historical"], dT_em["historical"], Rgf, dT_em, lb_gf, m_1980_14)
                o_mid = exact_ols_decomp(Rgf["historical"], dT_em["historical"], Rgf, dT_em, lb_gf, m_1950_79)
                gf_res[gn] = {
                    "lam_ols_hist": lg_h, "lam_ols_ghg": lg_g, "lam_ols_aer": lg_a,
                    "lam_ols_nat": lg_n, "lam_ols_nat_volc": lg_nv,
                    "dlam_ols_aer_ghg": lg_a - lg_g,
                    "dlam_ols_nat_ghg": (lg_n - lg_g) if np.isfinite(lg_n) else np.nan,
                    "dlam_ols_nat_volc_ghg": (lg_nv - lg_g) if np.isfinite(lg_nv) else np.nan,
                    "dlam_cum20_aer_ghg": lc_a - lc_g,
                    "dlam_cum20_sst_aer_ghg": lc_a_sst - lc_g_sst,
                    "d_cum_hist": (c_end["lam_hist"] - c_mid["lam_hist"]) if (c_end["valid"] and c_mid["valid"]) else np.nan,
                    "d_cum_mix": (c_end["lam_mix"] - c_mid["lam_mix"]) if (c_end["valid"] and c_mid["valid"]) else np.nan,
                    "d_cum_intra": (c_end["lam_intra"] - c_mid["lam_intra"]) if (c_end["valid"] and c_mid["valid"]) else np.nan,
                    "d_cum_nl": (c_end["lam_nl"] - c_mid["lam_nl"]) if (c_end["valid"] and c_mid["valid"]) else np.nan,
                    "d_ols_hist": (o_end["lam_hist"] - o_mid["lam_hist"]) if (o_end["valid"] and o_mid["valid"]) else np.nan,
                    "d_ols_mix": (o_end["lam_mix"] - o_mid["lam_mix"]) if (o_end["valid"] and o_mid["valid"]) else np.nan,
                    "d_ols_intra_tot": (o_end["lam_intra_tot"] - o_mid["lam_intra_tot"]) if (o_end["valid"] and o_mid["valid"]) else np.nan,
                }

        # Physical SST-pattern diagnostics (1995-2014 rel 1850-1879): tropical vs NH extratropical vs SH vs Polar
        pattern_diag = {}
        for exp in ("historical", "hist-GHG", "hist-aer"):
            if exp in dSST_em_3d:
                m_map = np.nanmean(dSST_em_3d[exp][m_1995_14], axis=0)
                def zmean(lo_l, hi_l):
                    mk = (lat25[:, None] >= lo_l) & (lat25[:, None] <= hi_l) & np.isfinite(m_map)
                    return float(np.sum(m_map[mk] * w25[mk]) / np.sum(w25[mk]))
                gl = zmean(-90, 90)
                pattern_diag[exp] = {
                    "global_sst": gl,
                    "trop_30S_30N": zmean(-30, 30),
                    "nh_ext_30N_90N": zmean(30, 90),
                    "sh_ext_90S_30S": zmean(-90, -30),
                    "arc_60N_90N": zmean(60, 90),
                    "ratio_trop_glob": zmean(-30, 30) / gl if abs(gl) > 0.05 else np.nan,
                    "ratio_nhext_glob": zmean(30, 90) / gl if abs(gl) > 0.05 else np.nan,
                    "nh_minus_sh": zmean(0, 90) - zmean(-90, 0),
                    "ew_pac_diff": float(
                        np.nanmean(m_map[(lat25 >= -5) & (lat25 <= 5)][:, (lon25 >= 210) & (lon25 <= 270)])
                        - np.nanmean(m_map[(lat25 >= -5) & (lat25 <= 5)][:, (lon25 >= 120) & (lon25 <= 170)])
                    ),
                }

        model_audit[model] = {
            "physics_ref": p_ref,
            "has_all4": has_all4,
            "members": mem_info,
            "piControl_member": pi_mem,
            "piControl_len_yr": int(len(piN)),
            "piControl_bN_Wm2_per_c": float(bN * 100.0),
            "piControl_bT_K_per_c": float(bT * 100.0),
            "abrupt4x_member": ab_mem,
            "abrupt4x_F4x": float(F4x),
            "abrupt4x_lam4x": float(lam4x),
            "abrupt4x_ECS_K": float(ecs_greg),
            "smith2020_matched": bool(has_smith),
            "smith2020_WMGHGs": float(sm["WMGHGs"]) if (sm and np.isfinite(sm.get("WMGHGs", np.nan))) else None,
            "smith2020_Aerosols": float(sm["Aerosols"]) if (sm and np.isfinite(sm.get("Aerosols", np.nan))) else None,
            "smith2020_Aerosols_ts_adj": float(sm["Aerosols_ts_adj"]) if (sm and np.isfinite(sm.get("Aerosols_ts_adj", np.nan))) else None,
            "smith2020_WMGHGs_ts_adj": float(sm["WMGHGs_ts_adj"]) if (sm and np.isfinite(sm.get("WMGHGs_ts_adj", np.nan))) else None,
            "smith2020_Aerosols_cl_adj": float(sm["Aerosols_cl_adj"]) if (sm and np.isfinite(sm.get("Aerosols_cl_adj", np.nan))) else None,
            "scale_ghg": float(s_ghg),
            "scale_aer": float(s_aer),
            "rfmip_zarr": {k: v for k, v in rfmip_zarr.items() if k != "piClim-histall_series"},
            "dT_1995_2014": {e: float(np.mean(dT_em[e][m_1995_14])) for e in avail},
            "dN_1995_2014": {e: float(np.mean(dN_em[e][m_1995_14])) for e in avail},
        }

        model_results[model] = {
            "lam_bar_ols_A1": lam_bar_ols,
            "lam_nat_volc_A1": float(lam_nat_volc_A1) if np.isfinite(lam_nat_volc_A1) else None,
            "lam_bar_cum20_A1": lam_bar_cum20,
            "lam_bar_cum10_A1": lam_bar_cum10,
            "lam_bar_cum5_A1": lam_bar_cum5,
            "lam_bar_late_A1": lam_bar_late,
            "dlam_aer_ghg_A1_ols": float(dlam_A1_ols),
            "dlam_nat_ghg_A1_ols": float(dlam_nat_A1_ols) if np.isfinite(dlam_nat_A1_ols) else None,
            "dlam_nat_volc_ghg_A1_ols": float(dlam_nat_volc_A1_ols) if np.isfinite(dlam_nat_volc_A1_ols) else None,
            "dlam_aer_ghg_A1_cum20": float(dlam_A1_cum20),
            "dlam_aer_ghg_A1_trop_ols": float(dlam_A1_trop_ols),
            "dlam_aer_ghg_AR6_unscaled_ols": float(dlam_ar6_ols),
            "dlam_aer_ghg_base51_ols": float(dlam_b51_ols),
            "dlam_aer_ghg_nodrift_ols": float(dlam_nd_ols),
            "dlam_aer_ghg_B_reg": float(dlam_B),
            "efficacy_A1_ols": float(eff_A1_ols),
            "efficacy_nat_A1_ols": float(eff_nat_A1_ols) if np.isfinite(eff_nat_A1_ols) else None,
            "efficacy_A1_cum20": float(eff_A1_cum20),
            "efficacy_A1_cum10": float(eff_A1_cum10),
            "efficacy_A1_cum5": float(eff_A1_cum5),
            "efficacy_A1_vs4x": float(eff_A1_vs4x),
            "reg_B": reg_B,
            "cum_epochs_A1": cum_epochs_A1,
            "cum_epochs_A1_nat_own": cum_epochs_A1_nat_own,
            "ols_epochs_A1": ols_epochs_A1,
            "ols_epochs_A1_nat_own": ols_epochs_A1_nat_own,
            "cum_baseline_sens": cum_sens,
            "rolling_A1": rolling_A1,
            "rolling_A1_nat_own": rolling_A1_nat_own,
            "rolling_A1_nat_volc": rolling_A1_nat_volc,
            "rolling_A1_salvi_eq9": rolling_A1_salvi_eq9,
            "var_thresh_sweep_30": var_thresh_sweep_30,
            "iv_floor": iv_floor,
            "iv_floor_nat_own": iv_floor_nat_own,
            "mem_spread": mem_spread,
            "ebm_2l": ebm_res,
            "gf": gf_res,
            "pattern_diag": pattern_diag,
            "lam_hist_A2_1850_2014": ols_slope(R_A2_hist, dT_em["historical"]) if has_A2_hist else None,
            "lam_hist_A2_raw_1850_2014": ols_slope(R_A2_hist_raw, dT_em["historical"]) if has_A2_hist else None,
            "lam_hist_A2_1980_2014": ols_slope(R_A2_hist[m_1980_14], dT_em["historical"][m_1980_14]) if has_A2_hist else None,
            "lam_hist_A2_1950_1979": ols_slope(R_A2_hist[m_1950_79], dT_em["historical"][m_1950_79]) if has_A2_hist else None,
        }
        dn_str = f"{dlam_nat_A1_ols:+.3f}" if np.isfinite(dlam_nat_A1_ols) else "  N/A"
        print(f"  {model:16s}: smith={has_smith} dlam_aer={dlam_A1_ols:+.3f} dlam_nat={dn_str} (AR6={dlam_ar6_ols:+.3f}, B={dlam_B:+.3f}) E_c10={eff_A1_cum10:.2f} closure={max_closure_err:.1e}", flush=True)

    # -----------------------------------------------------------------------
    # Multi-model aggregates & physical mechanism correlations
    # -----------------------------------------------------------------------
    valid_models = list(model_results.keys())
    smith_models = [m for m in valid_models if model_audit[m]["smith2020_matched"]]
    smith_nat_models = [m for m in smith_models if model_audit[m]["has_all4"]]
    all_nat_models = [m for m in valid_models if model_audit[m]["has_all4"]]
    salvi4_overlap = [m for m in ("CanESM5", "CNRM-CM6-1", "HadGEM3-GC31-LL", "IPSL-CM6A-LR") if m in smith_nat_models]

    def mm_stats(vals, do_boot=True):
        a = np.asarray([v for v in vals if v is not None and np.isfinite(v)], float)
        if len(a) == 0:
            return {"n": 0}
        out = {
            "n": int(len(a)),
            "mean": float(np.mean(a)),
            "sd": float(np.std(a, ddof=1)) if len(a) > 1 else 0.0,
            "se": float(np.std(a, ddof=1) / np.sqrt(len(a))) if len(a) > 1 else 0.0,
            "median": float(np.median(a)),
            "min": float(np.min(a)),
            "max": float(np.max(a)),
        }
        if do_boot and len(a) >= 4:
            out["boot_mean_ci"] = [float(x) for x in np.percentile([np.mean(rng.choice(a, size=len(a), replace=True)) for _ in range(4000)], [5, 50, 95])]
        return out

    def geom_stats(vals):
        a = np.asarray([v for v in vals if v is not None and np.isfinite(v) and v > 0], float)
        if len(a) == 0:
            return {"n": 0}
        return {
            "n": int(len(a)),
            "gmean": float(np.exp(np.mean(np.log(a)))),
            "arith_mean": float(np.mean(a)),
            "sd": float(np.std(a, ddof=1)) if len(a) > 1 else 0.0,
            "min": float(np.min(a)),
            "max": float(np.max(a)),
        }

    # GFMIP multi-model mean per CMIP6 model (both aer-GHG and nat-GHG!)
    gf_dlam_per_model = {}
    gf_dlam_nat_per_model = {}
    gf_dlam_nat_volc_per_model = {}
    gf_zhou_per_model = {}
    for m in valid_models:
        if model_results[m]["gf"]:
            vals = [model_results[m]["gf"][gn]["dlam_ols_aer_ghg"] for gn in GFMIP_MAIN]
            gf_dlam_per_model[m] = float(np.mean(vals))
            if model_audit[m]["has_all4"]:
                nvals = [model_results[m]["gf"][gn]["dlam_ols_nat_ghg"] for gn in GFMIP_MAIN if np.isfinite(model_results[m]["gf"][gn]["dlam_ols_nat_ghg"])]
                nvvals = [model_results[m]["gf"][gn]["dlam_ols_nat_volc_ghg"] for gn in GFMIP_MAIN if np.isfinite(model_results[m]["gf"][gn]["dlam_ols_nat_volc_ghg"])]
                if nvals:
                    gf_dlam_nat_per_model[m] = float(np.mean(nvals))
                if nvvals:
                    gf_dlam_nat_volc_per_model[m] = float(np.mean(nvvals))
            gf_zhou_per_model[m] = {c: model_results[m]["gf"][f"zhou2020_{c}"]["dlam_ols_aer_ghg"] for c in ZHOU_COMPS + ("NONCLD",)}

    # -----------------------------------------------------------------------
    # Salvi, Gregory & Ceppi (2023) Multi-Model Mean (MMM) Bridge
    # Regress on MMM R(t), T(t) first (suppressing internal variability) and compare:
    #   (a) GHG+aer only (lam_nat = lam_GHG)
    #   (b) Full mix with fixed own MMM lam_nat
    #   (c) Full mix with fixed volcanic MMM lam_nat_volc
    #   (d) Salvi et al. (2023) Eq. (9): R_rec = lam_GHG*T_GHG + lam_aer*T_aer + R_nat(t)
    #   (e) Full sum R_sum = R_GHG + R_aer + R_nat
    # -----------------------------------------------------------------------
    def compute_mmm_bridge(m_list, use_A2=False):
        if len(m_list) < 2:
            return None
        dT_h_mmm = np.mean([model_raw_series[m]["dT_hist"] for m in m_list], axis=0)
        if use_A2:
            if not all(model_raw_series[m]["has_A2_hist"] for m in m_list):
                return None
            R_h_mmm = np.mean([model_raw_series[m]["R_A2_hist"] for m in m_list], axis=0)
        else:
            R_h_mmm = np.mean([model_raw_series[m]["R_A1_hist"] for m in m_list], axis=0)
        dT_k_mmm = {k: np.mean([model_raw_series[m]["dT_k"][k] for m in m_list], axis=0) for k in AGENTS}
        R_k_mmm = {k: np.mean([model_raw_series[m]["R_A1_k"][k] for m in m_list], axis=0) for k in AGENTS}
        T_s_mmm = sum(dT_k_mmm[k] for k in AGENTS)
        R_s_mmm = sum(R_k_mmm[k] for k in AGENTS)

        # Full 1850-2014 MMM feedbacks (compare directly to Salvi et al. 2023 Fig. 3: alpha = -lam)
        lb_mmm = {k: ols_slope(R_k_mmm[k], dT_k_mmm[k]) for k in AGENTS}
        lam_h_full = ols_slope(R_h_mmm, dT_h_mmm)
        lam_nv_mmm = ols_slope(R_k_mmm["hist-nat"][m_volc_ar6], dT_k_mmm["hist-nat"][m_volc_ar6])
        lb_ga = dict(lb_mmm); lb_ga["hist-nat"] = lb_mmm["hist-GHG"]
        lb_nv = dict(lb_mmm); lb_nv["hist-nat"] = lam_nv_mmm
        R_salvi_mmm = lb_mmm["hist-GHG"] * dT_k_mmm["hist-GHG"] + lb_mmm["hist-aer"] * dT_k_mmm["hist-aer"] + R_k_mmm["hist-nat"]

        # 30-yr sliding windows (1879..2014, 136 windows, matching Salvi et al. 2023 Fig. 8/9!)
        W = 30
        ey, lh, ls, l_ga, l_own, l_volc, l_eq9, v_ts, sn_l, sa_l = [], [], [], [], [], [], [], [], [], []
        for j in range(W - 1, N_HIST):
            mk = np.zeros(N_HIST, dtype=bool)
            mk[j - W + 1 : j + 1] = True
            d_ga = exact_ols_decomp(R_h_mmm, dT_h_mmm, R_k_mmm, dT_k_mmm, lb_ga, mk)
            d_own = exact_ols_decomp(R_h_mmm, dT_h_mmm, R_k_mmm, dT_k_mmm, lb_mmm, mk)
            d_nv = exact_ols_decomp(R_h_mmm, dT_h_mmm, R_k_mmm, dT_k_mmm, lb_nv, mk)
            ey.append(int(YEARS_HIST[j]))
            lh.append(d_ga["lam_hist"])
            ls.append(d_ga["lam_sum"] if d_ga["valid"] else np.nan)
            l_ga.append(d_ga["lam_mix"] if d_ga["valid"] else np.nan)
            l_own.append(d_own["lam_mix"] if d_own["valid"] else np.nan)
            l_volc.append(d_nv["lam_mix"] if d_nv["valid"] else np.nan)
            l_eq9.append(ols_slope(R_salvi_mmm[mk], T_s_mmm[mk]))
            v_ts.append(d_ga["var_ts"])
            sn_l.append(d_ga["s_w"]["hist-nat"] if d_ga["valid"] else np.nan)
            sa_l.append(d_ga["s_w"]["hist-aer"] if d_ga["valid"] else np.nan)

        ey_a = np.array(ey)
        v_a = np.array(v_ts, float)
        lh_a = np.array(lh, float)
        masks = {
            "all_1879_2014": np.isfinite(lh_a) & np.isfinite(v_a) & (v_a >= 1e-6),
            "post1900_wc": np.isfinite(lh_a) & np.isfinite(v_a) & (v_a >= 0.015) & (ey_a >= 1900),
            "post1915_all": np.isfinite(lh_a) & np.isfinite(v_a) & (ey_a >= 1915),
            "early_volc_le1914": np.isfinite(lh_a) & np.isfinite(v_a) & (ey_a <= 1914),
            "late_ge1965": np.isfinite(lh_a) & np.isfinite(v_a) & (ey_a >= 1965),
        }
        # Also Salvi et al. (2023) 5 non-overlapping 30-yr windows: 1865-1894, 1895-1924, 1925-1954, 1955-1984, 1985-2014
        nonov_ends = {1894, 1924, 1954, 1984, 2014}
        m_nonov = np.array([int(y) in nonov_ends for y in ey])

        def stats_vs_hist(arr, msk):
            x, y = np.asarray(arr, float)[msk], lh_a[msk]
            ok = np.isfinite(x) & np.isfinite(y)
            if np.sum(ok) < 4:
                return {"n": int(np.sum(ok))}
            rms_x = float(np.sqrt(np.mean((x[ok] - np.mean(x[ok])) ** 2)))
            rms_y = float(np.sqrt(np.mean((y[ok] - np.mean(y[ok])) ** 2)))
            r, p = pearsonr(x[ok], y[ok]) if (np.std(x[ok]) > 1e-12 and np.std(y[ok]) > 1e-12) else (np.nan, np.nan)
            # Non-overlapping 5-window correlation (when evaluating all_1879_2014)
            xn, yn = np.asarray(arr, float)[m_nonov], lh_a[m_nonov]
            okn = np.isfinite(xn) & np.isfinite(yn)
            rn, pn = pearsonr(xn[okn], yn[okn]) if (np.sum(okn) >= 4 and np.std(xn[okn]) > 1e-12) else (np.nan, np.nan)
            return {
                "n": int(np.sum(ok)),
                "rms": rms_x,
                "rms_hist": rms_y,
                "ratio_rms_to_hist": rms_x / rms_y if rms_y > 0 else np.nan,
                "r": float(r),
                "p": float(p),
                "r_nonov5": float(rn),
                "p_nonov5": float(pn),
            }

        window_metrics = {}
        for mname, msk in masks.items():
            window_metrics[mname] = {
                "mix_ghg_aer": stats_vs_hist(l_ga, msk),
                "mix_full_own": stats_vs_hist(l_own, msk),
                "mix_full_volc": stats_vs_hist(l_volc, msk),
                "salvi_eq9": stats_vs_hist(l_eq9, msk),
                "sum": stats_vs_hist(ls, msk),
            }

        return {
            "models": m_list,
            "n_models": len(m_list),
            "use_A2_hist": bool(use_A2),
            "full_1850_2014_feedbacks": {
                "lam_hist": float(lam_h_full),
                "lam_GHG": float(lb_mmm["hist-GHG"]),
                "lam_aer": float(lb_mmm["hist-aer"]),
                "lam_nat": float(lb_mmm["hist-nat"]),
                "lam_nat_volc": float(lam_nv_mmm),
                "dlam_aer_ghg": float(lb_mmm["hist-aer"] - lb_mmm["hist-GHG"]),
                "dlam_nat_ghg": float(lb_mmm["hist-nat"] - lb_mmm["hist-GHG"]),
                "dlam_nat_volc_ghg": float(lam_nv_mmm - lb_mmm["hist-GHG"]),
            },
            "window_30yr": window_metrics,
            "_ts": {
                "end_years": ey, "lam_hist": lh, "lam_sum": ls,
                "lam_mix_ga": l_ga, "lam_mix_own": l_own, "lam_mix_volc": l_volc, "lam_salvi_eq9": l_eq9,
                "var_ts": v_ts, "s_aer": sa_l, "s_nat": sn_l,
            },
        }

    salvi_mmm = {
        "smith7_with_nat_A1": compute_mmm_bridge(smith_nat_models, use_A2=False),
        "all8_with_nat_A1": compute_mmm_bridge(all_nat_models, use_A2=False),
        "salvi4_overlap_A1": compute_mmm_bridge(salvi4_overlap, use_A2=False),
        "salvi4_overlap_A2": compute_mmm_bridge(salvi4_overlap, use_A2=True),
    }
    mmm_plot_ts = salvi_mmm["smith7_with_nat_A1"]["_ts"]
    # Remove bulky raw _ts from JSON summary (keep clean summary numbers)
    salvi_mmm_json = {k: ({kk: vv for kk, vv in v.items() if kk != "_ts"} if v else None) for k, v in salvi_mmm.items()}

    # Cross-model GF summary (for each GF across all CMIP6 models!)
    gf_summary = {}
    for gn in list(GFMIP_MAIN) + [f"zhou2020_{c}" for c in ("NET", "SWCLD", "LWCLD", "ALB", "NONCLD", "CLD")]:
        gf_summary[gn] = {
            "dlam_ols_aer_ghg": mm_stats([model_results[m]["gf"][gn]["dlam_ols_aer_ghg"] for m in valid_models if gn in model_results[m]["gf"]]),
            "dlam_cum20_aer_ghg": mm_stats([model_results[m]["gf"][gn]["dlam_cum20_aer_ghg"] for m in valid_models if gn in model_results[m]["gf"]]),
            "dlam_cum20_sst_aer_ghg": mm_stats([model_results[m]["gf"][gn]["dlam_cum20_sst_aer_ghg"] for m in valid_models if gn in model_results[m]["gf"]]),
            "d_cum_hist": mm_stats([model_results[m]["gf"][gn]["d_cum_hist"] for m in valid_models if gn in model_results[m]["gf"]]),
            "d_cum_mix": mm_stats([model_results[m]["gf"][gn]["d_cum_mix"] for m in valid_models if gn in model_results[m]["gf"]]),
            "d_cum_intra": mm_stats([model_results[m]["gf"][gn]["d_cum_intra"] for m in valid_models if gn in model_results[m]["gf"]]),
        }

    # Warming vs cooling GF branch asymmetry check (incl. sign-matched: aer@cooling - GHG@warming)
    gf_branch_asym = {}
    for b in GFMIP_BRANCHES:
        w_vals = [model_results[m]["gf"][f"{b}_warming"]["dlam_ols_aer_ghg"] for m in valid_models if f"{b}_warming" in model_results[m]["gf"]]
        c_vals = [model_results[m]["gf"][f"{b}_cooling"]["dlam_ols_aer_ghg"] for m in valid_models if f"{b}_cooling" in model_results[m]["gf"]]
        bo_vals = [model_results[m]["gf"][f"{b}_both"]["dlam_ols_aer_ghg"] for m in valid_models if f"{b}_both" in model_results[m]["gf"]]
        ms_vals = [
            model_results[m]["gf"][f"{b}_cooling"]["lam_ols_aer"] - model_results[m]["gf"][f"{b}_warming"]["lam_ols_ghg"]
            for m in valid_models if f"{b}_cooling" in model_results[m]["gf"] and f"{b}_warming" in model_results[m]["gf"]
        ]
        gf_branch_asym[b] = {
            "both": mm_stats(bo_vals, False),
            "warming": mm_stats(w_vals, False),
            "cooling": mm_stats(c_vals, False),
            "matched_aer_cool_minus_ghg_warm": mm_stats(ms_vals, False),
        }

    # Mechanism correlations across Smith-matched models
    def corr_pair(xs, ys):
        x, y = [], []
        for a, b in zip(xs, ys):
            if a is not None and b is not None and np.isfinite(a) and np.isfinite(b):
                x.append(a); y.append(b)
        if len(x) < 4:
            return {"n": len(x), "r": np.nan}
        r = float(np.corrcoef(x, y)[0, 1])
        # Exact permutation p-value (exact if n<=9? fast MC 10000!)
        xa, ya = np.array(x), np.array(y)
        cnt = 0
        for _ in range(5000):
            if abs(np.corrcoef(xa, rng.permutation(ya))[0, 1]) >= abs(r) - 1e-12:
                cnt += 1
        return {"n": len(x), "r": r, "p_perm": float((cnt + 1) / 5001)}

    mech_corrs = {
        "dlam_A1_vs_smith_ERF_aer": corr_pair(
            [model_results[m]["dlam_aer_ghg_A1_ols"] for m in smith_models],
            [model_audit[m]["smith2020_Aerosols"] for m in smith_models],
        ),
        "dlam_A1_vs_GF_mean": corr_pair(
            [model_results[m]["dlam_aer_ghg_A1_ols"] for m in smith_models],
            [gf_dlam_per_model.get(m, np.nan) for m in smith_models],
        ),
        "dlam_A1_vs_trop_ratio_diff": corr_pair(
            [model_results[m]["dlam_aer_ghg_A1_ols"] for m in smith_models],
            [model_results[m]["pattern_diag"]["hist-aer"]["ratio_trop_glob"] - model_results[m]["pattern_diag"]["hist-GHG"]["ratio_trop_glob"] for m in smith_models],
        ),
        "dlam_A1_vs_nhext_ratio_diff": corr_pair(
            [model_results[m]["dlam_aer_ghg_A1_ols"] for m in smith_models],
            [model_results[m]["pattern_diag"]["hist-aer"]["ratio_nhext_glob"] - model_results[m]["pattern_diag"]["hist-GHG"]["ratio_nhext_glob"] for m in smith_models],
        ),
        "GF_mean_vs_trop_ratio_diff": corr_pair(
            [gf_dlam_per_model.get(m, np.nan) for m in valid_models],
            [model_results[m]["pattern_diag"]["hist-aer"]["ratio_trop_glob"] - model_results[m]["pattern_diag"]["hist-GHG"]["ratio_trop_glob"] for m in valid_models],
        ),
        "dlam_A1_vs_aer_cl_adj": corr_pair(
            [model_results[m]["dlam_aer_ghg_A1_ols"] for m in smith_models],
            [model_audit[m]["smith2020_Aerosols_cl_adj"] for m in smith_models],
        ),
        "GF_mean_vs_smith_ERF_aer": corr_pair(
            [gf_dlam_per_model.get(m, np.nan) for m in smith_models],
            [model_audit[m]["smith2020_Aerosols"] for m in smith_models],
        ),
        "GF_mean_vs_aer_cl_adj": corr_pair(
            [gf_dlam_per_model.get(m, np.nan) for m in smith_models],
            [model_audit[m]["smith2020_Aerosols_cl_adj"] for m in smith_models],
        ),
    }

    # Smith 2020 vs downloaded Zarr piClim check
    rfmip_crosscheck = []
    for m in valid_models:
        rz = model_audit[m]["rfmip_zarr"]
        sm_a = model_audit[m]["smith2020_Aerosols"]
        sm_4 = None
        sm_row = lookup_smith(df_smith, m, model_audit[m]["physics_ref"])
        if sm_row is not None and np.isfinite(sm_row.get("4xCO2", np.nan)):
            sm_4 = float(sm_row["4xCO2"])
        rfmip_crosscheck.append({
            "model": m,
            "zarr_4xCO2": rz.get("piClim-4xCO2", {}).get("mean"),
            "smith_4xCO2": sm_4,
            "zarr_aer": rz.get("piClim-aer", {}).get("mean"),
            "smith_aer": sm_a,
            "zarr_ghg": rz.get("piClim-ghg", {}).get("mean"),
            "smith_ghg": model_audit[m]["smith2020_WMGHGs"],
        })

    # -----------------------------------------------------------------------
    # Real climate system (1750-2024 -> anomalies rel 1850-1879): 2-layer EBM + Monte Carlo + Obs GFs
    # -----------------------------------------------------------------------
    yrs_e_full = np.arange(1750, 2025)
    yrs_obs_e = np.arange(1850, 2025)
    i1850 = 100  # index of 1850 inside yrs_e_full
    m_eb_base = (yrs_e_full >= 1850) & (yrs_e_full <= 1879)

    def eb_full(col):
        return df_eb.loc[1750:2024, col].values.astype(float)

    F_eb_full = {
        "ghg": eb_full("CO2") + eb_full("nonco2wmghg"),
        "aer": eb_full("aerosol"),
        "nat": eb_full("solar") + eb_full("volcanic"),
        "volc": eb_full("volcanic"),
        "solar": eb_full("solar"),
        "other": eb_full("anthro") - (eb_full("CO2") + eb_full("nonco2wmghg")) - eb_full("aerosol"),
        "total": eb_full("total"),
    }
    F_eb = {k: v[i1850:] - float(np.mean(v[m_eb_base])) for k, v in F_eb_full.items()}
    # Cross-check EBM dt convergence on median CMIP6 parameters (1750-2024)
    p_med = df_2l.median()
    ebm_conv = {}
    Tg_ref_f, _, _ = run_2layer_ebm(F_eb_full["ghg"], p_med["cmix"], p_med["cdeep"], p_med["lamg"], p_med["gamma_2l"], p_med["eff"], dt=1.0, n_sub=16)
    for nsub in (1, 4, 16):
        Tg_t, _, _ = run_2layer_ebm(F_eb_full["ghg"], p_med["cmix"], p_med["cdeep"], p_med["lamg"], p_med["gamma_2l"], p_med["eff"], dt=1.0, n_sub=nsub)
        ebm_conv[f"dt_{1.0/nsub:.4f}"] = float(np.max(np.abs(Tg_t - Tg_ref_f)))

    # Noise-free real-world agent warming trajectories (1750-2024, anomalies rel 1850-1879)
    def run_ebm_rel(Ff, pr):
        tf, _, nf = run_2layer_ebm(Ff, pr["cmix"], pr["cdeep"], pr["lamg"], pr["gamma_2l"], pr["eff"])
        t_a = tf[i1850:] - float(np.mean(tf[m_eb_base]))
        n_a = nf[i1850:] - float(np.mean(nf[m_eb_base]))
        return t_a, n_a

    Tg_e, Ng_e = run_ebm_rel(F_eb_full["ghg"], p_med)
    Ta_e, Na_e = run_ebm_rel(F_eb_full["aer"], p_med)
    Tn_e, Nn_e = run_ebm_rel(F_eb_full["nat"], p_med)
    Tv_e, Nv_e = run_ebm_rel(F_eb_full["volc"], p_med)
    Tsol_e, _ = run_ebm_rel(F_eb_full["solar"], p_med)
    To_e, No_e = run_ebm_rel(F_eb_full["other"], p_med)
    T_sum_e = Tg_e + Ta_e + Tn_e + To_e
    R_sum_e = (Ng_e + Na_e + Nn_e + No_e) - (F_eb["ghg"] + F_eb["aer"] + F_eb["nat"] + F_eb["other"])

    # Real-world forcing-mix weights across epochs (1850-2024)
    def mask_eb(y0, y1):
        return (yrs_obs_e >= y0) & (yrs_obs_e <= y1)

    m_e_50_79 = mask_eb(1950, 1979)
    m_e_55_74 = mask_eb(1955, 1974)
    m_e_75_94 = mask_eb(1975, 1994)
    m_e_80_14 = mask_eb(1980, 2014)
    m_e_80_24 = mask_eb(1980, 2024)
    m_e_95_14 = mask_eb(1995, 2014)
    m_e_95_24 = mask_eb(1995, 2024)
    m_e_00_49 = mask_eb(1900, 1949)
    m_e_70_49 = mask_eb(1870, 1949)

    real_weights = {
        "T_sum_cum_1955_74_K": float(np.mean(T_sum_e[m_e_55_74])),
        "T_aer_cum_1955_74_K": float(np.mean(Ta_e[m_e_55_74])),
        "T_sum_cum_1975_94_K": float(np.mean(T_sum_e[m_e_75_94])),
        "T_aer_cum_1975_94_K": float(np.mean(Ta_e[m_e_75_94])),
        "T_sum_cum_1995_14_K": float(np.mean(T_sum_e[m_e_95_14])),
        "T_aer_cum_1995_14_K": float(np.mean(Ta_e[m_e_95_14])),
        "T_sum_cum_1995_24_K": float(np.mean(T_sum_e[m_e_95_24])),
        "T_aer_cum_1995_24_K": float(np.mean(Ta_e[m_e_95_24])),
        "s_aer_ols_1950_79": ols_slope(Ta_e[m_e_50_79], T_sum_e[m_e_50_79]),
        "s_aer_ols_1980_14": ols_slope(Ta_e[m_e_80_14], T_sum_e[m_e_80_14]),
        "s_aer_ols_1980_24": ols_slope(Ta_e[m_e_80_24], T_sum_e[m_e_80_24]),
        "s_aer_ols_1995_24": ols_slope(Ta_e[m_e_95_24], T_sum_e[m_e_95_24]),
        "d_s_aer_ols_80_24_vs_50_79": ols_slope(Ta_e[m_e_80_24], T_sum_e[m_e_80_24]) - ols_slope(Ta_e[m_e_50_79], T_sum_e[m_e_50_79]),
        "d_s_aer_ols_80_14_vs_50_79": ols_slope(Ta_e[m_e_80_14], T_sum_e[m_e_80_14]) - ols_slope(Ta_e[m_e_50_79], T_sum_e[m_e_50_79]),
        "s_nat_ols_1950_79": ols_slope(Tn_e[m_e_50_79], T_sum_e[m_e_50_79]),
        "s_nat_ols_1980_14": ols_slope(Tn_e[m_e_80_14], T_sum_e[m_e_80_14]),
        "s_nat_ols_1980_24": ols_slope(Tn_e[m_e_80_24], T_sum_e[m_e_80_24]),
        "d_s_nat_ols_80_24_vs_50_79": ols_slope(Tn_e[m_e_80_24], T_sum_e[m_e_80_24]) - ols_slope(Tn_e[m_e_50_79], T_sum_e[m_e_50_79]),
        "d_s_nat_ols_80_14_vs_50_79": ols_slope(Tn_e[m_e_80_14], T_sum_e[m_e_80_14]) - ols_slope(Tn_e[m_e_50_79], T_sum_e[m_e_50_79]),
        "s_volc_ols_1950_79": ols_slope(Tv_e[m_e_50_79], T_sum_e[m_e_50_79]),
        "s_volc_ols_1980_24": ols_slope(Tv_e[m_e_80_24], T_sum_e[m_e_80_24]),
        "d_s_volc_ols_80_24_vs_50_79": ols_slope(Tv_e[m_e_80_24], T_sum_e[m_e_80_24]) - ols_slope(Tv_e[m_e_50_79], T_sum_e[m_e_50_79]),
        # Well-conditioned cumulative weights: 1975-1994 (aerosol peak) -> 1995-2024 / 1995-2014
        "w_aer_cum_1955_74_raw": float(np.mean(Ta_e[m_e_55_74]) / np.mean(T_sum_e[m_e_55_74])),
        "w_aer_cum_1975_94": float(np.mean(Ta_e[m_e_75_94]) / np.mean(T_sum_e[m_e_75_94])),
        "w_aer_cum_1995_14": float(np.mean(Ta_e[m_e_95_14]) / np.mean(T_sum_e[m_e_95_14])),
        "w_aer_cum_1995_24": float(np.mean(Ta_e[m_e_95_24]) / np.mean(T_sum_e[m_e_95_24])),
        "w_nat_cum_1955_74_raw": float(np.mean(Tn_e[m_e_55_74]) / np.mean(T_sum_e[m_e_55_74])),
        "w_nat_cum_1975_94": float(np.mean(Tn_e[m_e_75_94]) / np.mean(T_sum_e[m_e_75_94])),
        "w_nat_cum_1995_14": float(np.mean(Tn_e[m_e_95_14]) / np.mean(T_sum_e[m_e_95_14])),
        "w_nat_cum_1995_24": float(np.mean(Tn_e[m_e_95_24]) / np.mean(T_sum_e[m_e_95_24])),
        "d_w_aer_cum_95_24_vs_75_94": float(np.mean(Ta_e[m_e_95_24]) / np.mean(T_sum_e[m_e_95_24]) - np.mean(Ta_e[m_e_75_94]) / np.mean(T_sum_e[m_e_75_94])),
        "d_w_aer_cum_95_14_vs_75_94": float(np.mean(Ta_e[m_e_95_14]) / np.mean(T_sum_e[m_e_95_14]) - np.mean(Ta_e[m_e_75_94]) / np.mean(T_sum_e[m_e_75_94])),
        "d_w_nat_cum_95_24_vs_75_94": float(np.mean(Tn_e[m_e_95_24]) / np.mean(T_sum_e[m_e_95_24]) - np.mean(Tn_e[m_e_75_94]) / np.mean(T_sum_e[m_e_75_94])),
        "d_w_nat_cum_95_14_vs_75_94": float(np.mean(Tn_e[m_e_95_14]) / np.mean(T_sum_e[m_e_95_14]) - np.mean(Tn_e[m_e_75_94]) / np.mean(T_sum_e[m_e_75_94])),
        "d_w_aer_cum_95_24_vs_55_74_raw": float(np.mean(Ta_e[m_e_95_24]) / np.mean(T_sum_e[m_e_95_24]) - np.mean(Ta_e[m_e_55_74]) / np.mean(T_sum_e[m_e_55_74])),
        # Singularity-free aerosol-forced differential warming metric: (Ta(95-24)-Ta(55-74))/(Tsum(95-24)-Tsum(55-74))
        "s_aer_diff_95_24_m_55_74": float((np.mean(Ta_e[m_e_95_24]) - np.mean(Ta_e[m_e_55_74])) / (np.mean(T_sum_e[m_e_95_24]) - np.mean(T_sum_e[m_e_55_74]))),
        "d_lam_2l_heat_eff_ols_80_24_vs_50_79": ols_slope(R_sum_e[m_e_80_24], T_sum_e[m_e_80_24]) - ols_slope(R_sum_e[m_e_50_79], T_sum_e[m_e_50_79]),
        "d_lam_2l_heat_eff_cum_95_24_vs_75_94": float(np.mean(R_sum_e[m_e_95_24]) / np.mean(T_sum_e[m_e_95_24]) - np.mean(R_sum_e[m_e_75_94]) / np.mean(T_sum_e[m_e_75_94])),
        "dT_aer_ebm_1950_79_span": float(Ta_e[m_e_50_79][-1] - Ta_e[m_e_50_79][0]),
        "dT_sum_ebm_1950_79_span": float(T_sum_e[m_e_50_79][-1] - T_sum_e[m_e_50_79][0]),
        "dT_sum_ebm_1980_24_span": float(T_sum_e[m_e_80_24][-1] - T_sum_e[m_e_80_24][0]),
    }
    # Cross-check with AR6_ERF (1750-2019 -> anomalies rel 1850-1879)
    y19f = np.arange(1750, 2020)
    mb19 = (y19f >= 1850) & (y19f <= 1879)
    F_ar6_19f = {
        "ghg": (df_ar6.loc[1750:2019, "co2"] + df_ar6.loc[1750:2019, "nonco2_wmghg"]).values.astype(float),
        "aer": df_ar6.loc[1750:2019, "aerosol"].values.astype(float),
        "nat": df_ar6.loc[1750:2019, "total_natural"].values.astype(float),
        "other": (df_ar6.loc[1750:2019, "total_anthropogenic"] - df_ar6.loc[1750:2019, "co2"] - df_ar6.loc[1750:2019, "nonco2_wmghg"] - df_ar6.loc[1750:2019, "aerosol"]).values.astype(float),
    }
    def run_ebm_19(Ff):
        tf, _, _ = run_2layer_ebm(Ff, p_med["cmix"], p_med["cdeep"], p_med["lamg"], p_med["gamma_2l"], p_med["eff"])
        return tf[100:] - float(np.mean(tf[mb19]))
    Ts_19 = run_ebm_19(F_ar6_19f["ghg"]) + run_ebm_19(F_ar6_19f["aer"]) + run_ebm_19(F_ar6_19f["nat"]) + run_ebm_19(F_ar6_19f["other"])
    Ta_19 = run_ebm_19(F_ar6_19f["aer"])
    Tn_19 = run_ebm_19(F_ar6_19f["nat"])
    y19 = np.arange(1850, 2020)
    real_weights["ar6_check_d_w_aer_cum_95_14_vs_75_94"] = float(
        np.mean(Ta_19[(y19 >= 1995) & (y19 <= 2014)]) / np.mean(Ts_19[(y19 >= 1995) & (y19 <= 2014)])
        - np.mean(Ta_19[(y19 >= 1975) & (y19 <= 1994)]) / np.mean(Ts_19[(y19 >= 1975) & (y19 <= 1994)])
    )
    real_weights["ar6_check_d_s_aer_ols_80_14_vs_50_79"] = float(
        ols_slope(Ta_19[(y19 >= 1980) & (y19 <= 2014)], Ts_19[(y19 >= 1980) & (y19 <= 2014)])
        - ols_slope(Ta_19[(y19 >= 1950) & (y19 <= 1979)], Ts_19[(y19 >= 1950) & (y19 <= 1979)])
    )
    real_weights["ar6_check_s_nat_ols_1950_79"] = float(ols_slope(Tn_19[(y19 >= 1950) & (y19 <= 1979)], Ts_19[(y19 >= 1950) & (y19 <= 1979)]))
    real_weights["ar6_check_s_nat_ols_1980_14"] = float(ols_slope(Tn_19[(y19 >= 1980) & (y19 <= 2014)], Ts_19[(y19 >= 1980) & (y19 <= 2014)]))
    real_weights["ar6_check_d_s_nat_ols_80_14_vs_50_79"] = real_weights["ar6_check_s_nat_ols_1980_14"] - real_weights["ar6_check_s_nat_ols_1950_79"]
    real_weights["ar6_check_d_w_nat_cum_95_14_vs_75_94"] = float(
        np.mean(Tn_19[(y19 >= 1995) & (y19 <= 2014)]) / np.mean(Ts_19[(y19 >= 1995) & (y19 <= 2014)])
        - np.mean(Tn_19[(y19 >= 1975) & (y19 <= 1994)]) / np.mean(Ts_19[(y19 >= 1975) & (y19 <= 1994)])
    )

    # Observed SST-pattern Green's function feedback time variation (5 SST datasets + HadCRUT5 tas)
    hc_yrs = obs["hadcrut5_years"]
    hc_lat, hc_lon = obs["hadcrut5_lat"], obs["hadcrut5_lon"]
    hc_anom = unpack_i16(obs["hadcrut5_anom_i16"], float(obs["scale_2d"]))
    w_hc = cell_area_frac(hc_lat, hc_lon)
    # Compute global-mean HadCRUT5 anomaly (area-weighted over valid cells)
    hc_v = np.isfinite(hc_anom)
    hc_gm = np.sum(np.where(hc_v, hc_anom * w_hc[None], 0.0), axis=(1, 2)) / np.sum(np.where(hc_v, w_hc[None], 0.0), axis=(1, 2))

    obs_gf_res = {}
    for sname in OBS_SST_NAMES:
        syrs = obs[f"{sname}_years"]
        slat, slon = obs[f"{sname}_lat"], obs[f"{sname}_lon"]
        sanom = unpack_i16(obs[f"{sname}_anom_i16"], float(obs["scale_2d"]))
        sw = cell_area_frac(slat, slon)
        # Regrid GFs to dataset grid (2.5° for 4 datasets, 5.0° for kaplan!)
        common_y = np.intersect1d(syrs, hc_yrs)
        is_s = np.isin(syrs, common_y)
        is_h = np.isin(hc_yrs, common_y)
        a_s = sanom[is_s]
        t_hc = hc_gm[is_h]
        obs_gf_res[sname] = {}
        for gn in list(GFMIP_MAIN) + ["zhou2020_NET", "zhou2020_SWCLD", "zhou2020_LWCLD", "zhou2020_ALB", "zhou2020_NONCLD"]:
            if gn.startswith("zhou2020_"):
                if gn == "zhou2020_NONCLD":
                    G_src = sum(gf_raw[f"zhou2020_{c}_G"] for c in ("PL", "LR", "WV", "RH"))
                else:
                    G_src = gf_raw[f"{gn}_G"]
                Gl = conservative_regrid_2d(gf_raw["zhou2020_lat"], gf_raw["zhou2020_lon"], G_src, slat, slon)
            else:
                Gl = conservative_regrid_2d(gf_raw[f"{gn}_lat"], gf_raw[f"{gn}_lon"], gf_raw[f"{gn}_G"], slat, slon)
            dr, ds = gf_series(Gl, sw, a_s)
            def ep_cum(y0, y1, b0, b1):
                m1 = (common_y >= y0) & (common_y <= y1)
                m0 = (common_y >= b0) & (common_y <= b1)
                return float((np.mean(dr[m1]) - np.mean(dr[m0])) / (np.mean(t_hc[m1]) - np.mean(t_hc[m0])))
            def ep_ols(y0, y1):
                mk = (common_y >= y0) & (common_y <= y1)
                return ols_slope(dr[mk], t_hc[mk])
            def ep_ols_sst(y0, y1):
                mk = (common_y >= y0) & (common_y <= y1)
                return ols_slope(dr[mk], ds[mk])
            # Rolling 30-yr & 40-yr std (excluding years before 1900)
            r30 = [ols_slope(dr[j-29:j+1], t_hc[j-29:j+1]) for j in range(29, len(common_y)) if common_y[j] >= 1930]
            r40 = [ols_slope(dr[j-39:j+1], t_hc[j-39:j+1]) for j in range(39, len(common_y)) if common_y[j] >= 1940]
            obs_gf_res[sname][gn] = {
                "cum_1980_2014_vs_1900_29": ep_cum(1980, 2014, 1900, 1929),
                "cum_1980_2024_vs_1900_29": ep_cum(1980, 2024, 1900, 1929) if common_y[-1] >= 2024 else None,
                "cum_1955_1974_vs_1900_29": ep_cum(1955, 1974, 1900, 1929),
                "cum_1975_1994_vs_1900_29": ep_cum(1975, 1994, 1900, 1929),
                "cum_1995_2014_vs_1900_29": ep_cum(1995, 2014, 1900, 1929),
                "cum_1995_2024_vs_1900_29": ep_cum(1995, 2024, 1900, 1929) if common_y[-1] >= 2024 else None,
                "d_cum_95_14_vs_55_74": ep_cum(1995, 2014, 1900, 1929) - ep_cum(1955, 1974, 1900, 1929),
                "d_cum_95_24_vs_75_94": (ep_cum(1995, 2024, 1900, 1929) - ep_cum(1975, 1994, 1900, 1929)) if common_y[-1] >= 2024 else None,
                "ols_1980_2014": ep_ols(1980, 2014),
                "ols_1980_2024": ep_ols(1980, 2024) if common_y[-1] >= 2024 else None,
                "ols_1985_2014": ep_ols(1985, 2014),
                "ols_1995_2024": ep_ols(1995, 2024) if common_y[-1] >= 2024 else None,
                "ols_1950_1979": ep_ols(1950, 1979),
                "ols_1980_2014_m_1950_1979": ep_ols(1980, 2014) - ep_ols(1950, 1979),
                "ols_1980_2024_m_1950_1979": (ep_ols(1980, 2024) - ep_ols(1950, 1979)) if common_y[-1] >= 2024 else None,
                "ols_1980_2024_sst": ep_ols_sst(1980, 2024) if common_y[-1] >= 2024 else None,
                "r30_sd": float(np.std(r30, ddof=1)),
                "r40_sd": float(np.std(r40, ddof=1)),
            }

    # Observed GF resolution & latitude cutoff convergence (5.0°, 2.5°, 1.25° on COBE2 & HadISST!)
    res_conv = {}
    for sname in ("cobe2", "hadisst"):
        res_conv[sname] = {}
        syrs = obs[f"{sname}_years"]
        slat, slon = obs[f"{sname}_lat"], obs[f"{sname}_lon"]
        sanom = unpack_i16(obs[f"{sname}_anom_i16"], float(obs["scale_2d"]))
        d25 = np.nanmean(sanom[(syrs >= 1980) & (syrs <= 2014)], axis=0) - np.nanmean(sanom[(syrs >= 1950) & (syrs <= 1979)], axis=0)
        lat50 = np.linspace(-87.5, 87.5, 36)
        lon50 = np.linspace(2.5, 357.5, 72)
        d50 = conservative_regrid_2d(slat, slon, d25, lat50, lon50)
        d125 = obs[f"{sname}_1p25_e1980_2014_m_1950_1979"].astype(float)
        la125, lo125 = obs[f"{sname}_1p25_lat"].astype(float), obs[f"{sname}_1p25_lon"].astype(float)
        # Normalize by HadCRUT5 difference over same epochs
        dT_hc = float(np.mean(hc_gm[(hc_yrs >= 1980) & (hc_yrs <= 2014)]) - np.mean(hc_gm[(hc_yrs >= 1950) & (hc_yrs <= 1979)]))
        for gn in ("cam5_both", "gfdlam4_both", "zhou2020_NET"):
            g_la, g_lo, g_ar = (gf_raw["zhou2020_lat"], gf_raw["zhou2020_lon"], gf_raw["zhou2020_NET_G"]) if gn == "zhou2020_NET" else (gf_raw[f"{gn}_lat"], gf_raw[f"{gn}_lon"], gf_raw[f"{gn}_G"])
            row = {}
            for rtag, t_la, t_lo, fld in [("5.0deg", lat50, lon50, d50), ("2.5deg", slat, slon, d25), ("1.25deg", la125, lo125, d125)]:
                Gr = conservative_regrid_2d(g_la, g_lo, g_ar, t_la, t_lo)
                wt = cell_area_frac(t_la, t_lo)
                dr, ds = gf_series(Gr, wt, fld[None])
                row[rtag] = float(dr[0] / dT_hc)
            # Latitude cutoff check on 2.5°
            Gr25 = conservative_regrid_2d(g_la, g_lo, g_ar, slat, slon)
            wt25 = cell_area_frac(slat, slon)
            for lcut in (60, 75, 90):
                dr_l, _ = gf_series(Gr25, wt25, d25[None], lat_masks_25[lcut])
                row[f"lat{lcut}"] = float(dr_l[0] / dT_hc)
            res_conv[sname][gn] = row

    # Observed rolling 30-yr & 40-yr mean shift across all 5 SST datasets x 6 GFMIP GFs
    obs_shift_vals_cum = []
    for sn in OBS_SST_NAMES:
        for gn in GFMIP_MAIN:
            obs_shift_vals_cum.append(obs_gf_res[sn][gn]["d_cum_95_14_vs_55_74"])

    # Monte Carlo for real-world forcing-composition feedback shift (N = 2000, 10000, 40000 convergence!)
    dlam_A1_arr = np.array([model_results[m]["dlam_aer_ghg_A1_ols"] for m in smith_models], float)
    dlam_GF_arr = np.array([gf_dlam_per_model[m] for m in valid_models if m in gf_dlam_per_model], float)
    # AR6 SSP245 aerosol 1850->2014 uncertainty (relative scale factors around ERF_best 2014)
    aer_2014_best = float(F_eb["aer"][164])  # 2014 - 1850
    aer_2014_p05 = float(df_p05.loc[2014, "aerosol-radiation_interactions"] + df_p05.loc[2014, "aerosol-cloud_interactions"] - (df_p05.loc[1850, "aerosol-radiation_interactions"] + df_p05.loc[1850, "aerosol-cloud_interactions"]))
    aer_2014_p95 = float(df_p95.loc[2014, "aerosol-radiation_interactions"] + df_p95.loc[2014, "aerosol-cloud_interactions"] - (df_p95.loc[1850, "aerosol-radiation_interactions"] + df_p95.loc[1850, "aerosol-cloud_interactions"]))
    # Note: aer < 0, so p05 is more negative (-1.926) and p95 is less negative (-0.254)
    f_aer_lo = aer_2014_p95 / aer_2014_best  # ~0.23
    f_aer_hi = aer_2014_p05 / aer_2014_best  # ~1.71

    def run_mc_real(n_mc, dlam_mean, dlam_sd, seed=14661):
        rg = np.random.default_rng(seed)
        # Draw f_aer (clipped to >= 0.1 to stay physically negative aerosol ERF)
        f_aer = np.clip(split_normal_sample(1.0, f_aer_lo, f_aer_hi, n_mc, rg), 0.1, 2.5)
        dl = rg.normal(dlam_mean, dlam_sd, size=n_mc)
        # Draw CMIP6 2-layer EBM parameter rows (precompute per-row agent T vectors once -> instant!)
        n_rows = len(df_2l)
        T_rows = np.empty((n_rows, 3, len(yrs_obs_e)), dtype=float)
        R_rows = np.empty((n_rows, len(yrs_obs_e)), dtype=float)
        for ir in range(n_rows):
            pr = df_2l.iloc[ir]
            tg, ng = run_ebm_rel(F_eb_full["ghg"], pr)
            ta, na = run_ebm_rel(F_eb_full["aer"], pr)
            tn, nn = run_ebm_rel(F_eb_full["nat"], pr)
            to, no = run_ebm_rel(F_eb_full["other"], pr)
            T_rows[ir, 0] = tg + tn + to
            T_rows[ir, 1] = ta
            T_rows[ir, 2] = tg
            R_rows[ir] = (ng + na + nn + no) - (F_eb["ghg"] + F_eb["aer"] + F_eb["nat"] + F_eb["other"])
        row_idx = rg.integers(0, n_rows, size=n_mc)
        # Well-conditioned epoch-mean (cumulative rel 1850-1879) aerosol weights: 1975-1994 -> 1995-2024
        T_o_75 = T_rows[row_idx, 0][:, m_e_75_94].mean(axis=1)
        T_a_75 = T_rows[row_idx, 1][:, m_e_75_94].mean(axis=1)
        T_o_55 = T_rows[row_idx, 0][:, m_e_55_74].mean(axis=1)
        T_a_55 = T_rows[row_idx, 1][:, m_e_55_74].mean(axis=1)
        T_o_95 = T_rows[row_idx, 0][:, m_e_95_24].mean(axis=1)
        T_a_95 = T_rows[row_idx, 1][:, m_e_95_24].mean(axis=1)
        T_o_9514 = T_rows[row_idx, 0][:, m_e_95_14].mean(axis=1)
        T_a_9514 = T_rows[row_idx, 1][:, m_e_95_14].mean(axis=1)
        den_75 = T_o_75 + f_aer * T_a_75
        den_55 = T_o_55 + f_aer * T_a_55
        den_95 = T_o_95 + f_aer * T_a_95
        den_9514 = T_o_9514 + f_aer * T_a_9514
        ok_7595 = (den_75 >= 0.15) & (den_95 >= 0.15)
        w75 = (f_aer * T_a_75) / np.where(ok_7595, den_75, np.nan)
        w95 = (f_aer * T_a_95) / np.where(ok_7595, den_95, np.nan)
        w9514 = (f_aer * T_a_9514) / np.where((den_75 >= 0.15) & (den_9514 >= 0.15), den_9514, np.nan)
        d_mix_cum_9524_7594 = (w95 - w75) * dl
        d_mix_cum_9514_7594 = (w9514 - w75) * dl
        # Singularity-free differential flux shift: dR_mix = dl * f_aer * (Ta_95 - Ta_55), normalized by dT_sum
        dR_mix_9524_5574 = dl * f_aer * (T_a_95 - T_a_55)
        dT_sum_9524_5574 = (T_o_95 + f_aer * T_a_95) - (T_o_55 + f_aer * T_a_55)
        d_mix_diff_9524_5574 = dR_mix_9524_5574 / np.where(dT_sum_9524_5574 >= 0.25, dT_sum_9524_5574, np.nan)
        frac_mid_sing = float(np.mean(den_55 < 0.15))

        # Exact OLS rolling-window shift (1980-2024 minus 1950-1979) — compute Cov/Var vectorized!
        def vec_s_aer(mk):
            to_m = T_rows[row_idx, 0][:, mk]
            ta_m = T_rows[row_idx, 1][:, mk]
            ts_m = to_m + f_aer[:, None] * ta_m
            ts_c = ts_m - ts_m.mean(axis=1, keepdims=True)
            ta_c = ta_m - ta_m.mean(axis=1, keepdims=True)
            var_ts = np.mean(ts_c ** 2, axis=1)
            cov = np.mean(f_aer[:, None] * ta_c * ts_c, axis=1)
            return cov / np.where(var_ts > 0.005, var_ts, np.nan), var_ts

        s50, v50 = vec_s_aer(m_e_50_79)
        s80, v80 = vec_s_aer(m_e_80_24)
        d_mix_ols_8024 = (s80 - s50) * dl

        def qstats(x):
            xf = x[np.isfinite(x)]
            if len(xf) == 0:
                return {"frac_valid": 0.0, "p05": np.nan, "p16": np.nan, "p50": np.nan, "p84": np.nan, "p95": np.nan, "abs_p50": np.nan, "abs_p95": np.nan, "p_pos": np.nan}
            return {
                "frac_valid": float(len(xf) / len(x)),
                "p05": float(np.percentile(xf, 5)),
                "p16": float(np.percentile(xf, 16)),
                "p50": float(np.percentile(xf, 50)),
                "p84": float(np.percentile(xf, 84)),
                "p95": float(np.percentile(xf, 95)),
                "abs_p50": float(np.percentile(np.abs(xf), 50)),
                "abs_p95": float(np.percentile(np.abs(xf), 95)),
                "p_pos": float(np.mean(xf > 0)),
            }

        return {
            "n_mc": int(n_mc),
            "frac_1955_74_dTsum_lt_0p15K": frac_mid_sing,
            "d_mix_cum_9524_vs_7594": qstats(d_mix_cum_9524_7594),
            "d_mix_cum_9514_vs_7594": qstats(d_mix_cum_9514_7594),
            "d_mix_diff_9524_vs_5574_Wm2K": qstats(d_mix_diff_9524_5574),
            "dR_mix_9524_m_5574_Wm2": qstats(dR_mix_9524_5574),
            "d_mix_ols_8024_vs_5079": qstats(d_mix_ols_8024),
            "d_w_cum_9524_vs_7594": qstats(w95 - w75),
            "d_s_ols_8024_vs_5079": qstats(s80 - s50),
        }

    # Note: predictive SD for new real-world draw uses sqrt(1 + 1/n) * sd? Keep both sample SD and report formula!
    sd_A1 = float(np.std(dlam_A1_arr, ddof=1)) if len(dlam_A1_arr) > 1 else 0.0
    mean_A1 = float(np.mean(dlam_A1_arr))
    sd_GF = float(np.std(dlam_GF_arr, ddof=1)) if len(dlam_GF_arr) > 1 else 0.0
    mean_GF = float(np.mean(dlam_GF_arr))
    mc_conv = {
        f"A1_N{nm}": run_mc_real(nm, mean_A1, sd_A1, seed=14661 + nm)
        for nm in (2000, 10000, 40000)
    }
    mc_GF = run_mc_real(10000, mean_GF, sd_GF, seed=9914661)
    # Also compute MC using fixed best-estimate aerosol ERF (to isolate dlam spread vs ERF spread!)
    mc_A1_fixed_aer = {}
    rg_f = np.random.default_rng(7714661)
    dl_f = rg_f.normal(mean_A1, sd_A1, size=10000)
    d_fix = (real_weights["d_w_aer_cum_95_24_vs_75_94"]) * dl_f
    mc_A1_fixed_aer["d_mix_cum_9524_vs_7594"] = {
        "p05": float(np.percentile(d_fix, 5)), "p50": float(np.percentile(d_fix, 50)), "p95": float(np.percentile(d_fix, 95)),
    }
    d_fix_ols = (real_weights["d_s_aer_ols_80_24_vs_50_79"]) * dl_f
    mc_A1_fixed_aer["d_mix_ols_8024_vs_5079"] = {
        "p05": float(np.percentile(d_fix_ols, 5)), "p50": float(np.percentile(d_fix_ols, 50)), "p95": float(np.percentile(d_fix_ols, 95)),
    }

    # -----------------------------------------------------------------------
    # Real-world Monte Carlo with natural/volcanic forcing keeping its own feedback (Request #3)
    # -----------------------------------------------------------------------
    # AR6 SSP2-4.5 volcanic forcing uncertainty ratio (exact +/-12.0% across eruption years)
    volc_1992_b = float(df_ar6.loc[1992, "volcanic"])
    f_nat_hi_12 = float(df_p05.loc[1992, "volcanic"]) / volc_1992_b  # ~1.120
    f_nat_lo_12 = float(df_p95.loc[1992, "volcanic"]) / volc_1992_b  # ~0.880

    # Precompute 2-layer EBM responses across all CMIP6 parameter rows once (fast!)
    n_rows_2l = len(df_2l)
    T_rows_4 = np.empty((n_rows_2l, 5, len(yrs_obs_e)), dtype=float)
    for ir in range(n_rows_2l):
        pr = df_2l.iloc[ir]
        tg_r, _ = run_ebm_rel(F_eb_full["ghg"], pr)
        ta_r, _ = run_ebm_rel(F_eb_full["aer"], pr)
        tn_r, _ = run_ebm_rel(F_eb_full["nat"], pr)
        tv_r, _ = run_ebm_rel(F_eb_full["volc"], pr)
        tsol_r, _ = run_ebm_rel(F_eb_full["solar"], pr)
        to_r, _ = run_ebm_rel(F_eb_full["other"], pr)
        T_rows_4[ir, 0] = tg_r + to_r           # GHG + other minor anthro
        T_rows_4[ir, 1] = ta_r                  # anthropogenic aerosol
        T_rows_4[ir, 2] = tn_r                  # natural (volcanic + solar)
        T_rows_4[ir, 3] = tv_r                  # volcanic only
        T_rows_4[ir, 4] = tg_r + to_r + tsol_r  # GHG + other + solar (when volcanic separated)

    def run_mc_real_full_mix(
        n_mc, dl_aer_mean, dl_aer_sd, dl_nat_mean, dl_nat_sd,
        dl_corr=0.0, f_nat_lo=f_nat_lo_12, f_nat_hi=f_nat_hi_12,
        volc_only=False, do_rolling=False, seed=24661,
        dist_mode="normal", student_df=None, emp_pairs=None
    ):
        rg = np.random.default_rng(seed)
        f_aer = np.clip(split_normal_sample(1.0, f_aer_lo, f_aer_hi, n_mc, rg), 0.1, 2.5)
        if f_nat_hi > f_nat_lo:
            f_nat = np.clip(split_normal_sample(1.0, f_nat_lo, f_nat_hi, n_mc, rg), 0.25, 2.0)
        else:
            f_nat = np.ones(n_mc, dtype=float)

        # Draw (dlam_aer, dlam_nat), preserving bivariate correlation when requested
        if dist_mode == "empirical" and emp_pairs is not None:
            p_arr = np.asarray(emp_pairs, dtype=float)
            e_idx = rg.integers(0, len(p_arr), size=n_mc)
            dl_a = p_arr[e_idx, 0]
            dl_n = p_arr[e_idx, 1]
        else:
            z1 = rg.standard_normal(n_mc)
            z2 = rg.standard_normal(n_mc)
            rho_c = float(np.clip(dl_corr, -0.99, 0.99))
            if dist_mode == "student_t" and student_df is not None:
                # Exact Bayesian bivariate Student-t predictive draw: scale = sqrt(1 + 1/n) / sqrt(chi2_df / df)
                n_eff = float(student_df + 1)
                sc = np.sqrt((1.0 + 1.0 / n_eff) / (rg.chisquare(student_df, size=n_mc) / float(student_df)))
                dl_a = dl_aer_mean + sc * dl_aer_sd * z1
                dl_n = dl_nat_mean + sc * dl_nat_sd * (rho_c * z1 + np.sqrt(1.0 - rho_c ** 2) * z2)
            else:
                dl_a = dl_aer_mean + dl_aer_sd * z1
                dl_n = dl_nat_mean + dl_nat_sd * (rho_c * z1 + np.sqrt(1.0 - rho_c ** 2) * z2)

        row_idx = rg.integers(0, n_rows_2l, size=n_mc)
        i_base = 4 if volc_only else 0
        i_nat = 3 if volc_only else 2

        T_b_75 = T_rows_4[row_idx, i_base][:, m_e_75_94].mean(axis=1)
        T_a_75 = T_rows_4[row_idx, 1][:, m_e_75_94].mean(axis=1)
        T_n_75 = T_rows_4[row_idx, i_nat][:, m_e_75_94].mean(axis=1)
        T_b_55 = T_rows_4[row_idx, i_base][:, m_e_55_74].mean(axis=1)
        T_a_55 = T_rows_4[row_idx, 1][:, m_e_55_74].mean(axis=1)
        T_n_55 = T_rows_4[row_idx, i_nat][:, m_e_55_74].mean(axis=1)
        T_b_95 = T_rows_4[row_idx, i_base][:, m_e_95_24].mean(axis=1)
        T_a_95 = T_rows_4[row_idx, 1][:, m_e_95_24].mean(axis=1)
        T_n_95 = T_rows_4[row_idx, i_nat][:, m_e_95_24].mean(axis=1)
        T_b_9514 = T_rows_4[row_idx, i_base][:, m_e_95_14].mean(axis=1)
        T_a_9514 = T_rows_4[row_idx, 1][:, m_e_95_14].mean(axis=1)
        T_n_9514 = T_rows_4[row_idx, i_nat][:, m_e_95_14].mean(axis=1)

        den_75 = T_b_75 + f_aer * T_a_75 + f_nat * T_n_75
        den_55 = T_b_55 + f_aer * T_a_55 + f_nat * T_n_55
        den_95 = T_b_95 + f_aer * T_a_95 + f_nat * T_n_95
        den_9514 = T_b_9514 + f_aer * T_a_9514 + f_nat * T_n_9514
        ok_7595 = (den_75 >= 0.15) & (den_95 >= 0.15)
        ok_7514 = (den_75 >= 0.15) & (den_9514 >= 0.15)

        wa75 = (f_aer * T_a_75) / np.where(ok_7595, den_75, np.nan)
        wa95 = (f_aer * T_a_95) / np.where(ok_7595, den_95, np.nan)
        wn75 = (f_nat * T_n_75) / np.where(ok_7595, den_75, np.nan)
        wn95 = (f_nat * T_n_95) / np.where(ok_7595, den_95, np.nan)

        wa9514 = (f_aer * T_a_9514) / np.where(ok_7514, den_9514, np.nan)
        wn9514 = (f_nat * T_n_9514) / np.where(ok_7514, den_9514, np.nan)
        wa75_14 = (f_aer * T_a_75) / np.where(ok_7514, den_75, np.nan)
        wn75_14 = (f_nat * T_n_75) / np.where(ok_7514, den_75, np.nan)

        d_cum_9524_aer = (wa95 - wa75) * dl_a
        d_cum_9524_nat = (wn95 - wn75) * dl_n
        d_cum_9524_tot = d_cum_9524_aer + d_cum_9524_nat
        d_cum_9514_tot = (wa9514 - wa75_14) * dl_a + (wn9514 - wn75_14) * dl_n

        # Singularity-free differential flux shift (1995-2024 minus 1955-1974)
        dR_aer = dl_a * f_aer * (T_a_95 - T_a_55)
        dR_nat = dl_n * f_nat * (T_n_95 - T_n_55)
        dR_tot = dR_aer + dR_nat
        dT_tot = den_95 - den_55
        d_diff_tot = dR_tot / np.where(dT_tot >= 0.25, dT_tot, np.nan)

        # OLS epoch shift (1980-2024 minus 1950-1979)
        def vec_s_aer_nat(mk):
            tb_m = T_rows_4[row_idx, i_base][:, mk]
            ta_m = T_rows_4[row_idx, 1][:, mk]
            tn_m = T_rows_4[row_idx, i_nat][:, mk]
            ts_m = tb_m + f_aer[:, None] * ta_m + f_nat[:, None] * tn_m
            ts_c = ts_m - ts_m.mean(axis=1, keepdims=True)
            ta_c = ta_m - ta_m.mean(axis=1, keepdims=True)
            tn_c = tn_m - tn_m.mean(axis=1, keepdims=True)
            var_ts = np.mean(ts_c ** 2, axis=1)
            sa = np.mean(f_aer[:, None] * ta_c * ts_c, axis=1) / np.where(var_ts > 0.005, var_ts, np.nan)
            sn = np.mean(f_nat[:, None] * tn_c * ts_c, axis=1) / np.where(var_ts > 0.005, var_ts, np.nan)
            return sa, sn, var_ts

        sa50, sn50, _ = vec_s_aer_nat(m_e_50_79)
        sa80, sn80, _ = vec_s_aer_nat(m_e_80_24)
        d_ols_8024_aer = (sa80 - sa50) * dl_a
        d_ols_8024_nat = (sn80 - sn50) * dl_n
        d_ols_8024_tot = d_ols_8024_aer + d_ols_8024_nat

        def qstats(x):
            xf = x[np.isfinite(x)]
            if len(xf) == 0:
                return {"frac_valid": 0.0, "p05": np.nan, "p16": np.nan, "p50": np.nan, "p84": np.nan, "p95": np.nan, "abs_p50": np.nan, "abs_p95": np.nan, "p_pos": np.nan}
            return {
                "frac_valid": float(len(xf) / len(x)),
                "p05": float(np.percentile(xf, 5)),
                "p16": float(np.percentile(xf, 16)),
                "p50": float(np.percentile(xf, 50)),
                "p84": float(np.percentile(xf, 84)),
                "p95": float(np.percentile(xf, 95)),
                "abs_p50": float(np.percentile(np.abs(xf), 50)),
                "abs_p95": float(np.percentile(np.abs(xf), 95)),
                "p_pos": float(np.mean(xf > 0)),
            }

        res = {
            "n_mc": int(n_mc),
            "frac_1955_74_dTsum_lt_0p15K": float(np.mean(den_55 < 0.15)),
            "d_mix_cum_9524_vs_7594": qstats(d_cum_9524_tot),
            "d_mix_cum_9524_vs_7594_aer_part": qstats(d_cum_9524_aer),
            "d_mix_cum_9524_vs_7594_nat_part": qstats(d_cum_9524_nat),
            "d_mix_cum_9514_vs_7594": qstats(d_cum_9514_tot),
            "d_mix_diff_9524_vs_5574_Wm2K": qstats(d_diff_tot),
            "dR_mix_9524_m_5574_Wm2": qstats(dR_tot),
            "d_mix_ols_8024_vs_5079": qstats(d_ols_8024_tot),
            "d_mix_ols_8024_vs_5079_aer_part": qstats(d_ols_8024_aer),
            "d_mix_ols_8024_vs_5079_nat_part": qstats(d_ols_8024_nat),
            "d_s_nat_ols_8024_vs_5079": qstats(sn80 - sn50),
            "d_w_nat_cum_9524_vs_7594": qstats(wn95 - wn75),
        }

        # Real-world 30-yr rolling-window RMS distribution (subsample <= 4000 draws for speed)
        if do_rolling:
            ns = min(4000, n_mc)
            ri_s = row_idx[:ns]
            fa_s, fn_s = f_aer[:ns, None], f_nat[:ns, None]
            dla_s, dln_s = dl_a[:ns], dl_n[:ns]
            n_win = len(yrs_obs_e) - 29
            lm_ga_w = np.full((ns, n_win), np.nan)
            lm_full_w = np.full((ns, n_win), np.nan)
            v_w = np.full((ns, n_win), np.nan)
            ey_w = yrs_obs_e[29:]
            for iw in range(n_win):
                sl = slice(iw, iw + 30)
                tb_m = T_rows_4[ri_s, i_base, sl]
                ta_m = T_rows_4[ri_s, 1, sl]
                tn_m = T_rows_4[ri_s, i_nat, sl]
                ts_m = tb_m + fa_s * ta_m + fn_s * tn_m
                ts_c = ts_m - ts_m.mean(axis=1, keepdims=True)
                ta_c = ta_m - ta_m.mean(axis=1, keepdims=True)
                tn_c = tn_m - tn_m.mean(axis=1, keepdims=True)
                vt = np.mean(ts_c ** 2, axis=1)
                v_w[:, iw] = vt
                ok = vt > 0.002
                sa_w = np.where(ok, np.mean(fa_s * ta_c * ts_c, axis=1) / np.where(ok, vt, 1.0), np.nan)
                sn_w = np.where(ok, np.mean(fn_s * tn_c * ts_c, axis=1) / np.where(ok, vt, 1.0), np.nan)
                lm_ga_w[:, iw] = sa_w * dla_s
                lm_full_w[:, iw] = sa_w * dla_s + sn_w * dln_s

            def row_rms(mat, cond):
                out_r = np.full(ns, np.nan)
                for ii in range(ns):
                    vals = mat[ii, cond[ii]]
                    vals = vals[np.isfinite(vals)]
                    if len(vals) >= 10:
                        out_r[ii] = float(np.sqrt(np.mean((vals - np.mean(vals)) ** 2)))
                return qstats(out_r)

            c_wc = (v_w >= 0.015) & (ey_w[None, :] >= 1900)
            c_all = (v_w >= 0.002)
            res["rolling_30yr_rms_wc_1900_2024_ghg_aer"] = row_rms(lm_ga_w, c_wc)
            res["rolling_30yr_rms_wc_1900_2024_full_mix"] = row_rms(lm_full_w, c_wc)
            res["rolling_30yr_rms_all_1879_2024_ghg_aer"] = row_rms(lm_ga_w, c_all)
            res["rolling_30yr_rms_all_1879_2024_full_mix"] = row_rms(lm_full_w, c_all)

        return res

    # Empirical joint (dlam_aer, dlam_nat) parameters from Smith-matched models with hist-nat (n=7)
    dlam_aer_s7 = np.array([model_results[m]["dlam_aer_ghg_A1_ols"] for m in smith_nat_models], float)
    dlam_nat_s7 = np.array([model_results[m]["dlam_nat_ghg_A1_ols"] for m in smith_nat_models], float)
    dlam_nat_volc_s7 = np.array([model_results[m]["dlam_nat_volc_ghg_A1_ols"] for m in smith_nat_models], float)
    mean_aer_s7, sd_aer_s7 = float(np.mean(dlam_aer_s7)), float(np.std(dlam_aer_s7, ddof=1))
    mean_nat_s7, sd_nat_s7 = float(np.mean(dlam_nat_s7)), float(np.std(dlam_nat_s7, ddof=1))
    corr_aer_nat_s7 = float(np.corrcoef(dlam_aer_s7, dlam_nat_s7)[0, 1])
    mean_natv_s7, sd_natv_s7 = float(np.mean(dlam_nat_volc_s7)), float(np.std(dlam_nat_volc_s7, ddof=1))
    corr_aer_natv_s7 = float(np.corrcoef(dlam_aer_s7, dlam_nat_volc_s7)[0, 1])

    # Forcing-free 6-GFMIP (dlam_aer_GF, dlam_nat_GF) on all 8 models with hist-nat
    gf_nat_m = [m for m in all_nat_models if m in gf_dlam_per_model and m in gf_dlam_nat_per_model]
    gf_aer_arr8 = np.array([gf_dlam_per_model[m] for m in gf_nat_m], float)
    gf_nat_arr8 = np.array([gf_dlam_nat_per_model[m] for m in gf_nat_m], float)

    mc_full_mix_conv = {
        f"A1_full_N{nm}": run_mc_real_full_mix(
            nm, mean_aer_s7, sd_aer_s7, mean_nat_s7, sd_nat_s7,
            dl_corr=corr_aer_nat_s7, do_rolling=(nm == 40000), seed=34661 + nm
        )
        for nm in (2000, 10000, 40000)
    }
    mc_full_mix_sens = {
        "indep_n9_aer_n7_nat": run_mc_real_full_mix(10000, mean_A1, sd_A1, mean_nat_s7, sd_nat_s7, dl_corr=0.0, seed=44661),
        "f_nat_25pct": run_mc_real_full_mix(10000, mean_aer_s7, sd_aer_s7, mean_nat_s7, sd_nat_s7, dl_corr=corr_aer_nat_s7, f_nat_lo=0.75, f_nat_hi=1.25, seed=44662),
        "f_nat_fixed": run_mc_real_full_mix(10000, mean_aer_s7, sd_aer_s7, mean_nat_s7, sd_nat_s7, dl_corr=corr_aer_nat_s7, f_nat_lo=1.0, f_nat_hi=1.0, seed=44663),
        "volc_only_nat_volc": run_mc_real_full_mix(10000, mean_aer_s7, sd_aer_s7, mean_natv_s7, sd_natv_s7, dl_corr=corr_aer_natv_s7, volc_only=True, do_rolling=True, seed=44664),
        "GF_full_mix_n8": run_mc_real_full_mix(
            10000, float(np.mean(gf_aer_arr8)), float(np.std(gf_aer_arr8, ddof=1)),
            float(np.mean(gf_nat_arr8)), float(np.std(gf_nat_arr8, ddof=1)),
            dl_corr=float(np.corrcoef(gf_aer_arr8, gf_nat_arr8)[0, 1]), do_rolling=True, seed=44665
        ),
        "salvi2023_mmm_fixed": run_mc_real_full_mix(10000, 0.12, 0.0, -0.35, 0.0, dl_corr=0.0, do_rolling=True, seed=44666),
        "student_t6_predictive": run_mc_real_full_mix(
            10000, mean_aer_s7, sd_aer_s7, mean_nat_s7, sd_nat_s7,
            dl_corr=corr_aer_nat_s7, dist_mode="student_t", student_df=len(smith_nat_models) - 1, seed=44667
        ),
        "empirical_model_boot": run_mc_real_full_mix(
            10000, mean_aer_s7, sd_aer_s7, mean_nat_s7, sd_nat_s7,
            dist_mode="empirical", emp_pairs=np.column_stack([dlam_aer_s7, dlam_nat_s7]), seed=44668
        ),
        "eiv_deattenuated_nat": run_mc_real_full_mix(
            10000, mean_aer_s7, sd_aer_s7, -0.347292, sd_nat_s7,
            dl_corr=corr_aer_nat_s7, do_rolling=True, seed=44670
        ),
        "mmm7_deattenuated_nat": run_mc_real_full_mix(
            10000, mean_aer_s7, sd_aer_s7,
            salvi_mmm_json["smith7_with_nat_A1"]["full_1850_2014_feedbacks"]["dlam_nat_ghg"], sd_nat_s7,
            dl_corr=corr_aer_nat_s7, do_rolling=True, seed=44671
        ),
    }

    # Additional forcing-product sensitivity: AR6_ERF (1750-2014) full-mix OLS 1980-2014 vs 1950-1979 MC
    yrs_ar6_full = np.arange(1750, 2015)
    m_ar6_base = (yrs_ar6_full >= 1850) & (yrs_ar6_full <= 1879)
    i1850_a = int(np.where(yrs_ar6_full == 1850)[0][0])
    F_ar6_ghg_full = (df_ar6.loc[1750:2014, "co2"] + df_ar6.loc[1750:2014, "ch4"] + df_ar6.loc[1750:2014, "n2o"] + df_ar6.loc[1750:2014, "other_wmghg"]).values.astype(float)
    F_ar6_aer_full = (df_ar6.loc[1750:2014, "aerosol-radiation_interactions"] + df_ar6.loc[1750:2014, "aerosol-cloud_interactions"]).values.astype(float)
    F_ar6_nat_full = (df_ar6.loc[1750:2014, "solar"] + df_ar6.loc[1750:2014, "volcanic"]).values.astype(float)
    F_ar6_oth_full = (df_ar6.loc[1750:2014, "o3"] + df_ar6.loc[1750:2014, "h2o_stratospheric"] + df_ar6.loc[1750:2014, "contrails"]
                      + df_ar6.loc[1750:2014, "bc_on_snow"] + df_ar6.loc[1750:2014, "land_use"]).values.astype(float)
    T_rows_ar6 = np.empty((n_rows_2l, 3, N_HIST), dtype=float)
    for ir in range(n_rows_2l):
        pr = df_2l.iloc[ir]
        for jj, Fv in enumerate((F_ar6_ghg_full + F_ar6_oth_full, F_ar6_aer_full, F_ar6_nat_full)):
            tf, _, _ = run_2layer_ebm(Fv, pr["cmix"], pr["cdeep"], pr["lamg"], pr["gamma_2l"], pr["eff"])
            T_rows_ar6[ir, jj] = tf[i1850_a:] - float(np.mean(tf[m_ar6_base]))
    rg_a6 = np.random.default_rng(44669)
    n_mc_a6 = 10000
    f_aer_a6 = np.clip(split_normal_sample(1.0, f_aer_lo, f_aer_hi, n_mc_a6, rg_a6), 0.1, 2.5)
    f_nat_a6 = np.clip(split_normal_sample(1.0, f_nat_lo_12, f_nat_hi_12, n_mc_a6, rg_a6), 0.25, 2.0)
    za1, za2 = rg_a6.standard_normal(n_mc_a6), rg_a6.standard_normal(n_mc_a6)
    rho_a6 = float(np.clip(corr_aer_nat_s7, -0.99, 0.99))
    dla_a6 = mean_aer_s7 + sd_aer_s7 * za1
    dln_a6 = mean_nat_s7 + sd_nat_s7 * (rho_a6 * za1 + np.sqrt(1.0 - rho_a6 ** 2) * za2)
    ri_a6 = rg_a6.integers(0, n_rows_2l, size=n_mc_a6)
    m50_a6 = (YEARS_HIST >= 1950) & (YEARS_HIST <= 1979)
    m80_a6 = (YEARS_HIST >= 1980) & (YEARS_HIST <= 2014)

    def _s_ar6(mk):
        tb = T_rows_ar6[ri_a6, 0][:, mk]; ta = T_rows_ar6[ri_a6, 1][:, mk]; tn = T_rows_ar6[ri_a6, 2][:, mk]
        ts = tb + f_aer_a6[:, None] * ta + f_nat_a6[:, None] * tn
        tsc = ts - ts.mean(axis=1, keepdims=True)
        vt = np.mean(tsc ** 2, axis=1)
        sa = np.mean(f_aer_a6[:, None] * (ta - ta.mean(axis=1, keepdims=True)) * tsc, axis=1) / np.where(vt > 0.005, vt, np.nan)
        sn = np.mean(f_nat_a6[:, None] * (tn - tn.mean(axis=1, keepdims=True)) * tsc, axis=1) / np.where(vt > 0.005, vt, np.nan)
        return sa, sn

    sa50_a6, sn50_a6 = _s_ar6(m50_a6)
    sa80_a6, sn80_a6 = _s_ar6(m80_a6)
    d_ols_a6_aer = (sa80_a6 - sa50_a6) * dla_a6
    d_ols_a6_nat = (sn80_a6 - sn50_a6) * dln_a6
    d_ols_a6_tot = d_ols_a6_aer + d_ols_a6_nat

    def _qst_simple(x):
        xf = x[np.isfinite(x)]
        return {
            "frac_valid": float(len(xf) / len(x)),
            "p05": float(np.percentile(xf, 5)), "p50": float(np.percentile(xf, 50)), "p95": float(np.percentile(xf, 95)),
            "abs_p50": float(np.percentile(np.abs(xf), 50)), "p_pos": float(np.mean(xf > 0)),
        }

    mc_full_mix_sens["ar6_erf_1850_2014"] = {
        "n_mc": n_mc_a6,
        "d_mix_ols_8014_vs_5079": _qst_simple(d_ols_a6_tot),
        "d_mix_ols_8014_vs_5079_aer_part": _qst_simple(d_ols_a6_aer),
        "d_mix_ols_8014_vs_5079_nat_part": _qst_simple(d_ols_a6_nat),
    }

    # Additional nonlinear physical sensitivity: self-consistent agent-specific-feedback 2L-EBM
    # (T_aer evolves dynamically under lam_g + dlam_aer and T_nat under lam_g + dlam_nat,
    #  quantifying volcanic/aerosol efficacy self-damping vs linear shared-lam_g superposition)
    def _run_2l_vec_rel(F_1750_2024, C, C0, lam, gam, eps):
        a = (lam - eps * gam) / C
        b = (eps * gam) / C
        c = gam / C0
        d = -gam / C0
        m_tr = 0.5 * (a + d)
        h_ev = np.sqrt(0.25 * (a - d) ** 2 + b * c)
        em = np.exp(m_tr)
        ch, sh_h = np.cosh(h_ev), np.sinh(h_ev) / h_ev
        e00 = em * (ch + sh_h * (a - m_tr))
        e01 = em * (sh_h * b)
        e10 = em * (sh_h * c)
        e11 = em * (ch + sh_h * (d - m_tr))
        det = a * d - b * c
        v0, v1 = (e00 - 1.0) / C, e10 / C
        b0 = (d * v0 - b * v1) / det
        b1 = (-c * v0 + a * v1) / det
        x0 = np.zeros(len(C), dtype=float)
        x1 = np.zeros(len(C), dtype=float)
        T_out = np.empty((len(C), len(F_1750_2024)), dtype=float)
        for tt in range(len(F_1750_2024)):
            fv = F_1750_2024[tt]
            nx0 = e00 * x0 + e01 * x1 + b0 * fv
            nx1 = e10 * x0 + e11 * x1 + b1 * fv
            x0, x1 = nx0, nx1
            T_out[:, tt] = x0
        return T_out[:, 100:] - T_out[:, 100:130].mean(axis=1, keepdims=True)

    F_go_eb_v = F_eb_full["ghg"] + F_eb_full["other"]
    F_a_eb_v = F_eb_full["aer"]
    F_n_eb_v = F_eb_full["nat"]
    C_2l_v = df_2l["cmix"].values.astype(float)
    C0_2l_v = df_2l["cdeep"].values.astype(float)
    lg_2l_v = df_2l["lamg"].values.astype(float)
    gam_2l_v = df_2l["gamma_2l"].values.astype(float)
    eff_2l_v = df_2l["eff"].values.astype(float)
    m50_dyn = (yrs_obs_e >= 1950) & (yrs_obs_e <= 1979)
    m80_dyn = (yrs_obs_e >= 1980) & (yrs_obs_e <= 2024)
    m75_dyn = (yrs_obs_e >= 1975) & (yrs_obs_e <= 1994)
    m95_dyn = (yrs_obs_e >= 1995) & (yrs_obs_e <= 2024)
    dyn_ebm_res = {}
    for dyn_key, dyn_nat_m in (
        ("baseline_ols_nat", mean_nat_s7),
        ("eiv_deattenuated_nat", -0.347292),
        ("mmm7_deattenuated_nat", salvi_mmm_json["smith7_with_nat_A1"]["full_1850_2014_feedbacks"]["dlam_nat_ghg"]),
    ):
        rg_d = np.random.default_rng(44672)
        n_d = 10000
        fa_d = np.clip(split_normal_sample(1.0, f_aer_lo, f_aer_hi, n_d, rg_d), 0.1, 2.5)[:, None]
        fn_d = np.clip(split_normal_sample(1.0, f_nat_lo_12, f_nat_hi_12, n_d, rg_d), 0.25, 2.0)[:, None]
        zd1, zd2 = rg_d.standard_normal(n_d), rg_d.standard_normal(n_d)
        rho_d = float(np.clip(corr_aer_nat_s7, -0.99, 0.99))
        dla_d = mean_aer_s7 + sd_aer_s7 * zd1
        dln_d = dyn_nat_m + sd_nat_s7 * (rho_d * zd1 + np.sqrt(1.0 - rho_d ** 2) * zd2)
        ri_d = rg_d.integers(0, n_rows_2l, size=n_d)
        Cd, C0d, lgd, gamd, effd = C_2l_v[ri_d], C0_2l_v[ri_d], lg_2l_v[ri_d], gam_2l_v[ri_d], eff_2l_v[ri_d]
        la_eff = np.minimum(lgd + dla_d, -0.25)
        ln_eff = np.minimum(lgd + dln_d, -0.25)
        dla_e, dln_e = la_eff - lgd, ln_eff - lgd
        tg_d = _run_2l_vec_rel(F_go_eb_v, Cd, C0d, lgd, gamd, effd)
        ta_lin = fa_d * _run_2l_vec_rel(F_a_eb_v, Cd, C0d, lgd, gamd, effd)
        tn_lin = fn_d * _run_2l_vec_rel(F_n_eb_v, Cd, C0d, lgd, gamd, effd)
        ta_dyn = fa_d * _run_2l_vec_rel(F_a_eb_v, Cd, C0d, la_eff, gamd, effd)
        tn_dyn = fn_d * _run_2l_vec_rel(F_n_eb_v, Cd, C0d, ln_eff, gamd, effd)
        scen_out = {
            "n_mc": n_d,
            "dlam_nat_mean": float(dyn_nat_m),
            "frac_stability_clipped": float(np.mean((lgd + dla_d > -0.25) | (lgd + dln_d > -0.25))),
        }
        for mode_lbl, ta_m, tn_m in (("linear_shared_lamg", ta_lin, tn_lin), ("dynamic_agent_lamk", ta_dyn, tn_dyn)):
            ts_m = tg_d + ta_m + tn_m
            v50_m = np.var(ts_m[:, m50_dyn], axis=1)
            v80_m = np.var(ts_m[:, m80_dyn], axis=1)
            ok_o = (v50_m > 0.005) & (v80_m > 0.005)
            ts50c = ts_m[:, m50_dyn] - ts_m[:, m50_dyn].mean(axis=1, keepdims=True)
            ts80c = ts_m[:, m80_dyn] - ts_m[:, m80_dyn].mean(axis=1, keepdims=True)
            sa50_m = np.mean((ta_m[:, m50_dyn] - ta_m[:, m50_dyn].mean(axis=1, keepdims=True)) * ts50c, axis=1) / np.where(ok_o, v50_m, 1.0)
            sn50_m = np.mean((tn_m[:, m50_dyn] - tn_m[:, m50_dyn].mean(axis=1, keepdims=True)) * ts50c, axis=1) / np.where(ok_o, v50_m, 1.0)
            sa80_m = np.mean((ta_m[:, m80_dyn] - ta_m[:, m80_dyn].mean(axis=1, keepdims=True)) * ts80c, axis=1) / np.where(ok_o, v80_m, 1.0)
            sn80_m = np.mean((tn_m[:, m80_dyn] - tn_m[:, m80_dyn].mean(axis=1, keepdims=True)) * ts80c, axis=1) / np.where(ok_o, v80_m, 1.0)
            ols_v = np.where(ok_o, (sa80_m - sa50_m) * dla_e + (sn80_m - sn50_m) * dln_e, np.nan)
            t75_m, t95_m = ts_m[:, m75_dyn].mean(axis=1), ts_m[:, m95_dyn].mean(axis=1)
            ok_c = (t75_m >= 0.15) & (t95_m >= 0.15)
            cum_v = np.where(
                ok_c,
                (ta_m[:, m95_dyn].mean(axis=1) / np.where(ok_c, t95_m, 1.0) - ta_m[:, m75_dyn].mean(axis=1) / np.where(ok_c, t75_m, 1.0)) * dla_e
                + (tn_m[:, m95_dyn].mean(axis=1) / np.where(ok_c, t95_m, 1.0) - tn_m[:, m75_dyn].mean(axis=1) / np.where(ok_c, t75_m, 1.0)) * dln_e,
                np.nan,
            )
            nw_d = len(yrs_obs_e) - 50
            lm_w_d = np.full((n_d, nw_d), np.nan)
            for wi_d, jj_d in enumerate(range(50, len(yrs_obs_e))):
                sl_d = slice(jj_d - 29, jj_d + 1)
                vt_d = np.var(ts_m[:, sl_d], axis=1)
                mk_d = vt_d >= 0.015
                tsc_d = ts_m[:, sl_d] - ts_m[:, sl_d].mean(axis=1, keepdims=True)
                sa_d = np.mean((ta_m[:, sl_d] - ta_m[:, sl_d].mean(axis=1, keepdims=True)) * tsc_d, axis=1) / np.where(mk_d, vt_d, 1.0)
                sn_d = np.mean((tn_m[:, sl_d] - tn_m[:, sl_d].mean(axis=1, keepdims=True)) * tsc_d, axis=1) / np.where(mk_d, vt_d, 1.0)
                lm_w_d[mk_d, wi_d] = sa_d[mk_d] * dla_e[mk_d] + sn_d[mk_d] * dln_e[mk_d]
            r_wc_d = np.where(np.sum(np.isfinite(lm_w_d), axis=1) >= 10, np.nanstd(lm_w_d, axis=1), np.nan)
            scen_out[mode_lbl] = {
                "d_mix_ols_8024_vs_5079": _qst_simple(ols_v),
                "d_mix_cum_9524_vs_7594": _qst_simple(cum_v),
                "rolling_30yr_rms_wc_1900_2024": _qst_simple(r_wc_d),
            }
        dyn_ebm_res[dyn_key] = scen_out
    mc_full_mix_sens["dynamic_agent_feedback_ebm"] = dyn_ebm_res

    # -----------------------------------------------------------------------
    # New Diagnostic A: 3-rung averaging ladder — single realization (M=1) vs EM vs MMM
    # -----------------------------------------------------------------------
    m1_per_model = {}
    total_m1_reals = 0
    for m in smith_nat_models:
        px = f"{m}__"
        t_pic = damip[f"{px}piControl_tas_gm"].astype(float)
        n_pic = (damip[f"{px}piControl_rsdt_gm"] - damip[f"{px}piControl_rsut_gm"] - damip[f"{px}piControl_rlut_gm"]).astype(float)
        idx_p = np.arange(len(t_pic), dtype=float)
        bT_p, bN_p = ols_slope(t_pic, idx_p), ols_slope(n_pic, idx_p)
        t_pic_d = t_pic - bT_p * idx_p
        n_pic_d = n_pic - bN_p * idx_p

        # Single-member (M=1) piControl 30-yr IV floor (unscaled single-block perturbations)
        sl_end30 = slice(N_HIST - 30, N_HIST)
        dT_h_em = model_raw_series[m]["dT_hist"]
        R_h_em = model_raw_series[m]["R_A1_hist"]
        n_blk = len(t_pic) // 30
        iv_m1_s = []
        for b in range(n_blk):
            bsl = slice(b * 30, (b + 1) * 30)
            tb = dT_h_em[sl_end30] + (t_pic_d[bsl] - float(np.mean(t_pic_d[bsl])))
            rb = R_h_em[sl_end30] + (n_pic_d[bsl] - float(np.mean(n_pic_d[bsl])))
            iv_m1_s.append(ols_slope(rb, tb))
        iv30_m1 = float(np.std(iv_m1_s, ddof=1))

        # Forced ensemble-mean agent mix series (30-yr rolling)
        dTk = model_raw_series[m]["dT_k"]
        lb_m = model_results[m]["lam_bar_ols_A1"]
        Tsum_m = sum(dTk[k] for k in AGENTS)
        Rmix_ga_m = lb_m["hist-GHG"] * dTk["hist-GHG"] + lb_m["hist-aer"] * dTk["hist-aer"] + lb_m["hist-GHG"] * dTk["hist-nat"]
        Rmix_fn_m = lb_m["hist-GHG"] * dTk["hist-GHG"] + lb_m["hist-aer"] * dTk["hist-aer"] + lb_m["hist-nat"] * dTk["hist-nat"]
        ey_m = np.array([int(YEARS_HIST[j]) for j in range(29, N_HIST)])
        vt_m = np.array([float(np.var(Tsum_m[j - 29 : j + 1])) for j in range(29, N_HIST)])
        lm_ga_m = np.array([ols_slope(Rmix_ga_m[j - 29 : j + 1], Tsum_m[j - 29 : j + 1]) for j in range(29, N_HIST)])
        lm_fn_m = np.array([ols_slope(Rmix_fn_m[j - 29 : j + 1], Tsum_m[j - 29 : j + 1]) for j in range(29, N_HIST)])
        wcm_m = (ey_m >= 1900) & (vt_m >= 0.015)
        alm_m = vt_m >= 0.002
        rms_ga_wc = float(np.std(lm_ga_m[wcm_m]))
        rms_fn_wc = float(np.std(lm_fn_m[wcm_m]))
        rms_fn_all = float(np.std(lm_fn_m[alm_m]))

        # Individual historical members (M=1 realizations)
        Th_mems = damip[f"{px}historical_tas_gm"].astype(float)
        Nh_mems = (damip[f"{px}historical_rsdt_gm"] - damip[f"{px}historical_rsut_gm"] - damip[f"{px}historical_rlut_gm"]).astype(float)
        F_hist_m = (Nh_mems.mean(axis=0) - bN_p * np.arange(N_HIST, dtype=float))
        F_hist_m = (F_hist_m - float(np.mean(F_hist_m[:30]))) - R_h_em
        n_mem = Th_mems.shape[0]
        total_m1_reals += n_mem
        r_ga_wc_l, r_fn_wc_l, r_fn_all_l, c_wc_l, c_all_l = [], [], [], [], []
        ti_h = np.arange(N_HIST, dtype=float)
        for im in range(n_mem):
            Tk = Th_mems[im] - bT_p * ti_h; Tk -= float(np.mean(Tk[:30]))
            Nk = Nh_mems[im] - bN_p * ti_h; Nk -= float(np.mean(Nk[:30]))
            Rk = Nk - F_hist_m
            lhk = np.array([ols_slope(Rk[j - 29 : j + 1], Tk[j - 29 : j + 1]) for j in range(29, N_HIST)])
            vtk = np.array([float(np.var(Tk[j - 29 : j + 1])) for j in range(29, N_HIST)])
            mw = wcm_m & (vtk >= 0.002) & np.isfinite(lhk)
            ma = alm_m & (vtk >= 0.002) & np.isfinite(lhk)
            r_ga_wc_l.append(rms_ga_wc / float(np.std(lhk[mw])))
            r_fn_wc_l.append(rms_fn_wc / float(np.std(lhk[mw])))
            r_fn_all_l.append(rms_fn_all / float(np.std(lhk[ma])))
            c_wc_l.append(float(np.corrcoef(lm_fn_m[mw], lhk[mw])[0, 1]))
            c_all_l.append(float(np.corrcoef(lm_fn_m[ma], lhk[ma])[0, 1]))
        m1_per_model[m] = {
            "n_members": int(n_mem),
            "iv30_m1_sd": iv30_m1,
            "snr_m1_full_own": float(rms_fn_wc / iv30_m1),
            "ratio_m1_wc_ghg_aer": float(np.mean(r_ga_wc_l)),
            "ratio_m1_wc_full_own": float(np.mean(r_fn_wc_l)),
            "ratio_m1_all_full_own": float(np.mean(r_fn_all_l)),
            "corr_m1_wc_full_own": float(np.mean(c_wc_l)),
            "corr_m1_all_full_own": float(np.mean(c_all_l)),
        }
    single_realization_ladder = {
        "n_models": len(smith_nat_models),
        "n_total_realizations": int(total_m1_reals),
        "per_model": m1_per_model,
        "summary_m1_wc_ghg_aer_ratio": mm_stats([m1_per_model[m]["ratio_m1_wc_ghg_aer"] for m in smith_nat_models], False),
        "summary_m1_wc_full_own_ratio": mm_stats([m1_per_model[m]["ratio_m1_wc_full_own"] for m in smith_nat_models], False),
        "summary_m1_all_full_own_ratio": mm_stats([m1_per_model[m]["ratio_m1_all_full_own"] for m in smith_nat_models], False),
        "summary_m1_wc_full_own_corr": mm_stats([m1_per_model[m]["corr_m1_wc_full_own"] for m in smith_nat_models], False),
        "summary_m1_all_full_own_corr": mm_stats([m1_per_model[m]["corr_m1_all_full_own"] for m in smith_nat_models], False),
        "summary_m1_snr_full_own": mm_stats([m1_per_model[m]["snr_m1_full_own"] for m in smith_nat_models], False),
    }

    # -----------------------------------------------------------------------
    # New Diagnostic B: Forcing-free mechanistic test of Salvi et al. (2023) volcanic hypothesis
    #   (zhou2020 component breakdown + Indo-Pacific Warm Pool SST amplification across 8 models)
    # -----------------------------------------------------------------------
    m_trop_25 = (np.abs(lat25) <= 30.0)[:, None] & np.ones((1, len(lon25)), dtype=bool)
    m_wp_25 = ((np.abs(lat25) <= 15.0)[:, None]) & ((lon25 >= 90.0) & (lon25 <= 180.0))[None, :]
    m_ep_25 = ((np.abs(lat25) <= 15.0)[:, None]) & ((lon25 >= 210.0) & (lon25 <= 270.0))[None, :]

    def _reg_sst_slope(ts2d, tgm, mask_reg, yr_mk=None):
        a = ts2d[yr_mk] if yr_mk is not None else ts2d
        t = tgm[yr_mk] if yr_mk is not None else tgm
        v = np.isfinite(a[0]) & mask_reg
        w = np.where(v, w25, 0.0)
        w = w / float(np.sum(w))
        reg_ts = np.nansum(a * w[None, :, :], axis=(1, 2))
        return ols_slope(reg_ts, t)

    wp_per_model = {}
    wp_d_list, gf_nv_list = [], []
    for m in all_nat_models:
        px = f"{m}__"
        dTk = model_raw_series[m]["dT_k"]
        r_m = {}
        for exp in ("hist-GHG", "hist-aer", "hist-nat"):
            ts2d = unpack_i16(damip[f"{px}{exp}_ts_2d_em_anom_i16"], scale_d)
            ym = m_volc_ar6 if exp == "hist-nat" else None
            r_m[exp] = {
                "wp_over_Tgm": _reg_sst_slope(ts2d, dTk[exp], m_wp_25, ym),
                "trop_over_Tgm": _reg_sst_slope(ts2d, dTk[exp], m_trop_25, ym),
                "ep_over_Tgm": _reg_sst_slope(ts2d, dTk[exp], m_ep_25, ym),
            }
        wp_diff = r_m["hist-nat"]["wp_over_Tgm"] - r_m["hist-GHG"]["wp_over_Tgm"]
        gf_nv = gf_dlam_nat_volc_per_model[m]
        wp_per_model[m] = {
            "wp_GHG": r_m["hist-GHG"]["wp_over_Tgm"],
            "wp_aer": r_m["hist-aer"]["wp_over_Tgm"],
            "wp_nat_volc": r_m["hist-nat"]["wp_over_Tgm"],
            "wp_diff_nat_volc_minus_GHG": wp_diff,
            "trop_GHG": r_m["hist-GHG"]["trop_over_Tgm"],
            "trop_aer": r_m["hist-aer"]["trop_over_Tgm"],
            "trop_nat_volc": r_m["hist-nat"]["trop_over_Tgm"],
            "gf_6mean_dlam_nat_volc": gf_nv,
        }
        wp_d_list.append(wp_diff)
        gf_nv_list.append(gf_nv)

    wp_d_arr = np.array(wp_d_list, float)
    gf_nv_arr = np.array(gf_nv_list, float)
    r_wp_all, p_wp_all = pearsonr(wp_d_arr, gf_nv_arr)
    rho_wp_all, prho_wp_all = spearmanr(wp_d_arr, gf_nv_arr)
    no_cesm = np.array([m != "CESM2" for m in all_nat_models], bool)
    r_wp_nocesm, p_wp_nocesm = pearsonr(wp_d_arr[no_cesm], gf_nv_arr[no_cesm])

    volcanic_mechanism_gf = {
        "n_models": len(all_nat_models),
        "models": all_nat_models,
        "zhou2020_volc_yr_minus_GHG": {
            c: mm_stats([model_results[m]["gf"][f"zhou2020_{c}"]["dlam_ols_nat_volc_ghg"] for m in all_nat_models], False)
            for c in ("NET", "SWCLD", "LWCLD", "ALB", "NONCLD", "CLD")
        },
        "warm_pool_dSST_over_dTgm": {
            "hist_aer": mm_stats([wp_per_model[m]["wp_aer"] for m in all_nat_models], False),
            "hist_GHG": mm_stats([wp_per_model[m]["wp_GHG"] for m in all_nat_models], False),
            "hist_nat_volc": mm_stats([wp_per_model[m]["wp_nat_volc"] for m in all_nat_models], False),
            "diff_nat_volc_minus_GHG": mm_stats([wp_per_model[m]["wp_diff_nat_volc_minus_GHG"] for m in all_nat_models], False),
            "n_models_wp_nat_gt_GHG": int(np.sum(wp_d_arr > 0)),
            "n_models_gf_nat_volc_lt_0": int(np.sum(gf_nv_arr < 0)),
        },
        "trop_30S_30N_dSST_over_dTgm": {
            "hist_aer": mm_stats([wp_per_model[m]["trop_aer"] for m in all_nat_models], False),
            "hist_GHG": mm_stats([wp_per_model[m]["trop_GHG"] for m in all_nat_models], False),
            "hist_nat_volc": mm_stats([wp_per_model[m]["trop_nat_volc"] for m in all_nat_models], False),
        },
        "corr_wp_diff_vs_gf_nat_volc_all8": {"r": float(r_wp_all), "p": float(p_wp_all), "spearman_rho": float(rho_wp_all), "spearman_p": float(prho_wp_all)},
        "corr_wp_diff_vs_gf_nat_volc_excl_CESM2": {"n": int(np.sum(no_cesm)), "r": float(r_wp_nocesm), "p": float(p_wp_nocesm)},
        "per_model": wp_per_model,
    }

    # -----------------------------------------------------------------------
    # New Diagnostic F: Quantitative hist-nat regression-dilution proof (M=1..M & piControl EIV)
    #   + Eruption-by-eruption 7-model MMM feedback breakdown (5 major historical volcanoes)
    # -----------------------------------------------------------------------
    f_nat_ar6_anom = F_ar6["hist-nat"] - float(np.mean(F_ar6["hist-nat"][:30]))
    f_volc_ar6_raw = df_ar6.loc[1850:2014, "volcanic"].values.astype(float)
    dilution_per_model = {}
    n_monotone_steepening = 0
    for m in smith_nat_models:
        px = f"{m}__"
        tp = damip[f"{px}piControl_tas_gm"].astype(float)
        np_ = (damip[f"{px}piControl_rsdt_gm"] - damip[f"{px}piControl_rsut_gm"] - damip[f"{px}piControl_rlut_gm"]).astype(float)
        idx_p = np.arange(len(tp), dtype=float)
        bT_p, bN_p = ols_slope(tp, idx_p), ols_slope(np_, idx_p)
        tp_d = tp - bT_p * idx_p; np_d = np_ - bN_p * idx_p
        var_T_pic = float(np.var(tp_d, ddof=1))
        cov_NT_pic = float(np.cov(np_d, tp_d, ddof=1)[0, 1])

        Tn_mems = damip[f"{px}hist-nat_tas_gm"].astype(float)
        Nn_mems = (damip[f"{px}hist-nat_rsdt_gm"] - damip[f"{px}hist-nat_rsut_gm"] - damip[f"{px}hist-nat_rlut_gm"]).astype(float)
        M_n = Tn_mems.shape[0]
        ti_h = np.arange(N_HIST, dtype=float)
        Tn_em = Tn_mems.mean(axis=0) - bT_p * ti_h; Tn_em -= float(np.mean(Tn_em[:30]))
        Nn_em = Nn_mems.mean(axis=0) - bN_p * ti_h; Nn_em -= float(np.mean(Nn_em[:30]))
        Rn_em = Nn_em - f_nat_ar6_anom
        var_Tn = float(np.var(Tn_em, ddof=1))
        cov_RTn = float(np.cov(Rn_em, Tn_em, ddof=1)[0, 1])
        noise_var = var_T_pic / float(M_n)
        noise_cov = cov_NT_pic / float(M_n)
        lam_ols_m = cov_RTn / var_Tn
        noise_frac = noise_var / var_Tn
        lam_eiv_m = (cov_RTn - noise_cov) / (var_Tn - noise_var) if (var_Tn - noise_var) > 0.001 else None
        l_ghg_m = model_results[m]["lam_bar_ols_A1"]["hist-GHG"]
        sub_curve = {}
        for k in range(1, M_n + 1):
            vals_k = []
            for comb in combinations(range(M_n), k):
                tk = Tn_mems[list(comb)].mean(axis=0) - bT_p * ti_h; tk -= float(np.mean(tk[:30]))
                nk = Nn_mems[list(comb)].mean(axis=0) - bN_p * ti_h; nk -= float(np.mean(nk[:30]))
                vals_k.append(ols_slope(nk - f_nat_ar6_anom, tk))
            sub_curve[str(k)] = float(np.mean(vals_k))
        seq = [sub_curve[str(k)] for k in range(1, M_n + 1)]
        mono = all(seq[i + 1] < seq[i] for i in range(len(seq) - 1))
        if mono:
            n_monotone_steepening += 1
        dilution_per_model[m] = {
            "n_members": int(M_n),
            "noise_var_over_var_Tnat": float(noise_frac),
            "lam_nat_ols": float(lam_ols_m),
            "lam_nat_eiv": float(lam_eiv_m) if lam_eiv_m is not None else None,
            "dlam_nat_ols": float(lam_ols_m - l_ghg_m),
            "dlam_nat_eiv": float(lam_eiv_m - l_ghg_m) if lam_eiv_m is not None else None,
            "member_count_curve": sub_curve,
            "monotone_steepening": bool(mono),
        }
    wc_eiv_models = [m for m in smith_nat_models if dilution_per_model[m]["noise_var_over_var_Tnat"] < 0.5]
    hist_nat_dilution_eiv = {
        "n_models": len(smith_nat_models),
        "n_monotone_steepening_with_M": int(n_monotone_steepening),
        "mean_noise_var_over_var_Tnat": float(np.mean([dilution_per_model[m]["noise_var_over_var_Tnat"] for m in smith_nat_models])),
        "well_conditioned_eiv_models_noise_lt_50pct": wc_eiv_models,
        "wc_eiv_dlam_nat_mean": float(np.mean([dilution_per_model[m]["dlam_nat_eiv"] for m in wc_eiv_models])),
        "wc_ols_dlam_nat_mean": float(np.mean([dilution_per_model[m]["dlam_nat_ols"] for m in wc_eiv_models])),
        "per_model": dilution_per_model,
    }

    # Eruption-by-eruption 7-model MMM volcanic feedback breakdown (5 major historical volcanoes)
    T_nat_mmm7 = np.mean([model_raw_series[m]["dT_k"]["hist-nat"] for m in smith_nat_models], axis=0)
    R_nat_mmm7 = np.mean([model_raw_series[m]["R_A1_k"]["hist-nat"] for m in smith_nat_models], axis=0)
    ts_nat_mmm7 = np.nanmean([unpack_i16(damip[f"{m}__hist-nat_ts_2d_em_anom_i16"], scale_d) for m in smith_nat_models], axis=0)
    G6_mean_e = np.mean([G25[gn] for gn in GFMIP_MAIN], axis=0)
    R_gf_nat_mmm7, _ = gf_series(G6_mean_e, w25, ts_nat_mmm7)
    R_z_nat_mmm7 = {c: gf_series(G25[f"zhou2020_{c}"], w25, ts_nat_mmm7)[0] for c in ("NET", "SWCLD", "LWCLD", "ALB", "NONCLD")}
    v_wp_e = np.isfinite(ts_nat_mmm7[0]) & m_wp_25
    w_wp_e = np.where(v_wp_e, w25, 0.0); w_wp_e /= float(np.sum(w_wp_e))
    T_wp_nat_mmm7 = np.nansum(ts_nat_mmm7 * w_wp_e[None, :, :], axis=(1, 2))

    erup_list = []
    for ename, y0 in (("Krakatoa", 1883), ("Santa_Maria", 1902), ("Agung", 1963), ("El_Chichon", 1982), ("Pinatubo", 1991)):
        m_pre = (YEARS_HIST >= y0 - 5) & (YEARS_HIST <= y0 - 1)
        m_er = (YEARS_HIST >= y0) & (YEARS_HIST <= y0 + 3)
        dT_e = float(T_nat_mmm7[m_er].mean() - T_nat_mmm7[m_pre].mean())
        dR_e = float(R_nat_mmm7[m_er].mean() - R_nat_mmm7[m_pre].mean())
        dRg_e = float(R_gf_nat_mmm7[m_er].mean() - R_gf_nat_mmm7[m_pre].mean())
        dTw_e = float(T_wp_nat_mmm7[m_er].mean() - T_wp_nat_mmm7[m_pre].mean())
        erup_list.append({
            "eruption": ename, "year": int(y0),
            "peak_volc_ERF_Wm2": float(np.min(f_volc_ar6_raw[m_er])),
            "dT_4yr_K": dT_e,
            "lam_TOA_A1": float(dR_e / dT_e),
            "lam_GF6": float(dRg_e / dT_e),
            "zhou2020_SWCLD": float((R_z_nat_mmm7["SWCLD"][m_er].mean() - R_z_nat_mmm7["SWCLD"][m_pre].mean()) / dT_e),
            "zhou2020_LWCLD": float((R_z_nat_mmm7["LWCLD"][m_er].mean() - R_z_nat_mmm7["LWCLD"][m_pre].mean()) / dT_e),
            "zhou2020_NONCLD": float((R_z_nat_mmm7["NONCLD"][m_er].mean() - R_z_nat_mmm7["NONCLD"][m_pre].mean()) / dT_e),
            "wp_dSST_over_dT": float(dTw_e / dT_e),
        })
    wp_er = np.array([e["wp_dSST_over_dT"] for e in erup_list], float)
    lg_er = np.array([e["lam_GF6"] for e in erup_list], float)
    lt_er = np.array([e["lam_TOA_A1"] for e in erup_list], float)
    r_er_gf, p_er_gf = pearsonr(wp_er, lg_er)
    r_er_toa, p_er_toa = pearsonr(wp_er, lt_er)
    eruption_by_eruption_mmm = {
        "n_models": len(smith_nat_models),
        "window_definition": "[y_erup, y_erup+3] mean minus [y_erup-5, y_erup-1] pre-eruption baseline",
        "eruptions": erup_list,
        "range_lam_TOA_A1": float(np.max(lt_er) - np.min(lt_er)),
        "range_lam_GF6": float(np.max(lg_er) - np.min(lg_er)),
        "corr_wp_vs_lam_GF6": {"r": float(r_er_gf), "p": float(p_er_gf)},
        "corr_wp_vs_lam_TOA_A1": {"r": float(r_er_toa), "p": float(p_er_toa)},
    }
    volcanic_mechanism_gf["hist_nat_dilution_eiv"] = hist_nat_dilution_eiv
    volcanic_mechanism_gf["eruption_by_eruption_mmm7"] = eruption_by_eruption_mmm

    # Also ensure EIV-deattenuated sensitivity uses the exact computed wc_eiv_dlam_nat_mean
    mc_full_mix_sens["eiv_deattenuated_nat"] = run_mc_real_full_mix(
        10000, mean_aer_s7, sd_aer_s7, hist_nat_dilution_eiv["wc_eiv_dlam_nat_mean"], sd_nat_s7,
        dl_corr=corr_aer_nat_s7, do_rolling=True, seed=44670
    )

    # -----------------------------------------------------------------------
    # New Diagnostic G: MMM Additivity Collapse (why individual-model RMS(lam_nl) is large)
    # -----------------------------------------------------------------------
    ind_t_res_sd, ind_nl_all_l, ind_nl_p15_l, ind_nl_p65_l = [], [], [], []
    for m in smith_nat_models:
        Th_m = model_raw_series[m]["dT_hist"]; Rh_m = model_raw_series[m]["R_A1_hist"]
        Ts_m = sum(model_raw_series[m]["dT_k"][k] for k in AGENTS)
        Rs_m = sum(model_raw_series[m]["R_A1_k"][k] for k in AGENTS)
        ind_t_res_sd.append(float(np.std(Th_m - Ts_m)))
        ey_i, nl_i = [], []
        for j in range(29, N_HIST):
            sl = slice(j - 29, j + 1)
            if float(np.var(Ts_m[sl])) >= 0.002 and float(np.var(Th_m[sl])) >= 0.002:
                ey_i.append(int(YEARS_HIST[j]))
                nl_i.append(ols_slope(Rh_m[sl], Th_m[sl]) - ols_slope(Rs_m[sl], Ts_m[sl]))
        ey_i, nl_i = np.array(ey_i), np.array(nl_i)
        ind_nl_all_l.append(float(np.std(nl_i)))
        ind_nl_p15_l.append(float(np.std(nl_i[ey_i >= 1915])))
        ind_nl_p65_l.append(float(np.std(nl_i[ey_i >= 1965])))

    Th_mmm7 = np.mean([model_raw_series[m]["dT_hist"] for m in smith_nat_models], axis=0)
    Rh_mmm7 = np.mean([model_raw_series[m]["R_A1_hist"] for m in smith_nat_models], axis=0)
    Ts_mmm7 = np.mean([sum(model_raw_series[m]["dT_k"][k] for k in AGENTS) for m in smith_nat_models], axis=0)
    Rs_mmm7 = np.mean([sum(model_raw_series[m]["R_A1_k"][k] for k in AGENTS) for m in smith_nat_models], axis=0)
    ey_m7 = np.array([int(YEARS_HIST[j]) for j in range(29, N_HIST)])
    nl_m7 = np.array([ols_slope(Rh_mmm7[j - 29 : j + 1], Th_mmm7[j - 29 : j + 1]) - ols_slope(Rs_mmm7[j - 29 : j + 1], Ts_mmm7[j - 29 : j + 1]) for j in range(29, N_HIST)])
    mmm_additivity_diag = {
        "n_models": len(smith_nat_models),
        "ind_mean_T_resid_sd_K": float(np.mean(ind_t_res_sd)),
        "mmm_T_resid_sd_K": float(np.std(Th_mmm7 - Ts_mmm7)),
        "T_resid_reduction_factor": float(np.mean(ind_t_res_sd) / np.std(Th_mmm7 - Ts_mmm7)),
        "mmm_corr_T_hist_T_sum": float(np.corrcoef(Th_mmm7, Ts_mmm7)[0, 1]),
        "mmm_dT_1995_2014_hist_K": float(np.mean(Th_mmm7[-20:])),
        "mmm_dT_1995_2014_sum_K": float(np.mean(Ts_mmm7[-20:])),
        "rms_nl_all_1879_2014": {"ind_mean": float(np.mean(ind_nl_all_l)), "mmm": float(np.std(nl_m7)), "reduction_factor": float(np.mean(ind_nl_all_l) / np.std(nl_m7))},
        "rms_nl_post1915": {"ind_mean": float(np.mean(ind_nl_p15_l)), "mmm": float(np.std(nl_m7[ey_m7 >= 1915])), "reduction_factor": float(np.mean(ind_nl_p15_l) / np.std(nl_m7[ey_m7 >= 1915]))},
        "rms_nl_post1965": {"ind_mean": float(np.mean(ind_nl_p65_l)), "mmm": float(np.std(nl_m7[ey_m7 >= 1965])), "reduction_factor": float(np.mean(ind_nl_p65_l) / np.std(nl_m7[ey_m7 >= 1965]))},
    }
    salvi_mmm_json["mmm_additivity_diagnostic"] = mmm_additivity_diag

    # -----------------------------------------------------------------------
    # New Diagnostic C: Real-world 30-yr rolling forcing-mix trajectory vs observed 6-GFMIP feedback
    # -----------------------------------------------------------------------
    tg_med_rw, _ = run_ebm_rel(F_eb_full["ghg"] + F_eb_full["other"], p_med)
    ta_med_rw, _ = run_ebm_rel(F_eb_full["aer"], p_med)
    tn_med_rw, _ = run_ebm_rel(F_eb_full["nat"], p_med)
    ts_med_rw = tg_med_rw + ta_med_rw + tn_med_rw
    rw_ey, rw_sa_t, rw_sn_t, rw_vt_t = [], [], [], []
    for j in range(29, len(yrs_obs_e)):
        sl = slice(j - 29, j + 1)
        vt = float(np.var(ts_med_rw[sl]))
        rw_ey.append(int(yrs_obs_e[j])); rw_vt_t.append(vt)
        if vt >= 0.002:
            tsc = ts_med_rw[sl] - np.mean(ts_med_rw[sl])
            rw_sa_t.append(float(np.mean((ta_med_rw[sl] - np.mean(ta_med_rw[sl])) * tsc) / vt))
            rw_sn_t.append(float(np.mean((tn_med_rw[sl] - np.mean(tn_med_rw[sl])) * tsc) / vt))
        else:
            rw_sa_t.append(np.nan); rw_sn_t.append(np.nan)
    rw_ey = np.array(rw_ey); rw_sa_t = np.array(rw_sa_t); rw_sn_t = np.array(rw_sn_t); rw_vt_t = np.array(rw_vt_t)
    rw_mix_s7_ts = rw_sa_t * mean_aer_s7 + rw_sn_t * mean_nat_s7
    rw_mix_salvi_ts = rw_sa_t * 0.12 + rw_sn_t * (-0.35)

    rw_vs_obs_corr = {"per_dataset": {}, "mean_across_5_datasets": {}}
    for sn in OBS_SST_NAMES:
        syrs = obs[f"{sn}_years"]
        slat, slon = obs[f"{sn}_lat"].astype(float), obs[f"{sn}_lon"].astype(float)
        sanom = unpack_i16(obs[f"{sn}_anom_i16"], float(obs["scale_2d"]))
        cy = np.intersect1d(syrs, hc_yrs)
        a_s = sanom[np.isin(syrs, cy)]
        t_hc = hc_gm[np.isin(hc_yrs, cy)]
        w_s = cell_area_frac(slat, slon)
        R_6 = []
        for gn in GFMIP_MAIN:
            G_s = conservative_regrid_2d(gf_raw[f"{gn}_lat"], gf_raw[f"{gn}_lon"], gf_raw[f"{gn}_G"], slat, slon)
            dr_g, _ = gf_series(G_s, w_s, a_s)
            R_6.append(dr_g)
        R_m6 = np.mean(R_6, axis=0)
        o_ey, o_lam = [], []
        for j in range(29, len(cy)):
            sl = slice(j - 29, j + 1)
            if float(np.var(t_hc[sl])) >= 0.005:
                o_ey.append(int(cy[j]))
                o_lam.append(ols_slope(R_m6[sl], t_hc[sl]))
        o_ey = np.array(o_ey); o_lam = np.array(o_lam)
        d_res = {}
        for tag, cond in (
            ("all_ge1900", (rw_ey >= 1900) & (rw_vt_t >= 0.002)),
            ("wc_ge1900", (rw_ey >= 1900) & (rw_vt_t >= 0.015)),
            ("post1950", (rw_ey >= 1950) & (rw_vt_t >= 0.002)),
        ):
            ey_c = np.intersect1d(o_ey, rw_ey[cond])
            io = np.searchsorted(o_ey, ey_c); ir = np.searchsorted(rw_ey, ey_c)
            rs7, ps7 = pearsonr(rw_mix_s7_ts[ir], o_lam[io])
            rsv, psv = pearsonr(rw_mix_salvi_ts[ir], o_lam[io])
            d_res[tag] = {"n": int(len(ey_c)), "r_s7_full": float(rs7), "p_s7_full": float(ps7), "r_salvi_full": float(rsv), "p_salvi_full": float(psv)}
        rw_vs_obs_corr["per_dataset"][sn] = d_res
    for tag in ("all_ge1900", "wc_ge1900", "post1950"):
        vals_s7 = [rw_vs_obs_corr["per_dataset"][sn][tag]["r_s7_full"] for sn in OBS_SST_NAMES]
        vals_sv = [rw_vs_obs_corr["per_dataset"][sn][tag]["r_salvi_full"] for sn in OBS_SST_NAMES]
        rw_vs_obs_corr["mean_across_5_datasets"][tag] = {
            "mean_r_s7_full": float(np.mean(vals_s7)),
            "n_neg_s7_full": int(np.sum(np.array(vals_s7) < 0)),
            "mean_r_salvi_full": float(np.mean(vals_sv)),
            "n_neg_salvi_full": int(np.sum(np.array(vals_sv) < 0)),
        }

    # -----------------------------------------------------------------------
    # New Diagnostic D: Forcing-free 6-GFMIP 30-yr rolling decomposition (n=7 & 7-model MMM)
    #   + Exact additive covariance-projection variance shares f_var = Cov(comp, hist)/Var(hist)
    # -----------------------------------------------------------------------
    G6_mean_25 = np.mean([G25[gn] for gn in GFMIP_MAIN], axis=0)

    def _var_share(comp, tot):
        ok = np.isfinite(comp) & np.isfinite(tot)
        c = comp[ok] - float(np.mean(comp[ok]))
        t = tot[ok] - float(np.mean(tot[ok]))
        vt = float(np.mean(t * t))
        return float(np.mean(c * t) / vt) if vt > 1e-18 else np.nan

    gf_roll_cache = {}
    gf_roll_per_model = {}
    max_gf_roll_closure = 0.0
    for m in smith_nat_models:
        px = f"{m}__"
        T_d = {"historical": model_raw_series[m]["dT_hist"]}
        for k in AGENTS:
            T_d[k] = model_raw_series[m]["dT_k"][k]
        R_d = {}
        for exp in ("historical",) + AGENTS:
            ts2d = unpack_i16(damip[f"{px}{exp}_ts_2d_em_anom_i16"], scale_d)
            rgf, _ = gf_series(G6_mean_25, w25, ts2d)
            R_d[exp] = rgf - float(np.mean(rgf[:30]))
        gf_roll_cache[m] = (T_d, R_d)
        lb_g = {k: ols_slope(R_d[k], T_d[k]) for k in AGENTS}
        lb_g_ga = dict(lb_g); lb_g_ga["hist-nat"] = lb_g["hist-GHG"]
        Tsum_g = sum(T_d[k] for k in AGENTS)
        Req9_g = lb_g["hist-GHG"] * T_d["hist-GHG"] + lb_g["hist-aer"] * T_d["hist-aer"] + R_d["hist-nat"]
        ey_g, lh_g, lga_g, lfn_g, lint_g, lnl_g, leq9_g, vt_g = [], [], [], [], [], [], [], []
        for j in range(29, N_HIST):
            mk = np.zeros(N_HIST, dtype=bool); mk[j - 29 : j + 1] = True
            dga = exact_ols_decomp(R_d["historical"], T_d["historical"], {k: R_d[k] for k in AGENTS}, {k: T_d[k] for k in AGENTS}, lb_g_ga, mk)
            dfn = exact_ols_decomp(R_d["historical"], T_d["historical"], {k: R_d[k] for k in AGENTS}, {k: T_d[k] for k in AGENTS}, lb_g, mk)
            if dfn["valid"]:
                max_gf_roll_closure = max(max_gf_roll_closure, abs(dfn["closure_err"]))
            ey_g.append(int(YEARS_HIST[j])); vt_g.append(dfn["var_ts"]); lh_g.append(dfn["lam_hist"])
            lga_g.append(dga["lam_mix"] if dga["valid"] else np.nan)
            lfn_g.append(dfn["lam_mix"] if dfn["valid"] else np.nan)
            lint_g.append((dfn["lam_intra"] + dfn["lam_cross"]) if dfn["valid"] else np.nan)
            lnl_g.append(dfn["lam_nl"] if dfn["valid"] else np.nan)
            leq9_g.append(ols_slope(Req9_g[mk], Tsum_g[mk]) if dfn["valid"] else np.nan)
        ey_g, lh_g, lga_g, lfn_g, lint_g, lnl_g, leq9_g, vt_g = map(np.array, (ey_g, lh_g, lga_g, lfn_g, lint_g, lnl_g, leq9_g, vt_g))
        wc_g = (ey_g >= 1900) & (vt_g >= 0.015) & np.isfinite(lh_g) & np.isfinite(lfn_g)
        al_g = (vt_g >= 0.002) & np.isfinite(lh_g) & np.isfinite(lfn_g)
        gf_roll_per_model[m] = {
            "wc_ratio_ga": float(np.std(lga_g[wc_g]) / np.std(lh_g[wc_g])),
            "wc_ratio_full_own": float(np.std(lfn_g[wc_g]) / np.std(lh_g[wc_g])),
            "wc_fvar_ga": _var_share(lga_g[wc_g], lh_g[wc_g]),
            "wc_fvar_full_own": _var_share(lfn_g[wc_g], lh_g[wc_g]),
            "wc_fvar_intra_cross": _var_share(lint_g[wc_g], lh_g[wc_g]),
            "wc_fvar_nl": _var_share(lnl_g[wc_g], lh_g[wc_g]),
            "wc_corr_full_own": float(np.corrcoef(lfn_g[wc_g], lh_g[wc_g])[0, 1]),
            "all_ratio_full_own": float(np.std(lfn_g[al_g]) / np.std(lh_g[al_g])),
            "all_ratio_salvi_eq9": float(np.std(leq9_g[al_g]) / np.std(lh_g[al_g])),
            "all_fvar_full_own": _var_share(lfn_g[al_g], lh_g[al_g]),
            "all_fvar_salvi_eq9": _var_share(leq9_g[al_g], lh_g[al_g]),
        }

    # Forcing-free 6-GFMIP 7-model MMM
    Tm_gf = {e: np.mean([gf_roll_cache[m][0][e] for m in smith_nat_models], axis=0) for e in ("historical",) + AGENTS}
    Rm_gf = {e: np.mean([gf_roll_cache[m][1][e] for m in smith_nat_models], axis=0) for e in ("historical",) + AGENTS}
    lb_mg = {k: ols_slope(Rm_gf[k], Tm_gf[k]) for k in AGENTS}
    lb_mg_ga = dict(lb_mg); lb_mg_ga["hist-nat"] = lb_mg["hist-GHG"]
    Tsum_mg = sum(Tm_gf[k] for k in AGENTS)
    Req9_mg = lb_mg["hist-GHG"] * Tm_gf["hist-GHG"] + lb_mg["hist-aer"] * Tm_gf["hist-aer"] + Rm_gf["hist-nat"]
    lhm_g, lgam_g, lfnm_g, leq9m_g = [], [], [], []
    for j in range(29, N_HIST):
        mk = np.zeros(N_HIST, dtype=bool); mk[j - 29 : j + 1] = True
        dga = exact_ols_decomp(Rm_gf["historical"], Tm_gf["historical"], {k: Rm_gf[k] for k in AGENTS}, {k: Tm_gf[k] for k in AGENTS}, lb_mg_ga, mk)
        dfn = exact_ols_decomp(Rm_gf["historical"], Tm_gf["historical"], {k: Rm_gf[k] for k in AGENTS}, {k: Tm_gf[k] for k in AGENTS}, lb_mg, mk)
        lhm_g.append(dfn["lam_hist"]); lgam_g.append(dga["lam_mix"]); lfnm_g.append(dfn["lam_mix"]); leq9m_g.append(ols_slope(Req9_mg[mk], Tsum_mg[mk]))
    lhm_g, lgam_g, lfnm_g, leq9m_g = map(np.array, (lhm_g, lgam_g, lfnm_g, leq9m_g))

    def _gf_mmm_pack(arr):
        rv, pv = pearsonr(arr, lhm_g)
        return {
            "n": int(len(arr)),
            "rms": float(np.std(arr)),
            "rms_hist": float(np.std(lhm_g)),
            "ratio_rms_to_hist": float(np.std(arr) / np.std(lhm_g)),
            "r": float(rv), "p": float(pv),
            "f_var": _var_share(arr, lhm_g),
        }

    forcing_free_gf_rolling30 = {
        "n_models": len(smith_nat_models),
        "max_closure_err": float(max_gf_roll_closure),
        "individual_models_summary": {
            k: mm_stats([gf_roll_per_model[m][k] for m in smith_nat_models], False)
            for k in ("wc_ratio_ga", "wc_ratio_full_own", "wc_fvar_ga", "wc_fvar_full_own", "wc_corr_full_own",
                      "all_ratio_full_own", "all_ratio_salvi_eq9", "all_fvar_full_own", "all_fvar_salvi_eq9")
        },
        "per_model": gf_roll_per_model,
        "mmm_7model_full_feedbacks": {
            "lam_GHG": lb_mg["hist-GHG"], "lam_aer": lb_mg["hist-aer"], "lam_nat": lb_mg["hist-nat"],
            "dlam_aer_ghg": lb_mg["hist-aer"] - lb_mg["hist-GHG"], "dlam_nat_ghg": lb_mg["hist-nat"] - lb_mg["hist-GHG"],
        },
        "mmm_7model_all_1879_2014": {
            "mix_ghg_aer": _gf_mmm_pack(lgam_g),
            "mix_full_own": _gf_mmm_pack(lfnm_g),
            "salvi_eq9": _gf_mmm_pack(leq9m_g),
        },
    }

    # Exact additive variance share f_var = r * (RMS_comp / RMS_hist) for TOA Method A1 30-yr ladder
    mmm7_a1_all = salvi_mmm_json["smith7_with_nat_A1"]["window_30yr"]["all_1879_2014"]
    toa_a1_fvar_ladder = {
        "m1_single_real_wc_full_own": mm_stats([
            m1_per_model[m]["corr_m1_wc_full_own"] * m1_per_model[m]["ratio_m1_wc_full_own"] for m in smith_nat_models
        ], False),
        "m1_single_real_all_full_own": mm_stats([
            m1_per_model[m]["corr_m1_all_full_own"] * m1_per_model[m]["ratio_m1_all_full_own"] for m in smith_nat_models
        ], False),
        "ind_em_wc_ghg_aer": mm_stats([
            model_results[m]["rolling_A1"]["30"]["corr_mix_hist_wc"] * model_results[m]["rolling_A1"]["30"]["ratio_rms_mix_to_hist"] for m in smith_nat_models
        ], False),
        "ind_em_wc_full_own": mm_stats([
            model_results[m]["rolling_A1_nat_own"]["30"]["corr_mix_hist_wc"] * model_results[m]["rolling_A1_nat_own"]["30"]["ratio_rms_mix_to_hist"] for m in smith_nat_models
        ], False),
        "ind_em_all_full_own": mm_stats([
            model_results[m]["rolling_A1_nat_own"]["30"]["corr_mix_hist_all"] * model_results[m]["rolling_A1_nat_own"]["30"]["ratio_rms_mix_to_hist_all"] for m in smith_nat_models
        ], False),
        "ind_em_all_salvi_eq9": mm_stats([
            model_results[m]["rolling_A1_salvi_eq9"]["30"]["corr_mix_hist_all"] * model_results[m]["rolling_A1_salvi_eq9"]["30"]["ratio_rms_mix_to_hist_all"] for m in smith_nat_models
        ], False),
        "mmm7_all_ghg_aer": float(mmm7_a1_all["mix_ghg_aer"]["r"] * mmm7_a1_all["mix_ghg_aer"]["ratio_rms_to_hist"]),
        "mmm7_all_full_own": float(mmm7_a1_all["mix_full_own"]["r"] * mmm7_a1_all["mix_full_own"]["ratio_rms_to_hist"]),
        "mmm7_all_salvi_eq9": float(mmm7_a1_all["salvi_eq9"]["r"] * mmm7_a1_all["salvi_eq9"]["ratio_rms_to_hist"]),
        "mmm7_all_sum": float(mmm7_a1_all["sum"]["r"] * mmm7_a1_all["sum"]["ratio_rms_to_hist"]),
    }

    # -----------------------------------------------------------------------
    # New Diagnostic E: Real-world ERF_best + single-realization (M=1) CMIP6 piControl IV floor
    # -----------------------------------------------------------------------
    F_tot_rw_full = df_eb.loc[1750:2024, "total"].values.astype(float)
    Tf_rw, _, Nf_rw = run_2layer_ebm(F_tot_rw_full, p_med["cmix"], p_med["cdeep"], p_med["lamg"], p_med["gamma_2l"], p_med["eff"])
    T_rw_forced = Tf_rw[i1850:] - float(np.mean(Tf_rw[m_eb_base]))
    R_rw_forced = (Nf_rw - F_tot_rw_full)[i1850:] - float(np.mean((Nf_rw - F_tot_rw_full)[m_eb_base]))
    rw_iv_per_model = {}
    for m in valid_models:
        px = f"{m}__"
        tp = damip[f"{px}piControl_tas_gm"].astype(float)
        np_ = (damip[f"{px}piControl_rsdt_gm"] - damip[f"{px}piControl_rsut_gm"] - damip[f"{px}piControl_rlut_gm"]).astype(float)
        idx_p = np.arange(len(tp), dtype=float)
        tp = tp - ols_slope(tp, idx_p) * idx_p; tp -= float(np.mean(tp))
        np_ = np_ - ols_slope(np_, idx_p) * idx_p; np_ -= float(np.mean(np_))
        d_ols_l, l50_l, l80_l = [], [], []
        for s0 in range(0, len(tp) - 75 + 1, 5):
            t50 = T_rw_forced[m_e_50_79] + tp[s0 : s0 + 30]
            r50 = R_rw_forced[m_e_50_79] + np_[s0 : s0 + 30]
            t80 = T_rw_forced[m_e_80_24] + tp[s0 + 30 : s0 + 75]
            r80 = R_rw_forced[m_e_80_24] + np_[s0 + 30 : s0 + 75]
            if float(np.var(t50)) >= 0.002 and float(np.var(t80)) >= 0.002:
                lv50 = ols_slope(r50, t50); lv80 = ols_slope(r80, t80)
                l50_l.append(lv50); l80_l.append(lv80); d_ols_l.append(lv80 - lv50)
        r30_wc_l, r30_all_l = [], []
        for s0 in range(0, len(tp) - len(yrs_obs_e) + 1, 10):
            ts_ = T_rw_forced + tp[s0 : s0 + len(yrs_obs_e)]
            rs_ = R_rw_forced + np_[s0 : s0 + len(yrs_obs_e)]
            lw_v, la_v = [], []
            for j in range(29, len(yrs_obs_e)):
                sl = slice(j - 29, j + 1)
                vt = float(np.var(ts_[sl]))
                if vt >= 0.002:
                    lv = ols_slope(rs_[sl], ts_[sl])
                    la_v.append(lv)
                    if yrs_obs_e[j] >= 1900 and vt >= 0.015:
                        lw_v.append(lv)
            if len(lw_v) >= 10: r30_wc_l.append(float(np.std(lw_v)))
            if len(la_v) >= 10: r30_all_l.append(float(np.std(la_v)))
        rw_iv_per_model[m] = {
            "piControl_yr": int(len(tp)),
            "iv_ols_1950_1979_sd": float(np.std(l50_l, ddof=1)),
            "iv_ols_1980_2024_sd": float(np.std(l80_l, ddof=1)),
            "iv_ols_shift_80_24_m_50_79_sd": float(np.std(d_ols_l, ddof=1)),
            "iv_roll30_wc_med": float(np.median(r30_wc_l)),
            "iv_roll30_all_med": float(np.median(r30_all_l)),
        }
    real_world_picontrol_iv_floor = {
        "n_models": len(valid_models),
        "total_piControl_yr": int(sum(rw_iv_per_model[m]["piControl_yr"] for m in valid_models)),
        "summary": {
            k: mm_stats([rw_iv_per_model[m][k] for m in valid_models], False)
            for k in ("iv_ols_1950_1979_sd", "iv_ols_1980_2024_sd", "iv_ols_shift_80_24_m_50_79_sd",
                      "iv_roll30_wc_med", "iv_roll30_all_med")
        },
        "per_model": rw_iv_per_model,
    }

    # Bootstrap convergence check (block_len = 3, 5, 10, 15 yr; n_boot = 500, 2000, 8000) on ERSSTv5 + COBE2 rolling 30-yr feedback
    boot_conv = {}
    s_cobe = obs["cobe2_years"]
    a_cobe = unpack_i16(obs["cobe2_anom_i16"], float(obs["scale_2d"]))
    w_cobe = cell_area_frac(obs["cobe2_lat"], obs["cobe2_lon"])
    cy_c = np.intersect1d(s_cobe, hc_yrs)
    a_c_sub = a_cobe[np.isin(s_cobe, cy_c)]
    t_c_sub = hc_gm[np.isin(hc_yrs, cy_c)]
    Gc = conservative_regrid_2d(gf_raw["zhou2020_lat"], gf_raw["zhou2020_lon"], gf_raw["zhou2020_NET_G"], obs["cobe2_lat"], obs["cobe2_lon"])
    dr_c, _ = gf_series(Gc, w_cobe, a_c_sub)
    r30_cobe = np.array([ols_slope(dr_c[j-29:j+1], t_c_sub[j-29:j+1]) for j in range(29, len(cy_c)) if cy_c[j] >= 1930])
    for bl in (3, 5, 10, 15):
        boot_conv[f"bl{bl}_n2000"] = block_bootstrap_ci(r30_cobe, block_len=bl, n_boot=2000, rng=np.random.default_rng(100 + bl), stat="std")
    for nb in (500, 2000, 8000):
        boot_conv[f"bl10_n{nb}"] = block_bootstrap_ci(r30_cobe, block_len=10, n_boot=nb, rng=np.random.default_rng(200 + nb), stat="std")

    # -----------------------------------------------------------------------
    # Compile master multi-model summary tables
    # -----------------------------------------------------------------------
    summary = {
        "metadata": {
            "problem_id": "PC-014661",
            "n_models_total": len(valid_models),
            "n_models_smith_matched": len(smith_models),
            "n_models_smith_with_hist_nat": len(smith_nat_models),
            "models": valid_models,
            "smith_models": smith_models,
            "smith_nat_models": smith_nat_models,
            "salvi4_overlap_models": salvi4_overlap,
            "sign_convention": "Radiation downward: dN = F + lam*dT (lam < 0 stabilizing; Myhre 2024 & Salvi 2023 alpha = -lam).",
            "baseline": "1850-1879 mean subtracted with piControl linear drift rate removed.",
            "max_algebraic_closure_err": float(max_closure_err),
            "max_weight_sum_err": float(max_s_sum_err),
            "runtime_sec": round(time.time() - t_start, 2),
        },
        "multimodel_agent_feedbacks": {
            "A1_smith_all_dlam_ols": mm_stats([model_results[m]["dlam_aer_ghg_A1_ols"] for m in valid_models]),
            "A1_smith_only_dlam_ols": mm_stats([model_results[m]["dlam_aer_ghg_A1_ols"] for m in smith_models]),
            "A1_smith_nat7_dlam_aer_ols": mm_stats([model_results[m]["dlam_aer_ghg_A1_ols"] for m in smith_nat_models]),
            "A1_smith_nat7_dlam_nat_ols": mm_stats([model_results[m]["dlam_nat_ghg_A1_ols"] for m in smith_nat_models]),
            "A1_all_nat8_dlam_nat_ols": mm_stats([model_results[m]["dlam_nat_ghg_A1_ols"] for m in all_nat_models]),
            "A1_smith_nat7_dlam_nat_volc_ols": mm_stats([model_results[m]["dlam_nat_volc_ghg_A1_ols"] for m in smith_nat_models]),
            "A1_smith_nat7_lam_nat_ols": mm_stats([model_results[m]["lam_bar_ols_A1"]["hist-nat"] for m in smith_nat_models]),
            "A1_smith_nat7_lam_nat_volc": mm_stats([model_results[m]["lam_nat_volc_A1"] for m in smith_nat_models]),
            "A1_smith_nat7_efficacy_nat_ols": geom_stats([model_results[m]["efficacy_nat_A1_ols"] for m in smith_nat_models]),
            "A1_smith_nat7_corr_aer_nat": float(corr_aer_nat_s7),
            "C_GF_mean_nat8_dlam_nat_ols": mm_stats([gf_dlam_nat_per_model[m] for m in gf_nat_m]),
            "C_GF_mean_nat8_dlam_nat_volc_ols": mm_stats([gf_dlam_nat_volc_per_model[m] for m in all_nat_models if m in gf_dlam_nat_volc_per_model]),
            "A1_smith_only_dlam_cum20": mm_stats([model_results[m]["dlam_aer_ghg_A1_cum20"] for m in smith_models]),
            "A1_smith_only_dlam_trop_ols": mm_stats([model_results[m]["dlam_aer_ghg_A1_trop_ols"] for m in smith_models]),
            "AR6_unscaled_all_dlam_ols": mm_stats([model_results[m]["dlam_aer_ghg_AR6_unscaled_ols"] for m in valid_models]),
            "B_internal_reg_all_dlam": mm_stats([model_results[m]["dlam_aer_ghg_B_reg"] for m in valid_models]),
            "C_GF_mean_all_dlam_ols": mm_stats([gf_dlam_per_model[m] for m in valid_models if m in gf_dlam_per_model]),
            "A1_smith_only_lam_GHG_ols": mm_stats([model_results[m]["lam_bar_ols_A1"]["hist-GHG"] for m in smith_models]),
            "A1_smith_only_lam_aer_ols": mm_stats([model_results[m]["lam_bar_ols_A1"]["hist-aer"] for m in smith_models]),
            "A1_smith_only_efficacy_ols": geom_stats([model_results[m]["efficacy_A1_ols"] for m in smith_models]),
            "A1_smith_only_efficacy_cum20": geom_stats([model_results[m]["efficacy_A1_cum20"] for m in smith_models]),
            "A1_smith_only_efficacy_cum10": geom_stats([model_results[m]["efficacy_A1_cum10"] for m in smith_models]),
            "A1_smith_only_efficacy_cum5": geom_stats([model_results[m]["efficacy_A1_cum5"] for m in smith_models]),
            "A1_smith_only_efficacy_vs4x": geom_stats([model_results[m]["efficacy_A1_vs4x"] for m in smith_models]),
            "A1_base51_dlam_ols": mm_stats([model_results[m]["dlam_aer_ghg_base51_ols"] for m in smith_models]),
            "A1_nodrift_dlam_ols": mm_stats([model_results[m]["dlam_aer_ghg_nodrift_ols"] for m in smith_models]),
        },
        "multimodel_epoch_attribution": {
            "cum_1995_2014_minus_1955_1974_smith": {
                k: mm_stats([
                    model_results[m]["cum_epochs_A1"]["1995_2014"][k] - model_results[m]["cum_epochs_A1"]["1955_1974"][k]
                    for m in smith_models
                    if model_results[m]["cum_epochs_A1"]["1995_2014"]["valid"] and model_results[m]["cum_epochs_A1"]["1955_1974"]["valid"]
                ])
                for k in ("lam_hist", "lam_sum", "lam_mix", "lam_intra", "lam_nl")
            },
            "cum_1995_2014_minus_1955_1974_abs_mix_smith": mm_stats([
                abs(model_results[m]["cum_epochs_A1"]["1995_2014"]["lam_mix"] - model_results[m]["cum_epochs_A1"]["1955_1974"]["lam_mix"])
                for m in smith_models
                if model_results[m]["cum_epochs_A1"]["1995_2014"]["valid"] and model_results[m]["cum_epochs_A1"]["1955_1974"]["valid"]
            ]),
            "cum_1995_2014_minus_1955_1974_abs_intra_smith": mm_stats([
                abs(model_results[m]["cum_epochs_A1"]["1995_2014"]["lam_intra"] - model_results[m]["cum_epochs_A1"]["1955_1974"]["lam_intra"])
                for m in smith_models
                if model_results[m]["cum_epochs_A1"]["1995_2014"]["valid"] and model_results[m]["cum_epochs_A1"]["1955_1974"]["valid"]
            ]),
            "ols_1980_2014_minus_1950_1979_smith": {
                k: mm_stats([
                    model_results[m]["ols_epochs_A1"]["1980_2014"][k] - model_results[m]["ols_epochs_A1"]["1950_1979"][k]
                    for m in smith_models
                    if model_results[m]["ols_epochs_A1"]["1980_2014"]["valid"] and model_results[m]["ols_epochs_A1"]["1950_1979"]["valid"]
                ])
                for k in ("lam_hist", "lam_sum", "lam_mix", "lam_intra_tot", "lam_nl")
            },
            "ebm_2l_smith": {
                k: mm_stats([model_results[m]["ebm_2l"][k] for m in smith_models if k in model_results[m]["ebm_2l"]])
                for k in ("d_lam_mix_ols", "d_lam_mix_cum", "d_lam_2l_heat_efficacy_ols", "d_s_aer_ols", "d_w_aer_cum")
            },
            "rolling_rms_share_smith": {
                str(W): {
                    "rms_hist": mm_stats([model_results[m]["rolling_A1"][str(W)]["rms_hist_wc"] for m in smith_models], False),
                    "rms_mix": mm_stats([model_results[m]["rolling_A1"][str(W)]["rms_mix_wc"] for m in smith_models], False),
                    "rms_intra_tot": mm_stats([model_results[m]["rolling_A1"][str(W)]["rms_intra_tot_wc"] for m in smith_models], False),
                    "rms_nl": mm_stats([model_results[m]["rolling_A1"][str(W)]["rms_nl_wc"] for m in smith_models], False),
                    "ratio_mix_hist": mm_stats([model_results[m]["rolling_A1"][str(W)]["ratio_rms_mix_to_hist"] for m in smith_models], False),
                    "ratio_mix_sum": mm_stats([model_results[m]["rolling_A1"][str(W)]["ratio_rms_mix_to_sum"] for m in smith_models], False),
                }
                for W in (20, 30, 40, 50, 60)
            },
            "rolling_rms_share_smith_nat7_ghg_aer": {
                str(W): {
                    "rms_hist": mm_stats([model_results[m]["rolling_A1"][str(W)]["rms_hist_wc"] for m in smith_nat_models], False),
                    "rms_mix": mm_stats([model_results[m]["rolling_A1"][str(W)]["rms_mix_wc"] for m in smith_nat_models], False),
                    "ratio_mix_hist": mm_stats([model_results[m]["rolling_A1"][str(W)]["ratio_rms_mix_to_hist"] for m in smith_nat_models], False),
                    "ratio_mix_sum": mm_stats([model_results[m]["rolling_A1"][str(W)]["ratio_rms_mix_to_sum"] for m in smith_nat_models], False),
                    "ratio_mix_hist_all": mm_stats([model_results[m]["rolling_A1"][str(W)]["ratio_rms_mix_to_hist_all"] for m in smith_nat_models], False),
                }
                for W in (20, 30, 40, 50, 60)
            },
            "rolling_rms_share_smith_nat7_full_own": {
                str(W): {
                    "rms_hist": mm_stats([model_results[m]["rolling_A1_nat_own"][str(W)]["rms_hist_wc"] for m in smith_nat_models], False),
                    "rms_mix": mm_stats([model_results[m]["rolling_A1_nat_own"][str(W)]["rms_mix_wc"] for m in smith_nat_models], False),
                    "rms_intra_tot": mm_stats([model_results[m]["rolling_A1_nat_own"][str(W)]["rms_intra_tot_wc"] for m in smith_nat_models], False),
                    "rms_nl": mm_stats([model_results[m]["rolling_A1_nat_own"][str(W)]["rms_nl_wc"] for m in smith_nat_models], False),
                    "ratio_mix_hist": mm_stats([model_results[m]["rolling_A1_nat_own"][str(W)]["ratio_rms_mix_to_hist"] for m in smith_nat_models], False),
                    "ratio_mix_sum": mm_stats([model_results[m]["rolling_A1_nat_own"][str(W)]["ratio_rms_mix_to_sum"] for m in smith_nat_models], False),
                    "ratio_mix_A2": mm_stats([model_results[m]["rolling_A1_nat_own"][str(W)]["ratio_rms_mix_to_A2"] for m in smith_nat_models if model_results[m]["rolling_A1_nat_own"][str(W)]["ratio_rms_mix_to_A2"] is not None], False),
                    "rms_mix_all": mm_stats([model_results[m]["rolling_A1_nat_own"][str(W)]["rms_mix_all"] for m in smith_nat_models], False),
                    "ratio_mix_hist_all": mm_stats([model_results[m]["rolling_A1_nat_own"][str(W)]["ratio_rms_mix_to_hist_all"] for m in smith_nat_models], False),
                    "corr_mix_hist_wc": mm_stats([model_results[m]["rolling_A1_nat_own"][str(W)]["corr_mix_hist_wc"] for m in smith_nat_models], False),
                    "corr_mix_hist_all": mm_stats([model_results[m]["rolling_A1_nat_own"][str(W)]["corr_mix_hist_all"] for m in smith_nat_models], False),
                }
                for W in (20, 30, 40, 50, 60)
            },
            "rolling_30yr_smith_nat7_volc_and_salvi_eq9": {
                "nat_volc_wc_rms_mix": mm_stats([model_results[m]["rolling_A1_nat_volc"]["30"]["rms_mix_wc"] for m in smith_nat_models], False),
                "nat_volc_wc_ratio_hist": mm_stats([model_results[m]["rolling_A1_nat_volc"]["30"]["ratio_rms_mix_to_hist"] for m in smith_nat_models], False),
                "nat_volc_all_ratio_hist": mm_stats([model_results[m]["rolling_A1_nat_volc"]["30"]["ratio_rms_mix_to_hist_all"] for m in smith_nat_models], False),
                "salvi_eq9_wc_rms": mm_stats([model_results[m]["rolling_A1_salvi_eq9"]["30"]["rms_mix_wc"] for m in smith_nat_models], False),
                "salvi_eq9_wc_ratio_hist": mm_stats([model_results[m]["rolling_A1_salvi_eq9"]["30"]["ratio_rms_mix_to_hist"] for m in smith_nat_models], False),
                "salvi_eq9_all_ratio_hist": mm_stats([model_results[m]["rolling_A1_salvi_eq9"]["30"]["ratio_rms_mix_to_hist_all"] for m in smith_nat_models], False),
                "salvi_eq9_all_corr_hist": mm_stats([model_results[m]["rolling_A1_salvi_eq9"]["30"]["corr_mix_hist_all"] for m in smith_nat_models], False),
            },
            "cum_1995_2014_minus_1955_1974_smith_nat7_full_own": {
                k: mm_stats([
                    model_results[m]["cum_epochs_A1_nat_own"]["1995_2014"][k] - model_results[m]["cum_epochs_A1_nat_own"]["1955_1974"][k]
                    for m in smith_nat_models
                    if model_results[m]["cum_epochs_A1_nat_own"]["1995_2014"]["valid"] and model_results[m]["cum_epochs_A1_nat_own"]["1955_1974"]["valid"]
                ], False)
                for k in ("lam_hist", "lam_sum", "lam_mix", "lam_intra", "lam_nl")
            },
            "ols_1980_2014_minus_1950_1979_smith_nat7_full_own": {
                k: mm_stats([
                    model_results[m]["ols_epochs_A1_nat_own"]["1980_2014"][k] - model_results[m]["ols_epochs_A1_nat_own"]["1950_1979"][k]
                    for m in smith_nat_models
                    if model_results[m]["ols_epochs_A1_nat_own"]["1980_2014"]["valid"] and model_results[m]["ols_epochs_A1_nat_own"]["1950_1979"]["valid"]
                ], False)
                for k in ("lam_hist", "lam_sum", "lam_mix", "lam_intra_tot", "lam_nl")
            },
            "var_thresh_sweep_30yr_smith_nat7": {
                f"{thr:.3f}": {
                    "ghg_aer": mm_stats([model_results[m]["var_thresh_sweep_30"][f"{thr:.3f}"]["ratio_ghg_aer"] for m in smith_nat_models], False),
                    "nat_own": mm_stats([model_results[m]["var_thresh_sweep_30"][f"{thr:.3f}"]["ratio_nat_own"] for m in smith_nat_models], False),
                }
                for thr in (0.002, 0.005, 0.010, 0.015, 0.025, 0.040)
            },
            "single_realization_m1_ladder": single_realization_ladder,
            "toa_a1_30yr_fvar_ladder": toa_a1_fvar_ladder,
            "forcing_free_gf_rolling30": forcing_free_gf_rolling30,
        },
        "salvi2023_mmm_comparison": salvi_mmm_json,
        "volcanic_mechanism_gf": volcanic_mechanism_gf,
        "gf_summary": gf_summary,
        "gf_branch_asymmetry": gf_branch_asym,
        "mechanism_correlations": mech_corrs,
        "rfmip_crosscheck": rfmip_crosscheck,
        "real_world": {
            "aer_2014_ERF_best": aer_2014_best,
            "aer_2014_ERF_p05_ssp245": aer_2014_p05,
            "aer_2014_ERF_p95_ssp245": aer_2014_p95,
            "ebm_dt_convergence_maxK": ebm_conv,
            "weights_median_2l": real_weights,
            "mc_A1_convergence": mc_conv,
            "mc_GF_N10000": mc_GF,
            "mc_A1_fixed_aer_ERF": mc_A1_fixed_aer,
            "mc_full_mix_convergence": mc_full_mix_conv,
            "mc_full_mix_sensitivities": mc_full_mix_sens,
            "mc_full_mix_inputs": {
                "smith_nat7_models": smith_nat_models,
                "dlam_aer_mean": mean_aer_s7, "dlam_aer_sd": sd_aer_s7,
                "dlam_nat_mean": mean_nat_s7, "dlam_nat_sd": sd_nat_s7,
                "corr_aer_nat": corr_aer_nat_s7,
                "dlam_nat_volc_mean": mean_natv_s7, "dlam_nat_volc_sd": sd_natv_s7,
                "f_nat_ssp245_lo": f_nat_lo_12, "f_nat_ssp245_hi": f_nat_hi_12,
            },
            "obs_gf_summary": {
                "cum_95_14_vs_55_74_all_5sst_6gf": mm_stats(obs_shift_vals_cum),
                "cum_95_24_vs_75_94_3sst_6gf": mm_stats([
                    obs_gf_res[sn][gn]["d_cum_95_24_vs_75_94"]
                    for sn in OBS_SST_NAMES for gn in GFMIP_MAIN
                    if obs_gf_res[sn][gn]["d_cum_95_24_vs_75_94"] is not None
                ]),
                "ols_80_24_vs_50_79_3sst_6gf": mm_stats([
                    obs_gf_res[sn][gn]["ols_1980_2024_m_1950_1979"]
                    for sn in OBS_SST_NAMES for gn in GFMIP_MAIN
                    if obs_gf_res[sn][gn]["ols_1980_2024_m_1950_1979"] is not None
                ]),
                "ols_80_14_vs_50_79_5sst_6gf": mm_stats([
                    obs_gf_res[sn][gn]["ols_1980_2014_m_1950_1979"]
                    for sn in OBS_SST_NAMES for gn in GFMIP_MAIN
                ]),
                "by_dataset_gfmip_mean_cum_95_14_vs_55_74": {
                    sn: float(np.mean([obs_gf_res[sn][gn]["d_cum_95_14_vs_55_74"] for gn in GFMIP_MAIN]))
                    for sn in OBS_SST_NAMES
                },
                "by_dataset_gfmip_mean_r30_sd": {
                    sn: float(np.mean([obs_gf_res[sn][gn]["r30_sd"] for gn in GFMIP_MAIN]))
                    for sn in OBS_SST_NAMES
                },
                "by_dataset_gfmip_mean_r40_sd": {
                    sn: float(np.mean([obs_gf_res[sn][gn]["r40_sd"] for gn in GFMIP_MAIN]))
                    for sn in OBS_SST_NAMES
                },
            },
            "obs_gf_detail": obs_gf_res,
            "rw_vs_obs_rolling30_corr": rw_vs_obs_corr,
            "real_world_picontrol_iv_floor": real_world_picontrol_iv_floor,
            "obs_resolution_and_lat_convergence": res_conv,
            "obs_block_bootstrap_convergence_cobe2_zhou2020_r30_sd": boot_conv,
        },
        "model_audit": model_audit,
        "model_results": model_results,
    }

    out_json = os.path.join(BASE_DIR, "results_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Saved results_summary.json ({os.path.getsize(out_json)/1e3:.1f} KB); max closure err = {max_closure_err:.2e}", flush=True)

    # -----------------------------------------------------------------------
    # Publication figures (6 crisp diagnostic figures)
    # -----------------------------------------------------------------------
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Agent feedback difference dlam = lam_aer - lam_GHG (A1 vs AR6 unscaled vs GF) + hist-nat markers & Myhre-style efficacy
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.0))
    y = np.arange(len(valid_models))
    a1_v = [model_results[m]["dlam_aer_ghg_A1_ols"] for m in valid_models]
    ar6_v = [model_results[m]["dlam_aer_ghg_AR6_unscaled_ols"] for m in valid_models]
    gf_v = [gf_dlam_per_model.get(m, np.nan) for m in valid_models]
    nat_v = [model_results[m]["dlam_nat_ghg_A1_ols"] if model_results[m]["dlam_nat_ghg_A1_ols"] is not None else np.nan for m in valid_models]
    axes[0].axvline(0, color="k", lw=0.8)
    axes[0].barh(y - 0.24, a1_v, height=0.22, color="#1f77b4", label=r"Method A1 $\delta\lambda_{\rm aer-GHG}$")
    axes[0].barh(y, ar6_v, height=0.22, color="#ff7f0e", alpha=0.85, label=r"AR6 unscaled $\delta\lambda_{\rm aer-GHG}$")
    axes[0].barh(y + 0.24, gf_v, height=0.22, color="#2ca02c", label=r"Method C (6-GFMIP) $\delta\lambda_{\rm aer-GHG}$")
    axes[0].plot(nat_v, y, "D", color="#9467bd", markersize=5.5, zorder=5, label=r"Method A1 $\delta\lambda_{\rm nat-GHG}$ (hist-nat)")
    axes[0].set_yticks(y)
    axes[0].set_yticklabels([m + ("" if model_audit[m]["smith2020_matched"] else "*") for m in valid_models])
    axes[0].set_xlabel(r"$\delta\lambda = \bar{\lambda}_{k} - \bar{\lambda}_{\rm GHG}$ (W m$^{-2}$ K$^{-1}$)")
    axes[0].set_title("A. Aerosol & natural minus GHG feedback (>0: more amplifying)")
    axes[0].legend(fontsize=7.0, loc="lower left")

    e10 = [model_results[m]["efficacy_A1_cum10"] for m in valid_models]
    e20 = [model_results[m]["efficacy_A1_cum20"] for m in valid_models]
    eo = [model_results[m]["efficacy_A1_ols"] for m in valid_models]
    axes[1].axvline(1.0, color="k", lw=0.9, ls="--", label="Unity efficacy")
    axes[1].axvspan(0.98 - 0.42, 0.98 + 0.42, color="gray", alpha=0.15, label="Myhre et al. (2024) 5-yr (0.98±0.42)")
    axes[1].plot(e10, y - 0.15, "o", color="#1f77b4", label="Cum 2005–2014 (10 yr)")
    axes[1].plot(e20, y, "s", color="#d62728", label="Cum 1995–2014 (20 yr)")
    axes[1].plot(eo, y + 0.15, "^", color="#2ca02c", label="OLS 1850–2014")
    axes[1].set_yticks(y)
    axes[1].set_yticklabels([m + ("" if model_audit[m]["smith2020_matched"] else "*") for m in valid_models])
    axes[1].set_xlabel(r"Aerosol efficacy $E_{\rm aer} = \lambda_{\rm GHG} / \lambda_{\rm aer}$")
    axes[1].set_title("B. Transient aerosol efficacy vs Myhre et al. (2024)")
    axes[1].set_xlim(0.2, 2.2)
    axes[1].legend(fontsize=7.2, loc="best")
    fig.suptitle("CMIP6 DAMIP Aerosol vs GHG Feedbacks and Efficacies (* = AR6 ERF fallback)", fontsize=10.5, y=1.01)
    fig.tight_layout()
    fig.savefig(os.path.join(BASE_DIR, "fig1_agent_feedbacks_and_efficacies.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # Fig 2: Rolling 30-yr exact decomposition time series for top 4 full-DAMIP large-ensemble models
    show_m = [m for m in ["CanESM5", "IPSL-CM6A-LR", "CNRM-CM6-1", "HadGEM3-GC31-LL", "GISS-E2-1-G", "MIROC6"] if m in model_ts_store][:4]
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.4), sharex=True)
    for ax, m in zip(axes.flat, show_m):
        ts = model_ts_store[m]
        ey = np.array(ts["end_years"], dtype=float)
        mk = np.array(ts["wc"], dtype=bool)
        ax.plot(ey, np.where(mk, np.array(ts["lam_hist"], float), np.nan), color="k", lw=1.4, label=r"$\lambda_{\rm hist}$")
        ax.plot(ey, np.where(mk, np.array(ts["lam_mix"], float), np.nan), color="#1f77b4", lw=1.5, label=r"$\lambda_{\rm mix}$ (GHG+aer)")
        ax.plot(ey, np.where(mk, np.array(ts["lam_mix_nat_own"], float), np.nan), color="#9467bd", lw=1.6, ls="--", label=r"$\lambda_{\rm mix}$ (GHG+aer+nat)")
        ax.plot(ey, np.where(mk, np.array(ts["lam_intra_tot_nat_own"], float), np.nan), color="#d62728", lw=1.0, alpha=0.82, label=r"$\Delta\lambda_{\rm intra+cross}$")
        ax.plot(ey, np.where(mk, np.array(ts["lam_nl"], float), np.nan), color="#2ca02c", lw=0.95, alpha=0.78, label=r"$\Delta\lambda_{\rm nl+om}$")
        ax.axhline(0, color="gray", lw=0.5, ls=":")
        ax.set_ylim(-3.5, 2.0)
        ax.set_xlim(1898, 2016)
        dn = model_results[m]["dlam_nat_ghg_A1_ols"]
        dn_t = f", δλ_nat={dn:+.2f}" if dn is not None else ", no hist-nat"
        ax.set_title(f"{m} (M={model_audit[m]['members']['historical']['n_gm']}, δλ_aer={model_results[m]['dlam_aer_ghg_A1_ols']:+.2f}{dn_t})")
        ax.set_ylabel("W m$^{-2}$ K$^{-1}$")
        if ax is axes[0, 0]:
            ax.legend(fontsize=6.9, ncol=2, loc="lower left")
    for ax in axes[1, :]:
        ax.set_xlabel("30-yr window end year (gaps: Var($T_{\\rm sum}$) < 0.015 K$^2$)")
    fig.suptitle("Exact 30-yr Rolling OLS Feedback Decomposition (GHG+aer vs Full GHG+aer+nat; closure < 10$^{-13}$)", fontsize=10.3)
    fig.tight_layout()
    fig.savefig(os.path.join(BASE_DIR, "fig2_exact_decomposition_timeseries.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # Fig 3: Epoch shift attribution (9 Smith-matched models; BCC-CSM2-MR zero-crossing noted in caption) & rolling RMS convergence
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.8))
    plot_m = smith_models
    x = np.arange(len(plot_m))
    dh = [model_results[m]["cum_epochs_A1"]["1995_2014"]["lam_hist"] - model_results[m]["cum_epochs_A1"]["1955_1974"]["lam_hist"] for m in plot_m]
    dm = [model_results[m]["cum_epochs_A1"]["1995_2014"]["lam_mix"] - model_results[m]["cum_epochs_A1"]["1955_1974"]["lam_mix"] for m in plot_m]
    di = [model_results[m]["cum_epochs_A1"]["1995_2014"]["lam_intra"] - model_results[m]["cum_epochs_A1"]["1955_1974"]["lam_intra"] for m in plot_m]
    dn = [model_results[m]["cum_epochs_A1"]["1995_2014"]["lam_nl"] - model_results[m]["cum_epochs_A1"]["1955_1974"]["lam_nl"] for m in plot_m]
    axes[0].axhline(0, color="k", lw=0.7)
    w = 0.2
    axes[0].bar(x - 1.5*w, dh, w, color="k", label=r"$\Delta\lambda_{\rm hist}$")
    axes[0].bar(x - 0.5*w, dm, w, color="#1f77b4", label=r"$\Delta\lambda_{\rm mix}$")
    axes[0].bar(x + 0.5*w, di, w, color="#d62728", label=r"$\Delta\lambda_{\rm intra}$")
    axes[0].bar(x + 1.5*w, dn, w, color="#2ca02c", label=r"$\Delta\lambda_{\rm nl+om}$")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(plot_m, rotation=32, ha="right", fontsize=8)
    axes[0].set_ylabel(r"$\Delta\lambda$ (W m$^{-2}$ K$^{-1}$)")
    axes[0].set_title("A. Cumulative shift (GHG+aer): (1995–2014) minus (1955–1974), n=9")
    axes[0].legend(fontsize=7.5, ncol=2)

    Ws = [20, 30, 40, 50, 60]
    for k, col, lbl in [
        ("rms_hist", "k", r"RMS $\lambda_{\rm hist}$ (n=9)"),
        ("rms_mix", "#1f77b4", r"RMS $\lambda_{\rm mix}$ GHG+aer (n=9)"),
        ("rms_intra_tot", "#d62728", r"RMS $\Delta\lambda_{\rm intra+cross}$ (n=9)"),
        ("rms_nl", "#2ca02c", r"RMS $\Delta\lambda_{\rm nl+om}$ (n=9)"),
    ]:
        vals = [summary["multimodel_epoch_attribution"]["rolling_rms_share_smith"][str(W)][k]["mean"] for W in Ws]
        axes[1].plot(Ws, vals, "o-", color=col, lw=1.6, label=lbl)
    vals_nat = [summary["multimodel_epoch_attribution"]["rolling_rms_share_smith_nat7_full_own"][str(W)]["rms_mix"]["mean"] for W in Ws]
    axes[1].plot(Ws, vals_nat, "s--", color="#9467bd", lw=1.8, label=r"RMS $\lambda_{\rm mix}$ GHG+aer+nat (n=7)")
    axes[1].set_xlabel("Rolling window length W (yr)")
    axes[1].set_ylabel("Multi-model mean RMS (W m$^{-2}$ K$^{-1}$)")
    axes[1].set_title("B. Window-length convergence (Smith-matched models)")
    axes[1].legend(fontsize=7.3)
    fig.suptitle("Forcing-Mix vs Intra-Agent Pattern Effect vs Nonlinearity Across CMIP6 DAMIP", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(os.path.join(BASE_DIR, "fig3_model_epoch_attribution.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # Fig 4: Green's function decomposition (6 GFMIP + zhou2020 components) & mechanism scatter
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.8))
    g_keys = list(GFMIP_MAIN) + ["zhou2020_NET", "zhou2020_SWCLD", "zhou2020_LWCLD", "zhou2020_ALB", "zhou2020_NONCLD"]
    g_lbls = ["CAM4(w)", "CAM5", "CanESM5", "ECHAM6", "GFDL-AM4", "HadCM3", "Zhou20 NET", "  SWCLD", "  LWCLD", "  ALB", "  Non-cld"]
    means = [gf_summary[k]["dlam_ols_aer_ghg"]["mean"] for k in g_keys]
    sds = [gf_summary[k]["dlam_ols_aer_ghg"]["sd"] for k in g_keys]
    yg = np.arange(len(g_keys))
    cols = ["#1f77b4"]*6 + ["#333333", "#ff7f0e", "#9467bd", "#17becf", "#8c564b"]
    axes[0].axvline(0, color="k", lw=0.8)
    axes[0].barh(yg, means, xerr=sds, color=cols, alpha=0.88, capsize=2.5)
    axes[0].set_yticks(yg)
    axes[0].set_yticklabels(g_lbls, fontsize=8.5)
    axes[0].set_xlabel(r"$\delta\lambda_{\rm aer-GHG}^{\rm GF}$ (W m$^{-2}$ K$^{-1}$, mean±SD across CMIP6)")
    axes[0].set_title("A. Forcing-free Green's function aer − GHG")

    # Scatter: TOA dlam_A1 vs GF mean & Smith aerosol ERF
    xs_gf = [gf_dlam_per_model.get(m, np.nan) for m in smith_models]
    ys_a1 = [model_results[m]["dlam_aer_ghg_A1_ols"] for m in smith_models]
    axes[1].axhline(0, color="gray", lw=0.6)
    axes[1].axvline(0, color="gray", lw=0.6)
    lim = [-0.8, 0.8]
    axes[1].plot(lim, lim, "k--", lw=0.8, alpha=0.6, label="1:1 line")
    axes[1].scatter(xs_gf, ys_a1, s=55, color="#1f77b4", zorder=4)
    offsets = {
        "GFDL-ESM4": (5, 5), "HadGEM3-GC31-LL": (-92, 6), "IPSL-CM6A-LR": (5, 3),
        "CanESM5": (6, -9), "CESM2": (5, -8), "CNRM-CM6-1": (6, -4),
        "MIROC6": (6, 4), "GISS-E2-1-G": (6, -9), "MRI-ESM2-0": (6, -4),
    }
    for m, xv, yv in zip(smith_models, xs_gf, ys_a1):
        axes[1].annotate(m, (xv, yv), textcoords="offset points", xytext=offsets.get(m, (4, 3)), fontsize=7.0)
    r_val = mech_corrs["dlam_A1_vs_GF_mean"]["r"]
    axes[1].set_xlim(-0.2, 0.55)
    axes[1].set_ylim(-0.65, 0.60)
    axes[1].set_xlabel(r"Forcing-free 6-GFMIP mean $\delta\lambda_{\rm aer-GHG}^{\rm GF}$ (W m$^{-2}$ K$^{-1}$)")
    axes[1].set_ylabel(r"TOA Method A1 $\delta\lambda_{\rm aer-GHG}$ (W m$^{-2}$ K$^{-1}$)")
    axes[1].set_title(f"B. TOA vs forcing-free GF (r = {r_val:+.2f}, n={len(smith_models)})")
    axes[1].legend(fontsize=8)
    fig.suptitle("Forcing-Free Green's Function Decomposition and Mechanism Cross-Check", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(os.path.join(BASE_DIR, "fig4_gf_mechanism_and_pattern.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # Fig 5: Real-world 1850-2024 forcing-mix shift MC (GHG+aer & GHG+aer+nat) vs observed SST-pattern GF shifts
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.0))
    # Panel A: EBM noise-free forcing-mix aerosol & natural weight trajectories (1900-2024)
    y_roll, w_cum, s_ols30, sn_ols30 = [], [], [], []
    for j in range(29, len(yrs_obs_e)):
        if yrs_obs_e[j] < 1900:
            continue
        y_roll.append(yrs_obs_e[j])
        w_cum.append(Ta_e[j-19:j+1].mean() / T_sum_e[j-19:j+1].mean() if abs(T_sum_e[j-19:j+1].mean()) > 0.05 else np.nan)
        ts_w = T_sum_e[j-29:j+1]
        s_ols30.append(ols_slope(Ta_e[j-29:j+1], ts_w) if np.var(ts_w) > 0.005 else np.nan)
        sn_ols30.append(ols_slope(Tn_e[j-29:j+1], ts_w) if np.var(ts_w) > 0.005 else np.nan)
    axes[0].axhline(0, color="k", lw=0.7)
    axes[0].plot(y_roll, w_cum, color="#1f77b4", lw=1.7, label=r"Cum $\omega_{\rm aer}$ (20-yr mean rel 1850)")
    axes[0].plot(y_roll, np.clip(s_ols30, -2.5, 2.5), color="#d62728", lw=1.4, ls="--", label=r"30-yr OLS $s_{\rm aer}$ (clipped ±2.5)")
    axes[0].plot(y_roll, np.clip(sn_ols30, -2.5, 2.5), color="#9467bd", lw=1.6, ls="-.", label=r"30-yr OLS $s_{\rm nat}$ (volcanic+solar)")
    axes[0].set_ylim(-2.6, 1.4)
    axes[0].set_xlabel("Window end year")
    axes[0].set_ylabel("Agent warming weight (dimensionless)")
    axes[0].set_title("A. Real-world agent weights (ERF_best + median 2L-EBM)")
    axes[0].legend(fontsize=7.3, loc="lower right")

    # Panel B: Apples-to-apples comparison of real-world forcing-mix MC (5-95%) vs observed GF range
    labels_b = [
        "MC GHG+aer\n(cum 95–24\nvs 75–94)",
        "MC Full+nat\n(cum 95–24\nvs 75–94)",
        "MC GF\n(cum 95–24\nvs 75–94)",
        "Obs GF\n(cum 95–24\nvs 75–94)",
        "MC GHG+aer\n(OLS 80–24\nvs 50–79)",
        "MC Full+nat\n(OLS 80–24\nvs 50–79)",
        "Obs GF\n(OLS 80–24\nvs 50–79)",
    ]
    a1c = mc_conv["A1_N40000"]["d_mix_cum_9524_vs_7594"]
    f1c = mc_full_mix_conv["A1_full_N40000"]["d_mix_cum_9524_vs_7594"]
    gfc = mc_GF["d_mix_cum_9524_vs_7594"]
    obsc_m = summary["real_world"]["obs_gf_summary"]["cum_95_24_vs_75_94_3sst_6gf"]
    a1o = mc_conv["A1_N40000"]["d_mix_ols_8024_vs_5079"]
    f1o = mc_full_mix_conv["A1_full_N40000"]["d_mix_ols_8024_vs_5079"]
    obso_m = summary["real_world"]["obs_gf_summary"]["ols_80_24_vs_50_79_3sst_6gf"]
    meds = [a1c["p50"], f1c["p50"], gfc["p50"], obsc_m["mean"], a1o["p50"], f1o["p50"], obso_m["mean"]]
    lo_e = [a1c["p50"] - a1c["p05"], f1c["p50"] - f1c["p05"], gfc["p50"] - gfc["p05"], obsc_m["mean"] - obsc_m["min"], a1o["p50"] - a1o["p05"], f1o["p50"] - f1o["p05"], obso_m["mean"] - obso_m["min"]]
    hi_e = [a1c["p95"] - a1c["p50"], f1c["p95"] - f1c["p50"], gfc["p95"] - gfc["p50"], obsc_m["max"] - obsc_m["mean"], a1o["p95"] - a1o["p50"], f1o["p95"] - f1o["p50"], obso_m["max"] - obso_m["mean"]]
    xb = np.arange(len(labels_b))
    axes[1].axhline(0, color="k", lw=0.8)
    cols_b = ["#1f77b4", "#9467bd", "#2ca02c", "#d62728", "#1f77b4", "#9467bd", "#d62728"]
    for i in range(len(labels_b)):
        axes[1].errorbar(xb[i], meds[i], yerr=[[lo_e[i]], [hi_e[i]]], fmt="o", markersize=6.2, capsize=4.2, lw=1.7, color=cols_b[i], ecolor=cols_b[i])
    axes[1].axvline(3.5, color="gray", ls=":", lw=0.9)
    axes[1].set_xticks(xb)
    axes[1].set_xticklabels(labels_b, fontsize=6.8)
    axes[1].set_ylabel(r"Feedback shift $\Delta\lambda$ (W m$^{-2}$ K$^{-1}$)")
    axes[1].set_title("B. Real-world forcing-mix MC (5–95%) vs obs GF min–max")
    fig.suptitle("Real Climate System (1850–2024): Forcing-Mix (with & without hist-nat) vs Pattern Effect", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(os.path.join(BASE_DIR, "fig5_real_world_mc_and_convergence.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # Fig 6: Salvi, Gregory & Ceppi (2023) MMM & Volcanic Forcing-Mix Reconciliation Bridge
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.0))
    ey_m = np.array(mmm_plot_ts["end_years"], dtype=float)
    axes[0].axvspan(1879, 1914, color="#f0e6ff", alpha=0.45, label="Pre-1915 volcanic era")
    axes[0].plot(ey_m, mmm_plot_ts["lam_hist"], color="k", lw=1.8, label=r"MMM $\lambda_{\rm hist}$")
    axes[0].plot(ey_m, mmm_plot_ts["lam_mix_ga"], color="#1f77b4", lw=1.4, ls=":", label=r"MMM $\lambda_{\rm mix}$ (GHG+aer)")
    axes[0].plot(ey_m, mmm_plot_ts["lam_mix_own"], color="#9467bd", lw=1.8, ls="--", label=r"MMM $\lambda_{\rm mix}$ (GHG+aer+nat own)")
    axes[0].plot(ey_m, mmm_plot_ts["lam_salvi_eq9"], color="#d62728", lw=1.5, alpha=0.9, label=r"MMM Salvi Eq. (9) ($R_{\rm nat}(t)$)")
    axes[0].axhline(salvi_mmm["smith7_with_nat_A1"]["full_1850_2014_feedbacks"]["lam_GHG"], color="gray", lw=0.8, ls=":")
    axes[0].set_ylim(-3.8, -0.3)
    axes[0].set_xlim(1879, 2015)
    axes[0].set_xlabel("30-yr rolling window end year")
    axes[0].set_ylabel(r"30-yr MMM feedback $\lambda$ (W m$^{-2}$ K$^{-1}$, downward $<0$)")
    r_own_all = salvi_mmm["smith7_with_nat_A1"]["window_30yr"]["all_1879_2014"]["mix_full_own"]["r"]
    r_eq9_all = salvi_mmm["smith7_with_nat_A1"]["window_30yr"]["all_1879_2014"]["salvi_eq9"]["r"]
    axes[0].set_title(f"A. 7-model MMM 30-yr $\\lambda(t)$ (all-win r: own={r_own_all:+.2f}, Eq.9={r_eq9_all:+.2f})")
    axes[0].legend(fontsize=7.0, loc="lower right")

    # Panel B: Step-by-step RMS share & correlation bridge from single-model wc GHG+aer -> MMM all-win Salvi Eq. 9
    s7_wc_ga = summary["multimodel_epoch_attribution"]["rolling_rms_share_smith_nat7_ghg_aer"]["30"]["ratio_mix_hist"]["mean"] * 100.0
    s7_wc_own = summary["multimodel_epoch_attribution"]["rolling_rms_share_smith_nat7_full_own"]["30"]["ratio_mix_hist"]["mean"] * 100.0
    s7_all_own = summary["multimodel_epoch_attribution"]["rolling_rms_share_smith_nat7_full_own"]["30"]["ratio_mix_hist_all"]["mean"] * 100.0
    s7_all_eq9 = summary["multimodel_epoch_attribution"]["rolling_30yr_smith_nat7_volc_and_salvi_eq9"]["salvi_eq9_all_ratio_hist"]["mean"] * 100.0
    m7_all_ga = salvi_mmm["smith7_with_nat_A1"]["window_30yr"]["all_1879_2014"]["mix_ghg_aer"]["ratio_rms_to_hist"] * 100.0
    m7_all_own = salvi_mmm["smith7_with_nat_A1"]["window_30yr"]["all_1879_2014"]["mix_full_own"]["ratio_rms_to_hist"] * 100.0
    m7_all_eq9 = salvi_mmm["smith7_with_nat_A1"]["window_30yr"]["all_1879_2014"]["salvi_eq9"]["ratio_rms_to_hist"] * 100.0

    b_lbls = [
        "Ind. models\nwc GHG+aer",
        "Ind. models\nwc +nat own",
        "Ind. models\nall +nat own",
        "Ind. models\nall Eq.(9)",
        "7-model MMM\nall GHG+aer",
        "7-model MMM\nall +nat own",
        "7-model MMM\nall Eq.(9)",
    ]
    b_vals = [s7_wc_ga, s7_wc_own, s7_all_own, s7_all_eq9, m7_all_ga, m7_all_own, m7_all_eq9]
    b_cols = ["#1f77b4", "#9467bd", "#7b52ab", "#e377c2", "#1f77b4", "#1b7837", "#d62728"]
    xb6 = np.arange(len(b_lbls))
    bars = axes[1].bar(xb6, b_vals, color=b_cols, alpha=0.9, width=0.66)
    for rect, v in zip(bars, b_vals):
        axes[1].text(rect.get_x() + rect.get_width() / 2.0, v + 1.5, f"{v:.1f}%", ha="center", va="bottom", fontsize=7.6)
    axes[1].axvline(3.5, color="gray", ls="--", lw=0.9)
    axes[1].set_xticks(xb6)
    axes[1].set_xticklabels(b_lbls, fontsize=7.0)
    axes[1].set_ylabel(r"30-yr RMS share $\mathrm{RMS}(\lambda_{\rm rec})/\mathrm{RMS}(\lambda_{\rm hist})$ (%)")
    axes[1].set_ylim(0, max(b_vals) * 1.18)
    axes[1].set_title("B. Step-by-step reconciliation: individual models vs MMM (n=7)")
    fig.suptitle("Reconciling Individual-Model Attribution with Salvi, Gregory & Ceppi (2023) MMM", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(os.path.join(BASE_DIR, "fig6_salvi2023_mmm_and_volcanic_bridge.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"All 6 figures generated in {time.time() - t_start:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
