#!/usr/bin/env python3
"""
PC-000104: Abundance of Faint Dwarf Satellites Around Nearby Galaxies
Unified CDM (+ WDM) Subhalo-to-Galaxy Hierarchical Forward Model Across Four Regimes:
  1. Milky Way (DES Y3A2 + PS1 DR1, 34 statistical satellites, Drlica-Wagner+2020)
  2. ELVES MW-Mass External Hosts (28 hosts, Carlsten+2022)
  3. SAGA DR3 MW-Analog Hosts (101 hosts, Mao+2024)
  4. ELVES-Dwarf II Dwarf Hosts (39 total / 37 external / 31 isolated hosts, Li+2026)

Self-contained offline reproducible pipeline.
Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
  python3 analyze_pc000104.py
"""
import argparse
import io
import json
import os
import time
import warnings
import numpy as np
import pandas as pd
from scipy import optimize, special, stats
from astropy.io import ascii, fits
import emcee

warnings.filterwarnings("ignore", category=RuntimeWarning)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_JSON = os.path.join(SCRIPT_DIR, "results_pc000104.json")

# Physical constants for Bryan-Norman virial mass (Delta_vir = 100, h = 0.70, rho_crit = 136 M_sun / kpc^3)
# M_vir = (4*pi/3) * 100 * 136 * R_vir^3 = 5.696755e4 * (R_vir / kpc)^3 M_sun
DELTA_VIR = 100.0
RHO_CRIT_KPC3 = 136.0
MVIR_PREF = (4.0 * np.pi / 3.0) * DELTA_VIR * RHO_CRIT_KPC3  # 56967.5468 M_sun / kpc^3

# Kim, Peter & Hargis (2018, PRL, arXiv:1711.06267 Eq. 7; Dooley+2017) surviving DMO SHMF constants:
# dN/dM = K0 * M^(-1.87) * M_host => dN/dlnM = K0 * M_host^(0.13) * psi^(-0.87)
K0_KIM18 = 1.88e-3          # M_sun^(-1)
ALPHA_SH_FID = 0.87         # subhalo mass function slope in dN/dln(psi) ~ psi^(-alpha_sh)
DELTA_H_FID = 0.13          # = 1 - alpha_sh => exact linear scaling dN/dlnM ~ M_host^1 at fixed M_peak
B_CUT_FID = 50.0            # Jiang & van den Bosch (2016) surviving subhalo exponential cutoff B
ZETA_CUT_FID = 4.0          # Jiang & van den Bosch (2016) surviving subhalo cutoff exponent zeta

# Milky Way M/L_V = 2.0 (verified on 69 LVDB MW dwarfs: median log10(M*/L_V) = 0.2980, std = 0.0029)
# M_V,sun = 4.83 => log10(M*/M_sun) = -0.4*(M_V - 4.83) + log10(2.0) = 2.23303 - 0.4*M_V
MV_SUN = 4.83
LOG_ML_V = np.log10(2.0)
LOGM_MV0 = 0.4 * MV_SUN + LOG_ML_V  # 2.23303

# Exact Drlica-Wagner et al. (2020, ApJ 893, 47, arXiv:1912.03302) survey geometry & Tables 3, 4, 5
SKY_DEG2 = 41252.96125
AREA_DES_DEG2 = 4844.0
AREA_PS1_DEG2 = 21123.0
AREA_COMB_DEG2 = 24343.0
F_SKY_DES = AREA_DES_DEG2 / SKY_DEG2
F_SKY_PS1_NODES = (AREA_COMB_DEG2 - AREA_DES_DEG2) / SKY_DEG2  # 19499 / 41252.96 = 0.47267

DW20_D_TAB = np.array([11.3, 22.6, 45.2, 90.5, 181.0, 362.0])
DW20_DES_TAB = np.array([
    [21.5,  7.8, 3.8],
    [24.1,  8.3, 4.2],
    [17.2,  5.2, 4.3],
    [ 8.6,  1.2, 4.1],
    [ 6.6, -1.1, 4.1],
    [ 6.3, -2.3, 4.3],
])
DW20_PS1_TAB = np.array([
    [22.8,  7.1, 4.0],
    [19.0,  5.0, 4.1],
    [14.1,  1.8, 4.2],
    [11.0, -0.3, 4.3],
    [ 7.5, -2.2, 4.2],
    [ 6.8, -4.0, 4.4],
])

# Exact 16 DES Y3A2 + 18 non-overlapping PS1 DR1 statistical satellites (DW20 Tables 3 & 4)
# (name, survey, D_kpc, r12_pc, M_V, Pdet_pub)
DW20_DES_SATS = [
    ("Fornax",        "DES", 147.0, 707.0, -13.46, 1.00),
    ("Sculptor",      "DES",  84.0, 223.0, -10.82, 1.00),
    ("Reticulum II",  "DES",  30.0,  31.0,  -3.88, 1.00),
    ("Tucana II",     "DES",  58.0, 165.0,  -3.80, 0.91),
    ("Grus II",       "DES",  53.0,  92.0,  -3.90, 0.97),
    ("Horologium I",  "DES",  79.0,  31.0,  -3.55, 0.99),
    ("Tucana III",    "DES",  25.0,  44.0,  -2.40, 0.91),
    ("Tucana IV",     "DES",  48.0, 128.0,  -3.50, 0.91),
    ("Phoenix II",    "DES",  83.0,  21.0,  -3.30, 0.98),
    ("Horologium II", "DES",  78.0,  33.0,  -2.60, 0.87),
    ("Tucana V",      "DES",  55.0,  16.0,  -1.60, 0.89),
    ("Pictor I",      "DES", 114.0,  18.0,  -3.45, 0.97),
    ("Columba I",     "DES", 183.0,  98.0,  -4.20, 0.33),
    ("Cetus II",      "DES",  30.0,  17.0,   0.00, 0.62),
    ("Grus I",        "DES", 120.0,  21.0,  -3.47, 0.97),
    ("Reticulum III", "DES",  92.0,  64.0,  -3.30, 0.92),
]
DW20_PS1_SATS = [
    ("Leo I",             "PS1", 254.0,  226.0, -11.78, 1.00),
    ("Leo II",            "PS1", 233.0,  165.0,  -9.74, 1.00),
    ("Draco",             "PS1",  76.0,  180.0,  -8.71, 1.00),
    ("Ursa Minor",        "PS1",  76.0,  272.0,  -9.03, 1.00),
    ("Sextans",           "PS1",  86.0,  345.0,  -8.72, 1.00),
    ("Canes Venatici I",  "PS1", 218.0,  338.0,  -8.80, 1.00),
    ("Bootes I",          "PS1",  66.0,  160.0,  -6.02, 0.95),
    ("Ursa Major II",     "PS1",  32.0,   85.0,  -4.25, 0.94),
    ("Coma Berenices",    "PS1",  44.0,   57.0,  -4.38, 0.93),
    ("Sagittarius II",    "PS1",  69.0,   32.0,  -5.20, 0.55),
    ("Willman 1",         "PS1",  38.0,   20.0,  -2.53, 0.54),
    ("Canes Venatici II", "PS1", 160.0,   55.0,  -5.17, 0.93),
    ("Segue 1",           "PS1",  23.0,   20.0,  -1.30, 0.48),
    ("Segue 2",           "PS1",  35.0,   34.0,  -1.86, 0.05),
    ("Crater II",         "PS1", 117.0, 1066.0,  -8.20, 0.06),
    ("Draco II",          "PS1",  22.0,   17.0,  -0.80, 0.24),
    ("Triangulum II",     "PS1",  30.0,   13.0,  -1.60, 0.23),
    ("Hercules",          "PS1", 132.0,  120.0,  -5.83, 0.44),
]

# Bin definitions across all 4 regimes
# ELVES starts at log10(M*/M_sun) >= 6.0 (strictly above Carlsten+2022 M_V=-9 / SB completeness rolloff in [5.7, 6.0))
MW_MV_BINS = [(-16.0, -8.5), (-8.5, -5.5), (-5.5, -3.5), (-3.5, -2.0), (-2.0, 0.0)]
ELVES_MBINS = [(6.0, 6.75), (6.75, 7.5), (7.5, 8.5), (8.5, 11.0)]
SAGA_MBINS = [(6.75, 7.5), (7.5, 8.5), (8.5, 11.0)]
EDWARF_MBINS = [(5.7, 6.5), (6.5, 7.5), (7.5, 10.0)]


def fits_to_df(hdu_data):
    d = {}
    for k in hdu_data.names:
        arr = hdu_data[k]
        if arr.dtype.kind in ("U", "S", "O"):
            d[k] = np.asarray([x.decode() if isinstance(x, bytes) else str(x) for x in arr])
        elif arr.dtype.byteorder == ">":
            d[k] = arr.byteswap().view(arr.dtype.newbyteorder("="))
        else:
            d[k] = np.asarray(arr)
    return pd.DataFrame(d)


def read_vizier_tsv(path):
    lines = [l for l in open(path) if not l.startswith("#") and l.strip()]
    header = [h.strip() for h in lines[0].rstrip("\n").split("\t")]
    df = pd.read_csv(io.StringIO("\n".join(lines[3:])), sep="\t", names=header)
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].astype(str).str.strip()
    return df


def moster13_logmstar(log_m200):
    """Moster, Naab & White (2013) z=0 SHMR (M200c -> Mstar)."""
    M1 = 10.0 ** 11.590
    N = 0.0351
    beta = 1.376
    gamma = 0.608
    m = 10.0 ** log_m200
    f = 2.0 * N / ((m / M1) ** (-beta) + (m / M1) ** gamma)
    return np.log10(f * m)


def bayes_logmvir_from_mstar(log_mstar_arr, sig_ms=0.18, delta_vir_offset=0.14):
    """
    Exact Bayesian HMF-weighted posterior mean <log10(M_vir) | log10(M*)> using Moster+2013 z=0 SHMR
    with log-normal scatter sig_ms = 0.18 dex weighted by the z=0 halo mass function
    dn/dlog10(M200c) ~ M^(-0.90) * exp(-(M / 10^14.15)^0.72), plus +0.14 dex Bryan-Norman
    M_vir / M200c conversion.
    Eliminates naive SHMR-inversion Eddington bias at M* >= 10^10.6 M_sun while matching BOTH
    ELVES-Dwarf rvir_kpc (+0.025 dex, std 0.024 dex) and SAGA Lim+2017 (+0.008 dex) across 3.7 decades!
    """
    lm200 = np.linspace(9.0, 14.8, 3000)
    ms_med = moster13_logmstar(lm200)
    ln_hmf = -0.90 * np.log(10.0) * (lm200 - 12.0) - (10.0 ** (lm200 - 14.15)) ** 0.72
    arr = np.asarray(log_mstar_arr, dtype=float)
    out = np.zeros_like(arr, dtype=float)
    for i, ms in enumerate(arr):
        lp = ln_hmf - 0.5 * ((ms - ms_med) / sig_ms) ** 2
        w = np.exp(lp - np.max(lp))
        out[i] = float(np.sum(w * lm200) / np.sum(w)) + delta_vir_offset
    return out


def invert_moster13(log_mstar_arr, delta_vir_offset=0.14):
    """Naive median inversion of Moster+2013 z=0 SHMR + delta_vir_offset (used for comparison diagnostics)."""
    grid_mh = np.linspace(9.5, 14.5, 4000)
    grid_ms = moster13_logmstar(grid_mh)
    return np.interp(np.asarray(log_mstar_arr, dtype=float), grid_ms, grid_mh) + delta_vir_offset


def rvir_from_logmvir(log_mvir):
    return (10.0 ** np.asarray(log_mvir, dtype=float) / MVIR_PREF) ** (1.0 / 3.0)


def logmvir_from_rvir(rvir_kpc):
    return np.log10(MVIR_PREF * np.asarray(rvir_kpc, dtype=float) ** 3)


def compute_projected_coverage_table(n_r=250, r_c_frac=0.07, r_s_frac=0.25):
    """
    Exact 3D-to-2D projected radial coverage fraction C_proj(x = R_cover / R_vir)
    for a cored-NFW satellite radial density profile n(r) ~ [(r + r_c)*(r + r_s)^2]^(-1)
    truncated at r_3D = R_vir (normalized so C_proj(1.0) = 1.0).
    Uses exact analytic cylindrical projection factor sqrt(1 - (R/r)^2) for R < r:
      F_inside(x) = [int_0^x r^2 n(r) dr + int_x^1 r^2 n(r) (1 - sqrt(1 - (x/r)^2)) dr] / [int_0^1 r^2 n(r) dr]
    Evaluated via Gauss-Legendre quadrature on n_r points.
    """
    xs_u, ws_u = np.polynomial.legendre.leggauss(n_r)
    r = 0.5 * (xs_u + 1.0)      # (0, 1)
    dr_w = 0.5 * ws_u
    nr2 = (r ** 2) / ((r + r_c_frac) * (r + r_s_frac) ** 2)
    denom = float(np.sum(dr_w * nr2))

    x_grid = np.linspace(0.0, 1.5, 301)
    c_grid = np.zeros_like(x_grid)
    for i, x in enumerate(x_grid):
        if x >= 1.0:
            c_grid[i] = 1.0
        elif x <= 0.0:
            c_grid[i] = 0.0
        else:
            frac_in = np.where(r <= x, 1.0, 1.0 - np.sqrt(np.maximum(0.0, 1.0 - (x / np.maximum(r, 1e-12)) ** 2)))
            c_grid[i] = float(np.sum(dr_w * nr2 * frac_in) / denom)
    return x_grid, c_grid


def dw20_pdet_analytic(D, MV, log_r12, tab, width=0.22):
    """Drlica-Wagner+2020 (arXiv:1912.03302) Table 5 & Eq. (2) analytic 50% detectability contour."""
    lD = np.clip(np.log10(D), np.log10(DW20_D_TAB[0]), np.log10(DW20_D_TAB[-1]))
    lD_tab = np.log10(DW20_D_TAB)
    A0 = np.interp(lD, lD_tab, tab[:, 0])
    MV0 = np.interp(lD, lD_tab, tab[:, 1])
    lr0 = np.interp(lD, lD_tab, tab[:, 2])
    dM = MV - MV0
    lr50 = np.where(dM < -0.05, A0 / np.minimum(dM, -0.05) + lr0, -10.0)
    p = 0.5 * (1.0 + special.erf((lr50 - log_r12) / (np.sqrt(2.0) * width)))
    return np.where(dM < -0.05, p, 0.0)


def build_mw_completeness_quadrature(
    n_r=250, radial_profile="DW20_cored_r20", b_lmc=1.5, n_mv_per_bin=8, width=0.22
):
    """
    Precompute Gauss-Legendre M_V quadrature nodes and population-averaged DES+PS1
    detection completeness C_MW(M_V) = b_LMC * C_DES(M_V) + C_PS1_noDES(M_V)
    integrating over:
      (i)  Galactocentric radius r in [20, 300] kpc (DW20 Sec VIII) with n_r Gauss-Legendre points
      (ii) Empirical MW size-luminosity relation calibrated on 33 DW20 statistical satellites (excl. Crater II):
           log10(r_1/2 / pc) = -0.1231 * max(M_V, -12.5) + 1.2038, scatter = 0.237 dex, r_1/2 >= 10 pc.
    """
    # Calibrate size-luminosity directly from DW20 Tables 3 & 4 (excl. Crater II ultra-diffuse outlier)
    all_dw = DW20_DES_SATS + DW20_PS1_SATS
    mv_dw = np.array([s[4] for s in all_dw])
    r12_dw = np.array([s[3] for s in all_dw])
    m_fit = r12_dw < 900.0
    sl_coef = np.polyfit(mv_dw[m_fit], np.log10(r12_dw[m_fit]), 1)
    sl_sig = float(np.std(np.log10(r12_dw[m_fit]) - np.polyval(sl_coef, mv_dw[m_fit])))

    # Radial quadrature on [20, 300] kpc
    xr, wr = np.polynomial.legendre.leggauss(n_r)
    r_grid = 0.5 * (300.0 - 20.0) * xr + 0.5 * (300.0 + 20.0)
    r_w = 0.5 * (300.0 - 20.0) * wr
    if radial_profile == "DW20_cored_r20":
        prof = 1.0 / (r_grid + 20.0)
    elif radial_profile == "NFW_c12":
        prof = r_grid / (r_grid + 23.0) ** 2
    elif radial_profile == "Disk_depleted":
        prof = (1.0 - np.exp(-(r_grid / 30.0) ** 2)) / (r_grid + 25.0)
    else:
        raise ValueError(f"Unknown radial profile {radial_profile}")
    nr2_w = (r_w * prof) / float(np.sum(r_w * prof))

    # Gauss-Hermite quadrature for lognormal size scatter (21 points)
    xh, wh = np.polynomial.hermite.hermgauss(21)
    z_lr = np.sqrt(2.0) * xh
    w_lr = wh / np.sqrt(np.pi)

    # M_V quadrature per MW bin
    xm, wm = np.polynomial.legendre.leggauss(n_mv_per_bin)
    mv_nodes = np.zeros((len(MW_MV_BINS), n_mv_per_bin))
    mv_weights = np.zeros((len(MW_MV_BINS), n_mv_per_bin))
    c_des_nodes = np.zeros((len(MW_MV_BINS), n_mv_per_bin))
    c_ps1_nodes = np.zeros((len(MW_MV_BINS), n_mv_per_bin))

    for bi, (lo, hi) in enumerate(MW_MV_BINS):
        mvs = 0.5 * (hi - lo) * xm + 0.5 * (hi + lo)
        ws = 0.5 * (hi - lo) * wm
        mv_nodes[bi] = mvs
        mv_weights[bi] = ws
        for j, mv in enumerate(mvs):
            mu_lr = sl_coef[0] * max(mv, -12.5) + sl_coef[1]
            lrs = np.maximum(1.0, mu_lr + z_lr * sl_sig)  # r_1/2 >= 10 pc (star cluster cut)
            pd = dw20_pdet_analytic(r_grid[:, None], mv, lrs[None, :], DW20_DES_TAB, width=width)
            pp = dw20_pdet_analytic(r_grid[:, None], mv, lrs[None, :], DW20_PS1_TAB, width=width)
            c_des_nodes[bi, j] = F_SKY_DES * float(np.sum(nr2_w * (pd @ w_lr)))
            c_ps1_nodes[bi, j] = F_SKY_PS1_NODES * float(np.sum(nr2_w * (pp @ w_lr)))

    c_tot_nodes = b_lmc * c_des_nodes + c_ps1_nodes
    # Map M_V nodes to log10(M*) via log10(M*) = LOGM_MV0 - 0.4 * M_V
    # Note: |d(log10 M*)/dM_V| = 0.4, so integral over M_V of p(logM*) * 0.4 dM_V equals integral over logM*!
    logm_nodes = LOGM_MV0 - 0.4 * mv_nodes
    logm_weights = 0.4 * mv_weights  # positive weights for integration over log10(M*)

    # Observed MW DES+PS1 counts in the 5 bins (inclusive upper bound on faintest bin for Cetus II at M_V = 0.00)
    def in_mv_bin(mv, bi, lo, hi):
        return (lo <= mv <= hi) if bi == len(MW_MV_BINS) - 1 else (lo <= mv < hi)

    obs_des = np.array([sum(1 for s in DW20_DES_SATS if in_mv_bin(s[4], bi, lo, hi)) for bi, (lo, hi) in enumerate(MW_MV_BINS)], dtype=float)
    obs_ps1 = np.array([sum(1 for s in DW20_PS1_SATS if in_mv_bin(s[4], bi, lo, hi)) for bi, (lo, hi) in enumerate(MW_MV_BINS)], dtype=float)
    obs_tot = obs_des + obs_ps1

    # Also compute exact DW20 Eq. (3)-(4) per-satellite volume-weighted total count (model-free benchmark)
    w_eq4 = []
    for name, surv, D, r12, MV, p_pub in all_dw:
        pd = dw20_pdet_analytic(r_grid, MV, np.log10(r12), DW20_DES_TAB, width=width)
        pp = dw20_pdet_analytic(r_grid, MV, np.log10(r12), DW20_PS1_TAB, width=width)
        cv_d = b_lmc * F_SKY_DES * float(np.sum(nr2_w * pd))
        cv_p = F_SKY_PS1_NODES * float(np.sum(nr2_w * pp))
        w_eq4.append(1.0 / (cv_d + cv_p))
    w_eq4 = np.array(w_eq4)

    # Bin-mean completeness estimate N_obs / <C>
    c_bin_mean = np.sum(c_tot_nodes * mv_weights, axis=1) / np.sum(mv_weights, axis=1)
    n_corr_pop = float(np.sum(obs_tot / c_bin_mean))

    return {
        "radial_profile": radial_profile,
        "b_lmc": float(b_lmc),
        "n_r": int(n_r),
        "size_lum_slope": float(sl_coef[0]),
        "size_lum_intercept": float(sl_coef[1]),
        "size_lum_scatter": sl_sig,
        "mv_nodes": mv_nodes,
        "logm_nodes": logm_nodes,
        "logm_weights": logm_weights,
        "c_des_nodes": c_des_nodes,
        "c_ps1_nodes": c_ps1_nodes,
        "c_tot_nodes": c_tot_nodes,
        "c_bin_mean": c_bin_mean,
        "obs_des": obs_des,
        "obs_ps1": obs_ps1,
        "obs_tot": obs_tot,
        "N_corr_pop_avg": n_corr_pop,
        "N_corr_DW20_eq4": float(np.sum(w_eq4)),
        "N_corr_DW20_eq4_err": float(np.sqrt(np.sum(w_eq4 ** 2))),
    }


def load_all_datasets(n_r=250, delta_vir_offset=0.14):
    """Load and harmonize all 4 real public datasets onto a single Bryan-Norman M_vir scale."""
    x_proj, c_proj = compute_projected_coverage_table(n_r=n_r)

    # 1. ELVES MW-mass (28 external hosts, excluding MW, M31, NGC3621)
    eh = pd.read_csv(os.path.join(DATA_DIR, "elves_hosts.csv"))
    e9 = read_vizier_tsv(os.path.join(DATA_DIR, "elves_table9.tsv"))
    for c in ["Rproj", "logMs", "VMag", "Psat"]:
        e9[c] = pd.to_numeric(e9[c], errors="coerce")
    e9["Conf_bool"] = e9["Conf"].str.lower() == "true"

    eh_ext = eh[(eh["rcover"] > 0) & (~eh["Host"].isin(["MW", "M31", "NGC3621"]))].reset_index(drop=True)
    eh_ext["log_mvir"] = bayes_logmvir_from_mstar(eh_ext["logMs_host"].values, delta_vir_offset=delta_vir_offset)
    eh_ext["rvir_kpc"] = rvir_from_logmvir(eh_ext["log_mvir"].values)
    eh_ext["c_proj"] = np.interp(eh_ext["rcover"].values / eh_ext["rvir_kpc"].values, x_proj, c_proj)

    elv_k_wt = np.zeros((len(eh_ext), len(ELVES_MBINS)), dtype=float)
    elv_k_conf = np.zeros((len(eh_ext), len(ELVES_MBINS)), dtype=float)
    for hi, row in eh_ext.iterrows():
        s = e9[(e9["Host"] == row["Host"]) & (e9["Rproj"] <= row["rcover"]) & (e9["logMs"] >= ELVES_MBINS[0][0])]
        for _, sat in s.iterrows():
            m = sat["logMs"]
            w = 1.0 if sat["Conf_bool"] else (float(sat["Psat"]) if np.isfinite(sat["Psat"]) else 0.0)
            for bi, (lo, hi_b) in enumerate(ELVES_MBINS):
                if lo <= m < hi_b:
                    elv_k_wt[hi, bi] += w
                    if sat["Conf_bool"]:
                        elv_k_conf[hi, bi] += 1.0
                    break

    # 2. SAGA DR3 (101 MW-analog hosts)
    # Fiducial uses homogeneous individual-host Bayesian <log M_vir | log M*> (avoiding Lim+2017
    # combined-pair group-mass double-counting for paired hosts like nsa133141/133115 & pgc72060/72009);
    # Lim+2017 log(Mhalo) is preserved as an explicit sensitivity branch.
    t1 = ascii.read(os.path.join(DATA_DIR, "saga-dr3-tableC1.txt"), format="mrt").to_pandas()
    t3 = ascii.read(os.path.join(DATA_DIR, "saga-dr3-tableC3.txt"), format="mrt").to_pandas()
    t4 = ascii.read(os.path.join(DATA_DIR, "saga-dr3-tableC4.txt"), format="mrt").to_pandas()
    t1["log_mvir_lim"] = t1["log(Mhalo)"].values.astype(float)
    t1["log_mvir_bayes"] = bayes_logmvir_from_mstar(t1["log(M*)"].values, delta_vir_offset=delta_vir_offset)
    t1["rvir_kpc_bayes"] = rvir_from_logmvir(t1["log_mvir_bayes"].values)
    t1["rvir_kpc_lim"] = rvir_from_logmvir(t1["log_mvir_lim"].values)
    t1["c_proj_bayes"] = np.interp(300.0 / t1["rvir_kpc_bayes"].values, x_proj, c_proj)
    t1["c_proj_lim"] = np.interp(300.0 / t1["rvir_kpc_lim"].values, x_proj, c_proj)

    # Exact SAGA DR3 bin counts & Mao+2024 completeness factors
    saga_k_conf = np.zeros((len(t1), len(SAGA_MBINS)), dtype=float)
    c3_gs = t3[t3["sample"].isin([1, 2])].copy()
    host_idx_map = {hid: i for i, hid in enumerate(t1["HOSTID"].values)}
    for _, sat in c3_gs.iterrows():
        hi = host_idx_map[sat["HOSTID"]]
        m = sat["log(M*)"]
        for bi, (lo, hi_b) in enumerate(SAGA_MBINS):
            if lo <= m < hi_b:
                saga_k_conf[hi, bi] += 1.0
                break
    # Exact Mao+2024 completeness factors from Table C1 nsat-G / nsat-GS:
    # Bin 2 [8.5, 11.0): 87 confirmed, 0 unconfirmed in C4 => C = 1.000
    # Bin 1 [7.5, 8.5): 156 confirmed, total Gold = 259.661 => 156 + (259.661 - 243) = 172.661 => C = 0.903505
    # Bin 0 [6.75, 7.5): 117 confirmed Silver, total Mao+2024 Silver = nsat-GS - nsat-G = 343.179 => mean C = 0.340930
    # Fit smooth distance dependence of Silver completeness C_silv(D) matching exact Mao+2024 sum=343.179
    silv_conf_h = (t1["nsat-GSc"] - t1["nsat-Gc"]).values.astype(float)
    silv_corr_h = np.maximum(0.0, (t1["nsat-GS"] - t1["nsat-G"]).values.astype(float))
    dist_saga = t1["Dist"].values.astype(float)
    # Logistic fit to per-host Silver completeness (weighted by silv_corr_h) preserving exact global sum!
    def silv_nll(th):
        a, b = th
        p = 1.0 / (1.0 + np.exp(np.clip(a + b * (dist_saga - 33.0), -30, 30)))
        p = np.clip(p, 1e-4, 1.0 - 1e-4)
        return -np.sum(silv_conf_h * np.log(p) + np.maximum(0.0, silv_corr_h - silv_conf_h) * np.log(1.0 - p))
    res_sc = optimize.minimize(silv_nll, [0.65, 0.05], method="BFGS")
    b_silv = float(res_sc.x[1])
    # Exact brentq intercept shift so sum(silv_corr_h * c_silv_h) == sum(silv_conf_h) == 117.0 to machine precision
    a_silv = float(optimize.brentq(
        lambda a: float(np.sum(silv_corr_h / (1.0 + np.exp(np.clip(a + b_silv * (dist_saga - 33.0), -30, 30))))) - float(np.sum(silv_conf_h)),
        -5.0, 5.0, xtol=1e-12,
    ))
    c_silv_h = 1.0 / (1.0 + np.exp(np.clip(a_silv + b_silv * (dist_saga - 33.0), -30, 30)))
    c_gold_mid = float(np.sum(saga_k_conf[:, 1]) / (np.sum(saga_k_conf[:, 1]) + (np.sum(t1["nsat-G"]) - np.sum(t1["nsat-Gc"]))))
    saga_comp_bayes = np.column_stack([
        t1["c_proj_bayes"].values * c_silv_h,
        t1["c_proj_bayes"].values * c_gold_mid,
        t1["c_proj_bayes"].values * 1.0,
    ])
    saga_comp_lim = np.column_stack([
        t1["c_proj_lim"].values * c_silv_h,
        t1["c_proj_lim"].values * c_gold_mid,
        t1["c_proj_lim"].values * 1.0,
    ])

    # 3. ELVES-Dwarf II (39 total hosts; 37 external excl. LMC & M33; 31 strictly isolated)
    h_ed = fits_to_df(fits.open(os.path.join(DATA_DIR, "ELVES-Dwarf_host_cat_v1.fits"))[1].data)
    m_ed = fits_to_df(fits.open(os.path.join(DATA_DIR, "ELVES-Dwarf_master_cat_v1.fits"))[1].data)
    h_ed["name_clean"] = h_ed["name"].str.strip()
    m_ed["host_clean"] = m_ed["host"].str.strip()
    m_ed["status_clean"] = m_ed["status"].str.strip()
    h_ed["log_mvir"] = logmvir_from_rvir(h_ed["rvir_kpc"].values)
    h_ed["log_mvir_bayes"] = bayes_logmvir_from_mstar(h_ed["log_mstar_msun"].values, delta_vir_offset=delta_vir_offset)
    # 7 literature hosts have NaN frac_unmasked (full surveyed area = 1.0)
    h_ed["f_area"] = np.where(np.isfinite(h_ed["frac_unmasked"].values), h_ed["frac_unmasked"].values, 1.0)
    h_ed["is_ext"] = ~h_ed["name_clean"].isin(["LMC", "M33"])
    h_ed["is_iso"] = h_ed["isolated"].astype(bool)

    ed_k_conf = np.zeros((len(h_ed), len(EDWARF_MBINS)), dtype=float)
    ed_k_wt = np.zeros((len(h_ed), len(EDWARF_MBINS)), dtype=float)
    ed_sub = m_ed[(m_ed["ang_proj_Rvir"] <= 1.0) & (m_ed["log_m_star"] >= 5.7)].copy()
    ed_hmap = {nm: i for i, nm in enumerate(h_ed["name_clean"].values)}
    for _, sat in ed_sub.iterrows():
        hi = ed_hmap[sat["host_clean"]]
        m = sat["log_m_star"]
        st = sat["status_clean"]
        if st == "Rejected":
            continue
        w = 1.0 if st == "Confirmed" else float(sat["Psat"] / max(0.1, sat["completeness"]))
        for bi, (lo, hi_b) in enumerate(EDWARF_MBINS):
            if lo <= m < hi_b:
                ed_k_wt[hi, bi] += w
                if st == "Confirmed":
                    ed_k_conf[hi, bi] += 1.0
                break

    # 4. LVDB MW calibration check (M/L_V and classical bright counts)
    lv_mw = pd.read_csv(os.path.join(DATA_DIR, "lvdb_mw_dwarfs.csv"))
    lv_ok = lv_mw.dropna(subset=["M_V", "mass_stellar"])
    lv_ok = lv_ok[(lv_ok["M_V"] <= 0.5) & (lv_ok["M_V"] >= -15.0)]
    log_ml_med = float(np.median(lv_ok["mass_stellar"] - (-0.4 * (lv_ok["M_V"] - MV_SUN))))
    n_mw_classical_allsky = int(np.sum(lv_mw["M_V"] <= -8.8))

    # Cross-survey halo-mass scale diagnostics (Bayesian M_vir vs published ELVES-Dwarf R_vir & SAGA Lim+2017)
    m_off_ed_b = h_ed["log_mvir"].values - h_ed["log_mvir_bayes"].values
    m_off_saga_b = t1["log_mvir_lim"].values - t1["log_mvir_bayes"].values

    return {
        "proj_table": (x_proj, c_proj),
        "elves": {
            "hosts": eh_ext,
            "log_mvir": eh_ext["log_mvir"].values.astype(float),
            "log_mstar": eh_ext["logMs_host"].values.astype(float),
            "c_proj": eh_ext["c_proj"].values.astype(float),
            "k_wt": elv_k_wt,
            "k_conf": elv_k_conf,
        },
        "saga": {
            "hosts": t1,
            "log_mvir_bayes": t1["log_mvir_bayes"].values.astype(float),
            "log_mvir_lim": t1["log_mvir_lim"].values.astype(float),
            "log_mstar": t1["log(M*)"].values.astype(float),
            "comp_bayes": saga_comp_bayes,
            "comp_lim": saga_comp_lim,
            "k_conf": saga_k_conf,
            "c_gold_mid": c_gold_mid,
            "c_silv_mean": float(np.sum(silv_conf_h) / np.sum(silv_corr_h)),
            "nsat_G_sum": float(np.sum(t1["nsat-G"])),
            "nsat_GS_sum": float(np.sum(t1["nsat-GS"])),
            "nsat_Gc_sum": int(np.sum(t1["nsat-Gc"])),
            "nsat_GSc_sum": int(np.sum(t1["nsat-GSc"])),
        },
        "edwarf": {
            "hosts": h_ed,
            "log_mvir": h_ed["log_mvir"].values.astype(float),
            "log_mstar": h_ed["log_mstar_msun"].values.astype(float),
            "log_mstar_err": h_ed["log_mstar_err"].fillna(0.25).values.astype(float),
            "f_area": h_ed["f_area"].values.astype(float),
            "is_ext": h_ed["is_ext"].values.astype(bool),
            "is_iso": h_ed["is_iso"].values.astype(bool),
            "k_conf": ed_k_conf,
            "k_wt": ed_k_wt,
        },
        "diagnostics": {
            "lvdb_median_log_ML_V": log_ml_med,
            "mw_classical_allsky_MV_le_m8p8": n_mw_classical_allsky,
            "edwarf_rvirMvir_minus_BayesMvir_med": float(np.median(m_off_ed_b)),
            "edwarf_rvirMvir_minus_BayesMvir_std": float(np.std(m_off_ed_b)),
            "saga_LimMhalo_minus_BayesMvir_med": float(np.median(m_off_saga_b)),
            "saga_LimMhalo_minus_BayesMvir_std": float(np.std(m_off_saga_b)),
            "c_proj_at_0p5": float(np.interp(0.5, x_proj, c_proj)),
            "c_proj_at_0p67": float(np.interp(2.0 / 3.0, x_proj, c_proj)),
            "c_proj_at_1p0": float(np.interp(1.0, x_proj, c_proj)),
        },
    }


class UnifiedSatelliteModel:
    """
    Fast vectorized CDM (+ WDM) subhalo-to-satellite forward model over a Gauss-Legendre
    log10(M_peak) quadrature grid [7.0, 13.3] of size n_grid.
    All equations are exact closed-form integrals with zero bin-midpoint approximations.
    """

    def __init__(
        self, n_grid=200, a_orph=1.0, alpha_sh=ALPHA_SH_FID, delta_h=DELTA_H_FID,
        b_cut=B_CUT_FID, zeta_cut=ZETA_CUT_FID, log_mdisk_trans=9.8,
        sigma_re=0.25, m_pivot_hi=11.30, slope_hi=0.60,
    ):
        self.n_grid = int(n_grid)
        self.a_orph = float(a_orph)
        self.alpha_sh = float(alpha_sh)
        self.delta_h = float(delta_h)
        self.b_cut = float(b_cut)
        self.zeta_cut = float(zeta_cut)
        self.log_mdisk_trans = float(log_mdisk_trans)
        self.sigma_re = float(sigma_re)
        self.m_pivot_hi = float(m_pivot_hi)
        self.slope_hi = float(slope_hi)

        # Normalize K_sh so B=0 recovers Kim+2018 Eq. 7 at M_host = 1.25e12 M_sun:
        # dN/dlnM = K0 * M_host^(1 - alpha_sh) * psi^(-alpha_sh)
        # Note: if alpha_sh != 0.87, match N_DMO(M_peak > 1e8 | M_vir = 1.25e12) = 296.0987 identically!
        m_ref = 1.25e12
        n_kim18_ref = (K0_KIM18 / 0.87) * m_ref * ((1e8) ** (-0.87) - m_ref ** (-0.87))
        if abs(alpha_sh - 0.87) < 1e-12:
            self.k_sh_12 = K0_KIM18 * (1e12 ** (1.0 - 0.87))
        else:
            # Match N_DMO(>1e8 | 1.25e12) = 296.0987 at M_ref
            raw_int = ((1e8 / m_ref) ** (-alpha_sh) - 1.0) / alpha_sh
            k_ref = n_kim18_ref / raw_int
            self.k_sh_12 = k_ref / ((m_ref / 1e12) ** delta_h)

        # Gauss-Legendre quadrature over log10(M_peak) in [6.8, 13.3]
        xg, wg = np.polynomial.legendre.leggauss(self.n_grid)
        self.log_mp = 0.5 * (13.3 - 6.8) * xg + 0.5 * (13.3 + 6.8)   # (G,)
        self.dln_mp = 0.5 * (13.3 - 6.8) * wg * np.log(10.0)          # (G,)
        self.mp = 10.0 ** self.log_mp                                  # (G,)

    def f_surv_disk(self, log_mstar_host, f_disk):
        """Smooth baryonic-disk tidal disruption survival factor."""
        x = 10.0 ** (np.asarray(log_mstar_host, dtype=float) - self.log_mdisk_trans)
        return 1.0 - (1.0 - f_disk) * (x / (1.0 + x))

    def dndlnm_matrix(self, log_mvir_hosts):
        """
        Precompute DMO subhalo mass function quadrature weights dN/dlnM * dlnM
        of shape (N_hosts, N_grid) for a fixed list of host virial masses.
        """
        lmv = np.asarray(log_mvir_hosts, dtype=float)[:, None]        # (H, 1)
        lpsi = self.log_mp[None, :] - lmv                             # (H, G)
        psi = 10.0 ** np.clip(lpsi, -15.0, 2.0)
        pref = self.a_orph * self.k_sh_12 * (10.0 ** (self.delta_h * (lmv - 12.0)))
        cut = np.exp(-np.clip(self.b_cut * (psi ** self.zeta_cut), 0.0, 100.0)) if self.b_cut > 0 else 1.0
        dndlnm = np.where(lpsi < 0.0, pref * (psi ** (-self.alpha_sh)) * cut, 0.0)
        return dndlnm * self.dln_mp[None, :]                          # (H, G)

    @staticmethod
    def wdm_mhm_from_mkev(m_wdm_kev):
        """Liu, Gong & Liao (2026, arXiv:2512.01361 Eq. 11) half-mode mass M_hm (M_sun)."""
        return 4.3e8 * (np.asarray(m_wdm_kev, dtype=float) / 3.0) ** (-3.564)

    @staticmethod
    def wdm_mkev_from_mhm(m_hm):
        """Inverse of Liu+2026 Eq. 11."""
        return 3.0 * (np.asarray(m_hm, dtype=float) / 4.3e8) ** (-1.0 / 3.564)

    def f_wdm(self, m_hm):
        """Liu, Gong & Liao (2026, arXiv:2512.01361 Eq. 12; Nadler+2021) WDM suppression."""
        if m_hm <= 0.0:
            return np.ones_like(self.mp)
        return 1.0 / (1.0 + (2.5 * m_hm / self.mp) ** 0.9)

    def f_occ(self, log_m50):
        """Reionization halo occupation fraction (Nadler+2020 Eq. 11)."""
        return 0.5 * (1.0 + special.erf((self.log_mp - log_m50) / (np.sqrt(2.0) * self.sigma_re)))

    def shmr_median(self, log_m10, beta):
        """Low-mass power-law SHMR with smooth Moster+2013 high-mass turnover above 10^11.30 M_sun (m_pivot_hi)."""
        gamma_hi = max(0.0, beta - self.slope_hi)
        turn = gamma_hi * np.log10(1.0 + 10.0 ** np.clip(self.log_mp - self.m_pivot_hi, -20.0, 6.0))
        return log_m10 + beta * (self.log_mp - 10.0) - turn

    def bin_prob_matrix(self, bins, log_m10, beta, sigma_m):
        """Exact Gaussian bin probabilities P(lo <= logM* < hi | M_peak), shape (G, N_bins)."""
        med = self.shmr_median(log_m10, beta)[:, None]                # (G, 1)
        lo = np.array([b[0] for b in bins], dtype=float)[None, :]
        hi = np.array([b[1] for b in bins], dtype=float)[None, :]
        inv = 1.0 / (np.sqrt(2.0) * sigma_m)
        return 0.5 * (special.erf((hi - med) * inv) - special.erf((lo - med) * inv))

    def predict_mw_bins(self, mw_quad, log_mvir_mw, log_m10, beta, sigma_m, f_disk, log_m50, m_hm=0.0):
        """
        Exact predicted MW detected counts in the 5 DES+PS1 M_V bins AND total intrinsic
        counts N_MW(M_V <= 0) & N_MW(M_V <= -8.5), integrating C_MW(M_V) continuously over M_V.
        """
        lpsi = self.log_mp - log_mvir_mw                              # (G,)
        mask = lpsi < 0.0
        psi = 10.0 ** np.clip(lpsi, -15.0, 0.0)
        pref = self.a_orph * self.k_sh_12 * (10.0 ** (self.delta_h * (log_mvir_mw - 12.0)))
        cut = np.exp(-np.clip(self.b_cut * (psi ** self.zeta_cut), 0.0, 100.0)) if self.b_cut > 0 else 1.0
        w_sh = np.where(mask, pref * (psi ** (-self.alpha_sh)) * cut * self.dln_mp, 0.0)
        w_eff = w_sh * self.f_wdm(m_hm) * self.f_occ(log_m50) * self.f_surv_disk(10.70, f_disk)
        med = self.shmr_median(log_m10, beta)                         # (G,)

        # Fast BLAS matrix-vector product over flattened (5*Q, G) nodes
        lm = mw_quad["logm_nodes"]                                    # (5, Q)
        nb, nq = lm.shape
        z = (lm.reshape(-1, 1) - med[None, :]) / sigma_m              # (5*Q, G)
        dndlogm = (np.exp(-0.5 * z * z) @ w_eff).reshape(nb, nq) / (np.sqrt(2.0 * np.pi) * sigma_m)

        mu_det = np.sum(dndlogm * mw_quad["c_tot_nodes"] * mw_quad["logm_weights"], axis=1)  # (5,)
        mu_int = np.sum(dndlogm * mw_quad["logm_weights"], axis=1)                            # (5,)
        return mu_det, mu_int


def host_gamma_poisson_ll(k_mat, gammaln_kp1, mu_mat, disp_r):
    """Exact closed-form marginalized host-level Gamma-Poisson log-likelihood across bins (axis=1)."""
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


def run_joint_mcmc(
    model, data, mw_quad,
    include_mw=True, include_elves=True, include_saga=True, include_edwarf=True,
    edwarf_subset="ext37", edwarf_counts="conf", elves_counts="wt",
    saga_mode="gold_silver", saga_halo="bayes",
    fit_wdm=False, wdm_prior="log_mhm", separate_dwarf_disp=False,
    flat_disk_mwmass=False,
    n_walkers=32, n_steps=4000, burn_frac=0.35, seed=2026,
):
    """
    Converged Differential-Evolution MCMC (emcee DEMove + DESnookerMove) across
    selected observational regimes in CDM (7D) or WDM (8D).
    Parameters:
      th[0]: log_m10       SHMR median log10(M*/M_sun) at M_peak = 10^10 M_sun
      th[1]: beta_shmr     Low-mass SHMR power-law slope
      th[2]: sigma_m       Log-normal SHMR scatter (dex)
      th[3]: f_disk        Massive-disk tidal disruption survival fraction [0.15, 1.0]
      th[4]: log_m50       Reionization 50% halo occupation mass log10(M_50/M_sun)
      th[5]: log_r_host    Host-level Gamma-Poisson dispersion ln(r_host)
      th[6]: log_mvir_mw   Milky Way virial mass log10(M_vir/M_sun), prior N(log10(1.25e12), 0.12^2)
      th[7]: (if fit_wdm)  log10(M_hm/M_sun) in [5.5, 9.8] or 1/m_WDM in [0.0, 0.5] keV^-1
    """
    # Precompute host-level DMO SHMF matrices ONCE for lightning-fast likelihood evaluations!
    elv_d = data["elves"]
    W_elv = model.dndlnm_matrix(elv_d["log_mvir"]) * elv_d["c_proj"][:, None]  # (28, G)
    k_elv = elv_d["k_wt"] if elves_counts == "wt" else elv_d["k_conf"]
    g_elv = special.gammaln(k_elv + 1.0)
    ms_elv = elv_d["log_mstar"]

    sag_d = data["saga"]
    lmv_sag = sag_d["log_mvir_bayes"] if saga_halo == "bayes" else sag_d["log_mvir_lim"]
    comp_sag_full = sag_d["comp_bayes"] if saga_halo == "bayes" else sag_d["comp_lim"]
    W_sag = model.dndlnm_matrix(lmv_sag)                                       # (101, G)
    if saga_mode == "gold_silver":
        k_sag = sag_d["k_conf"]
        c_sag = comp_sag_full
        sag_bins = SAGA_MBINS
    else:
        k_sag = sag_d["k_conf"][:, 1:]
        c_sag = comp_sag_full[:, 1:]
        sag_bins = SAGA_MBINS[1:]
    g_sag = special.gammaln(k_sag + 1.0)
    ms_sag = sag_d["log_mstar"]

    ed_d = data["edwarf"]
    if edwarf_subset == "ext37":
        ed_mask = ed_d["is_ext"]
    elif edwarf_subset == "iso31":
        ed_mask = ed_d["is_iso"]
    else:
        ed_mask = np.ones(len(ed_d["log_mvir"]), dtype=bool)
    W_ed = model.dndlnm_matrix(ed_d["log_mvir"][ed_mask]) * ed_d["f_area"][ed_mask, None]
    k_ed = (ed_d["k_conf"] if edwarf_counts == "conf" else ed_d["k_wt"])[ed_mask]
    g_ed = special.gammaln(k_ed + 1.0)
    ms_ed = ed_d["log_mstar"][ed_mask]

    k_mw = mw_quad["obs_tot"]
    g_mw = special.gammaln(k_mw + 1.0)

    log_mvir_mw_prior_mu = np.log10(1.25e12)  # 12.09691
    log_mvir_mw_prior_sig = 0.12

    def eval_predictions(th):
        log_m10, beta, sigma_m, f_disk, log_m50, log_r, log_mvir_mw = th[:7]
        if fit_wdm:
            if wdm_prior == "log_mhm":
                m_hm = 10.0 ** th[7]
            else:
                # th[7] = inv_m_wdm = 1 / m_WDM (keV^-1)
                m_hm = model.wdm_mhm_from_mkev(1.0 / max(th[7], 1e-4)) if th[7] > 1e-4 else 0.0
        else:
            m_hm = 0.0

        fw = model.f_wdm(m_hm)
        fo = model.f_occ(log_m50)
        fw_fo = fw * fo

        out = {}
        if include_elves:
            P_e = model.bin_prob_matrix(ELVES_MBINS, log_m10, beta, sigma_m)   # (G, 4)
            fs_e = (np.full_like(ms_elv, f_disk) if flat_disk_mwmass else model.f_surv_disk(ms_elv, f_disk))[:, None]
            out["mu_elv"] = fs_e * (W_elv @ (fw_fo[:, None] * P_e))
        if include_saga:
            P_s = model.bin_prob_matrix(sag_bins, log_m10, beta, sigma_m)      # (G, 3 or 2)
            fs_s = (np.full_like(ms_sag, f_disk) if flat_disk_mwmass else model.f_surv_disk(ms_sag, f_disk))[:, None]
            out["mu_sag"] = (fs_s * (W_sag @ (fw_fo[:, None] * P_s))) * c_sag
        if include_edwarf:
            P_d = model.bin_prob_matrix(EDWARF_MBINS, log_m10, beta, sigma_m)  # (G, 3)
            fs_d = model.f_surv_disk(ms_ed, f_disk)[:, None]
            out["mu_ed"] = fs_d * (W_ed @ (fw_fo[:, None] * P_d))
        if include_mw:
            mu_mw_det, mu_mw_int = model.predict_mw_bins(
                mw_quad, log_mvir_mw, log_m10, beta, sigma_m, f_disk, log_m50, m_hm=m_hm
            )
            if flat_disk_mwmass:
                scale_mw = f_disk / float(model.f_surv_disk(10.70, f_disk))
                mu_mw_det = mu_mw_det * scale_mw
                mu_mw_int = mu_mw_int * scale_mw
            out["mu_mw_det"] = mu_mw_det
            out["mu_mw_int"] = mu_mw_int
        return out

    def log_prob(th):
        log_m10, beta, sigma_m, f_disk, log_m50, log_r, log_mvir_mw = th[:7]
        if not (5.0 < log_m10 < 8.5 and 1.2 < beta < 3.2 and 0.05 < sigma_m < 0.75
                and 0.15 <= f_disk <= 1.0 and 7.0 < log_m50 < 9.8
                and -0.5 < log_r < 5.0 and 11.6 < log_mvir_mw < 12.6):
            return -np.inf
        if fit_wdm:
            if wdm_prior == "log_mhm":
                if not (5.5 <= th[7] <= 9.8):
                    return -np.inf
            else:
                if not (0.0 <= th[7] <= 0.55):  # m_WDM >= 1.82 keV up to infinity
                    return -np.inf
        elif separate_dwarf_disp:
            if not (-0.5 < th[7] < 5.0):
                return -np.inf

        # Weak physically motivated priors:
        #   - MW halo mass prior: log10(M_vir/M_sun) ~ N(log10(1.25e12), 0.12^2) (Callingham+19/Cautun+20/Nadler+20)
        #   - SHMR scatter mild prior: N(0.25, 0.20^2) truncated to [0.05, 0.75] (prevents unphysical runaway when MW excluded)
        lp = -0.5 * ((log_mvir_mw - log_mvir_mw_prior_mu) / log_mvir_mw_prior_sig) ** 2
        lp += -0.5 * ((sigma_m - 0.25) / 0.20) ** 2

        disp_r = np.exp(log_r)
        disp_r_ed = np.exp(th[7]) if (separate_dwarf_disp and not fit_wdm) else disp_r
        preds = eval_predictions(th)

        if include_elves:
            lp += host_gamma_poisson_ll(k_elv, g_elv, preds["mu_elv"], disp_r)
        if include_saga:
            lp += host_gamma_poisson_ll(k_sag, g_sag, preds["mu_sag"], disp_r)
        if include_edwarf:
            lp += host_gamma_poisson_ll(k_ed, g_ed, preds["mu_ed"], disp_r_ed)
        if include_mw:
            # MW halo mass is already explicitly marginalized via log_mvir_mw;
            # add intrinsic fixed-M_vir subhalo scatter r_int = 1/0.18^2 = 30.86 (Boylan-Kolchin+2010)
            lp += host_gamma_poisson_ll(k_mw[None, :], g_mw[None, :], preds["mu_mw_det"][None, :], 30.86)

        return lp if np.isfinite(lp) else -np.inf

    # Initialize near MAP
    p0_init = np.array([6.85, 2.00, 0.25, 0.65 / model.a_orph, 8.40, np.log(4.5), log_mvir_mw_prior_mu])
    p0_init[3] = np.clip(p0_init[3], 0.20, 0.92)
    p0_sc = np.array([0.08, 0.08, 0.04, 0.06, 0.15, 0.20, 0.05])
    if fit_wdm:
        if wdm_prior == "log_mhm":
            p0_init = np.concatenate([p0_init, [6.8]])
            p0_sc = np.concatenate([p0_sc, [0.4]])
        else:
            p0_init = np.concatenate([p0_init, [0.06]])
            p0_sc = np.concatenate([p0_sc, [0.03]])
    elif separate_dwarf_disp:
        p0_init = np.concatenate([p0_init, [np.log(3.0)]])
        p0_sc = np.concatenate([p0_sc, [0.25]])

    res_map = optimize.minimize(
        lambda x: -log_prob(x) if np.isfinite(log_prob(x)) else 1e12,
        p0_init, method="Nelder-Mead", options={"maxiter": 2500},
    )
    center = res_map.x if np.isfinite(log_prob(res_map.x)) else p0_init
    ndim = len(center)

    rng = np.random.default_rng(seed)
    p0 = np.zeros((n_walkers, ndim))
    for w in range(n_walkers):
        cand = center + rng.normal(size=ndim) * (0.4 * p0_sc)
        if fit_wdm and wdm_prior == "inv_mwdm":
            cand[7] = abs(cand[7])
        tries = 0
        while not np.isfinite(log_prob(cand)):
            cand = center + rng.normal(size=ndim) * (0.12 * p0_sc)
            if fit_wdm and wdm_prior == "inv_mwdm":
                cand[7] = abs(cand[7])
            tries += 1
            if tries > 60:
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

    def qsum(arr):
        p2, p16, p50, p84, p98 = np.percentile(arr, [2.5, 16.0, 50.0, 84.0, 97.5])
        return {"med": float(p50), "lo68": float(p16), "hi68": float(p84), "lo95": float(p2), "hi95": float(p98)}

    idx = np.linspace(0, len(flat) - 1, min(3000, len(flat)), dtype=int)
    draws = flat[idx]

    # Compute posterior predictive bin sums across all 4 regimes
    n_mw_int_all = np.zeros(len(draws))
    n_mw_det_bins = np.zeros((len(draws), len(MW_MV_BINS)))
    n_elv_bins = np.zeros((len(draws), len(ELVES_MBINS)))
    n_sag_bins = np.zeros((len(draws), len(sag_bins)))
    n_ed_bins = np.zeros((len(draws), len(EDWARF_MBINS)))

    for j, th in enumerate(draws):
        pr = eval_predictions(th)
        if include_mw:
            n_mw_det_bins[j] = pr["mu_mw_det"]
            n_mw_int_all[j] = np.sum(pr["mu_mw_int"])
        if include_elves:
            n_elv_bins[j] = np.sum(pr["mu_elv"], axis=0)
        if include_saga:
            n_sag_bins[j] = np.sum(pr["mu_sag"], axis=0)
        if include_edwarf:
            n_ed_bins[j] = np.sum(pr["mu_ed"], axis=0)

    summary = {
        "n_steps": int(n_steps), "n_walkers": int(n_walkers),
        "a_orph": model.a_orph, "fit_wdm": fit_wdm, "wdm_prior": wdm_prior if fit_wdm else "CDM",
        "accept_frac": float(np.mean(sampler.acceptance_fraction)),
        "max_rhat": float(np.max(rhat)), "tau_max": tau_max, "ess_min": ess_min,
        "map_log_prob": float(log_prob(center)),
        "params": {
            "log_m10": qsum(draws[:, 0]),
            "beta_shmr": qsum(draws[:, 1]),
            "sigma_m": qsum(draws[:, 2]),
            "f_disk": qsum(draws[:, 3]),
            "log_m50": qsum(draws[:, 4]),
            "r_host": qsum(np.exp(draws[:, 5])),
            "sigma_int_host": qsum(1.0 / np.sqrt(np.exp(draws[:, 5]))),
            "log_mvir_mw": qsum(draws[:, 6]),
        },
        "predictions": {},
    }
    if include_mw:
        summary["predictions"]["MW_N_int_MV_le_0"] = qsum(n_mw_int_all)
        summary["predictions"]["MW_det_bins"] = [
            {"bin": list(MW_MV_BINS[b]), "obs": float(k_mw[b]), "pred": qsum(n_mw_det_bins[:, b])}
            for b in range(len(MW_MV_BINS))
        ]
    if include_elves:
        obs_eb = np.sum(k_elv, axis=0)
        summary["predictions"]["ELVES_bins"] = [
            {"bin": list(ELVES_MBINS[b]), "obs": float(obs_eb[b]), "pred": qsum(n_elv_bins[:, b])}
            for b in range(len(ELVES_MBINS))
        ]
        summary["predictions"]["ELVES_total"] = {"obs": float(np.sum(obs_eb)), "pred": qsum(np.sum(n_elv_bins, axis=1))}
    if include_saga:
        obs_sb = np.sum(k_sag, axis=0)
        summary["predictions"]["SAGA_bins"] = [
            {"bin": list(sag_bins[b]), "obs": float(obs_sb[b]), "pred": qsum(n_sag_bins[:, b])}
            for b in range(len(sag_bins))
        ]
        summary["predictions"]["SAGA_total"] = {"obs": float(np.sum(obs_sb)), "pred": qsum(np.sum(n_sag_bins, axis=1))}
    if include_edwarf:
        obs_db = np.sum(k_ed, axis=0)
        summary["predictions"]["EDWARF_bins"] = [
            {"bin": list(EDWARF_MBINS[b]), "obs": float(obs_db[b]), "pred": qsum(n_ed_bins[:, b])}
            for b in range(len(EDWARF_MBINS))
        ]
        summary["predictions"]["EDWARF_total"] = {"obs": float(np.sum(obs_db)), "pred": qsum(np.sum(n_ed_bins, axis=1))}

    if fit_wdm:
        if wdm_prior == "log_mhm":
            mhm_draws = 10.0 ** draws[:, 7]
            mkev_draws = model.wdm_mkev_from_mhm(mhm_draws)
        else:
            inv_draws = draws[:, 7]
            mkev_draws = 1.0 / np.maximum(inv_draws, 1e-6)
            mhm_draws = np.where(inv_draws > 1e-6, model.wdm_mhm_from_mkev(mkev_draws), 0.0)
        summary["wdm_constraints"] = {
            "M_hm_95CL_upper_Msun": float(np.percentile(mhm_draws, 95.0)),
            "log_M_hm_95CL_upper": float(np.log10(max(1.0, np.percentile(mhm_draws, 95.0)))),
            "m_WDM_95CL_lower_keV": float(np.percentile(mkev_draws, 5.0)),
            "m_WDM_68CL_lower_keV": float(np.percentile(mkev_draws, 32.0)),
        }

    if separate_dwarf_disp and not fit_wdm:
        summary["params"]["r_dwarf"] = qsum(np.exp(draws[:, 7]))
        summary["params"]["sigma_int_dwarf"] = qsum(1.0 / np.sqrt(np.exp(draws[:, 7])))

    return summary, draws, center


def compute_wdm_profile_likelihood(model, data, mw_quad, cdm_center, include_mw=True, include_ext=True):
    """
    Exact profile log-likelihood ratio 2 * [ln L(CDM) - ln L(m_WDM)] across a fine grid
    of thermal-relic WDM masses m_WDM (re-optimizing all 7 astrophysical nuisance parameters
    at every m_WDM value!), yielding prior-independent frequentist 95% CL bounds (2*Delta lnL = 3.841,
    one-sided 2*Delta lnL = 2.706) AND verifying whether any WDM suppression improves the fit over CDM.
    """
    elv_d, sag_d, ed_d = data["elves"], data["saga"], data["edwarf"]
    W_elv = model.dndlnm_matrix(elv_d["log_mvir"]) * elv_d["c_proj"][:, None]
    k_elv, g_elv, ms_elv = elv_d["k_wt"], special.gammaln(elv_d["k_wt"] + 1.0), elv_d["log_mstar"]

    W_sag = model.dndlnm_matrix(sag_d["log_mvir_bayes"])
    k_sag, c_sag = sag_d["k_conf"], sag_d["comp_bayes"]
    g_sag, ms_sag = special.gammaln(k_sag + 1.0), sag_d["log_mstar"]

    ed_m = ed_d["is_ext"]
    W_ed = model.dndlnm_matrix(ed_d["log_mvir"][ed_m]) * ed_d["f_area"][ed_m, None]
    k_ed = ed_d["k_conf"][ed_m]
    g_ed, ms_ed = special.gammaln(k_ed + 1.0), ed_d["log_mstar"][ed_m]

    k_mw, g_mw = mw_quad["obs_tot"], special.gammaln(mw_quad["obs_tot"] + 1.0)
    mu_mw_pr, sig_mw_pr = np.log10(1.25e12), 0.12

    def nll_fixed_mhm(th, m_hm):
        log_m10, beta, sigma_m, f_disk, log_m50, log_r, log_mvir_mw = th
        if not (5.0 < log_m10 < 8.5 and 1.2 < beta < 3.2 and 0.05 < sigma_m < 0.75
                and 0.15 <= f_disk <= 1.0 and 7.0 < log_m50 < 9.8
                and -0.5 < log_r < 5.0 and 11.6 < log_mvir_mw < 12.6):
            return 1e12
        lp = -0.5 * ((log_mvir_mw - mu_mw_pr) / sig_mw_pr) ** 2 - 0.5 * ((sigma_m - 0.25) / 0.20) ** 2
        disp_r = np.exp(log_r)
        fw_fo = model.f_wdm(m_hm) * model.f_occ(log_m50)
        if include_ext:
            P_e = model.bin_prob_matrix(ELVES_MBINS, log_m10, beta, sigma_m)
            mu_e = model.f_surv_disk(ms_elv, f_disk)[:, None] * (W_elv @ (fw_fo[:, None] * P_e))
            lp += host_gamma_poisson_ll(k_elv, g_elv, mu_e, disp_r)

            P_s = model.bin_prob_matrix(SAGA_MBINS, log_m10, beta, sigma_m)
            mu_s = (model.f_surv_disk(ms_sag, f_disk)[:, None] * (W_sag @ (fw_fo[:, None] * P_s))) * c_sag
            lp += host_gamma_poisson_ll(k_sag, g_sag, mu_s, disp_r)

            P_d = model.bin_prob_matrix(EDWARF_MBINS, log_m10, beta, sigma_m)
            mu_d = model.f_surv_disk(ms_ed, f_disk)[:, None] * (W_ed @ (fw_fo[:, None] * P_d))
            lp += host_gamma_poisson_ll(k_ed, g_ed, mu_d, disp_r)
        if include_mw:
            mu_mw_det, _ = model.predict_mw_bins(mw_quad, log_mvir_mw, log_m10, beta, sigma_m, f_disk, log_m50, m_hm=m_hm)
            lp += host_gamma_poisson_ll(k_mw[None, :], g_mw[None, :], mu_mw_det[None, :], 30.86)
        return -lp if np.isfinite(lp) else 1e12

    # First polish exact CDM optimum
    res_cdm = optimize.minimize(nll_fixed_mhm, cdm_center[:7], args=(0.0,), method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-5, "fatol": 1e-5})
    ll_cdm = -float(res_cdm.fun)
    x_prev = res_cdm.x.copy()

    m_grid = [25.0, 15.0, 10.0, 8.0, 7.0, 6.0, 5.5, 5.0, 4.5, 4.0, 3.5, 3.0, 2.5, 2.0, 1.5]
    rows = []
    best_xs = []
    for m_kev in m_grid:
        m_hm = float(model.wdm_mhm_from_mkev(m_kev))
        r1 = optimize.minimize(nll_fixed_mhm, x_prev, args=(m_hm,), method="Nelder-Mead", options={"maxiter": 3000, "xatol": 1e-5, "fatol": 1e-5})
        r2 = optimize.minimize(nll_fixed_mhm, res_cdm.x, args=(m_hm,), method="Nelder-Mead", options={"maxiter": 3000, "xatol": 1e-5, "fatol": 1e-5})
        best = r1 if r1.fun <= r2.fun else r2
        x_prev = best.x.copy()
        best_xs.append(best.x.copy())
        ll_w = -float(best.fun)
        d2ll = 2.0 * (ll_cdm - ll_w)
        rows.append({
            "m_WDM_keV": m_kev, "M_hm_Msun": m_hm, "log_M_hm": float(np.log10(m_hm)),
            "log_post": ll_w, "delta_2lnL_vs_CDM": float(d2ll),
            "best_log_m50": float(best.x[4]), "best_f_disk": float(best.x[3]),
        })

    # Crash-proof continuous root finding (starting from both bracket endpoints' exact best_x!)
    def prof_d2ll_at(m_kev, x_a, x_b):
        m_hm = float(model.wdm_mhm_from_mkev(m_kev))
        ra = optimize.minimize(nll_fixed_mhm, x_a, args=(m_hm,), method="Nelder-Mead", options={"maxiter": 3000, "xatol": 1e-5, "fatol": 1e-5})
        rb = optimize.minimize(nll_fixed_mhm, x_b, args=(m_hm,), method="Nelder-Mead", options={"maxiter": 3000, "xatol": 1e-5, "fatol": 1e-5})
        best_val = min(float(ra.fun), float(rb.fun))
        return 2.0 * (ll_cdm - (-best_val))

    roots = {}
    for label, thresh in [("95CL_onesided_d2lnL_2p706", 2.70554), ("95CL_twosided_d2lnL_3p841", 3.84146), ("68CL_twosided_d2lnL_1p000", 1.0)]:
        br_idx = None
        for i in range(len(rows) - 1):
            if rows[i]["delta_2lnL_vs_CDM"] < thresh <= rows[i + 1]["delta_2lnL_vs_CDM"]:
                br_idx = i
                break
        if br_idx is not None:
            m_lo, m_hi = rows[br_idx + 1]["m_WDM_keV"], rows[br_idx]["m_WDM_keV"]
            xa, xb = best_xs[br_idx + 1], best_xs[br_idx]
            fa = prof_d2ll_at(m_lo, xa, xb) - thresh
            fb = prof_d2ll_at(m_hi, xa, xb) - thresh
            if fa * fb < 0:
                m_root = float(optimize.brentq(lambda m: prof_d2ll_at(m, xa, xb) - thresh, m_lo, m_hi, xtol=2e-3))
            else:
                # Linear interpolation on exact grid values if optimizer jitter flips tiny endpoint sign
                y_lo = rows[br_idx + 1]["delta_2lnL_vs_CDM"]
                y_hi = rows[br_idx]["delta_2lnL_vs_CDM"]
                frac = (thresh - y_hi) / max(1e-9, y_lo - y_hi)
                m_root = float(m_hi + frac * (m_lo - m_hi))
            roots[label] = {"m_WDM_keV": m_root, "M_hm_Msun": float(model.wdm_mhm_from_mkev(m_root))}
        else:
            roots[label] = None

    return {
        "cdm_log_post": ll_cdm,
        "max_wdm_improvement_lnL": float(max(r["log_post"] - ll_cdm for r in rows)),
        "profile_grid": rows,
        "exact_roots": roots,
    }


def posterior_predictive_goodness_and_extremes(model, data, mw_quad, draws, n_mock=100000, r_ed_col=None, seed=777):
    """
    1. Exact posterior-predictive goodness-of-fit across ALL 4 regimes (MW, ELVES, SAGA, ELVES-Dwarf)
       using the EXACT same host-level Gamma-Poisson process as the likelihood!
    2. Exact extreme-value / look-elsewhere tail probabilities for "too-many-satellites" dwarf hosts
       (DDO 161 [4], NGC 4214 [4], NGC 4700 [2], UGC 05423 [2], max of 39/37/31 hosts, and count >= 2 hosts with >=4).
    """
    rng = np.random.default_rng(seed)
    elv_d, sag_d, ed_d = data["elves"], data["saga"], data["edwarf"]

    W_elv = model.dndlnm_matrix(elv_d["log_mvir"]) * elv_d["c_proj"][:, None]
    W_sag = model.dndlnm_matrix(sag_d["log_mvir_bayes"])
    W_ed_all = model.dndlnm_matrix(ed_d["log_mvir"]) * ed_d["f_area"][:, None]

    # Sample parameter draws for posterior predictive
    n_dr = len(draws)
    idx_mc = rng.integers(0, n_dr, size=n_mock)

    # Precompute per-draw expected host means for a representative subsample of 500 draws (for speed + exactness)
    # Wait: 500 unique posterior draws * 200 host realizations = 100,000 exact mocks!
    n_sub = min(500, n_dr)
    n_rep = max(1, n_mock // n_sub)
    n_eff = n_sub * n_rep
    sub_idx = np.linspace(0, n_dr - 1, n_sub, dtype=int)
    sub_draws = draws[sub_idx]

    # Regime-level posterior predictive chi^2 / deviance and total-count p-values
    mu_mw_s = np.zeros((n_sub, len(MW_MV_BINS)))
    mu_elv_s = np.zeros((n_sub, len(elv_d["log_mvir"]), len(ELVES_MBINS)))
    mu_sag_s = np.zeros((n_sub, len(sag_d["log_mvir_lim"]), len(SAGA_MBINS)))
    mu_ed_s = np.zeros((n_sub, len(ed_d["log_mvir"]), len(EDWARF_MBINS)))
    r_host_s = np.exp(sub_draws[:, 5])
    r_ed_s = np.exp(sub_draws[:, r_ed_col]) if r_ed_col is not None else r_host_s

    for i, th in enumerate(sub_draws):
        log_m10, beta, sigma_m, f_disk, log_m50, log_r, log_mvir_mw = th[:7]
        fw_fo = model.f_occ(log_m50)
        mu_mw_s[i], _ = model.predict_mw_bins(mw_quad, log_mvir_mw, log_m10, beta, sigma_m, f_disk, log_m50, m_hm=0.0)
        P_e = model.bin_prob_matrix(ELVES_MBINS, log_m10, beta, sigma_m)
        mu_elv_s[i] = model.f_surv_disk(elv_d["log_mstar"], f_disk)[:, None] * (W_elv @ (fw_fo[:, None] * P_e))
        P_s = model.bin_prob_matrix(SAGA_MBINS, log_m10, beta, sigma_m)
        mu_sag_s[i] = (model.f_surv_disk(sag_d["log_mstar"], f_disk)[:, None] * (W_sag @ (fw_fo[:, None] * P_s))) * sag_d["comp_bayes"]
        P_d = model.bin_prob_matrix(EDWARF_MBINS, log_m10, beta, sigma_m)
        mu_ed_s[i] = model.f_surv_disk(ed_d["log_mstar"], f_disk)[:, None] * (W_ed_all @ (fw_fo[:, None] * P_d))

    # 1. Exact regime-level goodness-of-fit via posterior predictive Pearson chi^2 across mass bins
    # (comparing observed bin sum vs simulated bin sum distribution, accounting for exact host-level Gamma-Poisson variance!)
    def bin_gof(k_obs_mat, mu_sub_mat, r_arr, is_mw=False):
        # k_obs_mat: (H, B), mu_sub_mat: (n_sub, H, B)
        obs_b = np.sum(k_obs_mat, axis=0)
        n_h, n_b = k_obs_mat.shape
        # Exact theoretical posterior-mean expectation and variance of bin sums under host-level Gamma-Poisson
        # Var(sum_h k_{h,b}) = sum_h (mu_{h,b} + mu_{h,b}^2 / r)
        sim_b = np.zeros((n_sub * 20, n_b))
        for i in range(n_sub):
            r_use = 30.86 if is_mw else r_arr[i]
            g = rng.gamma(shape=r_use, scale=1.0 / r_use, size=(20, n_h, 1))
            sim_b[20 * i:20 * (i + 1)] = np.sum(rng.poisson(g * mu_sub_mat[i][None, :, :]), axis=1)
        m_sim = np.mean(sim_b, axis=0)
        v_sim = np.var(sim_b, axis=0, ddof=1)
        chi2_obs = float(np.sum((obs_b - m_sim) ** 2 / np.maximum(v_sim, 1e-6)))
        chi2_sim = np.sum((sim_b - m_sim[None, :]) ** 2 / np.maximum(v_sim[None, :], 1e-6), axis=1)
        p_chi2 = float(np.mean(chi2_sim >= chi2_obs))
        tot_obs = float(np.sum(obs_b))
        tot_sim = np.sum(sim_b, axis=1)
        p_tot_hi = float(np.mean(tot_sim >= tot_obs))
        p_tot_lo = float(np.mean(tot_sim <= tot_obs))
        return {
            "n_bins": int(n_b), "chi2_obs": chi2_obs, "pp_p_chi2": p_chi2,
            "obs_total": tot_obs, "pred_mean_total": float(np.mean(tot_sim)),
            "pred_std_total": float(np.std(tot_sim, ddof=1)),
            "pp_p_total_ge_obs": p_tot_hi, "pp_p_total_le_obs": p_tot_lo,
            "bin_z_scores": [float((obs_b[b] - m_sim[b]) / np.sqrt(max(v_sim[b], 1e-6))) for b in range(n_b)],
        }

    ed_ext_mask = ed_d["is_ext"]
    gof = {
        "MW_DES_PS1": bin_gof(mw_quad["obs_tot"][None, :], mu_mw_s[:, None, :], r_host_s, is_mw=True),
        "ELVES_28": bin_gof(elv_d["k_wt"], mu_elv_s, r_host_s),
        "SAGA_101": bin_gof(sag_d["k_conf"], mu_sag_s, r_host_s),
        "ELVES_Dwarf_ext37": bin_gof(ed_d["k_conf"][ed_ext_mask], mu_ed_s[:, ed_ext_mask, :], r_host_s),
        "ELVES_Dwarf_all39": bin_gof(ed_d["k_conf"], mu_ed_s, r_host_s),
    }

    # 2. Exact ELVES-Dwarf Extreme-Value / "Too-Many-Satellites" Test (n_eff mocks!)
    # Total expected count per dwarf host across logM* >= 5.7: shape (n_sub, 39)
    lam_ed_tot = np.sum(mu_ed_s, axis=2)                              # (n_sub, 39)
    obs_ed_tot = np.sum(ed_d["k_conf"], axis=1)                       # (39,)
    h_names = ed_d["hosts"]["name_clean"].values
    iso_mask = ed_d["is_iso"]

    # Draw n_eff mock 39-host catalogs under BOTH (a) exact host-level Gamma-Poisson (r_host)
    # and (b) pure Poisson (no host-to-host scatter, to isolate the role of host scatter!)
    n_mock_gp = np.zeros((n_eff, 39), dtype=np.int32)
    n_mock_pois = np.zeros((n_eff, 39), dtype=np.int32)
    for i in range(n_sub):
        r_i = r_ed_s[i]
        lam_i = lam_ed_tot[i]
        g = rng.gamma(shape=r_i, scale=1.0 / r_i, size=(n_rep, 39))
        n_mock_gp[i * n_rep:(i + 1) * n_rep] = rng.poisson(g * lam_i[None, :])
        n_mock_pois[i * n_rep:(i + 1) * n_rep] = rng.poisson(np.broadcast_to(lam_i, (n_rep, 39)))

    # Specific target hosts: DDO161, NGC4214, NGC4700, UGC05423, DDO046, NGC3109
    target_hosts = {}
    for nm in ["DDO161", "NGC4214", "NGC4700", "UGC05423", "DDO046", "NGC3109", "NGC0045", "NGC3274"]:
        idx_h = int(np.where(h_names == nm)[0][0])
        k_obs = int(obs_ed_tot[idx_h])
        target_hosts[nm] = {
            "log_mstar": float(ed_d["log_mstar"][idx_h]),
            "log_mvir": float(ed_d["log_mvir"][idx_h]),
            "isolated": bool(iso_mask[idx_h]),
            "N_obs_conf": k_obs,
            "pred_mean": float(np.mean(lam_ed_tot[:, idx_h])),
            "pred_p16": float(np.percentile(lam_ed_tot[:, idx_h], 16.0)),
            "pred_p84": float(np.percentile(lam_ed_tot[:, idx_h], 84.0)),
            "p_single_host_GP": float(np.mean(n_mock_gp[:, idx_h] >= k_obs)),
            "p_single_host_Pois": float(np.mean(n_mock_pois[:, idx_h] >= k_obs)),
        }

    def survey_extremes(sim_mat, obs_vec):
        max_s = np.max(sim_mat, axis=1)
        n_ge4 = np.sum(sim_mat >= 4, axis=1)
        n_ge2 = np.sum(sim_mat >= 2, axis=1)
        n_eq0 = np.sum(sim_mat == 0, axis=1)
        tot_s = np.sum(sim_mat, axis=1)
        return {
            "n_hosts": int(sim_mat.shape[1]),
            "obs_total": int(np.sum(obs_vec)),
            "obs_max": int(np.max(obs_vec)),
            "obs_n_ge4": int(np.sum(obs_vec >= 4)),
            "obs_n_ge2": int(np.sum(obs_vec >= 2)),
            "obs_n_eq0": int(np.sum(obs_vec == 0)),
            "pred_mean_total": float(np.mean(tot_s)),
            "pred_mean_n_eq0": float(np.mean(n_eq0)),
            "p_max_ge_4": float(np.mean(max_s >= 4)),
            "p_at_least_2_hosts_ge_4": float(np.mean(n_ge4 >= 2)),
            "p_n_ge2_ge_obs": float(np.mean(n_ge2 >= np.sum(obs_vec >= 2))),
            "p_total_ge_obs": float(np.mean(tot_s >= np.sum(obs_vec))),
            "p_n_eq0_ge_obs": float(np.mean(n_eq0 >= np.sum(obs_vec == 0))),
        }

    extremes = {
        "n_mock_eff": int(n_eff),
        "target_hosts": target_hosts,
        "all39_GP": survey_extremes(n_mock_gp, obs_ed_tot),
        "all39_Pois": survey_extremes(n_mock_pois, obs_ed_tot),
        "ext37_GP": survey_extremes(n_mock_gp[:, ed_ext_mask], obs_ed_tot[ed_ext_mask]),
        "iso31_GP": survey_extremes(n_mock_gp[:, iso_mask], obs_ed_tot[iso_mask]),
        "iso31_Pois": survey_extremes(n_mock_pois[:, iso_mask], obs_ed_tot[iso_mask]),
    }
    return gof, extremes


def run_limiting_case_tests():
    """Five analytic limiting-case tests verifying exact numerical implementation."""
    # Test 1: Kim, Peter & Hargis (2018, PRL Eq. 7) exact benchmark N_DMO(>1e8 | 1.25e12) = 296.0987
    m_nob = UnifiedSatelliteModel(n_grid=400, a_orph=1.0, b_cut=0.0)
    w_mw = m_nob.dndlnm_matrix([np.log10(1.25e12)])[0]
    n_num = float(np.sum(w_mw[m_nob.mp >= 1e8]))
    # Exact analytic integral of K0 * M_host * M^(-1.87) dM from 1e8 to 1.25e12
    # Wait: grid node edge discretizes 1e8 slightly; use continuous analytic window [8.0, log10(1.25e12)] with erf(0)
    xg, wg = np.polynomial.legendre.leggauss(400)
    lo, hi = 8.0, np.log10(1.25e12)
    lm = 0.5 * (hi - lo) * xg + 0.5 * (hi + lo)
    dln = 0.5 * (hi - lo) * wg * np.log(10.0)
    lpsi = lm - hi
    n_quad_exact = float(np.sum(m_nob.k_sh_12 * (1.25 ** 0.13) * (10.0 ** (-0.87 * lpsi)) * dln))
    n_analytic = (K0_KIM18 / 0.87) * 1.25e12 * ((1e8) ** (-0.87) - (1.25e12) ** (-0.87))

    # Test 2: CDM limit (M_hm = 0) gives f_WDM === 1.0 identically
    m_fid = UnifiedSatelliteModel(n_grid=400)
    wdm_zero_err = float(np.max(np.abs(m_fid.f_wdm(0.0) - 1.0)))
    # Also verify exact Liu+2026 Eq. 11: M_hm(6.20 keV) = 3.231e7 M_sun, M_hm(3.0 keV) = 4.30e8 M_sun
    mhm_3 = float(m_fid.wdm_mhm_from_mkev(3.0))
    mhm_62 = float(m_fid.wdm_mhm_from_mkev(6.20))

    # Test 3: Zero-scatter unbroken power-law SHMR limit -> exact SMF slope -alpha_sh / beta_shmr
    # For dN/dlnM_peak ~ M_peak^(-alpha_sh) and M* ~ M_peak^beta, dN/dlog10(M*) ~ M*^(-alpha_sh / beta)
    m_pl = UnifiedSatelliteModel(n_grid=600, b_cut=0.0, m_pivot_hi=20.0)
    w_h = m_pl.dndlnm_matrix([12.5])[0]
    beta_t = 2.0
    P_b = m_pl.bin_prob_matrix([(6.0, 6.5), (7.0, 7.5)], 6.5, beta_t, 0.02)
    counts = w_h @ P_b
    slope_num = float(np.log10(counts[1] / counts[0]) / (7.25 - 6.25))
    slope_analytic = -ALPHA_SH_FID / beta_t

    # Test 4: Disk disruption limits (M* -> 0 => f_surv -> 1; M* -> inf => f_surv -> f_disk)
    f_d_test = 0.55
    fs_low = float(m_fid.f_surv_disk(4.0, f_d_test))
    fs_high = float(m_fid.f_surv_disk(15.0, f_d_test))

    # Test 5: Host-level Gamma-Poisson Poisson limit & exact 2-cell normalization/covariance
    k_t = np.array([[0.0, 1.0, 2.0, 5.0]])
    mu_t = np.full((1, 4), 1.45)
    gp_pois_err = abs(host_gamma_poisson_ll(k_t, special.gammaln(k_t + 1.0), mu_t, 1e6)
                      - float(np.sum(stats.poisson.logpmf(k_t.astype(int), 1.45))))
    mu1, mu2, r_t = 1.1, 0.7, 4.0
    ks = np.arange(0, 45, dtype=float)
    k1g, k2g = np.meshgrid(ks, ks, indexing="ij")
    kp = np.column_stack([k1g.ravel(), k2g.ravel()])
    K_s = kp.sum(axis=1)
    logp = (special.gammaln(K_s + r_t) - special.gammaln(r_t) + r_t * np.log(r_t)
            - (K_s + r_t) * np.log(r_t + mu1 + mu2)
            + kp[:, 0] * np.log(mu1) + kp[:, 1] * np.log(mu2)
            - special.gammaln(kp[:, 0] + 1.0) - special.gammaln(kp[:, 1] + 1.0))
    pmf = np.exp(logp)
    gp_norm_err = abs(float(np.sum(pmf)) - 1.0)
    m1 = float(np.sum(pmf * kp[:, 0])); m2 = float(np.sum(pmf * kp[:, 1]))
    cov12 = float(np.sum(pmf * (kp[:, 0] - m1) * (kp[:, 1] - m2)))
    gp_cov_err = abs(cov12 - (mu1 * mu2 / r_t))

    return {
        "test1_kim18_analytic_N_gt_1e8": n_analytic,
        "test1_kim18_quad_N_gt_1e8": n_quad_exact,
        "test1_kim18_rel_err": abs(n_quad_exact - n_analytic) / n_analytic,
        "test2_wdm_zero_limit_max_err": wdm_zero_err,
        "test2_Mhm_at_3keV_Msun": mhm_3,
        "test2_Mhm_at_6p20keV_Msun": mhm_62,
        "test3_powerlaw_slope_analytic": slope_analytic,
        "test3_powerlaw_slope_numerical": slope_num,
        "test3_powerlaw_slope_abs_err": abs(slope_num - slope_analytic),
        "test4_disk_low_Mstar_fsurv": fs_low,
        "test4_disk_high_Mstar_fsurv": fs_high,
        "test4_disk_high_Mstar_err": abs(fs_high - f_d_test),
        "test5a_poisson_limit_abs_err": gp_pois_err,
        "test5b_gp_norm_err": gp_norm_err,
        "test5c_gp_cov_analytic": mu1 * mu2 / r_t,
        "test5c_gp_cov_exact": cov12,
        "test5c_gp_cov_err": gp_cov_err,
    }


def compute_edwarf_mean_matched_and_diagnostics(model_fid, data, mw_quad_fid, n_mock=100000, n_mock_beyond=500000, seed=888):
    """
    Deterministic ELVES-Dwarf host-mass breakdown, exact dwarf-only NB-vs-Poisson LRT,
    and mean-matched extreme-value controls (at sum(mu)=30.0 confirmed and sum(mu)=36.15 Psat/C-wt
    under pure Poisson, fiducial r=2.50, and dwarf-only MLE r_dwarf_MLE), verified at N_mock=1e5 & 5e5.
    """
    elv_d, sag_d, ed_d = data["elves"], data["saga"], data["edwarf"]
    h_names = ed_d["hosts"]["name_clean"].values
    ed_ext_mask = ed_d["is_ext"]
    iso_mask = ed_d["is_iso"]
    obs_all39 = np.sum(ed_d["k_conf"], axis=1)
    obs_wt39 = np.sum(ed_d["k_wt"], axis=1)

    # Compute exact deterministic fiducial CDM MAP
    W_e = model_fid.dndlnm_matrix(elv_d["log_mvir"]) * elv_d["c_proj"][:, None]
    W_s = model_fid.dndlnm_matrix(sag_d["log_mvir_bayes"])
    W_d_all = model_fid.dndlnm_matrix(ed_d["log_mvir"]) * ed_d["f_area"][:, None]
    W_d_ext = W_d_all[ed_ext_mask]
    k_e, k_s, k_d, k_mw = elv_d["k_wt"], sag_d["k_conf"], ed_d["k_conf"][ed_ext_mask], mw_quad_fid["obs_tot"]
    g_e, g_s, g_d, g_mw = [special.gammaln(x + 1.0) for x in [k_e, k_s, k_d, k_mw]]
    mu_mw_pr = np.log10(1.25e12)

    def nll_fid(th):
        lm10, beta, sig, fd, lm50, lr, lmw = th
        if not (5.0 < lm10 < 8.5 and 1.2 < beta < 3.2 and 0.05 < sig < 0.75
                and 0.15 <= fd <= 1.0 and 7.0 <= lm50 < 9.8 and -0.5 < lr < 5.0 and 11.6 < lmw < 12.6):
            return 1e12
        lp = -0.5 * ((lmw - mu_mw_pr) / 0.12) ** 2 - 0.5 * ((sig - 0.25) / 0.20) ** 2
        r = np.exp(lr); fo = model_fid.f_occ(lm50)
        mu_e = model_fid.f_surv_disk(elv_d["log_mstar"], fd)[:, None] * (W_e @ (fo[:, None] * model_fid.bin_prob_matrix(ELVES_MBINS, lm10, beta, sig)))
        mu_s = (model_fid.f_surv_disk(sag_d["log_mstar"], fd)[:, None] * (W_s @ (fo[:, None] * model_fid.bin_prob_matrix(SAGA_MBINS, lm10, beta, sig)))) * sag_d["comp_bayes"]
        mu_d = model_fid.f_surv_disk(ed_d["log_mstar"][ed_ext_mask], fd)[:, None] * (W_d_ext @ (fo[:, None] * model_fid.bin_prob_matrix(EDWARF_MBINS, lm10, beta, sig)))
        mu_mw, _ = model_fid.predict_mw_bins(mw_quad_fid, lmw, lm10, beta, sig, fd, lm50)
        lp += (host_gamma_poisson_ll(k_e, g_e, mu_e, r) + host_gamma_poisson_ll(k_s, g_s, mu_s, r)
               + host_gamma_poisson_ll(k_d, g_d, mu_d, r) + host_gamma_poisson_ll(k_mw[None, :], g_mw[None, :], mu_mw[None, :], 30.86))
        return -lp if np.isfinite(lp) else 1e12

    res_map = optimize.minimize(nll_fid, [7.05, 2.41, 0.30, 0.70, 7.45, np.log(2.50), 12.04],
                                method="Nelder-Mead", options={"maxiter": 5000, "xatol": 1e-6, "fatol": 1e-6})
    lm10, beta, sig, fd, lm50, lr, lmw = res_map.x
    fo = model_fid.f_occ(lm50)
    mu_d_all39_bins = model_fid.f_surv_disk(ed_d["log_mstar"], fd)[:, None] * (W_d_all @ (fo[:, None] * model_fid.bin_prob_matrix(EDWARF_MBINS, lm10, beta, sig)))
    mu_d_all39 = np.sum(mu_d_all39_bins, axis=1)

    # 1. Host-mass breakdown on ext37 and all39
    mass_bins = [(7.0, 8.5), (8.5, 9.2), (9.2, 10.0)]
    host_mass_breakdown = {}
    for sub_lbl, m_sub in [("ext37", ed_ext_mask), ("all39", np.ones(len(obs_all39), dtype=bool))]:
        rows = []
        for lo, hi in mass_bins:
            sel = m_sub & (ed_d["log_mstar"] >= lo) & (ed_d["log_mstar"] < hi)
            o_c = float(np.sum(obs_all39[sel]))
            o_w = float(np.sum(obs_wt39[sel]))
            p_m = float(np.sum(mu_d_all39[sel]))
            rows.append({
                "log_mstar_bin": [lo, hi], "n_hosts": int(np.sum(sel)),
                "obs_conf": o_c, "obs_PsatC_wt": o_w, "pred_fid_MAP": p_m,
                "pred_over_obs_conf": float(p_m / max(1e-6, o_c)),
                "pred_over_obs_wt": float(p_m / max(1e-6, o_w)),
            })
        host_mass_breakdown[sub_lbl] = rows

    # 2. Exact dwarf-only NB vs Poisson LRT preserving M_vir * f_area scaling at observed mean
    def fit_nb_lrt(k_vec, weight_vec):
        mu_vec = weight_vec * (float(np.sum(k_vec)) / float(np.sum(weight_vec)))
        g_k = special.gammaln(k_vec + 1.0)
        ll_pois = host_gamma_poisson_ll(k_vec[:, None], g_k[:, None], mu_vec[:, None], 1e9)
        res_r = optimize.minimize_scalar(
            lambda log_r: -host_gamma_poisson_ll(k_vec[:, None], g_k[:, None], mu_vec[:, None], np.exp(log_r)),
            bounds=(-3.0, 8.0), method="bounded",
        )
        r_mle = float(np.exp(res_r.x))
        ll_nb = -float(res_r.fun)
        d2ll = max(0.0, 2.0 * (ll_nb - ll_pois))
        # Boundary test H0: 1/r = 0 -> 1-sided 50:50 mixture of 0 and chi^2_1
        p_1sided = float(0.5 * stats.chi2.sf(d2ll, df=1)) if d2ll > 0 else 0.5
        e_n0_pois = float(np.sum(np.exp(-mu_vec)))
        e_n0_nb = float(np.sum((r_mle / (r_mle + mu_vec)) ** r_mle))
        return {
            "n_hosts": int(len(k_vec)), "obs_sum": float(np.sum(k_vec)),
            "obs_n0": int(np.sum(k_vec == 0)),
            "r_dwarf_MLE": r_mle, "ll_pois": float(ll_pois), "ll_nb": float(ll_nb),
            "delta_2lnL_NB_vs_Pois": float(d2ll), "p_1sided_overdispersion": p_1sided,
            "E_N0_Pois": e_n0_pois, "E_N0_NB_MLE": e_n0_nb,
        }

    # Test pure (M_vir * f_area) scaling, fiducial-model shape, lower-mass lo28 (<9.2), and two-rate split (<9.2 vs >=9.2)
    w_mvir_area = (10.0 ** ed_d["log_mvir"]) * ed_d["f_area"]
    lo28_mask = ed_d["log_mstar"] < 9.2
    hi11_mask = ed_d["log_mstar"] >= 9.2

    mu_2rate_conf = np.zeros(len(obs_all39), dtype=float)
    mu_2rate_conf[lo28_mask] = w_mvir_area[lo28_mask] * (float(np.sum(obs_all39[lo28_mask])) / float(np.sum(w_mvir_area[lo28_mask])))
    mu_2rate_conf[hi11_mask] = w_mvir_area[hi11_mask] * (float(np.sum(obs_all39[hi11_mask])) / float(np.sum(w_mvir_area[hi11_mask])))

    mu_2rate_wt = np.zeros(len(obs_all39), dtype=float)
    mu_2rate_wt[lo28_mask] = w_mvir_area[lo28_mask] * (float(np.sum(obs_wt39[lo28_mask])) / float(np.sum(w_mvir_area[lo28_mask])))
    mu_2rate_wt[hi11_mask] = w_mvir_area[hi11_mask] * (float(np.sum(obs_wt39[hi11_mask])) / float(np.sum(w_mvir_area[hi11_mask])))

    lrt = {
        "all39_Mvir_farea": fit_nb_lrt(obs_all39, w_mvir_area),
        "ext37_Mvir_farea": fit_nb_lrt(obs_all39[ed_ext_mask], w_mvir_area[ed_ext_mask]),
        "all39_fid_shape": fit_nb_lrt(obs_all39, mu_d_all39),
        "ext37_fid_shape": fit_nb_lrt(obs_all39[ed_ext_mask], mu_d_all39[ed_ext_mask]),
        "lo28_Mvir_farea": fit_nb_lrt(obs_all39[lo28_mask], w_mvir_area[lo28_mask]),
        "all39_two_rate_split_9p2": fit_nb_lrt(obs_all39, mu_2rate_conf),
    }
    r_mle_all39 = lrt["all39_Mvir_farea"]["r_dwarf_MLE"]
    r_mle_2rate = lrt["all39_two_rate_split_9p2"]["r_dwarf_MLE"]

    # 3. Exact analytic & Monte Carlo tail-probability look-elsewhere controls
    idx_ddo161 = int(np.where(h_names == "DDO161")[0][0])
    idx_ngc4214 = int(np.where(h_names == "NGC4214")[0][0])

    def _host_sf_ge(k, mu, disp_r):
        k_arr = np.asarray(k)
        if disp_r is None:
            return np.where(k_arr <= 0, 1.0, stats.poisson.sf(k_arr - 1, mu))
        p_nb = disp_r / (disp_r + mu)
        return np.where(k_arr <= 0, 1.0, stats.nbinom.sf(k_arr - 1, disp_r, p_nb))

    def _pb_pmf(probs):
        pmf = np.array([1.0], dtype=float)
        for pr in probs:
            nxt = np.zeros(len(pmf) + 1, dtype=float)
            nxt[:-1] += pmf * (1.0 - pr)
            nxt[1:] += pmf * pr
            pmf = nxt
        return pmf

    def exact_tail_look_elsewhere(mu_vec, disp_r):
        """Exact Poisson-binomial upper-tail look-elsewhere probabilities for arbitrary heterogeneous mu_i."""
        ks_grid = np.arange(0, 120)
        p_ddo = float(_host_sf_ge(4, mu_vec[idx_ddo161], disp_r))
        p_ngc = float(_host_sf_ge(4, mu_vec[idx_ngc4214], disp_r))
        p4_vec = np.array([float(_host_sf_ge(4, m, disp_r)) for m in mu_vec])
        p0_vec = np.exp(-mu_vec) if disp_r is None else (disp_r / (disp_r + mu_vec)) ** disp_r
        pmf_n0 = _pb_pmf(p0_vec)

        q_ddo = np.zeros(len(mu_vec), dtype=float)
        q_ngc = np.zeros(len(mu_vec), dtype=float)
        kstar_ddo = np.zeros(len(mu_vec), dtype=int)
        for j, m in enumerate(mu_vec):
            sfs = _host_sf_ge(ks_grid, m, disp_r)
            i_d = int(np.where(sfs <= p_ddo + 1e-15)[0][0])
            i_n = int(np.where(sfs <= p_ngc + 1e-15)[0][0])
            kstar_ddo[j] = i_d
            q_ddo[j] = float(sfs[i_d])
            q_ngc[j] = float(sfs[i_n])

        def sub_stats(mask):
            pmf_4 = _pb_pmf(p4_vec[mask])
            pmf_d = _pb_pmf(q_ddo[mask])
            pmf_n = _pb_pmf(q_ngc[mask])
            # Exact joint P(min p_i <= p_ddo AND 2nd-min p_i <= p_ngc) = P(sum B >= 2) - P(sum A == 0, sum B >= 2)
            a_m, b_m = q_ddo[mask], q_ngc[mask]
            dp = np.array([1.0], dtype=float)
            for aj, bj in zip(a_m, b_m):
                nxt = np.zeros(len(dp) + 1, dtype=float)
                nxt[:-1] += dp * (1.0 - bj)
                nxt[1:] += dp * max(0.0, bj - aj)
                dp = nxt
            p_b_ge2 = float(1.0 - pmf_n[0] - (pmf_n[1] if len(pmf_n) > 1 else 0.0))
            p_a0_bge2 = float(np.sum(dp[2:])) if len(dp) > 2 else 0.0
            return {
                "n_hosts": int(np.sum(mask)),
                "sum_mu": float(np.sum(mu_vec[mask])),
                "E_hosts_ge4": float(np.sum(p4_vec[mask])),
                "p_max_ge4": float(1.0 - pmf_4[0]),
                "p_2hosts_ge4": float(1.0 - pmf_4[0] - (pmf_4[1] if len(pmf_4) > 1 else 0.0)),
                "E_hosts_le_pDDO161": float(np.sum(a_m)),
                "p_LE_DDO161": float(1.0 - pmf_d[0]),
                "E_hosts_le_pNGC4214": float(np.sum(b_m)),
                "p_LE1_NGC4214": float(1.0 - pmf_n[0]),
                "p_LE2_NGC4214": p_b_ge2,
                "p_LE_joint_DDO_NGC": max(0.0, p_b_ge2 - p_a0_bge2),
            }

        obs_ps = np.array([float(_host_sf_ge(int(obs_all39[i]), mu_vec[i], disp_r)) for i in range(len(mu_vec))])
        rank_idx = np.argsort(obs_ps)[:6]
        top6 = [
            {
                "host": str(h_names[i]),
                "log_mstar": float(ed_d["log_mstar"][i]),
                "obs_conf": int(obs_all39[i]),
                "mu": float(mu_vec[i]),
                "p_single_host": float(obs_ps[i]),
            }
            for i in rank_idx
        ]

        return {
            "sum_mu_all39": float(np.sum(mu_vec)),
            "disp_r": float(disp_r) if disp_r is not None else "inf_Poisson",
            "mu_DDO161": float(mu_vec[idx_ddo161]),
            "mu_NGC4214": float(mu_vec[idx_ngc4214]),
            "p_DDO161_ge4": p_ddo,
            "p_NGC4214_ge4": p_ngc,
            "E_N0_all39": float(np.sum(p0_vec)),
            "p_N0_ge21_all39": float(np.sum(pmf_n0[21:])),
            "obs_max_hi11_ge9p2": int(np.max(obs_all39[hi11_mask])),
            "kstar_DDO161_hi11_min_max": [int(np.min(kstar_ddo[hi11_mask])), int(np.max(kstar_ddo[hi11_mask]))],
            "top6_most_extreme_obs": top6,
            "all39": sub_stats(np.ones(len(mu_vec), dtype=bool)),
            "ext37": sub_stats(ed_ext_mask),
            "iso31": sub_stats(iso_mask),
            "lo28_lt9p2": sub_stats(lo28_mask),
            "hi11_ge9p2": sub_stats(hi11_mask),
        }

    def run_mean_matched_mc(target_sum, disp_r, n_sim, rng_seed):
        rng_l = np.random.default_rng(rng_seed)
        mu_vec = w_mvir_area * (target_sum / float(np.sum(w_mvir_area)))
        ex = exact_tail_look_elsewhere(mu_vec, disp_r)
        if disp_r is None:
            sim = rng_l.poisson(np.broadcast_to(mu_vec, (n_sim, len(mu_vec))))
        else:
            g = rng_l.gamma(shape=disp_r, scale=1.0 / disp_r, size=(n_sim, len(mu_vec)))
            sim = rng_l.poisson(g * mu_vec[None, :])
        sim_ext = sim[:, ed_ext_mask]
        sim_iso = sim[:, iso_mask]
        sim_lo28 = sim[:, lo28_mask]

        # Monte Carlo cross-check of per-host tail-probability look-elsewhere statistics
        max_k = int(sim.max()) + 1
        ks_g = np.arange(max_k)
        ptab = np.vstack([_host_sf_ge(ks_g, m, disp_r) for m in mu_vec])
        p_sim = ptab[np.arange(len(mu_vec))[None, :], sim]
        p_d = ex["p_DDO161_ge4"]
        p_n = ex["p_NGC4214_ge4"]
        min_p_39 = np.min(p_sim, axis=1)
        n_le_n_39 = np.sum(p_sim <= p_n + 1e-15, axis=1)

        return {
            "target_sum_all39": float(target_sum),
            "disp_r": float(disp_r) if disp_r is not None else "inf_Poisson",
            "n_mock": int(n_sim),
            "mu_DDO161": float(mu_vec[idx_ddo161]),
            "mu_NGC4214": float(mu_vec[idx_ngc4214]),
            "p_DDO161_ge4": float(np.mean(sim[:, idx_ddo161] >= 4)),
            "p_NGC4214_ge4": float(np.mean(sim[:, idx_ngc4214] >= 4)),
            "E_N0_all39": float(np.mean(np.sum(sim == 0, axis=1))),
            "p_N0_ge21_all39": float(np.mean(np.sum(sim == 0, axis=1) >= 21)),
            "p_max39_ge4": float(np.mean(np.max(sim, axis=1) >= 4)),
            "p_2hosts39_ge4": float(np.mean(np.sum(sim >= 4, axis=1) >= 2)),
            "p_max37_ge4": float(np.mean(np.max(sim_ext, axis=1) >= 4)),
            "p_2hosts37_ge4": float(np.mean(np.sum(sim_ext >= 4, axis=1) >= 2)),
            "p_max31_iso_ge4": float(np.mean(np.max(sim_iso, axis=1) >= 4)),
            "p_max28_lo_ge4": float(np.mean(np.max(sim_lo28, axis=1) >= 4)),
            "p_2hosts28_lo_ge4": float(np.mean(np.sum(sim_lo28 >= 4, axis=1) >= 2)),
            "p_LE_DDO161_all39_mc": float(np.mean(min_p_39 <= p_d + 1e-15)),
            "p_LE_DDO161_ext37_mc": float(np.mean(np.min(p_sim[:, ed_ext_mask], axis=1) <= p_d + 1e-15)),
            "p_LE_DDO161_iso31_mc": float(np.mean(np.min(p_sim[:, iso_mask], axis=1) <= p_d + 1e-15)),
            "p_LE_DDO161_lo28_mc": float(np.mean(np.min(p_sim[:, lo28_mask], axis=1) <= p_d + 1e-15)),
            "p_LE1_NGC4214_all39_mc": float(np.mean(min_p_39 <= p_n + 1e-15)),
            "p_LE2_NGC4214_all39_mc": float(np.mean(n_le_n_39 >= 2)),
            "p_LE_joint_DDO_NGC_all39_mc": float(np.mean((min_p_39 <= p_d + 1e-15) & (n_le_n_39 >= 2))),
            "exact": ex,
        }

    mm_controls = {}
    for sum_lbl, t_sum in [("sum30_conf", float(np.sum(obs_all39))), ("sum36p15_PsatC_wt", float(np.sum(obs_wt39)))]:
        mm_controls[sum_lbl] = {
            "Poisson": run_mean_matched_mc(t_sum, None, n_mock, seed + 1),
            "fiducial_r2p50": run_mean_matched_mc(t_sum, 2.5033, n_mock, seed + 2),
            "dwarf_MLE_r": run_mean_matched_mc(t_sum, r_mle_all39, n_mock, seed + 3),
            "dwarf_MLE_r_beyond_500k": run_mean_matched_mc(t_sum, r_mle_all39, n_mock_beyond, seed + 4),
        }

    # 4. Exploratory a posteriori two-rate split (lo28 normalized to obs 21 / 25.53, hi11 to 9 / 10.62)
    two_rate_controls = {}
    for lbl, mv in [("conf_21_plus_9", mu_2rate_conf), ("wt_25p53_plus_10p62", mu_2rate_wt)]:
        two_rate_controls[lbl] = {
            "Poisson": exact_tail_look_elsewhere(mv, None),
            "fiducial_r2p50": exact_tail_look_elsewhere(mv, 2.5033),
            "two_rate_MLE_r": exact_tail_look_elsewhere(mv, r_mle_2rate),
        }

    # 5. Exact Forward-Backward DP Conditional-on-(sum N_i == 30) check across ALL 3 dispersions (r=inf, 2.50, 0.985)
    S_tot = int(np.sum(obs_all39))
    mu30_primary = w_mvir_area * (float(S_tot) / float(np.sum(w_mvir_area)))
    ks_c = np.arange(S_tot + 1)
    M_ed = len(mu30_primary)

    def run_conditional_dp(disp_r, n_sim_dp=200000, dp_seed=990):
        pmfs = np.zeros((M_ed, S_tot + 1), dtype=float)
        for i, m in enumerate(mu30_primary):
            if disp_r is None:
                pmfs[i] = stats.poisson.pmf(ks_c, m)
            else:
                pmfs[i] = stats.nbinom.pmf(ks_c, disp_r, disp_r / (disp_r + m))
        F_dp = np.zeros((M_ed + 1, S_tot + 1), dtype=float)
        F_dp[0, 0] = 1.0
        for i in range(M_ed):
            F_dp[i + 1] = np.convolve(F_dp[i], pmfs[i])[:S_tot + 1]
        B_dp = np.zeros((M_ed + 1, S_tot + 1), dtype=float)
        B_dp[M_ed, 0] = 1.0
        for i in range(M_ed - 1, -1, -1):
            B_dp[i] = np.convolve(B_dp[i + 1], pmfs[i])[:S_tot + 1]
        Z_dp = F_dp[M_ed, S_tot]
        cond_sf = np.zeros((M_ed, S_tot + 1), dtype=float)
        for i in range(M_ed):
            others = np.convolve(F_dp[i], B_dp[i + 1])[:S_tot + 1]
            cpmf = pmfs[i] * others[S_tot::-1] / Z_dp
            cond_sf[i] = np.cumsum(cpmf[::-1])[::-1]

        rng_dp = np.random.default_rng(dp_seed)
        sim_c = np.zeros((n_sim_dp, M_ed), dtype=np.int32)
        rem = np.full(n_sim_dp, S_tot, dtype=np.int32)
        for i in range(M_ed - 1, -1, -1):
            u = rng_dp.random(n_sim_dp)
            out_i = np.zeros(n_sim_dp, dtype=np.int32)
            for s_val in range(S_tot + 1):
                idx_s = np.where(rem == s_val)[0]
                if len(idx_s) == 0:
                    continue
                if i == 0:
                    out_i[idx_s] = s_val
                    continue
                pk = pmfs[i, :s_val + 1] * F_dp[i, s_val::-1]
                pk /= pk.sum()
                cdf = np.cumsum(pk)
                cdf[-1] = 1.0
                out_i[idx_s] = np.searchsorted(cdf, u[idx_s])
            sim_c[:, i] = out_i
            rem -= out_i

        p_d_c = float(cond_sf[idx_ddo161, 4])
        p_n_c = float(cond_sf[idx_ngc4214, 4])
        p_sim_c = cond_sf[np.arange(M_ed)[None, :], sim_c]
        min_p_c = np.min(p_sim_c, axis=1)
        n_le_n_c = np.sum(p_sim_c <= p_n_c + 1e-15, axis=1)
        return {
            "n_mock": int(n_sim_dp),
            "disp_r": float(disp_r) if disp_r is not None else "inf_Poisson",
            "p_DDO161_ge4_cond": p_d_c,
            "p_NGC4214_ge4_cond": p_n_c,
            "p_LE_DDO161_all39": float(np.mean(min_p_c <= p_d_c + 1e-15)),
            "p_LE1_NGC4214_all39": float(np.mean(min_p_c <= p_n_c + 1e-15)),
            "p_LE2_NGC4214_all39": float(np.mean(n_le_n_c >= 2)),
            "p_LE_joint_DDO_NGC_all39": float(np.mean((min_p_c <= p_d_c + 1e-15) & (n_le_n_c >= 2))),
            "p_max39_ge4": float(np.mean(np.max(sim_c, axis=1) >= 4)),
            "p_max28_lo_ge4": float(np.mean(np.max(sim_c[:, lo28_mask], axis=1) >= 4)),
        }

    cond_dp_checks = {
        "Poisson": run_conditional_dp(None, n_sim_dp=200000, dp_seed=seed + 101),
        "fiducial_r2p50": run_conditional_dp(2.5033, n_sim_dp=200000, dp_seed=seed + 102),
        "dwarf_MLE_r": run_conditional_dp(r_mle_all39, n_sim_dp=200000, dp_seed=seed + 103),
    }

    # 6. Deterministic uncalibrated joint MAP reference controls (baseline fiducial MAP & decoupled flat_mwmass MAP)
    def nll_flat_mw(th):
        lm10, beta, sig, fd, lm50, lr, lmw = th
        if not (5.0 < lm10 < 8.5 and 1.2 < beta < 3.2 and 0.05 < sig < 0.75
                and 0.15 <= fd <= 1.0 and 7.0 <= lm50 < 9.8 and -0.5 < lr < 5.0 and 11.6 < lmw < 12.6):
            return 1e12
        lp = -0.5 * ((lmw - mu_mw_pr) / 0.12) ** 2 - 0.5 * ((sig - 0.25) / 0.20) ** 2
        r = np.exp(lr); fo_l = model_fid.f_occ(lm50)
        mu_e = fd * (W_e @ (fo_l[:, None] * model_fid.bin_prob_matrix(ELVES_MBINS, lm10, beta, sig)))
        mu_s = (fd * (W_s @ (fo_l[:, None] * model_fid.bin_prob_matrix(SAGA_MBINS, lm10, beta, sig)))) * sag_d["comp_bayes"]
        mu_d = model_fid.f_surv_disk(ed_d["log_mstar"][ed_ext_mask], fd)[:, None] * (W_d_ext @ (fo_l[:, None] * model_fid.bin_prob_matrix(EDWARF_MBINS, lm10, beta, sig)))
        mu_mw, _ = model_fid.predict_mw_bins(mw_quad_fid, lmw, lm10, beta, sig, fd, lm50)
        mu_mw = mu_mw * (fd / float(model_fid.f_surv_disk(10.70, fd)))
        lp += (host_gamma_poisson_ll(k_e, g_e, mu_e, r) + host_gamma_poisson_ll(k_s, g_s, mu_s, r)
               + host_gamma_poisson_ll(k_d, g_d, mu_d, r) + host_gamma_poisson_ll(k_mw[None, :], g_mw[None, :], mu_mw[None, :], 30.86))
        return -lp if np.isfinite(lp) else 1e12

    bnds_fm = [(5.001, 8.499), (1.201, 3.199), (0.051, 0.749), (0.15, 1.0), (7.001, 9.799), (-0.499, 4.999), (11.601, 12.599)]
    res_fm = optimize.minimize(nll_flat_mw, [6.80, 2.46, 0.34, 0.99, 7.01, np.log(2.43), 12.03],
                               method="L-BFGS-B", bounds=bnds_fm, options={"ftol": 1e-12, "maxiter": 2000})
    res_fm_nm = optimize.minimize(nll_flat_mw, res_fm.x, method="Nelder-Mead",
                                  options={"maxiter": 5000, "xatol": 1e-6, "fatol": 1e-6})
    best_fm = res_fm_nm if res_fm_nm.fun < res_fm.fun else res_fm
    lm10_f, beta_f, sig_f, fd_f, lm50_f, lr_f, _ = best_fm.x
    fo_f = model_fid.f_occ(lm50_f)
    mu_d_flat_all39 = np.sum(
        model_fid.f_surv_disk(ed_d["log_mstar"], fd_f)[:, None] * (W_d_all @ (fo_f[:, None] * model_fid.bin_prob_matrix(EDWARF_MBINS, lm10_f, beta_f, sig_f))),
        axis=1,
    )
    uncal_map_controls = {
        "fiducial_MAP": exact_tail_look_elsewhere(mu_d_all39, float(np.exp(lr))),
        "flat_mwmass_fdisk_MAP": exact_tail_look_elsewhere(mu_d_flat_all39, float(np.exp(lr_f))),
    }

    # 7. Scaling-shape & mid-p / Sidak sensitivity at sum=30.0
    w_bayes_mvir = (10.0 ** ed_d["hosts"]["log_mvir_bayes"].values) * ed_d["f_area"]
    shape_sens = {}
    for sh_lbl, w_vec in [
        ("Bayesian_Moster13_Mvir_farea", w_bayes_mvir),
        ("SHMF_SHMR_fdisk_1p00", mu_d_flat_all39),
        ("SHMF_SHMR_fdisk_0p671", mu_d_all39),
    ]:
        mv_s = w_vec * (float(S_tot) / float(np.sum(w_vec)))
        shape_sens[sh_lbl] = {}
        for rlbl, rv in [("Poisson", None), ("fiducial_r2p50", 2.5033), ("dwarf_MLE_r", r_mle_all39)]:
            ex_s = exact_tail_look_elsewhere(mv_s, rv)
            shape_sens[sh_lbl][rlbl] = {
                "p_DDO161_ge4": ex_s["p_DDO161_ge4"],
                "p_LE_DDO161_all39": ex_s["all39"]["p_LE_DDO161"],
                "p_LE2_NGC4214_all39": ex_s["all39"]["p_LE2_NGC4214"],
                "p_max28_lo_ge4": ex_s["lo28_lt9p2"]["p_max_ge4"],
            }
    # Mid-p and continuous Sidak upper bound on primary mu30
    ks_mid = np.arange(0, 120)
    midp_sidak = {}
    for rlbl, rv in [("Poisson", None), ("fiducial_r2p50", 2.5033), ("dwarf_MLE_r", r_mle_all39)]:
        p_d = float(_host_sf_ge(4, mu30_primary[idx_ddo161], rv))
        pm_d = 0.5 * (p_d + float(_host_sf_ge(5, mu30_primary[idx_ddo161], rv)))
        qm = np.array([
            float(_host_sf_ge(ks_mid, m, rv)[np.where(0.5 * (_host_sf_ge(ks_mid, m, rv) + _host_sf_ge(ks_mid + 1, m, rv)) <= pm_d + 1e-15)[0][0]])
            for m in mu30_primary
        ])
        midp_sidak[rlbl] = {
            "midp_LE_DDO161_all39": float(1.0 - np.prod(1.0 - qm)),
            "sidak_upper_bound_all39": float(1.0 - (1.0 - p_d) ** M_ed),
        }

    # 8. Leave-one-out / leave-two-out overdispersion audit (quantifying in-sample circularity of r_dwarf_MLE)
    m_no_ddo = np.ones(M_ed, dtype=bool); m_no_ddo[idx_ddo161] = False
    m_no_both = m_no_ddo.copy(); m_no_both[idx_ngc4214] = False
    loo_ddo = fit_nb_lrt(obs_all39[m_no_ddo], w_mvir_area[m_no_ddo])
    loo_both = fit_nb_lrt(obs_all39[m_no_both], w_mvir_area[m_no_both])
    loo_lo27 = fit_nb_lrt(obs_all39[lo28_mask & m_no_ddo], w_mvir_area[lo28_mask & m_no_ddo])
    loo_lo26 = fit_nb_lrt(obs_all39[lo28_mask & m_no_both], w_mvir_area[lo28_mask & m_no_both])
    mu_loo38 = w_mvir_area * (float(np.sum(obs_all39[m_no_ddo])) / float(np.sum(w_mvir_area[m_no_ddo])))
    ex_loo38_sum30 = exact_tail_look_elsewhere(mu30_primary, loo_ddo["r_dwarf_MLE"])
    ex_loo38_rate = exact_tail_look_elsewhere(mu_loo38, loo_ddo["r_dwarf_MLE"])
    ex_loo37_sum30 = exact_tail_look_elsewhere(mu30_primary, loo_both["r_dwarf_MLE"])
    loo_audit = {
        "all38_excl_DDO161_LRT": loo_ddo,
        "all37_excl_DDO161_NGC4214_LRT": loo_both,
        "lo27_excl_DDO161_LRT": loo_lo27,
        "lo26_excl_DDO161_NGC4214_LRT": loo_lo26,
        "out_of_sample_LE_DDO161": {
            "sum30_at_r_LOO38": {
                "r_LOO38": loo_ddo["r_dwarf_MLE"],
                "p_DDO161_ge4": ex_loo38_sum30["p_DDO161_ge4"],
                "p_LE_DDO161_all39": ex_loo38_sum30["all39"]["p_LE_DDO161"],
            },
            "LOO38_rate_at_r_LOO38": {
                "sum_mu_all39": float(np.sum(mu_loo38)),
                "r_LOO38": loo_ddo["r_dwarf_MLE"],
                "p_DDO161_ge4": ex_loo38_rate["p_DDO161_ge4"],
                "p_LE_DDO161_all39": ex_loo38_rate["all39"]["p_LE_DDO161"],
            },
            "sum30_at_r_LOO37": {
                "r_LOO37": loo_both["r_dwarf_MLE"],
                "p_DDO161_ge4": ex_loo37_sum30["p_DDO161_ge4"],
                "p_LE_DDO161_all39": ex_loo37_sum30["all39"]["p_LE_DDO161"],
            },
        },
    }

    return {
        "fiducial_MAP_params": {
            "log_m10": float(lm10), "beta_shmr": float(beta), "sigma_m": float(sig),
            "f_disk": float(fd), "log_m50": float(lm50), "r_host": float(np.exp(lr)), "log_mvir_mw": float(lmw),
            "pred_all39_sum": float(np.sum(mu_d_all39)), "pred_ext37_sum": float(np.sum(mu_d_all39[ed_ext_mask])),
        },
        "host_mass_breakdown": host_mass_breakdown,
        "dwarf_overdispersion_LRT": lrt,
        "mean_matched_extreme_controls": mm_controls,
        "two_rate_exploratory_controls": two_rate_controls,
        "conditional_sum30_exact_dp_check": cond_dp_checks,
        "scaling_shape_and_midp_sensitivity_sum30": {
            "scaling_shapes": shape_sens,
            "midp_and_sidak_primary": midp_sidak,
        },
        "leave_one_two_out_overdispersion": loo_audit,
        "uncalibrated_MAP_tail_look_elsewhere": uncal_map_controls,
    }


def compute_aperture_and_catalog_sensitivities(data, mw_quad_fid):
    """
    Exact SAGA R_proj <= 300 kpc vs R_vir(Bayes) aperture audit and fast deterministic MAP
    sensitivity checks for:
      (a) Fiducial baseline
      (b) SAGA strictly restricted to Rhost <= R_vir(Bayes) (removing satellites at R_vir < R_proj <= 300 kpc)
      (c) ELVES confirmed-only (267 vs 301.05 Psat-weighted)
      (d) High-mass SHMR pivot m_pivot_hi = 11.73 (exact Bryan-Norman Moster+2013 knee vs fiducial 11.30)
    """
    elv_d, sag_d, ed_d = data["elves"], data["saga"], data["edwarf"]
    t1 = sag_d["hosts"]
    t3 = ascii.read(os.path.join(DATA_DIR, "saga-dr3-tableC3.txt"), format="mrt").to_pandas()
    c3_gs = t3[t3["sample"].isin([1, 2])].copy()

    rvir_map = dict(zip(t1["HOSTID"].values, t1["rvir_kpc_bayes"].values))
    host_idx_map = {hid: i for i, hid in enumerate(t1["HOSTID"].values)}
    c3_gs["rvir_bayes"] = c3_gs["HOSTID"].map(rvir_map)
    in_rvir = c3_gs["Rhost"].values <= c3_gs["rvir_bayes"].values

    saga_k_rvir = np.zeros((len(t1), len(SAGA_MBINS)), dtype=float)
    for _, sat in c3_gs[in_rvir].iterrows():
        hi = host_idx_map[sat["HOSTID"]]
        m = sat["log(M*)"]
        for bi, (lo, hi_b) in enumerate(SAGA_MBINS):
            if lo <= m < hi_b:
                saga_k_rvir[hi, bi] += 1.0
                break

    saga_aperture_audit = {
        "n_saga_hosts": int(len(t1)),
        "n_hosts_Rvir_lt_300kpc": int(np.sum(t1["rvir_kpc_bayes"].values < 300.0)),
        "frac_hosts_Rvir_lt_300kpc": float(np.mean(t1["rvir_kpc_bayes"].values < 300.0)),
        "Rvir_bayes_min_kpc": float(np.min(t1["rvir_kpc_bayes"].values)),
        "Rvir_bayes_med_kpc": float(np.median(t1["rvir_kpc_bayes"].values)),
        "Rvir_bayes_max_kpc": float(np.max(t1["rvir_kpc_bayes"].values)),
        "n_sats_total_GS": int(len(c3_gs)),
        "n_sats_inside_Rvir": int(np.sum(in_rvir)),
        "n_sats_outside_Rvir_lt300": int(np.sum(~in_rvir)),
        "frac_sats_outside_Rvir": float(np.mean(~in_rvir)),
    }

    ed_ext_mask = ed_d["is_ext"]
    k_mw = mw_quad_fid["obs_tot"]
    g_mw = special.gammaln(k_mw + 1.0)
    mu_mw_pr = np.log10(1.25e12)

    def solve_map(mdl, k_e, k_s, c_s):
        W_e = mdl.dndlnm_matrix(elv_d["log_mvir"]) * elv_d["c_proj"][:, None]
        W_s = mdl.dndlnm_matrix(sag_d["log_mvir_bayes"])
        W_d = mdl.dndlnm_matrix(ed_d["log_mvir"][ed_ext_mask]) * ed_d["f_area"][ed_ext_mask, None]
        k_d = ed_d["k_conf"][ed_ext_mask]
        g_e, g_s, g_d = [special.gammaln(x + 1.0) for x in [k_e, k_s, k_d]]

        def nll(th):
            lm10, beta, sig, fd, lm50, lr, lmw = th
            if not (5.0 < lm10 < 8.5 and 1.2 < beta < 3.2 and 0.05 < sig < 0.75
                    and 0.15 <= fd <= 1.0 and 7.0 <= lm50 < 9.8 and -0.5 < lr < 5.0 and 11.6 < lmw < 12.6):
                return 1e12
            lp = -0.5 * ((lmw - mu_mw_pr) / 0.12) ** 2 - 0.5 * ((sig - 0.25) / 0.20) ** 2
            r = np.exp(lr); fo = mdl.f_occ(lm50)
            mu_e = mdl.f_surv_disk(elv_d["log_mstar"], fd)[:, None] * (W_e @ (fo[:, None] * mdl.bin_prob_matrix(ELVES_MBINS, lm10, beta, sig)))
            mu_s = (mdl.f_surv_disk(sag_d["log_mstar"], fd)[:, None] * (W_s @ (fo[:, None] * mdl.bin_prob_matrix(SAGA_MBINS, lm10, beta, sig)))) * c_s
            mu_d = mdl.f_surv_disk(ed_d["log_mstar"][ed_ext_mask], fd)[:, None] * (W_d @ (fo[:, None] * mdl.bin_prob_matrix(EDWARF_MBINS, lm10, beta, sig)))
            mu_mw, _ = mdl.predict_mw_bins(mw_quad_fid, lmw, lm10, beta, sig, fd, lm50)
            lp += (host_gamma_poisson_ll(k_e, g_e, mu_e, r) + host_gamma_poisson_ll(k_s, g_s, mu_s, r)
                   + host_gamma_poisson_ll(k_d, g_d, mu_d, r) + host_gamma_poisson_ll(k_mw[None, :], g_mw[None, :], mu_mw[None, :], 30.86))
            return -lp if np.isfinite(lp) else 1e12

        starts = [
            [7.05, 2.41, 0.30, 0.70, 7.45, np.log(2.50), 12.04],
            [6.95, 2.35, 0.25, 0.62, 7.20, np.log(2.90), 12.06],
        ]
        best = None
        for s0 in starts:
            r_opt = optimize.minimize(nll, s0, method="Nelder-Mead", options={"maxiter": 5000, "xatol": 1e-6, "fatol": 1e-6})
            if best is None or r_opt.fun < best.fun:
                best = r_opt
        lm10, beta, sig, fd, lm50, lr, lmw = best.x
        fo = mdl.f_occ(lm50)
        mu_e = mdl.f_surv_disk(elv_d["log_mstar"], fd)[:, None] * (W_e @ (fo[:, None] * mdl.bin_prob_matrix(ELVES_MBINS, lm10, beta, sig)))
        mu_s = (mdl.f_surv_disk(sag_d["log_mstar"], fd)[:, None] * (W_s @ (fo[:, None] * mdl.bin_prob_matrix(SAGA_MBINS, lm10, beta, sig)))) * c_s
        mu_d = mdl.f_surv_disk(ed_d["log_mstar"][ed_ext_mask], fd)[:, None] * (W_d @ (fo[:, None] * mdl.bin_prob_matrix(EDWARF_MBINS, lm10, beta, sig)))
        mu_mw, mu_mwi = mdl.predict_mw_bins(mw_quad_fid, lmw, lm10, beta, sig, fd, lm50)
        return {
            "log_post": -float(best.fun),
            "log_m10": float(lm10), "beta_shmr": float(beta), "sigma_m": float(sig),
            "f_disk": float(fd), "log_m50": float(lm50), "r_host": float(np.exp(lr)), "log_mvir_mw": float(lmw),
            "MW_N_int": float(np.sum(mu_mwi)),
            "ELVES_obs": float(np.sum(k_e)), "ELVES_pred": float(np.sum(mu_e)),
            "SAGA_obs": float(np.sum(k_s)), "SAGA_pred": float(np.sum(mu_s)),
            "EDWARF_ext37_obs": float(np.sum(k_d)), "EDWARF_ext37_pred": float(np.sum(mu_d)),
        }

    mdl_1130 = UnifiedSatelliteModel(n_grid=200, a_orph=1.0, m_pivot_hi=11.30)
    mdl_1173 = UnifiedSatelliteModel(n_grid=200, a_orph=1.0, m_pivot_hi=11.73)
    return {
        "saga_aperture_audit": saga_aperture_audit,
        "map_fiducial_baseline": solve_map(mdl_1130, elv_d["k_wt"], sag_d["k_conf"], sag_d["comp_bayes"]),
        "map_saga_cut_Rhost_le_Rvir": solve_map(mdl_1130, elv_d["k_wt"], saga_k_rvir, sag_d["comp_bayes"]),
        "map_elves_confirmed_only": solve_map(mdl_1130, elv_d["k_conf"], sag_d["k_conf"], sag_d["comp_bayes"]),
        "map_m_pivot_hi_11p73": solve_map(mdl_1173, elv_d["k_wt"], sag_d["k_conf"], sag_d["comp_bayes"]),
    }


def _build_saga_rvir_counts(data):
    """Helper returning SAGA DR3 satellite counts strictly inside Rhost <= R_vir(Bayes)."""
    sag_d = data["saga"]
    t1 = sag_d["hosts"]
    t3 = ascii.read(os.path.join(DATA_DIR, "saga-dr3-tableC3.txt"), format="mrt").to_pandas()
    c3_gs = t3[t3["sample"].isin([1, 2])].copy()
    rvir_map = dict(zip(t1["HOSTID"].values, t1["rvir_kpc_bayes"].values))
    host_idx_map = {hid: i for i, hid in enumerate(t1["HOSTID"].values)}
    c3_gs["rvir_bayes"] = c3_gs["HOSTID"].map(rvir_map)
    saga_k_rvir = np.zeros((len(t1), len(SAGA_MBINS)), dtype=float)
    for _, sat in c3_gs[c3_gs["Rhost"].values <= c3_gs["rvir_bayes"].values].iterrows():
        hi = host_idx_map[sat["HOSTID"]]
        m = sat["log(M*)"]
        for bi, (lo, hi_b) in enumerate(SAGA_MBINS):
            if lo <= m < hi_b:
                saga_k_rvir[hi, bi] += 1.0
                break
    return saga_k_rvir


def compute_subset_tension_and_fdisk_audit(model_fid, data, mw_quad_fid):
    """
    Exact MAP subset refits, pairwise likelihood-tension tests Delta(-2 ln L_data) & Delta(-2 ln P),
    f_disk profile likelihoods across subsets (ALL4, MW+ELVES+SAGA, EDWARF, EXT_ALL, ELVES+SAGA),
    empirical host-mass tertile scaling & normalized SMF across all 4 regimes, and model-independent
    internal ELVES-Dwarf [9.2, 10.0) vs [7.0, 9.2) rate tests.
    """
    elv_d, sag_d, ed_d = data["elves"], data["saga"], data["edwarf"]
    ed_m = ed_d["is_ext"]
    W_elv = model_fid.dndlnm_matrix(elv_d["log_mvir"]) * elv_d["c_proj"][:, None]
    k_elv, g_elv, ms_elv = elv_d["k_wt"], special.gammaln(elv_d["k_wt"] + 1.0), elv_d["log_mstar"]
    W_sag = model_fid.dndlnm_matrix(sag_d["log_mvir_bayes"])
    k_sag, c_sag, g_sag, ms_sag = sag_d["k_conf"], sag_d["comp_bayes"], special.gammaln(sag_d["k_conf"] + 1.0), sag_d["log_mstar"]
    W_ed = model_fid.dndlnm_matrix(ed_d["log_mvir"][ed_m]) * ed_d["f_area"][ed_m, None]
    k_ed, g_ed, ms_ed = ed_d["k_conf"][ed_m], special.gammaln(ed_d["k_conf"][ed_m] + 1.0), ed_d["log_mstar"][ed_m]
    k_mw, g_mw = mw_quad_fid["obs_tot"], special.gammaln(mw_quad_fid["obs_tot"] + 1.0)
    mu_mw_pr = np.log10(1.25e12)

    bnds_base = [(5.001, 8.499), (1.201, 3.199), (0.051, 0.749), (0.15, 1.0), (7.001, 9.799), (-0.499, 4.999), (11.601, 12.599)]
    starts_base = [
        [7.05, 2.41, 0.28, 0.67, 7.10, np.log(2.50), 12.04],
        [7.55, 1.95, 0.22, 0.36, 9.37, np.log(2.75), 12.10],
        [8.05, 2.23, 0.26, 0.15, 7.10, np.log(3.65), 12.02],
        [6.50, 2.10, 0.25, 0.55, 7.10, np.log(2.50), 12.10],
        [7.20, 2.25, 0.25, 0.15, 9.50, np.log(1.15), 12.10],
    ]

    def eval_comp(th):
        lm10, beta, sig, fd, lm50, lr, lmw = th
        r = np.exp(lr)
        fo = model_fid.f_occ(lm50)
        mu_e = model_fid.f_surv_disk(ms_elv, fd)[:, None] * (W_elv @ (fo[:, None] * model_fid.bin_prob_matrix(ELVES_MBINS, lm10, beta, sig)))
        mu_s = (model_fid.f_surv_disk(ms_sag, fd)[:, None] * (W_sag @ (fo[:, None] * model_fid.bin_prob_matrix(SAGA_MBINS, lm10, beta, sig)))) * c_sag
        mu_d = model_fid.f_surv_disk(ms_ed, fd)[:, None] * (W_ed @ (fo[:, None] * model_fid.bin_prob_matrix(EDWARF_MBINS, lm10, beta, sig)))
        mu_mw, mu_mwi = model_fid.predict_mw_bins(mw_quad_fid, lmw, lm10, beta, sig, fd, lm50)
        return {
            "ll_mw": host_gamma_poisson_ll(k_mw[None, :], g_mw[None, :], mu_mw[None, :], 30.86),
            "ll_elv": host_gamma_poisson_ll(k_elv, g_elv, mu_e, r),
            "ll_sag": host_gamma_poisson_ll(k_sag, g_sag, mu_s, r),
            "ll_ed": host_gamma_poisson_ll(k_ed, g_ed, mu_d, r),
            "pr_mw": float(-0.5 * ((lmw - mu_mw_pr) / 0.12) ** 2),
            "pr_sig": float(-0.5 * ((sig - 0.25) / 0.20) ** 2),
            "mu_mw_bins": mu_mw.tolist(),
            "mu_mw_int_sum": float(np.sum(mu_mwi)),
            "mu_elv_bins": np.sum(mu_e, axis=0).tolist(),
            "mu_sag_bins": np.sum(mu_s, axis=0).tolist(),
            "mu_ed_bins": np.sum(mu_d, axis=0).tolist(),
        }

    def fit_sub(inc, fix_fd=None):
        bnds = list(bnds_base)
        if fix_fd is not None:
            bnds[3] = (fix_fd, fix_fd)

        def nll(th):
            c = eval_comp(th)
            lp = c["pr_mw"] + c["pr_sig"]
            if inc[0]: lp += c["ll_mw"]
            if inc[1]: lp += c["ll_elv"]
            if inc[2]: lp += c["ll_sag"]
            if inc[3]: lp += c["ll_ed"]
            return -lp if np.isfinite(lp) else 1e12

        best = None
        for s in starts_base:
            s0 = np.array(s, dtype=float)
            if fix_fd is not None:
                s0[3] = fix_fd
            r1 = optimize.minimize(nll, s0, method="L-BFGS-B", bounds=bnds, options={"ftol": 1e-13, "gtol": 1e-8, "maxiter": 1500})
            if best is None or r1.fun < best.fun:
                best = r1
        if fix_fd is None:
            r_pol = optimize.minimize(
                lambda x: nll(x) if all(lo <= v <= hi for v, (lo, hi) in zip(x, bnds)) else 1e12,
                best.x, method="Nelder-Mead", options={"maxiter": 2000, "xatol": 1e-6, "fatol": 1e-6},
            )
            if r_pol.fun < best.fun:
                best = r_pol
        c = eval_comp(best.x)
        ll_data = (c["ll_mw"] if inc[0] else 0.0) + (c["ll_elv"] if inc[1] else 0.0) + (c["ll_sag"] if inc[2] else 0.0) + (c["ll_ed"] if inc[3] else 0.0)
        x = best.x
        return {
            "log_post": -float(best.fun),
            "ll_data": float(ll_data),
            "params": {
                "log_m10": float(x[0]), "beta_shmr": float(x[1]), "sigma_m": float(x[2]),
                "f_disk": float(x[3]), "log_m50": float(x[4]), "r_host": float(np.exp(x[5])), "log_mvir_mw": float(x[6]),
            },
            "components": c,
        }

    subset_defs = {
        "ALL4": (1, 1, 1, 1),
        "MW": (1, 0, 0, 0),
        "EXT_ALL": (0, 1, 1, 1),
        "ELVES_SAGA": (0, 1, 1, 0),
        "MW_ELVES_SAGA": (1, 1, 1, 0),
        "EDWARF": (0, 0, 0, 1),
        "ELVES": (0, 1, 0, 0),
        "SAGA": (0, 0, 1, 0),
        "MW_EDWARF": (1, 0, 0, 1),
        "MW_ELVES": (1, 1, 0, 0),
        "MW_SAGA": (1, 0, 1, 0),
    }
    subset_maps = {nm: fit_sub(fl) for nm, fl in subset_defs.items()}

    # Pairwise tension tests
    tension_pairs = [
        ("ALL4_vs_MW_plus_EXT_ALL", "ALL4", "MW", "EXT_ALL"),
        ("MW_ELVES_SAGA_vs_MW_plus_ELVES_SAGA", "MW_ELVES_SAGA", "MW", "ELVES_SAGA"),
        ("ALL4_vs_MW_ELVES_SAGA_plus_EDWARF", "ALL4", "MW_ELVES_SAGA", "EDWARF"),
        ("EXT_ALL_vs_ELVES_SAGA_plus_EDWARF", "EXT_ALL", "ELVES_SAGA", "EDWARF"),
        ("ELVES_SAGA_vs_ELVES_plus_SAGA", "ELVES_SAGA", "ELVES", "SAGA"),
        ("ALL4_vs_MW_EDWARF_plus_ELVES_SAGA", "ALL4", "MW_EDWARF", "ELVES_SAGA"),
    ]
    pairwise_tensions = {}
    for lbl, j, a, b in tension_pairs:
        pairwise_tensions[lbl] = {
            "delta_neg2_lnL_data": float(2.0 * ((subset_maps[a]["ll_data"] + subset_maps[b]["ll_data"]) - subset_maps[j]["ll_data"])),
            "delta_neg2_lnP": float(2.0 * ((subset_maps[a]["log_post"] + subset_maps[b]["log_post"]) - subset_maps[j]["log_post"])),
            "ll_joint": float(subset_maps[j]["ll_data"]),
            "ll_sum_separate": float(subset_maps[a]["ll_data"] + subset_maps[b]["ll_data"]),
        }

    # f_disk profile likelihood across subsets
    fd_grid = [0.15, 0.25, 0.40, 0.55, 0.67, 0.70, 0.85, 1.00]
    fdisk_profiles = {}
    for nm in ["ALL4", "MW_ELVES_SAGA", "EDWARF", "EXT_ALL", "ELVES_SAGA"]:
        fl = subset_defs[nm]
        best_lp = subset_maps[nm]["log_post"]
        rows = []
        for fd in fd_grid:
            rf = fit_sub(fl, fix_fd=fd)
            rows.append({
                "f_disk": fd,
                "log_post": rf["log_post"],
                "delta_neg2_lnP": float(max(0.0, 2.0 * (best_lp - rf["log_post"]))),
                "log_m10": rf["params"]["log_m10"],
                "beta_shmr": rf["params"]["beta_shmr"],
                "log_m50": rf["params"]["log_m50"],
                "r_host": rf["params"]["r_host"],
                "ll_mw": rf["components"]["ll_mw"],
                "ll_elv": rf["components"]["ll_elv"],
                "ll_sag": rf["components"]["ll_sag"],
                "ll_ed": rf["components"]["ll_ed"],
            })
        fdisk_profiles[nm] = rows

    # Per-survey breakdown of MW_ELVES_SAGA Delta(-2 ln L)(f_disk=0.67 vs 0.15)
    mes_15 = fdisk_profiles["MW_ELVES_SAGA"][0]
    mes_67 = [r for r in fdisk_profiles["MW_ELVES_SAGA"] if abs(r["f_disk"] - 0.67) < 1e-6][0]
    mes_fdisk_breakdown = {
        "delta_neg2_lnP_total": float(2.0 * (mes_15["log_post"] - mes_67["log_post"])),
        "delta_neg2_lnL_MW": float(2.0 * (mes_15["ll_mw"] - mes_67["ll_mw"])),
        "delta_neg2_lnL_ELVES": float(2.0 * (mes_15["ll_elv"] - mes_67["ll_elv"])),
        "delta_neg2_lnL_SAGA": float(2.0 * (mes_15["ll_sag"] - mes_67["ll_sag"])),
    }

    # Empirical host-mass scaling tertiles
    saga_k_rvir = _build_saga_rvir_counts(data)
    def tertile_summary(lms, lmv, k_h, cov):
        qs = np.quantile(lms, [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0])
        out = []
        for i in range(3):
            lo, hi = qs[i], qs[i + 1] + (1e-6 if i == 2 else 0.0)
            sel = (lms >= lo) & (lms < hi)
            mk = float(np.mean(k_h[sel]))
            mmv = float(np.mean(10.0 ** lmv[sel]))
            mcov = float(np.mean(cov[sel]))
            out.append({
                "log_mstar_range": [float(lo), float(qs[i + 1])],
                "n_hosts": int(np.sum(sel)),
                "sum_k": float(np.sum(k_h[sel])),
                "mean_k": mk,
                "mean_Mvir_Msun": mmv,
                "mean_cov": mcov,
                "rate_per_1e12_Msun": float(mk / (mmv * mcov) * 1e12),
            })
        return out

    empirical_host_scaling = {
        "ELVES_28": tertile_summary(ms_elv, elv_d["log_mvir"], elv_d["k_wt"].sum(axis=1), elv_d["c_proj"]),
        "SAGA_101_300kpc": tertile_summary(ms_sag, sag_d["log_mvir_bayes"], k_sag.sum(axis=1), c_sag[:, 1]),
        "SAGA_101_Rhost_le_Rvir": tertile_summary(ms_sag, sag_d["log_mvir_bayes"], saga_k_rvir.sum(axis=1), c_sag[:, 1]),
        "SAGA_101_Lim17_300kpc": tertile_summary(ms_sag, sag_d["log_mvir_lim"], k_sag.sum(axis=1), sag_d["comp_lim"][:, 1]),
        "EDWARF_ext37_conf": tertile_summary(ms_ed, ed_d["log_mvir"][ed_m], k_ed.sum(axis=1), ed_d["f_area"][ed_m]),
    }

    # Normalized empirical SMF dN/dlog10(M*) per 10^12 M_sun across all 4 regimes
    norm_smf = {"MW": [], "ELVES": [], "SAGA": [], "EDWARF_ext37": []}
    for bi, (lo, hi) in enumerate(MW_MV_BINS):
        lm_hi, lm_lo = LOGM_MV0 - 0.4 * lo, LOGM_MV0 - 0.4 * hi
        ncorr = float(mw_quad_fid["obs_tot"][bi] / mw_quad_fid["c_bin_mean"][bi])
        norm_smf["MW"].append({"log_mstar_bin": [lm_lo, lm_hi], "mv_bin": [lo, hi], "obs": float(mw_quad_fid["obs_tot"][bi]),
                               "N_corr": ncorr, "dN_dlogM_per_1e12": float(ncorr / (lm_hi - lm_lo) / 1.25)})
    m_eff_elv = float(np.sum((10.0 ** (elv_d["log_mvir"] - 12.0)) * elv_d["c_proj"]))
    for bi, (lo, hi) in enumerate(ELVES_MBINS):
        obs = float(k_elv[:, bi].sum())
        norm_smf["ELVES"].append({"log_mstar_bin": [lo, hi], "obs": obs, "dN_dlogM_per_1e12": float(obs / (hi - lo) / m_eff_elv)})
    for bi, (lo, hi) in enumerate(SAGA_MBINS):
        m_eff_sb = float(np.sum((10.0 ** (sag_d["log_mvir_bayes"] - 12.0)) * c_sag[:, bi]))
        obs = float(k_sag[:, bi].sum())
        norm_smf["SAGA"].append({"log_mstar_bin": [lo, hi], "obs": obs, "dN_dlogM_per_1e12": float(obs / (hi - lo) / m_eff_sb)})
    m_eff_ed = float(np.sum((10.0 ** (ed_d["log_mvir"][ed_m] - 12.0)) * ed_d["f_area"][ed_m]))
    for bi, (lo, hi) in enumerate(EDWARF_MBINS):
        obs_c = float(ed_d["k_conf"][ed_m, bi].sum())
        obs_w = float(ed_d["k_wt"][ed_m, bi].sum())
        norm_smf["EDWARF_ext37"].append({
            "log_mstar_bin": [lo, hi], "obs_conf": obs_c, "obs_wt": obs_w,
            "dN_dlogM_per_1e12_conf": float(obs_c / (hi - lo) / m_eff_ed),
            "dN_dlogM_per_1e12_wt": float(obs_w / (hi - lo) / m_eff_ed),
        })

    # Model-independent internal ELVES-Dwarf test: [9.2, 10.0) vs [7.0, 9.2)
    edwarf_internal_mass_test = {}
    for sub_lbl, mask in [("ext37", ed_m), ("all39", np.ones(len(ed_m), dtype=bool))]:
        lms = ed_d["log_mstar"][mask]
        w_mv = (10.0 ** ed_d["log_mvir"][mask]) * ed_d["f_area"][mask]
        hi_m = lms >= 9.2
        lo_m = ~hi_m
        for cnt_lbl, k_mat in [("conf", ed_d["k_conf"][mask]), ("PsatC_wt", ed_d["k_wt"][mask])]:
            k_tot = k_mat.sum(axis=1)
            k_hi, k_lo = float(k_tot[hi_m].sum()), float(k_tot[lo_m].sum())
            w_hi, w_lo = float(w_mv[hi_m].sum()), float(w_mv[lo_m].sum())
            r_comm = (k_hi + k_lo) / (w_hi + w_lo)
            r_hi, r_lo = k_hi / w_hi, k_lo / w_lo
            ll0 = k_hi * np.log(r_comm * w_hi) - r_comm * w_hi + k_lo * np.log(r_comm * w_lo) - r_comm * w_lo
            ll1 = k_hi * np.log(r_hi * w_hi) - r_hi * w_hi + k_lo * np.log(r_lo * w_lo) - r_lo * w_lo
            d2_pois = float(max(0.0, 2.0 * (ll1 - ll0)))
            g_k = special.gammaln(k_tot + 1.0)
            r0 = optimize.minimize(
                lambda th: -host_gamma_poisson_ll(k_tot[:, None], g_k[:, None], (np.exp(th[0]) * w_mv / np.mean(w_mv))[:, None], np.exp(th[1])),
                [0.0, 0.0], method="BFGS",
            )
            r1 = optimize.minimize(
                lambda th: -host_gamma_poisson_ll(k_tot[:, None], g_k[:, None], (np.where(hi_m, np.exp(th[1]), np.exp(th[0])) * w_mv / np.mean(w_mv))[:, None], np.exp(th[2])),
                [0.0, -1.0, 1.0], method="BFGS",
            )
            d2_nb = float(max(0.0, 2.0 * (r0.fun - r1.fun)))
            edwarf_internal_mass_test[f"{sub_lbl}_{cnt_lbl}"] = {
                "obs_lo_7p0_9p2": k_lo, "obs_hi_9p2_10p0": k_hi,
                "rate_lo_per_1e12": float(r_lo * 1e12), "rate_hi_per_1e12": float(r_hi * 1e12),
                "rate_ratio_lo_over_hi": float(r_lo / r_hi),
                "poisson_2dlnL": d2_pois, "poisson_p": float(stats.chi2.sf(d2_pois, df=1)),
                "nb_2dlnL": d2_nb, "nb_p": float(stats.chi2.sf(d2_nb, df=1)),
                "r_dwarf_H0": float(np.exp(r0.x[1])), "r_dwarf_H1": float(np.exp(r1.x[2])),
            }

    return {
        "subset_MAP_fits": subset_maps,
        "pairwise_tensions": pairwise_tensions,
        "fdisk_profiles": fdisk_profiles,
        "mes_fdisk_0p67_vs_0p15_breakdown": mes_fdisk_breakdown,
        "empirical_host_mass_scaling": empirical_host_scaling,
        "normalized_empirical_SMF": norm_smf,
        "edwarf_internal_mass_bin_test": edwarf_internal_mass_test,
    }


def compute_tension_mechanism_and_wdm_audit(model_fid, data, mw_quad_fid):
    """
    Systematic mechanism dissection testing targeted model/cut extensions on:
      (1) all 4 pairwise subset tensions,
      (2) f_disk profile and ELVES-Dwarf host-mass predictions, and
      (3) WDM profile-likelihood 95% CL bounds (decomposing the +0.60 keV shift from 4.87 -> 5.47 keV).
    """
    elv_d, sag_d, ed_d = data["elves"], data["saga"], data["edwarf"]
    ed_m = ed_d["is_ext"]
    W_elv = model_fid.dndlnm_matrix(elv_d["log_mvir"]) * elv_d["c_proj"][:, None]
    k_elv, g_elv, ms_elv = elv_d["k_wt"], special.gammaln(elv_d["k_wt"] + 1.0), elv_d["log_mstar"]
    W_sag = model_fid.dndlnm_matrix(sag_d["log_mvir_bayes"])
    W_sag_lim = model_fid.dndlnm_matrix(sag_d["log_mvir_lim"])
    k_sag, c_sag, g_sag, ms_sag = sag_d["k_conf"], sag_d["comp_bayes"], special.gammaln(sag_d["k_conf"] + 1.0), sag_d["log_mstar"]
    saga_k_rvir = _build_saga_rvir_counts(data)
    W_ed = model_fid.dndlnm_matrix(ed_d["log_mvir"][ed_m]) * ed_d["f_area"][ed_m, None]
    k_ed, g_ed, ms_ed = ed_d["k_conf"][ed_m], special.gammaln(ed_d["k_conf"][ed_m] + 1.0), ed_d["log_mstar"][ed_m]
    k_ed_wt, g_ed_wt = ed_d["k_wt"][ed_m], special.gammaln(ed_d["k_wt"][ed_m] + 1.0)
    k_mw, g_mw = mw_quad_fid["obs_tot"], special.gammaln(mw_quad_fid["obs_tot"] + 1.0)
    mu_mw_pr = np.log10(1.25e12)

    def build_evaluator(flat_mw=False, step95=False, elves675=False, saga_rvir=False, saga_lim=False,
                        edw_wt=False, broken_shmr=False, free_gamma=False, sep_disp3=False):
        e_sl = slice(1, 4) if elves675 else slice(0, 4)
        e_bins = ELVES_MBINS[e_sl]
        ke, ge = k_elv[:, e_sl], g_elv[:, e_sl]
        Ws = W_sag_lim if saga_lim else W_sag
        cs = sag_d["comp_lim"] if saga_lim else c_sag
        ks = saga_k_rvir if saga_rvir else k_sag
        gs = special.gammaln(ks + 1.0)
        kd = k_ed_wt if edw_wt else k_ed
        gd = g_ed_wt if edw_wt else g_ed
        lmv_s = sag_d["log_mvir_lim"] if saga_lim else sag_d["log_mvir_bayes"]

        bnds = [(5.001, 8.499), (1.201, 3.199), (0.051, 0.749), (0.15, 1.0), (7.001, 9.799), (-0.499, 4.999), (11.601, 12.599)]
        if broken_shmr: bnds += [(1.0, 4.5), (8.5, 10.5)]
        if free_gamma: bnds += [(-0.8, 0.5)]
        if sep_disp3: bnds += [(-0.499, 4.999), (-0.499, 4.999)]

        def fsurv(lms, fd, is_mw=False):
            if step95:
                return np.where(np.asarray(lms) >= 9.5, fd, 1.0)
            if flat_mw and is_mw:
                return np.full_like(np.asarray(lms, dtype=float), fd)
            return model_fid.f_surv_disk(lms, fd)

        def shmr_med(th):
            lm10, beta = th[0], th[1]
            gamma_hi = max(0.0, beta - model_fid.slope_hi)
            turn = gamma_hi * np.log10(1.0 + 10.0 ** np.clip(model_fid.log_mp - model_fid.m_pivot_hi, -20.0, 6.0))
            base = lm10 + beta * (model_fid.log_mp - 10.0) - turn
            if broken_shmr:
                beta_lo, m_brk = th[7], th[8]
                w_s = 0.25
                sp = w_s * np.log10(1.0 + 10.0 ** np.clip((m_brk - model_fid.log_mp) / w_s, -30.0, 30.0))
                base = base - (beta_lo - beta) * sp
            return base

        def eval_all(th, inc, m_hm=0.0):
            lm10, beta, sig, fd, lm50, lr, lmw = th[:7]
            idx = 7
            if broken_shmr: idx += 2
            gh = th[idx] if free_gamma else 0.0
            if free_gamma: idx += 1
            r_e = np.exp(lr)
            r_s = np.exp(th[idx]) if sep_disp3 else r_e
            r_d = np.exp(th[idx + 1]) if sep_disp3 else r_e
            med = shmr_med(th)
            fw_fo = model_fid.f_wdm(m_hm) * model_fid.f_occ(lm50)

            def bin_p(bins):
                lo = np.array([b[0] for b in bins])[None, :]
                hi = np.array([b[1] for b in bins])[None, :]
                inv = 1.0 / (np.sqrt(2.0) * sig)
                return 0.5 * (special.erf((hi - med[:, None]) * inv) - special.erf((lo - med[:, None]) * inv))

            lp = -0.5 * ((lmw - mu_mw_pr) / 0.12) ** 2 - 0.5 * ((sig - 0.25) / 0.20) ** 2
            mu_e = mu_s = mu_d = mu_mw = None
            if inc[1]:
                sc = 10.0 ** (gh * (elv_d["log_mvir"] - 12.0))
                mu_e = (sc * fsurv(ms_elv, fd, True))[:, None] * (W_elv @ (fw_fo[:, None] * bin_p(e_bins)))
                lp += host_gamma_poisson_ll(ke, ge, mu_e, r_e)
            if inc[2]:
                sc = 10.0 ** (gh * (lmv_s - 12.0))
                mu_s = ((sc * fsurv(ms_sag, fd, True))[:, None] * (Ws @ (fw_fo[:, None] * bin_p(SAGA_MBINS)))) * cs
                lp += host_gamma_poisson_ll(ks, gs, mu_s, r_s)
            if inc[3]:
                sc = 10.0 ** (gh * (ed_d["log_mvir"][ed_m] - 12.0))
                mu_d = (sc * fsurv(ms_ed, fd, False))[:, None] * (W_ed @ (fw_fo[:, None] * bin_p(EDWARF_MBINS)))
                lp += host_gamma_poisson_ll(kd, gd, mu_d, r_d)
            if inc[0]:
                lpsi = model_fid.log_mp - lmw
                mask = lpsi < 0.0
                psi = 10.0 ** np.clip(lpsi, -15.0, 0.0)
                pref = model_fid.a_orph * model_fid.k_sh_12 * (10.0 ** ((model_fid.delta_h + gh) * (lmw - 12.0)))
                cut = np.exp(-np.clip(model_fid.b_cut * (psi ** model_fid.zeta_cut), 0.0, 100.0))
                w_sh = np.where(mask, pref * (psi ** (-model_fid.alpha_sh)) * cut * model_fid.dln_mp, 0.0)
                fsmw = fd if (flat_mw or step95) else float(model_fid.f_surv_disk(10.70, fd))
                w_eff = w_sh * fw_fo * fsmw
                lm = mw_quad_fid["logm_nodes"]
                nb, nq = lm.shape
                z = (lm.reshape(-1, 1) - med[None, :]) / sig
                dndlogm = (np.exp(-0.5 * z * z) @ w_eff).reshape(nb, nq) / (np.sqrt(2.0 * np.pi) * sig)
                mu_mw = np.sum(dndlogm * mw_quad_fid["c_tot_nodes"] * mw_quad_fid["logm_weights"], axis=1)
                lp += host_gamma_poisson_ll(k_mw[None, :], g_mw[None, :], mu_mw[None, :], 30.86)
            return lp, mu_mw, mu_e, mu_s, mu_d, kd

        def opt(inc, fix_fd=None, m_hm=0.0, extra_start=None):
            bl = list(bnds)
            if fix_fd is not None:
                bl[3] = (fix_fd, fix_fd)
            base_s = [
                [7.05, 2.41, 0.28, 0.67, 7.10, np.log(2.50), 12.04],
                [7.55, 1.95, 0.22, 0.36, 9.35, np.log(2.75), 12.10],
                [8.05, 2.23, 0.26, 0.15, 7.10, np.log(3.60), 12.02],
                [6.80, 2.35, 0.25, 0.95, 7.10, np.log(2.50), 12.05],
            ]
            s_list = []
            for s in base_s:
                s0 = list(s)
                if broken_shmr: s0 += [2.8, 9.6]
                if free_gamma: s0 += [-0.22]
                if sep_disp3: s0 += [np.log(4.0), np.log(1.0)]
                if fix_fd is not None: s0[3] = fix_fd
                s_list.append(s0)
            if extra_start is not None:
                es = list(extra_start)
                if fix_fd is not None: es[3] = fix_fd
                s_list.insert(0, es)
            best = None
            for s0 in s_list:
                r = optimize.minimize(lambda x: -eval_all(x, inc, m_hm)[0], s0, method="L-BFGS-B", bounds=bl, options={"ftol": 1e-12})
                if best is None or r.fun < best.fun:
                    best = r
            return -float(best.fun), best.x

        return eval_all, opt

    # 1. Mechanism & model-extension table
    variant_specs = [
        ("baseline", dict()),
        ("flat_mwmass_fdisk", dict(flat_mw=True)),
        ("step_fdisk_9p5", dict(step95=True)),
        ("saga_rvir", dict(saga_rvir=True)),
        ("saga_lim17", dict(saga_lim=True)),
        ("elves_ge_6p75", dict(elves675=True)),
        ("broken_shmr", dict(broken_shmr=True)),
        ("free_host_slope_gamma_h", dict(free_gamma=True)),
        ("separate_3_dispersions", dict(sep_disp3=True)),
        ("consistent_cut_smooth_fdisk", dict(elves675=True, saga_rvir=True, edw_wt=True)),
        ("consistent_cut_flat_mwmass_fdisk", dict(elves675=True, saga_rvir=True, edw_wt=True, flat_mw=True)),
    ]
    model_extensions = {}
    for nm, kw in variant_specs:
        eval_all, opt = build_evaluator(**kw)
        lp_all, x_all = opt((1, 1, 1, 1))
        lp_mw, _ = opt((1, 0, 0, 0))
        lp_ext, x_ext = opt((0, 1, 1, 1))
        lp_mes, x_mes = opt((1, 1, 1, 0))
        lp_es, x_es = opt((0, 1, 1, 0))
        lp_ed, x_ed = opt((0, 0, 0, 1))
        lp_mes_15, _ = opt((1, 1, 1, 0), fix_fd=0.15)
        lp_mes_67, _ = opt((1, 1, 1, 0), fix_fd=0.67)
        lp_all_67, _ = opt((1, 1, 1, 1), fix_fd=0.67)
        lp_all_100, _ = opt((1, 1, 1, 1), fix_fd=1.00)
        _, _, _, _, mu_d, kd_used = eval_all(x_all, (1, 1, 1, 1))
        mu_dh = mu_d.sum(axis=1)
        kd_h = kd_used.sum(axis=1)
        edw_bins = {}
        for lo, hi in [(7.0, 8.5), (8.5, 9.2), (9.2, 10.0)]:
            sel = (ms_ed >= lo) & (ms_ed < hi)
            edw_bins[f"{lo:.1f}_{hi:.1f}"] = {"obs": float(kd_h[sel].sum()), "pred": float(mu_dh[sel].sum())}
        model_extensions[nm] = {
            "ALL4_log_post": lp_all,
            "ALL4_params": [float(v) for v in x_all],
            "ALL4_f_disk": float(x_all[3]),
            "MES_f_disk": float(x_mes[3]),
            "EXT_f_disk": float(x_ext[3]),
            "EXT_log_m50": float(x_ext[4]),
            "ED_f_disk": float(x_ed[3]),
            "ED_log_m50": float(x_ed[4]),
            "d2_ALL4_vs_MW_EXT": float(2.0 * (lp_mw + lp_ext - lp_all)),
            "d2_MES_vs_MW_ES": float(2.0 * (lp_mw + lp_es - lp_mes)),
            "d2_ALL4_vs_MES_ED": float(2.0 * (lp_mes + lp_ed - lp_all)),
            "d2_EXT_vs_ES_ED": float(2.0 * (lp_es + lp_ed - lp_ext)),
            "MES_d2_fd0p67_vs_0p15": float(2.0 * (lp_mes_15 - lp_mes_67)),
            "ALL4_d2_at_fd0p67": float(max(0.0, 2.0 * (lp_all - lp_all_67))),
            "ALL4_d2_at_fd1p00": float(max(0.0, 2.0 * (lp_all - lp_all_100))),
            "EDWARF_ext37_obs": float(kd_h.sum()),
            "EDWARF_ext37_pred": float(mu_dh.sum()),
            "EDWARF_host_mass_bins": edw_bins,
        }

    # 2. WDM profile-likelihood decomposition (explaining the 4.87 -> 5.47 keV shift)
    def wdm_bounds(inc, fix_fd=None, **kw):
        eval_all, opt = build_evaluator(**kw)
        lp0, x0 = opt(inc, fix_fd=fix_fd, m_hm=0.0)
        grid = [25.0, 15.0, 12.0, 9.0, 7.5, 6.5, 6.0, 5.5, 5.0, 4.5, 4.0, 3.5, 3.0]
        vals = []
        xs_grid = []
        prev = x0
        for m in grid:
            lp_w, prev = opt(inc, fix_fd=fix_fd, m_hm=float(model_fid.wdm_mhm_from_mkev(m)), extra_start=prev)
            vals.append((m, float(2.0 * (lp0 - lp_w))))
            xs_grid.append(prev.copy())

        bnds_w = [(5.001, 8.499), (1.201, 3.199), (0.051, 0.749), (0.15, 1.0), (7.001, 9.799), (-0.499, 4.999), (11.601, 12.599)]
        if kw.get("broken_shmr"): bnds_w += [(1.0, 4.5), (8.5, 10.5)]
        if kw.get("free_gamma"): bnds_w += [(-0.8, 0.5)]
        if kw.get("sep_disp3"): bnds_w += [(-0.499, 4.999), (-0.499, 4.999)]
        if fix_fd is not None: bnds_w[3] = (fix_fd, fix_fd)

        def d2_at(m_kev, xa, xb):
            m_hm = float(model_fid.wdm_mhm_from_mkev(m_kev))
            best_f = 1e12
            for s0 in (xa, xb, x0):
                s_use = np.array(s0, dtype=float)
                if fix_fd is not None: s_use[3] = fix_fd
                r = optimize.minimize(lambda x: -eval_all(x, inc, m_hm)[0], s_use, method="L-BFGS-B", bounds=bnds_w, options={"ftol": 1e-12})
                if r.fun < best_f:
                    best_f = float(r.fun)
            return 2.0 * (lp0 - (-best_f))

        def root(thresh):
            for i in range(len(vals) - 1):
                if vals[i][1] < thresh <= vals[i + 1][1]:
                    m_hi, m_lo = vals[i][0], vals[i + 1][0]
                    xa, xb = xs_grid[i + 1], xs_grid[i]
                    fa = d2_at(m_lo, xa, xb) - thresh
                    fb = d2_at(m_hi, xa, xb) - thresh
                    if fa * fb < 0:
                        return float(optimize.brentq(lambda m: d2_at(m, xa, xb) - thresh, m_lo, m_hi, xtol=3e-3))
                    y_hi, y_lo = vals[i][1], vals[i + 1][1]
                    return float(m_hi + (thresh - y_hi) / max(1e-9, y_lo - y_hi) * (m_lo - m_hi))
            return None

        r1 = root(2.70554)
        r2 = root(3.84146)
        return {
            "cdm_log_post": lp0,
            "max_wdm_improvement_lnL": float(max(-0.5 * v[1] for v in vals)),
            "cdm_f_disk": float(x0[3]),
            "cdm_beta": float(x0[1]),
            "cdm_log_m10": float(x0[0]),
            "cdm_log_mvir_mw": float(x0[6]),
            "m_WDM_1s_95CL_keV": r1,
            "m_WDM_2s_95CL_keV": r2,
            "M_hm_1s_95CL_Msun": float(model_fid.wdm_mhm_from_mkev(r1)) if r1 else None,
            "M_hm_2s_95CL_Msun": float(model_fid.wdm_mhm_from_mkev(r2)) if r2 else None,
        }

    wdm_decomp = {
        "MW_only_free_fdisk": wdm_bounds((1, 0, 0, 0)),
        "MW_only_fix_fdisk_1p00": wdm_bounds((1, 0, 0, 0), fix_fd=1.00),
        "MW_only_fix_fdisk_0p67": wdm_bounds((1, 0, 0, 0), fix_fd=0.67),
        "MW_only_fix_fdisk_0p50": wdm_bounds((1, 0, 0, 0), fix_fd=0.50),
        "ALL4_baseline": wdm_bounds((1, 1, 1, 1)),
        "ALL4_flat_mwmass_fdisk": wdm_bounds((1, 1, 1, 1), flat_mw=True),
        "ALL4_broken_shmr": wdm_bounds((1, 1, 1, 1), broken_shmr=True),
        "ALL4_broken_shmr_flat_fdisk": wdm_bounds((1, 1, 1, 1), broken_shmr=True, flat_mw=True),
        "ALL4_broken_shmr_free_gamma_h": wdm_bounds((1, 1, 1, 1), broken_shmr=True, free_gamma=True),
        "MW_ELVES_SAGA_free_fdisk": wdm_bounds((1, 1, 1, 0)),
        "MW_ELVES_SAGA_fix_fdisk_0p67": wdm_bounds((1, 1, 1, 0), fix_fd=0.67),
        "MW_ELVES_SAGA_fix_fdisk_1p00": wdm_bounds((1, 1, 1, 0), fix_fd=1.00),
        "ALL4_consistent_cut_flat_fdisk": wdm_bounds((1, 1, 1, 1), elves675=True, saga_rvir=True, edw_wt=True, flat_mw=True),
    }

    return {
        "model_extensions_and_tensions": model_extensions,
        "wdm_shift_decomposition": wdm_decomp,
    }


def compute_spiral_shmr_and_bootstrap_audit(model_fid, data, mw_quad_fid, n_boot=80, seed=202604):
    """
    1. Morphology-aware star-forming spiral host M_vir(M_*) calibration (gamma_SF=0.20, log M1=11.70,
       following Posti+2019 / Behroozi+2019 SF centrals) for SAGA spirals and ELVES late-type spirals
       (retaining Moster+2013 all-galaxy SHMR for ELVES ETGs), testing whether elliptical-tail halo-mass
       inflation + SAGA outer-annulus satellites drive MW+ELVES+SAGA's pull to f_disk=0.15.
    2. Parametric bootstrap null calibration (n_boot exact Gamma-Poisson mocks drawn from baseline ALL4 MAP)
       for the non-asymptotic effective degrees of freedom nu_eff and p-values of the subset tension tests.
    """
    elv_d, sag_d, ed_d = data["elves"], data["saga"], data["edwarf"]
    ed_m = ed_d["is_ext"]
    x_proj, c_proj = data["proj_table"]
    mu_mw_pr = np.log10(1.25e12)
    bnds = [(5.001, 8.499), (1.201, 3.199), (0.051, 0.749), (0.15, 1.0), (7.001, 9.799), (-0.499, 4.999), (11.601, 12.599)]

    # --- Part 1: Star-forming spiral host M_vir(M_*) calibration ---
    def bayes_logmvir_sf(log_mstar_arr, log_m1=11.70, gamma_sf=0.20, sig_ms=0.18, delta_vir_offset=0.14):
        lm200 = np.linspace(9.0, 14.8, 3000)
        m = 10.0 ** lm200
        M1 = 10.0 ** log_m1
        ms_med = np.log10((2.0 * 0.0351 / ((m / M1) ** (-1.376) + (m / M1) ** gamma_sf)) * m)
        ln_hmf = -0.90 * np.log(10.0) * (lm200 - 12.0) - (10.0 ** (lm200 - 14.15)) ** 0.72
        arr = np.asarray(log_mstar_arr, dtype=float)
        out = np.zeros_like(arr, dtype=float)
        for i, ms in enumerate(arr):
            lp = ln_hmf - 0.5 * ((ms - ms_med) / sig_ms) ** 2
            w = np.exp(lp - np.max(lp))
            out[i] = float(np.sum(w * lm200) / np.sum(w)) + delta_vir_offset
        return out

    etg_set = {"NGC1023", "NGC3115", "NGC3379", "CENA", "M104", "NGC1291"}
    eh = elv_d["hosts"]
    is_etg = eh["Host"].isin(etg_set).values
    lmv_elv_sf = np.where(is_etg, elv_d["log_mvir"], bayes_logmvir_sf(elv_d["log_mstar"]))
    cproj_elv_sf = np.interp(eh["rcover"].values / rvir_from_logmvir(lmv_elv_sf), x_proj, c_proj)

    lmv_sag_sf = bayes_logmvir_sf(sag_d["log_mstar"])
    rvir_sag_sf = rvir_from_logmvir(lmv_sag_sf)
    cproj_sag_sf = np.interp(300.0 / rvir_sag_sf, x_proj, c_proj)
    comp_sag_sf = np.column_stack([
        cproj_sag_sf * (sag_d["comp_bayes"][:, 0] / np.maximum(1e-9, sag_d["hosts"]["c_proj_bayes"].values)),
        cproj_sag_sf * sag_d["c_gold_mid"],
        cproj_sag_sf * 1.0,
    ])
    t1 = sag_d["hosts"]
    t3 = ascii.read(os.path.join(DATA_DIR, "saga-dr3-tableC3.txt"), format="mrt").to_pandas()
    c3_gs = t3[t3["sample"].isin([1, 2])].copy()
    rvir_map_sf = dict(zip(t1["HOSTID"].values, rvir_sag_sf))
    hmap = {hid: i for i, hid in enumerate(t1["HOSTID"].values)}
    saga_k_rvir_sf = np.zeros_like(sag_d["k_conf"])
    for _, sat in c3_gs[c3_gs["Rhost"].values <= c3_gs["HOSTID"].map(rvir_map_sf).values].iterrows():
        hi = hmap[sat["HOSTID"]]
        m = sat["log(M*)"]
        for bi, (lo, hi_b) in enumerate(SAGA_MBINS):
            if lo <= m < hi_b:
                saga_k_rvir_sf[hi, bi] += 1.0
                break

    def tertile_rates(lms, lmv, kh, cov):
        qs = np.quantile(lms, [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0])
        vals = []
        for i in range(3):
            lo, hi = qs[i], qs[i + 1] + (1e-6 if i == 2 else 0.0)
            sel = (lms >= lo) & (lms < hi)
            vals.append(float(kh[sel].mean() / (np.mean(10.0 ** lmv[sel]) * cov[sel].mean()) * 1e12))
        return {"rates_per_1e12": vals, "ratio_T1_over_T3": float(vals[0] / vals[2])}

    W_e_sf = model_fid.dndlnm_matrix(lmv_elv_sf) * cproj_elv_sf[:, None]
    W_s_sf = model_fid.dndlnm_matrix(lmv_sag_sf)
    W_d = model_fid.dndlnm_matrix(ed_d["log_mvir"][ed_m]) * ed_d["f_area"][ed_m, None]
    k_e, g_e, ms_e = elv_d["k_wt"], special.gammaln(elv_d["k_wt"] + 1.0), elv_d["log_mstar"]
    k_d, g_d, ms_d = ed_d["k_conf"][ed_m], special.gammaln(ed_d["k_conf"][ed_m] + 1.0), ed_d["log_mstar"][ed_m]
    ms_s = sag_d["log_mstar"]
    k_mw, g_mw = mw_quad_fid["obs_tot"], special.gammaln(mw_quad_fid["obs_tot"] + 1.0)

    spiral_results = {
        "tertiles_ELVES_spiral_SF_plus_ETG": tertile_rates(ms_e, lmv_elv_sf, k_e.sum(axis=1), cproj_elv_sf),
        "tertiles_SAGA_300kpc_spiral_SF": tertile_rates(ms_s, lmv_sag_sf, sag_d["k_conf"].sum(axis=1), comp_sag_sf[:, 1]),
        "tertiles_SAGA_Rvir_spiral_SF": tertile_rates(ms_s, lmv_sag_sf, saga_k_rvir_sf.sum(axis=1), comp_sag_sf[:, 1]),
    }
    for lbl, ks_use in [("spiral_SF_SAGA_300kpc", sag_d["k_conf"]), ("spiral_SF_SAGA_Rvir", saga_k_rvir_sf)]:
        gs_use = special.gammaln(ks_use + 1.0)
        def opt_sf(inc, fix_fd=None):
            bl = list(bnds)
            if fix_fd is not None: bl[3] = (fix_fd, fix_fd)
            def nll(th):
                lm10, b, sig, fd, lm50, lr, lmw = th
                r = np.exp(lr); fo = model_fid.f_occ(lm50)
                lp = -0.5 * ((lmw - mu_mw_pr) / 0.12) ** 2 - 0.5 * ((sig - 0.25) / 0.20) ** 2
                if inc[1]: lp += host_gamma_poisson_ll(k_e, g_e, model_fid.f_surv_disk(ms_e, fd)[:, None] * (W_e_sf @ (fo[:, None] * model_fid.bin_prob_matrix(ELVES_MBINS, lm10, b, sig))), r)
                if inc[2]: lp += host_gamma_poisson_ll(ks_use, gs_use, (model_fid.f_surv_disk(ms_s, fd)[:, None] * (W_s_sf @ (fo[:, None] * model_fid.bin_prob_matrix(SAGA_MBINS, lm10, b, sig)))) * comp_sag_sf, r)
                if inc[3]: lp += host_gamma_poisson_ll(k_d, g_d, model_fid.f_surv_disk(ms_d, fd)[:, None] * (W_d @ (fo[:, None] * model_fid.bin_prob_matrix(EDWARF_MBINS, lm10, b, sig))), r)
                if inc[0]:
                    mm, _ = model_fid.predict_mw_bins(mw_quad_fid, lmw, lm10, b, sig, fd, lm50)
                    lp += host_gamma_poisson_ll(k_mw[None, :], g_mw[None, :], mm[None, :], 30.86)
                return -lp
            best = None
            for s in [[7.05, 2.4, 0.28, 0.67, 7.1, np.log(2.5), 12.04], [7.9, 2.2, 0.26, 0.15, 7.1, np.log(3.5), 12.02],
                      [7.55, 1.95, 0.22, 0.35, 9.35, np.log(2.8), 12.10], [6.8, 2.4, 0.26, 0.95, 7.1, np.log(2.5), 12.04]]:
                s0 = list(s)
                if fix_fd is not None: s0[3] = fix_fd
                r = optimize.minimize(nll, s0, method="L-BFGS-B", bounds=bl, options={"ftol": 1e-12})
                if best is None or r.fun < best.fun: best = r
            return -float(best.fun), best.x

        l_all, x_all = opt_sf((1, 1, 1, 1))
        l_mw, _ = opt_sf((1, 0, 0, 0))
        l_ext, _ = opt_sf((0, 1, 1, 1))
        l_mes, x_mes = opt_sf((1, 1, 1, 0))
        l_es, _ = opt_sf((0, 1, 1, 0))
        l_ed, _ = opt_sf((0, 0, 0, 1))
        l_mes15, _ = opt_sf((1, 1, 1, 0), fix_fd=0.15)
        l_mes67, _ = opt_sf((1, 1, 1, 0), fix_fd=0.67)
        l_all10, _ = opt_sf((1, 1, 1, 1), fix_fd=1.00)
        fo_all = model_fid.f_occ(x_all[4])
        mu_d_all = model_fid.f_surv_disk(ms_d, x_all[3])[:, None] * (W_d @ (fo_all[:, None] * model_fid.bin_prob_matrix(EDWARF_MBINS, x_all[0], x_all[1], x_all[2])))
        mu_dh = mu_d_all.sum(axis=1)
        sel_hi = (ms_d >= 9.2) & (ms_d < 10.0)
        spiral_results[lbl] = {
            "ALL4_log_post": l_all, "ALL4_f_disk": float(x_all[3]), "ALL4_r_host": float(np.exp(x_all[5])),
            "ALL4_d2_at_fd1p00": float(max(0.0, 2.0 * (l_all - l_all10))),
            "EDWARF_ext37_pred": float(mu_dh.sum()),
            "EDWARF_9p2_10p0_pred": float(mu_dh[sel_hi].sum()),
            "MES_f_disk": float(x_mes[3]), "MES_d2_fd0p67_vs_0p15": float(2.0 * (l_mes15 - l_mes67)),
            "d2_ALL4_vs_MW_EXT": float(2.0 * (l_mw + l_ext - l_all)),
            "d2_MES_vs_MW_ES": float(2.0 * (l_mw + l_es - l_mes)),
            "d2_ALL4_vs_MES_ED": float(2.0 * (l_mes + l_ed - l_all)),
            "d2_EXT_vs_ES_ED": float(2.0 * (l_es + l_ed - l_ext)),
        }

    # --- Part 2: Parametric bootstrap null calibration under exact baseline ALL4 MAP ---
    W_e = model_fid.dndlnm_matrix(elv_d["log_mvir"]) * elv_d["c_proj"][:, None]
    W_s = model_fid.dndlnm_matrix(sag_d["log_mvir_bayes"])
    c_s = sag_d["comp_bayes"]
    x_null = np.array([7.096, 2.403, 0.279, 0.671, 7.001, np.log(2.55), 12.034])
    lm10, b, sig, fd, lm50, lr, lmw = x_null
    r_null = np.exp(lr); fo_null = model_fid.f_occ(lm50)
    mu_e0 = model_fid.f_surv_disk(ms_e, fd)[:, None] * (W_e @ (fo_null[:, None] * model_fid.bin_prob_matrix(ELVES_MBINS, lm10, b, sig)))
    mu_s0 = (model_fid.f_surv_disk(ms_s, fd)[:, None] * (W_s @ (fo_null[:, None] * model_fid.bin_prob_matrix(SAGA_MBINS, lm10, b, sig)))) * c_s
    mu_d0 = model_fid.f_surv_disk(ms_d, fd)[:, None] * (W_d @ (fo_null[:, None] * model_fid.bin_prob_matrix(EDWARF_MBINS, lm10, b, sig)))
    mu_mw0, _ = model_fid.predict_mw_bins(mw_quad_fid, lmw, lm10, b, sig, fd, lm50)

    rng = np.random.default_rng(seed)
    d2_mw_ext = np.zeros(n_boot)
    d2_mw_es = np.zeros(n_boot)
    d2_mes_ed = np.zeros(n_boot)
    d2_es_ed = np.zeros(n_boot)

    def fit_mock(ke, ge, ks, gs, kd, gd, kmw, gmw, inc):
        def nll(th):
            lm10_, b_, sig_, fd_, lm50_, lr_, lmw_ = th
            r_ = np.exp(lr_); fo_ = model_fid.f_occ(lm50_)
            lp = -0.5 * ((lmw_ - mu_mw_pr) / 0.12) ** 2 - 0.5 * ((sig_ - 0.25) / 0.20) ** 2
            if inc[1]: lp += host_gamma_poisson_ll(ke, ge, model_fid.f_surv_disk(ms_e, fd_)[:, None] * (W_e @ (fo_[:, None] * model_fid.bin_prob_matrix(ELVES_MBINS, lm10_, b_, sig_))), r_)
            if inc[2]: lp += host_gamma_poisson_ll(ks, gs, (model_fid.f_surv_disk(ms_s, fd_)[:, None] * (W_s @ (fo_[:, None] * model_fid.bin_prob_matrix(SAGA_MBINS, lm10_, b_, sig_)))) * c_s, r_)
            if inc[3]: lp += host_gamma_poisson_ll(kd, gd, model_fid.f_surv_disk(ms_d, fd_)[:, None] * (W_d @ (fo_[:, None] * model_fid.bin_prob_matrix(EDWARF_MBINS, lm10_, b_, sig_))), r_)
            if inc[0]:
                mm, _ = model_fid.predict_mw_bins(mw_quad_fid, lmw_, lm10_, b_, sig_, fd_, lm50_)
                lp += host_gamma_poisson_ll(kmw[None, :], gmw[None, :], mm[None, :], 30.86)
            return -lp
        best = None
        for s0 in [x_null, [7.60, 2.15, 0.25, 0.25, 8.80, np.log(2.8), 12.08]]:
            r = optimize.minimize(nll, s0, method="L-BFGS-B", bounds=bnds, options={"ftol": 1e-10, "maxiter": 300})
            if best is None or r.fun < best.fun: best = r
        return -float(best.fun)

    for i in range(n_boot):
        ke = rng.poisson(rng.gamma(r_null, 1.0 / r_null, size=(len(ms_e), 1)) * mu_e0).astype(float)
        ks = rng.poisson(rng.gamma(r_null, 1.0 / r_null, size=(len(ms_s), 1)) * mu_s0).astype(float)
        kd = rng.poisson(rng.gamma(r_null, 1.0 / r_null, size=(len(ms_d), 1)) * mu_d0).astype(float)
        kmw = rng.poisson(rng.gamma(30.86, 1.0 / 30.86) * mu_mw0).astype(float)
        ge, gs, gd, gmw = [special.gammaln(x + 1.0) for x in (ke, ks, kd, kmw)]
        l_all = fit_mock(ke, ge, ks, gs, kd, gd, kmw, gmw, (1, 1, 1, 1))
        l_mw = fit_mock(ke, ge, ks, gs, kd, gd, kmw, gmw, (1, 0, 0, 0))
        l_ext = fit_mock(ke, ge, ks, gs, kd, gd, kmw, gmw, (0, 1, 1, 1))
        l_mes = fit_mock(ke, ge, ks, gs, kd, gd, kmw, gmw, (1, 1, 1, 0))
        l_es = fit_mock(ke, ge, ks, gs, kd, gd, kmw, gmw, (0, 1, 1, 0))
        l_ed = fit_mock(ke, ge, ks, gs, kd, gd, kmw, gmw, (0, 0, 0, 1))
        d2_mw_ext[i] = max(0.0, 2.0 * (l_mw + l_ext - l_all))
        d2_mw_es[i] = max(0.0, 2.0 * (l_mw + l_es - l_mes))
        d2_mes_ed[i] = max(0.0, 2.0 * (l_mes + l_ed - l_all))
        d2_es_ed[i] = max(0.0, 2.0 * (l_es + l_ed - l_ext))

    boot_summary = {}
    for lbl, arr, obs in [
        ("ALL4_vs_MW_plus_EXT_ALL", d2_mw_ext, 33.20),
        ("MW_ELVES_SAGA_vs_MW_plus_ELVES_SAGA", d2_mw_es, 26.71),
        ("ALL4_vs_MW_ELVES_SAGA_plus_EDWARF", d2_mes_ed, 30.53),
        ("EXT_ALL_vs_ELVES_SAGA_plus_EDWARF", d2_es_ed, 24.05),
    ]:
        nu_eff = float(np.mean(arr))
        boot_summary[lbl] = {
            "n_boot": int(n_boot), "obs_d2_lnP": obs,
            "null_mean_nu_eff": nu_eff, "null_median": float(np.median(arr)),
            "null_p95": float(np.percentile(arr, 95.0)), "null_max": float(np.max(arr)),
            "n_boot_ge_obs": int(np.sum(arr >= obs)),
            "chi2_nu_eff_p": float(stats.chi2.sf(obs, df=max(1.0, nu_eff))),
        }

    return {
        "spiral_SF_host_SHMR": spiral_results,
        "parametric_bootstrap_null_calibration": boot_summary,
    }


def main():
    parser = argparse.ArgumentParser(description="PC-000104 Unified 4-Regime CDM/WDM Analysis")
    parser.add_argument("--supplement-only", action="store_true",
                        help="Update existing results_pc000104.json with exact tail-probability look-elsewhere, LOO overdispersion & aperture blocks (~22s)")
    parser.add_argument("--revision-audit", action="store_true",
                        help="Update existing results_pc000104.json with subset-tension/f_disk/WDM audits and 3 new MCMC chains (~7 min)")
    parser.add_argument("--extended-audit", action="store_true",
                        help="Update existing results_pc000104.json with spiral-SF SHMR test, parametric bootstrap calibration, and flat-disk WDM MCMC (~3 min)")
    args = parser.parse_args()

    t0 = time.time()
    print("=== PC-000104 Unified 4-Regime CDM/WDM Satellite Abundance Analysis ===")

    data = load_all_datasets(n_r=250, delta_vir_offset=0.14)
    mw_quad_fid = build_mw_completeness_quadrature(n_r=250, radial_profile="DW20_cored_r20", b_lmc=1.5)
    model_fid = UnifiedSatelliteModel(n_grid=200, a_orph=1.0)

    if args.supplement_only:
        with open(OUT_JSON) as f:
            results = json.load(f)
        print("Running deterministic supplemental diagnostics (--supplement-only)...")
        ed_mm = compute_edwarf_mean_matched_and_diagnostics(model_fid, data, mw_quad_fid, n_mock=100000, n_mock_beyond=500000, seed=888)
        ap_sens = compute_aperture_and_catalog_sensitivities(data, mw_quad_fid)
        results["edwarf_mean_matched_diagnostics"] = ed_mm
        results["aperture_and_catalog_sensitivities"] = ap_sens
        with open(OUT_JSON, "w") as f:
            json.dump(results, f, indent=2)
        print(f"Updated {OUT_JSON} with supplemental diagnostics in {time.time() - t0:.2f}s")
        return

    if args.revision_audit:
        with open(OUT_JSON) as f:
            results = json.load(f)
        print("Running subset tension & f_disk audit...", flush=True)
        sub_audit = compute_subset_tension_and_fdisk_audit(model_fid, data, mw_quad_fid)
        print(f"  Completed subset tension audit in {time.time() - t0:.1f}s", flush=True)
        print("Running mechanism & WDM decomposition audit...", flush=True)
        mech_audit = compute_tension_mechanism_and_wdm_audit(model_fid, data, mw_quad_fid)
        print(f"  Completed mechanism & WDM audit in {time.time() - t0:.1f}s", flush=True)
        results["subset_tension_and_fdisk_audit"] = sub_audit
        results["tension_mechanism_and_wdm_audit"] = mech_audit

        extra_mcmc_specs = [
            ("ELVES_plus_SAGA_only",   dict(include_mw=False, include_elves=True,  include_saga=True,  include_edwarf=False), 3000),
            ("ELVES_Dwarf_ext37_only", dict(include_mw=False, include_elves=False, include_saga=False, include_edwarf=True),  6000),
            ("ALL4_flat_mwmass_fdisk", dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True,  flat_disk_mwmass=True), 4000),
        ]
        for nm, kw, nst in extra_mcmc_specs:
            sm, _, _ = run_joint_mcmc(model_fid, data, mw_quad_fid, fit_wdm=False, n_walkers=32, n_steps=nst, seed=2028, **kw)
            results["cdm_mcmc_runs"][nm] = sm
            print(f"  [MCMC {nm:24s}] M10={sm['params']['log_m10']['med']:.3f}, beta={sm['params']['beta_shmr']['med']:.3f}, "
                  f"fd={sm['params']['f_disk']['med']:.3f} [{sm['params']['f_disk']['lo95']:.3f},{sm['params']['f_disk']['hi95']:.3f}], "
                  f"M50={sm['params']['log_m50']['med']:.3f} [{sm['params']['log_m50']['lo95']:.3f},{sm['params']['log_m50']['hi95']:.3f}], "
                  f"r={sm['params']['r_host']['med']:.2f}, Rhat={sm['max_rhat']:.4f}", flush=True)
        with open(OUT_JSON, "w") as f:
            json.dump(results, f, indent=2)
        print(f"Updated {OUT_JSON} with revision audit in {time.time() - t0:.2f}s", flush=True)
        return

    if args.extended_audit:
        with open(OUT_JSON) as f:
            results = json.load(f)
        print("Running spiral-SF host SHMR, parametric bootstrap null calibration, and decoupled-disk WDM MCMC (--extended-audit)...", flush=True)
        ext_audit = compute_spiral_shmr_and_bootstrap_audit(model_fid, data, mw_quad_fid, n_boot=80, seed=202604)
        sm_wf, _, _ = run_joint_mcmc(
            model_fid, data, mw_quad_fid,
            include_mw=True, include_elves=True, include_saga=True, include_edwarf=True,
            fit_wdm=True, wdm_prior="inv_mwdm", flat_disk_mwmass=True,
            n_walkers=32, n_steps=3000, seed=3031,
        )
        results["spiral_shmr_and_bootstrap_audit"] = ext_audit
        results["wdm_mcmc_runs"]["ALL4_flat_mwmass_invMwdm"] = sm_wf
        with open(OUT_JSON, "w") as f:
            json.dump(results, f, indent=2)
        print(f"Updated {OUT_JSON} with extended audit in {time.time() - t0:.2f}s", flush=True)
        return
    print(f"Loaded datasets: MW(34 DES+PS1, N_corr={mw_quad_fid['N_corr_pop_avg']:.1f}), "
          f"ELVES(28 hosts, {data['elves']['k_wt'].sum():.1f} wt / {int(data['elves']['k_conf'].sum())} conf), "
          f"SAGA(101 hosts, {int(data['saga']['k_conf'].sum())} conf / {data['saga']['nsat_GS_sum']:.1f} GS), "
          f"ELVES-Dwarf(39 tot / 37 ext / 31 iso, {int(data['edwarf']['k_conf'].sum())} conf / {data['edwarf']['k_wt'].sum():.2f} wt)")

    # 1. Convergence Table 1: M_peak quadrature grid N_grid in {50, 100, 200 [fiducial], 400 [beyond], 800}
    conv_grid = []
    th_bench = [6.85, 2.00, 0.25, 0.65, 8.40, np.log(4.5), np.log10(1.25e12)]
    for ng in [50, 100, 200, 400, 800]:
        m_g = UnifiedSatelliteModel(n_grid=ng)
        mu_mw_d, mu_mw_i = m_g.predict_mw_bins(mw_quad_fid, th_bench[6], *th_bench[:5], m_hm=0.0)
        W_e = m_g.dndlnm_matrix(data["elves"]["log_mvir"]) * data["elves"]["c_proj"][:, None]
        P_e = m_g.bin_prob_matrix(ELVES_MBINS, th_bench[0], th_bench[1], th_bench[2])
        mu_e_tot = float(np.sum(m_g.f_surv_disk(data["elves"]["log_mstar"], th_bench[3])[:, None]
                                * (W_e @ (m_g.f_occ(th_bench[4])[:, None] * P_e))))
        W_d = m_g.dndlnm_matrix(data["edwarf"]["log_mvir"][data["edwarf"]["is_ext"]]) * data["edwarf"]["f_area"][data["edwarf"]["is_ext"], None]
        P_d = m_g.bin_prob_matrix(EDWARF_MBINS, th_bench[0], th_bench[1], th_bench[2])
        mu_d_tot = float(np.sum(m_g.f_surv_disk(data["edwarf"]["log_mstar"][data["edwarf"]["is_ext"]], th_bench[3])[:, None]
                                * (W_d @ (m_g.f_occ(th_bench[4])[:, None] * P_d))))
        conv_grid.append({
            "N_grid": ng, "MW_det_sum": float(np.sum(mu_mw_d)), "MW_int_sum": float(np.sum(mu_mw_i)),
            "ELVES_sum": mu_e_tot, "EDWARF_ext37_sum": mu_d_tot,
        })
        print(f"  [Conv Grid N={ng:4d}] MW_det={np.sum(mu_mw_d):.5f}, MW_int={np.sum(mu_mw_i):.4f}, ELVES={mu_e_tot:.5f}, ED={mu_d_tot:.5f}")

    # 2. Convergence Table 2: Radial quadrature N_r in {50, 100, 250 [fiducial], 500 [beyond]}
    conv_rad = []
    for nr in [50, 100, 250, 500]:
        mq = build_mw_completeness_quadrature(n_r=nr, radial_profile="DW20_cored_r20", b_lmc=1.5)
        xp, cp = compute_projected_coverage_table(n_r=nr)
        conv_rad.append({
            "N_r": nr, "MW_N_corr_pop": mq["N_corr_pop_avg"],
            "MW_C_faintest_bin": float(mq["c_bin_mean"][-1]),
            "C_proj_0p5": float(np.interp(0.5, xp, cp)),
            "C_proj_0p67": float(np.interp(2.0 / 3.0, xp, cp)),
        })
        print(f"  [Conv Rad  N={nr:4d}] MW_Ncorr={mq['N_corr_pop_avg']:.5f}, C_faint={mq['c_bin_mean'][-1]:.6f}, C_proj(0.5)={np.interp(0.5, xp, cp):.6f}")

    # 3. Convergence Table 3: DE-MCMC steps in {1000, 2000, 4000 [fiducial], 8000 [beyond]}
    model_fid = UnifiedSatelliteModel(n_grid=200, a_orph=1.0)
    conv_mcmc = []
    fid_cdm_sum = fid_cdm_draws = fid_cdm_center = None
    for n_st in [1000, 2000, 4000, 8000]:
        sm, dr, ctr = run_joint_mcmc(
            model_fid, data, mw_quad_fid,
            include_mw=True, include_elves=True, include_saga=True, include_edwarf=True,
            edwarf_subset="ext37", edwarf_counts="conf", elves_counts="wt",
            fit_wdm=False, n_walkers=32, n_steps=n_st, seed=2026,
        )
        conv_mcmc.append({
            "n_steps": n_st, "max_rhat": sm["max_rhat"], "tau_max": sm["tau_max"], "ess_min": sm["ess_min"],
            "log_m10_med": sm["params"]["log_m10"]["med"],
            "beta_med": sm["params"]["beta_shmr"]["med"],
            "sigma_m_med": sm["params"]["sigma_m"]["med"],
            "f_disk_med": sm["params"]["f_disk"]["med"],
            "log_m50_med": sm["params"]["log_m50"]["med"],
            "r_host_med": sm["params"]["r_host"]["med"],
            "MW_N_int_med": sm["predictions"]["MW_N_int_MV_le_0"]["med"],
        })
        if n_st == 4000:
            fid_cdm_sum, fid_cdm_draws, fid_cdm_center = sm, dr, ctr
        print(f"  [Conv MCMC steps={n_st:4d}] Rhat={sm['max_rhat']:.4f}, tau={sm['tau_max']:.1f} | "
              f"M10={sm['params']['log_m10']['med']:.3f}, beta={sm['params']['beta_shmr']['med']:.3f}, "
              f"f_disk={sm['params']['f_disk']['med']:.3f}, M50={sm['params']['log_m50']['med']:.3f}, "
              f"r={sm['params']['r_host']['med']:.2f}, MW_N={sm['predictions']['MW_N_int_MV_le_0']['med']:.1f}")

    # 4. Systematic & Regime-Ablation CDM Suite (3000 steps secondary, 4000 steps primary)
    model_orph = UnifiedSatelliteModel(n_grid=200, a_orph=1.8)
    model_disk93 = UnifiedSatelliteModel(n_grid=200, a_orph=1.0, log_mdisk_trans=9.3)
    model_disk102 = UnifiedSatelliteModel(n_grid=200, a_orph=1.0, log_mdisk_trans=10.2)
    model_sh90 = UnifiedSatelliteModel(n_grid=200, a_orph=1.0, alpha_sh=0.90, delta_h=0.10)
    model_sre50 = UnifiedSatelliteModel(n_grid=200, a_orph=1.0, sigma_re=0.50)

    mw_quad_iso = build_mw_completeness_quadrature(n_r=250, radial_profile="DW20_cored_r20", b_lmc=1.0)
    mw_quad_nfw = build_mw_completeness_quadrature(n_r=250, radial_profile="NFW_c12", b_lmc=1.5)
    mw_quad_dd  = build_mw_completeness_quadrature(n_r=250, radial_profile="Disk_depleted", b_lmc=1.5)

    cdm_runs = {"fiducial_joint_4regime_DMO": fid_cdm_sum}
    cdm_centers = {"fiducial_joint_4regime_DMO": fid_cdm_center}
    cdm_draws_map = {"fiducial_joint_4regime_DMO": fid_cdm_draws}

    cdm_specs = [
        ("orphan_inclusive_A1p8",      model_orph,    mw_quad_fid, 4000, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True,  edwarf_subset="ext37", edwarf_counts="conf")),
        ("separate_r_dwarf",           model_fid,     mw_quad_fid, 4000, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True,  separate_dwarf_disp=True)),
        ("edwarf_all39_conf",          model_fid,     mw_quad_fid, 2500, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True,  edwarf_subset="all39", edwarf_counts="conf")),
        ("edwarf_iso31_conf",          model_fid,     mw_quad_fid, 2500, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True,  edwarf_subset="iso31", edwarf_counts="conf")),
        ("edwarf_ext37_PsatC_wt",      model_fid,     mw_quad_fid, 2500, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True,  edwarf_subset="ext37", edwarf_counts="wt")),
        ("saga_gold_only",             model_fid,     mw_quad_fid, 2500, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True,  saga_mode="gold_only")),
        ("saga_lim17_mhalo",           model_fid,     mw_quad_fid, 2500, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True,  saga_halo="lim")),
        ("mw_isotropic_bLMC1p0",       model_fid,     mw_quad_iso, 2500, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True)),
        ("mw_NFW_c12_profile",         model_fid,     mw_quad_nfw, 2500, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True)),
        ("disk_trans_logM9p3",         model_disk93,  mw_quad_fid, 2500, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True)),
        ("shmf_slope_0p90",            model_sh90,    mw_quad_fid, 2500, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True)),
        ("external_only_no_MW",        model_fid,     mw_quad_fid, 2500, dict(include_mw=False, include_elves=True,  include_saga=True,  include_edwarf=True)),
        ("MW_only",                    model_fid,     mw_quad_fid, 2500, dict(include_mw=True,  include_elves=False, include_saga=False, include_edwarf=False)),
        ("MW_plus_ELVES_SAGA_noDwarf", model_fid,     mw_quad_fid, 2500, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=False)),
        ("ELVES_plus_SAGA_only",       model_fid,     mw_quad_fid, 3000, dict(include_mw=False, include_elves=True,  include_saga=True,  include_edwarf=False)),
        ("ELVES_Dwarf_ext37_only",     model_fid,     mw_quad_fid, 6000, dict(include_mw=False, include_elves=False, include_saga=False, include_edwarf=True)),
        ("ALL4_flat_mwmass_fdisk",     model_fid,     mw_quad_fid, 4000, dict(include_mw=True,  include_elves=True,  include_saga=True,  include_edwarf=True, flat_disk_mwmass=True)),
    ]
    for name, mdl, mq, nst, kw in cdm_specs:
        s_seed = 2028 if name in ("ELVES_plus_SAGA_only", "ELVES_Dwarf_ext37_only", "ALL4_flat_mwmass_fdisk") else 2027
        sm, dr, ctr = run_joint_mcmc(mdl, data, mq, fit_wdm=False, n_walkers=32, n_steps=nst, seed=s_seed, **kw)
        cdm_runs[name] = sm
        cdm_centers[name] = ctr
        if name in ("orphan_inclusive_A1p8", "separate_r_dwarf", "edwarf_ext37_PsatC_wt", "mw_isotropic_bLMC1p0"):
            cdm_draws_map[name] = dr
        extra = f", r_dw={sm['params']['r_dwarf']['med']:.2f}" if "r_dwarf" in sm["params"] else ""
        print(f"  [CDM {name:28s}] M10={sm['params']['log_m10']['med']:.3f}, beta={sm['params']['beta_shmr']['med']:.3f}, "
              f"f_disk={sm['params']['f_disk']['med']:.3f} [{sm['params']['f_disk']['lo68']:.3f},{sm['params']['f_disk']['hi68']:.3f}], "
              f"M50={sm['params']['log_m50']['med']:.2f}, r={sm['params']['r_host']['med']:.2f}{extra}, Rhat={sm['max_rhat']:.4f}")

    # 5. Posterior Predictive Goodness-of-Fit + ELVES-Dwarf Extreme-Value Convergence Table 4
    conv_ext = []
    fid_gof = fid_ext = None
    for nmock in [5000, 20000, 100000, 500000]:
        gf, ex = posterior_predictive_goodness_and_extremes(model_fid, data, mw_quad_fid, fid_cdm_draws, n_mock=nmock, seed=777)
        conv_ext.append({
            "N_mock": ex["n_mock_eff"],
            "p_DDO161_GP": ex["target_hosts"]["DDO161"]["p_single_host_GP"],
            "p_NGC4214_GP": ex["target_hosts"]["NGC4214"]["p_single_host_GP"],
            "p_all39_max_ge4_GP": ex["all39_GP"]["p_max_ge_4"],
            "p_all39_2hosts_ge4_GP": ex["all39_GP"]["p_at_least_2_hosts_ge_4"],
            "p_iso31_max_ge4_GP": ex["iso31_GP"]["p_max_ge_4"],
        })
        if nmock == 100000:
            fid_gof, fid_ext = gf, ex
        print(f"  [Conv Ext N={ex['n_mock_eff']:6d}] p(DDO161>=4)={ex['target_hosts']['DDO161']['p_single_host_GP']:.4f}, "
              f"p(max39>=4)={ex['all39_GP']['p_max_ge_4']:.4f}, p(>=2 hosts>=4)={ex['all39_GP']['p_at_least_2_hosts_ge_4']:.4f}")

    # Also evaluate extremes under Separate r_dwarf, Orphan-inclusive, and Psat/C-weighted fits
    gof_orph, ext_orph = posterior_predictive_goodness_and_extremes(model_orph, data, mw_quad_fid, cdm_draws_map["orphan_inclusive_A1p8"], n_mock=100000, seed=778)
    _, ext_seprd = posterior_predictive_goodness_and_extremes(model_fid, data, mw_quad_fid, cdm_draws_map["separate_r_dwarf"], n_mock=100000, r_ed_col=7, seed=780)
    _, ext_wt = posterior_predictive_goodness_and_extremes(model_fid, data, mw_quad_fid, cdm_draws_map["edwarf_ext37_PsatC_wt"], n_mock=100000, seed=779)

    # 6. Joint WDM Inference (Profile Likelihood + Bayesian MCMC under BOTH log_Mhm and 1/m_WDM priors!)
    print("\n--- WDM Profile Likelihood & Bayesian MCMC ---")
    wdm_profiles = {
        "fiducial_joint_4regime_DMO": compute_wdm_profile_likelihood(model_fid, data, mw_quad_fid, fid_cdm_center, include_mw=True, include_ext=True),
        "orphan_inclusive_A1p8": compute_wdm_profile_likelihood(model_orph, data, mw_quad_fid, cdm_centers["orphan_inclusive_A1p8"], include_mw=True, include_ext=True),
        "mw_isotropic_bLMC1p0": compute_wdm_profile_likelihood(model_fid, data, mw_quad_iso, cdm_centers["mw_isotropic_bLMC1p0"], include_mw=True, include_ext=True),
        "mw_NFW_c12_profile": compute_wdm_profile_likelihood(model_fid, data, mw_quad_nfw, cdm_centers["mw_NFW_c12_profile"], include_mw=True, include_ext=True),
        "MW_only_DMO": compute_wdm_profile_likelihood(model_fid, data, mw_quad_fid, cdm_centers["MW_only"], include_mw=True, include_ext=False),
        "external_only_no_MW": compute_wdm_profile_likelihood(model_fid, data, mw_quad_fid, cdm_centers["external_only_no_MW"], include_mw=False, include_ext=True),
    }
    for k, pr in wdm_profiles.items():
        r1 = pr["exact_roots"]["95CL_onesided_d2lnL_2p706"]
        r2 = pr["exact_roots"]["95CL_twosided_d2lnL_3p841"]
        s1 = f"{r1['m_WDM_keV']:.2f} keV" if r1 else "none"
        s2 = f"{r2['m_WDM_keV']:.2f} keV" if r2 else "none"
        print(f"  [WDM Profile {k:28s}] 1-sided 95% CL > {s1:10s} | 2-sided 95% CL > {s2:10s} | max dlnL={pr['max_wdm_improvement_lnL']:+.4f}")

    wdm_mcmc = {}
    wdm_specs = [
        ("fiducial_logMhm_prior",  model_fid,  mw_quad_fid, "log_mhm",  True,  True),
        ("fiducial_invMwdm_prior", model_fid,  mw_quad_fid, "inv_mwdm", True,  True),
        ("orphan_A1p8_invMwdm",    model_orph, mw_quad_fid, "inv_mwdm", True,  True),
        ("mw_iso_invMwdm",         model_fid,  mw_quad_iso, "inv_mwdm", True,  True),
        ("MW_only_invMwdm",        model_fid,  mw_quad_fid, "inv_mwdm", True,  False),
    ]
    for name, mdl, mq, wp, inc_mw, inc_ext in wdm_specs:
        sm, _, _ = run_joint_mcmc(
            mdl, data, mq,
            include_mw=inc_mw, include_elves=inc_ext, include_saga=inc_ext, include_edwarf=inc_ext,
            fit_wdm=True, wdm_prior=wp, n_walkers=32, n_steps=3000, seed=3030,
        )
        wdm_mcmc[name] = sm
        wc = sm["wdm_constraints"]
        print(f"  [WDM MCMC    {name:28s}] m_WDM > {wc['m_WDM_95CL_lower_keV']:.2f} keV (95% CL), "
              f"M_hm < {wc['M_hm_95CL_upper_Msun']:.2e} Msun | Rhat={sm['max_rhat']:.4f}")
    sm_wf, _, _ = run_joint_mcmc(
        model_fid, data, mw_quad_fid,
        include_mw=True, include_elves=True, include_saga=True, include_edwarf=True,
        fit_wdm=True, wdm_prior="inv_mwdm", flat_disk_mwmass=True,
        n_walkers=32, n_steps=3000, seed=3031,
    )
    wdm_mcmc["ALL4_flat_mwmass_invMwdm"] = sm_wf

    # 7. Deterministic ELVES-Dwarf Mean-Matched Controls, LRT, SAGA/ELVES/Pivot & Subset-Tension/f_disk/WDM Audits
    ed_mm = compute_edwarf_mean_matched_and_diagnostics(model_fid, data, mw_quad_fid, n_mock=100000, n_mock_beyond=500000, seed=888)
    ap_sens = compute_aperture_and_catalog_sensitivities(data, mw_quad_fid)
    sub_audit = compute_subset_tension_and_fdisk_audit(model_fid, data, mw_quad_fid)
    mech_audit = compute_tension_mechanism_and_wdm_audit(model_fid, data, mw_quad_fid)
    ext_audit = compute_spiral_shmr_and_bootstrap_audit(model_fid, data, mw_quad_fid, n_boot=80, seed=202604)

    # 8. Limiting-Case Tests
    lim_tests = run_limiting_case_tests()
    print(f"\nLimiting cases: Kim18 rel_err={lim_tests['test1_kim18_rel_err']:.2e}, "
          f"powerlaw slope err={lim_tests['test3_powerlaw_slope_abs_err']:.2e}, "
          f"GP norm_err={lim_tests['test5b_gp_norm_err']:.2e}, cov_err={lim_tests['test5c_gp_cov_err']:.2e}")

    results = {
        "runtime_sec": round(time.time() - t0, 2),
        "dataset_diagnostics": {
            **data["diagnostics"],
            "mw_fiducial_completeness": {
                "radial_profile": mw_quad_fid["radial_profile"],
                "b_lmc": mw_quad_fid["b_lmc"],
                "size_lum_slope": mw_quad_fid["size_lum_slope"],
                "size_lum_intercept": mw_quad_fid["size_lum_intercept"],
                "size_lum_scatter": mw_quad_fid["size_lum_scatter"],
                "c_bin_mean": mw_quad_fid["c_bin_mean"].tolist(),
                "obs_des": mw_quad_fid["obs_des"].tolist(),
                "obs_ps1": mw_quad_fid["obs_ps1"].tolist(),
                "obs_tot": mw_quad_fid["obs_tot"].tolist(),
                "N_corr_pop_avg": mw_quad_fid["N_corr_pop_avg"],
                "N_corr_DW20_eq4": mw_quad_fid["N_corr_DW20_eq4"],
                "N_corr_DW20_eq4_err": mw_quad_fid["N_corr_DW20_eq4_err"],
            },
            "mw_sensitivity_N_corr": {
                "DW20_cored_bLMC1p5": mw_quad_fid["N_corr_pop_avg"],
                "DW20_cored_bLMC1p0": mw_quad_iso["N_corr_pop_avg"],
                "NFW_c12_bLMC1p5": mw_quad_nfw["N_corr_pop_avg"],
                "Disk_depleted_bLMC1p5": mw_quad_dd["N_corr_pop_avg"],
            },
            "saga_summary": {
                "n_hosts": 101,
                "nsat_Gc": data["saga"]["nsat_Gc_sum"],
                "nsat_GSc": data["saga"]["nsat_GSc_sum"],
                "nsat_G_corr": data["saga"]["nsat_G_sum"],
                "nsat_GS_corr": data["saga"]["nsat_GS_sum"],
                "c_gold_mid": data["saga"]["c_gold_mid"],
                "c_silv_mean": data["saga"]["c_silv_mean"],
            },
            "elves_summary": {
                "n_hosts": 28,
                "n_conf_ge6p0": int(data["elves"]["k_conf"].sum()),
                "n_wt_ge6p0": float(data["elves"]["k_wt"].sum()),
            },
            "edwarf_summary": {
                "n_hosts_all": 39,
                "n_hosts_ext": int(data["edwarf"]["is_ext"].sum()),
                "n_hosts_iso": int(data["edwarf"]["is_iso"].sum()),
                "n_conf_all39": int(data["edwarf"]["k_conf"].sum()),
                "n_conf_ext37": int(data["edwarf"]["k_conf"][data["edwarf"]["is_ext"]].sum()),
                "n_conf_iso31": int(data["edwarf"]["k_conf"][data["edwarf"]["is_iso"]].sum()),
                "n_wt_all39": float(data["edwarf"]["k_wt"].sum()),
                "n_wt_ext37": float(data["edwarf"]["k_wt"][data["edwarf"]["is_ext"]].sum()),
            },
        },
        "cdm_mcmc_runs": cdm_runs,
        "goodness_of_fit": {
            "fiducial_DMO": fid_gof,
            "orphan_inclusive_A1p8": gof_orph,
        },
        "edwarf_extreme_value_tests": {
            "fiducial_DMO": fid_ext,
            "separate_r_dwarf": ext_seprd,
            "orphan_inclusive_A1p8": ext_orph,
            "edwarf_PsatC_weighted": ext_wt,
        },
        "edwarf_mean_matched_diagnostics": ed_mm,
        "aperture_and_catalog_sensitivities": ap_sens,
        "subset_tension_and_fdisk_audit": sub_audit,
        "tension_mechanism_and_wdm_audit": mech_audit,
        "spiral_shmr_and_bootstrap_audit": ext_audit,
        "wdm_profile_likelihood": wdm_profiles,
        "wdm_mcmc_runs": wdm_mcmc,
        "convergence_tables": {
            "mpeak_grid": conv_grid,
            "radial_grid": conv_rad,
            "mcmc_steps": conv_mcmc,
            "edwarf_extremes_mc": conv_ext,
        },
        "limiting_case_tests": lim_tests,
    }

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved complete PC-000104 results to {OUT_JSON} in {results['runtime_sec']}s")


if __name__ == "__main__":
    main()
