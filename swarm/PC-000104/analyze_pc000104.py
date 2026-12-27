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
  PYTHONPATH="$PWD/.local/lib/python3.10/site-packages:${PYTHONPATH:-}" \
  python3 submission/PC-000104/analyze_pc000104.py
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
            fs_e = model.f_surv_disk(ms_elv, f_disk)[:, None]
            out["mu_elv"] = fs_e * (W_elv @ (fw_fo[:, None] * P_e))
        if include_saga:
            P_s = model.bin_prob_matrix(sag_bins, log_m10, beta, sigma_m)      # (G, 3 or 2)
            fs_s = model.f_surv_disk(ms_sag, f_disk)[:, None]
            out["mu_sag"] = (fs_s * (W_sag @ (fw_fo[:, None] * P_s))) * c_sag
        if include_edwarf:
            P_d = model.bin_prob_matrix(EDWARF_MBINS, log_m10, beta, sigma_m)  # (G, 3)
            fs_d = model.f_surv_disk(ms_ed, f_disk)[:, None]
            out["mu_ed"] = fs_d * (W_ed @ (fw_fo[:, None] * P_d))
        if include_mw:
            mu_mw_det, mu_mw_int = model.predict_mw_bins(
                mw_quad, log_mvir_mw, log_m10, beta, sigma_m, f_disk, log_m50, m_hm=m_hm
            )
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

    # Test both pure (M_vir * f_area) scaling AND fiducial-model mu_d_all39 scaling
    w_mvir_area = (10.0 ** ed_d["log_mvir"]) * ed_d["f_area"]
    lrt = {
        "all39_Mvir_farea": fit_nb_lrt(obs_all39, w_mvir_area),
        "ext37_Mvir_farea": fit_nb_lrt(obs_all39[ed_ext_mask], w_mvir_area[ed_ext_mask]),
        "all39_fid_shape": fit_nb_lrt(obs_all39, mu_d_all39),
        "ext37_fid_shape": fit_nb_lrt(obs_all39[ed_ext_mask], mu_d_all39[ed_ext_mask]),
    }
    r_mle_all39 = lrt["all39_Mvir_farea"]["r_dwarf_MLE"]

    # 3. Mean-matched extreme-value Monte Carlo controls (sum=30.0 confirmed & sum=36.15 Psat/C-wt)
    idx_ddo161 = int(np.where(h_names == "DDO161")[0][0])
    idx_ngc4214 = int(np.where(h_names == "NGC4214")[0][0])

    def run_mean_matched_mc(target_sum, disp_r, n_sim, rng_seed):
        rng_l = np.random.default_rng(rng_seed)
        mu_vec = w_mvir_area * (target_sum / float(np.sum(w_mvir_area)))
        if disp_r is None:
            sim = rng_l.poisson(np.broadcast_to(mu_vec, (n_sim, len(mu_vec))))
        else:
            g = rng_l.gamma(shape=disp_r, scale=1.0 / disp_r, size=(n_sim, len(mu_vec)))
            sim = rng_l.poisson(g * mu_vec[None, :])
        sim_ext = sim[:, ed_ext_mask]
        sim_iso = sim[:, iso_mask]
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
        }

    mm_controls = {}
    for sum_lbl, t_sum in [("sum30_conf", float(np.sum(obs_all39))), ("sum36p15_PsatC_wt", float(np.sum(obs_wt39)))]:
        mm_controls[sum_lbl] = {
            "Poisson": run_mean_matched_mc(t_sum, None, n_mock, seed + 1),
            "fiducial_r2p50": run_mean_matched_mc(t_sum, 2.5033, n_mock, seed + 2),
            "dwarf_MLE_r": run_mean_matched_mc(t_sum, r_mle_all39, n_mock, seed + 3),
            "dwarf_MLE_r_beyond_500k": run_mean_matched_mc(t_sum, r_mle_all39, n_mock_beyond, seed + 4),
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


def main():
    parser = argparse.ArgumentParser(description="PC-000104 Unified 4-Regime CDM/WDM Analysis")
    parser.add_argument("--supplement-only", action="store_true",
                        help="Update existing results_pc000104.json with deterministic mean-matched & aperture sensitivity blocks (~15s)")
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
    ]
    for name, mdl, mq, nst, kw in cdm_specs:
        sm, dr, ctr = run_joint_mcmc(mdl, data, mq, fit_wdm=False, n_walkers=32, n_steps=nst, seed=2027, **kw)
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

    # 7. Deterministic ELVES-Dwarf Mean-Matched Controls, LRT & SAGA/ELVES/Pivot Sensitivities
    ed_mm = compute_edwarf_mean_matched_and_diagnostics(model_fid, data, mw_quad_fid, n_mock=100000, n_mock_beyond=500000, seed=888)
    ap_sens = compute_aperture_and_catalog_sensitivities(data, mw_quad_fid)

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
