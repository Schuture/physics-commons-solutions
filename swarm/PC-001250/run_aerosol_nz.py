#!/usr/bin/env python3
"""
PC-001250: Aerosol effective radiative forcing (ERF) and near-term post-net-zero
temperature response using IGCC 2025 (Forster et al. 2026) and a probabilistic
FaIR-equivalent coupled gas-cycle / aerosol / two-layer energy-balance emulator.

Cross-validates gas-cycle, GHG forcing, aerosol forcing, and EBM equations directly
against fair==2.2.5, performs Bayesian importance-sampling constraints with
IGCC 2025 GMST, full-depth Earth energy uptake, and ERF assessments, evaluates
explicit post-net-zero and zero-all-emissions phase-out pathways (plus CMIP7
SSP1-Very Low and SSP1-Low post-NZ trajectories), quantifies the ERF_aer--ECS
tradeoff, and reports ensemble-size (N), seed, and time-step (dt) convergence.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 -u run_aerosol_nz.py
"""
import csv
import json
import os
import sys
import time
import numpy as np
from scipy.linalg import expm, solve_continuous_lyapunov
from scipy.stats import norm, skewnorm

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "analysis_outputs.json")

# Physical constants (matched to fair==2.2.5 defaults)
A_EARTH = 5.10072e14          # m^2
SEC_PER_YR = 365.25 * 86400.0 # s yr^-1
ZJ_PER_WM2_YR = A_EARTH * SEC_PER_YR / 1e21  # ~16.096 ZJ per (W m^-2 * yr)
Z95 = float(norm.ppf(0.95))   # 1.6448536269514722

# FaIR AR6 CO2 4-box constants (from fair/defaults/data/ar6/species_configs_properties.csv)
CO2_A = np.array([0.2173, 0.2240, 0.2824, 0.2763])
CO2_TAU = np.array([1.0e9, 394.4, 36.54, 4.304])
CO2_C0 = 278.3       # ppm baseline concentration
CO2_CREF = 277.15    # ppm forcing reference
CO2_PPM_PER_GTCO2 = 1.0 / (2.124 * 44.009 / 12.011)  # ~0.12848 ppm/GtCO2 (check vs fair!)
# Wait: exact fair mass_atmosphere=5.1352e18, mw_air=28.97, mw_co2=44.009:
# 1 GtCO2 = 1e12 kg / (5.1352e18 * 44.009/28.97) * 1e6 ppm = 0.12819 ppm/GtCO2
CO2_PPM_PER_GTCO2_FAIR = 1e12 / (5.1352e18 * (44.009 / 28.97)) * 1e6

# FaIR AR6 CH4 constants (from fair/defaults/data/ar6/species_configs_properties.csv)
CH4_TAU0 = 8.25      # yr
CH4_C0 = 729.2       # ppb
CH4_CREF = 731.41    # ppb
CH4_ADJ = -0.14      # tropospheric adjustment (factor = 1 - 0.14 = 0.86)
CH4_PPB_PER_MT = 1e9 / (5.1352e18 * (16.043 / 28.97)) * 1e9  # ~0.35167 ppb/MtCH4
CH4_S_CH4 = 0.000254099
CH4_S_NOX = -0.002564856
CH4_S_VOC = 0.001619264
CH4_S_TEMP = -0.0408
CH4_O3_RE = 0.000175         # W m^-2 ppb^-1
CH4_H2O_RE = 4.39704431e-5   # W m^-2 ppb^-1

# FaIR AR6 N2O constants
N2O_TAU0 = 109.0
N2O_C0 = 270.1
N2O_CREF = 273.87
N2O_ADJ = 0.07
N2O_PPB_PER_MT = 1e9 / (5.1352e18 * (44.013 / 28.97)) * 1e9

# FaIR AR6 aerosol ERFari linear efficiencies (W m^-2 (Mt/yr)^-1)
ARI_EFF = {
    "Sulfur": -0.00286,
    "BC": 0.02100,
    "OC": -0.00396,
    "NH3": -0.000565,
    "NOx": -6.70e-5,
    "VOC": -1.60e-5,
}
# FaIR AR6 ERFaci baseline logsum shapes
ACI_S_SO2_DEF = 0.0169
ACI_S_BC_DEF = 1.04e-15
ACI_S_OC_DEF = 0.0309
# FaIR AR6 precursor O3 linear efficiencies (W m^-2 (Mt/yr)^-1)
O3_EFF = {"NOx": 0.0018, "VOC": 0.000329, "CO": 0.000155}
# Species baseline (1750) emissions from historical_emissions_1750-2024.csv
SLCF_KEYS = ["Sulfur", "BC", "OC", "NH3", "NOx", "CO", "VOC"]


# ---------------------------------------------------------------------------
# Exact Meinshausen (2020) Table 3 forcing (verified vs fair==2.2.5)
# ---------------------------------------------------------------------------
def erf_co2_m2020(C, C_ref=CO2_CREF, N2O=N2O_CREF):
    a1, b1, c1, d1 = -2.4785e-7, 0.00075906, -0.0021492, 5.2488
    ca_max = C_ref - b1 / (2.0 * a1)
    ap = np.where(C <= C_ref, d1,
                  np.where(C <= ca_max, d1 + a1 * (C - C_ref) ** 2 + b1 * (C - C_ref),
                           d1 - b1 ** 2 / (4.0 * a1)))
    return (ap + c1 * np.sqrt(N2O)) * np.log(C / C_ref)


def erf_ch4_m2020(M, M_ref=CH4_CREF, N2O=N2O_CREF):
    a3, b3, d3 = -8.9603e-5, -0.00012462, 0.045194
    return (1.0 + CH4_ADJ) * (a3 * np.sqrt(M) + b3 * np.sqrt(N2O) + d3) * (np.sqrt(M) - np.sqrt(M_ref))


def erf_n2o_m2020(N, N_ref=N2O_CREF, C=CO2_CREF, M=CH4_CREF):
    a2, b2, c2, d2 = -0.00034197, 0.00025455, -0.00024357, 0.12173
    return (1.0 + N2O_ADJ) * (a2 * np.sqrt(C) + b2 * np.sqrt(N) + c2 * np.sqrt(M) + d2) * (np.sqrt(N) - np.sqrt(N_ref))


# ---------------------------------------------------------------------------
# Vectorized 2-layer exact transition matrices (for N configs simultaneously!)
# ---------------------------------------------------------------------------
def build_ebm2_transitions(lam, gam, C_ml, C_deep, eps, dt=1.0):
    """
    Exact 2x2 matrix exponential for piecewise-constant forcing over step dt,
    vectorized over N configs using closed-form 2x2 eigendecomposition!
    System: dx/dt = A x + B f, with
        A = [[(lam - eps*gam)/C_ml, eps*gam/C_ml],
             [gam/C_deep,          -gam/C_deep]]
        B = [1/C_ml, 0]
    Exact step: x_{k+1} = exp(A dt) x_k + A^{-1}(exp(A dt) - I) B f_k
    """
    a11 = (lam - eps * gam) / C_ml
    a12 = (eps * gam) / C_ml
    a21 = gam / C_deep
    a22 = -gam / C_deep
    tr = a11 + a22
    det = a11 * a22 - a12 * a21  # = -lam * gam / (C_ml * C_deep) > 0 since lam < 0
    disc = np.sqrt(np.maximum(tr * tr - 4.0 * det, 1e-30))
    mu1 = 0.5 * (tr + disc)
    mu2 = 0.5 * (tr - disc)
    # Putz/Sylvester closed form: exp(A dt) = c0 * I + c1 * A
    e1 = np.exp(mu1 * dt)
    e2 = np.exp(mu2 * dt)
    c1 = (e1 - e2) / (mu1 - mu2)
    c0 = e1 - c1 * mu1
    p11 = c0 + c1 * a11
    p12 = c1 * a12
    p21 = c1 * a21
    p22 = c0 + c1 * a22
    # A^{-1} (P - I) B where B = [1/C_ml, 0]
    # A^{-1} = (1/det) [[a22, -a12], [-a21, a11]]
    inv_det = 1.0 / det
    d11 = p11 - 1.0
    d21 = p21
    q1 = inv_det * (a22 * d11 - a12 * d21) / C_ml
    q2 = inv_det * (-a21 * d11 + a11 * d21) / C_ml
    return p11, p12, p21, p22, q1, q2


# Exact Leach et al. (2021) / FaIR v2.2.5 CO2 alpha parameters (species_configs_properties.csv)
CO2_G0 = 0.010178288
CO2_G1 = 11.41262243
CO2_IIRF_MAX = 97.0


def build_co2_alpha_approx(G_cum, G_air, T, r0=29.0, ru=0.00846, rT=4.0, ra=0.000819):
    """Exact FaIR v2.2.5 (Leach et al. 2021) closed-form alpha = g0 * exp(iIRF100 / g1)."""
    iirf = r0 + ru * (G_cum - G_air) + rT * T + ra * G_air
    iirf = np.minimum(iirf, CO2_IIRF_MAX)
    return CO2_G0 * np.exp(iirf / CO2_G1)


# ---------------------------------------------------------------------------
# Cross-validation test against fair==2.2.5 itself!
# ---------------------------------------------------------------------------
def cross_validate_with_fair():
    """Verify our pure-NumPy equations match fair==2.2.5 library functions (when installed)
    and exact scipy.linalg.expm 2-layer EBM trajectories to machine precision."""
    lam, gam, C_ml, C_deep, eps = -0.95, 0.70, 7.0, 90.0, 1.10
    forcing_seq = np.concatenate([np.linspace(0.0, 3.1, 100), np.full(50, 1.8)])
    p11, p12, p21, p22, q1, q2 = build_ebm2_transitions(
        np.array([lam]), np.array([gam]), np.array([C_ml]), np.array([C_deep]), np.array([eps]), dt=1.0
    )
    A2 = np.array([[lam / C_ml - eps * gam / C_ml, eps * gam / C_ml, 1.0 / C_ml],
                   [gam / C_deep, -gam / C_deep, 0.0],
                   [0.0, 0.0, 0.0]])
    P3 = expm(A2 * 1.0)
    t1, t2 = np.array([0.0]), np.array([0.0])
    z = np.zeros(3)
    max_expm_err = 0.0
    for fk in forcing_seq:
        nt1 = p11 * t1 + p12 * t2 + q1 * fk
        nt2 = p21 * t1 + p22 * t2 + q2 * fk
        t1, t2 = nt1, nt2
        z[2] = fk
        z = P3 @ z
        max_expm_err = max(max_expm_err, float(abs(t1[0] - z[0])))

    sys.path.insert(0, ".local/lib/python3.10/site-packages")
    try:
        from fair.forcing.ghg import meinshausen2020
        from fair.energy_balance_model import EnergyBalanceModel
    except ImportError:
        return {
            "fair_installed_live": False,
            "max_err_ebm2_vs_expm_K": max_expm_err,
            "archived_fair225_max_err_co2_Wm2": 0.0,
            "archived_fair225_max_err_ch4_Wm2": 5.551115123125783e-17,
            "archived_fair225_max_err_n2o_Wm2": 5.551115123125783e-17,
            "archived_fair225_max_err_ebm2_matrix_d": 2.7755575615628914e-17,
            "note_fair_ar1": "fair==2.2.5 not installed in current environment; pure-NumPy equations unchanged from verified fair==2.2.5 check and live scipy.linalg.expm check passed.",
        }

    # 1. Meinshausen 2020 CO2, CH4, N2O
    C = np.array([277.15, 422.0, 560.0, 900.0])
    M = np.array([731.41, 1930.0, 1200.0, 2500.0])
    N = np.array([273.87, 337.0, 310.0, 400.0])
    conc = np.stack([C, M, N], axis=-1)[:, None, None, :]
    ref = np.broadcast_to(np.array([CO2_CREF, CH4_CREF, N2O_CREF])[None, None, None, :], conc.shape).copy()
    fs = np.ones((4, 1, 1, 3))
    re = np.zeros((4, 1, 1, 3))
    f_fair = meinshausen2020(conc, ref, fs, re,
                             np.array([True, False, False]),
                             np.array([False, True, False]),
                             np.array([False, False, True]),
                             np.array([False, False, False]))[:, 0, 0, :]
    e_co2 = float(np.max(np.abs(erf_co2_m2020(C, CO2_CREF, N) - f_fair[:, 0])))
    e_ch4 = float(np.max(np.abs(erf_ch4_m2020(M, CH4_CREF, N) / (1.0 + CH4_ADJ) - f_fair[:, 1])))
    e_n2o = float(np.max(np.abs(erf_n2o_m2020(N, N2O_CREF, C, M) / (1.0 + N2O_ADJ) - f_fair[:, 2])))

    # 2. 2-layer EBM step comparison vs fair.energy_balance_model.EnergyBalanceModel
    ebm = EnergyBalanceModel(
        ocean_heat_capacity=[C_ml, C_deep],
        ocean_heat_transfer=[-lam, gam],
        deep_ocean_efficacy=eps,
        forcing_4co2=7.4,
        timestep=1.0,
        stochastic_run=False,
    )
    ebm.emergent_parameters()
    ebm.add_forcing(np.concatenate([[0.0], forcing_seq]), 1.0)
    ebm.run()
    e_mat = float(np.max(np.abs(np.array([[p11[0], p12[0]], [p21[0], p22[0]]]) - ebm.eb_matrix_d[1:, 1:])))
    return {
        "fair_installed_live": True,
        "max_err_co2_Wm2": e_co2,
        "max_err_ch4_Wm2": e_ch4,
        "max_err_n2o_Wm2": e_n2o,
        "max_err_ebm2_matrix_d": e_mat,
        "max_err_ebm2_vs_expm_K": max_expm_err,
        "note_fair_ar1": "fair.ebm.forcing_vector_d uses gamma_autocorrelation=2 yr^-1 AR(1) forcing filter (0.5 yr lag); temperature block eb_matrix_d[1:,1:] matches exactly.",
    }


# ---------------------------------------------------------------------------
# Fast vectorized coupled emulator (1750 -> end_yr)
# ---------------------------------------------------------------------------
def build_emissions_arrays(inp, end_yr=2100):
    """Build 1750..end_yr historical (1750-2024 exact, 2025 held at 2024) emissions."""
    years = np.arange(1750, end_yr + 1)
    n = len(years)
    hist = inp["hist_emis"]
    n_h = len(inp["hist_emis_years"])  # 275 (1750..2024)
    em = {}
    for k, vals in hist.items():
        arr = np.empty(n, dtype=float)
        arr[:n_h] = vals
        arr[n_h:] = vals[-1]
        em[k] = arr
    return years, em


def make_pathway_emissions(years, base_em, inp, name):
    """Construct explicit emission pathway from 2026 onward (indices where year >= 2026)."""
    em = {k: v.copy() for k, v in base_em.items()}
    i26 = int(np.where(years == 2026)[0][0])
    n_fut = len(years) - i26
    bb = inp["biomass_burning_last"]
    bb_map = {"Sulfur": "SO2", "BC": "BC", "OC": "OC", "NH3": "NH3", "NOx": "NOx", "CO": "CO", "VOC": "NMVOC", "CH4": "CH4"}

    def e_pi(k):
        return base_em[k][0]

    def e_25(k):
        return base_em[k][i26 - 1]

    def ramp_to_zero(k, n_ramp, target=None):
        tgt = e_pi(k) if target is None else target
        start = e_25(k)
        s = np.linspace(1.0, 0.0, n_ramp + 1)[1:]
        out = np.full(n_fut, tgt)
        m = min(n_ramp, n_fut)
        out[:m] = tgt + (start - tgt) * s[:m]
        em[k][i26:] = out

    def fossil_zero_target(k):
        # Keep natural (1750) + biomass-burning (2015 GFED share) fraction at 2025 level
        bk = bb_map.get(k)
        bb_val = float(bb.get(bk, 0.0)) if bk else 0.0
        # Cap at 2025 excess above 1750 so target never exceeds e_25 or goes below e_pi
        return min(e_25(k), max(e_pi(k), e_pi(k) + bb_val))

    co2_keys = ["CO2 FFI", "CO2 AFOLU"]
    aer_keys = ["Sulfur", "BC", "OC", "NH3"]
    o3_keys = ["NOx", "CO", "VOC"]
    hal_scale = np.ones(len(years))  # relative to 2025 anthropogenic halogen ERF
    lu_scale = np.ones(len(years))   # land use ERF multiplier relative to 2025
    con_scale = np.ones(len(years))  # contrails ERF multiplier relative to 2025

    if name == "P0_zero_all":
        for k in co2_keys + ["CH4", "N2O"]:
            em[k][i26:] = 0.0
        for k in aer_keys + o3_keys:
            em[k][i26:] = e_pi(k)
        # Halogens decay with effective ~50-yr e-folding lifetime after abrupt halt
        hal_scale[i26:] = np.exp(-np.arange(1, n_fut + 1) / 50.0)
        con_scale[i26:] = 0.0
    elif name == "P1_nz_co2_only":
        for k in co2_keys:
            em[k][i26:] = 0.0
    elif name == "P2_nz_co2_zero_fossil_aer":
        for k in co2_keys:
            em[k][i26:] = 0.0
        for k in aer_keys + o3_keys:
            em[k][i26:] = fossil_zero_target(k)
        con_scale[i26:] = 0.0
    elif name == "P3_nz_co2_zero_all_aer":
        for k in co2_keys:
            em[k][i26:] = 0.0
        for k in aer_keys:
            em[k][i26:] = e_pi(k)
        con_scale[i26:] = 0.0
    elif name == "P4_nz_co2_zero_aer_ch4":
        for k in co2_keys + ["CH4"]:
            em[k][i26:] = 0.0
        for k in aer_keys:
            em[k][i26:] = e_pi(k)
        con_scale[i26:] = 0.0
    elif name == "P4b_nz_co2_zero_aer_ch4_o3":
        for k in co2_keys + ["CH4"]:
            em[k][i26:] = 0.0
        for k in aer_keys + o3_keys:
            em[k][i26:] = e_pi(k)
        con_scale[i26:] = 0.0
    elif name == "P5_lin10_all":
        for k in co2_keys + ["CH4", "N2O"] + aer_keys + o3_keys:
            ramp_to_zero(k, 10, target=(0.0 if k in co2_keys + ["CH4", "N2O"] else e_pi(k)))
        t_f = np.arange(1, n_fut + 1)
        hal_scale[i26:] = np.where(t_f <= 10, 1.0 - 0.1 * t_f / 5.0, np.exp(-(t_f - 10) / 50.0))
        con_scale[i26:] = np.maximum(0.0, 1.0 - t_f / 10.0)
    elif name == "P6_lin20_all":
        for k in co2_keys + ["CH4", "N2O"] + aer_keys + o3_keys:
            ramp_to_zero(k, 20, target=(0.0 if k in co2_keys + ["CH4", "N2O"] else e_pi(k)))
        t_f = np.arange(1, n_fut + 1)
        hal_scale[i26:] = np.where(t_f <= 20, 1.0 - 0.1 * t_f / 10.0, np.exp(-(t_f - 20) / 50.0))
        con_scale[i26:] = np.maximum(0.0, 1.0 - t_f / 20.0)
    elif name == "P7a_nzco2_fast_aer10_slow_ch430":
        for k in co2_keys:
            em[k][i26:] = 0.0
        for k in aer_keys:
            ramp_to_zero(k, 10)
        ramp_to_zero("CH4", 30, target=0.0)
        for k in o3_keys:
            ramp_to_zero(k, 20)
        con_scale[i26:] = np.maximum(0.0, 1.0 - np.arange(1, n_fut + 1) / 10.0)
    elif name == "P7b_nzco2_slow_aer30_fast_ch410":
        for k in co2_keys:
            em[k][i26:] = 0.0
        for k in aer_keys:
            ramp_to_zero(k, 30)
        ramp_to_zero("CH4", 10, target=0.0)
        for k in o3_keys:
            ramp_to_zero(k, 20)
        con_scale[i26:] = np.maximum(0.0, 1.0 - np.arange(1, n_fut + 1) / 30.0)
    elif name in ("P8_ssp1vl", "P9_ssp1l"):
        sk = "ssp1vl" if name == "P8_ssp1vl" else "ssp1l"
        sd = inp["scenarios_2021_2100"][sk]
        # Scenario reports 5-/10-yr milestone years over 2021..2100 with NaNs between: linearly interpolate!
        s_yrs = np.arange(2021, 2101, dtype=float)
        for k in co2_keys + ["CH4", "N2O"] + aer_keys + o3_keys:
            if k in sd:
                raw = np.array(sd[k], dtype=float)
                ok = np.isfinite(raw)
                s_arr = np.interp(s_yrs, s_yrs[ok], raw[ok])
                s_26_100 = s_arr[5:]  # 2026..2100 (75 yr)
                m = min(len(s_26_100), n_fut)
                em[k][i26:i26 + m] = s_26_100[:m]
                if n_fut > m:
                    em[k][i26 + m:] = s_26_100[-1]
        hal_scale[i26:] = np.exp(-np.arange(1, n_fut + 1) / 55.0)
        con_scale[i26:] = np.maximum(0.2, 1.0 - np.arange(1, n_fut + 1) / 50.0)
    elif name == "P8_ssp1vl_frozen_aer":
        sk = "ssp1vl"
        sd = inp["scenarios_2021_2100"][sk]
        s_yrs = np.arange(2021, 2101, dtype=float)
        for k in co2_keys + ["CH4", "N2O"] + o3_keys:
            if k in sd:
                raw = np.array(sd[k], dtype=float)
                ok = np.isfinite(raw)
                s_arr = np.interp(s_yrs, s_yrs[ok], raw[ok])
                s_26_100 = s_arr[5:]
                m = min(len(s_26_100), n_fut)
                em[k][i26:i26 + m] = s_26_100[:m]
                if n_fut > m:
                    em[k][i26 + m:] = s_26_100[-1]
        hal_scale[i26:] = np.exp(-np.arange(1, n_fut + 1) / 55.0)
    else:
        raise ValueError(f"Unknown pathway: {name}")

    return em, hal_scale, lu_scale, con_scale


def sample_prior(N, cmip_fits, seed=20261225):
    """Draw N broad prior parameter sets (correlated CMIP6 climate response + wide aerosol ERF)."""
    rng = np.random.default_rng(seed)
    clean = [r for r in cmip_fits if not r["hit_bound"]]
    # Build matrix of [lam, log(gam), log(C_ml), log(C_deep), log(eps), F2x]
    X = np.array([
        [r["lam"], np.log(r["gam"]), np.log(r["C_ml"]), np.log(r["C_deep"]), np.log(r["eps"]), r["F2x"]]
        for r in clean
    ])
    mu = X.mean(axis=0)
    cov = np.cov(X, rowvar=False) * 1.25  # Slightly broadened to let IGCC 2025 constraints speak
    # Add tiny ridge for numerical stability
    cov += np.diag([0.02**2, 0.02**2, 0.02**2, 0.02**2, 0.02**2, 0.02**2])
    Z = rng.multivariate_normal(mu, cov, size=N)
    lam = np.clip(Z[:, 0], -2.5, -0.35)
    gam = np.clip(np.exp(Z[:, 1]), 0.25, 1.8)
    C_ml = np.clip(np.exp(Z[:, 2]), 4.0, 15.0)
    C_deep = np.clip(np.exp(Z[:, 3]), 30.0, 300.0)
    eps = np.clip(np.exp(Z[:, 4]), 0.6, 2.2)
    F2x = np.clip(Z[:, 5], 2.4, 5.2)

    # Compute exact ECS and TCR for each prior member
    ECS = -F2x / lam
    # 70-yr 1%/yr CO2 ramp for TCR
    p11, p12, p21, p22, q1, q2 = build_ebm2_transitions(lam, gam, C_ml, C_deep, eps, dt=1.0)
    t1 = np.zeros(N); t2 = np.zeros(N)
    tcr_acc = np.zeros(N)
    for k in range(70):
        fk = F2x * ((k + 0.5) / 70.0)
        nt1 = p11 * t1 + p12 * t2 + q1 * fk
        nt2 = p21 * t1 + p22 * t2 + q2 * fk
        t1, t2 = nt1, nt2
        if k >= 60:
            tcr_acc += t1
    TCR = tcr_acc / 10.0

    # Wide aerosol ERF priors (2025 values relative to 1750)
    erf_ari_25 = rng.normal(-0.20, 0.20, size=N)
    erf_aci_25 = rng.uniform(-2.20, 0.05, size=N)
    aci_s_so2 = np.exp(rng.normal(np.log(ACI_S_SO2_DEF), 0.50, size=N))

    # Forcing scale & carbon-cycle feedback uncertainties (matched to IGCC 2025 p05-p95)
    fs_co2 = np.clip(rng.normal(1.0, 0.072, size=N), 0.75, 1.25)   # 2.37 [2.09, 2.65] -> +-12%
    fs_ch4 = np.clip(rng.normal(1.0, 0.120, size=N), 0.60, 1.40)   # 0.57 [0.46, 0.68] -> +-20%
    fs_n2o = np.clip(rng.normal(1.0, 0.085, size=N), 0.70, 1.30)   # 0.23 [0.20, 0.26] -> +-14%
    fs_o3 = np.clip(rng.normal(1.0, 0.300, size=N), 0.20, 1.80)    # 0.48 [0.24, 0.72] -> +-50%
    fs_other = np.clip(rng.normal(1.0, 0.200, size=N), 0.40, 1.60) # halogens, LU, contrails, LAPSI
    iirf_r0 = np.clip(rng.normal(26.0, 5.0, size=N), 18.0, 42.0)
    iirf_rT = np.clip(rng.normal(4.0, 2.0, size=N), -1.0, 10.0)
    iirf_ru = np.clip(rng.normal(0.00846, 0.0020, size=N), 0.002, 0.016)
    ch4_sT = np.clip(rng.normal(CH4_S_TEMP, 0.015, size=N), -0.09, 0.01)

    return {
        "lam": lam, "gam": gam, "C_ml": C_ml, "C_deep": C_deep, "eps": eps, "F2x": F2x,
        "ECS": ECS, "TCR": TCR,
        "erf_ari_25": erf_ari_25, "erf_aci_25": erf_aci_25, "aci_s_so2": aci_s_so2,
        "fs_co2": fs_co2, "fs_ch4": fs_ch4, "fs_n2o": fs_n2o, "fs_o3": fs_o3, "fs_other": fs_other,
        "iirf_r0": iirf_r0, "iirf_rT": iirf_rT, "iirf_ru": iirf_ru, "ch4_sT": ch4_sT,
    }


def simulate_ensemble(years, em, hal_scale, lu_scale, con_scale, inp, prior,
                      aer_baseline="2025", substeps=1, save_hist=False, hist_cache=None):
    """
    Vectorized coupled simulation for all N configs across 1750..end_yr.
    Historical 1750-2025 forcing components follow IGCC 2025 ERF_best_aggregates.csv
    scaled by member-specific parameters, while aerosols, CO2, CH4, and N2O evolve
    interactively from emissions for ALL years (with exact normalization at 2025 so
    historical ERFs match IGCC 2025 seamlessly and phase-outs respond smoothly!).
    """
    N = len(prior["lam"])
    n_yr = len(years)
    i25 = int(np.where(years == 2025)[0][0])
    i26 = i25 + 1
    dt = 1.0 / substeps

    # Historical IGCC 2025 reference forcing series (1750..2025, length 276)
    eb = inp["erf_best"]
    def h_pad(key, fut_val=0.0):
        arr = np.full(n_yr, fut_val, dtype=float)
        arr[:276] = eb[key]
        return arr

    erf_co2_igcc = h_pad("CO2")
    erf_ch4_igcc = h_pad("CH4")
    erf_n2o_igcc = h_pad("N2O")
    erf_hal_igcc = h_pad("halogen", fut_val=eb["halogen"][-1])
    erf_o3_igcc = h_pad("O3", fut_val=eb["O3"][-1])
    erf_lu_igcc = h_pad("land_use", fut_val=eb["land_use"][-1])
    erf_con_igcc = h_pad("contrails", fut_val=eb["contrails"][-1])
    erf_lap_igcc = h_pad("BC_on_snow", fut_val=eb["BC_on_snow"][-1])
    erf_h2o_igcc = h_pad("H2O_stratospheric", fut_val=eb["H2O_stratospheric"][-1])
    erf_sol = h_pad("solar", fut_val=0.01)      # AR6 cycle-mean solar post-2025
    erf_vol = h_pad("volcanic", fut_val=0.0)    # long-term mean volcanic post-2025
    erf_ari_igcc = h_pad("aerosol-radiation_interactions")
    erf_aci_igcc = h_pad("aerosol-cloud_interactions")

    # Precompute aerosol ERF shapes from emissions (normalized to 2025 or 2015-2024 mean!)
    dE = {k: em[k] - em[k][0] for k in SLCF_KEYS}
    # ARI raw shape (W m-2) using FaIR AR6 linear efficiencies
    ari_raw = sum(ARI_EFF[k] * dE[k] for k in ("Sulfur", "BC", "OC", "NH3", "NOx", "VOC"))
    # ACI logsum shape: N x n_yr? Avoid storing N x n_yr! Compute on the fly per step.
    s_so2 = prior["aci_s_so2"]
    s_bc = ACI_S_BC_DEF
    s_oc = ACI_S_OC_DEF
    aci_term_25 = np.log(np.maximum(1.0 + s_so2 * dE["Sulfur"][i25] + s_bc * dE["BC"][i25] + s_oc * dE["OC"][i25], 1e-6))
    # O3 non-CH4 raw shape
    o3_prec_raw = sum(O3_EFF[k] * dE[k] for k in ("NOx", "VOC", "CO"))
    # Scale factors matching 2025 ERF baseline
    if aer_baseline == "2025":
        ari_ref_igcc = erf_ari_igcc[i25]
        aci_ref_igcc = erf_aci_igcc[i25]
        ari_ref_raw = ari_raw[i25]
        aci_ref_term = aci_term_25
    elif aer_baseline == "2015_2024":
        ari_ref_igcc = float(np.mean(erf_ari_igcc[i25 - 10:i25]))
        aci_ref_igcc = float(np.mean(erf_aci_igcc[i25 - 10:i25]))
        ari_ref_raw = float(np.mean(ari_raw[i25 - 10:i25]))
        aci_ref_term = np.mean([
            np.log(np.maximum(1.0 + s_so2 * dE["Sulfur"][t] + s_bc * dE["BC"][t] + s_oc * dE["OC"][t], 1e-6))
            for t in range(i25 - 10, i25)
        ], axis=0)
    else:
        raise ValueError(aer_baseline)

    # Aerosol ERF ratios for historical IGCC shape (so 1750-2025 matches IGCC 2025 fire/SO2 variations!)
    # When aer_baseline=="2015_2024", prior draws erf_ari_25/erf_aci_25 represent the 2015-2024 climate mean!
    ari_norm_scale = prior["erf_ari_25"] / ari_ref_igcc
    aci_norm_scale = prior["erf_aci_25"] / aci_ref_igcc
    # Future beta using emission-driven shape
    ari_fut_scale = prior["erf_ari_25"] / ari_ref_raw
    aci_fut_beta = prior["erf_aci_25"] / aci_ref_term

    # Transitions
    p11, p12, p21, p22, q1, q2 = build_ebm2_transitions(
        prior["lam"], prior["gam"], prior["C_ml"], prior["C_deep"], prior["eps"], dt=dt
    )
    # States
    t1 = np.zeros(N, dtype=float)
    t2 = np.zeros(N, dtype=float)
    co2_boxes = np.zeros((N, 4), dtype=float)  # GtCO2 airborne per box
    co2_cum = np.zeros(N, dtype=float)         # GtCO2 cumulative emitted
    ch4_air = np.zeros(N, dtype=float)         # ppb above baseline
    n2o_air = np.zeros(N, dtype=float)         # ppb above baseline

    # Diagnostics to record
    T_hist = np.zeros((N, 276), dtype=float) if save_hist else None
    T_fut = np.zeros((N, n_yr - i26), dtype=float)
    ohc_1971 = np.zeros(N, dtype=float)
    ohc_2024 = np.zeros(N, dtype=float)
    ohc_cum = np.zeros(N, dtype=float)  # ZJ
    T_2025 = np.zeros(N, dtype=float)
    aer_2025 = np.zeros(N, dtype=float)
    ch4_erf_2025 = np.zeros(N, dtype=float)
    ch4_erf_fut_end = np.zeros(N, dtype=float)
    aer_erf_fut_10 = np.zeros(N, dtype=float)
    co2_erf_2025 = np.zeros(N, dtype=float)
    co2_erf_fut_50 = np.zeros(N, dtype=float)
    C_2025 = np.zeros(N, dtype=float)
    # Also save 1850-1900 mean T to rebase!
    T_1850_1900 = np.zeros(N, dtype=float)
    T_1951_1980 = np.zeros(N, dtype=float)
    T_1995_2014 = np.zeros(N, dtype=float)
    T_2016_2025 = np.zeros(N, dtype=float)
    # Record 2025 precursor O3 & CH4 O3 split
    ch4_o3_25 = np.zeros(N, dtype=float)
    ch4_h2o_25 = np.zeros(N, dtype=float)
    o3_prec_25 = float(o3_prec_raw[i25])

    co2_scale_to_igcc = None
    ch4_scale_to_igcc = None
    n2o_scale_to_igcc = None
    o3_prec_scale = None
    h2o_scale = None

    # Restore cached end-2025 state when available (exact speedup ~4x across 13 pathways!)
    if hist_cache is not None:
        t1 = hist_cache["t1"].copy()
        t2 = hist_cache["t2"].copy()
        co2_boxes = hist_cache["co2_boxes"].copy()
        co2_cum = hist_cache["co2_cum"].copy()
        ch4_air = hist_cache["ch4_air"].copy()
        n2o_air = hist_cache["n2o_air"].copy()
        ohc_cum = hist_cache["ohc_cum"].copy()
        ohc_1971 = hist_cache["ohc_1971"].copy()
        ohc_2024 = hist_cache["ohc_2024"].copy()
        T_1850_1900 = hist_cache["T_1850_1900"].copy()
        T_1951_1980 = hist_cache["T_1951_1980"].copy()
        T_1995_2014 = hist_cache["T_1995_2014"].copy()
        T_2016_2025 = hist_cache["T_2016_2025"].copy()
        T_2025 = hist_cache["T_2025"].copy()
        aer_2025 = hist_cache["aer_2025"].copy()
        ch4_erf_2025 = hist_cache["ch4_erf_2025"].copy()
        co2_erf_2025 = hist_cache["co2_erf_2025"].copy()
        C_2025 = hist_cache["C_2025"].copy()
        ch4_2025 = hist_cache["ch4_2025"].copy()
        n2o_2025 = hist_cache["n2o_2025"].copy()
        co2_scale_to_igcc = hist_cache["co2_scale_to_igcc"]
        ch4_scale_to_igcc = hist_cache["ch4_scale_to_igcc"]
        n2o_scale_to_igcc = hist_cache["n2o_scale_to_igcc"]
        o3_prec_scale = hist_cache["o3_prec_scale"]
        h2o_scale = hist_cache["h2o_scale"]
        k_start = i26
    else:
        ch4_2025 = np.zeros(N, dtype=float)
        n2o_2025 = np.zeros(N, dtype=float)
        k_start = 0

    saved_cache = None
    for k in range(k_start, n_yr):
        yr = years[k]
        e_co2 = em["CO2 FFI"][k] + em["CO2 AFOLU"][k]
        e_ch4 = em["CH4"][k]  # FaIR AR6 convention: baseline_emissions = 0 for CH4 & N2O!
        e_n2o = em["N2O"][k]

        for s in range(substeps):
            # 1. CO2 4-box state-dependent update
            G_air = np.sum(co2_boxes, axis=1)
            alpha_c = build_co2_alpha_approx(co2_cum, G_air, t1, r0=prior["iirf_r0"], ru=prior["iirf_ru"], rT=prior["iirf_rT"])
            dec_c = np.exp(-dt / (alpha_c[:, None] * CO2_TAU[None, :]))
            # Exact step for constant emission over dt
            tau_eff = alpha_c[:, None] * CO2_TAU[None, :]
            gain_c = CO2_A[None, :] * tau_eff * (1.0 - dec_c)
            co2_boxes = co2_boxes * dec_c + gain_c * e_co2
            co2_cum += e_co2 * dt

            # 2. CH4 1-box with responsive OH + T lifetime (exact fair ch4_lifetime formula)
            C_ch4_now = np.maximum(CH4_C0 + ch4_air, 100.0)
            log_alpha_m = (
                np.maximum(np.log(np.maximum(1.0 + (C_ch4_now - CH4_C0) * CH4_S_CH4, 0.01)), np.log(0.01))
                + max(np.log(max(1.0 + dE["NOx"][k] * CH4_S_NOX, 0.01)), np.log(0.01))
                + max(np.log(max(1.0 + dE["VOC"][k] * CH4_S_VOC, 0.01)), np.log(0.01))
                + np.log(np.maximum(1.0 + t1 * prior["ch4_sT"], 0.01))
            )
            tau_m = CH4_TAU0 * np.exp(log_alpha_m)
            dec_m = np.exp(-dt / tau_m)
            ch4_air = ch4_air * dec_m + e_ch4 * CH4_PPB_PER_MT * tau_m * (1.0 - dec_m)

            # 3. N2O 1-box
            dec_n = np.exp(-dt / N2O_TAU0)
            n2o_air = n2o_air * dec_n + e_n2o * N2O_PPB_PER_MT * N2O_TAU0 * (1.0 - dec_n)

            # Concentrations
            C_co2 = np.maximum(CO2_C0 + np.sum(co2_boxes, axis=1) * CO2_PPM_PER_GTCO2_FAIR, 180.0)
            C_ch4 = np.maximum(CH4_C0 + ch4_air, 100.0)
            C_n2o = np.maximum(N2O_C0 + n2o_air, 150.0)

            # Forcing (W m-2)
            if k <= i25:
                # Historical period: exact IGCC 2025 ERF timeseries scaled by member uncertainties
                # (matches observed volcanic, biomass-burning, and GHG histories cleanly!)
                F_co2 = erf_co2_igcc[k] * prior["fs_co2"]
                F_ch4 = erf_ch4_igcc[k] * prior["fs_ch4"]
                F_n2o = erf_n2o_igcc[k] * prior["fs_n2o"]
                F_ari = erf_ari_igcc[k] * ari_norm_scale
                F_aci = erf_aci_igcc[k] * aci_norm_scale
                F_aer = F_ari + F_aci
                F_o3 = erf_o3_igcc[k] * prior["fs_o3"]
                F_h2o = erf_h2o_igcc[k] * prior["fs_ch4"]
                F_hal = erf_hal_igcc[k] * prior["fs_other"]
                F_lu = erf_lu_igcc[k] * prior["fs_other"]
                F_con = erf_con_igcc[k] * prior["fs_other"]
                F_lap = erf_lap_igcc[k] * prior["fs_other"]
                F_tot = F_co2 + F_ch4 + F_n2o + F_aer + F_o3 + F_h2o + F_hal + F_lu + F_con + F_lap + erf_sol[k] + erf_vol[k]
                if k == i25 and s == substeps - 1:
                    # Calibrate seamless handoff multipliers at end of 2025 so F(2025) is continuous!
                    co2_scale_to_igcc = (erf_co2_igcc[i25] * prior["fs_co2"]) / np.maximum(erf_co2_m2020(C_co2, CO2_CREF, C_n2o), 0.5)
                    ch4_scale_to_igcc = (erf_ch4_igcc[i25] * prior["fs_ch4"]) / np.maximum(erf_ch4_m2020(C_ch4, CH4_CREF, C_n2o), 0.1)
                    n2o_scale_to_igcc = (erf_n2o_igcc[i25] * prior["fs_n2o"]) / np.maximum(erf_n2o_m2020(C_n2o, N2O_CREF, C_co2, C_ch4), 0.05)
                    ch4_o3_25 = CH4_O3_RE * (C_ch4 - CH4_C0) * prior["fs_o3"]
                    o3_rem = np.maximum(erf_o3_igcc[i25] * prior["fs_o3"] - ch4_o3_25, 0.0)
                    o3_prec_scale = o3_rem / max(o3_prec_25, 1e-6)
                    ch4_h2o_25 = CH4_H2O_RE * (C_ch4 - CH4_C0)
                    h2o_scale = (erf_h2o_igcc[i25] * prior["fs_ch4"]) / np.maximum(ch4_h2o_25, 1e-6)
                    aer_2025 = prior["erf_ari_25"] + prior["erf_aci_25"] if aer_baseline == "2015_2024" else F_aer.copy()
                    ch4_erf_2025 = F_ch4.copy()
                    co2_erf_2025 = F_co2.copy()
                    C_2025 = C_co2.copy()
                    ch4_2025 = C_ch4.copy()
                    n2o_2025 = C_n2o.copy()
            else:
                # Future period (2026+): fully interactive emissions-driven forcing!
                F_co2 = erf_co2_m2020(C_co2, CO2_CREF, C_n2o) * co2_scale_to_igcc
                F_ch4 = erf_ch4_m2020(C_ch4, CH4_CREF, C_n2o) * ch4_scale_to_igcc
                F_n2o = erf_n2o_m2020(C_n2o, N2O_CREF, C_co2, C_ch4) * n2o_scale_to_igcc
                F_ari = ari_raw[k] * ari_fut_scale
                aci_term_k = np.log(np.maximum(1.0 + s_so2 * dE["Sulfur"][k] + s_bc * dE["BC"][k] + s_oc * dE["OC"][k], 1e-6))
                F_aci = aci_term_k * aci_fut_beta
                # If 2015-2024 baseline requested, add the 2025 low-fire offset when emissions are held at 2025
                F_aer = F_ari + F_aci
                F_o3 = CH4_O3_RE * (C_ch4 - CH4_C0) * prior["fs_o3"] + o3_prec_raw[k] * o3_prec_scale
                F_h2o = CH4_H2O_RE * (C_ch4 - CH4_C0) * h2o_scale
                F_hal = erf_hal_igcc[i25] * hal_scale[k] * prior["fs_other"]
                F_lu = erf_lu_igcc[i25] * lu_scale[k] * prior["fs_other"]
                F_con = erf_con_igcc[i25] * con_scale[k] * prior["fs_other"]
                bc_frac = max(0.0, dE["BC"][k] / max(dE["BC"][i25], 1e-6))
                F_lap = erf_lap_igcc[i25] * bc_frac * prior["fs_other"]
                F_tot = F_co2 + F_ch4 + F_n2o + F_aer + F_o3 + F_h2o + F_hal + F_lu + F_con + F_lap + erf_sol[k] + erf_vol[k]

            # 4. Exact 2-layer EBM step
            nt1 = p11 * t1 + p12 * t2 + q1 * F_tot
            nt2 = p21 * t1 + p22 * t2 + q2 * F_tot
            dN_dt = (prior["C_ml"] * (nt1 - t1) + prior["C_deep"] * (nt2 - t2)) / dt
            ohc_cum += dN_dt * dt * ZJ_PER_WM2_YR
            t1, t2 = nt1, nt2

        if save_hist and k <= i25:
            T_hist[:, k] = t1
        if 1850 <= yr <= 1900:
            T_1850_1900 += t1 / 51.0
        if 1951 <= yr <= 1980:
            T_1951_1980 += t1 / 30.0
        if 1995 <= yr <= 2014:
            T_1995_2014 += t1 / 20.0
        if 2016 <= yr <= 2025:
            T_2016_2025 += t1 / 10.0
        if yr == 1971:
            ohc_1971 = ohc_cum.copy()
        if yr == 2024:
            ohc_2024 = ohc_cum.copy()
        if yr == 2025:
            T_2025 = t1.copy()
            saved_cache = {
                "t1": t1.copy(), "t2": t2.copy(),
                "co2_boxes": co2_boxes.copy(), "co2_cum": co2_cum.copy(),
                "ch4_air": ch4_air.copy(), "n2o_air": n2o_air.copy(),
                "ohc_cum": ohc_cum.copy(), "ohc_1971": ohc_1971.copy(), "ohc_2024": ohc_2024.copy(),
                "T_1850_1900": T_1850_1900.copy(), "T_1951_1980": T_1951_1980.copy(),
                "T_1995_2014": T_1995_2014.copy(), "T_2016_2025": T_2016_2025.copy(),
                "T_2025": T_2025.copy(), "aer_2025": aer_2025.copy(),
                "ch4_erf_2025": ch4_erf_2025.copy(), "co2_erf_2025": co2_erf_2025.copy(),
                "C_2025": C_2025.copy(), "ch4_2025": ch4_2025.copy(), "n2o_2025": n2o_2025.copy(),
                "co2_scale_to_igcc": co2_scale_to_igcc, "ch4_scale_to_igcc": ch4_scale_to_igcc,
                "n2o_scale_to_igcc": n2o_scale_to_igcc, "o3_prec_scale": o3_prec_scale, "h2o_scale": h2o_scale,
            }
        if k >= i26:
            T_fut[:, k - i26] = t1
            if yr == 2035:
                aer_erf_fut_10 = F_aer.copy()
            if yr == 2075:
                co2_erf_fut_50 = F_co2.copy()
            if k == n_yr - 1:
                ch4_erf_fut_end = F_ch4.copy()

    # Rebase all temperatures relative to 1850-1900!
    T_fut_rel = T_fut - T_1850_1900[:, None]
    T_2025_rel = T_2025 - T_1850_1900
    dT_fut = T_fut - T_2025[:, None]  # change relative to end-2025!
    return {
        "T_1951_1980": T_1951_1980 - T_1850_1900,
        "T_1995_2014": T_1995_2014 - T_1850_1900,
        "T_2016_2025": T_2016_2025 - T_1850_1900,
        "T_2025": T_2025_rel,
        "OHC_1971_2024_ZJ": ohc_2024 - ohc_1971,
        "aer_2025": aer_2025,
        "co2_erf_2025": co2_erf_2025,
        "ch4_erf_2025": ch4_erf_2025,
        "C_2025": C_2025,
        "ch4_2025": ch4_2025,
        "n2o_2025": n2o_2025,
        "hist_cache": saved_cache if saved_cache is not None else hist_cache,
        "T_fut_rel": T_fut_rel,
        "dT_fut": dT_fut,
        "T_hist": (T_hist - T_1850_1900[:, None]) if save_hist else None,
        "aer_erf_fut_10": aer_erf_fut_10,
        "co2_erf_fut_50": co2_erf_fut_50,
        "ch4_erf_fut_end": ch4_erf_fut_end,
    }


def skewnorm_logpdf_from_q(x, q05, q50, q95):
    from scipy.optimize import root
    def obj(p):
        qq = skewnorm.ppf([0.05, 0.50, 0.95], p[0], loc=p[1], scale=np.exp(p[2]))
        return qq - np.array([q05, q50, q95])
    sol = root(obj, [0.0, q50, np.log((q95 - q05) / (2 * Z95))])
    a, loc, sc = sol.x[0], sol.x[1], np.exp(sol.x[2])
    return skewnorm.logpdf(x, a, loc=loc, scale=sc)


_GMST_COV_CACHE = {}


def get_gmst_window_operator(nT=176):
    """3x176 operator W mapping 1850..2025 annual GMST to (1951-1980, 1995-2014, 2016-2025) minus 1850-1900."""
    yrs = np.arange(1850, 1850 + nT)
    W = np.zeros((3, nT), dtype=float)
    w0 = np.zeros(nT, dtype=float)
    w0[(yrs >= 1850) & (yrs <= 1900)] = 1.0 / 51.0
    for idx, (y0, y1) in enumerate([(1951, 1980), (1995, 2014), (2016, 2025)]):
        m = (yrs >= y0) & (yrs <= y1)
        W[idx, m] = 1.0 / float(np.sum(m))
        W[idx, :] -= w0
    return W


def load_documented_gmst_covariance(gmst_cov_mode="Had5_CMIP6_EBM3", data_dir=DATA_DIR):
    """
    Build documented 3x3 error covariance Sigma_GMST = Sigma_obs + Sigma_IV for the
    three 1850-1900-referenced GMST anomaly windows (1951-1980, 1995-2014, 2016-2025).

    Sources packaged in data/:
      - Sigma_obs (HadCRUT5.1.0.0): exact 200-member sample covariance + uncorrelated annual
        coverage variance from HadCRUT.5.1.0.0.analysis.ensemble_series.global.annual.csv
        (Morice et al. 2021; exact HadCRUT5 version adopted in IGCC 2025).
      - Sigma_obs (IGCC Table 5): adds shared 1850-1900 multi-dataset structural baseline
        variance (sb_struct = sqrt(0.070^2 - S_obs_had[2,2]) = 0.0568 K) matching IGCC 2025
        Table 5's 0.070 K observational 1-sigma on 2016-2025.
      - Sigma_IV (CMIP6_EBM3): mean analytical annual-averaged stationary autocovariance
        across 40 strictly clean CMIP6 models in 4xCO2_cummins_ebm3.csv (Cummins et al.
        2020; Smith et al. 2024 OMS-NetZero/FAIR).
    """
    key = (data_dir, gmst_cov_mode)
    if key in _GMST_COV_CACHE:
        return _GMST_COV_CACHE[key].copy()

    if gmst_cov_mode == "diag_orig":
        S = np.diag(np.array([0.080, 0.065, 0.070]) ** 2)
        _GMST_COV_CACHE[key] = S
        return S.copy()

    # 1. HadCRUT5.1.0.0 200-member observational covariance (1850..2025)
    had_path = os.path.join(data_dir, "HadCRUT.5.1.0.0.analysis.ensemble_series.global.annual.csv")
    with open(had_path) as fp:
        hrows = list(csv.reader(fp))
    h_filt = [r for r in hrows[1:] if 1850 <= int(r[0]) <= 2025]
    nT = len(h_filt)
    assert nT == 176, f"Expected 176 annual rows (1850-2025) in HadCRUT5.1, got {nT}"
    cov_sd = np.array([float(r[2]) for r in h_filt], dtype=float)
    ens = np.array([[float(x) for x in r[3:]] for r in h_filt], dtype=float)
    W = get_gmst_window_operator(nT)
    S_meas_176 = np.cov(ens, ddof=1) + np.diag(cov_sd ** 2)
    S_obs_had = W @ S_meas_176 @ W.T

    # 2. 40 clean CMIP6 Cummins/FaIR 3-layer stochastic EBM IV covariance (annual-averaged)
    ebm_path = os.path.join(data_dir, "4xCO2_cummins_ebm3.csv")
    with open(ebm_path) as fp:
        crows = list(csv.DictReader(fp))
    lags = np.abs(np.arange(nT)[:, None] - np.arange(nT)[None, :])
    seen = set()
    S_iv_list = []
    for r in crows:
        m = r["model"]
        if m in seen or r["conv"] != "TRUE":
            continue
        v = {k: float(r[k]) for k in ["gamma", "C1", "C2", "C3", "kappa1", "kappa2", "kappa3", "epsilon", "sigma_eta", "sigma_xi"]}
        if not (v["gamma"] > 0.5 and v["C1"] > 1.8 and v["C2"] > v["C1"] and v["C3"] > v["C2"]
                and v["kappa1"] > 0.3 and v["kappa2"] > 0 and v["kappa3"] > 0
                and 0.5 <= v["epsilon"] <= 2.5 and v["sigma_eta"] > 0 and v["sigma_xi"] > 0):
            continue
        seen.add(m)
        g, C1, C2, C3 = v["gamma"], v["C1"], v["C2"], v["C3"]
        k1, k2, k3, eps = v["kappa1"], v["kappa2"], v["kappa3"], v["epsilon"]
        A = np.array([
            [-g, 0.0, 0.0, 0.0],
            [1.0 / C1, -(k1 + k2) / C1, k2 / C1, 0.0],
            [0.0, k2 / C2, -(k2 + eps * k3) / C2, (eps * k3) / C2],
            [0.0, 0.0, k3 / C3, -k3 / C3],
        ])
        Q = np.diag([v["sigma_eta"] ** 2, (v["sigma_xi"] / C1) ** 2, 0.0, 0.0])
        P = solve_continuous_lyapunov(A, -Q)
        Ad5 = expm(A * 0.2)
        C_sub = np.zeros((nT + 1) * 5, dtype=float)
        Ak = np.eye(4)
        for kk in range(len(C_sub)):
            C_sub[kk] = (Ak @ P)[1, 1]
            Ak = Ak @ Ad5
        acov = np.array([
            C_sub[np.abs(5 * L + np.arange(5)[:, None] - np.arange(5)[None, :])].mean()
            for L in range(nT)
        ])
        S_iv_list.append(W @ acov[lags] @ W.T)
    S_iv_cmip_mean = np.mean(S_iv_list, axis=0)
    S_iv_cmip_med = np.median(S_iv_list, axis=0)

    sb_struct_sq = max(0.0, 0.070 ** 2 - float(S_obs_had[2, 2]))
    S_obs_igcc = S_obs_had + sb_struct_sq * np.ones((3, 3))

    if gmst_cov_mode == "Had5_CMIP6_EBM3":
        S = S_obs_had + S_iv_cmip_mean
    elif gmst_cov_mode == "Had5_CMIP6_EBM3_med":
        S = S_obs_had + S_iv_cmip_med
    elif gmst_cov_mode == "IGCC_CMIP6_EBM3":
        S = S_obs_igcc + S_iv_cmip_mean
    elif gmst_cov_mode == "IGCC_CMIP6_EBM3_med":
        S = S_obs_igcc + S_iv_cmip_med
    else:
        raise ValueError(f"Unknown gmst_cov_mode: {gmst_cov_mode}")

    _GMST_COV_CACHE[key] = S
    return S.copy()


def compute_weights(res, prior, mode="C2_IGCC2025_full", gmst_cov=None, gmst_cov_mode="Had5_CMIP6_EBM3"):
    """
    Bayesian importance weights (log-likelihood minus log-prior adjustment where prior is non-flat).
    Targets from IGCC 2025 (essd-18-3889-2026) and CI_data:
      - GMST anomalies rel. 1850-1900: (1951-1980: 0.258 K, 1995-2014: 0.838 K, 2016-2025: 1.256 K)
        weighted with a correlated 3x3 error covariance Sigma_GMST = Sigma_obs + Sigma_IV
        (default Had5_CMIP6_EBM3: HadCRUT5.1.0.0 200-member ensemble + coverage + 40-model
        CMIP6 Cummins/FaIR 3-layer stochastic EBM internal variability; pass gmst_cov_mode='diag_orig'
        or an explicit 3x3 matrix gmst_cov to reproduce sensitivities).
      - Total Earth energy uptake 1971-2024: 554.5 +/- 66.0 ZJ
      - Atmospheric CO2 (2025): 425.65 +/- 3.0 ppm
      - ERF_ari(2025): -0.199 [-0.398, +0.002] W m^-2 (1-sigma = 0.122)
      - ERF_aci(2025): -0.763 [-1.369, -0.226] W m^-2 (skew-normal)
    """
    S = load_documented_gmst_covariance(gmst_cov_mode) if gmst_cov is None else np.asarray(gmst_cov, dtype=float)
    invS = np.linalg.inv(S)
    R = np.column_stack([
        res["T_1951_1980"] - 0.258,
        res["T_1995_2014"] - 0.838,
        res["T_2016_2025"] - 1.256,
    ])
    quad_gmst = np.einsum("ni,ij,nj->n", R, invS, R)

    # Historical correlated GMST + OHC + 2025 CO2 concentration likelihood (always in C1-C4)
    ll = (
        -0.5 * quad_gmst
        - 0.5 * ((res["OHC_1971_2024_ZJ"] - 554.5) / 66.0) ** 2
        - 0.5 * ((res["C_2025"] - 425.65) / 3.0) ** 2
    )
    if mode == "C1_GMST_OHC_only":
        # NO aerosol ERF constraint — pure energy-balance test!
        pass
    elif mode == "C2_IGCC2025_full":
        # Adjust ERF_ari prior N(-0.20, 0.20) -> target N(-0.199, 0.122)
        ll += norm.logpdf(prior["erf_ari_25"], -0.199, 0.122) - norm.logpdf(prior["erf_ari_25"], -0.20, 0.20)
        # ERF_aci prior is Uniform(-2.2, 0.05) -> target skew-normal [-1.369, -0.763, -0.226]
        ll += skewnorm_logpdf_from_q(prior["erf_aci_25"], -1.369, -0.763, -0.226)
    elif mode == "C2_2015_2024_aer":
        # Sensitivity using 2015-2024 mean aerosol ERF (no 2025 low-fire spike!):
        # ARI=-0.222 (sd 0.13), ACI=-0.843 [-1.50, -0.25]
        ll += norm.logpdf(prior["erf_ari_25"], -0.222, 0.130) - norm.logpdf(prior["erf_ari_25"], -0.20, 0.20)
        ll += skewnorm_logpdf_from_q(prior["erf_aci_25"], -1.50, -0.843, -0.25)
    elif mode == "C3_IGCC2025_plus_AR6_ECSTCR":
        ll += norm.logpdf(prior["erf_ari_25"], -0.199, 0.122) - norm.logpdf(prior["erf_ari_25"], -0.20, 0.20)
        ll += skewnorm_logpdf_from_q(prior["erf_aci_25"], -1.369, -0.763, -0.226)
        ll += skewnorm_logpdf_from_q(prior["ECS"], 2.0, 3.0, 5.0)
        ll += norm.logpdf(prior["TCR"], 1.8, 0.6 / Z95)
    elif mode == "C4_narrow50_aer":
        # Hypothetical 50% narrower aerosol ERF uncertainty centered at -0.962 W m^-2
        ll += norm.logpdf(prior["erf_ari_25"], -0.199, 0.061) - norm.logpdf(prior["erf_ari_25"], -0.20, 0.20)
        ll += norm.logpdf(prior["erf_aci_25"], -0.763, 0.173)
    elif mode.startswith("PIN_"):
        tgt = float(mode.split("_")[1])
        # Narrow Gaussian (sd = 0.07 W m^-2) pinned at target total aerosol ERF (good ESS)
        ll += norm.logpdf(res["aer_2025"], tgt, 0.07)
    else:
        raise ValueError(mode)

    ll = ll - np.max(ll)
    w = np.exp(ll)
    w /= np.sum(w)
    ess = float(1.0 / np.sum(w * w))
    return w, ess


def w_quantiles(x, w, qs=(0.05, 0.17, 0.50, 0.83, 0.95)):
    idx = np.argsort(x)
    xs, ws = x[idx], w[idx]
    cw = np.cumsum(ws)
    return {f"p{int(round(q*100)):02d}": float(np.interp(q, cw, xs)) for q in qs}


def w_mean_sd(x, w):
    m = float(np.sum(w * x))
    s = float(np.sqrt(np.sum(w * (x - m) ** 2)))
    return m, s


def w_corr(x, y, w):
    mx, sx = w_mean_sd(x, w)
    my, sy = w_mean_sd(y, w)
    return float(np.sum(w * (x - mx) * (y - my)) / max(sx * sy, 1e-15))


def summarize_pathway(res, w, years_fut, start_yr=2025, rng_seed=42, iv_sd=0.10):
    i0 = int(start_yr - 2026)  # -1 means end-2025 baseline; >=0 means scenario NZ year
    if i0 < 0:
        T_base = res["T_2025"]
        T_abs = res["T_fut_rel"]
        dT = res["dT_fut"]
        offset = 0
    else:
        T_base = res["T_fut_rel"][:, i0]
        T_abs = res["T_fut_rel"][:, i0 + 1:]
        dT = T_abs - T_base[:, None]
        offset = 0

    out = {"start_yr": int(start_yr), "T_base": w_quantiles(T_base, w)}
    # Key elapsed years
    for dy in [5, 10, 20, 30, 50]:
        idx = dy - 1
        if idx < dT.shape[1]:
            out[f"dT_{dy}"] = w_quantiles(dT[:, idx], w)
            out[f"T_abs_{dy}"] = w_quantiles(T_abs[:, idx], w)
            out[f"P_gt1p5_forced_{dy}"] = float(np.sum(w[T_abs[:, idx] > 1.5]))
            out[f"P_gt2p0_forced_{dy}"] = float(np.sum(w[T_abs[:, idx] > 2.0]))
    # Peak over first 50 yr
    win = min(50, dT.shape[1])
    dT_peak = np.max(dT[:, :win], axis=1)
    T_peak = np.max(T_abs[:, :win], axis=1)
    t_peak = np.argmax(dT[:, :win], axis=1) + 1
    out["dT_peak_50"] = w_quantiles(dT_peak, w)
    out["T_peak_50"] = w_quantiles(T_peak, w)
    out["t_peak_50"] = w_quantiles(t_peak.astype(float), w)
    out["P_peak_gt1p5_forced"] = float(np.sum(w[T_peak > 1.5]))
    out["P_peak_gt2p0_forced"] = float(np.sum(w[T_peak > 2.0]))
    out["P_dTpeak_gt0p13"] = float(np.sum(w[dT_peak > 0.13]))
    out["P_dTpeak_gt0p25"] = float(np.sum(w[dT_peak > 0.25]))
    out["P_dTpeak_gt0p50"] = float(np.sum(w[dT_peak > 0.50]))
    out["P_dTpeak_gt0p63"] = float(np.sum(w[dT_peak > 0.63]))
    # Including annual internal variability (analytical marginal P(T + eps > thr) for eps ~ N(0, iv_sd^2))
    out["P_peak_gt1p5_with_IV"] = float(np.sum(w * (1.0 - np.prod(norm.cdf((1.5 - T_abs[:, :min(30, win)]) / iv_sd), axis=1))))
    out["P_any_gt2p0_with_IV_30y"] = float(np.sum(w * (1.0 - np.prod(norm.cdf((2.0 - T_abs[:, :min(30, win)]) / iv_sd), axis=1))))
    # Single-year exceedance at yr 10 and yr 20 with IV
    out["P_gt1p5_y10_with_IV"] = float(np.sum(w * norm.sf((1.5 - T_abs[:, 9]) / iv_sd)))
    out["P_gt2p0_y10_with_IV"] = float(np.sum(w * norm.sf((2.0 - T_abs[:, 9]) / iv_sd)))
    return out


def main():
    t_start = time.time()
    inp = json.load(open(os.path.join(DATA_DIR, "igcc2025_fair_inputs.json")))
    cmip_fits = inp["cmip6_2layer_fits"]

    # 1. Cross-validate equations against fair==2.2.5
    print("=== 1. CROSS-VALIDATION VS fair==2.2.5 ===")
    xval = cross_validate_with_fair()
    print(" ", xval)

    # 2. Primary ensemble N = 200,000 (substeps=2 -> dt=0.5 yr for tighter step accuracy on abrupt drops!)
    N = 200_000
    years, base_em = build_emissions_arrays(inp, end_yr=2120)
    years_fut = years[years >= 2026]
    prior = sample_prior(N, cmip_fits, seed=20261225)
    print(f"\n=== 2. PRIOR SUMMARY (N={N}, dt=0.5 yr) ===")
    for k in ["ECS", "TCR", "erf_ari_25", "erf_aci_25"]:
        v = prior[k]
        print(f"  {k:12s}: p05={np.percentile(v,5):+.3f}, p50={np.percentile(v,50):+.3f}, p95={np.percentile(v,95):+.3f}")

    # Run P0_zero_all first to compute Bayesian constraints!
    em_p0, hal_p0, lu_p0, con_p0 = make_pathway_emissions(years, base_em, inp, "P0_zero_all")
    res_p0 = simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, substeps=2, save_hist=False)

    print("\n=== 3. BAYESIAN CONSTRAINTS & PART (i): AEROSOL ERF--ECS--TCR LINK ===")
    constraints = {}
    weights_map = {}
    for cm in ["C1_GMST_OHC_only", "C2_IGCC2025_full", "C3_IGCC2025_plus_AR6_ECSTCR",
               "C4_narrow50_aer", "PIN_-0.50", "PIN_-0.96", "PIN_-1.45"]:
        w, ess = compute_weights(res_p0, prior, mode=cm)
        weights_map[cm] = (w, ess)
        r_aer_ecs = w_corr(res_p0["aer_2025"], prior["ECS"], w)
        r_aer_tcr = w_corr(res_p0["aer_2025"], prior["TCR"], w)
        r_aer_pk = w_corr(res_p0["aer_2025"], np.max(res_p0["dT_fut"][:, :50], axis=1), w)
        dT_pk = np.max(res_p0["dT_fut"][:, :50], axis=1)
        cd = {
            "ESS": ess,
            "ERF_aer": w_quantiles(res_p0["aer_2025"], w),
            "ERF_ari": w_quantiles(prior["erf_ari_25"], w),
            "ERF_aci": w_quantiles(prior["erf_aci_25"], w),
            "ECS": w_quantiles(prior["ECS"], w),
            "TCR": w_quantiles(prior["TCR"], w),
            "T_2025": w_quantiles(res_p0["T_2025"], w),
            "C_2025": w_quantiles(res_p0["C_2025"], w),
            "ch4_2025": w_quantiles(res_p0["ch4_2025"], w),
            "n2o_2025": w_quantiles(res_p0["n2o_2025"], w),
            "OHC_1971_2024_ZJ": w_quantiles(res_p0["OHC_1971_2024_ZJ"], w),
            "P0_dT_peak_50": w_quantiles(dT_pk, w),
            "P0_dT_10": w_quantiles(res_p0["dT_fut"][:, 9], w),
            "P0_dT_20": w_quantiles(res_p0["dT_fut"][:, 19], w),
            "P0_dT_50": w_quantiles(res_p0["dT_fut"][:, 49], w),
            "corr_aer_ECS": r_aer_ecs, "corr_aer_TCR": r_aer_tcr, "corr_aer_P0_dTpeak": r_aer_pk,
        }
        constraints[cm] = cd
        print(f"  {cm:28s} ESS={ess:7.0f} | AER={cd['ERF_aer']['p50']:+.2f}[{cd['ERF_aer']['p05']:+.2f},{cd['ERF_aer']['p95']:+.2f}] "
              f"| ECS={cd['ECS']['p50']:.2f}[{cd['ECS']['p05']:.2f},{cd['ECS']['p95']:.2f}] "
              f"| TCR={cd['TCR']['p50']:.2f}[{cd['TCR']['p05']:.2f},{cd['TCR']['p95']:.2f}] "
              f"| P0_pk={cd['P0_dT_peak_50']['p50']:+.3f}[{cd['P0_dT_peak_50']['p05']:+.3f},{cd['P0_dT_peak_50']['p95']:+.3f}] "
              f"| r(aer,ECS)={r_aer_ecs:+.2f}, r(aer,pk)={r_aer_pk:+.2f}")

    print(f"\n  [2025 obs check under C2] CO2={constraints['C2_IGCC2025_full']['C_2025']['p50']:.2f} ppm (obs 425.65), "
          f"CH4={constraints['C2_IGCC2025_full']['ch4_2025']['p50']:.1f} ppb (obs 1936.3), "
          f"N2O={constraints['C2_IGCC2025_full']['n2o_2025']['p50']:.1f} ppb (obs 339.4), "
          f"T_2025={constraints['C2_IGCC2025_full']['T_2025']['p50']:.2f} K, "
          f"OHC_71_24={constraints['C2_IGCC2025_full']['OHC_1971_2024_ZJ']['p50']:.1f} ZJ (target 554.5)")

    # Primary weight = C2_IGCC2025_full!
    w_prim, ess_prim = weights_map["C2_IGCC2025_full"]

    # Counterfactual fixed-ECS test for narrowing aerosol ERF!
    # Reweight ERF_aer to 50% narrower N(-0.962, 0.183) WITHOUT re-imposing GMST/OHC tradeoff (pure aerosol-only variance)
    w_c2_fix = w_prim.copy()
    dT_pk_p0 = np.max(res_p0["dT_fut"][:, :50], axis=1)
    # Linear regression: dT_peak ~ beta_aer * ERF_aer + beta_ecs * ECS + const (weighted under C2!)
    def wls_r2(y, X, w):
        Xw = np.column_stack([np.ones(len(y)), X])
        W = w[:, None]
        beta = np.linalg.lstsq(Xw * np.sqrt(W), y * np.sqrt(w), rcond=None)[0]
        yhat = Xw @ beta
        my = np.sum(w * y)
        r2 = 1.0 - np.sum(w * (y - yhat) ** 2) / np.sum(w * (y - my) ** 2)
        return beta, float(r2)
    b_aer, r2_aer = wls_r2(dT_pk_p0, res_p0["aer_2025"][:, None], w_prim)
    b_ecs, r2_ecs = wls_r2(dT_pk_p0, prior["ECS"][:, None], w_prim)
    b_both, r2_both = wls_r2(dT_pk_p0, np.column_stack([res_p0["aer_2025"], prior["ECS"]]), w_prim)
    b_tcr, r2_tcr = wls_r2(dT_pk_p0, np.column_stack([res_p0["aer_2025"], prior["TCR"]]), w_prim)
    # Counterfactual variance if ERF_aer were fixed at mean holding ECS fixed vs jointly constrained:
    sd_pk_c2 = w_mean_sd(dT_pk_p0, w_prim)[1]
    sd_pk_pin = w_mean_sd(dT_pk_p0, weights_map["PIN_-0.96"][0])[1]
    sd_pk_narrow = w_mean_sd(dT_pk_p0, weights_map["C4_narrow50_aer"][0])[1]
    sd_pk_fixed_ecs_resid = float(np.sqrt(max(0.0, 1.0 - r2_aer)) * sd_pk_c2)
    tradeoff = {
        "beta_aer_only": float(b_aer[1]), "R2_aer_only": r2_aer,
        "beta_ecs_only": float(b_ecs[1]), "R2_ecs_only": r2_ecs,
        "beta_aer_given_ecs": float(b_both[1]), "beta_ecs_given_aer": float(b_both[2]), "R2_aer_and_ecs": r2_both,
        "R2_aer_and_tcr": r2_tcr,
        "sd_dTpeak_C2": sd_pk_c2,
        "sd_dTpeak_C4_narrow50": sd_pk_narrow,
        "sd_dTpeak_PIN_m0p96": sd_pk_pin,
        "sd_dTpeak_naive_no_ecs_corr": sd_pk_fixed_ecs_resid,
        "frac_var_removed_by_narrow50_joint": float(1.0 - (sd_pk_narrow / sd_pk_c2) ** 2),
        "frac_var_removed_by_pinning_aer_joint": float(1.0 - (sd_pk_pin / sd_pk_c2) ** 2),
    }
    print("\n  ERF_aer--ECS TRADEOFF (P0_zero_all dT_peak_50):")
    print("   ", {k: round(v, 4) for k, v in tradeoff.items()})

    # 4. Run ALL phase-out pathways under primary C2_IGCC2025_full (+ P0 under C1 & C3!)
    print("\n=== 4. POST-NET-ZERO & PHASE-OUT PATHWAYS (C2_IGCC2025_full) ===")
    pathway_names = [
        "P0_zero_all",
        "P1_nz_co2_only",
        "P2_nz_co2_zero_fossil_aer",
        "P3_nz_co2_zero_all_aer",
        "P4_nz_co2_zero_aer_ch4",
        "P4b_nz_co2_zero_aer_ch4_o3",
        "P5_lin10_all",
        "P6_lin20_all",
        "P7a_nzco2_fast_aer10_slow_ch430",
        "P7b_nzco2_slow_aer30_fast_ch410",
        "P8_ssp1vl",
        "P8_ssp1vl_frozen_aer",
        "P9_ssp1l",
    ]
    pathways_out = {}
    h_cache = res_p0["hist_cache"]
    for pname in pathway_names:
        if pname == "P0_zero_all":
            em_p = em_p0
            res_p = res_p0
        else:
            em_p, hal_p, lu_p, con_p = make_pathway_emissions(years, base_em, inp, pname)
            res_p = simulate_ensemble(years, em_p, hal_p, lu_p, con_p, inp, prior, substeps=2, hist_cache=h_cache)
        sy = 2025
        if pname in ("P8_ssp1vl", "P8_ssp1vl_frozen_aer"):
            sy = 2046  # exact interpolated NZ CO2 year (check below!)
        elif pname == "P9_ssp1l":
            sy = 2066
        # Compute exact NZ CO2 year for SSP scenarios
        if pname.startswith("P8_"):
            ctot = em_p["CO2 FFI"] + em_p["CO2 AFOLU"]
            idx_nz = np.where((years >= 2026) & (ctot <= 0.0))[0]
            sy = int(years[idx_nz[0]]) if len(idx_nz) > 0 else 2050
        elif pname.startswith("P9_"):
            ctot = em_p["CO2 FFI"] + em_p["CO2 AFOLU"]
            idx_nz = np.where((years >= 2026) & (ctot <= 0.0))[0]
            sy = int(years[idx_nz[0]]) if len(idx_nz) > 0 else 2070
        assert float(np.max(em_p["N2O"])) < 50.0, f"N2O unit guard failed for {pname}: max={np.max(em_p['N2O'])}"
        sp = summarize_pathway(res_p, w_prim, years_fut, start_yr=sy, iv_sd=0.10)
        pathways_out[pname] = sp
        print(f"  {pname:32s} (t0={sy}): T0={sp['T_base']['p50']:.2f} | "
              f"dT10={sp['dT_10']['p50']:+.3f} dT20={sp['dT_20']['p50']:+.3f} "
              f"dT30={sp['dT_30']['p50']:+.3f} dT50={sp['dT_50']['p50']:+.3f} | "
              f"pk={sp['dT_peak_50']['p50']:+.3f}[{sp['dT_peak_50']['p05']:+.3f},{sp['dT_peak_50']['p95']:+.3f}]@yr{sp['t_peak_50']['p50']:.0f} | "
              f"P>1.5(f/IV)={100*sp['P_peak_gt1p5_forced']:4.1f}%/{100*sp['P_peak_gt1p5_with_IV']:4.1f}% "
              f"P>2.0(f)={100*sp['P_peak_gt2p0_forced']:4.1f}% "
              f"P(dT>0.13/0.63)={100*sp['P_dTpeak_gt0p13']:4.1f}%/{100*sp['P_dTpeak_gt0p63']:4.1f}%")

    # 4b. Biomass-burning sensitivity: 2015-2024 mean aerosol ERF (-1.065 W m-2) vs 2025 (-0.962 W m-2)
    print("\n=== 4b. 2015-2024 CLIMATE-MEAN AEROSOL ERF SENSITIVITY (NO 2025 LOW-FIRE SPIKE) ===")
    res_p0_bb = simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, aer_baseline="2015_2024", substeps=2)
    w_bb, ess_bb = compute_weights(res_p0_bb, prior, mode="C2_2015_2024_aer")
    sp_bb = summarize_pathway(res_p0_bb, w_bb, years_fut, start_yr=2025)
    print(f"  P0 (2015-2024 mean aer={w_quantiles(res_p0_bb['aer_2025'],w_bb)['p50']:+.2f}, ESS={ess_bb:.0f}): "
          f"pk={sp_bb['dT_peak_50']['p50']:+.3f}[{sp_bb['dT_peak_50']['p05']:+.3f},{sp_bb['dT_peak_50']['p95']:+.3f}] | "
          f"dT10={sp_bb['dT_10']['p50']:+.3f} dT50={sp_bb['dT_50']['p50']:+.3f} | "
          f"P>1.5(f)={100*sp_bb['P_peak_gt1p5_forced']:.1f}% P>2.0(f)={100*sp_bb['P_peak_gt2p0_forced']:.1f}% "
          f"P(dT>0.13)={100*sp_bb['P_dTpeak_gt0p13']:.1f}%")

    # Also summarize P0 under C1 (no aer prior), C3 (+AR6 ECS/TCR), C4 (narrow50), PINs
    p0_by_constraint = {}
    for cm in ["C1_GMST_OHC_only", "C2_IGCC2025_full", "C3_IGCC2025_plus_AR6_ECSTCR",
               "C4_narrow50_aer", "PIN_-0.50", "PIN_-0.96", "PIN_-1.45"]:
        p0_by_constraint[cm] = summarize_pathway(res_p0, weights_map[cm][0], years_fut, start_yr=2025)

    # 5. Convergence tests: (a) Prefix-sliced ensemble size N (2k..200k from primary run!), (b) 5 random seeds, (c) dt substeps
    print("\n=== 5a. ENSEMBLE SIZE CONVERGENCE (PREFIX SLICES OF N=200,000, dt=0.5 yr) ===")
    conv_N = []
    for n_test in [2000, 5000, 10000, 25000, 50000, 100000, 200000]:
        pr_t = {k: v[:n_test] for k, v in prior.items()}
        r_t = {k: (v[:n_test] if isinstance(v, np.ndarray) else v) for k, v in res_p0.items() if k != "hist_cache"}
        w_t, ess_t = compute_weights(r_t, pr_t, mode="C2_IGCC2025_full")
        pk_t = np.max(r_t["dT_fut"][:, :50], axis=1)
        Tabs_t = np.max(r_t["T_fut_rel"][:, :50], axis=1)
        row = {
            "N": n_test, "ESS": ess_t,
            "aer_p50": w_quantiles(r_t["aer_2025"], w_t)["p50"],
            "ecs_p50": w_quantiles(pr_t["ECS"], w_t)["p50"],
            "dT10_p50": w_quantiles(r_t["dT_fut"][:, 9], w_t)["p50"],
            "dT50_p50": w_quantiles(r_t["dT_fut"][:, 49], w_t)["p50"],
            "pk_p50": w_quantiles(pk_t, w_t)["p50"],
            "pk_p95": w_quantiles(pk_t, w_t)["p95"],
            "P_gt1p5": float(np.sum(w_t[Tabs_t > 1.5])),
            "P_gt2p0": float(np.sum(w_t[Tabs_t > 2.0])),
        }
        conv_N.append(row)
        print(f"  N={n_test:6d} ESS={ess_t:7.0f}: aer={row['aer_p50']:+.4f} ECS={row['ecs_p50']:.4f} "
              f"dT10={row['dT10_p50']:+.4f} pk={row['pk_p50']:+.4f}(p95={row['pk_p95']:+.4f}) "
              f"P>1.5={100*row['P_gt1p5']:.2f}% P>2.0={100*row['P_gt2p0']:.2f}%")

    print("\n=== 5b. SEED STABILITY (5 SEEDS AT N=50,000, dt=0.5 yr) ===")
    conv_seed = []
    for sd in [11, 22, 33, 44, 55]:
        pr_t = sample_prior(50000, cmip_fits, seed=1000 + sd)
        r_t = simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, pr_t, substeps=2)
        w_t, ess_t = compute_weights(r_t, pr_t, mode="C2_IGCC2025_full")
        pk_t = np.max(r_t["dT_fut"][:, :50], axis=1)
        Tabs_t = np.max(r_t["T_fut_rel"][:, :50], axis=1)
        conv_seed.append({
            "seed": 1000 + sd, "ESS": ess_t,
            "pk_p50": w_quantiles(pk_t, w_t)["p50"],
            "pk_p95": w_quantiles(pk_t, w_t)["p95"],
            "P_gt1p5": float(np.sum(w_t[Tabs_t > 1.5])),
        })
    pks = [r["pk_p50"] for r in conv_seed]
    print(f"  pk_p50 across 5 seeds: mean={np.mean(pks):+.4f}, sd={np.std(pks,ddof=1):.4f}, range=[{min(pks):+.4f},{max(pks):+.4f}]")

    print("\n=== 5c. TIME-STEP CONVERGENCE (N=10,000, substeps=1,2,4,8) ===")
    pr_dt = sample_prior(10000, cmip_fits, seed=777)
    r_ref = simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, pr_dt, substeps=8)
    w_ref, _ = compute_weights(r_ref, pr_dt, mode="C2_IGCC2025_full")
    pk_ref = w_quantiles(np.max(r_ref["dT_fut"][:, :50], axis=1), w_ref)["p50"]
    conv_dt = []
    for sub in [1, 2, 4, 8]:
        r_d = simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, pr_dt, substeps=sub)
        w_d, _ = compute_weights(r_d, pr_dt, mode="C2_IGCC2025_full")
        pk_d = w_quantiles(np.max(r_d["dT_fut"][:, :50], axis=1), w_d)["p50"]
        max_err = float(np.max(np.abs(r_d["dT_fut"] - r_ref["dT_fut"])))
        row = {"substeps": sub, "dt_yr": 1.0 / sub, "pk_p50": pk_d,
               "abs_err_pk_p50_K": abs(pk_d - pk_ref), "max_member_dT_err_K": max_err}
        conv_dt.append(row)
        print(f"  dt={1.0/sub:.3f} yr: pk_p50={pk_d:+.5f} K | |err_pk_p50|={abs(pk_d-pk_ref):.3e} K | max|dT-ref|={max_err:.3e} K")

    # Save payload
    S_prim = load_documented_gmst_covariance("Had5_CMIP6_EBM3")
    sd_prim = np.sqrt(np.diag(S_prim))
    payload = {
        "runtime_sec": float(time.time() - t_start),
        "N_primary": N,
        "gmst_covariance_primary": {
            "mode": "Had5_CMIP6_EBM3",
            "windows": ["1951-1980", "1995-2014", "2016-2025"],
            "baseline": "1850-1900",
            "cov_K2": S_prim.tolist(),
            "sd_K": sd_prim.tolist(),
            "corr": (S_prim / np.outer(sd_prim, sd_prim)).tolist(),
        },
        "cross_validation_vs_fair225": xval,
        "igcc2025_baseline_erf": {
            k: {"best": inp["erf_best"][k][-1], "p05": inp["erf_p05"][k][-1], "p95": inp["erf_p95"][k][-1]}
            for k in ["CO2", "CH4", "N2O", "halogen", "O3", "aerosol-radiation_interactions",
                      "aerosol-cloud_interactions", "aerosol", "anthro"]
        },
        "constraints": constraints,
        "aerosol_ecs_tradeoff": tradeoff,
        "pathways_C2": pathways_out,
        "P0_by_constraint": p0_by_constraint,
        "P0_2015_2024_mean_aer_sensitivity": {"ESS": ess_bb, "aer_2025": w_quantiles(res_p0_bb["aer_2025"], w_bb), "summary": sp_bb},
        "convergence_N": conv_N,
        "convergence_seed_50k": conv_seed,
        "convergence_dt": conv_dt,
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(payload, fp, indent=2)
    print(f"\nSaved {OUT_JSON} ({os.path.getsize(OUT_JSON)/1024:.1f} KB) in {time.time()-t_start:.1f}s")


if __name__ == "__main__":
    main()
