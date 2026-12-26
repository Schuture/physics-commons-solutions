#!/usr/bin/env python3
"""
Coupled CH4-CO2-Climate Emulator (1750-3000 CE) with Interactive CH4 Budget
and Responsive OH / Temperature / Precursor CH4 Lifetime.

Used to solve PC-008682: long-term (peak and year-3000) warming from
climate-sensitive natural CH4 emissions under extended SSP1-2.6, SSP4-3.4,
and SSP2-4.5 across ECS = 2-5 K.

All equations and parameter values are taken directly from opened sources:
- Scenarios (1750-2500): RCMIP v5.1.0 annual means (Meinshausen et al., 2020)
- CO2 4-box IRF + state-dependent alpha: Leach et al. (2021) / FaIR v2 AR6 defaults
  (OMS-NetZero/FAIR species_configs_properties.csv)
- GHG ERF: Meinshausen et al. (2020) with Etminan et al. (2016) sensitivity check,
  plus AR6/FaIR v2 tropospheric adjustment (-0.14) and CH4 indirect O3 + strat H2O
  radiative efficiencies (no double counting against background ERF)
- 2-layer / 3-layer Energy Balance Model: Geoffroy et al. (2013) / FaIR v2
- CH4 multi-sink budget & OH sensitivities: Prather et al. (2012), Holmes et al. (2013)
  Table 2, Thornhill et al. (2021) Tables 12-13, FaIR v2 AR6, Gromov et al. (2018)
  as used in Kleinen et al. (2021) Eq. (1)
- Natural CH4 emission sensitivity range: Zhang et al. (2025) BG, Im et al. (2025),
  Sloughter et al. (2026) GMD Table A1 & Sec. 2.1.1, Thornhill et al. (2021) Table 13,
  Kleinen et al. (2021) ERL Table 1 & Sec. 3.1
- Constant-lifetime millennium benchmark: Kaufhold et al. (2025) ERL & Willeit et al. (2023) GMD
"""

from __future__ import annotations

import json
import math
import os
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Physical constants & unit conversions
# ---------------------------------------------------------------------------
ATM_MASS_KG = 5.1352e18  # total atmosphere mass (dry ~5.119e18, total ~5.135e18)
MW_AIR = 28.97
MW_CO2 = 44.009
MW_CH4 = 16.043
MW_C = 12.011

# CO2: 1 ppm = 7.801 GtCO2 = 2.129 GtC (matches FaIR calculate_concentration_per_emission)
GTCO2_PER_PPM = ATM_MASS_KG * 1e-12 * (MW_CO2 / MW_AIR) * 1e-6  # ~7.801 GtCO2/ppm
GTC_PER_PPM = GTCO2_PER_PPM * (MW_C / MW_CO2)  # ~2.129 GtC/ppm

# CH4: Prather et al. (2012) & Holmes et al. (2013) tropospheric-equivalent factor
TGCH4_PER_PPB_PRATHER = 2.75
# Uniform dry-air factor (FaIR uses ~2.78-2.84 depending on dry air mass)
TGCH4_PER_PPB_UNIFORM = ATM_MASS_KG * 1e-9 * (MW_CH4 / MW_AIR) * 1e-9  # ~2.844

# FaIR v2 AR6 default CO2 parameters (species_configs_properties.csv)
CO2_A = np.array([0.2173, 0.2240, 0.2824, 0.2763], dtype=float)
CO2_TAU = np.array([1.0e9, 394.4, 36.54, 4.304], dtype=float)
CO2_R0 = 29.0  # yr
CO2_RA = 0.000819  # yr / GtCO2
CO2_RU = 0.00846  # yr / GtCO2
CO2_RT = 4.0  # yr / K
CO2_G1 = 11.41262243  # yr
CO2_G0 = 0.010178288
CO2_IIRF_MAX = 100.0  # yr
CO2_TROP_ADJ = 0.05  # AR6 WG1 Ch7 (+5% tropospheric adjustment)

# FaIR v2 AR6 default CH4 indirect radiative efficiencies (W m-2 ppb-1)
CH4_TROP_ADJ = -0.14  # AR6 WG1 Ch7 direct adjustment (-14%)
CH4_O3_RE = 0.000175  # W m-2 ppb-1
CH4_STRAT_H2O_RE = 4.39704431e-5  # W m-2 ppb-1
CH4_ERFARI_RE = -2.27e-6  # W m-2 ppb-1
CH4_INDIRECT_RE = CH4_O3_RE + CH4_STRAT_H2O_RE + CH4_ERFARI_RE  # 2.167e-4 W m-2 ppb-1

# Prather et al. (2012) / Holmes et al. (2013) present-day (2010) CH4 sink lifetimes (yr)
TAU_OH_2010 = 11.2
TAU_STRAT_2010 = 120.0
TAU_SOIL_2010 = 150.0
TAU_CL_2010 = 200.0
TAU_TOT_2010 = 1.0 / (1.0 / TAU_OH_2010 + 1.0 / TAU_STRAT_2010 + 1.0 / TAU_SOIL_2010 + 1.0 / TAU_CL_2010)  # 9.146 yr

# Holmes et al. (2013) Table 2 adopted sensitivities d ln(tau_OH) / d ln(F)
HOLMES_ALPHA_T = -3.0  # +/- 0.8 (w.r.t. tropospheric mean air T ~ 252 K)
HOLMES_T_REF_K = 252.0  # K (from Holmes 2013 Fig. 3 tropospheric air temperature)
HOLMES_ALPHA_Q = -0.32  # +/- 0.03
HOLMES_DLNQ_DT = 0.070  # K-1 (Clausius-Clapeyron / Holmes Table 4: +43.2% / 3.6K? Note Table 4 uses trop q)
# Note: in Holmes Table 4, RCP8.5 dT_air = +3.6 K, dln(q) = +0.359 -> dln(q)/dT = 0.0997 K-1,
# while Clausius-Clapeyron near surface is ~0.07 K-1. Let's compute both:
#   CC 0.07: -3.0/252 - 0.32*0.07 = -0.0119 - 0.0224 = -0.0343 K-1 (-3.4%/K, matches ACCMIP -3.4+-1.4 %/K!)
#   Holmes Table 4 exact total (T+q): (-4.2% - 12.9%)/3.6 K = -17.1%/3.6K = -4.75%/K (gamma_T = -0.048 K-1,
#   matches UKESM1/GFDL-ESM4 -4.5 to -4.6 %/K and FaIR -4.08%/K!)
HOLMES_GAMMA_T_CC = HOLMES_ALPHA_T / HOLMES_T_REF_K + HOLMES_ALPHA_Q * HOLMES_DLNQ_DT  # -0.0343 K-1
HOLMES_GAMMA_T_TABLE4 = math.log(1.0 - 0.042) / 3.6 + math.log(1.0 - 0.129) / 3.6  # -0.0503 K-1
HOLMES_S_CH4 = 0.31  # +/- 0.04 (yields feedback factor f = 1.34 +/- 0.06)
HOLMES_S_NOX_LAND = -0.14  # +/- 0.03
HOLMES_S_NOX_SHIP = -0.03  # +/- 0.015
HOLMES_S_CO = 0.06  # +/- 0.02
HOLMES_S_VOC = 0.04  # +/- 0.01

# Natural precursor backgrounds (Holmes et al. 2013 Table 1, converted to RCMIP units)
# NOx: lightning 5 TgN/yr + biomass/soil natural ~5 TgN/yr -> 10 TgN/yr * (46.006/14.007) = 32.8 Mt NOx/yr
# CO: natural biogenic 76 + natural fires ~150 -> ~226-400 Mt CO/yr (Holmes total 1047 Mt CO/yr incl. 609 anthro + 360 BB)
# VOC: biogenic isoprene 523 Mt/yr (Holmes Table 1)
NAT_NOX_MT = 32.8
NAT_CO_MT = 400.0
NAT_VOC_MT = 523.0

# Gromov et al. (2018) / Kleinen et al. (2021) Eq. (1) parameters:
# r_CH4 = alpha * (LN + kN * RN)^p * (M + kC * RC)^q (yr^-1)
GROMOV_ALPHA = 2.74
GROMOV_P = 0.36
GROMOV_Q = -0.48
GROMOV_KN = 0.18
GROMOV_KC = 3.10

# Geoffroy et al. (2013) CMIP5 multi-model mean 2-layer EBM parameters
EBM_C1 = 7.3  # W yr m-2 K-1
EBM_C2 = 106.0  # W yr m-2 K-1
EBM_GAMMA = 0.73  # W m-2 K-1
EBM_EPS_DEFAULT = 1.0  # Geoffroy Part I (epsilon=1); Part II uses ~1.28


# ---------------------------------------------------------------------------
# Greenhouse gas radiative forcing (Meinshausen et al., 2020; Etminan et al., 2016)
# ---------------------------------------------------------------------------
def erf_meinshausen2020_co2(co2, n2o, co2_0, n2o_0, adj=CO2_TROP_ADJ):
    a1, b1, c1, d1 = -2.4785e-7, 0.00075906, -0.0021492, 5.2488
    ca_max = co2_0 - b1 / (2.0 * a1)
    if co2 <= co2_0:
        ap = d1
    elif co2 <= ca_max:
        ap = d1 + a1 * (co2 - co2_0) ** 2 + b1 * (co2 - co2_0)
    else:
        ap = d1 - b1 ** 2 / (4.0 * a1)
    return (ap + c1 * math.sqrt(max(n2o, 1.0))) * math.log(max(co2, 1.0) / co2_0) * (1.0 + adj)


def erf_meinshausen2020_ch4_direct(ch4, n2o, ch4_0, adj=CH4_TROP_ADJ):
    a3, b3, d3 = -8.9603e-5, -0.00012462, 0.045194
    ch4_p = max(ch4, 1.0)
    return (a3 * math.sqrt(ch4_p) + b3 * math.sqrt(max(n2o, 1.0)) + d3) * (
        math.sqrt(ch4_p) - math.sqrt(ch4_0)
    ) * (1.0 + adj)


def erf_meinshausen2020_n2o(co2, ch4, n2o, n2o_0, adj=0.07):
    a2, b2, c2, d2 = -0.00034197, 0.00025455, -0.00024357, 0.12173
    n2o_p = max(n2o, 1.0)
    return (
        a2 * math.sqrt(max(co2, 1.0))
        + b2 * math.sqrt(n2o_p)
        + c2 * math.sqrt(max(ch4, 1.0))
        + d2
    ) * (math.sqrt(n2o_p) - math.sqrt(n2o_0)) * (1.0 + adj)


def erf_etminan2016_ch4_direct(ch4, n2o, ch4_0, n2o_0, adj=CH4_TROP_ADJ):
    a3, b3, d3 = -1.3e-6, -8.2e-6, 0.043
    ch4_p = max(ch4, 1.0)
    return (a3 * 0.5 * (ch4_p + ch4_0) + b3 * 0.5 * (n2o + n2o_0) + d3) * (
        math.sqrt(ch4_p) - math.sqrt(ch4_0)
    ) * (1.0 + adj)


def erf_ch4_total(ch4, n2o, ch4_0, n2o_0, include_indirect=True, method="meinshausen2020"):
    if method == "meinshausen2020":
        direct = erf_meinshausen2020_ch4_direct(ch4, n2o, ch4_0)
    elif method == "etminan2016":
        direct = erf_etminan2016_ch4_direct(ch4, n2o, ch4_0, n2o_0)
    else:
        raise ValueError(f"Unknown ERF method: {method}")
    indirect = CH4_INDIRECT_RE * (ch4 - ch4_0) if include_indirect else 0.0
    return direct + indirect


def erf_2xco2(co2_0=278.3, n2o_0=273.87):
    return erf_meinshausen2020_co2(2.0 * co2_0, n2o_0, co2_0, n2o_0)


# ---------------------------------------------------------------------------
# Scenario loading & extension 2501-3000 CE
# ---------------------------------------------------------------------------
def load_scenarios(data_path: str, ag_ext_mode: str = "constant") -> Dict[str, Dict[str, np.ndarray]]:
    """
    Load RCMIP v5.1.0 SSP1-2.6, SSP4-3.4, SSP2-4.5 (1750-2500) and extend to 3000 CE.

    Standard Meinshausen et al. (2020) / Kleinen et al. (2021) extension:
    - CO2 FFI & AFOLU emissions = 0 after 2250 (already 0 in RCMIP by 2250-2500)
    - Non-agricultural CH4 = 0 after 2250; agricultural CH4 constant at 2100 level
    - Option ag_ext_mode='linear_zero_2750': ramp agricultural CH4 linearly to 0 over 2500-2750
    - Precursors (NOx, CO, VOC) & N2O concentration held constant at 2500 level
    - Non-(CO2,CH4) background ERF held constant at 2500 level (zero natural anomaly)
    """
    df = pd.read_csv(data_path)
    yrs_rcmip = np.arange(1750, 2501, dtype=float)
    yrs_full = np.arange(1750, 3001, dtype=float)
    yr_cols = [str(y) for y in range(1750, 2501)]

    def get_ext(sc: str, var: str, ext_val: Optional[float] = None) -> np.ndarray:
        row = df[(df["Scenario"] == sc) & (df["Variable"] == var)].iloc[0]
        arr = row[yr_cols].to_numpy(dtype=float)
        if ext_val is None:
            ext_val = arr[-1]
        tail = np.full(500, ext_val, dtype=float)
        return np.concatenate([arr, tail])

    out: Dict[str, Dict[str, np.ndarray]] = {}
    for sc in ["ssp126", "ssp434", "ssp245"]:
        e_co2_ffi = get_ext(sc, "Emissions|CO2|MAGICC Fossil and Industrial", 0.0) / 1000.0  # GtCO2/yr
        e_co2_afolu = get_ext(sc, "Emissions|CO2|MAGICC AFOLU", 0.0) / 1000.0  # GtCO2/yr
        e_ch4_ffi = get_ext(sc, "Emissions|CH4|MAGICC Fossil and Industrial", 0.0)  # Mt CH4/yr
        e_ch4_afolu = get_ext(sc, "Emissions|CH4|MAGICC AFOLU")  # Mt CH4/yr
        if ag_ext_mode == "linear_zero_2750":
            ramp = np.linspace(e_ch4_afolu[750], 0.0, 251)[1:]  # 2501..2750
            e_ch4_afolu[751:1001] = ramp
            e_ch4_afolu[1001:] = 0.0
        elif ag_ext_mode == "zero_2500":
            e_ch4_afolu[751:] = 0.0

        e_nox = get_ext(sc, "Emissions|NOx")
        e_co = get_ext(sc, "Emissions|CO")
        e_voc = get_ext(sc, "Emissions|VOC")

        c_co2_rcmip = get_ext(sc, "Atmospheric Concentrations|CO2")
        c_ch4_rcmip = get_ext(sc, "Atmospheric Concentrations|CH4")
        c_n2o_rcmip = get_ext(sc, "Atmospheric Concentrations|N2O")

        # Background ERF (excludes CO2 and CH4 to prevent double counting!)
        rf_tot = get_ext(sc, "Effective Radiative Forcing")
        rf_co2 = get_ext(sc, "Effective Radiative Forcing|Anthropogenic|CO2")
        rf_ch4 = get_ext(sc, "Effective Radiative Forcing|Anthropogenic|CH4")
        # Also remove natural solar/volcanic? Keep RCMIP historical solar/volcanic (0 after 2100)
        rf_other = rf_tot - rf_co2 - rf_ch4
        # Make exact anomaly relative to 1750
        rf_other = rf_other - rf_other[0]

        out[sc] = {
            "years": yrs_full,
            "e_co2_ffi": e_co2_ffi,
            "e_co2_afolu": e_co2_afolu,
            "e_co2_tot": e_co2_ffi + e_co2_afolu,
            "e_ch4_ffi": e_ch4_ffi,
            "e_ch4_afolu": e_ch4_afolu,
            "e_ch4_anth": e_ch4_ffi + e_ch4_afolu,
            "e_nox": e_nox,
            "e_co": e_co,
            "e_voc": e_voc,
            "c_co2_rcmip": c_co2_rcmip,
            "c_ch4_rcmip": c_ch4_rcmip,
            "c_n2o_rcmip": c_n2o_rcmip,
            "rf_tot_rcmip": rf_tot - rf_tot[0],
            "rf_co2_rcmip": rf_co2 - rf_co2[0],
            "rf_ch4_rcmip": rf_ch4 - rf_ch4[0],
            "rf_other": rf_other,
        }
    return out


# ---------------------------------------------------------------------------
# Model Configuration
# ---------------------------------------------------------------------------
@dataclass
class ModelConfig:
    ecs: float = 3.0  # K
    lifetime_mode: str = "L1_holmes_cc"
    # Options:
    #   "L0_const": constant tau = 9.5 yr (CLIMBER-X / Kaufhold 2025)
    #   "L1_holmes_cc": Holmes 2013 CH4 self-fb + CC T/q (-3.43%/K)
    #   "L1_holmes_t4": Holmes 2013 CH4 self-fb + Table 4 T/q (-5.03%/K)
    #   "L2_holmes_prec": Holmes 2013 CH4 + CC T/q + anthro NOx/CO/VOC
    #   "L2_holmes_t4_prec": Holmes 2013 CH4 + Table 4 T/q + anthro NOx/CO/VOC
    #   "L2_thornhill": Holmes 2013 + CC T/q + prec + BVOC (+2.8%/K) + LNOx (-1.6%/K)
    #   "L2_thornhill_bvoc_only": Holmes + CC T/q + prec + BVOC (+2.8%/K)
    #   "L3_fair": FaIR v2 AR6 linear factor parameterization
    #   "L3_gromov": Kleinen 2021 / Gromov 2018 EMAC power law (calibrated to 2010 tau_OH)
    #   "L1_ch4_only": Holmes 2013 CH4 self-fb only (gamma_T = 0)
    #   "L1_t_only": CC T/q only (s_CH4 = 0)

    # Natural CH4 feedback parameters
    nat_ch4_fb: bool = True
    nat_ch4_mode: str = "linear"  # "linear", "saturating", "kleinen_co2_t", "permafrost_extra"
    nat_ch4_slope: float = 40.0  # Tg CH4 yr-1 K-1 (central benchmark; swept 0-75)
    nat_ch4_start_year: float = 2015.0  # 2015 matches MAGICC v7.6 (Sloughter 2026); 1750 also tested
    nat_ch4_t_sat: float = 5.0  # K, for "saturating" tanh(T/T_sat)*T_sat mode
    nat_ch4_pf_slope: float = 0.0  # extra slow permafrost CH4, Tg CH4 yr-1 K-1
    nat_ch4_pf_tau: float = 100.0  # yr relaxation timescale for slow permafrost CH4
    nat_ch4_co2_coeff: float = 0.0  # Tg CH4 yr-1 per ln(CO2/CO2_0) for CO2 fertilization test

    # CO2 cycle feedback parameters
    co2_fb: bool = True  # r_T = 4.0 yr/K if True, 0.0 if False
    co2_rt: float = CO2_RT
    co2_pf_pgc_per_k: float = 0.0  # extra permafrost CO2 sensitivity (PgC/K), slow pool
    co2_pf_tau: float = 150.0  # yr
    oxidize_fossil_ch4_to_co2: bool = True
    oxidize_nat_ch4_to_co2: bool = False  # False avoids double-counting respired soil C

    # Lifetime parameter overrides (for Monte Carlo uncertainty propagation)
    tau_const: float = 9.5  # yr (CLIMBER-X Willeit 2023)
    tau_oh_2010: float = TAU_OH_2010
    tau_strat: float = TAU_STRAT_2010
    tau_soil: float = TAU_SOIL_2010
    tau_cl: float = TAU_CL_2010
    s_ch4: float = HOLMES_S_CH4
    gamma_t: Optional[float] = None  # override if not None (K-1)
    s_nox: float = HOLMES_S_NOX_LAND  # -0.14 (total land NOx)
    s_co: float = HOLMES_S_CO
    s_voc: float = HOLMES_S_VOC
    nat_nox_mt: float = NAT_NOX_MT
    nat_co_mt: float = NAT_CO_MT
    nat_voc_mt: float = NAT_VOC_MT
    bvoc_pct_per_k: float = 2.8  # Thornhill 2021 Table 12 multi-model mean
    lnox_pct_per_k: float = -1.6  # Thornhill 2021 Table 12 multi-model mean
    fair_s_ch4: float = 0.000254099
    fair_s_nox: float = -0.002564856
    fair_s_voc: float = 0.001619264
    fair_s_n2o: float = -0.000722665
    fair_s_t: float = -0.0408

    # CH4 budget conversion & ERF options
    tg_per_ppb: float = TGCH4_PER_PPB_PRATHER
    include_ch4_indirect: bool = True  # O3 + strat H2O on Delta-CH4
    erf_method: str = "meinshausen2020"
    ch4_indirect_scale: float = 1.0  # sensitivity multiplier on indirect RE

    # EBM parameters (Geoffroy 2013)
    ebm_c1: float = EBM_C1
    ebm_c2: float = EBM_C2
    ebm_gamma: float = EBM_GAMMA
    ebm_eps: float = EBM_EPS_DEFAULT

    # Optional CO2/CH4 concentration override (for Kaufhold-style attribution)
    prescribed_co2: Optional[np.ndarray] = None
    prescribed_ch4: Optional[np.ndarray] = None

    # Reference year for lifetime anchoring (2010 for Holmes/Prather, 1750 for PI)
    # Note: we anchor tau_OH(2010) = tau_oh_2010 using RCMIP 2010 state!
    # That automatically determines tau_OH(1750) consistently.
    ch4_2010_ref: float = 1798.0  # ppb (RCMIP historical 2010)
    t_2010_ref: float = 0.90  # K above 1750 (approx 2010 warming; calibrated check below)


# ---------------------------------------------------------------------------
# Lifetime & Natural Emissions
# ---------------------------------------------------------------------------
def compute_tau_tot(
    m_ppb: float,
    temp_k: float,
    e_nox: float,
    e_co: float,
    e_voc: float,
    c_n2o: float,
    cfg: ModelConfig,
    ref: Dict[str, float],
) -> Tuple[float, float]:
    """Return (tau_tot_yr, tau_oh_yr)."""
    if cfg.lifetime_mode == "L0_const":
        return cfg.tau_const, cfg.tau_const

    other_inv = 1.0 / cfg.tau_strat + 1.0 / cfg.tau_soil + 1.0 / cfg.tau_cl
    m_p = max(m_ppb, 50.0)
    m_ref = ref["ch4_2010"]
    t_ref = ref["t_2010"]
    dt = temp_k - t_ref

    if cfg.lifetime_mode.startswith("L1_") or cfg.lifetime_mode.startswith("L2_"):
        s_ch4 = 0.0 if cfg.lifetime_mode == "L1_t_only" else cfg.s_ch4
        if cfg.gamma_t is not None:
            gt = cfg.gamma_t
        elif cfg.lifetime_mode == "L1_ch4_only":
            gt = 0.0
        elif "t4" in cfg.lifetime_mode:
            gt = HOLMES_GAMMA_T_TABLE4
        else:
            gt = HOLMES_GAMMA_T_CC

        dln_tau = s_ch4 * math.log(m_p / m_ref) + gt * dt

        if cfg.lifetime_mode.startswith("L2_"):
            nox_tot = max(e_nox + cfg.nat_nox_mt, 1.0)
            co_tot = max(e_co + cfg.nat_co_mt, 1.0)
            voc_tot = max(e_voc + cfg.nat_voc_mt, 1.0)
            dln_tau += (
                cfg.s_nox * math.log(nox_tot / ref["nox_2010"])
                + cfg.s_co * math.log(co_tot / ref["co_2010"])
                + cfg.s_voc * math.log(voc_tot / ref["voc_2010"])
            )
            if cfg.lifetime_mode == "L2_thornhill":
                dln_tau += math.log(max(1.0 + 0.01 * cfg.bvoc_pct_per_k * dt, 0.2))
                dln_tau += math.log(max(1.0 + 0.01 * cfg.lnox_pct_per_k * dt, 0.2))
            elif cfg.lifetime_mode == "L2_thornhill_bvoc_only":
                dln_tau += math.log(max(1.0 + 0.01 * cfg.bvoc_pct_per_k * dt, 0.2))

        tau_oh = cfg.tau_oh_2010 * math.exp(dln_tau)

    elif cfg.lifetime_mode == "L3_fair":
        # FaIR v2 multiplicative factor (fair/gas_cycle/ch4_lifetime.py)
        # Anchored to tau_OH_2010 at 2010 state
        def fair_log(ch4_v, t_v, nox_v, voc_v, n2o_v):
            lf = math.log(0.01)
            s = (
                max(math.log(max(1.0 + (ch4_v - ref["ch4_0"]) * cfg.fair_s_ch4, 1e-6)), lf)
                + max(math.log(max(1.0 + (nox_v - ref["nox_0"]) * cfg.fair_s_nox, 1e-6)), lf)
                + max(math.log(max(1.0 + (voc_v - ref["voc_0"]) * cfg.fair_s_voc, 1e-6)), lf)
                + max(math.log(max(1.0 + (n2o_v - ref["n2o_0"]) * cfg.fair_s_n2o, 1e-6)), lf)
                + math.log(max(1.0 + t_v * cfg.fair_s_t, 0.01))
            )
            return s

        f_now = fair_log(m_p, temp_k, e_nox, e_voc, c_n2o)
        f_2010 = fair_log(m_ref, t_ref, ref["e_nox_2010"], ref["e_voc_2010"], ref["n2o_2010"])
        tau_oh = cfg.tau_oh_2010 * math.exp(f_now - f_2010)

    elif cfg.lifetime_mode == "L3_gromov":
        # Kleinen et al. (2021) Eq. (1): r_CH4 = alpha * (LN + kN*RN)^p * (M + kC*RC)^q
        # Units: LN, RN in TgN/yr; M in Tg CH4; RC in TgC/yr
        def gromov_r(m_v, nox_mt, co_mt, voc_mt):
            m_tg = m_v * cfg.tg_per_ppb
            ln_tgn = 5.0
            rn_tgn = (nox_mt + 15.0) * (14.007 / 46.006)  # incl. soil/natural NOx
            rc_tgc = (co_mt + 300.0) * (12.011 / 28.01) + (voc_mt + 523.0) * (60.0 / 68.12)
            return (
                GROMOV_ALPHA
                * (ln_tgn + GROMOV_KN * rn_tgn) ** GROMOV_P
                * (m_tg + GROMOV_KC * rc_tgc) ** GROMOV_Q
            )

        r_now = gromov_r(m_p, e_nox, e_co, e_voc)
        r_2010 = gromov_r(m_ref, ref["e_nox_2010"], ref["e_co_2010"], ref["e_voc_2010"])
        # Note: Kleinen/Gromov reactivity has no explicit T/H2O term, so we evaluate pure Gromov
        tau_oh = cfg.tau_oh_2010 * (r_2010 / max(r_now, 1e-6))

    else:
        raise ValueError(f"Unknown lifetime_mode: {cfg.lifetime_mode}")

    tau_tot = 1.0 / (1.0 / tau_oh + other_inv)
    return tau_tot, tau_oh


def natural_ch4_flux(
    t_yr: float,
    temp_k: float,
    temp_start_k: float,
    co2_ppm: float,
    co2_start_ppm: float,
    pf_ch4_state: float,
    e_nat_0: float,
    cfg: ModelConfig,
) -> float:
    """Natural CH4 emissions (Tg CH4 yr-1) as a function of climate."""
    if not cfg.nat_ch4_fb or t_yr <= cfg.nat_ch4_start_year:
        return e_nat_0

    dt = temp_k - temp_start_k
    if cfg.nat_ch4_mode == "linear":
        d_em = cfg.nat_ch4_slope * dt
    elif cfg.nat_ch4_mode == "saturating":
        # Smooth saturation mimicking substrate depletion seen after 2300 in Kleinen 2021
        t_eff = cfg.nat_ch4_t_sat * math.tanh(dt / cfg.nat_ch4_t_sat)
        d_em = cfg.nat_ch4_slope * t_eff
    elif cfg.nat_ch4_mode == "kleinen_co2_t":
        d_em = cfg.nat_ch4_slope * dt + cfg.nat_ch4_co2_coeff * math.log(
            max(co2_ppm, 100.0) / max(co2_start_ppm, 100.0)
        )
    elif cfg.nat_ch4_mode == "permafrost_extra":
        d_em = cfg.nat_ch4_slope * dt + pf_ch4_state
    else:
        raise ValueError(f"Unknown nat_ch4_mode: {cfg.nat_ch4_mode}")

    return max(e_nat_0 + d_em, 0.0)


# ---------------------------------------------------------------------------
# Coupled ODE Integration (Euler / RK2 midpoint / RK4)
# ---------------------------------------------------------------------------
def run_scenario(
    scen: Dict[str, np.ndarray],
    cfg: ModelConfig,
    dt: float = 0.5,
    solver: str = "rk4",
) -> Dict[str, np.ndarray]:
    """
    Integrate the coupled 8-state ODE from 1750 to 3000 CE:
      y = [G0, G1, G2, G3 (GtCO2 airborne in 4 CO2 boxes),
           M (Tg CH4 burden),
           T1 (K mixed layer),
           T2 (K deep ocean),
           PF_C (PgC permafrost CO2 released),
           PF_CH4 (Tg CH4/yr permafrost CH4 rate)]
    Returns annual arrays (length 1251: years 1750..3000).
    """
    yrs_ann = scen["years"]
    n_ann = len(yrs_ann)
    t_start = float(yrs_ann[0])
    t_end = float(yrs_ann[-1])
    n_steps = int(round((t_end - t_start) / dt))
    dt = (t_end - t_start) / n_steps

    co2_0 = float(scen["c_co2_rcmip"][0])
    ch4_0 = float(scen["c_ch4_rcmip"][0])
    n2o_0 = float(scen["c_n2o_rcmip"][0])
    e_ch4_anth_0 = float(scen["e_ch4_anth"][0])
    f2x = erf_2xco2(co2_0, n2o_0)
    lam = f2x / cfg.ecs  # W m-2 K-1

    # Reference state at 2010 (index 260) for anchoring tau_OH
    idx_2010 = 260
    ref = {
        "ch4_0": ch4_0,
        "n2o_0": n2o_0,
        "nox_0": float(scen["e_nox"][0]),
        "voc_0": float(scen["e_voc"][0]),
        "ch4_2010": cfg.ch4_2010_ref,
        "t_2010": cfg.t_2010_ref,
        "n2o_2010": float(scen["c_n2o_rcmip"][idx_2010]),
        "e_nox_2010": float(scen["e_nox"][idx_2010]),
        "e_co_2010": float(scen["e_co"][idx_2010]),
        "e_voc_2010": float(scen["e_voc"][idx_2010]),
        "nox_2010": float(scen["e_nox"][idx_2010]) + cfg.nat_nox_mt,
        "co_2010": float(scen["e_co"][idx_2010]) + cfg.nat_co_mt,
        "voc_2010": float(scen["e_voc"][idx_2010]) + cfg.nat_voc_mt,
    }

    # Pre-industrial equilibrium closure for natural CH4 emissions (exact steady state at 1750)
    m_0 = ch4_0 * cfg.tg_per_ppb
    tau_0, _ = compute_tau_tot(
        ch4_0, 0.0, float(scen["e_nox"][0]), float(scen["e_co"][0]), float(scen["e_voc"][0]), n2o_0, cfg, ref
    )
    e_nat_0 = max(m_0 / tau_0 - e_ch4_anth_0, 0.0)

    # Precompute forcing interpolation helpers (linear between annual points)
    def interp_arr(arr: np.ndarray, t: float) -> float:
        x = t - t_start
        i = int(x)
        if i >= n_ann - 1:
            return float(arr[-1])
        if i < 0:
            return float(arr[0])
        frac = x - i
        return float(arr[i] * (1.0 - frac) + arr[i + 1] * frac)

    # Pre-compute cumulative anthropogenic CO2 emissions (GtCO2) using trapezoidal rule
    e_co2_tot_arr = scen["e_co2_tot"]
    e_co2_cum_arr = np.zeros(n_ann, dtype=float)
    e_co2_cum_arr[1:] = np.cumsum(0.5 * (e_co2_tot_arr[:-1] + e_co2_tot_arr[1:]))

    # Note: baseline background ERF uses Meinshausen 2020 CO2+CH4+N2O difference against RCMIP
    # so that at CH4_FB_OFF and CO2_FB_OFF we match RCMIP forcing cleanly without double counting!
    # Wait: compute exact delta_erf relative to RCMIP CO2 and CH4 concentrations.
    # For CH4: direct + indirect RE * (M - M_rcmip) when include_ch4_indirect=True, OR
    # full Meinshausen 2020 CO2 + CH4 + rf_other (which excludes direct CO2 and direct CH4).
    # IMPORTANT: Because RCMIP's rf_other INCLUDES historical/SSP tropospheric O3 & strat H2O
    # associated with c_ch4_rcmip, we MUST only apply CH4_INDIRECT_RE to (ch4 - c_ch4_rcmip)!
    # That guarantees ZERO double counting of historical/SSP O3 and strat H2O forcing!
    e_ch4_ffi_arr = scen["e_ch4_ffi"]
    e_ch4_afolu_arr = scen["e_ch4_afolu"]
    e_ch4_anth_arr = scen["e_ch4_anth"]
    e_nox_arr = scen["e_nox"]
    e_co_arr = scen["e_co"]
    e_voc_arr = scen["e_voc"]
    c_co2_rcmip_arr = scen["c_co2_rcmip"]
    c_ch4_rcmip_arr = scen["c_ch4_rcmip"]
    c_n2o_rcmip_arr = scen["c_n2o_rcmip"]
    rf_other_arr = scen["rf_other"]
    pres_co2 = cfg.prescribed_co2
    pres_ch4 = cfg.prescribed_ch4

    # Track cumulative oxidized CH4 -> CO2 separately (pure Python floats for speed)
    g0 = g1 = g2 = g3 = 0.0
    m_tg = m_0
    t1 = t2 = pf_c = pf_ch4 = e_ox_cum = 0.0
    # Snapshot T and CO2 when t crosses nat_ch4_start_year
    anchor_set = cfg.nat_ch4_start_year <= t_start
    anchor_T = 0.0
    anchor_CO2 = co2_0

    a0, a1_, a2_, a3_ = float(CO2_A[0]), float(CO2_A[1]), float(CO2_A[2]), float(CO2_A[3])
    it0, it1, it2, it3 = 1.0 / float(CO2_TAU[0]), 1.0 / float(CO2_TAU[1]), 1.0 / float(CO2_TAU[2]), 1.0 / float(CO2_TAU[3])
    c_ox_fac = 1e-3 * (MW_CO2 / MW_CH4)
    c_pf_fac = MW_CO2 / MW_C
    inv_c1 = 1.0 / cfg.ebm_c1
    inv_c2 = 1.0 / cfg.ebm_c2
    eg = cfg.ebm_gamma
    eeg = cfg.ebm_eps * cfg.ebm_gamma
    rt_val = cfg.co2_rt if cfg.co2_fb else 0.0
    ox_f = cfg.oxidize_fossil_ch4_to_co2
    ox_n = cfg.oxidize_nat_ch4_to_co2
    pf_co2_k = cfg.co2_pf_pgc_per_k
    inv_pf_co2_tau = 1.0 / cfg.co2_pf_tau
    pf_ch4_k = cfg.nat_ch4_pf_slope
    inv_pf_ch4_tau = 1.0 / cfg.nat_ch4_pf_tau
    is_pf_ch4 = (cfg.nat_ch4_mode == "permafrost_extra" and pf_ch4_k > 0.0)
    use_ind = cfg.include_ch4_indirect
    ind_re = cfg.ch4_indirect_scale * CH4_INDIRECT_RE
    inv_tg = 1.0 / cfg.tg_per_ppb
    inv_gtco2 = 1.0 / GTCO2_PER_PPM
    m_floor = 50.0 * cfg.tg_per_ppb
    e_co2_tot_l = e_co2_tot_arr.tolist()
    e_co2_cum_l = e_co2_cum_arr.tolist()
    e_ch4_ffi_l = e_ch4_ffi_arr.tolist()
    e_ch4_anth_l = e_ch4_anth_arr.tolist()
    e_nox_l = e_nox_arr.tolist()
    e_co_l = e_co_arr.tolist()
    e_voc_l = e_voc_arr.tolist()
    c_n2o_l = c_n2o_rcmip_arr.tolist()
    c_ch4_r_l = c_ch4_rcmip_arr.tolist()
    rf_oth_l = rf_other_arr.tolist()
    pres_co2_l = pres_co2.tolist() if pres_co2 is not None else None
    pres_ch4_l = pres_ch4.tolist() if pres_ch4 is not None else None
    n_m1 = n_ann - 1
    inv_g1 = 1.0 / CO2_G1
    start_yr = cfg.nat_ch4_start_year
    ca_max = co2_0 - 0.00075906 / (2.0 * -2.4785e-7)
    erf_meth = cfg.erf_method

    def rhs_f(t, g0_, g1_, g2_, g3_, m_, t1_, t2_, pfc_, pfm_, eox_):
        x = t - t_start
        i = int(x)
        if i >= n_m1:
            i = n_m1
            fr = 0.0
            i1 = i
        else:
            fr = x - i
            i1 = i + 1
        om = 1.0 - fr
        e_co2_a = e_co2_tot_l[i] * om + e_co2_tot_l[i1] * fr
        e_cum_a = e_co2_cum_l[i] * om + e_co2_cum_l[i1] * fr
        e_ch4_f = e_ch4_ffi_l[i] * om + e_ch4_ffi_l[i1] * fr
        e_ch4_anth = e_ch4_anth_l[i] * om + e_ch4_anth_l[i1] * fr
        e_nox = e_nox_l[i] * om + e_nox_l[i1] * fr
        e_co = e_co_l[i] * om + e_co_l[i1] * fr
        e_voc = e_voc_l[i] * om + e_voc_l[i1] * fr
        c_n2o = c_n2o_l[i] * om + c_n2o_l[i1] * fr
        c_ch4_r = c_ch4_r_l[i] * om + c_ch4_r_l[i1] * fr
        rf_oth = rf_oth_l[i] * om + rf_oth_l[i1] * fr

        ca = g0_ + g1_ + g2_ + g3_
        co2_calc = co2_0 + ca * inv_gtco2
        ch4_calc = (m_ if m_ > m_floor else m_floor) * inv_tg
        co2_rad = (pres_co2_l[i] * om + pres_co2_l[i1] * fr) if pres_co2_l is not None else co2_calc
        ch4_rad = (pres_ch4_l[i] * om + pres_ch4_l[i1] * fr) if pres_ch4_l is not None else ch4_calc

        tau_tot, _ = compute_tau_tot(ch4_calc, t1_, e_nox, e_co, e_voc, c_n2o, cfg, ref)
        e_nat = natural_ch4_flux(t, t1_, anchor_T, co2_calc, anchor_CO2, pfm_, e_nat_0, cfg)
        ch4_loss = (m_ if m_ > 0.0 else 0.0) / tau_tot
        dm_dt = e_ch4_anth + e_nat - ch4_loss

        e_ox_co2 = (e_ch4_f * c_ox_fac) if ox_f else 0.0
        if ox_n and t > start_yr and e_nat > e_nat_0:
            e_ox_co2 += (e_nat - e_nat_0) * c_ox_fac

        if pf_co2_k > 0.0:
            dpfc = (pf_co2_k * (t1_ if t1_ > 0.0 else 0.0) - pfc_) * inv_pf_co2_tau
            e_pf_co2 = dpfc * c_pf_fac
        else:
            dpfc = 0.0
            e_pf_co2 = 0.0

        if is_pf_ch4 and t > start_yr:
            dtp = t1_ - anchor_T
            dpfm = (pf_ch4_k * (dtp if dtp > 0.0 else 0.0) - pfm_) * inv_pf_ch4_tau
        else:
            dpfm = 0.0

        e_co2_eff = e_co2_a + e_ox_co2 + e_pf_co2
        e_cum_tot = e_cum_a + eox_ + pfc_ * c_pf_fac
        iirf = CO2_R0 + CO2_RU * (e_cum_tot - ca) + rt_val * t1_ + CO2_RA * ca
        if iirf > CO2_IIRF_MAX:
            iirf = CO2_IIRF_MAX
        elif iirf < 1.0:
            iirf = 1.0
        inv_a = 1.0 / (CO2_G0 * math.exp(iirf * inv_g1))

        dg0 = a0 * e_co2_eff - g0_ * (it0 * inv_a)
        dg1 = a1_ * e_co2_eff - g1_ * (it1 * inv_a)
        dg2 = a2_ * e_co2_eff - g2_ * (it2 * inv_a)
        dg3 = a3_ * e_co2_eff - g3_ * (it3 * inv_a)

        if co2_rad <= co2_0:
            ap = 5.2488
        elif co2_rad <= ca_max:
            dc = co2_rad - co2_0
            ap = 5.2488 + (-2.4785e-7 * dc + 0.00075906) * dc
        else:
            ap = 5.2488 - 0.00075906 * 0.00075906 / (4.0 * -2.4785e-7)
        f_co2 = (ap - 0.0021492 * math.sqrt(c_n2o if c_n2o > 1.0 else 1.0)) * math.log((co2_rad if co2_rad > 1.0 else 1.0) / co2_0) * 1.05
        if erf_meth == "meinshausen2020":
            sc = math.sqrt(ch4_rad if ch4_rad > 1.0 else 1.0)
            f_ch4_dir = (-8.9603e-5 * sc - 0.00012462 * math.sqrt(c_n2o if c_n2o > 1.0 else 1.0) + 0.045194) * (sc - math.sqrt(ch4_0)) * 0.86
        else:
            f_ch4_dir = erf_ch4_total(ch4_rad, c_n2o, ch4_0, n2o_0, include_indirect=False, method=erf_meth)
        f_ch4_ind_d = ind_re * (ch4_rad - c_ch4_r) if use_ind else 0.0
        f_tot = f_co2 + f_ch4_dir + f_ch4_ind_d + rf_oth

        dt1_ = (f_tot - lam * t1_ - eeg * (t1_ - t2_)) * inv_c1
        dt2_ = eg * (t1_ - t2_) * inv_c2
        return dg0, dg1, dg2, dg3, dm_dt, dt1_, dt2_, dpfc, dpfm, e_ox_co2

    # Storage at integer years
    out_t1 = np.zeros(n_ann)
    out_t2 = np.zeros(n_ann)
    out_co2 = np.zeros(n_ann)
    out_ch4 = np.zeros(n_ann)
    out_tau = np.zeros(n_ann)
    out_tau_oh = np.zeros(n_ann)
    out_enat = np.zeros(n_ann)
    out_fco2 = np.zeros(n_ann)
    out_fch4_dir = np.zeros(n_ann)
    out_fch4_ind = np.zeros(n_ann)
    out_ftot = np.zeros(n_ann)
    out_land_pf = np.zeros(n_ann)

    steps_per_yr = int(round(1.0 / dt)) if dt <= 1.0 + 1e-12 else 0

    def record(idx: int, t_val: float, g0_, g1_, g2_, g3_, m_, t1_, t2_, pfc_, pfm_):
        ca = g0_ + g1_ + g2_ + g3_
        co2_c = co2_0 + ca * inv_gtco2
        ch4_c = (m_ if m_ > m_floor else m_floor) * inv_tg
        c_n2o = c_n2o_l[idx]
        c_ch4_r = c_ch4_r_l[idx]
        tau_t, tau_o = compute_tau_tot(ch4_c, t1_, e_nox_l[idx], e_co_l[idx], e_voc_l[idx], c_n2o, cfg, ref)
        en = natural_ch4_flux(t_val, t1_, anchor_T, co2_c, anchor_CO2, pfm_, e_nat_0, cfg)
        co2_r = pres_co2_l[idx] if pres_co2_l is not None else co2_c
        ch4_r = pres_ch4_l[idx] if pres_ch4_l is not None else ch4_c
        fc = erf_meinshausen2020_co2(co2_r, c_n2o, co2_0, n2o_0)
        fm_d = erf_ch4_total(ch4_r, c_n2o, ch4_0, n2o_0, include_indirect=False, method=erf_meth)
        fm_i = ind_re * (ch4_r - c_ch4_r) if use_ind else 0.0
        out_t1[idx] = t1_
        out_t2[idx] = t2_
        out_co2[idx] = co2_c
        out_ch4[idx] = ch4_c
        out_tau[idx] = tau_t
        out_tau_oh[idx] = tau_o
        out_enat[idx] = en
        out_fco2[idx] = fc
        out_fch4_dir[idx] = fm_d
        out_fch4_ind[idx] = fm_i
        out_ftot[idx] = fc + fm_d + fm_i + rf_oth_l[idx]
        out_land_pf[idx] = pfc_

    record(0, t_start, g0, g1, g2, g3, m_tg, t1, t2, pf_c, pf_ch4)
    t = t_start
    dt_h = 0.5 * dt
    dt_6 = dt / 6.0
    prev_state = (g0, g1, g2, g3, m_tg, t1, t2, pf_c, pf_ch4)
    prev_t = t_start
    next_yr_idx = 1
    for step in range(1, n_steps + 1):
        if solver == "euler":
            k1 = rhs_f(t, g0, g1, g2, g3, m_tg, t1, t2, pf_c, pf_ch4, e_ox_cum)
            g0 += dt * k1[0]; g1 += dt * k1[1]; g2 += dt * k1[2]; g3 += dt * k1[3]
            m_tg += dt * k1[4]; t1 += dt * k1[5]; t2 += dt * k1[6]
            pf_c += dt * k1[7]; pf_ch4 += dt * k1[8]; e_ox_cum += dt * k1[9]
        elif solver == "rk2":
            k1 = rhs_f(t, g0, g1, g2, g3, m_tg, t1, t2, pf_c, pf_ch4, e_ox_cum)
            k2 = rhs_f(t + dt_h, g0 + dt_h * k1[0], g1 + dt_h * k1[1], g2 + dt_h * k1[2], g3 + dt_h * k1[3],
                       m_tg + dt_h * k1[4], t1 + dt_h * k1[5], t2 + dt_h * k1[6],
                       pf_c + dt_h * k1[7], pf_ch4 + dt_h * k1[8], e_ox_cum + dt_h * k1[9])
            g0 += dt * k2[0]; g1 += dt * k2[1]; g2 += dt * k2[2]; g3 += dt * k2[3]
            m_tg += dt * k2[4]; t1 += dt * k2[5]; t2 += dt * k2[6]
            pf_c += dt * k2[7]; pf_ch4 += dt * k2[8]; e_ox_cum += dt * k2[9]
        elif solver == "rk4":
            k1 = rhs_f(t, g0, g1, g2, g3, m_tg, t1, t2, pf_c, pf_ch4, e_ox_cum)
            k2 = rhs_f(t + dt_h, g0 + dt_h * k1[0], g1 + dt_h * k1[1], g2 + dt_h * k1[2], g3 + dt_h * k1[3],
                       m_tg + dt_h * k1[4], t1 + dt_h * k1[5], t2 + dt_h * k1[6],
                       pf_c + dt_h * k1[7], pf_ch4 + dt_h * k1[8], e_ox_cum + dt_h * k1[9])
            k3 = rhs_f(t + dt_h, g0 + dt_h * k2[0], g1 + dt_h * k2[1], g2 + dt_h * k2[2], g3 + dt_h * k2[3],
                       m_tg + dt_h * k2[4], t1 + dt_h * k2[5], t2 + dt_h * k2[6],
                       pf_c + dt_h * k2[7], pf_ch4 + dt_h * k2[8], e_ox_cum + dt_h * k2[9])
            k4 = rhs_f(t + dt, g0 + dt * k3[0], g1 + dt * k3[1], g2 + dt * k3[2], g3 + dt * k3[3],
                       m_tg + dt * k3[4], t1 + dt * k3[5], t2 + dt * k3[6],
                       pf_c + dt * k3[7], pf_ch4 + dt * k3[8], e_ox_cum + dt * k3[9])
            g0 += dt_6 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
            g1 += dt_6 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
            g2 += dt_6 * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
            g3 += dt_6 * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3])
            m_tg += dt_6 * (k1[4] + 2.0 * k2[4] + 2.0 * k3[4] + k4[4])
            t1 += dt_6 * (k1[5] + 2.0 * k2[5] + 2.0 * k3[5] + k4[5])
            t2 += dt_6 * (k1[6] + 2.0 * k2[6] + 2.0 * k3[6] + k4[6])
            pf_c += dt_6 * (k1[7] + 2.0 * k2[7] + 2.0 * k3[7] + k4[7])
            pf_ch4 += dt_6 * (k1[8] + 2.0 * k2[8] + 2.0 * k3[8] + k4[8])
            e_ox_cum += dt_6 * (k1[9] + 2.0 * k2[9] + 2.0 * k3[9] + k4[9])
        else:
            raise ValueError(f"Unknown solver: {solver}")
        t = t_start + step * dt
        if (not anchor_set) and t >= start_yr - 1e-12:
            anchor_set = True
            anchor_T = t1
            anchor_CO2 = co2_0 + (g0 + g1 + g2 + g3) * inv_gtco2
        if steps_per_yr > 0:
            if step % steps_per_yr == 0:
                record(step // steps_per_yr, t, g0, g1, g2, g3, m_tg, t1, t2, pf_c, pf_ch4)
        else:
            cur_state = (g0, g1, g2, g3, m_tg, t1, t2, pf_c, pf_ch4)
            while next_yr_idx < n_ann and (t_start + next_yr_idx) <= t + 1e-12:
                ty = t_start + next_yr_idx
                w = (ty - prev_t) / (t - prev_t)
                interp_s = tuple(prev_state[k] * (1.0 - w) + cur_state[k] * w for k in range(9))
                record(next_yr_idx, ty, *interp_s)
                next_yr_idx += 1
            prev_state = cur_state
            prev_t = t

    # Rebase temperature anomaly to 1850-1880 CE mean (matching Kaufhold 2025!)
    t_base_1850_1880 = float(np.mean(out_t1[100:131]))
    out_t1_rel = out_t1 - t_base_1850_1880

    return {
        "years": yrs_ann,
        "T": out_t1,  # relative to 1750
        "T_1850": out_t1_rel,  # relative to 1850-1880
        "T_deep": out_t2,
        "CO2": out_co2,
        "CH4": out_ch4,
        "tau": out_tau,
        "tau_oh": out_tau_oh,
        "E_nat": out_enat,
        "E_nat_0": np.array([e_nat_0]),
        "F_co2": out_fco2,
        "F_ch4_dir": out_fch4_dir,
        "F_ch4_ind": out_fch4_ind,
        "F_tot": out_ftot,
        "PF_C": out_land_pf,
    }


def validate_holmes_table4():
    """Validate Holmes (2013) Table 4 RCP8.5 2010->2100 lifetime change."""
    # Exact Table 4 deltas: T_air +3.6 K, q +43.2%, O3 +0.7%, LNOx +10%, BB -34.8%,
    # CH4 +78.2%, land NOx -75.3%, ship NOx -7.2%, aircraft NOx +123%, CO -44.0%, VOC -11.1%
    dln_tau = (
        HOLMES_ALPHA_T * math.log((HOLMES_T_REF_K + 3.6) / HOLMES_T_REF_K)
        + HOLMES_ALPHA_Q * math.log(1.432)
        + 0.55 * math.log(1.007)
        + (-0.16) * math.log(1.10)
        + 0.020 * math.log(1.0 - 0.348)
        + HOLMES_S_CH4 * math.log(1.782)
        + HOLMES_S_NOX_LAND * math.log(1.0 - 0.753)
        + HOLMES_S_NOX_SHIP * math.log(1.0 - 0.072)
        + (-0.014) * math.log(2.23)
        + HOLMES_S_CO * math.log(1.0 - 0.440)
        + HOLMES_S_VOC * math.log(1.0 - 0.111)
    )
    pct_cc = (math.exp(dln_tau) - 1.0) * 100.0
    # Note: Holmes sums individual % changes (+12.9 +- 10.8%); exact multiplicative power law:
    return {
        "holmes_table4_reported_pct": 12.9,
        "holmes_table4_sd_pct": 10.8,
        "recomputed_multiplicative_pct": round(pct_cc, 2),
        "gamma_T_cc_pct_per_K": round(HOLMES_GAMMA_T_CC * 100.0, 2),
        "gamma_T_table4_pct_per_K": round(HOLMES_GAMMA_T_TABLE4 * 100.0, 2),
        "feedback_factor_f": round(1.0 / (1.0 - HOLMES_S_CH4 * (TAU_TOT_2010 / TAU_OH_2010)), 4),
    }


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    data_file = os.path.join(os.path.dirname(__file__), "data", "rcmip_v510_ssp_1750_2500.csv.gz")
    scens = load_scenarios(data_file)
    print("Holmes 2013 Table 4 check:", json.dumps(validate_holmes_table4(), indent=2))
    print(f"tau_tot_2010 = {TAU_TOT_2010:.3f} yr (Holmes/Prather: 9.14 yr)")
    print(f"F_2xCO2 = {erf_2xco2():.3f} W m-2")
    print(f"GTCO2_PER_PPM = {GTCO2_PER_PPM:.4f}, GTC_PER_PPM = {GTC_PER_PPM:.4f}")

    # Quick baseline validation against RCMIP & Kaufhold 2025 (ECS=3, const tau=9.5, nat_fb=False vs True)
    print("\n--- Quick validation (ECS=3.0 K, dt=0.5, rk4) ---")
    for sc_name in ["ssp126", "ssp434", "ssp245"]:
        sc = scens[sc_name]
        r_off = run_scenario(sc, ModelConfig(ecs=3.0, lifetime_mode="L0_const", nat_ch4_fb=False))
        r_on = run_scenario(sc, ModelConfig(ecs=3.0, lifetime_mode="L0_const", nat_ch4_fb=True, nat_ch4_slope=40.0))
        r_l2 = run_scenario(sc, ModelConfig(ecs=3.0, lifetime_mode="L2_holmes_prec", nat_ch4_fb=True, nat_ch4_slope=40.0))
        print(
            f"{sc_name} | CO2_2014={r_off['CO2'][264]:.1f} (RCMIP {sc['c_co2_rcmip'][264]:.1f}) "
            f"CO2_pk={r_off['CO2'].max():.1f} (RCMIP {sc['c_co2_rcmip'].max():.1f}) "
            f"CO2_2500={r_off['CO2'][750]:.1f} (RCMIP {sc['c_co2_rcmip'][750]:.1f})"
        )
        print(
            f"       | CH4_off_2014={r_off['CH4'][264]:.0f} (RCMIP {sc['c_ch4_rcmip'][264]:.0f}) "
            f"CH4_off_pk={r_off['CH4'].max():.0f} (RCMIP {sc['c_ch4_rcmip'].max():.0f}) "
            f"E_nat0={r_off['E_nat_0'][0]:.1f}"
        )
        print(
            f"       | T1850_pk: off={r_off['T_1850'].max():.2f} on_L0={r_on['T_1850'].max():.2f} on_L2={r_l2['T_1850'].max():.2f} | "
            f"T1850_3000: off={r_off['T_1850'][-1]:.2f} on_L0={r_on['T_1850'][-1]:.2f} on_L2={r_l2['T_1850'][-1]:.2f} | "
            f"tau_L2[2010,2100,3000]=[{r_l2['tau'][260]:.2f},{r_l2['tau'][350]:.2f},{r_l2['tau'][-1]:.2f}]"
        )
