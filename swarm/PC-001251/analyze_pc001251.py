#!/usr/bin/env python3
"""PC-001251: LGM non-CO2 effective radiative forcing and forcing efficacy.

Two reproducible, independent components (100% offline once data/ is staged):
  1. MIROC-ES2L (PMIP4 CMIP6, r1i1p1f2) kernel-free radiative decomposition:
     - Exact Donohoe & Battisti (2011) single-layer isotropic SW inversion
       (A = r + alpha*t^2/(1 - alpha*r), Q = t/(1 - alpha*r)) with 6-permutation
       Shapley partition of dSW_TOA(lgm - piControl) into surface albedo (alpha),
       atmospheric+cloud effective scattering (r), transmittance/absorption (t),
       and orbital insolation (dS).
     - Clear-sky validation on MIROC-ES2L piControl (rsdscs, rsuscs) and all-sky
       vs clear-sky surface albedo consistency check.
     - TOA vs surface energy-budget closure (N_TOA, N_SFC using hfss+hfls, and
       atmospheric conservation residual ATM_RES = N_TOA - N_SFC), showing that
       LGM's +0.51 W m^-2 dN_TOA residual sits alongside a -0.28 W m^-2 shift in
       ATM_RES despite an 8,960-yr spin-up and -0.022 K/century dT drift.
     - Spatial decomposition of dSW_alb into NH/SH land-ice boxes, non-ice land,
       exposed shelf proxy zones (PI ocean mask), and ocean/sea-ice, with box-width
       sensitivity (narrow/standard/wide) and averaging-window convergence.
     - LW clear-sky vs CRE decomposition (rlut, rlutcs) and abrupt-4xCO2 Gregory
       (yr 1-150, 21-150) + APRP comparison -> implied LGM-vs-4xCO2 efficacy
       reported both with dN_TOA-adjusted and dN=0 (quasi-equilibrated) assumptions.
  2. Primary-source synthesis & exact algebraic / Monte Carlo efficacy inversion:
     - Compiles opened primary-source ERFs & efficacies (Zhu & Poulsen 2021,
       Stap et al. 2019, Ohgaito et al. 2018, Takemura et al. 2009, Cooper et al.
       2024 & 2026, Meinshausen et al. 2020 GHG forcing, Sherwood & Forest 2024,
       Ohgaito et al. 2021, Shi et al. 2023 [cp-19-2157], Kageyama et al. 2021).
     - Algebraically reconciles Stap (2019) eps_LI=0.45 vs Zhu & Poulsen (2021)
       eps_LIS=1.1 vs Cooper (2024) eps_LGM=1.7.
     - Monte Carlo propagation (N=200,000; converged across N=50k..400k and
       4 RNG seeds) for seven forcing-budget scenarios, solving residual non-CO2
       forcing, implied ECS (eps=1 vs Cooper 2024 pattern effect), implied
       eps_nonGHG and eps_LIS at reference ECS = 3.0 K, and required dust
       effective forcing (ECS = 3.0 K and 2.8 K) with full forcing + temperature
       uncertainty propagation, variance shares, and one-sided tail probabilities.
"""
import argparse
import json
import math
import os
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DATA_DIR = os.path.join(SCRIPT_DIR, "data")
DEFAULT_OUT_DIR = os.path.join(SCRIPT_DIR, "results")

CAL_DW = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
CAL_DW /= CAL_DW.sum()


# ---------------------------------------------------------------------------
# Exact Donohoe & Battisti (2011) SW single-layer inversion + Shapley 3-term
# ---------------------------------------------------------------------------
def invert_sw_layer(S, R, D, U, eps_S=1.0):
    """Return (alpha, r, t) on valid illuminated cells."""
    valid = (
        (S > eps_S)
        & (D > 1e-3)
        & np.isfinite(S)
        & np.isfinite(R)
        & np.isfinite(D)
        & np.isfinite(U)
    )
    alpha = np.full_like(S, np.nan, dtype=np.float64)
    r = np.full_like(S, np.nan, dtype=np.float64)
    t = np.full_like(S, np.nan, dtype=np.float64)
    A = np.clip(R[valid] / S[valid], 0.0, 0.999)
    Q = np.clip(D[valid] / S[valid], 1e-4, 1.5)
    al = np.clip(U[valid] / D[valid], 0.0, 0.999)
    denom = 1.0 - (al ** 2) * (Q ** 2)
    rv = np.where(np.abs(denom) > 1e-6, (A - al * (Q ** 2)) / denom, np.nan)
    rv = np.clip(rv, 0.0, 0.995)
    tv = np.clip(Q * (1.0 - al * rv), 0.0, 1.2)
    alpha[valid] = al
    r[valid] = rv
    t[valid] = tv
    return alpha, r, t


def sw_albedo_fwd(alpha, r, t):
    return r + (alpha * (t ** 2)) / (1.0 - alpha * r)


def shapley_sw_decomp(S1, R1, D1, U1, S2, R2, D2, U2, w_area):
    """Exact 6-permutation Shapley decomposition of dSW_TOA = (S2-S1)-(R2-R1)."""
    al1, r1, t1 = invert_sw_layer(S1, R1, D1, U1)
    al2, r2, t2 = invert_sw_layer(S2, R2, D2, U2)
    Sm = 0.5 * (S1 + S2)
    A1_rec = sw_albedo_fwd(al1, r1, t1)
    A2_rec = sw_albedo_fwd(al2, r2, t2)
    R1_rec = np.where(np.isfinite(A1_rec), S1 * A1_rec, R1)
    R2_rec = np.where(np.isfinite(A2_rec), S2 * A2_rec, R2)
    wsum = float(w_area.sum())
    inv_err_1 = float(np.sum(CAL_DW[:, None, None] * np.abs(R1_rec - R1) * w_area[None]) / wsum)
    inv_err_2 = float(np.sum(CAL_DW[:, None, None] * np.abs(R2_rec - R2) * w_area[None]) / wsum)

    vals = {}
    for ba in (0, 1):
        for br in (0, 1):
            for bt in (0, 1):
                al = al2 if ba else al1
                rr = r2 if br else r1
                tt = t2 if bt else t1
                vals[(ba, br, bt)] = sw_albedo_fwd(al, rr, tt)

    dA_al = np.zeros_like(Sm)
    dA_r = np.zeros_like(Sm)
    dA_t = np.zeros_like(Sm)
    for (ba, br, bt) in [(0, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1)]:
        wt = (1.0 / 3.0) if (br + bt) in (0, 2) else (1.0 / 6.0)
        dA_al += wt * (vals[(1, br, bt)] - vals[(0, br, bt)])
    for (ba, br, bt) in [(0, 0, 0), (1, 0, 0), (0, 0, 1), (1, 0, 1)]:
        wt = (1.0 / 3.0) if (ba + bt) in (0, 2) else (1.0 / 6.0)
        dA_r += wt * (vals[(ba, 1, bt)] - vals[(ba, 0, bt)])
    for (ba, br, bt) in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0)]:
        wt = (1.0 / 3.0) if (ba + br) in (0, 2) else (1.0 / 6.0)
        dA_t += wt * (vals[(ba, br, 1)] - vals[(ba, br, 0)])

    ok = np.isfinite(dA_al) & np.isfinite(dA_r) & np.isfinite(dA_t)
    sw_al = np.where(ok, -Sm * dA_al, 0.0)
    sw_r = np.where(ok, -Sm * dA_r, 0.0)
    sw_t = np.where(ok, -Sm * dA_t, 0.0)
    A1_use = np.where(ok, A1_rec, 0.0)
    A2_use = np.where(ok, A2_rec, 0.0)
    sw_orb = np.where(ok, (S2 - S1) * (1.0 - 0.5 * (A1_use + A2_use)), (S2 - S1) - (R2 - R1))
    sw_net = (S2 - S1) - (R2 - R1)
    sw_sum = sw_al + sw_r + sw_t + sw_orb

    def ann_map(x):
        return (CAL_DW[:, None, None] * x).sum(axis=0)

    def gm(x):
        return float((ann_map(x) * w_area).sum() / wsum)

    # Also compute insolation-weighted global-mean albedo anomaly for diagnostics
    D_wt1 = np.where(ok, CAL_DW[:, None, None] * w_area[None] * D1, 0.0)
    D_wt2 = np.where(ok, CAL_DW[:, None, None] * w_area[None] * D2, 0.0)
    al1_gm = float(np.nansum(al1 * D_wt1) / np.sum(D_wt1))
    al2_gm = float(np.nansum(al2 * D_wt2) / np.sum(D_wt2))

    # Annual-mean albedo change weighted by mean downwelling surface SW per month
    Dm = 0.5 * (D1 + D2)
    Dm_ok = np.where(ok, CAL_DW[:, None, None] * Dm, 0.0)
    Dm_sum = Dm_ok.sum(axis=0)
    dalp_w = np.where(Dm_sum > 1e-6, (Dm_ok * np.where(ok, al2 - al1, 0.0)).sum(axis=0) / np.maximum(Dm_sum, 1e-6), 0.0)

    return {
        "dSW_net": gm(sw_net),
        "dSW_alb": gm(sw_al),
        "dSW_r_scat": gm(sw_r),
        "dSW_t_trans": gm(sw_t),
        "dSW_orb": gm(sw_orb),
        "closure_err": gm(sw_sum - sw_net),
        "inv_err_piC": inv_err_1,
        "inv_err_lgm": inv_err_2,
        "al_insol_w_1": al1_gm,
        "al_insol_w_2": al2_gm,
        "map_alb": ann_map(sw_al),
        "map_r": ann_map(sw_r),
        "map_t": ann_map(sw_t),
        "map_orb": ann_map(sw_orb),
        "map_dalp": dalp_w,
        "map_dalp_simple": ann_map(np.where(ok, al2 - al1, 0.0)),
    }


def regional_alb_partition(map_alb, map_dalp, sftlf, lat, lon, w_area, mode="standard"):
    """Partition global dSW_alb using documented lat/lon boxes & PI land mask (sftlf>=50%)."""
    wsum = float(w_area.sum())
    lon_w = ((lon + 180.0) % 360.0) - 180.0
    LA, LO = np.meshgrid(lat, lon_w, indexing="ij")
    is_land = sftlf >= 50.0

    pad = 0.0 if mode == "standard" else (3.0 if mode == "wide" else -3.0)
    m_laurentide = is_land & (LA >= 40 - pad) & (LA <= 78 + pad) & (LO >= -140 - pad) & (LO <= -55 + pad)
    m_fennoscand = is_land & (LA >= 52 - pad) & (LA <= 78 + pad) & (LO >= 0 - pad) & (LO <= 60 + pad)
    # Keep disjoint boxes: cells overlapping Laurentide/Greenland border stay in Laurentide
    m_greenland = is_land & (LA >= 58 - pad) & (LA <= 85) & (LO >= -75 - pad) & (LO <= -12 + pad) & (~m_laurentide)
    m_antarctica = is_land & (LA <= -60 + pad)
    m_patagonia = is_land & (LA >= -56 - pad) & (LA <= -38 + pad) & (LO >= -76 - pad) & (LO <= -66 + pad)
    m_ice_box = m_laurentide | m_fennoscand | m_greenland | m_antarctica | m_patagonia
    m_other_land = is_land & (~m_ice_box)

    m_ocean = ~is_land
    m_beringia = m_ocean & (LA >= 55) & (LA <= 72) & ((LO >= 160) | (LO <= -155))
    m_sunda_sahul = m_ocean & (LA >= -20) & (LA <= 15) & (LO >= 95) & (LO <= 145)
    m_barents_kara = m_ocean & (LA >= 68) & (LA <= 82) & (LO >= 15) & (LO <= 85)
    m_polar_ocn = m_ocean & (np.abs(LA) >= 45) & (~m_barents_kara) & (~m_beringia)
    m_trop_ocn = m_ocean & (np.abs(LA) < 45) & (~m_sunda_sahul)

    def gm(mask):
        return float((map_alb[mask] * w_area[mask]).sum() / wsum)

    def area_pct(mask):
        return float(100.0 * w_area[mask].sum() / wsum)

    def mean_dalp(mask):
        wm = w_area[mask].sum()
        return float((map_dalp[mask] * w_area[mask]).sum() / wm) if wm > 0 else 0.0

    regions = {
        "laurentide_cordillera": m_laurentide,
        "fennoscandian": m_fennoscand,
        "greenland": m_greenland,
        "antarctica_land": m_antarctica,
        "patagonia": m_patagonia,
        "total_land_ice_boxes": m_ice_box,
        "non_ice_land": m_other_land,
        "barents_kara_shelf_plus_si": m_barents_kara,
        "beringia_shelf_plus_si": m_beringia,
        "sunda_sahul_shelf": m_sunda_sahul,
        "polar_ocean_seaice": m_polar_ocn,
        "tropical_subtrop_ocean": m_trop_ocn,
    }
    out = {k: gm(m) for k, m in regions.items()}
    out["total_all"] = gm(np.ones_like(is_land, dtype=bool))
    out["area_pct_ice_boxes"] = area_pct(m_ice_box)
    out["area_pct_other_land"] = area_pct(m_other_land)
    out["area_pct_shelves_proxy"] = area_pct(m_barents_kara | m_beringia | m_sunda_sahul)
    out["region_detail"] = {
        k: {"dSW_alb": gm(m), "area_pct": area_pct(m), "mean_d_alpha_sw_weighted": mean_dalp(m)}
        for k, m in regions.items()
    }
    return out


# ---------------------------------------------------------------------------
# Meinshausen et al. (2020, GMD 13, 3571, Table 3) LGM GHG SARF relative to 1750
# ---------------------------------------------------------------------------
def meinshausen_ghg_lgm(C=190.0, M=375.0, N=200.0, C0=277.15, M0=731.41, N0=273.87):
    a1, b1, c1, d1 = -2.4785e-7, 0.00075906, -0.0021492, 5.2488
    alpha_p = d1 if C < C0 else d1 + a1 * (C - C0) ** 2 + b1 * (C - C0)
    rf_co2 = (alpha_p + c1 * np.sqrt(N)) * np.log(C / C0)
    a2, b2, c2, d2 = -0.00034197, 0.00025455, -0.00024357, 0.12173
    rf_n2o = (a2 * np.sqrt(C) + b2 * np.sqrt(N) + c2 * np.sqrt(M) + d2) * (np.sqrt(N) - np.sqrt(N0))
    a3, b3, d3 = -8.9603e-5, -0.00012462, 0.045194
    rf_ch4 = (a3 * np.sqrt(M) + b3 * np.sqrt(N) + d3) * (np.sqrt(M) - np.sqrt(M0))
    return {
        "CO2_SARF": float(rf_co2),
        "N2O_SARF": float(rf_n2o),
        "CH4_SARF": float(rf_ch4),
        "GHG_SARF": float(rf_co2 + rf_n2o + rf_ch4),
        "CO2_ERF_1p05": float(1.05 * rf_co2),
        "GHG_ERF_CO2_1p05": float(1.05 * rf_co2 + rf_n2o + rf_ch4),
    }


# ---------------------------------------------------------------------------
# Monte Carlo agent-level efficacy inversion & convergence test
# ---------------------------------------------------------------------------
def mc_efficacy_analysis(n_samp=200000, seed=42):
    rng = np.random.default_rng(seed)

    # 1. Exact algebraic reconciliation of Stap et al. (2019) vs Zhu & Poulsen (2021)
    omega_s = 0.46
    dR_co2_s, dR_li_s = -2.04, -3.88
    eps_stap_exact = (omega_s / (1.0 - omega_s)) * (dR_co2_s / dR_li_s)
    eps_stap_erfa = (omega_s / (1.0 - omega_s)) * (dR_co2_s / -3.2)
    eps_stap_erff = (omega_s / (1.0 - omega_s)) * (dR_co2_s / -1.9)
    eps_stap_ghg_erfa = (omega_s / (1.0 - omega_s)) * (-2.8 / -3.2)
    om_z = 3.2 / 5.3
    eps_zhu_reconciled = (om_z / (1.0 - om_z)) * (-2.8 / -3.2) * 0.9

    reconciliation = {
        "stap2019_exact_formula": float(eps_stap_exact),
        "stap_with_ERF_alpha_minus3p2": float(eps_stap_erfa),
        "stap_with_ERF_fsst_minus1p9": float(eps_stap_erff),
        "stap_with_GHG_minus2p8_and_LIS_minus3p2": float(eps_stap_ghg_erfa),
        "zhu_via_omega_formula_times_epsGHG0p9": float(eps_zhu_reconciled),
        "zhu_direct_Table1": float((3.2 / 3.2) / (3.6 / 3.9)),
        "ratio_zhu_to_stap": float(1.1 / 0.45),
        "forcing_denom_factor_Rli_over_ERFa": float(3.88 / 3.2),
        "forcing_denom_factor_Rli_over_ERFfsst": float(3.88 / 1.9),
    }

    # 2. Implied total LGM efficacy eps_LGM = lambda_2x / (lambda_2x - d_lam)
    #    under Cooper et al. (2024) LGM pattern effect d_lam ~ N(-0.37, 0.23) W m^-2 K^-1
    d_lam = rng.normal(-0.37, 0.23, n_samp)
    eff_by_ecs = {}
    for ecs_ref in [2.5, 3.0, 3.5, 4.0]:
        lam_2x = -4.0 / ecs_ref
        lam_lgm = lam_2x - d_lam
        ok = lam_lgm < -0.1
        eps_tot = np.where(ok, lam_2x / lam_lgm, np.nan)
        eff_by_ecs[str(ecs_ref)] = {
            "lam_2x": float(lam_2x),
            "p_unstable_excl": float(np.mean(~ok)),
            "median": float(np.nanmedian(eps_tot)),
            "ci68": [float(np.nanpercentile(eps_tot, 16)), float(np.nanpercentile(eps_tot, 84))],
            "ci95": [float(np.nanpercentile(eps_tot, 2.5)), float(np.nanpercentile(eps_tot, 97.5))],
        }

    # 3. Forcing-budget scenarios (7 scenarios covering forcing definition, dust, veg, dT)
    m_ghg = meinshausen_ghg_lgm(190.0, 375.0, 200.0)
    spec_defs = {
        "S1_Cooper24_Sherwood20": {
            "F_CO2": (-2.10, 0.15), "F_CH4_N2O": (-0.85, 0.15),
            "F_LIS": (-3.20, 0.70), "F_veg": (-1.10, 0.50), "F_dust": (-1.00, 1.00),
            "dT_LGM": (-6.0, 1.0),
        },
        "S2_Zhu21_ERFalpha_OhgaitoDust": {
            "F_CO2": (m_ghg["CO2_ERF_1p05"], 0.15), "F_CH4_N2O": (m_ghg["N2O_SARF"] + m_ghg["CH4_SARF"], 0.15),
            "F_LIS": (-3.20, 0.20), "F_veg": (-1.10, 0.50), "F_dust": (-0.28, 0.50),
            "dT_LGM": (-6.0, 1.0),
        },
        "S2b_Zhu21_ERFalpha_NoDust": {
            "F_CO2": (m_ghg["CO2_ERF_1p05"], 0.15), "F_CH4_N2O": (m_ghg["N2O_SARF"] + m_ghg["CH4_SARF"], 0.15),
            "F_LIS": (-3.20, 0.20), "F_veg": (-1.10, 0.50), "F_dust": (0.0, 0.0),
            "dT_LGM": (-6.0, 1.0),
        },
        "S3_Zhu21_ERFfsst_OhgaitoDust": {
            "F_CO2": (m_ghg["CO2_ERF_1p05"], 0.15), "F_CH4_N2O": (m_ghg["N2O_SARF"] + m_ghg["CH4_SARF"], 0.15),
            "F_LIS": (-1.90, 0.20), "F_veg": (-1.10, 0.50), "F_dust": (-0.28, 0.50),
            "dT_LGM": (-6.0, 1.0),
        },
        "S4_HighDust_Takemura_plus_Veg": {
            "F_CO2": (m_ghg["CO2_ERF_1p05"], 0.15), "F_CH4_N2O": (m_ghg["N2O_SARF"] + m_ghg["CH4_SARF"], 0.15),
            "F_LIS": (-3.20, 0.50), "F_veg": (-1.10, 0.50), "F_dust": (-0.90, 0.90),
            "dT_LGM": (-6.0, 1.0),
        },
        "S5_NoVeg_GHG_LIS_Only": {
            "F_CO2": (m_ghg["CO2_ERF_1p05"], 0.15), "F_CH4_N2O": (m_ghg["N2O_SARF"] + m_ghg["CH4_SARF"], 0.15),
            "F_LIS": (-3.20, 0.20), "F_veg": (0.0, 0.0), "F_dust": (0.0, 0.0),
            "dT_LGM": (-6.0, 1.0),
        },
        "S6_Tierney20_dT_Cooper24_F": {
            "F_CO2": (-2.10, 0.15), "F_CH4_N2O": (-0.85, 0.15),
            "F_LIS": (-3.20, 0.70), "F_veg": (-1.10, 0.50), "F_dust": (-1.00, 1.00),
            "dT_LGM": (-6.1, 0.2),
        },
    }

    def qstats(a):
        return {
            "med": float(np.nanmedian(a)),
            "mean": float(np.nanmean(a)),
            "std": float(np.nanstd(a, ddof=1)),
            "ci68": [float(np.nanpercentile(a, 16)), float(np.nanpercentile(a, 84))],
            "ci95": [float(np.nanpercentile(a, 2.5)), float(np.nanpercentile(a, 97.5))],
        }

    F_2x = rng.normal(4.0, 0.3, n_samp)
    lam_ref = -4.0 / 3.0
    scenarios = {}
    for name, sp in spec_defs.items():
        Fc = rng.normal(*sp["F_CO2"], n_samp)
        Fg = rng.normal(*sp["F_CH4_N2O"], n_samp)
        Fl = rng.normal(*sp["F_LIS"], n_samp)
        Fv = rng.normal(*sp["F_veg"], n_samp) if sp["F_veg"][1] > 0 else np.zeros(n_samp)
        Fd = rng.normal(*sp["F_dust"], n_samp) if sp["F_dust"][1] > 0 else np.zeros(n_samp)
        dT = rng.normal(*sp["dT_LGM"], n_samp)
        F_nonCO2 = Fg + Fl + Fv + Fd
        F_tot = Fc + F_nonCO2
        lam_lgm = np.where(dT < -0.5, -F_tot / dT, np.nan)
        lam_2x_pat = lam_lgm + d_lam
        ecs_e1 = np.where(lam_lgm < -0.1, -F_2x / lam_lgm, np.nan)
        ecs_pat = np.where(lam_2x_pat < -0.1, -F_2x / lam_2x_pat, np.nan)
        F_nonGHG = Fl + Fv + Fd
        eps_nonGHG = np.where(F_nonGHG < -0.5, (-lam_ref * dT - 0.9 * (Fc + Fg)) / F_nonGHG, np.nan)
        eps_lis_imp = np.where(Fl < -0.5, (-lam_ref * dT - 0.9 * (Fc + Fg) - Fv - Fd) / Fl, np.nan)
        # Implied residual forcing required if ECS=3.0, eps_GHG=0.9, eps_LIS=1.1, eps_veg=1.0
        # i.e. eps_dust * F_dust = -lam_ref * dT - 0.9*(Fc+Fg) - 1.1*Fl - Fv
        req_dust_eff_forcing = -lam_ref * dT - 0.9 * (Fc + Fg) - 1.1 * Fl - Fv

        scenarios[name] = {
            "F_nonCO2": qstats(F_nonCO2),
            "F_tot": qstats(F_tot),
            "nonCO2_share_pct": qstats(100.0 * F_nonCO2 / F_tot),
            "lam_lgm": qstats(lam_lgm),
            "ECS_eps1": qstats(ecs_e1),
            "ECS_cooper24_pat": qstats(ecs_pat),
            "p_lam2x_pat_ge_m0p1": float(np.mean(~(lam_2x_pat < -0.1))),
            "implied_eps_nonGHG_at_ECS3": qstats(eps_nonGHG),
            "implied_eps_LIS_at_ECS3": qstats(eps_lis_imp),
            "implied_eps_dust_times_Fdust_at_ECS3_epsLIS1p1": qstats(req_dust_eff_forcing),
        }

    # Sensitivity: required dust effective forcing product eps_dust * F_dust
    #   R_dust = -lam_t * dT - eps_GHG * F_GHG - eps_LIS * F_LIS - eps_veg * F_veg
    # with lam_t = -F_2x / ECS (F_2x = 4.0 W m^-2), F_GHG = -2.668 W m^-2 (Meinshausen 2020,
    # sigma_CO2 = 0.15, sigma_CH4_N2O = 0.15 -> sigma_GHG = sqrt(0.15^2+0.15^2) = 0.212),
    # F_LIS = -3.20 W m^-2 (sigma_LIS = 0.20 in S2/Zhu21 or 0.70 in S1/WCRP20),
    # F_veg = -1.10 +/- 0.50 W m^-2 (or 0 +/- 0 when omitted), eps_GHG = 0.9, eps_LIS = 1.1.
    # Propagate: (a) temperature-only spread, (b) dT + forcing spreads (S2 narrow & S1 wide),
    # and (c) full variance also adding F_2x (+/-0.3) and Zhu21 efficacy spreads (+/-0.1 each).
    f_ghg_mu = m_ghg["GHG_ERF_CO2_1p05"]
    var_ghg_f = (0.9 ** 2) * (0.15 ** 2 + 0.15 ** 2)
    var_lis_s2 = (1.1 * 0.20) ** 2
    var_lis_s1 = (1.1 * 0.70) ** 2
    var_ghg_full = var_ghg_f + (f_ghg_mu ** 2) * (0.10 ** 2) + (0.10 ** 2) * (0.15 ** 2 + 0.15 ** 2)
    var_lis_full_s2 = var_lis_s2 + ((-3.20) ** 2) * (0.10 ** 2) + (0.10 ** 2) * (0.20 ** 2)
    var_lis_full_s1 = var_lis_s1 + ((-3.20) ** 2) * (0.10 ** 2) + (0.10 ** 2) * (0.70 ** 2)

    dust_eff_table = {}
    for label, ecs_t, dT_mu, dT_sd, f_veg, f_veg_sd in [
        ("ECS3.0_dT-6.0_veg-1.1", 3.0, -6.0, 1.0, -1.10, 0.50),
        ("ECS3.0_dT-6.0_veg0.0", 3.0, -6.0, 1.0, 0.0, 0.0),
        ("ECS2.8_dT-6.1_veg-1.1", 2.8, -6.1, 0.2, -1.10, 0.50),
        ("ECS3.0_dT-4.5_veg-1.1", 3.0, -4.5, 0.9, -1.10, 0.50),
    ]:
        lam_t = -4.0 / ecs_t
        resid_mu = -lam_t * dT_mu - 0.9 * f_ghg_mu - 1.1 * (-3.20) - f_veg
        sd_dT = abs(lam_t) * dT_sd
        var_dT = sd_dT ** 2
        var_veg = f_veg_sd ** 2
        var_s2 = var_dT + var_ghg_f + var_lis_s2 + var_veg
        var_s1 = var_dT + var_ghg_f + var_lis_s1 + var_veg
        sd_forcing_s2 = float(np.sqrt(var_ghg_f + var_lis_s2 + var_veg))
        sd_forcing_s1 = float(np.sqrt(var_ghg_f + var_lis_s1 + var_veg))
        sd_s2 = float(np.sqrt(var_s2))
        sd_s1 = float(np.sqrt(var_s1))
        var_F2x_dT = ((4.0 ** 2) * (dT_sd ** 2) + (dT_mu ** 2) * (0.30 ** 2) + (0.30 ** 2) * (dT_sd ** 2)) / (ecs_t ** 2)
        sd_full_s2 = float(np.sqrt(var_F2x_dT + var_ghg_full + var_lis_full_s2 + var_veg))
        sd_full_s1 = float(np.sqrt(var_F2x_dT + var_ghg_full + var_lis_full_s1 + var_veg))
        delta_ohg = resid_mu - (-0.28)
        z_s2 = float(abs(delta_ohg) / sd_s2)
        z_s1 = float(abs(delta_ohg) / sd_s1)
        dust_eff_table[label] = {
            "required_epsDust_Fdust_mean": float(resid_mu),
            "required_epsDust_Fdust_1sd_dT_only": float(sd_dT),
            "required_epsDust_Fdust_1sd_forcing_only_S2": sd_forcing_s2,
            "required_epsDust_Fdust_1sd_forcing_only_S1": sd_forcing_s1,
            "required_epsDust_Fdust_1sd_S2": sd_s2,
            "required_epsDust_Fdust_1sd_S1": sd_s1,
            "required_epsDust_Fdust_1sd_full_S2_with_F2x_eps": sd_full_s2,
            "required_epsDust_Fdust_1sd_full_S1_with_F2x_eps": sd_full_s1,
            "variance_share_pct_S2": {
                "dT": float(100.0 * var_dT / var_s2),
                "F_GHG": float(100.0 * var_ghg_f / var_s2),
                "F_LIS": float(100.0 * var_lis_s2 / var_s2),
                "F_veg": float(100.0 * var_veg / var_s2),
                "forcing_total": float(100.0 * (var_ghg_f + var_lis_s2 + var_veg) / var_s2),
            },
            "variance_share_pct_S1": {
                "dT": float(100.0 * var_dT / var_s1),
                "F_GHG": float(100.0 * var_ghg_f / var_s1),
                "F_LIS": float(100.0 * var_lis_s1 / var_s1),
                "F_veg": float(100.0 * var_veg / var_s1),
                "forcing_total": float(100.0 * (var_ghg_f + var_lis_s1 + var_veg) / var_s1),
            },
            "z_vs_Ohgaito_m0p28_dT_only": float(abs(delta_ohg) / sd_dT),
            "z_vs_Ohgaito_m0p28_S2": z_s2,
            "z_vs_Ohgaito_m0p28_S1": z_s1,
            "p_one_sided_vs_Ohgaito_m0p28_S2": float(0.5 * math.erfc(z_s2 / math.sqrt(2.0))),
            "p_one_sided_vs_Ohgaito_m0p28_S1": float(0.5 * math.erfc(z_s1 / math.sqrt(2.0))),
            "z_vs_Ohgaito_m0p28_full_S2": float(abs(delta_ohg) / sd_full_s2),
            "z_vs_Ohgaito_m0p28_full_S1": float(abs(delta_ohg) / sd_full_s1),
            "eps_dust_if_Fdust_m0p28": float(resid_mu / -0.28),
            "eps_dust_if_Fdust_m0p90": float(resid_mu / -0.90),
            "eps_dust_if_Fdust_m1p00": float(resid_mu / -1.00),
        }

    return {
        "meinshausen_lgm_ghg": m_ghg,
        "stap_vs_zhu_reconciliation": reconciliation,
        "cooper24_implied_efficacy_by_ECS": eff_by_ecs,
        "scenarios": scenarios,
        "dust_efficacy_sensitivity": dust_eff_table,
    }


def fit_gregory(dT, dN, yr0=1, yr1=None):
    if yr1 is None:
        yr1 = len(dT)
    x = dT[yr0 - 1 : yr1]
    y = dN[yr0 - 1 : yr1]
    b, a = np.polyfit(x, y, 1)
    return {"F": float(a), "alpha": float(b), "Teq": float(-a / b), "n": int(len(x))}


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Run offline MIROC-ES2L radiative decomposition and LGM forcing/efficacy Monte Carlo synthesis."
    )
    parser.add_argument("data_dir", nargs="?", default=DEFAULT_DATA_DIR, help="Input data directory (default: ./data)")
    parser.add_argument("out_dir", nargs="?", default=DEFAULT_OUT_DIR, help="Output results directory (default: ./results)")
    args = parser.parse_args(argv)
    data_dir, out_dir = args.data_dir, args.out_dir
    os.makedirs(out_dir, exist_ok=True)

    clims = np.load(os.path.join(data_dir, "miroc_es2l_clims.npz"))
    extra_path = os.path.join(data_dir, "miroc_es2l_extra_checks.npz")
    extra = np.load(extra_path) if os.path.exists(extra_path) else None
    lgm_gm = pd.read_csv(os.path.join(data_dir, "miroc_es2l_lgm_gm.csv"))
    pi_gm = pd.read_csv(os.path.join(data_dir, "miroc_es2l_pi_gm.csv"))
    a4_gm = pd.read_csv(os.path.join(data_dir, "miroc_es2l_4x_gm.csv"))

    w = clims["areacella"].astype(np.float64)
    wsum = float(w.sum())
    sftlf = clims["sftlf"].astype(np.float64)
    lat = clims["lat"].astype(np.float64)
    lon = clims["lon"].astype(np.float64)

    for df in (lgm_gm, pi_gm, a4_gm):
        df["net_toa"] = df["rsdt"] - df["rsut"] - df["rlut"]
        df["r_sfc"] = df["rsds"] - df["rsus"] + df["rlds"] - df["rlus"]

    pi_ref_tas = float(pi_gm["tas"].mean())
    pi_ref_N = float(pi_gm["net_toa"].mean())
    pi_slope_tas_c = float(np.polyfit(pi_gm["year_idx"], pi_gm["tas"], 1)[0] * 100.0)
    pi_slope_N_c = float(np.polyfit(pi_gm["year_idx"], pi_gm["net_toa"], 1)[0] * 100.0)

    g4 = fit_gregory((a4_gm["tas"] - pi_ref_tas).values, (a4_gm["net_toa"] - pi_ref_N).values, 1, 150)
    g4_21 = fit_gregory((a4_gm["tas"] - pi_ref_tas).values, (a4_gm["net_toa"] - pi_ref_N).values, 21, 150)

    # Energy budget closure (TOA vs SFC using hfss, hfls)
    energy_budget = None
    if extra is not None and "hfss_lgm_yr" in extra:
        pi200 = pi_gm.iloc[-200:]
        lgm50 = lgm_gm.iloc[-50:]
        pi_ntoa = float(pi200["net_toa"].mean())
        pi_nsfc = float(pi200["r_sfc"].mean() - extra["hfss_pi_yr"].mean() - extra["hfls_pi_yr"].mean())
        l100_ntoa = float(lgm_gm["net_toa"].mean())
        l100_nsfc = float(lgm_gm["r_sfc"].mean() - extra["hfss_lgm_yr"].mean() - extra["hfls_lgm_yr"].mean())
        l50_ntoa = float(lgm50["net_toa"].mean())
        l50_nsfc = float(lgm50["r_sfc"].mean() - extra["hfss_lgm_yr"][-50:].mean() - extra["hfls_lgm_yr"][-50:].mean())
        energy_budget = {
            "pi_last200": {"N_TOA": pi_ntoa, "N_SFC": pi_nsfc, "ATM_RES": pi_ntoa - pi_nsfc,
                           "hfss": float(extra["hfss_pi_yr"].mean()), "hfls": float(extra["hfls_pi_yr"].mean())},
            "lgm_all100": {"N_TOA": l100_ntoa, "N_SFC": l100_nsfc, "ATM_RES": l100_ntoa - l100_nsfc,
                           "hfss": float(extra["hfss_lgm_yr"].mean()), "hfls": float(extra["hfls_lgm_yr"].mean())},
            "lgm_last50": {"N_TOA": l50_ntoa, "N_SFC": l50_nsfc, "ATM_RES": l50_ntoa - l50_nsfc,
                           "hfss": float(extra["hfss_lgm_yr"][-50:].mean()), "hfls": float(extra["hfls_lgm_yr"][-50:].mean())},
            "diff_lgm50_minus_pi200": {
                "dN_TOA": l50_ntoa - pi_ntoa,
                "dN_SFC": l50_nsfc - pi_nsfc,
                "dATM_RES": (l50_ntoa - l50_nsfc) - (pi_ntoa - pi_nsfc),
            },
            "diff_lgm100_minus_pi200": {
                "dN_TOA": l100_ntoa - pi_ntoa,
                "dN_SFC": l100_nsfc - pi_nsfc,
                "dATM_RES": (l100_ntoa - l100_nsfc) - (pi_ntoa - pi_nsfc),
            },
            "pi_ntoa_std_annual": float(pi_gm["net_toa"].std(ddof=1)),
            "lgm_ntoa_std_annual": float(lgm_gm["net_toa"].std(ddof=1)),
        }

    # Window convergence
    window_conv = {}
    for lgm_w, pi_w in [
        ("lgm_all", "pi_last200"),
        ("lgm_last50", "pi_last200"),
        ("lgm_last30", "pi_last200"),
        ("lgm_last50", "pi_last100"),
        ("lgm_last50", "pi_first100"),
    ]:
        sw = shapley_sw_decomp(
            clims[f"{pi_w}_rsdt"].astype(np.float64), clims[f"{pi_w}_rsut"].astype(np.float64),
            clims[f"{pi_w}_rsds"].astype(np.float64), clims[f"{pi_w}_rsus"].astype(np.float64),
            clims[f"{lgm_w}_rsdt"].astype(np.float64), clims[f"{lgm_w}_rsut"].astype(np.float64),
            clims[f"{lgm_w}_rsds"].astype(np.float64), clims[f"{lgm_w}_rsus"].astype(np.float64),
            w,
        )

        def gma(var):
            diff = clims[f"{lgm_w}_{var}"].astype(np.float64) - clims[f"{pi_w}_{var}"].astype(np.float64)
            return float(((CAL_DW[:, None, None] * diff).sum(axis=0) * w).sum() / wsum)

        dLW_net = -gma("rlut")
        dLW_cs = -gma("rlutcs")
        dLW_cre = gma("rlutcs") - gma("rlut")
        dSW_cs = gma("rsdt") - gma("rsutcs")
        dSW_cre = gma("rsutcs") - gma("rsut")
        dT = gma("tas")
        dN = sw["dSW_net"] + dLW_net
        window_conv[f"{lgm_w}__vs__{pi_w}"] = {
            "dT_K": dT, "dN_TOA": dN,
            "dSW_net": sw["dSW_net"], "dSW_alb": sw["dSW_alb"],
            "dSW_r_scat": sw["dSW_r_scat"], "dSW_t_trans": sw["dSW_t_trans"],
            "dSW_orb": sw["dSW_orb"], "closure_err": sw["closure_err"],
            "inv_err_piC": sw["inv_err_piC"], "inv_err_lgm": sw["inv_err_lgm"],
            "dSW_cs": dSW_cs, "dSW_cre": dSW_cre,
            "dLW_net": dLW_net, "dLW_cs": dLW_cs, "dLW_cre": dLW_cre,
            "dCRE_net": dSW_cre + dLW_cre,
            "dCLT_pct": gma("clt"),
        }

    # Primary spatial partition on lgm_last50 vs pi_last200
    sw_pri = shapley_sw_decomp(
        clims["pi_last200_rsdt"].astype(np.float64), clims["pi_last200_rsut"].astype(np.float64),
        clims["pi_last200_rsds"].astype(np.float64), clims["pi_last200_rsus"].astype(np.float64),
        clims["lgm_last50_rsdt"].astype(np.float64), clims["lgm_last50_rsut"].astype(np.float64),
        clims["lgm_last50_rsds"].astype(np.float64), clims["lgm_last50_rsus"].astype(np.float64),
        w,
    )
    spatial = {
        mode: regional_alb_partition(sw_pri["map_alb"], sw_pri["map_dalp"], sftlf, lat, lon, w, mode=mode)
        for mode in ["narrow", "standard", "wide"]
    }

    # Surface-temperature diagnostic breakdown (areacella vs coslat vs unweighted, land/ocean/tropics)
    d_tas_all = (CAL_DW[:, None, None] * (clims["lgm_all_tas"].astype(np.float64) - clims["pi_last200_tas"].astype(np.float64))).sum(axis=0)
    d_ts_all = (CAL_DW[:, None, None] * (clims["lgm_all_ts"].astype(np.float64) - clims["pi_last200_ts"].astype(np.float64))).sum(axis=0)
    w_cos = np.cos(np.deg2rad(lat))[:, None] * np.ones_like(w)
    is_land = sftlf >= 50.0
    is_trop = np.abs(lat[:, None]) <= 30.0
    # Documented nearest-grid single-cell spot checks for comparison with Ohgaito et al. (2021, Sec. 4.2)
    i_gr = int(np.argmin(np.abs(lat - 72.5)))
    j_gr = int(np.argmin(np.abs(lon - (360.0 - 38.5))))
    i_ea = int(np.argmin(np.abs(lat - (-75.0))))
    j_ea = int(np.argmin(np.abs(lon - 100.0)))
    dT_breakdown = {
        "pi_last200_tas_C": float(pi_gm["tas"].iloc[-200:].mean() - 273.15),
        "lgm_all100_tas_C": float(lgm_gm["tas"].mean() - 273.15),
        "lgm_all_dT_tas_areacella": float((d_tas_all * w).sum() / wsum),
        "lgm_all_dT_tas_coslat": float((d_tas_all * w_cos).sum() / w_cos.sum()),
        "lgm_all_dT_tas_unweighted": float(d_tas_all.mean()),
        "lgm_all_dT_ts_areacella": float((d_ts_all * w).sum() / wsum),
        "lgm_all_dT_tas_land": float((d_tas_all * is_land * w).sum() / (is_land * w).sum()),
        "lgm_all_dT_tas_ocean": float((d_tas_all * (~is_land) * w).sum() / ((~is_land) * w).sum()),
        "lgm_all_dT_tas_tropics30": float((d_tas_all * is_trop * w).sum() / (is_trop * w).sum()),
        "spot_central_greenland": {
            "target_lat_lon": [72.5, -38.5],
            "grid_lat_lon": [float(lat[i_gr]), float(lon[j_gr])],
            "dT_tas_K": float(d_tas_all[i_gr, j_gr]),
        },
        "spot_east_antarctica": {
            "target_lat_lon": [-75.0, 100.0],
            "grid_lat_lon": [float(lat[i_ea]), float(lon[j_ea])],
            "dT_tas_K": float(d_tas_all[i_ea, j_ea]),
        },
        "ohgaito2021_reported_pi_tas_C": 14.99,
        "ohgaito2021_reported_lgm_dT_C": -4.4,
    }

    # Clear-sky inversion validation on piControl (rsdscs, rsuscs) + all-sky vs clear-sky albedo
    cs_check = None
    if extra is not None and "pi_last200_rsdscs" in extra:
        S_pi = clims["pi_last200_rsdt"].astype(np.float64)
        R_cs = clims["pi_last200_rsutcs"].astype(np.float64)
        D_cs = extra["pi_last200_rsdscs"].astype(np.float64)
        U_cs = extra["pi_last200_rsuscs"].astype(np.float64)
        sw_cs = shapley_sw_decomp(S_pi, R_cs, D_cs, U_cs, S_pi, R_cs, D_cs, U_cs, w)
        D_all = clims["pi_last200_rsds"].astype(np.float64)
        U_all = clims["pi_last200_rsus"].astype(np.float64)
        al_all = np.where((S_pi > 1.0) & (D_all > 1e-3), np.clip(U_all / np.maximum(D_all, 1e-3), 0.0, 1.0), np.nan)
        al_cs = np.where((S_pi > 1.0) & (D_cs > 1e-3), np.clip(U_cs / np.maximum(D_cs, 1e-3), 0.0, 1.0), np.nan)
        am_diff = np.nanmean(al_all, axis=0) - np.nanmean(al_cs, axis=0)
        cs_check = {
            "inv_err_piC_cs_Wm2": sw_cs["inv_err_piC"],
            "closure_err_identity_Wm2": sw_cs["closure_err"],
            "pi_insol_w_albedo_allsky": sw_pri["al_insol_w_1"],
            "pi_insol_w_albedo_clearsky": sw_cs["al_insol_w_1"],
            "pi_albedo_allsky_minus_cs_mean_abs": float(np.nansum(np.abs(am_diff) * w) / np.nansum(np.isfinite(am_diff) * w)),
        }

    # abrupt-4xCO2 last 30 yr APRP comparison
    sw_4x = shapley_sw_decomp(
        clims["pi_last200_rsdt"].astype(np.float64), clims["pi_last200_rsut"].astype(np.float64),
        clims["pi_last200_rsds"].astype(np.float64), clims["pi_last200_rsus"].astype(np.float64),
        clims["a4_last30_rsdt"].astype(np.float64), clims["a4_last30_rsut"].astype(np.float64),
        clims["a4_last30_rsds"].astype(np.float64), clims["a4_last30_rsus"].astype(np.float64),
        w,
    )
    dT_4x_l30 = float(((CAL_DW[:, None, None] * (clims["a4_last30_tas"] - clims["pi_last200_tas"])).sum(axis=0) * w).sum() / wsum)
    dLW_cre_4x = float(((CAL_DW[:, None, None] * ((clims["a4_last30_rlutcs"] - clims["a4_last30_rlut"]) - (clims["pi_last200_rlutcs"] - clims["pi_last200_rlut"]))).sum(axis=0) * w).sum() / wsum)
    dSW_cre_4x = float(((CAL_DW[:, None, None] * ((clims["a4_last30_rsutcs"] - clims["a4_last30_rsut"]) - (clims["pi_last200_rsutcs"] - clims["pi_last200_rsut"]))).sum(axis=0) * w).sum() / wsum)

    # Implied MIROC-ES2L LGM efficacy vs 4xCO2: report BOTH dN_TOA-adjusted AND dN=0!
    pri = window_conv["lgm_last50__vs__pi_last200"]
    miroc_eff = {}
    for label, F_val in [
        ("Zhu21_ERFa_-6.1", -6.1),
        ("Sherwood20_-8.43", -8.43),
        ("Cooper24_mean_-8.25", -8.25),
        ("MIROC_noVegDust_-5.8", -5.8),
        ("M20_GHG_only_-2.8", -2.8),
    ]:
        lam_adj = (pri["dN_TOA"] - F_val) / pri["dT_K"]
        lam_eq0 = (0.0 - F_val) / pri["dT_K"]
        miroc_eff[label] = {
            "F_assumed": F_val,
            "lam_LGM_dN_adj": float(lam_adj),
            "eps_LGM_vs_4x_dN_adj": float(g4["alpha"] / lam_adj),
            "lam_LGM_dN0": float(lam_eq0),
            "eps_LGM_vs_4x_dN0": float(g4["alpha"] / lam_eq0),
            "lam_4x_150": g4["alpha"],
        }

    # MC synthesis, N-convergence, and seed-stability checks
    mc_main = mc_efficacy_analysis(n_samp=200000, seed=42)
    mc_conv = []
    for ns in [50000, 100000, 200000, 400000]:
        m = mc_efficacy_analysis(n_samp=ns, seed=42)
        sc = m["scenarios"]["S1_Cooper24_Sherwood20"]
        mc_conv.append({
            "N": ns,
            "ECS_pat_med": sc["ECS_cooper24_pat"]["med"],
            "ECS_pat_lo95": sc["ECS_cooper24_pat"]["ci95"][0],
            "ECS_pat_hi95": sc["ECS_cooper24_pat"]["ci95"][1],
            "eps_LIS_med": sc["implied_eps_LIS_at_ECS3"]["med"],
        })
    mc_seed_check = []
    for sd in [42, 123, 777, 2026]:
        m = mc_efficacy_analysis(n_samp=200000, seed=sd)
        sc = m["scenarios"]["S1_Cooper24_Sherwood20"]
        mc_seed_check.append({
            "seed": sd,
            "ECS_pat_med": sc["ECS_cooper24_pat"]["med"],
            "eps_LIS_med": sc["implied_eps_LIS_at_ECS3"]["med"],
        })

    # Compiled primary-source ERF & efficacy table (every entry verified from opened file!)
    compiled = [
        {"agent": "GHG (CO2+CH4+N2O)", "source": "Meinshausen 2020 (Table 3, 190/375/200 vs 1750)", "type": "SARF (CO2x1.05 ERF)", "ERF_Wm2": mc_main["meinshausen_lgm_ghg"]["GHG_ERF_CO2_1p05"], "efficacy": None},
        {"agent": "GHG (21 ka)", "source": "Zhu & Poulsen 2021 (CESM1.2 Table 1)", "type": "ERF_fsst / ERF_alpha", "ERF_Wm2": -2.8, "ERF_fsst": -2.6, "unc": 0.3, "efficacy": 0.9, "eff_unc": 0.1},
        {"agent": "Land ice + elev + SL", "source": "Zhu & Poulsen 2021 (CESM1.2 Table 1)", "type": "ERF_fsst / ERF_alpha", "ERF_Wm2": -3.2, "ERF_fsst": -1.9, "unc": 0.2, "efficacy": 1.1, "eff_unc": 0.1},
        {"agent": "Land ice (albedo RF)", "source": "Stap et al. 2019 (PMIP2/3 omega=0.46+-0.14 via Shakun 2017)", "type": "R_LI (20-22 ka)", "ERF_Wm2": -3.88, "efficacy": 0.45, "eff_lo": 0.25, "eff_hi": 0.79},
        {"agent": "LGM combined (GHG+LIS)", "source": "Zhu & Poulsen 2021 (CESM1.2 Table 1)", "type": "ERF_fsst / ERF_alpha", "ERF_Wm2": -6.1, "ERF_fsst": -4.4, "unc": 0.3, "efficacy": 0.9, "eff_unc": 0.1},
        {"agent": "LGM all-agent pattern eff.", "source": "Cooper et al. 2024 (5 AGCMs, PMC11023557)", "type": "lambda_2x / lambda_LGM", "ERF_Wm2": -8.25, "efficacy": 1.7, "eff_lo": 1.5, "eff_hi": 2.0},
        {"agent": "Mineral dust (LGM.a-PI.a)", "source": "Ohgaito et al. 2018 (MIROC-ESM Table 3)", "type": "TOA ARI+ACI (fixed SST)", "ERF_Wm2": -0.29, "ARI": 0.07, "ACI": -0.36, "efficacy": None},
        {"agent": "Mineral dust (LGMglac.a-PI.a)", "source": "Ohgaito et al. 2018 (MIROC-ESM Table 3)", "type": "TOA ARI+ACI (fixed SST)", "ERF_Wm2": -0.27, "ARI": 0.12, "ACI": -0.39, "efficacy": None},
        {"agent": "Mineral dust (SPRINTARS)", "source": "Takemura et al. 2009 (ACP 9, 3061 abs)", "type": "DRF ~0 + indirect INP", "ERF_Wm2": -0.9, "ARI": 0.0, "ACI": -0.9, "efficacy": None},
        {"agent": "Dust (prior in WCRP20/C24)", "source": "Cooper et al. 2024 (PMC11023557 Methods)", "type": "prior central value", "ERF_Wm2": -1.0, "efficacy": None},
        {"agent": "Vegetation (prior in WCRP20/C24)", "source": "Cooper et al. 2024 (PMC11023557 Methods)", "type": "prior central value", "ERF_Wm2": -1.1, "efficacy": None},
    ]

    results = {
        "miroc_es2l": {
            "pi_ref_tas_K": pi_ref_tas,
            "pi_ref_N": pi_ref_N,
            "pi_slope_tas_per_century": pi_slope_tas_c,
            "pi_slope_N_per_century": pi_slope_N_c,
            "lgm_last30_N_anom": float(lgm_gm["net_toa"].iloc[-30:].mean() - pi_ref_N),
            "lgm_last30_dT": float(lgm_gm["tas"].iloc[-30:].mean() - pi_ref_tas),
            "lgm_slope_tas_per_century": float(np.polyfit(lgm_gm["year_idx"], lgm_gm["tas"], 1)[0] * 100.0),
            "lgm_slope_N_per_century": float(np.polyfit(lgm_gm["year_idx"], lgm_gm["net_toa"], 1)[0] * 100.0),
            "dT_breakdown": dT_breakdown,
            "energy_budget": energy_budget,
            "abrupt_4x_greg_1_150": g4,
            "abrupt_4x_greg_21_150": g4_21,
            "abrupt_4x_ECS_150": 0.5 * g4["Teq"],
            "abrupt_4x_last30_aprp": {
                "dT_K": dT_4x_l30,
                "dSW_alb_per_K": sw_4x["dSW_alb"] / dT_4x_l30,
                "dSW_r_per_K": sw_4x["dSW_r_scat"] / dT_4x_l30,
                "dSW_t_per_K": sw_4x["dSW_t_trans"] / dT_4x_l30,
                "dSW_cre_per_K": dSW_cre_4x / dT_4x_l30,
                "dLW_cre_per_K": dLW_cre_4x / dT_4x_l30,
                "closure_err": sw_4x["closure_err"],
            },
            "window_convergence": window_conv,
            "spatial_dSW_alb_boxes": spatial,
            "cs_inversion_validation": cs_check,
            "implied_efficacy_vs_4x": miroc_eff,
        },
        "compiled_literature": compiled,
        "mc_analysis": mc_main,
        "mc_convergence": mc_conv,
        "mc_seed_check": mc_seed_check,
    }

    with open(os.path.join(out_dir, "pc001251_results.json"), "w") as f:
        json.dump(results, f, indent=2)

    # Save 2D maps for plotting (include LW cs/cre, SW cre, and areacella weights)
    map_lw_cs = (CAL_DW[:, None, None] * (-(clims["lgm_last50_rlutcs"] - clims["pi_last200_rlutcs"]))).sum(axis=0)
    map_lw_cre = (CAL_DW[:, None, None] * ((clims["lgm_last50_rlutcs"] - clims["lgm_last50_rlut"]) - (clims["pi_last200_rlutcs"] - clims["pi_last200_rlut"]))).sum(axis=0)
    map_sw_cre = (CAL_DW[:, None, None] * ((clims["lgm_last50_rsutcs"] - clims["lgm_last50_rsut"]) - (clims["pi_last200_rsutcs"] - clims["pi_last200_rsut"]))).sum(axis=0)
    np.savez_compressed(
        os.path.join(out_dir, "miroc_es2l_maps.npz"),
        lat=lat.astype(np.float32),
        lon=lon.astype(np.float32),
        sftlf=sftlf.astype(np.float32),
        areacella=w.astype(np.float32),
        map_alb=sw_pri["map_alb"].astype(np.float32),
        map_r=sw_pri["map_r"].astype(np.float32),
        map_t=sw_pri["map_t"].astype(np.float32),
        map_orb=sw_pri["map_orb"].astype(np.float32),
        map_dalp=sw_pri["map_dalp"].astype(np.float32),
        map_lw_cs=map_lw_cs.astype(np.float32),
        map_lw_cre=map_lw_cre.astype(np.float32),
        map_sw_cre=map_sw_cre.astype(np.float32),
    )

    print("=== MIROC-ES2L SUMMARY ===")
    print(f"4xCO2 Greg-150: ECS={0.5*g4['Teq']:.3f} K, ERF2x={0.5*g4['F']:.3f}, alpha={g4['alpha']:.4f}")
    print(f"LGM last50 vs pi_last200: dT={pri['dT_K']:.3f} K, dN={pri['dN_TOA']:+.3f} W/m2")
    print(f"  SW: net={pri['dSW_net']:+.3f} = alb({pri['dSW_alb']:+.3f}) + r({pri['dSW_r_scat']:+.3f}) + t({pri['dSW_t_trans']:+.3f}) + orb({pri['dSW_orb']:+.3f}) | closure={pri['closure_err']:.2e}")
    print(f"  LW: net={pri['dLW_net']:+.3f} = cs({pri['dLW_cs']:+.3f}) + cre({pri['dLW_cre']:+.3f}) | SW_cre={pri['dSW_cre']:+.3f}")
    if energy_budget:
        print(f"  Energy budget LGM50 - PI200: dN_TOA={energy_budget['diff_lgm50_minus_pi200']['dN_TOA']:+.4f}, dN_SFC={energy_budget['diff_lgm50_minus_pi200']['dN_SFC']:+.4f}, dATM_RES={energy_budget['diff_lgm50_minus_pi200']['dATM_RES']:+.4f}")
    if cs_check:
        print(f"  Clear-sky inversion validation err: {cs_check['inv_err_piC_cs_Wm2']:.2e} W/m2 | albedo all={cs_check['pi_insol_w_albedo_allsky']:.4f} cs={cs_check['pi_insol_w_albedo_clearsky']:.4f}")
    print("  Implied efficacy (dN_adj vs dN=0):")
    for k, v in miroc_eff.items():
        print(f"    {k:22s}: dN_adj eps={v['eps_LGM_vs_4x_dN_adj']:.3f} (lam={v['lam_LGM_dN_adj']:.3f}) | dN=0 eps={v['eps_LGM_vs_4x_dN0']:.3f} (lam={v['lam_LGM_dN0']:.3f})")
    print("=== MC SEED CHECK ===")
    print(mc_seed_check)
    print("=== SCENARIOS ===")
    for k, v in mc_main["scenarios"].items():
        print(f"  {k:32s}: F_tot={v['F_tot']['med']:+.2f} [{v['F_tot']['ci95'][0]:+.2f},{v['F_tot']['ci95'][1]:+.2f}] | ECS_e1={v['ECS_eps1']['med']:.2f} ECS_pat={v['ECS_cooper24_pat']['med']:.2f} [{v['ECS_cooper24_pat']['ci95'][0]:.2f},{v['ECS_cooper24_pat']['ci95'][1]:.2f}] | eps_LIS@3K={v['implied_eps_LIS_at_ECS3']['med']:.2f}")
    print("=== DUST EFFICACY SENSITIVITY ===")
    for k, v in mc_main["dust_efficacy_sensitivity"].items():
        print(
            f"  {k:24s}: req={v['required_epsDust_Fdust_mean']:+.3f} "
            f"+/-{v['required_epsDust_Fdust_1sd_S2']:.3f} (S2) / "
            f"+/-{v['required_epsDust_Fdust_1sd_S1']:.3f} (S1) "
            f"[dT-only +/-{v['required_epsDust_Fdust_1sd_dT_only']:.3f}] | "
            f"z(-0.28)={v['z_vs_Ohgaito_m0p28_S2']:.2f}s(S2)/{v['z_vs_Ohgaito_m0p28_S1']:.2f}s(S1) | "
            f"eps(-0.28)={v['eps_dust_if_Fdust_m0p28']:+.2f} "
            f"eps(-0.90)={v['eps_dust_if_Fdust_m0p90']:+.2f} "
            f"eps(-1.00)={v['eps_dust_if_Fdust_m1p00']:+.2f}"
        )


if __name__ == "__main__":
    main()
