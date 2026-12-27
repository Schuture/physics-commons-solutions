#!/usr/bin/env python3
"""
Reproducible review-revision analysis suite for PC-001250.

Imports run_aerosol_nz.py and run_sensitivities.py without modifying them,
using the exact same N=200,000, dt=0.5 yr, seed=20261225 ensemble and C2
Bayesian importance weights, and writes review_outputs.json covering:

  1. Full threshold decomposition (Review Point 2):
     - Already above 1.5 / 2.0 C at t0 (e.g., modelled 2025 state)
     - Single-year maximum over 50 yr (2026-2075) and over 20 yr (2026-2045)
     - First 20-year mean (2026-2045 mean) and peak 20-year running mean (over 50 yr)
     - Exact 2x2 decomposition: total exceedance = (already above & stays above)
       + (newly crossing after t0), plus share already above that cools below
     - Still-rising curve diagnostics (yr-20 vs yr-50 slopes, yr-20 vs yr-50
       exceedance) for P1-P3 and all other pathways
     - Computed across all 13 primary pathways (+ P8 matched contrails),
       all 10 hold-2025-natural-forcing pathways, full 2015-2024 climate-mean
       aerosol mask sensitivity, and all constraint modes (C1-C4, PIN_*).

  2. Quantitative comparison & mechanism decomposition vs Sherwood et al. (2022)
     and Dvorak et al. (2022) (Review Point 1):
     - Anthropogenic-only historical+future counterfactual (sol=0, vol=0) using
       the same C2 weights, isolating the 2025 natural-forcing boost on T_2025,
       already-above-1.5 share, and post-cessation peak/20-yr-mean probabilities
     - Continuous 2019-2025 abrupt cessation curve (+ delayed 2029/2030
       constant-2025 stops) in our C2 ensemble (IGCC natural & anthro-only)
     - Split of 2025 O3 forcing (CH4-linked vs precursor-linked) and an
       instantaneous-total-O3-zeroing test (matching Sherwood 2022's O3 treatment)
     - Dvorak-like broader observational constraint diagnostic, Sherwood-like
       weaker/wider aerosol-ERF diagnostic, and explicit IGCC-2025 SST
       pattern-effect sensitivity (broadened deep-ocean efficacy eps and wide
       gamma/C_deep inside C1 and C2) to isolate why our spread and 2.0 C tail
       are narrower while our 2025 1.5 C single-year peak probability is higher.

  3. Additional robustness checks (centered-on-peak 20-year running means
     spanning 2007-2075, AR(1)-correlated internal variability phi=0..0.7 on
     both single-year peaks and 20-year means, and P3 yr 1-95 drift).

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 -u run_review_analyses.py
"""
import json
import os
import sys
import time
import numpy as np
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_aerosol_nz as rz
import run_sensitivities as rs

DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "review_outputs.json")


def decompose_threshold(T_base, metric, w, thr):
    """Exact 2x2 weighted decomposition of threshold crossing."""
    already = T_base > thr
    above = metric > thr
    p_already = float(np.sum(w[already]))
    p_total = float(np.sum(w[above]))
    p_stay = float(np.sum(w[already & above]))
    p_newly = float(np.sum(w[(~already) & above]))
    p_cool_below = float(np.sum(w[already & (~above)]))
    p_newly_cond = float(p_newly / max(1.0 - p_already, 1e-15))
    return {
        "P_total": p_total,
        "P_already_at_t0": p_already,
        "P_already_and_above": p_stay,
        "P_newly_crossing": p_newly,
        "P_already_but_below": p_cool_below,
        "P_newly_given_below_at_t0": p_newly_cond,
    }


def summarize_thresholds_extended(T_base, T_abs, w, start_yr):
    """Compute single-year peaks (20-yr and 50-yr), 20-yr mean (first 20 yr),
    peak 20-yr running mean (over 50 yr), already-above vs newly-crossing
    shares, and rising-curve / overshoot-duration diagnostics."""
    dT = T_abs - T_base[:, None]
    win50 = min(50, T_abs.shape[1])
    win20 = min(20, T_abs.shape[1])

    T_pk50 = np.max(T_abs[:, :win50], axis=1)
    dT_pk50 = np.max(dT[:, :win50], axis=1)
    t_pk50 = (np.argmax(dT[:, :win50], axis=1) + 1).astype(float)

    T_pk20 = np.max(T_abs[:, :win20], axis=1)
    dT_pk20 = np.max(dT[:, :win20], axis=1)
    t_pk20 = (np.argmax(dT[:, :win20], axis=1) + 1).astype(float)

    T_m20 = np.mean(T_abs[:, :win20], axis=1)
    dT_m20 = np.mean(dT[:, :win20], axis=1)

    # Peak 20-year running mean across windows within the first 50 years (yr 1..20 through yr 31..50)
    cs = np.concatenate([np.zeros((T_abs.shape[0], 1)), np.cumsum(T_abs[:, :win50], axis=1)], axis=1)
    rm20 = (cs[:, 20:] - cs[:, :-20]) / 20.0  # shape (N, win50 - 19)
    T_rm20_pk50 = np.max(rm20, axis=1)
    dT_rm20_pk50 = T_rm20_pk50 - T_base
    rm20_end_yr = (np.argmax(rm20, axis=1) + 20).astype(float)
    del cs, rm20

    # Rising-curve and overshoot diagnostics
    slope_20_50 = (T_abs[:, win50 - 1] - T_abs[:, win20 - 1]) / ((win50 - win20) / 10.0) if win50 > win20 else np.zeros_like(T_base)
    still_rising_20 = float(np.sum(w[T_abs[:, win20 - 1] > T_abs[:, win20 - 2]]))
    still_rising_50 = float(np.sum(w[T_abs[:, win50 - 1] > T_abs[:, win50 - 2]]))
    overshoot_gt_base = np.sum(dT[:, :win50] > 0.0, axis=1).astype(float)
    overshoot_gt_1p5 = np.sum(T_abs[:, :win50] > 1.5, axis=1).astype(float)

    out = {
        "start_yr": int(start_yr),
        "first_20y_window": f"{start_yr + 1}-{start_yr + win20}",
        "first_50y_window": f"{start_yr + 1}-{start_yr + win50}",
        "T_base": rz.w_quantiles(T_base, w),
        "P_already_gt1p5": float(np.sum(w[T_base > 1.5])),
        "P_already_gt2p0": float(np.sum(w[T_base > 2.0])),
        "T_pk20": rz.w_quantiles(T_pk20, w),
        "dT_pk20": rz.w_quantiles(dT_pk20, w),
        "t_pk20": rz.w_quantiles(t_pk20, w),
        "T_pk50": rz.w_quantiles(T_pk50, w),
        "dT_pk50": rz.w_quantiles(dT_pk50, w),
        "t_pk50": rz.w_quantiles(t_pk50, w),
        "T_m20": rz.w_quantiles(T_m20, w),
        "dT_m20": rz.w_quantiles(dT_m20, w),
        "T_rm20_pk50": rz.w_quantiles(T_rm20_pk50, w),
        "dT_rm20_pk50": rz.w_quantiles(dT_rm20_pk50, w),
        "rm20_pk50_end_offset_yr": rz.w_quantiles(rm20_end_yr, w),
        "dT_10": rz.w_quantiles(dT[:, 9], w),
        "dT_20": rz.w_quantiles(dT[:, win20 - 1], w),
        "dT_50": rz.w_quantiles(dT[:, win50 - 1], w),
        "T_abs_20": rz.w_quantiles(T_abs[:, win20 - 1], w),
        "T_abs_50": rz.w_quantiles(T_abs[:, win50 - 1], w),
        "slope_yr20_to_50_K_per_dec": rz.w_quantiles(slope_20_50, w),
        "P_still_rising_at_yr20": still_rising_20,
        "P_still_rising_at_yr50": still_rising_50,
        "overshoot_yrs_above_base_in_50y": rz.w_quantiles(overshoot_gt_base, w),
        "overshoot_yrs_above_1p5_in_50y": rz.w_quantiles(overshoot_gt_1p5, w),
        "gt1p5": {
            "pk50": decompose_threshold(T_base, T_pk50, w, 1.5),
            "pk20": decompose_threshold(T_base, T_pk20, w, 1.5),
            "m20": decompose_threshold(T_base, T_m20, w, 1.5),
            "rm20_pk50": decompose_threshold(T_base, T_rm20_pk50, w, 1.5),
        },
        "gt2p0": {
            "pk50": decompose_threshold(T_base, T_pk50, w, 2.0),
            "pk20": decompose_threshold(T_base, T_pk20, w, 2.0),
            "m20": decompose_threshold(T_base, T_m20, w, 2.0),
            "rm20_pk50": decompose_threshold(T_base, T_rm20_pk50, w, 2.0),
        },
        "pure_dT_above_1p37": {
            "P_dT_pk50_gt0p13": float(np.sum(w[dT_pk50 > 0.13])),
            "P_dT_pk20_gt0p13": float(np.sum(w[dT_pk20 > 0.13])),
            "P_dT_m20_gt0p13": float(np.sum(w[dT_m20 > 0.13])),
            "P_dT_rm20_pk50_gt0p13": float(np.sum(w[dT_rm20_pk50 > 0.13])),
            "P_dT_pk50_gt0p63": float(np.sum(w[dT_pk50 > 0.63])),
            "P_dT_pk20_gt0p63": float(np.sum(w[dT_pk20 > 0.63])),
            "P_dT_m20_gt0p63": float(np.sum(w[dT_m20 > 0.63])),
            "P_dT_rm20_pk50_gt0p63": float(np.sum(w[dT_rm20_pk50 > 0.63])),
        },
    }
    return out


def simulate_stop_at_year(years, base_em, inp, prior, stop_yr=2020,
                          anthro_only=False, hold_stop_nat=False,
                          instant_all_o3=False, substeps=2):
    """
    Simulate historical 1750..stop_yr (exact IGCC 2025 ERF history, or with
    solar=volcanic=0 when anthro_only=True) followed by abrupt zero-all
    anthropogenic emissions from stop_yr+1 onward.

    Uses the exact same equations, constants, and handoff calibration as
    run_aerosol_nz.simulate_ensemble().
    """
    N = len(prior["lam"])
    n_yr = len(years)
    i_stop = int(np.where(years == stop_yr)[0][0])
    i25 = int(np.where(years == 2025)[0][0])
    dt = 1.0 / substeps

    # Build emissions: historical through stop_yr, then zero-all anthropogenic
    em = {k: v.copy() for k, v in base_em.items()}
    for k in ["CO2 FFI", "CO2 AFOLU", "CH4", "N2O"]:
        em[k][i_stop + 1:] = 0.0
    for k in ["Sulfur", "BC", "OC", "NH3", "NOx", "CO", "VOC"]:
        em[k][i_stop + 1:] = base_em[k][0]
    n_fut = n_yr - (i_stop + 1)
    hal_scale = np.ones(n_yr)
    hal_scale[i_stop + 1:] = np.exp(-np.arange(1, n_fut + 1) / 50.0)
    con_scale = np.ones(n_yr)
    con_scale[i_stop + 1:] = 0.0

    eb = inp["erf_best"]
    def h_pad(key, fut_val=0.0):
        arr = np.full(n_yr, fut_val, dtype=float)
        arr[:276] = eb[key]
        return arr

    erf_co2_igcc = h_pad("CO2")
    erf_ch4_igcc = h_pad("CH4")
    erf_n2o_igcc = h_pad("N2O")
    erf_hal_igcc = h_pad("halogen", fut_val=eb["halogen"][i_stop])
    erf_o3_igcc = h_pad("O3", fut_val=eb["O3"][i_stop])
    erf_lu_igcc = h_pad("land_use", fut_val=eb["land_use"][i_stop])
    erf_con_igcc = h_pad("contrails", fut_val=eb["contrails"][i_stop])
    erf_lap_igcc = h_pad("BC_on_snow", fut_val=eb["BC_on_snow"][i_stop])
    erf_h2o_igcc = h_pad("H2O_stratospheric", fut_val=eb["H2O_stratospheric"][i_stop])
    erf_ari_igcc = h_pad("aerosol-radiation_interactions")
    erf_aci_igcc = h_pad("aerosol-cloud_interactions")

    if anthro_only:
        erf_sol = np.zeros(n_yr, dtype=float)
        erf_vol = np.zeros(n_yr, dtype=float)
    else:
        sol_fut = float(eb["solar"][i_stop]) if hold_stop_nat else 0.01
        vol_fut = float(eb["volcanic"][i_stop]) if hold_stop_nat else 0.0
        erf_sol = h_pad("solar")
        erf_vol = h_pad("volcanic")
        erf_sol[i_stop + 1:] = sol_fut
        erf_vol[i_stop + 1:] = vol_fut

    dE = {k: em[k] - em[k][0] for k in rz.SLCF_KEYS}
    ari_raw = sum(rz.ARI_EFF[k] * dE[k] for k in ("Sulfur", "BC", "OC", "NH3", "NOx", "VOC"))
    o3_prec_raw = sum(rz.O3_EFF[k] * dE[k] for k in ("NOx", "VOC", "CO"))

    # Keep exact same member normalization to 2025 as run_aerosol_nz.py!
    ari_norm_scale = prior["erf_ari_25"] / erf_ari_igcc[i25]
    aci_norm_scale = prior["erf_aci_25"] / erf_aci_igcc[i25]

    p11, p12, p21, p22, q1, q2 = rz.build_ebm2_transitions(
        prior["lam"], prior["gam"], prior["C_ml"], prior["C_deep"], prior["eps"], dt=dt
    )
    t1 = np.zeros(N, dtype=float)
    t2 = np.zeros(N, dtype=float)
    co2_boxes = np.zeros((N, 4), dtype=float)
    co2_cum = np.zeros(N, dtype=float)
    ch4_air = np.zeros(N, dtype=float)
    n2o_air = np.zeros(N, dtype=float)

    T_1850_1900 = np.zeros(N, dtype=float)
    T_1861_1880 = np.zeros(N, dtype=float)
    F_1850_1900 = np.zeros(N, dtype=float)
    Q_1850_1900 = np.zeros(N, dtype=float)
    T_2006_2019 = np.zeros(N, dtype=float)
    T_2006_2018 = np.zeros(N, dtype=float)
    F_2006_2019 = np.zeros(N, dtype=float)
    Q_2006_2019 = np.zeros(N, dtype=float)
    C_2006_2018 = np.zeros(N, dtype=float)
    T_stop = np.zeros(N, dtype=float)
    T_fut = np.zeros((N, n_fut), dtype=float)
    aer_stop = np.zeros(N, dtype=float)
    o3_total_stop = np.zeros(N, dtype=float)
    o3_ch4_stop = np.zeros(N, dtype=float)
    o3_prec_stop = np.zeros(N, dtype=float)

    co2_scale = ch4_scale = n2o_scale = o3_prec_scale = h2o_scale = None
    o3_prec_ref = float(o3_prec_raw[i_stop])

    for k in range(n_yr):
        yr = years[k]
        e_co2 = em["CO2 FFI"][k] + em["CO2 AFOLU"][k]
        e_ch4 = em["CH4"][k]
        e_n2o = em["N2O"][k]
        dN_yr = np.zeros(N, dtype=float)
        F_yr = np.zeros(N, dtype=float)

        for s in range(substeps):
            G_air = np.sum(co2_boxes, axis=1)
            alpha_c = rz.build_co2_alpha_approx(
                co2_cum, G_air, t1, r0=prior["iirf_r0"], ru=prior["iirf_ru"], rT=prior["iirf_rT"]
            )
            tau_eff = alpha_c[:, None] * rz.CO2_TAU[None, :]
            dec_c = np.exp(-dt / tau_eff)
            co2_boxes = co2_boxes * dec_c + rz.CO2_A[None, :] * tau_eff * (1.0 - dec_c) * e_co2
            co2_cum += e_co2 * dt

            C_ch4_now = np.maximum(rz.CH4_C0 + ch4_air, 100.0)
            log_alpha_m = (
                np.maximum(np.log(np.maximum(1.0 + (C_ch4_now - rz.CH4_C0) * rz.CH4_S_CH4, 0.01)), np.log(0.01))
                + max(np.log(max(1.0 + dE["NOx"][k] * rz.CH4_S_NOX, 0.01)), np.log(0.01))
                + max(np.log(max(1.0 + dE["VOC"][k] * rz.CH4_S_VOC, 0.01)), np.log(0.01))
                + np.log(np.maximum(1.0 + t1 * prior["ch4_sT"], 0.01))
            )
            tau_m = rz.CH4_TAU0 * np.exp(log_alpha_m)
            dec_m = np.exp(-dt / tau_m)
            ch4_air = ch4_air * dec_m + e_ch4 * rz.CH4_PPB_PER_MT * tau_m * (1.0 - dec_m)

            dec_n = np.exp(-dt / rz.N2O_TAU0)
            n2o_air = n2o_air * dec_n + e_n2o * rz.N2O_PPB_PER_MT * rz.N2O_TAU0 * (1.0 - dec_n)

            C_co2 = np.maximum(rz.CO2_C0 + np.sum(co2_boxes, axis=1) * rz.CO2_PPM_PER_GTCO2_FAIR, 180.0)
            C_ch4 = np.maximum(rz.CH4_C0 + ch4_air, 100.0)
            C_n2o = np.maximum(rz.N2O_C0 + n2o_air, 150.0)

            if k <= i_stop:
                F_co2 = erf_co2_igcc[k] * prior["fs_co2"]
                F_ch4 = erf_ch4_igcc[k] * prior["fs_ch4"]
                F_n2o = erf_n2o_igcc[k] * prior["fs_n2o"]
                F_aer = erf_ari_igcc[k] * ari_norm_scale + erf_aci_igcc[k] * aci_norm_scale
                F_o3 = erf_o3_igcc[k] * prior["fs_o3"]
                F_h2o = erf_h2o_igcc[k] * prior["fs_ch4"]
                F_hal = erf_hal_igcc[k] * prior["fs_other"]
                F_lu = erf_lu_igcc[k] * prior["fs_other"]
                F_con = erf_con_igcc[k] * prior["fs_other"]
                F_lap = erf_lap_igcc[k] * prior["fs_other"]
                F_tot = F_co2 + F_ch4 + F_n2o + F_aer + F_o3 + F_h2o + F_hal + F_lu + F_con + F_lap + erf_sol[k] + erf_vol[k]
                if k == i_stop and s == substeps - 1:
                    co2_scale = F_co2 / np.maximum(rz.erf_co2_m2020(C_co2, rz.CO2_CREF, C_n2o), 0.5)
                    ch4_scale = F_ch4 / np.maximum(rz.erf_ch4_m2020(C_ch4, rz.CH4_CREF, C_n2o), 0.1)
                    n2o_scale = F_n2o / np.maximum(rz.erf_n2o_m2020(C_n2o, rz.N2O_CREF, C_co2, C_ch4), 0.05)
                    o3_ch4_stop = rz.CH4_O3_RE * (C_ch4 - rz.CH4_C0) * prior["fs_o3"]
                    o3_prec_stop = np.maximum(F_o3 - o3_ch4_stop, 0.0)
                    o3_prec_scale = o3_prec_stop / max(o3_prec_ref, 1e-6)
                    o3_total_stop = F_o3.copy()
                    h2o_scale = F_h2o / np.maximum(rz.CH4_H2O_RE * (C_ch4 - rz.CH4_C0), 1e-6)
                    aer_stop = F_aer.copy()
            else:
                F_co2 = rz.erf_co2_m2020(C_co2, rz.CO2_CREF, C_n2o) * co2_scale
                F_ch4 = rz.erf_ch4_m2020(C_ch4, rz.CH4_CREF, C_n2o) * ch4_scale
                F_n2o = rz.erf_n2o_m2020(C_n2o, rz.N2O_CREF, C_co2, C_ch4) * n2o_scale
                F_aer = 0.0  # all SLCF emissions back at 1750 -> zero anthropogenic aerosol ERF
                if instant_all_o3:
                    F_o3 = 0.0
                else:
                    F_o3 = rz.CH4_O3_RE * (C_ch4 - rz.CH4_C0) * prior["fs_o3"] + o3_prec_raw[k] * o3_prec_scale
                F_h2o = rz.CH4_H2O_RE * (C_ch4 - rz.CH4_C0) * h2o_scale
                F_hal = erf_hal_igcc[i_stop] * hal_scale[k] * prior["fs_other"]
                F_lu = erf_lu_igcc[i_stop] * prior["fs_other"]
                F_con = erf_con_igcc[i_stop] * con_scale[k] * prior["fs_other"]
                F_lap = 0.0
                F_tot = F_co2 + F_ch4 + F_n2o + F_aer + F_o3 + F_h2o + F_hal + F_lu + F_con + F_lap + erf_sol[k] + erf_vol[k]

            nt1 = p11 * t1 + p12 * t2 + q1 * F_tot
            nt2 = p21 * t1 + p22 * t2 + q2 * F_tot
            dN_yr += (prior["C_ml"] * (nt1 - t1) + prior["C_deep"] * (nt2 - t2))
            F_yr += F_tot / substeps
            t1, t2 = nt1, nt2

        if 1850 <= yr <= 1900:
            T_1850_1900 += t1 / 51.0
            F_1850_1900 += F_yr / 51.0
            Q_1850_1900 += dN_yr / 51.0
        if 1861 <= yr <= 1880:
            T_1861_1880 += t1 / 20.0
        if 2006 <= yr <= 2019:
            T_2006_2019 += t1 / 14.0
            F_2006_2019 += F_yr / 14.0
            Q_2006_2019 += dN_yr / 14.0  # W m^-2 (annual energy change / 1 yr)
        if 2006 <= yr <= 2018:
            T_2006_2018 += t1 / 13.0
            C_2006_2018 += C_co2 / 13.0
        if yr == stop_yr:
            T_stop = t1.copy()
        if k > i_stop:
            T_fut[:, k - (i_stop + 1)] = t1

    return {
        "stop_yr": int(stop_yr),
        "T_base": T_stop - T_1850_1900,
        "T_fut_rel": T_fut - T_1850_1900[:, None],
        "T_2006_2019": T_2006_2019 - T_1850_1900,
        "T_2006_2018_rel_1861_1880": T_2006_2018 - T_1861_1880,
        "F_2006_2019": F_2006_2019 - F_1850_1900,
        "Q_2006_2019": Q_2006_2019 - Q_1850_1900,
        "C_2006_2018": C_2006_2018,
        "aer_stop": aer_stop,
        "o3_total_stop": o3_total_stop,
        "o3_ch4_stop": o3_ch4_stop,
        "o3_prec_stop": o3_prec_stop,
    }


def main():
    t0 = time.time()
    inp = json.load(open(os.path.join(DATA_DIR, "igcc2025_fair_inputs.json")))
    cmip_fits = inp["cmip6_2layer_fits"]
    N = 200_000
    years, base_em = rz.build_emissions_arrays(inp, end_yr=2120)
    prior = rz.sample_prior(N, cmip_fits, seed=20261225)
    eb = inp["erf_best"]
    sol_25 = float(eb["solar"][-1])
    vol_25 = float(eb["volcanic"][-1])

    # =========================================================================
    # PART 1: Build primary C2 state & compute extended threshold metrics
    # =========================================================================
    print("=== PART 1: EXTENDED THRESHOLD DECOMPOSITION (N=200,000, dt=0.5 yr) ===")
    em_p0, hal_p0, lu_p0, con_p0 = rz.make_pathway_emissions(years, base_em, inp, "P0_zero_all")
    res_p0 = rz.simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, substeps=2, save_hist=True)
    hc = res_p0["hist_cache"]
    T_hist_06_25 = res_p0["T_hist"][:, (2006 - 1750):276].copy()
    del res_p0["T_hist"]

    weights_map = {}
    for cm in ["C1_GMST_OHC_only", "C2_IGCC2025_full", "C3_IGCC2025_plus_AR6_ECSTCR",
               "C4_narrow50_aer", "PIN_-0.50", "PIN_-0.96", "PIN_-1.45"]:
        weights_map[cm] = rz.compute_weights(res_p0, prior, mode=cm)
    w_c2, ess_c2 = weights_map["C2_IGCC2025_full"]
    print(f"Primary C2 ESS = {ess_c2:.2f}, P(T_2025 > 1.5) = {100*np.sum(w_c2[res_p0['T_2025'] > 1.5]):.2f}%, "
          f"P(T_2025 > 2.0) = {100*np.sum(w_c2[res_p0['T_2025'] > 2.0]):.4f}%")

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
    ext_primary = {}
    ext_hold_nat = {}
    p0_hold_res = None
    p3_drop_res = None
    p3_hold_res = None

    for pname in pathway_names:
        em_p, hal_p, lu_p, con_p = rz.make_pathway_emissions(years, base_em, inp, pname)
        if pname == "P0_zero_all":
            res_p = res_p0
        else:
            res_p = rz.simulate_ensemble(years, em_p, hal_p, lu_p, con_p, inp, prior, substeps=2, hist_cache=hc)

        sy = 2025
        if pname.startswith("P8_"):
            ctot = em_p["CO2 FFI"] + em_p["CO2 AFOLU"]
            sy = int(years[np.where((years >= 2026) & (ctot <= 0.0))[0][0]])
        elif pname.startswith("P9_"):
            ctot = em_p["CO2 FFI"] + em_p["CO2 AFOLU"]
            sy = int(years[np.where((years >= 2026) & (ctot <= 0.0))[0][0]])

        if sy == 2025:
            T_b = res_p["T_2025"]
            T_a = res_p["T_fut_rel"]
        else:
            i0 = sy - 2026
            T_b = res_p["T_fut_rel"][:, i0]
            T_a = res_p["T_fut_rel"][:, i0 + 1:]

        ext_primary[pname] = summarize_thresholds_extended(T_b, T_a, w_c2, start_yr=sy)

        # Also run matched contrails for P8_ssp1vl_frozen_aer
        if pname == "P8_ssp1vl_frozen_aer":
            _, _, _, con_p8 = rz.make_pathway_emissions(years, base_em, inp, "P8_ssp1vl")
            res_p8m = rs.run_post2025_coupled(years, em_p, hal_p, lu_p, con_p8, inp, prior, hc, sol_fut=0.01, vol_fut=0.0)
            i0 = sy - 2026
            ext_primary["P8_ssp1vl_frozen_aer_matched_con"] = summarize_thresholds_extended(
                res_p8m["T_fut_rel"][:, i0], res_p8m["T_fut_rel"][:, i0 + 1:], w_c2, start_yr=sy
            )
            del res_p8m

        # Hold-2025-natural-forcing for P0..P7b
        if sy == 2025:
            res_h = rs.run_post2025_coupled(years, em_p, hal_p, lu_p, con_p, inp, prior, hc, sol_fut=sol_25, vol_fut=vol_25)
            ext_hold_nat[pname] = summarize_thresholds_extended(res_h["T_2025"], res_h["T_fut_rel"], w_c2, start_yr=2025)
            if pname == "P0_zero_all":
                p0_hold_res = res_h
            elif pname == "P3_nz_co2_zero_all_aer":
                p3_hold_res = res_h
            else:
                del res_h

        if pname == "P3_nz_co2_zero_all_aer":
            p3_drop_res = res_p
        elif pname != "P0_zero_all":
            del res_p

    # Constraint modes for P0 (both primary drop and hold-nat)
    ext_p0_by_constraint_drop = {}
    ext_p0_by_constraint_hold = {}
    for cm, (w_cm, ess_cm) in weights_map.items():
        ext_p0_by_constraint_drop[cm] = summarize_thresholds_extended(res_p0["T_2025"], res_p0["T_fut_rel"], w_cm, start_yr=2025)
        ext_p0_by_constraint_drop[cm]["ESS"] = ess_cm
        ext_p0_by_constraint_hold[cm] = summarize_thresholds_extended(p0_hold_res["T_2025"], p0_hold_res["T_fut_rel"], w_cm, start_yr=2025)
        ext_p0_by_constraint_hold[cm]["ESS"] = ess_cm

    # =========================================================================
    # PART 1b: Centered-on-peak 20-yr running means, AR(1) IV, & P3 yr 1-95 drift
    # =========================================================================
    centered_20y_P0 = {}
    for lbl, T_f50 in [("P0_drop", res_p0["T_fut_rel"][:, :50]), ("P0_hold", p0_hold_res["T_fut_rel"][:, :50])]:
        T_70 = np.concatenate([T_hist_06_25, T_f50], axis=1)
        cs = np.concatenate([np.zeros((N, 1)), np.cumsum(T_70, axis=1)], axis=1)
        rm20 = (cs[:, 20:] - cs[:, :-20]) / 20.0
        rm20_max_all = np.max(rm20[:, 1:], axis=1)
        best_end = (np.argmax(rm20[:, 1:], axis=1) + 2026).astype(float)
        win_dict = {}
        for s_yr in [2016, 2019, 2020, 2021, 2023, 2025, 2026]:
            j = s_yr - 2006
            win_dict[f"{s_yr}-{s_yr + 19}"] = {
                "T_mean": rz.w_quantiles(rm20[:, j], w_c2),
                "gt1p5": decompose_threshold(res_p0["T_2025"], rm20[:, j], w_c2, 1.5),
                "gt2p0": decompose_threshold(res_p0["T_2025"], rm20[:, j], w_c2, 2.0),
            }
        win_dict["max_20y_ending_2026_2075"] = {
            "T_mean": rz.w_quantiles(rm20_max_all, w_c2),
            "end_yr": rz.w_quantiles(best_end, w_c2),
            "gt1p5": decompose_threshold(res_p0["T_2025"], rm20_max_all, w_c2, 1.5),
            "gt2p0": decompose_threshold(res_p0["T_2025"], rm20_max_all, w_c2, 2.0),
        }
        centered_20y_P0[lbl] = win_dict
        del T_70, cs, rm20

    # AR(1) correlated internal variability check (sigma=0.10 K, phi in {0.0, 0.5, 0.6, 0.7})
    rng_iv = np.random.default_rng(20261227)
    M_res, K_iv = 25_000, 8
    cw = np.cumsum(w_c2)
    idx_res = np.clip(np.searchsorted(cw, (np.arange(M_res) + rng_iv.uniform()) / M_res), 0, N - 1)
    ar1_iv = {}
    for lbl, T_f30 in [
        ("P0_drop", res_p0["T_fut_rel"][idx_res, :30]),
        ("P0_hold", p0_hold_res["T_fut_rel"][idx_res, :30]),
        ("P3_drop", p3_drop_res["T_fut_rel"][idx_res, :30]),
        ("P3_hold", p3_hold_res["T_fut_rel"][idx_res, :30]),
    ]:
        ar1_iv[lbl] = {}
        for phi in [0.0, 0.5, 0.6, 0.7]:
            sig = 0.10
            z = rng_iv.standard_normal((M_res, K_iv, 30))
            eps = np.empty_like(z)
            eps[:, :, 0] = sig * z[:, :, 0]
            sc = sig * np.sqrt(1.0 - phi * phi)
            for t in range(1, 30):
                eps[:, :, t] = phi * eps[:, :, t - 1] + sc * z[:, :, t]
            T_iv = T_f30[:, None, :] + eps
            ar1_iv[lbl][f"phi_{phi:.1f}"] = {
                "P_pk30_gt1p5": float(np.mean(np.max(T_iv, axis=2) > 1.5)),
                "P_pk30_gt2p0": float(np.mean(np.max(T_iv, axis=2) > 2.0)),
                "P_pk20_gt2p0": float(np.mean(np.max(T_iv[:, :, :20], axis=2) > 2.0)),
                "P_m20_gt1p5": float(np.mean(np.mean(T_iv[:, :, :20], axis=2) > 1.5)),
                "P_m20_gt2p0": float(np.mean(np.mean(T_iv[:, :, :20], axis=2) > 2.0)),
            }

    # P3 century-scale trajectory (yr 1..95, 2026-2120)
    p3_century = {}
    for lbl, rp in [("P3_drop", p3_drop_res), ("P3_hold", p3_hold_res)]:
        p3_century[lbl] = {}
        for dy in [1, 5, 10, 20, 30, 50, 75, 95]:
            idx = dy - 1
            p3_century[lbl][f"yr_{dy}"] = {
                "year": 2025 + dy,
                "dT": rz.w_quantiles(rp["dT_fut"][:, idx], w_c2),
                "T_abs": rz.w_quantiles(rp["T_fut_rel"][:, idx], w_c2),
                "P_gt2p0": float(np.sum(w_c2[rp["T_fut_rel"][:, idx] > 2.0])),
            }

    del p0_hold_res, p3_drop_res, p3_hold_res, T_hist_06_25

    # 2015-2024 climate-mean aerosol mask sensitivity (full mask removal)
    res_bb = rz.simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, aer_baseline="2015_2024", substeps=2)
    w_bb, ess_bb = rz.compute_weights(res_bb, prior, mode="C2_2015_2024_aer")
    ari_ratio = float(eb["aerosol-radiation_interactions"][-1] / np.mean(eb["aerosol-radiation_interactions"][-11:-1]))
    aci_ratio = float(eb["aerosol-cloud_interactions"][-1] / np.mean(eb["aerosol-cloud_interactions"][-11:-1]))
    actual_2025_aer_in_bb = prior["erf_ari_25"] * ari_ratio + prior["erf_aci_25"] * aci_ratio
    extra_bb_member = -((prior["erf_ari_25"] + prior["erf_aci_25"]) - actual_2025_aer_in_bb)
    res_bb_drop = rs.run_post2025_coupled(
        years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, res_bb["hist_cache"],
        sol_fut=0.01, vol_fut=0.0, aer_baseline="2015_2024", extra_aer_fut_Wm2=extra_bb_member
    )
    res_bb_hold = rs.run_post2025_coupled(
        years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, res_bb["hist_cache"],
        sol_fut=sol_25, vol_fut=vol_25, aer_baseline="2015_2024", extra_aer_fut_Wm2=extra_bb_member
    )
    ext_bb = {
        "ESS_bb": ess_bb,
        "full_1524_drop": summarize_thresholds_extended(res_bb_drop["T_2025"], res_bb_drop["T_fut_rel"], w_bb, start_yr=2025),
        "full_1524_hold": summarize_thresholds_extended(res_bb_hold["T_2025"], res_bb_hold["T_fut_rel"], w_bb, start_yr=2025),
    }
    del res_bb, res_bb_drop, res_bb_hold

    print("\n--- Summary of Key Threshold Decompositions (PRIMARY w/ -0.252 nat drop) ---")
    for pname, s in ext_primary.items():
        g15 = s["gt1p5"]; g20 = s["gt2p0"]
        print(f"  {pname:34s}: alr>1.5={100*s['P_already_gt1p5']:4.1f}% | "
              f"1.5: pk50={100*g15['pk50']['P_total']:4.1f}%(new {100*g15['pk50']['P_newly_crossing']:4.1f}%), "
              f"m20={100*g15['m20']['P_total']:4.1f}%(new {100*g15['m20']['P_newly_crossing']:4.1f}%) | "
              f"2.0: pk20={100*g20['pk20']['P_total']:5.2f}%, m20={100*g20['m20']['P_total']:5.2f}%, "
              f"pk50={100*g20['pk50']['P_total']:5.2f}%, slope20-50={s['slope_yr20_to_50_K_per_dec']['p50']:+.3f} K/dec")

    print("\n--- Summary of Key Threshold Decompositions (HOLD 2025 SOL+VOLC) ---")
    for pname, s in ext_hold_nat.items():
        g15 = s["gt1p5"]; g20 = s["gt2p0"]
        print(f"  {pname:34s}: alr>1.5={100*s['P_already_gt1p5']:4.1f}% | "
              f"1.5: pk50={100*g15['pk50']['P_total']:4.1f}%(new {100*g15['pk50']['P_newly_crossing']:4.1f}%), "
              f"m20={100*g15['m20']['P_total']:4.1f}%(new {100*g15['m20']['P_newly_crossing']:4.1f}%) | "
              f"2.0: pk20={100*g20['pk20']['P_total']:5.2f}%, m20={100*g20['m20']['P_total']:5.2f}%, "
              f"pk50={100*g20['pk50']['P_total']:5.2f}%, slope20-50={s['slope_yr20_to_50_K_per_dec']['p50']:+.3f} K/dec")

    # =========================================================================
    # PART 2: Literature Comparison & Mechanism Decomposition
    #         (Sherwood et al. 2022 & Dvorak et al. 2022)
    # =========================================================================
    print("\n=== PART 2: LITERATURE COMPARISON & MECHANISM DECOMPOSITION ===")
    lit = {}

    # 2a. Pure anthropogenic counterfactual (sol=0, vol=0 throughout 1750-2120) on exact C2 ensemble
    res_anthro_25 = simulate_stop_at_year(years, base_em, inp, prior, stop_yr=2025, anthro_only=True)
    lit["stop_2025_anthro_only_C2"] = summarize_thresholds_extended(
        res_anthro_25["T_base"], res_anthro_25["T_fut_rel"], w_c2, start_yr=2025
    )
    lit["stop_2025_anthro_only_C2"]["aer_stop"] = rz.w_quantiles(res_anthro_25["aer_stop"], w_c2)
    lit["o3_2025_split_C2"] = {
        "o3_total_2025": rz.w_quantiles(res_anthro_25["o3_total_stop"], w_c2),
        "o3_ch4_linked_2025": rz.w_quantiles(res_anthro_25["o3_ch4_stop"], w_c2),
        "o3_precursor_linked_2025": rz.w_quantiles(res_anthro_25["o3_prec_stop"], w_c2),
        "frac_precursor_median": float(np.sum(w_c2 * (res_anthro_25["o3_prec_stop"] / np.maximum(res_anthro_25["o3_total_stop"], 1e-6)))),
    }
    del res_anthro_25

    # 2b. Instantaneous total-O3 zeroing test (matching Sherwood 2022's sudden zeroing of all O3)
    res_o3inst_drop = simulate_stop_at_year(years, base_em, inp, prior, stop_yr=2025, anthro_only=False, hold_stop_nat=False, instant_all_o3=True)
    res_o3inst_anth = simulate_stop_at_year(years, base_em, inp, prior, stop_yr=2025, anthro_only=True, instant_all_o3=True)
    lit["stop_2025_instant_all_o3_drop_C2"] = summarize_thresholds_extended(
        res_o3inst_drop["T_base"], res_o3inst_drop["T_fut_rel"], w_c2, start_yr=2025
    )
    lit["stop_2025_instant_all_o3_anthro_C2"] = summarize_thresholds_extended(
        res_o3inst_anth["T_base"], res_o3inst_anth["T_fut_rel"], w_c2, start_yr=2025
    )
    del res_o3inst_drop, res_o3inst_anth

    # 2c. Continuous 2019-2024 abrupt cessation curve under exact C2 weights
    for sy in [2019, 2020, 2021, 2022, 2023, 2024]:
        r_nat = simulate_stop_at_year(years, base_em, inp, prior, stop_yr=sy, anthro_only=False, hold_stop_nat=False)
        r_ant = simulate_stop_at_year(years, base_em, inp, prior, stop_yr=sy, anthro_only=True)
        d_nat = summarize_thresholds_extended(r_nat["T_base"], r_nat["T_fut_rel"], w_c2, start_yr=sy)
        d_nat["aer_stop"] = rz.w_quantiles(r_nat["aer_stop"], w_c2)
        d_nat["nat_step_Wm2"] = float((0.01 + 0.0) - (eb["solar"][sy - 1750] + eb["volcanic"][sy - 1750]))
        lit[f"stop_{sy}_igcc_nat_C2"] = d_nat

        d_ant = summarize_thresholds_extended(r_ant["T_base"], r_ant["T_fut_rel"], w_c2, start_yr=sy)
        d_ant["aer_stop"] = rz.w_quantiles(r_ant["aer_stop"], w_c2)
        lit[f"stop_{sy}_anthro_only_C2"] = d_ant

        # For stop_yr=2020 (Jan 2021 cessation, exact Dvorak 2022 & Sherwood 2022 timing):
        # Also test (i) Dvorak-like broad 2006-2019 ellipsoidal constraint (no IGCC aerosol prior!)
        #           (ii) Sherwood-like S20 aerosol ERF reweighting (weaker mean -0.75, wider tail)
        #           (iii) Instant-all-O3 at 2020 stop
        if sy == 2020:
            # Exact prior marginal density of Z = a*X + b*Y, X~N(-0.20,0.20^2), Y~U(-2.20,0.05)
            def aer_prior_logpdf(z, a_rat, b_rat):
                lo = a_rat * (-0.20) + b_rat * (-2.20)
                hi = a_rat * (-0.20) + b_rat * (0.05)
                sig = abs(a_rat) * 0.20
                w_u = abs(b_rat) * 2.25
                p = (norm.cdf((z - lo) / sig) - norm.cdf((z - hi) / sig)) / w_u
                return np.log(np.maximum(p, 1e-30))

            # (i) Dvorak-like constraint on our 200k prior:
            # Dvorak Methods p.26: sqrt((dT/0.2)^2 + (dQ/0.35)^2 + (dF/0.7)^2) < 1.65 on 2006-2019
            # plus CO2 2006-2018 within +-2 ppm of 395.98 ppm, Uniform(-2.2, -0.1) aerosol ERF(2018)
            a18 = float(eb["aerosol-radiation_interactions"][2018 - 1750] / eb["aerosol-radiation_interactions"][-1])
            b18 = float(eb["aerosol-cloud_interactions"][2018 - 1750] / eb["aerosol-cloud_interactions"][-1])
            aer_18 = a18 * prior["erf_ari_25"] + b18 * prior["erf_aci_25"]
            d_ell = np.sqrt(
                ((r_ant["T_2006_2019"] - 1.03) / 0.20) ** 2
                + ((r_ant["Q_2006_2019"] - 0.59) / 0.35) ** 2
                + ((r_ant["F_2006_2019"] - 2.20) / 0.70) ** 2
            )
            ok_dv = (d_ell < 1.65) & (np.abs(r_ant["C_2006_2018"] - 395.98) <= 2.0) & (aer_18 >= -2.2) & (aer_18 <= -0.1)
            ll_dv = np.where(ok_dv, -aer_prior_logpdf(aer_18, a18, b18), -1e9)
            ll_dv -= np.max(ll_dv)
            w_dv = np.exp(ll_dv)
            w_dv = np.where(ok_dv, w_dv, 0.0)
            n_dv = int(np.sum(ok_dv))
            w_dv /= max(np.sum(w_dv), 1e-15)
            ess_dv = float(1.0 / np.sum(w_dv * w_dv))
            d_dv = summarize_thresholds_extended(r_ant["T_base"], r_ant["T_fut_rel"], w_dv, start_yr=2020)
            d_dv["n_accepted"] = n_dv
            d_dv["ESS"] = ess_dv
            d_dv["ERF_aer_2018"] = rz.w_quantiles(aer_18, w_dv)
            d_dv["ERF_aer_stop2020"] = rz.w_quantiles(r_ant["aer_stop"], w_dv)
            d_dv["ECS"] = rz.w_quantiles(prior["ECS"], w_dv)
            d_dv["TCR"] = rz.w_quantiles(prior["TCR"], w_dv)
            lit["stop_2020_dvorak_like_broad_constraint"] = d_dv

            # (ii) C1_GMST_OHC_only (2025-constrained, NO IGCC aerosol prior) at stop_yr=2020
            w_c1 = weights_map["C1_GMST_OHC_only"][0]
            d_c1_20 = summarize_thresholds_extended(r_ant["T_base"], r_ant["T_fut_rel"], w_c1, start_yr=2020)
            d_c1_20["aer_stop"] = rz.w_quantiles(r_ant["aer_stop"], w_c1)
            lit["stop_2020_anthro_only_C1_no_aer_prior"] = d_c1_20

            # (iii) Instant-all-O3 at 2020 stop (anthro-only, C2) + Sherwood-like diagnostic
            # (top-hat 2006-2018 GMST [0.89, 1.17] K rel. 1861-1880, S20 marginal ERF_aer ~ N(-0.75, 0.30^2))
            r_sh20 = simulate_stop_at_year(years, base_em, inp, prior, stop_yr=2020, anthro_only=True, instant_all_o3=True)
            lit["stop_2020_anthro_instant_o3_C2"] = summarize_thresholds_extended(
                r_sh20["T_base"], r_sh20["T_fut_rel"], w_c2, start_yr=2020
            )
            a20 = float(eb["aerosol-radiation_interactions"][2020 - 1750] / eb["aerosol-radiation_interactions"][-1])
            b20 = float(eb["aerosol-cloud_interactions"][2020 - 1750] / eb["aerosol-cloud_interactions"][-1])
            ok_sh_t = (r_sh20["T_2006_2018_rel_1861_1880"] >= 0.89) & (r_sh20["T_2006_2018_rel_1861_1880"] <= 1.17)
            ll_sh = norm.logpdf(r_sh20["aer_stop"], -0.75, 0.30) - aer_prior_logpdf(r_sh20["aer_stop"], a20, b20)
            ll_sh = np.where(ok_sh_t, ll_sh, -1e9)
            ll_sh -= np.max(ll_sh)
            w_sh = np.where(ok_sh_t, np.exp(ll_sh), 0.0)
            w_sh /= max(np.sum(w_sh), 1e-15)
            ess_sh = float(1.0 / np.sum(w_sh * w_sh))
            d_sh = summarize_thresholds_extended(r_sh20["T_base"], r_sh20["T_fut_rel"], w_sh, start_yr=2020)
            d_sh["ESS"] = ess_sh
            d_sh["ERF_aer_stop2020"] = rz.w_quantiles(r_sh20["aer_stop"], w_sh)
            d_sh["ECS"] = rz.w_quantiles(prior["ECS"], w_sh)
            d_sh["TCR"] = rz.w_quantiles(prior["TCR"], w_sh)
            lit["stop_2020_sherwood_like_diag"] = d_sh
            del r_sh20

        del r_nat, r_ant

    # 2d. Delayed constant-2025 stops in 2029 (4-yr delay) and 2030 (5-yr delay)
    delayed_const2025 = {}
    for sy_del in [2029, 2030]:
        em_d = {k: v.copy() for k, v in base_em.items()}
        i_del = int(np.where(years == sy_del)[0][0])
        n_fut_d = len(years) - (i_del + 1)
        for k in ["CO2 FFI", "CO2 AFOLU", "CH4", "N2O"]:
            em_d[k][i_del + 1:] = 0.0
        for k in ["Sulfur", "BC", "OC", "NH3", "NOx", "CO", "VOC"]:
            em_d[k][i_del + 1:] = base_em[k][0]
        hal_d = np.ones(len(years)); hal_d[i_del + 1:] = np.exp(-np.arange(1, n_fut_d + 1) / 50.0)
        lu_d = np.ones(len(years))
        con_d = np.ones(len(years)); con_d[i_del + 1:] = 0.0
        for lbl_n, sf, vf in [("drop_nat", 0.01, 0.0), ("hold_nat", sol_25, vol_25)]:
            res_d = rs.run_post2025_coupled(years, em_d, hal_d, lu_d, con_d, inp, prior, hc, sol_fut=sf, vol_fut=vf)
            i0 = sy_del - 2026
            delayed_const2025[f"stop_{sy_del}_{lbl_n}"] = summarize_thresholds_extended(
                res_d["T_fut_rel"][:, i0], res_d["T_fut_rel"][:, i0 + 1:], w_c2, start_yr=sy_del
            )
            del res_d
    lit["delayed_const2025_stops"] = delayed_const2025

    # 2e. Explicit SST pattern-effect sensitivity (broadened efficacy eps & wide gamma/C_deep)
    #     evaluated inside the exact IGCC-2025 C1 and C2 likelihoods
    rng_pe = np.random.default_rng(20261228)
    pattern_effect = {}
    for pe_key, eps_mu_ln, eps_sd_ln, eps_hi, gam_mult in [
        ("PE1_broad_eps_only", np.log(1.50), 0.45, 3.5, 1.0),
        ("PE2_wide_eps_and_gamma", np.log(1.50), 0.45, 3.5, 2.0),
    ]:
        pr_pe = {k: v.copy() for k, v in prior.items()}
        pr_pe["eps"] = np.clip(np.exp(rng_pe.normal(eps_mu_ln, eps_sd_ln, size=N)), 0.6, eps_hi)
        if gam_mult > 1.0:
            m_g = np.mean(np.log(prior["gam"]))
            pr_pe["gam"] = np.clip(np.exp(m_g + gam_mult * (np.log(prior["gam"]) - m_g)), 0.15, 2.4)
            m_cd = np.mean(np.log(prior["C_deep"]))
            pr_pe["C_deep"] = np.clip(np.exp(m_cd + 1.5 * (np.log(prior["C_deep"]) - m_cd)), 25.0, 350.0)
        p11, p12, p21, p22, q1, q2 = rz.build_ebm2_transitions(
            pr_pe["lam"], pr_pe["gam"], pr_pe["C_ml"], pr_pe["C_deep"], pr_pe["eps"], dt=1.0
        )
        t1 = np.zeros(N); t2 = np.zeros(N); acc = np.zeros(N)
        for k in range(70):
            fk = pr_pe["F2x"] * ((k + 0.5) / 70.0)
            nt1 = p11 * t1 + p12 * t2 + q1 * fk
            nt2 = p21 * t1 + p22 * t2 + q2 * fk
            t1, t2 = nt1, nt2
            if k >= 60:
                acc += t1
        pr_pe["TCR"] = acc / 10.0

        res_pe = rz.simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, pr_pe, substeps=2)
        res_pe_hold = rs.run_post2025_coupled(
            years, em_p0, hal_p0, lu_p0, con_p0, inp, pr_pe, res_pe["hist_cache"], sol_fut=sol_25, vol_fut=vol_25
        )
        pattern_effect[pe_key] = {}
        for cm in ["C1_GMST_OHC_only", "C2_IGCC2025_full"]:
            w_pe, ess_pe = rz.compute_weights(res_pe, pr_pe, mode=cm)
            pattern_effect[pe_key][cm] = {
                "ESS": ess_pe,
                "eps": rz.w_quantiles(pr_pe["eps"], w_pe),
                "ERF_aer": rz.w_quantiles(res_pe["aer_2025"], w_pe),
                "ECS": rz.w_quantiles(pr_pe["ECS"], w_pe),
                "TCR": rz.w_quantiles(pr_pe["TCR"], w_pe),
                "P0_drop": summarize_thresholds_extended(res_pe["T_2025"], res_pe["T_fut_rel"], w_pe, start_yr=2025),
                "P0_hold": summarize_thresholds_extended(res_pe_hold["T_2025"], res_pe_hold["T_fut_rel"], w_pe, start_yr=2025),
            }
        del res_pe, res_pe_hold
    lit["pattern_effect_igcc_2025"] = pattern_effect

    print("\n--- Literature Comparison Bridge (Abrupt Zero-All Cessation) ---")
    for lbl in [
        "stop_2019_igcc_nat_C2",
        "stop_2020_igcc_nat_C2",
        "stop_2020_anthro_only_C2",
        "stop_2020_anthro_instant_o3_C2",
        "stop_2020_anthro_only_C1_no_aer_prior",
        "stop_2020_dvorak_like_broad_constraint",
        "stop_2020_sherwood_like_diag",
        "stop_2021_igcc_nat_C2",
        "stop_2021_anthro_only_C2",
        "stop_2022_igcc_nat_C2",
        "stop_2023_igcc_nat_C2",
        "stop_2024_igcc_nat_C2",
        "stop_2025_anthro_only_C2",
        "stop_2025_instant_all_o3_anthro_C2",
        "stop_2025_instant_all_o3_drop_C2",
    ]:
        s = lit[lbl]
        g15 = s["gt1p5"]; g20 = s["gt2p0"]
        d = s["dT_pk50"]
        w90 = d["p95"] - d["p05"]
        print(f"  {lbl:38s}: T0={s['T_base']['p50']:.3f} (alr>1.5={100*s['P_already_gt1p5']:4.1f}%) | "
              f"dTpk={d['p50']:+.3f}[{d['p05']:+.3f},{d['p95']:+.3f}] (w90={w90:.3f}) | "
              f"P>1.5: pk50={100*g15['pk50']['P_total']:4.1f}%(new {100*g15['pk50']['P_newly_crossing']:4.1f}%), "
              f"m20={100*g15['m20']['P_total']:4.1f}% | P>2.0 pk50={100*g20['pk50']['P_total']:5.2f}%")

    print("\n--- O3 2025 Split (C2) ---")
    o3s = lit["o3_2025_split_C2"]
    print(f"  Total O3 = {o3s['o3_total_2025']['p50']:+.4f}, CH4-linked = {o3s['o3_ch4_linked_2025']['p50']:+.4f}, "
          f"Precursor-linked = {o3s['o3_precursor_linked_2025']['p50']:+.4f} "
          f"(mean prec frac = {100*o3s['frac_precursor_median']:.1f}%)")

    # Save payload
    payload = {
        "runtime_sec": float(time.time() - t0),
        "N": N,
        "ESS_C2": ess_c2,
        "threshold_decomposition_primary": ext_primary,
        "threshold_decomposition_hold_2025_nat": ext_hold_nat,
        "threshold_decomposition_P0_by_constraint_drop": ext_p0_by_constraint_drop,
        "threshold_decomposition_P0_by_constraint_hold": ext_p0_by_constraint_hold,
        "threshold_decomposition_2015_2024_full_mask": ext_bb,
        "centered_20y_means_P0": centered_20y_P0,
        "ar1_internal_variability": ar1_iv,
        "p3_century_trajectory": p3_century,
        "literature_comparison": lit,
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(payload, fp, indent=2)
    print(f"\nSaved {OUT_JSON} ({os.path.getsize(OUT_JSON)/1024:.1f} KB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
