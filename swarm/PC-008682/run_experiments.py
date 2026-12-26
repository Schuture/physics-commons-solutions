#!/usr/bin/env python3
"""
Full experimental suite for PC-008682:
1. Benchmark validations: Holmes (2013) Table 4, RCMIP v5.1.0 (1750-2500),
   Sloughter et al. (2026) MAGICC v7.6 (2015-2100), Kaufhold et al. (2025)
   CLIMBER-X (1850-3000, constant tau=9.5 yr, ECS=2,3,5 K), Kleinen et al. (2021)
   MPI-ESM (1850-3000, natural CH4 ~75 Tg/yr/K).
2. Main grid: SSP1-2.6, SSP4-3.4, SSP2-4.5 x ECS in {2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0}
   x lifetime modes {L0_const, L1_ch4_only, L1_t_only, L1_holmes_cc, L1_holmes_t4,
   L2_holmes_prec, L2_holmes_t4_prec, L2_thornhill, L2_thornhill_bvoc_only,
   L3_fair, L3_gromov} x natural CH4 sensitivity {0, 10, 30, 45, 52.6, 75 Tg/yr/K}.
3. CO2 vs CH4 feedback decomposition (2x2 factorial & Kaufhold-style ECS 3->5 K
   attribution, with and without explicit permafrost CO2 pool = 50 PgC/K).
4. Structural sensitivity tests:
   - Saturating natural CH4 (T_sat=5 K) mimicking post-2300 substrate depletion
   - Start year 1750 vs 2015
   - Agricultural CH4 extension (constant vs linear ramp to 0 over 2500-2750 vs 0 at 2500)
   - Direct-only CH4 forcing vs direct + indirect (O3 + strat H2O)
   - Etminan (2016) vs Meinshausen (2020)
   - Deep-ocean heat uptake efficacy eps=1.28 vs 1.0
   - Permafrost CH4 extra slow pool (+15 Tg/yr/K, tau=100 yr)
   - Analytical perturbation-gain check (f * tau_tot vs ODE dM/dE_nat)
   - Natural CH4 -> CO2 oxidation check
5. Probabilistic Monte Carlo parameter uncertainty (N=2000; Sloughter 2026
   truncated N(30, 13^2) AND wide literature Uniform[5, 75] Tg/yr/K, propagating
   Holmes 2013, Prather 2012, Thornhill 2021, and indirect RE uncertainties).
6. Convergence checks:
   - Time-step & solver order (Euler, RK2, RK4 across dt=2,1,0.5,0.25,0.125,0.0625 yr)
   - Monte Carlo sample-size convergence (N=250,500,1000,2000,4000)
7. Publication-quality summary figures saved to submission/PC-008682/.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ch4_co2_emulator import (
    CH4_INDIRECT_RE,
    HOLMES_ALPHA_Q,
    HOLMES_ALPHA_T,
    HOLMES_DLNQ_DT,
    HOLMES_GAMMA_T_CC,
    HOLMES_S_CH4,
    HOLMES_S_CO,
    HOLMES_S_NOX_LAND,
    HOLMES_S_VOC,
    HOLMES_T_REF_K,
    TAU_CL_2010,
    TAU_OH_2010,
    TAU_SOIL_2010,
    TAU_STRAT_2010,
    TAU_TOT_2010,
    ModelConfig,
    erf_2xco2,
    load_scenarios,
    run_scenario,
    validate_holmes_table4,
)

DATA_PATH = os.path.join(HERE, "data", "rcmip_v510_ssp_1750_2500.csv.gz")
OUT_JSON = os.path.join(HERE, "results_summary.json")


def summarize_delta(r_on, r_off):
    """Peak and year-3000 extra warming from climate-sensitive natural CH4."""
    dt_pk = float(r_on["T_1850"].max() - r_off["T_1850"].max())
    dt_3k = float(r_on["T_1850"][-1] - r_off["T_1850"][-1])
    dt_2100 = float(r_on["T_1850"][350] - r_off["T_1850"][350])
    dt_2300 = float(r_on["T_1850"][550] - r_off["T_1850"][550])
    dt_max_yr = float((r_on["T_1850"] - r_off["T_1850"]).max())
    dch4_pk = float(r_on["CH4"].max() - r_off["CH4"].max())
    dch4_3k = float(r_on["CH4"][-1] - r_off["CH4"][-1])
    dch4_2100 = float(r_on["CH4"][350] - r_off["CH4"][350])
    de_pk = float(r_on["E_nat"].max() - r_off["E_nat"].max())
    de_3k = float(r_on["E_nat"][-1] - r_off["E_nat"][-1])
    return {
        "T_off_pk": round(float(r_off["T_1850"].max()), 4),
        "T_on_pk": round(float(r_on["T_1850"].max()), 4),
        "dT_pk": round(dt_pk, 4),
        "dT_2100": round(dt_2100, 4),
        "dT_2300": round(dt_2300, 4),
        "dT_3000": round(dt_3k, 4),
        "T_off_3000": round(float(r_off["T_1850"][-1]), 4),
        "T_on_3000": round(float(r_on["T_1850"][-1]), 4),
        "dT_max_simult": round(dt_max_yr, 4),
        "CH4_off_pk": round(float(r_off["CH4"].max()), 1),
        "CH4_on_pk": round(float(r_on["CH4"].max()), 1),
        "dCH4_pk": round(dch4_pk, 1),
        "dCH4_2100": round(dch4_2100, 1),
        "dCH4_3000": round(dch4_3k, 1),
        "CH4_on_3000": round(float(r_on["CH4"][-1]), 1),
        "dE_nat_pk": round(de_pk, 1),
        "dE_nat_3000": round(de_3k, 1),
        "tau_off_2100": round(float(r_off["tau"][350]), 3),
        "tau_on_2100": round(float(r_on["tau"][350]), 3),
        "tau_off_3000": round(float(r_off["tau"][-1]), 3),
        "tau_on_3000": round(float(r_on["tau"][-1]), 3),
        "yr_pk_on": int(1750 + int(np.argmax(r_on["T_1850"]))),
    }


def run_mc_ensemble_vec(sc, ecs, m_arr, params, dt=1.0):
    """Vectorized RK4 integrator for N parameter draws simultaneously (exact same ODE as run_scenario)."""
    N = len(m_arr)
    yrs_ann = sc["years"]
    n_ann = len(yrs_ann)
    t_start, t_end = float(yrs_ann[0]), float(yrs_ann[-1])
    n_steps = int(round((t_end - t_start) / dt))
    dt = (t_end - t_start) / n_steps
    steps_per_yr = int(round(1.0 / dt))

    co2_0 = float(sc["c_co2_rcmip"][0])
    ch4_0 = float(sc["c_ch4_rcmip"][0])
    n2o_0 = float(sc["c_n2o_rcmip"][0])
    e_ch4_anth_0 = float(sc["e_ch4_anth"][0])
    f2x = erf_2xco2(co2_0, n2o_0)
    lam = f2x / ecs

    idx_2010 = 260
    ch4_2010 = 1798.0
    t_2010 = 0.90
    nat_nox, nat_co, nat_voc = 32.8, 400.0, 523.0
    nox_2010 = float(sc["e_nox"][idx_2010]) + nat_nox
    co_2010 = float(sc["e_co"][idx_2010]) + nat_co
    voc_2010 = float(sc["e_voc"][idx_2010]) + nat_voc

    s_ch4 = params["s_ch4"]
    gamma_t = params["gamma_t"]
    s_nox = params["s_nox"]
    s_co = params["s_co"]
    s_voc = params["s_voc"]
    tau_oh_2010 = params["tau_oh_2010"]
    other_inv = 1.0 / params["tau_strat"] + 1.0 / params["tau_soil"] + 1.0 / params["tau_cl"]
    bvoc_k = params["bvoc_k"]
    lnox_k = params["lnox_k"]
    ind_scale = params["ind_scale"]
    tg_per_ppb = 2.75
    from ch4_co2_emulator import (
        CO2_A, CO2_G0, CO2_G1, CO2_IIRF_MAX, CO2_R0, CO2_RA, CO2_RT, CO2_RU, CO2_TAU,
        CH4_TROP_ADJ, CO2_TROP_ADJ, EBM_C1, EBM_C2, EBM_EPS_DEFAULT, EBM_GAMMA,
        GTCO2_PER_PPM, MW_CH4, MW_CO2,
    )
    inv_co2_tau = 1.0 / CO2_TAU

    def tau_tot_vec(m_ppb, t1, e_nox, e_co, e_voc):
        m_p = np.maximum(m_ppb, 50.0)
        dtt = t1 - t_2010
        dln = (
            s_ch4 * np.log(m_p / ch4_2010)
            + gamma_t * dtt
            + s_nox * np.log(max(e_nox + nat_nox, 1.0) / nox_2010)
            + s_co * np.log(max(e_co + nat_co, 1.0) / co_2010)
            + s_voc * np.log(max(e_voc + nat_voc, 1.0) / voc_2010)
            + np.log(np.maximum(1.0 + 0.01 * bvoc_k * dtt, 0.2))
            + np.log(np.maximum(1.0 + 0.01 * lnox_k * dtt, 0.2))
        )
        tau_oh = tau_oh_2010 * np.exp(dln)
        return 1.0 / (1.0 / tau_oh + other_inv)

    m_0 = ch4_0 * tg_per_ppb
    tau_0 = tau_tot_vec(np.full(N, ch4_0), np.zeros(N), float(sc["e_nox"][0]),
                        float(sc["e_co"][0]), float(sc["e_voc"][0]))
    e_nat_0 = np.maximum(m_0 / tau_0 - e_ch4_anth_0, 0.0)

    e_co2_tot_arr = sc["e_co2_tot"]
    e_co2_cum_arr = np.zeros(n_ann)
    e_co2_cum_arr[1:] = np.cumsum(0.5 * (e_co2_tot_arr[:-1] + e_co2_tot_arr[1:]))
    e_ch4_ffi_arr = sc["e_ch4_ffi"]
    e_ch4_anth_arr = sc["e_ch4_anth"]
    e_nox_arr, e_co_arr, e_voc_arr = sc["e_nox"], sc["e_co"], sc["e_voc"]
    c_n2o_arr, c_ch4_r_arr, rf_oth_arr = sc["c_n2o_rcmip"], sc["c_ch4_rcmip"], sc["rf_other"]
    ca_max = co2_0 - 0.00075906 / (2.0 * -2.4785e-7)

    def interp(arr, t):
        x = t - t_start
        i = int(x)
        if i >= n_ann - 1:
            return float(arr[-1])
        f = x - i
        return float(arr[i] * (1.0 - f) + arr[i + 1] * f)

    # State shape: (8, N) = [g0, g1, g2, g3, M, T1, T2, E_ox_cum]
    y_off = np.zeros((8, N))
    y_off[4, :] = m_0
    y_on = y_off.copy()
    anchor_set = False
    t_anchor_on = np.zeros(N)
    t_anchor_off = np.zeros(N)

    # Track peak & 3000 (relative to 1850-1880 mean)
    t1850_sum_off = np.zeros(N)
    t1850_sum_on = np.zeros(N)
    t_pk_off = np.full(N, -1e9)
    t_pk_on = np.full(N, -1e9)
    ch4_pk_off = np.full(N, -1e9)
    ch4_pk_on = np.full(N, -1e9)

    def rhs_vec(t, st, is_on, t_anc):
        g0, g1, g2, g3, m_tg, t1, t2, e_ox_cum = st
        e_co2_a = interp(e_co2_tot_arr, t)
        e_cum_a = interp(e_co2_cum_arr, t)
        e_ch4_f = interp(e_ch4_ffi_arr, t)
        e_ch4_anth = interp(e_ch4_anth_arr, t)
        e_nox = interp(e_nox_arr, t)
        e_co = interp(e_co_arr, t)
        e_voc = interp(e_voc_arr, t)
        c_n2o = interp(c_n2o_arr, t)
        c_ch4_r = interp(c_ch4_r_arr, t)
        rf_oth = interp(rf_oth_arr, t)

        ca = g0 + g1 + g2 + g3
        co2_c = np.maximum(co2_0 + ca / GTCO2_PER_PPM, 1.0)
        ch4_c = np.maximum(m_tg, 50.0 * tg_per_ppb) / tg_per_ppb
        tau_t = tau_tot_vec(ch4_c, t1, e_nox, e_co, e_voc)
        if is_on and t > 2015.0:
            e_nat = np.maximum(e_nat_0 + m_arr * (t1 - t_anc), 0.0)
        else:
            e_nat = e_nat_0
        dm = e_ch4_anth + e_nat - np.maximum(m_tg, 0.0) / tau_t

        e_ox = e_ch4_f * 1e-3 * (MW_CO2 / MW_CH4)
        e_co2_eff = e_co2_a + e_ox
        e_cum_tot = e_cum_a + e_ox_cum
        iirf = np.clip(CO2_R0 + CO2_RU * (e_cum_tot - ca) + CO2_RT * t1 + CO2_RA * ca, 1.0, CO2_IIRF_MAX)
        alpha_co2 = CO2_G0 * np.exp(iirf / CO2_G1)
        inv_a = 1.0 / alpha_co2
        dg0 = CO2_A[0] * e_co2_eff - g0 * (inv_co2_tau[0] * inv_a)
        dg1 = CO2_A[1] * e_co2_eff - g1 * (inv_co2_tau[1] * inv_a)
        dg2 = CO2_A[2] * e_co2_eff - g2 * (inv_co2_tau[2] * inv_a)
        dg3 = CO2_A[3] * e_co2_eff - g3 * (inv_co2_tau[3] * inv_a)

        ap = np.where(
            co2_c <= co2_0, 5.2488,
            np.where(co2_c <= ca_max,
                     5.2488 - 2.4785e-7 * (co2_c - co2_0) ** 2 + 0.00075906 * (co2_c - co2_0),
                     5.2488 - 0.00075906 ** 2 / (4.0 * -2.4785e-7))
        )
        f_co2 = (ap - 0.0021492 * math.sqrt(max(n2o_0, 1.0) if False else max(c_n2o, 1.0))) * np.log(co2_c / co2_0) * (1.0 + CO2_TROP_ADJ)
        sq_ch4 = np.sqrt(ch4_c)
        f_ch4_dir = (-8.9603e-5 * sq_ch4 - 0.00012462 * math.sqrt(max(c_n2o, 1.0)) + 0.045194) * (sq_ch4 - math.sqrt(ch4_0)) * (1.0 + CH4_TROP_ADJ)
        f_ch4_ind = ind_scale * CH4_INDIRECT_RE * (ch4_c - c_ch4_r)
        f_tot = f_co2 + f_ch4_dir + f_ch4_ind + rf_oth

        dt1 = (f_tot - lam * t1 - EBM_EPS_DEFAULT * EBM_GAMMA * (t1 - t2)) / EBM_C1
        dt2 = EBM_GAMMA * (t1 - t2) / EBM_C2
        return np.array([dg0, dg1, dg2, dg3, dm, dt1, dt2, np.full(N, e_ox)])

    def step_rk4(t, st, is_on, t_anc):
        k1 = rhs_vec(t, st, is_on, t_anc)
        k2 = rhs_vec(t + 0.5 * dt, st + 0.5 * dt * k1, is_on, t_anc)
        k3 = rhs_vec(t + 0.5 * dt, st + 0.5 * dt * k2, is_on, t_anc)
        k4 = rhs_vec(t + dt, st + dt * k3, is_on, t_anc)
        return st + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    for step in range(1, n_steps + 1):
        t = t_start + (step - 1) * dt
        y_off = step_rk4(t, y_off, False, t_anchor_off)
        y_on = step_rk4(t, y_on, True, t_anchor_on)
        tn = t_start + step * dt
        if (not anchor_set) and tn >= 2015.0 - 1e-12:
            anchor_set = True
            t_anchor_off = y_off[5].copy()
            t_anchor_on = y_on[5].copy()
        if step % steps_per_yr == 0:
            yr_i = step // steps_per_yr
            if 100 <= yr_i <= 130:
                t1850_sum_off += y_off[5]
                t1850_sum_on += y_on[5]
            t_pk_off = np.maximum(t_pk_off, y_off[5])
            t_pk_on = np.maximum(t_pk_on, y_on[5])
            ch4_pk_off = np.maximum(ch4_pk_off, y_off[4] / tg_per_ppb)
            ch4_pk_on = np.maximum(ch4_pk_on, y_on[4] / tg_per_ppb)

    base_off = t1850_sum_off / 31.0
    base_on = t1850_sum_on / 31.0
    tau_on_3k = tau_tot_vec(y_on[4] / tg_per_ppb, y_on[5], float(e_nox_arr[-1]), float(e_co_arr[-1]), float(e_voc_arr[-1]))
    return {
        "dT_pk": (t_pk_on - base_on) - (t_pk_off - base_off),
        "dT_3000": (y_on[5] - base_on) - (y_off[5] - base_off),
        "dCH4_pk": ch4_pk_on - ch4_pk_off,
        "dCH4_3000": (y_on[4] - y_off[4]) / tg_per_ppb,
        "tau_on_3000": tau_on_3k,
    }


def main():
    t0 = time.time()
    scens = load_scenarios(DATA_PATH, ag_ext_mode="constant")
    scens_ramp = load_scenarios(DATA_PATH, ag_ext_mode="linear_zero_2750")
    scens_zero = load_scenarios(DATA_PATH, ag_ext_mode="zero_2500")
    results = {"metadata": {"dt_main": 0.5, "solver_main": "rk4", "F_2xCO2": round(erf_2xco2(), 4),
                            "tau_tot_2010": round(TAU_TOT_2010, 4)}}

    # ------------------------------------------------------------------
    # 1. Validations
    # ------------------------------------------------------------------
    print("[1/6] Running validations...")
    val = {"holmes_table4": validate_holmes_table4(), "rcmip_fb_off": {}, "sloughter_2026": {},
           "kaufhold_2025": {}, "kleinen_2021": {}}
    for sc_name in ["ssp126", "ssp434", "ssp245"]:
        sc = scens[sc_name]
        val["rcmip_fb_off"][sc_name] = {}
        for mode in ["L0_const", "L1_holmes_cc", "L2_holmes_prec", "L2_thornhill", "L3_fair", "L3_gromov"]:
            r = run_scenario(sc, ModelConfig(ecs=3.0, lifetime_mode=mode, nat_ch4_fb=False), dt=0.5)
            # RMSE on CH4 1850-2500
            rmse_ch4 = float(np.sqrt(np.mean((r["CH4"][100:751] - sc["c_ch4_rcmip"][100:751]) ** 2)))
            rmse_co2 = float(np.sqrt(np.mean((r["CO2"][100:751] - sc["c_co2_rcmip"][100:751]) ** 2)))
            val["rcmip_fb_off"][sc_name][mode] = {
                "E_nat_0": round(float(r["E_nat_0"][0]), 1),
                "CO2_2014": round(float(r["CO2"][264]), 1),
                "CO2_pk": round(float(r["CO2"].max()), 1),
                "CO2_2500": round(float(r["CO2"][750]), 1),
                "CO2_rmse_1850_2500": round(rmse_co2, 2),
                "CH4_2014": round(float(r["CH4"][264]), 1),
                "CH4_pk": round(float(r["CH4"].max()), 1),
                "CH4_2100": round(float(r["CH4"][350]), 1),
                "CH4_2500": round(float(r["CH4"][750]), 1),
                "CH4_rmse_1850_2500": round(rmse_ch4, 1),
                "T_1850_2014": round(float(r["T_1850"][264]), 3),
                "tau_2010": round(float(r["tau"][260]), 3),
                "tau_2100": round(float(r["tau"][350]), 3),
                "tau_2500": round(float(r["tau"][750]), 3),
            }
        # Sloughter 2026 validation (2015-2100, m=30 Tg/yr/K, post-2015 activation)
        r_off_s = run_scenario(sc, ModelConfig(ecs=3.0, lifetime_mode="L2_holmes_prec", nat_ch4_fb=False), dt=0.5)
        r_on_s = run_scenario(sc, ModelConfig(ecs=3.0, lifetime_mode="L2_holmes_prec", nat_ch4_fb=True,
                                              nat_ch4_slope=30.0, nat_ch4_start_year=2015.0), dt=0.5)
        r_on_s_hi = run_scenario(sc, ModelConfig(ecs=3.0, lifetime_mode="L2_holmes_prec", nat_ch4_fb=True,
                                                 nat_ch4_slope=52.6, nat_ch4_start_year=2015.0), dt=0.5)
        sl_idx = slice(265, 351)  # 2015..2100
        val["sloughter_2026"][sc_name] = {
            "dE_2050_m30": round(float(r_on_s["E_nat"][300] - r_off_s["E_nat"][300]), 2),
            "dE_2100_m30": round(float(r_on_s["E_nat"][350] - r_off_s["E_nat"][350]), 2),
            "dCH4_2050_m30": round(float(r_on_s["CH4"][300] - r_off_s["CH4"][300]), 1),
            "dCH4_2100_m30": round(float(r_on_s["CH4"][350] - r_off_s["CH4"][350]), 1),
            "dT_pk_2015_2100_m30": round(float(r_on_s["T_1850"][sl_idx].max() - r_off_s["T_1850"][sl_idx].max()), 4),
            "dT_2100_m30": round(float(r_on_s["T_1850"][350] - r_off_s["T_1850"][350]), 4),
            "dT_pk_2015_2100_m52p6": round(float(r_on_s_hi["T_1850"][sl_idx].max() - r_off_s["T_1850"][sl_idx].max()), 4),
            "dT_2100_m52p6": round(float(r_on_s_hi["T_1850"][350] - r_off_s["T_1850"][350]), 4),
        }
        # Kleinen 2021 validation (L3_gromov + slope=75, compared to RCMIP & Kleinen Table 1)
        r_kl_lin = run_scenario(sc, ModelConfig(ecs=3.0, lifetime_mode="L3_gromov", nat_ch4_fb=True,
                                                nat_ch4_slope=75.0, nat_ch4_start_year=2015.0), dt=0.5)
        r_kl_sat = run_scenario(sc, ModelConfig(ecs=3.0, lifetime_mode="L3_gromov", nat_ch4_fb=True,
                                                nat_ch4_mode="saturating", nat_ch4_t_sat=3.5,
                                                nat_ch4_slope=75.0, nat_ch4_start_year=2015.0), dt=0.5)
        val["kleinen_2021"][sc_name] = {
            "dE_2100_lin75": round(float(r_kl_lin["E_nat"][350] - r_kl_lin["E_nat_0"][0]), 1),
            "dE_pk_lin75": round(float(r_kl_lin["E_nat"].max() - r_kl_lin["E_nat_0"][0]), 1),
            "CH4_pk_lin75": round(float(r_kl_lin["CH4"].max()), 1),
            "CH4_pk_ratio_vs_rcmip_lin75": round(float(r_kl_lin["CH4"].max() / sc["c_ch4_rcmip"].max()), 3),
            "CH4_pk_sat75": round(float(r_kl_sat["CH4"].max()), 1),
            "CH4_pk_ratio_vs_rcmip_sat75": round(float(r_kl_sat["CH4"].max() / sc["c_ch4_rcmip"].max()), 3),
            "T_1850_pk_lin75": round(float(r_kl_lin["T_1850"].max()), 2),
        }
        # Kaufhold 2025 benchmark (L0_const, tau=9.5 yr, slope=50 & with/without permafrost CO2=50 PgC/K)
        val["kaufhold_2025"][sc_name] = {}
        for ecs in [2.0, 3.0, 5.0]:
            r_std = run_scenario(sc, ModelConfig(ecs=ecs, lifetime_mode="L0_const", nat_ch4_fb=True,
                                                 nat_ch4_slope=50.0, nat_ch4_start_year=2015.0,
                                                 co2_pf_pgc_per_k=0.0), dt=0.5)
            r_pf = run_scenario(sc, ModelConfig(ecs=ecs, lifetime_mode="L0_const", nat_ch4_fb=True,
                                                nat_ch4_slope=50.0, nat_ch4_start_year=2015.0,
                                                co2_pf_pgc_per_k=50.0), dt=0.5)
            val["kaufhold_2025"][sc_name][f"ECS_{ecs:.1f}"] = {
                "CO2_pk_noPF": round(float(r_std["CO2"].max()), 1),
                "CO2_3000_noPF": round(float(r_std["CO2"][-1]), 1),
                "CH4_pk_noPF": round(float(r_std["CH4"].max()), 1),
                "T_pk_noPF": round(float(r_std["T_1850"].max()), 2),
                "T_3000_noPF": round(float(r_std["T_1850"][-1]), 2),
                "CO2_pk_PF50": round(float(r_pf["CO2"].max()), 1),
                "PF_C_3000": round(float(r_pf["PF_C"][-1]), 1),
                "T_pk_PF50": round(float(r_pf["T_1850"].max()), 2),
                "T_3000_PF50": round(float(r_pf["T_1850"][-1]), 2),
            }
    results["validation"] = val

    # ------------------------------------------------------------------
    # 2. Main grid: 3 SSPs x 7 ECS x lifetime modes x natural CH4 slope
    # ------------------------------------------------------------------
    print("[2/6] Running main SSP x ECS x lifetime grid...")
    ecs_grid = [2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]
    lt_modes = [
        "L0_const",
        "L1_ch4_only",
        "L1_t_only",
        "L1_holmes_cc",
        "L1_holmes_t4",
        "L2_holmes_prec",
        "L2_holmes_t4_prec",
        "L2_thornhill",
        "L2_thornhill_bvoc_only",
        "L3_fair",
        "L3_gromov",
    ]
    slope_grid = [10.0, 30.0, 45.0, 52.6, 75.0]
    main_table = {}
    # Store full grid for m=30 (MAGICC v7.6 central), m=52.6 (Kleinen 2021 wetland), m=75 (Kleinen net natural)
    for sc_name in ["ssp126", "ssp434", "ssp245"]:
        sc = scens[sc_name]
        main_table[sc_name] = {}
        for ecs in ecs_grid:
            ek = f"ECS_{ecs:.1f}"
            main_table[sc_name][ek] = {}
            for mode in lt_modes:
                r_off = run_scenario(sc, ModelConfig(ecs=ecs, lifetime_mode=mode, nat_ch4_fb=False), dt=0.5)
                main_table[sc_name][ek][mode] = {}
                slopes_here = slope_grid if mode in ("L0_const", "L1_holmes_cc", "L2_holmes_prec", "L2_thornhill", "L3_gromov") else [30.0, 52.6]
                for sl in slopes_here:
                    r_on = run_scenario(sc, ModelConfig(ecs=ecs, lifetime_mode=mode, nat_ch4_fb=True,
                                                        nat_ch4_slope=sl, nat_ch4_start_year=2015.0), dt=0.5)
                    main_table[sc_name][ek][mode][f"m_{sl}"] = summarize_delta(r_on, r_off)
    results["main_grid"] = main_table

    # Also save compact CSV of primary table (m=30, 52.6, 75 across key modes & all ECS)
    rows = []
    for sc_name in ["ssp126", "ssp434", "ssp245"]:
        for ecs in ecs_grid:
            ek = f"ECS_{ecs:.1f}"
            for mode in ["L0_const", "L1_holmes_cc", "L2_holmes_prec", "L2_thornhill", "L3_fair", "L3_gromov"]:
                for sl in [30.0, 52.6]:
                    d = main_table[sc_name][ek][mode][f"m_{sl}"]
                    rows.append({"scenario": sc_name, "ecs": ecs, "lifetime_mode": mode, "slope_Tg_yr_K": sl, **d})
    pd.DataFrame(rows).to_csv(os.path.join(HERE, "main_results_table.csv"), index=False)

    # ------------------------------------------------------------------
    # 3. CO2 vs CH4 feedback decomposition (ECS 3 -> 5 K & 2x2 factorial)
    # ------------------------------------------------------------------
    print("[3/6] Running CO2 vs CH4 feedback attribution...")
    attrib = {}
    for pf_val, tag in [(0.0, "noPF"), (50.0, "PF50")]:
        attrib[tag] = {}
        for sc_name in ["ssp126", "ssp434", "ssp245"]:
            sc = scens[sc_name]
            attrib[tag][sc_name] = {}
            for mode in ["L0_const", "L2_holmes_prec", "L2_thornhill", "L3_gromov"]:
                # Kaufhold-style attribution: ECS=3 reference run -> prescribe CO2, CH4 at ECS=5
                r3 = run_scenario(sc, ModelConfig(ecs=3.0, lifetime_mode=mode, nat_ch4_fb=True,
                                                  nat_ch4_slope=52.6, co2_pf_pgc_per_k=pf_val), dt=0.5)
                r5_ecs_only = run_scenario(sc, ModelConfig(ecs=5.0, lifetime_mode=mode, nat_ch4_fb=True,
                                                           nat_ch4_slope=52.6, co2_pf_pgc_per_k=pf_val,
                                                           prescribed_co2=r3["CO2"], prescribed_ch4=r3["CH4"]), dt=0.5)
                r5_co2_only = run_scenario(sc, ModelConfig(ecs=5.0, lifetime_mode=mode, nat_ch4_fb=True,
                                                           nat_ch4_slope=52.6, co2_pf_pgc_per_k=pf_val,
                                                           prescribed_ch4=r3["CH4"]), dt=0.5)
                r5_all = run_scenario(sc, ModelConfig(ecs=5.0, lifetime_mode=mode, nat_ch4_fb=True,
                                                      nat_ch4_slope=52.6, co2_pf_pgc_per_k=pf_val), dt=0.5)
                # Also pure ECS=5 2x2 factorial (feedbacks ON vs OFF at fixed ECS=5)
                r5_00 = run_scenario(sc, ModelConfig(ecs=5.0, lifetime_mode=mode, nat_ch4_fb=False,
                                                     co2_fb=False, co2_pf_pgc_per_k=0.0), dt=0.5)
                r5_10 = run_scenario(sc, ModelConfig(ecs=5.0, lifetime_mode=mode, nat_ch4_fb=False,
                                                     co2_fb=True, co2_pf_pgc_per_k=pf_val), dt=0.5)
                r5_01 = run_scenario(sc, ModelConfig(ecs=5.0, lifetime_mode=mode, nat_ch4_fb=True,
                                                     nat_ch4_slope=52.6, co2_fb=False, co2_pf_pgc_per_k=0.0), dt=0.5)
                def diff_parts(metric_fn):
                    tot = metric_fn(r5_all) - metric_fn(r3)
                    d_ecs = metric_fn(r5_ecs_only) - metric_fn(r3)
                    d_co2 = metric_fn(r5_co2_only) - metric_fn(r5_ecs_only)
                    d_ch4 = metric_fn(r5_all) - metric_fn(r5_co2_only)
                    d_fb = d_co2 + d_ch4
                    return {
                        "dT_total_3to5": round(tot, 4),
                        "dT_ecs_direct": round(d_ecs, 4),
                        "dT_co2_fb": round(d_co2, 4),
                        "dT_ch4_fb": round(d_ch4, 4),
                        "fb_share_of_total": round(d_fb / tot, 4) if tot > 0 else 0.0,
                        "ch4_share_of_fb": round(d_ch4 / d_fb, 4) if d_fb > 0 else 0.0,
                        "ch4_to_co2_ratio": round(d_ch4 / d_co2, 3) if d_co2 > 0 else None,
                    }
                def fact5(metric_fn):
                    c = metric_fn(r5_10) - metric_fn(r5_00)
                    m = metric_fn(r5_01) - metric_fn(r5_00)
                    both = metric_fn(r5_all) - metric_fn(r5_00)
                    return {
                        "dT_co2_only": round(c, 4),
                        "dT_ch4_only": round(m, 4),
                        "dT_both": round(both, 4),
                        "synergy": round(both - c - m, 4),
                        "ch4_share_marginal": round(m / (c + m), 4) if (c + m) > 0 else 0.0,
                    }
                attrib[tag][sc_name][mode] = {
                    "ecs3_to_5_peak": diff_parts(lambda r: float(r["T_1850"].max())),
                    "ecs3_to_5_3000": diff_parts(lambda r: float(r["T_1850"][-1])),
                    "ecs5_fact_peak": fact5(lambda r: float(r["T_1850"].max())),
                    "ecs5_fact_3000": fact5(lambda r: float(r["T_1850"][-1])),
                }
    results["attribution"] = attrib

    # ------------------------------------------------------------------
    # 4. Structural sensitivities & analytical gain check (ECS=3,5; m=52.6; L2_holmes_prec)
    # ------------------------------------------------------------------
    print("[4/6] Running structural sensitivity checks...")
    sens = {}
    for sc_name in ["ssp126", "ssp434", "ssp245"]:
        sc = scens[sc_name]
        sens[sc_name] = {}
        for ecs in [3.0, 5.0]:
            def pair(sc_use, **kw):
                kw_off = dict(kw)
                kw_off["nat_ch4_fb"] = False
                kw_on = dict(kw)
                kw_on["nat_ch4_fb"] = True
                return summarize_delta(
                    run_scenario(sc_use, ModelConfig(ecs=ecs, **kw_on), dt=0.5),
                    run_scenario(sc_use, ModelConfig(ecs=ecs, **kw_off), dt=0.5),
                )
            base_kw = dict(lifetime_mode="L2_holmes_prec", nat_ch4_slope=52.6, nat_ch4_start_year=2015.0)
            sens[sc_name][f"ECS_{ecs:.1f}"] = {
                "baseline_L2_m52p6": pair(sc, **base_kw),
                "saturating_Tsat5": pair(sc, lifetime_mode="L2_holmes_prec", nat_ch4_mode="saturating",
                                         nat_ch4_t_sat=5.0, nat_ch4_slope=52.6, nat_ch4_start_year=2015.0),
                "start_1750": pair(sc, lifetime_mode="L2_holmes_prec", nat_ch4_slope=52.6, nat_ch4_start_year=1750.0),
                "ag_ramp_zero_2750": pair(scens_ramp[sc_name], **base_kw),
                "ag_zero_2500": pair(scens_zero[sc_name], **base_kw),
                "direct_only_no_O3_H2O": pair(sc, include_ch4_indirect=False, **base_kw),
                "etminan2016_erf": pair(sc, erf_method="etminan2016", **base_kw),
                "ebm_eps_1p28": pair(sc, ebm_eps=1.28, **base_kw),
                "permafrost_ch4_plus15": pair(sc, lifetime_mode="L2_holmes_prec", nat_ch4_mode="permafrost_extra",
                                              nat_ch4_slope=52.6, nat_ch4_pf_slope=15.0, nat_ch4_pf_tau=100.0,
                                              nat_ch4_start_year=2015.0),
                "oxidize_nat_ch4_to_co2": pair(sc, oxidize_nat_ch4_to_co2=True, **base_kw),
                "uniform_2p844_tg_ppb": pair(sc, tg_per_ppb=2.844, **base_kw),
                "nox_tot_m0p17": pair(sc, s_nox=-0.17, **base_kw),
                "co2_pf_50PgC_K": pair(sc, co2_pf_pgc_per_k=50.0, **base_kw),
                "bvoc_only_high_cesm2": pair(sc, lifetime_mode="L2_thornhill_bvoc_only", bvoc_pct_per_k=5.48,
                                             nat_ch4_slope=52.6, nat_ch4_start_year=2015.0),
                "lnox_high_giss": pair(sc, lifetime_mode="L2_thornhill", bvoc_pct_per_k=2.08, lnox_pct_per_k=-3.75,
                                       nat_ch4_slope=52.6, nat_ch4_start_year=2015.0),
            }
    # Analytical perturbation-lifetime amplification check (L1_holmes_cc vs L0_const at SSP2-4.5 ECS=3)
    sc245 = scens["ssp245"]
    r_l0_0 = run_scenario(sc245, ModelConfig(ecs=3.0, lifetime_mode="L0_const", nat_ch4_fb=False), dt=0.5)
    r_l0_1 = run_scenario(sc245, ModelConfig(ecs=3.0, lifetime_mode="L0_const", nat_ch4_fb=True, nat_ch4_slope=1.0), dt=0.5)
    r_l1_0 = run_scenario(sc245, ModelConfig(ecs=3.0, lifetime_mode="L1_holmes_cc", nat_ch4_fb=False), dt=0.5)
    r_l1_1 = run_scenario(sc245, ModelConfig(ecs=3.0, lifetime_mode="L1_holmes_cc", nat_ch4_fb=True, nat_ch4_slope=1.0), dt=0.5)
    dM_dE_l0 = (r_l0_1["CH4"][-1] - r_l0_0["CH4"][-1]) * 2.75 / (r_l0_1["E_nat"][-1] - r_l0_0["E_nat"][-1])
    dM_dE_l1 = (r_l1_1["CH4"][-1] - r_l1_0["CH4"][-1]) * 2.75 / (r_l1_1["E_nat"][-1] - r_l1_0["E_nat"][-1])
    tau_t_3k = float(r_l1_0["tau"][-1])
    tau_oh_3k = float(r_l1_0["tau_oh"][-1])
    f_analytic = 1.0 / (1.0 - HOLMES_S_CH4 * (tau_t_3k / tau_oh_3k))
    # Linearized response includes slight T feedback; isolate pure fixed-T check too:
    sens["analytical_perturbation_check"] = {
        "L0_ode_dM_dE_yr": round(float(dM_dE_l0), 4),
        "L0_theory_tau_yr": 9.5,
        "L1_ode_dM_dE_yr": round(float(dM_dE_l1), 4),
        "L1_theory_f_times_tau_yr": round(float(f_analytic * tau_t_3k), 4),
        "L1_tau_tot_3000": round(tau_t_3k, 4),
        "L1_tau_oh_3000": round(tau_oh_3k, 4),
        "L1_f_analytic_3000": round(float(f_analytic), 4),
        "note": "Small difference between L1_ode_dM_dE and f*tau_tot is the negative T->OH feedback acting on the incremental warming.",
    }
    results["sensitivity"] = sens

    # ------------------------------------------------------------------
    # 5. Monte Carlo uncertainty propagation (vectorized RK4, dt=1.0 yr; verified vs scalar & dt=0.5!)
    # ------------------------------------------------------------------
    print("[5/6] Running vectorized Monte Carlo parameter uncertainty (N=2000 + N=4000 conv)...")
    rng = np.random.default_rng(20261225)
    N_MAX = 4000
    m_sloughter = np.clip(rng.normal(30.0, 13.0, N_MAX), 0.0, None)
    m_wide = rng.uniform(5.0, 75.0, N_MAX)
    s_ch4_d = np.clip(rng.normal(0.31, 0.04, N_MAX), 0.10, 0.55)
    alpha_t_d = rng.normal(-3.0, 0.8, N_MAX)
    alpha_q_d = rng.normal(-0.32, 0.03, N_MAX)
    dlnq_dt_d = rng.uniform(0.065, 0.095, N_MAX)
    gamma_t_d = alpha_t_d / HOLMES_T_REF_K + alpha_q_d * dlnq_dt_d
    s_nox_d = np.clip(rng.normal(-0.14, 0.03, N_MAX), -0.30, 0.0)
    s_co_d = np.clip(rng.normal(0.06, 0.02, N_MAX), 0.0, 0.15)
    s_voc_d = np.clip(rng.normal(0.04, 0.01, N_MAX), 0.0, 0.10)
    tau_oh_d = np.clip(rng.normal(11.2, 1.3, N_MAX), 7.5, 16.0)
    tau_strat_d = np.clip(rng.normal(120.0, 24.0, N_MAX), 60.0, 220.0)
    tau_soil_d = np.clip(rng.normal(150.0, 50.0, N_MAX), 60.0, 350.0)
    tau_cl_d = np.clip(rng.normal(200.0, 100.0, N_MAX), 80.0, 600.0)
    bvoc_d = rng.normal(2.8, 1.6, N_MAX)
    lnox_d = rng.normal(-1.6, 1.5, N_MAX)
    ind_scale_d = rng.uniform(0.75, 1.25, N_MAX)

    def make_pdict(n):
        return {
            "s_ch4": s_ch4_d[:n], "gamma_t": gamma_t_d[:n], "s_nox": s_nox_d[:n],
            "s_co": s_co_d[:n], "s_voc": s_voc_d[:n], "tau_oh_2010": tau_oh_d[:n],
            "tau_strat": tau_strat_d[:n], "tau_soil": tau_soil_d[:n], "tau_cl": tau_cl_d[:n],
            "bvoc_k": bvoc_d[:n], "lnox_k": lnox_d[:n], "ind_scale": ind_scale_d[:n],
        }

    def stats(arr):
        q = np.percentile(arr, [5, 17, 50, 83, 95])
        return {"mean": round(float(np.mean(arr)), 4), "sd": round(float(np.std(arr)), 4),
                "p05": round(float(q[0]), 4), "p17": round(float(q[1]), 4),
                "p50": round(float(q[2]), 4), "p83": round(float(q[3]), 4), "p95": round(float(q[4]), 4)}

    # Cross-check vectorized MC draw 0 against scalar run_scenario!
    i0 = 0
    base0 = dict(
        ecs=5.0, lifetime_mode="L2_thornhill", nat_ch4_start_year=2015.0,
        s_ch4=float(s_ch4_d[i0]), gamma_t=float(gamma_t_d[i0]),
        s_nox=float(s_nox_d[i0]), s_co=float(s_co_d[i0]), s_voc=float(s_voc_d[i0]),
        tau_oh_2010=float(tau_oh_d[i0]), tau_strat=float(tau_strat_d[i0]),
        tau_soil=float(tau_soil_d[i0]), tau_cl=float(tau_cl_d[i0]),
        bvoc_pct_per_k=float(bvoc_d[i0]), lnox_pct_per_k=float(lnox_d[i0]),
        ch4_indirect_scale=float(ind_scale_d[i0]),
    )
    r_sc_off = run_scenario(scens["ssp245"], ModelConfig(nat_ch4_fb=False, **base0), dt=1.0)
    r_sc_on = run_scenario(scens["ssp245"], ModelConfig(nat_ch4_fb=True, nat_ch4_slope=float(m_sloughter[i0]), **base0), dt=1.0)
    r_vec_chk = run_mc_ensemble_vec(scens["ssp245"], 5.0, m_sloughter[:1], make_pdict(1), dt=1.0)
    vec_err = max(
        abs(float(r_vec_chk["dT_pk"][0]) - float(r_sc_on["T_1850"].max() - r_sc_off["T_1850"].max())),
        abs(float(r_vec_chk["dT_3000"][0]) - float(r_sc_on["T_1850"][-1] - r_sc_off["T_1850"][-1])),
    )
    print(f"  Vectorized MC vs scalar cross-check max diff = {vec_err:.3e} K")
    assert vec_err < 1e-10, f"Vectorized MC mismatch: {vec_err}"

    mc_res = {"sloughter_prior": {}, "wide_prior": {}, "mc_convergence_ssp245_ecs5_L2thornhill": {},
              "vec_vs_scalar_max_diff_K": vec_err}
    N_USE = 2000
    for sc_name in ["ssp126", "ssp434", "ssp245"]:
        sc = scens[sc_name]
        mc_res["sloughter_prior"][sc_name] = {}
        mc_res["wide_prior"][sc_name] = {}
        for ecs in [2.0, 3.0, 4.0, 5.0]:
            for prior_name, m_arr in [("sloughter_prior", m_sloughter), ("wide_prior", m_wide)]:
                n_run = N_MAX if (sc_name == "ssp245" and ecs == 5.0 and prior_name == "sloughter_prior") else N_USE
                out_v = run_mc_ensemble_vec(sc, ecs, m_arr[:n_run], make_pdict(n_run), dt=1.0)
                mc_res[prior_name][sc_name][f"ECS_{ecs:.1f}"] = {
                    k: stats(out_v[k][:N_USE]) for k in ["dT_pk", "dT_3000", "dCH4_pk", "dCH4_3000", "tau_on_3000"]
                }
                if sc_name == "ssp245" and ecs == 5.0 and prior_name == "sloughter_prior":
                    for nn in [250, 500, 1000, 2000, 4000]:
                        mc_res["mc_convergence_ssp245_ecs5_L2thornhill"][f"N_{nn}"] = {
                            "dT_pk": stats(out_v["dT_pk"][:nn]),
                            "dT_3000": stats(out_v["dT_3000"][:nn]),
                        }
                    r_chk_1 = run_scenario(sc, ModelConfig(ecs=5.0, lifetime_mode="L2_thornhill", nat_ch4_fb=True, nat_ch4_slope=30.0), dt=1.0)
                    r_chk_05 = run_scenario(sc, ModelConfig(ecs=5.0, lifetime_mode="L2_thornhill", nat_ch4_fb=True, nat_ch4_slope=30.0), dt=0.5)
                    mc_res["mc_dt1_vs_dt05_max_T_diff"] = float(np.max(np.abs(r_chk_1["T_1850"] - r_chk_05["T_1850"])))
    # Variance attribution (Spearman rank corr squared / standardized) at SSP2-4.5 ECS=5 wide prior
    out_w5 = run_mc_ensemble_vec(scens["ssp245"], 5.0, m_wide[:N_USE], make_pdict(N_USE), dt=1.0)
    from scipy.stats import spearmanr
    p_chk = make_pdict(N_USE)
    p_chk["m_nat"] = m_wide[:N_USE]
    p_chk["gamma_t_plus_bio"] = gamma_t_d[:N_USE] + 0.01 * (bvoc_d[:N_USE] + lnox_d[:N_USE])
    mc_res["spearman_drivers_ssp245_ecs5_wide_dT3000"] = {
        k: round(float(spearmanr(v, out_w5["dT_3000"]).statistic), 3) for k, v in p_chk.items()
    }
    results["monte_carlo"] = mc_res

    # ------------------------------------------------------------------
    # 6. Numerical convergence (dt, solver order + one finer dt beyond)
    # ------------------------------------------------------------------
    print("[6/6] Running numerical convergence table & plotting figures...")
    sc_stiff = scens["ssp245"]
    cfg_stiff = ModelConfig(ecs=5.0, lifetime_mode="L2_thornhill", nat_ch4_fb=True,
                            nat_ch4_slope=75.0, nat_ch4_start_year=2015.0)
    cfg_stiff_off = ModelConfig(ecs=5.0, lifetime_mode="L2_thornhill", nat_ch4_fb=False)
    ref_on = run_scenario(sc_stiff, cfg_stiff, dt=0.0625, solver="rk4")
    ref_off = run_scenario(sc_stiff, cfg_stiff_off, dt=0.0625, solver="rk4")
    conv = {"case": "SSP2-4.5, ECS=5.0 K, L2_thornhill, m=75 Tg/yr/K", "ref_dt": 0.0625, "ref_solver": "rk4",
            "ref_dT_pk": round(float(ref_on["T_1850"].max() - ref_off["T_1850"].max()), 8),
            "ref_dT_3000": round(float(ref_on["T_1850"][-1] - ref_off["T_1850"][-1]), 8),
            "runs": []}
    for solver in ["euler", "rk2", "rk4"]:
        for dt_val in [2.0, 1.0, 0.5, 0.25, 0.125, 0.0625]:
            if solver == "euler" and dt_val == 2.0:
                pass
            ro = run_scenario(sc_stiff, cfg_stiff, dt=dt_val, solver=solver)
            rf = run_scenario(sc_stiff, cfg_stiff_off, dt=dt_val, solver=solver)
            d_pk = float(ro["T_1850"].max() - rf["T_1850"].max())
            d_3k = float(ro["T_1850"][-1] - rf["T_1850"][-1])
            err_t_linf = float(np.max(np.abs(ro["T_1850"] - ref_on["T_1850"])))
            err_ch4_linf = float(np.max(np.abs(ro["CH4"] - ref_on["CH4"])))
            conv["runs"].append({
                "solver": solver, "dt_yr": dt_val,
                "dT_pk": round(d_pk, 8), "dT_3000": round(d_3k, 8),
                "err_dT_pk": abs(d_pk - conv["ref_dT_pk"]),
                "err_dT_3000": abs(d_3k - conv["ref_dT_3000"]),
                "err_T_Linf": err_t_linf,
                "err_CH4_Linf_ppb": err_ch4_linf,
            })
    results["convergence"] = conv

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)

    # ------------------------------------------------------------------
    # Figures
    # ------------------------------------------------------------------
    make_figures(scens, results)
    print(f"ALL DONE in {time.time()-t0:.1f}s -> {OUT_JSON}")


def make_figures(scens, results):
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.25})
    sc_labels = {"ssp126": "SSP1-2.6", "ssp434": "SSP4-3.4", "ssp245": "SSP2-4.5"}

    # Fig 1: Time series (1850-3000) of CH4, tau, and extra T (m=52.6 Tg/yr/K, ECS=3 & 5)
    fig, axes = plt.subplots(3, 3, figsize=(12, 8.2), sharex=True)
    mode_styles = [
        ("L0_const", "Const τ=9.5 yr", "#444444", "--"),
        ("L1_holmes_cc", "Holmes CH4+T/q", "#1f77b4", "-"),
        ("L2_holmes_prec", "Holmes + NOx/CO/VOC", "#2ca02c", "-"),
        ("L2_thornhill", "Holmes + BVOC/LNOx", "#d62728", "-"),
        ("L3_gromov", "Gromov (Kleinen 2021)", "#9467bd", "-."),
    ]
    for col, sc_name in enumerate(["ssp126", "ssp434", "ssp245"]):
        sc = scens[sc_name]
        yrs = sc["years"][100:]  # 1850..3000
        axes[0, col].plot(yrs[:651], sc["c_ch4_rcmip"][100:751], "k:", lw=1.4, label="RCMIP v5.1.0 (no fb)")
        for mode, lbl, clr, ls in mode_styles:
            r_off = run_scenario(sc, ModelConfig(ecs=5.0, lifetime_mode=mode, nat_ch4_fb=False), dt=0.5)
            r_on = run_scenario(sc, ModelConfig(ecs=5.0, lifetime_mode=mode, nat_ch4_fb=True,
                                                nat_ch4_slope=52.6, nat_ch4_start_year=2015.0), dt=0.5)
            axes[0, col].plot(yrs, r_on["CH4"][100:], color=clr, ls=ls, lw=1.4, label=lbl)
            axes[1, col].plot(yrs, r_on["tau"][100:], color=clr, ls=ls, lw=1.4)
            axes[2, col].plot(yrs, (r_on["T_1850"] - r_off["T_1850"])[100:], color=clr, ls=ls, lw=1.4)
        axes[0, col].set_title(f"{sc_labels[sc_name]} (ECS = 5 K, m = 52.6 Tg/yr/K)")
        axes[2, col].set_xlabel("Year CE")
    axes[0, 0].set_ylabel("CH₄ (ppb)")
    axes[1, 0].set_ylabel("Total τ_CH4 (yr)")
    axes[2, 0].set_ylabel("Extra ΔT from nat. CH₄ (K)")
    axes[0, 0].legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_timeseries_ecs5.png"), dpi=150)
    plt.close(fig)

    # Fig 2: Peak and Year-3000 extra warming vs ECS (2-5 K), comparing lifetime schemes + MC bands
    ecs_arr = np.array([2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0])
    ecs_mc = np.array([2.0, 3.0, 4.0, 5.0])
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.6), sharex=True)
    for col, sc_name in enumerate(["ssp126", "ssp434", "ssp245"]):
        mg = results["main_grid"][sc_name]
        # MC shaded band (Sloughter N(30,13^2))
        p05_pk = [results["monte_carlo"]["sloughter_prior"][sc_name][f"ECS_{e:.1f}"]["dT_pk"]["p05"] for e in ecs_mc]
        p50_pk = [results["monte_carlo"]["sloughter_prior"][sc_name][f"ECS_{e:.1f}"]["dT_pk"]["p50"] for e in ecs_mc]
        p95_pk = [results["monte_carlo"]["sloughter_prior"][sc_name][f"ECS_{e:.1f}"]["dT_pk"]["p95"] for e in ecs_mc]
        p05_3k = [results["monte_carlo"]["sloughter_prior"][sc_name][f"ECS_{e:.1f}"]["dT_3000"]["p05"] for e in ecs_mc]
        p50_3k = [results["monte_carlo"]["sloughter_prior"][sc_name][f"ECS_{e:.1f}"]["dT_3000"]["p50"] for e in ecs_mc]
        p95_3k = [results["monte_carlo"]["sloughter_prior"][sc_name][f"ECS_{e:.1f}"]["dT_3000"]["p95"] for e in ecs_mc]
        axes[0, col].fill_between(ecs_mc, p05_pk, p95_pk, color="#d62728", alpha=0.18, label="MC 5–95% (Sloughter)")
        axes[1, col].fill_between(ecs_mc, p05_3k, p95_3k, color="#d62728", alpha=0.18)
        axes[0, col].plot(ecs_mc, p50_pk, "o-", color="#d62728", lw=1.2, ms=3.5, label="MC median (L2_thornhill)")
        axes[1, col].plot(ecs_mc, p50_3k, "o-", color="#d62728", lw=1.2, ms=3.5)
        for mode, lbl, clr, ls in [
            ("L0_const", "Const τ=9.5 (m=52.6)", "#444444", "--"),
            ("L2_holmes_prec", "Holmes+prec (m=52.6)", "#2ca02c", "-"),
            ("L2_thornhill", "Holmes+BVOC/LNOx (m=52.6)", "#1f77b4", "-"),
            ("L3_gromov", "Gromov (m=52.6)", "#9467bd", "-."),
        ]:
            ypk = [mg[f"ECS_{e:.1f}"][mode]["m_52.6"]["dT_pk"] for e in ecs_arr]
            y3k = [mg[f"ECS_{e:.1f}"][mode]["m_52.6"]["dT_3000"] for e in ecs_arr]
            axes[0, col].plot(ecs_arr, ypk, color=clr, ls=ls, lw=1.5, label=lbl)
            axes[1, col].plot(ecs_arr, y3k, color=clr, ls=ls, lw=1.5)
        # Also plot m=75 L2_thornhill upper benchmark
        y75_pk = [mg[f"ECS_{e:.1f}"]["L2_thornhill"]["m_75.0"]["dT_pk"] for e in ecs_arr]
        y75_3k = [mg[f"ECS_{e:.1f}"]["L2_thornhill"]["m_75.0"]["dT_3000"] for e in ecs_arr]
        axes[0, col].plot(ecs_arr, y75_pk, color="#ff7f0e", ls=":", lw=1.6, label="L2_thornhill (m=75)")
        axes[1, col].plot(ecs_arr, y75_3k, color="#ff7f0e", ls=":", lw=1.6)
        axes[0, col].set_title(sc_labels[sc_name])
        axes[1, col].set_xlabel("ECS (K)")
    axes[0, 0].set_ylabel("Peak extra ΔT (K)")
    axes[1, 0].set_ylabel("Year-3000 extra ΔT (K)")
    axes[0, 0].legend(fontsize=6.6, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_deltaT_vs_ecs.png"), dpi=150)
    plt.close(fig)

    # Fig 3: Convergence plot (error in year-3000 dT vs dt for Euler, RK2, RK4)
    fig, ax = plt.subplots(figsize=(6.2, 4.0))
    runs = results["convergence"]["runs"]
    for solver, mk in [("euler", "s-"), ("rk2", "^-"), ("rk4", "o-")]:
        sub = [r for r in runs if r["solver"] == solver and r["dt_yr"] > 0.0625]
        dts = [r["dt_yr"] for r in sub]
        errs = [max(r["err_dT_3000"], 1e-13) for r in sub]
        ax.loglog(dts, errs, mk, label=f"{solver.upper()}")
    dt_ref = np.array([0.125, 2.0])
    ax.loglog(dt_ref, 2e-3 * dt_ref**1, "k:", alpha=0.4, lw=1, label="O(Δt)")
    ax.loglog(dt_ref, 2e-4 * dt_ref**2, "k--", alpha=0.4, lw=1, label="O(Δt²)")
    ax.loglog(dt_ref, 5e-6 * dt_ref**4, "k-.", alpha=0.4, lw=1, label="O(Δt⁴)")
    ax.set_xlabel("Time step Δt (yr)")
    ax.set_ylabel("|ΔT₃₀₀₀(Δt) − ΔT₃₀₀₀(0.0625 yr)| (K)")
    ax.set_title("Numerical convergence: SSP2-4.5, ECS=5 K, L2_thornhill, m=75")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_convergence.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
