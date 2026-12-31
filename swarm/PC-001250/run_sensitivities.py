#!/usr/bin/env python3
"""
Standalone reproducible sensitivity suite for PC-001250:
  1. Exact 2025->2026 natural-forcing step-drop (-0.25214 W m^-2: solar
     +0.10487->+0.01, volcanic +0.15727->0.0) test on P0_zero_all, P1_nz_co2_only,
     P2/P3/P4/P4b/P5/P6/P7a/P7b (coupled post-2025 + exact linear EBM step),
     plus pure P0 - P1 difference.
  2. Exact 2015-2024 climate-mean aerosol mask removal (quantifying actual 2025.5
     step removed in existing aer_baseline="2015_2024" run vs removing the full
     2015-2024 climate-mean aerosol forcing, both with and without -0.252 drop).
  3. Matched contrails (con_scale) counterfactual for P8_ssp1vl_frozen_aer at 2046.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 -u run_sensitivities.py
"""
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_aerosol_nz as rz

DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "sensitivity_outputs.json")


def run_post2025_coupled(years, em, hal_scale, lu_scale, con_scale, inp, prior,
                         hist_cache, sol_fut=0.01, vol_fut=0.0, aer_baseline="2025",
                         extra_aer_fut_Wm2=0.0, substeps=2):
    """Exact coupled 2026-2120 continuation from hist_cache with configurable
    post-2025 solar, volcanic, and extra aerosol step (e.g., removing full
    2015-2024 mean aerosol mask instead of 2025.5 low-fire value)."""
    N = len(prior["lam"])
    n_yr = len(years)
    i25 = int(np.where(years == 2025)[0][0])
    i26 = i25 + 1
    dt = 1.0 / substeps

    eb = inp["erf_best"]
    dE = {k: em[k] - em[k][0] for k in rz.SLCF_KEYS}
    ari_raw = sum(rz.ARI_EFF[k] * dE[k] for k in ("Sulfur", "BC", "OC", "NH3", "NOx", "VOC"))
    o3_prec_raw = sum(rz.O3_EFF[k] * dE[k] for k in ("NOx", "VOC", "CO"))
    s_so2 = prior["aci_s_so2"]
    if aer_baseline == "2025":
        ari_ref_raw = ari_raw[i25]
        aci_ref_term = np.log(np.maximum(1.0 + s_so2 * dE["Sulfur"][i25] + rz.ACI_S_BC_DEF * dE["BC"][i25] + rz.ACI_S_OC_DEF * dE["OC"][i25], 1e-6))
    elif aer_baseline == "2015_2024":
        ari_ref_raw = float(np.mean(ari_raw[i25 - 10:i25]))
        aci_ref_term = np.mean([
            np.log(np.maximum(1.0 + s_so2 * dE["Sulfur"][t] + rz.ACI_S_BC_DEF * dE["BC"][t] + rz.ACI_S_OC_DEF * dE["OC"][t], 1e-6))
            for t in range(i25 - 10, i25)
        ], axis=0)
    else:
        raise ValueError(aer_baseline)

    ari_fut_scale = prior["erf_ari_25"] / ari_ref_raw
    aci_fut_beta = prior["erf_aci_25"] / aci_ref_term

    p11, p12, p21, p22, q1, q2 = rz.build_ebm2_transitions(
        prior["lam"], prior["gam"], prior["C_ml"], prior["C_deep"], prior["eps"], dt=dt
    )

    t1 = hist_cache["t1"].copy()
    t2 = hist_cache["t2"].copy()
    co2_boxes = hist_cache["co2_boxes"].copy()
    co2_cum = hist_cache["co2_cum"].copy()
    ch4_air = hist_cache["ch4_air"].copy()
    n2o_air = hist_cache["n2o_air"].copy()
    T_1850_1900 = hist_cache["T_1850_1900"]
    T_2025 = hist_cache["T_2025"]
    co2_scale = hist_cache["co2_scale_to_igcc"]
    ch4_scale = hist_cache["ch4_scale_to_igcc"]
    n2o_scale = hist_cache["n2o_scale_to_igcc"]
    o3_prec_scale = hist_cache["o3_prec_scale"]
    h2o_scale = hist_cache["h2o_scale"]

    T_fut = np.zeros((N, n_yr - i26), dtype=float)
    for k in range(i26, n_yr):
        e_co2 = em["CO2 FFI"][k] + em["CO2 AFOLU"][k]
        e_ch4 = em["CH4"][k]
        e_n2o = em["N2O"][k]
        for _ in range(substeps):
            G_air = np.sum(co2_boxes, axis=1)
            alpha_c = rz.build_co2_alpha_approx(co2_cum, G_air, t1, r0=prior["iirf_r0"], ru=prior["iirf_ru"], rT=prior["iirf_rT"])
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

            F_co2 = rz.erf_co2_m2020(C_co2, rz.CO2_CREF, C_n2o) * co2_scale
            F_ch4 = rz.erf_ch4_m2020(C_ch4, rz.CH4_CREF, C_n2o) * ch4_scale
            F_n2o = rz.erf_n2o_m2020(C_n2o, rz.N2O_CREF, C_co2, C_ch4) * n2o_scale
            F_ari = ari_raw[k] * ari_fut_scale
            aci_term_k = np.log(np.maximum(1.0 + s_so2 * dE["Sulfur"][k] + rz.ACI_S_BC_DEF * dE["BC"][k] + rz.ACI_S_OC_DEF * dE["OC"][k], 1e-6))
            F_aci = aci_term_k * aci_fut_beta
            F_aer = F_ari + F_aci + extra_aer_fut_Wm2
            F_o3 = rz.CH4_O3_RE * (C_ch4 - rz.CH4_C0) * prior["fs_o3"] + o3_prec_raw[k] * o3_prec_scale
            F_h2o = rz.CH4_H2O_RE * (C_ch4 - rz.CH4_C0) * h2o_scale
            F_hal = eb["halogen"][-1] * hal_scale[k] * prior["fs_other"]
            F_lu = eb["land_use"][-1] * lu_scale[k] * prior["fs_other"]
            F_con = eb["contrails"][-1] * con_scale[k] * prior["fs_other"]
            bc_frac = max(0.0, dE["BC"][k] / max(dE["BC"][i25], 1e-6))
            F_lap = eb["BC_on_snow"][-1] * bc_frac * prior["fs_other"]
            F_tot = F_co2 + F_ch4 + F_n2o + F_aer + F_o3 + F_h2o + F_hal + F_lu + F_con + F_lap + sol_fut + vol_fut

            nt1 = p11 * t1 + p12 * t2 + q1 * F_tot
            nt2 = p21 * t1 + p22 * t2 + q2 * F_tot
            t1, t2 = nt1, nt2
        T_fut[:, k - i26] = t1

    return {
        "T_2025": T_2025 - T_1850_1900,
        "T_fut_rel": T_fut - T_1850_1900[:, None],
        "dT_fut": T_fut - T_2025[:, None],
    }


def main():
    t0 = time.time()
    inp = json.load(open(os.path.join(DATA_DIR, "igcc2025_fair_inputs.json")))
    cmip_fits = inp["cmip6_2layer_fits"]
    N = 200_000
    years, base_em = rz.build_emissions_arrays(inp, end_yr=2120)
    years_fut = years[years >= 2026]
    prior = rz.sample_prior(N, cmip_fits, seed=20261225)

    eb = inp["erf_best"]
    sol_25 = float(eb["solar"][-1])
    vol_25 = float(eb["volcanic"][-1])
    dF_nat_drop = (0.01 + 0.0) - (sol_25 + vol_25)
    aer_25_csv = float(eb["aerosol"][-1])
    aer_1524_csv = float(np.mean(eb["aerosol"][-11:-1]))
    bb_offset = aer_25_csv - aer_1524_csv  # +0.10345 W m^-2 (2025 less negative than 2015-2024 mean)
    print(f"sol_25={sol_25:+.5f}, vol_25={vol_25:+.5f}, dF_nat_drop={dF_nat_drop:+.5f} W m^-2")
    print(f"aer_25_csv={aer_25_csv:+.5f}, aer_1524_csv={aer_1524_csv:+.5f}, bb_offset={bb_offset:+.5f} W m^-2")

    # 1. Build primary end-2025 state & C2 weights (identical to run_aerosol_nz.py!)
    em_p0, hal_p0, lu_p0, con_p0 = rz.make_pathway_emissions(years, base_em, inp, "P0_zero_all")
    res_p0 = rz.simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, substeps=2)
    w_c2, ess_c2 = rz.compute_weights(res_p0, prior, mode="C2_IGCC2025_full")
    hc = res_p0["hist_cache"]

    # Exact linear 2-layer EBM step response to +|dF_nat_drop| (+0.25214 W m^-2)
    p11, p12, p21, p22, q1, q2 = rz.build_ebm2_transitions(
        prior["lam"], prior["gam"], prior["C_ml"], prior["C_deep"], prior["eps"], dt=0.5
    )
    t1 = np.zeros(N); t2 = np.zeros(N)
    step_T = np.zeros((N, 50))
    for k in range(50):
        for _ in range(2):
            nt1 = p11 * t1 + p12 * t2 + q1 * (-dF_nat_drop)
            nt2 = p21 * t1 + p22 * t2 + q2 * (-dF_nat_drop)
            t1, t2 = nt1, nt2
        step_T[:, k] = t1
    step_resp = {f"yr_{dy}": rz.w_quantiles(step_T[:, dy - 1], w_c2) for dy in [1, 3, 5, 10, 20, 30, 50]}
    print("Exact EBM2 step response to +0.25214 W m^-2 (median):",
          {k: round(v["p50"], 4) for k, v in step_resp.items()})

    # Coupled P0 & P1 holding 2025 sol+volc constant (eliminating the -0.25214 W m^-2 drop)
    res_p0_hold = run_post2025_coupled(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, hc, sol_fut=sol_25, vol_fut=vol_25)
    sp_p0_hold = rz.summarize_pathway(res_p0_hold, w_c2, years_fut, start_yr=2025)
    del res_p0_hold

    em_p1, hal_p1, lu_p1, con_p1 = rz.make_pathway_emissions(years, base_em, inp, "P1_nz_co2_only")
    res_p1_drop = run_post2025_coupled(years, em_p1, hal_p1, lu_p1, con_p1, inp, prior, hc, sol_fut=0.01, vol_fut=0.0)
    res_p1_hold = run_post2025_coupled(years, em_p1, hal_p1, lu_p1, con_p1, inp, prior, hc, sol_fut=sol_25, vol_fut=vol_25)
    sp_p1_hold = rz.summarize_pathway(res_p1_hold, w_c2, years_fut, start_yr=2025)
    del res_p1_hold

    # Pure paired difference P0 - P1 (cancels -0.252 drop and CO2 tail; also subtracts P1's CH4/N2O)
    diff_01 = res_p0["dT_fut"] - res_p1_drop["dT_fut"]
    del res_p1_drop, res_p0
    diff_01_pk = np.max(diff_01[:, :50], axis=1)
    p0_minus_p1 = {
        "dT_1": rz.w_quantiles(diff_01[:, 0], w_c2),
        "dT_3": rz.w_quantiles(diff_01[:, 2], w_c2),
        "dT_5": rz.w_quantiles(diff_01[:, 4], w_c2),
        "dT_10": rz.w_quantiles(diff_01[:, 9], w_c2),
        "dT_20": rz.w_quantiles(diff_01[:, 19], w_c2),
        "dT_50": rz.w_quantiles(diff_01[:, 49], w_c2),
        "dT_peak_50": rz.w_quantiles(diff_01_pk, w_c2),
        "t_peak_50": rz.w_quantiles((np.argmax(diff_01[:, :50], axis=1) + 1).astype(float), w_c2),
    }
    del diff_01, diff_01_pk

    # Additional hold-nat checks on key aerosol/SLCP pathways (P2, P3, P4, P4b, P5, P6, P7a, P7b)
    hold_nat_pathways = {"P0_zero_all": sp_p0_hold, "P1_nz_co2_only": sp_p1_hold}
    for pname in ["P2_nz_co2_zero_fossil_aer", "P3_nz_co2_zero_all_aer", "P4_nz_co2_zero_aer_ch4",
                  "P4b_nz_co2_zero_aer_ch4_o3", "P5_lin10_all", "P6_lin20_all",
                  "P7a_nzco2_fast_aer10_slow_ch430", "P7b_nzco2_slow_aer30_fast_ch410"]:
        em_p, hal_p, lu_p, con_p = rz.make_pathway_emissions(years, base_em, inp, pname)
        res_ph = run_post2025_coupled(years, em_p, hal_p, lu_p, con_p, inp, prior, hc, sol_fut=sol_25, vol_fut=vol_25)
        hold_nat_pathways[pname] = rz.summarize_pathway(res_ph, w_c2, years_fut, start_yr=2025)
        del res_ph

    print("\n=== HOLD-2025-SOL+VOLC (NO -0.252 W m^-2 DROP) ===")
    for k, sp in hold_nat_pathways.items():
        print(f"  {k:32s}: dT10={sp['dT_10']['p50']:+.3f} dT50={sp['dT_50']['p50']:+.3f} "
              f"pk={sp['dT_peak_50']['p50']:+.3f}[{sp['dT_peak_50']['p05']:+.3f},{sp['dT_peak_50']['p95']:+.3f}]@yr{sp['t_peak_50']['p50']:.0f} "
              f"P>1.5(f)={100*sp['P_peak_gt1p5_forced']:4.1f}% P>2.0(f)={100*sp['P_peak_gt2p0_forced']:5.2f}% "
              f"P(dT>0.13)={100*sp['P_dTpeak_gt0p13']:4.1f}% P(dT>0.63)={100*sp['P_dTpeak_gt0p63']:.4f}%")
    print(f"  P0 - P1 paired diff             : dT10={p0_minus_p1['dT_10']['p50']:+.3f} "
          f"pk={p0_minus_p1['dT_peak_50']['p50']:+.3f}[{p0_minus_p1['dT_peak_50']['p05']:+.3f},{p0_minus_p1['dT_peak_50']['p95']:+.3f}]@yr{p0_minus_p1['t_peak_50']['p50']:.0f}")

    # 2. 2015-2024 climate-mean aerosol mask sensitivity (actual 2025.5 step vs full climate-mean mask!)
    res_bb = rz.simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, aer_baseline="2015_2024", substeps=2)
    w_bb, ess_bb = rz.compute_weights(res_bb, prior, mode="C2_2015_2024_aer")
    ari_ratio = float(eb["aerosol-radiation_interactions"][-1] / np.mean(eb["aerosol-radiation_interactions"][-11:-1]))
    aci_ratio = float(eb["aerosol-cloud_interactions"][-1] / np.mean(eb["aerosol-cloud_interactions"][-11:-1]))
    actual_2025_aer_in_bb = prior["erf_ari_25"] * ari_ratio + prior["erf_aci_25"] * aci_ratio
    full_bb_aer_prior = prior["erf_ari_25"] + prior["erf_aci_25"]
    # Exact extra forcing step if full 2015-2024 climate-mean mask is removed at 2026 (member-wise difference!)
    extra_bb_member = -(full_bb_aer_prior - actual_2025_aer_in_bb)  # positive (~+0.104 W m^-2)
    # Also report fixed +0.10345 W m^-2 offset to compare directly to verifier diagnostic
    sp_bb_orig = rz.summarize_pathway(res_bb, w_bb, years_fut, start_yr=2025)
    hc_bb = res_bb["hist_cache"]
    del res_bb
    res_bb_full_drop = run_post2025_coupled(
        years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, hc_bb,
        sol_fut=0.01, vol_fut=0.0, aer_baseline="2015_2024", extra_aer_fut_Wm2=extra_bb_member
    )
    sp_bb_full_drop = rz.summarize_pathway(res_bb_full_drop, w_bb, years_fut, start_yr=2025)
    del res_bb_full_drop
    res_bb_full_hold = run_post2025_coupled(
        years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, hc_bb,
        sol_fut=sol_25, vol_fut=vol_25, aer_baseline="2015_2024", extra_aer_fut_Wm2=extra_bb_member
    )
    sp_bb_full_hold = rz.summarize_pathway(res_bb_full_hold, w_bb, years_fut, start_yr=2025)
    del res_bb_full_hold
    res_bb_fixed_drop = run_post2025_coupled(
        years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, hc_bb,
        sol_fut=0.01, vol_fut=0.0, aer_baseline="2015_2024", extra_aer_fut_Wm2=bb_offset
    )
    sp_bb_fixed_drop = rz.summarize_pathway(res_bb_fixed_drop, w_bb, years_fut, start_yr=2025)
    del res_bb_fixed_drop, hc_bb
    print("\n=== 2015-2024 CLIMATE-MEAN AEROSOL MASK CHECK (ESS={:.1f}) ===".format(ess_bb))
    print("  prior 2015-2024 mean ERF_aer:", rz.w_quantiles(full_bb_aer_prior, w_bb)["p50"])
    print("  actual 2025.5 ERF_aer removed in orig run:", rz.w_quantiles(actual_2025_aer_in_bb, w_bb)["p50"])
    print("  extra step (member-wise) p50:", rz.w_quantiles(extra_bb_member, w_bb)["p50"])
    for lbl, sp in [("orig (removes 2025.5 step only, w/ nat drop)", sp_bb_orig),
                    ("full 2015-2024 mask (member extra, w/ nat drop)", sp_bb_full_drop),
                    ("full 2015-2024 mask (fixed +0.1035, w/ nat drop)", sp_bb_fixed_drop),
                    ("full 2015-2024 mask (member extra, hold sol+volc)", sp_bb_full_hold)]:
        print(f"  {lbl:50s}: pk={sp['dT_peak_50']['p50']:+.4f}[{sp['dT_peak_50']['p05']:+.4f},{sp['dT_peak_50']['p95']:+.4f}] dT10={sp['dT_10']['p50']:+.4f} P>1.5(f)={100*sp['P_peak_gt1p5_forced']:.1f}% P(dT>0.13)={100*sp['P_dTpeak_gt0p13']:.1f}% P>2.0(f)={100*sp['P_peak_gt2p0_forced']:.3f}%")

    # 3. Matched contrails (con_scale) for P8_ssp1vl_frozen_aer
    em_p8, hal_p8, lu_p8, con_p8 = rz.make_pathway_emissions(years, base_em, inp, "P8_ssp1vl")
    em_p8f, hal_p8f, lu_p8f, con_p8f_orig = rz.make_pathway_emissions(years, base_em, inp, "P8_ssp1vl_frozen_aer")
    res_p8 = run_post2025_coupled(years, em_p8, hal_p8, lu_p8, con_p8, inp, prior, hc, sol_fut=0.01, vol_fut=0.0)
    res_p8f_orig = run_post2025_coupled(years, em_p8f, hal_p8f, lu_p8f, con_p8f_orig, inp, prior, hc, sol_fut=0.01, vol_fut=0.0)
    res_p8f_match = run_post2025_coupled(years, em_p8f, hal_p8f, lu_p8f, con_p8, inp, prior, hc, sol_fut=0.01, vol_fut=0.0)
    sp_p8 = rz.summarize_pathway(res_p8, w_c2, years_fut, start_yr=2046)
    sp_p8f_orig = rz.summarize_pathway(res_p8f_orig, w_c2, years_fut, start_yr=2046)
    sp_p8f_match = rz.summarize_pathway(res_p8f_match, w_c2, years_fut, start_yr=2046)
    i46 = 2046 - 2026
    dT_46_orig = rz.w_quantiles(res_p8["T_fut_rel"][:, i46] - res_p8f_orig["T_fut_rel"][:, i46], w_c2)
    dT_46_match = rz.w_quantiles(res_p8["T_fut_rel"][:, i46] - res_p8f_match["T_fut_rel"][:, i46], w_c2)
    con_idx = 2046 - 1750
    dF_con_46 = float(eb["contrails"][-1] * (con_p8[con_idx] - con_p8f_orig[con_idx]))
    print(f"\n=== P8_SSP1VL MATCHED CONTRAILS AT 2046 (con_scale={con_p8[con_idx]:.2f} vs 1.00, dF_con={dF_con_46:+.4f} W m^-2) ===")
    print(f"  orig  T0={sp_p8f_orig['T_base']['p50']:.4f}, P>1.5(f)={100*sp_p8f_orig['P_peak_gt1p5_forced']:.2f}%, cleanup={dT_46_orig['p50']:+.4f} K (diff p50={sp_p8['T_base']['p50']-sp_p8f_orig['T_base']['p50']:+.4f})")
    print(f"  match T0={sp_p8f_match['T_base']['p50']:.4f}, P>1.5(f)={100*sp_p8f_match['P_peak_gt1p5_forced']:.2f}%, cleanup={dT_46_match['p50']:+.4f} K (diff p50={sp_p8['T_base']['p50']-sp_p8f_match['T_base']['p50']:+.4f})")

    out = {
        "runtime_sec": float(time.time() - t0),
        "N": N,
        "ESS_C2": ess_c2,
        "natural_forcing_drop": {
            "sol_2025": sol_25, "vol_2025": vol_25, "sol_fut": 0.01, "vol_fut": 0.0,
            "dF_nat_drop_Wm2": dF_nat_drop,
            "ebm2_step_response_to_plus_0p252": step_resp,
            "P0_minus_P1_paired": p0_minus_p1,
            "pathways_hold_2025_sol_volc": hold_nat_pathways,
        },
        "aer_2015_2024_mask_check": {
            "ESS_bb": ess_bb,
            "aer_25_csv": aer_25_csv, "aer_1524_csv": aer_1524_csv, "bb_offset_csv": bb_offset,
            "prior_1524_mean_ERF_aer": rz.w_quantiles(full_bb_aer_prior, w_bb),
            "actual_2025p5_ERF_aer_removed_in_orig": rz.w_quantiles(actual_2025_aer_in_bb, w_bb),
            "extra_step_member_Wm2": rz.w_quantiles(extra_bb_member, w_bb),
            "orig_2025p5_step_with_nat_drop": sp_bb_orig,
            "full_1524_mask_member_extra_with_nat_drop": sp_bb_full_drop,
            "full_1524_mask_fixed_0p1035_with_nat_drop": sp_bb_fixed_drop,
            "full_1524_mask_member_extra_hold_nat": sp_bb_full_hold,
        },
        "p8_ssp1vl_matched_contrails": {
            "con_scale_p8_2046": float(con_p8[con_idx]),
            "dF_contrails_2046_Wm2": dF_con_46,
            "P8_ssp1vl": sp_p8,
            "P8_frozen_aer_orig_con1": sp_p8f_orig,
            "P8_frozen_aer_matched_con": sp_p8f_match,
            "cleanup_dT_2046_orig_paired": dT_46_orig,
            "cleanup_dT_2046_matched_paired": dT_46_match,
        },
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved {OUT_JSON} ({os.path.getsize(OUT_JSON)/1024:.1f} KB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
