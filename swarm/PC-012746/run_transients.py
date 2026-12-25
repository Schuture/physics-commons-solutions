"""Part 2: Full zero-refit transient protocol suite with exact term-by-term
water-budget decomposition and quantitative comparison against published
operando neutron imaging observations:
  P1. Current steps (Disch et al. 2022 Nat. Commun. 13, 6099: 0->25->50->100->200->300 mA/cm2, 15 min holds)
      + sharp steps (0->200->0, 100->600->100) across L_M = 20, 50, 80 um for timescale hierarchy!
  P2. High-to-rest pulse (Bohn et al. 2025 ACS Energy Lett. 10, 975-981: 400 mA/cm2 x 10 min -> 0 mA/cm2 x 1 min & 5 min rest)
  P3. Low-frequency pulsing (Marufu et al. 2026 EES Catal. 4, 708-716, d6ey00012f: 4 cycles 45 min @ 200 / 15 min @ 20, 50, 100 + const 200 control, plus xi_K_drag test!)
  P4. Feed-RH steps (100% -> 50% -> 0% -> 50% -> 100% at 200 mA/cm2; hysteresis & Schroeder's paradox!)
  P5. Diurnal solar irradiance ramp (24 h half-sine j_peak=300, 600 mA/cm2; intrinsic vs Ti hardware thermal mass!)

Outputs: submission/PC-012746/data/transients_protocols.json
"""

from __future__ import annotations
import json
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from model_params import make_case, F, R, M_H2O, RHO_W
from transient_mea_solver import TransientMEASolver, audit_water_budget

DATA_DIR = os.path.join(HERE, "data")
os.makedirs(DATA_DIR, exist_ok=True)

COMMON = dict(k5_mult=1e-3, k1_k3_fast_scale=1.0, kappa_w_comp=4.5e-7, ion_mode="steric", c_ion_max=8000.0)
# Unit conversion: 1 mol m^-2 * (M_H2O / rho_w) = 1.8068e-5 m = 18.068 um = 1.8068 uL cm^-2
MOL_M2_TO_UL_CM2 = (M_H2O / RHO_W) * 1.0e5


def summarize_traj(s: TransientMEASolver, t_arr: np.ndarray, Y: np.ndarray, i_func, RH_func=None, max_wall_note=""):
    aud = audit_water_budget(s, t_arr, Y, i_func, RH_func=RH_func)
    diags = aud["diags"]
    def col(k): return np.array([d[k] for d in diags], dtype=float)
    return {
        "t_s": t_arr.tolist(),
        "i_mA_cm2": (col("i_app") / 10.0).tolist(),
        "V_cell": col("V_cell").tolist(),
        "FE_CO": col("FE_CO").tolist(),
        "T_CL_max_C": (col("T_CL_max") - 273.15).tolist(),
        "lam_avg": col("lam_avg").tolist(),
        "lam_min": col("lam_min").tolist(),
        "aw_CL_min": col("aw_CL_min").tolist(),
        "s_CL_avg": col("s_CL_avg").tolist(),
        "s_CL_max": col("s_CL_max").tolist(),
        "s_DM_avg": col("s_DM_avg").tolist(),
        "s_DM_max": col("s_DM_max").tolist(),
        "RH_CH": col("RH_CH").tolist(),
        "M_L_CH_uL_cm2": (col("M_L_CH") * MOL_M2_TO_UL_CM2).tolist(),
        "inv_I_M_uL_cm2": (col("inv_I_M") * MOL_M2_TO_UL_CM2).tolist(),
        "inv_I_CL_uL_cm2": (col("inv_I_CL") * MOL_M2_TO_UL_CM2).tolist(),
        "inv_L_CL_uL_cm2": (col("inv_L_CL") * MOL_M2_TO_UL_CM2).tolist(),
        "inv_L_DM_uL_cm2": (col("inv_L_DM") * MOL_M2_TO_UL_CM2).tolist(),
        "inv_V_CL_DM_uL_cm2": ((col("inv_V_CL") + col("inv_V_DM")) * MOL_M2_TO_UL_CM2).tolist(),
        "F_w_an_mmol": (col("F_w_an") * 1e3).tolist(),
        "F_w_an_diff_mmol": (col("F_w_an_diff") * 1e3).tolist(),
        "F_w_an_eod_mmol": (col("F_w_an_eod") * 1e3).tolist(),
        "F_w_an_Kdrag_mmol": (col("F_w_an_Kdrag") * 1e3).tolist(),
        "F_w_CH_vap_mmol": (col("F_w_DM_CH_vap") * 1e3).tolist(),
        "F_w_CH_liq_mmol": (col("F_w_DM_CH_liq") * 1e3).tolist(),
        "F_w_CH_tot_mmol": (col("F_w_DM_CH_tot") * 1e3).tolist(),
        "src_CT_w_mmol": (col("src_CT_w") * 1e3).tolist(),
        "src_B_w_mmol": (col("src_B_w") * 1e3).tolist(),
        "src_B_R5_mmol": (col("src_B_R5") * 1e3).tolist(),
        "src_GI_mmol": (col("src_GI") * 1e3).tolist(),
        "src_LI_mmol": (col("src_LI") * 1e3).tolist(),
        "src_GL_CL_mmol": (col("src_GL_CL") * 1e3).tolist(),
        "src_GL_DM_mmol": (col("src_GL_DM") * 1e3).tolist(),
        "cK_max_M": [float(np.max(d["cK"]) / 1e3) for d in diags],
        "cHCO3_CL_M": [float(np.mean(d["c_ion"][3, s.g.n_M:]) / 1e3) for d in diags],
        "cCO3_CL_M": [float(np.mean(d["c_ion"][4, s.g.n_M:]) / 1e3) for d in diags],
        "cOH_CL_M": [float(np.mean(d["c_ion"][2, s.g.n_M:]) / 1e3) for d in diags],
        "res_MEA_mol_m2": aud["res_MEA_mol_m2"],
        "rel_res_MEA": aud["rel_res_MEA"],
        "res_ALL_mol_m2": aud["res_ALL_mol_m2"],
        "rel_res_ALL": aud["rel_res_ALL"],
        "note": max_wall_note,
    }


def integrate_piecewise(s: TransientMEASolver, y0: np.ndarray, segments, rtol=1e-5, atol=1e-7, max_wall_s=30.0):
    """Integrate piecewise-constant (t0, t1, i_app, RH_in, n_log) segments cleanly
    without forcing BDF to stumble across discontinuities!"""
    t_all = []
    Y_all = []
    i_all = []
    RH_all = []
    y_cur = y0.copy()
    for idx, seg in enumerate(segments):
        t0, t1, i_app, RH_in, n_pts = seg
        # Dense log-clustered spacing right after every step discontinuity
        dt = t1 - t0
        if idx == 0 and t0 == 0.0:
            te = np.concatenate([[0.0], np.geomspace(min(1e-3, dt * 1e-4), dt, n_pts - 1)])
        else:
            # Avoid exact duplicate endpoints
            te_local = np.geomspace(min(1e-3, dt * 1e-4), dt, n_pts)
            te = t0 + te_local
        sol = s.solve_transient(
            y_cur, (t0, t1),
            i_func=lambda _t, ia=i_app: ia,
            RH_func=lambda _t, rh=RH_in: rh,
            t_eval=te, rtol=(1e-4 if i_app < 1e-6 else rtol), atol=(1e-6 if i_app < 1e-6 else atol), max_wall_s=max_wall_s,
        )
        y_cur = sol.y[:, -1]
        t_all.append(sol.t)
        Y_all.append(sol.y)
        i_all.append(np.full(len(sol.t), i_app))
        RH_all.append(np.full(len(sol.t), RH_in))
    t_cat = np.concatenate(t_all)
    Y_cat = np.concatenate(Y_all, axis=1)
    i_cat = np.concatenate(i_all)
    RH_cat = np.concatenate(RH_all)

    def lookup(arr, t):
        k = int(np.searchsorted(t_cat, t, side="right")) - 1
        return float(arr[max(0, min(k, len(arr) - 1))])

    return t_cat, Y_cat, (lambda t: lookup(i_cat, t)), (lambda t: lookup(RH_cat, t)), y_cur


def extract_tau_90(t_rel: np.ndarray, val: np.ndarray) -> float:
    v0, vf = float(val[0]), float(val[-1])
    dv = vf - v0
    if abs(dv) < 1e-9:
        return 0.0
    target = v0 + 0.90 * dv
    frac = (val - v0) / dv
    idx = np.where(frac >= 0.90)[0]
    return float(t_rel[idx[0]]) if len(idx) else float(t_rel[-1])


def run_P1_current_steps_and_timescales():
    print("=== P1: Current steps (Disch 2022) & sharp-step timescale hierarchy ===", flush=True)
    out = {}
    # P1a: Disch 2022 protocol on disch2022 (Sustainion 74 um, 0.1 M KOH, 23 C) + hydrated A201
    # Note: OCV rest holds use 0.01 mA/cm^2 (0.1 A/m^2, 4e-4 x of 25 mA/cm^2) to keep Tafel potential pinned without altering water balance (<1e-3 mmol/m^2/s)
    steps_i = [0.01, 25.0, 50.0, 100.0, 200.0, 300.0]
    segs = [(k * 900.0, (k + 1) * 900.0, i_mA * 10.0, 1.0, 30) for k, i_mA in enumerate(steps_i)]
    for label, case, kw in [
        ("disch2022_sustainion_74um", "disch2022", {}),
        ("hydrated_A201_50um", "hydrated", {}),
        ("exp_A201_50um", "exp_A201", {}),
    ]:
        t0 = time.time()
        p = make_case(case, **COMMON, **kw)
        # Use slightly softer stretch=3.0 for balanced case crossing Schroeder front right at x=L_M
        st_use = 3.0 if p.alpha_scale < 0.05 else 5.0
        s = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=st_use)
        # Disch 2022 starts with slight condensate in channel at OCV
        M_init = 0.05 / MOL_M2_TO_UL_CM2 if case == "disch2022" else 0.0
        y0 = s.initial_equilibrium_state(M_L_CH_init=M_init)
        try:
            t_cat, Y_cat, i_fn, rh_fn, _ = integrate_piecewise(s, y0, segs, max_wall_s=35.0)
            tr = summarize_traj(s, t_cat, Y_cat, i_fn, rh_fn)
            # Summarize end-of-each-15-min-step water content vs OCV (proxy for neutron transmission ratio!)
            step_summary = []
            inv_tot0 = None
            for k, i_mA in enumerate(steps_i):
                mask = np.where(t_cat <= (k + 1) * 900.0 + 1e-6)[0]
                j_end = int(mask[-1])
                inv_cath = tr["inv_L_CL_uL_cm2"][j_end] + tr["inv_L_DM_uL_cm2"][j_end] + tr["inv_I_CL_uL_cm2"][j_end]
                inv_mem = tr["inv_I_M_uL_cm2"][j_end]
                inv_ch = tr["M_L_CH_uL_cm2"][j_end]
                if k == 0:
                    inv_tot0 = (inv_cath, inv_mem, inv_ch)
                step_summary.append({
                    "i_mA_cm2": i_mA,
                    "V_cell": tr["V_cell"][j_end], "FE_CO": tr["FE_CO"][j_end],
                    "lam_avg": tr["lam_avg"][j_end], "s_CL_avg": tr["s_CL_avg"][j_end],
                    "s_DM_avg": tr["s_DM_avg"][j_end], "T_CL_max_C": tr["T_CL_max_C"][j_end],
                    "dV_cath_uL_cm2": inv_cath - inv_tot0[0],
                    "dV_mem_uL_cm2": inv_mem - inv_tot0[1],
                    "dV_CH_uL_cm2": inv_ch - inv_tot0[2],
                    "F_w_an_mmol": tr["F_w_an_mmol"][j_end],
                    "F_w_CH_tot_mmol": tr["F_w_CH_tot_mmol"][j_end],
                })
            out[label] = {"ok": True, "step_summary": step_summary, "trajectory": tr, "wall_s": round(time.time() - t0, 2)}
            print(f"  P1a {label}: {time.time()-t0:.1f}s res_MEA={tr['rel_res_MEA']:.1e} dV_cath(25->300)="
                  + str([round(r["dV_cath_uL_cm2"], 3) for r in step_summary]), flush=True)
        except Exception as e:
            out[label] = {"ok": False, "error": str(e)}
            print(f"  P1a {label}: FAILED: {e}", flush=True)

    # P1b: Sharp step 0 -> 200 -> 0 mA/cm2 across L_M = 20, 50, 80 um + hydrated vs exp_A201 vs balanced
    ts_rows = {}
    for label, case, kw in [
        ("hydrated_20um", "hydrated", {"L_M": 20e-6}),
        ("hydrated_50um", "hydrated", {"L_M": 50e-6}),
        ("hydrated_80um", "hydrated", {"L_M": 80e-6}),
        ("exp_A201_50um", "exp_A201", {"L_M": 50e-6}),
        ("balanced_50um", "balanced", {"L_M": 50e-6}),
    ]:
        t0 = time.time()
        p = make_case(case, **COMMON, **kw)
        # Use slightly softer stretch=3.0 for balanced case crossing Schroeder front right at x=L_M
        st_use = 3.0 if p.alpha_scale < 0.05 else 5.0
        s = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=st_use)
        y0 = s.initial_equilibrium_state()
        segs_up = [(0.0, 300.0, 2000.0, 1.0, 60), (300.0, 600.0, 0.1, 1.0, 50)]
        try:
            t_cat, Y_cat, i_fn, rh_fn, _ = integrate_piecewise(s, y0, segs_up, max_wall_s=75.0)
        except Exception as e:
            ts_rows[label] = {"ok": False, "error": str(e)}
            print(f"  P1b {label:16s}: FAILED: {e}", flush=True)
            continue
        tr = summarize_traj(s, t_cat, Y_cat, i_fn, rh_fn)
        # Extract timescales on step-up [0, 300s]
        m_up = t_cat <= 300.0 + 1e-9
        tu = t_cat[m_up]
        F_an_u = np.array(tr["F_w_an_mmol"])[m_up]
        lam_u = np.array(tr["lam_min"])[m_up]
        T_u = np.array(tr["T_CL_max_C"])[m_up]
        cHCO3_u = np.array(tr["cHCO3_CL_M"])[m_up]
        sCL_u = np.array(tr["s_CL_avg"])[m_up]
        srcB_u = np.array(tr["src_B_w_mmol"])[m_up]
        # Peak overshoot of anode water flux & buffer burst
        peak_neg_FwAn = float(np.min(F_an_u))
        t_peak_neg_FwAn = float(tu[int(np.argmin(F_an_u))])
        peak_srcB = float(np.max(srcB_u))
        tau_T = extract_tau_90(tu, T_u)
        tau_lam = extract_tau_90(tu, lam_u)
        tau_ion = extract_tau_90(tu, cHCO3_u)
        tau_cap = extract_tau_90(tu, sCL_u)
        # Spatial snapshots on step-up (t = 0.01, 0.5, 5, 30, 300 s) for hydrated_50um & balanced_50um
        snaps = {}
        if label in ("hydrated_50um", "balanced_50um"):
            for target_t in (0.01, 0.5, 5.0, 30.0, 300.0, 310.0, 600.0):
                idx = int(np.argmin(np.abs(t_cat - target_t)))
                _, dd = s.evaluate_all(float(t_cat[idx]), Y_cat[:, idx], float(i_fn(t_cat[idx])))
                snaps[f"{t_cat[idx]:.3g}s"] = {
                    "x_ion_um": (s.g.x[:s.g.n_ion] * 1e6).tolist(),
                    "lam": dd["lam"].tolist(),
                    "c_HCO3_M": (dd["c_ion"][3] / 1e3).tolist(),
                    "c_CO3_M": (dd["c_ion"][4] / 1e3).tolist(),
                    "x_por_um": (s.g.x[s.g.n_M:] * 1e6).tolist(),
                    "s": dd["s"].tolist(),
                    "RH_por": dd["RH_por"].tolist(),
                    "x_tot_um": (s.g.x * 1e6).tolist(),
                    "T_C": (dd["T"] - 273.15).tolist(),
                }
        ts_rows[label] = {
            "tau90_T_s": tau_T, "tau90_lam_s": tau_lam, "tau90_ion_HCO3_s": tau_ion, "tau90_cap_sCL_s": tau_cap,
            "peak_neg_FwAn_mmol": peak_neg_FwAn, "t_peak_neg_FwAn_s": t_peak_neg_FwAn,
            "peak_srcB_mmol": peak_srcB, "final_srcB_on_mmol": float(srcB_u[-1]),
            "final_lam_min_on": float(lam_u[-1]), "final_sCL_on": float(sCL_u[-1]),
            "snapshots": snaps,
            "trajectory": tr,
            "wall_s": round(time.time() - t0, 2),
        }
        print(f"  P1b {label:16s}: tau_T={tau_T:.2f}s tau_lam={tau_lam:.2f}s tau_ion={tau_ion:.2f}s tau_cap={tau_cap:.1f}s "
              f"peakFwAn={peak_neg_FwAn:.2f}@{t_peak_neg_FwAn:.2f}s peakB={peak_srcB:.2f}->{srcB_u[-1]:.2f} res={tr['rel_res_MEA']:.1e}", flush=True)
    out["sharp_steps_0_200_0"] = ts_rows
    return out


def run_P2_bohn2025_pulse_rest():
    print("=== P2: Bohn et al. (2025) high-to-rest pulse (400 mA/cm2 x 10 min -> 0 x 5 min) ===", flush=True)
    out = {}
    for label, case, kw in [
        ("bohn2025_piperion_40um_KHCO3", "bohn2025", {}),
        ("bohn2025_piperion_40um_hydrated", "bohn2025", {"alpha_V_base": 3.0e-7}),
        ("bohn2025_piperion_40um_xi4", "bohn2025", {"xi_scale": 2.0}),
        ("bohn2025_piperion_40um_0.1MKOH", "bohn2025", {"c_KHCO3_an": 0.0, "c_KOH_an": 100.0}),
    ]:
        t0 = time.time()
        p = make_case(case, **COMMON, **kw)
        # Use slightly softer stretch=3.0 for balanced case crossing Schroeder front right at x=L_M
        st_use = 3.0 if p.alpha_scale < 0.05 else 5.0
        s = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=st_use)
        y0 = s.initial_equilibrium_state()
        segs = [(0.0, 600.0, 4000.0, 1.0, 40), (600.0, 660.0, 0.1, 1.0, 45), (660.0, 900.0, 0.1, 1.0, 25)]
        try:
            t_cat, Y_cat, i_fn, rh_fn, _ = integrate_piecewise(s, y0, segs, max_wall_s=45.0)
            tr = summarize_traj(s, t_cat, Y_cat, i_fn, rh_fn)
            # Find state at end of 400 mA/cm2 (t = 600 s), end of 1 min rest (t = 660 s), end of 5 min rest (t = 900 s)
            k600 = int(np.argmin(np.abs(t_cat - 600.0)))
            k660 = int(np.argmin(np.abs(t_cat - 660.0)))
            k900 = len(t_cat) - 1
            # Initial accumulation rate right after interruption (t in [600.5, 605] s)
            k_init = int(np.argmin(np.abs(t_cat - 605.0)))
            def cath_inv(k):
                return tr["inv_L_CL_uL_cm2"][k] + tr["inv_L_DM_uL_cm2"][k] + tr["inv_I_CL_uL_cm2"][k]
            def all_cath_inv(k):
                return cath_inv(k) + tr["M_L_CH_uL_cm2"][k]
            dV_cath_1m = cath_inv(k660) - cath_inv(k600)
            dV_all_1m = all_cath_inv(k660) - all_cath_inv(k600)
            dV_mem_1m = tr["inv_I_M_uL_cm2"][k660] - tr["inv_I_M_uL_cm2"][k600]
            dV_cath_5m = cath_inv(k900) - cath_inv(k600)
            dV_all_5m = all_cath_inv(k900) - all_cath_inv(k600)
            rate_init_uL_cm2_min = (all_cath_inv(k_init) - all_cath_inv(k600)) / max((t_cat[k_init] - t_cat[k600]) / 60.0, 1e-6)
            # Peak instantaneous net inward water flux into cathode (CL+DM) during rest
            m_rest = (t_cat > 600.0) & (t_cat <= 660.0)
            Fw_net_rest = np.array(tr["F_w_an_mmol"])[m_rest] - np.array(tr["F_w_CH_tot_mmol"])[m_rest]
            peak_inward_uL_cm2_min = float(np.max(Fw_net_rest) * 1e-3 * MOL_M2_TO_UL_CM2 * 60.0)
            # Stoichiometric water consumption at 400 mA/cm2 [uL cm^-2 min^-1]
            stoich_uL_cm2_min = float((4000.0 / (2.0 * F)) * MOL_M2_TO_UL_CM2 * 60.0)
            out[label] = {
                "ok": True,
                "wall_s": round(time.time() - t0, 2),
                "at_600s_on": {
                    "V_cell": tr["V_cell"][k600], "FE_CO": tr["FE_CO"][k600],
                    "lam_min": tr["lam_min"][k600], "s_CL_avg": tr["s_CL_avg"][k600],
                    "T_CL_max_C": tr["T_CL_max_C"][k600], "F_w_an_mmol": tr["F_w_an_mmol"][k600],
                    "F_w_CH_tot_mmol": tr["F_w_CH_tot_mmol"][k600],
                },
                "dV_cath_CL_DM_1min_uL_cm2": dV_cath_1m,
                "dV_cath_incl_CH_1min_uL_cm2": dV_all_1m,
                "dV_mem_1min_uL_cm2": dV_mem_1m,
                "dV_cath_CL_DM_5min_uL_cm2": dV_cath_5m,
                "dV_cath_incl_CH_5min_uL_cm2": dV_all_5m,
                "init_rate_0_to_5s_uL_cm2_min": rate_init_uL_cm2_min,
                "peak_Fw_net_inward_uL_cm2_min": peak_inward_uL_cm2_min,
                "stoich_COER_uL_cm2_min": stoich_uL_cm2_min,
                "rel_res_MEA": tr["rel_res_MEA"],
                "trajectory": tr,
            }
            print(f"  P2 {label:32s}: dV_1m(CL+DM)={dV_cath_1m:.3f} dV_1m(+CH)={dV_all_1m:.3f} dV_mem={dV_mem_1m:.3f} "
                  f"rate0_5s={rate_init_uL_cm2_min:.2f} peakIn={peak_inward_uL_cm2_min:.2f} uL/cm2/min (res={tr['rel_res_MEA']:.1e})", flush=True)
        except Exception as e:
            out[label] = {"ok": False, "error": str(e)}
            print(f"  P2 {label}: FAILED: {e}", flush=True)
    return out


def run_P3_marufu2026_pulsing():
    print("=== P3: Marufu et al. (2026, d6ey00012f) 45/15 min pulsing (4 h @ 40 C) ===", flush=True)
    out = {}
    configs = [
        ("const_200", None, {}),
        ("pulse_200_100", 100.0, {}),
        ("pulse_200_50", 50.0, {}),
        ("pulse_200_20", 20.0, {}),
        ("pulse_200_20_Kdrag5", 20.0, {"xi_K_drag": 5.0}),
        ("const_200_Kdrag5", None, {"xi_K_drag": 5.0}),
    ]
    for label, jR, kw in configs:
        t0 = time.time()
        p = make_case("marufu2026", **COMMON, **kw)
        # Use slightly softer stretch=3.0 for balanced case crossing Schroeder front right at x=L_M
        st_use = 3.0 if p.alpha_scale < 0.05 else 5.0
        s = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=st_use)
        y0 = s.initial_equilibrium_state()
        segs = [(0.0, 900.0, 1000.0, 1.0, 20)]  # 15 min @ 100 mA/cm2 conditioning (exact Marufu 2026!)
        t_cur = 900.0
        for cyc in range(4):
            segs.append((t_cur, t_cur + 2700.0, 2000.0, 1.0, 22)); t_cur += 2700.0
            j_next = 2000.0 if jR is None else jR * 10.0
            segs.append((t_cur, t_cur + 900.0, j_next, 1.0, 20)); t_cur += 900.0
        try:
            t_cat, Y_cat, i_fn, rh_fn, _ = integrate_piecewise(s, y0, segs, max_wall_s=45.0)
            tr = summarize_traj(s, t_cat, Y_cat, i_fn, rh_fn)
            # Cycle-averaged metrics (last cycle, t in [11700, 15300])
            m_last = t_cat >= 11700.0
            out[label] = {
                "ok": True, "jR_mA_cm2": jR, "wall_s": round(time.time() - t0, 2),
                "min_sCL": float(np.min(tr["s_CL_avg"])), "max_sCL": float(np.max(tr["s_CL_avg"])),
                "end_sCL": float(tr["s_CL_avg"][-1]),
                "min_sDM": float(np.min(tr["s_DM_avg"])), "max_sDM": float(np.max(tr["s_DM_avg"])),
                "min_lam": float(np.min(tr["lam_min"])), "end_lam": float(tr["lam_min"][-1]),
                "max_cK_M": float(np.max(tr["cK_max_M"])),
                "max_cCO3_CL_M": float(np.max(tr["cCO3_CL_M"])),
                "end_cK_M": float(tr["cK_max_M"][-1]),
                "max_M_L_CH_uL_cm2": float(np.max(tr["M_L_CH_uL_cm2"])),
                "peak_Fw_CH_liq_mmol": float(np.max(tr["F_w_CH_liq_mmol"])),
                "mean_Fw_CH_vap_last_mmol": float(np.mean(np.array(tr["F_w_CH_vap_mmol"])[m_last])),
                "mean_Fw_an_last_mmol": float(np.mean(np.array(tr["F_w_an_mmol"])[m_last])),
                "mean_T_CL_last_C": float(np.mean(np.array(tr["T_CL_max_C"])[m_last])),
                "rel_res_MEA": tr["rel_res_MEA"],
                "trajectory": tr,
            }
            print(f"  P3 {label:22s}: sCL=[{out[label]['min_sCL']:.3f},{out[label]['max_sCL']:.3f}] "
                  f"lamMn={out[label]['min_lam']:.2f} cKmax={out[label]['max_cK_M']:.2f}M "
                  f"ML_CHmax={out[label]['max_M_L_CH_uL_cm2']:.3f} res={tr['rel_res_MEA']:.1e} ({time.time()-t0:.1f}s)", flush=True)
        except Exception as e:
            out[label] = {"ok": False, "error": str(e)}
            print(f"  P3 {label}: FAILED: {e}", flush=True)
    return out


def run_P4_RH_steps():
    print("=== P4: Feed-RH steps (100% -> 50% -> 0% -> 50% -> 100%, hysteresis) ===", flush=True)
    out = {}
    for label, case, i_mA in [
        ("hydrated_200mA", "hydrated", 200.0),
        ("exp_A201_200mA", "exp_A201", 200.0),
        ("balanced_200mA", "balanced", 200.0),
        ("hydrated_500mA", "hydrated", 500.0),
    ]:
        t0 = time.time()
        p = make_case(case, **COMMON)
        # Use slightly softer stretch=3.0 for balanced case crossing Schroeder front right at x=L_M
        st_use = 3.0 if p.alpha_scale < 0.05 else 5.0
        s = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=st_use)
        # Equilibrate at operating current first (t=200s)
        try:
            sol0 = s.solve_transient(s.initial_equilibrium_state(), (0.0, 200.0), lambda _t, ia=i_mA*10.0: ia, rtol=1e-5, atol=1e-7, max_wall_s=75.0)
            y_init = sol0.y[:, -1]
            rh_seq = [1.0, 0.5, 0.0, 0.5, 1.0]
            segs = [(k * 600.0, (k + 1) * 600.0, i_mA * 10.0, rh, 30) for k, rh in enumerate(rh_seq)]
            t_cat, Y_cat, i_fn, rh_fn, _ = integrate_piecewise(s, y_init, segs, max_wall_s=75.0)
            tr = summarize_traj(s, t_cat, Y_cat, i_fn, rh_fn)
            # Compare RH=50% on down-leg (t=1200s) vs up-leg (t=2400s), and RH=100% init (t=600s) vs final (t=3000s)
            k600 = int(np.argmin(np.abs(t_cat - 600.0)))
            k1200 = int(np.argmin(np.abs(t_cat - 1200.0)))
            k1800 = int(np.argmin(np.abs(t_cat - 1800.0)))
            k2400 = int(np.argmin(np.abs(t_cat - 2400.0)))
            k3000 = len(t_cat) - 1
            out[label] = {
                "ok": True, "wall_s": round(time.time() - t0, 2),
                "RH100_init": {"lam_min": tr["lam_min"][k600], "aw_CL": tr["aw_CL_min"][k600], "s_CL": tr["s_CL_avg"][k600], "Fw_CH": tr["F_w_CH_tot_mmol"][k600], "Fw_an": tr["F_w_an_mmol"][k600]},
                "RH50_down":  {"lam_min": tr["lam_min"][k1200], "aw_CL": tr["aw_CL_min"][k1200], "s_CL": tr["s_CL_avg"][k1200], "Fw_CH": tr["F_w_CH_tot_mmol"][k1200], "Fw_an": tr["F_w_an_mmol"][k1200]},
                "RH0_dry":    {"lam_min": tr["lam_min"][k1800], "aw_CL": tr["aw_CL_min"][k1800], "s_CL": tr["s_CL_avg"][k1800], "Fw_CH": tr["F_w_CH_tot_mmol"][k1800], "Fw_an": tr["F_w_an_mmol"][k1800]},
                "RH50_up":    {"lam_min": tr["lam_min"][k2400], "aw_CL": tr["aw_CL_min"][k2400], "s_CL": tr["s_CL_avg"][k2400], "Fw_CH": tr["F_w_CH_tot_mmol"][k2400], "Fw_an": tr["F_w_an_mmol"][k2400]},
                "RH100_end":  {"lam_min": tr["lam_min"][k3000], "aw_CL": tr["aw_CL_min"][k3000], "s_CL": tr["s_CL_avg"][k3000], "Fw_CH": tr["F_w_CH_tot_mmol"][k3000], "Fw_an": tr["F_w_an_mmol"][k3000]},
                "rel_res_MEA": tr["rel_res_MEA"],
                "trajectory": tr,
            }
            print(f"  P4 {label:16s}: lamMn [100->{tr['lam_min'][k600]:.2f}, 50d->{tr['lam_min'][k1200]:.2f}, 0->{tr['lam_min'][k1800]:.2f}, 50u->{tr['lam_min'][k2400]:.2f}, 100e->{tr['lam_min'][k3000]:.2f}] "
                  f"sCL [100->{tr['s_CL_avg'][k600]:.3f}, 0->{tr['s_CL_avg'][k1800]:.3f}, 100e->{tr['s_CL_avg'][k3000]:.3f}] res={tr['rel_res_MEA']:.1e}", flush=True)
        except Exception as e:
            out[label] = {"ok": False, "error": str(e)}
            print(f"  P4 {label}: FAILED: {e}", flush=True)
    return out


def run_P5_diurnal_solar_ramp():
    print("=== P5: Diurnal 24 h solar irradiance ramp ===", flush=True)
    out = {}
    T_day = 86400.0
    for label, case, j_peak_mA, C_extra in [
        ("hydrated_peak300_intrinsic", "hydrated", 300.0, 0.0),
        ("hydrated_peak600_intrinsic", "hydrated", 600.0, 0.0),
        ("hydrated_peak600_TiMass", "hydrated", 600.0, 5.0e4),
        ("balanced_peak400_intrinsic", "balanced", 400.0, 0.0),
        ("exp_A201_peak500_TiMass", "exp_A201", 500.0, 5.0e4),
    ]:
        t0 = time.time()
        p = make_case(case, C_th_extra_per_area=C_extra, **COMMON)
        # Use slightly softer stretch=3.0 for balanced case crossing Schroeder front right at x=L_M
        st_use = 3.0 if p.alpha_scale < 0.05 else 5.0
        s = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=st_use)
        y0 = s.initial_equilibrium_state()
        def i_solar(t):
            # Dawn 6h -> Noon 12h -> Dusk 18h (in s)
            hr = (t % T_day) / 3600.0
            if hr <= 6.0 or hr >= 18.0:
                return 0.1
            return max(0.1, (j_peak_mA * 10.0) * math.sin(math.pi * (hr - 6.0) / 12.0))
        # Piecewise segments to avoid sharp derivative kink at dawn/dusk: night, day, night
        t_eval_list = [
            np.linspace(0.0, 21600.0, 12),
            np.linspace(21600.0, 64800.0, 97),
            np.linspace(64800.0, 86400.0, 19),
        ]
        try:
            ts, Ys = [], []
            yc = y0.copy()
            for idx, te in enumerate(t_eval_list):
                t_start, t_end = float(te[0]), float(te[-1])
                te_use = te if idx == 0 else te[1:]
                sol = s.solve_transient(yc, (t_start, t_end), i_solar, t_eval=te_use, rtol=1e-5, atol=1e-7, max_step=900.0, max_wall_s=45.0)
                yc = sol.y[:, -1]
                ts.append(sol.t); Ys.append(sol.y)
            t_cat = np.concatenate(ts); Y_cat = np.concatenate(Ys, axis=1)
            tr = summarize_traj(s, t_cat, Y_cat, i_solar)
            # Compare morning (9h) vs afternoon (15h) at equal solar current 0.707*j_peak!
            k9 = int(np.argmin(np.abs(t_cat - 9.0 * 3600.0)))
            k12 = int(np.argmin(np.abs(t_cat - 12.0 * 3600.0)))
            k15 = int(np.argmin(np.abs(t_cat - 15.0 * 3600.0)))
            out[label] = {
                "ok": True, "wall_s": round(time.time() - t0, 2),
                "h9_am": {"i": tr["i_mA_cm2"][k9], "lam_min": tr["lam_min"][k9], "s_CL": tr["s_CL_avg"][k9], "T_C": tr["T_CL_max_C"][k9], "Fw_an": tr["F_w_an_mmol"][k9], "Fw_CH": tr["F_w_CH_tot_mmol"][k9]},
                "h12_noon": {"i": tr["i_mA_cm2"][k12], "lam_min": tr["lam_min"][k12], "s_CL": tr["s_CL_avg"][k12], "T_C": tr["T_CL_max_C"][k12], "Fw_an": tr["F_w_an_mmol"][k12], "Fw_CH": tr["F_w_CH_tot_mmol"][k12]},
                "h15_pm": {"i": tr["i_mA_cm2"][k15], "lam_min": tr["lam_min"][k15], "s_CL": tr["s_CL_avg"][k15], "T_C": tr["T_CL_max_C"][k15], "Fw_an": tr["F_w_an_mmol"][k15], "Fw_CH": tr["F_w_CH_tot_mmol"][k15]},
                "min_lam_24h": float(np.min(tr["lam_min"])),
                "min_aw_24h": float(np.min(tr["aw_CL_min"])),
                "min_sCL_24h": float(np.min(tr["s_CL_avg"])),
                "max_sCL_24h": float(np.max(tr["s_CL_avg"])),
                "max_T_C_24h": float(np.max(tr["T_CL_max_C"])),
                "rel_res_MEA": tr["rel_res_MEA"],
                "trajectory": tr,
            }
            print(f"  P5 {label:28s}: noon lamMn={tr['lam_min'][k12]:.2f} sCL={tr['s_CL_avg'][k12]:.3f} T={tr['T_CL_max_C'][k12]:.2f}C "
                  f"h9->h15 dsCL={tr['s_CL_avg'][k15]-tr['s_CL_avg'][k9]:+.4f} dFwAn={tr['F_w_an_mmol'][k15]-tr['F_w_an_mmol'][k9]:+.3f} res={tr['rel_res_MEA']:.1e}", flush=True)
        except Exception as e:
            out[label] = {"ok": False, "error": str(e)}
            print(f"  P5 {label}: FAILED: {e}", flush=True)
    return out


def main():
    t_start = time.time()
    results = {
        "P1_current_steps": run_P1_current_steps_and_timescales(),
        "P2_bohn2025": run_P2_bohn2025_pulse_rest(),
        "P3_marufu2026": run_P3_marufu2026_pulsing(),
        "P4_RH_steps": run_P4_RH_steps(),
        "P5_diurnal_solar": run_P5_diurnal_solar_ramp(),
    }
    results["total_wall_s"] = round(time.time() - t_start, 2)
    out_path = os.path.join(DATA_DIR, "transients_protocols.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path} in {results['total_wall_s']}s", flush=True)


if __name__ == "__main__":
    main()
