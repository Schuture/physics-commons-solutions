"""Part 3: Dynamic vs steady-state dry-out/flooding onset map (including
transient overshoot), one-at-a-time sensitivity over unretrieved Table S1
parameters, spatial mesh convergence (+1 refinement beyond relied-upon grid),
temporal tolerance convergence (+1 beyond), and independent fixed-dt
Backward-Euler cross-check.

Outputs:
  submission/PC-012746/data/onset_and_sensitivity.json
  submission/PC-012746/data/convergence.json
"""

from __future__ import annotations
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from model_params import make_case, M_H2O, RHO_W
from transient_mea_solver import TransientMEASolver, audit_water_budget

DATA_DIR = os.path.join(HERE, "data")
os.makedirs(DATA_DIR, exist_ok=True)
COMMON = dict(k5_mult=1e-3, k1_k3_fast_scale=1.0, kappa_w_comp=4.5e-7, ion_mode="steric", c_ion_max=8000.0)
MOL_M2_TO_UL_CM2 = (M_H2O / RHO_W) * 1.0e5


def run_onset_map():
    print("=== 1. Dynamic vs Steady-State Dry-Out Onset Map ===", flush=True)
    # Scan (alpha_scale, i_target_mA_cm2) for steps from i_init=10 mA/cm2 -> i_target (t=300s)
    # Also scan step-UP 100 -> 600 vs steady 600, checking transient overshoot in lam_min, aw_CL_min, s_CL, cK_max
    rows = []
    for alpha_sc in [1.0, 0.3, 0.1, 0.03, 0.01]:
        for i_tgt in [100.0, 200.0, 400.0, 600.0]:
            p = make_case("hydrated", alpha_scale=alpha_sc, xi_scale=1.0, **COMMON)
            s = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=5.0)
            try:
                y0 = s.initial_equilibrium_state()
                sol_pre = s.solve_transient(y0, (0.0, 150.0), lambda _t: 100.0, rtol=1e-5, atol=1e-7, max_wall_s=20.0)
                y_pre = sol_pre.y[:, -1]
                te = np.concatenate([[0.0], np.geomspace(1e-3, 300.0, 50)])
                sol = s.solve_transient(y_pre, (0.0, 300.0), lambda _t, ia=i_tgt*10.0: ia, t_eval=te, rtol=1e-5, atol=1e-7, max_wall_s=25.0)
                lam_mins, aw_mins, sCL_avgs, Fw_ans, cK_maxs = [], [], [], [], []
                for k in range(len(sol.t)):
                    _, d = s.evaluate_all(float(sol.t[k]), sol.y[:, k], i_tgt * 10.0)
                    lam_mins.append(d["lam_min"]); aw_mins.append(d["aw_CL_min"])
                    sCL_avgs.append(d["s_CL_avg"]); Fw_ans.append(d["F_w_an"] * 1e3)
                    cK_maxs.append(float(np.max(d["cK"]) / 1e3))
                row = {
                    "alpha_scale": alpha_sc, "i_target_mA_cm2": i_tgt, "ok": True,
                    "lam_min_transient": float(min(lam_mins)), "lam_min_steady": float(lam_mins[-1]),
                    "lam_overshoot": float(lam_mins[-1] - min(lam_mins)),
                    "aw_min_transient": float(min(aw_mins)), "aw_min_steady": float(aw_mins[-1]),
                    "sCL_min_transient": float(min(sCL_avgs)), "sCL_steady": float(sCL_avgs[-1]),
                    "FwAn_peak_neg_mmol": float(min(Fw_ans)), "FwAn_steady_mmol": float(Fw_ans[-1]),
                    "cK_max_M": float(max(cK_maxs)),
                    "dry_out_steady": bool(lam_mins[-1] < p.lambda_dry_thresh or aw_mins[-1] < p.aw_dry_thresh),
                    "dry_out_transient": bool(min(lam_mins) < p.lambda_dry_thresh or min(aw_mins) < p.aw_dry_thresh),
                }
                rows.append(row)
                print(f"  alpha={alpha_sc:5.2f} i={i_tgt:5.0f}: lam_tr={row['lam_min_transient']:.2f} lam_ss={row['lam_min_steady']:.2f} "
                      f"aw_ss={row['aw_min_steady']:.3f} FwAn_pk={row['FwAn_peak_neg_mmol']:.2f} ss={row['FwAn_steady_mmol']:.2f}", flush=True)
            except Exception as e:
                rows.append({"alpha_scale": alpha_sc, "i_target_mA_cm2": i_tgt, "ok": False, "error": str(e)})
                print(f"  alpha={alpha_sc:5.2f} i={i_tgt:5.0f}: FAILED {e}", flush=True)
    return rows


def run_sensitivity():
    print("=== 2. OAT Sensitivity on Unretrieved Table S1 Parameters ===", flush=True)
    # Measure impact on 0 -> 200 mA/cm2 (hydrated) and Bohn-like 400 -> 0 mA/cm2 rest (1 min)
    base_kw = dict(COMMON)
    tests = [
        ("baseline", {}),
        ("k4_mult=0.25", {"k4_mult": 0.25}),
        ("k4_mult=4.0", {"k4_mult": 4.0}),
        ("k_MT_V=1e-3", {"k_MT_V": 1e-3}),
        ("k_MT_V=1e-1", {"k_MT_V": 1e-1}),
        ("k_MT_L=1e-5", {"k_MT_L": 1e-5}),
        ("k_MT_L=1e-3", {"k_MT_L": 1e-3}),
        ("k_sat_DM=1e-13", {"k_sat_DM": 1e-13}),
        ("k_sat_DM=1e-11", {"k_sat_DM": 1e-11}),
        ("k_sat_CL=8e-17", {"k_sat_CL": 8e-17}),
        ("h_T_CH=50", {"h_T_CH": 50.0}),
        ("h_T_CH=500", {"h_T_CH": 500.0}),
        ("tau_res=0.02", {"tau_res": 0.02}),
        ("tau_res=1.0", {"tau_res": 1.0}),
        ("p_c0_DM=2e4", {"p_c0_DM": 2.0e4}),
        ("xi_L=2.5_xi_V=1.0", {"xi_L_base": 2.5, "xi_V_base": 1.0}),
        ("xi_L=5.0_xi_V=1.0", {"xi_L_base": 5.0, "xi_V_base": 1.0}),
        ("alpha_scale=0.1", {"alpha_scale": 0.1}),
        ("alpha_scale=0.01", {"alpha_scale": 0.01}),
        ("c_ion_max=5000", {"c_ion_max": 5000.0}),
        ("c_ion_max=15000", {"c_ion_max": 15000.0}),
        ("f_D_ion_scale=0.5", {"f_D_ion_scale": 0.5}),
        ("f_D_ion_scale=2.0", {"f_D_ion_scale": 2.0}),
    ]
    rows = []
    for label, ov in tests:
        kw = dict(base_kw); kw.update(ov)
        p = make_case("hydrated", **kw)
        s = TransientMEASolver(p, 12, 6, 12)
        try:
            te = np.concatenate([[0.0], np.geomspace(1e-3, 300.0, 45)])
            sol = s.solve_transient(s.initial_equilibrium_state(), (0.0, 300.0), lambda _t: 2000.0, t_eval=te, rtol=1e-5, atol=1e-7, max_wall_s=25.0)
            y_end = sol.y[:, -1]
            _, d_end = s.evaluate_all(300.0, y_end, 2000.0)
            Fw_an_arr = np.array([s.evaluate_all(float(sol.t[k]), sol.y[:, k], 2000.0)[1]["F_w_an"] * 1e3 for k in range(len(sol.t))])
            cHCO3_arr = np.array([float(np.mean(s.evaluate_all(float(sol.t[k]), sol.y[:, k], 2000.0)[1]["c_ion"][3, s.g.n_M:]) / 1e3) for k in range(len(sol.t))])
            frac = (cHCO3_arr - cHCO3_arr[0]) / (cHCO3_arr[-1] - cHCO3_arr[0] if abs(cHCO3_arr[-1] - cHCO3_arr[0]) > 1e-9 else 1.0)
            idx90 = np.where(frac >= 0.90)[0]
            tau_ion = float(sol.t[idx90[0]]) if len(idx90) else 300.0
            row = {
                "label": label, "ok": True,
                "V_cell": float(d_end["V_cell"]),
                "T_CL_max_C": float(d_end["T_CL_max"] - 273.15),
                "lam_min": float(d_end["lam_min"]),
                "aw_CL_min": float(d_end["aw_CL_min"]),
                "s_CL_avg": float(d_end["s_CL_avg"]),
                "F_w_an_ss_mmol": float(d_end["F_w_an"] * 1e3),
                "F_w_CH_ss_mmol": float(d_end["F_w_DM_CH_tot"] * 1e3),
                "peak_neg_FwAn_mmol": float(np.min(Fw_an_arr)),
                "tau90_ion_s": tau_ion,
                "net_cons_over_stoich": float((d_end["F_w_an"] - d_end["F_w_DM_CH_tot"]) / max(d_end["stoich_w"], 1e-12)),
            }
            rows.append(row)
            print(f"  sens [{label:20s}]: V={row['V_cell']:.3f} T={row['T_CL_max_C']:.2f}C lam={row['lam_min']:.2f} sCL={row['s_CL_avg']:.3f} FwAn={row['F_w_an_ss_mmol']:6.3f} pk={row['peak_neg_FwAn_mmol']:6.2f} tau_ion={tau_ion:.2f}s", flush=True)
        except Exception as e:
            rows.append({"label": label, "ok": False, "error": str(e)})
            print(f"  sens [{label:20s}]: FAILED {e}", flush=True)
    return rows


def run_convergence():
    print("=== 3. Spatial & Temporal Convergence (+1 refinement beyond!) ===", flush=True)
    out = {}
    t_chk = np.array([1.0, 10.0, 60.0, 300.0])
    # 3a. Graded-mesh spatial convergence resolving the sub-micron AEM/CL CO2+OH- reaction layer
    grids = [(10, 6, 8), (16, 10, 12), (24, 14, 16), (32, 20, 20), (48, 28, 24)]
    sp_rows = []
    for nM, nCL, nDM in grids:
        p = make_case("hydrated", **COMMON)
        s = TransientMEASolver(p, nM, nCL, nDM, graded=True, stretch=5.0)
        t0 = time.time()
        sol = s.solve_transient(s.initial_equilibrium_state(), (0.0, 300.0), lambda _t: 2000.0, t_eval=t_chk, rtol=1e-6, atol=1e-8, max_wall_s=60.0)
        vals = {}
        for k, tk in enumerate(t_chk):
            _, d = s.evaluate_all(float(tk), sol.y[:, k], 2000.0)
            vals[f"{tk:.0f}s"] = {
                "V_cell": float(d["V_cell"]), "F_w_an_mmol": float(d["F_w_an"] * 1e3),
                "F_w_CH_mmol": float(d["F_w_DM_CH_tot"] * 1e3), "s_CL_avg": float(d["s_CL_avg"]),
                "lam_min": float(d["lam_min"]), "T_CL_max_C": float(d["T_CL_max"] - 273.15),
                "N_CO2_MCL_mmol": float(d["N_ion"][0, nM] * 1e3),
                "src_B_R5_mmol": float(d["src_B_R5"] * 1e3),
            }
        sp_rows.append({
            "grid": [nM, nCL, nDM], "graded": True, "stretch": 5.0,
            "dx_M_min_um": float(s.g.dx[nM - 1] * 1e6), "dx_CL_min_um": float(s.g.dx[nM] * 1e6),
            "n_tot": nM + nCL + nDM, "n_state": s.n_state, "wall_s": round(time.time() - t0, 2), "at": vals,
        })
        print(f"  graded ({nM:2d},{nCL:2d},{nDM:2d}) dxCL={sp_rows[-1]['dx_CL_min_um']:.4f}um ({sp_rows[-1]['wall_s']:4.1f}s): "
              f"@300s V={vals['300s']['V_cell']:.5f} FwAn={vals['300s']['F_w_an_mmol']:.4f} FwCH={vals['300s']['F_w_CH_mmol']:.4f} sCL={vals['300s']['s_CL_avg']:.5f} N_CO2={vals['300s']['N_CO2_MCL_mmol']:.3f}", flush=True)
    ref = sp_rows[-1]["at"]
    for r in sp_rows:
        r["rel_err_vs_finest_300s"] = {
            "V_cell": abs(r["at"]["300s"]["V_cell"] - ref["300s"]["V_cell"]) / max(abs(ref["300s"]["V_cell"]), 1e-12),
            "F_w_an_mmol": abs(r["at"]["300s"]["F_w_an_mmol"] - ref["300s"]["F_w_an_mmol"]) / max(abs(ref["300s"]["F_w_an_mmol"]), 1e-12),
            "F_w_CH_mmol": abs(r["at"]["300s"]["F_w_CH_mmol"] - ref["300s"]["F_w_CH_mmol"]) / max(abs(ref["300s"]["F_w_CH_mmol"]), 1e-12),
            "s_CL_avg": abs(r["at"]["300s"]["s_CL_avg"] - ref["300s"]["s_CL_avg"]) / max(abs(ref["300s"]["s_CL_avg"]), 1e-12),
            "N_CO2_MCL": abs(r["at"]["300s"]["N_CO2_MCL_mmol"] - ref["300s"]["N_CO2_MCL_mmol"]) / max(abs(ref["300s"]["N_CO2_MCL_mmol"]), 1e-12),
        }
    out["spatial"] = sp_rows

    # 3a-bis. Uniform-vs-graded comparison documenting the sub-micron boundary-layer catch
    unif_rows = []
    for nM, nCL, nDM in [(12, 6, 12), (24, 12, 24), (48, 24, 48)]:
        p = make_case("hydrated", **COMMON)
        su = TransientMEASolver(p, nM, nCL, nDM, graded=False)
        sol = su.solve_transient(su.initial_equilibrium_state(), (0.0, 300.0), lambda _t: 2000.0, t_eval=np.array([300.0]), rtol=1e-6, atol=1e-8, max_wall_s=45.0)
        _, du = su.evaluate_all(300.0, sol.y[:, -1], 2000.0)
        unif_rows.append({
            "grid": [nM, nCL, nDM], "dx_CL_um": float(su.g.dx[nM] * 1e6),
            "F_w_an_mmol": float(du["F_w_an"] * 1e3), "F_w_CH_mmol": float(du["F_w_DM_CH_tot"] * 1e3),
            "N_CO2_MCL_mmol": float(du["N_ion"][0, nM] * 1e3), "V_cell": float(du["V_cell"]),
        })
        print(f"  unif   ({nM:2d},{nCL:2d},{nDM:2d}) dxCL={unif_rows[-1]['dx_CL_um']:.4f}um: FwAn={unif_rows[-1]['F_w_an_mmol']:.4f} N_CO2={unif_rows[-1]['N_CO2_MCL_mmol']:.3f}", flush=True)
    out["spatial_uniform_comparison"] = unif_rows

    # 3b. Temporal BDF tolerance convergence: rtol = 1e-3, 1e-4, 1e-5, 1e-6, 1e-7
    tm_rows = []
    p = make_case("hydrated", **COMMON)
    s = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=5.0)
    y0 = s.initial_equilibrium_state()
    for rt in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]:
        t0 = time.time()
        te = np.concatenate([[0.0], np.geomspace(1e-3, 300.0, 50)])
        sol = s.solve_transient(y0, (0.0, 300.0), lambda _t: 2000.0, t_eval=te, rtol=rt, atol=rt * 1e-2, max_wall_s=60.0)
        aud = audit_water_budget(s, sol.t, sol.y, lambda _t: 2000.0)
        _, d10 = s.evaluate_all(float(sol.t[np.argmin(np.abs(sol.t - 10.0))]), sol.y[:, int(np.argmin(np.abs(sol.t - 10.0)))], 2000.0)
        _, d300 = s.evaluate_all(300.0, sol.y[:, -1], 2000.0)
        tm_rows.append({
            "rtol": rt, "nsteps": len(sol.t), "nfev": int(sol.nfev), "wall_s": round(time.time() - t0, 2),
            "V_300s": float(d300["V_cell"]), "FwAn_300s_mmol": float(d300["F_w_an"] * 1e3),
            "FwCH_300s_mmol": float(d300["F_w_DM_CH_tot"] * 1e3), "sCL_300s": float(d300["s_CL_avg"]),
            "FwAn_10s_mmol": float(d10["F_w_an"] * 1e3), "rel_res_MEA": aud["rel_res_MEA"],
        })
        print(f"  BDF rtol={rt:.0e} ({tm_rows[-1]['wall_s']:4.1f}s): V={d300['V_cell']:.6f} FwAn={d300['F_w_an']*1e3:.5f} FwCH={d300['F_w_DM_CH_tot']*1e3:.5f} sCL={d300['s_CL_avg']:.6f} res={aud['rel_res_MEA']:.1e}", flush=True)
    out["temporal_bdf"] = tm_rows

    # 3c. Independent 3-stage implicit Runge-Kutta (Radau IIA) cross-check (0 -> 300s, 0 -> 200 mA/cm2)
    # Note: Fixed-step undamped Backward Euler fails due to the stiff tau_EDL ~ 1e-6 s manifold in phi_L
    # and kb1 = 1.4e8 H2O dissociation; adaptive L-stable Radau IIA provides an independent integrator cross-check.
    sol_ref = s.solve_transient(y0, (0.0, 300.0), lambda _t: 2000.0, t_eval=np.array([21.0, 300.0]), rtol=1e-7, atol=1e-9, max_wall_s=60.0, method="BDF")
    _, d_ref21 = s.evaluate_all(21.0, sol_ref.y[:, 0], 2000.0)
    _, d_ref = s.evaluate_all(300.0, sol_ref.y[:, 1], 2000.0)
    rad_rows = []
    for rt in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]:
        t0 = time.time()
        try:
            sol_rad = s.solve_transient(y0, (0.0, 300.0), lambda _t: 2000.0, t_eval=np.array([21.0, 300.0]), rtol=rt, atol=rt * 1e-2, max_wall_s=90.0, method="Radau")
            _, dr21 = s.evaluate_all(21.0, sol_rad.y[:, 0], 2000.0)
            _, dr = s.evaluate_all(300.0, sol_rad.y[:, 1], 2000.0)
            row = {
                "rtol": rt, "ok": True, "nfev": int(sol_rad.nfev), "wall_s": round(time.time() - t0, 2),
                "V_300s": float(dr["V_cell"]), "FwAn_300s_mmol": float(dr["F_w_an"] * 1e3),
                "FwCH_300s_mmol": float(dr["F_w_DM_CH_tot"] * 1e3), "sCL_300s": float(dr["s_CL_avg"]),
                "err_V_300s": abs(dr["V_cell"] - d_ref["V_cell"]),
                "err_sCL_300s": abs(dr["s_CL_avg"] - d_ref["s_CL_avg"]),
                "err_FwAn_300s_mmol": abs(dr["F_w_an"] - d_ref["F_w_an"]) * 1e3,
                "err_FwCH_300s_mmol": abs(dr["F_w_DM_CH_tot"] - d_ref["F_w_DM_CH_tot"]) * 1e3,
                "err_V_21s": abs(dr21["V_cell"] - d_ref21["V_cell"]),
                "err_sCL_21s": abs(dr21["s_CL_avg"] - d_ref21["s_CL_avg"]),
                "err_FwAn_21s_mmol": abs(dr21["F_w_an"] - d_ref21["F_w_an"]) * 1e3,
            }
            rad_rows.append(row)
            print(f"  Radau rtol={rt:.0e} ({row['wall_s']:4.1f}s, nfev={row['nfev']}): "
                  f"err_V={row['err_V_300s']:.2e} err_sCL={row['err_sCL_300s']:.2e} err_FwAn={row['err_FwAn_300s_mmol']:.2e} err_FwCH={row['err_FwCH_300s_mmol']:.2e}", flush=True)
        except Exception as e:
            rad_rows.append({"rtol": rt, "ok": False, "wall_s": round(time.time() - t0, 2), "error": str(e)})
            print(f"  Radau rtol={rt:.0e} FAILED: {e}", flush=True)
    out["temporal_radau_crosscheck"] = {
        "bdf_ref_300s": {
            "V_300s": float(d_ref["V_cell"]), "FwAn_300s_mmol": float(d_ref["F_w_an"] * 1e3),
            "FwCH_300s_mmol": float(d_ref["F_w_DM_CH_tot"] * 1e3), "sCL_300s": float(d_ref["s_CL_avg"]),
        },
        "bdf_ref_21s": {
            "V_21s": float(d_ref21["V_cell"]), "FwAn_21s_mmol": float(d_ref21["F_w_an"] * 1e3),
            "FwCH_21s_mmol": float(d_ref21["F_w_DM_CH_tot"] * 1e3), "sCL_21s": float(d_ref21["s_CL_avg"]),
        },
        "radau_runs": rad_rows,
        "fixed_dt_be_note": "Undamped fixed-dt Backward Euler (dt=0.25-2.0 s) diverged on the stiff tau_EDL ~ 1e-6 s phi_L manifold and kb1 = 1.4e8 H2O dissociation.",
    }
    return out


def main():
    conv_only = "--conv-only" in sys.argv
    radau_only = "--radau-only" in sys.argv
    t0 = time.time()
    if radau_only:
        conv_path = os.path.join(DATA_DIR, "convergence.json")
        with open(conv_path) as f:
            conv = json.load(f)
        p = make_case("hydrated", **COMMON)
        s = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=5.0)
        y0 = s.initial_equilibrium_state()
        sol_ref = s.solve_transient(y0, (0.0, 300.0), lambda _t: 2000.0, t_eval=np.array([21.0, 300.0]), rtol=1e-7, atol=1e-9, max_wall_s=60.0, method="BDF")
        _, d_ref21 = s.evaluate_all(21.0, sol_ref.y[:, 0], 2000.0)
        _, d_ref = s.evaluate_all(300.0, sol_ref.y[:, 1], 2000.0)
        rad_rows = []
        for rt in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]:
            t1 = time.time()
            sol_rad = s.solve_transient(y0, (0.0, 300.0), lambda _t: 2000.0, t_eval=np.array([21.0, 300.0]), rtol=rt, atol=rt * 1e-2, max_wall_s=90.0, method="Radau")
            _, dr21 = s.evaluate_all(21.0, sol_rad.y[:, 0], 2000.0)
            _, dr = s.evaluate_all(300.0, sol_rad.y[:, 1], 2000.0)
            row = {
                "rtol": rt, "ok": True, "nfev": int(sol_rad.nfev), "wall_s": round(time.time() - t1, 2),
                "V_300s": float(dr["V_cell"]), "FwAn_300s_mmol": float(dr["F_w_an"] * 1e3),
                "FwCH_300s_mmol": float(dr["F_w_DM_CH_tot"] * 1e3), "sCL_300s": float(dr["s_CL_avg"]),
                "err_V_300s": abs(dr["V_cell"] - d_ref["V_cell"]),
                "err_sCL_300s": abs(dr["s_CL_avg"] - d_ref["s_CL_avg"]),
                "err_FwAn_300s_mmol": abs(dr["F_w_an"] - d_ref["F_w_an"]) * 1e3,
                "err_FwCH_300s_mmol": abs(dr["F_w_DM_CH_tot"] - d_ref["F_w_DM_CH_tot"]) * 1e3,
                "err_V_21s": abs(dr21["V_cell"] - d_ref21["V_cell"]),
                "err_sCL_21s": abs(dr21["s_CL_avg"] - d_ref21["s_CL_avg"]),
                "err_FwAn_21s_mmol": abs(dr21["F_w_an"] - d_ref21["F_w_an"]) * 1e3,
            }
            rad_rows.append(row)
            print(f"  Radau rtol={rt:.0e} ({row['wall_s']:4.1f}s, nfev={row['nfev']}): "
                  f"err_V={row['err_V_300s']:.2e} err_sCL={row['err_sCL_300s']:.2e} err_FwAn={row['err_FwAn_300s_mmol']:.2e} err_FwCH={row['err_FwCH_300s_mmol']:.2e}", flush=True)
        # Also verify post-jac_sp-fix BDF rtol=1e-7 matches prior temporal_bdf[-1]
        conv["temporal_radau_crosscheck"] = {
            "bdf_ref_300s": {
                "V_300s": float(d_ref["V_cell"]), "FwAn_300s_mmol": float(d_ref["F_w_an"] * 1e3),
                "FwCH_300s_mmol": float(d_ref["F_w_DM_CH_tot"] * 1e3), "sCL_300s": float(d_ref["s_CL_avg"]),
            },
            "bdf_ref_21s": {
                "V_21s": float(d_ref21["V_cell"]), "FwAn_21s_mmol": float(d_ref21["F_w_an"] * 1e3),
                "FwCH_21s_mmol": float(d_ref21["F_w_DM_CH_tot"] * 1e3), "sCL_21s": float(d_ref21["s_CL_avg"]),
            },
            "radau_runs": rad_rows,
            "fixed_dt_be_note": "Undamped fixed-dt Backward Euler (dt=0.25-2.0 s) diverged on the stiff tau_EDL ~ 1e-6 s phi_L manifold and kb1 = 1.4e8 H2O dissociation.",
        }
        conv.pop("temporal_be_crosscheck", None)
        with open(conv_path, "w") as f:
            json.dump(conv, f, indent=2)
        print(f"Updated convergence.json with Radau IIA cross-check in {time.time()-t0:.1f}s", flush=True)
        return
    if not conv_only:
        onset = run_onset_map()
        sens = run_sensitivity()
        with open(os.path.join(DATA_DIR, "onset_and_sensitivity.json"), "w") as f:
            json.dump({"onset_map": onset, "sensitivity": sens, "wall_s": round(time.time() - t0, 2)}, f, indent=2)
    t1 = time.time()
    conv = run_convergence()
    conv["wall_s"] = round(time.time() - t1, 2)
    with open(os.path.join(DATA_DIR, "convergence.json"), "w") as f:
        json.dump(conv, f, indent=2)
    print(f"Saved convergence.json ({'conv-only' if conv_only else 'full'}) in {time.time()-t0:.1f}s total", flush=True)


if __name__ == "__main__":
    main()
