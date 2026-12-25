"""Part 1: Steady-state validation against Heydari et al. (2026) benchmarks,
membrane thickness sweep, CO2-limited OH- crossover, steric vs ideal ion mode,
analytical limiting cases, and numerical regularization invariance checks.
Outputs: submission/PC-012746/data/validation_steady.json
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

from model_params import make_case, F, R, V_W, M_H2O, RHO_W
from transient_mea_solver import TransientMEASolver, audit_water_budget

DATA_DIR = os.path.join(HERE, "data")
os.makedirs(DATA_DIR, exist_ok=True)

COMMON = dict(k5_mult=1e-3, k1_k3_fast_scale=1.0, kappa_w_comp=4.5e-7, ion_mode="steric", c_ion_max=8000.0)


def run_sweep(case_name: str, i_mA_list, grid=(24, 14, 16), t_end=300.0, **extra):
    kw = dict(COMMON)
    kw.update(extra)
    p = make_case(case_name, **kw)
    s = TransientMEASolver(p, *grid, graded=True, stretch=5.0)
    y = s.initial_equilibrium_state()
    rows = []
    profiles = {}
    for i_mA in i_mA_list:
        i_app = i_mA * 10.0
        t0 = time.time()
        try:
            te = np.concatenate([[0.0], np.geomspace(1e-4, t_end, 60)])
            sol = s.solve_transient(y, (0.0, t_end), lambda _t, ia=i_app: ia, t_eval=te, rtol=1e-5, atol=1e-7, max_wall_s=25.0)
            y = sol.y[:, -1]
            dydt, d = s.evaluate_all(t_end, y, i_app)
            aud = audit_water_budget(s, sol.t, sol.y, lambda _t, ia=i_app: ia)
            sto = max(d["stoich_w"], 1e-12)
            net_c = (d["F_w_an"] - d["F_w_DM_CH_tot"]) / sto if i_mA > 0 else 0.0
            # Anion fractions & transference numbers in AEM (at mid-membrane)
            im = grid[0] // 2
            c_an = d["c_ion"][2:5, im]  # OH-, HCO3-, CO3^2-
            c_an_tot = max(float(np.sum(c_an)), 1e-12)
            f_an = (c_an / c_an_tot).tolist()
            # Transference numbers t_j = z_j * F * N_j / i_L at mid-membrane face
            t_j = {}
            if i_app > 0:
                t_j = {
                    "OH": float(-F * d["N_ion"][2, im] / i_app),
                    "HCO3": float(-F * d["N_ion"][3, im] / i_app),
                    "CO3": float(-2.0 * F * d["N_ion"][4, im] / i_app),
                    "K": float(F * d["N_K"][im] / i_app),
                }
            row = {
                "i_mA_cm2": i_mA, "ok": True, "wall_s": round(time.time() - t0, 2),
                "V_cell": d["V_cell"], "FE_CO": d["FE_CO"], "FE_H2": d["FE_H2"],
                "T_CL_max_C": d["T_CL_max"] - 273.15,
                "lam_avg": d["lam_avg"], "lam_min": d["lam_min"],
                "aw_CL_min": d["aw_CL_min"], "s_CL_avg": d["s_CL_avg"], "s_DM_avg": d["s_DM_avg"],
                "F_w_an_mmol": d["F_w_an"] * 1e3, "F_w_an_diff_mmol": d["F_w_an_diff"] * 1e3,
                "F_w_an_eod_mmol": d["F_w_an_eod"] * 1e3,
                "F_w_CH_tot_mmol": d["F_w_DM_CH_tot"] * 1e3,
                "F_w_CH_vap_mmol": d["F_w_DM_CH_vap"] * 1e3,
                "F_w_CH_liq_mmol": d["F_w_DM_CH_liq"] * 1e3,
                "src_CT_w_mmol": d["src_CT_w"] * 1e3, "src_B_w_mmol": d["src_B_w"] * 1e3,
                "src_B_R5_mmol": d["src_B_R5"] * 1e3, "src_GI_mmol": d["src_GI"] * 1e3,
                "stoich_w_mmol": d["stoich_w"] * 1e3,
                "net_cons_over_stoich": net_c,
                "beta_an": d["F_w_an"] / (i_app / F) if i_app > 0 else 0.0,
                "cK_max_M": float(np.max(d["cK"]) / 1e3),
                "cCO3_max_M": float(np.max(d["c_ion"][4]) / 1e3),
                "cOH_CL_M": float(np.mean(d["c_ion"][2, grid[0]:]) / 1e3),
                "anion_frac_mid_OH_HCO3_CO3": f_an,
                "transference_mid": t_j,
                "rel_res_MEA": aud["rel_res_MEA"],
                "ss_max_dsdt": float(np.max(np.abs(dydt[s.sl_s]))),
                "ss_max_dmudt": float(np.max(np.abs(dydt[s.sl_mu]))),
            }
            rows.append(row)
            if i_mA in (10.0, 100.0, 200.0, 600.0, 1000.0):
                profiles[f"{i_mA:.0f}"] = {
                    "x_ion_um": (s.g.x[:s.g.n_ion] * 1e6).tolist(),
                    "lam": d["lam"].tolist(),
                    "a_w": d["a_w"].tolist(),
                    "c_HCO3_M": (d["c_ion"][3] / 1e3).tolist(),
                    "c_CO3_M": (d["c_ion"][4] / 1e3).tolist(),
                    "c_OH_M": (d["c_ion"][2] / 1e3).tolist(),
                    "c_K_M": (d["cK"] / 1e3).tolist(),
                    "x_por_um": (s.g.x[s.g.n_M:] * 1e6).tolist(),
                    "s": d["s"].tolist(),
                    "RH_por": d["RH_por"].tolist(),
                    "x_tot_um": (s.g.x * 1e6).tolist(),
                    "T_C": (d["T"] - 273.15).tolist(),
                }
            print(f"  [{case_name} L={p.L_M*1e6:.0f}um] i={i_mA:6.1f} V={row['V_cell']:.3f} FE={row['FE_CO']:.3f} lamMn={row['lam_min']:.2f} FwAn={row['F_w_an_mmol']:7.3f} FwCH={row['F_w_CH_tot_mmol']:6.3f} Net/St={net_c:6.3f} res={aud['rel_res_MEA']:.1e}", flush=True)
        except Exception as e:
            rows.append({"i_mA_cm2": i_mA, "ok": False, "error": str(e)})
            print(f"  [{case_name} L={p.L_M*1e6:.0f}um] i={i_mA:6.1f} FAILED: {e}", flush=True)
    return {"case": case_name, "params_override": extra, "rows": rows, "profiles": profiles}


def run_analytical_limits():
    out = {}
    # Limit 1: Zero-buffer isothermal stoichiometric limit (beta = 0.5*FE_CO + 1.0*FE_H2)
    p_nb = make_case("hydrated", buffers_enabled=False, isothermal=True, **COMMON)
    s_nb = TransientMEASolver(p_nb, 16, 10, 12, graded=True, stretch=5.0)
    sol = s_nb.solve_transient(s_nb.initial_equilibrium_state(), (0.0, 400.0), lambda _t: 2000.0, rtol=1e-6, atol=1e-8, max_wall_s=25.0)
    _, d = s_nb.evaluate_all(400.0, sol.y[:, -1], 2000.0)
    beta = d["F_w_an"] / (2000.0 / F)
    beta_exact = 0.5 * d["FE_CO"] + 1.0 * d["FE_H2"]
    out["zero_buffer_isothermal_200mA"] = {
        "beta_num": float(beta), "beta_exact": float(beta_exact),
        "rel_err": abs(beta - beta_exact) / beta_exact,
        "Fw_CH_mmol": float(d["F_w_DM_CH_tot"] * 1e3), "FE_CO": float(d["FE_CO"]),
        "src_B_w": float(d["src_B_w"]),
    }
    print(f"LIMIT 1 zero-buffer: beta={beta:.5f} vs exact={beta_exact:.5f} (rel err {out['zero_buffer_isothermal_200mA']['rel_err']:.2e})", flush=True)

    # Limit 2: Isothermal vs Non-isothermal at 600 mA/cm2 (hydrated)
    res_iso = {}
    for iso in (True, False):
        p = make_case("hydrated", isothermal=iso, **COMMON)
        s = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=5.0)
        sol = s.solve_transient(s.initial_equilibrium_state(), (0.0, 300.0), lambda _t: 6000.0, rtol=1e-5, atol=1e-7, max_wall_s=25.0)
        _, d = s.evaluate_all(300.0, sol.y[:, -1], 6000.0)
        res_iso["isothermal" if iso else "non_isothermal"] = {
            "T_CL_max_C": float(d["T_CL_max"] - 273.15),
            "F_w_an_mmol": float(d["F_w_an"] * 1e3),
            "F_w_CH_vap_mmol": float(d["F_w_DM_CH_vap"] * 1e3),
            "F_w_CH_tot_mmol": float(d["F_w_DM_CH_tot"] * 1e3),
            "net_cons_over_stoich": float((d["F_w_an"] - d["F_w_DM_CH_tot"]) / max(d["stoich_w"], 1e-12)),
        }
    out["isothermal_vs_nonisothermal_600mA"] = res_iso
    print(f"LIMIT 2 iso vs non-iso @600mA: FwCH_vap iso={res_iso['isothermal']['F_w_CH_vap_mmol']:.4f} vs non-iso={res_iso['non_isothermal']['F_w_CH_vap_mmol']:.4f} mmol/m2/s", flush=True)

    # Limit 3: Exact 1D linear diffusion Fourier-series benchmark on FV grid (tests time integrator + FV operator!)
    L = 50.0e-6; D = 3.0e-10; n = 40; dx = L / n
    x = (np.arange(n) + 0.5) * dx
    t_eval = np.array([0.2, 0.5, 1.0, 2.0, 5.0])
    # BC: c(0,t)=0, dc/dx(L,t)=0, c(x,0)=1
    def exact_fourier(x_arr, t):
        val = np.zeros_like(x_arr)
        for m in range(200):
            km = (m + 0.5) * math.pi / L
            val += (4.0 / ((2 * m + 1) * math.pi)) * np.sin(km * x_arr) * math.exp(-D * km * km * t)
        return val
    def fv_rhs(_t, c):
        F_f = np.zeros(n + 1)
        F_f[0] = -D * (c[0] - 0.0) / (0.5 * dx)
        F_f[1:n] = -D * (c[1:] - c[:-1]) / dx
        return -(F_f[1:] - F_f[:-1]) / dx
    from scipy.integrate import solve_ivp
    sol_f = solve_ivp(fv_rhs, (0.0, 5.0), np.ones(n), method="BDF", t_eval=t_eval, rtol=1e-9, atol=1e-11)
    errs = [float(np.max(np.abs(sol_f.y[:, k] - exact_fourier(x, float(t_eval[k]))))) for k in range(len(t_eval))]
    out["linear_diffusion_fourier_benchmark"] = {"n_cells": n, "t_s": t_eval.tolist(), "linf_err": errs, "max_linf_err": max(errs)}
    print(f"LIMIT 3 Fourier diffusion FV (n={n}): max L_inf err = {max(errs):.2e}", flush=True)

    # Limit 4: Numerical regularization invariance (hydrated @ 200 mA/cm2, t=200s)
    inv_rows = []
    for label, kw in [
        ("baseline (k5=1e-3, k13=1.0, kap=4.5e-7, Cdl=0.05)", dict(k5_mult=1e-3, k1_k3_fast_scale=1.0, kappa_w_comp=4.5e-7, C_dl_area_CL=0.05)),
        ("k5=1e-4", dict(k5_mult=1e-4, k1_k3_fast_scale=1.0, kappa_w_comp=4.5e-7, C_dl_area_CL=0.05)),
        ("k5=1e-2", dict(k5_mult=1e-2, k1_k3_fast_scale=1.0, kappa_w_comp=4.5e-7, C_dl_area_CL=0.05)),
        ("kap=4.5e-8", dict(k5_mult=1e-3, k1_k3_fast_scale=1.0, kappa_w_comp=4.5e-8, C_dl_area_CL=0.05)),
        ("Cdl=0.005", dict(k5_mult=1e-3, k1_k3_fast_scale=1.0, kappa_w_comp=4.5e-7, C_dl_area_CL=0.005)),
    ]:
        p = make_case("hydrated", ion_mode="steric", c_ion_max=8000.0, **kw)
        s = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=5.0)
        sol = s.solve_transient(s.initial_equilibrium_state(), (0.0, 150.0), lambda _t: 2000.0, rtol=1e-5, atol=1e-7, max_wall_s=25.0)
        _, d = s.evaluate_all(150.0, sol.y[:, -1], 2000.0)
        inv_rows.append({
            "label": label, "V_cell": float(d["V_cell"]), "FE_CO": float(d["FE_CO"]),
            "F_w_an_mmol": float(d["F_w_an"] * 1e3), "F_w_CH_mmol": float(d["F_w_DM_CH_tot"] * 1e3),
            "s_CL_avg": float(d["s_CL_avg"]), "lam_min": float(d["lam_min"]),
        })
        print(f"LIMIT 4 inv [{label:48s}]: V={d['V_cell']:.5f} FwAn={d['F_w_an']*1e3:.4f} sCL={d['s_CL_avg']:.5f}", flush=True)
    out["regularization_invariance_200mA"] = inv_rows

    # Limit 5: Near-OCV equilibrium check (0.01 mA/cm^2 = 0.1 A/m^2 trickle pins Tafel gauge; i/F = 1e-3 mmol/m^2/s)
    p_oc = make_case("hydrated", **COMMON)
    s_oc = TransientMEASolver(p_oc, 12, 6, 12)
    y_oc = s_oc.initial_equilibrium_state(s_init_CL=p_oc.s_0_CL, s_init_DM=p_oc.s_res_DM)
    sol_oc = s_oc.solve_transient(y_oc, (0.0, 200.0), lambda _t: 0.1, rtol=1e-5, atol=1e-7, max_wall_s=20.0)
    _, d_oc = s_oc.evaluate_all(200.0, sol_oc.y[:, -1], 0.1)
    out["ocv_equilibrium"] = {
        "lam_avg": float(d_oc["lam_avg"]), "aw_CL_min": float(d_oc["aw_CL_min"]),
        "s_CL_avg": float(d_oc["s_CL_avg"]), "s_DM_avg": float(d_oc["s_DM_avg"]),
        "T_CL_max_C": float(d_oc["T_CL_max"] - 273.15),
        "F_w_an_mmol": float(d_oc["F_w_an"] * 1e3), "F_w_CH_mmol": float(d_oc["F_w_DM_CH_tot"] * 1e3),
    }
    print(f"LIMIT 5 OCV: lam={d_oc['lam_avg']:.4f} sCL={d_oc['s_CL_avg']:.4f} FwAn={d_oc['F_w_an']*1e3:.4f} FwCH={d_oc['F_w_DM_CH_tot']*1e3:.4f}", flush=True)
    return out


def main():
    t_start = time.time()
    results = {}
    i_grid_full = [10.0, 25.0, 50.0, 100.0, 130.0, 200.0, 400.0, 600.0, 1000.0]
    print("=== 1. Heydari hydrated (50 um) ===", flush=True)
    results["hydrated_50um"] = run_sweep("hydrated", i_grid_full, grid=(24, 14, 16))
    print("=== 2. Heydari balanced (50 um) ===", flush=True)
    results["balanced_50um"] = run_sweep("balanced", [10.0, 50.0, 100.0, 130.0, 200.0, 400.0, 600.0], grid=(20, 12, 12))
    print("=== 3. Heydari dehydrated (50 um) ===", flush=True)
    results["dehydrated_50um"] = run_sweep("dehydrated", [10.0, 50.0, 100.0, 130.0, 200.0], grid=(20, 12, 12))
    print("=== 4. Experimental Tokuyama A201 (Table 2) ===", flush=True)
    results["exp_A201_50um"] = run_sweep("exp_A201", [10.0, 50.0, 100.0, 130.0, 200.0, 400.0, 600.0], grid=(20, 12, 12))
    print("=== 5. Membrane thickness sweep (20 um & 80 um, hydrated) ===", flush=True)
    results["hydrated_20um"] = run_sweep("hydrated", [10.0, 50.0, 100.0, 200.0, 400.0, 600.0, 1000.0], grid=(16, 10, 12), L_M=20.0e-6)
    results["hydrated_80um"] = run_sweep("hydrated", [10.0, 50.0, 100.0, 200.0, 400.0, 600.0, 1000.0], grid=(24, 10, 12), L_M=80.0e-6)
    print("=== 6. CO2-limited cathode (Heydari Sec. 3.5) ===", flush=True)
    results["hydrated_CO2lim"] = run_sweep("hydrated", [10.0, 100.0, 200.0, 400.0, 600.0], grid=(16, 10, 12), c_CO2_limit_mult=0.05)
    print("=== 7. Ion-mode comparison (ideal vs steric 8M vs 15M at 1000 mA/cm2) ===", flush=True)
    im_cmp = []
    for mode, cmax in [("ideal", 8000.0), ("steric", 15000.0), ("steric", 8000.0), ("steric", 5000.0)]:
        p = make_case("hydrated", k5_mult=1e-3, k1_k3_fast_scale=1.0, kappa_w_comp=4.5e-7, ion_mode=mode, c_ion_max=cmax)
        s = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=5.0)
        try:
            # Smooth continuation 100 -> 400 -> 1000 mA/cm2
            yw = s.initial_equilibrium_state()
            for ia in (1000.0, 4000.0, 10000.0):
                sol = s.solve_transient(yw, (0.0, 200.0 if ia < 10000.0 else 300.0), lambda _t, _ia=ia: _ia, rtol=1e-5, atol=1e-7, max_wall_s=30.0)
                yw = sol.y[:, -1]
            _, d = s.evaluate_all(300.0, yw, 10000.0)
            im_cmp.append({
                "ion_mode": mode, "c_ion_max_M": cmax / 1e3, "ok": True, "V_cell": float(d["V_cell"]),
                "F_w_an_mmol": float(d["F_w_an"] * 1e3), "F_w_CH_mmol": float(d["F_w_DM_CH_tot"] * 1e3),
                "net_cons_over_stoich": float((d["F_w_an"] - d["F_w_DM_CH_tot"]) / d["stoich_w"]),
                "N_HCO3_an_mmol": float(d["N_ion"][3, 0] * 1e3), "N_CO3_an_mmol": float(d["N_ion"][4, 0] * 1e3),
                "cK_max_M": float(np.max(d["cK"]) / 1e3), "cCO3_max_M": float(np.max(d["c_ion"][4]) / 1e3),
                "ctot_max_M": float(np.max(np.sum(d["c_ion"][1:], axis=0) + d["cK"]) / 1e3),
            })
            print(f"  {mode:6s} cmax={cmax/1e3:4.0f}M: FwAn={im_cmp[-1]['F_w_an_mmol']:6.2f} Net/St={im_cmp[-1]['net_cons_over_stoich']:6.3f} N_HCO3={im_cmp[-1]['N_HCO3_an_mmol']:5.2f} cKmax={im_cmp[-1]['cK_max_M']:5.2f}", flush=True)
        except Exception as e:
            im_cmp.append({"ion_mode": mode, "c_ion_max_M": cmax / 1e3, "ok": False, "error": str(e)})
            print(f"  {mode:6s} cmax={cmax/1e3:4.0f}M: FAILED {e}", flush=True)
    results["ion_mode_comparison_1000mA"] = im_cmp
    print("=== 8. Analytical limits & invariance ===", flush=True)
    results["analytical_limits"] = run_analytical_limits()
    results["total_wall_s"] = round(time.time() - t_start, 2)

    out_path = os.path.join(DATA_DIR, "validation_steady.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path} in {results['total_wall_s']}s", flush=True)


if __name__ == "__main__":
    main()
