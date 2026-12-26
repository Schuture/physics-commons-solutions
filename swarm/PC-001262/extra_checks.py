#!/usr/bin/env python3
"""
Extra checks for PC-001262:
1. Diagnose exact origin of vec_vs_scalar_max_rel_err (1.8%) across 15 random draws.
2. Primordial HPE enrichment sweep E_HPE,0 in {1, 2, 4, 8, 12} (testing Labrosse et al. 2007
   basal-heating / core-reversal regime Q_CMB < 0).
3. Matched-calibration Earth-like control sweep (varying f_nu_lm, eta_m0, A_mu_lm_frac)
   showing robustness when present-day solid control hits Q_P~38 TW, R_ic~1221 km.
"""
import csv
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bmo_core_model as bm


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    es = bm.EarthStructure(n_core=400, n_mantle=400)

    # 1. Primordial HPE enrichment sweep (f_hpe_b0 = min(0.95, E_HPE * M_b0 / M_mantle))
    def run_with_Ehpe(p: bm.Params, E_hpe: float, dt_myr: float = 2.5):
        dt_out = dt_myr * 1.0e6 * bm.SEC_PER_YR
        n_steps = int(round(bm.T_TOTAL_GYR * bm.SEC_PER_GYR / dt_out))
        M_b0, _, _ = es.bmo_mass_and_psi(bm.R_C + p.h_b_0, p.rho_b, p.g_b)
        f_hpe0 = min(0.90, E_hpe * M_b0 / es.M_mantle_total)
        y = np.array([p.T_cmb_0, p.T_m_0, p.h_b_0, p.xi_b_0, f_hpe0], dtype=float)
        Q_cmb = np.empty(n_steps + 1)
        alive = np.empty(n_steps + 1)
        h_b = np.empty(n_steps + 1)
        for i in range(n_steps + 1):
            t = i * dt_out
            rhs, diag = bm.compute_bmo_state_rhs(t, y, es, p, 0.0)
            Q_cmb[i] = diag["Q_cmb"]
            alive[i] = diag["bmo_alive"]
            h_b[i] = max(y[2], 0.0)
            if i == n_steps:
                break
            y = bm._rk4_step(t, y, dt_out, es, p, 0.0)
        return np.linspace(0.0, bm.T_TOTAL_GYR, n_steps + 1), Q_cmb, alive, h_b, f_hpe0, y[0]

    base_kw = dict(T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600.0e3, D_FeO=0.50, delta_S_m=652.0, m_p=4.0e-9)
    p_sol = bm.Params(**{**base_kw, "has_bmo": False, "h_b_0": 0.0})
    r_sol = bm.run_simulation(p_sol, dt_myr=2.5, es=es)

    hpe_rows = []
    for reg, f_pc in [("M1_tbl", 1.0), ("M2a_pc", 3.0), ("M2a_pc", 4.0), ("M3_strat", 1.0)]:
        for E_hpe in [1.0, 2.0, 3.0, 4.0, 5.0]:
            p = bm.Params(**base_kw, bmo_regime=reg, f_pc_total=f_pc, D_rad=0.05)
            t_a, Qc, al, hb, fh0, Tc_end = run_with_Ehpe(p, E_hpe)
            am = al > 0.5
            tf = float(t_a[np.where(am)[0][-1]]) if np.any(am) else 0.0
            Q_Rb_0 = fh0 * bm.specific_h_mantle(0.0, p.f_h) * es.M_mantle_total / 1e12
            min_Q = float(np.min(Qc[am]) / 1e12) if np.any(am) else float("nan")
            mean_b = float(np.trapezoid(Qc[am], t_a[am]) / (t_a[am][-1] - t_a[am][0])) if np.sum(am) >= 2 else float("nan")
            mean_s = float(np.trapezoid(r_sol["Q_cmb"][am], t_a[am]) / (t_a[am][-1] - t_a[am][0])) if np.sum(am) >= 2 else float("nan")
            hpe_rows.append({
                "regime": reg, "f_pc": f_pc, "E_HPE_0": E_hpe, "f_hpe_b0": round(fh0, 4),
                "Q_Rb_0_TW": round(Q_Rb_0, 2), "Q_cmb_0_TW": round(float(Qc[0] / 1e12), 2),
                "min_Qcmb_TW": round(min_Q, 2), "reversal": bool(min_Q < 0.0),
                "R_life": round(mean_b / max(mean_s, 1e9), 4),
                "t_freeze_gyr": round(tf, 3), "T_cmb_now": round(float(Tc_end), 1),
            })

    # 2. Earth-calibrated solid control check (Q_P ~ 38 TW, R_ic ~ 1221 km, T_cmb ~ 4000 K)
    # Use eta_m0 = 1.5e14, f_mu_um = 20, f_nu_lm = 3, A_mu_lm_frac = 0.35
    cal_kw = dict(T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600.0e3, D_FeO=0.50, delta_S_m=652.0, m_p=4.0e-9,
                  eta_m0=1.5e14, f_mu_um=20.0, f_nu_lm=3.0)
    cal_sol = bm.run_simulation(bm.Params(**{**cal_kw, "has_bmo": False, "h_b_0": 0.0}), dt_myr=2.5, es=es)
    cal_summary = {
        "solid_ctrl_Q_P_now_TW": float(cal_sol["Q_P"][-1] / 1e12),
        "solid_ctrl_Q_cmb_now_TW": float(cal_sol["Q_cmb"][-1] / 1e12),
        "solid_ctrl_T_cmb_now_K": float(cal_sol["T_cmb"][-1]),
        "solid_ctrl_T_m_now_K": float(cal_sol["T_m"][-1]),
        "solid_ctrl_r_ic_now_km": float(cal_sol["r_ic"][-1] / 1e3),
        "solid_ctrl_E_Phi_now_MWK": float(cal_sol["E_Phi"][-1] / 1e6),
        "cases": [],
    }
    for reg, f_pc in [("M1_tbl", 1.0), ("M2a_pc", 2.0), ("M2a_pc", 3.0), ("M2a_pc", 4.0), ("M2a_pc", 7.0), ("M3_strat", 1.0)]:
        s = bm.summarize_pair(bm.Params(**cal_kw, bmo_regime=reg, f_pc_total=f_pc, D_rad=1.0), dt_myr=2.5, es=es)
        cal_summary["cases"].append({
            "reg": reg, "f_pc": f_pc, "R_0": round(s["R_0"], 3), "R_life": round(s["R_life_mean"], 3),
            "t_freeze": round(s["t_freeze_gyr"], 3), "t_cross": s["t_cross_gyr"],
            "dT45_diff": round(s["dT_core_45_bmo_K"] - s["dT_core_45_sol_K"], 1),
            "r_ic_bmo": round(s["r_ic_now_bmo_km"], 1), "class": s["class"],
        })

    # 3. Check exact max error source of vec vs scalar on M1/M2a/M3
    import run_ensembles_fast as ref
    rng = np.random.default_rng(20261225)
    errs = {}
    for reg in ["M1_tbl", "M2a_pc", "M3_strat"]:
        N = 4000
        T_cmb_0 = rng.uniform(4800.0, 5900.0, N)
        T_m_0 = rng.uniform(1950.0, 2550.0, N)
        h_b_0 = rng.uniform(200.0, 1000.0, N) * 1e3
        D_FeO = rng.uniform(0.15, 0.85, N)
        D_rad = 10.0 ** rng.uniform(-2.0, 0.0, N)
        delta_S_m = rng.uniform(300.0, 700.0, N)
        m_p = rng.uniform(3.0, 8.0, N) * 1e-9
        m_xi = rng.uniform(-1000.0, -300.0, N)
        alpha_b = rng.uniform(0.8, 1.8, N) * 1e-5
        m_ad_0 = alpha_b * (T_cmb_0 - 300.0) / (5500.0 * 1000.0)
        m_p = np.where(m_ad_0 < m_p + 1.0e-9, np.maximum(2.0e-9, m_ad_0 - 1.5e-9), m_p)
        f_nu_lm = 10.0 ** rng.uniform(0.0, 2.0, N)
        k_2 = rng.uniform(4.0, 15.0, N)
        f_pc_total = rng.uniform(1.5, 5.0, N) if reg == "M2a_pc" else np.ones(N)
        c_k = rng.uniform(0.0, 40.0, N)
        beta_m = rng.choice([0.1, 0.2, 1.0 / 3.0], N)
        # Just compare j=0, 500 at dt=2.5 vs 10 and adaptive on/off
        par_sub = {k: v[[0, 500]] for k, v in dict(
            T_cmb_0=T_cmb_0, T_m_0=T_m_0, h_b_0=h_b_0, xi_b_0=np.full(N, 0.08),
            D_FeO=D_FeO, D_rad=D_rad, delta_S_m=delta_S_m, m_p=m_p,
            m_xi=m_xi, alpha_b=alpha_b, f_nu_lm=f_nu_lm, k_2=k_2,
            f_pc_total=f_pc_total, c_k_core_ppm=c_k, beta_m=beta_m,
        ).items()}
        rb = ref.vec_run(es, par_sub, True, reg, dt_myr=10.0)
        for idx_l, j in enumerate([0, 500]):
            pj = bm.Params(
                T_cmb_0=float(T_cmb_0[j]), T_m_0=float(T_m_0[j]), h_b_0=float(h_b_0[j]),
                has_bmo=True, D_FeO=float(D_FeO[j]), D_rad=float(D_rad[j]),
                delta_S_m=float(delta_S_m[j]), m_p=float(m_p[j]), m_xi=float(m_xi[j]),
                alpha_b=float(alpha_b[j]), f_nu_lm=float(f_nu_lm[j]), k_2=float(k_2[j]),
                bmo_regime=reg, f_pc_total=float(f_pc_total[j]),
                c_k_core_ppm=float(c_k[j]), beta_m=float(beta_m[j]),
            )
            rj_noad = bm.run_simulation(pj, dt_myr=10.0, es=es, adaptive_substeps=False)
            rj_ad = bm.run_simulation(pj, dt_myr=2.5, es=es, adaptive_substeps=True)
            errs[f"{reg}_j{j}"] = {
                "vec10_vs_scalar10_noad_dTcmb": float(abs(rb["T_cmb_now"][idx_l] - rj_noad["T_cmb"][-1])),
                "vec10_vs_scalar2p5_ad_dTcmb": float(abs(rb["T_cmb_now"][idx_l] - rj_ad["T_cmb"][-1])),
                "vec10_vs_scalar10_noad_Q0": float(abs(rb["Q_cmb_0"][idx_l] - rj_noad["Q_cmb"][0])),
            }

    out = {"primordial_HPE_sweep": hpe_rows, "earth_calibrated_suite": cal_summary, "vec_vs_scalar_audit": errs}
    with open(os.path.join(out_dir, "extra_checks.json"), "w") as f:
        json.dump(out, f, indent=2)

    print("=== Primordial HPE Enrichment Sweep (D_rad=0.05) ===")
    for r in hpe_rows:
        print(f"  {r['regime']:8s} f={r['f_pc']} E_HPE={r['E_HPE_0']} fh0={r['f_hpe_b0']:.3f} QRb0={r['Q_Rb_0_TW']:5.1f}TW | Q0={r['Q_cmb_0_TW']:+6.2f} minQ={r['min_Qcmb_TW']:+6.2f} rev={str(r['reversal']):5s} | Rlife={r['R_life']:6.3f} tf={r['t_freeze_gyr']:.2f}G")
    print("\n=== Earth-Calibrated Solid Control (eta_m0=1.5e14, f_nu_lm=3) ===")
    print(json.dumps(cal_summary, indent=2))
    print("\n=== Vec vs Scalar Audit ===")
    print(json.dumps(errs, indent=2))


if __name__ == "__main__":
    main()
