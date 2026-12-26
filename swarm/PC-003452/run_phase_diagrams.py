"""
Sampled parameter sweeps and endpoint comparisons for PC-003452:
  Exp 1: Purely benign (wT=0, alpha_t=0) open uniform traps — post-wall buffering
         minimum Eb*(t) and time-to-threshold tf(Eb) vs R = NT/C_env, plus HEDE law.
  Exp 2: Trap-site damage (wT>0, linear C_dmg = C_L + wT*C_T) phase diagram in (t/tau_D, wT).
  Exp 3: Kinetic release timescale / Oriani breakdown (kappa sweep) & pre-charge+degas cycle.
  Exp 4: Capture-barrier scaling (Et = ED + alpha_t*Eb, alpha_t > 0) vs a rate estimate.
  Exp 5: Closed pre-charged equilibrium theorems (1a single linear, 1b two-trap, 1c two-mode).
  Exp 6: Real ferritic steels with crack-tip hydrostatic stress (Dadfarnia/Sofronis + 42CrMo4)
         and spatially segregated sacrificial getter layer vs FPZ-colocated traps.
  Exp 7: Temperature scaling T = 250-400 K using HTM iron.py (volkl_1975 & tahara_1985).
"""

import argparse
import json
import os
import time
from pathlib import Path
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from mf_solver import (
    R_GAS, solve_mf, closed_eq_cL, Eb_buf_exact, two_mode_closed_optimum
)

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)
MARGIN = 1e-4  # improvement in C_dmg / C_env over both sampled endpoints


def hede_langmuir_mclean(C_L, NL, T=300.0, dg_b0=30e3, chi=0.89, beta=6.0):
    """Diaz et al. 2025 Part II (arXiv:2503.01765) Eq. (34)-(36): fractional Gc loss chi*theta_s."""
    c_imp = beta * C_L / NL
    th_s = c_imp / (c_imp + np.exp(-dg_b0 / (R_GAS * T)))
    return chi * th_s, th_s


def hede_yu(C_L, f_inf=0.579, xi_ppm=2.227):
    """Diaz et al. 2025 Part II Eq. (37): fractional cohesive strength loss 1 - f(C_L).
    Conversion for bcc Fe: 1 wt ppm = 4.68e24 atoms/m^3 (from arXiv:2008.05452: 1.06 wt ppm = 4.96e24 m^-3)."""
    c_ppm = C_L / 4.6792e24
    f = (1.0 - f_inf) * np.exp(-xi_ppm * c_ppm) + f_inf
    return 1.0 - f


def interp_crossing(t_arr, y_arr, y_th):
    # Find the first crossing even if the numerical front overshoots slightly.
    passing = np.flatnonzero(y_arr >= y_th)
    if not len(passing):
        return None
    idx = int(passing[0])
    if idx == 0:
        return 0.0
    y0, y1 = float(y_arr[idx - 1]), float(y_arr[idx])
    if y1 == y0:
        return float(t_arr[idx])
    return float(t_arr[idx - 1] + (y_th - y0) / (y1 - y0) * (t_arr[idx] - t_arr[idx - 1]))


def exp1_benign_buffering():
    print("=== Exp 1: Benign open uniform traps (wT=0, alpha_t=0) ===")
    L = 1e-3; DL = 1.27e-8; tau_D = L**2 / DL; NL = 8.46e28; C_env = 2.66e22; T = 300.0
    NT = 1e24; R_cap = NT / C_env
    Eb_buf = Eb_buf_exact(T, NL, C_env) / 1e3
    Ebs = np.unique(np.concatenate([np.linspace(0, 30, 16), np.linspace(31, 60, 30), np.linspace(62, 100, 20)]))
    t_facs = np.array([1.0, 2.0, 5.0, 8.0, 10.0, 14.0, 17.0, 18.5, 19.5, 20.5, 22.0, 25.0, 30.0, 40.0, 60.0])
    t_grid = np.unique(np.concatenate([
        [0.0],
        np.geomspace(1e-4 * tau_D, 0.5 * tau_D, 60),
        np.linspace(0.5 * tau_D, 35.0 * tau_D, 350)[1:],
        np.geomspace(35.0 * tau_D, 120.0 * tau_D, 80)[1:],
    ]))
    # ensure exact t_facs in grid
    t_eval = t_facs * tau_D
    t_all = np.unique(np.concatenate([t_grid, t_eval]))
    idx_eval = [int(np.searchsorted(t_all, tv)) for tv in t_eval]

    # Store full cL(x=0.5L, t) and cL(x=L, t) and theta_T(0.5L, t)
    cL_mid = np.zeros((len(Ebs), len(t_all)))
    th_mid = np.zeros((len(Ebs), len(t_all)))
    cL_back = np.zeros((len(Ebs), len(t_all)))
    for i, Eb in enumerate(Ebs):
        rs = solve_mf(
            L=L, N=200, DL=DL, NL=NL,
            traps=[{"NT": NT, "Eb_J": Eb * 1e3, "kappa0": 1e12, "Et_J": 4.5e3}],
            C_env=C_env, T=T, t_grid=t_all, scheme="trbdf2"
        )
        # Linear interpolation at exact x=0.5L (midpoint of cells 99, 100)
        cL_mid[i] = 0.5 * (rs["cL"][:, 99] + rs["cL"][:, 100]) / C_env
        th_mid[i] = 0.5 * (rs["theta"][0][:, 99] + rs["theta"][0][:, 100])
        cL_back[i] = rs["cL"][:, -1] / C_env

    # Fixed-t summary at x=0.5L and x=L
    rows_mid = []
    rows_back = []
    for k, tfac in enumerate(t_facs):
        idx_t = idx_eval[k]
        v = cL_mid[:, idx_t]
        j = int(np.argmin(v))
        hede_v, _ = hede_langmuir_mclean(v * C_env, NL, T)
        rows_mid.append({
            "t_over_tauD": float(tfac), "Eb_opt_kJ": float(Ebs[j]),
            "cL_opt": float(v[j]), "cL_Eb0": float(v[0]), "cL_Eb100": float(v[-1]),
            "abs_drop_vs_Eb100": float(v[-1] - v[j]),
            "thT_at_opt": float(th_mid[j, idx_t]),
            "is_interior": bool(0 < j < len(Ebs) - 1 and min(v[0], v[-1]) - v[j] > MARGIN),
            "hede_opt": float(hede_v[j]), "hede_Eb0": float(hede_v[0]), "hede_Eb100": float(hede_v[-1]),
        })
        vb = cL_back[:, idx_t]
        jb = int(np.argmin(vb))
        rows_back.append({
            "t_over_tauD": float(tfac), "Eb_opt_kJ": float(Ebs[jb]),
            "cL_opt": float(vb[jb]), "cL_Eb0": float(vb[0]), "cL_Eb100": float(vb[-1]),
            "abs_drop_vs_Eb100": float(vb[-1] - vb[jb]),
            "is_interior": bool(0 < jb < len(Ebs) - 1 and min(vb[0], vb[-1]) - vb[jb] > MARGIN),
        })
        if tfac in (5.0, 14.0, 18.5, 20.5, 22.0, 25.0, 30.0, 40.0):
            print(f"  t={tfac:4.1f} tauD (mid): Eb*={Ebs[j]:5.1f}, cL*={v[j]:.4f} vs 100={v[-1]:.4f} (drop={v[-1]-v[j]:.4f}, interior={rows_mid[-1]['is_interior']})")

    # Time-to-threshold vs f_th at x=0.5L and x=L
    f_ths = [0.2, 0.5, 0.7, 0.8, 0.85, 0.9, 0.95, 0.98, 0.99, 0.995]
    tf_rows = []
    for f_th in f_ths:
        tfs = np.array([interp_crossing(t_all, cL_mid[i], f_th) or np.nan for i in range(len(Ebs))]) / tau_D
        tfs_b = np.array([interp_crossing(t_all, cL_back[i], f_th) or np.nan for i in range(len(Ebs))]) / tau_D
        if np.all(np.isfinite(tfs)):
            j = int(np.argmax(tfs))
            jb = int(np.argmax(tfs_b)) if np.all(np.isfinite(tfs_b)) else -1
            tf_rows.append({
                "f_th": f_th,
                "mid_Eb_opt_kJ": float(Ebs[j]), "mid_tf_opt": float(tfs[j]),
                "mid_tf_Eb0": float(tfs[0]), "mid_tf_Eb100": float(tfs[-1]),
                "mid_gain_vs_Eb100": float(tfs[j] / tfs[-1]),
                "back_Eb_opt_kJ": float(Ebs[jb]) if jb >= 0 else None,
                "back_tf_opt": float(tfs_b[jb]) if jb >= 0 else None,
                "back_tf_Eb100": float(tfs_b[-1]) if jb >= 0 else None,
                "back_gain_vs_Eb100": float(tfs_b[jb] / tfs_b[-1]) if jb >= 0 else None,
            })
            print(f"  tf(f={f_th:.3f}) mid: Eb*={Ebs[j]:5.1f}, tf*={tfs[j]:.2f} vs 100={tfs[-1]:.2f} (gain={tfs[j]/tfs[-1]:.3f}x)")

    # Scaling of tf gain with trap-to-lattice ratio R = NT/C_env at f_th = 0.95, 0.99
    R_sweep = []
    Ebs_r = np.linspace(30, 100, 36)
    for R_val in [2.0, 5.0, 10.0, 37.6, 100.0, 200.0]:
        NT_r = R_val * C_env
        t_wall_r = 0.5 * R_val * tau_D
        t_max_r = max(15.0 * tau_D, t_wall_r + 12.0 * (1.0 + R_val / 4.0) * (4.0 / np.pi**2) * tau_D)
        tg_r = np.unique(np.concatenate([
            [0.0],
            np.geomspace(1e-4 * tau_D, 0.3 * tau_D, 50),
            np.linspace(0.3 * tau_D, t_max_r, 400)[1:]
        ]))
        prof_r = np.zeros((len(Ebs_r), len(tg_r)))
        for i, Eb in enumerate(Ebs_r):
            rs = solve_mf(L=L, N=140, DL=DL, NL=NL,
                          traps=[{"NT": NT_r, "Eb_J": Eb * 1e3, "kappa0": 1e12, "Et_J": 4.5e3}],
                          C_env=C_env, t_grid=tg_r, scheme="trbdf2")
            prof_r[i] = 0.5 * (rs["cL"][:, 69] + rs["cL"][:, 70]) / C_env
        entry = {"R_NT_over_Cenv": float(R_val), "t_wall_over_tauD": float(0.5 * R_val)}
        for f_th in [0.90, 0.95, 0.99]:
            tfs = np.array([interp_crossing(tg_r, prof_r[i], f_th) or np.nan for i in range(len(Ebs_r))]) / tau_D
            if np.all(np.isfinite(tfs)):
                j = int(np.argmax(tfs))
                entry[f"f{int(f_th*100)}_Eb_opt"] = float(Ebs_r[j])
                entry[f"f{int(f_th*100)}_gain_vs_Eb100"] = float(tfs[j] / tfs[-1])
                entry[f"f{int(f_th*100)}_tf_opt"] = float(tfs[j])
                entry[f"f{int(f_th*100)}_tf_Eb100"] = float(tfs[-1])
        R_sweep.append(entry)
        print(f"  R={R_val:5.1f}: f95 gain={entry.get('f95_gain_vs_Eb100', np.nan):.3f}x (Eb*={entry.get('f95_Eb_opt', np.nan):.1f}), "
              f"f99 gain={entry.get('f99_gain_vs_Eb100', np.nan):.3f}x (Eb*={entry.get('f99_Eb_opt', np.nan):.1f})")

    # Keep the sampled curves to make the energy rankings auditable without a re-run.
    curves_snap = {}
    for tfac in t_facs:
        idx_t = int(np.searchsorted(t_all, tfac * tau_D))
        curves_snap[f"t_{tfac}"] = {
            "Eb_kJ": Ebs.tolist(),
            "cL_mid": cL_mid[:, idx_t].tolist(),
            "th_mid": th_mid[:, idx_t].tolist(),
        }

    return {
        "params": {"L_m": L, "DL": DL, "tau_D_s": tau_D, "NL": NL, "C_env": C_env, "NT": NT, "R": R_cap, "T_K": T},
        "Eb_buf_exact_kJ": float(Eb_buf),
        "fixed_t_mid": rows_mid,
        "fixed_t_back": rows_back,
        "time_to_threshold": tf_rows,
        "R_scaling": R_sweep,
        "curves_snapshot": curves_snap,
    }


def exp2_trap_damage_phase_diagram():
    print("\n=== Exp 2: Linear trap-site damage C_dmg = C_L + wT*C_T phase diagram ===")
    L = 1e-3; DL = 1.27e-8; tau_D = L**2 / DL; NL = 8.46e28; C_env = 2.66e22; T = 300.0
    NT = 1e24; R_cap = NT / C_env
    Ebs = np.unique(np.concatenate([np.linspace(0, 30, 16), np.linspace(31, 64, 34), np.linspace(66, 100, 18)]))
    t_facs = np.array([1.0, 2.0, 3.0, 4.0, 4.5, 5.0, 6.0, 8.0, 10.0, 13.0, 16.0, 18.5, 20.5, 25.0, 30.0, 40.0])
    wTs = np.array([0.0, 0.001, 0.002, 0.004, 0.006, 0.008, 0.01, 0.015, 0.02, 0.025, 0.03, 0.04, 0.05, 0.07, 0.1])
    t_all = np.unique(np.concatenate([
        [0.0],
        np.geomspace(1e-4 * tau_D, 0.5 * tau_D, 50),
        np.linspace(0.5 * tau_D, 45.0 * tau_D, 350)[1:],
        t_facs * tau_D
    ]))
    idx_eval = [int(np.searchsorted(t_all, tv * tau_D)) for tv in t_facs]

    cL_mid = np.zeros((len(Ebs), len(t_all)))
    th_mid = np.zeros((len(Ebs), len(t_all)))
    for i, Eb in enumerate(Ebs):
        rs = solve_mf(
            L=L, N=200, DL=DL, NL=NL,
            traps=[{"NT": NT, "Eb_J": Eb * 1e3, "kappa0": 1e12, "Et_J": 4.5e3}],
            C_env=C_env, T=T, t_grid=t_all, scheme="trbdf2"
        )
        cL_mid[i] = 0.5 * (rs["cL"][:, 99] + rs["cL"][:, 100]) / C_env
        th_mid[i] = 0.5 * (rs["theta"][0][:, 99] + rs["theta"][0][:, 100])

    grid = []
    # Record first and last passing weight samples, not continuous boundaries.
    boundaries = []
    wT_fine = np.geomspace(1e-5, 0.5, 400)
    wT_fine = np.concatenate([[0.0], wT_fine])
    for k, tfac in enumerate(t_facs):
        idx_t = idx_eval[k]
        cl = cL_mid[:, idx_t]
        th = th_mid[:, idx_t]
        for wT in wTs:
            dmg = cl + wT * R_cap * th
            j = int(np.argmin(dmg))
            margin_0 = float(dmg[0] - dmg[j])
            margin_100 = float(dmg[-1] - dmg[j])
            if min(margin_0, margin_100) > MARGIN and 0 < j < len(Ebs) - 1:
                phase = "interior"
            elif dmg[0] <= dmg[-1]:
                phase = "Eb0"
            else:
                phase = "Eb100"
            grid.append({
                "t_over_tauD": float(tfac), "wT": float(wT), "phase": phase,
                "Eb_opt_kJ": float(Ebs[j]), "dmg_opt": float(dmg[j]),
                "dmg_Eb0": float(dmg[0]), "dmg_Eb100": float(dmg[-1]),
            })
        # Find boundaries along wT_fine
        w1, w2 = None, None
        eb_lo, eb_hi = None, None
        for wT in wT_fine:
            dmg = cl + wT * R_cap * th
            j = int(np.argmin(dmg))
            is_int = (min(dmg[0], dmg[-1]) - dmg[j] > MARGIN) and (0 < j < len(Ebs) - 1)
            if is_int:
                if w1 is None:
                    w1 = float(wT); eb_hi = float(Ebs[j])
                w2 = float(wT); eb_lo = float(Ebs[j])
        boundaries.append({
            "t_over_tauD": float(tfac), "wT_I_to_II": w1, "wT_II_to_III": w2,
            "Eb_opt_at_w1": eb_hi, "Eb_opt_at_w2": eb_lo
        })
        if tfac in (2.0, 5.0, 8.0, 10.0, 16.0, 20.5, 30.0):
            print(f"  t={tfac:4.1f}: interior wT in [{w1}, {w2}] (Eb* from {eb_hi} down to {eb_lo} kJ/mol)")

    # Time-to-threshold with wT = 0.005, 0.01, 0.02, C_dmg/C_env = 0.5, 0.8, 0.95
    tf_dmg = []
    for wT in [0.005, 0.01, 0.02]:
        for f_th in [0.5, 0.8, 0.95]:
            tfs = np.array([interp_crossing(t_all, cL_mid[i] + wT * R_cap * th_mid[i], f_th) or np.nan for i in range(len(Ebs))]) / tau_D
            if np.all(np.isfinite(tfs)):
                j = int(np.argmax(tfs))
                tf_dmg.append({
                    "wT": wT, "f_th": f_th, "Eb_opt_kJ": float(Ebs[j]),
                    "tf_opt": float(tfs[j]), "tf_Eb0": float(tfs[0]), "tf_Eb100": float(tfs[-1]),
                    "gain_vs_Eb100": float(tfs[j] / tfs[-1]), "gain_vs_0": float(tfs[j] / tfs[0])
                })
                print(f"  tf_dmg(wT={wT:.3f}, f={f_th:.2f}): Eb*={Ebs[j]:5.1f}, tf*={tfs[j]:.2f} vs Eb0={tfs[0]:.2f}, Eb100={tfs[-1]:.2f}")

    return {
        "R": R_cap, "wTs": wTs.tolist(), "t_facs": t_facs.tolist(),
        "margin": MARGIN, "Eb_kJ": Ebs.tolist(),
        "cL_mid_by_time": cL_mid[:, idx_eval].T.tolist(),
        "th_mid_by_time": th_mid[:, idx_eval].T.tolist(),
        "grid": grid, "boundaries": boundaries, "tf_dmg": tf_dmg,
    }


def exp3_kinetics_and_degas():
    print("\n=== Exp 3: Kinetic release timescale (kappa sweep) & pre-charge + degas cycle ===")
    L = 1e-3; DL = 1.27e-8; tau_D = L**2 / DL; NL = 8.46e28; C_env = 2.66e22; T = 300.0; NT = 1e24
    Ebs = np.linspace(0, 100, 51)

    # 3a: Compare Oriani vs McNabb-Foster at t=20.5*tau_D (post-wall) and t=5*tau_D
    kappa_vals = [1e4, 1e6, 1.68e8, 1e10, 1.65e11, 1e13]
    kin_cmp = []
    for t_fac in [5.0, 20.5]:
        # Oriani reference
        c_ori = []
        for Eb in Ebs:
            rs = solve_mf(L=L, N=140, DL=DL, NL=NL,
                          traps=[{"NT": NT, "Eb_J": Eb * 1e3, "kappa0": 1.0, "oriani": True}],
                          C_env=C_env, t_end=t_fac * tau_D, n_steps=300, scheme="trbdf2", store_history=False)
            c_ori.append(float(0.5 * (rs["cL"][69] + rs["cL"][70]) / C_env))
        c_ori = np.array(c_ori)
        j_ori = int(np.argmin(c_ori))
        kin_cmp.append({"t_over_tauD": t_fac, "kappa": "Oriani", "Eb_opt_kJ": float(Ebs[j_ori]),
                        "cL_opt": float(c_ori[j_ori]), "cL_Eb100": float(c_ori[-1]), "max_dev_vs_Oriani": 0.0})
        for kap in kappa_vals:
            c_mf = []
            for Eb in Ebs:
                rs = solve_mf(L=L, N=140, DL=DL, NL=NL,
                              traps=[{"NT": NT, "Eb_J": Eb * 1e3, "kappa0": kap, "Et_J": 0.0}],
                              C_env=C_env, t_end=t_fac * tau_D, n_steps=300, scheme="trbdf2", store_history=False)
                c_mf.append(float(0.5 * (rs["cL"][69] + rs["cL"][70]) / C_env))
            c_mf = np.array(c_mf)
            j = int(np.argmin(c_mf))
            dev = float(np.max(np.abs(c_mf - c_ori)))
            Eb_kin = R_GAS * T * np.log(kap * t_fac * tau_D) / 1e3
            kin_cmp.append({
                "t_over_tauD": t_fac, "kappa": float(kap), "Eb_kin_kJ": float(Eb_kin),
                "Eb_opt_kJ": float(Ebs[j]), "cL_opt": float(c_mf[j]),
                "cL_Eb100": float(c_mf[-1]), "max_dev_vs_Oriani": dev
            })
            print(f"  t={t_fac:4.1f}, kap={kap:.2e} (Eb_kin={Eb_kin:5.1f}): Eb*={Ebs[j]:5.1f}, cL*={c_mf[j]:.4f}, max|MF-Ori|={dev:.3e}")

    return {"oriani_vs_mf": kin_cmp, "degas_retention": degas_retention()}


def degas_retention():
    """Exp. 3b. Initially equilibrated at fixed C_env, then zero surface C_L."""
    L = 1e-3; DL = 1.27e-8; tau_D = L**2 / DL; NL = 8.46e28; C_env = 2.66e22; T = 300.0; NT = 1e24
    Ebs = np.linspace(0, 100, 51)
    degas_rows = []
    for kap_label, kap in [("MP_1.68e8", 1.68e8), ("Debye_1.65e11", 1.65e11)]:
        for t_deg_fac in [1.0, 10.0, 100.0]:
            t_deg = t_deg_fac * tau_D
            c_rem, th_rem = [], []
            for Eb in Ebs:
                KT = np.exp(Eb * 1e3 / (R_GAS * T))
                th0 = (KT * C_env) / (NL + (KT - 1.0) * C_env)
                rs = solve_mf(
                    L=L, N=120, DL=DL, NL=NL,
                    traps=[{"NT": NT, "Eb_J": Eb * 1e3, "kappa0": kap, "Et_J": 0.0, "theta0": th0}],
                    C_env=C_env, bc_left="open", cL_bc0_mult=0.0, init_cL=C_env,
                    t_end=t_deg, n_steps=300, scheme="trbdf2", store_history=False
                )
                c_rem.append(float(rs["cL"][-1] / C_env))  # back face (peak remaining H)
                th_rem.append(float(rs["theta"][0][-1]))
            c_rem = np.array(c_rem); th_rem = np.array(th_rem)
            j_cl = int(np.argmin(c_rem))
            j_d01 = int(np.argmin(c_rem + 0.01 * (NT / C_env) * th_rem))
            # Check worst Eb (maximum retained cL) — classic "slow release" peak!
            j_max = int(np.argmax(c_rem))
            degas_rows.append({
                "kappa_label": kap_label, "t_degas_over_tauD": t_deg_fac,
                "kappa_per_s": kap, "Eb_kJ": Ebs.tolist(),
                "cL_back": c_rem.tolist(), "theta_T_back": th_rem.tolist(),
                "Eb_kin_degas_kJ": float(R_GAS * T * np.log(kap * t_deg) / 1e3),
                "cL_worst_Eb_kJ": float(Ebs[j_max]), "cL_worst": float(c_rem[j_max]),
                "cL_min_Eb_kJ": float(Ebs[j_cl]), "cL_min": float(c_rem[j_cl]),
                "cL_Eb0": float(c_rem[0]), "cL_Eb100": float(c_rem[-1]),
                "dmg01_min_Eb_kJ": float(Ebs[j_d01]),
            })
            print(f"  degas {kap_label} t={t_deg_fac:5.1f}: cL(0)={c_rem[0]:.3e}, WORST at Eb={Ebs[j_max]:5.1f} ({c_rem[j_max]:.3e}), "
                  f"cL(100)={c_rem[-1]:.3e}, dmg(wT=.01) min at Eb={Ebs[j_d01]:5.1f}")
    return degas_rows


def exp4_capture_barrier():
    print("\n=== Exp 4: Capture-barrier scaling (Et = ED + alpha_t * Eb, wT = 0) ===")
    L = 1e-3; DL = 1.27e-8; tau_D = L**2 / DL; NL = 8.46e28; C_env = 2.66e22; T = 300.0; NT = 1e24
    kappa0 = 1e12; Et0 = 4.5e3
    Ebs = np.linspace(0, 120, 61)
    rows = []
    for alpha_t in [0.1, 0.2, 0.3, 0.4, 0.5]:
        for t_fac in [1.0, 5.0, 15.0, 30.0]:
            t_end = t_fac * tau_D
            # Rate estimate from kappa(Eb)*theta_env*t_end = 1
            Eb_cap = (R_GAS * T / alpha_t) * np.log(kappa0 * np.exp(-Et0 / (R_GAS * T)) * (C_env / NL) * t_end) / 1e3
            cLs = []
            for Eb in Ebs:
                rs = solve_mf(
                    L=L, N=140, DL=DL, NL=NL,
                    traps=[{"NT": NT, "Eb_J": Eb * 1e3, "kappa0": kappa0, "Et_J": Et0, "alpha_t": alpha_t}],
                    C_env=C_env, t_end=t_end, n_steps=300, scheme="trbdf2", store_history=False
                )
                cLs.append(float(0.5 * (rs["cL"][69] + rs["cL"][70]) / C_env))
            cLs = np.array(cLs)
            j = int(np.argmin(cLs))
            rows.append({
                "alpha_t": alpha_t, "t_over_tauD": t_fac,
                "Eb_opt_kJ": float(Ebs[j]), "Eb_cap_estimate_kJ": float(Eb_cap),
                "cL_opt": float(cLs[j]), "cL_Eb0": float(cLs[0]), "cL_Eb120": float(cLs[-1]),
                "ratio_vs_Eb120": float(cLs[-1] / max(cLs[j], 1e-300)),
                "Eb_kJ_curve": Ebs.tolist() if (alpha_t == 0.3 and t_fac == 5.0) else None,
                "cL_curve": cLs.tolist() if (alpha_t == 0.3 and t_fac == 5.0) else None,
            })
            print(f"  alpha_t={alpha_t:.1f}, t={t_fac:4.1f}: Eb*={Ebs[j]:5.1f} (rate estimate={Eb_cap:5.1f}), "
                  f"cL*={cLs[j]:.3e} vs Eb0={cLs[0]:.3f}, Eb120={cLs[-1]:.3f}")
    return rows


def exp5_closed_system_theorems():
    print("\n=== Exp 5: Closed pre-charged equilibrium theorems (1a, 1b, 1c) ===")
    NL = 8.46e28; T = 300.0; C_tot = 4.96e24  # 42CrMo4 1.06 wt ppm
    Ebs = np.linspace(0, 100, 201)

    # 5a: Single-trap additive C_L + wT*C_T (check monotone!)
    NT_s = 1e25
    single_check = {}
    for wT in [0.0, 0.5, 1.0, 1.5]:
        dmgs = []
        for Eb in Ebs:
            cL = closed_eq_cL(C_tot, NL, [{"nt": np.array([NT_s]), "KT": np.exp(Eb * 1e3 / (R_GAS * T))}], np.array([1.0]))
            dmgs.append(float((cL + wT * (C_tot - cL)) / C_tot))
        dmgs = np.array(dmgs)
        single_check[f"wT_{wT}"] = {
            "Eb_opt": float(Ebs[np.argmin(dmgs)]),
            "min_dmg": float(dmgs.min()), "max_dmg": float(dmgs.max()),
            "is_monotone_dec": bool(np.all(np.diff(dmgs) <= 1e-12)),
            "is_monotone_inc": bool(np.all(np.diff(dmgs) >= -1e-12)),
        }
        print(f"  5a single wT={wT}: opt={single_check[f'wT_{wT}']['Eb_opt']}, mono_dec={single_check[f'wT_{wT}']['is_monotone_dec']}, mono_inc={single_check[f'wT_{wT}']['is_monotone_inc']}")

    # 5b: Two-trap additive competition (42CrMo4 martensitic interfaces + interior-minimum/maximum test case)
    NV = 5.06e25; EbV = 24.7e3; NT_t = 1e25
    two_trap_rows = []
    for wV, wT, nv_use, ebv_use in [
        (0.0, 0.5, NV, EbV), (0.2, 0.5, NV, EbV), (2.0, 1.5, NV, EbV),
        (2.0, 0.5, NV, EbV), (0.5, 1.5, NV, EbV),
        (0.0, 0.5, 5e24, 30e3), (2.0, 1.5, 5e24, 30e3),
    ]:
        KV = np.exp(ebv_use / (R_GAS * T))
        dmgs = []
        for Eb in Ebs:
            KT = np.exp(Eb * 1e3 / (R_GAS * T))
            cL = closed_eq_cL(
                C_tot, NL,
                [{"nt": np.array([nv_use]), "KT": KV, "log_KT": ebv_use / (R_GAS * T)},
                 {"nt": np.array([NT_t]), "KT": KT, "log_KT": Eb * 1e3 / (R_GAS * T)}],
                np.array([1.0])
            )
            cV = nv_use * KV * cL / (NL + (KV - 1.0) * cL)
            cT = C_tot - cL - cV
            dmgs.append(float((cL + wV * cV + wT * cT) / C_tot))
        dmgs = np.array(dmgs)
        jmin = int(np.argmin(dmgs)); jmax = int(np.argmax(dmgs))
        Eb_anal = None
        if wT != wV:
            target = (1.0 - wT) / (wT - wV)
            if target > 0 and nv_use * KV / NL >= target:
                denom = np.sqrt(nv_use * KV * NL / target)
                cL_st = (denom - NL) / (KV - 1.0)
                cV_st = nv_use * KV * cL_st / (NL + (KV - 1.0) * cL_st)
                cT_st = C_tot - cL_st - cV_st
                if 0 < cL_st and 0 < cT_st < NT_t:
                    KT_st = ((NL - cL_st) / cL_st) * (cT_st / (NT_t - cT_st))
                    if KT_st > 1:
                        Eb_anal = float(R_GAS * T * np.log(KT_st) / 1e3)
        two_trap_rows.append({
            "NV": float(nv_use), "EbV_kJ": float(ebv_use / 1e3), "wV": wV, "wT": wT,
            "Eb_min_kJ": float(Ebs[jmin]), "dmg_min": float(dmgs[jmin]),
            "Eb_max_kJ": float(Ebs[jmax]), "dmg_max": float(dmgs[jmax]),
            "dmg_0": float(dmgs[0]), "dmg_100": float(dmgs[-1]),
            "Eb_anal_stat_kJ": Eb_anal,
            "has_interior_min": bool(0 < jmin < len(Ebs) - 1 and min(dmgs[0], dmgs[-1]) - dmgs[jmin] > 1e-5),
            "has_interior_max": bool(0 < jmax < len(Ebs) - 1 and dmgs[jmax] - max(dmgs[0], dmgs[-1]) > 1e-5),
        })
        print(f"  5b 2-trap (NV={nv_use:.1e}, EbV={ebv_use/1e3:.1f}, wV={wV}, wT={wT}): min@{Ebs[jmin]:5.1f}({dmgs[jmin]:.5f}), "
              f"max@{Ebs[jmax]:5.1f}({dmgs[jmax]:.5f}), anal={Eb_anal}")

    # 5c: Two-mode competing failure max(cL/CLc, cT/CTc) map
    two_mode_rows = []
    for NT_m in [2e24, 5e24, 1e25, 5e25, 1e26]:
        for ratio_c in [0.5, 1.0, 2.0, 5.0]:
            CLc = 2e24; CTc = ratio_c * CLc
            ex, Eb_ex, cLs, cTs = two_mode_closed_optimum(C_tot, NT_m, NL, CLc, CTc, T)
            two_mode_rows.append({
                "NT_over_Ctot": float(NT_m / C_tot), "CTc_over_CLc": float(ratio_c),
                "exists_interior": bool(ex),
                "Eb_opt_kJ": float(Eb_ex / 1e3) if np.isfinite(Eb_ex) else None,
                "damage_opt": float(max(cLs / CLc, cTs / CTc)),
            })
    return {"single_linear": single_check, "two_trap_additive": two_trap_rows, "two_mode_competing": two_mode_rows}


def exp6_real_steels_and_spatial():
    print("\n=== Exp 6: Real ferritic steels (crack-tip stress, 42CrMo4, getter layer) ===")
    # 6A: Dadfarnia/Sofronis ferritic steel with blunt-notch hydrostatic stress field
    L = 1e-3; DL = 1.27e-8; tau_D = L**2 / DL; NL = 8.46e28; C_env = 2.66e22; T = 300.0; VH = 2e-6
    NT = 1e24; sy = 595e6; KI = 30e6; rho = 10e-6; nu = 0.3
    sig_max = 3.5 * sy
    sig_fn = lambda r: np.minimum(sig_max, 2.0 * (1.0 + nu) * KI / (3.0 * np.sqrt(2.0 * np.pi * (r + 0.5 * rho))))
    # The main notch sweep uses a graded 1 mm mesh and observes x=50 um.
    Eb_buf_0 = Eb_buf_exact(T, NL, C_env) / 1e3
    Eb_buf_sig = Eb_buf_exact(T, NL, C_env * np.exp(VH * sig_max / (R_GAS * T))) / 1e3
    print(f"  6A stress shift: Eb_buf(sig=0)={Eb_buf_0:.2f} -> Eb_buf(sig_max=2.08 GPa)={Eb_buf_sig:.2f} kJ/mol (shift={Eb_buf_sig-Eb_buf_0:.2f} kJ/mol)")

    Ebs = np.linspace(10, 90, 41)
    # Normalize by the *peak* equilibrium value, not the local value at x=50 um.
    C_ss_peak = C_env * np.exp(VH * sig_max / (R_GAS * T))
    stress_rows = []
    for t_fac in [0.5, 2.0, 10.0, 25.0]:
        c_s, th_s = [], []
        for Eb in Ebs:
            rs = solve_mf(
                L=L, N=200, DL=DL, NL=NL, stretch=1.02,
                traps=[{"NT": NT, "Eb_J": Eb * 1e3, "kappa0": 1e12, "Et_J": 4.5e3}],
                C_env=C_env, sigma_h=sig_fn, VH=VH,
                t_end=t_fac * tau_D, n_steps=300, scheme="trbdf2", store_history=False
            )
            c_s.append(float(np.interp(50e-6, rs["x"], rs["cL"]) / C_ss_peak))
            th_s.append(float(np.interp(50e-6, rs["x"], rs["theta"][0])))
        c_s = np.array(c_s); th_s = np.array(th_s)
        j0 = int(np.argmin(c_s))
        j_w = int(np.argmin(c_s + 0.05 * (NT / C_ss_peak) * th_s))
        stress_rows.append({
            "t_over_tauD": t_fac, "x_FPZ_um": 50.0,
            "wT0_Eb_opt_kJ": float(Ebs[j0]), "wT0_cL_norm": float(c_s[j0]), "wT0_cL_Eb90": float(c_s[-1]),
            "wT005_Eb_opt_kJ": float(Ebs[j_w]), "wT005_dmg_norm": float((c_s + 0.05 * (NT / C_ss_peak) * th_s)[j_w]),
        })
        print(f"  6A notch t={t_fac:4.1f}: wT=0 Eb*={Ebs[j0]:5.1f} ({c_s[j0]:.4f} vs Eb90={c_s[-1]:.4f}), wT=0.05 Eb*={Ebs[j_w]:5.1f}")

    # 6B: 42CrMo4 steel (arXiv:2008.05452 Table 1) — open charging with existing dislocations + martensitic interfaces + tunable carbides
    DL_42 = 1.3e-9; tau_D42 = L**2 / DL_42; C0_42 = 4.96e24
    # Existing traps: dislocations (35.2 kJ/mol, 4.93e23), martensitic interfaces (24.7 kJ/mol, 5.06e25)
    Eb_buf_42 = Eb_buf_exact(T, NL, C0_42) / 1e3
    print(f"  6B 42CrMo4: tau_D={tau_D42:.1f} s, E_b,buf(C0=4.96e24)={Eb_buf_42:.2f} kJ/mol")
    c42_rows = []
    for Nc in [3.61e23, 3.61e25, 1.0e26]:
        for t_fac in [5.0, 20.0, 50.0]:
            vals = []
            ths = []
            for Eb in Ebs:
                rs = solve_mf(
                    L=L, N=140, DL=DL_42, NL=NL,
                    traps=[
                        {"NT": 4.93e23, "Eb_J": 35.2e3, "kappa0": 1e12, "Et_J": 4.5e3, "name": "disl"},
                        {"NT": 5.06e25, "Eb_J": 24.7e3, "kappa0": 1e12, "Et_J": 4.5e3, "name": "mart"},
                        {"NT": Nc, "Eb_J": Eb * 1e3, "kappa0": 1e12, "Et_J": 4.5e3, "name": "carb"},
                    ],
                    C_env=C0_42, t_end=t_fac * tau_D42, n_steps=300, scheme="trbdf2", store_history=False
                )
                vals.append(float(0.5 * (rs["cL"][69] + rs["cL"][70]) / C0_42))
                ths.append(float(0.5 * (rs["theta"][2][69] + rs["theta"][2][70])))
            vals = np.array(vals); ths = np.array(ths)
            j0 = int(np.argmin(vals))
            jw = int(np.argmin(vals + 0.05 * (Nc / C0_42) * ths))
            c42_rows.append({
                "Nc": float(Nc), "t_over_tauD": t_fac,
                "wT0_Eb_opt_kJ": float(Ebs[j0]), "wT0_cL_opt": float(vals[j0]), "wT0_cL_Eb90": float(vals[-1]),
                "wT0_cL_Eb21.4": float(np.interp(21.4, Ebs, vals)), "wT0_cL_Eb35.2": float(np.interp(35.2, Ebs, vals)),
                "wT005_Eb_opt_kJ": float(Ebs[jw]),
            })
            print(f"  6B 42CrMo4 Nc={Nc:.2e}, t={t_fac:4.1f}: wT=0 Eb*={Ebs[j0]:5.1f} ({vals[j0]:.4f} vs Eb90={vals[-1]:.4f}), wT=.05 Eb*={Ebs[jw]:5.1f}")

    # 6C: Spatially segregated sacrificial getter layer (x < 0.3L, Ng = 1e24) vs FPZ at x=0.7L (zero traps at FPZ!)
    getter_rows = []
    NT_get = lambda xv: np.where(xv < 0.3 * L, 1e24, 0.0)
    # Note: Stefan breakthrough time across 0.3L getter layer is 0.5*(Ng/C_env)*0.09*tau_D = 1.69*tau_D
    for t_fac in [1.0, 3.0, 6.0, 10.0, 15.0]:
        vals = []
        for Eb in Ebs:
            rs = solve_mf(
                L=L, N=200, DL=DL, NL=NL,
                traps=[{"NT": NT_get, "Eb_J": Eb * 1e3, "kappa0": 1e12, "Et_J": 4.5e3}],
                C_env=C_env, t_end=t_fac * tau_D, n_steps=300, scheme="trbdf2", store_history=False
            )
            vals.append(float(np.interp(0.7 * L, rs["x"], rs["cL"]) / C_env))
        vals = np.array(vals)
        j = int(np.argmin(vals))
        getter_rows.append({
            "t_over_tauD": t_fac, "Eb_opt_kJ": float(Ebs[j]),
            "cL_opt": float(vals[j]), "cL_Eb10": float(vals[0]), "cL_Eb90": float(vals[-1]),
            "drop_vs_Eb90": float(vals[-1] - vals[j]),
        })
        print(f"  6C getter t={t_fac:4.1f}: Eb*={Ebs[j]:5.1f}, cL*={vals[j]:.4f} vs Eb90={vals[-1]:.4f} (drop={vals[-1]-vals[j]:.4f})")

    return {
        "notch_stress": {"Eb_buf_sig0_kJ": float(Eb_buf_0), "Eb_buf_sigmax_kJ": float(Eb_buf_sig), "sig_max_GPa": sig_max / 1e9, "rows": stress_rows},
        "steel_42CrMo4": {"tau_D_s": tau_D42, "Eb_buf_kJ": float(Eb_buf_42), "rows": c42_rows},
        "getter_layer": getter_rows,
        **auxiliary_stress_checks(),
    }


def auxiliary_stress_checks():
    """Generate the two stress checks originally supplied only as data.

    Save multiple times from each trajectory with those times explicitly
    included in the integration grid. All concentrations here are scaled by
    the equilibrium value at the maximum hydrostatic stress.
    """
    length, dl, nl, c_env = 1e-3, 1.27e-8, 8.46e28, 2.66e22
    tau, temperature, vh, nt = length**2 / dl, 300.0, 2e-6, 1e24
    peak = 3.5 * 595e6
    factor = np.exp(vh * peak / (R_GAS * temperature))
    ref = Eb_buf_exact(temperature, nl, c_env * factor) / 1000.0

    def notch(x):
        return np.minimum(peak, 2 * (1 + .3) * 30e6 /
                          (3 * np.sqrt(2 * np.pi * (x + 5e-6))))

    def sample(n, stretch, stress, x, energies, times):
        times = np.asarray(times)
        grid = np.unique(np.r_[0., np.geomspace(1e-5, .1, 80),
                               np.linspace(.1, times[-1], 321), times])
        it = np.searchsorted(grid, times)
        curves = []
        for e in energies:
            r = solve_mf(
                L=length, N=n, DL=dl, NL=nl, C_env=c_env, T=temperature,
                sigma_h=stress, VH=vh, stretch=stretch, t_grid=grid * tau,
                traps=[{"NT": nt, "Eb_J": e * 1000, "kappa0": 1e12, "Et_J": 4500.}],
            )
            curves.append([np.interp(x, r["x"], r["cL"][i]) / (c_env * factor) for i in it])
        rows = []
        for t, y in zip(times, np.array(curves).T):
            j = int(np.argmin(y))
            rows.append({"t_over_tauD": float(t), "Eb_opt_kJ": float(energies[j]),
                         "cL_opt": float(y[j]), f"cL_Eb{energies[-1]:g}": float(y[-1]),
                         "drop": float(y[-1] - y[j])})
        return rows

    early = sample(200, 1.02, notch, 5e-6, np.arange(10, 71, 2),
                   [.02, .05, .1, .2, .5, 1.])
    uniform = sample(140, 1., np.full(140, peak), length / 2,
                     np.r_[10:30:2, 30:45, 46:65:2], [3., 4., 4.5, 5.5, 7.])
    print("  6A supplementary stress checks done")
    return {
        "notch_stress_cap_5um": {
            "x_um": 5., "sig_5um_GPa": float(notch(5e-6)) / 1e9,
            "C_ss_5um_over_Cenv": float(factor), "Eb_buf_5um_kJ": float(ref),
            "rows": early,
        },
        "uniform_stress_shift_check": {
            "sig_GPa": peak / 1e9, "C_ss_over_Cenv": float(factor),
            "R_eff": float(nt / (c_env * factor)),
            "t_wall_eff": float(.5 * nt / (c_env * factor)),
            "Eb_buf_kJ": float(ref), "rows": uniform,
        },
    }


def exp7_temperature_scaling():
    print("\n=== Exp 7: Temperature scaling T=250-400 K (HTM volkl_1975 & tahara_1985) ===")
    L = 1e-3; NL = 8.46e28; C_env = 2.66e22; NT = 1e24
    rows = []
    for name, D0, ED in [("volkl_1975", 4.00e-8, 4500.0), ("tahara_1985", 4.43e-8, 5300.0)]:
        for T in [250.0, 273.15, 300.0, 350.0, 400.0]:
            DL_T = D0 * np.exp(-ED / (R_GAS * T))
            tau_D = L**2 / DL_T
            Eb_buf = Eb_buf_exact(T, NL, C_env) / 1e3
            Ebs = np.linspace(max(10.0, Eb_buf - 10.0), min(100.0, Eb_buf + 30.0), 41)
            cLs = []
            for Eb in Ebs:
                rs = solve_mf(
                    L=L, N=140, DL=DL_T, NL=NL, T=T,
                    traps=[{"NT": NT, "Eb_J": Eb * 1e3, "kappa0": 1e12, "Et_J": ED}],
                    C_env=C_env, t_end=20.5 * tau_D, n_steps=300, scheme="trbdf2", store_history=False
                )
                cLs.append(float(0.5 * (rs["cL"][69] + rs["cL"][70]) / C_env))
            cLs = np.array(cLs)
            j = int(np.argmin(cLs))
            rows.append({
                "source": name, "T_K": T, "DL_m2s": float(DL_T), "tau_D_s": float(tau_D),
                "Eb_buf_kJ": float(Eb_buf), "Eb_opt_t20p5_kJ": float(Ebs[j]),
                "Eb_opt_over_Eb_buf": float(Ebs[j] / Eb_buf),
                "cL_opt": float(cLs[j]),
            })
            print(f"  {name} T={T:6.2f} K: tau_D={tau_D:6.1f} s, Eb_buf={Eb_buf:5.2f}, Eb*(20.5)={Ebs[j]:5.2f} (ratio={Ebs[j]/Eb_buf:.3f})")
    return rows


def main():
    jobs = {
        "1": ("exp1_benign_buffering", exp1_benign_buffering),
        "2": ("exp2_trap_damage", exp2_trap_damage_phase_diagram),
        "3": ("exp3_kinetics_degas", exp3_kinetics_and_degas),
        "4": ("exp4_capture_barrier", exp4_capture_barrier),
        "5": ("exp5_closed_theorems", exp5_closed_system_theorems),
        "6": ("exp6_real_steels_spatial", exp6_real_steels_and_spatial),
        "7": ("exp7_temperature", exp7_temperature_scaling),
    }
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", nargs="+", choices=[*jobs, "degas", "stress"],
                        help="Recompute selected entries of an existing table. "
                             "The default rebuilds all seven experiments from scratch.")
    args = parser.parse_args()
    path = Path(OUT_DIR) / "phase_diagrams.json"
    out = json.loads(path.read_text()) if args.only else {}
    t0 = time.time()
    for name in args.only or jobs:
        if name == "degas":
            out[jobs["3"][0]]["degas_retention"] = degas_retention()
        elif name == "stress":
            out[jobs["6"][0]].update(auxiliary_stress_checks())
        else:
            key, run = jobs[name]
            out[key] = run()
        print(f"Finished {name} after {time.time() - t0:.1f} s", flush=True)
        if args.only:
            path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    if not args.only:
        path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
