#!/usr/bin/env python3
"""Reproducible quantitative audit and independent proper-time cross-check for PC-003787.

Reads CSV outputs in the submission folder and prints/saves analysis_summary.json.
Uses 1 CPU core and <200 MB RAM.
Usage: OMP_NUM_THREADS=1 python3 analyze_results.py
"""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent
LAM = -0.3
LAM_FAC = 1.0 + LAM * LAM + (1.0 + LAM) ** 2


def read_csv(name):
    with open(ROOT / name, newline="") as f:
        return list(csv.DictReader(f))


def fval(row, key, default=None):
    v = row.get(key, "")
    if v in ("", "null", "None"):
        return default
    return float(v)


def ekpx_V_dV(phi, c=4.0, cm=math.sqrt(3.0), V0=0.1, phib=0.0, D=0.5, fm=0.51):
    V1 = fm * V0 * math.exp((cm - c) * phib)
    th = math.tanh((phi - phib) / D)
    s = 0.5 * (1.0 + th)
    oms = 0.5 * (1.0 - th)
    ds = 0.5 * (1.0 - th * th) / D
    ec = math.exp(-c * phi)
    em = math.exp(-cm * phi)
    V = -V0 * ec * s + V1 * em * oms
    dV = V0 * c * ec * s - V0 * ec * ds - V1 * cm * em * oms - V1 * em * ds
    return V, dV


def ode_proper_time_bianchi(model="ekpx", sig_r=0.0, c=4.0, cm=math.sqrt(3.0),
                            V0=0.1, phib=0.0, D=0.5, fm=0.51, phi0=0.8, r0=30.0,
                            tau_max=1000.0):
    """Independent DOP853 integration in proper cosmic time tau (d tau = a^3 dt_harm).

    State y = [N, phi, phidot, t_harm]. Exact analytic integrals:
      E_chi = -E_chi0_abs * exp(-6 N)
      sigma^2 = sig_r * E_chi0_abs * exp(-6 N)
      H = -sqrt((rho_phi + (sig_r - 1)*E_chi0_abs*exp(-6N))/3)  [or + after bounce]
      dH/dtau = -(0.5*phidot^2 - E_chi0_abs*exp(-6N) + 3*sigma^2)
    """
    if model == "xue":
        V, _ = V0 * math.exp(-c * phi0), -c * V0 * math.exp(-c * phi0)
        pd0 = -math.sqrt(2.0 * c * c * V / (6.0 - c * c))
    else:
        V, _ = ekpx_V_dV(phi0, c, cm, V0, phib, D, fm)
        Vek = V0 * math.exp(-c * phi0)
        pd0 = -math.sqrt(2.0 * Vek * c * c / (c * c - 6.0))
    rhop0 = 0.5 * pd0 * pd0 + V
    Ec0 = rhop0 / r0
    H0 = -math.sqrt((rhop0 + (sig_r - 1.0) * Ec0) / 3.0)
    sig0 = sig_r * Ec0

    def rhs(_tau, y):
        N, phi, pd, H, _th = y
        a_m6 = math.exp(-6.0 * max(N, -25.0))
        if model == "xue":
            dV = -c * V0 * math.exp(-c * phi)
        else:
            _, dV = ekpx_V_dV(phi, c, cm, V0, phib, D, fm)
        dN = H
        dphi = pd
        dpd = -3.0 * H * pd - dV
        dH = -(0.5 * pd * pd + (sig0 - Ec0) * a_m6)
        dt_h = math.exp(-3.0 * max(N, -25.0))
        return [dN, dphi, dpd, dH, dt_h]

    def ev_bounce(_tau, y):
        return y[3]
    ev_bounce.terminal = False
    ev_bounce.direction = 1.0

    def ev_crunch(_tau, y):
        return y[3] + 500.0
    ev_crunch.terminal = True
    ev_crunch.direction = -1.0

    def ev_expand(_tau, y):
        return y[0] - (-2.0 if sig_r > 0.0 else 0.07)
    ev_expand.terminal = False

    sol = solve_ivp(rhs, (0.0, tau_max), [0.0, phi0, pd0, H0, 0.0],
                    method="DOP853", rtol=1e-12, atol=1e-14,
                    events=[ev_bounce, ev_crunch], max_step=0.5)
    bounced = len(sol.t_events[0]) > 0
    tb_harm = float(sol.y_events[0][0, 4]) if bounced else -1.0
    N_min = float(sol.y_events[0][0, 0]) if bounced else float(np.min(sol.y[0]))
    # Check Friedmann constraint along trajectory
    max_rel_fried = 0.0
    for k in range(sol.y.shape[1]):
        N, phi, pd, H, _ = sol.y[:, k]
        a_m6 = math.exp(-6.0 * max(N, -25.0))
        V = V0 * math.exp(-c * phi) if model == "xue" else ekpx_V_dV(phi, c, cm, V0, phib, D, fm)[0]
        rho_eff = 0.5 * pd * pd + V + (sig0 - Ec0) * a_m6
        res = abs(3.0 * H * H - rho_eff)
        denom = max(3.0 * H * H + abs(0.5 * pd * pd + V) + (sig0 + Ec0) * a_m6, 1e-30)
        max_rel_fried = max(max_rel_fried, res / denom)
    return {"bounced": bounced, "tb_harm": tb_harm, "N_min": N_min,
            "max_rel_fried": max_rel_fried, "status": sol.status}


def analyze_worldline(csv_name):
    rows = read_csv(csv_name)
    out = {"file": csv_name, "n_pts": len(rows)}
    b_expand, b_turn, never = [], [], []
    for r in rows:
        b_end = int(r["bounced_end"])
        tb = float(r["t_bounce"])
        if b_end == 1:
            b_expand.append(r)
        elif tb > 0.0:
            b_turn.append(r)
        else:
            never.append(r)
    out["n_bounced_expanding"] = len(b_expand)
    out["n_bounced_then_turnaround"] = len(b_turn)
    out["n_never_bounced"] = len(never)
    if b_turn:
        out["turnaround_indices"] = [int(r["i"]) for r in b_turn]
        out["turnaround_tb_range"] = [min(float(r["t_bounce"]) for r in b_turn),
                                      max(float(r["t_bounce"]) for r in b_turn)]
        out["turnaround_s1_sig_range"] = [min(float(r["sig_s1"]) for r in b_turn if int(r["has_s1"])),
                                          max(float(r["sig_s1"]) for r in b_turn if int(r["has_s1"]))]
    for sl, has_k in [("s1", "has_s1"), ("s2", "has_s2"), ("pk", None)]:
        sl_d = {}
        for var in ["sig", "gphi", "gchi", "R3", "wphi", "H"]:
            k = f"{var}_{sl}"
            if k not in rows[0]:
                continue
            bv = [float(r[k]) for r in b_expand if (has_k is None or int(r[has_k]) == 1)]
            tv = [float(r[k]) for r in b_turn if (has_k is None or int(r[has_k]) == 1)]
            nv = [float(r[k]) for r in never if (has_k is None or int(r[has_k]) == 1)]
            sl_d[var] = {
                "bounce_expand_min": min(bv) if bv else None,
                "bounce_expand_max": max(bv) if bv else None,
                "turnaround_min": min(tv) if tv else None,
                "turnaround_max": max(tv) if tv else None,
                "never_bounce_min": min(nv) if nv else None,
                "never_bounce_max": max(nv) if nv else None,
                "n_b": len(bv), "n_t": len(tv), "n_n": len(nv),
            }
        # Clean separation check on sig
        if "sig" in sl_d and sl_d["sig"]["bounce_expand_max"] is not None and sl_d["sig"]["never_bounce_min"] is not None:
            sl_d["sig_gap_never_minus_bounce"] = sl_d["sig"]["never_bounce_min"] - sl_d["sig"]["bounce_expand_max"]
        out[sl] = sl_d
    # Also report t_bounce and N_ekp_loc ranges
    out["N_ekp_loc_range"] = [min(float(r["N_ekp_loc"]) for r in rows),
                              max(float(r["N_ekp_loc"]) for r in rows)]
    tb_b = [float(r["t_bounce"]) for r in b_expand if float(r["t_bounce"]) > 0]
    out["tb_expand_range"] = [min(tb_b), max(tb_b)] if tb_b else None
    return out


def main():
    summary = {}

    # 1. Benchmarks + independent proper-time DOP853 cross-check
    brows = read_csv("benchmarks.csv")
    b1 = sorted([r for r in brows if r["bench"] == "B1_FLRW_ODE"], key=lambda r: -float(r["dt_max"]))
    b1_orders = []
    for i in range(len(b1) - 1):
        r1, r2 = b1[i], b1[i + 1]
        b1_orders.append({
            "dt_pair": [float(r1["dt_max"]), float(r2["dt_max"])],
            "p_dN": math.log2(float(r1["max_dN_ode"]) / float(r2["max_dN_ode"])),
            "p_dH": math.log2(float(r1["max_dH_ode"]) / float(r2["max_dH_ode"])),
            "p_dphi": math.log2(float(r1["max_dphi_ode"]) / float(r2["max_dphi_ode"])),
            "p_Hnorm": math.log2(float(r1["max_H_adm_norm"]) / float(r2["max_H_adm_norm"])),
            "p_H0norm": math.log2(float(r1["max_H0_norm"]) / float(r2["max_H0_norm"])),
        })
    summary["B1_rk4_orders"] = b1_orders

    b2_cmp = []
    for r in brows:
        if r["bench"] == "B2_BianchiI" and int(r["shear_sgn"]) == 1:
            sr = float(r["sig_r_target"])
            ode = ode_proper_time_bianchi("ekpx", sig_r=sr, tau_max=1000.0 if sr < 0.99 else 400.0)
            b2_cmp.append({
                "sig_r": sr,
                "pde_outcome": r["outcome"],
                "ode_bounced": ode["bounced"],
                "pde_tb": fval(r, "first_tb"),
                "ode_tb_harm": ode["tb_harm"],
                "dt_rel": (abs(float(r["first_tb"]) - ode["tb_harm"]) / ode["tb_harm"]) if ode["bounced"] and fval(r, "first_tb", -1) > 0 else None,
                "pde_Nmin": fval(r, "N_min_glob"),
                "ode_Nmin": ode["N_min"],
                "dNmin": abs(float(r["N_min_glob"]) - ode["N_min"]),
                "ode_fried_rel": ode["max_rel_fried"],
            })
    summary["B2_independent_proper_time_check"] = b2_cmp
    xue_ode = ode_proper_time_bianchi("xue", sig_r=0.0, c=math.sqrt(3.0), V0=0.1, phi0=0.0, r0=1000.0, tau_max=1000.0)
    summary["B3_xue_bg_proper_time"] = xue_ode

    print("=== B1 RK4 CONVERGENCE ORDERS ===")
    for o in b1_orders:
        print(f"  dt {o['dt_pair'][0]:.4f}->{o['dt_pair'][1]:.4f}: "
              f"p_dN={o['p_dN']:.3f}, p_dH={o['p_dH']:.3f}, p_dphi={o['p_dphi']:.3f}, "
              f"p_Hnorm={o['p_Hnorm']:.3f}, p_H0norm={o['p_H0norm']:.3f}")

    print("\n=== B2 INDEPENDENT PROPER-TIME DOP853 VS PDE (s_shear >= 0) ===")
    for x in b2_cmp:
        print(f"  sig_r={x['sig_r']:.2f}: PDE={x['pde_outcome']:15s} ODE_b={str(x['ode_bounced']):5s} "
              f"tb={x['pde_tb']} vs {x['ode_tb_harm']:.3f} "
              f"Nmin={x['pde_Nmin']:.6f} vs {x['ode_Nmin']:.6f} (|d|={x['dNmin']:.2e}, fried={x['ode_fried_rel']:.2e})")
    print(f"  Xue r0=1000 bg ODE: bounced={xue_ode['bounced']}, tb_harm={xue_ode['tb_harm']:.4f}, Nmin={xue_ode['N_min']:.6f}, fried={xue_ode['max_rel_fried']:.2e}")

    # 2. Probe F summary
    if (ROOT / "probe_F_exact_thresholds.csv").exists():
        frows = read_csv("probe_F_exact_thresholds.csv")
        print("\n=== PROBE F: F1 SHEAR ON SMOOTHED INHOMOG (k1=0.80, f1=0.03) ===")
        for r in [x for x in frows if x["suite"] == "F1_shear_smoothed"]:
            print(f"  {r['tag']:18s} {r['outcome']:15s} bf={float(r['bounced_frac']):.3f} "
                  f"s_i={fval(r,'init_sig_Echi_max',-1):.4f} b_s1={fval(r,'b_s1_sig_max')} c_s1={fval(r,'c_s1_sig_min')} "
                  f"b_pk={fval(r,'b_pk_sig_max')} c_pk={fval(r,'c_pk_sig_min')} "
                  f"gp={fval(r,'init_gphi_Echi_max',-1):.2f}->{fval(r,'b_pk_gphi_max')} "
                  f"R3={fval(r,'init_R3_Echi_max',-1):.2f}->{fval(r,'b_pk_R3_max')} "
                  f"Hn={fval(r,'max_H_adm_norm',-1):.2e} H0n={fval(r,'max_H0_norm',-1):.2e} stop={r['stop_reason']}")

        print("\n=== PROBE F: F2 MATCHED k/H0 EKPX VS XUE (f1=0.03, own suppression & direct xue/ekpx pk ratio) ===")
        f2_out = []
        for kr in sorted(set(float(x["k_over_H0"]) for x in frows if x["suite"] == "F2_ekpx_vs_xue")):
            re = [x for x in frows if x["suite"] == "F2_ekpx_vs_xue" and x["series"] == "ekpx" and float(x["k_over_H0"]) == kr][0]
            rx = [x for x in frows if x["suite"] == "F2_ekpx_vs_xue" and x["series"] == "xue" and float(x["k_over_H0"]) == kr][0]
            pk_gp_e, pk_gp_x = fval(re, "b_pk_gphi_max", 0.0), fval(rx, "b_pk_gphi_max", 0.0)
            pk_R3_e, pk_R3_x = fval(re, "b_pk_R3_max", 0.0), fval(rx, "b_pk_R3_max", 0.0)
            gp_sup_e = (fval(re, "init_gphi_Echi_max") / pk_gp_e) if pk_gp_e else None
            R3_sup_e = (fval(re, "init_R3_Echi_max") / pk_R3_e) if pk_R3_e else None
            gp_sup_x = (fval(rx, "init_gphi_Echi_max") / pk_gp_x) if pk_gp_x else None
            R3_sup_x = (fval(rx, "init_R3_Echi_max") / pk_R3_x) if pk_R3_x else None
            gp_xu_over_ek = (pk_gp_x / pk_gp_e) if (pk_gp_e and pk_gp_x) else None
            R3_xu_over_ek = (pk_R3_x / pk_R3_e) if (pk_R3_e and pk_R3_x) else None
            print(f"  k/H0={kr:4.1f} | ekpx: {re['outcome']:15s} Nekp={fval(re,'N_ekp_glob'):.2f} "
                  f"gp={fval(re,'init_gphi_Echi_max'):.2f}->{pk_gp_e:.3e} ({f'{gp_sup_e:.1f}x' if gp_sup_e else '-'}) "
                  f"R3={fval(re,'init_R3_Echi_max'):.2f}->{pk_R3_e:.3e} ({f'{R3_sup_e:.1f}x' if R3_sup_e else '-'}) Hn={fval(re,'max_H_adm_norm'):.1e} "
                  f"| xue: {rx['outcome']:15s} gp_pk={pk_gp_x:.3e} ({f'{gp_sup_x:.1f}x' if gp_sup_x else '-'}) "
                  f"R3_s={f'{R3_sup_x:.1f}x' if R3_sup_x else '-'} | xu/ek_gp={f'{gp_xu_over_ek:.3f}x' if gp_xu_over_ek else '-'} "
                  f"xu/ek_R3={f'{R3_xu_over_ek:.3f}x' if R3_xu_over_ek else '-'}")
            f2_out.append({
                "k_over_H0": kr,
                "ekpx_outcome": re["outcome"], "ekpx_pk_gp": pk_gp_e, "ekpx_gp_sup": gp_sup_e,
                "ekpx_pk_R3": pk_R3_e, "ekpx_R3_sup": R3_sup_e, "ekpx_Hn": fval(re, "max_H_adm_norm"),
                "xue_outcome": rx["outcome"], "xue_pk_gp": pk_gp_x, "xue_gp_sup": gp_sup_x,
                "xue_pk_R3": pk_R3_x, "xue_R3_sup": R3_sup_x, "xue_Hn": fval(rx, "max_H_adm_norm"),
                "xue_over_ekpx_pk_gp": gp_xu_over_ek, "ekpx_over_xue_pk_gp": (1.0 / gp_xu_over_ek) if gp_xu_over_ek else None,
                "xue_over_ekpx_pk_R3": R3_xu_over_ek,
            })
        summary["F2_table"] = f2_out

        print("\n=== PROBE F: F3 GHOST GRADIENT f3 (k1=0.0316) ===")
        for r in [x for x in frows if x["suite"] == "F3_ghost_grad_k03"]:
            print(f"  f3={float(r['f3_val']):.2f} {r['outcome']:15s} s_i={fval(r,'init_sig_Echi_max'):.4f} "
                  f"gc={fval(r,'init_gchi_Echi_max'):.3f}->{fval(r,'b_pk_gchi_max')} "
                  f"R3={fval(r,'init_R3_Echi_max'):.3f}->{fval(r,'b_pk_R3_max')} "
                  f"Hn={fval(r,'max_H_adm_norm'):.2e} tb=[{fval(r,'first_tb')},{fval(r,'last_tb')}]")

        print("\n=== PROBE F: F4 N_ekp & r0 SWEEPS (k/H0=15.8, f1=0.03) ===")
        for r in [x for x in frows if x["suite"] in ("F4_Nekp_sweep", "F4_r0_sweep")]:
            gp_s = (fval(r, "init_gphi_Echi_max") / fval(r, "b_pk_gphi_max")) if fval(r, "b_pk_gphi_max", 0) else None
            R3_s = (fval(r, "init_R3_Echi_max") / fval(r, "b_pk_R3_max")) if fval(r, "b_pk_R3_max", 0) else None
            print(f"  {r['tag']:15s} {r['outcome']:15s} Nekp={fval(r,'N_ekp_glob'):.3f} "
                  f"s_i={fval(r,'init_sig_Echi_max'):.3f} "
                  f"gp={fval(r,'init_gphi_Echi_max'):.2f}->{fval(r,'b_pk_gphi_max')} ({f'{gp_s:.1f}x' if gp_s else '-'}) "
                  f"R3={fval(r,'init_R3_Echi_max'):.2f}->{fval(r,'b_pk_R3_max')} ({f'{R3_s:.1f}x' if R3_s else '-'}) "
                  f"Hn={fval(r,'max_H_adm_norm'):.2e}")

        print("\n=== PROBE F: F5 TWO-MODE & EQ69 PRE-TURNAROUND ===")
        for r in [x for x in frows if x["suite"] in ("F5_twomode", "F5_Eq69_pre_turn", "F3_flagship_phoenix")]:
            print(f"  {r['tag']:22s} {r['outcome']:15s} bf={float(r['bounced_frac']):.3f} "
                  f"ne={r['n_ever_bounced']}/{r['N']} s_i={fval(r,'init_sig_Echi_max'):.3f} "
                  f"b_s1={fval(r,'b_s1_sig_max')} c_s1={fval(r,'c_s1_sig_min')} "
                  f"Hn={fval(r,'max_H_adm_norm'):.2e} H0n={fval(r,'max_H0_norm'):.2e} "
                  f"H_l2={fval(r,'max_H_adm_l2'):.2e} M_l2={fval(r,'max_M1_l2'):.2e} t_end={fval(r,'t_end'):.2f}")

    # 3. Convergence & bisections
    if (ROOT / "convergence.csv").exists():
        crows = read_csv("convergence.csv")
        print("\n=== CONVERGENCE: C1 (global) & C2 (mixed) 4-RESOLUTION ===")
        conv_out = {}
        for suite in ["C1_res_global", "C2_res_mixed"]:
            sub = sorted([r for r in crows if r["suite"] == suite], key=lambda r: int(r["N_res"]))
            arr = []
            for r in sub:
                print(f"  {r['tag']:14s} {r['outcome']:14s} bf={float(r['bounced_frac']):.4f} "
                      f"tb=[{fval(r,'first_tb'):.4f},{fval(r,'last_tb'):.4f}] "
                      f"Nmin={fval(r,'N_min_glob'):.6f} H_l2={fval(r,'max_H_adm_l2'):.3e} "
                      f"M_l2={fval(r,'max_M1_l2'):.3e} H0_l2={fval(r,'max_H0_l2'):.3e} "
                      f"Hn={fval(r,'max_H_adm_norm'):.3e} H0n={fval(r,'max_H0_norm'):.3e} w={r['wall_s']}s")
                arr.append({k: r[k] for k in ["tag", "N_res", "outcome", "bounced_frac", "first_tb", "last_tb",
                                              "N_min_glob", "max_H_adm_l2", "max_M1_l2", "max_H0_l2", "max_H1_l2",
                                              "max_H_adm_norm", "max_H0_norm", "max_H1_norm", "wall_s"]})
            orders = []
            for i in range(len(sub) - 1):
                r1, r2 = sub[i], sub[i + 1]
                od = {"N_pair": [int(r1["N_res"]), int(r2["N_res"])]}
                for m in ["max_H_adm_l2", "max_M1_l2", "max_H0_l2", "max_H1_l2", "max_H_adm_norm", "max_H0_norm"]:
                    v1, v2 = fval(r1, m), fval(r2, m)
                    if v1 and v2 and v1 > 0 and v2 > 0:
                        od[f"p_{m}"] = math.log2(v1 / v2)
                orders.append(od)
            print(f"  Orders ({suite}): " + " | ".join(
                f"{o['N_pair'][0]}->{o['N_pair'][1]}: H={o.get('p_max_H_adm_l2',0):.2f}, M={o.get('p_max_M1_l2',0):.2f}, H0={o.get('p_max_H0_l2',0):.2f}, Hn={o.get('p_max_H_adm_norm',0):.2f}"
                for o in orders))
            conv_out[suite] = {"rows": arr, "orders": orders}

        print("\n=== CONVERGENCE: C3 dt/CFL, C4 KO, C5 DOMAIN ===")
        for suite in ["C3_dt_halving", "C4_ko_global", "C4_ko_mixed", "C5_domain_size"]:
            for r in [x for x in crows if x["suite"] == suite]:
                print(f"  {r['tag']:15s} {r['outcome']:14s} bf={float(r['bounced_frac']):.4f} "
                      f"tb=[{fval(r,'first_tb'):.4f},{fval(r,'last_tb'):.4f}] Nmin={fval(r,'N_min_glob'):.6f} "
                      f"H_l2={fval(r,'max_H_adm_l2'):.3e} Hn={fval(r,'max_H_adm_norm'):.3e} H0n={fval(r,'max_H0_norm'):.3e}")

        print("\n=== CONVERGENCE: C8 UPPER k1 BISECTION (C6/C7 WITHDRAWN AS STOP-DEPENDENT) ===")
        for suite in ["C8_bisect_k1hi"]:
            sub = sorted([x for x in crows if x["suite"] == suite], key=lambda r: int(r["N_res"]))
            for r in sub:
                print(f"  {r['tag']:16s} N={int(r['N_res']):4d}: [{float(r['val_lo']):.6f}, {float(r['val_hi']):.6f}] mid={float(r['val_mid']):.6f}")
            conv_out[suite] = [{"N": int(r["N_res"]), "lo": float(r["val_lo"]), "hi": float(r["val_hi"]), "mid": float(r["val_mid"])} for r in sub]
        summary["convergence"] = conv_out

    # 4. Worldline slice analysis (separating never_bounced vs bounced_then_turnaround!)
    wl_out = {}
    print("\n=== FLAGSHIP WORLDLINE SLICE ANALYSIS ===")
    for fn in ["flagship_ekpx_grad_wl.csv", "flagship_ekpx_phoenix_wl.csv", "flagship_ekpx_shear_wl.csv"]:
        if (ROOT / fn).exists():
            a = analyze_worldline(fn)
            wl_out[fn] = a
            print(f"  {fn}: expand={a['n_bounced_expanding']}, turnaround={a['n_bounced_then_turnaround']}, never={a['n_never_bounced']}, N_ekp={a['N_ekp_loc_range']}")
            for sl in ["s1", "s2", "pk"]:
                sd = a[sl]
                sig = sd.get("sig", {})
                gp = sd.get("gphi", {})
                r3 = sd.get("R3", {})
                print(f"    [{sl}] sig: b_max={sig.get('bounce_expand_max')} t_rng=[{sig.get('turnaround_min')},{sig.get('turnaround_max')}] n_min={sig.get('never_bounce_min')} | "
                      f"gphi: b_max={gp.get('bounce_expand_max')} n_min={gp.get('never_bounce_min')} | "
                      f"R3: b_max={r3.get('bounce_expand_max')} n_min={r3.get('never_bounce_min')}")
    summary["worldlines"] = wl_out

    # 5. Analytic momentum-constraint shear verification on F3
    if (ROOT / "probe_F_exact_thresholds.csv").exists():
        frows = read_csv("probe_F_exact_thresholds.csv")
        V1 = 0.51 * 0.1
        th0 = math.tanh(0.8 / 0.5)
        s0 = 0.5 * (1.0 + th0)
        V0p = -0.1 * math.exp(-4.0 * 0.8) * s0 + V1 * math.exp(-math.sqrt(3.0) * 0.8) * (1.0 - s0)
        pd0 = -math.sqrt(2.0 * 0.1 * math.exp(-4.0 * 0.8) * 16.0 / 10.0)
        rhop0 = 0.5 * pd0 * pd0 + V0p
        Ec0 = rhop0 / 30.0
        cd0 = math.sqrt(2.0 * rhop0 / 30.0)
        # Note A11(x) = cd0 * f3 * cos(kx), so max_x sig^2 / |E_chi| = 0.5 * LAM_FAC * (cd0*f3)^2 / Ec0
        # Wait: A^ij A_ij = Psi^{-12} LAM_FAC A11^2, and E_chi = -0.5 Psi^{-12} Q_chi^2, so Psi^{-12} cancels!
        # Since Q_chi = cd0 (constant for f2=0), ratio = 0.5 * LAM_FAC * (cd0*f3)^2 / (0.5*cd0^2) = LAM_FAC * f3^2 !!
        print("\n=== ANALYTIC EXACT MOMENTUM-SHEAR RATIO FOR GHOST GRADIENT (f2=0): sig^2/|Echi| = LAM_FAC * f3^2 ===")
        for r in [x for x in frows if x["suite"] == "F3_ghost_grad_k03"]:
            f3 = float(r["f3_val"])
            pred = LAM_FAC * f3 * f3
            got = fval(r, "init_sig_Echi_max")
            rel = abs(got - pred) / pred
            print(f"  f3={f3:.2f}: analytic={pred:.6f}, PDE_init={got:.6f}, rel_err={rel:.2e}, outcome={r['outcome']}")
        summary["f3_analytic_formula"] = {"LAM_FAC": LAM_FAC, "f3_crit_analytic": 1.0 / math.sqrt(LAM_FAC)}
        print(f"  Exact analytic critical f3 (where max_x sig^2/|Echi| = 1): 1/sqrt(LAM_FAC) = {1.0/math.sqrt(LAM_FAC):.6f}")

    # 6. Revision stop-sensitivity & turnaround-separation audit (revision_checks.csv)
    if (ROOT / "revision_checks.csv").exists():
        rrows = read_csv("revision_checks.csv")
        rev_out = {}
        print("\n=== REVISION CHECKS: STOP-SENSITIVITY & TURNAROUND SEPARATION ===")
        for suite in ["R1_f3_stop_sens", "R2_f3_large_sens", "R3_F1_stop_turnaround",
                      "R4_F1_first_bounce_pos", "R5_F1_neg_ultralocal", "R6_secondary_audits"]:
            sub = [r for r in rrows if r["suite"] == suite]
            print(f"\n  -- {suite} ({len(sub)} rows) --")
            rev_out[suite] = []
            for r in sub:
                N = int(r["N"])
                ne = int(r["n_ever_bounced"])
                nb = int(r["n_bounced_now"])
                nt = int(r["n_ever_turnaround"])
                print(f"    {r['tag']:34s} {r['outcome']:16s} stop={r['stop_reason']:17s} "
                      f"nb={nb:4d}/{N:4d} ne={ne:4d}/{N:4d} ({ne/N:.3f}) nt={nt:4d} "
                      f"t={fval(r,'t_end',-1):6.2f} tb=[{fval(r,'first_tb',-1):5.1f},{fval(r,'last_tb',-1):5.1f}] "
                      f"t_trn={fval(r,'first_turn_t',-1):5.1f} dN_trn={fval(r,'first_turn_dN',-1):5.3f} "
                      f"sig_end=[{fval(r,'end_sig_Echi_min',-1):.3f},{fval(r,'end_sig_Echi_max',-1):.3f}] "
                      f"Hn={fval(r,'max_H_adm_norm',-1):.2e}")
                rev_out[suite].append({
                    k: r[k] for k in ["tag", "outcome", "stop_reason", "N", "n_bounced_now",
                                      "n_ever_bounced", "n_ever_turnaround", "n_turnaround_now",
                                      "t_end", "first_tb", "last_tb", "first_turn_t", "first_turn_dN",
                                      "end_sig_Echi_min", "end_sig_Echi_max", "end_gphi_Echi_max",
                                      "end_R3_Echi_max", "max_H_adm_norm", "max_H0_norm", "max_ko_cfl"]
                    if k in r
                })
        summary["revision_checks"] = rev_out

    # 7. Independent synchronous-gauge cross-check & large-f3 shift audit (sync_crosscheck.csv)
    if (ROOT / "sync_crosscheck.csv").exists():
        srows = read_csv("sync_crosscheck.csv")
        sync_out = {}
        print("\n=== INDEPENDENT SYNCHRONOUS-GAUGE CROSS-CHECK & SHIFT AUDIT ===")
        for suite in ["S1_sync_bianchi", "S2_F1m_stop_sens", "S3_F1m_first_bnc",
                      "S4_sync_caustics", "S5_f3_shift_audit", "S6_C8_sync"]:
            sub = [r for r in srows if r["suite"] == suite]
            print(f"\n  -- {suite} ({len(sub)} rows) --")
            sync_out[suite] = sub
            for r in sub:
                print(f"    {r['tag']:28s} {r['outcome']:15s} ne={r['n_ever_bounced']:>3s}/{r['N']:>3s} "
                      f"nt={r['n_ever_turnaround']:>3s} tau={fval(r,'tau_end',-1):6.3f} Hn={fval(r,'max_H_adm_norm',-1):.2e}")
        summary["sync_crosscheck"] = sync_out

    # 8. F2 matched convergence & standing-wave phase audit (f2_smoothing_audit.csv)
    if (ROOT / "f2_smoothing_audit.csv").exists():
        arows = read_csv("f2_smoothing_audit.csv")
        a1 = [r for r in arows if r["suite"] == "A1_F2_matched_conv"]
        f2_audit_out = {"N512_matched": [], "conv3": [], "phase_scan": []}
        print("\n=== F2 MATCHED CONVERGENCE & PHASE AUDIT (f2_smoothing_audit.csv) ===")
        for kr in sorted(set(float(r["k_over_H0"]) for r in a1)):
            re = [r for r in a1 if r["series"] == "ekpx" and float(r["k_over_H0"]) == kr and int(r["N_res"]) == 512][0]
            rx = [r for r in a1 if r["series"] == "xue" and float(r["k_over_H0"]) == kr and int(r["N_res"]) == 512][0]
            ig_e, pk_e = fval(re, "init_gphi_Echi_max"), fval(re, "b_pk_gphi_max")
            ig_x, pk_x = fval(rx, "init_gphi_Echi_max"), fval(rx, "b_pk_gphi_max")
            r3_e, r3_x = fval(re, "b_pk_R3_max"), fval(rx, "b_pk_R3_max")
            row_d = {
                "k_over_H0": kr, "N": 512,
                "ekpx_outcome": re["outcome"], "xue_outcome": rx["outcome"],
                "ekpx_pk_gp": pk_e, "xue_pk_gp": pk_x,
                "ekpx_gp_sup": ig_e / pk_e if pk_e else None,
                "xue_gp_sup": ig_x / pk_x if pk_x else None,
                "xue_over_ekpx_pk_gp": pk_x / pk_e if (pk_e and pk_x) else None,
                "ekpx_over_xue_pk_gp": pk_e / pk_x if (pk_e and pk_x) else None,
                "xue_over_ekpx_pk_R3": r3_x / r3_e if (r3_e and r3_x) else None,
                "ekpx_Hn": fval(re, "max_H_adm_norm"), "xue_Hn": fval(rx, "max_H_adm_norm"),
            }
            f2_audit_out["N512_matched"].append(row_d)
            print(f"  N=512 k/H0={kr:4.1f}: ek={pk_e:.3e} ({ig_e/pk_e:.1f}x) vs xu={pk_x:.3e} ({ig_x/pk_x:.1f}x) "
                  f"| xu/ek={pk_x/pk_e:.3f}x (ek/xu={pk_e/pk_x:.3f}x) R3_xu/ek={r3_x/r3_e:.3f}x")
        for kr in [1.0, 3.2, 6.3, 11.1, 15.8, 44.0, 50.6]:
            for N in [256, 512, 1024]:
                re = [r for r in a1 if r["series"] == "ekpx" and float(r["k_over_H0"]) == kr and int(r["N_res"]) == N]
                rx = [r for r in a1 if r["series"] == "xue" and float(r["k_over_H0"]) == kr and int(r["N_res"]) == N]
                if not re or not rx:
                    continue
                re, rx = re[0], rx[0]
                ig_e, pk_e = fval(re, "init_gphi_Echi_max"), fval(re, "b_pk_gphi_max")
                ig_x, pk_x = fval(rx, "init_gphi_Echi_max"), fval(rx, "b_pk_gphi_max")
                r3_e, r3_x = fval(re, "b_pk_R3_max"), fval(rx, "b_pk_R3_max")
                f2_audit_out["conv3"].append({
                    "k_over_H0": kr, "N": N,
                    "ekpx_pk_gp": pk_e, "xue_pk_gp": pk_x,
                    "ekpx_gp_sup": ig_e / pk_e, "xue_gp_sup": ig_x / pk_x,
                    "xue_over_ekpx_pk_gp": pk_x / pk_e, "ekpx_over_xue_pk_gp": pk_e / pk_x,
                    "xue_over_ekpx_pk_R3": r3_x / r3_e,
                    "ekpx_Hn": fval(re, "max_H_adm_norm"), "xue_Hn": fval(rx, "max_H_adm_norm"),
                })
        all256 = [r for r in arows if r["suite"] in ("A1_F2_matched_conv", "A2_F2_phase_scan") and int(r["N_res"]) == 256]
        for kr in sorted(set(float(r["k_over_H0"]) for r in all256)):
            re = [r for r in all256 if r["series"] == "ekpx" and float(r["k_over_H0"]) == kr][0]
            rx = [r for r in all256 if r["series"] == "xue" and float(r["k_over_H0"]) == kr][0]
            pk_e, pk_x = fval(re, "b_pk_gphi_max", 0.0), fval(rx, "b_pk_gphi_max", 0.0)
            f2_audit_out["phase_scan"].append({
                "k_over_H0": kr,
                "ekpx_outcome": re["outcome"], "xue_outcome": rx["outcome"],
                "ekpx_pk_gp": pk_e, "xue_pk_gp": pk_x,
                "xue_over_ekpx_pk_gp": (pk_x / pk_e) if (pk_e and pk_x) else None,
                "ekpx_over_xue_pk_gp": (pk_e / pk_x) if (pk_e and pk_x) else None,
                "ekpx_gp_tb": fval(re, "gp_at_first_tb"), "xue_gp_tb": fval(rx, "gp_at_first_tb"),
            })
        a3 = [r for r in arows if r["suite"] == "A3_sync_xue_cutoff"]
        if a3:
            f2_audit_out["sync_xue_cutoff"] = [
                {
                    "tag": r["tag"], "k_over_H0": float(r["k_over_H0"]), "N": int(r["N_res"]),
                    "outcome": r["outcome"], "stop_reason": r["stop_reason"],
                    "n_ever_bounced": int(r["n_ever_bounced"]),
                    "N_min_glob": fval(r, "N_min_glob"), "H_min_glob": fval(r, "H_min_glob"),
                    "max_H_adm_norm": fval(r, "max_H_adm_norm"),
                }
                for r in a3
            ]
            print("\n  -- A3_sync_xue_cutoff --")
            for r in a3:
                print(f"    {r['tag']:26s} {r['outcome']:15s} ne={r['n_ever_bounced']:>3s}/{r['N']:>3s} "
                      f"Nmin={fval(r,'N_min_glob',0):.4f} Hmin={fval(r,'H_min_glob',0):10.2f} Hn={fval(r,'max_H_adm_norm',-1):.2e}")
        a4 = [r for r in arows if r["suite"] == "A4_F2_quadrature_ko"]
        if a4:
            ko_sens = []
            print("\n  -- A4_F2_quadrature_ko: eps_ko & c_dyn sensitivity (N=512) --")
            for kr in [6.3, 50.6]:
                for lbl, ek_tag, xu_tag in [
                    ("ko0.025_cd0.02", f"A1_ekpx_kH{kr:04.1f}_N512", f"A1_xue_kH{kr:04.1f}_N512"),
                    ("ko0.050_cd0.02", f"A4_ekpx_kH{kr:04.1f}_N512_ko0.05", f"A4_xue_kH{kr:04.1f}_N512_ko0.05"),
                    ("ko0.100_cd0.02", f"A4_ekpx_kH{kr:04.1f}_N512_ko0.10", f"A4_xue_kH{kr:04.1f}_N512_ko0.10"),
                    ("ko0.025_cd0.01", f"A4_ekpx_kH{kr:04.1f}_N512_cd0.01", f"A4_xue_kH{kr:04.1f}_N512_cd0.01"),
                ]:
                    re = [r for r in arows if r["tag"] == ek_tag]
                    rx = [r for r in arows if r["tag"] == xu_tag]
                    if re and rx:
                        pe, px = fval(re[0], "b_pk_gphi_max"), fval(rx[0], "b_pk_gphi_max")
                        ko_sens.append({"k_over_H0": kr, "cfg": lbl, "ekpx_pk_gp": pe, "xue_pk_gp": px,
                                        "ekpx_over_xue_pk_gp": pe / px})
                        print(f"    k/H0={kr:4.1f} {lbl}: ek={pe:.4e} xu={px:.4e} ek/xu={pe/px:.3f}x")
            f2_audit_out["ko_cd_sensitivity"] = ko_sens
            quad_avg = []
            print("\n  -- A4_F2_quadrature_ko: 6-quadrature phase-averaged pk ratios (N=256) --")
            for kr in [1.0, 3.2, 6.3, 11.1, 15.8, 44.0, 50.6]:
                ek_gp, xu_gp, ek_r3, xu_r3, rats, ek_out, xu_out = [], [], [], [], [], [], []
                for th in [0, 30, 60, 90, 120, 150]:
                    et = f"A1_ekpx_kH{kr:04.1f}_N256" if th == 0 else f"A4_ekpx_kH{kr:04.1f}_N256_th{th:03d}"
                    xt = f"A1_xue_kH{kr:04.1f}_N256" if th == 0 else f"A4_xue_kH{kr:04.1f}_N256_th{th:03d}"
                    re = [r for r in arows if r["tag"] == et]
                    rx = [r for r in arows if r["tag"] == xt]
                    if re and rx:
                        pe, px = fval(re[0], "b_pk_gphi_max"), fval(rx[0], "b_pk_gphi_max")
                        r3e, r3x = fval(re[0], "b_pk_R3_max"), fval(rx[0], "b_pk_R3_max")
                        ek_gp.append(pe); xu_gp.append(px)
                        ek_r3.append(r3e); xu_r3.append(r3x)
                        rats.append(px / pe)
                        ek_out.append(re[0]["outcome"]); xu_out.append(rx[0]["outcome"])
                if len(ek_gp) == 6:
                    me, mx = sum(ek_gp) / 6.0, sum(xu_gp) / 6.0
                    mre, mrx = sum(ek_r3) / 6.0, sum(xu_r3) / 6.0
                    quad_avg.append({
                        "k_over_H0": kr, "ekpx_mean_pk_gp": me, "xue_mean_pk_gp": mx,
                        "mean_xue_over_ekpx_pk_gp": mx / me, "mean_ekpx_over_xue_pk_gp": me / mx,
                        "min_xue_over_ekpx_pk_gp": min(rats), "max_xue_over_ekpx_pk_gp": max(rats),
                        "mean_xue_over_ekpx_pk_R3": mrx / mre,
                        "ekpx_global_bounce_count": sum(1 for o in ek_out if o == "global_bounce"),
                        "xue_global_bounce_count": sum(1 for o in xu_out if o == "global_bounce"),
                    })
                    print(f"    k/H0={kr:4.1f}: avg ek={me:.3e} xu={mx:.3e} | avg xu/ek={mx/me:5.2f}x "
                          f"(range {min(rats):.2f}..{max(rats):.1f}x) | avg R3 xu/ek={mrx/mre:5.2f}x "
                          f"| glob ek={sum(1 for o in ek_out if o=='global_bounce')}/6 xu={sum(1 for o in xu_out if o=='global_bounce')}/6")
            f2_audit_out["phase_averaged_6quad"] = quad_avg
        if (ROOT / "probe_H_post_fix.csv").exists():
            hrows = read_csv("probe_H_post_fix.csv")
            ek160 = [r for r in hrows if r["tag"] == "k1_1.60_N512"][0]
            xu506 = [r for r in hrows if r["tag"] == "xue_50.6_N512"][0]
            f2_audit_out["probe_H_N512_50p6"] = {
                "ekpx_tag": ek160["tag"], "ekpx_pk_gp": fval(ek160, "b_pk_gphi_max"),
                "xue_tag": xu506["tag"], "xue_pk_gp": fval(xu506, "b_pk_gphi_max"),
                "ekpx_over_xue_pk_gp": fval(ek160, "b_pk_gphi_max") / fval(xu506, "b_pk_gphi_max"),
            }
        summary["f2_smoothing_audit"] = f2_audit_out

    out_path = ROOT / "analysis_summary.json"
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
