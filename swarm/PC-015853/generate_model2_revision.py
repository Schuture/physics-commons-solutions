#!/usr/bin/env python3
"""Generate revised Model 2 datasets for PC-015853:
  - model2_xi0_baseline.json: exact xi=0 three-stage nondispersive baseline
    S_3stage = S^(int) S^(ext) S^(H), xi -> 0 BdG convergence, horizon SR
    threshold omega_SR(xi) vs m*Omega(r_H), 2-stage vs 3-stage vs finite-xi
    comparisons across all 4 windows, and true 3x3 horizon-SR mode (w=0.28)
    convergence / loss / squeezing checks.
  - Updates regime key labels in model2_checks.json, model2_results.json, and
    model2_adiabatic_and_matrix.json so omega=0.40 is consistently labeled as
    non-superradiant at the horizon (nsr_w040 / nsr_intmix_w040) and true 3x3
    horizon-SR modes (w=0.28, 0.30) are included alongside.

Usage (1 CPU thread):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 generate_model2_revision.py
"""
import json
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import model2_polariton_bdg as m2


def main():
    t0 = time.time()
    p_rot = lambda r: m2.vortex_profile(
        r, v_in=1.5, v_out=0.1, r_h=20.0, w_h=2.0, v_th0=2.0, r_e=26.0, w_e=2.5
    )
    p_nr = lambda r: m2.vortex_profile(
        r, v_in=1.5, v_out=0.1, r_h=20.0, w_h=2.0, v_th0=0.0, r_e=26.0, w_e=2.5
    )
    p_hl = lambda r: m2.vortex_profile(
        r, v_in=0.1, v_out=0.1, r_h=20.0, w_h=2.0, v_th0=2.0, r_e=26.0, w_e=2.5
    )

    # 1. Exact flow geometry and channel thresholds
    r_H = float(brentq(lambda r: p_rot(r)[0] + 1.0, 15.0, 25.0))
    r_e = float(brentq(lambda r: p_rot(r)[0] ** 2 + p_rot(r)[2] ** 2 - 1.0, 20.0, 35.0))
    _, kappa, vth_H = p_rot(r_H)
    T_H = kappa / (2.0 * math.pi)
    Om_H = vth_H / r_H
    m3_Om_H = 3.0 * Om_H
    _, _, vth_10 = p_rot(10.0)
    Om_10 = vth_10 / 10.0
    m3_Om_10 = 3.0 * Om_10

    def find_3x3_edge(w_lo, w_hi, want_open_hi):
        lo, hi = w_lo, w_hi
        for _ in range(45):
            mid = 0.5 * (lo + hi)
            M = m2.bdg_matrix_M(10.0, mid, 3, 1.0, 0.0, p_rot, True, flat_vrp=True)
            is4 = max(abs(np.real(e)) for e in np.linalg.eigvals(M)) < 1e-5
            if (want_open_hi and is4) or ((not want_open_hi) and (not is4)):
                hi = mid
            else:
                lo = mid
        return float(0.5 * (lo + hi))

    w_low_3x3 = find_3x3_edge(0.24, 0.27, True)
    w_high_3x3 = find_3x3_edge(0.93, 0.97, False)

    lo, hi = 0.28, 0.35
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        M = m2.bdg_matrix_M(10.0, mid, 3, 1.0, 0.0, p_hl, True, flat_vrp=True)
        nprop = sum(1 for e in np.linalg.eigvals(M) if abs(np.real(e)) < 1e-5)
        if nprop >= 2:
            lo = mid
        else:
            hi = mid
    hl_p3_w_close = float(0.5 * (lo + hi))

    geometry = {
        "r_H": r_H, "kappa": float(kappa), "T_H": float(T_H), "r_e": r_e,
        "vth_rH": float(vth_H), "Omega_rH": float(Om_H), "m3_Omega_rH": float(m3_Om_H),
        "Omega_rin10": float(Om_10), "m3_Omega_rin10": float(m3_Om_10),
        "xi1_w_low_3x3_rin10": w_low_3x3, "xi1_w_high_3x3_rin10": w_high_3x3,
        "hl_p3_w_close_xi1_rin10": hl_p3_w_close,
    }
    print("1. Geometry:", json.dumps(geometry, indent=2))

    # 2. Exact xi=0 eps convergence
    eps_conv = {}
    for label, w in [("mixed_SR_w028", 0.28), ("nsr_w040", 0.40)]:
        rows = []
        for eps in [1e-4, 1e-5, 1e-6]:
            nd = m2.solve_nd_3stage(w, 3, p_rot, r_in=10.0, r_out=100.0, eps=eps)
            an = m2.analyze_bdg_mode(nd, 0.0)
            dec = m2.decompose_3stage_algebraic(nd)
            rows.append({
                "eps": eps, "pu_err": nd["pu_err"], "symp_err": nd["symp_err"],
                "R_sq": dec["R_sq"], "S_down_in_sq": dec["S_down_in_sq"],
                "S_dn_in_sq": dec["S_dn_in_sq"], "r_out": dec["r_out"],
                "r_dn": dec["r_dn"], "r_down": dec["r_down"],
                "g_int": nd["g_int"], "LN_out_dn": an["LN"]["out_dn"],
                "LN_out_int": an["LN"]["out_int"],
            })
        eps_conv[label] = rows
    print("2. xi=0 eps convergence done.")

    # 3. Superradiant reflectivity threshold omega_SR(xi) where |R|^2 = 1 (r_out=100)
    sr_thresh = [{
        "xi": 0.0, "n_slices": None, "w_SR": float(m3_Om_H),
        "diff_from_mOmH": 0.0, "rel_diff": 0.0,
    }]
    for xi, ns in [(0.10, 2400), (0.25, 1400), (0.50, 900), (1.00, 700)]:
        def f_R(w):
            b = m2.solve_bdg_scattering(w, 3, xi=xi, prof=p_rot, r_in=10.0, r_out=100.0, n_slices=ns)
            return m2.analyze_bdg_mode(b, 0.0)["R_in_out_sq"] - 1.0
        w_sr = float(brentq(f_R, 0.28, 0.33, xtol=1e-6))
        sr_thresh.append({
            "xi": xi, "n_slices": ns, "w_SR": w_sr,
            "diff_from_mOmH": w_sr - m3_Om_H,
            "rel_diff": (w_sr - m3_Om_H) / m3_Om_H,
        })
    print("3. SR thresholds:", [(r["xi"], round(r["w_SR"], 6)) for r in sr_thresh])

    # 4. xi -> 0 sweep at w=0.40, m=+3, r_in=10 for BOTH r_out=46 and r_out=100
    def run_xi_sweep(r_out):
        nd0 = m2.solve_nd_3stage(0.40, 3, p_rot, r_in=10.0, r_out=r_out, eps=1e-5)
        an0 = m2.analyze_bdg_mode(nd0, 0.0)
        dec0 = m2.decompose_3stage_algebraic(nd0)
        rows = [{
            "xi": 0.0, "method": "exact_nd_3stage", "n_slices": None, "n_ch": 3,
            "pu_err": nd0["pu_err"], "R_sq": dec0["R_sq"],
            "S_slow_in_sq": dec0["S_down_in_sq"], "S_fast_in_sq": dec0["S_dn_in_sq"],
            "r_out": dec0["r_out"], "r_fast": dec0["r_dn"], "r_slow": dec0["r_down"],
            "g_int_eff": dec0["g_int_eff"], "tanh2_zH_eff": dec0["tanh2_zH_eff"],
            "n_out": an0["n"]["out"], "LN_out_dn": an0["LN"]["out_dn"],
            "LN_out_int": an0["LN"]["out_int"],
            "LN_2stage_horizon": nd0["LN_2stage_o_neg"],
            "d_R_sq": 0.0, "d_r_out_rel": 0.0, "d_r_fast_rel": 0.0,
            "d_r_slow_rel": 0.0, "d_S_slow_in_rel": 0.0,
            "d_LN_out_dn": 0.0, "d_LN_out_int": 0.0, "max_dS2_vs_xi0": 0.0,
        }]
        S0_sq = np.abs(nd0["S_prop"]) ** 2
        scale = 1.0 if r_out <= 50.0 else 1.5
        for xi, base_ns in [(0.025, 3600), (0.05, 2400), (0.10, 1600), (0.15, 1200),
                            (0.25, 800), (0.35, 800), (0.50, 600), (0.70, 500),
                            (1.00, 400), (1.50, 400), (2.00, 400)]:
            ns = int(round(base_ns * scale))
            b = m2.solve_bdg_scattering(0.40, 3, xi=xi, prof=p_rot, r_in=10.0, r_out=r_out, n_slices=ns)
            an = m2.analyze_bdg_mode(b, 0.0)
            row = {
                "xi": xi, "method": "bdg_magnus4", "n_slices": ns,
                "n_ch": an["n_ch"], "pu_err": b["pu_err"],
                "R_sq": an["R_in_out_sq"], "n_out": an["n"]["out"],
                "LN_out_dn": an["LN"].get("out_dn", 0.0),
                "LN_out_int": an["LN"].get("out_int", 0.0),
                "d_R_sq": an["R_in_out_sq"] - dec0["R_sq"],
                "d_LN_out_dn": an["LN"].get("out_dn", 0.0) - an0["LN"]["out_dn"],
                "d_LN_out_int": an["LN"].get("out_int", 0.0) - an0["LN"]["out_int"],
            }
            if an["n_ch"] == 3:
                dec = m2.decompose_3stage_algebraic(b)
                im = {l: i for i, l in enumerate(b["in_labels"])}
                om = {l: i for i, l in enumerate(b["out_labels"])}
                S_ord = b["S_prop"][np.ix_([om["out"], om["down"], om["dn"]], [im["p"], im["d"], im["in"]])]
                max_dS2 = float(np.max(np.abs(np.abs(S_ord) ** 2 - S0_sq)))
                row.update({
                    "S_slow_in_sq": dec["S_down_in_sq"], "S_fast_in_sq": dec["S_dn_in_sq"],
                    "r_out": dec["r_out"], "r_fast": dec["r_dn"], "r_slow": dec["r_down"],
                    "g_int_eff": dec["g_int_eff"], "tanh2_zH_eff": dec["tanh2_zH_eff"],
                    "d_r_out_rel": (dec["r_out"] - dec0["r_out"]) / dec0["r_out"],
                    "d_r_fast_rel": (dec["r_dn"] - dec0["r_dn"]) / dec0["r_dn"],
                    "d_r_slow_rel": (dec["r_down"] - dec0["r_down"]) / dec0["r_down"],
                    "d_S_slow_in_rel": (dec["S_down_in_sq"] - dec0["S_down_in_sq"]) / dec0["S_down_in_sq"],
                    "max_dS2_vs_xi0": max_dS2,
                })
            rows.append(row)
        return rows

    xi_sweep_ro46 = run_xi_sweep(46.0)
    xi_sweep_ro100 = run_xi_sweep(100.0)
    print("4. xi sweeps (r_out=46 & r_out=100) done.")

    # 5. Multi-frequency comparison: exact xi=0 (2-stage & 3-stage) vs BdG (xi=0.25, 0.50, 1.00) at r_out=100
    regime_comp = []
    for w in [0.16, 0.28, 0.30, 0.35, 0.40, 0.55, 0.75]:
        nd = m2.solve_nd_3stage(w, 3, p_rot, r_in=10.0, r_out=100.0, eps=1e-5)
        an0 = m2.analyze_bdg_mode(nd, 0.0)
        dec0 = m2.decompose_3stage_algebraic(nd)
        entry = {
            "w": w, "wt_H": nd["wt_H"], "wt_rin10": float(w - m3_Om_10),
            "horizon_regime": nd["horizon_regime"], "boltz_H": nd["boltz_H"],
            "xi0_2stage": {
                "R_sq": dec0["R_sq"], "n_out": an0["n"]["out"],
                "LN_o_neg": nd["LN_2stage_o_neg"], "LN_o_int": nd["LN_2stage_o_int"],
            },
            "xi0_3stage": {
                "R_sq": dec0["R_sq"], "g_int": nd["g_int"],
                "S_down_in_sq": dec0["S_down_in_sq"], "S_dn_in_sq": dec0["S_dn_in_sq"],
                "r_out": dec0["r_out"], "r_dn": dec0["r_dn"], "r_down": dec0["r_down"],
                "tanh2_zH_eff": dec0["tanh2_zH_eff"],
                "n_out": an0["n"]["out"], "LN_out_dn": an0["LN"]["out_dn"],
                "LN_out_int": an0["LN"]["out_int"], "pu_err": nd["pu_err"],
            },
            "bdg": {},
        }
        for xi, ns in [(0.25, 1400), (0.50, 900), (1.00, 700)]:
            b = m2.solve_bdg_scattering(w, 3, xi=xi, prof=p_rot, r_in=10.0, r_out=100.0, n_slices=ns)
            an = m2.analyze_bdg_mode(b, 0.0)
            row = {
                "n_ch": an["n_ch"], "pu_err": b["pu_err"],
                "R_sq": an["R_in_out_sq"], "n_out": an["n"]["out"],
                "LN_out_dn": an["LN"].get("out_dn", 0.0),
                "LN_out_int": an["LN"].get("out_int", 0.0),
            }
            if an["n_ch"] == 3:
                dec = m2.decompose_3stage_algebraic(b)
                row.update({
                    "regime_at_R": dec["regime_at_R"],
                    "g_int_eff": dec["g_int_eff"],
                    "S_down_in_sq": dec["S_down_in_sq"], "S_dn_in_sq": dec["S_dn_in_sq"],
                    "r_out": dec["r_out"], "r_dn": dec["r_dn"], "r_down": dec["r_down"],
                    "tanh2_zH_eff": dec["tanh2_zH_eff"],
                    "d_tanh2_zH_rel": (dec["tanh2_zH_eff"] - nd["boltz_H"]) / nd["boltz_H"],
                })
            entry["bdg"][str(xi)] = row
        regime_comp.append(entry)
    print("5. Multi-frequency regime comparison done.")

    # 6. Full differential regime table at xi=1.0, r_out=100 (n_slices=800)
    diff_table = []
    for w in [0.10, 0.16, 0.25, 0.28, 0.30, 0.35, 0.40, 0.55, 0.75]:
        bp = m2.solve_bdg_scattering(w, 3, xi=1.0, prof=p_rot, r_in=10.0, r_out=100.0, n_slices=800)
        anp = m2.analyze_bdg_mode(bp, 0.0)
        bm = m2.solve_bdg_scattering(w, -3, xi=1.0, prof=p_rot, r_in=10.0, r_out=100.0, n_slices=800)
        anm = m2.analyze_bdg_mode(bm, 0.0)
        bh = m2.solve_bdg_scattering(w, 3, xi=1.0, prof=p_hl, r_in=10.0, r_out=100.0, n_slices=800)
        anh = m2.analyze_bdg_mode(bh, 0.0)
        wt_H = w - m3_Om_H
        if anp["n_ch"] == 2 and anp["R_in_out_sq"] > 1.0:
            regime_lbl = "2x2 pure SR"
        elif anp["n_ch"] == 3 and anp["R_in_out_sq"] > 1.0:
            regime_lbl = "3x3 mixed Hawking+SR"
        elif anp["n_ch"] == 3 and wt_H > 0.0 and w < m3_Om_10:
            regime_lbl = "3x3 NSR Hawking (interior mix)"
        elif anp["n_ch"] == 3:
            regime_lbl = "3x3 NSR Hawking"
        else:
            regime_lbl = "2x2 unitary"
        diff_table.append({
            "w": w, "wt_H": float(wt_H), "wt_rin10": float(w - m3_Om_10),
            "regime": regime_lbl,
            "rot_p3_ch": anp["n_ch"], "rot_p3_R2": anp["R_in_out_sq"],
            "rot_p3_n": anp["n"]["out"], "rot_p3_LN_odn": anp["LN"].get("out_dn", 0.0),
            "rot_p3_LN_int": anp["LN"].get("out_int", 0.0),
            "rot_m3_ch": anm["n_ch"], "rot_m3_R2": anm["R_in_out_sq"],
            "rot_m3_n": anm["n"]["out"], "rot_m3_LN_int": anm["LN"].get("out_int", 0.0),
            "hl_p3_ch": anh["n_ch"], "hl_p3_R2": anh["R_in_out_sq"],
            "hl_p3_n": anh["n"]["out"], "hl_p3_LN_odn": anh["LN"].get("out_dn", 0.0),
        })
    print("6. Differential table at r_out=100 done.")

    # 7. Detailed checks for true 3x3 horizon-SR mode w=0.28 (slice conv, domain conv, matrix, loss, squeezing)
    w028_slice_conv = []
    for ns in [80, 160, 320, 640]:
        b = m2.solve_bdg_scattering(0.28, 3, xi=1.0, prof=p_rot, r_in=10.0, r_out=46.0, n_slices=ns)
        an = m2.analyze_bdg_mode(b, 0.0)
        w028_slice_conv.append({
            "n_slices": ns, "pu_err": b["pu_err"], "R_sq": an["R_in_out_sq"],
            "n_out": an["n"]["out"], "LN_out_dn": an["LN"]["out_dn"],
            "LN_out_int": an["LN"]["out_int"],
        })
    w028_domain_conv = []
    for ro, ns in [(46.0, 320), (60.0, 445), (80.0, 623), (100.0, 800), (130.0, 1067)]:
        b = m2.solve_bdg_scattering(0.28, 3, xi=1.0, prof=p_rot, r_in=10.0, r_out=ro, n_slices=ns)
        an = m2.analyze_bdg_mode(b, 0.0)
        w028_domain_conv.append({
            "r_out": ro, "n_slices": ns, "pu_err": b["pu_err"], "R_sq": an["R_in_out_sq"],
            "n_out": an["n"]["out"], "LN_out_dn": an["LN"]["out_dn"],
            "LN_out_int": an["LN"]["out_int"],
        })

    b028_ro100 = m2.solve_bdg_scattering(0.28, 3, xi=1.0, prof=p_rot, r_in=10.0, r_out=100.0, n_slices=800)
    an028_ro100 = m2.analyze_bdg_mode(b028_ro100, 0.0)
    dec028_ro100 = m2.decompose_3stage_algebraic(b028_ro100)
    nd028_ro100 = m2.solve_nd_3stage(0.28, 3, p_rot, r_in=10.0, r_out=100.0, eps=1e-5)

    # Loss sweep on w=0.28 (at r_out=46, ns=400, matching model2_results.json loss_sweep convention)
    b028_loss = m2.solve_bdg_scattering(0.28, 3, xi=1.0, prof=p_rot, r_in=10.0, r_out=46.0, n_slices=400)
    w028_loss_rows = []
    for gamma in [0.0, 0.02, 0.05, 0.10, 0.20]:
        etas = [0.98 * math.exp(-gamma * 5.0 / max(abs(vg), 1e-6)) for vg in b028_loss["out_vg"]]
        for n_env in [0.0, 0.5, 1.0]:
            an = m2.analyze_bdg_mode(b028_loss, n_env=n_env, etas=etas)
            w028_loss_rows.append({
                "gamma": gamma, "n_env": n_env, "etas": etas,
                "n_out": an["n"]["out"], "LN_out_dn": an["LN"]["out_dn"],
                "LN_out_down": an["LN"]["out_down"], "LN_out_int": an["LN"]["out_int"],
            })

    # Squeezed sweep on w=0.28 (at r_out=100, n_env=0.5)
    w028_sq_rows = []
    for z_sq in [0.0, 0.35, 0.70, 1.04]:
        an = m2.analyze_bdg_mode(b028_ro100, n_env=0.5, z_sq=z_sq)
        w028_sq_rows.append({
            "z_sq": z_sq, "n_env": 0.5,
            "LN_out_dn": an["LN"]["out_dn"],
            "LN_out_down": an["LN"]["out_down"],
            "LN_out_int": an["LN"]["out_int"],
        })

    # 8. Exact xi=0 baseline for the nonrotating adiabatic Hawking limit (m=0, v_th0=0, w=0.20)
    adiab_xi0 = []
    for w_h in [1.0, 2.0, 4.0, 6.0]:
        p_ad = lambda r, wh=w_h: m2.vortex_profile(r, v_in=1.5, v_out=0.1, r_h=25.0, w_h=wh, v_th0=0.0)
        nd_ad = m2.solve_nd_3stage(0.20, 0, p_ad, r_in=2.0, r_out=55.0, eps=1e-5, include_centrifugal=False)
        dec_ad = m2.decompose_3stage_algebraic(nd_ad)
        adiab_xi0.append({
            "w_h": w_h, "kappa": nd_ad["kappa"], "pu_err": nd_ad["pu_err"],
            "R_sq": dec_ad["R_sq"], "g_int": nd_ad["g_int"],
            "S_dn_in_sq_xi0": dec_ad["S_dn_in_sq"],
            "boltz_H": nd_ad["boltz_H"], "r_out_xi0": dec_ad["r_out"],
        })
    print("7-8. True 3x3 horizon-SR (w=0.28) checks and adiabatic xi=0 baseline done.")

    # Save model2_xi0_baseline.json
    baseline_out = {
        "geometry": geometry,
        "xi0_eps_convergence": eps_conv,
        "sr_threshold_vs_xi": sr_thresh,
        "xi_sweep_w040_ro46": xi_sweep_ro46,
        "xi_sweep_w040_ro100": xi_sweep_ro100,
        "regime_comparison_ro100": regime_comp,
        "differential_table_ro100": diff_table,
        "mixed_SR_w028_checks": {
            "slice_convergence_ro46": w028_slice_conv,
            "domain_convergence": w028_domain_conv,
            "matrix_ro100_xi1": {
                "in_labels": b028_ro100["in_labels"],
                "out_labels": b028_ro100["out_labels"],
                "out_vg": b028_ro100["out_vg"],
                "pu_err": b028_ro100["pu_err"],
                "S_prop_abs2": (np.abs(b028_ro100["S_prop"]) ** 2).tolist(),
                "decompose_3stage": dec028_ro100,
                "LN_out_dn": an028_ro100["LN"]["out_dn"],
                "LN_out_int": an028_ro100["LN"]["out_int"],
            },
            "matrix_ro100_xi0": {
                "pu_err": nd028_ro100["pu_err"],
                "g_int": nd028_ro100["g_int"],
                "boltz_H": nd028_ro100["boltz_H"],
                "S_prop_abs2": (np.abs(nd028_ro100["S_prop"]) ** 2).tolist(),
            },
            "loss_sweep_ro46": {
                "out_labels": b028_loss["out_labels"],
                "out_vg": b028_loss["out_vg"],
                "rows": w028_loss_rows,
            },
            "squeezed_n_env_05_ro100": w028_sq_rows,
        },
        "adiabatic_xi0_baseline": adiab_xi0,
        "elapsed_s": time.time() - t0,
    }
    with open(os.path.join(HERE, "model2_xi0_baseline.json"), "w") as f:
        json.dump(baseline_out, f, indent=2)

    # 9. Cleanly update misleading key names in model2_checks.json,
    #    model2_adiabatic_and_matrix.json, and model2_results.json
    #    (preserving every numerical datum and adding the true mixed_SR_w028 entries).
    chk_path = os.path.join(HERE, "model2_checks.json")
    with open(chk_path) as f:
        chk = json.load(f)
    dc = chk["domain_convergence"]
    if "mixed_SR_w040" in dc:
        dc["nsr_intmix_w040"] = dc.pop("mixed_SR_w040")
    dc["mixed_SR_w028"] = w028_domain_conv
    chk["differential_ro100"] = diff_table
    with open(chk_path, "w") as f:
        json.dump(chk, f, indent=2)

    nd40_ro100 = m2.solve_nd_3stage(0.40, 3, p_rot, r_in=10.0, r_out=100.0, eps=1e-5)
    m2a_path = os.path.join(HERE, "model2_adiabatic_and_matrix.json")
    with open(m2a_path) as f:
        m2a = json.load(f)
    if "mixed_w040_ro100" in m2a:
        m2a["nsr_w040_ro100"] = m2a.pop("mixed_w040_ro100")
    m2a["nsr_w040_ro100_xi0"] = {
        "pu_err": nd40_ro100["pu_err"],
        "g_int": nd40_ro100["g_int"],
        "boltz_H": nd40_ro100["boltz_H"],
        "S_prop_abs2": (np.abs(nd40_ro100["S_prop"]) ** 2).tolist(),
    }
    m2a["mixed_SR_w028_ro100"] = baseline_out["mixed_SR_w028_checks"]["matrix_ro100_xi1"]
    sq = m2a["squeezed_n_env_05"]
    if "mixed_w040" in sq:
        sq["nsr_w040"] = sq.pop("mixed_w040")
    sq["mixed_SR_w028"] = w028_sq_rows
    m2a["adiabatic_xi0_baseline"] = adiab_xi0
    with open(m2a_path, "w") as f:
        json.dump(m2a, f, indent=2)

    res_path = os.path.join(HERE, "model2_results.json")
    with open(res_path) as f:
        m2r = json.load(f)
    if "mixed_SR_w040" in m2r["convergence"]:
        m2r["convergence"]["nsr_intmix_w040"] = m2r["convergence"].pop("mixed_SR_w040")
    m2r["convergence"]["mixed_SR_w028"] = w028_slice_conv
    if "mixed_w040_m3" in m2r["xi_sweep"]:
        m2r["xi_sweep"]["nsr_w040_m3"] = m2r["xi_sweep"].pop("mixed_w040_m3")
    if "mixed_w040" in m2r["loss_sweep"]:
        m2r["loss_sweep"]["nsr_w040"] = m2r["loss_sweep"].pop("mixed_w040")
    m2r["loss_sweep"]["mixed_SR_w028"] = baseline_out["mixed_SR_w028_checks"]["loss_sweep_ro46"]
    with open(res_path, "w") as f:
        json.dump(m2r, f, indent=2)

    print(f"\nALL REVISED MODEL 2 DATASETS WRITTEN in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
