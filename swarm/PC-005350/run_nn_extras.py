#!/usr/bin/env python3
"""Targeted follow-up NN diagnostics:
1. High-accuracy (N_quad=128) deuteron properties (cross-checking Bessel r_d vs momentum-space r_d)
   for all exp6_350..550 (orders 0..3) and exp4/exp8 (order 3).
2. N3LO 3S1-3D1 ablation: strict Long-Yang (C, D, D_SD) vs adding Q^4 operators (E_3S1, E_SD)
   vs SFR-regulated TPE3 (Lambda_SFR = 700 MeV) matching the same RG-invariant DR DWPT amplitudes.
3. Proper Valderrama-style perturbative reexpansion test around an a_s-anchored LO potential
   (showing why the unpinned T>=5 MeV LO fit blew up near the 1S0 virtual-state pole).
4. Pure-DR TPE3 breakdown curve for T_lab = 100..200 MeV comparing soft iterated vs DR DWPT vs PWA93.
"""

from __future__ import annotations
import json
import math
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

import nn_eft as ne
import run_nn_matching as rm


def deuteron_props_accurate(lam: float, reg_kind: str, ops: list[str], lecs: dict, order: int, n_quad: int = 128) -> dict:
    cg = ne.ChannelGrid("3S1-3D1", lam, n_quad=n_quad, reg_kind=reg_kind, p_on_list=[])
    params = np.array([lecs[o] for o in ops], dtype=float)
    V = ne.build_soft_potential(cg, ops, params, order)
    nb, info = rm.count_bound_states_and_deuteron(cg, V, compute_props=True)
    # Also compute exact momentum-space r_d
    k, wk = cg.k, cg.wk
    N = len(k)
    mu = np.concatenate([(k**2) * wk, (k**2) * wk])
    sq = np.sqrt(mu)
    H = np.diag(np.concatenate([(k**2) / ne.M_N, (k**2) / ne.M_N])) + sq[:, None] * V * sq[None, :]
    ev, ec = np.linalg.eigh(0.5 * (H + H.T))
    b_idx = int(np.argmax(np.where(ev < -1e-6, ev, -1e30)))
    psi = ec[:, b_idx] / sq
    u, w = psi[:N], psi[N:]
    du = CubicSpline(k, u)(k, 1)
    dw = CubicSpline(k, w)(k, 1)
    r2_k = float(np.sum((k**2) * wk * (du**2 + dw**2 + 6.0 * (w**2) / (k**2))) * (ne.HBARC**2))
    info["r_d_mom_fm"] = 0.5 * math.sqrt(r2_k)
    return info


def main():
    d = json.load(open("submission/PC-005350/data/nn_results.json"))
    t = d["reference_dwpt"]["tlab_eval"]
    p_eval = [ne.p_on_from_tlab(x) for x in t]
    idx_m = [t.index(x) for x in rm.TLAB_MATCH]
    idx_100 = [i for i, x in enumerate(t) if x <= 100.0]
    all_idx = list(range(len(t)))
    out = {}

    # 1. Accurate N_quad=128 deuteron properties
    print("=== 1. Accurate deuteron properties (N_quad=128) ===")
    deut_acc = {}
    for key in ["exp6_350", "exp6_400", "exp6_450", "exp6_500", "exp6_550", "exp6_600"]:
        sm = d["soft_models"][key]
        deut_acc[key] = {}
        for nu in [0, 1, 2, 3]:
            ops = ne.SOFT_OPS_LY["3S1-3D1"][nu]
            lecs = sm["orders"][str(nu)]["lecs"]["3S1-3D1"]
            info = deuteron_props_accurate(sm["Lambda"], "exp6", ops, lecs, nu, n_quad=128)
            deut_acc[key][str(nu)] = info
            if nu in (0, 2, 3):
                print(f"  {key} nu={nu}: nb={info['n_bound']} Ed={info['E_d_MeV']:.4f} rd_r={info['r_d_fm']:.4f} rd_k={info['r_d_mom_fm']:.4f} Qd={info['Q_d_fm2']:.4f} PD={info['P_D_pct']:.2f}% eta={info['eta']:.4f}")
    for key in ["exp4_450", "exp4_500", "exp8_450", "exp8_500"]:
        sm = d["soft_models"][key]
        ops = ne.SOFT_OPS_LY["3S1-3D1"][3]
        info = deuteron_props_accurate(sm["Lambda"], sm["reg_kind"], ops, sm["orders"]["3"]["lecs"]["3S1-3D1"], 3, n_quad=128)
        deut_acc[key] = {"3": info}
        print(f"  {key} nu=3: nb={info['n_bound']} Ed={info['E_d_MeV']:.4f} rd_k={info['r_d_mom_fm']:.4f} Qd={info['Q_d_fm2']:.4f} PD={info['P_D_pct']:.2f}% eta={info['eta']:.4f}")
    out["deuteron_accurate_N128"] = deut_acc

    # 2. N3LO 3S1-3D1 ablation: adding Weinberg Q^4 contacts (E_3S1 = p'^2 p^2, E_SD = p'^2 p^2 cross)
    print("\n=== 2. N3LO 3S1-3D1 ablation: adding Q^4 E_3S1, E_SD contacts ===")
    abl = {}
    ref_3s1 = np.array(d["reference_dwpt"]["phases_deg"]["3S1-3D1"]["3"])
    ekm_3s1 = np.array(d["reference_dwpt"]["ekm_err_Lb600"]["3S1-3D1"]["3"])
    for ls in [450.0, 500.0, 550.0]:
        cg = ne.ChannelGrid("3S1-3D1", ls, n_quad=96, reg_kind="exp6", p_on_list=p_eval)
        M = cg.M
        pp = cg.p_all[:, None]
        p = cg.p_all[None, :]
        Z = np.zeros((M, M))
        rv = cg.reg_vec
        # Add E (p'^2 p^2 on SS) and E_SD (p'^2 p^2 on SD/DS) to contact basis!
        E_ss = (rv[:, None] * np.block([[pp**2 * p**2, Z], [Z, Z]]) * rv[None, :])
        E_sd = (rv[:, None] * np.block([[Z, pp**2 * p**2], [pp**2 * p**2, Z]]) * rv[None, :])
        V_pi = cg.pion("OPE") + cg.pion("TPE2") + cg.pion("TPE3")
        ct_C, ct_D, ct_DSD = cg.ct("C"), cg.ct("D"), cg.ct("D_SD")
        scales = np.array([1e-6, 1e-11, 1e-12, 1e-16, 1e-16])
        w_m = 1.0 / np.maximum(ekm_3s1[idx_m], 0.05)

        def res(x):
            q = x * scales
            V = V_pi + q[0]*ct_C + q[1]*ct_D + q[2]*ct_DSD + q[3]*E_ss + q[4]*E_sd
            phs, _, _ = rm.eval_soft_on_subset(cg, V, idx_m, ref_3s1[idx_m])
            return ((phs - ref_3s1[idx_m]) * w_m).ravel()

        # Init from N2LO soft fit + 0 for E, E_SD!
        l2 = d["soft_models"][f"exp6_{int(ls)}"]["orders"]["2"]["lecs"]["3S1-3D1"]
        best = None
        for x0 in [
            np.array([l2["C"]/1e-6, l2["D"]/1e-11, l2["D_SD"]/1e-12, 0.0, 0.0]),
            np.array([-5.0, 0.0, 0.0, 0.0, 0.0]),
        ]:
            sol = least_squares(res, x0, method="lm", ftol=1e-11, xtol=1e-11, max_nfev=600)
            q = sol.x * scales
            V = V_pi + q[0]*ct_C + q[1]*ct_D + q[2]*ct_DSD + q[3]*E_ss + q[4]*E_sd
            nb, bi = rm.count_bound_states_and_deuteron(cg, V, True)
            if nb == 1 and -3.0 <= bi["E_d_MeV"] <= -1.5:
                if best is None or sol.cost < best[0]:
                    best = (float(sol.cost), q, V, nb, bi)
        if best is not None:
            _, q, V, nb, bi = best
            phs, _, _ = rm.eval_soft_on_subset(cg, V, all_idx, ref_3s1)
            ea = np.abs(phs - ref_3s1)
            mx = float(np.max(ea[idx_100]))
            rx = float(np.max(ea[idx_100] / np.maximum(ekm_3s1[idx_100], 0.02)))
            abl[str(int(ls))] = {
                "lecs": {"C": q[0], "D": q[1], "D_SD": q[2], "E": q[3], "E_SD": q[4]},
                "max_err_100_deg": mx, "max_ratio_EKM600_100": rx,
                "max_err_150_deg": float(np.max(ea[[i for i,x in enumerate(t) if x<=150]])),
                "n_bound": nb, "E_d_MeV": bi["E_d_MeV"], "Q_d_fm2": bi["Q_d_fm2"],
                "P_D_pct": bi["P_D_pct"], "eta": bi["eta"],
            }
            print(f"  Lam={ls:.0f} (with E,E_SD): nb={nb} Ed={bi['E_d_MeV']:.4f} Qd={bi['Q_d_fm2']:.4f} max_err(<=100)={mx:.3f} ({rx:.2f}x EKM) | C={q[0]:.3e} E={q[3]:.3e}")
        else:
            print(f"  Lam={ls:.0f}: no clean nb=1 solution found")
    out["n3lo_3s1_with_Q4_ablation"] = abl

    # 3. Valderrama reexpansion check when V^(0) is anchored to a_s (T_lab = 1 MeV instead of 5..100!)
    #    Check 1S0 at Lambda = 450, 500, 550 MeV (nu = 0..2)!
    print("\n=== 3. Diagnostic: why Valderrama reexpansion diverged in 1S0 ===")
    diag = {}
    for ls in [450.0, 500.0, 550.0]:
        key = f"exp6_{int(ls)}"
        l0 = d["soft_models"][key]["orders"]["0"]["lecs"]["1S0"]
        cg0 = ne.ChannelGrid("1S0", ls, n_quad=96, p_on_list=[])
        V0 = ne.build_soft_potential(cg0, ["C"], np.array([l0["C"]]), 0)
        nb0, bi0 = rm.count_bound_states_and_deuteron(cg0, V0, False)
        a0, r0 = rm.effective_range_params("1S0", ls, ["C"], np.array([l0["C"]]), 0, n_quad=96)
        # Compare with C0 from DWPT (which matched T=5 MeV)
        ldw = d["dwpt_soft_lecs"][str(int(ls))]["1S0"]
        a_dw, r_dw = rm.effective_range_params("1S0", ls, ["C"], np.array([ldw["C0"]]), 0, n_quad=96)
        # Reexpand V_soft^(2) around the a_s-anchored V0_dwpt (C0_dwpt)!
        cg = ne.ChannelGrid("1S0", ls, n_quad=96, p_on_list=p_eval)
        l2 = d["soft_models"][key]["orders"]["2"]["lecs"]["1S0"]
        l1 = d["soft_models"][key]["orders"]["1"]["lecs"]["1S0"]
        V_dw0 = ne.build_soft_potential(cg, ["C"], np.array([ldw["C0"]]), 0)
        V1_s = ne.build_soft_potential(cg, ["C", "D"], np.array([l1["C"], l1["D"]]), 1)
        V2_s = ne.build_soft_potential(cg, ["C", "D", "E"], np.array([l2["C"], l2["D"], l2["E"]]), 2)
        V_sp = [V_dw0, V1_s - V_dw0, V2_s - V1_s]
        ref2 = np.array(d["reference_dwpt"]["phases_deg"]["1S0"]["2"])
        ph_it, _, _ = rm.eval_soft_on_subset(cg, V2_s, all_idx, ref2)
        ph_re = np.array([sum(ne.pert_phases_from_t_list(cg.solve_dwpt_on_shell(V_sp, i), p, False)) for i, p in enumerate(p_eval)])
        dd = np.abs(ph_it - ph_re)[idx_100]
        # Also test direct single-step reexpansion V_dw0 + (V2_s - V_dw0) at order 1 (no E/C oscillation!)
        V_sp1 = [V_dw0, V2_s - V_dw0]
        ph_re1 = np.array([sum(ne.pert_phases_from_t_list(cg.solve_dwpt_on_shell(V_sp1, i), p, False)) for i, p in enumerate(p_eval)])
        dd1 = np.abs(ph_it - ph_re1)[idx_100]
        diag[key] = {
            "C0_soft_fit": l0["C"], "nb_soft_LO": nb0, "a_s_soft_LO_fm": a0, "r_s_soft_LO_fm": r0,
            "C0_dwpt": ldw["C0"], "a_s_dwpt_LO_fm": a_dw, "r_s_dwpt_LO_fm": r_dw,
            "max_diff_reexp_2step_100": float(np.max(dd)),
            "max_diff_reexp_1step_100": float(np.max(dd1)),
        }
        print(f"  {key}: soft-LO(nb={nb0}, a_s={a0:.2f} fm, C={l0['C']:.3e}) vs dwpt-LO(a_s={a_dw:.2f} fm, C={ldw['C0']:.3e}) | 2-step={np.max(dd):.2f}, 1-step={np.max(dd1):.2f} deg")
    out["valderrama_1s0_diag"] = diag

    # 4. Out-of-domain comparison (T_lab = 120, 150, 200 MeV): soft N2LO/N3LO vs DR DWPT vs PWA93
    print("\n=== 4. Extrapolation beyond 100 MeV (120, 150, 200 MeV): exp6_500 vs DR DWPT vs PWA93 ===")
    pwa = json.load(open("submission/PC-005350/data/pwa93_np.json"))["data"]
    ext = {}
    for ch, lbs in [("1S0", ["1S0"]), ("3S1-3D1", ["3S1","3D1","e1"]), ("3P1", ["3P1"]), ("3P2-3F2", ["3P2","3F2","e2"])]:
        ext[ch] = {}
        for nu in ["2", "3"]:
            ps = np.array(d["soft_models"]["exp6_500"]["orders"][nu]["channels"][ch]["phases_deg"])
            pr = np.array(d["reference_dwpt"]["phases_deg"][ch][nu])
            pp = np.array([[pwa[lb][f"{x:g}"] for lb in lbs] for x in t])
            rows = []
            for tx in [100.0, 125.0, 150.0, 200.0]:
                i = t.index(tx)
                rows.append({"T_lab": tx, "soft": [float(v) for v in ps[i]], "dwpt": [float(v) for v in pr[i]], "pwa93": [float(v) for v in pp[i]]})
            ext[ch][nu] = rows
            print(f"  {ch:8s} nu={nu}: " + "  ".join(f"T={int(r['T_lab'])}:(s={r['soft'][0]:+.1f},d={r['dwpt'][0]:+.1f},p={r['pwa93'][0]:+.1f})" for r in rows))
    out["extrapolation_beyond_100"] = ext

    # 5. Clean exp6_600 nu=2 1S0 refit (seeded from exp6_550/500 to avoid deep spurious optimizer branch)
    print("\n=== 5. Clean exp6_600 nu=2 1S0 refit ===")
    idx_h = [t.index(x) for x in rm.TLAB_HOLDOUT_100]
    ref_1s0 = np.array(d["reference_dwpt"]["phases_deg"]["1S0"]["2"])
    ekm_1s0 = np.array(d["reference_dwpt"]["ekm_err_Lb600"]["1S0"]["2"])
    w_1s0 = 1.0 / np.maximum(ekm_1s0[idx_m], 0.05)
    cg6 = ne.ChannelGrid("1S0", 600.0, n_quad=96, reg_kind="exp6", p_on_list=p_eval)
    ops6 = ne.SOFT_OPS_LY["1S0"][2]
    sd550 = d["soft_models"]["exp6_550"]["orders"]["2"]["lecs"]["1S0"]
    sd500 = d["soft_models"]["exp6_500"]["orders"]["2"]["lecs"]["1S0"]
    p6, i6 = rm.fit_soft_channel_reuse(cg6, 2, ops6, idx_m, ref_1s0[idx_m], w_1s0, [sd550, sd500])
    V6 = ne.build_soft_potential(cg6, ops6, p6, 2)
    ph6, _, _ = rm.eval_soft_on_subset(cg6, V6, all_idx, ref_1s0)
    ea6 = np.abs(ph6 - ref_1s0)
    a_s6, r_s6 = rm.effective_range_params("1S0", 600.0, ops6, p6, 2, n_quad=96, reg_kind="exp6")
    clean_1s0 = {
        "lecs": dict(zip(ops6, [float(v) for v in p6])),
        "n_bound": int(i6["n_bound"]), "phys_ok": bool(i6["phys_ok"]),
        "max_err_100_deg": float(np.max(ea6[idx_100])),
        "rms_100_deg": float(np.sqrt(np.mean(ea6[idx_100]**2))),
        "max_err_holdout100_deg": float(np.max(ea6[idx_h])),
        "max_ratio_EKM600_100": float(np.max(ea6[idx_100] / np.maximum(ekm_1s0[idx_100], 0.02))),
        "a_s_fm": a_s6, "r_s_fm": r_s6,
    }
    full_600_lecs = json.loads(json.dumps(d["soft_models"]["exp6_600"]["orders"]["2"]["lecs"]))
    full_600_lecs["1S0"] = clean_1s0["lecs"]
    out["exp6_600_nu2_clean"] = {"1S0": clean_1s0, "lecs": full_600_lecs}
    print(f"  exp6_600_clean 1S0: nb={clean_1s0['n_bound']} max={clean_1s0['max_err_100_deg']:.3f} ({clean_1s0['max_ratio_EKM600_100']:.2f}x EKM) a_s={a_s6:.2f}")

    # 6. Regulator-shape sensitivity at primary order N2LO (exp4_500, exp8_500, dipole2_500)
    print("\n=== 6. Regulator-shape sensitivity at N2LO (Lambda=500) ===")
    reg_n2 = {}
    for reg in ["exp4", "exp8", "dipole2"]:
        key = f"{reg}_500"
        lecs_r, ch_stats = {}, {}
        for ch in rm.NONPERT_CHS:
            ops_c = ne.SOFT_OPS_LY[ch][2]
            ref_c = np.array(d["reference_dwpt"]["phases_deg"][ch]["2"])
            ekm_c = np.array(d["reference_dwpt"]["ekm_err_Lb600"][ch]["2"])
            w_c = 1.0 / np.maximum(ekm_c[idx_m], 0.05)
            cg_c = ne.ChannelGrid(ch, 500.0, n_quad=96, reg_kind=reg, p_on_list=p_eval)
            sd_e6 = d["soft_models"]["exp6_500"]["orders"]["2"]["lecs"][ch]
            pr, inf = rm.fit_soft_channel_reuse(cg_c, 2, ops_c, idx_m, ref_c[idx_m], w_c, [sd_e6, {o: 0.0 for o in ops_c}])
            lecs_r[ch] = dict(zip(ops_c, [float(v) for v in pr]))
            Vc = ne.build_soft_potential(cg_c, ops_c, pr, 2)
            phc, _, _ = rm.eval_soft_on_subset(cg_c, Vc, all_idx, ref_c)
            eac = np.abs(phc - ref_c)
            ch_stats[ch] = {
                "max_err_100_deg": float(np.max(eac[idx_100])),
                "max_ratio_EKM600_100": float(np.max(eac[idx_100] / np.maximum(ekm_c[idx_100], 0.02))),
                "n_bound": int(inf["n_bound"]), "phys_ok": bool(inf["phys_ok"]),
            }
        dinfo = deuteron_props_accurate(500.0, reg, ne.SOFT_OPS_LY["3S1-3D1"][2], lecs_r["3S1-3D1"], 2, n_quad=128)
        a_s, r_s = rm.effective_range_params("1S0", 500.0, ne.SOFT_OPS_LY["1S0"][2], np.array([lecs_r["1S0"][o] for o in ne.SOFT_OPS_LY["1S0"][2]]), 2, n_quad=96, reg_kind=reg)
        a_t, r_t = rm.effective_range_params("3S1-3D1", 500.0, ne.SOFT_OPS_LY["3S1-3D1"][2], np.array([lecs_r["3S1-3D1"][o] for o in ne.SOFT_OPS_LY["3S1-3D1"][2]]), 2, n_quad=96, reg_kind=reg)
        reg_n2[key] = {"lecs": lecs_r, "channels": ch_stats, "deuteron": dinfo, "ere": {"a_s": a_s, "r_s": r_s, "a_t": a_t, "r_t": r_t}}
        print(f"  {key:12s}: max_EKM={max(v['max_ratio_EKM600_100'] for v in ch_stats.values()):.2f}x Ed={dinfo['E_d_MeV']:.4f} Qd={dinfo['Q_d_fm2']:.4f} PD={dinfo['P_D_pct']:.2f}%")
    out["reg_shape_n2lo_500"] = reg_n2

    with open("submission/PC-005350/data/nn_extras.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved submission/PC-005350/data/nn_extras.json")


if __name__ == "__main__":
    main()
