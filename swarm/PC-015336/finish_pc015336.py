#!/usr/bin/env python3
"""Complete reproducible runner + C++ cross-check + convergence suite for PC-015336.

Reuses solve_pc015336.py (with Bjorken expansion dilution tau/tau_f in Model II),
produces pc015336_results.json containing every table and figure quantity, and exports
Bjorken-diluted trajectory CSVs for the independent C++ 1+1D conserved stochastic PDE check.
"""
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import ising_eos as ie
import solve_pc015336 as sp


def _parse_cpp_output(text: str) -> dict:
    """Parse stdout of stoch_check.cpp into a structured dictionary."""
    res = {}
    m_hdr = re.search(
        r"N=(\d+)\s+L=([\d.]+)\s+deta=([\d.]+)\s+w_len=([\d.]+)\s+n_ens=(\d+)\s+V_cell=([\d.]+)\s+max_cons=([\deE.+-]+)",
        text,
    )
    m_cum = re.search(r"CUMULANTS:\s+c2=([\deE.+-]+)\s+c3=([\deE.+-]+)\s+c4=([\deE.+-]+)", text)
    m_box = re.search(r"BOX_FACTORS:\s+f2=([\deE.+-]+)\s+f3=([\deE.+-]+)\s+f4=([\deE.+-]+)", text)
    m_mod = re.search(
        r"MODES_C2:\s+m0=([\deE.+-]+)\s+m1=([\deE.+-]+)\s+m2=([\deE.+-]+)\s+m4=([\deE.+-]+)\s+m8=([\deE.+-]+)",
        text,
    )
    if not (m_hdr and m_cum and m_box and m_mod):
        raise RuntimeError(f"Failed to parse stoch_check output:\n{text}")
    res["N"] = int(m_hdr.group(1))
    res["L"] = float(m_hdr.group(2))
    res["deta"] = float(m_hdr.group(3))
    res["n_ens"] = int(m_hdr.group(5))
    res["V_cell"] = float(m_hdr.group(6))
    res["max_cons"] = float(m_hdr.group(7))
    res["m0"] = float(m_mod.group(1))
    res["c2"] = float(m_cum.group(1))
    res["f2"] = float(m_box.group(1))
    res["c2_over_f2"] = res["c2"] / res["f2"]
    res["c3"] = float(m_cum.group(2))
    res["c4"] = float(m_cum.group(3))
    res["modes_C2"] = {
        "m1": float(m_mod.group(2)),
        "m2": float(m_mod.group(3)),
        "m4": float(m_mod.group(4)),
        "m8": float(m_mod.group(5)),
    }
    return res


def main():
    t0 = time.time()
    fhrg = sp.FastHRG()
    mp_11 = ie.MappingParams(mu_c=600.0, T0=158.0, w=1.0, rho=1.0, alpha2_deg=0.0)
    Tc, a1, _ = ie.get_cp_geometry(mp_11)
    hr_cp = fhrg.cumulants(600.0, Tc)
    print(f"CP: mu_c=600.0, Tc={Tc:.4f} MeV, alpha1={np.degrees(a1):.4f} deg")

    out = {
        "cp_geometry": {"mu_c": 600.0, "T_c": Tc, "alpha1_deg": float(np.degrees(a1))},
        "unit_checks": {},
        "scans": {},
    }

    # --- 0. Verify all unit checks cleanly (including Bjorken ideal-gas dilution check) ---
    sg_st = sp.cp_linear_singular_cumulants(500.0, 110.0, mp_11)
    S = np.diag([1e-3, 1.0])
    H2s = S @ sg_st["dH2"] @ S
    H3s = np.einsum("ia,jb,kc,abc->ijk", S, S, S, sg_st["dH3"])
    H4s = np.einsum("ia,jb,kc,ld,abcd->ijkl", S, S, S, S, sg_st["dH4"])
    K2, K3, K4 = sp.compute_K_eff_and_K(H2s, H3s, H4s)
    y_st = sp._pack_sym(H2s, H3s, H4s)
    rhs_iso = sp.rhs_2d_cumulants(y_st, H2s / 0.5, K2, K3, K4)
    hr_st = fhrg.cumulants(500.0, 110.0)
    vm = np.array([1000.0, -(hr_st["eps"] + hr_st["P"]) / hr_st["n"]])
    c_m = H2s @ vm
    vp = np.array([-c_m[1], c_m[0]])
    c_p = H2s @ vp
    Gam_mp = np.outer(c_m, c_m) / (float(vm @ c_m) * 2.0) + np.outer(c_p, c_p) / (float(vp @ c_p) * 0.2)
    rhs_mp = sp.rhs_2d_cumulants(y_st, Gam_mp, K2, K3, K4)
    Tf_chk = ie.T_crossover(500.0, mp_11) - 4.0
    tr_chk = sp.build_trajectory(500.0, Tf_chk, mp_11, fhrg, n_pts=100)
    sg_f_chk = sp.cp_linear_singular_cumulants(500.0, Tf_chk, mp_11)
    me_eq_chk = ie.max_entropy_proton_factorial_cumulants(sg_f_chk["dH2"], sg_f_chk["dH3"], sg_f_chk["dH4"], hr_cp)
    d2_f, d3_f, d4_f, _ = sp.evolve_model_I(tr_chk, mp_11, fhrg, tau_0=1e-4, z_dyn=3.0)
    me_fast = ie.max_entropy_proton_factorial_cumulants(d2_f, d3_f, d4_f, hr_cp)
    d2_z, d3_z, d4_z, _ = sp.evolve_model_I(tr_chk, mp_11, fhrg, tau_0=1e6, z_dyn=3.0)
    me_frz = ie.max_entropy_proton_factorial_cumulants(d2_z, d3_z, d4_z, hr_cp)
    sg_i_chk = sp.cp_linear_singular_cumulants(tr_chk["mu"][0], tr_chk["T"][0], mp_11)
    me_init = ie.max_entropy_proton_factorial_cumulants(sg_i_chk["dH2"], sg_i_chk["dH3"], sg_i_chk["dH4"], hr_cp)
    rhs_g = sp.rhs_2d_cumulants(
        sp._pack_sym(H2s * 0.7, np.zeros((2, 2, 2)), np.zeros((2, 2, 2, 2))),
        H2s / 0.5, K2, np.zeros((2, 2, 2)), np.zeros((2, 2, 2, 2)),
    )
    tr_const = {"tau": np.array([1.0, 5.0]), "T": np.array([110.0, 110.0]), "mu": np.array([500.0, 500.0])}
    m2_st = sp.evolve_model_II_conserved(
        tr_const, mp_11, fhrg, D0_fm=1.0, n_k=11, k_max=10.0, n_steps=40, oz_factor=False, bjorken_dilution=False,
    )
    ig_checks = sp.run_model_II_ideal_gas_checks(fhrg, mp_11, mu_f=475.0, dTf=4.0)
    out["unit_checks"] = {
        "static_fp_iso_rel": float(np.max(np.abs(rhs_iso) / np.maximum(np.abs(y_st), 1.0))),
        "static_fp_hydromp_rel": float(np.max(np.abs(rhs_mp) / np.maximum(np.abs(y_st), 1.0))),
        "fast_limit_tau0_1e-4_w2_rel": float(abs(me_fast["w2p"] - me_eq_chk["w2p"]) / abs(me_eq_chk["w2p"])),
        "fast_limit_tau0_1e-4_w4_rel": float(abs(me_fast["w4p"] - me_eq_chk["w4p"]) / abs(me_eq_chk["w4p"])),
        "frozen_limit_tau0_1e6_w4_rel": float(abs(me_frz["w4p"] - me_init["w4p"]) / abs(me_init["w4p"])),
        "gaussian_limit_max_dH34_rhs": float(np.max(np.abs(rhs_g[3:]))),
        "model_II_static_vol_fp_R234": [m2_st["R2"], m2_st["R3"], m2_st["R4"]],
        "model_II_cons_err_k0": m2_st["cons_err_k0"],
        "model_II_bjorken_ideal_gas": ig_checks,
    }
    print(f"[0] Unit checks done ({time.time()-t0:.1f}s)")
    print(f"    Ideal-gas HRG n_B (mu=475): no_dil={np.round(ig_checks['hrg_nB_no_dilution']['R234'], 4)} -> with_dil={np.round(ig_checks['hrg_nB_with_dilution']['R234'], 5)}")
    print(f"    Exact 1/tau Bjorken FP: R234={ig_checks['exact_1_over_tau']['R234']}, cons={ig_checks['exact_1_over_tau']['cons_err_k0']:.1e}")

    # --- 1. Primary benchmark (w=1, rho=1, dTf=4 MeV) ---
    mus = np.unique(np.concatenate([np.linspace(300.0, 650.0, 36), [475.0, 555.0]]))
    trajs_iso = [sp.build_trajectory(m, ie.T_crossover(m, mp_11) - 4.0, mp_11, fhrg, traj_type="hrg_isentrope", n_pts=60) for m in mus]
    trajs_cmu = [sp.build_trajectory(m, ie.T_crossover(m, mp_11) - 4.0, mp_11, fhrg, traj_type="const_mu", n_pts=60) for m in mus]

    w2_eq, w3_eq, w4_eq, w4_bug = [], [], [], []
    for m in mus:
        Tf = ie.T_crossover(m, mp_11) - 4.0
        sg = sp.cached_sg(m, Tf, mp_11, "cp_lin")
        me = ie.max_entropy_proton_factorial_cumulants(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp)
        w2_eq.append(me["w2p"]); w3_eq.append(me["w3p"]); w4_eq.append(me["w4p"])
        w4_bug.append(sp.max_ent_diag(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp, use_dh3_sub_bug=True)["w4p"])
    feq = sp.extract_features(mus, np.array(w4_eq))
    fbug = sp.extract_features(mus, np.array(w4_bug))
    p = {
        "mu": mus.tolist(),
        "eq_w2": w2_eq, "eq_w3": w3_eq, "eq_w4": w4_eq, "eq_w4_dh3sub": w4_bug,
        "eq_features": feq, "eq_dh3sub_features": fbug,
        "model_Ia_iso": {}, "model_Ia_cmu": {}, "model_Ib_hydro_mp": {}, "model_II_conserved": {},
    }
    print(f"[1] EQ (32c): dip={feq['dip_val']:+.4f}@{feq['dip_mu']:.0f}, pk={feq['peak_val']:+.4f}@{feq['peak_mu']:.0f} ({time.time()-t0:.1f}s)")

    for tau0 in [0.05, 0.2, 0.5, 1.0, 2.0]:
        w2s, w3s, w4s, trm = [], [], [], 0.0
        for m, tr in zip(mus, trajs_iso):
            d2, d3, d4, dg = sp.evolve_model_I(tr, mp_11, fhrg, tau_0=tau0, z_dyn=3.0, mode="isotropic")
            me = ie.max_entropy_proton_factorial_cumulants(d2, d3, d4, hr_cp)
            w2s.append(me["w2p"]); w3s.append(me["w3p"]); w4s.append(me["w4p"])
            trm = max(trm, dg["tau_rel_max"])
        ft = sp.extract_features(mus, np.array(w4s))
        p["model_Ia_iso"][f"tau0_{tau0}"] = {"w2": w2s, "w3": w3s, "w4": w4s, "features": ft, "tau_rel_max": trm}
        print(f"  Ia iso tau0={tau0}: dip={ft['dip_val']:+.4f}@{ft['dip_mu']:.0f}, pk={ft['peak_val']:+.4f}@{ft['peak_mu']:.0f} ({time.time()-t0:.1f}s)")

    for tau0, zd in [(0.2, 3.0), (0.5, 3.0), (1.0, 3.0), (0.5, 2.0)]:
        w2s, w3s, w4s = [], [], []
        for m, tr in zip(mus, trajs_cmu):
            d2, d3, d4, _ = sp.evolve_model_I(tr, mp_11, fhrg, tau_0=tau0, z_dyn=zd, mode="isotropic")
            me = ie.max_entropy_proton_factorial_cumulants(d2, d3, d4, hr_cp)
            w2s.append(me["w2p"]); w3s.append(me["w3p"]); w4s.append(me["w4p"])
        ft = sp.extract_features(mus, np.array(w4s))
        p["model_Ia_cmu"][f"tau0_{tau0}_z{int(zd)}"] = {"w2": w2s, "w3": w3s, "w4": w4s, "features": ft}
        print(f"  Ia cmu tau0={tau0} z={int(zd)}: dip={ft['dip_val']:+.4f}@{ft['dip_mu']:.0f}, pk={ft['peak_val']:+.4f}@{ft['peak_mu']:.0f} ({time.time()-t0:.1f}s)")

    for tau0, tp in [(0.2, 0.2), (0.5, 0.2), (1.0, 0.2), (0.5, 0.5)]:
        w2s, w3s, w4s = [], [], []
        for m, tr in zip(mus, trajs_iso):
            d2, d3, d4, _ = sp.evolve_model_I(tr, mp_11, fhrg, tau_0=tau0, z_dyn=3.0, mode="hydro_mp", tau_p=tp)
            me = ie.max_entropy_proton_factorial_cumulants(d2, d3, d4, hr_cp)
            w2s.append(me["w2p"]); w3s.append(me["w3p"]); w4s.append(me["w4p"])
        ft = sp.extract_features(mus, np.array(w4s))
        p["model_Ib_hydro_mp"][f"tau0_{tau0}_tp{tp}"] = {"w2": w2s, "w3": w3s, "w4": w4s, "features": ft}
        print(f"  Ib m/p tau0={tau0} tp={tp}: dip={ft['dip_val']:+.4f}@{ft['dip_mu']:.0f}, pk={ft['peak_val']:+.4f}@{ft['peak_mu']:.0f} ({time.time()-t0:.1f}s)")

    # Model II with Bjorken expansion dilution (default bjorken_dilution=True)
    # Note: for D0=4.0 fm, use finer dk=1.0 (n_k=25, k_max=12 for mu<550; n_k=25, k_max=16 for mu>=550)
    # to resolve the narrower k=0 conservation notch accurately (<0.5% error).
    for label, D0, deta, mtype, tlist, dil_flag in [
        ("H_D0.5_de1", 0.5, 1.0, "model_H", trajs_iso, True),
        ("H_D1.0_de1", 1.0, 1.0, "model_H", trajs_iso, True),
        ("H_D2.0_de1", 2.0, 1.0, "model_H", trajs_iso, True),
        ("H_D4.0_de1", 4.0, 1.0, "model_H", trajs_iso, True),
        ("H_D1.0_de0.5", 1.0, 0.5, "model_H", trajs_iso, True),
        ("H_D1.0_de2.0", 1.0, 2.0, "model_H", trajs_iso, True),
        ("A_D1.0_de1", 1.0, 1.0, "model_A", trajs_iso, True),
        ("A_D1.0_de1_pervol", 1.0, 1.0, "model_A", trajs_iso, False),
        ("H_cmu_D1.0_de1", 1.0, 1.0, "model_H", trajs_cmu, True),
        ("H_cmu_D2.0_de1", 2.0, 1.0, "model_H", trajs_cmu, True),
    ]:
        w2s, w3s, w4s, R2s, R3s, R4s = [], [], [], [], [], []
        for m, tr in zip(mus, tlist):
            if D0 >= 4.0:
                nk_m, km_m, nst_m = (25, 16.0, 180) if m >= 550.0 else (25, 12.0, 60)
            else:
                nk_m, km_m, nst_m = (17, 16.0, 180) if m >= 550.0 else (13, 12.0, 45)
            r2 = sp.evolve_model_II_conserved(
                tr, mp_11, fhrg, D0_fm=D0, deta=deta, n_k=nk_m, k_max=km_m, n_steps=nst_m,
                oz_factor=False, mode_type=mtype, bjorken_dilution=dil_flag,
            )
            me = ie.max_entropy_proton_factorial_cumulants(r2["dH2"], r2["dH3"], r2["dH4"], hr_cp)
            w2s.append(me["w2p"]); w3s.append(me["w3p"]); w4s.append(me["w4p"])
            R2s.append(r2["R2"]); R3s.append(r2["R3"]); R4s.append(r2["R4"])
        w4_arr = np.array(w4s)
        ft = sp.extract_features(mus, w4_arr)
        pre = mus <= 555.0
        gmin_i = int(np.argmin(w4_arr))
        p["model_II_conserved"][label] = {
            "w2": w2s, "w3": w3s, "w4": w4s, "R2": R2s, "R3": R3s, "R4": R4s, "features": ft,
            "pre_555_min": {
                "val": float(w4_arr[pre].min()),
                "mu": float(mus[pre][w4_arr[pre].argmin()]),
                "has_neg": bool(w4_arr[pre].min() < 0),
            },
            "global_min": {
                "val": float(w4_arr[gmin_i]),
                "mu": float(mus[gmin_i]),
                "has_neg": bool(w4_arr[gmin_i] < 0),
            },
        }
        print(
            f"  II {label:17s}: pre555={w4_arr[pre].min():+.4f}@{mus[pre][w4_arr[pre].argmin()]:.0f}, "
            f"gmin={w4_arr[gmin_i]:+.4f}@{mus[gmin_i]:.0f}, pk={ft['peak_val']:+.4f}@{ft['peak_mu']:.0f} ({time.time()-t0:.1f}s)"
        )

    # Term-by-term Eq. (32c) decomposition + dH3-substituted Model II check
    decomp = {}
    for mu_pt in [475.0, 555.0]:
        Tf = ie.T_crossover(mu_pt, mp_11) - 4.0
        tr = sp.build_trajectory(mu_pt, Tf, mp_11, fhrg, n_pts=100)
        sg = sp.cached_sg(mu_pt, Tf, mp_11, "cp_lin")
        eq_dec = sp.decomp_eq32c(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp)
        r_h = sp.evolve_model_II_conserved(
            tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=17, k_max=16.0, n_steps=180 if mu_pt >= 550 else 100,
            oz_factor=False, mode_type="model_H", bjorken_dilution=True,
        )
        r_a = sp.evolve_model_II_conserved(
            tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=17, k_max=16.0, n_steps=180 if mu_pt >= 550 else 100,
            oz_factor=False, mode_type="model_A", bjorken_dilution=True,
        )
        h_dec = sp.decomp_eq32c(r_h["dH2"], r_h["dH3"], r_h["dH4"], hr_cp)
        h_dec["R234"] = [r_h["R2"], r_h["R3"], r_h["R4"]]
        a_dec = sp.decomp_eq32c(r_a["dH2"], r_a["dH3"], r_a["dH4"], hr_cp)
        a_dec["R234"] = [r_a["R2"], r_a["R3"], r_a["R4"]]
        decomp[f"w1_rho1_mu{int(mu_pt)}"] = {"EQ": eq_dec, "II_H": h_dec, "II_A": a_dec}
        if mu_pt == 475.0:
            eq_dh3 = sp.max_ent_diag(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp, use_dh3_sub_bug=True)["w4p"]
            h_dh3 = sp.max_ent_diag(r_h["dH2"], r_h["dH3"], r_h["dH4"], hr_cp, use_dh3_sub_bug=True)["w4p"]
            decomp["dh3sub_mu475"] = {"EQ": eq_dh3, "II_H": h_dh3, "ratio": eq_dh3 / h_dh3 if h_dh3 != 0 else None}
            print(f"  dH3-sub diag at mu=475: EQ={eq_dh3:+.4f}, II_H={h_dh3:+.4f}")

    mp_105 = ie.MappingParams(mu_c=600.0, T0=158.0, w=1.0, rho=0.5, alpha2_deg=0.0)
    for mu_pt in [500.0, 530.0]:
        Tf = ie.T_crossover(mu_pt, mp_105) - 4.0
        tr = sp.build_trajectory(mu_pt, Tf, mp_105, fhrg, n_pts=100)
        sg = sp.cached_sg(mu_pt, Tf, mp_105, "cp_lin")
        eq_dec = sp.decomp_eq32c(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp)
        r_h = sp.evolve_model_II_conserved(
            tr, mp_105, fhrg, D0_fm=1.0, deta=1.0, n_k=17, k_max=16.0, n_steps=100,
            oz_factor=False, mode_type="model_H", bjorken_dilution=True,
        )
        h_dec = sp.decomp_eq32c(r_h["dH2"], r_h["dH3"], r_h["dH4"], hr_cp)
        h_dec["R234"] = [r_h["R2"], r_h["R3"], r_h["R4"]]
        decomp[f"w1_rho0.5_mu{int(mu_pt)}"] = {"EQ": eq_dec, "II_H": h_dec}
    out["eq32c_decomposition"] = decomp
    out["scans"]["w1_rho1_dTf4"] = p

    # --- 2. Mapping & freeze-out sensitivity (36 pts, refined (17,16,180) for mu>=550) ---
    print(f"\n[2] Mapping sensitivity ({time.time()-t0:.1f}s)")
    mus_t = np.linspace(300.0, 650.0, 36)
    for tag, w, rho, dTf in [
        ("w1_rho0.5_dTf4", 1.0, 0.5, 4.0),
        ("w5_rho0.5_dTf4", 5.0, 0.5, 4.0),
        ("w5_rho1_dTf4", 5.0, 1.0, 4.0),
        ("w20_rho0.5_dTf4", 20.0, 0.5, 4.0),
        ("w20_rho2_dTf4", 20.0, 2.0, 4.0),
        ("w1_rho1_dTf6", 1.0, 1.0, 6.0),
    ]:
        mp_t = ie.MappingParams(mu_c=600.0, T0=158.0, w=w, rho=rho, alpha2_deg=0.0)
        ttype = "full_isentrope" if (w == 20.0 and rho == 0.5) else "hrg_isentrope"
        trajs_t = [sp.build_trajectory(m, ie.T_crossover(m, mp_t) - dTf, mp_t, fhrg, traj_type=ttype, n_pts=60) for m in mus_t]
        eq4, eq4_b, ia4, ib4, ii4 = [], [], [], [], []
        for m, tr in zip(mus_t, trajs_t):
            Tf = ie.T_crossover(m, mp_t) - dTf
            sg = sp.cached_sg(m, Tf, mp_t, "cp_lin")
            eq4.append(ie.max_entropy_proton_factorial_cumulants(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp)["w4p"])
            eq4_b.append(sp.max_ent_diag(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp, use_dh3_sub_bug=True)["w4p"])
            d2a, d3a, d4a, _ = sp.evolve_model_I(tr, mp_t, fhrg, tau_0=0.5, z_dyn=3.0, mode="isotropic")
            ia4.append(ie.max_entropy_proton_factorial_cumulants(d2a, d3a, d4a, hr_cp)["w4p"])
            d2b, d3b, d4b, _ = sp.evolve_model_I(tr, mp_t, fhrg, tau_0=0.5, z_dyn=3.0, mode="hydro_mp", tau_p=0.2)
            ib4.append(ie.max_entropy_proton_factorial_cumulants(d2b, d3b, d4b, hr_cp)["w4p"])
            nk_m, km_m, nst_m = (17, 16.0, 180) if m >= 550.0 else (13, 12.0, 50)
            r2 = sp.evolve_model_II_conserved(
                tr, mp_t, fhrg, D0_fm=1.0, deta=1.0, n_k=nk_m, k_max=km_m, n_steps=nst_m,
                oz_factor=False, bjorken_dilution=True,
            )
            ii4.append(ie.max_entropy_proton_factorial_cumulants(r2["dH2"], r2["dH3"], r2["dH4"], hr_cp)["w4p"])
        fe, fa, fb, fi = [sp.extract_features(mus_t, np.array(x)) for x in (eq4, ia4, ib4, ii4)]
        ii_arr = np.array(ii4)
        gmin_i = int(np.argmin(ii_arr))
        out["scans"][tag] = {
            "mu": mus_t.tolist(), "traj_type": ttype,
            "eq_w4": eq4, "eq_w4_dh3sub": eq4_b, "Ia_w4": ia4, "Ib_w4": ib4, "II_w4": ii4,
            "eq_feat": fe, "Ia_feat": fa, "Ib_feat": fb, "II_feat": fi,
            "II_global_min": {"val": float(ii_arr[gmin_i]), "mu": float(mus_t[gmin_i])},
        }
        print(
            f"  {tag:16s} ({ttype[:4]}): EQ=[{fe['dip_val']:+.3f}@{fe['dip_mu']:.0f},{fe['peak_val']:+.3f}@{fe['peak_mu']:.0f}] "
            f"| Ia=[{fa['dip_val']:+.3f}@{fa['dip_mu']:.0f},{fa['peak_val']:+.3f}@{fa['peak_mu']:.0f}] "
            f"| Ib=[{fb['dip_val']:+.3f}@{fb['dip_mu']:.0f},{fb['peak_val']:+.3f}@{fb['peak_mu']:.0f}] "
            f"| II=[{fi['dip_val']:+.3f}@{fi['dip_mu']:.0f},{fi['peak_val']:+.3f}@{fi['peak_mu']:.0f}] "
            f"(gmin={ii_arr[gmin_i]:+.3f}@{mus_t[gmin_i]:.0f}) ({time.time()-t0:.1f}s)"
        )

    # --- 3. Local HRG + full quadratic map derivatives (mu <= 600) + OZ check ---
    print(f"\n[3] Local HRG + OZ check ({time.time()-t0:.1f}s)")
    mus_loc = np.linspace(300.0, 600.0, 31)
    eq4_l, ia4_l = [], []
    for m in mus_loc:
        Tf = ie.T_crossover(m, mp_11) - 4.0
        hr_l = fhrg.cumulants(m, Tf)
        sg_l = ie.singular_cumulants(m, Tf, mp_11, use_beta_c=False, linear_map_derivatives=False)
        eq4_l.append(ie.max_entropy_proton_factorial_cumulants(sg_l["dH2"], sg_l["dH3"], sg_l["dH4"], hr_l)["w4p"])
        tr = sp.build_trajectory(m, Tf, mp_11, fhrg, n_pts=60)
        d2a, d3a, d4a, _ = sp.evolve_model_I(tr, mp_11, fhrg, tau_0=0.5, z_dyn=3.0, mode="isotropic", sing_mode="local", evolve_total=True)
        ia4_l.append(ie.max_entropy_proton_factorial_cumulants(d2a, d3a, d4a, hr_l)["w4p"])
    fl_e = sp.extract_features(mus_loc, np.array(eq4_l))
    fl_a = sp.extract_features(mus_loc, np.array(ia4_l))
    out["local_hrg_w1_rho1_dTf4"] = {"mu": mus_loc.tolist(), "eq_w4": eq4_l, "Ia_w4": ia4_l, "eq_feat": fl_e, "Ia_feat": fl_a}
    print(f"  LOCAL w1_r1 (mu<=600): EQ=[{fl_e['dip_val']:+.3f}@{fl_e['dip_mu']:.0f},{fl_e['peak_val']:+.3f}@{fl_e['peak_mu']:.0f}] | Ia=[{fl_a['dip_val']:+.3f}@{fl_a['dip_mu']:.0f},{fl_a['peak_val']:+.3f}@{fl_a['peak_mu']:.0f}]")

    w4_oz = []
    for m in mus_loc:
        Tf = ie.T_crossover(m, mp_11) - 4.0
        tr = sp.build_trajectory(m, Tf, mp_11, fhrg, n_pts=60)
        nk_m, km_m, nst_m = (17, 16.0, 180) if m >= 550.0 else (13, 12.0, 50)
        r2 = sp.evolve_model_II_conserved(
            tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=nk_m, k_max=km_m, n_steps=nst_m,
            oz_factor=True, bjorken_dilution=True,
        )
        w4_oz.append(ie.max_entropy_proton_factorial_cumulants(r2["dH2"], r2["dH3"], r2["dH4"], hr_cp)["w4p"])
    foz = sp.extract_features(mus_loc, np.array(w4_oz))
    out["model_II_oz_check"] = {"mu": mus_loc.tolist(), "w4": w4_oz, "features": foz}
    print(f"  II OZ check (mu<=600): dip={foz['dip_val']:+.4f}@{foz['dip_mu']:.0f} (neg={foz['has_neg_dip']}), pk={foz['peak_val']:+.4f}@{foz['peak_mu']:.0f}")

    # --- 4. Exact 1D nonlinear Fokker-Planck PDE vs tree-level ODEs + limit checks ---
    print(f"\n[4] Exact 1D Fokker-Planck PDE vs tree ODEs ({time.time()-t0:.1f}s)")
    fp_checks = []
    for mu_pt in [475.0, 555.0]:
        tr_pt = sp.build_trajectory(mu_pt, ie.T_crossover(mu_pt, mp_11) - 4.0, mp_11, fhrg, n_pts=100)
        for V_r in [5.0, 20.0, 80.0, 400.0, 2000.0]:
            ng = 241 if V_r <= 80.0 else 481
            nst = 250 if V_r <= 80.0 else 400
            fpc = sp.run_exact_1d_fp_check(tr_pt, mp_11, tau_0=0.5, z_dyn=3.0, V_corr_ratio=V_r, n_grid=ng, n_steps=nst)
            fpc["mu_f"] = mu_pt
            fpc["n_grid"] = ng
            fpc["n_steps"] = nst
            fp_checks.append(fpc)
    out["fp_1d_checks"] = fp_checks

    tr_555_fp = sp.build_trajectory(555.0, ie.T_crossover(555.0, mp_11) - 4.0, mp_11, fhrg, n_pts=100)
    fp_fast = sp.run_exact_1d_fp_check(tr_555_fp, mp_11, tau_0=1e-3, z_dyn=3.0, V_corr_ratio=20.0, n_grid=241, n_steps=400)
    fp_frz = sp.run_exact_1d_fp_check(tr_555_fp, mp_11, tau_0=1e4, z_dyn=3.0, V_corr_ratio=20.0, n_grid=241, n_steps=250)
    out["fp_1d_limits"] = {
        "fast_tau0_1e-3_mu555_V20": {
            "db_J": fp_fast["db_J"], "edge_mass": fp_fast["edge_mass"],
            "c2_ratio": fp_fast["fp_ratio"][0], "M_fp": fp_fast["M_fp"], "M_eq": fp_fast["M_eq"],
        },
        "frozen_tau0_1e4_mu555_V20": {
            "db_J": fp_frz["db_J"], "edge_mass": fp_frz["edge_mass"],
            "c2_fp": fp_frz["fp_noneq"][0], "M_fp": fp_frz["M_fp"],
        },
    }

    # --- 5. Convergence Tables (ONE size beyond relied-upon + dk continuum bracket!) ---
    print(f"\n[5] Convergence tables ({time.time()-t0:.1f}s)")
    tr_dip = sp.build_trajectory(475.0, ie.T_crossover(475.0, mp_11) - 4.0, mp_11, fhrg, n_pts=160)
    tr_pk = sp.build_trajectory(555.0, ie.T_crossover(555.0, mp_11) - 4.0, mp_11, fhrg, n_pts=160)

    conv_I = []
    for n_pts in [40, 80, 160, 320]:
        trd = sp.build_trajectory(475.0, ie.T_crossover(475.0, mp_11) - 4.0, mp_11, fhrg, n_pts=n_pts)
        trp = sp.build_trajectory(555.0, ie.T_crossover(555.0, mp_11) - 4.0, mp_11, fhrg, n_pts=n_pts)
        d2, d3, d4, _ = sp.evolve_model_I(trd, mp_11, fhrg, tau_0=0.5, mode="isotropic")
        p2, p3, p4, _ = sp.evolve_model_I(trp, mp_11, fhrg, tau_0=0.5, mode="isotropic")
        wd = ie.max_entropy_proton_factorial_cumulants(d2, d3, d4, hr_cp)["w4p"]
        wp = ie.max_entropy_proton_factorial_cumulants(p2, p3, p4, hr_cp)["w4p"]
        b2, b3, b4, _ = sp.evolve_model_I(trd, mp_11, fhrg, tau_0=0.5, mode="hydro_mp", tau_p=0.2)
        q2, q3, q4, _ = sp.evolve_model_I(trp, mp_11, fhrg, tau_0=0.5, mode="hydro_mp", tau_p=0.2)
        wdb = ie.max_entropy_proton_factorial_cumulants(b2, b3, b4, hr_cp)["w4p"]
        wpb = ie.max_entropy_proton_factorial_cumulants(q2, q3, q4, hr_cp)["w4p"]
        conv_I.append({"n_pts": n_pts, "Ia_475": wd, "Ia_555": wp, "Ib_475": wdb, "Ib_555": wpb})

    conv_II = []
    for n_k, k_max, n_st in [(9, 9.0, 40), (13, 12.0, 60), (17, 16.0, 100), (21, 20.0, 150), (33, 16.0, 120)]:
        rd = sp.evolve_model_II_conserved(tr_dip, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=n_k, k_max=k_max, n_steps=n_st, oz_factor=False)
        rp = sp.evolve_model_II_conserved(tr_pk, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=n_k, k_max=k_max, n_steps=n_st, oz_factor=False)
        wd = ie.max_entropy_proton_factorial_cumulants(rd["dH2"], rd["dH3"], rd["dH4"], hr_cp)["w4p"]
        wp = ie.max_entropy_proton_factorial_cumulants(rp["dH2"], rp["dH3"], rp["dH4"], hr_cp)["w4p"]
        conv_II.append({
            "n_k": n_k, "k_max": k_max, "dk": 2.0 * k_max / (n_k - 1), "n_steps": n_st,
            "w4_475": wd, "w4_555": wp, "R2_555": rp["R2"], "cons_err": rp["cons_err_k0"],
        })
        print(f"  Model II ({n_k:2d},{k_max:4.1f},{n_st:3d}): w4(475)={wd:+.6f}, w4(555)={wp:+.6f}, R2={rp['R2']:.5f}, k0err={rp['cons_err_k0']:.1e}")

    # dk odd/even continuum bracket across D0 = 0.5, 1, 2, 4 fm at mu=475
    conv_dk = []
    for D0 in [0.5, 1.0, 2.0, 4.0]:
        row = {"D0": D0, "grids": []}
        for nk, km in [(13, 12.0), (14, 12.0), (25, 12.0), (26, 12.0), (37, 12.0)]:
            r = sp.evolve_model_II_conserved(tr_dip, mp_11, fhrg, D0_fm=D0, deta=1.0, n_k=nk, k_max=km, n_steps=60, oz_factor=False)
            w4v = ie.max_entropy_proton_factorial_cumulants(r["dH2"], r["dH3"], r["dH4"], hr_cp)["w4p"]
            row["grids"].append({"n_k": nk, "dk": 2.0 * km / (nk - 1), "w4_475": w4v, "R234": [r["R2"], r["R3"], r["R4"]]})
        conv_dk.append(row)

    # Stiff near-CEP convergence at mu=590, 620 (D0=1, 2 fm)
    conv_stiff = []
    for D0 in [1.0, 2.0]:
        for mu_pt in [590.0, 620.0]:
            tr_s = sp.build_trajectory(mu_pt, ie.T_crossover(mu_pt, mp_11) - 4.0, mp_11, fhrg, n_pts=100)
            r17 = sp.evolve_model_II_conserved(tr_s, mp_11, fhrg, D0_fm=D0, deta=1.0, n_k=17, k_max=16.0, n_steps=180, oz_factor=False)
            r21 = sp.evolve_model_II_conserved(tr_s, mp_11, fhrg, D0_fm=D0, deta=1.0, n_k=21, k_max=20.0, n_steps=240, oz_factor=False)
            w17 = ie.max_entropy_proton_factorial_cumulants(r17["dH2"], r17["dH3"], r17["dH4"], hr_cp)["w4p"]
            w21 = ie.max_entropy_proton_factorial_cumulants(r21["dH2"], r21["dH3"], r21["dH4"], hr_cp)["w4p"]
            conv_stiff.append({"D0": D0, "mu": mu_pt, "17_180": w17, "21_240": w21})
            print(f"  Stiff CEP D0={D0}, mu={mu_pt:.0f}: (17,16,180)={w17:+.4f}, (21,20,240)={w21:+.4f}")

    # w=20, rho=2, mu=600 convergence
    mp_202 = ie.MappingParams(mu_c=600.0, T0=158.0, w=20.0, rho=2.0, alpha2_deg=0.0)
    tr_202 = sp.build_trajectory(600.0, ie.T_crossover(600.0, mp_202) - 4.0, mp_202, fhrg, n_pts=100)
    conv_202 = []
    for nk, km, nst in [(13, 12.0, 50), (17, 16.0, 180), (21, 20.0, 180)]:
        r = sp.evolve_model_II_conserved(tr_202, mp_202, fhrg, D0_fm=1.0, deta=1.0, n_k=nk, k_max=km, n_steps=nst, oz_factor=False)
        w4v = ie.max_entropy_proton_factorial_cumulants(r["dH2"], r["dH3"], r["dH4"], hr_cp)["w4p"]
        conv_202.append({"n_k": nk, "k_max": km, "n_steps": nst, "w4": w4v, "R4": r["R4"]})
        print(f"  w20_rho2 mu=600 ({nk},{km:.0f},{nst}): w4={w4v:+.4f}, R4={r['R4']:+.4f}")

    conv_FP = []
    for ng, nst in [(161, 150), (241, 250), (361, 400), (481, 600)]:
        fpc = sp.run_exact_1d_fp_check(tr_pk, mp_11, tau_0=0.5, z_dyn=3.0, V_corr_ratio=20.0, n_grid=ng, n_steps=nst)
        conv_FP.append({
            "n_grid": ng, "n_steps": nst, "db_J": fpc["db_J"], "edge_mass": fpc["edge_mass"],
            "fp_ratio": fpc["fp_ratio"], "M_fp": fpc["M_fp"], "M_eq": fpc["M_eq"],
        })

    out["convergence"] = {
        "model_I": conv_I,
        "model_II": conv_II,
        "model_II_dk_bracket": conv_dk,
        "model_II_stiff_590_620": conv_stiff,
        "w20_rho2_mu600": conv_202,
        "fp_1d": conv_FP,
    }

    # --- 6. Export Bjorken-diluted trajectories at mu=475 and 555 + run C++ stoch_check ---
    print(f"\n[6] Export diluted trajectories & run C++ stoch_check ({time.time()-t0:.1f}s)")
    cpp_results = {}
    with tempfile.TemporaryDirectory() as tmpd:
        exe = os.path.join(tmpd, "stoch_check")
        subprocess.run(["g++", "-O3", "-std=c++17", os.path.join(HERE, "stoch_check.cpp"), "-o", exe], check=True)
        for mu_pt, fn in [(475.0, "traj_475.csv"), (555.0, "traj_555.csv")]:
            Tf = ie.T_crossover(mu_pt, mp_11) - 4.0
            tr = sp.build_trajectory(mu_pt, Tf, mp_11, fhrg, n_pts=101)
            tau_f = float(tr["tau"][-1])
            sg_f = sp.cached_sg(mu_pt, Tf, mp_11, "cp_lin")
            evals, evecs = np.linalg.eigh(S @ sg_f["dH2"] @ S)
            u_crit = evecs[:, -1]
            sc = math.sqrt(evals[-1])
            rows, tau_a, xi_a, c2_a = [], [], [], []
            for tau, T, m in zip(tr["tau"], tr["T"], tr["mu"]):
                sg = sp.cached_sg(m, T, mp_11, "cp_lin")
                dil = float(tau) / tau_f
                c2 = dil * float(u_crit @ (S @ sg["dH2"] @ S) @ u_crit) / (sc ** 2)
                c3 = dil * float(np.einsum("abc,a,b,c->", np.einsum("ia,jb,kc,abc->ijk", S, S, S, sg["dH3"]), u_crit, u_crit, u_crit)) / (sc ** 3)
                c4 = dil * float(np.einsum("abcd,a,b,c,d->", np.einsum("ia,jb,kc,ld,abcd->ijkl", S, S, S, S, sg["dH4"]), u_crit, u_crit, u_crit, u_crit)) / (sc ** 4)
                K2 = 1.0 / c2
                K3 = -c3 / (c2 ** 3)
                K4 = -c4 / (c2 ** 4) + 3.0 * (c3 ** 2) / (c2 ** 5)
                xi_c = 0.5 * math.sqrt(sg["xi_sq_norm"])
                xi = math.sqrt(xi_c ** 2 + 0.25)
                rows.append(f"{tau:.6f},{xi:.6f},{K2:.8f},{K3:.8f},{K4:.8f}\n")
                tau_a.append(float(tau)); xi_a.append(xi); c2_a.append(c2)
            csv_path = os.path.join(HERE, fn)
            with open(csv_path, "w") as f:
                f.writelines(rows)
            txt = subprocess.check_output([exe, "traj", "20.0", "50000", "32", csv_path], text=True)
            parsed = _parse_cpp_output(txt)

            # Exact discrete-box pure_diff (N=32, L=8, nw=4, psi(0)=0) and continuum pure_diff (eq-IC)
            N_box, L_box, deta_box = 32, 8.0, 1.0
            d_eta = L_box / N_box
            nw = int(round(deta_box / d_eta))
            w_len = nw * d_eta
            f2 = 1.0 - w_len / L_box
            ms = np.arange(1, N_box)
            k_eff_sq = (2.0 / (d_eta ** 2)) * (1.0 - np.cos(2.0 * np.pi * ms / N_box))
            C2_disc = np.zeros(N_box - 1)
            kf = np.linspace(0.0, 200.0, 4001)
            C2_cont = np.full_like(kf, c2_a[0])
            for it in range(len(tau_a) - 1):
                dt = tau_a[it + 1] - tau_a[it]
                tm = 0.5 * (tau_a[it] + tau_a[it + 1])
                xim = 0.5 * (xi_a[it] + xi_a[it + 1])
                c2m = 0.5 * (c2_a[it] + c2_a[it + 1])
                D_eta = (1.0 * 0.5 / xim) / (tm * tm)
                g2_d = 2.0 * D_eta * k_eff_sq
                C2_disc = np.exp(-g2_d * dt) * C2_disc + (-np.expm1(-g2_d * dt)) * c2m
                g2_c = 2.0 * D_eta * (kf ** 2)
                C2_cont = np.exp(-g2_c * dt) * C2_cont + (-np.expm1(-g2_c * dt)) * c2m
            W_disc_sq = (np.sin(np.pi * ms * nw / N_box) / (nw * np.sin(np.pi * ms / N_box))) ** 2
            c2_disc_over_f2 = float((w_len / L_box) * np.sum(W_disc_sq * C2_disc) / f2)
            Wf = sp._sinc_window(kf, deta_box)
            w_k = np.ones_like(kf); w_k[0] = 0.5; w_k[-1] = 0.5
            R2_cont = float(np.sum(w_k * (Wf ** 2) * C2_cont) / np.sum(w_k * (Wf ** 2)))
            r2_m2 = sp.evolve_model_II_conserved(
                tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=17, k_max=16.0, n_steps=100, oz_factor=False,
            )
            parsed["model_II_R2"] = float(r2_m2["R2"])
            parsed["pure_diff_discrete_box_0IC"] = c2_disc_over_f2
            parsed["pure_diff_cont_eqIC"] = R2_cont
            parsed["exact_disc_modes_C2"] = {
                "m1": float(C2_disc[0]), "m2": float(C2_disc[1]),
                "m4": float(C2_disc[3]), "m8": float(C2_disc[7]),
            }
            cpp_results[f"mu_{int(mu_pt)}"] = parsed
            print(
                f"  C++ mu={mu_pt:.0f}: c2/f2={parsed['c2_over_f2']:.5f} vs exact_disc={c2_disc_over_f2:.5f} "
                f"(rel={abs(parsed['c2_over_f2']-c2_disc_over_f2)/c2_disc_over_f2:.2%}), cont={R2_cont:.5f}, "
                f"ModelII_R2={r2_m2['R2']:.5f}, cons={parsed['max_cons']:.2e}"
            )
    out["cpp_stoch_crosscheck"] = cpp_results
    out["extended_diagnostics"] = run_extended_diagnostics(fhrg, mp_11, hr_cp, t0)

    out_path = os.path.join(HERE, "pc015336_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE! Saved {out_path} in {time.time()-t0:.1f}s")


def run_extended_diagnostics(fhrg: sp.FastHRG, mp_11: ie.MappingParams, hr_cp: dict, t0: float) -> dict:
    """Section 5.4 & 5.2 extended diagnostics:
      1. Projection sensitivity & exact 2D coupled conserved 1+1D Bjorken Model H
         (u_crit/v_dual vs pure Ising h_proj vs exact 2D coupled sing & tot_loc),
         plus rescale_e coordinate-invariance check and crit^3*perp^1 leakage decomposition.
      2. Independent 3-axis Model II error separation (n_pts, n_steps, k_max).
      3. Independent C++ stoch_check.cpp ideal-gas Bjorken dilution check.
    """
    print(f"\n[7] Extended projection, 2D conserved Model H & error-separation checks ({time.time()-t0:.1f}s)")
    ext = {}
    Tc, a1, _ = ie.get_cp_geometry(mp_11)
    P_p, n_p = hr_cp["P_p"], hr_cp["n_p"]
    S = np.diag([1e-3, 1.0]); Sinv = np.diag([1e3, 1.0])

    # 7a. Basis leakage decomposition at mu=555 MeV
    Tf555 = ie.T_crossover(555.0, mp_11) - 4.0
    sg555 = sp.cp_linear_singular_cumulants(555.0, Tf555, mp_11)
    evals, evecs = np.linalg.eigh(S @ sg555["dH2"] @ S)
    u_crit, u_perp = evecs[:, -1], evecs[:, 0]
    v_dual, v_perp = Sinv @ u_crit, Sinv @ u_perp
    sin12 = math.sin(a1)
    dh_dT = -math.cos(a1) / (Tc * mp_11.w * sin12)
    dh_dmu = -math.sin(a1) / (Tc * mp_11.w * sin12)
    h_vec = np.array([Tc * Tc * dh_dT + mp_11.mu_c * Tc * dh_dmu, Tc * dh_dmu])
    r_vec = np.array([Tc * Tc * (1.0 / (Tc * mp_11.rho * mp_11.w * sin12)), 0.0])
    ang_deg = math.degrees(math.acos(min(1.0, abs(float(u_crit @ ((S @ h_vec) / np.linalg.norm(S @ h_vec)))))))
    G_rh, _, _ = ie.ising_G_jet_rh(sg555["r"], sg555["h"])
    rh_contribs = [
        float(math.comb(4, m) * (-(Tc ** 3) * G_rh.deriv(m, 4 - m)) * ((float(r_vec @ P_p)) ** m) * ((float(h_vec @ P_p)) ** (4 - m)) / n_p)
        for m in range(5)
    ]
    h4s555 = np.einsum("ia,jb,kc,ld,abcd->ijkl", S, S, S, S, sg555["dH4"])
    vp_contribs = [
        float(math.comb(4, m) * float(np.einsum("abcd,a,b,c,d->", h4s555, *([u_crit] * (4 - m) + [u_perp] * m)))
              * ((float(v_dual @ P_p)) ** (4 - m)) * ((float(v_perp @ P_p)) ** m) / n_p)
        for m in range(5)
    ]
    ext["leakage_mu555"] = {
        "angle_ucrit_h_deg": ang_deg,
        "vperp_over_vdual_Pp": abs(float(v_perp @ P_p) / float(v_dual @ P_p)),
        "rh_m0_to_m4": rh_contribs,
        "vdual_perp_m0_to_m4": vp_contribs,
    }
    print(f"  mu=555 leakage: angle={ang_deg:.2f} deg, pure h^4={rh_contribs[0]:+.4f}, crit^4={vp_contribs[0]:+.4f}, crit^3*perp^1={vp_contribs[1]:+.4f}")

    # 7b. Exact 2D coupled unit checks (static FP + rescale_e invariance)
    tr_st = {"tau": np.array([1.0, 5.0]), "T": np.array([110.0, 110.0]), "mu": np.array([500.0, 500.0])}
    r_st2d = sp.evolve_model_II_2d_exact(tr_st, mp_11, fhrg, n_k=9, k_max=9.0, n_steps=20, bjorken_dilution=False)
    sg_st = sp.cp_linear_singular_cumulants(500.0, 110.0, mp_11)
    tr475 = sp.build_trajectory(475.0, ie.T_crossover(475.0, mp_11) - 4.0, mp_11, fhrg, n_pts=60)
    rs_vals = []
    for rv in (500.0, 1000.0, 2000.0):
        r_rv = sp.evolve_model_II_2d_exact(tr475, mp_11, fhrg, n_k=13, k_max=12.0, n_steps=45, rescale_e=rv)
        rs_vals.append(ie.max_entropy_proton_factorial_cumulants(r_rv["dH2"], r_rv["dH3"], r_rv["dH4"], hr_cp)["w4p"])
    ext["model_II_2d_unit_checks"] = {
        "static_fp_rel_H234": [
            float(np.max(np.abs(r_st2d["dH2"] - sg_st["dH2"])) / np.max(np.abs(sg_st["dH2"]))),
            float(np.max(np.abs(r_st2d["dH3"] - sg_st["dH3"])) / np.max(np.abs(sg_st["dH3"]))),
            float(np.max(np.abs(r_st2d["dH4"] - sg_st["dH4"])) / np.max(np.abs(sg_st["dH4"]))),
        ],
        "cons_err_k0": r_st2d["cons_err_k0"],
        "rescale_e_500_1000_2000_w4_475": rs_vals,
        "rescale_e_max_diff": float(max(rs_vals) - min(rs_vals)),
    }
    print(f"  2D checks: static_fp={ext['model_II_2d_unit_checks']['static_fp_rel_H234']}, rescale_e diff={ext['model_II_2d_unit_checks']['rescale_e_max_diff']:.2e}")

    # 7c. Benchmark comparison: EQ vs v_dual vs h_proj vs 2D_sing vs 2D_tot_loc (D0=1, deta=1)
    mus_cmp = [300.0, 380.0, 440.0, 475.0, 500.0, 530.0, 550.0, 555.0, 570.0, 590.0, 610.0, 620.0, 640.0]
    cmp_rows = []
    for m in mus_cmp:
        Tf = ie.T_crossover(m, mp_11) - 4.0
        tr = sp.build_trajectory(m, Tf, mp_11, fhrg, n_pts=60)
        sg = sp.cached_sg(m, Tf, mp_11, "cp_lin")
        w_eq = ie.max_entropy_proton_factorial_cumulants(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp)["w4p"]
        nk, km, nst = (15, 14.0, 120) if m >= 550.0 else (13, 12.0, 45)
        r_vd = sp.evolve_model_II_conserved(tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=nk, k_max=km, n_steps=nst, oz_factor=False)
        r_hp = sp.evolve_model_II_h_proj(tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=nk, k_max=km, n_steps=nst)
        r_2s = sp.evolve_model_II_2d_exact(tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=nk, k_max=km, n_steps=nst, variant="sing")
        r_2t = sp.evolve_model_II_2d_exact(tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=nk, k_max=km, n_steps=nst, variant="tot_loc")
        row = {
            "mu": m,
            "eq": w_eq,
            "v_dual": ie.max_entropy_proton_factorial_cumulants(r_vd["dH2"], r_vd["dH3"], r_vd["dH4"], hr_cp)["w4p"],
            "h_proj": ie.max_entropy_proton_factorial_cumulants(r_hp["dH2"], r_hp["dH3"], r_hp["dH4"], hr_cp)["w4p"],
            "exact_2d_sing": ie.max_entropy_proton_factorial_cumulants(r_2s["dH2"], r_2s["dH3"], r_2s["dH4"], hr_cp)["w4p"],
            "exact_2d_tot_loc": ie.max_entropy_proton_factorial_cumulants(r_2t["dH2"], r_2t["dH3"], r_2t["dH4"], hr_cp)["w4p"],
        }
        cmp_rows.append(row)
        print(f"  mu={m:5.1f}: EQ={row['eq']:+7.3f} | v_dual={row['v_dual']:+7.3f} | h_proj={row['h_proj']:+7.3f} | 2D_sing={row['exact_2d_sing']:+7.3f} | 2D_tot={row['exact_2d_tot_loc']:+7.3f}")
    ext["projection_2d_comparison_D1"] = cmp_rows

    # 7d. h_proj across D0 = 0.5, 1.0, 2.0, 4.0 fm
    mus_hp = [440.0, 475.0, 500.0, 530.0, 555.0, 570.0, 590.0, 620.0]
    hp_scan = {"mu": mus_hp, "by_D0": {}}
    for D0 in [0.5, 1.0, 2.0, 4.0]:
        vals = []
        for m in mus_hp:
            Tf = ie.T_crossover(m, mp_11) - 4.0
            tr = sp.build_trajectory(m, Tf, mp_11, fhrg, n_pts=60)
            nk, km, nst = (21, 16.0, 120) if D0 >= 4.0 else ((15, 14.0, 120) if m >= 550.0 else (13, 12.0, 45))
            r_hp = sp.evolve_model_II_h_proj(tr, mp_11, fhrg, D0_fm=D0, deta=1.0, n_k=nk, k_max=km, n_steps=nst)
            vals.append(ie.max_entropy_proton_factorial_cumulants(r_hp["dH2"], r_hp["dH3"], r_hp["dH4"], hr_cp)["w4p"])
        hp_scan["by_D0"][f"D0_{D0}"] = vals
    ext["h_proj_D0_scan"] = hp_scan

    # 7e. 2D exact convergence at mu=475, 570, 620
    conv_2d = []
    for var in ("tot_loc", "sing"):
        for m in (475.0, 570.0, 620.0):
            Tf = ie.T_crossover(m, mp_11) - 4.0
            tr = sp.build_trajectory(m, Tf, mp_11, fhrg, n_pts=80)
            r13 = sp.evolve_model_II_2d_exact(tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=13, k_max=12.0, n_steps=60, variant=var)
            r17 = sp.evolve_model_II_2d_exact(tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=17, k_max=16.0, n_steps=140, variant=var)
            w13 = ie.max_entropy_proton_factorial_cumulants(r13["dH2"], r13["dH3"], r13["dH4"], hr_cp)["w4p"]
            w17 = ie.max_entropy_proton_factorial_cumulants(r17["dH2"], r17["dH3"], r17["dH4"], hr_cp)["w4p"]
            conv_2d.append({"variant": var, "mu": m, "13_12_60": w13, "17_16_140": w17})
    ext["model_II_2d_convergence"] = conv_2d

    # 7f. Independent 3-axis error separation for Model II (n_pts, n_steps, k_max)
    err_sep = {}
    for mu_pt in (475.0, 555.0):
        Tf = ie.T_crossover(mu_pt, mp_11) - 4.0
        npts_sw = []
        for np_ in (40, 60, 120, 240):
            tr = sp.build_trajectory(mu_pt, Tf, mp_11, fhrg, n_pts=np_)
            r = sp.evolve_model_II_conserved(tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=17, k_max=16.0, n_steps=100, oz_factor=False)
            npts_sw.append({"n_pts": np_, "w4": ie.max_entropy_proton_factorial_cumulants(r["dH2"], r["dH3"], r["dH4"], hr_cp)["w4p"]})
        tr100 = sp.build_trajectory(mu_pt, Tf, mp_11, fhrg, n_pts=100)
        nst_sw = []
        for nst_ in (30, 60, 120, 240):
            r = sp.evolve_model_II_conserved(tr100, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=17, k_max=16.0, n_steps=nst_, oz_factor=False)
            nst_sw.append({"n_steps": nst_, "w4": ie.max_entropy_proton_factorial_cumulants(r["dH2"], r["dH3"], r["dH4"], hr_cp)["w4p"]})
        km_sw = []
        for nk_, km_ in ((9, 8.0), (13, 12.0), (17, 16.0), (21, 20.0)):
            r = sp.evolve_model_II_conserved(tr100, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=nk_, k_max=km_, n_steps=120, oz_factor=False)
            km_sw.append({"n_k": nk_, "k_max": km_, "w4": ie.max_entropy_proton_factorial_cumulants(r["dH2"], r["dH3"], r["dH4"], hr_cp)["w4p"]})
        err_sep[f"mu_{int(mu_pt)}"] = {"n_pts_sweep": npts_sw, "n_steps_sweep": nst_sw, "k_max_sweep": km_sw}
    ext["model_II_error_separation"] = err_sep

    # 7g. Independent C++ stoch_check ideal-gas Bjorken dilution check (HRG n_B at mu=475)
    cpp_ig = {}
    with tempfile.TemporaryDirectory() as tmpd:
        exe = os.path.join(tmpd, "stoch_check")
        subprocess.run(["g++", "-O3", "-std=c++17", os.path.join(HERE, "stoch_check.cpp"), "-o", exe], check=True)
        Tf475 = ie.T_crossover(475.0, mp_11) - 4.0
        tr_ig = sp.build_trajectory(475.0, Tf475, mp_11, fhrg, n_pts=101)
        tau_f = float(tr_ig["tau"][-1])
        sc_ig = math.sqrt(fhrg.cumulants(475.0, Tf475)["H2"][1, 1])
        for dil_flag, tag in ((False, "no_dilution"), (True, "with_dilution")):
            rows = []
            for tau, T, m in zip(tr_ig["tau"], tr_ig["T"], tr_ig["mu"]):
                hr = fhrg.cumulants(m, T)
                fac = (float(tau) / tau_f) if dil_flag else 1.0
                c2 = fac * hr["H2"][1, 1] / (sc_ig ** 2)
                c3 = fac * hr["H3"][1, 1, 1] / (sc_ig ** 3)
                c4 = fac * hr["H4"][1, 1, 1, 1] / (sc_ig ** 4)
                K2 = 1.0 / c2; K3 = -c3 / (c2 ** 3); K4 = -c4 / (c2 ** 4) + 3.0 * (c3 ** 2) / (c2 ** 5)
                rows.append(f"{tau:.6f},0.500000,{K2:.8f},{K3:.8f},{K4:.8f}\n")
            fn = os.path.join(tmpd, f"ig_{tag}.csv")
            with open(fn, "w") as f:
                f.writelines(rows)
            txt = subprocess.check_output([exe, "traj", "50.0", "50000", "32", fn], text=True)
            cpp_ig[tag] = _parse_cpp_output(txt)
    ext["cpp_ideal_gas_dilution_check"] = cpp_ig
    ext["model_II_2d_hydromp"] = run_2d_hydromp_check(fhrg, mp_11, hr_cp, t0)
    print(f"  Extended diagnostics done ({time.time()-t0:.1f}s)")
    return ext


def run_2d_hydromp_check(fhrg: sp.FastHRG, mp_11: ie.MappingParams, hr_cp: dict, t0: float) -> dict:
    """Physical 2D conserved hydro_mp check: slow conserved m=s/n at Gamma_H, fast p at tau_p=0.2 fm."""
    tr_st = {"tau": np.array([1.0, 5.0]), "T": np.array([110.0, 110.0]), "mu": np.array([500.0, 500.0])}
    r_st = sp.evolve_model_II_2d_hydromp(tr_st, mp_11, fhrg, n_k=9, k_max=9.0, n_steps=20, bjorken_dilution=False, variant="tot_loc")
    sg_st = sp.cp_linear_singular_cumulants(500.0, 110.0, mp_11)
    fp_rel = [
        float(np.max(np.abs(r_st["dH2"] - sg_st["dH2"])) / np.max(np.abs(sg_st["dH2"]))),
        float(np.max(np.abs(r_st["dH3"] - sg_st["dH3"])) / np.max(np.abs(sg_st["dH3"]))),
        float(np.max(np.abs(r_st["dH4"] - sg_st["dH4"])) / np.max(np.abs(sg_st["dH4"]))),
    ]
    mus_mp = [380.0, 440.0, 475.0, 500.0, 530.0, 555.0, 570.0, 590.0, 610.0, 620.0, 640.0]
    rows = []
    for m in mus_mp:
        Tf = ie.T_crossover(m, mp_11) - 4.0
        tr = sp.build_trajectory(m, Tf, mp_11, fhrg, n_pts=60)
        r = sp.evolve_model_II_2d_hydromp(tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, tau_p=0.2, n_k=13, k_max=12.0, n_steps=60, variant="tot_loc")
        me = ie.max_entropy_proton_factorial_cumulants(r["dH2"], r["dH3"], r["dH4"], hr_cp)
        rows.append({"mu": m, "w2": me["w2p"], "w3": me["w3p"], "w4": me["w4p"]})
        print(f"  2D hydro_mp mu={m:5.1f}: w4={me['w4p']:+8.4f}, w2={me['w2p']:.4f} ({time.time()-t0:.1f}s)")
    return {"static_fp_rel_H234": fp_rel, "tau_p": 0.2, "D0": 1.0, "deta": 1.0, "scan": rows}


if __name__ == "__main__":
    if "--only-hydromp" in sys.argv:
        t0 = time.time()
        fhrg = sp.FastHRG()
        mp_11 = ie.MappingParams(mu_c=600.0, T0=158.0, w=1.0, rho=1.0, alpha2_deg=0.0)
        Tc, _, _ = ie.get_cp_geometry(mp_11)
        hr_cp = fhrg.cumulants(600.0, Tc)
        out_path = os.path.join(HERE, "pc015336_results.json")
        with open(out_path) as f:
            out = json.load(f)
        out["extended_diagnostics"]["model_II_2d_hydromp"] = run_2d_hydromp_check(fhrg, mp_11, hr_cp, t0)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)
        print(f"Updated {out_path} with model_II_2d_hydromp in {time.time()-t0:.1f}s")
    elif "--only-extended" in sys.argv:
        t0 = time.time()
        fhrg = sp.FastHRG()
        mp_11 = ie.MappingParams(mu_c=600.0, T0=158.0, w=1.0, rho=1.0, alpha2_deg=0.0)
        Tc, _, _ = ie.get_cp_geometry(mp_11)
        hr_cp = fhrg.cumulants(600.0, Tc)
        out_path = os.path.join(HERE, "pc015336_results.json")
        with open(out_path) as f:
            out = json.load(f)
        out["extended_diagnostics"] = run_extended_diagnostics(fhrg, mp_11, hr_cp, t0)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)
        print(f"Updated {out_path} with extended_diagnostics in {time.time()-t0:.1f}s")
    else:
        main()
