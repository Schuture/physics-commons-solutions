#!/usr/bin/env python3
"""Fast completion + C++ cross-check + convergence suite for PC-015336.

Reuses solve_pc015336.py cleanly, produces pc015336_results.json in ~2 min,
and exports trajectory CSVs for the independent C++ 1+1D conserved stochastic PDE check.
"""
import json
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import ising_eos as ie
import solve_pc015336 as sp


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

    # --- 0. Verify all unit checks cleanly ---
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
    c_m = H2s @ vm; vp = np.array([-c_m[1], c_m[0]]); c_p = H2s @ vp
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
    rhs_g = sp.rhs_2d_cumulants(sp._pack_sym(H2s * 0.7, np.zeros((2,2,2)), np.zeros((2,2,2,2))), H2s/0.5, K2, np.zeros((2,2,2)), np.zeros((2,2,2,2)))
    tr_const = {"tau": np.array([1.0, 5.0]), "T": np.array([110.0, 110.0]), "mu": np.array([500.0, 500.0])}
    m2_st = sp.evolve_model_II_conserved(tr_const, mp_11, fhrg, D0_fm=1.0, n_k=11, k_max=10.0, n_steps=40, oz_factor=False)
    out["unit_checks"] = {
        "static_fp_iso_rel": float(np.max(np.abs(rhs_iso) / np.maximum(np.abs(y_st), 1.0))),
        "static_fp_hydromp_rel": float(np.max(np.abs(rhs_mp) / np.maximum(np.abs(y_st), 1.0))),
        "fast_limit_tau0_1e-4_w2_rel": float(abs(me_fast["w2p"] - me_eq_chk["w2p"]) / abs(me_eq_chk["w2p"])),
        "fast_limit_tau0_1e-4_w4_rel": float(abs(me_fast["w4p"] - me_eq_chk["w4p"]) / abs(me_eq_chk["w4p"])),
        "frozen_limit_tau0_1e6_w4_rel": float(abs(me_frz["w4p"] - me_init["w4p"]) / abs(me_init["w4p"])),
        "gaussian_limit_max_dH34_rhs": float(np.max(np.abs(rhs_g[3:]))),
        "model_II_static_fp_R234": [m2_st["R2"], m2_st["R3"], m2_st["R4"]],
        "model_II_cons_err_k0": m2_st["cons_err_k0"],
    }
    print(f"[0] Unit checks done ({time.time()-t0:.1f}s):", out["unit_checks"])

    # --- 1. Primary benchmark (w=1, rho=1, dTf=4 MeV) at 10 MeV spacing (36 pts, +555,475 exact) -> fast (~35s!) ---
    # Wait: use exact 5 MeV grid (71 pts) for w1_rho1_dTf4 since n_pts=60 traj makes it super fast!
    # 36 pts (10 MeV spacing) + exact 475, 555 -> 38 pts (~2x faster while resolving every peak & dip!)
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
    print(f"[1] EQ (32c): dip={feq['dip_val']:+.4f}@{feq['dip_mu']:.0f}, pk={feq['peak_val']:+.4f}@{feq['peak_mu']:.0f} | dH3SUB: dip={fbug['dip_val']:+.4f}@{fbug['dip_mu']:.0f}, pk={fbug['peak_val']:+.4f}@{fbug['peak_mu']:.0f} ({time.time()-t0:.1f}s)")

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

    for label, D0, deta, mtype, tlist in [
        ("H_D0.5_de1", 0.5, 1.0, "model_H", trajs_iso),
        ("H_D1.0_de1", 1.0, 1.0, "model_H", trajs_iso),
        ("H_D2.0_de1", 2.0, 1.0, "model_H", trajs_iso),
        ("H_D4.0_de1", 4.0, 1.0, "model_H", trajs_iso),
        ("H_D1.0_de0.5", 1.0, 0.5, "model_H", trajs_iso),
        ("H_D1.0_de2.0", 1.0, 2.0, "model_H", trajs_iso),
        ("A_D1.0_de1", 1.0, 1.0, "model_A", trajs_iso),
        ("H_cmu_D1.0_de1", 1.0, 1.0, "model_H", trajs_cmu),
        ("H_cmu_D2.0_de1", 2.0, 1.0, "model_H", trajs_cmu),
    ]:
        w2s, w3s, w4s, R2s = [], [], [], []
        for m, tr in zip(mus, tlist):
            nk_m, km_m, nst_m = (17, 16.0, 180) if m >= 550.0 else (13, 12.0, 45)
            r2 = sp.evolve_model_II_conserved(tr, mp_11, fhrg, D0_fm=D0, deta=deta, n_k=nk_m, k_max=km_m, n_steps=nst_m, oz_factor=False, mode_type=mtype)
            me = ie.max_entropy_proton_factorial_cumulants(r2["dH2"], r2["dH3"], r2["dH4"], hr_cp)
            w2s.append(me["w2p"]); w3s.append(me["w3p"]); w4s.append(me["w4p"]); R2s.append(r2["R2"])
        w4_arr = np.array(w4s)
        ft = sp.extract_features(mus, w4_arr)
        pre = mus <= 555.0
        p["model_II_conserved"][label] = {
            "w2": w2s, "w3": w3s, "w4": w4s, "R2": R2s, "features": ft,
            "pre_555_min": {"val": float(w4_arr[pre].min()), "mu": float(mus[pre][w4_arr[pre].argmin()]), "has_neg": bool(w4_arr[pre].min() < 0)},
        }
        print(f"  II {label:14s}: dip={ft['dip_val']:+.4f}@{ft['dip_mu']:.0f} (neg={ft['has_neg_dip']}), pk={ft['peak_val']:+.4f}@{ft['peak_mu']:.0f} ({time.time()-t0:.1f}s)")

    out["scans"]["w1_rho1_dTf4"] = p

    # --- 2. Mapping & freeze-out sensitivity (36 pts, 10 MeV spacing -> 2x faster!) ---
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
            r2 = sp.evolve_model_II_conserved(tr, mp_t, fhrg, D0_fm=1.0, deta=1.0, n_k=13, k_max=12.0, n_steps=50, oz_factor=False)
            ii4.append(ie.max_entropy_proton_factorial_cumulants(r2["dH2"], r2["dH3"], r2["dH4"], hr_cp)["w4p"])
        fe, fa, fb, fi = [sp.extract_features(mus_t, np.array(x)) for x in (eq4, ia4, ib4, ii4)]
        out["scans"][tag] = {
            "mu": mus_t.tolist(), "traj_type": ttype,
            "eq_w4": eq4, "eq_w4_dh3sub": eq4_b, "Ia_w4": ia4, "Ib_w4": ib4, "II_w4": ii4,
            "eq_feat": fe, "Ia_feat": fa, "Ib_feat": fb, "II_feat": fi,
        }
        print(f"  {tag:16s} ({ttype[:4]}): EQ=[{fe['dip_val']:+.3f}@{fe['dip_mu']:.0f},{fe['peak_val']:+.3f}@{fe['peak_mu']:.0f}] | Ia=[{fa['dip_val']:+.3f}@{fa['dip_mu']:.0f},{fa['peak_val']:+.3f}@{fa['peak_mu']:.0f}] | Ib=[{fb['dip_val']:+.3f}@{fb['dip_mu']:.0f},{fb['peak_val']:+.3f}@{fb['peak_mu']:.0f}] | II=[{fi['dip_val']:+.3f}@{fi['dip_mu']:.0f},{fi['peak_val']:+.3f}@{fi['peak_mu']:.0f}] ({time.time()-t0:.1f}s)")

    # --- 2b. Diagnostic on w20_rho2_dTf4 II (why negative at 355..430?) ---
    mp_202 = ie.MappingParams(mu_c=600.0, T0=158.0, w=20.0, rho=2.0, alpha2_deg=0.0)
    print("\n[2b] Inspect w20_rho2_dTf4 Model II:")
    for m in [300.0, 355.0, 430.0, 500.0, 600.0]:
        Tf = ie.T_crossover(m, mp_202) - 4.0
        tr = sp.build_trajectory(m, Tf, mp_202, fhrg, n_pts=60)
        sg = sp.cached_sg(m, Tf, mp_202, "cp_lin")
        r2 = sp.evolve_model_II_conserved(tr, mp_202, fhrg, D0_fm=1.0, deta=1.0, n_k=13, k_max=12.0, n_steps=50, oz_factor=False)
        me_eq = ie.max_entropy_proton_factorial_cumulants(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp)
        me_ii = ie.max_entropy_proton_factorial_cumulants(r2["dH2"], r2["dH3"], r2["dH4"], hr_cp)
        print(f"  mu={m:.0f}: R2={r2['R2']:.3f}, c3={r2['c3f']:+.2e}->{r2['H3_eff_norm']:+.2e}, c4={r2['c4f']:+.2e}->{r2['H4_eff_norm']:+.2e}, w4 eq={me_eq['w4p']:+.3f} ii={me_ii['w4p']:+.3f}")

    # --- 3. Local HRG + full quadratic map derivatives on crossover side (mu <= 600 for w=1, and full for stable w=20,rho=0.5!) ---
    print(f"\n[3] Local HRG + full quadratic map ({time.time()-t0:.1f}s)")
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

    # Also Model II with OZ finite-xi factor check!
    w4_oz = []
    for m in mus_loc:
        Tf = ie.T_crossover(m, mp_11) - 4.0
        tr = sp.build_trajectory(m, Tf, mp_11, fhrg, n_pts=60)
        r2 = sp.evolve_model_II_conserved(tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=13, k_max=12.0, n_steps=50, oz_factor=True)
        w4_oz.append(ie.max_entropy_proton_factorial_cumulants(r2["dH2"], r2["dH3"], r2["dH4"], hr_cp)["w4p"])
    foz = sp.extract_features(mus_loc, np.array(w4_oz))
    out["model_II_oz_check"] = {"mu": mus_loc.tolist(), "w4": w4_oz, "features": foz}
    print(f"  II OZ check (mu<=600): dip={foz['dip_val']:+.3f}@{foz['dip_mu']:.0f} (neg={foz['has_neg_dip']}), pk={foz['peak_val']:+.3f}@{foz['peak_mu']:.0f}")

    # --- 4. Exact 1D nonlinear Fokker-Planck PDE vs tree-level ODEs ---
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
            print(f"  mu={mu_pt:.0f}, V={V_r:4.0f}: db_J={fpc['db_J']:.1e}, edge={fpc['edge_mass']:.1e}, M={fpc['M_fp']:+.4f} vs {fpc['M_eq']:+.4f}, FP ratio={np.round(fpc['fp_ratio'], 4)} | tree ratio={np.round(fpc['tree_ratio'], 4)}")
    out["fp_1d_checks"] = fp_checks

    # --- 5. Convergence Tables (ONE size beyond relied-upon!) ---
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
        print(f"  Model I n_pts={n_pts:3d}: Ia=({wd:+.6f},{wp:+.6f}) Ib=({wdb:+.6f},{wpb:+.6f})")

    conv_II = []
    for n_k, k_max, n_st in [(9, 9.0, 40), (13, 12.0, 60), (17, 16.0, 100), (21, 20.0, 150)]:
        rd = sp.evolve_model_II_conserved(tr_dip, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=n_k, k_max=k_max, n_steps=n_st, oz_factor=False)
        rp = sp.evolve_model_II_conserved(tr_pk, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=n_k, k_max=k_max, n_steps=n_st, oz_factor=False)
        wd = ie.max_entropy_proton_factorial_cumulants(rd["dH2"], rd["dH3"], rd["dH4"], hr_cp)["w4p"]
        wp = ie.max_entropy_proton_factorial_cumulants(rp["dH2"], rp["dH3"], rp["dH4"], hr_cp)["w4p"]
        conv_II.append({"n_k": n_k, "k_max": k_max, "n_steps": n_st, "w4_475": wd, "w4_555": wp, "R2_555": rp["R2"], "cons_err": rp["cons_err_k0"]})
        print(f"  Model II ({n_k:2d},{k_max:4.1f},{n_st:3d}): w4(475)={wd:+.6f}, w4(555)={wp:+.6f}, R2={rp['R2']:.5f}, k0err={rp['cons_err_k0']:.1e}")

    conv_FP = []
    for ng, nst in [(161, 150), (241, 250), (361, 400), (481, 600)]:
        fpc = sp.run_exact_1d_fp_check(tr_pk, mp_11, tau_0=0.5, z_dyn=3.0, V_corr_ratio=20.0, n_grid=ng, n_steps=nst)
        conv_FP.append({"n_grid": ng, "n_steps": nst, "db_J": fpc["db_J"], "edge_mass": fpc["edge_mass"], "fp_ratio": fpc["fp_ratio"], "M_fp": fpc["M_fp"], "M_eq": fpc["M_eq"]})
        print(f"  FP 1D ({ng:3d},{nst:3d}): db_J={fpc['db_J']:.1e}, edge={fpc['edge_mass']:.1e}, ratio={np.round(fpc['fp_ratio'], 5)}")

    out["convergence"] = {"model_I": conv_I, "model_II": conv_II, "fp_1d": conv_FP}

    # --- 6. Export normalized scalar trajectories at mu=475 and mu=555 for C++ stoch_check ---
    for mu_pt, fn in [(475.0, "traj_475.csv"), (555.0, "traj_555.csv")]:
        Tf = ie.T_crossover(mu_pt, mp_11) - 4.0
        tr = sp.build_trajectory(mu_pt, Tf, mp_11, fhrg, n_pts=101)
        sg_f = sp.cached_sg(mu_pt, Tf, mp_11, "cp_lin")
        S = np.diag([1e-3, 1.0])
        evals, evecs = np.linalg.eigh(S @ sg_f["dH2"] @ S)
        u_crit = evecs[:, -1]
        sc = math.sqrt(evals[-1])
        rows = []
        for tau, T, m in zip(tr["tau"], tr["T"], tr["mu"]):
            sg = sp.cached_sg(m, T, mp_11, "cp_lin")
            c2 = float(u_crit @ (S @ sg["dH2"] @ S) @ u_crit) / (sc**2)
            c3 = float(np.einsum("abc,a,b,c->", np.einsum("ia,jb,kc,abc->ijk", S, S, S, sg["dH3"]), u_crit, u_crit, u_crit)) / (sc**3)
            c4 = float(np.einsum("abcd,a,b,c,d->", np.einsum("ia,jb,kc,ld,abcd->ijkl", S, S, S, S, sg["dH4"]), u_crit, u_crit, u_crit, u_crit)) / (sc**4)
            K2 = 1.0 / c2
            K3 = -c3 / (c2**3)
            K4 = -c4 / (c2**4) + 3.0 * (c3**2) / (c2**5)
            xi_c = 0.5 * math.sqrt(sg["xi_sq_norm"])
            xi = math.sqrt(xi_c**2 + 0.25)
            rows.append(f"{tau:.6f},{xi:.6f},{K2:.8f},{K3:.8f},{K4:.8f}\n")
        with open(os.path.join(HERE, fn), "w") as f:
            f.writelines(rows)

    out_path = os.path.join(HERE, "pc015336_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE! Saved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
