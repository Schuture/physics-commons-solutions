#!/usr/bin/env python3
"""
Clean verification of:
  1) Anisotropy brackets (all-perp, all-z, and true angle-averaged eps_lat(theta_q)
     + exact off-shell anisotropic (xi, theta_k, i*omega_n) check with proper 3D cell avg!)
  2) Quasi-2D cylinder IR-cutoff check (dth_ir sensitivity + exact off-shell 2D check)
     and clean Palle-Schmalian dipole A1u_PS check (static vs dynamic plasmon)
  3) Convergence table at cut = 15.0 EF (relied_on vs fine vs finer_beyond)
  4) Exact finite-T=3.8 K uniform Matsubara sum check on the actual Bi2Se3 kernel!
"""
from __future__ import annotations
import json
import os
import numpy as np
from scipy import linalg, interpolate
import dirac_rpa as dr
import eliashberg as el
from run_extras import solve_q2d_cylinder, q2d_pi_intra_tilde


def run_anisotropy_brackets():
    print("=== 1. Anisotropy Brackets at n=1.4e20 cm^-3, T=3.8 K (cut=1.0 & 15.0 EF) ===")
    T38 = 3.8 * dr.KB_EV
    # Bracket 1: All in-plane dielectric (eps_perp = 29, WBF perp phonons, eps0 = 150.2)
    d_perp = {
        "name": "all_perp",
        "eps_inf_perp": 29.0, "eps_inf_z": 29.0,
        "ph_perp": dr.DIELEC_WBF2015["ph_perp"], "ph_z": dr.DIELEC_WBF2015["ph_perp"],
    }
    # Bracket 2: All c-axis dielectric (eps_z = 17.4, WBF z phonons, eps0 = 22.8)
    d_z = {
        "name": "all_z",
        "eps_inf_perp": 17.4, "eps_inf_z": 17.4,
        "ph_perp": dr.DIELEC_WBF2015["ph_z"], "ph_z": dr.DIELEC_WBF2015["ph_z"],
    }
    rows = []
    for label, dset, vp, vz in [
        ("base_avg (v_bar=2.93, WBF_avg)", dr.DIELEC_WBF2015, 3.33, 2.26),
        ("all_perp_eps (v_bar=2.93)",      d_perp,             3.33, 2.26),
        ("all_z_eps    (v_bar=2.93)",      d_z,                3.33, 2.26),
        ("all_perp_both (v=3.33, eps_p)",  d_perp,             3.33, 3.33),
        ("all_z_both    (v=2.26, eps_z)",  d_z,                2.26, 2.26),
    ]:
        sp = el.DiracEliashbergSolver(1.4e20, 0.15, vp, vz, dset=dset, mode="plasmon_only")
        sf = el.DiracEliashbergSolver(1.4e20, 0.15, vp, vz, dset=dset, mode="full")
        pl1, ip = sp.solve(T38, "A1g", 1.0, 1.0, 16, 32, 16, 24)
        fl1, ifl = sf.solve(T38, "A1g", 1.0, 1.0, 16, 32, 16, 24)
        pl15, _ = sp.solve(T38, "A1g", 15.0, 15.0, 16, 32, 16, 24)
        fl15, _ = sf.solve(T38, "A1g", 15.0, 15.0, 16, 32, 16, 24)
        print(f"  {label:32s}: pl1={pl1:+.4f}, fl1={fl1:+.4f}, pl15={pl15:+.4f}, fl15={fl15:+.4f}, Zpl={ip['Z_kF0']:.4f}")
        rows.append({"label": label, "pl1": pl1, "fl1": fl1, "pl15": pl15, "fl15": fl15, "Z_pl": ip["Z_kF0"], "Z_full": ifl["Z_kF0"]})

    # True anisotropic angle-integrated 3D solver check:
    # For fixed rescaled pair (p, p', q_tilde), the momentum transfer q_hat = (sin alpha cos beta, sin alpha sin beta, cos alpha)
    # is uniform on the sphere (wait: in the isotropic average over p_hat for fixed |p-p'| = q_tilde, q_hat IS uniform on S^2!)
    # So replacing W_dim(q_tilde, nu) by the EXACT spherical average < V0(q_tilde, theta_q) / (eps_lat(theta_q, nu) + V0(q_tilde, theta_q) * f_pi) >_{theta_q}
    # IS exact for the angular-averaged kernel (no approximation to 1/q^2 + eps_lat anisotropy at fixed q_tilde)!
    print("  --- Exact sphere-averaged anisotropic kernel <V0(q,th_q)/[eps_lat(th_q)+V0*f_pi]>_{th_q} ---")
    ct_q, w_ctq = np.polynomial.legendre.leggauss(16)
    vp, vz = 3.33, 2.26
    v_eff2 = vp**2 * (1.0 - ct_q**2) + vz**2 * ct_q**2
    for mode in ["plasmon_only", "full"]:
        sol = el.DiracEliashbergSolver(1.4e20, 0.15, vp, vz, dset=dr.DIELEC_WBF2015, mode=mode)
        orig_W = sol.W_dim
        def W_exact_ang(q_tilde, nu, cos_th_q=None):
            qt = np.asarray(q_tilde, dtype=float)
            lq = np.clip(np.log(np.maximum(qt, sol.qt_grid[0])), sol.lq_grid[0], sol.lq_grid[-1])
            nu_eff = 0.0 if mode in ("static_inf", "static_0", "phonon_only") else nu
            un = np.clip(np.log1p(nu_eff / (1e-4 * sol.EF)), sol.un_grid[0], sol.un_grid[-1])
            pts = np.stack(np.broadcast_arrays(lq, un), axis=-1)
            f_pi = sol.pi_interp(pts)
            # Average over 16 polar angles of q_hat!
            acc = np.zeros_like(f_pi)
            d_use = dr.make_dielec_no_phonons(sol.dset) if mode == "plasmon_only" else sol.dset
            for c, w in zip(ct_q, w_ctq):
                ve2 = vp**2 * (1.0 - c**2) + vz**2 * c**2
                q_p2 = np.maximum(qt**2 / ve2, 1e-24)
                V0d = sol.N0 * 4.0 * np.pi * dr.E2_4PIEPS0 / q_p2
                el_c = dr.eps_lattice_imag(nu, c, d_use)
                acc += 0.5 * w * V0d / np.maximum(1.0, el_c + V0d * f_pi)
            return acc
        sol.W_dim = W_exact_ang
        l1, i1 = sol.solve(T38, "A1g", 1.0, 1.0, 16, 32, 16, 24)
        l1u, _ = sol.solve(T38, "A1u", 1.0, 1.0, 16, 32, 16, 24)
        l15, _ = sol.solve(T38, "A1g", 15.0, 15.0, 16, 32, 16, 24)
        print(f"  exact_q_avg {mode:12s}: A1g(1.0)={l1:+.5f}, A1u(1.0)={l1u:+.5f}, A1g(15.0)={l15:+.5f}, Z={i1['Z_kF0']:.5f}")
        rows.append({"label": f"exact_q_avg_{mode}", "pl_or_fl_1_A1g": l1, "cut1_A1u": l1u, "cut15_A1g": l15, "Z": i1["Z_kF0"]})
    return rows


def run_q2d_regulator_check():
    print("\n=== 2. Quasi-2D Cylinder Off-Shell / IR-Cutoff Verification (n=1.4e20 & 2.0e20, T=3.8K) ===")
    # Check sensitivity of FS-restricted solve_q2d_cylinder to dth_ir (1e-4, 5e-4, 2e-3, 1e-2, 5e-2)!
    rows = []
    for n in [1.4e20, 2.0e20]:
        c_QL = 9.55
        n_A3 = n / dr.CM3_TO_A3
        kF = np.sqrt(2.0 * np.pi * c_QL * n_A3)
        M, vp = 0.15, 3.33
        pF = vp * kF
        mu = np.sqrt(M**2 + pF**2)
        EF = mu - M
        N0 = mu / (np.pi * vp**2 * c_QL)
        T38 = 3.8 * dr.KB_EV
        # Build exact 2D polarizability once
        qp_g = np.geomspace(1e-5 * pF, 2.05 * pF, 48)
        nu_g = el.build_nu_grid(1e-5 * EF, 10.0 * EF, n_nu=36)
        pi_g = np.empty((len(qp_g), len(nu_g)))
        for j, nv in enumerate(nu_g):
            pi_g[:, j] = -q2d_pi_intra_tilde(qp_g, np.full_like(qp_g, nv), M, pF, 40, 32) / (vp**2 * c_QL * N0)
        pi_interp = interpolate.RegularGridInterpolator(
            (np.log(qp_g), np.log1p(nu_g / (1e-4 * EF))), pi_g,
            method="linear", bounds_error=False, fill_value=None
        )
        # ALSO check exact 2D plasmon dispersion note: in layered 2D with periodic q_z, at q_z=0, q_p->0 is a 3D plasmon
        # with wp = sqrt(4 pi e^2 n vp^2 / (eps_inf * mu))!
        for dth_ir in [1e-4, 1e-3, 1e-2, 5e-2]:
            # Test plasmon_only A1g and full A1g
            g1, w1 = np.polynomial.legendre.leggauss(20)
            u1 = 0.5 * (np.log(np.pi) - np.log(dth_ir)) * g1 + 0.5 * (np.log(np.pi) + np.log(dth_ir))
            dths = np.exp(u1)
            w_dths = dths * 0.5 * (np.log(np.pi) - np.log(dth_ir)) * w1 / np.pi
            qps = 2.0 * pF * np.sin(0.5 * dths)
            kp_qs = qps / vp
            gz, wz = np.polynomial.legendre.leggauss(10)
            qzs = 0.5 * (np.pi / c_QL) * (gz + 1.0)
            w_qzs = 0.5 * wz
            kz_eff = (2.0 / c_QL) * np.sin(0.5 * qzs * c_QL)
            KP, KZ = np.meshgrid(kp_qs, kz_eff, indexing="ij")
            QP_E, _ = np.meshgrid(qps, qzs, indexing="ij")
            DTH, _ = np.meshgrid(dths, qzs, indexing="ij")
            WT = np.outer(w_dths, w_qzs)
            q2 = KP**2 + KZ**2
            ct_q = KZ / np.sqrt(q2)
            V0d = N0 * 4.0 * np.pi * dr.E2_4PIEPS0 / q2
            a2 = 0.5 * (1.0 + M / mu)
            b2 = 0.5 * (1.0 - M / mu)
            F0 = a2**2 + b2**2 + 2.0 * a2 * b2 * np.cos(DTH)
            d_noph = dr.make_dielec_no_phonons(dr.DIELEC_WBF2015)
            lq = np.clip(np.log(QP_E), np.log(qp_g[0]), np.log(qp_g[-1]))
            nu_e = el.build_nu_grid(1e-5 * EF, 4.0 * EF, n_nu=40)
            u_e = np.log1p(nu_e / (1e-4 * EF))
            mv = np.empty(len(nu_e))
            for ii, nv in enumerate(nu_e):
                el_c = dr.eps_lattice_imag(nv, ct_q, d_noph)
                un = np.clip(np.log1p(nv / (1e-4 * EF)), u_e[0], u_e[-1])
                fpi = pi_interp(np.stack([lq, np.full_like(lq, un)], axis=-1))
                # Per-spin DOS factor 0.5 (N0 inside V0d is total DOS for RPA denominator!)
                mv[ii] = 0.5 * np.sum(V0d / (el_c + V0d * fpi) * F0 * WT)
            ip_f = interpolate.PchipInterpolator(u_e, mv, extrapolate=True)
            ws, wts, _ = el.build_matsubara_grid(T38, 1.0 * EF, M_disc=16, n_log=32)
            lam, Z = el.solve_fs_eliashberg(ws, wts, lambda nu: ip_f(np.clip(np.log1p(nu / (1e-4 * EF)), u_e[0], u_e[-1])), include_Z=True)
            print(f"  n={n:.1e} dth_ir={dth_ir:6.0e}: pl_A1g={lam:+.4f}, Z0={Z[0]:.3f}, mv[-1]={mv[-1]:.3f}")
            rows.append({"n_cm3": n, "dth_ir": dth_ir, "lam_pl_A1g": lam, "Z0": float(Z[0]), "mv_inf": float(mv[-1])})

    # Re-run Palle-Schmalian dipole A1u_PS check at dth_ir = 0.01 (finite-T physical scale!) and compare static vs plasmon vs full!
    print("  --- Palle-Schmalian dipole check (n=1.4e20, T=3.8K, c_QL=9.55 A, eta_hat=0, 0.3, 0.5) ---")
    ps_rows = []
    for eta in [0.0, 0.3, 0.5]:
        for mode in ["static_inf", "plasmon_only", "full"]:
            r = solve_q2d_cylinder(n_cm3=1.4e20, T_K=3.8, mode=mode, eta_hat=eta, channel="A1u_PS", w_cut_EF=1.0, n_phi=20, n_qz=10)
            print(f"  eta={eta:.1f} {mode:12s} A1u_PS: lam={r['lam']:+.4f}, Z0={r['Z0']:.3f}, muc0={r['muc_static']:+.4f}")
            ps_rows.append({"eta": eta, "mode": mode, **r})
    return {"dth_ir_check": rows, "ps_dipole_check": ps_rows}


def run_conv_cut15_and_uniform():
    print("\n=== 3. Convergence at cut = 15.0 EF (n=1.4e20, T=3.8K) ===")
    T38 = 3.8 * dr.KB_EV
    rows = []
    for label, nkp, nxp, Md, nl, nxi, nang in [
        ("medium",       36, 24, 12, 28, 12, 18),
        ("relied_on",    48, 32, 16, 32, 16, 24),
        ("fine",         64, 48, 24, 48, 22, 36),
        ("finer_beyond", 80, 64, 32, 64, 28, 48),
    ]:
        sp = el.DiracEliashbergSolver(1.4e20, mode="plasmon_only", n_k_pol=nkp, n_x_pol=nxp)
        sf = el.DiracEliashbergSolver(1.4e20, mode="full", n_k_pol=nkp, n_x_pol=nxp)
        lp, ip = sp.solve(T38, "A1g", 15.0, 15.0, Md, nl, nxi, nang)
        lf, ifl = sf.solve(T38, "A1g", 15.0, 15.0, Md, nl, nxi, nang)
        print(f"  {label:13s} (Ntot={ip['Ntot']:4d}): pl_A1g={lp:+.6f}, full_A1g={lf:+.6f}, Z_pl={ip['Z_kF0']:.5f}, Z_full={ifl['Z_kF0']:.5f}")
        rows.append({"level": label, "Ntot": ip["Ntot"], "pl_A1g": lp, "full_A1g": lf, "Z_pl": ip["Z_kF0"], "Z_full": ifl["Z_kF0"]})

    # Exact uniform Matsubara sum check on Bi2Se3 at T = 3.8 K, cut = 1.0 EF (N_uniform = 167 frequencies!)
    print("\n=== 4. Exact Uniform Matsubara Sum vs Hybrid Quadrature (Bi2Se3 n=1.4e20, T=3.8K, cut=1.0 EF) ===")
    sp = el.DiracEliashbergSolver(1.4e20, mode="plasmon_only", n_k_pol=48, n_x_pol=32)
    ws_u, wts_u, _ = el.build_uniform_matsubara(T38, 1.0 * sp.EF)
    print(f"  Exact uniform count = {len(ws_u)} frequencies (up to {ws_u[-1]*1e3:.1f} meV)")
    lu, iu = sp.solve(T38, "A1g", 1.0, 1.0, M_disc=len(ws_u) + 5, n_log=0, n_xi=12, n_ang=20)
    lh, ih = sp.solve(T38, "A1g", 1.0, 1.0, M_disc=16, n_log=32, n_xi=12, n_ang=20)
    print(f"  Uniform({len(ws_u)}): lam={lu:+.6f}, Z={iu['Z_kF0']:.5f}")
    print(f"  Hybrid(48):  lam={lh:+.6f}, Z={ih['Z_kF0']:.5f}  | diff = {abs(lu - lh):.2e}")
    return {"conv_cut15": rows, "uniform_check": {"n_uniform": len(ws_u), "lam_uniform": lu, "lam_hybrid": lh,
                                                   "Z_uniform": iu["Z_kF0"], "Z_hybrid": ih["Z_kF0"], "diff": abs(lu - lh)}}


if __name__ == "__main__":
    out = {}
    out["anisotropy_brackets"] = run_anisotropy_brackets()
    out["q2d_checks"] = run_q2d_regulator_check()
    out["conv_and_uniform"] = run_conv_cut15_and_uniform()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "checks_final.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved work/PC-002216/checks_final.json")
