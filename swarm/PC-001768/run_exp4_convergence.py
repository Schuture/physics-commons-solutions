#!/usr/bin/env python3
"""
Exp 4 (revised): High-frequency regression test, equilibrium Vlasov residual,
numerical convergence (N_e, N_i, N_u, and multi-resolution (k_par, k_y) grid
convergence across C1, C2, C3 inside |k_par|, k_y <= 0.8), and robustness audit
for PC-001768 (stratified_vlasov.py).
"""
from __future__ import annotations
import json, os, time
import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.laguerre import laggauss
import stratified_vlasov as sv
from run_exp3_coupling import find_peak_fine

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "exp4_convergence.json")
os.makedirs(os.path.dirname(OUT), exist_ok=True)


def check_high_freq_identity():
    """Permanent regression test: exact D_eq(w -> inf) === 0 (for all q_model, psi, q_grad)."""
    w = 10000.0 + 10.0j
    cases = [
        ("Krook_full_psi0",      dict(beta_e=1.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=0.02, include_q_grad=True, N_e=5), 0.0),
        ("Krook_full_psi30_r15", dict(beta_e=1.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=0.02, include_q_grad=True, dln_epsq_ratio=1.5, N_e=5), 30.0),
        ("Krook_no_qg_psi0",     dict(beta_e=1.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=0.02, include_q_grad=False, N_e=5), 0.0),
        ("CS_psi0_Ne10",         dict(beta_e=1.0, L_T=25.0, H_over_L_T=1/3, q_model="core_strahl", cs_ns=0.1, cs_Ts=2.0, cs_us=0.25, N_e=10), 0.0),
        ("CS_psi30_Ne10",        dict(beta_e=1.0, L_T=25.0, H_over_L_T=1/3, q_model="core_strahl", cs_ns=0.1, cs_Ts=2.0, cs_us=0.25, N_e=10), 30.0),
    ]
    rows = []
    for label, kw, psi_deg in cases:
        p = sv.PlasmaParams(**kw)
        c = sv.dispersion_components(w, 0.30, 0.50, np.radians(psi_deg), p)["e_q"]
        m_abs = float(np.max(np.abs(c)))
        m_xy = float(max(abs(c[0, 1]), abs(c[1, 0])))
        assert m_abs < 1e-7, f"D_eq(w->inf) FAILED for {label}: {m_abs:.3e}"
        rows.append({"label": label, "max_abs_Deq": m_abs, "max_abs_xy_yx": m_xy})
        print(f"  {label:22s}: max|D_eq(1e4)|={m_abs:.2e} max|xy,yx|={m_xy:.2e}")
    p_es = sv.PlasmaParams(beta_e=1e-3, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=0.02, include_q_grad=True, N_e=5)
    k = np.array([0.30, 0.50, 0.0])
    ce = sv.dispersion_components(0.01 + 0.015j, 0.30, 0.50, 0.0, p_es)["e_q"]
    chi_eq = (k @ ce @ k) / (-2.0 * p_es.beta_e * (0.01 + 0.015j) ** 2)
    print(f"  ES beta=1e-3 chi_eq    : ({chi_eq.real:+.8f}, {chi_eq.imag:+.8f}j)")
    return {"w_inf_cases": rows, "es_chi_eq_b1e3": [float(chi_eq.real), float(chi_eq.imag)]}


def check_equilibrium_vlasov():
    """Verify exact Vlasov equation & velocity moments for F_{0e}(Z_e, E_e, v_x)."""
    LT = 25.0
    H = LT / 3.0
    eps_q = 0.04
    def F0(z, vx, vy, vz):
        Z = z + vy
        T = np.exp(-Z / LT)
        P = np.exp(-Z / H)
        qPhi_Z_scaled = 0.5 * (LT / H) * (1.0 - np.exp(-Z / LT))
        qPhi_z_scaled = 0.5 * (LT / H) * (1.0 - np.exp(-z / LT))
        E_tot_s = 0.5 * (vx*vx + vy*vy + vz*vz) + qPhi_z_scaled
        n_guid_s = (P / T) * np.exp(qPhi_Z_scaled / (0.5 * T))
        ek = (E_tot_s - qPhi_Z_scaled) / (0.5 * T)
        fM = n_guid_s / ((np.pi * T) ** 1.5) * np.exp(-ek)
        h = eps_q * (vx / np.sqrt(T)) * (ek - 2.5)
        return fM * (1.0 + h)

    pts = [(0.0, 0.7, -0.3, 1.1), (0.0, -1.2, 0.8, 0.4), (0.2, 0.5, 0.2, -0.9)]
    max_res = 0.0
    h = 1e-6
    for z, vx, vy, vz in pts:
        dfdz = (F0(z + h, vx, vy, vz) - F0(z - h, vx, vy, vz)) / (2 * h)
        dfdvy = (F0(z, vx, vy + h, vz) - F0(z, vx, vy - h, vz)) / (2 * h)
        dfdvz = (F0(z, vx, vy, vz + h) - F0(z, vx, vy, vz - h)) / (2 * h)
        vde_z = -0.5 * np.exp(-z / LT) / H
        res = vz * dfdz + (-vz) * dfdvy + (vy + vde_z) * dfdvz
        max_res = max(max_res, abs(res) / max(abs(F0(z, vx, vy, vz)), 1e-12))

    xh, wh = hermgauss(32); wh /= np.sqrt(np.pi)
    tn, tw = laggauss(32)
    XP, TT = np.meshgrid(xh, tn, indexing="ij")
    WW = np.outer(wh, tw)
    hK = eps_q * XP * (XP**2 + TT - 2.5)
    xg, wg = hermgauss(24); wg /= np.sqrt(np.pi)
    VX, VY, VZ = np.meshgrid(xg, xg, xg, indexing="ij")
    W3 = np.einsum("i,j,k->ijk", wg, wg, wg)
    f_val = F0(0.0, VX, VY, VZ) * (np.pi**1.5) * np.exp(VX**2 + VY**2 + VZ**2)
    n0 = float(np.sum(W3 * f_val))
    return {
        "max_vlasov_rel_residual": float(max_res),
        "hK_delta_n": float(np.sum(WW * hK)),
        "hK_u_x": float(np.sum(WW * XP * hK)),
        "hK_delta_Pxx": float(np.sum(WW * 2 * XP**2 * hK)),
        "hK_delta_Pzz": float(np.sum(WW * TT * hK)),
        "hK_q_par_over_qfs": float(np.sum(WW * (XP**2 + TT) * XP * hK)),
        "hK_q_expected": 1.25 * eps_q,
        "exact_F0_3D_n0": n0,
        "exact_F0_3D_ux": float(np.sum(W3 * VX * f_val)) / n0,
        "exact_F0_3D_uy": float(np.sum(W3 * VY * f_val)) / n0,
        "exact_F0_3D_uz": float(np.sum(W3 * VZ * f_val)) / n0,
    }


def main():
    t0 = time.time()
    out = {}

    print("=== Exp 4-0: High-frequency D_eq(w->inf) === 0 regression test ===")
    out["high_freq_identity"] = check_high_freq_identity()

    print("\n=== Exp 4-1: Exact equilibrium Vlasov residual & moments ===")
    eq = check_equilibrium_vlasov()
    out["equilibrium_check"] = eq
    print(f"  max Vlasov rel res = {eq['max_vlasov_rel_residual']:.2e}")

    kp_c, ky_c = -0.70, 0.25
    p_ref = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=0.02,
                            include_q_grad=True, ion_model="unmagnetized_kinetic", N_e=12)
    w_ref, _ = sv.solve_root(-0.0026 + 0.0031j, kp_c, ky_c, 0.0, p_ref, min_abs_w=1e-5)

    print("\n=== Exp 4-2: Electron harmonic truncation N_e (kp=-0.70, ky=0.25) ===")
    ne_rows = []
    for ne in [0, 1, 2, 4, 8, 12]:
        pn = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=0.02,
                             include_q_grad=True, ion_model="unmagnetized_kinetic", N_e=ne)
        wn, svn = sv.solve_root(w_ref, kp_c, ky_c, 0.0, pn, min_abs_w=1e-5)
        rel = float(abs(wn - w_ref) / abs(w_ref))
        ne_rows.append({"N_e": ne, "wr": float(wn.real), "wi": float(wn.imag), "sv": float(svn), "rel_err_vs_12": rel})
    out["N_e_convergence"] = ne_rows

    print("\n=== Exp 4-3: Ion harmonic truncation N_i vs UK+closure vs Boltz+closure (C2, kp=-0.70, ky=0.25) ===")
    ni_rows = []
    for ni in [5, 10, 20, 40, 60, 80, 120]:
        pi = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=0.02,
                             include_q_grad=True, ion_model="magnetized_full", N_e=5, N_i=ni)
        wi, svi = sv.solve_root(w_ref, kp_c, ky_c, 0.0, pi, min_abs_w=1e-5)
        ni_rows.append({"model": f"mag_Ni_{ni}", "N_i": ni, "wr": float(wi.real), "wi": float(wi.imag), "sv": float(svi)})
    w_ni120 = ni_rows[-1]["wr"] + 1j * ni_rows[-1]["wi"]
    for m_name in ["boltzmann", "unmagnetized_kinetic"]:
        pm = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=0.02,
                             include_q_grad=True, ion_model=m_name, N_e=5)
        wm, svm = sv.solve_root(w_ref, kp_c, ky_c, 0.0, pm, min_abs_w=1e-5)
        rel = float(abs(wm - w_ni120) / abs(w_ni120))
        ni_rows.append({"model": f"{m_name}+closure", "N_i": None, "wr": float(wm.real), "wi": float(wm.imag),
                        "sv": float(svm), "rel_vs_Ni120": rel})
    for r in ni_rows:
        if "rel_vs_Ni120" not in r:
            r["rel_vs_Ni120"] = float(abs((r["wr"] + 1j * r["wi"]) - w_ni120) / abs(w_ni120))
    out["N_i_convergence"] = ni_rows

    print("\n=== Exp 4-4: QL Gauss-Laguerre order N_u convergence (C2, kp=-0.70, ky=0.25) ===")
    p_ql = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=0.02,
                           include_q_grad=True, ion_model="unmagnetized_kinetic", N_e=5)
    nu_rows = []
    for nu in [16, 24, 32, 48, 64]:
        import inspect
        src = inspect.getsource(sv.ql_heat_flux_rate).replace("N_u = 48", f"N_u = {nu}")
        ns = dict(sv.__dict__)
        exec(src, ns)
        q_nu = ns["ql_heat_flux_rate"](w_ref, kp_c, ky_c, 0.0, p_ql)
        nu_rows.append({"N_u": nu, "dq_par_dt": q_nu["dq_par_dt"],
                        "dKtot_dt": q_nu["dKtot_dt"], "energy_cons_err": q_nu["energy_cons_err"]})
    out["N_u_convergence"] = nu_rows

    print("\n=== Exp 4-5: Multi-resolution (k_par, k_y) grid convergence inside |k_par|, k_y <= 0.8 ===")
    from concurrent.futures import ProcessPoolExecutor
    def _kgrid_case(args):
        name, beta, LT = args
        pe = sv.PlasmaParams(beta_e=beta, L_T=LT, H_over_L_T=1/3, q_model="none",
                             ion_model="unmagnetized_kinetic", N_e=5)
        pw = sv.PlasmaParams(beta_e=beta, q_model="krook", eps_q=2.0/beta,
                             ion_model="unmagnetized_kinetic", N_e=5)
        pc = sv.PlasmaParams(beta_e=beta, L_T=LT, H_over_L_T=1/3, q_model="krook", eps_q=2.0/beta,
                             include_q_grad=True, ion_model="unmagnetized_kinetic", N_e=5)
        rows_k = []
        for label_g, dk, polish in [("dk=0.20", 0.20, False), ("dk=0.10", 0.10, False),
                                    ("polished", 0.10, True)]:
            n_pos = int(round(0.80 / dk))
            kpg_p = np.linspace(dk, 0.80, n_pos)
            kpg_a = np.concatenate([-kpg_p[::-1], kpg_p])
            kyg = np.linspace(0.0, 0.80, n_pos + 1)
            re = find_peak_fine(pe, kpg_p, kyg[1:], polish=polish, want_ql=False,
                                kp_bounds=(0.02, 0.80), ky_bounds=(0.02, 0.80))
            rw = find_peak_fine(pw, kpg_p, np.array([0.0]), polish=polish, want_ql=False,
                                kp_bounds=(0.02, 0.80), ky_bounds=(0.0, 0.0))
            rc = find_peak_fine(pc, kpg_a, kyg, polish=polish, want_ql=False,
                                kp_bounds=(-0.80, 0.80), ky_bounds=(0.0, 0.80))
            syn = float(rc["wi"] / max(re["wi"], rw["wi"], 1e-30))
            rows_k.append({
                "grid": label_g, "dk": dk, "n_kp_total": len(kpg_a), "n_ky": len(kyg),
                "emti_wi": re["wi"], "emti_k": [re["kp"], re["ky"]],
                "whfi_wi": rw["wi"], "whfi_k": [rw["kp"], rw["ky"]],
                "coupled_wi": rc["wi"], "coupled_k": [rc["kp"], rc["ky"]],
                "synergy_vs_max": syn,
                "emti_on_ky_edge": re["on_ky_edge"], "coupled_on_ky_edge": rc["on_ky_edge"],
            })
        return name, rows_k
    kgrid_conv = {}
    for name, beta, LT in [("C1_b40_LT15", 40.0, 15.0), ("C2_b100_LT25", 100.0, 25.0), ("C3_b1000_LT80", 1000.0, 80.0)]:
        nm, rows_k = _kgrid_case((name, beta, LT))
        kgrid_conv[nm] = rows_k
        for r in rows_k:
            print(f"  {nm} {r['grid']:8s}: eMTI={r['emti_wi']:.5e}({r['emti_k'][0]:+.3f},{r['emti_k'][1]:.3f}) "
                  f"WHFI={r['whfi_wi']:.5e} C={r['coupled_wi']:.5e}({r['coupled_k'][0]:+.3f},{r['coupled_k'][1]:.3f}) syn={r['synergy_vs_max']:.4f}", flush=True)
    out["kgrid_convergence"] = kgrid_conv

    print("\n=== Exp 4-6: Physical parameter robustness (C2, eb=2.0, kp=-0.70, ky=0.25) ===")
    rob = {}
    for label, kwargs in [
        ("H/LT=0.20", {"H_over_L_T": 0.20}),
        ("H/LT=0.33", {"H_over_L_T": 1.0 / 3.0}),
        ("H/LT=0.50", {"H_over_L_T": 0.50}),
        ("tau_i=0.5", {"tau_i": 0.5}),
        ("tau_i=2.0", {"tau_i": 2.0}),
        ("dln_epsq=-1", {"dln_epsq_ratio": -1.0}),
        ("dln_epsq=+2", {"dln_epsq_ratio": 2.0}),
        ("disp_vthc=0.1", {"include_disp": True, "v_the_over_c": 0.1}),
        ("disp_vthc=0.2", {"include_disp": True, "v_the_over_c": 0.2}),
    ]:
        pr = sv.PlasmaParams(beta_e=100.0, L_T=25.0, q_model="krook", eps_q=0.02,
                             include_q_grad=True, ion_model="unmagnetized_kinetic", N_e=5, **kwargs)
        wr, svr = sv.solve_root(w_ref, kp_c, ky_c, 0.0, pr, min_abs_w=1e-5)
        rob[label] = {"wr": float(wr.real), "wi": float(wr.imag), "sv": float(svr)}
    out["robustness_C2"] = rob

    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nExp 4 COMPLETE in {time.time() - t0:.1f}s -> {OUT}")


if __name__ == "__main__":
    main()
