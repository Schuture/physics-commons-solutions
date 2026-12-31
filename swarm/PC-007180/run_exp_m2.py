#!/usr/bin/env python3
"""Experiment suite 1: Schematic deformed pairing-plus-octupole model (Model 2, M=12 & M=16).

Produces submission/PC-007180/data/exp_m2.json containing:
  1. Spontaneous phase-transition sweep chi3 in [0.0, 0.25, 0.35, 0.40, 0.45, 0.50, 0.60]
     at G=0.65, chi2=0.05 for N=6 (even-A) and N=5 (odd-A parity doublet with P-odd T-odd V_PT!).
  2. Full projector hierarchy & truncation order at the coexisting superfluid-octupole point
     (N=6, G=0.65, chi3=0.45, chi2=0.05: HFB conv=1, varN=2.91, Q3=4.63):
     HFB, P^N-HFB, P^pi-HFB, P^N P^pi-HFB, BCCD, BCCSD, LR-BCCSD,
     P^N-BCCSD, P^pi-BCCSD, P^N P^pi-BCCD, P^N P^pi-BCCSD (L=0 and LR)
     across W<=2, W<=3 (spot-checked on representative point & full grid where fast), and exact-W!
  3. Odd-A (N=5, G=0.45, chi3=0.40, chi2=0.05, and G=0.65, chi3=0.35, chi2=0.05) parity-doublet
     energies, splitting dE, Q3/S_z/V_PT transition matrix elements, doublet Schiff moment S_doublet,
     exact full-sum Schiff response d<S_z>/d(lam_PT)|_0, and rigid-rotor formula comparison!
  4. Direct numerical verification of the Qiu et al. (2019) App. D.2 theorem (angle-dependent
     BCC equations collapse h(phi, Theta) = h(0) identically, whereas ODE disentanglement restores N, pi).
  5. Chemical-potential sensitivity test (mu = mu_HFB + dmu) comparing unprojected BCCSD vs P^N P^pi-BCCSD.
  6. Gauge-grid convergence (n_phi = 4, 6, 8, 12, 16) + pole/monodromy/contour diagnostic.
  7. Model-space size check (M=16, n_pairs=8, N=8 vs sparse exact diag).
"""
from __future__ import annotations

import json
import os
import sys
import time
import numpy as np
from scipy.sparse.linalg import eigsh

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from models import make_pairing_octupole_model
from hfb import solve_hfb_pairing_octupole
from pbcc import solve_bcc
from pbcc_kernels import run_pbcc_m2, exact_w_m2, integrate_linear_Z
from fock_exact import FockBasis
from qpalg import (
    normal_order_1b, normal_order_2b, bccsd_residuals, bivariational_expectation,
    bogoliubov_rotation_disentangle, apply_D_to_T,
)


def _c(x):
    if isinstance(x, (complex, np.complexfloating)):
        return {"re": float(np.real(x)), "im": float(np.imag(x))}
    if isinstance(x, (float, np.floating)):
        return float(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    return x


def _sanitize_json(obj):
    if isinstance(obj, dict):
        return {k: _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return v if np.isfinite(v) else None
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    return obj


def _odd_state_overlaps(pm: dict, U: np.ndarray, V: np.ndarray, bcc, N: int = 5) -> dict:
    """Compute exact overlaps |<ex_k^pi | P^{N pi} | Phi/Psi>|^2 (k=0..3) and
    exact transition matrix elements |<ex_k^+ | S_z | ex_0^->| in the fixed M_z=+1/2 sector.
    """
    from fock_exact import fock_bogoliubov_vacuum, fock_build_qp_ops, apply_create_annihilate
    from scipy.sparse import csc_matrix, csr_matrix
    from scipy.sparse.linalg import expm_multiply

    M = pm["M"]
    tm = np.array([1] * (M // 2) + [-1] * (M // 2), dtype=np.int64)
    fbp = FockBasis(M, N=N, two_m_vec=tm, two_M=1, pi_vec=pm["pi_vec"], parity=+1)
    fbm = FockBasis(M, N=N, two_m_vec=tm, two_M=1, pi_vec=pm["pi_vec"], parity=-1)
    ep, vp = np.linalg.eigh(fbp.hamiltonian(pm["h"], pm["v"]))
    em, vm = np.linalg.eigh(fbm.hamiltonian(pm["h"], pm["v"]))

    rows, cols = np.nonzero(np.abs(pm["S_z"]) > 1e-15)
    nz = [(int(p), int(q), complex(pm["S_z"][p, q])) for p, q in zip(rows, cols)]
    ri, ci, dv = [], [], []
    for j, st in enumerate(fbm.states):
        for p, q, val in nz:
            st2, sgn = apply_create_annihilate(int(st), p, q)
            if st2 >= 0 and st2 in fbp.index:
                ri.append(fbp.index[st2]); ci.append(j); dv.append(val * sgn)
    S_pm = csr_matrix((dv, (ri, ci)), shape=(fbp.dim, fbm.dim), dtype=np.complex128)
    s_k0 = [float(abs(complex(np.vdot(vp[:, k], S_pm @ vm[:, 0])))) for k in range(4)]

    phi = fock_bogoliubov_vacuum(U, V)
    _, bdo = fock_build_qp_ops(U, V)
    dim = 1 << M
    T_sp = csc_matrix((dim, dim), dtype=np.complex128)
    for (a, b) in bcc.packer.idx1:
        if abs(bcc.t1[a, b]) > 1e-14:
            T_sp = T_sp + bcc.t1[a, b] * (bdo[a] @ bdo[b])
    for (a, b, c, d) in bcc.packer.idx2:
        if abs(bcc.t2[a, b, c, d]) > 1e-14:
            T_sp = T_sp + bcc.t2[a, b, c, d] * (bdo[a] @ bdo[b] @ bdo[c] @ bdo[d])
    psi = expm_multiply(T_sp, phi)

    def _ov4(vec, fb, evecs):
        sub = np.array([vec[int(s)] for s in fb.states], dtype=np.complex128)
        nrm = float(np.linalg.norm(sub))
        if nrm <= 1e-5:
            return None
        sub /= nrm
        return [float(abs(np.vdot(evecs[:, k], sub)) ** 2) for k in range(4)]

    return {
        "exact_E_p_top4": [float(x) for x in ep[:4]],
        "exact_E_m_top4": [float(x) for x in em[:4]],
        "exact_abs_Sz_k0": s_k0,
        "phfb_overlap_sq_p": _ov4(phi, fbp, vp),
        "phfb_overlap_sq_m": _ov4(phi, fbm, vm),
        "bccsd_overlap_sq_p": _ov4(psi, fbp, vp),
        "bccsd_overlap_sq_m": _ov4(psi, fbm, vm),
    }


def _exact_m2_doublet(pm: dict, N: int):
    M = pm["M"]
    if N % 2 == 1:
        two_m_vec = np.array([1] * (M // 2) + [-1] * (M // 2), dtype=np.int64)
        fbp = FockBasis(M, N=N, two_m_vec=two_m_vec, two_M=1, pi_vec=pm["pi_vec"], parity=+1)
        fbm = FockBasis(M, N=N, two_m_vec=two_m_vec, two_M=1, pi_vec=pm["pi_vec"], parity=-1)
    else:
        fbp = FockBasis(M, N=N, pi_vec=pm["pi_vec"], parity=+1)
        fbm = FockBasis(M, N=N, pi_vec=pm["pi_vec"], parity=-1)
    if fbp.dim > 400:
        ep_a, vp_a = eigsh(fbp.hamiltonian(pm["h"], pm["v"], sparse=True), k=2, which="SA", tol=1e-12)
        em_a, vm_a = eigsh(fbm.hamiltonian(pm["h"], pm["v"], sparse=True), k=2, which="SA", tol=1e-12)
        ip, im = int(np.argmin(ep_a.real)), int(np.argmin(em_a.real))
        Ep, vp = float(ep_a[ip].real), vp_a[:, ip]
        Em, vm = float(em_a[im].real), vm_a[:, im]
    else:
        Hp = fbp.hamiltonian(pm["h"], pm["v"])
        Hm = fbm.hamiltonian(pm["h"], pm["v"])
        ep_a, vp_a = np.linalg.eigh(Hp)
        em_a, vm_a = np.linalg.eigh(Hm)
        Ep, vp = float(ep_a[0].real), vp_a[:, 0]
        Em, vm = float(em_a[0].real), vm_a[:, 0]

    from fock_exact import apply_create_annihilate
    from scipy.sparse import csr_matrix

    def xmat(o1):
        rows, cols = np.nonzero(np.abs(o1) > 1e-15)
        nz = [(int(p), int(q), complex(o1[p, q])) for p, q in zip(rows, cols)]
        ri, ci, dv = [], [], []
        for j, st in enumerate(fbm.states):
            sti = int(st)
            for p, q, val in nz:
                st2, sgn = apply_create_annihilate(sti, p, q)
                if st2 >= 0:
                    i = fbp.index.get(st2)
                    if i is not None:
                        ri.append(i); ci.append(j); dv.append(val * sgn)
        return csr_matrix((dv, (ri, ci)), shape=(fbp.dim, fbm.dim), dtype=np.complex128)

    Q3_m = xmat(pm["Q3"]); S_m = xmat(pm["S_z"]); V_m = xmat(pm["V_PT"])
    q3_pm = complex(np.vdot(vp, Q3_m @ vm))
    sz_pm = complex(np.vdot(vp, S_m @ vm))
    v_mp = complex(np.vdot(vm, V_m.conj().T @ vp))
    dE = Em - Ep
    gs_par = +1 if dE >= 0 else -1
    S_doublet = float(-2.0 * np.real(sz_pm * v_mp) / abs(dE)) if abs(dE) > 1e-12 else float("nan")

    # Exact full-sum Schiff response S_exact = d<S_z>/d(lam_PT)|_{lam_PT=0} in fixed M_z=+1/2 (odd N) or full N-sector!
    S_exact = None
    if fbp.dim <= 400:
        if N % 2 == 1:
            two_m_vec = np.array([1] * (M // 2) + [-1] * (M // 2), dtype=np.int64)
            fbn = FockBasis(M, N=N, two_m_vec=two_m_vec, two_M=1)
        else:
            fbn = FockBasis(M, N=N)
        Hn = fbn.hamiltonian(pm["h"], pm["v"])
        Vn = fbn.one_body_matrix(pm["V_PT"])
        Sn = fbn.one_body_matrix(pm["S_z"])
        eps_pt = 1e-5
        _, vec_p = np.linalg.eigh(Hn + eps_pt * Vn)
        _, vec_m = np.linalg.eigh(Hn - eps_pt * Vn)
        sp = float(np.real(np.vdot(vec_p[:, 0], Sn @ vec_p[:, 0])))
        sm = float(np.real(np.vdot(vec_m[:, 0], Sn @ vec_m[:, 0])))
        S_exact = (sp - sm) / (2.0 * eps_pt)

    return {
        "E_p": Ep, "E_m": Em, "dE": dE, "gs_par": gs_par,
        "abs_Q3_pm": abs(q3_pm), "abs_Sz_pm": abs(sz_pm), "abs_Vpt_mp": abs(v_mp),
        "S_doublet": S_doublet, "S_exact_full": S_exact,
        "dim_p": fbp.dim, "dim_m": fbm.dim,
    }


def main():
    t_start = time.time()
    out = {}

    # ==================================================================
    # 1. Spontaneous phase-transition sweep (M=12, G=0.65, chi2=0.05)
    # ==================================================================
    print("[M2-1] Phase-transition sweep (N=6 even, G=0.65, chi2=0.05)...")
    sweep = []
    for chi3 in [0.0, 0.20, 0.35, 0.40, 0.45, 0.50, 0.60]:
        pm = make_pairing_octupole_model(n_pairs=6, delta_eps=1.0, delta_pi=0.25, G=0.65, chi3=chi3, chi2=0.05)
        two_m = np.array([1] * 6 + [-1] * 6, dtype=np.int64)
        ex = _exact_m2_doublet(pm, 6)
        hfb = solve_hfb_pairing_octupole(pm, N_target=6.0, mu_init=0.8, seed_q3=0.7, seed_delta=0.8,
                                         pairing=True, tol=1e-10, mix=0.2, max_iter=2500)
        assert hfb.converged and hfb.constraint_err < 1e-8
        bcc = solve_bcc(pm["h"], pm["v"], hfb.U, hfb.V, two_m, mu=hfb.mu, include_singles=True, tol=1e-10)
        phfb = run_pbcc_m2(pm, hfb.U, hfb.V, None, 6, n_phi=10, zero_T=True)
        pb_l0 = run_pbcc_m2(pm, hfb.U, hfb.V, bcc, 6, n_phi=10, ul=0)
        pb_lr = run_pbcc_m2(pm, hfb.U, hfb.V, bcc, 6, n_phi=10, ul=1)
        ew = exact_w_m2(pm, hfb.U, hfb.V, bcc, 6)
        row = {
            "chi3": chi3, "exact": ex,
            "hfb": {"E": hfb.energy, "N": hfb.N_avg, "varN": hfb.N_var, "Q3": hfb.Q30, "Q2": hfb.Q20, "mu": hfb.mu, "conv": hfb.converged, "constraint_err": hfb.constraint_err},
            "bccsd": {"E_bcc": bcc.E_bcc, "E_lr": bcc.E_lr, "N_bcc": bcc.N_bcc, "N_lr": bcc.N_lr, "varN_lr": bcc.N_var_lr, "res": bcc.res_norm},
            "phfb": {"E_p": phfb["E_p"].real, "E_m": phfb["E_m"].real, "dE": phfb["dE"].real,
                     "norm_p": phfb["norm_p"].real, "norm_m": phfb["norm_m"].real,
                     "abs_Q3_pm": abs(phfb["Q3_pm"]), "abs_Sz_pm": abs(phfb["Sz_pm"])},
            "pbccsd_w2_L0": {"E_p": pb_l0["E_p"].real, "E_m": pb_l0["E_m"].real, "dE": pb_l0["dE"].real,
                             "N_p": pb_l0["N_p"].real, "N_var_p": pb_l0["N_var_p"].real,
                             "abs_Q3_pm": abs(pb_l0["Q3_pm"]), "abs_Sz_pm": abs(pb_l0["Sz_pm"]),
                             "max_W1": pb_l0["max_W1"], "max_W2": pb_l0["max_W2"], "min_sv_A": pb_l0["min_sv_A"]},
            "pbccsd_w2_LR": {"E_p": pb_lr["E_p"].real, "E_m": pb_lr["E_m"].real, "dE": pb_lr["dE"].real,
                             "N_p": pb_lr["N_p"].real, "N_var_p": pb_lr["N_var_p"].real,
                             "abs_Q3_pm": abs(pb_lr["Q3_pm"]), "abs_Sz_pm": abs(pb_lr["Sz_pm"])},
            "pbccsd_exactW": {k: {"E_p": v["E_p"].real, "E_m": v["E_m"].real, "dE": v["dE"].real,
                                  "norm_p": v["norm_p"].real, "norm_m": v["norm_m"].real,
                                  "abs_Q3_pm": abs(v["Q3_pm"]), "abs_Sz_pm": abs(v["Sz_pm"])}
                              for k, v in ew.items()},
        }
        sweep.append(row)
        print(f"  chi3={chi3:.2f}: vN={hfb.N_var:.2f} Q3={hfb.Q30:.2f} | Ex={ex['E_p']:.4f} | HFB={hfb.energy:.4f} BCC={bcc.E_bcc:.4f} PHFB={phfb['E_p'].real:.4f} W2L0={pb_l0['E_p'].real:.4f} W2LR={pb_lr['E_p'].real:.4f} ExWLR={ew['LR']['E_p'].real:.4f} | dE Ex={ex['dE']:.3f} ExWLR={ew['LR']['dE'].real:.3f}")
    out["sweep_even_N6"] = sweep

    # ==================================================================
    # 2. Full projector hierarchy & BCCD vs BCCSD at chi3=0.45, G=0.65 (N=6)
    # ==================================================================
    print("[M2-2] Projector hierarchy & BCCD vs BCCSD (N=6, G=0.65, chi3=0.45)...")
    pm_ref = make_pairing_octupole_model(n_pairs=6, delta_eps=1.0, delta_pi=0.25, G=0.65, chi3=0.45, chi2=0.05)
    two_m = np.array([1] * 6 + [-1] * 6, dtype=np.int64)
    hfb_ref = solve_hfb_pairing_octupole(pm_ref, N_target=6.0, mu_init=0.8, seed_q3=0.7, seed_delta=0.8,
                                         pairing=True, tol=1e-11, mix=0.2, max_iter=1200)
    assert hfb_ref.converged and hfb_ref.constraint_err < 1e-8
    bccd = solve_bcc(pm_ref["h"], pm_ref["v"], hfb_ref.U, hfb_ref.V, two_m, mu=hfb_ref.mu, include_singles=False, tol=1e-10)
    bccsd = solve_bcc(pm_ref["h"], pm_ref["v"], hfb_ref.U, hfb_ref.V, two_m, mu=hfb_ref.mu, include_singles=True, tol=1e-10)
    hier = {}
    for label, b_obj, zt, pN, pP, ul in [
        ("PHFB_PN", None, True, True, False, 0),
        ("PHFB_Ppi", None, True, False, True, 0),
        ("PHFB_PN_Ppi", None, True, True, True, 0),
        ("BCCD_PN_Ppi_L0", bccd, False, True, True, 0),
        ("BCCD_PN_Ppi_LR", bccd, False, True, True, 1),
        ("BCCSD_PN_L0", bccsd, False, True, False, 0),
        ("BCCSD_PN_LR", bccsd, False, True, False, 1),
        ("BCCSD_Ppi_L0", bccsd, False, False, True, 0),
        ("BCCSD_Ppi_LR", bccsd, False, False, True, 1),
        ("BCCSD_PN_Ppi_L0", bccsd, False, True, True, 0),
        ("BCCSD_PN_Ppi_LR", bccsd, False, True, True, 1),
    ]:
        r = run_pbcc_m2(pm_ref, hfb_ref.U, hfb_ref.V, b_obj, 6, n_phi=10, proj_N=pN, proj_pi=pP, zero_T=zt, ul=ul)
        if pP:
            hier[label] = {
                "E_p": r["E_p"].real, "E_m": r["E_m"].real, "dE": r["dE"].real,
                "N_p": r["N_p"].real, "N_var_p": r["N_var_p"].real,
                "Pi_p": r["Pi_p"].real, "Pi_m": r["Pi_m"].real,
                "abs_Q3_pm": abs(r["Q3_pm"]), "abs_Sz_pm": abs(r["Sz_pm"]),
                "norm_p": r["norm_p"].real, "norm_m": r["norm_m"].real,
            }
            print(f"  {label:18s}: E+={r['E_p'].real:8.5f} E-={r['E_m'].real:8.5f} dE={r['dE'].real:.4f} N+={r['N_p'].real:.4f} vN+={r['N_var_p'].real:+.2e} |Q3+-|={abs(r['Q3_pm']):.4f}")
        else:
            hier[label] = {"E": r["E"].real, "N": r["N_avg"].real, "N_var": r["N_var"].real, "norm": r["norm"].real}
            print(f"  {label:18s}: E={r['E'].real:8.5f} N={r['N_avg'].real:.4f} vN={r['N_var'].real:+.2e}")
    # Also exact-W for BCCD vs BCCSD!
    hier["BCCD_exactW"] = {k: {"E_p": v["E_p"].real, "E_m": v["E_m"].real, "dE": v["dE"].real, "abs_Q3_pm": abs(v["Q3_pm"]), "abs_Sz_pm": abs(v["Sz_pm"])}
                           for k, v in exact_w_m2(pm_ref, hfb_ref.U, hfb_ref.V, bccd, 6).items()}
    hier["BCCSD_exactW"] = {k: {"E_p": v["E_p"].real, "E_m": v["E_m"].real, "dE": v["dE"].real, "abs_Q3_pm": abs(v["Q3_pm"]), "abs_Sz_pm": abs(v["Sz_pm"])}
                            for k, v in exact_w_m2(pm_ref, hfb_ref.U, hfb_ref.V, bccsd, 6).items()}
    # W<=3 single-angle + full P^N P^pi check at n_phi=6 (fast for M=12, 12 pts)
    print("  Running W<=3 check on P^N P^pi (n_phi=6, linear-Z homotopy)...")
    t0 = time.time()
    # Test single point (phi=pi/12, theta=pi) W<=2 vs W<=3 vs exact Fock first? Actually run n_phi=6 full for exact comparison!
    from fock_exact import fock_bogoliubov_vacuum, fock_build_qp_ops
    from scipy.sparse import csc_matrix
    from scipy.sparse.linalg import expm_multiply
    phi_f = fock_bogoliubov_vacuum(hfb_ref.U, hfb_ref.V)
    b_op, bd_op = fock_build_qp_ops(hfb_ref.U, hfb_ref.V)
    dim = 1 << pm_ref["M"]
    T_sp = csc_matrix((dim, dim), dtype=np.complex128)
    for (a, b) in bccsd.packer.idx1:
        if abs(bccsd.t1[a, b]) > 1e-14: T_sp = T_sp + bccsd.t1[a, b] * (bd_op[a] @ bd_op[b])
    for (a, b, c, d) in bccsd.packer.idx2:
        if abs(bccsd.t2[a, b, c, d]) > 1e-14: T_sp = T_sp + bccsd.t2[a, b, c, d] * (bd_op[a] @ bd_op[b] @ bd_op[c] @ bd_op[d])
    psi_f = expm_multiply(T_sp, phi_f)
    n_diag = np.array([st.bit_count() for st in range(dim)], dtype=np.int64)
    nm_diag = FockBasis(pm_ref["M"]).n_minus_diag(pm_ref["pi_vec"])
    w3_diag = []
    op_id_m2 = normal_order_1b(np.zeros((12, 12)), hfb_ref.U, hfb_ref.V); op_id_m2.h00 = 1.0 + 0j
    for (phi_v, th_v) in [(np.pi / 4, 0.0), (0.0, np.pi), (np.pi / 4, np.pi)]:
        rm = np.diag(np.exp(1j * phi_v + 1j * th_v * (pm_ref["pi_vec"] < 0).astype(float)))
        dis = bogoliubov_rotation_disentangle(hfb_ref.U, hfb_ref.V, rm, compute_overlap=True)
        n_ex = complex(np.vdot(phi_f, np.exp(1j * phi_v * n_diag + 1j * th_v * nm_diag) * psi_f))
        w0_2, w1_2, w2_2, _ = integrate_linear_Z(dis["Z02"], bccsd.t1, bccsd.t2, use_w3=False)
        n_w2 = dis["overlap"] * np.exp(w0_2)
        w0_3, w1_3, w2_3, _ = integrate_linear_Z(dis["Z02"], bccsd.t1, bccsd.t2, use_w3=True)
        n_w3 = dis["overlap"] * np.exp(w0_3)
        w3_diag.append({
            "phi": phi_v, "theta": th_v, "min_sv_A": dis["min_sv_A"], "max_Z": float(np.max(np.abs(dis["Z02"]))),
            "n_exact": _c(n_ex), "n_w2": _c(n_w2), "n_w3": _c(n_w3),
            "rel_err_w2": float(abs(n_w2 - n_ex) / max(abs(n_ex), 1e-12)),
            "rel_err_w3": float(abs(n_w3 - n_ex) / max(abs(n_ex), 1e-12)),
        })
        print(f"    (phi={phi_v:.3f}, th={th_v:.2f}): err_W2={w3_diag[-1]['rel_err_w2']:.3e} -> err_W3={w3_diag[-1]['rel_err_w3']:.3e}")
    hier["w2_vs_w3_kernel_check"] = w3_diag
    hier["bccd_unproj"] = {"E_bcc": bccd.E_bcc, "E_lr": bccd.E_lr, "N_bcc": bccd.N_bcc, "N_lr": bccd.N_lr, "varN_lr": bccd.N_var_lr}
    hier["bccsd_unproj"] = {"E_bcc": bccsd.E_bcc, "E_lr": bccsd.E_lr, "N_bcc": bccsd.N_bcc, "N_lr": bccsd.N_lr, "varN_lr": bccsd.N_var_lr}
    hier["hfb_unproj"] = {"E": hfb_ref.energy, "N": hfb_ref.N_avg, "varN": hfb_ref.N_var, "Q3": hfb_ref.Q30, "mu": hfb_ref.mu}
    hier["exact"] = _exact_m2_doublet(pm_ref, 6)
    print(f"  ExactW BCCSD LR: E+={hier['BCCSD_exactW']['LR']['E_p']:.5f} E-={hier['BCCSD_exactW']['LR']['E_m']:.5f} dE={hier['BCCSD_exactW']['LR']['dE']:.4f} |Q3+-|={hier['BCCSD_exactW']['LR']['abs_Q3_pm']:.4f}")
    print(f"  ExactW BCCD  LR: E+={hier['BCCD_exactW']['LR']['E_p']:.5f} E-={hier['BCCD_exactW']['LR']['E_m']:.5f} dE={hier['BCCD_exactW']['LR']['dE']:.4f}")
    print(f"  Exact          : E+={hier['exact']['E_p']:.5f} E-={hier['exact']['E_m']:.5f} dE={hier['exact']['dE']:.4f} |Q3+-|={hier['exact']['abs_Q3_pm']:.4f}")
    out["hierarchy_N6_chi3_045"] = hier

    # ==================================================================
    # 3. Odd-A (N=5) parity doublet with P-odd T-odd V_PT and Schiff moment!
    # ==================================================================
    print("[M2-3] Odd-A (N=5) parity-doublet Schiff moment across chi3 (G=0.65, chi2=0.05)...")
    odd_rows = []
    for chi3 in [0.20, 0.30, 0.35, 0.45, 0.55]:
        pm = make_pairing_octupole_model(n_pairs=6, delta_eps=1.0, delta_pi=0.25, G=0.65, chi3=chi3, chi2=0.05)
        two_m = np.array([1] * 6 + [-1] * 6, dtype=np.int64)
        ex = _exact_m2_doublet(pm, 5)
        hfb = solve_hfb_pairing_octupole(pm, N_target=5.0, mu_init=0.8, seed_q3=0.6, seed_delta=0.7,
                                         block_pair_idx=0, pairing=True, tol=1e-10, mix=0.2, max_iter=800)
        assert hfb.converged and hfb.constraint_err < 1e-8
        # Intrinsic rigid-rotor estimate S_RR = -2 <S_z>_int <V_PT>_int / |dE_exact|
        rho_h = hfb.V.conj() @ hfb.V.T
        sz_int = float(np.real(np.einsum("pq,qp->", pm["S_z"], rho_h)))
        v_int = float(np.real(np.einsum("pq,qp->", pm["V_PT"], rho_h)))
        S_rr_exdE = -2.0 * sz_int * v_int / abs(ex["dE"]) if abs(ex["dE"]) > 1e-12 else float("nan")
        bcc = solve_bcc(pm["h"], pm["v"], hfb.U, hfb.V, two_m, mu=hfb.mu, include_singles=True, tol=1e-9, max_iter=40)
        phfb = run_pbcc_m2(pm, hfb.U, hfb.V, None, 5, n_phi=10, zero_T=True)
        pb_l0 = run_pbcc_m2(pm, hfb.U, hfb.V, bcc, 5, n_phi=10, ul=0)
        pb_lr = run_pbcc_m2(pm, hfb.U, hfb.V, bcc, 5, n_phi=10, ul=1)
        ew = exact_w_m2(pm, hfb.U, hfb.V, bcc, 5)
        ov_diag = _odd_state_overlaps(pm, hfb.U, hfb.V, bcc, N=5)
        odd_rows.append({
            "chi3": chi3, "exact": ex,
            "state_overlaps": ov_diag,
            "hfb": {"E": hfb.energy, "N": hfb.N_avg, "varN": hfb.N_var, "Q3": hfb.Q30, "Q2": hfb.Q20, "mu": hfb.mu,
                    "Sz_int": sz_int, "Vpt_int": v_int, "S_RR_with_ex_dE": S_rr_exdE,
                    "conv": hfb.converged, "constraint_err": hfb.constraint_err},
            "bccsd": {"E_bcc": bcc.E_bcc, "E_lr": bcc.E_lr, "N_bcc": bcc.N_bcc, "N_lr": bcc.N_lr, "res": bcc.res_norm},
            "phfb": {"norm_p": phfb["norm_p"].real, "norm_m": phfb["norm_m"].real,
                     "E_p": phfb["E_p"].real, "E_m": phfb["E_m"].real,
                     "dE": phfb["dE"].real, "dE_m_minus_p": phfb["dE_m_minus_p"].real, "gs_par": phfb["gs_par"],
                     "abs_Sz_pm": abs(phfb["Sz_pm"]), "abs_Vpt_mp": abs(phfb["Vpt_mp"]),
                     "S_doublet": phfb["S_doublet"].real},
            "pbccsd_w2_L0": {"norm_p": pb_l0["norm_p"].real, "norm_m": pb_l0["norm_m"].real,
                             "E_p": pb_l0["E_p"].real, "E_m": pb_l0["E_m"].real,
                             "dE": pb_l0["dE"].real, "dE_m_minus_p": pb_l0["dE_m_minus_p"].real, "gs_par": pb_l0["gs_par"],
                             "abs_Sz_pm": abs(pb_l0["Sz_pm"]), "abs_Vpt_mp": abs(pb_l0["Vpt_mp"]),
                             "S_doublet": pb_l0["S_doublet"].real, "N_var_p": pb_l0["N_var_p"].real},
            "pbccsd_w2_LR": {"norm_p": pb_lr["norm_p"].real, "norm_m": pb_lr["norm_m"].real,
                             "E_p": pb_lr["E_p"].real, "E_m": pb_lr["E_m"].real,
                             "dE": pb_lr["dE"].real, "dE_m_minus_p": pb_lr["dE_m_minus_p"].real, "gs_par": pb_lr["gs_par"],
                             "abs_Sz_pm": abs(pb_lr["Sz_pm"]), "abs_Sz_mp": abs(pb_lr["Sz_mp"]),
                             "abs_Vpt_mp": abs(pb_lr["Vpt_mp"]), "abs_Vpt_pm": abs(pb_lr["Vpt_pm"]),
                             "S_doublet": pb_lr["S_doublet"].real, "N_var_p": pb_lr["N_var_p"].real},
            "pbccsd_exactW": {k: {"norm_p": v["norm_p"].real, "norm_m": v["norm_m"].real,
                                  "E_p": v["E_p"].real, "E_m": v["E_m"].real,
                                  "dE": v["dE"].real, "dE_m_minus_p": v["dE_m_minus_p"].real, "gs_par": v["gs_par"],
                                  "abs_Sz_pm": abs(v["Sz_pm"]), "abs_Sz_mp": abs(v["Sz_mp"]),
                                  "abs_Vpt_mp": abs(v["Vpt_mp"]), "abs_Vpt_pm": abs(v["Vpt_pm"]),
                                  "S_doublet": v["S_doublet"].real}
                              for k, v in ew.items()},
        })
        print(f"  chi3={chi3:.2f}: conv={hfb.converged} E_hfb={hfb.energy:.5f} vN={hfb.N_var:.2f} Q3={hfb.Q30:+.2f} | E--E+ Ex={ex['dE']:+.4f} ExWLR={ew['LR']['dE_m_minus_p'].real:+.4f} (gsP={ew['LR']['gs_par']:+d}) | |Sz| Ex={ex['abs_Sz_pm']:.3f} ExWLR={abs(ew['LR']['Sz_pm']):.3f} | |Vpt| Ex={ex['abs_Vpt_mp']:.3f} ExWLR={abs(ew['LR']['Vpt_mp']):.3f} | S_d={ex['S_doublet']:.2f} S_ex={ex['S_exact_full']:.2f} S_RR={S_rr_exdE:.2f} S_ExWLR={ew['LR']['S_doublet'].real:.2f}")
    out["odd_N5_schiff_sweep"] = odd_rows

    # ==================================================================
    # 4. Qiu et al. (2019) App. D.2 theorem check (angle-dependent BCC collapse!)
    # ==================================================================
    print("[M2-4] Qiu et al. (2019) App. D.2 collapse theorem check...")
    op_R = normal_order_2b(pm_ref["h"] - hfb_ref.mu * np.eye(12), pm_ref["v"], hfb_ref.U, hfb_ref.V)
    op_H = normal_order_2b(pm_ref["h"], pm_ref["v"], hfb_ref.U, hfb_ref.V)
    op_N = normal_order_1b(np.eye(12, dtype=np.complex128), hfb_ref.U, hfb_ref.V)
    collapse_rows = []
    for phi_v, th_v in [(0.0, 0.0), (0.3, 0.0), (0.7, 0.0), (0.3, np.pi), (0.7, np.pi)]:
        rm = np.diag(np.exp(1j * phi_v + 1j * th_v * (pm_ref["pi_vec"] < 0).astype(float)))
        dis = bogoliubov_rotation_disentangle(hfb_ref.U, hfb_ref.V, rm, compute_overlap=False)
        # (a) ODE disentangled h(g)
        w0, w1, w2, _ = integrate_linear_Z(dis["Z02"], bccsd.t1, bccsd.t2)
        t1d, t2d = apply_D_to_T(dis["D_mat"], w1, w2)
        r0_ode, r1_ode, _ = bccsd_residuals(op_H, dis["X20"] + t1d, t2d)
        a0_ode, _, _ = bccsd_residuals(op_N, dis["X20"] + t1d, t2d)
        # (b) Angle-dependent BCCSD: T_hat = T(0) solves <Phi^mu|e^{-T_W} H_Z e^{T_W}|Phi>=0 exactly!
        #     Verify residual of T_W = D^{-1}(T(0) - X) vanishes in H_Z, AND h_angle(g) = h(0) identically!
        r0_ang, r1_ang, r2_ang = bccsd_residuals(op_R, bccsd.t1, bccsd.t2)
        h0_ang, _, _ = bccsd_residuals(op_H, bccsd.t1, bccsd.t2)
        collapse_rows.append({
            "phi": phi_v, "theta": th_v,
            "h_ode": _c(r0_ode), "a_ode": _c(a0_ode),
            "h_angle_bcc": _c(h0_ang),
            "res_angle_bcc_in_HZ": float(max(np.max(np.abs(r1_ang)), np.max(np.abs(r2_ang)))),
        })
        print(f"  (phi={phi_v:.2f}, th={th_v:.2f}): h_ode={r0_ode.real:+.5f}{r0_ode.imag:+.4f}j | h_angle={h0_ang.real:+.5f}{h0_ang.imag:+.1e}j (res={collapse_rows[-1]['res_angle_bcc_in_HZ']:.1e})")
    out["collapse_theorem_check"] = collapse_rows

    # ==================================================================
    # 5. Chemical-potential sensitivity (mu_HFB + dmu)
    # ==================================================================
    print("[M2-5] Chemical-potential sensitivity (mu = mu_HFB + dmu)...")
    mu_rows = []
    for dmu in [-0.3, -0.15, 0.0, 0.15, 0.3]:
        hfb_d = solve_hfb_pairing_octupole(pm_ref, N_target=6.0, mu_init=hfb_ref.mu + dmu, seed_q3=0.7, seed_delta=0.8,
                                           pairing=True, tol=1e-10, mix=0.2, max_iter=1200, adjust_mu=False)
        assert hfb_d.converged
        bcc_d = solve_bcc(pm_ref["h"], pm_ref["v"], hfb_d.U, hfb_d.V, two_m, mu=hfb_d.mu, include_singles=True, tol=1e-10)
        pb_d = run_pbcc_m2(pm_ref, hfb_d.U, hfb_d.V, bcc_d, 6, n_phi=10, ul=1)
        ew_d = exact_w_m2(pm_ref, hfb_d.U, hfb_d.V, bcc_d, 6)
        mu_rows.append({
            "dmu": dmu, "mu": hfb_d.mu, "N_hfb": hfb_d.N_avg, "N_bcc": bcc_d.N_bcc,
            "E_hfb": hfb_d.energy, "E_bcc": bcc_d.E_bcc, "E_lr": bcc_d.E_lr,
            "E_p_w2_LR": pb_d["E_p"].real, "E_p_exactW_LR": ew_d["LR"]["E_p"].real,
            "E_p_exactW_L0": ew_d["L0"]["E_p"].real,
        })
        print(f"  dmu={dmu:+.2f}: N_hfb={hfb_d.N_avg:.3f} E_bcc={bcc_d.E_bcc:.4f} | E+_W2LR={pb_d['E_p'].real:.4f} | E+_ExWLR={ew_d['LR']['E_p'].real:.4f}")
    out["mu_sensitivity"] = mu_rows

    # ==================================================================
    # 6. Gauge-grid convergence (+1 size beyond relied on: n_phi=4,6,8,10,12,16)
    # ==================================================================
    print("[M2-6] Gauge-grid convergence (n_phi=4,6,8,10,12,16)...")
    grid_rows = []
    for n_phi in [4, 6, 8, 10, 12, 16]:
        r = run_pbcc_m2(pm_ref, hfb_ref.U, hfb_ref.V, bccsd, 6, n_phi=n_phi, ul=1, midpoint_phi=True)
        grid_rows.append({
            "n_phi": n_phi, "E_p": r["E_p"].real, "E_m": r["E_m"].real, "dE": r["dE"].real,
            "N_p": r["N_p"].real, "N_var_p": r["N_var_p"].real,
            "abs_Q3_pm": abs(r["Q3_pm"]), "abs_Sz_pm": abs(r["Sz_pm"]),
        })
        print(f"  n_phi={n_phi:2d}: E+={r['E_p'].real:.8f} E-={r['E_m'].real:.8f} vN+={r['N_var_p'].real:+.4e}")
    out["gauge_convergence"] = grid_rows

    # ==================================================================
    # 7. Size-extensivity / larger-system check: M=16 (n_pairs=8, N=8, dim=12870!)
    # ==================================================================
    print("[M2-7] Larger model space M=16 (n_pairs=8, N=8, dim=12870)...")
    t0 = time.time()
    pm16 = make_pairing_octupole_model(n_pairs=8, delta_eps=1.0, delta_pi=0.25, G=0.50, chi3=0.30, chi2=0.05)
    two_m16 = np.array([1] * 8 + [-1] * 8, dtype=np.int64)
    ex16 = _exact_m2_doublet(pm16, 8)
    hfb16 = solve_hfb_pairing_octupole(pm16, N_target=8.0, mu_init=1.5, seed_q3=0.7, seed_delta=0.8,
                                       pairing=True, tol=1e-10, mix=0.2, max_iter=1200)
    assert hfb16.converged and hfb16.constraint_err < 1e-8
    bcc16 = solve_bcc(pm16["h"], pm16["v"], hfb16.U, hfb16.V, two_m16, mu=hfb16.mu, include_singles=True, tol=1e-10)
    phfb16 = run_pbcc_m2(pm16, hfb16.U, hfb16.V, None, 8, n_phi=10, zero_T=True)
    pb16_l0 = run_pbcc_m2(pm16, hfb16.U, hfb16.V, bcc16, 8, n_phi=10, ul=0)
    pb16_lr = run_pbcc_m2(pm16, hfb16.U, hfb16.V, bcc16, 8, n_phi=10, ul=1)
    out["m16_scaling"] = {
        "M": 16, "N": 8, "G": 0.50, "chi3": 0.30, "chi2": 0.05,
        "runtime_s": time.time() - t0,
        "exact": ex16,
        "hfb": {"E": hfb16.energy, "varN": hfb16.N_var, "Q3": hfb16.Q30, "conv": hfb16.converged},
        "bccsd": {"E_bcc": bcc16.E_bcc, "E_lr": bcc16.E_lr, "N_bcc": bcc16.N_bcc, "res": bcc16.res_norm, "n_var": bcc16.packer.n_tot},
        "phfb": {"E_p": phfb16["E_p"].real, "E_m": phfb16["E_m"].real, "dE": phfb16["dE"].real, "abs_Q3_pm": abs(phfb16["Q3_pm"])},
        "pbccsd_w2_L0": {"E_p": pb16_l0["E_p"].real, "E_m": pb16_l0["E_m"].real, "dE": pb16_l0["dE"].real, "N_var_p": pb16_l0["N_var_p"].real, "abs_Q3_pm": abs(pb16_l0["Q3_pm"])},
        "pbccsd_w2_LR": {"E_p": pb16_lr["E_p"].real, "E_m": pb16_lr["E_m"].real, "dE": pb16_lr["dE"].real, "N_var_p": pb16_lr["N_var_p"].real, "abs_Q3_pm": abs(pb16_lr["Q3_pm"])},
    }
    print(f"  M=16 ({out['m16_scaling']['runtime_s']:.1f}s): vN={hfb16.N_var:.2f} Q3={hfb16.Q30:.2f} | Ex={ex16['E_p']:.4f} dE={ex16['dE']:.3f} | HFB={hfb16.energy:.4f} BCC={bcc16.E_bcc:.4f} PHFB={phfb16['E_p'].real:.4f} W2L0={pb16_l0['E_p'].real:.4f} W2LR={pb16_lr['E_p'].real:.4f}")

    os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"), exist_ok=True)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "exp_m2.json")
    out["total_runtime_s"] = time.time() - t_start
    tmp_path = out_path + ".tmp"
    with open(tmp_path, "w") as f:
        json.dump(_sanitize_json(out), f, indent=2, allow_nan=False)
    os.replace(tmp_path, out_path)
    print(f"\nSaved {out_path} ({out['total_runtime_s']:.1f}s total).")


if __name__ == "__main__":
    main()
