#!/usr/bin/env python3
"""Supplementary 3D spherical (Model 1, M=12) verification suite saving data/m1_extra.json:
  1. Strong octupole-mixed odd-A (N=5, K^pi = 1/2^+-) 225Ra-like parity doublet with
     balanced P=+ and P=- projection norms (contrasting with the weak valence parity
     mixing regime in exp_m1.json [M1-2]), using full P^N P^J_{1/2,1/2} P^pi-BCCSD!
  2. Direct W<=2 vs W<=3 vs exact-Fock kernel overlap truncation check on Model 1
     (N=6, q3=1.8) across gauge, parity, and Euler angles.
"""
from __future__ import annotations

import json
import os
import sys
import time
import numpy as np
from scipy.linalg import expm
from scipy.sparse import csc_matrix, csr_matrix
from scipy.sparse.linalg import expm_multiply

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from models import make_model, shells_m12
from hfb import solve_hfb
from pbcc import solve_bcc
from pbcc_kernels import (
    compute_fast_kernels_m1, extract_doublet_from_kernels, exact_w_doublet_m1, integrate_linear_Z,
)
from fock_exact import FockBasis, exact_parity_doublet_spectrum, apply_create_annihilate, fock_bogoliubov_vacuum, fock_build_qp_ops
from qpalg import bogoliubov_rotation_disentangle


def _exact_m1_doublet(model, N: int, two_J: int, two_M: int) -> dict:
    spec = exact_parity_doublet_spectrum(model, N=N, two_M=two_M, max_states=16)
    gs = {}
    for par in (1, -1):
        sec = spec["sectors"][par]
        for i in range(len(sec["evals"])):
            if sec["two_J"][i] == two_J:
                gs[par] = (float(sec["evals"][i]), sec["evecs"][:, i], sec["basis"])
                break
    Ep, vp, fbp = gs[+1]
    Em, vm, fbm = gs[-1]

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

    Sz_pm = complex(np.vdot(vp, xmat(model.S_vec[0]) @ vm))
    Q1_pm = complex(np.vdot(vp, xmat(model.Q1[0]) @ vm))
    V_mp = complex(np.vdot(vm, xmat(model.V_PT).conj().T @ vp))
    dE = Em - Ep
    S_doub = float(-2.0 * np.real(Sz_pm * V_mp) / abs(dE)) if abs(dE) > 1e-12 else float("nan")

    two_m_vec = np.array([o.two_m for o in model.orbs], dtype=np.int64)
    fb_all = FockBasis(model.M, N=N, two_m_vec=two_m_vec, two_M=two_M)
    H_all = fb_all.hamiltonian(model.h, model.v)
    V_all = fb_all.one_body_matrix(model.V_PT)
    S_all = fb_all.one_body_matrix(model.S_vec[0])
    ev0, ec0 = np.linalg.eigh(H_all)
    idx0 = int(np.argmin(np.abs(ev0 - min(Ep, Em))))
    v0 = ec0[:, idx0]
    eps_pt = 1e-5
    _, ep = np.linalg.eigh(H_all + eps_pt * V_all)
    _, em = np.linalg.eigh(H_all - eps_pt * V_all)
    ip = int(np.argmax([abs(np.vdot(v0, ep[:, k])) for k in range(len(ev0))]))
    im = int(np.argmax([abs(np.vdot(v0, em[:, k])) for k in range(len(ev0))]))
    S_exact = float(((np.vdot(ep[:, ip], S_all @ ep[:, ip]) - np.vdot(em[:, im], S_all @ em[:, im])).real) / (2.0 * eps_pt))
    return {
        "E_p": Ep, "E_m": Em, "dE": dE, "gs_par": (+1 if dE >= 0 else -1),
        "abs_Sz_pm": abs(Sz_pm), "abs_Q1z_pm": abs(Q1_pm), "abs_Vpt_mp": abs(V_mp),
        "S_doublet": S_doub, "S_exact_full": S_exact,
    }


def main():
    t0 = time.time()
    out = {"odd_N5_balanced": [], "m1_w2_vs_w3_kernel_check": []}

    # 1. Odd-A (N=5, K^pi=1/2^+-) with strong valence s1/2-p1/2 octupole mixing!
    print("[M1-extra-1] Strong octupole-mixed odd-A (N=5, K^pi=1/2^+-) parity doublets...")
    eps_deg = {(0, 0, 1): 0.0, (0, 1, 1): 0.05, (0, 1, 3): 1.00, (0, 2, 3): 1.05}
    for cname, chi3_v, q3_t, seed_q3 in [
        ("chi3_025_q3_20", 0.25, 2.0, 1.2),
        ("chi3_035_free", 0.35, None, 1.5),
        ("chi3_040_free", 0.40, None, 1.5),
    ]:
        m5 = make_model(shells_m12(), eps_shells=eps_deg, G=0.25, chi2=0.15, chi3=chi3_v, normal_ordered_only=True)
        tm5 = np.array([o.two_m for o in m5.orbs], dtype=np.int64)
        ex = _exact_m1_doublet(m5, 5, two_J=1, two_M=1)
        hf = solve_hfb(m5, N_target=5.0, q3_target=q3_t, seed_q3=seed_q3, seed_q2=0.3, seed_delta=0.4,
                       block_two_m=1, pairing=True, tol=1e-10, mix=0.25, max_iter=500, fix_com=True)
        rho = hf.V.conj() @ hf.V.T
        sz_int = float(np.real(np.einsum("pq,qp->", m5.S_vec[0], rho)))
        v_int = float(np.real(np.einsum("pq,qp->", m5.V_PT, rho)))
        S_rr = -2.0 * (1.0 / 3.0) * sz_int * v_int / abs(ex["dE"]) if abs(ex["dE"]) > 1e-12 else float("nan")
        bc = solve_bcc(m5.h, m5.v, hf.U, hf.V, tm5, mu=hf.mu, lam1=hf.lam1, lam3=hf.lam3,
                       Q10=m5.Q1[0], Q30=m5.Q3[0], tol=1e-9, max_iter=40)
        k_ph = compute_fast_kernels_m1(m5, hf.U, hf.V, None, n_phi=8, n_beta=12, zero_T=True, two_K=1)
        k_w2 = compute_fast_kernels_m1(m5, hf.U, hf.V, bc, n_phi=8, n_beta=12, midpoint_phi=True, two_K=1)
        d_ph = extract_doublet_from_kernels(k_ph, 5, 1, 1, ul=0)
        d_l0 = extract_doublet_from_kernels(k_w2, 5, 1, 1, ul=0)
        d_lr = extract_doublet_from_kernels(k_w2, 5, 1, 1, ul=1)
        ew = exact_w_doublet_m1(m5, hf.U, hf.V, bc, 5, 1, 1, n_beta=12)

        def pack(d):
            return {
                "norm_p": float(np.real(d["plus"]["norm"])), "norm_m": float(np.real(d["minus"]["norm"])),
                "E_p": float(np.real(d["plus"]["E"])), "E_m": float(np.real(d["minus"]["E"])),
                "dE": float(np.real(d["dE"])),
                "abs_Sz_pm": float(abs(d["Sz_pm"])), "abs_Q1z_pm": float(abs(d["Q1z_pm"])),
                "abs_Vpt_mp": float(abs(d["Vpt_mp"])), "S_doublet": float(np.real(d["S_doublet"])),
            }

        row = {
            "name": cname, "chi3": chi3_v, "q3_target": q3_t,
            "eps_shells": {str(k): v for k, v in eps_deg.items()},
            "exact": ex,
            "hfb": {"E": hf.energy, "N": hf.N_avg, "varN": hf.N_var, "Q10": hf.Q10, "Q20": hf.Q20, "Q30": hf.Q30,
                    "Sz_int": sz_int, "Vpt_int": v_int, "S_RR_ex_dE": S_rr, "conv": hf.converged},
            "bccsd": {"E_bcc": bc.E_bcc, "E_lr": bc.E_lr, "N_bcc": bc.N_bcc, "res": bc.res_norm},
            "phfb": pack(d_ph),
            "w2_L0": pack(d_l0), "w2_LR": pack(d_lr),
            "w2_diag": {"min_sv_A": k_w2["min_sv_A"], "max_Z": k_w2["max_Z"], "n_blowup": k_w2["n_blowup"]},
            "exactW": {k: {kk: (float(np.real(vv)) if kk not in ("Sz_pm", "Sz_mp", "Q1z_pm", "Vpt_pm", "Vpt_mp") else float(abs(vv)))
                           for kk, vv in v.items()} for k, v in ew.items()},
        }
        out["odd_N5_balanced"].append(row)
        print(f"  [{cname}] Q3={hf.Q30:.2f} vN={hf.N_var:.2f} | PHFB norm=({d_ph['plus']['norm'].real:.3f},{d_ph['minus']['norm'].real:.3f})")
        print(f"     Ex   : 1/2+={ex['E_p']:.4f} 1/2-={ex['E_m']:.4f} dE={ex['dE']:+.4f} |Sz|={ex['abs_Sz_pm']:.4f} |Q1|={ex['abs_Q1z_pm']:.4f} |V|={ex['abs_Vpt_mp']:.4f} S_d={ex['S_doublet']:.2f} S_ex={ex['S_exact_full']:.2f}")
        print(f"     PHFB : 1/2+={d_ph['plus']['E'].real:.4f} 1/2-={d_ph['minus']['E'].real:.4f} |Sz|={abs(d_ph['Sz_pm']):.4f} |V|={abs(d_ph['Vpt_mp']):.4f} S_d={d_ph['S_doublet'].real:.2f} (S_RR={S_rr:.2f})")
        print(f"     ExWLR: 1/2+={ew['LR']['E_p'].real:.4f} 1/2-={ew['LR']['E_m'].real:.4f} dE={ew['LR']['dE'].real:+.4f} |Sz|={abs(ew['LR']['Sz_pm']):.4f} |Q1|={abs(ew['LR']['Q1z_pm']):.4f} |V|={abs(ew['LR']['Vpt_mp']):.4f} S_d={ew['LR']['S_doublet'].real:.2f} norm=({ew['LR']['norm_p'].real:.3f},{ew['LR']['norm_m'].real:.3f})")
        print(f"     W2L0 : 1/2+={d_l0['plus']['E'].real:.4f} 1/2-={d_l0['minus']['E'].real:.4f} blow={k_w2['n_blowup']}")

    # 2. Direct W<=2 vs W<=3 vs exact-Fock kernel check on Model 1 (N=6, q3=1.8)
    print("[M1-extra-2] W<=2 vs W<=3 vs exact-Fock kernel overlap check on Model 1 (N=6, q3=1.8)...")
    m6 = make_model(shells_m12(), G=0.35, chi2=0.10, chi3=0.20, normal_ordered_only=True)
    tm6 = np.array([o.two_m for o in m6.orbs], dtype=np.int64)
    hf6 = solve_hfb(m6, N_target=6.0, q3_target=1.8, seed_q3=0.8, seed_q2=0.4, seed_delta=0.5,
                    pairing=True, tol=1e-10, mix=0.3, fix_com=True)
    bc6 = solve_bcc(m6.h, m6.v, hf6.U, hf6.V, tm6, mu=hf6.mu, lam1=hf6.lam1, lam3=hf6.lam3,
                    Q10=m6.Q1[0], Q30=m6.Q3[0], tol=1e-10)
    phi_f = fock_bogoliubov_vacuum(hf6.U, hf6.V)
    bo, bdo = fock_build_qp_ops(hf6.U, hf6.V)
    dim = 1 << m6.M
    T_sp = csc_matrix((dim, dim), dtype=np.complex128)
    for (a, b) in bc6.packer.idx1:
        if abs(bc6.t1[a, b]) > 1e-14: T_sp = T_sp + bc6.t1[a, b] * (bdo[a] @ bdo[b])
    for (a, b, c, d) in bc6.packer.idx2:
        if abs(bc6.t2[a, b, c, d]) > 1e-14: T_sp = T_sp + bc6.t2[a, b, c, d] * (bdo[a] @ bdo[b] @ bdo[c] @ bdo[d])
    L_sp = csc_matrix((dim, dim), dtype=np.complex128)
    for (a, b) in bc6.packer.idx1:
        if abs(bc6.l1[a, b]) > 1e-14: L_sp = L_sp + bc6.l1[a, b] * (bo[b] @ bo[a])
    for (a, b, c, d) in bc6.packer.idx2:
        if abs(bc6.l2[a, b, c, d]) > 1e-14: L_sp = L_sp + bc6.l2[a, b, c, d] * (bo[d] @ bo[c] @ bo[b] @ bo[a])
    psi_f = expm_multiply(T_sp, phi_f)
    bra_f = expm_multiply(-T_sp.conj().T, phi_f + L_sp.conj().T @ phi_f)
    fb_full = FockBasis(m6.M)
    Jy_full = fb_full.one_body_matrix(m6.Jy, sparse=True).tocsc()
    n_diag = np.array([st.bit_count() for st in range(dim)], dtype=np.int64)
    nm_diag = fb_full.n_minus_diag(m6.pi_vec)

    for phi_v, th_v, beta_v in [
        (np.pi / 8.0, 0.0, 0.5),
        (3.0 * np.pi / 8.0, 0.0, 0.7),
        (3.0 * np.pi / 8.0, np.pi, 0.7),
    ]:
        rm = np.exp(1j * phi_v) * (expm(-1j * beta_v * m6.Jy) * np.exp(1j * th_v * (m6.pi_vec < 0).astype(float))[None, :])
        dis = bogoliubov_rotation_disentangle(hf6.U, hf6.V, rm, compute_overlap=True)
        Rpsi = np.exp(1j * phi_v * n_diag + 1j * th_v * nm_diag) * expm_multiply(-1j * beta_v * Jy_full, psi_f)
        n0_ex = complex(np.vdot(phi_f, Rpsi))
        nL_ex = complex(np.vdot(bra_f, Rpsi))
        w0_2, w1_2, w2_2, _ = integrate_linear_Z(dis["Z02"], bc6.t1, bc6.t2, use_w3=False)
        n0_w2 = dis["overlap"] * np.exp(w0_2)
        w0_3, w1_3, w2_3, _ = integrate_linear_Z(dis["Z02"], bc6.t1, bc6.t2, use_w3=True)
        n0_w3 = dis["overlap"] * np.exp(w0_3)
        # Also compute LR norm overlap for W<=2 and W<=3!
        from qpalg import apply_D_to_T, bivariational_expectation, QPOperator
        z2 = np.zeros((m6.M, m6.M), dtype=np.complex128)
        op_id = QPOperator(M=m6.M, h00=1.0 + 0j, h11=z2, h20=z2, h02=z2)
        t1d2, t2d2 = apply_D_to_T(dis["D_mat"], w1_2, w2_2)
        nL_w2 = n0_w2 * bivariational_expectation(op_id, (dis["X20"] + t1d2, t2d2), (bc6.l1, bc6.l2), (dis["X20"] + t1d2 - bc6.t1, t2d2 - bc6.t2))
        t1d3, t2d3 = apply_D_to_T(dis["D_mat"], w1_3, w2_3)
        nL_w3 = n0_w3 * bivariational_expectation(op_id, (dis["X20"] + t1d3, t2d3), (bc6.l1, bc6.l2), (dis["X20"] + t1d3 - bc6.t1, t2d3 - bc6.t2))
        row_k = {
            "phi": phi_v, "theta": th_v, "beta": beta_v,
            "min_sv_A": dis["min_sv_A"], "max_Z": float(np.max(np.abs(dis["Z02"]))),
            "rel_err_n0_w2": float(abs(n0_w2 - n0_ex) / max(abs(n0_ex), 1e-12)),
            "rel_err_n0_w3": float(abs(n0_w3 - n0_ex) / max(abs(n0_ex), 1e-12)),
            "rel_err_nL_w2": float(abs(nL_w2 - nL_ex) / max(abs(nL_ex), 1e-12)),
            "rel_err_nL_w3": float(abs(nL_w3 - nL_ex) / max(abs(nL_ex), 1e-12)),
        }
        out["m1_w2_vs_w3_kernel_check"].append(row_k)
        print(f"  (phi={phi_v:.3f}, th={th_v:.2f}, beta={beta_v:.2f}): n0 {row_k['rel_err_n0_w2']:.4f}->{row_k['rel_err_n0_w3']:.4f} | nL {row_k['rel_err_nL_w2']:.4f}->{row_k['rel_err_nL_w3']:.4f}")

    out["runtime_s"] = time.time() - t0
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "m1_extra.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} ({out['runtime_s']:.1f}s)")


if __name__ == "__main__":
    main()
