#!/usr/bin/env python3
"""Targeted verification script for Model 2 odd-A (N=5) Schiff response in the
fixed M_z=+1/2 sector (eliminating Kramers-partner sign ambiguity in S_exact_full),
corrected exact-W odd-A benchmarks at chi3=0.45 and 0.55 using the canonical
fock_bogoliubov_vacuum constructor, and a nonzero-Q3 direct Fock-space H_Z(g)
multi-symmetry collapse check (simultaneous U(1) + Z_2 breaking).

Writes submission/PC-007180/data/m2_odd_verified.json.
"""
from __future__ import annotations

import json
import os
import sys
import numpy as np
from scipy.linalg import expm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from models import make_pairing_octupole_model
from hfb import solve_hfb_pairing_octupole
from pbcc import solve_bcc
from pbcc_kernels import exact_w_m2, integrate_linear_Z
from fock_exact import FockBasis, fock_bogoliubov_vacuum, fock_build_qp_ops
from qpalg import (
    normal_order_2b, bccsd_residuals, bogoliubov_rotation_disentangle, apply_D_to_T,
)
from tests_verify import build_T_matrix


def main():
    out = {"odd_N5_twoM1": [], "collapse_nonzero_q3": None}

    # 1. Odd-A N=5 in fixed two_M=+1 sector + canonical exact-W at chi3=0.45, 0.55
    for chi3 in [0.20, 0.30, 0.35, 0.45, 0.55]:
        pm = make_pairing_octupole_model(n_pairs=6, delta_eps=1.0, delta_pi=0.25, G=0.65, chi3=chi3, chi2=0.05)
        tm = np.array([1] * 6 + [-1] * 6, dtype=np.int64)
        fb = FockBasis(pm["M"], N=5, two_m_vec=tm, two_M=1)
        H = fb.hamiltonian(pm["h"], pm["v"])
        S = fb.one_body_matrix(pm["S_z"])
        V = fb.one_body_matrix(pm["V_PT"])
        neg_mask = sum((1 << p) for p in range(pm["M"]) if pm["pi_vec"][p] < 0)
        P = np.array([1 if ((int(st) & neg_mask).bit_count() % 2 == 0) else -1 for st in fb.states])
        ev, ec = np.linalg.eigh(H)
        pg = int(np.round(np.real(np.vdot(ec[:, 0], P * ec[:, 0]))))
        s_sos = float(sum(
            2.0 * np.real(np.vdot(ec[:, 0], S @ ec[:, k]) * np.vdot(ec[:, k], V @ ec[:, 0])) / (ev[0] - ev[k])
            for k in range(1, len(ev))
        ))
        k_dub = next(
            k for k in range(1, len(ev))
            if int(np.round(np.real(np.vdot(ec[:, k], P * ec[:, k])))) == -pg
        )
        sm_d = np.vdot(ec[:, 0], S @ ec[:, k_dub])
        vm_d = np.vdot(ec[:, k_dub], V @ ec[:, 0])
        s_dub = float(2.0 * np.real(sm_d * vm_d) / (ev[0] - ev[k_dub]))
        eps_pt = 1e-5
        _, ep = np.linalg.eigh(H + eps_pt * V)
        _, em = np.linalg.eigh(H - eps_pt * V)
        s_fd = float((np.vdot(ep[:, 0], S @ ep[:, 0]) - np.vdot(em[:, 0], S @ em[:, 0])).real / (2.0 * eps_pt))
        row = {
            "chi3": chi3, "dim_twoM1": fb.dim, "gs_par": pg,
            "E_gs": float(ev[0]), "E_opp": float(ev[k_dub]), "dE_opp_minus_gs": float(ev[k_dub] - ev[0]),
            "abs_Sz_dub": float(abs(sm_d)), "abs_Vpt_dub": float(abs(vm_d)),
            "S_doublet": s_dub, "S_SOS": s_sos, "S_finite_eps": s_fd,
            "doublet_fraction": float(s_dub / s_sos) if abs(s_sos) > 1e-6 else None,
        }
        if chi3 in (0.45, 0.55):
            hf = solve_hfb_pairing_octupole(pm, N_target=5.0, mu_init=0.8, seed_q3=0.6, seed_delta=0.7,
                                            block_pair_idx=0, pairing=True, tol=1e-10, mix=0.2, max_iter=800)
            assert hf.converged and hf.constraint_err < 1e-8
            bc = solve_bcc(pm["h"], pm["v"], hf.U, hf.V, tm, mu=hf.mu, include_singles=True, tol=1e-10, max_iter=40)
            ew = exact_w_m2(pm, hf.U, hf.V, bc, 5)
            row["hfb_varN"] = float(hf.N_var)
            row["hfb_Q3"] = float(hf.Q30)
            row["exactW_canonical"] = {
                k: {
                    kk: (int(v[kk]) if kk == "gs_par" else (float(abs(v[kk])) if kk in ("Sz_pm", "Sz_mp", "Q3_pm", "Q3_mp", "Vpt_pm", "Vpt_mp") else float(np.real(v[kk]))))
                    for kk in v
                }
                for k, v in ew.items()
            }
        out["odd_N5_twoM1"].append(row)
        print(f"chi3={chi3:.2f}: gs_P={pg:+d} S_d={s_dub:+.6f} S_SOS={s_sos:+.6f} S_fd={s_fd:+.6f}")

    # 2. Direct H_Z(g) collapse check WITH simultaneous U(1) (varN > 0) AND Z_2 (Q3 > 0) breaking!
    pm_c = make_pairing_octupole_model(n_pairs=3, delta_eps=1.0, delta_pi=0.25, G=0.80, chi3=0.90, chi2=0.10)
    M = pm_c["M"]
    tm_c = np.array([1] * 3 + [-1] * 3, dtype=np.int64)
    hf_c = solve_hfb_pairing_octupole(pm_c, N_target=4.0, mu_init=0.8, seed_q3=0.8, seed_delta=0.9,
                                      pairing=True, tol=1e-11, mix=0.2, max_iter=800)
    bc_c = solve_bcc(pm_c["h"], pm_c["v"], hf_c.U, hf_c.V, tm_c, mu=hf_c.mu, include_singles=True, tol=1e-12)
    op_H = normal_order_2b(pm_c["h"], pm_c["v"], hf_c.U, hf_c.V)
    fb_c = FockBasis(M)
    H_f = fb_c.hamiltonian(pm_c["h"], pm_c["v"], sparse=False)
    HR_f = fb_c.hamiltonian(pm_c["h"] - hf_c.mu * np.eye(M), pm_c["v"], sparse=False)
    betas, bds = fock_build_qp_ops(hf_c.U, hf_c.V)
    phi = fock_bogoliubov_vacuum(hf_c.U, hf_c.V)
    c_rows = []
    for phi_v, th_v in [(0.0, 0.0), (0.35, 0.0), (0.70, 0.0), (0.0, np.pi), (0.35, np.pi), (0.70, np.pi)]:
        rm = np.diag(np.exp(1j * phi_v + 1j * th_v * (pm_c["pi_vec"] < 0).astype(float)))
        dis = bogoliubov_rotation_disentangle(hf_c.U, hf_c.V, rm, compute_overlap=True)
        Z_f = sum(0.5 * dis["Z02"][a, b] * (betas[a] @ betas[b]).toarray() for a in range(M) for b in range(M))
        eZ = expm(Z_f); emZ = expm(-Z_f)
        HZ_f = eZ @ HR_f @ emZ
        H_Z_only = eZ @ H_f @ emZ
        D_inv = np.linalg.inv(dis["D_mat"])
        tw1, tw2 = apply_D_to_T(D_inv, bc_c.t1 - dis["X20"], bc_c.t2)
        TW_f = build_T_matrix(tw1, tw2, bds).toarray()
        v_ang = expm(-TW_f) @ HZ_f @ expm(TW_f) @ phi
        vH_ang = expm(-TW_f) @ H_Z_only @ expm(TW_f) @ phi
        h_ang = complex(np.vdot(phi, vH_ang))
        r1_ang = max(abs(np.vdot(bds[a] @ bds[b] @ phi, v_ang)) for a in range(M) for b in range(a + 1, M))
        r2_ang = max(abs(np.vdot(bds[a] @ bds[b] @ bds[c] @ bds[d] @ phi, v_ang))
                     for a in range(M) for b in range(a + 1, M) for c in range(b + 1, M) for d in range(c + 1, M))
        w0, w1, w2, _ = integrate_linear_Z(dis["Z02"], bc_c.t1, bc_c.t2, n_steps=32)
        t1d, t2d = apply_D_to_T(dis["D_mat"], w1, w2)
        h_ode, r1_ode, _ = bccsd_residuals(op_H, dis["X20"] + t1d, t2d)
        c_rows.append({
            "phi": phi_v, "theta": th_v,
            "h_angle_re": float(h_ang.real), "h_angle_im": float(h_ang.imag),
            "r1_angle_HZ": float(r1_ang), "r2_angle_HZ": float(r2_ang),
            "h_ode_re": float(h_ode.real), "h_ode_im": float(h_ode.imag),
            "abs_h_ode_minus_h0": float(abs(h_ode - bc_c.E_bcc)),
            "max_r1_ode": float(np.max(np.abs(r1_ode))),
        })
    out["collapse_nonzero_q3"] = {
        "M": M, "N": 4, "G": 0.80, "chi3": 0.90, "chi2": 0.10,
        "hfb_varN": hf_c.N_var, "hfb_Q3": hf_c.Q30, "E_bcc": bc_c.E_bcc, "rows": c_rows,
    }
    print(f"collapse nonzero Q3: varN={hf_c.N_var:.4f}, Q3={hf_c.Q30:.4f}, E_bcc={bc_c.E_bcc:.6f}")
    for r in c_rows:
        print(f"  (phi={r['phi']:.2f}, th={r['theta']:.2f}): h_ang={r['h_angle_re']:+.6f}{r['h_angle_im']:+.1e}j (r1={r['r1_angle_HZ']:.1e}, r2={r['r2_angle_HZ']:.1e}) | h_ode={r['h_ode_re']:+.6f}{r['h_ode_im']:+.4f}j")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "m2_odd_verified.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
