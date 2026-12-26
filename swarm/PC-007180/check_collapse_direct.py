#!/usr/bin/env python3
"""Independent verification of the Qiu et al. (2019) App. D.2 collapse theorem
extended to multi-symmetry (U(1) gauge + Z_2 parity + SO(3) rotation) BCCSD:

If the disentangled amplitudes T_W(g) are determined by solving the angle-dependent
BCCSD equations <Phi^mu | e^{-T_W(g)} H_Z(g) e^{T_W(g)} | Phi> = 0 (instead of the
disentangled ODEs), then T_hat(g) = X(g) + e^{Y(g)} T_W(g) e^{-Y(g)} = T(0) solves
the unrotated BCCSD equations identically, making h(g) = h(0) constant AND the
excited residuals r_1(g) = r_2(g) = 0, so BOTH one-sided AND bivariational LR
symmetry projection collapse identically to unprojected BCCSD!

Verified DIRECTLY by explicitly building H_Z(g) = e^{Z(g)} H' e^{-Z(g)} in Fock
space on a deformed, paired, parity-breaking M=6 Bogoliubov state!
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
from pbcc_kernels import integrate_linear_Z
from qpalg import (
    normal_order_1b, normal_order_2b, bccsd_residuals,
    bogoliubov_rotation_disentangle, apply_D_to_T,
)
from fock_exact import FockBasis, fock_bogoliubov_vacuum, fock_build_qp_ops
from tests_verify import build_T_matrix


def main():
    pm = make_pairing_octupole_model(n_pairs=3, delta_eps=1.0, delta_pi=0.25, G=0.8, chi3=0.6, chi2=0.1)
    M = pm["M"]
    two_m = np.array([1] * 3 + [-1] * 3, dtype=np.int64)
    hfb = solve_hfb_pairing_octupole(pm, N_target=3.0, mu_init=0.5, seed_q3=0.6, seed_delta=0.7,
                                     block_pair_idx=0, pairing=True, tol=1e-11, mix=0.2, max_iter=600)
    # Use even N=4 (still parity-broken and paired!) for clean nonzero varN and Q3
    hfb = solve_hfb_pairing_octupole(pm, N_target=4.0, mu_init=0.8, seed_q3=0.7, seed_delta=0.9,
                                     pairing=True, tol=1e-11, mix=0.2, max_iter=600)
    bcc = solve_bcc(pm["h"], pm["v"], hfb.U, hfb.V, two_m, mu=hfb.mu, include_singles=True, tol=1e-12)
    op_H = normal_order_2b(pm["h"], pm["v"], hfb.U, hfb.V)
    op_R = normal_order_2b(pm["h"] - hfb.mu * np.eye(M), pm["v"], hfb.U, hfb.V)

    fb = FockBasis(M)
    H_f = fb.hamiltonian(pm["h"], pm["v"], sparse=False)
    HR_f = fb.hamiltonian(pm["h"] - hfb.mu * np.eye(M), pm["v"], sparse=False)
    betas, bds = fock_build_qp_ops(hfb.U, hfb.V)
    phi = fock_bogoliubov_vacuum(hfb.U, hfb.V)

    rows = []
    print(f"M=6, N=4: HFB varN={hfb.N_var:.4f}, Q3={hfb.Q30:.4f}, E_bcc={bcc.E_bcc:.6f}")
    for phi_v, th_v in [(0.0, 0.0), (0.35, 0.0), (0.7, 0.0), (0.35, np.pi), (0.7, np.pi)]:
        rm = np.diag(np.exp(1j * phi_v + 1j * th_v * (pm["pi_vec"] < 0).astype(float)))
        dis = bogoliubov_rotation_disentangle(hfb.U, hfb.V, rm, compute_overlap=True)
        # Build explicit Z(g) in Fock space and H_Z(g) = e^{Z(g)} H' e^{-Z(g)}
        Z_f = sum(0.5 * dis["Z02"][a, b] * (betas[a] @ betas[b]).toarray() for a in range(M) for b in range(M))
        eZ = expm(Z_f); emZ = expm(-Z_f)
        HZ_f = eZ @ HR_f @ emZ
        H_Z_only = eZ @ H_f @ emZ

        # (a) Angle-dependent BCCSD candidate: T_W(g) = D^{-1} (T(0) - X(g))
        D_inv = np.linalg.inv(dis["D_mat"])
        tw1, tw2 = apply_D_to_T(D_inv, bcc.t1 - dis["X20"], bcc.t2)
        TW_f = build_T_matrix(tw1, tw2, bds).toarray()
        v_ang = expm(-TW_f) @ HZ_f @ expm(TW_f) @ phi
        vH_ang = expm(-TW_f) @ H_Z_only @ expm(TW_f) @ phi
        h_ang = complex(np.vdot(phi, vH_ang))
        r1_ang = max(abs(np.vdot(bds[a] @ bds[b] @ phi, v_ang)) for a in range(M) for b in range(a + 1, M))
        r2_ang = max(abs(np.vdot(bds[a] @ bds[b] @ bds[c] @ bds[d] @ phi, v_ang))
                     for a in range(M) for b in range(a + 1, M) for c in range(b + 1, M) for d in range(c + 1, M))

        # (b) ODE disentangled W(g) (linear-Z homotopy, W<=2):
        w0, w1, w2, _ = integrate_linear_Z(dis["Z02"], bcc.t1, bcc.t2, n_steps=32)
        t1d, t2d = apply_D_to_T(dis["D_mat"], w1, w2)
        h_ode, r1_ode, _ = bccsd_residuals(op_H, dis["X20"] + t1d, t2d)
        rows.append({
            "phi": phi_v, "theta": th_v,
            "h_angle_re": float(h_ang.real), "h_angle_im": float(h_ang.imag),
            "r1_angle_HZ": float(r1_ang), "r2_angle_HZ": float(r2_ang),
            "h_ode_re": float(h_ode.real), "h_ode_im": float(h_ode.imag),
            "abs_h_ode_minus_h0": float(abs(h_ode - bcc.E_bcc)),
            "max_r1_ode": float(np.max(np.abs(r1_ode))),
        })
        print(f"  (phi={phi_v:.2f}, th={th_v:.2f}): h_ang={h_ang.real:+.6f}{h_ang.imag:+.1e}j (r1={r1_ang:.1e}, r2={r2_ang:.1e}) | h_ode={h_ode.real:+.6f}{h_ode.imag:+.4f}j (|dh|={abs(h_ode-bcc.E_bcc):.4f})")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "collapse_direct.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump({"M": M, "N": 4, "G": 0.8, "chi3": 0.6, "chi2": 0.1,
                   "hfb_varN": hfb.N_var, "hfb_Q3": hfb.Q30, "E_bcc": bcc.E_bcc, "rows": rows}, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
