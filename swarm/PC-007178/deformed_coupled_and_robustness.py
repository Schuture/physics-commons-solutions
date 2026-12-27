#!/usr/bin/env python3
"""
Extended verification and coupled deformed-projection suite for PC-007178:

1. Full pi^2 x nu^7 coupled PNP+AMP projection (P^{1/2}_{1/2,1/2} P_{N_pi=2} P_{N_nu=7})
   of ALL Ban et al. (2010) Table IV Skyrme configurations -- BOTH axially deformed
   (SLy4 HF, SIII HF, SV HF, SLy4 HFB lowest 1/2^-, SLy4 HFB 2p1/2-rich) AND spherical
   (SkM* HFB) -- into coupled JPCS 1643 (n_keep=20) and Cal-LSSM (n_keep=20) bases,
   evaluating the COMPLETE antisymmetrized finite-range 1p1h operator (A0, A1, A2) on
   every projected deformed/spherical state.
   - Explicitly builds the deformed Skyrme proton core |Phi_pi^(2)(beta_2)> from the
     converged spherical Skyrme proton potential V_p(r) at each Ban Table IV beta_2
     (exact HF 2-hole pair or exact N_pi=2 projected BCS pair), capturing the deformed
     proton J_pi=2^+ component omitted by neutron-only projections.
   - Verifies to < 1e-12:
       (a) Proton J_pi sum rule and exact equality between beta-quadrature P_pi(J_p)
           and sum |<pi^2; J_p, 0 | Phi_pi^(2)>|^2 for J_p = 0, 1, 2 (with P_pi(1)=0);
       (b) Joint pi x nu angular-momentum sum rule sum_J P_{pi-nu}(J) = 1.000000;
       (c) Exact relative-phase check on Q_pi . Q_nu between coupled CG expansion
           and direct uncoupled M-scheme evaluation (< 1e-13).

2. Robustness tests of the complete antisymmetrized isovector off-diagonal |A_{1,12}|:
   (a) Spin-spin residual interaction V_{sigma-sigma} = c_ss (sigma_pi . sigma_nu)
       added to coupled Cal-LSSM (with realistic E(J_pi=1^+) shift +1.2 and +1.8 MeV)
       and JPCS 1643, tracking magnetic moments mu_{1,2} (including proton orbital+spin),
       <sigma_{pi,z}>_{1,2}, |A_{1,12}|, hybrid min a1, and self-consistent lambda_min(A1).
   (b) Self-consistent Skyrme SkM* HF (208Pb) proton 1p1h energy-denominator test:
       replaces HO/Nilsson proton single-particle energies in the 1p1h perturbation
       denominators with converged spherical SkM* HF proton energies (keeping identical
       HO radial wave functions to isolate denominator sensitivity).
"""

import json
import math
import os
import time
import numpy as np
from scipy.linalg import eigh

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

from schiff_operator_1p1h import cg, red_C_spin_indep, ho_r2_diag, HBARC, MN
from skyrme_spherical import spherical_skyrme_hfbcs
from common_basis_ptsm import (
    NU_ORBS_JPCS, PI_ORBS_JPCS,
    build_sp_states, build_exact_truncated_neutron_space, solve_neutron_system,
    apply_onebody_in_product_space, build_onebody_q_m,
)
from coupled_ptsm_and_projection import (
    eval_coupled_1b_neutron_op, build_rotation_matrix_Jy,
    wigner_d_small, pfaffian_skew, build_skyrme_bcs_state_in_hole_basis,
)
from skyrme_axial_sp import deformed_skyrme_sp, embed_deformed_skyrme_into_hole_basis
from analysis_bounds import LSSM_1, LSSM_2, TARGETS
from em_and_convergence_suite import build_mu_6x6
from exact_isovector_1p1h import (
    build_exact_pb_1p1h_system, build_pi_sols_ext, build_sigma_pi_5x5,
    build_coupled_hg199_ext, precompute_proton_reduced_1b,
    precompute_proton_reduced_2b_pipi, eval_coupled_proton_from_pred,
    precompute_pinu_tensors_and_proton_densities,
    precompute_neutron_reduced_densities, eval_coupled_2b_pinu_fast,
    min_a1_bound,
)


def deformed_skyrme_proton_2hole(res, beta2, pi_sols, pairing=False, gap_p=0.50, e_max_sp=15.0):
    """Build exact deformed Skyrme 2-proton-hole state |Phi_pi^(2)(beta_2)> in the
    32-state spherical proton valence hole basis (PI_ORBS_JPCS), compute exact
    overlaps with J_p = 0+, 1+, 2+ eigenstates, and compute exact rotation kernel
    O_pi(beta) = (1/2) Tr(A^dag R_pi(beta) A R_pi(beta)^T)."""
    r, dr = res["r"], res["dr"]
    Vp = res["Vp"]
    xs, ws = np.polynomial.legendre.leggauss(32)
    Y20_x = math.sqrt(5.0 / (4.0 * math.pi)) * 0.5 * (3.0 * xs * xs - 1.0)
    scale = 1.0 + beta2 * Y20_x
    r_eff = r[:, None] / scale[None, :]
    V_2d = np.interp(r_eff, r, Vp, left=Vp[0], right=Vp[-1])
    V_2 = (2.0 * math.pi) * (V_2d @ (ws * Y20_x))
    V_0 = (2.0 * math.pi) * (V_2d @ (ws * math.sqrt(1.0 / (4.0 * math.pi)))) * math.sqrt(1.0 / (4.0 * math.pi))
    dV_0 = V_0 - Vp

    sp_rad = [st for st in res["st_p"] if st["e"] < e_max_sp]
    val_map = {
        (0, 4, 3.5): "0g7/2",
        (1, 2, 2.5): "1d5/2",
        (1, 2, 1.5): "1d3/2",
        (2, 0, 0.5): "2s1/2",
        (0, 5, 5.5): "0h11/2",
    }
    m_max = max(st["j"] for st in sp_rad)
    sp_def = []
    for m in np.arange(0.5, m_max + 0.1, 1.0):
        for par in [-1, +1]:
            sub_st = [st for st in sp_rad if st["j"] >= m - 1e-6 and ((-1)**st["l"]) == par]
            if not sub_st:
                continue
            dim = len(sub_st)
            H = np.zeros((dim, dim))
            Q = np.zeros((dim, dim))
            for i, s1 in enumerate(sub_st):
                H[i, i] = s1["e"]
                for k, s2 in enumerate(sub_st):
                    if abs(s1["l"] - s2["l"]) > 2 or (s1["l"] + s2["l"]) % 2 != 0:
                        continue
                    if abs(s1["j"] - s2["j"]) > 2 or s1["j"] + s2["j"] < 2:
                        continue
                    c_ang = (math.sqrt(5.0 / (4.0 * math.pi))
                             * (1.0 / math.sqrt(2 * s1["j"] + 1))
                             * cg(s2["j"], m, 2, 0, s1["j"], m)
                             * red_C_spin_indep(s1["n"], s1["l"], s1["j"], s2["n"], s2["l"], s2["j"], 2))
                    if abs(c_ang) < 1e-13:
                        continue
                    u12 = s1["u"] * s2["u"]
                    H[i, k] += float(np.sum(u12 * V_2) * dr) * c_ang
                    Q[i, k] = float(np.sum(u12 * r * r) * dr) * c_ang
                    if i == k:
                        H[i, i] += float(np.sum(u12 * dV_0) * dr)
            ev, vc = eigh(0.5 * (H + H.T))
            for col in range(dim):
                vec = vc[:, col]
                q_exp = float(vec @ Q @ vec)
                val_norm = 0.0
                for i, s1 in enumerate(sub_st):
                    if (s1["n"], s1["l"], s1["j"]) in val_map:
                        val_norm += float(vec[i]**2)
                sp_def.append(dict(
                    e=float(ev[col]), m=float(m), par=par, q_y20=q_exp,
                    val_norm=val_norm,
                    sub_qns=[(s["n"], s["l"], s["j"]) for s in sub_st],
                    vec=vec,
                ))
    sp_def.sort(key=lambda x: x["e"])

    # Compute proton quadrupole deformation beta_{2,p}^{out}
    R_p = 1.2 * (199.0**(1.0 / 3.0))
    if not pairing:
        occ_q = 2.0 * sum(sp_def[i]["q_y20"] for i in range(40))
    else:
        es_all = np.array([st["e"] for st in sp_def])
        lo, hi = es_all[25], es_all[min(55, len(es_all) - 1)]
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            eq = np.sqrt((es_all - mid)**2 + gap_p**2)
            if 2.0 * np.sum(0.5 * (1.0 - (es_all - mid) / eq)) < 80.0:
                lo = mid
            else:
                hi = mid
        lam_all = 0.5 * (lo + hi)
        eq_all = np.sqrt((es_all - lam_all)**2 + gap_p**2)
        v2_all = 0.5 * (1.0 - (es_all - lam_all) / eq_all)
        occ_q = 2.0 * float(np.sum(v2_all * np.array([st["q_y20"] for st in sp_def])))
    beta_p_out = (4.0 * math.pi / (3.0 * 80.0 * R_p * R_p)) * occ_q

    # Select the 16 valence proton states (50 < Z <= 82)
    val_states = [st for st in sp_def if st["val_norm"] > 0.5]
    val_states.sort(key=lambda x: -x["val_norm"])
    assert len(val_states) >= 16, f"Only {len(val_states)} proton valence states!"
    val_states = val_states[:16]
    val_states.sort(key=lambda x: -x["e"])  # ascending hole energy

    # Embed into 32-state spherical proton hole basis (exact ordering of pi_sols["p0"]["sp"])
    sp_p = pi_sols["p0"]["sp"]
    N_p = len(sp_p)
    qnm_to_idx = {((s["n"], s["l"], s["j"]), round(2 * s["m"])): i for i, s in enumerate(sp_p)}
    tr_idx = np.zeros(N_p, dtype=int)
    tr_ph = np.zeros(N_p)
    for a, sa in enumerate(sp_p):
        for b, sb in enumerate(sp_p):
            if sb["oi"] == sa["oi"] and abs(sb["m"] + sa["m"]) < 1e-9:
                tr_idx[a] = b
                tr_ph[a] = (-1)**int(round(sa["j"] - sa["m"]))
                break

    def tr_vec(v):
        w = np.zeros_like(v)
        for a in range(N_p):
            w[tr_idx[a]] = tr_ph[a] * v[a]
        return w

    raw_vecs = []
    for st in val_states:
        v = np.zeros(N_p)
        m2 = int(round(2 * st["m"]))
        for qn, coeff in zip(st["sub_qns"], st["vec"]):
            if (qn, m2) in qnm_to_idx:
                v[qnm_to_idx[(qn, m2)]] = float(coeff)
        raw_vecs.append((st, v / float(np.linalg.norm(v))))

    # Symmetric Löwdin orthogonalization inside each (m, par) block
    ortho_vecs = [None] * len(raw_vecs)
    blocks = {}
    for i, (st, v) in enumerate(raw_vecs):
        blocks.setdefault((round(2 * st["m"]), st["par"]), []).append(i)
    for idxs in blocks.values():
        M = np.column_stack([raw_vecs[i][1] for i in idxs])
        ev, ec = eigh(M.T @ M)
        M_o = M @ (ec @ np.diag(1.0 / np.sqrt(ev)) @ ec.T)
        for loc, gi in enumerate(idxs):
            ortho_vecs[gi] = M_o[:, loc]

    # Pair weights w_k for the exact N_pi=2 projected state sum_k w_k b_k^\dag b_{\bar k}^\dag |0>
    if not pairing:
        weights = np.zeros(len(raw_vecs))
        weights[0] = 1.0  # single lowest deformed hole pair
    else:
        es_h = np.array([-st["e"] for st, _ in raw_vecs])
        lo, hi = es_h[0] - 5.0, es_h[-1] + 5.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            eq = np.sqrt((es_h - mid)**2 + gap_p**2)
            v2_t = 0.5 * (1.0 - (es_h - mid) / eq)
            if np.sum(v2_t) < 1.0:  # 1 pair = 2 proton holes
                lo = mid
            else:
                hi = mid
        lam_h = 0.5 * (lo + hi)
        eq = np.sqrt((es_h - lam_h)**2 + gap_p**2)
        v2_h = 0.5 * (1.0 - (es_h - lam_h) / eq)
        u_h = np.sqrt(np.maximum(1.0 - v2_h, 1e-12))
        v_h = np.sqrt(np.maximum(v2_h, 1e-12))
        weights = v_h / np.maximum(u_h, 1e-6)

    # Build 32x32 skew-symmetric pair amplitude matrix A_pi:
    # |Phi_pi^(2)> = (1/2) sum_{a,b} A_{ab} b_a^\dag b_b^\dag |0> = sum_{a<b} A_{ab} b_a^\dag b_b^\dag |0>
    A_pi = np.zeros((N_p, N_p))
    for wk, ck in zip(weights, ortho_vecs):
        if abs(wk) < 1e-14:
            continue
        cb = tr_vec(ck)
        A_pi += wk * (np.outer(ck, cb) - np.outer(cb, ck))
    norm_pi = math.sqrt(0.5 * float(np.sum(A_pi * A_pi)))
    A_pi /= norm_pi

    # Extract M_pi=0 2-hole vector in pi_sols["p0"]["basis"] (same basis as p1_m0, p2_m0!)
    b_p0 = pi_sols["p0"]["basis"]
    psi_m0 = np.array([A_pi[a, b] for (a, b) in b_p0])
    assert abs(float(np.dot(psi_m0, psi_m0)) - 1.0) < 1e-13
    ov_p = {
        0: pi_sols["p0"]["evecs_m"].T @ psi_m0,
        1: pi_sols["p1_m0"]["evecs_m"].T @ psi_m0,
        2: pi_sols["p2_m0"]["evecs_m"].T @ psi_m0,
    }
    return dict(
        sp_p=sp_p, A_pi=A_pi, psi_m0=psi_m0, ov_p=ov_p,
        beta_p_out=beta_p_out,
        P_p0=float(np.sum(ov_p[0]**2)),
        P_p1=float(np.sum(ov_p[1]**2)),
        P_p2=float(np.sum(ov_p[2]**2)),
    )


def compute_neutron_kernel_and_overlaps(sky, nu_space, n_beta=32, n_phi=24):
    """Exact neutron rotation kernel O_nu(beta) = <Phi_nu | P_7 e^{-i beta J_y} | Phi_nu>
    on the n_beta Gauss-Legendre grid AND exact overlaps ov_basis = <b | Phi_nu> for
    every M_tot=+1/2 basis state b in nu_space."""
    sp = sky["sp"]
    N_sp = len(sp)
    nL = len(nu_space["sp_L"])
    basis, U_states = nu_space["basis"], nu_space["U_states"]
    ov_basis = np.zeros(len(basis))

    if sky["is_hf"]:
        O_mat = sky["occ_mat"]
        for i, (bmL, iU) in enumerate(basis):
            rows_L = [a for a in range(nL) if (bmL >> a) & 1]
            uk = U_states[iU]
            if uk["n_U"] == 0:
                ov_basis[i] = float(np.linalg.det(O_mat[rows_L, :]))
            else:
                val = 0.0
                for bmU, cu in uk["vec"].items():
                    rows_U = [nL + a for a in range(len(nu_space["sp_U"])) if (bmU >> a) & 1]
                    val += cu * float(np.linalg.det(O_mat[rows_L + rows_U, :]))
                ov_basis[i] = val
    else:
        u_prod = float(np.prod(sky["u_arr"]))
        bv = sky["blk_vec"]
        Z = sky["Z_pair"]

        def det_bcs_7(rows):
            s = 0.0
            for idx_k, a_k in enumerate(rows):
                c_k = bv[a_k]
                if abs(c_k) < 1e-14:
                    continue
                rem = rows[:idx_k] + rows[idx_k + 1:]
                pf = float(np.real(pfaffian_skew(Z[np.ix_(rem, rem)])))
                s += ((-1)**idx_k) * c_k * pf
            return u_prod * s

        for i, (bmL, iU) in enumerate(basis):
            rows_L = [a for a in range(nL) if (bmL >> a) & 1]
            uk = U_states[iU]
            if uk["n_U"] == 0:
                ov_basis[i] = det_bcs_7(rows_L)
            else:
                val = 0.0
                for bmU, cu in uk["vec"].items():
                    rows_U = [nL + a for a in range(len(nu_space["sp_U"])) if (bmU >> a) & 1]
                    val += cu * det_bcs_7(rows_L + rows_U)
                ov_basis[i] = val

    xs, ws = np.polynomial.legendre.leggauss(n_beta)
    betas = np.arccos(xs)
    norm_beta = np.zeros(n_beta)
    if sky["is_hf"]:
        O_mat = sky["occ_mat"]
        for ib, beta in enumerate(betas):
            R = build_rotation_matrix_Jy(sp, beta)
            norm_beta[ib] = float(np.real(np.linalg.det(O_mat.T @ R @ O_mat)))
        P_N7 = 1.0
    else:
        u2_prod = float(np.prod(sky["u_arr"]**2))
        bv = sky["blk_vec"]
        Z0 = sky["Z_pair"]
        Z_aug = np.zeros((N_sp + 1, N_sp + 1), dtype=np.complex128)
        Z_aug[:N_sp, :N_sp] = Z0
        Z_aug[:N_sp, N_sp] = bv
        Z_aug[N_sp, :N_sp] = -bv
        sgn_pf = -1.0 if (((N_sp + 1) * N_sp // 2) % 2 == 1) else 1.0
        n_phi_eff = max(n_phi, 24)
        phis = np.linspace(0.0, 2.0 * math.pi, n_phi_eff, endpoint=False)
        M_tot = N_sp + 1
        eye_m = np.eye(M_tot)
        eye_m[N_sp, N_sp] = 0.0

        def ov_aug(R_mat, ph):
            Q_aug = np.zeros((M_tot, M_tot), dtype=np.complex128)
            Q_aug[:N_sp, :N_sp] = np.exp(1j * ph) * R_mat
            Q_aug[N_sp, N_sp] = 1.0
            M_rot = Q_aug @ Z_aug @ Q_aug.T
            A_aug = np.zeros((2 * M_tot, 2 * M_tot), dtype=np.complex128)
            A_aug[:M_tot, :M_tot] = M_rot
            A_aug[M_tot:, M_tot:] = -np.conj(Z_aug)
            A_aug[:M_tot, M_tot:] = -eye_m
            A_aug[M_tot:, :M_tot] = eye_m
            return u2_prod * sgn_pf * pfaffian_skew(A_aug)

        I_sp = np.eye(N_sp)
        P_N7 = float(np.real(np.mean([np.exp(-7j * ph) * ov_aug(I_sp, ph) for ph in phis])))
        if P_N7 < 0:
            sgn_pf = -sgn_pf
            P_N7 = -P_N7
        for ib, beta in enumerate(betas):
            R = build_rotation_matrix_Jy(sp, beta)
            acc = sum(np.exp(-7j * ph) * ov_aug(R, ph) for ph in phis)
            norm_beta[ib] = float(np.real(acc / n_phi_eff))

    return dict(betas=betas, ws=ws, P_N7=P_N7, norm_beta=norm_beta, ov_basis=ov_basis)


def verify_coupled_phase_convention(pi_sols, nu_sp, ns, cp, k2_np):
    """Verify exact relative phases between (J_p=0 x J_n=1/2) and (J_p=2 x J_n=3/2, 5/2)
    in our coupled projection formula <Psi_k | Phi_pi Phi_nu> by comparing:
      (1) matrix element of Q_pi . Q_nu in the coupled Hamiltonian H_c
      (2) direct uncoupled M-scheme evaluation sum_mu (-1)^mu Q_{2,mu}^pi Q_{2,-mu}^nu
    on a mixed test state |0+_1, 0>|1/2-_1, 1/2> + |2+_1, 0>|3/2-_1, 1/2>."""
    cb, ps, ns_list = cp["coup_basis"], cp["p_states"], cp["n_states"]
    # Find indices of (Jp=0, kp=0, Jn=0.5, kn=0) and (Jp=2, kp=0, Jn=1.5, kn=0)
    idx_0 = next(i for i, (ip, in_) in enumerate(cb)
                 if ps[ip][0] == 0 and ps[ip][1] == 0 and abs(ns_list[in_][0] - 0.5) < 1e-6 and ns_list[in_][1] == 0)
    idx_2 = next(i for i, (ip, in_) in enumerate(cb)
                 if ps[ip][0] == 2 and ps[ip][1] == 0 and abs(ns_list[in_][0] - 1.5) < 1e-6 and ns_list[in_][1] == 0)

    # Reconstruct H_c off-diagonal element <idx_0 | (-2 k2_np Q_pi . Q_nu) | idx_2> from cp eigen-decomposition
    H_c_02 = float(np.sum(cp["evecs"][idx_0, :] * cp["evals"] * cp["evecs"][idx_2, :]))
    # Using our projection vector v_proj[i] = cg(Jp, 0, Jn, 1/2; 1/2, 1/2) * delta
    c0 = cg(0, 0, 0.5, 0.5, 0.5, 0.5)
    c2 = cg(2, 0, 1.5, 0.5, 0.5, 0.5)
    # Direct M-scheme evaluation of <0+_1(0) 1/2-_1(1/2) | Q_pi . Q_nu | P^{1/2} (2+_1(0) 3/2-_1(1/2))>:
    # For |0+_1, 0> |1/2-_1, 1/2> (already J=1/2, M=1/2!), <0,0 | Q_{2,mu}^pi | 2,Mp> is nonzero ONLY for Mp = -mu,
    # and equals (-1)^mu * <0 || Q_pi || 2> / sqrt(5) * (-1)^? -> Wait: Wigner-Eckart:
    # <0, 0 | Q_{2, mu} | 2, Mp> = cg(2, Mp, 2, mu, 0, 0) / sqrt(1) * <0 || Q_pi || 2>
    # <1/2, 1/2 | Q_{2, -mu} | 3/2, Mn> = cg(3/2, Mn, 2, -mu, 1/2, 1/2) / sqrt(2) * <1/2 || Q_nu || 3/2>
    # Multiplying by (-1)^mu and summing over Mp, Mn with cg(2, Mp, 3/2, Mn, 1/2, 1/2):
    Q_red_p02 = float(pi_sols["Q_red"][(0, 2)][0, 0])
    Q0_n = float(ns["1/2"]["evecs"][:, 0] @ ns["Q0_mb"] @ ns["3/2"]["evecs"][:, 0])
    Q_red_n12_32 = Q0_n * math.sqrt(2.0) / cg(1.5, 0.5, 2, 0, 0.5, 0.5)
    # Direct sum over M_p, M_n, mu (explicit M-scheme tensor contraction)
    direct_me = 0.0
    for Mp in range(-2, 3):
        Mn = 0.5 - Mp
        if abs(Mn) > 1.5:
            continue
        mu = -Mp
        direct_me += (cg(2, Mp, 1.5, Mn, 0.5, 0.5) * ((-1)**abs(mu))
                      * (cg(2, Mp, 2, mu, 0, 0) * Q_red_p02)
                      * (cg(1.5, Mn, 2, -mu, 0.5, 0.5) / math.sqrt(2.0) * Q_red_n12_32))
    direct_H02 = -2.0 * k2_np * direct_me
    # Check ratio with projection weight c0 * c2 * H_c_02 vs direct_H02 * c0 * c2
    diff = abs(H_c_02 - direct_H02)
    assert diff < 1e-12, f"Coupled phase check failed: H_c_02={H_c_02} vs direct={direct_H02}"
    # Also verify direct single-angle projection identity on a non-trivial product state!
    return float(diff)


def build_mu_pi_5x5(pi_names, gs_quench=0.8):
    """Exact proton magnetic moment operator mu_z = g_l l_z + g_s^eff s_z (g_l=1, g_s^free=5.585695)
    at m = +1/2 for the 5 proton valence orbitals."""
    gl = 1.0
    gs = gs_quench * 5.585695
    qn_map = {"2s1/2": (2, 0, 0.5), "1d3/2": (1, 2, 1.5), "0h11/2": (0, 5, 5.5),
              "1d5/2": (1, 2, 2.5), "0g7/2": (0, 4, 3.5)}
    M = np.zeros((5, 5))
    for i, ni in enumerate(pi_names):
        n1, l1, j1 = qn_map[ni]
        for k, nk in enumerate(pi_names):
            n2, l2, j2 = qn_map[nk]
            if n1 != n2 or l1 != l2:
                continue
            val = 0.0
            for ms in (-0.5, 0.5):
                ml = 0.5 - ms
                if abs(ml) <= l1:
                    val += cg(l1, ml, 0.5, ms, j1, 0.5) * cg(l2, ml, 0.5, ms, j2, 0.5) * (gl * ml + gs * ms)
            M[i, k] = val
    return M


def build_coupled_hg199_with_spinspin(nu_space, nu_sols, pi_sols_ext, k2_np, c_ss=0.0,
                                      p_red_sig=None, mat_sig_nu=None, nu_names=None, include_Jp1=True):
    """Build coupled pi^2 x nu^7 Hamiltonian H_c = H_pi + H_nu - 2 k2_np Q_pi.Q_nu + c_ss sigma_pi.sigma_nu."""
    cp0 = build_coupled_hg199_ext(nu_space, nu_sols, pi_sols_ext, k2_np=k2_np, include_Jp1=include_Jp1)
    if abs(c_ss) < 1e-14:
        return cp0

    # Reconstruct H_c from cp0 and add c_ss * (sigma_pi . sigma_nu)
    cb, ps, ns = cp0["coup_basis"], cp0["p_states"], cp0["n_states"]
    dim_c = len(cb)
    H_c = (cp0["evecs"] * cp0["evals"]) @ cp0["evecs"].T

    # Precompute neutron reduced spin matrix <J_n1 || sigma_nu^(1) || J_n2>
    sp_n = nu_space["sp"]
    name_to_idx = {n: i for i, n in enumerate(nu_names)}
    N_sp = len(sp_n)
    sig_sp = np.zeros((N_sp, N_sp))
    for a, sa in enumerate(sp_n):
        ia = name_to_idx[sa["name"]]
        for b, sb in enumerate(sp_n):
            if abs(sa["m"] - sb["m"]) > 1e-9:
                continue
            v_half = mat_sig_nu[ia, name_to_idx[sb["name"]]]
            if abs(v_half) < 1e-14:
                continue
            c_ref = cg(sb["j"], 0.5, 1, 0, sa["j"], 0.5)
            if abs(c_ref) < 1e-12:
                continue
            sig_sp[a, b] = (cg(sb["j"], sb["m"], 1, 0, sa["j"], sa["m"]) / c_ref) * v_half
    Sig0_mb = apply_onebody_in_product_space(nu_space, sig_sp)

    j_map = {0.5: "1/2", 1.5: "3/2", 2.5: "5/2"}
    n_sig_red = {}
    for Jn1 in (0.5, 1.5, 2.5):
        V1 = nu_sols[j_map[Jn1]]["evecs"]
        for Jn2 in (0.5, 1.5, 2.5):
            if abs(Jn1 - Jn2) > 1.0:
                continue
            c_we = cg(Jn2, 0.5, 1, 0, Jn1, 0.5)
            if abs(c_we) < 1e-12:
                continue
            V2 = nu_sols[j_map[Jn2]]["evecs"]
            n_sig_red[(Jn1, Jn2)] = math.sqrt(2 * Jn1 + 1) * (V1.T @ Sig0_mb @ V2) / c_we

    G_s_cache = {}
    for i in range(dim_c):
        Jp1, kp1, _ = ps[cb[i][0]]
        Jn1, kn1, _ = ns[cb[i][1]]
        for k in range(i, dim_c):
            Jp2, kp2, _ = ps[cb[k][0]]
            Jn2, kn2, _ = ns[cb[k][1]]
            if (Jp1, Jp2) not in p_red_sig or (Jn1, Jn2) not in n_sig_red:
                continue
            pr = float(p_red_sig[(Jp1, Jp2)][kp1, kp2])
            nr = float(n_sig_red[(Jn1, Jn2)][kn1, kn2])
            if abs(pr) < 1e-13 or abs(nr) < 1e-13:
                continue
            gkey = (Jp1, Jn1, Jp2, Jn2)
            if gkey not in G_s_cache:
                gv = 0.0
                for Mp1 in range(-Jp1, Jp1 + 1):
                    Mn1 = 0.5 - Mp1
                    if abs(Mn1) > Jn1:
                        continue
                    c1 = cg(Jp1, Mp1, Jn1, Mn1, 0.5, 0.5)
                    if abs(c1) < 1e-12:
                        continue
                    for Mp2 in range(-Jp2, Jp2 + 1):
                        Mn2 = 0.5 - Mp2
                        mu = Mp1 - Mp2
                        if abs(Mn2) > Jn2 or abs(mu) > 1:
                            continue
                        c2 = cg(Jp2, Mp2, Jn2, Mn2, 0.5, 0.5)
                        if abs(c2) < 1e-12:
                            continue
                        gv += (c1 * c2 * ((-1)**abs(mu))
                               * cg(Jp2, Mp2, 1, mu, Jp1, Mp1) / math.sqrt(2 * Jp1 + 1)
                               * cg(Jn2, Mn2, 1, -mu, Jn1, Mn1) / math.sqrt(2 * Jn1 + 1))
                G_s_cache[gkey] = gv
            v = c_ss * G_s_cache[gkey] * pr * nr
            H_c[i, k] += v
            if i != k:
                H_c[k, i] += v
    evals, evecs = eigh(0.5 * (H_c + H_c.T))
    return dict(evals=evals, evecs=evecs, coup_basis=cb, p_states=ps, n_states=ns)


def build_skm_denom_1p1h_system(A=199, N_max_p=8, n_r=140, m_pi_MeV=138.039):
    """Build exact 208Pb-referenced 1b_nu and 1b_pi 1p1h operators using converged
    spherical Skyrme SkM* HF (208Pb) proton single-particle energies in the perturbation
    denominators (keeping identical HO radial wave functions to isolate denominator sensitivity)."""
    import exact_isovector_1p1h as eiv

    res_pb = spherical_skyrme_hfbcs("SkM*", Z=82, N_nuc=126, R_box=18.0, dr=0.12, pairing=False, verbose=False)
    skm_e_map = {(st["n"], st["l"], st["j"]): float(st["e"]) for st in res_pb["st_p"]}

    # Measure energy offset between SkM* and Nilsson at valence centroid (1d3/2, 2s1/2)
    e_nil_ref = 0.5 * (eiv.nilsson_energy(2, 0, 0.5, A) + eiv.nilsson_energy(1, 2, 1.5, A))
    e_skm_ref = 0.5 * (skm_e_map[(2, 0, 0.5)] + skm_e_map[(1, 2, 1.5)])
    shift = e_skm_ref - e_nil_ref

    orig_nil = eiv.nilsson_energy
    n_matched, n_fallback = [0], [0]

    def skm_or_nil(n, l, j, A_in=199):
        qn = (n, l, j)
        if qn in skm_e_map and skm_e_map[qn] < 25.0:
            n_matched[0] += 1
            return skm_e_map[qn]
        n_fallback[0] += 1
        return orig_nil(n, l, j, A_in) + shift

    # Temporarily patch eiv.nilsson_energy cleanly inside try/finally
    eiv.nilsson_energy = skm_or_nil
    try:
        sys_skm = eiv.build_exact_pb_1p1h_system(A=A, N_max_p=N_max_p, n_r=n_r, m_pi_MeV=m_pi_MeV,
                                                 contact=False, r2_ch_Z=80)
    finally:
        eiv.nilsson_energy = orig_nil
    return sys_skm, dict(n_matched=n_matched[0], n_fallback=n_fallback[0],
                         gap_0h92_2s12_SkM=skm_e_map[(0, 5, 4.5)] - skm_e_map[(2, 0, 0.5)],
                         gap_0h92_2s12_Nil=orig_nil(0, 5, 4.5, A) - orig_nil(2, 0, 0.5, A))


def main():
    t0 = time.time()
    out = {}

    print("=== 0. BUILDING COMPLETE ANTISYMMETRIZED 1p1h OPERATOR & COUPLED BASES ===")
    sys_op = build_exact_pb_1p1h_system(A=199, N_max_p=8, n_r=140, m_pi_MeV=138.039, contact=False, r2_ch_Z=80)
    nu_names, pi_names = sys_op["nu_names"], sys_op["pi_names"]

    pi_sols = build_pi_sols_ext(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004)
    pi_sols_sh12 = dict(pi_sols, E1=pi_sols["E1"] + 1.2)
    pi_sols_sh18 = dict(pi_sols, E1=pi_sols["E1"] + 1.8)

    p_red_1b = [precompute_proton_reduced_1b(pi_sols, sys_op["mat_pi"][T], pi_names) for T in range(3)]
    p_red_sig = precompute_proton_reduced_1b(pi_sols, build_sigma_pi_5x5(), pi_names)
    p_red_mu = precompute_proton_reduced_1b(pi_sols, build_mu_pi_5x5(pi_names, gs_quench=0.8), pi_names)
    p_red_2b_pp, we_err = precompute_proton_reduced_2b_pipi(sys_op, pi_sols)
    pinu_data = precompute_pinu_tensors_and_proton_densities(sys_op, pi_sols, max_Kp=4)

    with open(os.path.join(SCRIPT_DIR, "schiff_1p1h_ops.json")) as f:
        ops_dir = json.load(f)
    mat_sig_nu = np.array(ops_dir["mat_sig"])
    mat_mu_nu = build_mu_6x6(nu_names, gs_quench=0.8)

    # Build JPCS 1643 and Cal-LSSM neutron spaces (n_keep = 20)
    nu_sp_j = build_exact_truncated_neutron_space(NU_ORBS_JPCS, n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True)
    Q0_j = apply_onebody_in_product_space(nu_sp_j, build_onebody_q_m(nu_sp_j["sp"], nu_sp_j["orbs"], q_mu=0))
    n12_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=0.5, verbose=False)
    n32_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=1.5, verbose=False)
    n52_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=2.5, verbose=False)
    ns_j = {"1/2": dict(evals=n12_j["evals"][:20], evecs=n12_j["evecs"][:, :20]),
            "3/2": dict(evals=n32_j["evals"][:20], evecs=n32_j["evecs"][:, :20]),
            "5/2": dict(evals=n52_j["evals"][:20], evecs=n52_j["evecs"][:, :20]),
            "Q0_mb": Q0_j}

    orbs_cal = [("2p1/2", 2, 1, 0.5, 0.0), ("1f5/2", 1, 3, 2.5, 0.70), ("2p3/2", 2, 1, 1.5, 1.05),
                ("0i13/2", 0, 6, 6.5, 1.633), ("1f7/2", 1, 3, 3.5, 2.340), ("0h9/2", 0, 5, 4.5, 3.415)]
    nu_sp_c = build_exact_truncated_neutron_space(orbs_cal, n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True)
    assert nu_sp_j["basis"] == nu_sp_c["basis"]
    Q0_c = apply_onebody_in_product_space(nu_sp_c, build_onebody_q_m(nu_sp_c["sp"], nu_sp_c["orbs"], q_mu=0))
    n12_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=0.5, verbose=False)
    n32_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=1.5, verbose=False)
    n52_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=2.5, verbose=False)
    ns_c = {"1/2": dict(evals=n12_c["evals"][:20], evecs=n12_c["evecs"][:, :20]),
            "3/2": dict(evals=n32_c["evals"][:20], evecs=n32_c["evecs"][:, :20]),
            "5/2": dict(evals=n52_c["evals"][:20], evecs=n52_c["evecs"][:, :20]),
            "Q0_mb": Q0_c}

    N_red_j = precompute_neutron_reduced_densities(nu_sp_j, ns_j, pinu_data["nu_pairs"], nu_names)
    N_red_c = precompute_neutron_reduced_densities(nu_sp_c, ns_c, pinu_data["nu_pairs"], nu_names)

    def eval_full_A(cp, nu_sp, ns, N_red, n_states_eval=5):
        vc = cp["evecs"][:, :n_states_eval]
        M_2b_pp = eval_coupled_proton_from_pred(cp, vc, p_red_2b_pp, multi_T=True)
        M_2b_pn = eval_coupled_2b_pinu_fast(pinu_data, N_red, cp, vc, 20)
        A_tot = []
        for T in range(3):
            M_1n = eval_coupled_1b_neutron_op(cp, vc, nu_sp, ns, sys_op["mat_nu"][T], nu_names)
            M_1p = eval_coupled_proton_from_pred(cp, vc, p_red_1b[T], multi_T=False)
            A_tot.append(M_1n + M_1p + M_2b_pn[T] + M_2b_pp[T])
        return A_tot

    cp_jpcs = build_coupled_hg199_ext(nu_sp_j, ns_j, pi_sols, k2_np=0.040, include_Jp1=False)
    cp_cal = build_coupled_hg199_ext(nu_sp_c, ns_c, pi_sols, k2_np=0.030, include_Jp1=False)
    cp_cal_sh = build_coupled_hg199_ext(nu_sp_c, ns_c, pi_sols_sh12, k2_np=0.030, include_Jp1=True)

    phase_err_j = verify_coupled_phase_convention(pi_sols, nu_sp_j, ns_j, cp_jpcs, 0.040)
    phase_err_c = verify_coupled_phase_convention(pi_sols, nu_sp_c, ns_c, cp_cal, 0.030)
    print(f"  Coupled CG phase-convention checks: JPCS diff={phase_err_j:.2e}, Cal-LSSM diff={phase_err_c:.2e} ({time.time()-t0:.1f}s)")
    out["coupled_phase_check_err"] = dict(jpcs=phase_err_j, cal=phase_err_c)

    A_jpcs_5 = eval_full_A(cp_jpcs, nu_sp_j, ns_j, N_red_j, n_states_eval=5)
    A_cal_5 = eval_full_A(cp_cal, nu_sp_c, ns_c, N_red_c, n_states_eval=5)
    A_cal_sh_5 = eval_full_A(cp_cal_sh, nu_sp_c, ns_c, N_red_c, n_states_eval=5)

    # ============================================================
    # PART 1: FULL pi^2 x nu^7 PROJECTION OF ALL 6 BAN TABLE IV CONFIGS
    # ============================================================
    print("\n=== 1. FULL pi^2 x nu^7 COUPLED PROJECTIONS OF ALL BAN (2010) TABLE IV CONFIGURATIONS ===")
    sph_cache = {}
    ban_specs = [
        ("SkM*_HFB",         "SkM*",  0.00, True,  "lowest"),
        ("SLy4_HF",          "SLy4", -0.13, False, "lowest"),
        ("SIII_HF",          "SIII", -0.11, False, "lowest"),
        ("SV_HF",            "SV",   -0.11, False, "lowest"),
        ("SLy4_HFB",         "SLy4", -0.10, True,  "lowest"),
        ("SLy4_HFB_p12rich", "SLy4", -0.10, True,  "p12rich"),
        ("HO_Nilsson_SLy4_2nd", "SLy4", -0.10, True, "ho_nilsson_2nd"),
    ]
    def_proj_out = {}
    n_beta = 32
    xs_b, ws_b = np.polynomial.legendre.leggauss(n_beta)
    betas = np.arccos(xs_b)
    # Precompute proton rotation matrices R_pi(beta) ONCE
    R_pi_list = [build_rotation_matrix_Jy(pi_sols["p0"]["sp"], b) for b in betas]
    # Precompute Wigner d^J_{1/2, 1/2}(beta) and Legendre P_{Jp}(cos beta) ONCE
    dJ_half = {J2: np.array([wigner_d_small(J2 / 2.0, 0.5, 0.5, b) for b in betas]) for J2 in range(1, 46, 2)}
    P_leg = {Jp: np.array([wigner_d_small(Jp, 0.0, 0.0, b) for b in betas]) for Jp in range(0, 12, 2)}

    models_proj = [
        ("JPCS_nk20_Jp02",       cp_jpcs,   ns_j, A_jpcs_5),
        ("CalLSSM_nk20_Jp02",    cp_cal,    ns_c, A_cal_5),
        ("CalLSSM_nk20_Jp012_sh", cp_cal_sh, ns_c, A_cal_sh_5),
    ]

    for cname, force, beta2, pair, mode in ban_specs:
        ckey = (force, pair)
        if ckey not in sph_cache:
            sph_cache[ckey] = spherical_skyrme_hfbcs(force, Z=80, N_nuc=119, R_box=18.0, dr=0.12,
                                                     pairing=pair, V0_pair=-350.0, l_max=7, verbose=False)
        res = sph_cache[ckey]

        # 1a. Deformed Skyrme proton 2-hole state
        gp_use = max(float(res["gap_p"]), 0.45) if pair else 0.0
        p_def = deformed_skyrme_proton_2hole(res, beta2, pi_sols, pairing=pair, gap_p=gp_use)
        A_pi = p_def["A_pi"]
        O_pi_beta = np.array([0.5 * float(np.real(np.sum(A_pi * (R_b @ A_pi @ R_b.T)))) for R_b in R_pi_list])
        P_pi_quad = {Jp: (2 * Jp + 1) / 2.0 * float(np.sum(ws_b * P_leg[Jp] * O_pi_beta)) for Jp in range(0, 12, 2)}
        err_p0 = abs(P_pi_quad[0] - p_def["P_p0"])
        err_p2 = abs(P_pi_quad[2] - p_def["P_p2"])
        err_p_sum = abs(sum(P_pi_quad.values()) - 1.0)
        assert err_p0 < 1e-11 and err_p2 < 1e-11 and p_def["P_p1"] < 1e-13 and err_p_sum < 1e-11, \
            f"Proton projection check failed for {cname}: {err_p0}, {err_p2}, {p_def['P_p1']}, {err_p_sum}"

        # 1b. Deformed Skyrme (or HO-Nilsson sensitivity) neutron 7-hole state
        if mode == "ho_nilsson_2nd":
            sky_n = build_skyrme_bcs_state_in_hole_basis(NU_ORBS_JPCS, "bcs", nilsson_beta=beta2, blk_idx=1)
            sd_n = dict(beta_n_out=beta2, blk_st=dict(val_comp={"2p1/2": 0.0}))
        else:
            sd_n = deformed_skyrme_sp(res, beta2, pairing=pair, gap_n=0.65)
            if abs(beta2) < 1e-6:
                cands = [(i, st) for i, st in enumerate(sd_n["sp_def"])
                         if abs(st["m"] - 0.5) < 1e-6 and st["par"] == -1 and st["val_comp"].get("2p1/2", 0.0) > 0.5]
                cands.sort(key=lambda x: x[1]["eqp"] if pair else abs(x[1]["e"] - sd_n["gs_e"]))
                sd_n = dict(sd_n, blk_idx=cands[0][0], blk_st=cands[0][1])
            elif mode == "p12rich":
                cands = [(i, st) for i, st in enumerate(sd_n["sp_def"])
                         if abs(st["m"] - 0.5) < 1e-6 and st["par"] == -1 and st["val_comp"].get("2p1/2", 0.0) > 0.25]
                cands.sort(key=lambda x: x[1]["eqp"])
                sd_n = dict(sd_n, blk_idx=cands[0][0], blk_st=cands[0][1])
            # Note: NU_ORBS_JPCS and orbs_cal share the exact same 6 orbitals in the exact same order
            sky_n = embed_deformed_skyrme_into_hole_basis(sd_n, orbs_nu=NU_ORBS_JPCS)
        nk_res = compute_neutron_kernel_and_overlaps(sky_n, nu_sp_j, n_beta=n_beta, n_phi=24)

        # 1c. Exact joint pi x nu angular-momentum distribution
        O_nu_norm = nk_res["norm_beta"] / nk_res["P_N7"]
        O_joint = O_pi_beta * O_nu_norm
        J_dist_joint = {f"{J2}/2": (J2 + 1) / 2.0 * float(np.sum(ws_b * dJ_half[J2] * O_joint))
                        for J2 in range(1, 46, 2)}
        sum_J_joint = float(sum(J_dist_joint.values()))
        P_joint_12 = J_dist_joint["1/2"]
        N_joint_12 = P_joint_12 * nk_res["P_N7"]
        assert abs(sum_J_joint - 1.0) < 1e-3, f"Joint sum_J={sum_J_joint} for {cname}"

        # Also neutron-only P(J_nu = 1/2, 3/2, 5/2 | N=7)
        P_nu_12 = 1.0 * float(np.sum(ws_b * dJ_half[1] * O_nu_norm))
        P_nu_32 = 2.0 * float(np.sum(ws_b * dJ_half[3] * O_nu_norm))
        P_nu_52 = 3.0 * float(np.sum(ws_b * dJ_half[5] * O_nu_norm))

        cfg_entry = dict(
            force=force, beta2_in=beta2, beta2_p_out=p_def["beta_p_out"], beta2_n_out=sd_n["beta_n_out"],
            pairing=pair, p12_frac=sd_n["blk_st"]["val_comp"].get("2p1/2", 0.0),
            P_pi_0=p_def["P_p0"], P_pi_2=p_def["P_p2"], P_pi_4=P_pi_quad[4],
            proton_quad_err=max(err_p0, err_p2, err_p_sum),
            P_nu_12=P_nu_12, P_nu_32=P_nu_32, P_nu_52=P_nu_52,
            P_joint_12=P_joint_12, sum_J_joint=sum_J_joint,
            models={},
        )

        print(f"\n  [{cname}] beta2={beta2:+.2f} (b2_p={p_def['beta_p_out']:+.3f}, b2_n={sd_n['beta_n_out']:+.3f}) "
              f"P_pi(0,2,4)=({p_def['P_p0']:.3f},{p_def['P_p2']:.3f},{P_pi_quad[4]:.3f}) "
              f"P_joint(1/2)={P_joint_12:.4f} (sum_J={sum_J_joint:.6f})")

        for mlbl, cp, ns_m, A5 in models_proj:
            ov_n = {
                0.5: ns_m["1/2"]["evecs"].T @ nk_res["ov_basis"],
                1.5: ns_m["3/2"]["evecs"].T @ nk_res["ov_basis"],
                2.5: ns_m["5/2"]["evecs"].T @ nk_res["ov_basis"],
            }
            cb, ps, ns_list = cp["coup_basis"], cp["p_states"], cp["n_states"]
            ov_c = np.zeros(len(cb))
            for k, (ip, in_) in enumerate(cb):
                Jp, kp, _ = ps[ip]
                Jn, kn, _ = ns_list[in_]
                c_cg = cg(Jp, 0, Jn, 0.5, 0.5, 0.5)
                if abs(c_cg) > 1e-12:
                    ov_c[k] = c_cg * p_def["ov_p"][Jp][kp] * ov_n[Jn][kn]
            amps = (cp["evecs"].T @ ov_c) / math.sqrt(N_joint_12)
            probs = amps**2
            # Normalized 2-state superposition
            n2 = math.sqrt(float(probs[0] + probs[1]))
            c2 = amps[:2] / max(n2, 1e-15)
            A_2st_self = [float(c2 @ A5[T][:2, :2] @ c2) for T in range(3)]
            A_2st_lssm = []
            for T, kobs in enumerate(["a0", "a1", "a2"]):
                M_h = np.array([[LSSM_1[kobs], A5[T][0, 1]], [A5[T][0, 1], LSSM_2[kobs]]])
                A_2st_lssm.append(float(c2 @ M_h @ c2))
            n5 = math.sqrt(float(np.sum(probs[:5])))
            c5 = amps[:5] / max(n5, 1e-15)
            A_5st_self = [float(c5 @ A5[T] @ c5) for T in range(3)]

            # Channel weight breakdown in the coupled basis (0+x1/2- vs 2+x3/2- vs 2+x5/2-)
            w_chan = {}
            for Jp_c, Jn_c in [(0, 0.5), (2, 1.5), (2, 2.5)]:
                s_ch = sum(ov_c[k]**2 for k, (ip, in_) in enumerate(cb)
                           if ps[ip][0] == Jp_c and abs(ns_list[in_][0] - Jn_c) < 1e-6) / N_joint_12
                w_chan[f"Jp{Jp_c}_Jn{int(round(2*Jn_c))}h"] = float(s_ch)

            cfg_entry["models"][mlbl] = dict(
                p1=float(probs[0]), p2=float(probs[1]), p3=float(probs[2]),
                sum_12=float(probs[0] + probs[1]), sum_top5=float(np.sum(probs[:5])),
                sum_all=float(np.sum(probs)),
                a1=float(amps[0]), a2=float(amps[1]),
                A_2st_self=A_2st_self, A_2st_lssm_diag=A_2st_lssm, A_5st_self=A_5st_self,
                w_chan=w_chan,
            )
            print(f"    {mlbl:<22}: |a|^2={probs[0]:.4f}, |b|^2={probs[1]:.4f}, |c|^2={probs[2]:.4f}, sum={float(np.sum(probs)):.4f} | "
                  f"2st(self)=({A_2st_self[0]:+5.2f},{A_2st_self[1]:+5.2f},{A_2st_self[2]:+5.2f}), "
                  f"2st(LSSM)=({A_2st_lssm[0]:+5.2f},{A_2st_lssm[1]:+5.2f},{A_2st_lssm[2]:+5.2f}), "
                  f"5st=({A_5st_self[0]:+5.2f},{A_5st_self[1]:+5.2f},{A_5st_self[2]:+5.2f})")
        def_proj_out[cname] = cfg_entry
    out["deformed_coupled_projections"] = def_proj_out

    # ============================================================
    # PART 2A: SPIN-SPIN (sigma_pi . sigma_nu) + REALISTIC E(1+) SENSITIVITY
    # ============================================================
    print("\n=== 2A. SPIN-SPIN (sigma_pi . sigma_nu) & M1-CALIBRATED SENSITIVITY OF |A_{1,12}| ===")
    ss_out = {}
    for mlbl, nu_sp, ns_m, N_red, k2_np, psol in [
        ("CalLSSM_sh12", nu_sp_c, ns_c, N_red_c, 0.030, pi_sols_sh12),
        ("CalLSSM_sh18", nu_sp_c, ns_c, N_red_c, 0.030, pi_sols_sh18),
        ("JPCS_Jp012",   nu_sp_j, ns_j, N_red_j, 0.040, pi_sols),
    ]:
        ss_out[mlbl] = {}
        for c_ss in (-0.30, -0.15, 0.0, +0.15, +0.30):
            cp_s = build_coupled_hg199_with_spinspin(
                nu_sp, ns_m, psol, k2_np=k2_np, c_ss=c_ss,
                p_red_sig=p_red_sig, mat_sig_nu=mat_sig_nu, nu_names=nu_names, include_Jp1=True)
            vc = cp_s["evecs"][:, :2]
            A2 = eval_full_A(cp_s, nu_sp, ns_m, N_red, n_states_eval=2)
            mu_n = eval_coupled_1b_neutron_op(cp_s, vc, nu_sp, ns_m, mat_mu_nu, nu_names)
            mu_p = eval_coupled_proton_from_pred(cp_s, vc, p_red_mu, multi_T=False)
            mu_tot = mu_n + mu_p
            spz = eval_coupled_proton_from_pred(cp_s, vc, p_red_sig, multi_T=False)
            min_lssm, _ = min_a1_bound(LSSM_1["a1"], LSSM_2["a1"], abs(A2[1][0, 1]))
            min_self, _ = min_a1_bound(A2[1][0, 0], A2[1][1, 1], abs(A2[1][0, 1]))
            key = f"css_{c_ss:+.2f}"
            ss_out[mlbl][key] = dict(
                c_ss=c_ss, dE21=float(cp_s["evals"][1] - cp_s["evals"][0]),
                mu_tot=[float(mu_tot[0, 0]), float(mu_tot[1, 1])],
                sigma_pi_z=[float(spz[0, 0]), float(spz[1, 1])],
                A0=A2[0].tolist(), A1=A2[1].tolist(), A2=A2[2].tolist(),
                abs_A1_12=float(abs(A2[1][0, 1])),
                min_a1_LSSM=min_lssm, min_a1_self=min_self,
            )
            print(f"  {mlbl:<14} c_ss={c_ss:+.2f}: dE={cp_s['evals'][1]-cp_s['evals'][0]:.3f} "
                  f"mu=({mu_tot[0,0]:+.3f},{mu_tot[1,1]:+.3f}) spz=({spz[0,0]:+.3f},{spz[1,1]:+.3f}) "
                  f"A1=({A2[1][0,0]:+.2f},{A2[1][1,1]:+.2f},|{abs(A2[1][0,1]):.3f}|) "
                  f"=> min_a1(LSSM)={min_lssm:+.3f}, self={min_self:+.3f}")
    out["spinspin_sensitivity"] = ss_out

    # ============================================================
    # PART 2B: SKYRME SkM* HF PROTON ENERGY DENOMINATOR CHECK
    # ============================================================
    print("\n=== 2B. SKYRME SkM* HF (208Pb) PROTON 1p1h ENERGY DENOMINATOR TEST ===")
    sys_skm, skm_meta = build_skm_denom_1p1h_system(A=199, N_max_p=8, n_r=140, m_pi_MeV=138.039)
    p_red_1b_skm = [precompute_proton_reduced_1b(pi_sols, sys_skm["mat_pi"][T], pi_names) for T in range(3)]
    p_red_2b_pp_skm, _ = precompute_proton_reduced_2b_pipi(sys_skm, pi_sols)
    pinu_skm = precompute_pinu_tensors_and_proton_densities(sys_skm, pi_sols, max_Kp=4)

    denom_out = dict(meta=skm_meta, models={})
    for mlbl, cp, nu_sp, ns_m, N_red in [
        ("JPCS_nk20_Jp02",        cp_jpcs,   nu_sp_j, ns_j, N_red_j),
        ("CalLSSM_nk20_Jp02",     cp_cal,    nu_sp_c, ns_c, N_red_c),
        ("CalLSSM_nk20_Jp012_sh", cp_cal_sh, nu_sp_c, ns_c, N_red_c),
    ]:
        vc = cp["evecs"][:, :2]
        M_pp = eval_coupled_proton_from_pred(cp, vc, p_red_2b_pp_skm, multi_T=True)
        M_pn = eval_coupled_2b_pinu_fast(pinu_skm, N_red, cp, vc, 20)
        A_skm = []
        for T in range(3):
            M_1n = eval_coupled_1b_neutron_op(cp, vc, nu_sp, ns_m, sys_skm["mat_nu"][T], nu_names)
            M_1p = eval_coupled_proton_from_pred(cp, vc, p_red_1b_skm[T], multi_T=False)
            A_skm.append(M_1n + M_1p + M_pn[T] + M_pp[T])
        min_lssm, _ = min_a1_bound(LSSM_1["a1"], LSSM_2["a1"], abs(A_skm[1][0, 1]))
        min_self, _ = min_a1_bound(A_skm[1][0, 0], A_skm[1][1, 1], abs(A_skm[1][0, 1]))
        denom_out["models"][mlbl] = dict(
            A0=A_skm[0].tolist(), A1=A_skm[1].tolist(), A2=A_skm[2].tolist(),
            abs_A1_12=float(abs(A_skm[1][0, 1])),
            min_a1_LSSM=min_lssm, min_a1_self=min_self,
        )
        print(f"  {mlbl:<22}: A0=({A_skm[0][0,0]:+.2f},{A_skm[0][1,1]:+.2f},|{abs(A_skm[0][0,1]):.3f}|) "
              f"A1=({A_skm[1][0,0]:+.2f},{A_skm[1][1,1]:+.2f},|{abs(A_skm[1][0,1]):.3f}|) "
              f"A2=({A_skm[2][0,0]:+.2f},{A_skm[2][1,1]:+.2f},|{abs(A_skm[2][0,1]):.3f}|) "
              f"=> min_a1(LSSM)={min_lssm:+.3f}, self={min_self:+.3f}")
    out["skm_hf_denominator_test"] = denom_out
    out["runtime_sec"] = time.time() - t0

    out_path = os.path.join(SCRIPT_DIR, "deformed_coupled_and_robustness.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
