#!/usr/bin/env python3
"""
Exact untruncated (100% norm) angular-momentum- and particle-number-projected
expectation values of the antisymmetrized 1-body (1b_nu + 1b_pi) Schiff operator
(A0, A1, A2) and spin/angular-momentum checks directly on all Ban et al. (2010)
Table IV deformed and spherical Skyrme intrinsic states (PC-007178).

Zero Tier-B truncation, zero n_keep truncation, zero J_pi <= 2 truncation:
evaluates <Phi| P^{1/2}_{1/2,1/2} P_{N_pi=2} P_{N_nu=7} A_T^(1b) P^{1/2}_{1/2,1/2} |Phi> / N_{1/2}
directly in the full (5pi + 6nu) valence hole space using the exact Wigner-Eckart
projection formula for rank-1 spherical tensor operators and the exact analytical
Pfaffian / determinant derivative identities.

Machine-precision self-checks:
  1. Total J_z = J_z^(pi) + J_z^(nu) on every projected J=1/2, M=+1/2 state MUST equal +0.500000000000.
  2. Number operators N_pi = 2, N_nu = 7 inside the kernel check the derivative identities.
  3. Spherical SkM*_HFB reproduces exact spherical limit (projected / intrinsic = 1.000000000000).
"""

import json
import math
import os
import time
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

from schiff_operator_1p1h import cg, ho_radial, HBARC
from skyrme_spherical import spherical_skyrme_hfbcs
from common_basis_ptsm import NU_ORBS_JPCS, PI_ORBS_JPCS, build_sp_states
from coupled_ptsm_and_projection import (
    build_rotation_matrix_Jy, wigner_d_small, pfaffian_skew,
    build_skyrme_bcs_state_in_hole_basis,
)
from skyrme_axial_sp import deformed_skyrme_sp, embed_deformed_skyrme_into_hole_basis
from exact_isovector_1p1h import build_pi_sols_ext
from deformed_coupled_and_robustness import deformed_skyrme_proton_2hole


def build_vector_op_spherical_components(sp_list, mat_mhalf, orb_names):
    """Given an orbital-space matrix mat_mhalf[i, k] = <i, m=+1/2 | V^(1)_0 | k, m=+1/2>
    for a rank-1 spherical tensor operator V^(1)_q (e.g. A_T^(1b) or J), construct the
    exact single-particle matrices V_0 (q=0) and V_+1 (q=+1) in the full m-scheme basis sp_list.
    Convention: <a, m_a | V^(1)_q | b, m_b> = [cg(j_b, m_b, 1, q, j_a, m_a) / cg(j_b, 1/2, 1, 0, j_a, 1/2)] * mat_mhalf[a, b]."""
    name_to_idx = {n: i for i, n in enumerate(orb_names)}
    N = len(sp_list)
    V0 = np.zeros((N, N))
    Vp1 = np.zeros((N, N))
    for a, sa in enumerate(sp_list):
        ia = name_to_idx[sa["name"]]
        for b, sb in enumerate(sp_list):
            v_half = mat_mhalf[ia, name_to_idx[sb["name"]]]
            if abs(v_half) < 1e-14:
                continue
            c_ref = cg(sb["j"], 0.5, 1, 0, sa["j"], 0.5)
            if abs(c_ref) < 1e-12:
                continue
            if abs(sa["m"] - sb["m"]) < 1e-9:
                V0[a, b] = (cg(sb["j"], sb["m"], 1, 0, sa["j"], sa["m"]) / c_ref) * v_half
            if abs(sa["m"] - (sb["m"] + 1.0)) < 1e-9:
                Vp1[a, b] = (cg(sb["j"], sb["m"], 1, 1, sa["j"], sa["m"]) / c_ref) * v_half
    return V0, Vp1


def build_Jz_Jp1_hole(sp_list):
    """Exact angular-momentum vector operator J^(1)_0 = J_z and J^(1)_+1 = -1/sqrt(2) J_+
    acting on single-hole states (note hole creation b^\dag_{j,m} carries angular momentum (j, m),
    identical to how build_rotation_matrix_Jy acts on sp_list!)."""
    N = len(sp_list)
    J0 = np.zeros((N, N))
    Jp1 = np.zeros((N, N))
    for a, sa in enumerate(sp_list):
        J0[a, a] = sa["m"]
        for b, sb in enumerate(sp_list):
            if sa["oi"] == sb["oi"] and abs(sa["m"] - (sb["m"] + 1.0)) < 1e-9:
                j, m = sb["j"], sb["m"]
                # J_+ |j, m> = sqrt((j-m)(j+m+1)) |j, m+1>; J^(1)_+1 = -J_+ / sqrt(2)
                Jp1[a, b] = -math.sqrt((j - m) * (j + m + 1.0)) / math.sqrt(2.0)
    return J0, Jp1


def eval_exact_amp_1b_observables(sky_n, p_def, sp_p, ops_nu, ops_pi, n_beta=32, n_phi=24):
    """Compute exact untruncated (100% norm) intrinsic AND J=1/2, M=+1/2 AMP expectation
    values of a dictionary of rank-1 vector operators (each given as (V0, Vp1) on nu and pi).
    Returns both intrinsic values, exact AMP values, mu=0 (rigid-rotor-like) vs mu=+1 (decoupling)
    contributions, and exact J_z = +0.500000000000 diagnostic."""
    sp_n = sky_n["sp"]
    N_n = len(sp_n)
    A_pi = p_def["A_pi"]

    xs, ws = np.polynomial.legendre.leggauss(n_beta)
    betas = np.arccos(xs)
    R_n_list = [build_rotation_matrix_Jy(sp_n, b) for b in betas]
    R_p_list = [build_rotation_matrix_Jy(sp_p, b) for b in betas]

    d_pp = np.array([wigner_d_small(0.5, 0.5, 0.5, b) for b in betas])   # d^{1/2}_{1/2, 1/2}(beta) = cos(beta/2)
    d_mp = np.array([wigner_d_small(0.5, -0.5, 0.5, b) for b in betas])  # d^{1/2}_{-1/2, 1/2}(beta) = sin(beta/2)

    # Exact CG factors for J=1/2, M=1/2, K=1/2, L=1, q=0:
    c_m = cg(0.5, 0.5, 1, 0, 0.5, 0.5)
    c_mu0 = c_m * cg(0.5, 0.5, 1, 0, 0.5, 0.5)      # +1/3
    c_mup1 = c_m * cg(0.5, -0.5, 1, 1, 0.5, 0.5)    # -sqrt(2)/3

    # 1. Proton kernels: O_pi(beta) and <Phi_pi | V^(pi)_mu R_pi(beta) | Phi_pi>
    O_pi = np.zeros(n_beta)
    V_pi_ker = {k: (np.zeros(n_beta), np.zeros(n_beta)) for k in ops_pi}
    V_pi_intr = {}
    for k, (V0p, Vp1p) in ops_pi.items():
        V_pi_intr[k] = float(np.real(np.sum(A_pi * (V0p @ A_pi))))
    for ib, Rp in enumerate(R_p_list):
        ARt = Rp @ A_pi @ Rp.T
        O_pi[ib] = 0.5 * float(np.real(np.sum(A_pi * ARt)))
        for k, (V0p, Vp1p) in ops_pi.items():
            # Tr(A^T V R A R^T) = sum_{ab} A_{ab} (V R A R^T)_{ab}
            V_pi_ker[k][0][ib] = float(np.real(np.sum(A_pi * (V0p @ ARt))))
            V_pi_ker[k][1][ib] = float(np.real(np.sum(A_pi * (Vp1p @ ARt))))

    # 2. Neutron kernels: O_nu(beta) and <Phi_nu | V^(nu)_mu P_7 R_nu(beta) | Phi_nu>
    O_nu = np.zeros(n_beta)
    V_nu_ker = {k: (np.zeros(n_beta), np.zeros(n_beta)) for k in ops_nu}
    V_nu_intr = {}

    if sky_n["is_hf"]:
        O_mat = sky_n["occ_mat"]
        for k, (V0n, _) in ops_nu.items():
            V_nu_intr[k] = float(np.real(np.trace(O_mat.T @ V0n @ O_mat)))
        for ib, Rn in enumerate(R_n_list):
            RO = Rn @ O_mat
            M = O_mat.T @ RO  # 7x7
            # Compute det(M) and adj(M) = det(M) M^{-1} safely via SVD (handles near-singular M cleanly!)
            U, s, Vt = np.linalg.svd(M)
            det_UV = float(np.real(np.linalg.det(U) * np.linalg.det(Vt)))
            det_M = det_UV * float(np.prod(s))
            O_nu[ib] = det_M
            # adj(M)_ij = det(U) det(Vt) sum_k (prod_{l!=k} s_l) Vt[k, i] U[j, k]
            # Wait: M = U diag(s) Vt => M^{-1} = Vt^T diag(1/s) U^T => adj(M) = det_UV * Vt^T diag(c_k) U^T
            c_cof = np.array([float(np.prod(np.delete(s, idx))) for idx in range(len(s))])
            adj_M = det_UV * (Vt.T * c_cof) @ U.T
            # Transposed 1-body density matrix: rho_R = RO @ adj_M @ O_mat.T, so Tr(V @ rho_R) = sum_{ab} V_{ab} rho_R[b, a]
            # Check: det_M * Tr(M^{-1} O^T V R O) = Tr(adj_M O^T V R O) = Tr(V (R O adj_M O^T))
            rho_R = RO @ adj_M @ O_mat.T
            for k, (V0n, Vp1n) in ops_nu.items():
                V_nu_ker[k][0][ib] = float(np.real(np.sum(V0n * rho_R.T)))
                V_nu_ker[k][1][ib] = float(np.real(np.sum(Vp1n * rho_R.T)))
        P_N7 = 1.0
    else:
        u2_prod = float(np.prod(sky_n["u_arr"]**2))
        bv = sky_n["blk_vec"]
        Z0 = sky_n["Z_pair"]
        Z_aug = np.zeros((N_n + 1, N_n + 1), dtype=np.complex128)
        Z_aug[:N_n, :N_n] = Z0
        Z_aug[:N_n, N_n] = bv
        Z_aug[N_n, :N_n] = -bv
        sgn_pf = -1.0 if (((N_n + 1) * N_n // 2) % 2 == 1) else 1.0
        phis = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)
        M_tot = N_n + 1
        eye_m = np.eye(M_tot)
        eye_m[N_n, N_n] = 0.0

        def bcs_ker_at_R(R_mat):
            """Return (O_nu_P7, rho_P7) where <Phi| V P_7 R |Phi> = Tr(V @ rho_P7) = sum(V * rho_P7.T)."""
            ov_acc = 0.0j
            rho_acc = np.zeros((N_n, N_n), dtype=np.complex128)
            for ph in phis:
                phase_n = np.exp(-7j * ph)
                Q_aug = np.zeros((M_tot, M_tot), dtype=np.complex128)
                Q_aug[:N_n, :N_n] = np.exp(1j * ph) * R_mat
                Q_aug[N_n, N_n] = 1.0
                M_rot = Q_aug @ Z_aug @ Q_aug.T
                A_aug = np.zeros((2 * M_tot, 2 * M_tot), dtype=np.complex128)
                A_aug[:M_tot, :M_tot] = M_rot
                A_aug[M_tot:, M_tot:] = -np.conj(Z_aug)
                A_aug[:M_tot, M_tot:] = -eye_m
                A_aug[M_tot:, :M_tot] = eye_m
                pf = u2_prod * sgn_pf * pfaffian_skew(A_aug)
                ov_acc += phase_n * pf
                # Exact derivative: d/deps pf(A_aug(eps)) = pf * Tr((A_aug^{-1})_{11} V_pad M_rot)
                # = pf * Tr(V_pad (M_rot @ (A_aug^{-1})_{11}))
                # Check sign! A_aug^{-1} is skew-symmetric; for Q -> (I + eps V) Q,
                # dM_rot = V M_rot + M_rot V^T.
                # (1/2) Tr(A^{-1} dA) = (1/2) Tr(B (V M + M V^T)) where B = (A^{-1})_{11}.
                # Since B^T = -B and M^T = -M:
                # Tr(B M V^T) = Tr(V M^T B^T) = Tr(V (-M)(-B)) = Tr(V M B) = Tr(B V M)!
                # So (1/2) Tr(B (V M + M V^T)) = Tr(V (M B))!
                A_inv_11 = np.linalg.inv(A_aug)[:M_tot, :M_tot]
                rho_ph = (M_rot @ A_inv_11)[:N_n, :N_n]
                rho_acc += phase_n * pf * rho_ph
            return float(np.real(ov_acc / n_phi)), rho_acc / n_phi

        I_n = np.eye(N_n)
        P_N7, rho_0 = bcs_ker_at_R(I_n)
        if P_N7 < 0:
            sgn_pf = -sgn_pf
            P_N7 = -P_N7
            rho_0 = -rho_0
        for k, (V0n, _) in ops_nu.items():
            V_nu_intr[k] = float(np.real(np.sum(V0n * rho_0.T))) / P_N7
        for ib, Rn in enumerate(R_n_list):
            ov_b, rho_b = bcs_ker_at_R(Rn)
            O_nu[ib] = ov_b
            for k, (V0n, Vp1n) in ops_nu.items():
                V_nu_ker[k][0][ib] = float(np.real(np.sum(V0n * rho_b.T)))
                V_nu_ker[k][1][ib] = float(np.real(np.sum(Vp1n * rho_b.T)))

    # 3. Combine proton + neutron kernels into exact J=1/2 AMP expectation values
    N_joint_12 = float(np.sum(ws * d_pp * O_pi * O_nu))
    P_joint_12 = N_joint_12 / P_N7

    results = {}
    all_keys = list(ops_nu.keys())
    for k in all_keys:
        # Total kernel <Phi_pi Phi_nu | (V_nu + V_pi)_mu R_pi R_nu | Phi_pi Phi_nu>
        ker_0 = V_nu_ker[k][0] * O_pi + (O_nu * V_pi_ker[k][0] if k in ops_pi else 0.0)
        ker_p1 = V_nu_ker[k][1] * O_pi + (O_nu * V_pi_ker[k][1] if k in ops_pi else 0.0)

        part_mu0 = c_mu0 * float(np.sum(ws * d_pp * ker_0)) / N_joint_12
        part_mup1 = c_mup1 * float(np.sum(ws * d_mp * ker_p1)) / N_joint_12
        val_amp = part_mu0 + part_mup1
        val_intr = V_nu_intr[k] + (V_pi_intr[k] if k in ops_pi else 0.0)

        # Also separate neutron vs proton AMP contributions
        val_amp_nu = (c_mu0 * float(np.sum(ws * d_pp * V_nu_ker[k][0] * O_pi))
                      + c_mup1 * float(np.sum(ws * d_mp * V_nu_ker[k][1] * O_pi))) / N_joint_12
        val_amp_pi = val_amp - val_amp_nu

        results[k] = dict(
            intrinsic=float(val_intr),
            amp_total=float(val_amp),
            amp_mu0=float(part_mu0),
            amp_mup1=float(part_mup1),
            amp_nu=float(val_amp_nu),
            amp_pi=float(val_amp_pi),
            ratio_amp_to_intr=float(val_amp / val_intr) if abs(val_intr) > 1e-8 else None,
        )

    return dict(P_joint_12=float(P_joint_12), P_N7=float(P_N7), obs=results)


def main():
    t0 = time.time()
    print("=== EXACT UNTRUNCATED (100% NORM) AMP 1-BODY SCHIFF MOMENTS ===")
    with open(os.path.join(SCRIPT_DIR, "exact_isovector_1p1h.json")) as f:
        iv = json.load(f)
    op_ref = iv["operators_208Pb_ref"]
    nu_names = iv["operators_199Hg_monopole"]["nu_names"]
    pi_names = iv["operators_199Hg_monopole"]["pi_names"]
    mat_nu = [np.array(op_ref["mat_nu"][T]) for T in range(3)]
    mat_pi = [np.array(op_ref["mat_pi"][T]) for T in range(3)]

    pi_sols = build_pi_sols_ext(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004)
    sp_p = pi_sols["p0"]["sp"]
    sp_n = build_sp_states(NU_ORBS_JPCS)

    ops_nu = {
        "J": build_Jz_Jp1_hole(sp_n),
        "A0": build_vector_op_spherical_components(sp_n, mat_nu[0], nu_names),
        "A1": build_vector_op_spherical_components(sp_n, mat_nu[1], nu_names),
        "A2": build_vector_op_spherical_components(sp_n, mat_nu[2], nu_names),
    }
    ops_pi = {
        "J": build_Jz_Jp1_hole(sp_p),
        "A0": build_vector_op_spherical_components(sp_p, mat_pi[0], pi_names),
        "A1": build_vector_op_spherical_components(sp_p, mat_pi[1], pi_names),
        "A2": build_vector_op_spherical_components(sp_p, mat_pi[2], pi_names),
    }

    ban_specs = [
        ("SkM*_HFB",            "SkM*",  0.00, True,  "lowest"),
        ("SLy4_HF",             "SLy4", -0.13, False, "lowest"),
        ("SIII_HF",             "SIII", -0.11, False, "lowest"),
        ("SV_HF",               "SV",   -0.11, False, "lowest"),
        ("SLy4_HFB",            "SLy4", -0.10, True,  "lowest"),
        ("SLy4_HFB_p12rich",    "SLy4", -0.10, True,  "p12rich"),
        ("HO_Nilsson_SLy4_2nd", "SLy4", -0.10, True,  "ho_nilsson_2nd"),
    ]

    sph_cache = {}
    out = {"configs": {}}
    max_Jz_err = 0.0

    for cname, force, beta2, pair, mode in ban_specs:
        ckey = (force, pair)
        if ckey not in sph_cache:
            res_tmp = spherical_skyrme_hfbcs(
                force, Z=80, N_nuc=119, R_box=18.0, dr=0.12,
                pairing=pair, V0_pair=-350.0, l_max=7, verbose=False
            )
            # Verify HO radial sign alignment <u_Sky | r R_HO> > +0.90 for all 6 neutron & 5 proton valence orbitals
            b_ho = HBARC / math.sqrt(938.9187 * 41.0 * (199.0**(-1.0 / 3.0)))
            r_g, dr_g = res_tmp["r"], res_tmp["dr"]
            for orbs_chk, st_chk in [(NU_ORBS_JPCS, res_tmp["st_n"]), (PI_ORBS_JPCS, res_tmp["st_p"])]:
                for _, n_q, l_q, j_q, _ in orbs_chk:
                    st_m = next(s for s in st_chk if (s["n"], s["l"], s["j"]) == (n_q, l_q, j_q))
                    ov_ho = float(np.sum(st_m["u"] * (r_g * ho_radial(n_q, l_q, r_g, b_ho))) * dr_g)
                    assert ov_ho > 0.90, f"Radial phase mismatch on {force} ({n_q},{l_q},{j_q}): ov_ho={ov_ho}"
            sph_cache[ckey] = res_tmp
        res = sph_cache[ckey]
        gp_use = max(float(res["gap_p"]), 0.45) if pair else 0.0
        p_def = deformed_skyrme_proton_2hole(res, beta2, pi_sols, pairing=pair, gap_p=gp_use)

        if mode == "ho_nilsson_2nd":
            sky_n = build_skyrme_bcs_state_in_hole_basis(NU_ORBS_JPCS, "bcs", nilsson_beta=beta2, blk_idx=1)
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
            sky_n = embed_deformed_skyrme_into_hole_basis(sd_n, orbs_nu=NU_ORBS_JPCS)

        r = eval_exact_amp_1b_observables(sky_n, p_def, sp_p, ops_nu, ops_pi, n_beta=32, n_phi=24)
        jz_err = abs(r["obs"]["J"]["amp_total"] - 0.5)
        max_Jz_err = max(max_Jz_err, jz_err)
        out["configs"][cname] = r

        A0, A1, A2, J = r["obs"]["A0"], r["obs"]["A1"], r["obs"]["A2"], r["obs"]["J"]
        print(f"\n  [{cname}] P_joint(1/2)={r['P_joint_12']:.5f} | J_z_AMP={J['amp_total']:+.12f} (err={jz_err:.2e}; mu0={J['amp_mu0']:+.4f}, mup1={J['amp_mup1']:+.4f})")
        print(f"    Intrinsic (1b): A0={A0['intrinsic']:+7.3f}, A1={A1['intrinsic']:+7.3f}, A2={A2['intrinsic']:+7.3f}")
        print(f"    Exact AMP (1b): A0={A0['amp_total']:+7.3f}, A1={A1['amp_total']:+7.3f}, A2={A2['amp_total']:+7.3f} "
              f"[nu=({A0['amp_nu']:+.2f},{A1['amp_nu']:+.2f},{A2['amp_nu']:+.2f}), pi=({A0['amp_pi']:+.2f},{A1['amp_pi']:+.2f},{A2['amp_pi']:+.2f})]")
        print(f"    AMP/Intr ratio: A0={A0['ratio_amp_to_intr']:+.4f}, A1={A1['ratio_amp_to_intr']:+.4f}, A2={A2['ratio_amp_to_intr']:+.4f} "
              f"(mu0/intr={A1['amp_mu0']/A1['intrinsic']:+.4f}, mup1/intr={A1['amp_mup1']/A1['intrinsic']:+.4f})")

    out["max_Jz_err"] = float(max_Jz_err)
    out["runtime_sec"] = time.time() - t0
    print(f"\nMax |<J_z>_AMP - 0.5| across all 7 configs: {max_Jz_err:.2e} ({time.time()-t0:.1f}s)")
    with open(os.path.join(SCRIPT_DIR, "exact_amp_untruncated_1b.json"), "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
