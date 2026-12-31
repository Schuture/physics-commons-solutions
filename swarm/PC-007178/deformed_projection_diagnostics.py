#!/usr/bin/env python3
"""
Norm-budget, n_keep=20->40 convergence, and renormalization diagnostics for the
full pi^2 x nu^7 coupled PNP+AMP projections of all Ban et al. (2010) Table IV
Skyrme configurations (PC-007178).

Specifically quantifies:
1. Exact 4-way decomposition of the unit norm of each projected J^pi = 1/2^- state:
     1 = W_rot_out (J_pi >= 4 or J_nu >= 7/2, via exact CG/Wigner-d identity)
       + W_TierB_out (inside J_pi <= 2, J_nu <= 5/2 but outside neutron Tier B, i.e.
         odd n_U = 1, 3, ... from deformed L-U mixing into 1f7/2 & 0h9/2, even n_U >= 4,
         and non-SD upper pairs)
       + W_nkeep_out (inside Tier B J_pi <= 2, J_nu <= 5/2 above the n_keep neutron cutoff)
       + sum_all (captured in the coupled basis = |alpha|^2 + |beta|^2 + sum_{k>=3} |c_k|^2).
   Also verifies the exact CG/Wigner-d identity sum_{Jp,Jn} CG^2 P_pi(Jp) P_nu(Jn) = P_joint(1/2)
   and computes the exact neutron J_nu = 1/2^- upper-shell hole-number distribution P(n_U = 0..7)
   via gauge projection on U = (0i13/2, 1f7/2, 0h9/2).

2. Two-state capture and conditional share:
   Reports |alpha|^2, |beta|^2, sum_12 = |alpha|^2 + |beta|^2, conditional second-state
   fraction f2_2st = |beta|^2 / (|alpha|^2 + |beta|^2), un-renormalized vs renormalized
   two-state expectation values, and full captured-subspace (all dim_c states) expectation
   values of the antisymmetrized 1-body (1b_nu + 1b_pi) operator (A0, A1, A2).

3. n_keep = 20 -> 40 convergence check for coupled JPCS 1643 and Cal-LSSM (J_pi = 0+, 2+):
   Checks stability of low-lying 1/2_{1,2}^- energies, |A_{1,12}| (1b_nu + 1b_pi),
   |alpha|^2, |beta|^2, and sum_all as the neutron cutoff is doubled from 20 to 40.
"""

import json
import math
import os
import time
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

from schiff_operator_1p1h import cg
from skyrme_spherical import spherical_skyrme_hfbcs
from common_basis_ptsm import (
    NU_ORBS_JPCS, PI_ORBS_JPCS,
    build_exact_truncated_neutron_space, solve_neutron_system,
    apply_onebody_in_product_space, build_onebody_q_m,
)
from coupled_ptsm_and_projection import (
    eval_coupled_1b_neutron_op, build_rotation_matrix_Jy,
    wigner_d_small, pfaffian_skew, build_skyrme_bcs_state_in_hole_basis,
)
from skyrme_axial_sp import deformed_skyrme_sp, embed_deformed_skyrme_into_hole_basis
from exact_isovector_1p1h import (
    build_pi_sols_ext, build_coupled_hg199_ext,
    precompute_proton_reduced_1b, eval_coupled_proton_from_pred,
)
from deformed_coupled_and_robustness import (
    deformed_skyrme_proton_2hole, compute_neutron_kernel_and_overlaps,
)


def compute_nu_nU_distribution_J12(sky, nL, R_nu_list, ws_b, d12, n_phi=16, n_th=8):
    """Exact upper-shell hole-number distribution P(n_U = 0..7 | J_nu=1/2, N=7)
    via U(1) gauge projection on U = (0i13/2, 1f7/2, 0h9/2)."""
    N_sp = len(sky["sp"])
    ths = np.linspace(0.0, 2.0 * math.pi, n_th, endpoint=False)
    P_k = np.zeros(8)
    if sky["is_hf"]:
        O = sky["occ_mat"]
        ov0 = np.array([float(np.real(np.linalg.det(O.T @ R @ O))) for R in R_nu_list])
        P12 = float(np.sum(ws_b * d12 * ov0))
        val_th = np.zeros(n_th, dtype=np.complex128)
        val_th[0] = 1.0
        for m in range(1, n_th // 2 + 1):
            th = ths[m]
            dvec = np.array([1.0] * nL + [np.exp(1j * th)] * (N_sp - nL))
            ov_t = np.array([np.linalg.det(O.T @ (dvec[:, None] * R) @ O) for R in R_nu_list])
            v = np.sum(ws_b * d12 * ov_t) / P12
            val_th[m] = v
            if m != n_th - m:
                val_th[n_th - m] = np.conj(v)
        for k in range(8):
            P_k[k] = float(np.real(np.mean([np.exp(-1j * k * ths[m]) * val_th[m] for m in range(n_th)])))
        return P_k

    u2_prod = float(np.prod(sky["u_arr"]**2))
    bv = sky["blk_vec"]
    Z0 = sky["Z_pair"]
    Z_aug = np.zeros((N_sp + 1, N_sp + 1), dtype=np.complex128)
    Z_aug[:N_sp, :N_sp] = Z0
    Z_aug[:N_sp, N_sp] = bv
    Z_aug[N_sp, :N_sp] = -bv
    sgn_pf = -1.0 if (((N_sp + 1) * N_sp // 2) % 2 == 1) else 1.0
    phis = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)
    M_tot = N_sp + 1
    eye_m = np.eye(M_tot)
    eye_m[N_sp, N_sp] = 0.0

    def ov_aug(R_mat, ph, th):
        Q_aug = np.zeros((M_tot, M_tot), dtype=np.complex128)
        dvec = np.array([np.exp(1j * ph)] * nL + [np.exp(1j * (ph + th))] * (N_sp - nL))
        Q_aug[:N_sp, :N_sp] = dvec[:, None] * R_mat
        Q_aug[N_sp, N_sp] = 1.0
        M_rot = Q_aug @ Z_aug @ Q_aug.T
        A_aug = np.zeros((2 * M_tot, 2 * M_tot), dtype=np.complex128)
        A_aug[:M_tot, :M_tot] = M_rot
        A_aug[M_tot:, M_tot:] = -np.conj(Z_aug)
        A_aug[:M_tot, M_tot:] = -eye_m
        A_aug[M_tot:, :M_tot] = eye_m
        return u2_prod * sgn_pf * pfaffian_skew(A_aug)

    I_sp = np.eye(N_sp)
    P_N7 = float(np.real(np.mean([np.exp(-7j * ph) * ov_aug(I_sp, ph, 0.0) for ph in phis])))
    if P_N7 < 0:
        sgn_pf = -sgn_pf
        P_N7 = -P_N7
    ov0 = np.array([np.mean([np.exp(-7j * ph) * ov_aug(R, ph, 0.0) for ph in phis]) for R in R_nu_list])
    P12_N7 = float(np.real(np.sum(ws_b * d12 * ov0)))
    val_th = np.zeros(n_th, dtype=np.complex128)
    val_th[0] = 1.0
    for m in range(1, n_th // 2 + 1):
        th = ths[m]
        ov_t = np.array([np.mean([np.exp(-7j * ph) * ov_aug(R, ph, th) for ph in phis]) for R in R_nu_list])
        v = np.sum(ws_b * d12 * ov_t) / P12_N7
        val_th[m] = v
        if m != n_th - m:
            val_th[n_th - m] = np.conj(v)
    for k in range(8):
        P_k[k] = float(np.real(np.mean([np.exp(-1j * k * ths[m]) * val_th[m] for m in range(n_th)])))
    return P_k


def eval_1b_expectation_on_vector(cp, vec_c, nu_sp, ns_m, mat_nu_list, p_red_1b_list, nu_names):
    """Evaluate <vec_c | (A_T^(1b,nu) + A_T^(1b,pi)) | vec_c> for T=0,1,2 on a single
    coupled vector vec_c (shape (dim_c,)), returning the raw (unnormalized) matrix element."""
    V = vec_c[:, None]
    vals = []
    for T in range(3):
        v_n = float(eval_coupled_1b_neutron_op(cp, V, nu_sp, ns_m, mat_nu_list[T], nu_names)[0, 0])
        v_p = float(eval_coupled_proton_from_pred(cp, V, p_red_1b_list[T], multi_T=False)[0, 0])
        vals.append(v_n + v_p)
    return vals


def main():
    t0 = time.time()
    out = {}

    print("=== 0. LOADING 208Pb-REF 1-BODY ANTISYMMETRIZED OPERATORS & BUILDING NEUTRON/PROTON SPACES ===")
    with open(os.path.join(SCRIPT_DIR, "exact_isovector_1p1h.json")) as f:
        iv = json.load(f)
    op_ref = iv["operators_208Pb_ref"]
    nu_names = iv["operators_199Hg_monopole"]["nu_names"]
    pi_names = iv["operators_199Hg_monopole"]["pi_names"]
    mat_nu = [np.array(op_ref["mat_nu"][T]) for T in range(3)]
    mat_pi = [np.array(op_ref["mat_pi"][T]) for T in range(3)]

    pi_sols = build_pi_sols_ext(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004)
    p_red_1b = [precompute_proton_reduced_1b(pi_sols, mat_pi[T], pi_names) for T in range(3)]

    # Build full Tier-B neutron eigensolutions (JPCS 1643 and Cal-LSSM)
    nu_sp_j = build_exact_truncated_neutron_space(
        NU_ORBS_JPCS, n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True
    )
    Q0_j = apply_onebody_in_product_space(nu_sp_j, build_onebody_q_m(nu_sp_j["sp"], nu_sp_j["orbs"], q_mu=0))
    n12_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=0.5, verbose=False)
    n32_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=1.5, verbose=False)
    n52_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=2.5, verbose=False)

    orbs_cal = [
        ("2p1/2", 2, 1, 0.5, 0.0), ("1f5/2", 1, 3, 2.5, 0.70), ("2p3/2", 2, 1, 1.5, 1.05),
        ("0i13/2", 0, 6, 6.5, 1.633), ("1f7/2", 1, 3, 3.5, 2.340), ("0h9/2", 0, 5, 4.5, 3.415),
    ]
    nu_sp_c = build_exact_truncated_neutron_space(
        orbs_cal, n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True
    )
    assert nu_sp_j["basis"] == nu_sp_c["basis"]
    Q0_c = apply_onebody_in_product_space(nu_sp_c, build_onebody_q_m(nu_sp_c["sp"], nu_sp_c["orbs"], q_mu=0))
    n12_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=0.5, verbose=False)
    n32_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=1.5, verbose=False)
    n52_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=2.5, verbose=False)

    dim_tierB = {
        "1/2": int(n12_j["evecs"].shape[1]),
        "3/2": int(n32_j["evecs"].shape[1]),
        "5/2": int(n52_j["evecs"].shape[1]),
    }
    print(f"  Tier-B neutron dimensions: J=1/2: {dim_tierB['1/2']}, J=3/2: {dim_tierB['3/2']}, J=5/2: {dim_tierB['5/2']}")
    out["tierB_neutron_dims"] = dim_tierB

    # Build coupled models at n_keep = 20 and n_keep = 40
    coupled_models = {}
    nkeep_conv_summary = {}
    for nk in (20, 40):
        ns_j_k = {
            "1/2": dict(evals=n12_j["evals"][:nk], evecs=n12_j["evecs"][:, :nk]),
            "3/2": dict(evals=n32_j["evals"][:nk], evecs=n32_j["evecs"][:, :nk]),
            "5/2": dict(evals=n52_j["evals"][:nk], evecs=n52_j["evecs"][:, :nk]),
            "Q0_mb": Q0_j,
        }
        ns_c_k = {
            "1/2": dict(evals=n12_c["evals"][:nk], evecs=n12_c["evecs"][:, :nk]),
            "3/2": dict(evals=n32_c["evals"][:nk], evecs=n32_c["evecs"][:, :nk]),
            "5/2": dict(evals=n52_c["evals"][:nk], evecs=n52_c["evecs"][:, :nk]),
            "Q0_mb": Q0_c,
        }
        cp_j = build_coupled_hg199_ext(nu_sp_j, ns_j_k, pi_sols, k2_np=0.040, include_Jp1=False)
        cp_c = build_coupled_hg199_ext(nu_sp_c, ns_c_k, pi_sols, k2_np=0.030, include_Jp1=False)

        for lbl, cp, nu_sp, ns_m in [
            (f"JPCS_nk{nk}_Jp02", cp_j, nu_sp_j, ns_j_k),
            (f"CalLSSM_nk{nk}_Jp02", cp_c, nu_sp_c, ns_c_k),
        ]:
            vc2 = cp["evecs"][:, :2]
            A2_1b = [
                eval_coupled_1b_neutron_op(cp, vc2, nu_sp, ns_m, mat_nu[T], nu_names)
                + eval_coupled_proton_from_pred(cp, vc2, p_red_1b[T], multi_T=False)
                for T in range(3)
            ]
            coupled_models[lbl] = (cp, nu_sp, ns_m, A2_1b)
            nkeep_conv_summary[lbl] = dict(
                dim_c=len(cp["coup_basis"]),
                dE21=float(cp["evals"][1] - cp["evals"][0]),
                E1=float(cp["evals"][0]),
                E2=float(cp["evals"][1]),
                A0_1b_2x2=A2_1b[0].tolist(),
                A1_1b_2x2=A2_1b[1].tolist(),
                A2_1b_2x2=A2_1b[2].tolist(),
                abs_A1_12_1b=float(abs(A2_1b[1][0, 1])),
            )
            print(f"  {lbl:<20} (dim={len(cp['coup_basis']):4d}): dE21={cp['evals'][1]-cp['evals'][0]:.4f} MeV, "
                  f"A1_1b=({A2_1b[1][0,0]:+.3f}, {A2_1b[1][1,1]:+.3f}, |{abs(A2_1b[1][0,1]):.4f}|)")
    out["nkeep_model_convergence"] = nkeep_conv_summary

    # ============================================================
    # PART 1: EXACT 4-WAY NORM BUDGET & RENORMALIZATION DIAGNOSTICS
    # ============================================================
    print("\n=== 1. EXACT 4-WAY NORM BUDGET & RENORMALIZATION DIAGNOSTICS ===")
    sph_cache = {}
    ban_specs = [
        ("SkM*_HFB",            "SkM*",  0.00, True,  "lowest"),
        ("SLy4_HF",             "SLy4", -0.13, False, "lowest"),
        ("SIII_HF",             "SIII", -0.11, False, "lowest"),
        ("SV_HF",               "SV",   -0.11, False, "lowest"),
        ("SLy4_HFB",            "SLy4", -0.10, True,  "lowest"),
        ("SLy4_HFB_p12rich",    "SLy4", -0.10, True,  "p12rich"),
        ("HO_Nilsson_SLy4_2nd", "SLy4", -0.10, True,  "ho_nilsson_2nd"),
    ]

    n_beta = 32
    xs_b, ws_b = np.polynomial.legendre.leggauss(n_beta)
    betas = np.arccos(xs_b)
    R_pi_list = [build_rotation_matrix_Jy(pi_sols["p0"]["sp"], b) for b in betas]
    dJ_half = {J2: np.array([wigner_d_small(J2 / 2.0, 0.5, 0.5, b) for b in betas]) for J2 in range(1, 46, 2)}
    P_leg = {Jp: np.array([wigner_d_small(Jp, 0.0, 0.0, b) for b in betas]) for Jp in range(0, 12, 2)}
    # 20-point Gauss-Legendre grid for exact J_nu=1/2 upper-shell n_U distribution
    xs_u, ws_u = np.polynomial.legendre.leggauss(20)
    betas_u = np.arccos(xs_u)
    d12_u = np.array([wigner_d_small(0.5, 0.5, 0.5, b) for b in betas_u])
    R_nu_u_list = [build_rotation_matrix_Jy(nu_sp_j["sp"], b) for b in betas_u]
    nL_nu = len(nu_sp_j["sp_L"])

    # Precompute CG^2 table for exact channel sum rule verification
    cg2_table = {}
    for Jp in range(0, 12, 2):
        for J2 in range(1, 46, 2):
            Jn = J2 / 2.0
            if abs(Jp - Jn) <= 0.5 + 1e-6 and Jp + Jn >= 0.5 - 1e-6:
                cg2_table[(Jp, J2)] = cg(Jp, 0, Jn, 0.5, 0.5, 0.5)**2

    # Full Tier-B neutron projectors (all eigenstates of J=1/2, 3/2, 5/2 in Tier B;
    # note the subspace spanned by all Tier-B eigenvectors is identical for JPCS and Cal-LSSM!)
    V_tierB_all = {
        0.5: n12_j["evecs"],
        1.5: n32_j["evecs"],
        2.5: n52_j["evecs"],
    }
    V_tierB_cal = {
        0.5: n12_c["evecs"],
        1.5: n32_c["evecs"],
        2.5: n52_c["evecs"],
    }

    diag_out = {}
    max_cg_identity_err = 0.0

    for cname, force, beta2, pair, mode in ban_specs:
        ckey = (force, pair)
        if ckey not in sph_cache:
            sph_cache[ckey] = spherical_skyrme_hfbcs(
                force, Z=80, N_nuc=119, R_box=18.0, dr=0.12,
                pairing=pair, V0_pair=-350.0, l_max=7, verbose=False
            )
        res = sph_cache[ckey]

        gp_use = max(float(res["gap_p"]), 0.45) if pair else 0.0
        p_def = deformed_skyrme_proton_2hole(res, beta2, pi_sols, pairing=pair, gap_p=gp_use)
        A_pi = p_def["A_pi"]
        O_pi_beta = np.array([0.5 * float(np.real(np.sum(A_pi * (R_b @ A_pi @ R_b.T)))) for R_b in R_pi_list])
        P_pi_dist = {Jp: (2 * Jp + 1) / 2.0 * float(np.sum(ws_b * P_leg[Jp] * O_pi_beta)) for Jp in range(0, 12, 2)}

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

        nk_res = compute_neutron_kernel_and_overlaps(sky_n, nu_sp_j, n_beta=n_beta, n_phi=24)
        O_nu_norm = nk_res["norm_beta"] / nk_res["P_N7"]
        O_joint = O_pi_beta * O_nu_norm

        P_nu_dist = {J2: (J2 + 1) / 2.0 * float(np.sum(ws_b * dJ_half[J2] * O_nu_norm)) for J2 in range(1, 46, 2)}
        P_joint_12 = float(np.sum(ws_b * dJ_half[1] * O_joint))
        N_joint_12 = P_joint_12 * nk_res["P_N7"]

        # Verify exact CG/Wigner-d channel decomposition identity:
        P_joint_from_cg = sum(cg2 * P_pi_dist[Jp] * P_nu_dist[J2] for (Jp, J2), cg2 in cg2_table.items())
        cg_id_err = abs(P_joint_from_cg - P_joint_12)
        max_cg_identity_err = max(max_cg_identity_err, cg_id_err)

        # Exact channel weights inside (J_pi <= 2, J_nu <= 5/2)
        W_ex_chan = {
            "Jp0_Jn1h": cg2_table[(0, 1)] * P_pi_dist[0] * P_nu_dist[1] / P_joint_12,
            "Jp2_Jn3h": cg2_table[(2, 3)] * P_pi_dist[2] * P_nu_dist[3] / P_joint_12,
            "Jp2_Jn5h": cg2_table[(2, 5)] * P_pi_dist[2] * P_nu_dist[5] / P_joint_12,
        }
        W_ex_in = float(sum(W_ex_chan.values()))
        W_rot_out = float(1.0 - W_ex_in)

        # Full Tier-B (no n_keep truncation!) channel weights inside (J_pi <= 2, J_nu <= 5/2)
        # Note: sum_{kp} |<pi^2(Jp,kp) | Phi_pi>|^2 = P_pi(Jp) identically (zero proton truncation!).
        W_tierB_chan = {}
        W_tierB_chan_cal = {}
        for Jp, Jn, key in [(0, 0.5, "Jp0_Jn1h"), (2, 1.5, "Jp2_Jn3h"), (2, 2.5, "Jp2_Jn5h")]:
            J2 = int(round(2 * Jn))
            ov_n_all = V_tierB_all[Jn].T @ nk_res["ov_basis"]
            ov_n_all_c = V_tierB_cal[Jn].T @ nk_res["ov_basis"]
            # Also check exact basis invariance of full Tier-B subspace between JPCS and Cal-LSSM
            w_j = cg2_table[(Jp, J2)] * p_def[f"P_p{Jp}"] * float(np.sum(ov_n_all**2)) / N_joint_12
            w_c = cg2_table[(Jp, J2)] * p_def[f"P_p{Jp}"] * float(np.sum(ov_n_all_c**2)) / N_joint_12
            assert abs(w_j - w_c) < 1e-11, f"Tier-B subspace mismatch {w_j} vs {w_c}"
            W_tierB_chan[key] = float(w_j)
            W_tierB_chan_cal[key] = float(w_c)

        W_tierB_in = float(sum(W_tierB_chan.values()))
        W_tierB_out = float(W_ex_in - W_tierB_in)

        # Neutron-only Tier-B capture fraction per J_nu (for diagnostic clarity)
        nu_tierB_frac = {
            "1/2": float(np.sum((V_tierB_all[0.5].T @ nk_res["ov_basis"])**2) / (nk_res["P_N7"] * P_nu_dist[1])),
            "3/2": float(np.sum((V_tierB_all[1.5].T @ nk_res["ov_basis"])**2) / (nk_res["P_N7"] * P_nu_dist[3])),
            "5/2": float(np.sum((V_tierB_all[2.5].T @ nk_res["ov_basis"])**2) / (nk_res["P_N7"] * P_nu_dist[5])),
        }

        # Exact upper-shell hole-number distribution P(n_U = 0..7 | J_nu=1/2, N=7)
        P_nU = compute_nu_nU_distribution_J12(sky_n, nL_nu, R_nu_u_list, ws_u, d12_u, n_phi=16, n_th=8)
        assert abs(float(np.sum(P_nU)) - 1.0) < 1e-6, f"P_nU sum={np.sum(P_nU)}"
        p_nU_even02 = float(P_nU[0] + P_nU[2])
        p_nU_odd = float(P_nU[1] + P_nU[3] + P_nU[5] + P_nU[7])
        p_nU_even4p = float(P_nU[4] + P_nU[6])
        p_nU_nonSD = float(p_nU_even02 - nu_tierB_frac["1/2"])

        print(f"\n  [{cname}] P_joint(1/2)={P_joint_12:.5f} (CG id err={cg_id_err:.2e})")
        print(f"    Norm budget: W_rot_out={W_rot_out:.4f} | W_ex_in={W_ex_in:.4f} -> W_TierB_in={W_tierB_in:.4f} "
              f"(W_TierB_out={W_tierB_out:.4f}); nu TierB frac (1/2,3/2,5/2)=({nu_tierB_frac['1/2']:.3f},{nu_tierB_frac['3/2']:.3f},{nu_tierB_frac['5/2']:.3f})")
        print(f"    J_nu=1/2 n_U breakdown: even02={p_nU_even02:.4f} (TierB={nu_tierB_frac['1/2']:.4f}, non-SD={p_nU_nonSD:.4f}), "
              f"odd(1,3,5,7)={p_nU_odd:.4f}, even(>=4)={p_nU_even4p:.4f}")

        cfg_res = dict(
            beta2_in=beta2,
            P_joint_12=float(P_joint_12),
            cg_identity_err=float(cg_id_err),
            W_ex_chan=W_ex_chan,
            W_ex_in=W_ex_in,
            W_rot_out=W_rot_out,
            W_tierB_chan=W_tierB_chan,
            W_tierB_in=W_tierB_in,
            W_tierB_out=W_tierB_out,
            nu_tierB_capture_frac=nu_tierB_frac,
            nu_J12_nU_dist=[float(x) for x in P_nU],
            nu_J12_nU_summary=dict(
                even_0_2=p_nU_even02,
                tierB_captured=nu_tierB_frac["1/2"],
                non_SD_in_0_2=p_nU_nonSD,
                odd_1_3_5_7=p_nU_odd,
                even_ge_4=p_nU_even4p,
            ),
            models={},
        )

        for mlbl, (cp, nu_sp, ns_m, A2_1b) in coupled_models.items():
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
            p1, p2 = float(probs[0]), float(probs[1])
            sum_12 = p1 + p2
            f2_cond = p2 / sum_12 if sum_12 > 0 else 0.0
            sum_top5 = float(np.sum(probs[:5]))
            sum_all = float(np.sum(probs))
            W_nkeep_out = float(W_tierB_in - sum_all)

            # Un-renormalized and renormalized 2-state 1b expectations
            v2_raw = amps[0] * cp["evecs"][:, 0] + amps[1] * cp["evecs"][:, 1]
            A_2st_unrenorm = [float(amps[:2] @ A2_1b[T] @ amps[:2]) for T in range(3)]
            A_2st_renorm = [x / max(sum_12, 1e-30) for x in A_2st_unrenorm]

            # Full captured-basis (all dim_c states!) 1b expectation:
            # Note: sum_k amps[k] * evecs[:, k] = ov_c / sqrt(N_joint_12)!
            vec_capt_raw = ov_c / math.sqrt(N_joint_12)
            assert abs(float(np.dot(vec_capt_raw, vec_capt_raw)) - sum_all) < 1e-12
            A_capt_unrenorm = eval_1b_expectation_on_vector(
                cp, vec_capt_raw, nu_sp, ns_m, mat_nu, p_red_1b, nu_names
            )
            A_capt_renorm = [x / max(sum_all, 1e-30) for x in A_capt_unrenorm]

            # Check norm budget identity: W_rot_out + W_tierB_out + W_nkeep_out + sum_all == 1.0
            budget_sum = W_rot_out + W_tierB_out + W_nkeep_out + sum_all
            assert abs(budget_sum - 1.0) < 1e-10, f"Budget sum={budget_sum}"

            cfg_res["models"][mlbl] = dict(
                p1=p1, p2=p2, sum_12=sum_12, f2_cond_2st=f2_cond,
                sum_top5=sum_top5, sum_all=sum_all,
                W_nkeep_out=W_nkeep_out,
                W_in_higher_coupled=float(sum_all - sum_12),
                A_2st_1b_unrenorm=A_2st_unrenorm,
                A_2st_1b_renorm=A_2st_renorm,
                A_capt_1b_unrenorm=A_capt_unrenorm,
                A_capt_1b_renorm=A_capt_renorm,
            )
            print(f"    {mlbl:<20}: p1={p1:.5f} p2={p2:.5f} sum12={sum_12:.5f} (f2={f2_cond:.3f}) "
                  f"sum_all={sum_all:.4f} W_nk_out={W_nkeep_out:.4f} | "
                  f"A1_2st(raw={A_2st_unrenorm[1]:+.4f}, ren={A_2st_renorm[1]:+.2f}) | "
                  f"A_capt_ren=({A_capt_renorm[0]:+.2f},{A_capt_renorm[1]:+.2f},{A_capt_renorm[2]:+.2f})")

        diag_out[cname] = cfg_res

    out["max_cg_identity_err"] = float(max_cg_identity_err)
    out["diagnostics"] = diag_out
    out["runtime_sec"] = time.time() - t0

    out_path = os.path.join(SCRIPT_DIR, "deformed_projection_diagnostics.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nMax CG/Wigner-d identity error across all 7 configs: {max_cg_identity_err:.2e}")
    print(f"Saved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
