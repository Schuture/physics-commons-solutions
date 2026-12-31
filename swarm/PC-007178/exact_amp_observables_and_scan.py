#!/usr/bin/env python3
"""
Exact 100%-norm untruncated angular-momentum- and particle-number-projected (AMP)
electromagnetic, spin, and spin-dipole Schiff observables across all Ban et al. (2010)
Table IV configurations, plus a continuous oblate deformation scan (beta2 = 0 -> -0.13)
along both Omega^pi = 1/2^- branches of SLy4_HFB (PC-007178).

Zero Tier-B truncation, zero n_keep truncation, zero J_pi <= 2 truncation:
evaluates exact projected expectation values of:
  - Orbital and spin angular momentum: <L_z^nu>, <S_z^nu>, <L_z^pi>, <S_z^pi>
    (exact sum-rule self-check: <L_z^nu + S_z^nu + L_z^pi + S_z^pi>_AMP = +0.500000000000)
  - Spin polarizations: <sigma_nu_z>_AMP, <sigma_pi_z>_AMP
  - Magnetic dipole moments: mu_free (g_s = 1.0 g_s^free) and mu_08 (g_s = 0.8 g_s^free,
    Yanase & Shimizu 2020 convention; expt +0.506 mu_N, LSSM 0.459 / 0.612 mu_N)
  - Neutron spin-dipole Schiff moment s_n = <S_2>_AMP and bare b_AMP = 1.0147 s_n
    (directly comparing against Ban et al. Table IV positive b = +0.3 to +1.3 and
    LSSM s_n(1/2_1^-) = +2.44 fm^2 vs s_n(1/2_2^-) = -1.46 fm^2)
  - Antisymmetrized 1-body Schiff moments (A0, A1, A2).
"""

import json
import math
import os
import time
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

from schiff_operator_1p1h import cg, HBARC
from skyrme_spherical import spherical_skyrme_hfbcs
from common_basis_ptsm import NU_ORBS_JPCS, PI_ORBS_JPCS, build_sp_states
from coupled_ptsm_and_projection import (
    build_rotation_matrix_Jy, wigner_d_small,
    build_skyrme_bcs_state_in_hole_basis,
)
from skyrme_axial_sp import deformed_skyrme_sp, embed_deformed_skyrme_into_hole_basis
from exact_isovector_1p1h import build_pi_sols_ext
from deformed_coupled_and_robustness import (
    deformed_skyrme_proton_2hole, build_mu_pi_5x5,
)
from em_and_convergence_suite import build_mu_6x6
from exact_amp_untruncated_1b import (
    build_vector_op_spherical_components, build_Jz_Jp1_hole,
    eval_exact_amp_1b_observables,
)

# Conversion from s_n [fm^2] to Ban's b [10^-2 e fm^3] (m_pi+ = 139.570 MeV)
CONV_SN_TO_B = 1.0147


def build_ls_orb_matrices(orbs_list):
    """Build orbital-space m=+1/2 matrices for l_z and s_z = (1/2) sigma_z
    (so l_z + s_z = j_z identically)."""
    n_o = len(orbs_list)
    L_mat = np.zeros((n_o, n_o))
    S_mat = np.zeros((n_o, n_o))
    for i, (_, n1, l1, j1, _) in enumerate(orbs_list):
        for k, (_, n2, l2, j2, _) in enumerate(orbs_list):
            if n1 != n2 or l1 != l2:
                continue
            lv, sv = 0.0, 0.0
            for ms in (-0.5, 0.5):
                ml = 0.5 - ms
                if abs(ml) <= l1:
                    c12 = cg(l1, ml, 0.5, ms, j1, 0.5) * cg(l2, ml, 0.5, ms, j2, 0.5)
                    lv += c12 * ml
                    sv += c12 * ms
            L_mat[i, k] = lv
            S_mat[i, k] = sv
    return L_mat, S_mat


def main():
    t0 = time.time()
    print("=== EXACT 100%-NORM UNTRUNCATED AMP OBSERVABLES & OBLATE DEFORMATION SCAN ===")
    with open(os.path.join(SCRIPT_DIR, "exact_isovector_1p1h.json")) as f:
        iv = json.load(f)
    with open(os.path.join(SCRIPT_DIR, "schiff_1p1h_ops.json")) as f:
        ops_dir = json.load(f)

    op_ref = iv["operators_208Pb_ref"]
    nu_names = iv["operators_199Hg_monopole"]["nu_names"]
    pi_names = iv["operators_199Hg_monopole"]["pi_names"]
    mat_nu = [np.array(op_ref["mat_nu"][T]) for T in range(3)]
    mat_pi = [np.array(op_ref["mat_pi"][T]) for T in range(3)]

    # Align mat_S2 from schiff_1p1h_ops.json to nu_names order
    dir_orbs = ops_dir["orbs"]
    mat_S2_dir = np.array(ops_dir["mat_S2"])
    idx_d = [dir_orbs.index(nm) for nm in nu_names]
    mat_S2_nu = mat_S2_dir[np.ix_(idx_d, idx_d)]

    # Build L_z, S_z, sigma_z, and mu (free & 0.8*g_s) on neutron and proton valence spaces
    nu_orbs_ordered = [next(o for o in NU_ORBS_JPCS if o[0] == nm) for nm in nu_names]
    pi_orbs_ordered = [next(o for o in PI_ORBS_JPCS if o[0] == nm) for nm in pi_names]
    L_nu, S_nu = build_ls_orb_matrices(nu_orbs_ordered)
    L_pi, S_pi = build_ls_orb_matrices(pi_orbs_ordered)

    # Check exact l_z + s_z = j_z = 0.5 * I on diagonal (and 0 off-diagonal)
    assert np.max(np.abs((L_nu + S_nu) - 0.5 * np.eye(len(nu_names)))) < 1e-13
    assert np.max(np.abs((L_pi + S_pi) - 0.5 * np.eye(len(pi_names)))) < 1e-13

    # Build mu matrices (both free g_s and Yanase 2020 0.8*g_s)
    # Note: build_mu_6x6 uses dir_orbs order! Reorder to nu_names and verify against -3.826085 * S_nu
    mu_nu_08_chk = build_mu_6x6(dir_orbs, gs_quench=0.8)[np.ix_(idx_d, idx_d)]
    mu_nu_free = (-3.826085) * S_nu
    mu_nu_08 = (0.8 * -3.826085) * S_nu
    assert np.max(np.abs(mu_nu_08 - mu_nu_08_chk)) < 1e-12

    mu_pi_free = build_mu_pi_5x5(pi_names, gs_quench=1.0)
    mu_pi_08 = build_mu_pi_5x5(pi_names, gs_quench=0.8)
    assert np.max(np.abs(mu_pi_free - (1.0 * L_pi + 5.585695 * S_pi))) < 1e-12
    assert np.max(np.abs(mu_pi_08 - (1.0 * L_pi + 0.8 * 5.585695 * S_pi))) < 1e-12

    pi_sols = build_pi_sols_ext(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004)
    sp_p = pi_sols["p0"]["sp"]
    sp_n = build_sp_states(NU_ORBS_JPCS)

    zeros_n = (np.zeros((len(sp_n), len(sp_n))), np.zeros((len(sp_n), len(sp_n))))
    zeros_p = (np.zeros((len(sp_p), len(sp_p))), np.zeros((len(sp_p), len(sp_p))))

    ops_nu = {
        "J":       build_Jz_Jp1_hole(sp_n),
        "L_nu":    build_vector_op_spherical_components(sp_n, L_nu, nu_names),
        "S_nu":    build_vector_op_spherical_components(sp_n, S_nu, nu_names),
        "L_pi":    zeros_n,
        "S_pi":    zeros_n,
        "mu_free": build_vector_op_spherical_components(sp_n, mu_nu_free, nu_names),
        "mu_08":   build_vector_op_spherical_components(sp_n, mu_nu_08, nu_names),
        "s_n":     build_vector_op_spherical_components(sp_n, mat_S2_nu, nu_names),
        "A0":      build_vector_op_spherical_components(sp_n, mat_nu[0], nu_names),
        "A1":      build_vector_op_spherical_components(sp_n, mat_nu[1], nu_names),
        "A2":      build_vector_op_spherical_components(sp_n, mat_nu[2], nu_names),
    }
    ops_pi = {
        "J":       build_Jz_Jp1_hole(sp_p),
        "L_nu":    zeros_p,
        "S_nu":    zeros_p,
        "L_pi":    build_vector_op_spherical_components(sp_p, L_pi, pi_names),
        "S_pi":    build_vector_op_spherical_components(sp_p, S_pi, pi_names),
        "mu_free": build_vector_op_spherical_components(sp_p, mu_pi_free, pi_names),
        "mu_08":   build_vector_op_spherical_components(sp_p, mu_pi_08, pi_names),
        "s_n":     zeros_p,
        "A0":      build_vector_op_spherical_components(sp_p, mat_pi[0], pi_names),
        "A1":      build_vector_op_spherical_components(sp_p, mat_pi[1], pi_names),
        "A2":      build_vector_op_spherical_components(sp_p, mat_pi[2], pi_names),
    }

    sph_cache = {}
    def get_sph(force, pair):
        ckey = (force, pair)
        if ckey not in sph_cache:
            sph_cache[ckey] = spherical_skyrme_hfbcs(
                force, Z=80, N_nuc=119, R_box=18.0, dr=0.12,
                pairing=pair, V0_pair=-350.0, l_max=7, verbose=False
            )
        return sph_cache[ckey]

    def build_state_pair(force, beta2, pair, mode):
        res = get_sph(force, pair)
        gp_use = max(float(res["gap_p"]), 0.45) if pair else 0.0
        p_def = deformed_skyrme_proton_2hole(res, beta2, pi_sols, pairing=pair, gap_p=gp_use)
        if mode == "ho_nilsson_2nd":
            sky_n = build_skyrme_bcs_state_in_hole_basis(NU_ORBS_JPCS, "bcs", nilsson_beta=beta2, blk_idx=1)
            blk_info = {"2p1/2": 0.0, "mode": mode}
        else:
            sd_n = deformed_skyrme_sp(res, beta2, pairing=pair, gap_n=0.65)
            if abs(beta2) < 1e-6:
                cands = [(i, st) for i, st in enumerate(sd_n["sp_def"])
                         if abs(st["m"] - 0.5) < 1e-6 and st["par"] == -1 and st["val_comp"].get("2p1/2", 0.0) > 0.5]
                if mode == "lowest_nonp12":
                    cands = [(i, st) for i, st in enumerate(sd_n["sp_def"])
                             if abs(st["m"] - 0.5) < 1e-6 and st["par"] == -1 and st["val_comp"].get("2p1/2", 0.0) < 0.25 and st["val_norm"] > 0.5]
                cands.sort(key=lambda x: x[1]["eqp"] if pair else abs(x[1]["e"] - sd_n["gs_e"]))
                sd_n = dict(sd_n, blk_idx=cands[0][0], blk_st=cands[0][1])
            elif mode == "p12rich":
                cands = [(i, st) for i, st in enumerate(sd_n["sp_def"])
                         if abs(st["m"] - 0.5) < 1e-6 and st["par"] == -1 and st["val_comp"].get("2p1/2", 0.0) > 0.25]
                cands.sort(key=lambda x: x[1]["eqp"])
                sd_n = dict(sd_n, blk_idx=cands[0][0], blk_st=cands[0][1])
            elif mode == "lowest_nonp12":
                cands = [(i, st) for i, st in enumerate(sd_n["sp_def"])
                         if abs(st["m"] - 0.5) < 1e-6 and st["par"] == -1 and st["val_comp"].get("2p1/2", 0.0) < 0.25 and st["val_norm"] > 0.5]
                cands.sort(key=lambda x: x[1]["eqp"])
                sd_n = dict(sd_n, blk_idx=cands[0][0], blk_st=cands[0][1])
            sky_n = embed_deformed_skyrme_into_hole_basis(sd_n, orbs_nu=NU_ORBS_JPCS)
            blk_info = {k: round(float(v), 4) for k, v in sd_n["blk_st"]["val_comp"].items() if v > 0.01}
        return sky_n, p_def, blk_info

    # PART 1: All 7 Ban configurations
    ban_specs = [
        ("SkM*_HFB",            "SkM*",  0.00, True,  "lowest"),
        ("SLy4_HF",             "SLy4", -0.13, False, "lowest"),
        ("SIII_HF",             "SIII", -0.11, False, "lowest"),
        ("SV_HF",               "SV",   -0.11, False, "lowest"),
        ("SLy4_HFB",            "SLy4", -0.10, True,  "lowest"),
        ("SLy4_HFB_p12rich",    "SLy4", -0.10, True,  "p12rich"),
        ("HO_Nilsson_SLy4_2nd", "SLy4", -0.10, True,  "ho_nilsson_2nd"),
    ]

    out = {"configs": {}, "sly4_beta2_scan": {"p12rich_branch": [], "nonp12_branch": []}}
    max_ls_sum_err = 0.0

    print("\n--- PART 1: ALL 7 BAN CONFIGURATIONS (100% NORM UNTRUNCATED AMP) ---")
    print(f"  {'Config':<20} {'P(1/2)':>7} {'mu_08':>7} {'mu_fr':>7} {'sig_n':>7} {'sig_p':>7} {'s_n':>7} {'b_AMP':>7} {'A0':>7} {'A1':>7} {'A2':>7}  {'LS_err':>8}")
    for cname, force, beta2, pair, mode in ban_specs:
        sky_n, p_def, blk_info = build_state_pair(force, beta2, pair, mode)
        r = eval_exact_amp_1b_observables(sky_n, p_def, sp_p, ops_nu, ops_pi, n_beta=32, n_phi=24)
        obs = r["obs"]
        ls_sum = obs["L_nu"]["amp_total"] + obs["S_nu"]["amp_total"] + obs["L_pi"]["amp_total"] + obs["S_pi"]["amp_total"]
        ls_err = abs(ls_sum - 0.5)
        jz_err = abs(obs["J"]["amp_total"] - 0.5)
        max_ls_sum_err = max(max_ls_sum_err, ls_err, jz_err)
        assert ls_err < 1e-13 and jz_err < 1e-13

        sig_n = 2.0 * obs["S_nu"]["amp_total"]
        sig_p = 2.0 * obs["S_pi"]["amp_total"]
        s_n = obs["s_n"]["amp_total"]
        b_amp = CONV_SN_TO_B * s_n
        rec = dict(
            beta2_in=beta2, P_joint_12=r["P_joint_12"], blk_comp=blk_info,
            ls_sum_err=ls_err,
            L_nu=obs["L_nu"]["amp_total"], S_nu=obs["S_nu"]["amp_total"],
            L_pi=obs["L_pi"]["amp_total"], S_pi=obs["S_pi"]["amp_total"],
            sig_n=sig_n, sig_p=sig_p,
            mu_free=obs["mu_free"]["amp_total"], mu_08=obs["mu_08"]["amp_total"],
            mu_08_nu=obs["mu_08"]["amp_nu"], mu_08_pi=obs["mu_08"]["amp_pi"],
            s_n_intr=obs["s_n"]["intrinsic"], s_n_amp=s_n,
            s_n_mu0=obs["s_n"]["amp_mu0"], s_n_mup1=obs["s_n"]["amp_mup1"],
            b_amp=b_amp,
            A_1b_amp=[obs["A0"]["amp_total"], obs["A1"]["amp_total"], obs["A2"]["amp_total"]],
        )
        out["configs"][cname] = rec
        print(f"  {cname:<20} {r['P_joint_12']:7.4f} {rec['mu_08']:+7.3f} {rec['mu_free']:+7.3f} "
              f"{sig_n:+7.3f} {sig_p:+7.3f} {s_n:+7.3f} {b_amp:+7.3f} "
              f"{rec['A_1b_amp'][0]:+7.2f} {rec['A_1b_amp'][1]:+7.2f} {rec['A_1b_amp'][2]:+7.2f}  {ls_err:8.1e}")

    # PART 2: Continuous oblate deformation scan for SLy4_HFB along BOTH Omega^pi=1/2^- branches
    # (Note: at exact spherical beta2=0, the non-2p1/2 j>=3/2 branch has P(J=1/2)=0 identically,
    # so we scan it from beta2 = -0.02 to -0.13.)
    print("\n--- PART 2: SLy4_HFB CONTINUOUS OBLATE DEFORMATION SCAN (beta2 = 0.00 -> -0.13) ---")
    for b_key, mode, beta_list in [
        ("p12rich_branch", "p12rich",       (0.00, -0.04, -0.08, -0.10, -0.13)),
        ("nonp12_branch",  "lowest_nonp12", (-0.02, -0.04, -0.08, -0.10, -0.13)),
    ]:
        print(f"  [{b_key}]")
        for beta2 in beta_list:
            sky_n, p_def, blk_info = build_state_pair("SLy4", beta2, True, mode)
            r = eval_exact_amp_1b_observables(sky_n, p_def, sp_p, ops_nu, ops_pi, n_beta=32, n_phi=24)
            obs = r["obs"]
            ls_sum = obs["L_nu"]["amp_total"] + obs["S_nu"]["amp_total"] + obs["L_pi"]["amp_total"] + obs["S_pi"]["amp_total"]
            ls_err = abs(ls_sum - 0.5)
            max_ls_sum_err = max(max_ls_sum_err, ls_err)
            assert ls_err < 1e-13
            s_n = obs["s_n"]["amp_total"]
            rec = dict(
                beta2=beta2, P_joint_12=r["P_joint_12"], blk_comp=blk_info,
                mu_08=obs["mu_08"]["amp_total"], mu_free=obs["mu_free"]["amp_total"],
                sig_n=2.0 * obs["S_nu"]["amp_total"], sig_p=2.0 * obs["S_pi"]["amp_total"],
                s_n_amp=s_n, b_amp=CONV_SN_TO_B * s_n,
                A_1b_amp=[obs["A0"]["amp_total"], obs["A1"]["amp_total"], obs["A2"]["amp_total"]],
            )
            out["sly4_beta2_scan"][b_key].append(rec)
            print(f"    beta2={beta2:+.2f}: P(1/2)={r['P_joint_12']:.4f}, p12={blk_info.get('2p1/2',0):.3f}, "
                  f"mu_08={rec['mu_08']:+.3f}, sig_n={rec['sig_n']:+.3f}, s_n={s_n:+.3f} (b={rec['b_amp']:+.3f}), "
                  f"A=({rec['A_1b_amp'][0]:+.2f},{rec['A_1b_amp'][1]:+.2f},{rec['A_1b_amp'][2]:+.2f})")

    out["max_ls_sum_err"] = float(max_ls_sum_err)
    out["runtime_sec"] = time.time() - t0
    print(f"\nMax |<L_z+S_z>_AMP - 0.5| = {max_ls_sum_err:.2e} | Runtime: {time.time()-t0:.1f}s")
    with open(os.path.join(SCRIPT_DIR, "exact_amp_observables_and_scan.json"), "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
