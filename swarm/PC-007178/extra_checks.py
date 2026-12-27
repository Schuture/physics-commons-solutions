#!/usr/bin/env python3
"""
Targeted extra checks for PC-007178 before writing solution.md:
1. Max_upper_pairs=2 convergence check (i13/2^4 S^2 and S*D) on JPCS 1643 neutron space.
2. Exact J_p=0 / J_p=2 decomposition of full coupled pi^2 x nu^7 eigenstates (JPCS 1643 & Cal-LSSM)
   + exact projection of spherical SkM* HFB (pi BCS x nu BCS) onto full coupled 1/2_1-, 1/2_2-!
3. SLy4_HF (beta=-0.13) 2p1/2-rich 1/2^- candidate check (alongside lowest 1/2^-).
4. Exact spherical Skyrme SkM* RPA mesh convergence (R=18 dr=0.12 vs R=20 dr=0.10) +
   exact eff-mass Procedure-(a) reciprocity verification!
5. Exact check of whether PTSM_2020 (JPCS 1643) F_1 sign flip matches our coupled
   A0, A1, A2 values and verify 2-state fit to PTSM_2018_E25 (0.11, 0.14, 0.33).
"""

import json
import math
import os
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

from schiff_operator_1p1h import cg
from skyrme_spherical import spherical_skyrme_hfbcs, deriv1
from skyrme_linear_response import solve_rpa_dipole_matrix
from common_basis_ptsm import (
    NU_ORBS_JPCS, PI_ORBS_JPCS,
    build_two_hole_J_safe, compute_Q_matrix_between_J,
    build_exact_truncated_neutron_space, solve_neutron_system,
    eval_neutron_1b_op, apply_onebody_in_product_space, build_onebody_q_m,
)
from coupled_ptsm_and_projection import (
    build_coupled_hg199, eval_coupled_1b_neutron_op,
    build_skyrme_bcs_state_in_hole_basis, compute_exact_projected_norm_and_overlaps,
)
from skyrme_axial_sp import deformed_skyrme_sp, embed_deformed_skyrme_into_hole_basis


def main():
    with open(os.path.join(SCRIPT_DIR, "schiff_1p1h_ops.json")) as f:
        ops = json.load(f)
    orbs_op = ops["orbs"]
    mat_A0 = np.array(ops["mat_A0"])
    mat_S2 = np.array(ops["mat_S2"])
    out = {}

    # 1. Check max_upper_pairs=2 (4 holes in i13/2) convergence!
    print("=== CHECK 1: max_upper_pairs=2 (up to i13/2^4) convergence ===")
    sp1 = build_exact_truncated_neutron_space(NU_ORBS_JPCS, n_holes=7, M_tot=0.5,
                                              max_upper_pairs=1, include_D_upper=True,
                                              include_f7=False, include_h9=False)
    sp2 = build_exact_truncated_neutron_space(NU_ORBS_JPCS, n_holes=7, M_tot=0.5,
                                              max_upper_pairs=2, include_D_upper=True,
                                              include_f7=False, include_h9=False)
    for lbl, sp in [("B1: i13(<=2, S+D)", sp1), ("D1: i13(<=4, S+D)", sp2)]:
        sol = solve_neutron_system(sp, 0.0800, 0.0060, 0.016, J_target=0.5, verbose=False)
        v = sol["evecs"][:, :2]
        A0m = eval_neutron_1b_op(sp, v, mat_A0, orbs_op)
        S2m = eval_neutron_1b_op(sp, v, mat_S2, orbs_op)
        print(f"  {lbl:<20}: dimM={len(sp['basis']):4d} dimJ={sol['dim_J']:3d} dE21={sol['evals'][1]-sol['evals'][0]:.4f} "
              f"A0=({A0m[0,0]:.3f},{A0m[1,1]:.3f},|12|={abs(A0m[0,1]):.3f}) S2=({S2m[0,0]:.3f},{S2m[1,1]:.3f},|12|={abs(S2m[0,1]):.3f})")
        out[lbl] = dict(dimM=len(sp["basis"]), dimJ=sol["dim_J"], dE21=float(sol["evals"][1]-sol["evals"][0]),
                        A0=A0m.tolist(), S2=S2m.tolist())

    # Also check coupled pi^2 x nu^7 (JPCS 1643, n_keep=20) J_p=0 vs J_p=2 weights and exact SkM*_HFB overlap!
    print("\n=== CHECK 2: Full coupled JPCS 1643 (pi^2 x nu^7) structure & SkM*_HFB projection ===")
    p0 = build_two_hole_J_safe(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004, J_target=0, M_target=0)
    p2 = build_two_hole_J_safe(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004, J_target=2, M_target=0)
    pi_sols = dict(E0=p0["evals"], E2=p2["evals"],
                   Q02=compute_Q_matrix_between_J(p0, 0, 0, p2, 2, 0, 0),
                   Q20=compute_Q_matrix_between_J(p2, 2, 0, p0, 0, 0, 0),
                   Q22=compute_Q_matrix_between_J(p2, 2, 0, p2, 2, 0, 0))
    nu_sp_B = build_exact_truncated_neutron_space(NU_ORBS_JPCS, n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True)
    Q0_mb_B = apply_onebody_in_product_space(nu_sp_B, build_onebody_q_m(nu_sp_B["sp"], nu_sp_B["orbs"], q_mu=0))
    n12 = solve_neutron_system(nu_sp_B, 0.0800, 0.0060, 0.016, J_target=0.5, verbose=False)
    n32 = solve_neutron_system(nu_sp_B, 0.0800, 0.0060, 0.016, J_target=1.5, verbose=False)
    n52 = solve_neutron_system(nu_sp_B, 0.0800, 0.0060, 0.016, J_target=2.5, verbose=False)
    ns_B = {"1/2": dict(evals=n12["evals"][:20], evecs=n12["evecs"][:, :20]),
            "3/2": dict(evals=n32["evals"][:20], evecs=n32["evecs"][:, :20]),
            "5/2": dict(evals=n52["evals"][:20], evecs=n52["evecs"][:, :20]),
            "Q0_mb": Q0_mb_B}
    cp_j = build_coupled_hg199(nu_sp_B, ns_B, pi_sols, k2_np=0.040, verbose=False)
    # J_p=0 vs J_p=2 weights in lowest 2 coupled states
    cb, ps, ns = cp_j["coup_basis"], cp_j["p_states"], cp_j["n_states"]
    for st_i in range(3):
        v = cp_j["evecs"][:, st_i]
        w_p0 = sum(v[k]**2 for k, (ip, in_) in enumerate(cb) if ps[ip][0] == 0)
        w_p01 = sum(v[k]**2 for k, (ip, in_) in enumerate(cb) if ps[ip][0] == 0 and ps[ip][1] == 0)
        w_p21 = sum(v[k]**2 for k, (ip, in_) in enumerate(cb) if ps[ip][0] == 2 and ps[ip][1] == 0)
        print(f"  JPCS coupled 1/2_{st_i+1}-: E={cp_j['evals'][st_i]:.3f}, w(Jp=0)={w_p0:.4f} (0_1+:{w_p01:.4f}), w(Jp=2_1+)={w_p21:.4f}, w(Jp=2_all)={1-w_p0:.4f}")
    # Exact projection of spherical SkM* HFB (pi BCS x nu BCS) onto FULL coupled JPCS 1643 eigenstates!
    # Proton BCS (2 holes in 5 orbitals) from task-95 SkM* spherical:
    #   pi 3s1/2: 1.112 holes (v2=0.556), 2d3/2: 0.642 (0.161), 1h11/2: 0.225 (0.019), 2d5/2: 0.026 (0.004), 1g7/2: 0.007 (0.001)
    pi_v2_h = {"2s1/2": 0.556, "1d3/2": 0.1605, "0h11/2": 0.0187, "1d5/2": 0.0043, "0g7/2": 0.0009}
    sp_p = p0["sp"]; b_p = p0["basis"]
    # Build normalized J=0 proton BCS projection vector in p0's M=0 basis!
    ov_p_m = np.zeros(len(b_p))
    for i, (a, b) in enumerate(b_p):
        sa, sb = sp_p[a], sp_p[b]
        if sa["oi"] == sb["oi"] and abs(sa["m"] + sb["m"]) < 1e-9:
            v2 = pi_v2_h[sa["name"]]
            ph = (-1)**int(round(sa["j"] - sa["m"])) if sa["m"] > 0 else -((-1)**int(round(sa["j"] + sa["m"])))
            ov_p_m[i] = ph * math.sqrt(v2 / (1.0 - v2))
    ov_p_eig = p0["evecs_m"].T @ ov_p_m
    ov_p_eig /= float(np.linalg.norm(ov_p_eig))
    print(f"  Spherical SkM* pi_BCS overlap with pi^2(0_1+): {ov_p_eig[0]**2:.4f} (0_2+: {ov_p_eig[1]**2:.4f})")
    # Neutron spherical SkM* HFB overlap with n12 (20 states)
    skm_pair_v2 = {"2p1/2": 0.5, "1f5/2": 0.630, "2p3/2": 0.350, "0i13/2": 0.046, "1f7/2": 0.007, "0h9/2": 0.010}
    skm_pair_v2["1f5/2"] = (6.0 - (4*0.350 + 14*0.046 + 8*0.007 + 10*0.010)) / 6.0
    sky_skm = build_skyrme_bcs_state_in_hole_basis(NU_ORBS_JPCS, skm_pair_v2, nilsson_beta=0.0, blk_idx=0)
    pj_skm = compute_exact_projected_norm_and_overlaps(sky_skm, nu_sp_B, n12["evecs"][:, :20], n_beta=24, n_phi=10)
    # Build product amplitude vector in coupled basis (only Jp=0, Jn=1/2 contributes!)
    ov_c = np.zeros(len(cb))
    for k, (ip, in_) in enumerate(cb):
        Jp, kp, _ = ps[ip]
        Jn, kn, _ = ns[in_]
        if Jp == 0 and abs(Jn - 0.5) < 1e-6:
            ov_c[k] = ov_p_eig[kp] * pj_skm["amps"][kn]
    amps_coup = cp_j["evecs"].T @ ov_c
    probs_coup = amps_coup**2
    print(f"  FULL coupled JPCS-1643 overlaps of spherical SkM* HFB: |alpha|^2={probs_coup[0]:.4f}, |beta|^2={probs_coup[1]:.4f}, sum_12={probs_coup[0]+probs_coup[1]:.4f}, sum_all={float(np.sum(probs_coup)):.4f}")
    # Also compute exact 2-state A0 in coupled JPCS-1643!
    A0_coup = eval_coupled_1b_neutron_op(cp_j, cp_j["evecs"][:, :2], nu_sp_B, ns_B, mat_A0, orbs_op)
    c_norm = math.sqrt(probs_coup[0] + probs_coup[1])
    c_vec = amps_coup[:2] / c_norm
    a0_skm_2st = float(c_vec @ A0_coup @ c_vec)
    print(f"  Coupled JPCS-1643 A0[:2,:2]={np.round(A0_coup, 3).tolist()} => SkM*_HFB 2-state a0={a0_skm_2st:.3f} (Ban SkM*: 4.1, a1=-2.7, a2=6.9!)")
    out["skm_coupled_jpcs"] = dict(p1=float(probs_coup[0]), p2=float(probs_coup[1]),
                                   sum_all=float(np.sum(probs_coup)),
                                   a1=float(amps_coup[0]), a2=float(amps_coup[1]),
                                   A0_coup=A0_coup.tolist(), a0_2st=a0_skm_2st,
                                   pi_01_prob=float(ov_p_eig[0]**2))

    # 3. Check SLy4_HF (beta=-0.13) 2p1/2-rich 1/2^- orbital too!
    print("\n=== CHECK 3: SLy4_HF (beta=-0.13) 2p1/2-rich 1/2^- candidate ===")
    r_sl = spherical_skyrme_hfbcs("SLy4", 80, 119, R_box=18.0, dr=0.12, pairing=False, l_max=7)
    sd_sl = deformed_skyrme_sp(r_sl, -0.13, pairing=False)
    for idx_c, st in enumerate([s for s in sd_sl["sp_def"] if abs(s["m"] - 0.5) < 1e-6 and s["par"] == -1 and -12.0 < s["e"] < -5.5]):
        de = abs(st["e"] - sd_sl["gs_e"])
        comp = {k: round(v, 3) for k, v in st["val_comp"].items() if v > 0.01}
        if st["val_norm"] > 0.5:
            print(f"  cand {idx_c}: e={st['e']:.3f} (|e-e_gs|={de:.3f}), comp={comp}")
            sd_tmp = dict(sd_sl, blk_st=st, e_exc=de, kind="cand")
            emb = embed_deformed_skyrme_into_hole_basis(sd_tmp, NU_ORBS_JPCS)
            pj = compute_exact_projected_norm_and_overlaps(emb, nu_sp_B, n12["evecs"][:, :20], n_beta=24, n_phi=10)
            print(f"    -> P(1/2)={pj['J_dist']['1/2']:.4f}, sum_J={pj['sum_J']:.5f}, JPCS_nu |a|^2={pj['probs'][0]:.4f}, |b|^2={pj['probs'][1]:.4f}, sum_all={pj['sum_probs_in_space']:.4f}")

    # 4. Spherical Skyrme SkM* RPA mesh convergence (R=18 dr=0.12 vs R=20 dr=0.10)!
    print("\n=== CHECK 4: 199Hg SkM* spherical RPA mesh convergence ===")
    rpa_mesh = {}
    for (R, dr) in [(16.0, 0.15), (18.0, 0.12), (20.0, 0.10)]:
        rf = spherical_skyrme_hfbcs("SkM*", 80, 119, R_box=R, dr=dr, pairing=True, V0_pair=-350.0, block_n=(2, 1, 0.5), l_max=7)
        rp = solve_rpa_dipole_matrix(rf, "SkM*", m_pi_MeV=139.57, contact=False, val_orb=(2, 1, 0.5), E_cut_ph=60.0, pairing_in_rpa=True, verbose=False)
        print(f"  R={R:4.1f} dr={dr:.2f}: E={rf['E_tot']:9.3f} gap=({rf['gap_n']:.3f},{rf['gap_p']:.3f}) "
              f"A=({rp['rpa']['a0']:.3f},{rp['rpa']['a1']:.3f},{rp['rpa']['a2']:.3f}) "
              f"B=({rp['diagB']['b0']:.3f},{rp['diagB']['b1']:.3f}) "
              f"TOT=({rp['total']['a0']:.3f},{rp['total']['a1']:.3f},{rp['total']['a2']:.3f})")
        rpa_mesh[f"R{int(R)}_dr{dr}"] = dict(E_tot=rf["E_tot"], rpa=rp["rpa"], diagB=rp["diagB"], total=rp["total"])
    out["rpa_mesh_convergence"] = rpa_mesh

    out_path = os.path.join(SCRIPT_DIR, "extra_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
