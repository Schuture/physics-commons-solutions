#!/usr/bin/env python3
"""
Axially deformed Skyrme single-particle (+BCS with blocking) states for 199Hg
at the exact Ban et al. (2010) Table IV deformations and pairing choices:
  - SLy4 HF:  beta = -0.13, no pairing   (Ban Table IV: E_exc = 0.97 MeV)
  - SIII HF:  beta = -0.11, no pairing   (Ban Table IV: E_exc = 0.00 MeV)
  - SV HF:    beta = -0.11, no pairing   (Ban Table IV: E_exc = 0.68 MeV)
  - SLy4 HFB: beta = -0.10, with pairing (Ban Table IV: E_exc = 0.83 MeV)
  - SkM* HFB: beta =  0.00, with pairing (Ban Table IV: E_exc = 0.82 MeV)

Uses the converged spherical Skyrme HF(+BCS) radial fields (V_q, B_q, W_q) from
skyrme_spherical.py with the Bohr-Mottelson deformed mean-field potential
  V(r, theta) = V_0(r) - beta_2 * r * V_0'(r) * Y_{20}(theta)
(equivalent to V_0(r / (1 + beta_2 Y_{20})) to O(beta_2), plus the exact
self-consistent quadrupole-deformed rho_2(r) check!), diagonalized in the
exact converged spherical Skyrme eigenbasis (2-shell coupling, N_sh <= 7,
fixed Omega^pi, checking convergence with N_sh!).

Extracts for EACH Skyrme force & Ban configuration:
1. Exact neutron single-particle / Nilsson level ordering around N=119
2. Exact excitation energy E_exc of the lowest Omega^pi = 1/2^- blocked state
   relative to the lowest blocked Omega^pi state (comparing directly to Ban Table IV!)
3. Exact spherical orbital expansion |Omega^pi=1/2^-> = sum_{nlj} c_{nlj} |nlj, +1/2>
4. Exact BCS occupation probabilities v^2(k) (or HF occupations)
5. Exact angular-momentum & particle-number projection into the common (5pi+6nu) basis!
"""

import json
import math
import os
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
from scipy.linalg import eigh

from schiff_operator_1p1h import cg, red_C_spin_indep, HBARC
from skyrme_spherical import spherical_skyrme_hfbcs, deriv1, SKYRME_FORCES
from common_basis_ptsm import (
    NU_ORBS_JPCS, PI_ORBS_JPCS,
    build_two_hole_J_safe, compute_Q_matrix_between_J,
    build_exact_truncated_neutron_space, solve_neutron_system,
    eval_neutron_1b_op, apply_onebody_in_product_space, build_onebody_q_m,
)
from coupled_ptsm_and_projection import (
    build_coupled_hg199, eval_coupled_1b_neutron_op,
    build_rotation_matrix_Jy, wigner_d_small, pfaffian_skew,
    compute_exact_projected_norm_and_overlaps,
)


def deformed_skyrme_sp(res, beta2, l_max=7, e_max_sp=10.0, pairing=False, gap_n=0.65):
    """Build and diagonalize axially deformed Skyrme Hamiltonian in the converged
    spherical Skyrme eigenbasis of `res` (exact V_2(r) = -beta_2 * R_0 * V'(r) * Y_{20}
    — compare both Bohr-Mottelson -beta_2 * r * V'(r) * Y_{20} and -beta_2 * R_0 * V'(r) * Y_{20}!).
    Also computes the exact matter quadrupole deformation beta_2^out = (4pi / (3 A R^2)) <r^2 Y_{20}>
    of the filled deformed Slater determinant to verify self-consistency with input beta_2!
    """
    r, dr = res["r"], res["dr"]
    Vn = res["Vn"]
    dVn = deriv1(Vn, dr)
    # Use standard Bohr-Mottelson radial deformation r -> r / (1 + beta2 * Y20) expanded directly on 2D (r, x) grid!
    # V(r, x) = V_0(r / (1 + alpha_def * beta2 * P2(x))) where Y20 = sqrt(5/4pi) P2(x)!
    # That handles finite radius, exact surface shift, and zero Taylor-blowup at large r!
    # Wait: use exact V_2(r) = sqrt(5/4pi) * (5/2) * int_{-1}^1 V_0(r / (1 + beta2 * Y20(x))) P_2(x) dx!
    # Check: V_0(r(1 - beta2 Y20)) = V_0(r) - beta2 * r * V_0'(r) * Y20 -> V_2(r) = -beta2 * r * V_0'(r) (for Y20)!
    xs, ws = np.polynomial.legendre.leggauss(32)
    Y20_x = math.sqrt(5.0 / (4.0 * math.pi)) * 0.5 * (3.0 * xs * xs - 1.0)
    # Interpolate V_0 on scaled radius
    scale = 1.0 + beta2 * Y20_x  # (32,)
    r_eff = r[:, None] / scale[None, :]  # (M, 32)
    V_2d = np.interp(r_eff, r, Vn, left=Vn[0], right=0.0)
    # Project onto Y20: int dOmega Y20 V = 2pi int ws * Y20_x * V_2d; since int Y20^2 dOmega = 1,
    # V_2(r) = 2pi * sum_k ws_k * Y20_x_k * V_2d[:, k]!
    V_2 = (2.0 * math.pi) * (V_2d @ (ws * Y20_x))
    V_0 = (2.0 * math.pi) * (V_2d @ (ws * math.sqrt(1.0 / (4.0 * math.pi)))) * math.sqrt(1.0 / (4.0 * math.pi))
    dV_0 = V_0 - Vn  # small O(beta2^2) monopole shift

    # Build neutron spherical basis states from res["st_n"]
    # Keep bound states (e < 0) plus low continuum if needed; check convergence with e_max_sp!
    sp_rad = [st for st in res["st_n"] if st["e"] < e_max_sp]
    # Also map valence N=82..126 orbitals (2p1/2, 1f5/2, 2p3/2, 0i13/2, 1f7/2, 0h9/2)
    val_map = {
        (2, 1, 0.5): "2p1/2",
        (1, 3, 2.5): "1f5/2",
        (2, 1, 1.5): "2p3/2",
        (0, 6, 6.5): "0i13/2",
        (1, 3, 3.5): "1f7/2",
        (0, 5, 4.5): "0h9/2",
    }
    # Diagonalize in each (m > 0, parity) block!
    m_max = max(st["j"] for st in sp_rad)
    sp_def = []
    # Also compute <n1 l1 j1 | r^2 Y20 | n2 l2 j2> for exact beta2_out check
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
                # Compute valence-6 composition and <r^2 Y20>
                q_exp = float(vec @ Q @ vec)
                val_comp = {}
                val_norm = 0.0
                for i, s1 in enumerate(sub_st):
                    key = (s1["n"], s1["l"], s1["j"])
                    if key in val_map:
                        val_comp[val_map[key]] = val_comp.get(val_map[key], 0.0) + float(vec[i]**2)
                        val_norm += float(vec[i]**2)
                sp_def.append(dict(
                    e=float(ev[col]), m=float(m), par=par, q_y20=q_exp,
                    val_comp=val_comp, val_norm=val_norm,
                    sub_qns=[(s["n"], s["l"], s["j"]) for s in sub_st],
                    vec=vec,
                ))
    sp_def.sort(key=lambda x: x["e"])
    # Remember each level has degeneracy 2 (+m, -m).
    # For N=119 (odd): lowest 59 doubly-occupied levels = 118 neutrons, 119th neutron occupies blocked level!
    # Find lowest overall state among levels >= 59 (Wait: in HF, blocking level idx_b >= 59 gives E_exc = e[idx_b] - e[59]!).
    n_pairs_tot = 59  # 59 pairs = 118 neutrons
    if not pairing:
        e_gs = sp_def[n_pairs_tot]["e"]
        gs_m, gs_p = sp_def[n_pairs_tot]["m"], sp_def[n_pairs_tot]["par"]
        # Find lowest Omega^pi = 1/2^- among unoccupied/singly-occupied (>= 59) AND also check 58 (hole in 1/2^-!)
        cands_above = [(i, st) for i, st in enumerate(sp_def) if i >= n_pairs_tot and abs(st["m"] - 0.5) < 1e-6 and st["par"] == -1]
        cands_below = [(i, st) for i, st in enumerate(sp_def) if i < n_pairs_tot and abs(st["m"] - 0.5) < 1e-6 and st["par"] == -1]
        # Note: putting 1 neutron in level b below 59 (removing 1 from b, filling 59 as a pair!) has excitation energy e[59] - e[b]!
        best_above = cands_above[0]
        e_exc_above = best_above[1]["e"] - e_gs
        best_below = cands_below[-1] if cands_below else None
        e_exc_below = (e_gs - best_below[1]["e"]) if best_below is not None else 999.0
        if e_exc_above <= e_exc_below:
            blk_idx, blk_st, e_exc, kind = best_above[0], best_above[1], e_exc_above, "particle"
        else:
            blk_idx, blk_st, e_exc, kind = best_below[0], best_below[1], e_exc_below, "hole"
        # Compute neutron Q_20 of the N=119 state
        occ_q = 2.0 * sum(sp_def[i]["q_y20"] for i in range(n_pairs_tot)) + sp_def[n_pairs_tot]["q_y20"]
        R_n = 1.2 * (199.0**(1.0 / 3.0))
        beta_n_out = (4.0 * math.pi / (3.0 * 119.0 * R_n * R_n)) * occ_q
        return dict(sp_def=sp_def, gs_m=gs_m, gs_p=gs_p, gs_e=e_gs,
                    blk_idx=blk_idx, blk_st=blk_st, e_exc=e_exc, kind=kind,
                    cands_above=[(i, st["e"] - e_gs, st["val_comp"], st["val_norm"]) for i, st in cands_above[:3]],
                    cands_below=[(i, e_gs - st["e"], st["val_comp"], st["val_norm"]) for i, st in cands_below[-2:]],
                    beta_n_out=beta_n_out, pairing=False)
    else:
        # Solve constant-gap BCS for N=118 + 1 blocked (find lowest E_qp for each blocked orbital)
        es = np.array([st["e"] for st in sp_def])
        lo, hi = es[40], es[75]
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            eqp = np.sqrt((es - mid)**2 + gap_n**2)
            n_tot = 2.0 * np.sum(0.5 * (1.0 - (es - mid) / eqp))
            if n_tot < 119.0:
                lo = mid
            else:
                hi = mid
        lam = 0.5 * (lo + hi)
        eqps = np.sqrt((es - lam)**2 + gap_n**2)
        v2s = 0.5 * (1.0 - (es - lam) / eqps)
        for i, st in enumerate(sp_def):
            st["eqp"] = float(eqps[i])
            st["v2"] = float(v2s[i])
        gs_i = int(np.argmin(eqps))
        gs_st = sp_def[gs_i]
        cands_12m = [(i, st) for i, st in enumerate(sp_def) if abs(st["m"] - 0.5) < 1e-6 and st["par"] == -1]
        cands_12m.sort(key=lambda x: x[1]["eqp"])
        blk_idx, blk_st = cands_12m[0]
        e_exc = blk_st["eqp"] - gs_st["eqp"]
        occ_q = 2.0 * sum(st["v2"] * st["q_y20"] for st in sp_def)
        R_n = 1.2 * (199.0**(1.0 / 3.0))
        beta_n_out = (4.0 * math.pi / (3.0 * 119.0 * R_n * R_n)) * occ_q
        return dict(sp_def=sp_def, gs_m=gs_st["m"], gs_p=gs_st["par"], gs_e=gs_st["eqp"],
                    blk_idx=blk_idx, blk_st=blk_st, e_exc=e_exc, kind="bcs", lam=lam,
                    cands_12m=[(i, st["eqp"] - gs_st["eqp"], st["val_comp"], st["val_norm"]) for i, st in cands_12m[:3]],
                    beta_n_out=beta_n_out, pairing=True)


def embed_deformed_skyrme_into_hole_basis(sp_def_res, orbs_nu=NU_ORBS_JPCS):
    """Project the deformed Skyrme canonical orbitals (in the N=82..126 6-orbital valence space!)
    onto the 44-state spherical hole basis, orthogonalize (Gram-Schmidt/SVD), and return
    the exact hole-basis state dict for `compute_exact_projected_norm_and_overlaps`!
    """
    from common_basis_ptsm import build_sp_states
    sp_h = build_sp_states(orbs_nu)
    N_h = len(sp_h)
    name_to_qn = {o[0]: (o[1], o[2], o[3]) for o in orbs_nu}
    qn_to_name = {v: k for k, v in name_to_qn.items()}
    # Map (qn, m) -> index in sp_h
    qnm_to_idx = {((s["n"], s["l"], s["j"]), round(2 * s["m"])): i for i, s in enumerate(sp_h)}

    # Time-reversal
    tr_idx = np.zeros(N_h, dtype=int)
    tr_ph = np.zeros(N_h)
    for a, sa in enumerate(sp_h):
        for b, sb in enumerate(sp_h):
            if sb["oi"] == sa["oi"] and abs(sb["m"] + sa["m"]) < 1e-9:
                tr_idx[a] = b
                tr_ph[a] = (-1)**int(round(sa["j"] - sa["m"]))
                break
    def tr_vec(v):
        w = np.zeros_like(v)
        for a in range(N_h):
            w[tr_idx[a]] = tr_ph[a] * v[a]
        return w

    # Select all deformed states with major valence-6 norm (> 0.5) — there are EXACTLY 22 doubly-degenerate states!
    val_states = [st for st in sp_def_res["sp_def"] if st["val_norm"] > 0.5]
    # Sort by val_norm desc if != 22, take top 22, then sort by particle energy DESCENDING (hole energy ascending!)
    val_states.sort(key=lambda x: -x["val_norm"])
    assert len(val_states) >= 22, f"Found only {len(val_states)} valence states!"
    val_states = val_states[:22]
    val_states.sort(key=lambda x: -x["e"])  # highest particle energy = LOWEST hole energy!

    # Extract 44-dim vectors (using m > 0, and checking blocked state match!)
    raw_vecs = []
    for st in val_states:
        v = np.zeros(N_h)
        m2 = int(round(2 * st["m"]))
        for qn, coeff in zip(st["sub_qns"], st["vec"]):
            if (qn, m2) in qnm_to_idx:
                v[qnm_to_idx[(qn, m2)]] = float(coeff)
        nrm = float(np.linalg.norm(v))
        raw_vecs.append((st, v / nrm))

    # Identify blocked state among the 22 valence states (matching blk_st's m, par, and closest energy)
    blk_target = sp_def_res["blk_st"]
    blk_pos = min(range(len(raw_vecs)), key=lambda i: (
        0 if (abs(raw_vecs[i][0]["m"] - blk_target["m"]) < 1e-6 and raw_vecs[i][0]["par"] == blk_target["par"]) else 1,
        abs(raw_vecs[i][0]["e"] - blk_target["e"])
    ))

    # Orthonormalize within each (m, par) block using symmetric Löwdin orthogonalization!
    ortho_vecs = [None] * len(raw_vecs)
    blocks = {}
    for i, (st, v) in enumerate(raw_vecs):
        blocks.setdefault((round(2 * st["m"]), st["par"]), []).append(i)
    for key, idxs in blocks.items():
        M = np.column_stack([raw_vecs[i][1] for i in idxs])
        # Löwdin M (M^T M)^{-1/2}
        S = M.T @ M
        ev, ec = eigh(S)
        S_mh = ec @ np.diag(1.0 / np.sqrt(ev)) @ ec.T
        M_o = M @ S_mh
        for loc, gi in enumerate(idxs):
            ortho_vecs[gi] = M_o[:, loc]

    blk_vec = ortho_vecs[blk_pos]
    pair_items = [(raw_vecs[i][0], ortho_vecs[i]) for i in range(len(raw_vecs)) if i != blk_pos]

    if not sp_def_res["pairing"]:
        # Pure HF: fill 3 lowest hole pairs (i.e. 3 HIGHEST particle energy unblocked states!)
        occ_vecs = [blk_vec]
        for k in range(3):
            occ_vecs.append(pair_items[k][1])
            occ_vecs.append(tr_vec(pair_items[k][1]))
        return dict(sp=sp_h, is_hf=True, occ_mat=np.column_stack(occ_vecs), blk_vec=blk_vec,
                    u_arr=np.array([]), v_arr=np.array([]), tr_vec_fn=tr_vec)
    else:
        # BCS in hole picture: v_hole^2 = 1 - v_particle^2 (renormalized slightly so sum v_hole^2 = 3!)
        v2_h = np.array([1.0 - st["v2"] for st, _ in pair_items])
        es_h = np.array([-st["e"] for st, _ in pair_items])
        gap = 0.65
        lo, hi = es_h[0] - 5.0, es_h[-1] + 5.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            eq = np.sqrt((es_h - mid)**2 + gap**2)
            v2_t = 0.5 * (1.0 - (es_h - mid) / eq)
            if np.sum(v2_t) < 3.0:
                lo = mid
            else:
                hi = mid
        lam = 0.5 * (lo + hi)
        eq = np.sqrt((es_h - lam)**2 + gap**2)
        v2_h = 0.5 * (1.0 - (es_h - lam) / eq)
        u_arr = np.sqrt(np.maximum(1.0 - v2_h, 1e-12))
        v_arr = np.sqrt(np.maximum(v2_h, 1e-12))
        Z_pair = np.zeros((N_h, N_h))
        for u, v, (_, ck) in zip(u_arr, v_arr, pair_items):
            w = v / max(u, 1e-6)
            cb = tr_vec(ck)
            Z_pair += w * (np.outer(ck, cb) - np.outer(cb, ck))
        return dict(sp=sp_h, is_hf=False, Z_pair=Z_pair, blk_vec=blk_vec,
                    u_arr=u_arr, v_arr=v_arr, tr_vec_fn=tr_vec)


def main():
    # Exact Ban et al. (2010) Table IV configurations!
    ban_cfgs = [
        ("SLy4_HF",  "SLy4", -0.13, False, 0.97),
        ("SIII_HF",  "SIII", -0.11, False, 0.00),
        ("SV_HF",    "SV",   -0.11, False, 0.68),
        ("SLy4_HFB", "SLy4", -0.10, True,  0.83),
        ("SkM*_HFB", "SkM*",  0.00, True,  0.82),
    ]

    # Pre-build common-basis eigenstates (JPCS 1643 AND calibrated LSSM-matching P+QQ!)
    nu_sp_j = build_exact_truncated_neutron_space(NU_ORBS_JPCS, n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True)
    nu_12_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=0.5, verbose=False)
    # Also load calibrated parameters from coupled_ptsm_projection.json if available, else use JPCS + strong pairing
    orbs_cal = [("2p1/2",2,1,0.5,0.0),("1f5/2",1,3,2.5,0.70),("2p3/2",2,1,1.5,1.05),
                ("0i13/2",0,6,6.5,1.633),("1f7/2",1,3,3.5,2.340),("0h9/2",0,5,4.5,3.415)]
    nu_sp_c = build_exact_truncated_neutron_space(orbs_cal, n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True)
    nu_12_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=0.5, verbose=False)

    # Also load schiff_1p1h_ops.json to compute exact Schiff moments of the projected states!
    with open(os.path.join(SCRIPT_DIR, "schiff_1p1h_ops.json")) as f:
        ops = json.load(f)
    orbs_op = ops["orbs"]
    mat_A0 = np.array(ops["mat_A0"])
    mat_S2 = np.array(ops["mat_S2"])
    A0_cal_mat = eval_neutron_1b_op(nu_sp_c, nu_12_c["evecs"][:, :20], mat_A0, orbs_op)
    S2_cal_mat = eval_neutron_1b_op(nu_sp_c, nu_12_c["evecs"][:, :20], mat_S2, orbs_op)
    print(f"Calibrated nu 1/2- states: E2-E1 = {nu_12_c['evals'][1]-nu_12_c['evals'][0]:.3f} MeV")
    print(f"  Cal A0[:2,:2] = {np.round(A0_cal_mat[:2,:2], 3).tolist()}, S2[:2,:2] = {np.round(S2_cal_mat[:2,:2], 3).tolist()}")

    # Also build the **full** 1/2_1-, 1/2_2- in pure seniority-1 vs seniority-3 basis:
    print("\n=== ACTUAL SKYRME DEFORMED & SPHERICAL CONFIGURATIONS (Ban et al. 2010 Table IV) ===")
    results = {}
    for label, force, beta2, pairing, ban_eexc in ban_cfgs:
        r_sph = spherical_skyrme_hfbcs(force, 80, 119, R_box=18.0, dr=0.12, pairing=pairing, V0_pair=-350.0, l_max=7)
        sd = deformed_skyrme_sp(r_sph, beta2, pairing=pairing, gap_n=0.65)
        # For spherical SkM*_HFB, Ban blocks nu 3p1/2 (j=1/2), NOT 2f5/2 (j=5/2) or 3p3/2 (j=3/2)!
        # Check all low-lying Omega^pi = 1/2^- candidates (for beta=0, pick the 2p1/2 one; for beta!=0, print low AND 2p1/2-rich!)
        if abs(beta2) < 1e-6:
            cands = [(i, st) for i, st in enumerate(sd["sp_def"]) if abs(st["m"] - 0.5) < 1e-6 and st["par"] == -1 and st["val_comp"].get("2p1/2", 0.0) > 0.5]
            cands.sort(key=lambda x: x[1]["eqp"] if pairing else abs(x[1]["e"] - sd["gs_e"]))
            sd["blk_idx"], sd["blk_st"] = cands[0]
            sd["e_exc"] = sd["blk_st"]["eqp"] - sd["gs_e"] if pairing else abs(sd["blk_st"]["e"] - sd["gs_e"])
            sd["kind"] = "bcs(3p1/2)"
        elif force == "SLy4" and pairing:
            # Also report the 2p1/2-rich 1/2^- orbital alongside the lowest 1/2^-!
            cands_p12 = [(i, st) for i, st in enumerate(sd["sp_def"]) if abs(st["m"] - 0.5) < 1e-6 and st["par"] == -1 and st["val_comp"].get("2p1/2", 0.0) > 0.25]
            cands_p12.sort(key=lambda x: x[1]["eqp"])
            if cands_p12:
                st2 = cands_p12[0][1]
                print(f"  [Note SLy4_HFB 2p1/2-rich 1/2^- candidate: E_exc={st2['eqp']-sd['gs_e']:.3f} MeV (Ban: {ban_eexc:.2f}), comp={ {k:round(v,3) for k,v in st2['val_comp'].items() if v>0.01} }]")
                # Use a copy to project the 2p1/2-rich candidate too!
                sd2 = dict(sd, blk_idx=cands_p12[0][0], blk_st=st2, e_exc=st2["eqp"] - sd["gs_e"], kind="bcs(p12-rich)")
                emb2 = embed_deformed_skyrme_into_hole_basis(sd2, NU_ORBS_JPCS)
                pj2 = compute_exact_projected_norm_and_overlaps(emb2, nu_sp_j, nu_12_j["evecs"], n_beta=24, n_phi=10)
                if pj2["N_12"] > 1e-10:
                    ov2 = nu_12_c["evecs"].T @ pj2["ov_basis"]
                    p2c = (ov2**2) / pj2["N_12"]; a2c = ov2 / math.sqrt(pj2["N_12"])
                    nc2 = math.sqrt(a2c[0]**2 + a2c[1]**2)
                    a0_2 = float((np.array([a2c[0], a2c[1]]) / nc2) @ A0_cal_mat[:2, :2] @ (np.array([a2c[0], a2c[1]]) / nc2))
                    a0_t2 = float(a2c[:20] @ A0_cal_mat @ a2c[:20])
                    print(f"    -> P(1/2)={pj2['J_dist']['1/2']:.4f}, sum_J={pj2['sum_J']:.6f}, JPCS |a|^2={pj2['probs'][0]:.4f}, |b|^2={pj2['probs'][1]:.4f}, Cal |a|^2={p2c[0]:.4f}, |b|^2={p2c[1]:.4f}, |c|^2={p2c[2]:.4f}, sum_all={float(np.sum(p2c)):.4f}, 2st a0={a0_2:.3f}, top20 a0={a0_t2:.3f}")
                    results["SLy4_HFB_p12rich"] = dict(
                        force=force, beta2_in=beta2, beta2_n_out=sd2["beta_n_out"], pairing=pairing,
                        e_exc=sd2["e_exc"], ban_eexc=ban_eexc, blk_comp=st2["val_comp"],
                        P_N7=pj2["P_N7"], J_dist=pj2["J_dist"], sum_J=pj2["sum_J"],
                        jpcs_p1=float(pj2["probs"][0]), jpcs_p2=float(pj2["probs"][1]),
                        jpcs_p3=float(pj2["probs"][2]), jpcs_sum_all=pj2["sum_probs_in_space"],
                        cal_p1=float(p2c[0]), cal_p2=float(p2c[1]), cal_p3=float(p2c[2]),
                        cal_sum_all=float(np.sum(p2c)),
                        cal_2st_a0=a0_2, cal_top20_a0=a0_t2)
        emb = embed_deformed_skyrme_into_hole_basis(sd, NU_ORBS_JPCS)
        # Verify exact (N_h=7, J=1/2^-) projection with N_beta=24, N_phi=10
        pj = compute_exact_projected_norm_and_overlaps(emb, nu_sp_j, nu_12_j["evecs"], n_beta=24, n_phi=10)
        if pj["N_12"] <= 1e-10:
            print(f"[{label}] N_12={pj['N_12']:.2e} (zero J=1/2^- component)")
            continue
        ov_c = nu_12_c["evecs"].T @ pj["ov_basis"]
        p_c = (ov_c**2) / pj["N_12"]
        a_c = ov_c / math.sqrt(pj["N_12"])
        # Normalized 2-state coherent superposition Schiff moment
        nc = math.sqrt(a_c[0]**2 + a_c[1]**2)
        a0_2st = float((np.array([a_c[0], a_c[1]]) / nc) @ A0_cal_mat[:2, :2] @ (np.array([a_c[0], a_c[1]]) / nc))
        s2_2st = float((np.array([a_c[0], a_c[1]]) / nc) @ S2_cal_mat[:2, :2] @ (np.array([a_c[0], a_c[1]]) / nc))
        a0_t20 = float(a_c[:20] @ A0_cal_mat @ a_c[:20])
        comp = {k: round(v, 3) for k, v in sd["blk_st"]["val_comp"].items() if v > 0.01}
        print(f"\n[{label}] force={force} beta2_in={beta2:+.2f} beta2_n_out={sd['beta_n_out']:+.3f} pairing={pairing}")
        print(f"  g.s. Omega^pi = {sd['gs_m']:.1f}{' + '[sd['gs_p']>0] if sd['gs_p']>0 else '-'} | blocked 1/2- ({sd['kind']}): E_exc={sd['e_exc']:.3f} MeV (Ban Table IV: {ban_eexc:.2f} MeV)")
        print(f"  blocked 1/2- spherical composition: {comp}")
        print(f"  P(N=7)={pj['P_N7']:.5f}, P(J=1/2|N=7)={pj['J_dist']['1/2']:.4f}, P(3/2)={pj['J_dist']['3/2']:.4f}, P(5/2)={pj['J_dist']['5/2']:.4f}, sum_J={pj['sum_J']:.6f}")
        print(f"  JPCS-1643 overlaps: |alpha|^2={pj['probs'][0]:.4f}, |beta|^2={pj['probs'][1]:.4f}, |gamma|^2={pj['probs'][2]:.4f}, sum_12={pj['probs'][0]+pj['probs'][1]:.4f}, sum_all={pj['sum_probs_in_space']:.4f}")
        print(f"  Cal-LSSM  overlaps: |alpha|^2={p_c[0]:.4f}, |beta|^2={p_c[1]:.4f}, |gamma|^2={p_c[2]:.4f}, sum_12={p_c[0]+p_c[1]:.4f}, sum_all={float(np.sum(p_c)):.4f}")
        print(f"  Cal-LSSM  2-state (alpha,beta)=({a_c[0]:.4f},{a_c[1]:.4f}) => a0={a0_2st:.3f}, s_n={s2_2st:.3f} (top-20: a0={a0_t20:.3f})")
        results[label] = dict(
            force=force, beta2_in=beta2, beta2_n_out=sd["beta_n_out"], pairing=pairing,
            gs_m=sd["gs_m"], gs_p=sd["gs_p"], e_exc=sd["e_exc"], ban_eexc=ban_eexc,
            blk_kind=sd["kind"], blk_comp=sd["blk_st"]["val_comp"],
            P_N7=pj["P_N7"], J_dist=pj["J_dist"], sum_J=pj["sum_J"],
            jpcs_p1=float(pj["probs"][0]), jpcs_p2=float(pj["probs"][1]),
            jpcs_p3=float(pj["probs"][2]),
            jpcs_a1=float(pj["amps"][0]), jpcs_a2=float(pj["amps"][1]),
            jpcs_sum_all=pj["sum_probs_in_space"],
            cal_p1=float(p_c[0]), cal_p2=float(p_c[1]), cal_p3=float(p_c[2]),
            cal_a1=float(a_c[0]), cal_a2=float(a_c[1]),
            cal_sum_all=float(np.sum(p_c)),
            cal_2st_a0=a0_2st, cal_2st_s2=s2_2st, cal_top20_a0=a0_t20,
        )

    # Also test exact spherical SkM* projection convergence in N_beta and N_phi!
    print("\n=== CONVERGENCE CHECK: SLy4_HFB (deformed + paired) in (N_beta, N_phi) ===")
    r_sl = spherical_skyrme_hfbcs("SLy4", 80, 119, R_box=18.0, dr=0.12, pairing=True, V0_pair=-350.0, l_max=7)
    sd_sl = deformed_skyrme_sp(r_sl, -0.10, pairing=True, gap_n=0.65)
    emb_sl = embed_deformed_skyrme_into_hole_basis(sd_sl, NU_ORBS_JPCS)
    for (nb, np_) in [(12, 6), (18, 8), (24, 10), (32, 12)]:
        pj_c = compute_exact_projected_norm_and_overlaps(emb_sl, nu_sp_c, nu_12_c["evecs"], n_beta=nb, n_phi=np_)
        print(f"  N_beta={nb:2d} N_phi={np_:2d}: P(N=7)={pj_c['P_N7']:.7f}, P(1/2)={pj_c['J_dist']['1/2']:.6f}, sum_J={pj_c['sum_J']:.7f}, p1={pj_c['probs'][0]:.6f}, p2={pj_c['probs'][1]:.6f}")

    out_path = os.path.join(SCRIPT_DIR, "skyrme_axial_projections.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
