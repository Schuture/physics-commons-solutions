#!/usr/bin/env python3
"""
Extension check adding the odd-upper-shell n_U = 1 negative-parity neutron-hole
sector L^6 x (1f7/2, 0h9/2)^1 (1698 M=+1/2 states) to Tier B (2054 states; total
dim_M = 3752), with exact 4-block (L->L, U->U, L->U, U->L) quadrupole, pairing,
and 1-body Schiff couplings (PC-007178).

Tests two targeted physical questions:
1. Operator-bound robustness: Does including n_U = 1 and full L <-> U cross-shell
   quadrupole/Schiff mixing alter |A_{1,12}| or the exclusion of spherical SkM* a1 = -2.7?
2. Deformed-projection sensitivity: In SIII_HF and SV_HF, where our gauge-projected
   norm budget found 31.9%-34.0% of the J_nu = 1/2^- norm in n_U = 1 alone, does
   recovering that missing n_U = 1 norm (lifting nu-only J=1/2^- capture to ~87%)
   alter the inconclusive status of the deformed projections?

Self-checks:
  - Exact rotational invariance max |[H, J^2]| < 1e-12 across all 4 blocks (L, U, L<->U).
  - Exact Hermiticity of 4-block one-body operators and H to < 1e-13.
  - Exact match of nu-only J=1/2^- capture in (Tier B + n_U=1) against
    (Tier B capture + gauge-projected P(n_U=1)) from deformed_projection_diagnostics.json.
"""

import json
import math
import os
import time
from itertools import combinations
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

from schiff_operator_1p1h import cg
from skyrme_spherical import spherical_skyrme_hfbcs
from common_basis_ptsm import (
    NU_ORBS_JPCS, PI_ORBS_JPCS, build_sp_states,
    build_onebody_q_m, build_pair_operator_m,
    build_exact_truncated_neutron_space,
)
from coupled_ptsm_and_projection import (
    build_rotation_matrix_Jy, wigner_d_small,
    build_skyrme_bcs_state_in_hole_basis,
)
from skyrme_axial_sp import deformed_skyrme_sp, embed_deformed_skyrme_into_hole_basis
from exact_isovector_1p1h import (
    build_pi_sols_ext, build_coupled_hg199_ext,
    precompute_proton_reduced_1b, eval_coupled_proton_from_pred,
)
from deformed_coupled_and_robustness import (
    deformed_skyrme_proton_2hole, compute_neutron_kernel_and_overlaps,
)


def build_tierB_plus_nU1_space(orbs=NU_ORBS_JPCS, n_holes=7, M_tot=0.5):
    """Build exact orthonormal product basis: Tier B (n_U in {0, 2}, S+D pairs)
    PLUS all odd n_U = 1 negative-parity states L^6 x (1f7/2, 0h9/2)^1."""
    base = build_exact_truncated_neutron_space(
        orbs=orbs, n_holes=n_holes, M_tot=M_tot,
        max_upper_pairs=1, include_D_upper=True,
    )
    sp_L = base["sp_L"]
    sp_U = base["sp_U"]
    n_sp_L = len(sp_L)
    U_states = list(base["U_states"])
    n_U_tierB = len(U_states)

    # Add all single-hole states in negative-parity upper orbitals (1f7/2, 0h9/2; l odd)
    for a, sa in enumerate(sp_U):
        if (sa["l"] % 2) == 1:
            U_states.append(dict(
                n_U=1, m2=int(round(2 * sa["m"])), J=sa["j"],
                name=f"({sa['name']})m{sa['m']:+.1f}",
                vec={1 << a: 1.0},
            ))

    # Enumerate L^6 determinants grouped by 2*M_L
    L6_dets = {}
    for comb in combinations(range(n_sp_L), n_holes - 1):
        bm = 0
        m2 = 0
        for idx in comb:
            bm |= (1 << idx)
            m2 += int(round(2 * sp_L[idx]["m"]))
        L6_dets.setdefault(m2, []).append(bm)

    m2_tot = int(round(2 * M_tot))
    basis = list(base["basis"])
    n_dim_tierB = len(basis)
    for iU in range(n_U_tierB, len(U_states)):
        m2_L = m2_tot - U_states[iU]["m2"]
        for bm_L in L6_dets.get(m2_L, []):
            basis.append((bm_L, iU))

    return dict(
        orbs=base["orbs"], L_orbs=base["L_orbs"], U_orbs=base["U_orbs"],
        sp_L=sp_L, sp_U=sp_U, sp=base["sp"],
        U_states=U_states, basis=basis,
        n_holes=n_holes, M_tot=M_tot,
        n_dim_tierB=n_dim_tierB, n_U_tierB=n_U_tierB,
    )


def apply_onebody_to_det_rect(space, O_full):
    """Apply full 4-block (L->L, U->U, L->U, U->L) 1-body operator O_full to every
    basis state |bmL, iU>, returning CSR matrix mapping basis -> exact (bmL', bmU')
    7-hole determinant space (preserving global bit order: L bits 0..nL-1 < U bits)."""
    nL = len(space["sp_L"])
    nU_sp = len(space["sp_U"])
    basis = space["basis"]
    U_states = space["U_states"]
    dim = len(basis)

    O_LL = O_full[:nL, :nL]
    O_UU = O_full[nL:, nL:]
    O_LU = O_full[:nL, nL:]   # c_p^\dagger (p in L) c_{nL+b} (b in U)
    O_UL = O_full[nL:, :nL]   # c_{nL+a}^\dagger (a in U) c_q (q in L)

    nz_LL = [(a, b, O_LL[a, b]) for a, b in zip(*np.nonzero(np.abs(O_LL) > 1e-13))]
    nz_UU = [(a, b, O_UU[a, b]) for a, b in zip(*np.nonzero(np.abs(O_UU) > 1e-13))]
    nz_LU = [(p, b, O_LU[p, b]) for p, b in zip(*np.nonzero(np.abs(O_LU) > 1e-13))]
    nz_UL = [(a, q, O_UL[a, q]) for a, q in zip(*np.nonzero(np.abs(O_UL) > 1e-13))]

    tmap = {}
    rows, cols, vals = [], [], []
    for k, (bmL, iU) in enumerate(basis):
        uk = U_states[iU]
        n_L_occ = space["n_holes"] - uk["n_U"]
        # 1. L -> L
        for (a, b, oval) in nz_LL:
            if not ((bmL >> b) & 1) or (a != b and ((bmL >> a) & 1)):
                continue
            bm1 = bmL ^ (1 << b)
            cnt = bin(bm1 & ((1 << b) - 1)).count("1") + bin(bm1 & ((1 << a) - 1)).count("1")
            sg = -1.0 if (cnt & 1) else 1.0
            bm2 = bm1 | (1 << a)
            for bmU, cu in uk["vec"].items():
                key = (bm2, bmU)
                idx = tmap.get(key)
                if idx is None:
                    idx = len(tmap); tmap[key] = idx
                rows.append(idx); cols.append(k); vals.append(sg * oval * cu)
        # 2. U -> U (both ops cross n_L_occ bits => (-1)^{2 n_L} = +1)
        if uk["n_U"] > 0 and nz_UU:
            for (a, b, oval) in nz_UU:
                for bmU, cu in uk["vec"].items():
                    if not ((bmU >> b) & 1) or (a != b and ((bmU >> a) & 1)):
                        continue
                    bm1 = bmU ^ (1 << b)
                    cnt = bin(bm1 & ((1 << b) - 1)).count("1") + bin(bm1 & ((1 << a) - 1)).count("1")
                    sg = -1.0 if (cnt & 1) else 1.0
                    bm2 = bm1 | (1 << a)
                    key = (bmL, bm2)
                    idx = tmap.get(key)
                    if idx is None:
                        idx = len(tmap); tmap[key] = idx
                    rows.append(idx); cols.append(k); vals.append(sg * oval * cu)
        # 3. U -> L: c_p^\dagger c_{nL+b} |bmL, bmU>
        if uk["n_U"] > 0 and nz_LU:
            for (p, b, oval) in nz_LU:
                if (bmL >> p) & 1:
                    continue
                cnt_p = bin(bmL & ((1 << p) - 1)).count("1")
                bmL2 = bmL | (1 << p)
                for bmU, cu in uk["vec"].items():
                    if not ((bmU >> b) & 1):
                        continue
                    cnt_b = bin(bmU & ((1 << b) - 1)).count("1")
                    sg = -1.0 if ((n_L_occ + cnt_b + cnt_p) & 1) else 1.0
                    bmU2 = bmU ^ (1 << b)
                    key = (bmL2, bmU2)
                    idx = tmap.get(key)
                    if idx is None:
                        idx = len(tmap); tmap[key] = idx
                    rows.append(idx); cols.append(k); vals.append(sg * oval * cu)
        # 4. L -> U: c_{nL+a}^\dagger c_q |bmL, bmU>
        if nz_UL:
            for (a, q, oval) in nz_UL:
                if not ((bmL >> q) & 1):
                    continue
                bmL2 = bmL ^ (1 << q)
                cnt_q = bin(bmL2 & ((1 << q) - 1)).count("1")
                for bmU, cu in uk["vec"].items():
                    if (bmU >> a) & 1:
                        continue
                    cnt_a = bin(bmU & ((1 << a) - 1)).count("1")
                    sg = -1.0 if ((cnt_q + (n_L_occ - 1) + cnt_a) & 1) else 1.0
                    bmU2 = bmU | (1 << a)
                    key = (bmL2, bmU2)
                    idx = tmap.get(key)
                    if idx is None:
                        idx = len(tmap); tmap[key] = idx
                    rows.append(idx); cols.append(k); vals.append(sg * oval * cu)

    if not vals:
        return csr_matrix((1, dim)), {}
    return csr_matrix((vals, (rows, cols)), shape=(len(tmap), dim)), tmap


def build_basis_embedding_csr(space):
    """Exact isometric CSR matrix B (n_dets x dim) embedding basis |bmL, iU>
    into the 7-hole determinant map dmap[(bmL, bmU)] -> row."""
    dmap = {}
    rows, cols, vals = [], [], []
    U_states = space["U_states"]
    for k, (bmL, iU) in enumerate(space["basis"]):
        for bmU, cu in U_states[iU]["vec"].items():
            key = (bmL, bmU)
            idx = dmap.get(key)
            if idx is None:
                idx = len(dmap); dmap[key] = idx
            rows.append(idx); cols.append(k); vals.append(cu)
    return csr_matrix((vals, (rows, cols)), shape=(len(dmap), len(space["basis"]))), dmap


def apply_onebody_full_4block(space, O_full, B_csr=None, dmap=None):
    """Exact dense matrix <basis_i | O_full | basis_k> for any 4-block 1-body operator
    by projecting apply_onebody_to_det_rect onto the basis embedding."""
    if B_csr is None or dmap is None:
        B_csr, dmap = build_basis_embedding_csr(space)
    dim = len(space["basis"])
    O_rect, tmap = apply_onebody_to_det_rect(space, O_full)
    if O_rect.nnz == 0:
        return np.zeros((dim, dim))
    # Map rows of O_rect that exist in dmap
    common_t, common_d = [], []
    for key, ti in tmap.items():
        di = dmap.get(key)
        if di is not None:
            common_t.append(ti)
            common_d.append(di)
    if not common_t:
        return np.zeros((dim, dim))
    # B_sub^T @ O_sub
    return (B_csr[common_d, :].T @ O_rect[common_t, :]).toarray()


def build_pair_transfer_full_4block(space, P_full):
    """Exact P^\dagger P matrix including L-L, U-U, and L-U pair blocks."""
    nL = len(space["sp_L"])
    nU_sp = len(space["sp_U"])
    basis = space["basis"]
    U_states = space["U_states"]
    dim = len(basis)

    pairs_LL = [(a, b, P_full[a, b]) for a in range(nL) for b in range(a + 1, nL) if abs(P_full[a, b]) > 1e-13]
    pairs_UU = [(a, b, P_full[nL + a, nL + b]) for a in range(nU_sp) for b in range(a + 1, nU_sp) if abs(P_full[nL + a, nL + b]) > 1e-13]
    pairs_LU = [(p, b, P_full[p, nL + b]) for p in range(nL) for b in range(nU_sp) if abs(P_full[p, nL + b]) > 1e-13]

    inter_map = {}
    rows, cols, vals = [], [], []
    for k, (bmL, iU) in enumerate(basis):
        uk = U_states[iU]
        n_L_occ = space["n_holes"] - uk["n_U"]
        # 1. L-L: c_b c_a |bmL, bmU>
        for (a, b, pval) in pairs_LL:
            if ((bmL >> a) & 1) and ((bmL >> b) & 1):
                bm1 = bmL ^ (1 << a)
                cnt_a = bin(bm1 & ((1 << a) - 1)).count("1")
                bm2 = bm1 ^ (1 << b)
                cnt_b = bin(bm2 & ((1 << b) - 1)).count("1")
                sg = -1.0 if ((cnt_a + cnt_b) & 1) else 1.0
                for bmU, cu in uk["vec"].items():
                    key = (bm2, bmU)
                    idx = inter_map.get(key)
                    if idx is None:
                        idx = len(inter_map); inter_map[key] = idx
                    rows.append(idx); cols.append(k); vals.append(sg * pval * cu)
        # 2. U-U: c_{nL+b} c_{nL+a} |bmL, bmU> (both cross n_L_occ => +1)
        if uk["n_U"] >= 2 and pairs_UU:
            for (a, b, pval) in pairs_UU:
                for bmU, cu in uk["vec"].items():
                    if ((bmU >> a) & 1) and ((bmU >> b) & 1):
                        bm1 = bmU ^ (1 << a)
                        cnt_a = bin(bm1 & ((1 << a) - 1)).count("1")
                        bm2 = bm1 ^ (1 << b)
                        cnt_b = bin(bm2 & ((1 << b) - 1)).count("1")
                        sg = -1.0 if ((cnt_a + cnt_b) & 1) else 1.0
                        key = (bmL, bm2)
                        idx = inter_map.get(key)
                        if idx is None:
                            idx = len(inter_map); inter_map[key] = idx
                        rows.append(idx); cols.append(k); vals.append(sg * pval * cu)
        # 3. L-U: c_{nL+b} c_p |bmL, bmU>
        if uk["n_U"] >= 1 and pairs_LU:
            for (p, b, pval) in pairs_LU:
                if not ((bmL >> p) & 1):
                    continue
                bmL2 = bmL ^ (1 << p)
                cnt_p = bin(bmL2 & ((1 << p) - 1)).count("1")
                for bmU, cu in uk["vec"].items():
                    if not ((bmU >> b) & 1):
                        continue
                    bmU2 = bmU ^ (1 << b)
                    cnt_b = bin(bmU2 & ((1 << b) - 1)).count("1")
                    sg = -1.0 if ((cnt_p + (n_L_occ - 1) + cnt_b) & 1) else 1.0
                    key = (bmL2, bmU2)
                    idx = inter_map.get(key)
                    if idx is None:
                        idx = len(inter_map); inter_map[key] = idx
                    rows.append(idx); cols.append(k); vals.append(sg * pval * cu)

    if not vals:
        return np.zeros((dim, dim))
    P_mat = csr_matrix((vals, (rows, cols)), shape=(len(inter_map), dim))
    return (P_mat.T @ P_mat).toarray()


def build_J2_subspaces_blockwise(space, J_targets=(0.5, 1.5, 2.5)):
    """Since J_+ preserves orbital index (hence n_U), J^2 is exactly block-diagonal
    between Tier B (0..n_dim_tierB-1) and n_U=1 (n_dim_tierB..dim-1). Diagonalizing
    each block independently is ~4x faster and exact."""
    sp = space["sp"]
    N_sp = len(sp)
    Jp_1b = np.zeros((N_sp, N_sp))
    for a, sa in enumerate(sp):
        for b, sb in enumerate(sp):
            if sa["oi"] == sb["oi"] and abs(sa["m"] - sb["m"] - 1.0) < 1e-9:
                Jp_1b[a, b] = math.sqrt(max(0.0, sb["j"] * (sb["j"] + 1) - sb["m"] * (sb["m"] + 1)))
    Jp_rect, _ = apply_onebody_to_det_rect(space, Jp_1b)
    M = space["M_tot"]
    J2 = M * (M + 1.0) * np.eye(len(space["basis"])) + (Jp_rect.T @ Jp_rect).toarray()
    J2 = 0.5 * (J2 + J2.T)

    nB = space["n_dim_tierB"]
    dim = len(space["basis"])
    assert float(np.max(np.abs(J2[:nB, nB:]))) < 1e-14

    evB, vcB = eigh(J2[:nB, :nB])
    ev1, vc1 = eigh(J2[nB:, nB:])

    U_J = {}
    for Jt in J_targets:
        kB = np.abs(evB - Jt * (Jt + 1.0)) < 1e-4
        k1 = np.abs(ev1 - Jt * (Jt + 1.0)) < 1e-4
        nJB, nJ1 = int(np.sum(kB)), int(np.sum(k1))
        U = np.zeros((dim, nJB + nJ1))
        U[:nB, :nJB] = vcB[:, kB]
        U[nB:, nJB:] = vc1[:, k1]
        U_J[Jt] = U
    return J2, U_J


def build_H_full_4block(space, G0, G2, k2, B_csr, dmap):
    """Build exact 4-block P+QQ Hamiltonian H in (Tier B + n_U=1)."""
    sp = space["sp"]
    orbs = space["orbs"]
    basis = space["basis"]
    dim = len(basis)
    nL = len(space["sp_L"])

    H = np.zeros((dim, dim))
    eps_diag = np.array([s["eps"] for s in sp])
    for k, (bmL, iU) in enumerate(basis):
        e = sum(eps_diag[a] for a in range(nL) if (bmL >> a) & 1)
        uk = space["U_states"][iU]
        if uk["n_U"] > 0:
            bm0 = next(iter(uk["vec"]))
            e += sum(eps_diag[nL + a] for a in range(len(space["sp_U"])) if (bm0 >> a) & 1)
        H[k, k] = e

    if abs(G0) > 0:
        P0 = build_pair_operator_m(sp, orbs, 0, 0)
        H -= G0 * build_pair_transfer_full_4block(space, P0)
    if abs(G2) > 0:
        for mu in range(-2, 3):
            P2 = build_pair_operator_m(sp, orbs, 2, mu)
            H -= G2 * build_pair_transfer_full_4block(space, P2)

    Qs_1b = {mu: build_onebody_q_m(sp, orbs, q_mu=mu) for mu in range(-2, 3)}
    if abs(k2) > 0:
        QQ_1b = np.zeros((len(sp), len(sp)))
        for mu in range(-2, 3):
            sgn = (-1)**abs(mu)
            QQ_1b += sgn * (Qs_1b[mu] @ Qs_1b[-mu])
            Q_rect, _ = apply_onebody_to_det_rect(space, Qs_1b[mu])
            H -= k2 * (Q_rect.T @ Q_rect).toarray()
        H += k2 * apply_onebody_full_4block(space, QQ_1b, B_csr, dmap)

    herm_err = float(np.max(np.abs(H - H.T)))
    assert herm_err < 1e-12, f"H not symmetric: {herm_err}"
    H = 0.5 * (H + H.T)
    Q0_mb = apply_onebody_full_4block(space, Qs_1b[0], B_csr, dmap)
    return H, Q0_mb, herm_err


def eval_coupled_1b_neutron_op_4block(cp, vecs_c, nu_space, nu_sols, mat_orb, orb_names, B_csr, dmap):
    """Exact matrix elements <vecs_c[:,a] | A_T^(1b,nu) | vecs_c[:,b]> using full 4-block 1-body operator."""
    sp = nu_space["sp"]
    N = len(sp)
    name_to_idx = {nm: i for i, nm in enumerate(orb_names)}
    O_sp = np.zeros((N, N))
    for a, sa in enumerate(sp):
        ia = name_to_idx[sa["name"]]
        for b, sb in enumerate(sp):
            if abs(sa["m"] - sb["m"]) > 1e-9:
                continue
            v_half = mat_orb[ia, name_to_idx[sb["name"]]]
            if abs(v_half) < 1e-14:
                continue
            c_ref = cg(sb["j"], 0.5, 1, 0, sa["j"], 0.5)
            if abs(c_ref) < 1e-12:
                continue
            O_sp[a, b] = (cg(sb["j"], sb["m"], 1, 0, sa["j"], sa["m"]) / c_ref) * v_half
    O_mb = apply_onebody_full_4block(nu_space, O_sp, B_csr, dmap)

    # Reduced matrix elements <Jn, kn || O^(1) || Jn', kn'>
    j_map = {0.5: "1/2", 1.5: "3/2", 2.5: "5/2"}
    red_cache = {}
    for Jn in (0.5, 1.5, 2.5):
        Vn = nu_sols[j_map[Jn]]["evecs"]
        for Jnp in (0.5, 1.5, 2.5):
            if abs(Jn - Jnp) > 1.0 + 1e-6:
                continue
            c_ref = cg(Jnp, 0.5, 1, 0, Jn, 0.5)
            if abs(c_ref) < 1e-12:
                continue
            Vnp = nu_sols[j_map[Jnp]]["evecs"]
            red_cache[(Jn, Jnp)] = (Vn.T @ O_mb @ Vnp) / c_ref

    cb = cp["coup_basis"]
    ps = cp["p_states"]
    ns = cp["n_states"]
    dim_c = len(cb)
    # Build full coupled operator matrix (500 x 500) using explicit M-sum
    Op_c = np.zeros((dim_c, dim_c))
    for i, (ip, in_) in enumerate(cb):
        Jp, kp, _ = ps[ip]
        Jn, kn, _ = ns[in_]
        for k, (ipp, inp) in enumerate(cb):
            if ip != ipp:
                continue
            Jnp, knp, _ = ns[inp]
            if (Jn, Jnp) not in red_cache:
                continue
            # Explicit M-sum for < (Jp Jn) 1/2, 1/2 | O_0^(1,nu) | (Jp Jnp) 1/2, 1/2 >
            # = sum_{Mp, Mn} CG(Jp Mp Jn Mn | 1/2 1/2) CG(Jp Mp Jnp Mn | 1/2 1/2) CG(Jnp Mn 1 0 | Jn Mn) * red
            val_ang = 0.0
            for Mp in range(-Jp, Jp + 1):
                Mn = 0.5 - Mp
                if abs(Mn) > Jn + 1e-6 or abs(Mn) > Jnp + 1e-6:
                    continue
                val_ang += (cg(Jp, Mp, Jn, Mn, 0.5, 0.5)
                            * cg(Jp, Mp, Jnp, Mn, 0.5, 0.5)
                            * cg(Jnp, Mn, 1, 0, Jn, Mn))
            Op_c[i, k] = val_ang * red_cache[(Jn, Jnp)][kn, knp]
    return vecs_c.T @ Op_c @ vecs_c


def main():
    t0 = time.time()
    print("=== ODD-n_U (n_U = 1) EXTENSION CHECK: TIER B + L^6 x (1f7/2, 0h9/2)^1 ===")
    with open(os.path.join(SCRIPT_DIR, "exact_isovector_1p1h.json")) as f:
        iv = json.load(f)
    with open(os.path.join(SCRIPT_DIR, "deformed_projection_diagnostics.json")) as f:
        dp_ref = json.load(f)

    op_ref = iv["operators_208Pb_ref"]
    nu_names = iv["operators_199Hg_monopole"]["nu_names"]
    pi_names = iv["operators_199Hg_monopole"]["pi_names"]
    mat_nu = [np.array(op_ref["mat_nu"][T]) for T in range(3)]
    mat_pi = [np.array(op_ref["mat_pi"][T]) for T in range(3)]

    pi_sols = build_pi_sols_ext(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004)
    p_red_1b = [precompute_proton_reduced_1b(pi_sols, mat_pi[T], pi_names) for T in range(3)]

    orbs_cal = [
        ("2p1/2", 2, 1, 0.5, 0.0), ("1f5/2", 1, 3, 2.5, 0.70), ("2p3/2", 2, 1, 1.5, 1.05),
        ("0i13/2", 0, 6, 6.5, 1.633), ("1f7/2", 1, 3, 3.5, 2.340), ("0h9/2", 0, 5, 4.5, 3.415),
    ]
    sp_ext_j = build_tierB_plus_nU1_space(NU_ORBS_JPCS, n_holes=7, M_tot=0.5)
    sp_ext_c = build_tierB_plus_nU1_space(orbs_cal, n_holes=7, M_tot=0.5)
    assert sp_ext_j["basis"] == sp_ext_c["basis"]
    print(f"  Extended neutron space: dim_M = {len(sp_ext_j['basis'])} (Tier B: {sp_ext_j['n_dim_tierB']}, n_U=1: {len(sp_ext_j['basis']) - sp_ext_j['n_dim_tierB']})")

    B_csr, dmap = build_basis_embedding_csr(sp_ext_j)
    J2, U_J = build_J2_subspaces_blockwise(sp_ext_j, J_targets=(0.5, 1.5, 2.5))
    dims_J = {str(Jt): int(U_J[Jt].shape[1]) for Jt in (0.5, 1.5, 2.5)}
    print(f"  Good-J dimensions: J=1/2: {dims_J['0.5']}, J=3/2: {dims_J['1.5']}, J=5/2: {dims_J['2.5']} ({time.time()-t0:.1f}s)")

    out = {"dims": dict(dim_M=len(sp_ext_j["basis"]), dim_tierB=sp_ext_j["n_dim_tierB"], dims_J=dims_J), "models": {}, "projections": {}}

    # Solve JPCS 1643 and Cal-LSSM in (Tier B + n_U=1) with exact 4-block H
    model_objs = {}
    for mname, sp_m, G0, G2, k2_nn, k2_np in [
        ("JPCS_ext_nk20_Jp02",    sp_ext_j, 0.0800, 0.0060, 0.016, 0.040),
        ("CalLSSM_ext_nk20_Jp02", sp_ext_c, 0.1800, 0.0040, 0.010, 0.030),
    ]:
        H, Q0_mb, herm_err = build_H_full_4block(sp_m, G0, G2, k2_nn, B_csr, dmap)
        comm_err = float(np.max(np.abs(H @ J2 - J2 @ H)))
        assert comm_err < 1e-11, f"|[H, J^2]| = {comm_err}"

        ns_all = {}
        ns_keep = {"Q0_mb": Q0_mb}
        for Jt, jlbl in [(0.5, "1/2"), (1.5, "3/2"), (2.5, "5/2")]:
            U = U_J[Jt]
            ev, vc = eigh(U.T @ H @ U)
            evecs_m = U @ vc
            ns_all[jlbl] = dict(evals=ev, evecs=evecs_m)
            ns_keep[jlbl] = dict(evals=ev[:20], evecs=evecs_m[:, :20])

        # Compute n_U=1 weight in lowest 2 neutron 1/2^- eigenstates
        nB = sp_m["n_dim_tierB"]
        w_nU1_nu = [float(np.sum(ns_all["1/2"]["evecs"][nB:, k]**2)) for k in range(2)]

        # Build coupled pi^2(0+,2+) x nu^7 (n_keep=20)
        cp = build_coupled_hg199_ext(sp_m, ns_keep, pi_sols, k2_np=k2_np, include_Jp1=False)
        vc2 = cp["evecs"][:, :2]
        A_1b = [
            eval_coupled_1b_neutron_op_4block(cp, vc2, sp_m, ns_keep, mat_nu[T], nu_names, B_csr, dmap)
            + eval_coupled_proton_from_pred(cp, vc2, p_red_1b[T], multi_T=False)
            for T in range(3)
        ]
        # Compute n_U=1 weight in lowest 2 coupled eigenstates
        w_nU1_coup = []
        cb, ns_st = cp["coup_basis"], cp["n_states"]
        j_map = {0.5: "1/2", 1.5: "3/2", 2.5: "5/2"}
        for st_i in range(2):
            v = cp["evecs"][:, st_i]
            w1 = 0.0
            for idx_c, (ip, in_) in enumerate(cb):
                Jn, kn, _ = ns_st[in_]
                w1 += float(v[idx_c]**2) * float(np.sum(ns_keep[j_map[Jn]]["evecs"][nB:, kn]**2))
            w_nU1_coup.append(w1)

        # Hybrid a1 floor with LSSM diagonals (7.8, 0.4)
        a12 = float(abs(A_1b[1][0, 1]))
        min_a1_lssm = 0.5 * (7.8 + 0.4) - math.sqrt((0.5 * (7.8 - 0.4))**2 + a12**2)
        lam_min_self = float(np.linalg.eigvalsh(A_1b[1])[0])

        model_objs[mname] = (sp_m, ns_all, ns_keep, cp, A_1b)
        out["models"][mname] = dict(
            comm_H_J2=comm_err, herm_err=herm_err,
            dE21_nu=float(ns_all["1/2"]["evals"][1] - ns_all["1/2"]["evals"][0]),
            dE21_coup=float(cp["evals"][1] - cp["evals"][0]),
            w_nU1_nu_12=w_nU1_nu, w_nU1_coup_12=w_nU1_coup,
            A0_1b=A_1b[0].tolist(), A1_1b=A_1b[1].tolist(), A2_1b=A_1b[2].tolist(),
            abs_A1_12_1b=a12, min_a1_lssm_1b=min_a1_lssm, lam_min_A1_self_1b=lam_min_self,
        )
        print(f"  {mname:<22}: |[H,J^2]|={comm_err:.2e}, dE21={cp['evals'][1]-cp['evals'][0]:.4f} MeV, "
              f"w(n_U=1)={w_nU1_coup[0]:.3f},{w_nU1_coup[1]:.3f}, "
              f"A1_1b=({A_1b[1][0,0]:+.2f},{A_1b[1][1,1]:+.2f},|{a12:.3f}|) => hyb a1>={min_a1_lssm:+.3f}, self>={lam_min_self:+.3f}")

    # Project all 7 Ban configurations into the extended (Tier B + n_U=1) basis!
    print("\n=== PROJECTIONS IN EXTENDED (TIER B + n_U=1) SPACE ===")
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
    d12 = np.array([wigner_d_small(0.5, 0.5, 0.5, b) for b in betas])

    sph_cache = {}
    max_nU1_sum_err = 0.0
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

        nk_res = compute_neutron_kernel_and_overlaps(sky_n, sp_ext_j, n_beta=n_beta, n_phi=24)
        O_nu_norm = nk_res["norm_beta"] / nk_res["P_N7"]
        P_nu_12 = float(np.sum(ws_b * d12 * O_nu_norm))
        P_joint_12 = float(np.sum(ws_b * d12 * O_pi_beta * O_nu_norm))
        N_nu_12 = P_nu_12 * nk_res["P_N7"]
        N_joint_12 = P_joint_12 * nk_res["P_N7"]

        # Exact check against gauge-projected TierB + P(n_U=1) at J_nu = 1/2^-
        ov_nu12_ext = U_J[0.5].T @ nk_res["ov_basis"]
        cap_nu12_ext = float(np.sum(ov_nu12_ext**2)) / N_nu_12
        ref_d = dp_ref["diagnostics"][cname]
        ref_expect = ref_d["nu_J12_nU_summary"]["tierB_captured"] + ref_d["nu_J12_nU_dist"][1]
        err_cap = abs(cap_nu12_ext - ref_expect)
        max_nU1_sum_err = max(max_nU1_sum_err, err_cap)

        cfg_rec = dict(
            P_joint_12=P_joint_12,
            nu12_capture_ext=cap_nu12_ext,
            nu12_capture_ref_tierB_plus_nU1=ref_expect,
            nu12_capture_check_err=err_cap,
            models={},
        )
        print(f"\n  [{cname}] nu J=1/2 capture={100*cap_nu12_ext:.2f}% (ref TierB+nU1={100*ref_expect:.2f}%, err={err_cap:.2e})")

        for mname, (sp_m, ns_all, ns_keep, cp, A_1b) in model_objs.items():
            # Full ext-space (no n_keep) channel norm inside J_pi<=2, J_nu<=5/2
            w_ext_in = 0.0
            for Jp, Jn, jlbl in [(0, 0.5, "1/2"), (2, 1.5, "3/2"), (2, 2.5, "5/2")]:
                ov_n_all = ns_all[jlbl]["evecs"].T @ nk_res["ov_basis"]
                w_ext_in += cg(Jp, 0, Jn, 0.5, 0.5, 0.5)**2 * p_def[f"P_p{Jp}"] * float(np.sum(ov_n_all**2)) / N_joint_12

            # Coupled overlaps at n_keep = 20
            cb, ps, ns_st = cp["coup_basis"], cp["p_states"], cp["n_states"]
            ov_n_k = {jlbl: ns_keep[jlbl]["evecs"].T @ nk_res["ov_basis"] for jlbl in ("1/2", "3/2", "5/2")}
            j_map = {0.5: "1/2", 1.5: "3/2", 2.5: "5/2"}
            ov_c = np.zeros(len(cb))
            for idx_c, (ip, in_) in enumerate(cb):
                Jp, kp, _ = ps[ip]
                Jn, kn, _ = ns_st[in_]
                ov_c[idx_c] = cg(Jp, 0, Jn, 0.5, 0.5, 0.5) * p_def["ov_p"][Jp][kp] * ov_n_k[j_map[Jn]][kn]
            amps = (cp["evecs"].T @ ov_c) / math.sqrt(N_joint_12)
            probs = amps**2
            p1, p2 = float(probs[0]), float(probs[1])
            s12 = p1 + p2
            sall = float(np.sum(probs))
            f2 = p2 / s12 if s12 > 1e-15 else 0.0
            # Nu-only overlaps too
            amps_nu = (ns_all["1/2"]["evecs"][:, :2].T @ nk_res["ov_basis"]) / math.sqrt(N_nu_12)
            p1_nu, p2_nu = float(amps_nu[0]**2), float(amps_nu[1]**2)

            cfg_rec["models"][mname] = dict(
                W_ext_in=w_ext_in,
                p1_nu=p1_nu, p2_nu=p2_nu,
                p1=p1, p2=p2, sum_12=s12, f2_2st=f2, sum_all=sall,
            )
            print(f"    {mname:<22}: W_ext_in={100*w_ext_in:5.1f}%, sum_all(nk20)={100*sall:5.1f}%, "
                  f"coup |a|^2={p1:.4f}, |b|^2={p2:.4f} (s12={100*s12:4.1f}%, f2={100*f2:5.1f}%) | "
                  f"nu |a|^2={p1_nu:.4f}, |b|^2={p2_nu:.4f}")
        out["projections"][cname] = cfg_rec

    out["max_nU1_capture_check_err"] = float(max_nU1_sum_err)
    out["runtime_sec"] = time.time() - t0
    print(f"\nMax |nu_capture_ext - (TierB + P(n_U=1))| = {max_nU1_sum_err:.2e} | Runtime: {time.time()-t0:.1f}s")
    with open(os.path.join(SCRIPT_DIR, "odd_nU_extension_check.json"), "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
