#!/usr/bin/env python3
"""
Exact combinatorial, duality, and spectral analysis of the tetrahedral 3D gauge
color code Hamiltonian H_GCC = -sum_f (A_f + B_f) on the bitruncated cubic
honeycomb family C_3(ell) (ell = 1,2,3,4,5; L = 2*ell+1 = 3,5,7,9,11;
n = 4*ell^3 + 6*ell^2 + 4*ell + 1 = 15, 65, 175, 369, 671).

Outputs JSON summary to submission/PC-010679/gcc_data.json.
"""
import itertools
import json
import math
import os
import time
from collections import Counter, deque

import numpy as np
import scipy.sparse.linalg as spla

OFFSETS = sorted({
    (sx * p[0], sy * p[1], sz * p[2])
    for p in itertools.permutations([2, 1, 0])
    for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)
})
NORMALS = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
COLORS = [frozenset(p) for p in itertools.combinations(range(4), 2)]


def cell_color(c):
    x, y, z = c
    if x % 4 == 0 and y % 4 == 0 and z % 4 == 0:
        return 0 if ((x + y + z) // 4) % 2 == 0 else 1
    elif x % 4 == 2 and y % 4 == 2 and z % 4 == 2:
        return 2 if ((x + y + z - 6) // 4) % 2 == 0 else 3
    raise ValueError(c)


def tet_M(level):
    """Plane offsets defining C_3(ell) with ell = level + 1, L = 2*ell + 1."""
    M = [8, 4, 2, 6]
    for k in range(level):
        M[[2, 1, 3, 0][k % 4]] += 8
    return tuple(M)


def build_tet(M, shift=3):
    M0, M1, M2, M3 = M
    kept_cells = []
    xmin, xmax = -(M0 + M1) // 2 - 2, (M2 + M3) // 2 + 2
    ymin, ymax = -(M0 + M2) // 2 - 2, (M1 + M3) // 2 + 2
    zmin, zmax = -(M0 + M3) // 2 - 2, (M1 + M2) // 2 + 2
    for x in range(xmin - (xmin % 2), xmax + 1, 2):
        for y in range(ymin - (ymin % 2), ymax + 1, 2):
            for z in range(zmin - (zmin % 2), zmax + 1, 2):
                if (x % 4) != (y % 4) or (y % 4) != (z % 4):
                    continue
                if x + y + z > -M0 and x - y - z > -M1 and -x + y - z > -M2 and -x - y + z > -M3:
                    kept_cells.append((x, y, z))
    vs = set()
    for c in kept_cells:
        for o in OFFSETS:
            v = (c[0] + o[0], c[1] + o[1], c[2] + o[2])
            if all(sum(v[i] * NORMALS[k][i] for i in range(3)) >= -M[k] + shift for k in range(4)):
                vs.add(v)
    vs = sorted(vs)
    vidx = {v: i for i, v in enumerate(vs)}
    cells = []
    for c in kept_cells:
        cv = frozenset(
            vidx[tuple(c[i] + o[i] for i in range(3))]
            for o in OFFSETS
            if tuple(c[i] + o[i] for i in range(3)) in vidx
        )
        if cv:
            cells.append((c, cell_color(c), cv))
    faces = {}
    for idx1, (c1, col1, cv1) in enumerate(cells):
        for idx2 in range(idx1 + 1, len(cells)):
            c2, col2, cv2 = cells[idx2]
            d2 = sum((c1[i] - c2[i]) ** 2 for i in range(3))
            if d2 in (12, 16):
                fv = cv1 & cv2
                if len(fv) >= 4:
                    colpair = frozenset({0, 1, 2, 3} - {col1, col2})
                    faces[fv] = (colpair, True, idx1, idx2)
        for k in range(4):
            if k == col1:
                continue
            fv = frozenset(
                vi for vi in cv1
                if sum(vs[vi][j] * NORMALS[k][j] for j in range(3)) == -M[k] + shift
            )
            if len(fv) >= 4:
                colpair = frozenset({0, 1, 2, 3} - {col1, k})
                faces[fv] = (colpair, False, idx1, ('R', k))
    regions = [
        frozenset(vi for vi, v in enumerate(vs) if sum(v[j] * NORMALS[k][j] for j in range(3)) == -M[k] + shift)
        for k in range(4)
    ]
    flist = [(fv, *info) for fv, info in faces.items()]
    return vs, cells, flist, regions


def mask(s):
    m = 0
    for i in s:
        m |= (1 << i)
    return m


def decompose_ideal(cell_masks, A_masks, B_masks, cell_signs):
    """Exact symplectic reduction of one commuting ideal (A_{c1}, B_{c2}) in fixed cell-sign sector."""
    def build_basis_and_coords(C_list, F_list):
        P_red, P_rep, P_orig, P_is_C, P_c_sign = [], [], [], [], []
        P_bit = {}

        def reduce_vec(v):
            rep, cur = 0, v
            while cur:
                b = cur.bit_length() - 1
                if b in P_bit:
                    idx = P_bit[b]
                    cur ^= P_red[idx]
                    rep ^= P_rep[idx]
                else:
                    return cur, rep
            return 0, rep

        for ci, c in enumerate(C_list):
            rem, rep = reduce_vec(c)
            if rem:
                idx = len(P_red)
                P_bit[rem.bit_length() - 1] = idx
                P_red.append(rem)
                P_rep.append(rep ^ (1 << idx))
                P_orig.append(c)
                P_is_C.append(True)
                P_c_sign.append(cell_signs[ci])
            else:
                s = 0
                for j in range(len(P_is_C)):
                    if (rep >> j) & 1:
                        s ^= P_c_sign[j]
                assert s == cell_signs[ci]
        nC = len(P_orig)
        for f in F_list:
            rem, rep = reduce_vec(f)
            if rem:
                idx = len(P_red)
                P_bit[rem.bit_length() - 1] = idx
                P_red.append(rem)
                P_rep.append(rep ^ (1 << idx))
                P_orig.append(f)
                P_is_C.append(False)
                P_c_sign.append(0)
        F_coords = []
        for f in F_list:
            rem, rep = reduce_vec(f)
            assert rem == 0
            csign = 0
            for j in range(nC):
                if (rep >> j) & 1:
                    csign ^= P_c_sign[j]
            F_coords.append((csign, rep >> nC))
        return P_orig[nC:], F_coords

    R_A, A_coords = build_basis_and_coords(cell_masks, A_masks)
    R_B, B_coords = build_basis_and_coords(cell_masks, B_masks)
    rA, rB = len(R_A), len(R_B)
    M = np.array([[(R_A[i] & R_B[j]).bit_count() & 1 for j in range(rB)] for i in range(rA)], dtype=np.uint8)
    U = np.eye(rA, dtype=np.uint8)
    V = np.eye(rB, dtype=np.uint8)
    W = M.copy()
    r = 0
    for _ in range(min(rA, rB)):
        piv = None
        for a in range(r, rA):
            for b in range(r, rB):
                if W[a, b]:
                    piv = (a, b)
                    break
            if piv:
                break
        if piv is None:
            break
        pa, pb = piv
        if pa != r:
            W[[r, pa]] = W[[pa, r]]
            U[[r, pa]] = U[[pa, r]]
        if pb != r:
            W[:, [r, pb]] = W[:, [pb, r]]
            V[[r, pb]] = V[[pb, r]]
        for a in range(rA):
            if a != r and W[a, r]:
                W[a] ^= W[r]
                U[a] ^= U[r]
        for b in range(rB):
            if b != r and W[r, b]:
                W[:, b] ^= W[:, r]
                V[b] ^= V[r]
        r += 1
    assert np.array_equal((U @ M @ V.T) % 2, W)

    def inv_gf2(mat):
        m = mat.shape[0]
        aug = np.hstack([mat.copy(), np.eye(m, dtype=np.uint8)])
        for i in range(m):
            p = i
            while p < m and aug[p, i] == 0:
                p += 1
            assert p < m
            if p != i:
                aug[[i, p]] = aug[[p, i]]
            for j in range(m):
                if j != i and aug[j, i]:
                    aug[j] ^= aug[i]
        return aug[:, m:]

    Uinv = inv_gf2(U)
    Vinv = inv_gf2(V)
    A_terms = []
    for cs, rc in A_coords:
        cvec = np.array([(rc >> i) & 1 for i in range(rA)], dtype=np.uint8)
        cn = (cvec @ Uinv) % 2
        um = sum(int(cn[i]) << i for i in range(r))
        ex = sum(int(cn[i]) << (i - r) for i in range(r, rA))
        A_terms.append((-1 if cs else 1, um, ex))
    B_terms = []
    for cs, rc in B_coords:
        cvec = np.array([(rc >> i) & 1 for i in range(rB)], dtype=np.uint8)
        cn = (cvec @ Vinv) % 2
        vm = sum(int(cn[i]) << i for i in range(r))
        ex = sum(int(cn[i]) << (i - r) for i in range(r, rB))
        B_terms.append((-1 if cs else 1, vm, ex))
    return r, rA, rB, A_terms, B_terms


def solve_ideal(A_terms, B_terms, r, k_eigs=2):
    dim = 1 << r
    B_list = [(sB, vm) for sB, vm, ex in B_terms if ex == 0]
    A_list = [(sA, um) for sA, um, ex in A_terms if ex == 0]
    assert len(B_list) == len(B_terms) and len(A_list) == len(A_terms)
    idx = np.arange(dim, dtype=np.int32)
    diag = np.zeros(dim, dtype=np.float64)
    for sB, vm in B_list:
        par = np.zeros(dim, dtype=np.uint8)
        t = vm
        while t:
            lsb = t & -t
            par ^= ((idx & lsb) != 0).astype(np.uint8)
            t ^= lsb
        diag += sB * (1.0 - 2.0 * par)
    if dim <= 256:
        H = np.diag(diag)
        for sA, um in A_list:
            H[idx ^ um, idx] += sA
        evals, evecs = np.linalg.eigh(H)
        order = np.argsort(evals)[::-1]
        return evals[order[:k_eigs]], evecs[:, order[:k_eigs]], diag, A_list, B_list
    def mv(x):
        y = diag * x
        for sA, um in A_list:
            y += sA * x[idx ^ um]
        return y
    op = spla.LinearOperator((dim, dim), matvec=mv, dtype=np.float64)
    v0 = np.ones(dim, dtype=np.float64) / np.sqrt(dim)
    evals, evecs = spla.eigsh(op, k=k_eigs, which='LA', v0=v0, tol=1e-9, return_eigenvectors=True)
    order = np.argsort(evals)[::-1]
    return evals[order], evecs[:, order], diag, A_list, B_list


def parity_vec(dim, vm):
    idx = np.arange(dim, dtype=np.int32)
    par = np.zeros(dim, dtype=np.uint8)
    t = vm
    while t:
        lsb = t & -t
        par ^= ((idx & lsb) != 0).astype(np.uint8)
        t ^= lsb
    return 1.0 - 2.0 * par


def main():
    t_start = time.time()
    results = {"lattices": {}, "spectral": {}, "dressed_string": {}, "polarization": {}}

    # 1. Combinatorial & Theorem 1 / Theorem 2 structural verification for ell=1..5
    for lvl in range(5):
        ell = lvl + 1
        L = 2 * ell + 1
        vs, cells, flist, regions = build_tet(tet_M(lvl))
        n, nc, nf = len(vs), len(cells), len(flist)
        exp_n = 4 * ell**3 + 6 * ell**2 + 4 * ell + 1
        exp_nc = 4 * math.comb(ell + 2, 3)
        exp_cub = ell**3 + ell**2 + ell
        exp_dia = (4 * ell**3 + 9 * ell**2 + 5 * ell) // 6
        assert n == exp_n and nc == exp_nc and nf == 2 * exp_cub + 4 * exp_dia
        # Pairwise vertex-disjointness within each color pair & exact commutation between non-complementary pairs
        for c1 in COLORS:
            seen_v = set()
            for fv, cp, *_ in flist:
                if cp == c1:
                    assert not (fv & seen_v)
                    seen_v |= fv
                assert len(fv) % 2 == 0
            for c2 in COLORS:
                if c1 != c2 and (c1 | c2) != {0, 1, 2, 3}:
                    for f1 in flist:
                        if f1[1] != c1:
                            continue
                        for f2 in flist:
                            if f2[1] != c2:
                                continue
                            assert len(f1[0] & f2[0]) % 2 == 0
        # Exact bulk & boundary Gauss laws for (01,23) and (02,13)
        for cA, cB in [(frozenset({0, 1}), frozenset({2, 3})), (frozenset({0, 2}), frozenset({1, 3}))]:
            a, b = sorted(cA)
            b_faces = [f for f in flist if f[1] == cB]
            for ci, (_, col, cv) in enumerate(cells):
                if col in cA:
                    prod = 0
                    for bfv, _, is_int, i1, i2 in b_faces:
                        if i1 == ci or (is_int and i2 == ci):
                            prod ^= mask(bfv)
                    assert prod == mask(cv)
            for k in cA:
                prod = 0
                for bfv, _, is_int, i1, i2 in b_faces:
                    if not is_int and i2 == ('R', k):
                        prod ^= mask(bfv)
                assert prod == (mask(regions[k]) ^ mask(regions[a] & regions[b]))
        # Check E_{01} length and m(f)=3 on all L faces of color (0,1) meeting E_{01}
        e01 = regions[0] & regions[1]
        e01_faces = [fv for fv, cp, *_ in flist if cp == frozenset({0, 1}) and (fv & e01)]
        f23 = [fv for fv, cp, *_ in flist if cp == frozenset({2, 3})]
        assert len(e01) == L and len(e01_faces) == L
        for fv in e01_faces:
            assert len(fv) == 4 and len(fv & e01) == 1
            assert sum(1 for g in f23 if len(fv & g) % 2 == 1) == 3
        jensen_lb_e01 = L * (math.sqrt(13.0) - 3.0)
        # Check bulk cell degrees in G_{01} (6) and G_{02} (4)
        bulk_deg = {}
        for lbl, cA, cB in [("cubic", frozenset({0, 1}), frozenset({2, 3})), ("diamond", frozenset({0, 2}), frozenset({1, 3}))]:
            degs = Counter()
            for fv, cp, is_int, i1, i2 in flist:
                if cp == cB:
                    degs[i1] += 1
                    if is_int:
                        degs[i2] += 1
            b_degs = sorted({degs[ci] for ci, (_, col, cv) in enumerate(cells) if col in cA and len(cv) == 24})
            bulk_deg[lbl] = b_degs
        # Check exact face-count equality & anticommutation degree equality (self-duality)
        fc = {f"{min(c)}{max(c)}": sum(1 for _, cp, *_ in flist if cp == c) for c in COLORS}
        results["lattices"][str(n)] = {
            "ell": ell, "L": L, "n": n, "num_cells": nc, "num_faces": nf,
            "cell_weights": dict(sorted(Counter(len(cv) for _, _, cv in cells).items())),
            "face_counts": fc, "region_size": len(regions[0]),
            "bulk_coord": bulk_deg, "jensen_e01_lb": jensen_lb_e01,
        }
        print(f"[geom] ell={ell} L={L} n={n} #c={nc} #f={nf} bulk_coord={bulk_deg} E01_jensen_LB={jensen_lb_e01:.4f}")

    # 2. Exact spectral + Jensen LB + bimodal correlation + dressed string + polarization for ell=1,2,3 (n=15,65,175)
    for lvl in (0, 1, 2):
        vs, cells, flist, regions = build_tet(tet_M(lvl))
        n = len(vs)
        cmasks = [mask(cv) for _, _, cv in cells]
        # Ground states of the two inequivalent ideal types: (01,23) cubic & (02,13) diamond
        base = {}
        for c1 in COLORS:
            c2 = frozenset({0, 1, 2, 3}) - c1
            fA = [(fv, is_int, len(fv)) for fv, cp, is_int, *_ in flist if cp == c1]
            fB = [(fv, is_int, len(fv)) for fv, cp, is_int, *_ in flist if cp == c2]
            Am = [mask(fv) for fv, *_ in fA]
            Bm = [mask(fv) for fv, *_ in fB]
            r, _, _, At, Bt = decompose_ideal(cmasks, Am, Bm, [0] * len(cmasks))
            evals, evecs, diag, Al, Bl = solve_ideal(At, Bt, r, k_eigs=2)
            p2 = evecs[:, 0] ** 2
            # Verify Jensen lower bound on EVERY face!
            min_margin = 1e9
            b_exps = []
            bulk_sq_vecs = []
            for (sB, vm), (fv, is_int, sz) in zip(Bl, fB):
                m = sum((a & mask(fv)).bit_count() % 2 for a in Am)
                lb = 0.5 * (math.sqrt(m * m + 4.0) - m)
                bv = parity_vec(1 << r, vm)
                val = float(np.dot(p2, bv))
                assert val >= lb - 1e-8
                min_margin = min(min_margin, val - lb)
                b_exps.append((is_int, sz, val))
                if is_int and sz == 4:
                    bulk_sq_vecs.append(bv)
            d_int = np.round(diag).astype(int)
            p_all_plus = float(p2[d_int == len(Bm)].sum())
            mB = float(np.dot(p2, diag)) / len(Bm)
            mA = (evals[0] - len(Bm) * mB) / len(Am)
            std_mB = float(np.sqrt(np.dot(p2, (diag / len(Bm) - mB) ** 2)))
            var_ratio = None
            if bulk_sq_vecs:
                M_bv = np.array(bulk_sq_vecs)
                ms = M_bv @ p2
                tot_B = M_bv.sum(axis=0)
                mu_tot = float(np.dot(p2, tot_B))
                var_tot = float(np.dot(p2, (tot_B - mu_tot) ** 2))
                var_ind = float(np.sum(1.0 - ms ** 2))
                var_ratio = var_tot / var_ind
            base[(c1, c2)] = {
                "r": r, "E0": float(evals[0]), "E1": float(evals[1]),
                "gap": float(evals[0] - evals[1]),
                "mA": mA, "mB": mB, "p_all_plus": p_all_plus, "std_mB": std_mB,
                "var_ratio_bulk_sq": var_ratio, "min_jensen_margin": min_margin,
                "b_exps": [x[2] for x in b_exps],
                "Bm": Bm,
            }
        tot_E0 = sum(v["E0"] for v in base.values())
        # Single-cell excitation spectrum (reproducing Burton 1801.03243)
        cache = {}
        def sector_dE(flipped):
            csigns = [1 if i in flipped else 0 for i in range(len(cells))]
            dE = 0.0
            for c1 in COLORS:
                c2 = frozenset({0, 1, 2, 3}) - c1
                if not any(cells[ci][1] not in c2 for ci in flipped):
                    continue
                key = (c1, c2, tuple(sorted(ci for ci in flipped if cells[ci][1] not in c2)))
                if key not in cache:
                    Am = [mask(fv) for fv, cp, *_ in flist if cp == c1]
                    Bm = [mask(fv) for fv, cp, *_ in flist if cp == c2]
                    r, _, _, At, Bt = decompose_ideal(cmasks, Am, Bm, csigns)
                    ev, *_ = solve_ideal(At, Bt, r, k_eigs=1)
                    cache[key] = base[(c1, c2)]["E0"] - float(ev[0])
                dE += cache[key]
            return dE

        single_cells = {}
        for ci, (coord, col, cv) in enumerate(cells):
            sig = (len(cv), col < 2)
            # compute all unique eigenvalues by weight!
            dE = sector_dE({ci})
            single_cells.setdefault(str(len(cv)), set()).add(round(tot_E0 - dE, 6))
        single_cells = {k: sorted(v) for k, v in sorted(single_cells.items(), key=lambda x: int(x[0]))}
        min_gap_H00 = min(v["gap"] for v in base.values())
        min_gap_stab = tot_E0 - max(max(v) for v in single_cells.values())
        results["spectral"][str(n)] = {
            "lambda1_H00": tot_E0,
            "sum_r": sum(v["r"] for v in base.values()),
            "cubic_ideal": {k: base[(frozenset({0, 1}), frozenset({2, 3}))][k]
                            for k in ["r", "E0", "gap", "mA", "mB", "p_all_plus", "std_mB", "var_ratio_bulk_sq", "min_jensen_margin"]},
            "diamond_ideal": {k: base[(frozenset({0, 2}), frozenset({1, 3}))][k]
                              for k in ["r", "E0", "gap", "mA", "mB", "p_all_plus", "std_mB", "var_ratio_bulk_sq", "min_jensen_margin"]},
            "single_cell_lambda": single_cells,
            "gap_H00": min_gap_H00,
            "gap_single_stab": min_gap_stab,
        }
        print(f"[spec] n={n} lam1={tot_E0:.6f} sum_r={results['spectral'][str(n)]['sum_r']} "
              f"gap_H00={min_gap_H00:.6f} gap_stab={min_gap_stab:.6f} "
              f"cub_var_ratio={results['spectral'][str(n)]['cubic_ideal']['var_ratio_bulk_sq']}")

        # Step-by-step E_{01} dressed logical string
        e01 = sorted(regions[0] & regions[1], key=lambda vi: vs[vi])
        coords = np.array([vs[vi] for vi in e01], float)
        ctr = coords - coords.mean(axis=0)
        _, _, vt = np.linalg.svd(ctr)
        path = [e01[i] for i in np.argsort(ctr @ vt[0])]
        steps = []
        for k in range(1, len(path) + 1):
            pm = mask(path[:k])
            vc = [ci for ci, cm in enumerate(cmasks) if (pm & cm).bit_count() % 2 == 1]
            pauli_dE = 0.0
            for c1 in COLORS:
                c2 = frozenset({0, 1, 2, 3}) - c1
                for bm, eb in zip(base[(c1, c2)]["Bm"], base[(c1, c2)]["b_exps"]):
                    if (pm & bm).bit_count() % 2 == 1:
                        pauli_dE += 2.0 * eb
            sdE = sector_dE(set(vc)) if vc else 0.0
            steps.append({
                "k": k, "viol_cells": [(cells[ci][1], len(cells[ci][2])) for ci in vc],
                "pauli_dE": pauli_dE, "sector_dE": sdE,
            })
        results["dressed_string"][str(n)] = steps
        print(f"[str] n={n} L={len(path)}: final_pauli_dE={steps[-1]['pauli_dE']:.4f}, "
              f"max_pauli_dE={max(s['pauli_dE'] for s in steps):.4f}, "
              f"max_sector_dE={max(s['sector_dE'] for s in steps):.4f}")

        # Single-defect polarization of the cubic and diamond ideals at lvl=2 (n=175)
        if lvl == 2:
            pol = {}
            for lbl, cA, cB, test_sets in [
                ("diamond_02_13", frozenset({0, 2}), frozenset({1, 3}),
                 [("none", set()), ("c23_w24", {23}), ("c9_w18", {9}), ("c7_w8", {7}),
                  ("c23+c9", {23, 9}), ("c23+c7", {23, 7}), ("4_cells", {23, 9, 11, 27})]),
                ("cubic_23_01", frozenset({2, 3}), frozenset({0, 1}),
                 [("none", set()), ("c14_w24", {14}), ("c15_w18", {15}), ("c1_w12", {1}),
                  ("c0_w8", {0}), ("c14+c16", {14, 16})]),
            ]:
                Am = [mask(fv) for fv, cp, *_ in flist if cp == cA]
                Bm = [mask(fv) for fv, cp, *_ in flist if cp == cB]
                rows = []
                E_base = None
                for tag, fl in test_sets:
                    csigns = [1 if i in fl else 0 for i in range(len(cells))]
                    r, _, _, At, Bt = decompose_ideal(cmasks, Am, Bm, csigns)
                    ev, evecs, diag, _, _ = solve_ideal(At, Bt, r, k_eigs=2)
                    p2 = evecs[:, 0] ** 2
                    mB = float(np.dot(p2, diag)) / len(Bm)
                    mA = (float(ev[0]) - len(Bm) * mB) / len(Am)
                    d_int = np.round(diag).astype(int)
                    pap = float(p2[d_int == len(Bm)].sum())
                    if E_base is None:
                        E_base = float(ev[0])
                    rows.append({
                        "tag": tag, "dE": E_base - float(ev[0]), "gap": float(ev[0] - ev[1]),
                        "mA": mA, "mB": mB, "p_all_plus": pap,
                    })
                pol[lbl] = rows
            results["polarization"] = pol

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gcc_data.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Wrote {out_path} in {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()
