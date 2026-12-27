#!/usr/bin/env python3
"""
Exact diagonalization and finite-size scaling suite for PC-007347:
Effects of the nonadditive total-spin Casimir S^2 on eigenstate thermalization
in the SU(2)-symmetric extended Heisenberg chain (Patil & Rigol PRB 111, 205126, 2025):

  H = -sum_{i=1}^L S_i . S_{i+1} - lambda sum_{i=1}^L S_i . S_{i+2},   lambda = 3 (PBC).

Note: H = 2 * H_Noh (Noh et al., APL Quantum 3, 026103 / arXiv:2507.07249, lambda_Noh = 0.25),
so beta_PR = beta_Noh / 2 and Omega_PR = 2 * Omega_Noh.

The M=0 positive momenta 0<k<pi and both spin-inversion blocks are
diagonalized in the C=PK real basis. The archived analysis uses lambda=3.

Reproduction (see README.md for table verification):
  export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
  python3 su2_eth_ed.py --sizes 10 12 14 16 18 20 --ed-dir ./ed_cache --out-json ./ed_rerun.json
  python3 su2_eth_ed.py --analyze-only --ed-dir ./ed_cache --out-json ./ed_rerun.json
"""
import argparse
import glob
import json
import os
import time
from itertools import combinations
import numpy as np
import scipy.linalg as la
from scipy.sparse import csr_matrix
from sympy.physics.wigner import clebsch_gordan
from numba import njit


# =============================================================================
# 1. NUMBA SYMMETRY-ADAPTED REAL-SYMMETRIC (M=0, k, Z2, C=PK) ED ENGINE
# =============================================================================

@njit
def bitrev(x, L):
    r = 0
    for i in range(L):
        if (x >> i) & 1:
            r |= 1 << (L - 1 - i)
    return r


@njit
def canonical_TZ(s, L, mask):
    best = s
    best_d = 0
    best_p = 0
    cur = s
    for d in range(L):
        if cur < best:
            best = cur
            best_d = d
            best_p = 0
        cur = ((cur << 1) | (cur >> (L - 1))) & mask
    cur = s ^ mask
    for d in range(L):
        if cur < best:
            best = cur
            best_d = d
            best_p = 1
        cur = ((cur << 1) | (cur >> (L - 1))) & mask
    return best, best_d, best_p


@njit
def orbit_info(r, L, mask):
    R_T = L
    cur = ((r << 1) | (r >> (L - 1))) & mask
    for d in range(1, L + 1):
        if cur == r:
            R_T = d
            break
        cur = ((cur << 1) | (cur >> (L - 1))) & mask
    zr = r ^ mask
    d_Z = -1
    cur = r
    for d in range(R_T):
        if cur == zr:
            d_Z = d
            break
        cur = ((cur << 1) | (cur >> (L - 1))) & mask
    return R_T, d_Z


@njit
def enumerate_M0_reps(L):
    mask = (1 << L) - 1
    half = L // 2
    reps, RTs, dZs = [], [], []
    s = (1 << half) - 1
    limit = 1 << L
    while s < limit:
        rep, bd, bp = canonical_TZ(s, L, mask)
        if rep == s:
            R_T, d_Z = orbit_info(s, L, mask)
            reps.append(s)
            RTs.append(R_T)
            dZs.append(d_Z)
        c = s & -s
        r = s + c
        s = (((r ^ s) >> 2) // c) | r
    n = len(reps)
    out_r = np.empty(n, dtype=np.int64)
    out_rt = np.empty(n, dtype=np.int64)
    out_dz = np.empty(n, dtype=np.int64)
    for i in range(n):
        out_r[i] = reps[i]
        out_rt[i] = RTs[i]
        out_dz[i] = dZs[i]
    return out_r, out_rt, out_dz


@njit
def binary_search(arr, val):
    lo = 0
    hi = len(arr) - 1
    while lo <= hi:
        mid = (lo + hi) >> 1
        v = arr[mid]
        if v == val:
            return mid
        elif v < val:
            lo = mid + 1
        else:
            hi = mid - 1
    return -1


def build_sector_basis(L, n_k, z_val, reps, RTs, dZs):
    mask = (1 << L) - 1
    k = 2.0 * np.pi * n_k / L
    sel_idx, sel_norm = [], []
    for idx in range(len(reps)):
        rt = int(RTs[idx])
        dz = int(dZs[idx])
        if (n_k * rt) % L != 0:
            continue
        if dz == -1:
            sel_idx.append(idx)
            sel_norm.append(np.sqrt(2.0 * rt))
        else:
            phase = np.cos(k * dz)
            if 1.0 + z_val * phase > 0.5:
                sel_idx.append(idx)
                sel_norm.append(np.sqrt(float(rt)))
    sel_reps = reps[sel_idx]
    sel_norm = np.array(sel_norm, dtype=np.float64)
    dim = len(sel_reps)

    partner = np.empty(dim, dtype=np.int64)
    c_phase = np.empty(dim, dtype=np.complex128)
    for i in range(dim):
        pr = bitrev(int(sel_reps[i]), L)
        rp, d_to, p_to = canonical_TZ(pr, L, mask)
        j = binary_search(sel_reps, rp)
        assert j >= 0
        partner[i] = j
        c_phase[i] = np.exp(1j * k * d_to) * (z_val ** p_to)

    rows, cols, data = [], [], []
    col = 0
    inv_s2 = 1.0 / np.sqrt(2.0)
    for i in range(dim):
        j = partner[i]
        if j == i:
            phi = 0.5 * np.angle(c_phase[i])
            rows.append(i); cols.append(col); data.append(np.exp(1j * phi))
            col += 1
        elif i < j:
            rows.append(i); cols.append(col); data.append(inv_s2)
            rows.append(j); cols.append(col); data.append(inv_s2 * c_phase[i])
            col += 1
            rows.append(i); cols.append(col); data.append(-1j * inv_s2)
            rows.append(j); cols.append(col); data.append(1j * inv_s2 * c_phase[i])
            col += 1
    assert col == dim
    W = csr_matrix((np.array(data, dtype=np.complex128), (rows, cols)), shape=(dim, dim))
    return sel_reps, sel_norm, W


@njit
def build_bond_matrix_complex(L, n_k, z_val, sel_reps, sel_norm, dist, mode):
    dim = len(sel_reps)
    mask = (1 << L) - 1
    k = 2.0 * np.pi * n_k / L
    max_nnz = dim * (L + 2 if mode != 2 else (L * (L - 1)) // 2 + 2)
    rows = np.empty(max_nnz, dtype=np.int64)
    cols = np.empty(max_nnz, dtype=np.int64)
    vals = np.empty(max_nnz, dtype=np.complex128)
    ptr = 0
    for col in range(dim):
        s = sel_reps[col]
        norm_c = sel_norm[col]
        diag_val = 0.0
        if mode == 0 or mode == 1:
            for site in range(L):
                site2 = (site + dist) % L
                b1 = (s >> site) & 1
                b2 = (s >> site2) & 1
                if b1 == b2:
                    diag_val += 0.25 if mode == 0 else 0.5
                else:
                    if mode == 0:
                        diag_val -= 0.25
                        c_off = 0.5
                    else:
                        diag_val -= 0.5
                        c_off = -0.5
                    s_new = s ^ ((1 << site) | (1 << site2))
                    rep, d_to, p_to = canonical_TZ(s_new, L, mask)
                    row = binary_search(sel_reps, rep)
                    if row >= 0:
                        ph = np.exp(1j * k * d_to) * (1.0 if (p_to == 0 or z_val == 1) else -1.0)
                        rows[ptr] = row; cols[ptr] = col
                        vals[ptr] = c_off * (norm_c / sel_norm[row]) * ph
                        ptr += 1
        elif mode == 2:
            diag_val += 0.75 * L
            for i1 in range(L):
                b1 = (s >> i1) & 1
                for i2 in range(i1 + 1, L):
                    b2 = (s >> i2) & 1
                    if b1 == b2:
                        diag_val += 0.5
                    else:
                        diag_val -= 0.5
                        s_new = s ^ ((1 << i1) | (1 << i2))
                        rep, d_to, p_to = canonical_TZ(s_new, L, mask)
                        row = binary_search(sel_reps, rep)
                        if row >= 0:
                            ph = np.exp(1j * k * d_to) * (1.0 if (p_to == 0 or z_val == 1) else -1.0)
                            rows[ptr] = row; cols[ptr] = col
                            vals[ptr] = (norm_c / sel_norm[row]) * ph
                            ptr += 1
        rows[ptr] = col; cols[ptr] = col; vals[ptr] = diag_val
        ptr += 1
    return rows[:ptr], cols[:ptr], vals[:ptr]


@njit
def build_T4_matrix_complex(L, n_k, z_val, sel_reps, sel_norm):
    dim = len(sel_reps)
    mask = (1 << L) - 1
    k = 2.0 * np.pi * n_k / L
    p1 = np.array([1, 2, 4, 8], dtype=np.int64)
    p2 = np.array([3, 5, 6, 9, 10, 12], dtype=np.int64)
    p3 = np.array([7, 11, 13, 14], dtype=np.int64)
    max_nnz = dim * (6 * L + 2)
    rows = np.empty(max_nnz, dtype=np.int64)
    cols = np.empty(max_nnz, dtype=np.int64)
    vals = np.empty(max_nnz, dtype=np.complex128)
    ptr = 0
    for col in range(dim):
        s = sel_reps[col]
        norm_c = sel_norm[col]
        diag_val = 0.0
        for site in range(L):
            i0 = site; i1 = (site + 1) % L; i2 = (site + 2) % L; i3 = (site + 3) % L
            pat = (((s >> i0) & 1) | (((s >> i1) & 1) << 1) |
                   (((s >> i2) & 1) << 2) | (((s >> i3) & 1) << 3))
            pc = (pat & 1) + ((pat >> 1) & 1) + ((pat >> 2) & 1) + ((pat >> 3) & 1)
            if pc == 0 or pc == 4:
                diag_val += 1.0
            else:
                if pc == 1:
                    targets = p1; sgn = -1.0
                elif pc == 2:
                    targets = p2; sgn = 1.0
                else:
                    targets = p3; sgn = -1.0
                s_base = s & ~((1 << i0) | (1 << i1) | (1 << i2) | (1 << i3))
                for t_idx in range(len(targets)):
                    tp = targets[t_idx]
                    if tp == pat:
                        diag_val += sgn
                    else:
                        s_new = s_base
                        if tp & 1: s_new |= (1 << i0)
                        if tp & 2: s_new |= (1 << i1)
                        if tp & 4: s_new |= (1 << i2)
                        if tp & 8: s_new |= (1 << i3)
                        rep, d_to, p_to = canonical_TZ(s_new, L, mask)
                        row = binary_search(sel_reps, rep)
                        if row >= 0:
                            ph = np.exp(1j * k * d_to) * (1.0 if (p_to == 0 or z_val == 1) else -1.0)
                            rows[ptr] = row; cols[ptr] = col
                            vals[ptr] = sgn * (norm_c / sel_norm[row]) * ph
                            ptr += 1
        rows[ptr] = col; cols[ptr] = col; vals[ptr] = diag_val
        ptr += 1
    return rows[:ptr], cols[:ptr], vals[:ptr]


@njit
def build_V1_matrix_complex(L, n_k, z_row, sel_reps_row, sel_norm_row, sel_reps_col, sel_norm_col):
    dim_col = len(sel_reps_col)
    mask = (1 << L) - 1
    k = 2.0 * np.pi * n_k / L
    max_nnz = dim_col * (3 * L + 2)
    rows = np.empty(max_nnz, dtype=np.int64)
    cols = np.empty(max_nnz, dtype=np.int64)
    vals = np.empty(max_nnz, dtype=np.complex128)
    ptr = 0
    for col in range(dim_col):
        s = sel_reps_col[col]
        norm_c = sel_norm_col[col]
        diag_val = 0.0
        for site in range(L):
            i0 = site; i1 = (site + 1) % L; i2 = (site + 2) % L
            b0 = (s >> i0) & 1; b1 = (s >> i1) & 1; b2 = (s >> i2) & 1
            sz0 = 0.5 if b0 else -0.5
            sz2 = 0.5 if b2 else -0.5
            if b0 == b1:
                diag_val += 0.25 * sz2
            else:
                diag_val -= 0.25 * sz2
                s_new = s ^ ((1 << i0) | (1 << i1))
                rep, d_to, p_to = canonical_TZ(s_new, L, mask)
                row = binary_search(sel_reps_row, rep)
                if row >= 0:
                    ph = np.exp(1j * k * d_to) * (1.0 if (p_to == 0 or z_row == 1) else -1.0)
                    rows[ptr] = row; cols[ptr] = col
                    vals[ptr] = (0.5 * sz2) * (norm_c / sel_norm_row[row]) * ph
                    ptr += 1
            if b1 == b2:
                diag_val += sz0 * 0.25
            else:
                diag_val -= sz0 * 0.25
                s_new = s ^ ((1 << i1) | (1 << i2))
                rep, d_to, p_to = canonical_TZ(s_new, L, mask)
                row = binary_search(sel_reps_row, rep)
                if row >= 0:
                    ph = np.exp(1j * k * d_to) * (1.0 if (p_to == 0 or z_row == 1) else -1.0)
                    rows[ptr] = row; cols[ptr] = col
                    vals[ptr] = (0.5 * sz0) * (norm_c / sel_norm_row[row]) * ph
                    ptr += 1
        if abs(diag_val) > 1e-15:
            row = binary_search(sel_reps_row, s)
            if row >= 0:
                rows[ptr] = row; cols[ptr] = col
                vals[ptr] = diag_val * (norm_c / sel_norm_row[row])
                ptr += 1
    return rows[:ptr], cols[:ptr], vals[:ptr]


@njit
def accumulate_offdiag_bins(O_sub, Ea, Eb, E0_bar, L, w_edges, ebar_cut):
    na = len(Ea); nb = len(Eb); nbins = len(w_edges) - 1
    wmin = w_edges[0]; dw = w_edges[1] - w_edges[0]
    cnt = np.zeros(nbins, dtype=np.int64)
    s1 = np.zeros(nbins, dtype=np.float64)
    s2 = np.zeros(nbins, dtype=np.float64)
    s4 = np.zeros(nbins, dtype=np.float64)
    same = (na == nb) and (np.abs(Ea[0] - Eb[0]) < 1e-12) and (np.abs(Ea[-1] - Eb[-1]) < 1e-12)
    e_cut = ebar_cut * L
    for i in range(na):
        ei = Ea[i]
        for j in range(nb):
            if same and i == j:
                continue
            ej = Eb[j]
            if np.abs(0.5 * (ei + ej) - E0_bar) > e_cut:
                continue
            b = int(np.floor((ej - ei - wmin) / dw))
            if 0 <= b < nbins:
                v = np.abs(O_sub[j, i]); v2 = v * v
                cnt[b] += 1; s1[b] += v; s2[b] += v2; s4[b] += v2 * v2
    return cnt, s1, s2, s4


@njit
def compute_kms_correlators(O_sub, Ea, Eb, idx_alpha, om_grid, d_om, same_sector):
    n_a = len(idx_alpha); n_om = len(om_grid); nb = len(Eb)
    out = np.zeros((n_a, n_om), dtype=np.float64)
    half_d = 0.5 * d_om; pref = 2.0 * np.pi / d_om
    for ia in range(n_a):
        a = idx_alpha[ia]; ea = Ea[a]
        for io in range(n_om):
            lo_e = ea + om_grid[io] - half_d
            hi_e = ea + om_grid[io] + half_d
            lo = 0; hi = nb
            while lo < hi:
                mid = (lo + hi) >> 1
                if Eb[mid] < lo_e:
                    lo = mid + 1
                else:
                    hi = mid
            j = lo; acc = 0.0
            while j < nb and Eb[j] < hi_e:
                if not (same_sector and j == a):
                    v = O_sub[j, a]; acc += v * v
                j += 1
            out[ia, io] = pref * acc
    return out


def resolve_spin_exact(evals, evecs, S2_sparse):
    s2_exp = np.sum(evecs * (S2_sparse @ evecs), axis=0)
    S_int = np.round((-1.0 + np.sqrt(np.maximum(0.0, 1.0 + 4.0 * s2_exp))) / 2.0).astype(int)
    err = np.abs(s2_exp - S_int * (S_int + 1))
    bad = np.where(err > 1e-6)[0]
    if len(bad) > 0:
        visited = set()
        for idx in bad:
            if idx in visited:
                continue
            cluster = np.where(np.abs(evals - evals[idx]) < 1e-6)[0]
            for c in cluster:
                visited.add(int(c))
            Vc = evecs[:, cluster]
            S2_sub = Vc.T @ (S2_sparse @ Vc)
            S2_sub = 0.5 * (S2_sub + S2_sub.T)
            _, s2u = la.eigh(S2_sub)
            evecs[:, cluster] = Vc @ s2u
        s2_exp = np.sum(evecs * (S2_sparse @ evecs), axis=0)
        S_int = np.round((-1.0 + np.sqrt(np.maximum(0.0, 1.0 + 4.0 * s2_exp))) / 2.0).astype(int)
        err = np.abs(s2_exp - S_int * (S_int + 1))
    max_err = float(np.max(err))
    assert max_err < 1e-6, f"Spin resolution error {max_err}"
    return S_int, evecs, max_err


def run_ed_for_L(L, lam=3.0, out_dir="./ed_cache", momentum=None, destination=None):
    os.makedirs(out_dir, exist_ok=True)
    t0 = time.time()
    reps, RTs, dZs = enumerate_M0_reps(L)
    nk_list = list(range(1, L // 2)) if momentum is None else [momentum]
    w_edges = np.linspace(-20.0, 20.0, 161)
    om_pos = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0], dtype=np.float64)
    om_grid = np.concatenate([-om_pos[::-1], om_pos])
    d_om_kms = 1.0
    betas_PR = [0.0, 0.1]
    dE_kms = 0.8

    diag_records = []
    offdiag_data = {}
    kms_raw = {}
    print(f"\n[ED] L={L}, lambda={lam}, n_k={nk_list}", flush=True)
    for n_k in nk_list:
        tk0 = time.time()
        sec = {}
        for z_val in [+1, -1]:
            sr, sn, W = build_sector_basis(L, n_k, z_val, reps, RTs, dZs)
            dim = len(sr)
            r1, c1, v1 = build_bond_matrix_complex(L, n_k, z_val, sr, sn, 1, 0)
            r2, c2, v2 = build_bond_matrix_complex(L, n_k, z_val, sr, sn, 2, 0)
            rB, cB, vB = build_bond_matrix_complex(L, n_k, z_val, sr, sn, 1, 1)
            rS, cS, vS = build_bond_matrix_complex(L, n_k, z_val, sr, sn, 0, 2)
            r4, c4, v4 = build_T4_matrix_complex(L, n_k, z_val, sr, sn)
            H1_c = csr_matrix((v1, (r1, c1)), shape=(dim, dim))
            H2_c = csr_matrix((v2, (r2, c2)), shape=(dim, dim))
            H_c = -(H1_c + lam * H2_c)
            A_c = -H1_c / np.sqrt(3.0 * L)
            B_c = csr_matrix((vB, (rB, cB)), shape=(dim, dim)) / np.sqrt(6.0 * L)
            T4_c = csr_matrix((v4, (r4, c4)), shape=(dim, dim)) / np.sqrt(70.0 * L)
            S2_c = csr_matrix((vS, (rS, cS)), shape=(dim, dim))
            Wt = W.conj().T
            H_r = (Wt @ H_c @ W).toarray().real
            H_r = 0.5 * (H_r + H_r.T)
            A_r = (Wt @ A_c @ W).real.tocsr()
            B_r = (Wt @ B_c @ W).real.tocsr()
            T4_r = (Wt @ T4_c @ W).real.tocsr()
            S2_r = (Wt @ S2_c @ W).real.tocsr()
            evals, evecs = la.eigh(H_r, driver='evd')
            S_int, evecs, s2_err = resolve_spin_exact(evals, evecs, S2_r)
            S_indices = {int(sv): np.where(S_int == sv)[0] for sv in sorted(set(S_int))}
            sec[z_val] = {
                'sr': sr, 'sn': sn, 'W': W, 'dim': dim,
                'evals': evals, 'evecs': evecs, 'S_indices': S_indices,
                'A': A_r, 'B': B_r, 'T4': T4_r, 's2_err': s2_err
            }
        rV, cV, vV = build_V1_matrix_complex(L, n_k, -1, sec[-1]['sr'], sec[-1]['sn'], sec[+1]['sr'], sec[+1]['sn'])
        V1_c = csr_matrix((vV, (rV, cV)), shape=(sec[-1]['dim'], sec[+1]['dim'])) / np.sqrt(float(L))
        V1_r = (sec[-1]['W'].conj().T @ V1_c @ sec[+1]['W']).real.tocsr()

        S_map = {}
        for z_val in [+1, -1]:
            ev = sec[z_val]['evals']; vc = sec[z_val]['evecs']
            for sv, idx in sec[z_val]['S_indices'].items():
                Es = ev[idx]; Vs = vc[:, idx]
                E_cans = []
                for b in betas_PR:
                    if b == 0.0:
                        E_cans.append(float(np.mean(Es)))
                    else:
                        lw = -b * (Es - Es[0])
                        w = np.exp(lw - np.max(lw))
                        E_cans.append(float(np.sum(w * Es) / np.sum(w)))
                A_d = np.sum(Vs * (sec[z_val]['A'] @ Vs), axis=0)
                B_d = np.sum(Vs * (sec[z_val]['B'] @ Vs), axis=0)
                T4_d = np.sum(Vs * (sec[z_val]['T4'] @ Vs), axis=0)
                S_map[sv] = {'z': z_val, 'E': Es, 'V': Vs, 'E_cans': E_cans}
                diag_records.append({'nk': n_k, 'S': sv, 'E': Es, 'A': A_d, 'B': B_d, 'T4': T4_d})

        for sa in sorted(S_map.keys()):
            ia = S_map[sa]; za = ia['z']; Ea = ia['E']; Va = ia['V']; Da = len(Ea)
            if Da < 2:
                continue
            A_Va = sec[za]['A'] @ Va
            B_Va = sec[za]['B'] @ Va
            T4_Va = sec[za]['T4'] @ Va
            V1_Va = (V1_r @ Va) if za == +1 else (V1_r.T @ Va)
            alpha_wins = [np.where(np.abs(Ea - ia['E_cans'][bi]) <= 0.5 * dE_kms)[0] for bi in range(len(betas_PR))]
            for op_name, O_Va, dss in [('A', A_Va, [0]), ('B', B_Va, [-2, 0, 2]),
                                       ('T4', T4_Va, [-4, -2, 0, 2, 4]), ('V1', V1_Va, [-1, 1])]:
                for ds in dss:
                    sb = sa + ds
                    if sb not in S_map:
                        continue
                    ib = S_map[sb]; Eb = ib['E']; Vb = ib['V']; Db = len(Eb)
                    if Db < 2:
                        continue
                    O_sub = Vb.T @ O_Va
                    if ds >= 0:
                        O2 = O_sub * O_sub
                        if ds == 0:
                            np.fill_diagonal(O2, 0.0)
                        M0 = float(np.sum(O2))
                        sr_ = np.sum(O2, axis=1); sc_ = np.sum(O2, axis=0)
                        M1 = float(np.dot(Eb, sr_) - np.dot(Ea, sc_))
                        M2 = float(np.dot(Eb * Eb, sr_) + np.dot(Ea * Ea, sc_) - 2.0 * np.dot(Eb, O2 @ Ea))
                        E0_bar = 0.5 * (ia['E_cans'][0] + ib['E_cans'][0])
                        cnt, s1, s2, s4 = accumulate_offdiag_bins(O_sub, Ea, Eb, E0_bar, float(L), w_edges, 0.05)
                        offdiag_data.setdefault((op_name, sa, sb), []).append({
                            'nk': n_k, 'Da': Da, 'Db': Db, 'M0': M0, 'M1': M1, 'M2': M2,
                            'cnt': cnt, 's1': s1, 's2': s2, 's4': s4
                        })
                    for bi in range(len(betas_PR)):
                        idx_a = alpha_wins[bi]
                        if len(idx_a) == 0:
                            continue
                        C_arr = compute_kms_correlators(O_sub, Ea, Eb, idx_a, om_grid, d_om_kms, ds == 0)
                        kms_raw.setdefault((bi, op_name, sa, ds), []).append((n_k, C_arr, Ea[idx_a]))
        print(f"  n_k={n_k}/{L//2-1} dims=({sec[+1]['dim']},{sec[-1]['dim']}) s2_err=({sec[+1]['s2_err']:.1e},{sec[-1]['s2_err']:.1e}) {time.time()-tk0:.1f}s", flush=True)

    save_dict = {
        'L': np.array([L]), 'lam': np.array([lam]), 'w_edges': w_edges,
        'om_grid': om_grid, 'd_om_kms': np.array([d_om_kms]),
        'betas_PR': np.array(betas_PR), 'dE_kms': np.array([dE_kms]),
    }
    for rec in diag_records:
        nk, sv = rec['nk'], rec['S']
        save_dict[f"diag_E_k{nk}_S{sv}"] = rec['E']
        save_dict[f"diag_A_k{nk}_S{sv}"] = rec['A']
        save_dict[f"diag_B_k{nk}_S{sv}"] = rec['B']
        save_dict[f"diag_T4_k{nk}_S{sv}"] = rec['T4']
    for (op, sa, sb), lst in offdiag_data.items():
        for d in lst:
            pref = f"od_{op}_S{sa}_Sp{sb}_k{d['nk']}"
            save_dict[pref + "_meta"] = np.array([d['Da'], d['Db'], d['M0'], d['M1'], d['M2']])
            save_dict[pref + "_cnt"] = d['cnt']
            save_dict[pref + "_s1"] = d['s1']
            save_dict[pref + "_s2"] = d['s2']
            save_dict[pref + "_s4"] = d['s4']
    for (bi, op, sa, ds), lst in kms_raw.items():
        ds_str = f"p{ds}" if ds >= 0 else f"m{-ds}"
        for nk, C_arr, Ea in lst:
            pref = f"kms_b{bi}_{op}_S{sa}_d{ds_str}_k{nk}"
            save_dict[pref + "_C"] = C_arr.astype(np.float32)
            save_dict[pref + "_E"] = Ea.astype(np.float64)
    out_path = destination or os.path.join(out_dir, f"ed_L{L}.npz")
    np.savez_compressed(out_path, **save_dict)
    print(f"Saved {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB) in {time.time()-t0:.1f}s.", flush=True)


# =============================================================================
# 2. COMPLETE FINITE-SIZE SCALING ANALYSIS WITH ERROR BARS
# =============================================================================

_CG_CACHE = {}


def cg_val(S1, k, S2):
    key = (int(S1), int(k), int(S2))
    if key not in _CG_CACHE:
        if S1 < 0 or S2 < 0 or abs(S1 - S2) > k or (S1 + S2 + k) % 2 != 0:
            _CG_CACHE[key] = 0.0
        else:
            _CG_CACHE[key] = float(clebsch_gordan(S1, k, S2, 0, 0, 0))
    return _CG_CACHE[key]


def C_cg_prod(S, ds, k):
    return cg_val(S + ds, k, S) * cg_val(S, k, S + ds)


def exact_DOS_log(E_all_S, E_query, sigma_E=None):
    """Log of a Gaussian-smoothed multiplet DOS from the ED levels."""
    n = len(E_all_S)
    if n < 5 or E_query < np.min(E_all_S) - 0.5 or E_query > np.max(E_all_S) + 0.5:
        return np.nan
    std = np.std(E_all_S)
    if sigma_E is None:
        sigma_E = max(0.35, min(1.0, 1.06 * std * (n ** (-0.2))))
    diff = (E_query - E_all_S) / sigma_E
    m = np.min(diff * diff)
    val = np.sum(np.exp(-0.5 * (diff * diff - m)))
    return float(-0.5 * m + np.log(val) - 0.5 * np.log(2.0 * np.pi * sigma_E * sigma_E))


def get_pooled_spectra(d, L):
    nk_list = list(range(1, L // 2))
    spec = {}
    inv_rtL = 1.0 / np.sqrt(float(L))
    for S in range(0, L // 2 + 1):
        Es, As, Bs, T4s = [], [], [], []
        per_nk = {}
        for nk in nk_list:
            key = f"diag_E_k{nk}_S{S}"
            if key in d:
                e = d[key]
                a = d[f"diag_A_k{nk}_S{S}"] * inv_rtL
                b = d[f"diag_B_k{nk}_S{S}"] * inv_rtL
                t4 = d[f"diag_T4_k{nk}_S{S}"] * inv_rtL
                Es.append(e); As.append(a); Bs.append(b); T4s.append(t4)
                per_nk[nk] = (e, a, b, t4)
        if Es:
            spec[S] = {
                'E': np.concatenate(Es), 'A': np.concatenate(As),
                'B': np.concatenate(Bs), 'T4': np.concatenate(T4s),
                'per_nk': per_nk, 'n_k_cnt': len(per_nk)
            }
    return spec


def fit_power_law(Ls_arr, vals, errs=None):
    """Weighted log-log fit |val| = c * L^(-alpha). Returns (alpha, alpha_se, c, n_pts)."""
    Ls_arr = np.asarray(Ls_arr, dtype=float)
    vals = np.abs(np.asarray(vals, dtype=float))
    mask = np.isfinite(vals) & (vals > 0)
    if errs is not None:
        errs = np.asarray(errs, dtype=float)
        mask &= np.isfinite(errs) & (errs > 0)
    n = int(np.sum(mask))
    if n < 2:
        return None
    x = np.log(Ls_arr[mask])
    y = np.log(vals[mask])
    if errs is not None:
        w = 1.0 / np.maximum(errs[mask] / vals[mask], 1e-6) ** 2
    else:
        w = np.ones_like(x)
    W = np.sum(w)
    xm = np.sum(w * x) / W
    ym = np.sum(w * y) / W
    Sxx = np.sum(w * (x - xm) ** 2)
    Sxy = np.sum(w * (x - xm) * (y - ym))
    slope = Sxy / Sxx
    intercept = ym - slope * xm
    if n > 2:
        resid = y - (intercept + slope * x)
        chi2 = np.sum(w * resid ** 2) / (n - 2)
        se = np.sqrt(max(1.0, chi2) / Sxx) if errs is not None else np.sqrt(chi2 / Sxx)
    else:
        se = np.sqrt(1.0 / Sxx) if errs is not None else np.nan
    return {"alpha": float(-slope), "alpha_se": float(se), "prefactor": float(np.exp(intercept)), "n_pts": n}


def json_values(x):
    """Encode unavailable diagnostics as null (including short runs with too few sizes)."""
    if isinstance(x, dict):
        return {key: json_values(v) for key, v in x.items()}
    if isinstance(x, list):
        return [json_values(v) for v in x]
    if isinstance(x, (float, np.floating)) and np.isnan(x):
        return None
    return x


def analyze_all(ed_dir, out_json=None):
    files = sorted(glob.glob(os.path.join(ed_dir, "ed_L*.npz")),
                   key=lambda p: int(os.path.basename(p).split("L")[1].split(".")[0]))
    datasets = {int(np.load(f)['L'][0]): np.load(f) for f in files}
    Ls = sorted(datasets.keys())
    print(f"Loaded ED datasets: L = {Ls}")
    specs = {L: get_pooled_spectra(datasets[L], L) for L in Ls}
    summary = {"Ls": Ls, "lambda": 3.0}

    # --- 1. DIAGONAL ETH & MURTHY ET AL. O(L^-1/2) TEST ---
    print("\n" + "=" * 90)
    print("1. DIAGONAL ETH & MURTHY ET AL. M=0 THERMALIZATION SCALING")
    print("=" * 90)
    diag_out = {}
    for beta_PR in [0.0, 0.1]:
        rows = []
        print(f"\n  [beta_PR = {beta_PR} (beta_Noh = {2*beta_PR})]")
        print(f"  {'L':>3} | {'|dA_Murthy|':>12} {'L*|dA|':>8} | {'T2(S=rtL)':>12} {'L*T2':>8} | {'T2(S=2)':>12} {'L^2*T2':>8} | {'T2(S=L/4)':>11} | {'T4(S=rtL)':>12}")
        for L in Ls:
            spec = specs[L]
            E_min = min(np.min(spec[s]['E']) for s in spec)
            num_A, den_Z = 0.0, 0.0
            T0, T2, T4 = {}, {}, {}
            for sv, sd in spec.items():
                E = sd['E']
                w = np.exp(-beta_PR * (E - E_min))
                Zs = np.sum(w)
                T0[sv] = float(np.sum(w * sd['A']) / Zs)
                bm = float(np.sum(w * sd['B']) / Zs)
                t4m = float(np.sum(w * sd['T4']) / Zs)
                cg2 = cg_val(sv, 2, sv); cg4 = cg_val(sv, 4, sv)
                T2[sv] = bm / cg2 if abs(cg2) > 1e-12 else np.nan
                T4[sv] = t4m / cg4 if abs(cg4) > 1e-12 else np.nan
                num_A += (2 * sv + 1) * np.sum(w * sd['A'])
                den_Z += (2 * sv + 1) * Zs
            dA = abs(num_A / den_Z - T0[0])
            st = np.sqrt(L)
            s_lo, s_hi = int(np.floor(st)), int(np.ceil(st))
            if s_lo == s_hi:
                t2_typ = T2[s_lo]
                t4_typ = T4.get(s_lo, np.nan)
            else:
                x0, x1, xt = s_lo * (s_lo + 1), s_hi * (s_hi + 1), st * (st + 1)
                t2_typ = T2[s_lo] + (T2[s_hi] - T2[s_lo]) * (xt - x0) / (x1 - x0)
                if np.isfinite(T4.get(s_lo, np.nan)) and np.isfinite(T4.get(s_hi, np.nan)):
                    t4_typ = T4[s_lo] + (T4[s_hi] - T4[s_lo]) * ((xt - x0) / (x1 - x0)) ** 2
                else:
                    t4_typ = np.nan
            t2_s2 = T2.get(2, np.nan)
            t2_ext = T2.get(L // 4, np.nan)
            rows.append({
                "L": L, "dA_murthy": dA, "T2_sqrtL": t2_typ,
                "T2_S2": t2_s2, "T2_L4": t2_ext, "T4_sqrtL": t4_typ
            })
            print(f"  {L:3d} | {dA:12.5e} {L*dA:8.4f} | {t2_typ:12.5e} {L*t2_typ:8.4f} | {t2_s2:12.5e} {L*L*t2_s2:8.3f} | {t2_ext:11.5e} | {t4_typ:+12.5e}")
        r12 = [r for r in rows if r["L"] >= 12]
        fit_dA = fit_power_law([r["L"] for r in r12], [r["dA_murthy"] for r in r12])
        fit_T2_rt = fit_power_law([r["L"] for r in r12], [r["T2_sqrtL"] for r in r12])
        fit_T2_s2 = fit_power_law([r["L"] for r in r12], [r["T2_S2"] for r in r12])
        if fit_dA:
            print(f"  FSS (L>=12): |dA_Murthy| ~ L^(-{fit_dA['alpha']:.3f} +/- {fit_dA['alpha_se']:.3f}) [leading-power benchmark: 1.000]")
        if fit_T2_rt:
            print(f"               T2(S=rtL)   ~ L^(-{fit_T2_rt['alpha']:.3f} +/- {fit_T2_rt['alpha_se']:.3f}) [leading-power benchmark: 1.000]")
        if fit_T2_s2:
            print(f"               T2(S=2)     ~ L^(-{fit_T2_s2['alpha']:.3f} +/- {fit_T2_s2['alpha_se']:.3f}) [leading-power benchmark: 2.000]")
        diag_out[f"beta={beta_PR}"] = {"rows": rows, "fit_dA": fit_dA, "fit_T2_sqrtL": fit_T2_rt, "fit_T2_S2": fit_T2_s2}

    # --- 1b. DIAGONAL FLUCTUATIONS & RMT VARIANCE RATIO sigma_diag^2 / sigma_off^2(w->0) ---
    print("\n--- 1b. Diagonal ETH Fluctuations & GOE Ratio sigma_diag^2 / sigma_off^2(w->0) ---")
    rmt_rows = []
    for op_name, S_low in [('A', 0), ('B', 1)]:
        print(f"\n  Observable {op_name}_PR:")
        print(f"  {'L':>3} {'Regime':>10} {'S':>2} {'D_k':>7} {'D_DOS':>8} | {'sigma_diag':>11} {'+/-':>9} | {'sig*rt(L*DOS)':>13} | {'sig_d^2/sig_o^2':>15} {'+/-':>7}")
        for L in Ls:
            if L < 14:
                continue
            d = datasets[L]; spec = specs[L]
            w_edges = d['w_edges']; w_cent = 0.5 * (w_edges[:-1] + w_edges[1:])
            # Low-frequency off-diagonal bin: |w| <= 0.5 (first 2 positive/negative bins near w=0!)
            low_m = np.abs(w_cent) <= 0.5
            S_sqrt = max(S_low, int(round(L ** 0.5)))
            S_ext = max(S_low, L // 4)
            seen = set()
            for reg_name, Sv in [("S=O(1)", S_low), ("S~sqrt(L)", S_sqrt), ("S=L/4", S_ext)]:
                if Sv not in spec:
                    continue
                sigs, rescs, ratios, dks, doss = [], [], [], [], []
                for nk, (e, a, b, t4) in spec[Sv]['per_nk'].items():
                    O_arr = a if op_name == 'A' else b
                    n = len(e)
                    if n < 25:
                        continue
                    i0, i1 = int(0.30 * n), int(0.70 * n)
                    hw = max(6, min(25, n // 10))
                    res = []
                    for idx in range(i0, i1):
                        lo = max(0, idx - hw); hi = min(n, idx + hw + 1)
                        ew = e[lo:hi]; ow = O_arr[lo:hi]
                        xm = np.mean(ew); ym = np.mean(ow); dx = ew - xm
                        den = np.dot(dx, dx)
                        sl = np.dot(dx, ow - ym) / den if den > 1e-14 else 0.0
                        res.append(O_arr[idx] - (ym + sl * (e[idx] - xm)))
                    res = np.array(res)
                    sig2 = float(np.mean(res * res))
                    d_dos = (i1 - i0) / (e[i1] - e[i0])
                    sigs.append(np.sqrt(sig2))
                    rescs.append(np.sqrt(sig2 * L * d_dos))
                    dks.append(n); doss.append(d_dos)
                    # Off-diagonal variance at w -> 0 (recall stored od_s2 has 1/sqrt(L), so divide by L to match 1/L!)
                    pref = f"od_{op_name}_S{Sv}_Sp{Sv}_k{nk}"
                    if pref + "_cnt" in d:
                        c_lo = d[pref + "_cnt"][low_m]
                        s2_lo = d[pref + "_s2"][low_m]
                        if np.sum(c_lo) >= 20:
                            var_off = (np.sum(s2_lo) / np.sum(c_lo)) / float(L)
                            if var_off > 0:
                                ratios.append(sig2 / var_off)
                if sigs:
                    rm = float(np.mean(ratios)) if ratios else np.nan
                    rse = float(np.std(ratios) / np.sqrt(len(ratios))) if len(ratios) > 1 else np.nan
                    row = {
                        "op": op_name, "L": L, "regime": reg_name, "S": Sv,
                        "D_k": float(np.mean(dks)), "D_DOS": float(np.mean(doss)),
                        "sigma_diag": float(np.mean(sigs)), "sigma_diag_se": float(np.std(sigs) / np.sqrt(len(sigs))),
                        "rescaled": float(np.mean(rescs)), "rmt_ratio": rm, "rmt_ratio_se": rse
                    }
                    rmt_rows.append(row)
                    print(f"  {L:3d} {reg_name:>10} {Sv:2d} {row['D_k']:7.1f} {row['D_DOS']:8.2f} | "
                          f"{row['sigma_diag']:11.4e} {row['sigma_diag_se']:9.2e} | {row['rescaled']:13.5f} | {rm:15.3f} {rse:7.3f}")
    diag_out["rmt_and_fluctuations"] = rmt_rows
    summary["diagonal_eth"] = diag_out

    # --- 2. OFF-DIAGONAL ETH: VARIANCE, FIRST MOMENT, & GAUSSIANITY (GAMMA_O & KURTOSIS) ---
    print("\n" + "=" * 90)
    print("2. OFF-DIAGONAL ETH: GAUSSIANITY (Gamma_O - pi/2, Excess Kurtosis kappa_4) & MOMENTS")
    print("=" * 90)
    offdiag_out = {}
    for op_name, ds_list in [('A', [0]), ('B', [0, 2]), ('T4', [2]), ('V1', [1])]:
        for ds in ds_list:
            key = f"{op_name}_ds{ds}"
            rows = []
            print(f"\n  [Operator {op_name}, dS=+{ds}, bulk w_PR in [1.0, 8.0], bin-normalized]")
            print(f"  {'L':>3} {'Regime':>10} {'(S,Sp)':>7} {'N_pairs':>10} | {'Gamma-pi/2':>11} {'+/-':>8} | {'kappa4':>11} {'+/-':>8} | {'M0/rtDD':>9} {'<Om>/dE0':>9}")
            for L in Ls:
                if L < 14:
                    continue
                d = datasets[L]
                w_edges = d['w_edges']; w_cent = 0.5 * (w_edges[:-1] + w_edges[1:])
                bin_mask = (w_cent >= 1.0) & (w_cent <= 8.0)
                S_low = 0 if op_name in ('A', 'V1') or (op_name == 'B' and ds == 2) else (1 if op_name == 'B' else 2)
                S_sqrt = max(S_low, int(round(L ** 0.5)))
                S_ext = max(S_low, L // 4)
                for reg_name, sa in [("S=O(1)", S_low), ("S~sqrt(L)", S_sqrt), ("S=L/4", S_ext)]:
                    sb = sa + ds
                    if sb > L // 2:
                        continue
                    gam_k, kap_k, m0_k, om_k = [], [], [], []
                    tot_pairs = 0
                    for nk in range(1, L // 2):
                        pref = f"od_{op_name}_S{sa}_Sp{sb}_k{nk}"
                        if pref + "_meta" not in d:
                            continue
                        Da, Db, M0, M1, M2 = d[pref + "_meta"]
                        cnt = d[pref + "_cnt"]; s1 = d[pref + "_s1"]; s2 = d[pref + "_s2"]; s4 = d[pref + "_s4"]
                        valid = bin_mask & (cnt >= 20)
                        if not np.any(valid):
                            continue
                        cv = cnt[valid].astype(float)
                        m1 = s1[valid] / cv; m2 = s2[valid] / cv; m4 = s4[valid] / cv
                        gam_k.append(float(np.sum(cv * (m2 / (m1 * m1))) / np.sum(cv)))
                        kap_k.append(float(np.sum(cv * (m4 / (m2 * m2) - 3.0)) / np.sum(cv)))
                        tot_pairs += int(np.sum(cv))
                        m0_k.append(float(M0 / np.sqrt(Da * Db)))
                        if ds > 0 and M0 > 0:
                            dE0 = -4.0 * (sb * (sb + 1) - sa * (sa + 1)) / (L - 1.0)
                            om_k.append(float((M1 / M0) / dE0))
                    if gam_k:
                        gm = float(np.mean(gam_k) - np.pi / 2.0)
                        gse = float(np.std(gam_k) / np.sqrt(len(gam_k))) if len(gam_k) > 1 else np.nan
                        km = float(np.mean(kap_k))
                        kse = float(np.std(kap_k) / np.sqrt(len(kap_k))) if len(kap_k) > 1 else np.nan
                        row = {
                            "L": L, "regime": reg_name, "S": sa, "Sp": sb, "N_pairs": tot_pairs,
                            "Gamma_minus_pi2": gm, "Gamma_se": gse, "kappa4": km, "kappa4_se": kse,
                            "M0_norm": float(np.mean(m0_k)), "Om_over_dE0": float(np.mean(om_k)) if om_k else None
                        }
                        rows.append(row)
                        om_s = f"{row['Om_over_dE0']:+9.5f}" if row['Om_over_dE0'] is not None else "      nan"
                        print(f"  {L:3d} {reg_name:>10} ({sa:2d},{sb:2d}) {tot_pairs:10d} | {gm:+11.5f} {gse:8.5f} | {km:+11.5f} {kse:8.5f} | {row['M0_norm']:9.5f} {om_s}")
            offdiag_out[key] = rows
    summary["offdiag_eth"] = offdiag_out

    # --- 3A. FINE-GRAINED KMS AT dS = 0 ---
    print("\n" + "=" * 90)
    print("3A. FINE-GRAINED KMS AT dS = 0 (Delta beta_eff = beta_eff - beta)")
    print("=" * 90)
    kms_ds0 = {}
    for bi, beta_PR in [(0, 0.0), (1, 0.1)]:
        for op_name in ['A', 'B']:
            key = f"{op_name}_b{beta_PR}"
            rows = []
            print(f"\n  [dS=0: {op_name}, beta_PR={beta_PR}, Om_PR in [4,10]]")
            print(f"  {'L':>3} {'Regime':>10} {'S':>2} | {'beta_eff':>10} {'+/-':>8} | {'|dbeta|':>10} {'L*|dbeta|':>10}")
            for L in Ls:
                if L < 14:
                    continue
                d = datasets[L]
                om_grid = d['om_grid']; n_pos = len(om_grid) // 2; om_pos = om_grid[n_pos:]
                hi_idx = np.where((om_pos >= 4.0) & (om_pos <= 10.0))[0]
                S_low = 0 if op_name == 'A' else 1
                S_sqrt = max(S_low, int(round(L ** 0.5)))
                S_ext = max(S_low, L // 4)
                for reg_name, Sv in [("S=O(1)", S_low), ("S~sqrt(L)", S_sqrt), ("S=L/4", S_ext)]:
                    be_k = []
                    for nk in range(1, L // 2):
                        kc = f"kms_b{bi}_{op_name}_S{Sv}_dp0_k{nk}_C"
                        if kc not in d:
                            continue
                        Cm = np.mean(d[kc].astype(float), axis=0)
                        vs = [np.log(Cm[n_pos + j] / Cm[n_pos - 1 - j]) / om_pos[j]
                              for j in hi_idx if Cm[n_pos + j] > 0 and Cm[n_pos - 1 - j] > 0]
                        if vs:
                            be_k.append(float(np.mean(vs)))
                    if len(be_k) >= 2:
                        bm = float(np.mean(be_k)); bse = float(np.std(be_k) / np.sqrt(len(be_k)))
                        db = abs(bm - beta_PR)
                        rows.append({"L": L, "regime": reg_name, "S": Sv, "beta_eff": bm, "se": bse, "abs_dbeta": db})
                        print(f"  {L:3d} {reg_name:>10} {Sv:2d} | {bm:+10.5f} {bse:8.5f} | {db:10.5f} {L*db:10.4f}")
            kms_ds0[key] = rows
    summary["kms_ds0"] = kms_ds0

    # --- 3B. FINE-GRAINED KMS AT dS != 0: COMPLETE DECOMPOSITION & FSS FITS ---
    print("\n" + "=" * 90)
    print("3B. FINE-GRAINED KMS AT dS != 0: ESTIMATED GEOMETRIC DOS, CG AND RESIDUAL")
    print("=" * 90)
    kms_ds = {}
    for bi, beta_PR in [(0, 0.0), (1, 0.1)]:
        for op_name, k_rank, ds in [('B', 2, 2), ('T4', 4, 2), ('V1', 1, 1)]:
            for wname, wlo, whi in [("loW_1_3", 1.0, 3.0), ("NohW_4_10", 4.0, 10.0)]:
                key = f"{op_name}_b{beta_PR}_{wname}"
                rows = []
                print(f"\n  [{op_name} (k={k_rank}, dS=+/-{ds}), beta_PR={beta_PR}, {wname}]")
                print(f"  {'L':>3} {'S':>2} {'S/rtL':>5} {'nW':>2} | {'bg_eff':>8} {'+/-':>7} {'bg_mLog':>8} | {'-SigFD1':>8} {'ent_gm':>8} {'cg_ex':>8} | {'dBG_Noh':>8} | {'-GamS_gm':>9} {'+/-':>7} | {'(L^2/S)*G':>9}")
                for L in Ls:
                    if L < 12:
                        continue
                    d = datasets[L]; spec = specs[L]
                    om_grid = d['om_grid']; n_pos = len(om_grid) // 2; om_pos = om_grid[n_pos:]
                    w_idx = np.where((om_pos >= wlo) & (om_pos <= whi))[0]
                    for Sv in range(ds, L // 2 - ds + 1):
                        Cp_c = C_cg_prod(Sv, +ds, k_rank); Cm_c = C_cg_prod(Sv, -ds, k_rank)
                        if abs(Cp_c) < 1e-12 or abs(Cm_c) < 1e-12:
                            continue
                        cg_ex = -(1.0 / ds) * np.log(abs(Cp_c / Cm_c))
                        E_a = [d[f"kms_b{bi}_{op_name}_S{Sv}_dp{ds}_k{nk}_E"]
                               for nk in range(1, L // 2) if f"kms_b{bi}_{op_name}_S{Sv}_dp{ds}_k{nk}_E" in d]
                        if not E_a or (Sv + ds) not in spec or (Sv - ds) not in spec:
                            continue
                        E_ref = float(np.mean(np.concatenate(E_a)))
                        Esp = spec[Sv + ds]['E']; Esm = spec[Sv - ds]['E']
                        ent_j = {}
                        for j in w_idx:
                            om = om_pos[j]
                            if min(np.sum(np.abs(Esp - (E_ref + om)) <= 0.5),
                                   np.sum(np.abs(Esp - (E_ref - om)) <= 0.5),
                                   np.sum(np.abs(Esm - (E_ref + om)) <= 0.5),
                                   np.sum(np.abs(Esm - (E_ref - om)) <= 0.5)) < 10:
                                continue
                            lDpp = exact_DOS_log(Esp, E_ref + om); lDmp = exact_DOS_log(Esp, E_ref - om)
                            lDpm = exact_DOS_log(Esm, E_ref + om); lDmm = exact_DOS_log(Esm, E_ref - om)
                            val = (lDpm + lDmm - lDpp - lDmp) / (4.0 * ds)
                            if np.isfinite(val):
                                ent_j[j] = val
                        if not ent_j:
                            continue
                        bg_k, mlog_k, dyn_k, ek = [], [], [], []
                        for nk in range(1, L // 2):
                            kp = f"kms_b{bi}_{op_name}_S{Sv}_dp{ds}_k{nk}_C"
                            km = f"kms_b{bi}_{op_name}_S{Sv}_dm{ds}_k{nk}_C"
                            if kp not in d or km not in d:
                                continue
                            Cp_arr = d[kp].astype(float); Cm_arr = d[km].astype(float)
                            Cpm = np.mean(Cp_arr, axis=0); Cmm = np.mean(Cm_arr, axis=0)
                            bv, mv, dv, ev = [], [], [], []
                            for j, ej in ent_j.items():
                                ip = n_pos + j; im = n_pos - 1 - j
                                if Cpm[ip] > 0 and Cmm[im] > 0 and Cmm[ip] > 0 and Cpm[im] > 0:
                                    bg = (np.log(Cmm[ip] / Cpm[im]) - np.log(Cpm[ip] / Cmm[im])) / (2.0 * ds)
                                    bv.append(bg); ev.append(ej); dv.append(bg - ej - cg_ex)
                                # Alternative mean of per-eigenstate log combinations.
                                ok_a = (Cp_arr[:, ip] > 0) & (Cm_arr[:, im] > 0) & (Cm_arr[:, ip] > 0) & (Cp_arr[:, im] > 0)
                                if np.sum(ok_a) >= 3:
                                    bga = (np.log(Cm_arr[ok_a, ip] / Cp_arr[ok_a, im]) - np.log(Cp_arr[ok_a, ip] / Cm_arr[ok_a, im])) / (2.0 * ds)
                                    mv.append(float(np.mean(bga)))
                            if bv:
                                bg_k.append(float(np.mean(bv))); dyn_k.append(float(np.mean(dv))); ek.append(float(np.mean(ev)))
                            if mv:
                                mlog_k.append(float(np.mean(mv)))
                        if len(bg_k) >= 2:
                            sig_fd1 = -0.5 * (exact_DOS_log(spec[Sv + 1]['E'], E_ref) - exact_DOS_log(spec[Sv - 1]['E'], E_ref))
                            bm = float(np.mean(bg_k)); bse = float(np.std(bg_k) / np.sqrt(len(bg_k)))
                            mm = float(np.mean(mlog_k)) if mlog_k else np.nan
                            dm = float(np.mean(dyn_k)); dse = float(np.std(dyn_k) / np.sqrt(len(dyn_k)))
                            em = float(np.mean(ek))
                            dbg_noh = bm - sig_fd1
                            row = {
                                "L": L, "S": Sv, "S_over_sqrtL": float(Sv / np.sqrt(L)), "nW": len(ent_j),
                                "bg_eff": bm, "bg_se": bse, "bg_mean_of_log": mm,
                                "neg_Sig_FD1": float(sig_fd1), "ent_geom": em, "cg_exact": float(cg_ex),
                                "dBG_Noh": float(dbg_noh), "neg_GamS_geom": dm, "neg_GamS_se": dse,
                                "scaled_L2_over_S": float((L * L / Sv) * dm)
                            }
                            rows.append(row)
                            print(f"  {L:3d} {Sv:2d} {row['S_over_sqrtL']:5.2f} {len(ent_j):2d} | {bm:+8.4f} {bse:7.4f} {mm:+8.4f} | "
                                  f"{sig_fd1:+8.4f} {em:+8.4f} {cg_ex:+8.4f} | {dbg_noh:+8.4f} | {dm:+9.4f} {dse:7.4f} | {row['scaled_L2_over_S']:+9.2f}")
                # Power-law FSS fits across all three spin regimes:
                # Regime I (fixed S = O(1)), Regime II (fixed y = S/sqrt(L)), Regime III (fixed s = S/L).
                fits = {}
                for S_fix in sorted(set(r["S"] for r in rows)):
                    sub_all = [r for r in rows if r["S"] == S_fix]
                    if len(sub_all) >= 3:
                        fits[f"fixed_S={S_fix}"] = fit_power_law([r["L"] for r in sub_all], [r["neg_GamS_geom"] for r in sub_all], [r["neg_GamS_se"] for r in sub_all])
                    sub_16 = [r for r in rows if r["S"] == S_fix and r["L"] >= 16]
                    if len(sub_16) >= 3:
                        fits[f"fixed_S={S_fix}_L>=16"] = fit_power_law([r["L"] for r in sub_16], [r["neg_GamS_geom"] for r in sub_16], [r["neg_GamS_se"] for r in sub_16])
                for y_target in [0.50, 0.67, 0.70]:
                    for Lmin, tag in [(10, ""), (16, "_L>=16")]:
                        L_y, v_y, e_y = [], [], []
                        for L in sorted(set(r["L"] for r in rows)):
                            if L < Lmin:
                                continue
                            sub = sorted([r for r in rows if r["L"] == L], key=lambda x: x["S"])
                            St = y_target * np.sqrt(L)
                            for idx_r in range(len(sub) - 1):
                                if sub[idx_r]["S"] <= St <= sub[idx_r + 1]["S"]:
                                    r0, r1 = sub[idx_r], sub[idx_r + 1]
                                    t = (St - r0["S"]) / (r1["S"] - r0["S"])
                                    L_y.append(L)
                                    v_y.append((1 - t) * r0["neg_GamS_geom"] + t * r1["neg_GamS_geom"])
                                    e_y.append(np.sqrt(((1 - t) * r0["neg_GamS_se"]) ** 2 + (t * r1["neg_GamS_se"]) ** 2))
                                    break
                        if len(L_y) >= 3:
                            fits[f"fixed_y={y_target:.2f}{tag}"] = fit_power_law(L_y, v_y, e_y)
                for s_target in [0.167, 0.20]:
                    L_s, v_s, e_s = [], [], []
                    for L in sorted(set(r["L"] for r in rows)):
                        if L < 14:
                            continue
                        sub = sorted([r for r in rows if r["L"] == L], key=lambda x: x["S"])
                        St = s_target * L
                        for idx_r in range(len(sub) - 1):
                            if sub[idx_r]["S"] <= St <= sub[idx_r + 1]["S"]:
                                r0, r1 = sub[idx_r], sub[idx_r + 1]
                                t = (St - r0["S"]) / (r1["S"] - r0["S"])
                                L_s.append(L)
                                v_s.append((1 - t) * r0["neg_GamS_geom"] + t * r1["neg_GamS_geom"])
                                e_s.append(np.sqrt(((1 - t) * r0["neg_GamS_se"]) ** 2 + (t * r1["neg_GamS_se"]) ** 2))
                                break
                    if len(L_s) >= 3:
                        fits[f"fixed_s={s_target:.3f}_L>=14"] = fit_power_law(L_s, v_s, e_s)
                if fits:
                    for fn, fv in fits.items():
                        if fv:
                            print(f"    FSS [{fn}]: |-GamS_geom| ~ L^(-{fv['alpha']:.3f} +/- {fv['alpha_se']:.3f}) (n={fv['n_pts']})")
                kms_ds[key] = {"rows": rows, "fits": fits}
    summary["kms_ds_nonzero"] = kms_ds

    # --- 4. METHOD 1 INDEPENDENT CROSS-CHECK: DIRECT Gamma_S(+/- Omega) ---
    print("\n" + "=" * 90)
    print("4. DIRECT SPECTRAL-FUNCTION DERIVATIVE Gamma_S(+/- Om) = d_S ln G_sym(E0, Sbar; +/-Om, +dS)")
    print("=" * 90)
    direct_out = {}
    for op_name, k_rank, ds in [('B', 2, 2), ('T4', 4, 2), ('V1', 1, 1)]:
        rows = []
        print(f"\n  [{op_name} (k={k_rank}, dS=+{ds})]")
        print(f"  {'L':>3} {'S':>2} {'Sbar':>4} | {'GamS(+2)':>9} {'GamS(-2)':>9} {'avg2':>9} {'asym2':>9} | {'GamS(+6)':>9} {'GamS(-6)':>9} {'avg6':>9} {'asym6':>9}")
        for L in Ls:
            if L < 16:
                continue
            d = datasets[L]; spec = specs[L]
            w_edges = d['w_edges']; w_cent = 0.5 * (w_edges[:-1] + w_edges[1:])
            G_all = {}
            for sgn, lbl in [(+1, '+'), (-1, '-')]:
                G2, G6 = {}, {}
                for sa in range(0, L // 2 - ds + 1):
                    sb = sa + ds
                    cg = cg_val(sa, k_rank, sb)
                    if abs(cg) < 1e-12 or sa not in spec or sb not in spec:
                        continue
                    E0a = np.mean(spec[sa]['E']); E0b = np.mean(spec[sb]['E'])
                    Da = np.exp(exact_DOS_log(spec[sa]['E'], E0a)) / spec[sa]['n_k_cnt']
                    Db = np.exp(exact_DOS_log(spec[sb]['E'], E0b)) / spec[sb]['n_k_cnt']
                    pref = np.sqrt(Da * Db) * np.sqrt((2 * sb + 1) / (2 * sa + 1)) / (cg * cg)
                    cnt = np.zeros_like(w_cent); s2 = np.zeros_like(w_cent)
                    for nk in range(1, L // 2):
                        p = f"od_{op_name}_S{sa}_Sp{sb}_k{nk}"
                        if p + "_cnt" in d:
                            cnt += d[p + "_cnt"]; s2 += d[p + "_s2"]
                    m2 = (sgn * w_cent >= 1.0) & (sgn * w_cent <= 3.0) & (cnt >= 30)
                    m6 = (sgn * w_cent >= 4.0) & (sgn * w_cent <= 8.0) & (cnt >= 30)
                    if np.sum(m2) >= 4: G2[sa] = float(pref * np.mean(s2[m2] / cnt[m2]))
                    if np.sum(m6) >= 4: G6[sa] = float(pref * np.mean(s2[m6] / cnt[m6]))
                G_all[lbl] = (G2, G6)
            for sa in sorted(G_all['+'][0]):
                if (sa - 1) in G_all['+'][0] and (sa + 1) in G_all['+'][0] and (sa - 1) in G_all['-'][0] and (sa + 1) in G_all['-'][0]:
                    gp2 = 0.5 * (np.log(G_all['+'][0][sa + 1]) - np.log(G_all['+'][0][sa - 1]))
                    gm2 = 0.5 * (np.log(G_all['-'][0][sa + 1]) - np.log(G_all['-'][0][sa - 1]))
                    ok6 = all((x in G_all['+'][1] and x in G_all['-'][1]) for x in (sa - 1, sa + 1))
                    gp6 = 0.5 * (np.log(G_all['+'][1][sa + 1]) - np.log(G_all['+'][1][sa - 1])) if ok6 else np.nan
                    gm6 = 0.5 * (np.log(G_all['-'][1][sa + 1]) - np.log(G_all['-'][1][sa - 1])) if ok6 else np.nan
                    row = {
                        "L": L, "S": sa, "Sbar": sa + 0.5 * ds,
                        "gp2": float(gp2), "gm2": float(gm2), "avg2": float(0.5 * (gp2 + gm2)), "asym2": float(0.5 * (gp2 - gm2)),
                        "gp6": float(gp6) if ok6 else None, "gm6": float(gm6) if ok6 else None,
                        "avg6": float(0.5 * (gp6 + gm6)) if ok6 else None, "asym6": float(0.5 * (gp6 - gm6)) if ok6 else None,
                    }
                    rows.append(row)
                    print(f"  {L:3d} {sa:2d} {row['Sbar']:4.1f} | {gp2:+9.4f} {gm2:+9.4f} {row['avg2']:+9.4f} {row['asym2']:+9.4f} | "
                          f"{gp6:+9.4f} {gm6:+9.4f} {0.5*(gp6+gm6) if ok6 else np.nan:+9.4f} {0.5*(gp6-gm6) if ok6 else np.nan:+9.4f}")
        direct_out[op_name] = rows
    summary["direct_gamma_S"] = direct_out

    # --- 5. NARROW-BIN (dw = 0.1) GAUSSIANITY CHECK AT L = 18 ---
    if 18 in Ls:
        print("\n" + "=" * 90)
        print("5. NARROW-BIN GAUSSIANITY CHECK AT L = 18 (dw = 0.1, ebar_cut = 0.05, 0.025, 0.012)")
        print("=" * 90)
        summary["narrow_bin_gauss_L18"] = run_narrow_gauss_L18(lam=3.0)

    summary = json_values(summary)
    if out_json:
        with open(out_json, "w") as f:
            json.dump(summary, f, indent=2, allow_nan=False)
        print(f"\nSaved summary JSON to {out_json} ({os.path.getsize(out_json)/1e3:.1f} KB).")
    return summary


def run_narrow_gauss_L18(lam=3.0):
    """Check off-diagonal statistics at L=18 with narrower bins and several energy cuts."""
    L = 18
    reps, RTs, dZs = enumerate_M0_reps(L)
    w_edges_fine = np.linspace(-10.0, 10.0, 201)
    w_cent = 0.5 * (w_edges_fine[:-1] + w_edges_fine[1:])
    bin_mask = (w_cent >= 1.0) & (w_cent <= 6.0)
    ecuts = [0.05, 0.025, 0.012]
    keys = [('B', 1, 1), ('B', 4, 4), ('B', 0, 2), ('B', 3, 5)]
    accum = {ec: {k: [] for k in keys} for ec in ecuts}

    for n_k in range(1, L // 2):
        for z_val in [+1, -1]:
            sr, sn, W = build_sector_basis(L, n_k, z_val, reps, RTs, dZs)
            dim = len(sr)
            r1, c1, v1 = build_bond_matrix_complex(L, n_k, z_val, sr, sn, 1, 0)
            r2, c2, v2 = build_bond_matrix_complex(L, n_k, z_val, sr, sn, 2, 0)
            rB, cB, vB = build_bond_matrix_complex(L, n_k, z_val, sr, sn, 1, 1)
            rS, cS, vS = build_bond_matrix_complex(L, n_k, z_val, sr, sn, 0, 2)
            H_c = -(csr_matrix((v1, (r1, c1)), (dim, dim)) + lam * csr_matrix((v2, (r2, c2)), (dim, dim)))
            B_c = csr_matrix((vB, (rB, cB)), (dim, dim)) / np.sqrt(6.0 * L)
            S2_c = csr_matrix((vS, (rS, cS)), (dim, dim))
            Wt = W.conj().T
            H_r = (Wt @ H_c @ W).toarray().real
            H_r = 0.5 * (H_r + H_r.T)
            B_r = (Wt @ B_c @ W).real.tocsr()
            S2_r = (Wt @ S2_c @ W).real.tocsr()
            ev, vc = la.eigh(H_r, driver='evd')
            S_int, vc, _ = resolve_spin_exact(ev, vc, S2_r)
            for op, sa, sb in keys:
                ia = np.where(S_int == sa)[0]
                ib = np.where(S_int == sb)[0]
                if len(ia) < 10 or len(ib) < 10:
                    continue
                Ea = ev[ia]; Eb = ev[ib]
                O_sub = vc[:, ib].T @ (B_r @ vc[:, ia])
                E0_bar = 0.5 * (np.mean(Ea) + np.mean(Eb))
                for ec in ecuts:
                    cnt, s1, s2, s4 = accumulate_offdiag_bins(O_sub, Ea, Eb, E0_bar, float(L), w_edges_fine, ec)
                    v = bin_mask & (cnt >= 15)
                    if np.any(v):
                        cv = cnt[v].astype(float)
                        m1 = s1[v] / cv; m2 = s2[v] / cv; m4 = s4[v] / cv
                        g = float(np.sum(cv * (m2 / (m1 * m1))) / np.sum(cv) - np.pi / 2.0)
                        k4 = float(np.sum(cv * (m4 / (m2 * m2) - 3.0)) / np.sum(cv))
                        accum[ec][(op, sa, sb)].append((g, k4, int(np.sum(cv))))
    out = {}
    for ec in ecuts:
        ekey = f"ebar_cut={ec:.3f}"
        out[ekey] = {}
        print(f"\n  {ekey} (dw = 0.1):")
        for k in keys:
            lst = accum[ec][k]
            if lst:
                gs = [x[0] for x in lst]; ks = [x[1] for x in lst]; npairs = sum(x[2] for x in lst)
                gm = float(np.mean(gs)); gse = float(np.std(gs) / np.sqrt(len(gs)))
                km = float(np.mean(ks)); kse = float(np.std(ks) / np.sqrt(len(ks)))
                out[ekey][f"{k[0]}_({k[1]},{k[2]})"] = {
                    "n_pairs": int(npairs), "gamma_minus_pi2": gm, "gamma_se": gse,
                    "kappa4": km, "kappa4_se": kse
                }
                print(f"    {k}: N={npairs:6d}, Gamma-pi/2={gm:+.5f}+/-{gse:.5f}, kappa4={km:+.5f}+/-{kse:.5f}")
    return out


def checkpointed_ed(L, lam, out_dir):
    """Persist each momentum independently and combine only after all are ready."""
    os.makedirs(out_dir, exist_ok=True)
    partial = os.path.join(out_dir, f"blocks_L{L}_lam{lam}")
    os.makedirs(partial, exist_ok=True)
    paths = []
    for nk in range(1, L // 2):
        path = os.path.join(partial, f"block_{nk}.npz")
        if not os.path.isfile(path):
            run_ed_for_L(L, lam, out_dir, momentum=nk, destination=path + ".part.npz")
            os.replace(path + ".part.npz", path)
        else:
            print(f"Reusing L={L}, n_k={nk}", flush=True)
        paths.append(path)
    merged = {}
    for path in paths:
        with np.load(path) as block:
            for key in block.files:
                if key in merged and not np.array_equal(merged[key], block[key]):
                    raise ValueError(f"Inconsistent {key} in {path}")
                merged[key] = block[key]
    target = os.path.join(out_dir, f"ed_L{L}.npz")
    tmp = os.path.join(partial, "merged.npz")
    np.savez_compressed(tmp, **merged)
    os.replace(tmp, target)
    print(f"Combined {len(paths)} momentum blocks for L={L}", flush=True)


def main():
    parser = argparse.ArgumentParser(description="SU(2) ETH Exact Diagonalization & FSS Suite (PC-007347)")
    parser.add_argument("--sizes", type=int, nargs="+", default=[10, 12, 14, 16, 18, 20])
    parser.add_argument("--lam", type=float, default=3.0)
    parser.add_argument("--ed-dir", type=str, default="./ed_cache")
    parser.add_argument("--analyze-only", action="store_true")
    parser.add_argument("--checkpoint", action="store_true", help="Save and reuse each momentum block in --ed-dir")
    parser.add_argument("--out-json", type=str, default=None)
    args = parser.parse_args()

    if not args.analyze_only:
        for L in args.sizes:
            if args.checkpoint:
                checkpointed_ed(L, args.lam, args.ed_dir)
            else:
                run_ed_for_L(L, lam=args.lam, out_dir=args.ed_dir)
    out_json = args.out_json or os.path.join(os.path.dirname(os.path.abspath(__file__)), "ed_fss_summary.json")
    analyze_all(args.ed_dir, out_json=out_json)


if __name__ == "__main__":
    main()
