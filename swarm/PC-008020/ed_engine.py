#!/usr/bin/env python3
"""
Self-contained exact diagonalization (Lanczos ED) engine for PC-008020:
  - Periodic 2x2 Ni4O8 (12-orbital) 3-band Emery cluster in hole notation
  - Open Ni2O7 (9-orbital) 3-band Emery dimer in hole notation
  - Periodic 2x2 (8-orbital) and 2x3 (12-orbital) 2-band d-s clusters in electron notation
"""
from collections import defaultdict
from itertools import combinations
import numpy as np
from numba import njit
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator, eigsh


def generate_combinations(n_orb, n_part):
    masks = [sum(1 << b for b in comb) for comb in combinations(range(n_orb), n_part)]
    return np.array(masks, dtype=np.int32)


@njit
def build_single_spin_hops(basis, lookup, hop_i, hop_j, hop_val):
    dim = len(basis)
    n_hops = len(hop_i)
    max_nnz = dim * n_hops
    rows = np.empty(max_nnz, dtype=np.int32)
    cols = np.empty(max_nnz, dtype=np.int32)
    vals = np.empty(max_nnz, dtype=np.complex128)
    ptr = 0
    for idx in range(dim):
        st = basis[idx]
        for h in range(n_hops):
            i = hop_i[h]
            j = hop_j[h]
            if ((st >> j) & 1) and not ((st >> i) & 1):
                lo = i if i < j else j
                hi = j if i < j else i
                mid_mask = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
                inter = st & mid_mask
                cnt = 0
                tmp = inter
                while tmp:
                    tmp &= tmp - 1
                    cnt += 1
                sgn = -1.0 if (cnt & 1) else 1.0
                new_st = (st ^ (1 << j)) | (1 << i)
                rows[ptr] = lookup[new_st]
                cols[ptr] = idx
                vals[ptr] = sgn * hop_val[h]
                ptr += 1
    return rows[:ptr], cols[:ptr], vals[:ptr]


def solve_hubbard_ed(t_mat, U_vec, V_pairs, n_up, n_dn, k_eigs=1):
    n_orb = t_mat.shape[0]
    b_up = generate_combinations(n_orb, n_up)
    b_dn = generate_combinations(n_orb, n_dn)
    d_up, d_dn = len(b_up), len(b_dn)
    dim = d_up * d_dn

    lookup_up = np.full(1 << n_orb, -1, dtype=np.int32)
    lookup_up[b_up] = np.arange(d_up, dtype=np.int32)
    lookup_dn = np.full(1 << n_orb, -1, dtype=np.int32)
    lookup_dn[b_dn] = np.arange(d_dn, dtype=np.int32)

    hi, hj, hv = [], [], []
    for i in range(n_orb):
        for j in range(n_orb):
            if i != j and abs(t_mat[i, j]) > 1e-13:
                hi.append(i)
                hj.append(j)
                hv.append(complex(t_mat[i, j]))
    hi = np.array(hi, dtype=np.int32)
    hj = np.array(hj, dtype=np.int32)
    hv = np.array(hv, dtype=np.complex128)

    r_u, c_u, v_u = build_single_spin_hops(b_up, lookup_up, hi, hj, hv)
    r_d, c_d, v_d = build_single_spin_hops(b_dn, lookup_dn, hi, hj, hv)
    is_real = np.all(np.abs(np.imag(t_mat)) < 1e-13)
    if is_real:
        H_up = csr_matrix((v_u.real, (r_u, c_u)), shape=(d_up, d_up))
        H_dn = csr_matrix((v_d.real, (r_d, c_d)), shape=(d_dn, d_dn))
    else:
        H_up = csr_matrix((v_u, (r_u, c_u)), shape=(d_up, d_up))
        H_dn = csr_matrix((v_d, (r_d, c_d)), shape=(d_dn, d_dn))

    occ_up = ((b_up[:, None] >> np.arange(n_orb)[None, :]) & 1).astype(np.float64)
    occ_dn = ((b_dn[:, None] >> np.arange(n_orb)[None, :]) & 1).astype(np.float64)
    eps = np.real(np.diag(t_mat))
    E_diag = (occ_up @ eps)[:, None] + (occ_dn @ eps)[None, :] + (occ_up * U_vec[None, :]) @ occ_dn.T
    for i, j, vij in V_pairs:
        E_diag += vij * (occ_up[:, i] * occ_up[:, j])[:, None]
        E_diag += vij * (occ_dn[:, i] * occ_dn[:, j])[None, :]
        E_diag += vij * np.outer(occ_up[:, i], occ_dn[:, j])
        E_diag += vij * np.outer(occ_up[:, j], occ_dn[:, i])

    dtype = np.float64 if is_real else np.complex128

    def matvec(v):
        V = v.reshape(d_up, d_dn)
        return (E_diag * V + H_up.dot(V) + (H_dn.dot(V.T)).T).ravel()

    evals, evecs = eigsh(LinearOperator((dim, dim), matvec=matvec, dtype=dtype), k=k_eigs, which="SA", tol=1e-10, maxiter=2000)
    order = np.argsort(evals)
    psi = evecs[:, order[0]].reshape(d_up, d_dn)
    prob = np.abs(psi) ** 2
    n_orb_tot = prob.sum(axis=1) @ occ_up + prob.sum(axis=0) @ occ_dn
    docc = np.einsum("ud,ui,di->i", prob, occ_up, occ_dn)
    return dict(
        E0=float(evals[order[0]]), psi=psi, b_up=b_up, b_dn=b_dn,
        occ_up=occ_up, occ_dn=occ_dn, n_orb=n_orb_tot, docc=docc
    )


def build_emery_2x2_hole_tmat(Delta_pd, t_pd=1.3, t_pp=0.6, twist=(0.0, 0.0)):
    tx, ty = twist

    def idx_d(x, y):
        return (x % 2) + 2 * (y % 2)

    def idx_px(x, y):
        return 4 + (x % 2) + 2 * (y % 2)

    def idx_py(x, y):
        return 8 + (x % 2) + 2 * (y % 2)

    H = np.zeros((12, 12), dtype=np.complex128)
    for r in range(4, 12):
        H[r, r] = Delta_pd

    def add_hop(a, b, amp, dx, dy):
        ph = np.exp(1j * (tx * dx + ty * dy))
        H[a, b] += amp * ph
        H[b, a] += np.conj(amp * ph)

    for x in range(2):
        for y in range(2):
            d = idx_d(x, y)
            add_hop(d, idx_px(x, y), -t_pd, 0, 0)
            add_hop(d, idx_px(x - 1, y), +t_pd, -1, 0)
            add_hop(d, idx_py(x, y), +t_pd, 0, 0)
            add_hop(d, idx_py(x, y - 1), -t_pd, 0, -1)
            add_hop(idx_px(x, y), idx_py(x, y), +t_pp, 0, 0)
            add_hop(idx_px(x, y), idx_py(x + 1, y), -t_pp, +1, 0)
            add_hop(idx_px(x, y), idx_py(x, y - 1), -t_pp, 0, -1)
            add_hop(idx_px(x, y), idx_py(x + 1, y - 1), +t_pp, +1, -1)
    return H


def build_emery_ni2o7_hole_tmat(Delta_pd, t_pd=1.3, t_pp=0.6):
    H = np.zeros((9, 9), dtype=np.float64)
    for r in range(2, 9):
        H[r, r] = Delta_pd

    def add(a, b, amp):
        H[a, b] += amp
        H[b, a] += amp

    add(0, 2, -t_pd); add(0, 3, +t_pd); add(0, 5, +t_pd); add(0, 6, -t_pd)
    add(1, 2, +t_pd); add(1, 4, -t_pd); add(1, 7, +t_pd); add(1, 8, -t_pd)
    add(2, 5, +t_pp); add(2, 6, -t_pp); add(2, 7, -t_pp); add(2, 8, +t_pp)
    add(3, 5, -t_pp); add(3, 6, +t_pp)
    add(4, 7, +t_pp); add(4, 8, -t_pp)
    return H


def build_ds_cluster_tmat(Lx, Ly, t_p=-0.15, eps_s=2.8, t_s=0.5, V=0.0, sym="dwave"):
    N = Lx * Ly
    H = np.zeros((2 * N, 2 * N), dtype=np.float64)

    def idx(x, y):
        return (x % Lx) + Lx * (y % Ly)

    for x in range(Lx):
        for y in range(Ly):
            i = idx(x, y)
            H[N + i, N + i] = eps_s
            for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                j = idx(x + dx, y + dy)
                H[i, j] += -1.0
                H[N + i, N + j] += -t_s
                if V != 0.0:
                    amp = (V if dx != 0 else -V) if sym == "dwave" else (-V)
                    H[i, N + j] += amp
                    H[N + j, i] += amp
            for dx, dy in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
                j = idx(x + dx, y + dy)
                H[i, j] += -t_p
    return H


def compute_dwave_pair_corr_ed(res, Lx, Ly):
    N = Lx * Ly
    psi = res["psi"]
    b_u, b_d = res["b_up"], res["b_dn"]

    def idx(x, y):
        return (x % Lx) + Lx * (y % Ly)

    bonds = []
    for x in range(Lx):
        for y in range(Ly):
            i = idx(x, y)
            bonds.append((i, idx(x + 1, y), +1.0))
            bonds.append((i, idx(x, y + 1), -1.0))

    def rem_sign(mask, bit):
        return -1.0 if (int(mask & ((1 << bit) - 1)).bit_count() & 1) else 1.0

    phi_dict = defaultdict(float)
    nz_u, nz_d = np.nonzero(np.abs(psi) > 1e-12)
    norm_factor = 1.0 / np.sqrt(2.0 * N)
    for iu, idn in zip(nz_u, nz_d):
        amp = float(psi[iu, idn]) * norm_factor
        su, sd = int(b_u[iu]), int(b_d[idn])
        for i, j, ph in bonds:
            if ((su >> i) & 1) and ((sd >> j) & 1):
                s = rem_sign(su, i) * rem_sign(sd, j)
                phi_dict[(su ^ (1 << i), sd ^ (1 << j))] += amp * ph * s
            if ((sd >> i) & 1) and ((su >> j) & 1):
                s = rem_sign(sd, i) * rem_sign(su, j)
                phi_dict[(su ^ (1 << j), sd ^ (1 << i))] += amp * ph * s
    return float(sum(v * v for v in phi_dict.values()))
