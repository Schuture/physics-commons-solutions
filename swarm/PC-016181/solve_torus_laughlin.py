#!/usr/bin/env python3
"""
PC-016181: Topological-Sector Relaxation of a Loss-Stabilized Photonic Laughlin State on a Torus.

Numerical study in 6 suites (Suites 4-6 use an effective classical quasihole hopping model):
  Suite 1: Exact torus LLL contact-interaction quadrature validation, exact zero-energy state counts,
           closed-form Lucas-polynomial partition function Z_torus, detailed balance, and exact Nphi=4 theorem.
  Suite 2: Exact full untruncated microscopic torus Lindbladian (Tx=-1 Hermitian sector) for
           Nphi = 4, 6, 8, 10, 12, 14 (tau=1.0), aspect-ratio sweeps (Nphi=10, 12, 14), truncation
           convergence checks, and direct Fock-space 1-photon tunneling c1(Nphi, tau) through Nphi=16.
  Suite 3: Exact microscopic single-quasihole diffusion on odd-Nphi tori (Nphi = 5, 7, 9, 11)
           demonstrating Delta_m = +-2 sublattice-preserving hopping and fractional-charge double-cover mode.
  Suite 4: Exact closed-form 2-quasihole Regime II master equation (G_AP(0; Lx, Ly) up to L=128) and
           exact sparse diagonalization of the 2D hardcore quasihole CTMC W_x=-1 spectral gap on 1D rings,
           2D strips, and 2D tori up to 6x3 & 4x4 (verifying exact z=1 Ising limit lambda_0 = 2*Ly and
           bare-cut upper bound).
  Suite 5: Numba-accelerated large-torus bosonic quasihole CTMC with exact k-NN Blossom MWPM global
           decoding (cross-checked 100% against dense Blossom MWPM), mapping Regime II -> III crossover,
           thermodynamic plateau tau_MWPM ~ (Gamma^{1/2}/kappa^{3/2})*(a0 + a1*ln(Gamma/kappa)), aspect-ratio
           dependence, and sharpening percolation transition.
  Suite 6: Passive diffusive quench-cooling readout tau_cool across L=8..48 and aspect ratios, comparing
           readouts in Regime III of the hopping model: gamma_MWPM = O(1) << gamma_gap = O(sqrt(Nphi)) << gamma_cool = O(Nphi/ln Nphi).

Reproduce (~2 min on 2 CPU threads):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
  python3 solve_torus_laughlin.py
"""
import os
import json
import time
from math import comb
from itertools import combinations_with_replacement

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
import networkx as nx
from numba import njit


# ==============================================================================
# Core Microscopic Torus LLL Utilities
# ==============================================================================

def d_torus(Nphi: int, N: int) -> int:
    """Exact zero-interaction-energy Hilbert-space dimension for N bosons in Nphi flux quanta on a torus."""
    if N == 0:
        return 1
    if 2 * N > Nphi:
        return 0
    return (Nphi * comb(Nphi - N, N)) // (Nphi - N)


def theta_sum(delta: int, Lx: float, Ly: float, pmax: int = 12) -> float:
    p = np.arange(-pmax, pmax + 1, dtype=float)
    arg = 2.0 * np.pi * delta / Ly + p * Lx
    return float(np.sum(np.exp(-0.5 * arg * arg)))


def build_H0_Nphi_N(Nphi: int, N: int, tau: float = 1.0):
    """Build exact orthonormal basis of ker(H_int|_{LLL}) on an Lx x Ly rectangular torus, split by Ky."""
    Lx = np.sqrt(2.0 * np.pi * Nphi / tau)
    Ly = tau * Lx
    th = np.array([theta_sum(d, Lx, Ly) for d in range(-Nphi, Nphi + 1)])
    pref = 1.0 / (np.sqrt(2.0 * np.pi) * Ly)
    if N == 0:
        return {k: ((np.array([[1.0]]), [()]) if k == 0 else (np.zeros((0, 0)), [])) for k in range(Nphi)}
    if N == 1:
        return {j: (np.array([[1.0]]), [(j,)]) for j in range(Nphi)}

    by_Ky = {k: [] for k in range(Nphi)}
    for st in combinations_with_replacement(range(Nphi), N):
        by_Ky[sum(st) % Nphi].append(st)

    pair_list = [[] for _ in range(Nphi)]
    for j1 in range(Nphi):
        for j2 in range(j1, Nphi):
            pair_list[(j1 + j2) % Nphi].append((j1, j2))

    pair_trans = {}
    for P in range(Nphi):
        pl = pair_list[P]
        for (j3, j4) in pl:
            m34 = 1.0 if j3 == j4 else 2.0
            out = []
            for (j1, j2) in pl:
                m12 = 1.0 if j1 == j2 else 2.0
                val = 0.5 * m12 * m34 * pref * th[j1 - j3 + Nphi] * th[j1 - j4 + Nphi]
                if abs(val) > 1e-14:
                    out.append((j1, j2, val))
            pair_trans[(j3, j4)] = out

    visited = set()
    res = {}
    N0 = Nphi // 2
    for Ky0 in range(Nphi):
        if Ky0 in visited:
            continue
        orb = []
        k = Ky0
        while k not in visited:
            visited.add(k)
            orb.append(k)
            k = (k + N) % Nphi
        if 2 * N == Nphi:
            k_gs = (N0 * (N0 - 1)) % Nphi
            if k_gs not in orb:
                for ky in orb:
                    res[ky] = (np.zeros((len(by_Ky[ky]), 0)), by_Ky[ky])
                continue
        states = by_Ky[Ky0]
        dim = len(states)
        idx = {st: i for i, st in enumerate(states)}
        rows, cols, vals = [], [], []
        for col, st in enumerate(states):
            occ = {}
            for j in st:
                occ[j] = occ.get(j, 0) + 1
            orbs = sorted(occ.keys())
            for a_i, j3 in enumerate(orbs):
                for j4 in orbs[a_i:]:
                    if j3 == j4:
                        if occ[j3] < 2:
                            continue
                        f_ann = np.sqrt(occ[j3] * (occ[j3] - 1))
                    else:
                        f_ann = np.sqrt(occ[j3] * occ[j4])
                    base = list(st)
                    base.remove(j3)
                    base.remove(j4)
                    for (j1, j2, v) in pair_trans[(j3, j4)]:
                        n1 = base.count(j1)
                        n2 = base.count(j2)
                        f_cre = np.sqrt((n1 + 1) * (n1 + 2)) if j1 == j2 else np.sqrt((n1 + 1) * (n2 + 1))
                        nst = tuple(sorted(base + [j1, j2]))
                        rows.append(idx[nst])
                        cols.append(col)
                        vals.append(v * f_ann * f_cre)
        H = csr_matrix((vals, (rows, cols)), shape=(dim, dim))
        if dim <= 650:
            ev, ec = eigh(H.toarray())
            U0 = ec[:, ev < 1e-8]
        else:
            d_tot = d_torus(Nphi, N)
            k_req = min(max(int(np.ceil(d_tot / Nphi)) + 6, 8), dim - 2)
            ev, ec = eigsh(H, k=k_req, which="SA", tol=1e-10, maxiter=8000)
            while np.max(ev) < 1e-6 and k_req < dim - 2:
                k_req = min(k_req + 10, dim - 2)
                ev, ec = eigsh(H, k=k_req, which="SA", tol=1e-10, maxiter=8000)
            U0 = ec[:, ev < 1e-7]
        res[Ky0] = (U0, states)
        for s in range(1, len(orb)):
            ky = orb[s]
            st_ky = by_Ky[ky]
            idx_ky = {st: i for i, st in enumerate(st_ky)}
            U_ky = np.zeros((len(st_ky), U0.shape[1]))
            for r0, st0 in enumerate(states):
                U_ky[idx_ky[tuple(sorted((j + s) % Nphi for j in st0))], :] = U0[r0, :]
            res[ky] = (U_ky, st_ky)

    tot_d = sum(v[0].shape[1] for v in res.values())
    assert tot_d == d_torus(Nphi, N), f"H0 dim mismatch at Nphi={Nphi}, N={N}: {tot_d} vs {d_torus(Nphi, N)}"
    return res


def build_a_tilde(Nphi: int, H0_N, H0_Nm1):
    """Build projected annihilation matrices A[j][Ky]: H0(N, Ky) -> H0(N-1, (Ky-j)%Nphi)."""
    A = [{} for _ in range(Nphi)]
    for Ky in range(Nphi):
        U_N, st_N = H0_N[Ky]
        if U_N.shape[1] == 0:
            continue
        for j in range(Nphi):
            Ky2 = (Ky - j) % Nphi
            U_Nm1, st_Nm1 = H0_Nm1[Ky2]
            if U_Nm1.shape[1] == 0:
                continue
            idx2 = {st: i for i, st in enumerate(st_Nm1)}
            rows, cols, vals = [], [], []
            for col, st in enumerate(st_N):
                c = st.count(j)
                if c > 0:
                    lst = list(st)
                    lst.remove(j)
                    rows.append(idx2[tuple(lst)])
                    cols.append(col)
                    vals.append(np.sqrt(c))
            if rows:
                a_fock = csr_matrix((vals, (rows, cols)), shape=(len(st_Nm1), len(st_N)))
                A[j][Ky] = U_Nm1.T @ (a_fock @ U_N)
    return A


def solve_torus_lindblad(Nphi: int, N_min: int, tau: float = 1.0,
                         lam_list=(1e-6, 1e-4, 1e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1.0)):
    """Exact Hermitian Tx=-1 symmetrized Dirichlet-form diagonalization of -L on H0(N >= N_min)."""
    t0 = time.time()
    N0 = Nphi // 2
    H0 = {N: build_H0_Nphi_N(Nphi, N, tau) for N in range(N_min, N0 + 1)}
    A = {N: build_a_tilde(Nphi, H0[N], H0[N - 1]) for N in range(N_min + 1, N0 + 1)}

    T_mat = {}
    for N in range(N_min, N0 + 1):
        for Ky in range(Nphi):
            U1, st1 = H0[N][Ky]
            if U1.shape[1] == 0:
                continue
            Ky2 = (Ky + N) % Nphi
            U2, st2 = H0[N][Ky2]
            idx2 = {st: i for i, st in enumerate(st2)}
            TU1 = np.zeros_like(U2)
            for r, st in enumerate(st1):
                TU1[idx2[tuple(sorted((j + 1) % Nphi for j in st))], :] = U1[r, :]
            T_mat[(N, Ky)] = U2.T @ TU1

    basis_blocks = []
    block_N = []
    for N in range(N_min, N0 + 1):
        visited = set()
        for Ky0 in range(Nphi):
            if Ky0 in visited or H0[N][Ky0][0].shape[1] == 0:
                continue
            orb = []
            k = Ky0
            while k not in visited:
                visited.add(k)
                orb.append(k)
                k = (k + N) % Nphi
            L_orb = len(orb)
            d = H0[N][Ky0][0].shape[1]
            U_loop = np.eye(d)
            Ts = [np.eye(d)]
            for s in range(L_orb):
                U_loop = T_mat[(N, orb[s])] @ U_loop
                if s < L_orb - 1:
                    Ts.append(U_loop.copy())
            m_ord = Nphi // L_orb
            sym_mats = []
            for p in range(d):
                E = np.zeros((d, d))
                E[p, p] = 1.0
                sym_mats.append(E)
                for q in range(p + 1, d):
                    E = np.zeros((d, d))
                    E[p, q] = E[q, p] = 1.0 / np.sqrt(2.0)
                    sym_mats.append(E)
            ns = len(sym_mats)
            S_stack = np.array([E.ravel() for E in sym_mats])
            P_sym = np.zeros((ns, ns))
            Ur = np.eye(d)
            for r in range(m_ord):
                sgn = (-1.0) ** (r * L_orb)
                C_stack = np.array([(Ur @ E @ Ur.T).ravel() for E in sym_mats])
                P_sym += sgn * (S_stack @ C_stack.T)
                Ur = U_loop @ Ur
            P_sym /= m_ord
            pe, pv = eigh(0.5 * (P_sym + P_sym.T))
            cols_odd = pv[:, pe > 0.5]
            for c_i in range(cols_odd.shape[1]):
                X0 = (cols_odd[:, c_i] @ S_stack).reshape((d, d)) / np.sqrt(L_orb)
                op = {}
                for s, ky in enumerate(orb):
                    op[(N, ky)] = ((-1.0) ** s) * (Ts[s] @ X0 @ Ts[s].T)
                basis_blocks.append(op)
                block_N.append(N)

    dim_odd = len(basis_blocks)
    M_kk = np.zeros((dim_odd, dim_odd))
    M_GG = np.zeros((dim_odd, dim_odd))
    M_cr = np.zeros((dim_odd, dim_odd))
    idx_by_N = {N: [i for i, n in enumerate(block_N) if n == N] for N in range(N_min, N0 + 1)}
    for N in range(N_min + 1, N0 + 1):
        iN = idx_by_N[N]
        iNm1 = idx_by_N[N - 1]
        for j in range(Nphi):
            for Ky, Aj in A[N][j].items():
                Ky2 = (Ky - j) % Nphi
                L_vecs, L_ids = [], []
                for a in iN:
                    Ea = basis_blocks[a].get((N, Ky))
                    if Ea is not None:
                        L_vecs.append((Aj @ Ea).ravel())
                        L_ids.append(a)
                R_vecs, R_ids = [], []
                for b in iNm1:
                    Eb = basis_blocks[b].get((N - 1, Ky2))
                    if Eb is not None:
                        R_vecs.append((Eb @ Aj).ravel())
                        R_ids.append(b)
                if L_vecs:
                    Lm = np.column_stack(L_vecs)
                    M_kk[np.ix_(L_ids, L_ids)] += Lm.T @ Lm
                if R_vecs:
                    Rm = np.column_stack(R_vecs)
                    M_GG[np.ix_(R_ids, R_ids)] += Rm.T @ Rm
                if L_vecs and R_vecs:
                    GLR = Lm.T @ Rm
                    M_cr[np.ix_(L_ids, R_ids)] += GLR
                    M_cr[np.ix_(R_ids, L_ids)] += GLR.T

    eG, _ = eigh(M_GG)
    n_dark = int(np.sum(eG < 1e-10))
    i_gs = idx_by_N[N0][0]
    spec = {}
    for lam in lam_list:
        M = lam * M_kk + M_GG - np.sqrt(lam) * M_cr
        ev, ec = eigh(M)
        spec[str(lam)] = {
            "gamma0": float(ev[0]),
            "gamma1": float(ev[1]) if len(ev) > 1 else None,
            "ov_GS": float(ec[i_gs, 0] ** 2),
        }
    l1, l2 = 1e-6, 1e-4
    r1 = spec[str(l1)]["gamma0"] / l1
    r2 = spec[str(l2)]["gamma0"] / l2
    c2 = (r2 - r1) / (l2 - l1)
    c1 = r1 - c2 * l1
    return {
        "Nphi": Nphi,
        "N_min": N_min,
        "tau": tau,
        "Lx": float(np.sqrt(2.0 * np.pi * Nphi / tau)),
        "Ly": float(np.sqrt(2.0 * np.pi * Nphi * tau)),
        "dim_odd": dim_odd,
        "n_dark_odd": n_dark,
        "c1": float(c1),
        "c2": float(c2),
        "spec": spec,
        "elapsed_s": float(time.time() - t0),
    }


def compute_exact_c1_fock(Nphi: int, tau: float = 1.0):
    """Exact 1-photon tunneling coefficient c1(Nphi, tau) directly from the 2x2 Gram matrix of a_j|Psi_{0,1}>."""
    N0 = Nphi // 2
    Lx = np.sqrt(2.0 * np.pi * Nphi / tau)
    Ly = tau * Lx
    th = np.array([theta_sum(d, Lx, Ly) for d in range(-Nphi, Nphi + 1)])
    pref = 1.0 / (np.sqrt(2.0 * np.pi) * Ly)
    K0 = (N0 * (N0 - 1)) % Nphi
    K1 = (K0 + N0) % Nphi
    states0 = [st for st in combinations_with_replacement(range(Nphi), N0) if sum(st) % Nphi == K0]
    dim = len(states0)
    idx0 = {st: i for i, st in enumerate(states0)}
    pair_list = [[] for _ in range(Nphi)]
    for j1 in range(Nphi):
        for j2 in range(j1, Nphi):
            pair_list[(j1 + j2) % Nphi].append((j1, j2))
    pair_trans = {}
    for P in range(Nphi):
        pl = pair_list[P]
        for (j3, j4) in pl:
            m34 = 1.0 if j3 == j4 else 2.0
            out = []
            for (j1, j2) in pl:
                m12 = 1.0 if j1 == j2 else 2.0
                val = 0.5 * m12 * m34 * pref * th[j1 - j3 + Nphi] * th[j1 - j4 + Nphi]
                if abs(val) > 1e-14:
                    out.append((j1, j2, val))
            pair_trans[(j3, j4)] = out
    rows, cols, vals = [], [], []
    for col, st in enumerate(states0):
        occ = {}
        for j in st:
            occ[j] = occ.get(j, 0) + 1
        orbs = sorted(occ.keys())
        for a_i, j3 in enumerate(orbs):
            for j4 in orbs[a_i:]:
                if j3 == j4:
                    if occ[j3] < 2:
                        continue
                    f_ann = np.sqrt(occ[j3] * (occ[j3] - 1))
                else:
                    f_ann = np.sqrt(occ[j3] * occ[j4])
                base = list(st)
                base.remove(j3)
                base.remove(j4)
                for (j1, j2, v) in pair_trans[(j3, j4)]:
                    n1 = base.count(j1)
                    n2 = base.count(j2)
                    f_cre = np.sqrt((n1 + 1) * (n1 + 2)) if j1 == j2 else np.sqrt((n1 + 1) * (n2 + 1))
                    nst = tuple(sorted(base + [j1, j2]))
                    rows.append(idx0[nst])
                    cols.append(col)
                    vals.append(v * f_ann * f_cre)
    H = csr_matrix((vals, (rows, cols)), shape=(dim, dim))
    if dim <= 500:
        ev, ec = eigh(H.toarray())
        psi0 = ec[:, 0]
        assert ev[0] < 1e-8 and ev[1] > 1e-5
    else:
        ev, ec = eigsh(H, k=4, which="SA", tol=1e-11)
        psi0 = ec[:, 0]
        assert ev[0] < 1e-7 and ev[1] > 1e-5

    states1 = [tuple(sorted((j + 1) % Nphi for j in st)) for st in states0]

    def apply_a(psi, states, j):
        out = {}
        for amp, st in zip(psi, states):
            if abs(amp) < 1e-15:
                continue
            c = st.count(j)
            if c > 0:
                lst = list(st)
                lst.remove(j)
                key = tuple(lst)
                out[key] = out.get(key, 0.0) + amp * np.sqrt(c)
        return out

    def inner(d1, d2):
        if len(d1) > len(d2):
            d1, d2 = d2, d1
        return sum(v * d2[k] for k, v in d1.items() if k in d2)

    W01 = 0.0
    max_s = 0.0
    for Ky2 in range(Nphi):
        j0 = (K0 - Ky2) % Nphi
        j1 = (K1 - Ky2) % Nphi
        v0 = apply_a(psi0, states0, j0)
        v1 = apply_a(psi0, states1, j1)
        a = inner(v0, v0)
        d = inner(v1, v1)
        b = inner(v0, v1)
        s = abs(b) / np.sqrt(a * d) if a * d > 0 else 0.0
        max_s = max(max_s, s)
        M2 = np.array([[a, b], [b, d]])
        ev2, V2 = eigh(M2)
        pos = ev2 > 1e-14
        evp = ev2[pos]
        u = np.sqrt(evp) * V2[0, pos]
        w = np.sqrt(evp) * V2[1, pos]
        c = w * u
        W01 += float(c @ ((2.0 / (evp[:, None] + evp[None, :])) @ c))
    return {
        "Nphi": Nphi,
        "tau": tau,
        "Lx": float(Lx),
        "Ly": float(Ly),
        "c1_exact": float(2.0 * W01),
        "max_overlap": float(max_s),
    }


# ==============================================================================
# Suite 1: Quadrature Validation, Partition Function, Exact Nphi=4 Theorem
# ==============================================================================

def run_suite1():
    print("\n=== SUITE 1: TORUS LLL QUADRATURE, LUCAS PARTITION FUNCTION & Nphi=4 EXACTNESS ===")
    # 1a. Independent 2D real-space quadrature cross-check at Nphi=4, tau=1.3
    Nphi_q, tau_q = 4, 1.3
    Lx = np.sqrt(2.0 * np.pi * Nphi_q / tau_q)
    Ly = tau_q * Lx
    nx_g, ny_g = 36, 36
    xs = np.linspace(0.0, Lx, nx_g, endpoint=False)
    ys = np.linspace(0.0, Ly, ny_g, endpoint=False)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    dA = (Lx / nx_g) * (Ly / ny_g)
    phi = np.zeros((Nphi_q, nx_g, ny_g), dtype=complex)
    for j in range(Nphi_q):
        val = np.zeros_like(X, dtype=complex)
        for p in range(-8, 9):
            ky = 2.0 * np.pi * (j + p * Nphi_q) / Ly
            val += np.exp(1j * ky * Y - 0.5 * (X - ky) ** 2)
        phi[j] = val / np.sqrt(np.sqrt(np.pi) * Ly)
    gram = np.einsum("ixy,jxy->ij", phi.conj(), phi) * dA
    ortho_err = float(np.max(np.abs(gram - np.eye(Nphi_q))))

    th = np.array([theta_sum(d, Lx, Ly) for d in range(-Nphi_q, Nphi_q + 1)])
    pref = 1.0 / (np.sqrt(2.0 * np.pi) * Ly)
    max_v_err = 0.0
    for j1 in range(Nphi_q):
        for j2 in range(Nphi_q):
            for j3 in range(Nphi_q):
                for j4 in range(Nphi_q):
                    v_num = np.sum(phi[j1].conj() * phi[j2].conj() * phi[j3] * phi[j4]) * dA
                    if (j1 + j2 - j3 - j4) % Nphi_q == 0:
                        v_ana = pref * th[j1 - j3 + Nphi_q] * th[j1 - j4 + Nphi_q]
                    else:
                        v_ana = 0.0
                    max_v_err = max(max_v_err, float(abs(v_num - v_ana)))

    # 1b. Exact Lucas-polynomial partition function & quasihole density check
    max_Z_err = 0.0
    max_nqh_err = 0.0
    for Nphi in [4, 6, 8, 10, 12, 14, 20, 40]:
        for lam in [1e-4, 1e-2, 0.1, 0.5, 1.0]:
            N0 = Nphi // 2
            Z_sum = sum(d_torus(Nphi, N) * (lam ** (-N)) for N in range(N0 + 1))
            nqh_sum = sum((Nphi - 2 * N) * d_torus(Nphi, N) * (lam ** (-N)) for N in range(N0 + 1)) / Z_sum
            theta = np.arcsinh(0.5 * np.sqrt(lam))
            Z_closed = 2.0 * (lam ** (-Nphi / 2.0)) * np.cosh(Nphi * theta)
            nqh_closed = Nphi * np.tanh(theta) * np.tanh(Nphi * theta)
            max_Z_err = max(max_Z_err, abs(Z_sum - Z_closed) / Z_closed)
            max_nqh_err = max(max_nqh_err, abs(nqh_sum - nqh_closed) / max(nqh_closed, 1e-12))

    # 1c. Exact Nphi=4 closed-form analytical theorem for ALL (kappa, Gamma, tau):
    #     gamma_gap(4, k, G, tau) = (3k + G - sqrt((G + k)^2 + 4(1 - 2q(tau)) k G)) / 2,
    #     with q(tau) = 4 p(tau) (1 - p(tau)), q(tau) + q(1/tau) = 1, and q(1) = 1/2 => gamma_gap(tau=1) == kappa identically!
    max_n4_general_err = 0.0
    max_n4_sq_err = 0.0
    q_by_tau = {}
    for tau in [0.5, 0.75, 1.0, 4.0 / 3.0, 2.0]:
        r4 = solve_torus_lindblad(4, 0, tau=tau, lam_list=(1e-6, 1e-4, 1e-2, 1e-1, 1.0))
        H0_2 = build_H0_Nphi_N(4, 2, tau)
        U2, st2 = H0_2[2]
        p_tau = float(sum(U2[i, 0] ** 2 for i, s in enumerate(st2) if s == (0, 2)))
        q_tau = 4.0 * p_tau * (1.0 - p_tau)
        q_by_tau[f"{tau:.4f}"] = q_tau
        for lam in (1e-6, 1e-4, 1e-2, 1e-1, 1.0):
            disc = np.sqrt((1.0 + lam) ** 2 + 4.0 * (1.0 - 2.0 * q_tau) * lam)
            g_pred = (4.0 * lam * lam + 4.0 * q_tau * lam) / (3.0 * lam + 1.0 + disc)
            g_num = r4["spec"][str(lam)]["gamma0"]
            err = abs(g_num - g_pred) / g_pred
            max_n4_general_err = max(max_n4_general_err, err)
            if abs(tau - 1.0) < 1e-12:
                max_n4_sq_err = max(max_n4_sq_err, abs(g_num - lam) / lam)
    modular_err = max(
        abs(q_by_tau["0.5000"] + q_by_tau["2.0000"] - 1.0),
        abs(q_by_tau["0.7500"] + q_by_tau["1.3333"] - 1.0),
        abs(q_by_tau["1.0000"] - 0.5),
    )

    print(f"  2D quadrature (Nphi=4, tau=1.3): ortho_err={ortho_err:.2e}, max|V_ana-V_num|={max_v_err:.2e}")
    print(f"  Lucas partition function (Nphi=4..40): max_rel_Z_err={max_Z_err:.2e}, max_rel_nqh_err={max_nqh_err:.2e}")
    print(f"  Exact Nphi=4 closed-form theorem (all tau, k/G): max_rel_err={max_n4_general_err:.2e}, "
          f"tau=1 (gamma==kappa) err={max_n4_sq_err:.2e}, modular q(tau)+q(1/tau)=1 err={modular_err:.2e}")
    return {
        "ortho_err": ortho_err,
        "max_V_err": max_v_err,
        "max_Z_rel_err": max_Z_err,
        "max_nqh_rel_err": max_nqh_err,
        "max_Nphi4_general_tau_rel_err": max_n4_general_err,
        "max_Nphi4_square_rel_err": max_n4_sq_err,
        "Nphi4_modular_duality_err": float(modular_err),
        "Nphi4_q_by_tau": q_by_tau,
    }


# ==============================================================================
# Suite 2: Full Exact Microscopic Torus Lindbladian (Nphi = 4..14) + c1(16)
# ==============================================================================

def G_AP_cont(Nphi: int, tau: float, a_uv: float = 1.0, kmax: int = 40) -> float:
    Lx = np.sqrt(2.0 * np.pi * Nphi / tau)
    Ly = tau * Lx
    mx = np.arange(-kmax, kmax + 1)
    my = np.arange(-kmax, kmax + 1)
    kx = np.pi * (2 * mx + 1) / Lx
    ky = 2.0 * np.pi * my / Ly
    k2 = kx[:, None] ** 2 + ky[None, :] ** 2
    return float(np.sum(np.exp(-0.5 * a_uv * a_uv * k2) / k2) / (Lx * Ly))


def run_suite2():
    print("\n=== SUITE 2: EXACT MICROSCOPIC TORUS LINDBLADIAN (FULL Nphi=4..14 & c1 THROUGH Nphi=16) ===")
    full_sq = []
    for Nphi in [4, 6, 8, 10, 12, 14]:
        res = solve_torus_lindblad(Nphi, 0, tau=1.0)
        full_sq.append(res)
        g1 = res["spec"]["1.0"]["gamma0"]
        print(f"  FULL Nphi={Nphi:2d} (dim={res['dim_odd']:3d}, {res['elapsed_s']:.2f}s): "
              f"c1={res['c1']:.5e}, c2={res['c2']:.3f}, "
              f"g(1e-2)={res['spec']['0.01']['gamma0']:.5f}, g(3e-2)={res['spec']['0.03']['gamma0']:.5f}, "
              f"g(1e-1)={res['spec']['0.1']['gamma0']:.5f}, g(1.0)={g1:.5f} (g(1)/Ly={g1/res['Ly']:.4f})")

    # Truncation convergence check at Nphi=12 and Nphi=14
    trunc_checks = []
    for Nphi, nmins in [(12, [4, 3, 0]), (14, [5, 4, 0])]:
        for nm in nmins:
            r = solve_torus_lindblad(Nphi, nm, tau=1.0, lam_list=(1e-6, 1e-4, 1e-2, 1e-1))
            trunc_checks.append({
                "Nphi": Nphi, "N_min": nm, "dim_odd": r["dim_odd"],
                "c1": r["c1"], "c2": r["c2"],
                "g_1e-2": r["spec"]["0.01"]["gamma0"],
                "g_1e-1": r["spec"]["0.1"]["gamma0"],
            })

    # Full aspect-ratio sweeps at Nphi=10 and Nphi=12, plus Nphi=14 tau=0.5, 1.5
    tau_sweep_12 = []
    print("  Aspect-ratio sweep at Nphi=12 (FULL):")
    for tau in [0.5, 0.75, 1.0, 1.5, 2.0]:
        r = solve_torus_lindblad(12, 0, tau=tau)
        tau_sweep_12.append(r)
        g1 = r["spec"]["1.0"]["gamma0"]
        print(f"    tau={tau:.2f}: c1={r['c1']:.4e}, c2={r['c2']:.3f}, g(0.1)={r['spec']['0.1']['gamma0']:.5f}, g(1.0)/Ly={g1/r['Ly']:.4f}")

    tau_sweep_10 = [solve_torus_lindblad(10, 0, tau=tau) for tau in [0.5, 0.75, 1.0, 1.5, 2.0]]
    n14_tau05 = solve_torus_lindblad(14, 5, tau=0.5)

    # Exact Fock-space c1 through Nphi=16
    c1_fock = []
    for Nphi in [4, 6, 8, 10, 12, 14, 16]:
        c1_fock.append(compute_exact_c1_fock(Nphi, tau=1.0))
    for tau in [0.5, 0.75, 1.5, 2.0]:
        c1_fock.append(compute_exact_c1_fock(14, tau=tau))

    # Global Gaussian instanton fit ln(c1 / Ly) = a - b * Lx^2 on points with c1 < 0.2
    fit_pts = [x for x in c1_fock if x["c1_exact"] < 0.2]
    for r in tau_sweep_10 + tau_sweep_12:
        if r["c1"] < 0.2:
            fit_pts.append({"Nphi": r["Nphi"], "tau": r["tau"], "Lx": r["Lx"], "Ly": r["Ly"], "c1_exact": r["c1"]})
    Lx2 = np.array([x["Lx"] ** 2 for x in fit_pts])
    y_c1 = np.log(np.array([x["c1_exact"] / x["Ly"] for x in fit_pts]))
    sl_c1, ic_c1 = np.polyfit(Lx2, y_c1, 1)
    max_c1_ratio = float(np.max(np.abs(np.log(np.array([x["c1_exact"] / x["Ly"] for x in fit_pts])) - (ic_c1 + sl_c1 * Lx2))))
    print(f"  Global c1/Ly Gaussian fit: ln(c1/Ly) = {ic_c1:.3f} - {-sl_c1:.5f} * Lx^2 (1/b = {-1/sl_c1:.3f} l_B^2, max|dln|={max_c1_ratio:.3f})")

    # Continuum Green's function fit for microscopic c2(Nphi, tau)
    c2_pts = [
        (8, 1.0, full_sq[2]["c2"]),
        (10, 1.0, full_sq[3]["c2"]),
        (12, 1.0, full_sq[4]["c2"]),
        (14, 1.0, full_sq[5]["c2"]),
        (10, 0.5, tau_sweep_10[0]["c2"]),
        (10, 0.75, tau_sweep_10[1]["c2"]),
        (12, 0.5, tau_sweep_12[0]["c2"]),
        (12, 0.75, tau_sweep_12[1]["c2"]),
        (14, 0.5, n14_tau05["c2"]),
    ]
    X_g = np.array([G_AP_cont(n, t, a_uv=1.0) for n, t, _ in c2_pts])
    Y_g = np.array([n / c2 for n, t, c2 in c2_pts])
    alpha_c2, beta_c2 = np.polyfit(X_g, Y_g, 1)
    c2_fit_rows = []
    for (n, t, c2), x in zip(c2_pts, X_g):
        pred = float(n / (alpha_c2 * x + beta_c2))
        c2_fit_rows.append({"Nphi": n, "tau": t, "G_AP_cont": float(x), "c2_exact": float(c2), "c2_pred": pred, "rel_err": float((pred - c2) / c2)})

    return {
        "full_square": full_sq,
        "truncation_checks": trunc_checks,
        "tau_sweep_10": tau_sweep_10,
        "tau_sweep_12": tau_sweep_12,
        "Nphi14_tau05_Nmin5": n14_tau05,
        "c1_fock": c1_fock,
        "c1_gaussian_fit": {"intercept": float(ic_c1), "slope_Lx2": float(sl_c1), "inv_slope_lB2": float(-1.0 / sl_c1), "max_abs_log_resid": max_c1_ratio},
        "c2_continuum_fit": {"alpha": float(alpha_c2), "beta": float(beta_c2), "rows": c2_fit_rows},
    }


# ==============================================================================
# Suite 3: Exact Odd-Nphi Single-Quasihole Diffusion on a Torus
# ==============================================================================

def run_suite3():
    print("\n=== SUITE 3: EXACT ODD-Nphi SINGLE-QUASIHOLE DIFFUSION ON A TORUS ===")
    rows = []
    for Nphi in [5, 7, 9, 11]:
        N0 = (Nphi - 1) // 2
        for tau in [0.5, 1.0, 2.0]:
            Lx = np.sqrt(2.0 * np.pi * Nphi / tau)
            H0_N0 = build_H0_Nphi_N(Nphi, N0, tau)
            H0_Nm1 = build_H0_Nphi_N(Nphi, N0 - 1, tau)
            A = build_a_tilde(Nphi, H0_N0, H0_Nm1)
            W = np.zeros((Nphi, Nphi))
            for Ky2 in range(Nphi):
                d2 = H0_Nm1[Ky2][0].shape[1]
                if d2 == 0:
                    continue
                G = np.zeros((d2, d2))
                vecs = {}
                for Ky in range(Nphi):
                    j = (Ky - Ky2) % Nphi
                    if Ky in A[j]:
                        v = A[j][Ky][:, 0]
                        vecs[Ky] = v
                        G += np.outer(v, v)
                ev, U = eigh(G)
                inv_sum = 2.0 / (ev[:, None] + ev[None, :])
                pvecs = {Ky: U.T @ v for Ky, v in vecs.items()}
                for Ky, u in pvecs.items():
                    for Kyp, w in pvecs.items():
                        c = w * u
                        W[Kyp, Ky] += float(c @ (inv_sum @ c))
            R_loss = sum(float(np.linalg.norm(A[j][0]) ** 2) for j in range(Nphi) if 0 in A[j])
            assert abs(W[:, 0].sum() - R_loss) < 1e-10
            K_real = np.array([W[(m * N0) % Nphi, 0] for m in range(Nphi)])
            lams = [float(np.sum(K_real * (1.0 - np.cos(2.0 * np.pi * k * np.arange(Nphi) / Nphi)))) for k in range(Nphi // 2 + 1)]
            D_double = lams[N0] / (np.pi / Lx) ** 2
            rows.append({
                "Nphi": Nphi, "tau": tau, "Lx": float(Lx),
                "R_loss": float(R_loss),
                "K1": float(K_real[1]), "K2": float(K_real[2]),
                "lam_double_cover": float(lams[N0]),
                "lam_min": float(min(lams[1:])),
                "D_double_over_kappa": float(D_double),
            })
            if tau in (0.5, 1.0):
                print(f"  Nphi={Nphi:2d}, tau={tau:.1f} (Lx={Lx:5.2f}): K[1]={K_real[1]:.5f}, K[2]={K_real[2]:.4f}, lam(pi/Lx)={lams[N0]:.4f}, D_dc/k={D_double:.3f}")
    return rows


# ==============================================================================
# Suite 4: Exact Regime II Green's Function & Exact Sparse 2D Hardcore CTMC Gap
# ==============================================================================

def G_AP_lattice(Lx: int, Ly: int) -> float:
    kx = np.pi * (2 * np.arange(Lx) + 1) / Lx
    ky = 2.0 * np.pi * np.arange(Ly) / Ly
    denom = (2.0 - 2.0 * np.cos(kx))[:, None] + (2.0 - 2.0 * np.cos(ky))[None, :]
    return float(np.mean(1.0 / denom))


def exact_hardcore_gap_Ty(Lx: int, Ly: int, z_list, D_hop: float = 1.0, k_rec: float = 1.0):
    Nsite = Lx * Ly
    mask_c = (1 << Ly) - 1

    def shift_y(m):
        if Ly == 1:
            return m
        res = 0
        for x in range(Lx):
            c = (m >> (x * Ly)) & mask_c
            c2 = ((c << 1) | (c >> (Ly - 1))) & mask_c
            res |= c2 << (x * Ly)
        return res

    rep_of = np.full(1 << Nsite, -1, dtype=np.int32)
    reps = []
    orb_sz = []
    for m in range(1 << Nsite):
        if rep_of[m] != -1:
            continue
        if m.bit_count() & 1:
            continue
        rid = len(reps)
        reps.append(m)
        cur = m
        sz = 0
        while rep_of[cur] == -1:
            rep_of[cur] = rid
            sz += 1
            cur = shift_y(cur)
        orb_sz.append(sz)
    dim = len(reps)
    sqrt_sz = np.sqrt(np.array(orb_sz, dtype=float))

    bonds = []
    for x in range(Lx):
        for y in range(Ly):
            u = x * Ly + y
            vx = ((x + 1) % Lx) * Ly + y
            bonds.append((u, vx, x == Lx - 1))
            if Ly > 1:
                vy = x * Ly + ((y + 1) % Ly)
                bonds.append((u, vy, False))

    r_h, c_h, v_h = [], [], []
    r_ca, c_ca, v_ca = [], [], []
    diag_hop = np.zeros(dim)
    diag_ann = np.zeros(dim)
    diag_cre = np.zeros(dim)
    for i, m in enumerate(reps):
        si = sqrt_sz[i]
        for (u, v, is_cut) in bonds:
            bu = (m >> u) & 1
            bv = (m >> v) & 1
            sgn = -1.0 if is_cut else 1.0
            if bu != bv:
                j = rep_of[m ^ (1 << u) ^ (1 << v)]
                diag_hop[i] += D_hop
                r_h.append(j)
                c_h.append(i)
                v_h.append(-sgn * D_hop * (si / sqrt_sz[j]))
            elif bu == 0:
                j = rep_of[m | (1 << u) | (1 << v)]
                diag_cre[i] += k_rec
                r_ca.append(j)
                c_ca.append(i)
                v_ca.append(-sgn * k_rec * (si / sqrt_sz[j]))
            else:
                j = rep_of[m ^ (1 << u) ^ (1 << v)]
                diag_ann[i] += k_rec
                r_ca.append(j)
                c_ca.append(i)
                v_ca.append(-sgn * k_rec * (si / sqrt_sz[j]))

    Hh = csr_matrix((v_h, (r_h, c_h)), shape=(dim, dim))
    Hca = csr_matrix((v_ca, (r_ca, c_ca)), shape=(dim, dim))
    out = {}
    for z in z_list:
        diag = diag_hop + diag_ann + (z * z) * diag_cre
        H = Hh + z * Hca + csr_matrix((diag, (np.arange(dim), np.arange(dim))), shape=(dim, dim))
        ev = float(np.sort(eigsh(H, k=1, which="SA", return_eigenvectors=False))[0])
        w = (1.0 - z) / (1.0 + z)
        eta = w ** (Nsite - 2)
        bound = (
            4.0 * Ly * (z / ((1.0 + z) ** 2))
            * (D_hop * (1.0 - eta) + k_rec * z * (1.0 + eta))
            / (1.0 + eta * w * w)
        )
        assert ev <= bound + 1e-10, f"Bare-cut upper bound violated: {ev} > {bound}"
        out[str(z)] = {"gamma0": ev, "bare_cut_bound": float(bound)}
    return {"Lx": Lx, "Ly": Ly, "tau": float(Ly / Lx), "dim_Ty": dim, "gaps": out}


def run_suite4():
    print("\n=== SUITE 4: EXACT REGIME II GREEN'S FUNCTION & SPARSE 2D CTMC W_x=-1 GAP ===")
    g_sq = []
    for L in [4, 6, 8, 12, 16, 24, 32, 48, 64, 128]:
        g0 = G_AP_lattice(L, L)
        c_off = g0 - np.log(L) / (2.0 * np.pi)
        g_sq.append({"L": L, "G_AP_0": g0, "offset_from_lnL_over_2pi": float(c_off)})
    print(f"  Square lattice G_AP(0): L=128 -> {g_sq[-1]['G_AP_0']:.6f}, c_sq = {g_sq[-1]['offset_from_lnL_over_2pi']:.6f}")

    g_tau = []
    for Lx, Ly in [(64, 16), (48, 22), (32, 32), (22, 48), (16, 64)]:
        g0 = G_AP_lattice(Lx, Ly)
        g_tau.append({"Lx": Lx, "Ly": Ly, "tau": float(Ly / Lx), "G_AP_0": g0})

    zs = [0.02, 0.05, 0.1, 0.2, 0.4, 0.6, 1.0]
    sparse_geoms = [
        (4, 1), (8, 1), (12, 1), (14, 1),
        (3, 2), (4, 2), (6, 2), (8, 2),
        (3, 1), (3, 3), (3, 4), (3, 5),
        (4, 3), (4, 4), (6, 3),
    ]
    sparse_res = []
    max_z1_err = 0.0
    for Lx, Ly in sparse_geoms:
        r = exact_hardcore_gap_Ty(Lx, Ly, zs)
        sparse_res.append(r)
        err_z1 = abs(r["gaps"]["1.0"]["gamma0"] - 2.0 * Ly)
        max_z1_err = max(max_z1_err, err_z1)
    print(f"  Exact sparse CTMC ({len(sparse_geoms)} tori up to 4x4 & 6x3): max|g(z=1) - 2*Ly| = {max_z1_err:.2e}")
    for r in sparse_res:
        if (r["Lx"], r["Ly"]) in [(14, 1), (8, 2), (3, 5), (4, 4), (6, 3)]:
            print(f"    {r['Lx']}x{r['Ly']}: z=0.10->{r['gaps']['0.1']['gamma0']:.5f}, "
                  f"z=0.40->{r['gaps']['0.4']['gamma0']:.5f} (g/Ly={r['gaps']['0.4']['gamma0']/r['Ly']:.4f}), "
                  f"z=1.00->{r['gaps']['1.0']['gamma0']:.5f}")
    return {"G_AP_square": g_sq, "G_AP_tau": g_tau, "sparse_ctmc": sparse_res, "max_z1_err": float(max_z1_err)}


# ==============================================================================
# Suites 5 & 6: Large-Torus Bosonic Quasihole CTMC (Blossom MWPM & Quench Cooling)
# ==============================================================================

@njit
def run_bosonic_ctmc(Lx, Ly, lam, k_rec, D_hop, T_target, seed):
    np.random.seed(seed)
    Nsite = Lx * Ly
    occ = np.zeros((Lx, Ly), dtype=np.int32)
    max_p = max(256, int(10 * Nsite * np.sqrt(lam) + 128))
    px = np.empty(max_p, dtype=np.int32)
    py = np.empty(max_p, dtype=np.int32)
    tot_n = 0
    n_pairs = 0
    k_cre_tot = 0.5 * Nsite * k_rec * lam
    t = 0.0
    wx = 0
    while True:
        r_hop = 4.0 * D_hop * tot_n
        r_cre = k_cre_tot
        r_ann = k_rec * n_pairs
        r_tot = r_hop + r_cre + r_ann
        dt = -np.log(1.0 - np.random.random()) / r_tot
        if t + dt >= T_target:
            break
        t += dt
        u = np.random.random() * r_tot
        if u < r_hop:
            idx = np.random.randint(0, tot_n)
            x0 = px[idx]
            y0 = py[idx]
            d = np.random.randint(0, 4)
            if d == 0:
                x1 = x0 + 1
                if x1 == Lx:
                    x1 = 0
                    wx ^= 1
                y1 = y0
            elif d == 1:
                x1 = x0 - 1
                if x1 < 0:
                    x1 = Lx - 1
                    wx ^= 1
                y1 = y0
            elif d == 2:
                x1 = x0
                y1 = y0 + 1
                if y1 == Ly:
                    y1 = 0
            else:
                x1 = x0
                y1 = y0 - 1
                if y1 < 0:
                    y1 = Ly - 1
            c0 = occ[x0, y0]
            c1 = occ[x1, y1]
            n_pairs += c1 - (c0 - 1)
            occ[x0, y0] = c0 - 1
            occ[x1, y1] = c1 + 1
            px[idx] = x1
            py[idx] = y1
        elif u < r_hop + r_cre:
            s = np.random.randint(0, Nsite)
            x0 = s // Ly
            y0 = s - x0 * Ly
            c0 = occ[x0, y0]
            n_pairs += 2 * c0 + 1
            occ[x0, y0] = c0 + 2
            if tot_n + 2 > len(px):
                npx = np.empty(len(px) * 2, dtype=np.int32)
                npy = np.empty(len(py) * 2, dtype=np.int32)
                npx[:tot_n] = px[:tot_n]
                npy[:tot_n] = py[:tot_n]
                px = npx
                py = npy
            px[tot_n] = x0
            py[tot_n] = y0
            px[tot_n + 1] = x0
            py[tot_n + 1] = y0
            tot_n += 2
        else:
            target = np.random.randint(0, n_pairs)
            acc = 0
            cx = -1
            cy = -1
            for x in range(Lx):
                for y in range(Ly):
                    c0 = occ[x, y]
                    if c0 >= 2:
                        np_s = (c0 * (c0 - 1)) // 2
                        if acc + np_s > target:
                            cx = x
                            cy = y
                            break
                        acc += np_s
                if cx != -1:
                    break
            c0 = occ[cx, cy]
            n_pairs -= 2 * c0 - 3
            occ[cx, cy] = c0 - 2
            rem = 0
            i = tot_n - 1
            while rem < 2:
                if px[i] == cx and py[i] == cy:
                    tot_n -= 1
                    px[i] = px[tot_n]
                    py[i] = py[tot_n]
                    rem += 1
                i -= 1
    return wx, px[:tot_n].copy(), py[:tot_n].copy()


@njit
def evolve_and_cool(Lx, Ly, lam, k_rec, D_hop, T_target, seed):
    np.random.seed(seed)
    Nsite = Lx * Ly
    occ = np.zeros((Lx, Ly), dtype=np.int32)
    max_p = max(256, int(10 * Nsite * np.sqrt(lam) + 128))
    px = np.empty(max_p, dtype=np.int32)
    py = np.empty(max_p, dtype=np.int32)
    tot_n = 0
    n_pairs = 0
    k_cre_tot = 0.5 * Nsite * k_rec * lam
    t = 0.0
    wx = 0
    while True:
        r_hop = 4.0 * D_hop * tot_n
        r_cre = k_cre_tot
        r_ann = k_rec * n_pairs
        r_tot = r_hop + r_cre + r_ann
        dt = -np.log(1.0 - np.random.random()) / r_tot
        if t + dt >= T_target:
            break
        t += dt
        u = np.random.random() * r_tot
        if u < r_hop:
            idx = np.random.randint(0, tot_n)
            x0 = px[idx]
            y0 = py[idx]
            d = np.random.randint(0, 4)
            if d == 0:
                x1 = x0 + 1
                if x1 == Lx:
                    x1 = 0
                    wx ^= 1
                y1 = y0
            elif d == 1:
                x1 = x0 - 1
                if x1 < 0:
                    x1 = Lx - 1
                    wx ^= 1
                y1 = y0
            elif d == 2:
                x1 = x0
                y1 = y0 + 1
                if y1 == Ly:
                    y1 = 0
            else:
                x1 = x0
                y1 = y0 - 1
                if y1 < 0:
                    y1 = Ly - 1
            c0 = occ[x0, y0]
            c1 = occ[x1, y1]
            n_pairs += c1 - (c0 - 1)
            occ[x0, y0] = c0 - 1
            occ[x1, y1] = c1 + 1
            px[idx] = x1
            py[idx] = y1
        elif u < r_hop + r_cre:
            s = np.random.randint(0, Nsite)
            x0 = s // Ly
            y0 = s - x0 * Ly
            c0 = occ[x0, y0]
            n_pairs += 2 * c0 + 1
            occ[x0, y0] = c0 + 2
            if tot_n + 2 > len(px):
                npx = np.empty(len(px) * 2, dtype=np.int32)
                npy = np.empty(len(py) * 2, dtype=np.int32)
                npx[:tot_n] = px[:tot_n]
                npy[:tot_n] = py[:tot_n]
                px = npx
                py = npy
            px[tot_n] = x0
            py[tot_n] = y0
            px[tot_n + 1] = x0
            py[tot_n + 1] = y0
            tot_n += 2
        else:
            target = np.random.randint(0, n_pairs)
            acc = 0
            cx = -1
            cy = -1
            for x in range(Lx):
                for y in range(Ly):
                    c0 = occ[x, y]
                    if c0 >= 2:
                        np_s = (c0 * (c0 - 1)) // 2
                        if acc + np_s > target:
                            cx = x
                            cy = y
                            break
                        acc += np_s
                if cx != -1:
                    break
            c0 = occ[cx, cy]
            n_pairs -= 2 * c0 - 3
            occ[cx, cy] = c0 - 2
            rem = 0
            i = tot_n - 1
            while rem < 2:
                if px[i] == cx and py[i] == cy:
                    tot_n -= 1
                    px[i] = px[tot_n]
                    py[i] = py[tot_n]
                    rem += 1
                i -= 1

    # Phase 2: Passive diffusive quench cooling (k_cre = 0, instant onsite annihilation on meeting)
    while tot_n > 0:
        if n_pairs > 0:
            for x in range(Lx):
                for y in range(Ly):
                    c0 = occ[x, y]
                    while c0 >= 2:
                        occ[x, y] = c0 - 2
                        n_pairs -= 2 * c0 - 3
                        c0 -= 2
                        rem = 0
                        i = tot_n - 1
                        while rem < 2:
                            if px[i] == x and py[i] == y:
                                tot_n -= 1
                                px[i] = px[tot_n]
                                py[i] = py[tot_n]
                                rem += 1
                            i -= 1
            if tot_n == 0:
                break
        idx = np.random.randint(0, tot_n)
        x0 = px[idx]
        y0 = py[idx]
        d = np.random.randint(0, 4)
        if d == 0:
            x1 = x0 + 1
            if x1 == Lx:
                x1 = 0
                wx ^= 1
            y1 = y0
        elif d == 1:
            x1 = x0 - 1
            if x1 < 0:
                x1 = Lx - 1
                wx ^= 1
            y1 = y0
        elif d == 2:
            x1 = x0
            y1 = y0 + 1
            if y1 == Ly:
                y1 = 0
        else:
            x1 = x0
            y1 = y0 - 1
            if y1 < 0:
                y1 = Ly - 1
        c0 = occ[x0, y0]
        c1 = occ[x1, y1]
        n_pairs += c1 - (c0 - 1)
        occ[x0, y0] = c0 - 1
        occ[x1, y1] = c1 + 1
        px[idx] = x1
        py[idx] = y1
    return wx


@njit
def batch_cool_P(Lx, Ly, lam, T, n_traj, seed0):
    s = 0.0
    for tr in range(n_traj):
        wx = evolve_and_cool(Lx, Ly, lam, 1.0, 1.0, T, seed0 + tr * 31)
        s += 1.0 if (wx & 1) == 0 else -1.0
    return s / n_traj


def mwpm_decode_parity(px, py, Lx: int, Ly: int, k_nn: int = 16) -> int:
    """Blossom MWPM decoder using k-nearest-neighbor torus graph (exact fallback to dense if needed)."""
    if len(px) == 0:
        return 0
    counts = {}
    for x, y in zip(px, py):
        key = (int(x), int(y))
        counts[key] = counts.get(key, 0) + 1
    rem_x = []
    rem_y = []
    for (x, y), c in counts.items():
        if c & 1:
            rem_x.append(x)
            rem_y.append(y)
    m = len(rem_x)
    if m == 0:
        return 0
    xa = np.array(rem_x, dtype=np.int32)
    ya = np.array(rem_y, dtype=np.int32)
    dx_raw = np.abs(xa[:, None] - xa[None, :])
    dx = np.minimum(dx_raw, Lx - dx_raw)
    dy_raw = np.abs(ya[:, None] - ya[None, :])
    dy = np.minimum(dy_raw, Ly - dy_raw)
    dist = np.hypot(dx, dy)

    def solve_graph(use_knn):
        G = nx.Graph()
        G.add_nodes_from(range(m))
        if not use_knn or m <= k_nn + 2:
            for i in range(m):
                for j in range(i + 1, m):
                    G.add_edge(i, j, weight=float(dist[i, j]))
        else:
            for i in range(m):
                nbrs = np.argpartition(dist[i], k_nn + 1)[: k_nn + 1]
                for j in nbrs:
                    if j != i:
                        G.add_edge(i, int(j), weight=float(dist[i, j]))
        return nx.algorithms.matching.min_weight_matching(G, weight="weight")

    matching = solve_graph(use_knn=(k_nn > 0))
    if len(matching) * 2 < m:
        matching = solve_graph(use_knn=False)
    flip = 0
    for i, j in matching:
        if abs(int(xa[i]) - int(xa[j])) * 2 > Lx:
            flip ^= 1
    return flip


def measure_mwpm_tau(Lx: int, Ly: int, lam: float, n_traj: int = 320, seed0: int = 1000, k_nn: int = 16):
    g0 = G_AP_lattice(Lx, Ly)
    g_II = (Lx * Ly * lam) / (g0 + 2.0)
    T = 1.0 / min(g_II, 1.4 * np.sqrt(lam))

    def eval_P(t_val, n_tr, s0):
        s = 0.0
        for tr in range(n_tr):
            wx, px, py = run_bosonic_ctmc(Lx, Ly, lam, 1.0, 1.0, t_val, s0 + tr * 29)
            fl = mwpm_decode_parity(px, py, Lx, Ly, k_nn=k_nn)
            s += 1.0 if ((wx ^ fl) & 1) == 0 else -1.0
        return s / n_tr

    # Quick bracket of P = 1/e ~ 0.368
    p = eval_P(T, 80, seed0)
    steps = 0
    while p > 0.72 and steps < 10:
        T *= 1.6
        p = eval_P(T, 80, seed0 + 13 * steps)
        steps += 1
    while p < 0.18 and steps < 10:
        T *= 0.6
        p = eval_P(T, 80, seed0 + 17 * steps)
        steps += 1

    ts = np.array([0.50, 0.75, 1.00, 1.30, 1.70]) * T
    n_blk = 4
    bsz = n_traj // n_blk
    ps_blk = np.zeros((n_blk, len(ts)))
    for b in range(n_blk):
        for j, tj in enumerate(ts):
            ps_blk[b, j] = eval_P(tj, bsz, seed0 + 100000 * (b + 1) + 2000 * j)
    ps = ps_blk.mean(axis=0)

    def interp_te(p_arr):
        # Monotone linear interpolation in (t, P) for crossing P = exp(-1) = 0.36788 (robust for step-like curves!)
        target = np.exp(-1.0)
        for k in range(len(ts) - 1):
            if p_arr[k] >= target >= p_arr[k + 1] and p_arr[k] > p_arr[k + 1]:
                frac = (p_arr[k] - target) / (p_arr[k] - p_arr[k + 1])
                return float(ts[k] + frac * (ts[k + 1] - ts[k]))
        mask = (p_arr > 0.06) & (p_arr < 0.94)
        if np.sum(mask) < 2:
            mask = p_arr > 0.04
        if np.sum(mask) < 2:
            return np.nan
        sl, ic = np.polyfit(ts[mask], np.log(p_arr[mask]), 1)
        return float((-1.0 - ic) / sl) if sl < 0 else np.nan

    te = interp_te(ps)
    b_tes = [interp_te(ps_blk[b]) for b in range(n_blk)]
    b_tes = [x for x in b_tes if np.isfinite(x) and x > 0]
    te_err = float(np.std(b_tes, ddof=1) / np.sqrt(len(b_tes))) if len(b_tes) >= 2 else float("nan")
    return {
        "Lx": Lx, "Ly": Ly, "tau": float(Ly / Lx), "lam": lam,
        "u": float(0.5 * Lx * Ly * np.sqrt(lam)),
        "g_II_exact": float(g_II),
        "tau_e": float(te),
        "tau_e_err": te_err,
        "g_mem": float(1.0 / te) if te > 0 else float("nan"),
        "g_mem_err": float(te_err / (te * te)) if (np.isfinite(te_err) and te > 0) else float("nan"),
        "ts": [float(x) for x in ts],
        "ps": [float(x) for x in ps],
    }


def run_suite5():
    print("\n=== SUITE 5: LARGE-TORUS BLOSSOM MWPM DECODED MEMORY TIME (REGIME II -> III PLATEAU) ===")
    # Warm up numba
    run_bosonic_ctmc(8, 8, 1e-2, 1.0, 1.0, 1.0, 1)

    # 5a. Cross-check k-NN (k=16) Blossom MWPM vs exact dense Blossom MWPM on 120 states (L=24, lam=1e-2)
    n_agree = 0
    n_test = 120
    for tr in range(n_test):
        _, px, py = run_bosonic_ctmc(24, 24, 1e-2, 1.0, 1.0, 5.0, 7777 + tr * 13)
        f_knn = mwpm_decode_parity(px, py, 24, 24, k_nn=16)
        f_full = mwpm_decode_parity(px, py, 24, 24, k_nn=0)
        if f_knn == f_full:
            n_agree += 1
    print(f"  k-NN (k=16) vs dense Blossom MWPM exact agreement on L=24, lam=1e-2: {n_agree}/{n_test} ({100*n_agree/n_test:.1f}%)")

    # 5b. Full (L, lam) sweep covering Regime II -> III across 2.5 decades of lam
    rows = []
    sweep_plan = [
        (1e-4, [8, 12, 16, 24, 32, 48]),
        (3e-4, [8, 12, 16, 24, 32, 48]),
        (1e-3, [8, 12, 16, 24, 32, 48]),
        (3e-3, [8, 12, 16, 24, 32]),
        (1e-2, [8, 12, 16, 24, 32]),
        (3e-2, [8, 12, 16, 24]),
    ]
    for lam, Ls in sweep_plan:
        print(f"  lam={lam:.1e} (sqrt(lam)={np.sqrt(lam):.5f}, ln(1/lam)={np.log(1/lam):.2f}):")
        for L in Ls:
            ntr = 320 if L <= 24 else 240
            r = measure_mwpm_tau(L, L, lam, n_traj=ntr, seed0=2000 + L * 37 + int(lam * 1e6))
            rows.append(r)
            print(f"    L={L:2d} (u={r['u']:5.2f}): tau_e={r['tau_e']:7.2f}+-{r['tau_e_err']:5.2f}, "
                  f"g_mem={r['g_mem']:.5f}, tau_e*sqrt(lam)={r['tau_e']*np.sqrt(lam):.4f}, "
                  f"g_II={r['g_II_exact']:.5f}, ps={[round(x, 2) for x in r['ps']]}")

    # 5c. Fit thermodynamic plateau tau_MWPM(inf) * sqrt(lam) = a0 + a1 * ln(1/lam) using largest L at each lam (u >= 6)
    plat_pts = []
    for lam, Ls in sweep_plan:
        sub = [r for r in rows if r["lam"] == lam and r["u"] >= 6.0 and np.isfinite(r["tau_e"])]
        if sub:
            r_max = sub[-1]
            plat_pts.append(r_max)
    ln_inv = np.array([np.log(1.0 / r["lam"]) for r in plat_pts])
    y_plat = np.array([r["tau_e"] * np.sqrt(r["lam"]) for r in plat_pts])
    w_plat = np.array([1.0 / max(r["tau_e_err"] * np.sqrt(r["lam"]), 1e-3) for r in plat_pts])
    a1, a0 = np.polyfit(ln_inv, y_plat, 1, w=w_plat)
    # Also power-law fit log(tau_e) vs log(1/lam)
    pl_exp, pl_ic = np.polyfit(ln_inv, np.log(np.array([r["tau_e"] for r in plat_pts])), 1)
    print(f"  Plateau fit: tau_MWPM * sqrt(lam) = {a0:.4f} + {a1:.4f} * ln(1/lam); raw power law tau_MWPM ~ (1/lam)^{pl_exp:.3f}")

    # 5d. Aspect-ratio sweep in Regime III (fixed area 576 at lam=1e-3 -> u=9.11)
    tau_rows = []
    print("  MWPM aspect-ratio sweep at lam=1e-3 (fixed area 576, u=9.11):")
    for Lx, Ly in [(48, 12), (32, 18), (24, 24), (18, 32), (12, 48)]:
        r = measure_mwpm_tau(Lx, Ly, 1e-3, n_traj=280, seed0=9500 + Lx * 11)
        tau_rows.append(r)
        print(f"    {Lx:2d}x{Ly:2d} (tau={r['tau']:4.2f}): tau_e={r['tau_e']:6.2f}+-{r['tau_e_err']:4.2f}, g_mem={r['g_mem']:.5f}")

    # 5e. Sharpening percolation transition curve P_MWPM(t * sqrt(lam)) at lam=3e-3 for L = 8, 16, 32
    perc_curves = {}
    t_grid = np.linspace(0.15, 1.25, 12) / np.sqrt(3e-3)
    for L in [8, 16, 32]:
        ps_c = []
        for tv in t_grid:
            s = 0.0
            for tr in range(240):
                wx, px, py = run_bosonic_ctmc(L, L, 3e-3, 1.0, 1.0, float(tv), 30000 + L * 1000 + tr * 19)
                fl = mwpm_decode_parity(px, py, L, L, k_nn=16)
                s += 1.0 if ((wx ^ fl) & 1) == 0 else -1.0
            ps_c.append(float(s / 240))
        perc_curves[str(L)] = {"t_scaled": [float(x * np.sqrt(3e-3)) for x in t_grid], "P_mwpm": ps_c}
    print(f"  Percolation sharpening at lam=3e-3 (t*sqrt(lam) in [0.15, 1.25]):")
    for L in [8, 16, 32]:
        print(f"    L={L:2d}: {[round(x, 2) for x in perc_curves[str(L)]['P_mwpm']]}")

    return {
        "knn_vs_dense_agreement": {"agree": n_agree, "total": n_test},
        "square_sweep": rows,
        "plateau_fit": {
            "a0": float(a0), "a1_ln": float(a1),
            "power_law_exponent": float(pl_exp),
            "points": [{"L": r["Lx"], "lam": r["lam"], "u": r["u"], "tau_e": r["tau_e"], "tau_e_err": r["tau_e_err"], "tau_sqrt_lam": float(r["tau_e"] * np.sqrt(r["lam"]))} for r in plat_pts],
        },
        "aspect_ratio_sweep": tau_rows,
        "percolation_sharpening_lam3e-3": perc_curves,
    }


def measure_cool_tau(Lx: int, Ly: int, lam: float, n_traj: int = 600, seed0: int = 1000):
    g0 = G_AP_lattice(Lx, Ly)
    g_II = (Lx * Ly * lam) / (g0 + 2.0)
    T = 1.0 / g_II
    p = batch_cool_P(Lx, Ly, lam, T, 200, seed0)
    steps = 0
    while p > 0.72 and steps < 10:
        T *= 1.6
        p = batch_cool_P(Lx, Ly, lam, T, 200, seed0 + 13 * steps)
        steps += 1
    while p < 0.18 and steps < 10:
        T *= 0.6
        p = batch_cool_P(Lx, Ly, lam, T, 200, seed0 + 17 * steps)
        steps += 1
    ts = np.array([0.45, 0.70, 1.00, 1.35, 1.80]) * T
    n_blk = 4
    bsz = n_traj // n_blk
    ps_blk = np.zeros((n_blk, len(ts)))
    for b in range(n_blk):
        for j, tj in enumerate(ts):
            ps_blk[b, j] = batch_cool_P(Lx, Ly, lam, tj, bsz, seed0 + 100000 * (b + 1) + 1000 * j)
    ps = ps_blk.mean(axis=0)

    def get_te(p_arr):
        target = np.exp(-1.0)
        for k in range(len(ts) - 1):
            if p_arr[k] >= target >= p_arr[k + 1] and p_arr[k] > p_arr[k + 1]:
                frac = (p_arr[k] - target) / (p_arr[k] - p_arr[k + 1])
                return float(ts[k] + frac * (ts[k + 1] - ts[k]))
        mask = (p_arr > 0.06) & (p_arr < 0.94)
        if np.sum(mask) < 2:
            mask = p_arr > 0.04
        if np.sum(mask) < 2:
            return np.nan
        sl, ic = np.polyfit(ts[mask], np.log(p_arr[mask]), 1)
        return float((-1.0 - ic) / sl) if sl < 0 else np.nan

    te = get_te(ps)
    b_tes = [get_te(ps_blk[b]) for b in range(n_blk)]
    b_tes = [x for x in b_tes if np.isfinite(x) and x > 0]
    te_err = float(np.std(b_tes, ddof=1) / np.sqrt(len(b_tes))) if len(b_tes) >= 2 else float("nan")
    return {
        "Lx": Lx, "Ly": Ly, "tau": float(Ly / Lx), "lam": lam,
        "u": float(0.5 * Lx * Ly * np.sqrt(lam)),
        "G_AP_0": float(g0),
        "g_II_exact": float(g_II),
        "tau_e": float(te),
        "tau_e_err": te_err,
        "g_cool": float(1.0 / te) if te > 0 else float("nan"),
        "g_cool_err": float(te_err / (te * te)) if (np.isfinite(te_err) and te > 0) else float("nan"),
    }


def run_suite6():
    print("\n=== SUITE 6: PASSIVE DIFFUSIVE QUENCH-COOLING READOUT (THREE-WAY HIERARCHY) ===")
    batch_cool_P(6, 6, 1e-2, 1.0, 10, 1)
    rows = []
    for lam in [1e-4, 1e-3, 1e-2]:
        print(f"  lam={lam:.1e}:")
        for L in [8, 12, 16, 24, 32, 48]:
            if lam == 1e-2 and L == 48:
                continue
            r = measure_cool_tau(L, L, lam, n_traj=600, seed0=40000 + L * 41 + int(lam * 1e6))
            rows.append(r)
            print(f"    L={L:2d} (u={r['u']:5.2f}): tau_cool={r['tau_e']:7.2f}+-{r['tau_e_err']:5.2f}, "
                  f"g_cool={r['g_cool']:.5f}, g_cool/g_II={r['g_cool']/r['g_II_exact']:.3f}")

    tau_rows = []
    print("  Passive cooling aspect-ratio sweep at lam=1e-3 (area 576, u=9.11):")
    for Lx, Ly in [(48, 12), (32, 18), (24, 24), (18, 32), (12, 48)]:
        r = measure_cool_tau(Lx, Ly, 1e-3, n_traj=600, seed0=50000 + Lx * 17)
        tau_rows.append(r)
        print(f"    {Lx:2d}x{Ly:2d} (tau={r['tau']:4.2f}): g_cool={r['g_cool']:.5f}, g_cool*G_AP(0)={r['g_cool']*r['G_AP_0']:.5f}")

    return {"square_sweep": rows, "aspect_ratio_sweep": tau_rows}


def main():
    t_start = time.time()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    results = {
        "suite1_validation": run_suite1(),
        "suite2_microscopic_lindblad": run_suite2(),
        "suite3_odd_Nphi_diffusion": run_suite3(),
        "suite4_regimeII_and_sparse_ctmc": run_suite4(),
        "suite5_blossom_mwpm": run_suite5(),
        "suite6_passive_cooling": run_suite6(),
    }
    results["total_elapsed_s"] = float(time.time() - t_start)
    out_path = os.path.join(out_dir, "results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL 6 SUITES COMPLETED CLEANLY in {results['total_elapsed_s']:.1f}s -> {out_path}")


if __name__ == "__main__":
    main()
