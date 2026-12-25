#!/usr/bin/env python3
"""
Reproducible computational and proof-certificate suite for PC-012072:
"Robust scar oscillations in triangular and kagome Rydberg lattices"

Runs strictly on <= 2 CPU threads and writes all exact numerical results
and exhaustive graph-obstruction certificates to results_data.json.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

import json
import time
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp
from scipy.linalg import eigh, eigvalsh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply


# =============================================================================
# PART 1: EXACT GRAPH-THEORETIC CERTIFICATES (THEOREM 1: TYPE-I NO-GO)
# =============================================================================
@njit
def exhaustive_type1_check(p3_a, p3_b, p3_c, n):
    """
    Exhaustively check all 2^(n-1) 2-colorings (fixing vertex 0 to color 0)
    for absence of monochromatic induced P3 subgraphs.
    Returns number of valid Type-I 2-cluster partitions (0 => rigorous no-go).
    """
    m = len(p3_a)
    total = np.int64(1) << (n - 1)
    valid = 0
    for mask in range(total):
        # bit 0 is fixed to 0 -> shift mask left by 1
        col = mask << 1
        ok = True
        for k in range(m):
            ca = (col >> p3_a[k]) & 1
            cb = (col >> p3_b[k]) & 1
            if ca == cb:
                cc = (col >> p3_c[k]) & 1
                if ca == cc:
                    ok = False
                    break
        if ok:
            valid += 1
    return valid


def check_graph_type1_exhaustive(edges, n):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    p3_a, p3_b, p3_c = [], [], []
    for v in range(n):
        nbrs = sorted(adj[v])
        for i in range(len(nbrs)):
            for j in range(i + 1, len(nbrs)):
                u, w = nbrs[i], nbrs[j]
                if w not in adj[u]:
                    p3_a.append(u)
                    p3_b.append(v)
                    p3_c.append(w)
    cnt = exhaustive_type1_check(
        np.array(p3_a, dtype=np.int64),
        np.array(p3_b, dtype=np.int64),
        np.array(p3_c, dtype=np.int64),
        n,
    )
    return int(cnt), len(p3_a)


def verify_theorem1():
    # 1. Triangular lattice minimal forbidden induced subgraph: 7-vertex wheel W6
    w6_edges = [(0, i) for i in range(1, 7)] + [(i, (i % 6) + 1) for i in range(1, 7)]
    w6_sols, w6_p3 = check_graph_type1_exhaustive(w6_edges, 7)
    w6_min = True
    for rem in range(7):
        keep = [v for v in range(7) if v != rem]
        vmap = {v: i for i, v in enumerate(keep)}
        ed = [(vmap[u], vmap[v]) for (u, v) in w6_edges if u in vmap and v in vmap]
        s, _ = check_graph_type1_exhaustive(ed, 6)
        if s == 0:
            w6_min = False

    # 2. Kagome lattice minimal forbidden induced subgraph: 17-vertex, 26-edge patch
    kag17_coords = [
        (0, 2, 0), (0, 2, 1), (0, 2, 2), (0, 3, 0), (0, 3, 1),
        (1, 1, 0), (1, 1, 1), (1, 1, 2), (1, 2, 0), (1, 2, 1),
        (1, 2, 2), (1, 3, 0), (2, 0, 2), (2, 1, 0), (2, 1, 1),
        (2, 1, 2), (2, 2, 0),
    ]
    coord_to_id = {c: i for i, c in enumerate(kag17_coords)}
    kag17_edges_set = set()
    # Build induced edges directly from infinite kagome lattice adjacency
    for (x, y, s), u in coord_to_id.items():
        if s == 0:
            nbrs = [(x, y, 1), (x, y, 2), (x - 1, y, 1), (x, y - 1, 2)]
        elif s == 1:
            nbrs = [(x, y, 0), (x, y, 2), (x + 1, y, 0), (x + 1, y - 1, 2)]
        else:
            nbrs = [(x, y, 0), (x, y, 1), (x, y + 1, 0), (x - 1, y + 1, 1)]
        for nb in nbrs:
            if nb in coord_to_id:
                v = coord_to_id[nb]
                kag17_edges_set.add((min(u, v), max(u, v)))
    kag17_edges = sorted(kag17_edges_set)
    kag17_sols, kag17_p3 = check_graph_type1_exhaustive(kag17_edges, 17)
    kag17_min = True
    for rem in range(17):
        keep = [v for v in range(17) if v != rem]
        vmap = {v: i for i, v in enumerate(keep)}
        ed = [(vmap[u], vmap[v]) for (u, v) in kag17_edges if u in vmap and v in vmap]
        s, _ = check_graph_type1_exhaustive(ed, 16)
        if s == 0:
            kag17_min = False

    return {
        "triangular_W6": {
            "n_vertices": 7, "n_edges": len(w6_edges), "n_induced_P3": w6_p3,
            "valid_type1_colorings_of_64": w6_sols, "vertex_minimal": w6_min,
        },
        "kagome_H17": {
            "n_vertices": 17, "n_edges": len(kag17_edges), "n_induced_P3": kag17_p3,
            "valid_type1_colorings_of_65536": kag17_sols, "vertex_minimal": kag17_min,
            "coords": kag17_coords,
        },
    }


# =============================================================================
# PART 2: LATTICE GEOMETRIES & CONSTRAINED BASIS / HAMILTONIAN BUILDERS
# =============================================================================
@njit
def generate_basis(adj_mask, n):
    max_states = 1500000
    basis = np.empty(max_states, dtype=np.int64)
    count = 0
    stack_site = np.empty(n + 2, dtype=np.int64)
    stack_mask = np.empty(n + 2, dtype=np.int64)
    stack_site[0] = 0
    stack_mask[0] = 0
    sp = 1
    while sp > 0:
        sp -= 1
        i = stack_site[sp]
        m = stack_mask[sp]
        if i == n:
            basis[count] = m
            count += 1
            continue
        if (m & adj_mask[i]) == 0:
            stack_site[sp] = i + 1
            stack_mask[sp] = m | (np.int64(1) << i)
            sp += 1
        stack_site[sp] = i + 1
        stack_mask[sp] = m
        sp += 1
    out = basis[:count].copy()
    out.sort()
    return out


@njit
def build_pxp_csr(basis, adj_mask, n2_mask, omegas, g_lin, n):
    dim = len(basis)
    indptr = np.zeros(dim + 1, dtype=np.int64)
    for idx in range(dim):
        s = basis[idx]
        cnt = 0
        for i in range(n):
            if (s & adj_mask[i]) == 0:
                cnt += 1
        indptr[idx + 1] = indptr[idx] + cnt
    nnz = indptr[dim]
    indices = np.empty(nnz, dtype=np.int32)
    data = np.empty(nnz, dtype=np.float64)
    for idx in range(dim):
        s = basis[idx]
        pos = indptr[idx]
        for i in range(n):
            if (s & adj_mask[i]) == 0:
                t = s ^ (np.int64(1) << i)
                x = s & n2_mask[i]
                cnt_n2 = 0
                while x:
                    x &= x - 1
                    cnt_n2 += 1
                val = omegas[i] * (1.0 + g_lin * cnt_n2)
                lo = 0
                hi = dim - 1
                while lo <= hi:
                    mid = (lo + hi) >> 1
                    v = basis[mid]
                    if v == t:
                        indices[pos] = mid
                        data[pos] = val
                        pos += 1
                        break
                    elif v < t:
                        lo = mid + 1
                    else:
                        hi = mid - 1
    return data, indices, indptr


@njit
def make_product_state(basis, thetas, n):
    dim = len(basis)
    c0 = np.cos(0.5 * thetas).astype(np.complex128)
    c1 = (-1j * np.sin(0.5 * thetas)).astype(np.complex128)
    psi = np.empty(dim, dtype=np.complex128)
    for idx in range(dim):
        s = basis[idx]
        amp = 1.0 + 0.0j
        for i in range(n):
            if (s >> i) & 1:
                amp *= c1[i]
            else:
                amp *= c0[i]
        psi[idx] = amp
    psi /= np.sqrt(np.sum(np.abs(psi) ** 2))
    return psi


@njit
def compute_occ(basis, psi_t, masks):
    nt, dim = psi_t.shape
    ns = len(masks)
    pop = np.zeros((dim, ns), dtype=np.float64)
    for idx in range(dim):
        s = basis[idx]
        for k in range(ns):
            x = s & masks[k]
            c = 0
            while x:
                x &= x - 1
                c += 1
            pop[idx, k] = c
    occ = np.zeros((nt, ns), dtype=np.float64)
    for t in range(nt):
        for idx in range(dim):
            p = psi_t[t, idx].real ** 2 + psi_t[t, idx].imag ** 2
            for k in range(ns):
                occ[t, k] += p * pop[idx, k]
    return occ


def make_triangular_pbc(Lx, Ly):
    n = Lx * Ly
    adj = np.zeros(n, dtype=np.int64)
    coords = []
    for x in range(Lx):
        for y in range(Ly):
            u = x * Ly + y
            coords.append((x, y))
            for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]:
                v = ((x + dx) % Lx) * Ly + ((y + dy) % Ly)
                if v != u:
                    adj[u] |= (np.int64(1) << v)
    n2 = np.zeros(n, dtype=np.int64)
    for i, (x, y) in enumerate(coords):
        for dx, dy in [(1, 1), (-1, -1), (2, -1), (-2, 1), (-1, 2), (1, -2)]:
            v = ((x + dx) % Lx) * Ly + ((y + dy) % Ly)
            if v != i:
                n2[i] |= (np.int64(1) << v)
    return n, adj, n2, coords


def make_tilted_triangular(a, b):
    N = a * a + a * b + b * b
    def canon(x, y):
        u = ((a + b) * x + b * y) // N
        v = (-b * x + a * y) // N
        return (x - u * a + v * b, y - u * b - v * (a + b))
    seen = {(0, 0): 0}
    q = [(0, 0)]
    while q:
        x, y = q.pop()
        for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]:
            c = canon(x + dx, y + dy)
            if c not in seen:
                seen[c] = len(seen)
                q.append(c)
    coords = [None] * N
    for pt, i in seen.items():
        coords[i] = pt
    adj = np.zeros(N, dtype=np.int64)
    n2 = np.zeros(N, dtype=np.int64)
    for i, (x, y) in enumerate(coords):
        for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]:
            j = seen[canon(x + dx, y + dy)]
            if j != i:
                adj[i] |= (np.int64(1) << j)
        for dx, dy in [(1, 1), (-1, -1), (2, -1), (-2, 1), (-1, 2), (1, -2)]:
            j = seen[canon(x + dx, y + dy)]
            if j != i:
                n2[i] |= (np.int64(1) << j)
    return N, adj, n2, coords


def make_tilted_kagome(a1, a2):
    a1x, a1y = a1
    a2x, a2y = a2
    det = a1x * a2y - a1y * a2x
    assert det > 0
    def canon(x, y):
        u = (x * a2y - y * a2x) // det
        v = (-x * a1y + y * a1x) // det
        return (x - u * a1x - v * a2x, y - u * a1y - v * a2y)
    seen = {(0, 0): 0}
    q = [(0, 0)]
    while q:
        x, y = q.pop()
        for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]:
            c = canon(x + dx, y + dy)
            if c not in seen:
                seen[c] = len(seen)
                q.append(c)
    uc_coords = [None] * det
    for pt, i in seen.items():
        uc_coords[i] = pt
    n = 3 * det
    adj = np.zeros(n, dtype=np.int64)
    coords = [(x, y, s) for (x, y) in uc_coords for s in range(3)]
    def idx(x, y, s):
        return seen[canon(x, y)] * 3 + s
    for (x, y) in uc_coords:
        pairs = [
            (idx(x, y, 0), idx(x, y, 1)), (idx(x, y, 1), idx(x, y, 2)), (idx(x, y, 2), idx(x, y, 0)),
            (idx(x, y, 1), idx(x + 1, y, 0)), (idx(x, y, 2), idx(x, y + 1, 0)), (idx(x, y, 2), idx(x - 1, y + 1, 1)),
        ]
        for u, v in pairs:
            if u != v:
                adj[u] |= (np.int64(1) << v)
                adj[v] |= (np.int64(1) << u)
    n2_same = np.zeros(n, dtype=np.int64)
    for (x, y) in uc_coords:
        for u, nbrs in [
            (idx(x, y, 0), [(x + 1, y, 0), (x - 1, y, 0), (x, y + 1, 0), (x, y - 1, 0)]),
            (idx(x, y, 1), [(x + 1, y, 1), (x - 1, y, 1), (x + 1, y - 1, 1), (x - 1, y + 1, 1)]),
            (idx(x, y, 2), [(x, y + 1, 2), (x, y - 1, 2), (x + 1, y - 1, 2), (x - 1, y + 1, 2)]),
        ]:
            for nx, ny, ns in nbrs:
                v = idx(nx, ny, ns)
                if v != u:
                    n2_same[u] |= (np.int64(1) << v)
    return n, adj, n2_same, coords, canon, seen


# =============================================================================
# PART 3: EXACT NONLINEAR CLOCK TDVP (THEOREMS 2 & 3) AND 3-SUBLATTICE PPS TDVP
# =============================================================================
def solve_tri_clock_tdvp(g, lam=1.0):
    def rhs(t, y):
        s0, s1, s2 = np.sin(0.5 * y[0]) ** 2, np.sin(0.5 * y[1]) ** 2, np.sin(0.5 * y[2]) ** 2
        return [
            2.0 * (1.0 + 3.0 * g * (s1 + s2)),
            2.0 * (1.0 + 3.0 * g * (s2 + s0)),
            2.0 * (1.0 + 3.0 * g * (s0 + s1)),
        ]
    def err(a):
        def ev(t, y): return y[0] - a
        ev.terminal = True; ev.direction = 1
        sol = solve_ivp(rhs, [0, 5.0], [0.0, a, 2 * np.pi - a], events=ev, rtol=1e-11, atol=1e-13)
        return sol.y_events[0][0][1] - (2 * np.pi - a)
    lo, hi = 0.5 * np.pi, 0.99 * np.pi
    elo = err(lo)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        em = err(mid)
        if elo * em <= 0:
            hi = mid
        else:
            lo = mid; elo = em
    a_opt = 0.5 * (lo + hi)
    def ev_T(t, y): return y[0] - 2 * np.pi
    ev_T.terminal = True; ev_T.direction = 1
    sol = solve_ivp(rhs, [0, 10.0], [0.0, a_opt, 2 * np.pi - a_opt], events=ev_T, dense_output=True, rtol=1e-11, atol=1e-13)
    T = float(sol.t_events[0][0])
    ts = np.linspace(0, T, 4001)
    ys = sol.sol(ts)
    pfree = (np.cos(0.5 * ys[0]) ** 2) * (np.cos(0.5 * ys[1]) ** 2) * (np.cos(0.5 * ys[2]) ** 2)
    gamC2 = (2.0 / 3.0) * (lam ** 2) * pfree
    gamI2 = (g ** 2 / 12.0) * (
        (np.sin(ys[0]) + np.sin(ys[1])) ** 2
        + (np.sin(ys[1]) + np.sin(ys[2])) ** 2
        + (np.sin(ys[2]) + np.sin(ys[0])) ** 2
    )
    gam_tot2 = gamC2 + gamI2
    return {
        "g": g, "lam": lam, "T": T, "a_opt": float(a_opt),
        "avg_gamC2": float(np.trapezoid(gamC2, ts) / T),
        "avg_gamI2": float(np.trapezoid(gamI2, ts) / T),
        "avg_gam_tot2": float(np.trapezoid(gam_tot2, ts) / T),
        "int_gamC": float(np.trapezoid(np.sqrt(gamC2), ts)),
        "int_gam_tot": float(np.trapezoid(np.sqrt(gam_tot2), ts)),
        "pfree_max": float(np.max(pfree)),
    }


def solve_kag_clock_tdvp(g, lam=1.0):
    def rhs(t, y):
        return [2.0 * (1.0 + 4.0 * g * np.sin(0.5 * y[1]) ** 2), 2.0 * (1.0 + 4.0 * g * np.sin(0.5 * y[0]) ** 2)]
    def ev_T(t, y): return y[0] - 2 * np.pi
    ev_T.terminal = True; ev_T.direction = 1
    sol = solve_ivp(rhs, [0, 10.0], [0.0, np.pi], events=ev_T, dense_output=True, rtol=1e-11, atol=1e-13)
    T = float(sol.t_events[0][0])
    ts = np.linspace(0, T, 4001)
    ys = sol.sol(ts)
    pfree = (np.cos(0.5 * ys[0]) ** 2) * (np.cos(0.5 * ys[1]) ** 2)
    gamC2 = (2.0 / 3.0) * (lam ** 2) * pfree
    gamI2 = (g ** 2 / 6.0) * ((np.sin(ys[0]) + np.sin(ys[1])) ** 2)
    gam_tot2 = gamC2 + gamI2
    return {
        "g": g, "lam": lam, "T": T,
        "closure_err": float(abs(sol.y_events[0][0][1] - 3 * np.pi)),
        "avg_gamC2": float(np.trapezoid(gamC2, ts) / T),
        "avg_gamI2": float(np.trapezoid(gamI2, ts) / T),
        "avg_gam_tot2": float(np.trapezoid(gam_tot2, ts) / T),
        "int_gamC": float(np.trapezoid(np.sqrt(gamC2), ts)),
        "int_gam_tot": float(np.trapezoid(np.sqrt(gam_tot2), ts)),
        "pfree_max": float(np.max(pfree)),
    }


@njit
def pps_tdvp_eval(basis, H_data, H_indices, H_indptr, sub_masks, th, n):
    dim = len(basis)
    c0 = np.cos(0.5 * th)
    s0 = np.sin(0.5 * th)
    N_sub = np.zeros(3, dtype=np.int64)
    for k in range(3):
        x = sub_masks[k]; c = 0
        while x: x &= x - 1; c += 1
        N_sub[k] = c
    psi = np.empty(dim, dtype=np.complex128)
    m_arr = np.empty((dim, 3), dtype=np.int64)
    for idx in range(dim):
        s = basis[idx]
        amp = 1.0 + 0.0j
        for k in range(3):
            x = s & sub_masks[k]; c = 0
            while x: x &= x - 1; c += 1
            m_arr[idx, k] = c
            n0 = N_sub[k] - c
            rem = c & 3
            ph = 1.0 + 0.0j
            if rem == 1: ph = -1.0j
            elif rem == 2: ph = -1.0 + 0.0j
            elif rem == 3: ph = 1.0j
            amp *= (c0[k] ** n0) * (s0[k] ** c) * ph
        psi[idx] = amp
    norm = np.sqrt(np.sum(np.abs(psi) ** 2))
    psi /= norm
    dpsi = np.zeros((3, dim), dtype=np.complex128)
    for k in range(3):
        for idx in range(dim):
            n0 = N_sub[k] - m_arr[idx, k]; mk = m_arr[idx, k]
            amp = 1.0 + 0.0j
            for j in range(3):
                if j == k: continue
                nj0 = N_sub[j] - m_arr[idx, j]; mj = m_arr[idx, j]
                rem = mj & 3; ph = 1.0 + 0.0j
                if rem == 1: ph = -1.0j
                elif rem == 2: ph = -1.0 + 0.0j
                elif rem == 3: ph = 1.0j
                amp *= (c0[j] ** nj0) * (s0[j] ** mj) * ph
            rem = mk & 3; ph = 1.0 + 0.0j
            if rem == 1: ph = -1.0j
            elif rem == 2: ph = -1.0 + 0.0j
            elif rem == 3: ph = 1.0j
            dk = 0.0
            if n0 > 0: dk -= 0.5 * n0 * (c0[k] ** (n0 - 1)) * (s0[k] ** (mk + 1))
            if mk > 0: dk += 0.5 * mk * (c0[k] ** (n0 + 1)) * (s0[k] ** (mk - 1))
            dpsi[k, idx] = amp * ph * dk / norm
    for k in range(3):
        ov = np.vdot(psi, dpsi[k])
        for idx in range(dim): dpsi[k, idx] -= ov * psi[idx]
    Hpsi = np.zeros(dim, dtype=np.complex128)
    for idx in range(dim):
        acc = 0.0 + 0.0j
        for p in range(H_indptr[idx], H_indptr[idx + 1]):
            acc += H_data[p] * psi[H_indices[p]]
        Hpsi[idx] = acc
    G = np.zeros((3, 3), dtype=np.float64)
    F = np.zeros(3, dtype=np.float64)
    for a in range(3):
        F[a] = np.imag(np.vdot(dpsi[a], Hpsi))
        for b in range(3): G[a, b] = np.real(np.vdot(dpsi[a], dpsi[b]))
    H2 = np.real(np.vdot(Hpsi, Hpsi))
    E = np.real(np.vdot(psi, Hpsi))
    thdot = np.linalg.solve(G + 1e-12 * np.eye(3), F)
    proj = 0.0
    for a in range(3): proj += thdot[a] * F[a]
    gam2 = max(0.0, (H2 - E * E - proj)) / n
    return thdot, gam2


def run_3sub_pps_tdvp():
    out = {}
    for label, n, adj, subs in [
        ("triangular_3x6", *make_triangular_pbc(3, 6)[:2], None),
    ]:
        pass
    n18, adj18, _, c18 = make_triangular_pbc(3, 6)
    nk12, adjk12, _, ck12, _, _ = make_tilted_kagome((2, 0), (0, 2))
    for label, n, adj, subs in [
        ("triangular_3x6_N18", n18, adj18, [(x - y) % 3 for x, y in c18]),
        ("kagome_2x2_N12", nk12, adjk12, [s for x, y, s in ck12]),
    ]:
        basis = generate_basis(adj, n)
        d, ind, ptr = build_pxp_csr(basis, adj, np.zeros(n, dtype=np.int64), np.ones(n), 0.0, n)
        sm = np.zeros(3, dtype=np.int64)
        for i in range(n): sm[subs[i]] |= (np.int64(1) << i)
        sol = solve_ivp(lambda t, y: pps_tdvp_eval(basis, d, ind, ptr, sm, y, n)[0],
                        [0, 6.0], [np.pi - 1e-2, 1e-2, 1e-2], max_step=0.05, rtol=1e-6, atol=1e-8)
        ts = sol.t; ys = sol.y
        gams = np.array([np.sqrt(pps_tdvp_eval(basis, d, ind, ptr, sm, ys[:, k], n)[1]) for k in range(len(ts))])
        out[label] = {
            "N": n, "dim": len(basis),
            "max_gamma": float(np.max(gams)),
            "int_0_5_gamma": float(np.trapezoid(gams[ts <= 5.0], ts[ts <= 5.0])),
            "max_abs_thetaB_minus_thetaC": float(np.max(np.abs(ys[1] - ys[2]))),
        }
    return out


# =============================================================================
# PART 4: SYMMETRY-REDUCED KRYLOV & EXACT DIAGONALIZATION HELPERS
# =============================================================================
@njit
def reduce_triv_sparse(basis, perms, adj_mask, n2_mask, omegas, g_lin, n):
    dim = len(basis)
    G = perms.shape[0]
    reps = np.empty(dim, dtype=np.int64)
    orb_sz = np.empty(dim, dtype=np.int32)
    cnt = 0
    for idx in range(dim):
        s = basis[idx]
        is_min = True
        stab = 1
        for g in range(1, G):
            ns = np.int64(0)
            for i in range(n):
                if (s >> i) & 1:
                    ns |= (np.int64(1) << perms[g, i])
            if ns < s:
                is_min = False
                break
            elif ns == s:
                stab += 1
        if is_min:
            reps[cnt] = s
            orb_sz[cnt] = G // stab
            cnt += 1
    reps = reps[:cnt].copy()
    orb_sz = orb_sz[:cnt].copy()
    indptr = np.zeros(cnt + 1, dtype=np.int64)
    for a in range(cnt):
        s = reps[a]
        c = 0
        for i in range(n):
            if (s & adj_mask[i]) == 0:
                c += 1
        indptr[a + 1] = indptr[a] + c
    max_nnz = indptr[cnt]
    indices = np.empty(max_nnz, dtype=np.int32)
    data = np.empty(max_nnz, dtype=np.float64)
    for a in range(cnt):
        s = reps[a]
        pos = indptr[a]
        for i in range(n):
            if (s & adj_mask[i]) == 0:
                t = s ^ (np.int64(1) << i)
                x = s & n2_mask[i]
                cn2 = 0
                while x:
                    x &= x - 1
                    cn2 += 1
                val = omegas[i] * (1.0 + g_lin * cn2)
                tmin = t
                for g in range(1, G):
                    nt = np.int64(0)
                    for k in range(n):
                        if (t >> k) & 1:
                            nt |= (np.int64(1) << perms[g, k])
                    if nt < tmin:
                        tmin = nt
                lo = 0; hi = cnt - 1; b = -1
                while lo <= hi:
                    mid = (lo + hi) >> 1
                    if reps[mid] == tmin:
                        b = mid; break
                    elif reps[mid] < tmin:
                        lo = mid + 1
                    else:
                        hi = mid - 1
                indices[pos] = b
                data[pos] = val * np.sqrt(orb_sz[a] / orb_sz[b])
                pos += 1
    return reps, orb_sz, data, indices, indptr


@njit
def make_sym_product_state(reps, orb_sz, thetas, n):
    M = len(reps)
    c0 = np.cos(0.5 * thetas).astype(np.complex128)
    c1 = (-1j * np.sin(0.5 * thetas)).astype(np.complex128)
    psi = np.empty(M, dtype=np.complex128)
    for a in range(M):
        s = reps[a]
        amp = 1.0 + 0.0j
        for i in range(n):
            if (s >> i) & 1: amp *= c1[i]
            else: amp *= c0[i]
        psi[a] = amp * np.sqrt(orb_sz[a])
    psi /= np.sqrt(np.sum(np.abs(psi) ** 2))
    return psi


def extract_revival_metrics(H, psi0, basis_or_reps, mA, mC, n, T_est, tmax=20.0, dt=0.05):
    nt = int(round(tmax / dt)) + 1
    ts = np.linspace(0.0, tmax, nt)
    psi_t = expm_multiply(-1j * H, psi0, start=0.0, stop=tmax, num=nt, endpoint=True)
    fid = np.abs(psi_t @ psi0.conj()) ** 2
    # Extract main periodic revivals in windows around k * T_est (or highest local maxima)
    peaks = []
    for k in range(1, nt - 1):
        if ts[k] > 1.0 and fid[k] > fid[k - 1] and fid[k] > fid[k + 1] and fid[k] > 1e-4:
            peaks.append((float(ts[k]), float(fid[k])))
    # Also find best peak near each multiple k*T_actual (determine T_1 from first peak > 0.5*T_est)
    # Use a simple window search around multiples of T_est (+/- 35%)
    revivals = []
    if peaks:
        # First revival: max fid in [0.65*T_est, 1.35*T_est]
        w1 = (ts >= 0.65 * T_est) & (ts <= 1.35 * T_est)
        k1 = np.argmax(fid * w1)
        t1 = float(ts[k1]); f1 = float(fid[k1])
        revivals.append({"k": 1, "t": t1, "F": f1, "d": float(-np.log(max(f1, 1e-30)) / n)})
        for m in range(2, 6):
            tc = m * t1
            if tc + 0.35 * t1 > tmax:
                break
            wm = (ts >= tc - 0.35 * t1) & (ts <= tc + 0.35 * t1)
            km = np.argmax(fid * wm)
            fm = float(fid[km])
            revivals.append({"k": m, "t": float(ts[km]), "F": fm, "d": float(-np.log(max(fm, 1e-30)) / n)})
    cntA = bin(int(mA)).count("1")
    cntC = bin(int(mC)).count("1")
    occ = compute_occ(basis_or_reps, psi_t, np.array([mA, mC], dtype=np.int64))
    nA = occ[:, 0] / cntA
    nC = occ[:, 1] / cntC
    amp_early = float(np.max(nA[(ts >= 0.5) & (ts <= 5.0)]) - np.min(nA[(ts >= 0.5) & (ts <= 5.0)]))
    amp_late = float(np.max(nA[ts >= 10.0]) - np.min(nA[ts >= 10.0]))
    mean_nC = float(np.mean(nC[ts >= 2.0]))
    return {"revivals": revivals, "amp_early": amp_early, "amp_late": amp_late, "mean_nC": mean_nC}


def level_r_pos(ev):
    ev = np.sort(np.real(ev))
    ev = ev[ev > 1e-6]
    n = len(ev)
    ev = ev[n // 6 : 5 * n // 6]
    sp = np.diff(ev)
    sp = sp[sp > 1e-12]
    r = np.minimum(sp[:-1], sp[1:]) / np.maximum(sp[:-1], sp[1:])
    return float(np.mean(r)), int(len(r))


def build_sym_block_chars(basis, H_csr, perms, chars):
    dim = len(basis)
    G_sz = len(perms)
    idx_map = {int(s): i for i, s in enumerate(basis)}
    visited = np.zeros(dim, dtype=np.bool_)
    state_to_orbit = np.full(dim, -1, dtype=np.int32)
    state_phase = np.zeros(dim, dtype=np.complex128)
    oid = 0
    for i in range(dim):
        if visited[i]:
            continue
        s = int(basis[i])
        orb = {}
        for g_idx in range(G_sz):
            p = perms[g_idx]
            ns = 0; x = s
            while x:
                lsb = x & -x
                ns |= (1 << p[lsb.bit_length() - 1])
                x ^= lsb
            j = idx_map[ns]
            orb[j] = orb.get(j, 0.0j) + np.conj(chars[g_idx])
        for j in orb:
            visited[j] = True
        norm2 = sum(abs(v) ** 2 for v in orb.values())
        if norm2 > 1e-10:
            norm = np.sqrt(norm2)
            for j, val in orb.items():
                state_to_orbit[j] = oid
                state_phase[j] = val / norm
            oid += 1
    rows = np.where(state_to_orbit >= 0)[0]
    U = csr_matrix((state_phase[rows], (rows, state_to_orbit[rows])), shape=(dim, oid))
    H_sym = (U.conj().T @ (H_csr @ U)).toarray()
    H_sym = 0.5 * (H_sym + H_sym.conj().T)
    return U, H_sym


def bipartite_ee_vec(basis, vec_full, maskA):
    ua, inv_a = np.unique(basis & maskA, return_inverse=True)
    ub, inv_b = np.unique(basis & (~maskA), return_inverse=True)
    mat = np.zeros((len(ua), len(ub)), dtype=np.complex128)
    mat[inv_a, inv_b] = vec_full
    sv = np.linalg.svd(mat, compute_uv=False)
    p = sv * sv
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)))


# =============================================================================
# MAIN DRIVER
# =============================================================================
def main():
    t_start = time.time()
    results = {}

    print("[1/6] Verifying Theorem 1 (Type-I no-go exhaustive certificates)...")
    results["theorem1_type1_nogo"] = verify_theorem1()
    print("  Triangular W6:", results["theorem1_type1_nogo"]["triangular_W6"])
    print("  Kagome H17:", {k: v for k, v in results["theorem1_type1_nogo"]["kagome_H17"].items() if k != "coords"})

    print("[2/6] Computing exact nonlinear clock TDVP orbits (Theorems 2 & 3) and 3-sublattice PPS TDVP...")
    results["tdvp_nonlinear_clock"] = {
        "triangular": [solve_tri_clock_tdvp(g, 1.0) for g in [0.0, 0.05, 0.10, 0.15, 0.20, 0.30]],
        "triangular_sync": [solve_tri_clock_tdvp(0.0, lam) for lam in [1.0, 0.8, 0.7, 0.6, 0.5]],
        "kagome": [solve_kag_clock_tdvp(g, 1.0) for g in [0.0, 0.15, 0.25, 0.35, 0.50]],
        "kagome_sync": [solve_kag_clock_tdvp(0.0, lam) for lam in [1.0, 0.7, 0.5, 0.4]],
    }
    results["tdvp_3sub_pps_pure_pxp"] = run_3sub_pps_tdvp()
    print("  3-sublattice PPS TDVP:", results["tdvp_3sub_pps_pure_pxp"])

    print("[3/6] Running Triangular finite-size scaling (N=9, 18, 27, 36)...")
    tri_fss = {}
    tri_cfgs = [
        ("tri_3x3_N9", "pbc", 3, 3, 0.05),
        ("tri_3x6_N18", "pbc", 3, 6, 0.05),
        ("tri_33_N27", "tilted", 3, 3, 0.05),
        ("tri_6x6_N36", "pbc", 6, 6, 0.10),
    ]
    for label, kind, a, b, dt in tri_cfgs:
        t0 = time.time()
        if kind == "pbc":
            n, adj, n2, coords = make_triangular_pbc(a, b)
        else:
            n, adj, n2, coords = make_tilted_triangular(a, b)
        basis = generate_basis(adj, n)
        dim = len(basis)
        subs = [(x - y) % 3 for (x, y) in coords]
        sub3 = {i: coords[i][1] % 3 for i in range(n) if subs[i] == 0}
        sub2 = {i: (((coords[i][0] + 2 * coords[i][1]) // 3) % 2) for i in range(n) if subs[i] == 0}
        mA0 = np.int64(0); mA2 = np.int64(0); mS0 = np.int64(0); mC = np.int64(0)
        for i in range(n):
            if subs[i] == 0:
                mS0 |= (np.int64(1) << i)
                if sub3[i] == 0: mA0 |= (np.int64(1) << i)
                if sub2[i] == 0: mA2 |= (np.int64(1) << i)
            else:
                mC |= (np.int64(1) << i)

        # States
        th_3p_eq = np.array([sub3[i] * (2 * np.pi / 3) if subs[i] == 0 else 0.0 for i in range(n)])
        psi_3p_eq = make_product_state(basis, th_3p_eq, n)
        th_2p = np.array([(np.pi / 2 if sub2[i] == 0 else -np.pi / 2) if subs[i] == 0 else 0.0 for i in range(n)])
        psi_2p = make_product_state(basis, th_2p, n)
        psi_0 = make_product_state(basis, np.zeros(n), n)
        psi_MA = make_product_state(basis, np.array([np.pi if subs[i] == 0 else 0.0 for i in range(n)]), n)

        runs = {}
        # Pure PXP baselines
        d0, i0, p0 = build_pxp_csr(basis, adj, n2, np.ones(n), 0.0, n)
        H_pure = csr_matrix((d0, i0, p0), shape=(dim, dim))
        runs["pure_polarized"] = extract_revival_metrics(H_pure, psi_0, basis, mS0, mC, n, 2.8, tmax=16.0, dt=dt)
        runs["pure_MA"] = extract_revival_metrics(H_pure, psi_MA, basis, mS0, mC, n, 4.5, tmax=16.0, dt=dt)
        # Note: defect-free 2-phase Type-II bipartition requires even |S_0| (valid on Tri18 & Tri36; Tri9/Tri27 have odd |S_0|)
        valid_2ph = (len(sub2) % 2 == 0)
        if valid_2ph:
            runs["pure_typeII_2ph"] = extract_revival_metrics(H_pure, psi_2p, basis, mA2, mC, n, 2.9, tmax=16.0, dt=dt)
        else:
            runs["pure_typeII_2ph_note"] = f"inapplicable: |S0|={len(sub2)} is odd (no defect-free periodic 2-phase Type-II bipartition)"
        runs["pure_Z3_clock"] = extract_revival_metrics(H_pure, psi_3p_eq, basis, mA0, mC, n, 2.9, tmax=16.0, dt=dt)

        # Space-group-preserving H_sg(g) with both equal-angle and exact nonlinear-TDVP clock initial states
        for g in [0.05, 0.10, 0.15, 0.20]:
            td = solve_tri_clock_tdvp(g, 1.0)
            dd, ii, pp = build_pxp_csr(basis, adj, n2, np.ones(n), g, n)
            Hg = csr_matrix((dd, ii, pp), shape=(dim, dim))
            amap = {0: 0.0, 1: td["a_opt"], 2: 2 * np.pi - td["a_opt"]}
            th_nl = np.array([amap[sub3[i]] if subs[i] == 0 else 0.0 for i in range(n)])
            psi_nl = make_product_state(basis, th_nl, n)
            runs[f"sg_g{g:.2f}_Z3nl"] = extract_revival_metrics(Hg, psi_nl, basis, mA0, mC, n, td["T"], tmax=16.0, dt=dt)
            if g == 0.15:
                runs["sg_g0.15_Z3eq"] = extract_revival_metrics(Hg, psi_3p_eq, basis, mA0, mC, n, td["T"], tmax=16.0, dt=dt)

        # Rabi synchronization lam = Omega_C / Omega_S0
        for lam in [0.80, 0.70, 0.50]:
            omegas = np.array([1.0 if subs[i] == 0 else lam for i in range(n)])
            dd, ii, pp = build_pxp_csr(basis, adj, n2, omegas, 0.0, n)
            Hl = csr_matrix((dd, ii, pp), shape=(dim, dim))
            runs[f"sync_lam{lam:.2f}_Z3"] = extract_revival_metrics(Hl, psi_3p_eq, basis, mA0, mC, n, 3.05, tmax=16.0, dt=dt)

        tri_fss[label] = {"N": n, "dim": dim, "runs": runs}
        print(f"  {label} (N={n}, dim={dim}) done in {time.time()-t0:.1f}s | pure_Z3 d1={runs['pure_Z3_clock']['revivals'][0]['d']:.4f}, sg_g0.15 d1={runs['sg_g0.15_Z3nl']['revivals'][0]['d']:.4f}, sync_0.70 d1={runs['sync_lam0.70_Z3']['revivals'][0]['d']:.4f}")
    results["triangular_fss"] = tri_fss

    print("[4/6] Running Kagome finite-size scaling (N=12, 24, 30, 36)...")
    kag_fss = {}
    for label, a1, a2, dt, use_t6 in [
        ("kag_2x2_N12", (2, 0), (0, 2), 0.05, False),
        ("kag_2x4_N24", (2, 0), (0, 4), 0.05, False),
        ("kag_31_N30", (3, 1), (-1, 3), 0.10, False),
        ("kag_22_N36", (2, 2), (-4, 2), 0.10, True),
    ]:
        t0 = time.time()
        nk, adjk, n2k, coordsk, canonk, seenk = make_tilted_kagome(a1, a2)
        bk = generate_basis(adjk, nk)
        dimk = len(bk)
        subsk = [s for (x, y, s) in coordsk]
        s0k = [i for i in range(nk) if subsk[i] == 0]
        sub2k = {i: ((coordsk[i][0] + coordsk[i][1]) % 2) for i in s0k}
        mAk = np.int64(0); mCk = np.int64(0)
        for i in range(nk):
            if subsk[i] == 0 and sub2k[i] == 0: mAk |= (np.int64(1) << i)
            if subsk[i] != 0: mCk |= (np.int64(1) << i)
        g_th = 2.0 * np.arctan(0.7)
        th_Y07 = np.array([(g_th if sub2k[i] == 0 else -g_th) if subsk[i] == 0 else 0.0 for i in range(nk)])
        th_fock = np.array([(np.pi if sub2k[i] == 1 else 0.0) if subsk[i] == 0 else 0.0 for i in range(nk)])

        if use_t6:
            cmapk = {coordsk[i]: i for i in range(nk)}
            even_shifts = []
            seen_es = set()
            for dx in range(-4, 5):
                for dy in range(-4, 5):
                    if (dx + dy) % 2 == 0:
                        c = canonk(dx, dy)
                        if c not in seen_es:
                            seen_es.add(c); even_shifts.append(c)
            assert len(even_shifts) == 6
            T6 = np.zeros((6, nk), dtype=np.int64)
            for gi, (dx, dy) in enumerate(even_shifts):
                for i, (x, y, s) in enumerate(coordsk):
                    cx, cy = canonk(x + dx, y + dy)
                    T6[gi, i] = cmapk[(cx, cy, s)]

        runs = {}
        specs = [
            ("pure_Y07", 1.0, 0.0, th_Y07, 2.8),
            ("sync_lam0.70_Y07", 0.70, 0.0, th_Y07, 2.7),
            ("sync_lam0.50_Y07", 0.50, 0.0, th_Y07, 2.9),
            ("sync_lam0.40_Y07", 0.40, 0.0, th_Y07, 3.0),
            ("sg_g0.35_fock", 1.0, 0.35, th_fock, solve_kag_clock_tdvp(0.35)["T"]),
            ("sg_g0.50_fock", 1.0, 0.50, th_fock, solve_kag_clock_tdvp(0.50)["T"]),
        ]
        sym_dim = dimk
        for rname, lam, g, th, T_est in specs:
            omegas = np.array([1.0 if subsk[i] == 0 else lam for i in range(nk)])
            if use_t6:
                reps, orb_sz, dd, ii, pp = reduce_triv_sparse(bk, T6, adjk, n2k, omegas, g, nk)
                sym_dim = len(reps)
                H = csr_matrix((dd, ii, pp), shape=(sym_dim, sym_dim))
                H.sum_duplicates()
                assert (H - H.T).nnz == 0 or np.max(np.abs((H - H.T).data)) < 1e-12
                psi0 = make_sym_product_state(reps, orb_sz, th, nk)
                runs[rname] = extract_revival_metrics(H, psi0, reps, mAk, mCk, nk, T_est, tmax=15.0, dt=dt)
            else:
                dd, ii, pp = build_pxp_csr(bk, adjk, n2k, omegas, g, nk)
                H = csr_matrix((dd, ii, pp), shape=(dimk, dimk))
                psi0 = make_product_state(bk, th, nk)
                runs[rname] = extract_revival_metrics(H, psi0, bk, mAk, mCk, nk, T_est, tmax=15.0, dt=dt)
        kag_fss[label] = {"N": nk, "full_dim": dimk, "sym_dim": sym_dim, "runs": runs}
        print(f"  {label} (N={nk}, full_dim={dimk}, sym_dim={sym_dim}) done in {time.time()-t0:.1f}s | sync_0.50 d1={runs['sync_lam0.50_Y07']['revivals'][0]['d']:.4f}, sg_g0.50 d1={runs['sg_g0.50_fock']['revivals'][0]['d']:.4f}")
    results["kagome_fss"] = kag_fss

    print("[5/6] Computing fully symmetry-resolved GOE level statistics <r> (Tri36, Kag24, Kag27)...")
    goe_stats = {}
    # 5A. Tri36 (6x6) in T36 x D6 A1 (432 syms) and T12 x D6 A1 (144 syms)
    n36, adj36, n2_36, c36 = make_triangular_pbc(6, 6)
    b36 = generate_basis(adj36, n36)
    cmap36 = {c36[i]: i for i in range(n36)}
    subs36 = [(x - y) % 3 for (x, y) in c36]
    def apply_d6(x, y, rot, refl):
        if refl: x, y = y, x
        for _ in range(rot): x, y = -y, x + y
        return x, y
    perms432 = []
    perms144 = []
    for dx in range(6):
        for dy in range(6):
            for rot in range(6):
                for refl in range(2):
                    p = [cmap36[((apply_d6(x, y, rot, refl)[0] + dx) % 6, (apply_d6(x, y, rot, refl)[1] + dy) % 6)] for (x, y) in c36]
                    perms432.append(p)
                    if (dx - dy) % 3 == 0 and all((subs36[p[i]] == 0) == (subs36[i] == 0) for i in range(n36)):
                        perms144.append(p)
    perms432 = np.array(perms432, dtype=np.int64)
    perms144 = np.array(perms144, dtype=np.int64)
    for g in [0.0, 0.05, 0.10, 0.15, 0.20]:
        reps, _, dd, ii, pp = reduce_triv_sparse(b36, perms432, adj36, n2_36, np.ones(n36), g, n36)
        Hs = csr_matrix((dd, ii, pp), shape=(len(reps), len(reps))).toarray()
        r, nr = level_r_pos(eigvalsh(Hs))
        goe_stats[f"Tri36_T36xD6_A1_g{g:.2f}"] = {"dim": len(reps), "r_mean": r, "n_spacings_Epos": nr}
    for lam in [0.70, 0.50]:
        omegas = np.array([1.0 if subs36[i] == 0 else lam for i in range(n36)])
        reps, _, dd, ii, pp = reduce_triv_sparse(b36, perms144, adj36, n2_36, omegas, 0.0, n36)
        Hs = csr_matrix((dd, ii, pp), shape=(len(reps), len(reps))).toarray()
        r, nr = level_r_pos(eigvalsh(Hs))
        goe_stats[f"Tri36_T12xD6_A1_lam{lam:.2f}"] = {"dim": len(reps), "r_mean": r, "n_spacings_Epos": nr}

    # 5B. Kagome 3x3 (N=27) with COMPLETE 108-element space group T9 x D6 (including exact inversion!)
    nk27, adjk27, n2k27, ck27, _, _ = make_tilted_kagome((3, 0), (0, 3))
    bk27 = generate_basis(adjk27, nk27)
    cmapk27 = {ck27[i]: i for i in range(nk27)}
    # Generators of T9 x D6 on Kagome 3x3:
    # Tx: (x+1, y, s), Ty: (x, y+1, s)
    # R60 around hexagon center? Simpler: R120 around up-triangle center: (0->1->2->0), (x,y)->(-x-y, x)
    # Inversion around site (0,0,0): I(x,y,0)=(-x,-y,0), I(x,y,1)=(-x-1,-y,1), I(x,y,2)=(-x,-y-1,2)
    # Mirror swapping s=1 <-> s=2 leaving s=0 fixed: M(x,y,0)=(y,x,0), M(x,y,1)=(y,x,2), M(x,y,2)=(y,x,1)
    def perm_comp(p, q): return [p[q[i]] for i in range(len(p))]
    gens_k27 = [
        [cmapk27[((x + 1) % 3, y, s)] for (x, y, s) in ck27],
        [cmapk27[(x, (y + 1) % 3, s)] for (x, y, s) in ck27],
        [cmapk27[(((-x - y) % 3, x % 3, (s + 1) % 3))] for (x, y, s) in ck27],
        [cmapk27[((-x - (1 if s == 1 else 0)) % 3, (-y - (1 if s == 2 else 0)) % 3, s)] for (x, y, s) in ck27],
        [cmapk27[(y % 3, x % 3, (0 if s == 0 else (2 if s == 1 else 1)))] for (x, y, s) in ck27],
    ]
    # Verify every generator preserves adjk27 and n2k27!
    for gi, gp in enumerate(gens_k27):
        for u in range(nk27):
            for v in range(nk27):
                assert ((adjk27[u] >> v) & 1) == ((adjk27[gp[u]] >> gp[v]) & 1), f"Gen {gi} broke adj"
                assert ((n2k27[u] >> v) & 1) == ((n2k27[gp[u]] >> gp[v]) & 1), f"Gen {gi} broke n2"
    grp_k27 = {tuple(range(nk27))}
    qq = [tuple(range(nk27))]
    while qq:
        cur = qq.pop()
        for gp in gens_k27:
            nxt = tuple(perm_comp(cur, gp))
            if nxt not in grp_k27:
                grp_k27.add(nxt); qq.append(nxt)
    perms_k27 = np.array(sorted(grp_k27), dtype=np.int64)
    assert perms_k27.shape == (108, 27)
    for g in [0.0, 0.35, 0.50]:
        reps, _, dd, ii, pp = reduce_triv_sparse(bk27, perms_k27, adjk27, n2k27, np.ones(nk27), g, nk27)
        Hs = csr_matrix((dd, ii, pp), shape=(len(reps), len(reps))).toarray()
        r, nr = level_r_pos(eigvalsh(Hs))
        goe_stats[f"Kag27_T9xD6_A1_g{g:.2f}"] = {"dim": len(reps), "r_mean": r, "n_spacings_Epos": nr}

    # 5C. Kagome 2x4 (N=24) Sync lam=0.5, 0.4 in T8 ky=pi/2 (already resolved!)
    nk24, adjk24, n2k24, ck24, _, _ = make_tilted_kagome((2, 0), (0, 4))
    bk24 = generate_basis(adjk24, nk24)
    subsk24 = [s for (x, y, s) in ck24]
    cmapk24 = {ck24[i]: i for i in range(nk24)}
    T8_perms = [[cmapk24[((x + dx) % 2, (y + dy) % 4, s)] for (x, y, s) in ck24] for dx in range(2) for dy in range(4)]
    chars_ky1 = [np.exp(2j * np.pi * dy / 4.0) for dx in range(2) for dy in range(4)]
    for lam in [0.50, 0.40]:
        omegas = np.array([1.0 if subsk24[i] == 0 else lam for i in range(nk24)])
        dd, ii, pp = build_pxp_csr(bk24, adjk24, n2k24, omegas, 0.0, nk24)
        H = csr_matrix((dd, ii, pp), shape=(len(bk24), len(bk24)))
        _, Hk = build_sym_block_chars(bk24, H, T8_perms, chars_ky1)
        r, nr = level_r_pos(eigvalsh(Hk))
        goe_stats[f"Kag24_T8_ky1_lam{lam:.2f}"] = {"dim": Hk.shape[0], "r_mean": r, "n_spacings_Epos": nr}
    results["goe_level_statistics"] = goe_stats
    for k, v in goe_stats.items():
        print(f"  {k:28s}: dim={v['dim']}, <r>={v['r_mean']:.4f} (n={v['n_spacings_Epos']})")

    print("[6/6] Computing Scar Towers, Eigenstate S_E(E_n), and Real-Time S_E(t) on Triangular N=27...")
    results["triangular_N27_scar_diagnostics"] = run_tri27_scar_diagnostics()

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_data.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL DONE in {time.time() - t_start:.1f}s. Saved {out_path}")


def run_tri27_scar_diagnostics():
    """
    Fully symmetry-resolved, 100% deterministic scar-tower eigenstate and
    entanglement diagnostics on Triangular N=27 (tilted (3,3)).
    Resolves G3 (T3 x C3, order 9, dim 979) completely via:
      - G27 = G3 x <T_{(1,1)}> characters q11 in {1, 2} (dim 306 each, strictly non-degenerate),
      - for q11 = 0 (dim 367):
          * when lam == 1 (p6m-symmetric H_sg(g)): G81 = G27 x <T_{(1,0)}> characters q10 in {0, 1, 2}
            (dims 127, 120, 120; every E != 0 level strictly non-degenerate),
          * when lam < 1 (Rabi synchronization breaking T_{(1,0)}): G54 = G27 x <I> inversion sectors
            I = +/-1 (strictly non-degenerate E != 0 spectrum).
    """
    n27, adj27, n2_27, c27 = make_tilted_triangular(3, 3)
    b27 = generate_basis(adj27, n27)
    dim27 = len(b27)
    subs27 = [(x - y) % 3 for (x, y) in c27]
    sub3_27 = {i: c27[i][1] % 3 for i in range(n27) if subs27[i] == 0}

    def canon27(x, y):
        a, b, N = 3, 3, 27
        u = ((a + b) * x + b * y) // N
        v = (-b * x + a * y) // N
        return (x - u * a + v * b, y - u * b - v * (a + b))

    def perm_comp(p, q):
        return [p[q[i]] for i in range(len(p))]

    cmap27 = {c27[i]: i for i in range(n27)}
    T3_gen = [cmap27[canon27(x + 3, y)] for (x, y) in c27]
    R120_gen = [cmap27[canon27(-x - y, x)] for (x, y) in c27]
    T11_gen = [cmap27[canon27(x + 1, y + 1)] for (x, y) in c27]
    T10_gen = [cmap27[canon27(x + 1, y)] for (x, y) in c27]
    INV_gen = [cmap27[canon27(-x, -y)] for (x, y) in c27]

    grp3 = {tuple(range(n27))}
    qq = [tuple(range(n27))]
    while qq:
        cur = qq.pop()
        for gp in [T3_gen, R120_gen]:
            nxt = tuple(perm_comp(cur, gp))
            if nxt not in grp3:
                grp3.add(nxt)
                qq.append(nxt)
    G3 = sorted(grp3)
    T11_p = [tuple(range(n27)), tuple(T11_gen), tuple(perm_comp(T11_gen, T11_gen))]
    T10_p = [tuple(range(n27)), tuple(T10_gen), tuple(perm_comp(T10_gen, T10_gen))]

    G27_perms, G27_m11 = [], []
    for m11 in range(3):
        for g in G3:
            G27_perms.append(list(perm_comp(T11_p[m11], g)))
            G27_m11.append(m11)

    G81_perms, G81_m10 = [], []
    for m10 in range(3):
        for m11 in range(3):
            for g in G3:
                G81_perms.append(list(perm_comp(T10_p[m10], perm_comp(T11_p[m11], g))))
                G81_m10.append(m10)

    G54_perms, G54_inv = [], []
    for mi, op in enumerate([list(range(n27)), INV_gen]):
        for p in G27_perms:
            G54_perms.append(perm_comp(op, p))
            G54_inv.append(mi)

    # Contiguous 13-site bipartition
    dist27 = {0: 0}
    qq = [0]
    for u in qq:
        for v in range(n27):
            if ((adj27[u] >> v) & 1) and v not in dist27:
                dist27[v] = dist27[u] + 1
                qq.append(v)
    maskA27 = np.int64(0)
    for u in sorted(range(n27), key=lambda u: (dist27[u], u))[:13]:
        maskA27 |= (np.int64(1) << u)

    scar_diag = {}
    for tag, lam, g in [
        ("pure_pxp", 1.0, 0.0),
        ("sg_g0.10", 1.0, 0.10),
        ("sg_g0.15", 1.0, 0.15),
        ("sg_g0.20", 1.0, 0.20),
        ("sync_lam0.70", 0.70, 0.0),
        ("sync_lam0.50", 0.50, 0.0),
    ]:
        omegas = np.array([1.0 if subs27[i] == 0 else lam for i in range(n27)])
        dd, ii, pp = build_pxp_csr(b27, adj27, n2_27, omegas, g, n27)
        H = csr_matrix((dd, ii, pp), shape=(dim27, dim27))
        td = solve_tri_clock_tdvp(g, lam)
        amap = {0: 0.0, 1: td["a_opt"], 2: 2 * np.pi - td["a_opt"]}
        th = np.array([amap[sub3_27[i]] if subs27[i] == 0 else 0.0 for i in range(n27)])
        psi0 = make_product_state(b27, th, n27)

        block_specs = []
        for q11 in [1, 2]:
            chars = [np.exp(2j * np.pi * q11 * m / 3.0) for m in G27_m11]
            block_specs.append((f"q11={q11}", build_sym_block_chars(b27, H, G27_perms, chars)))
        if lam == 1.0:
            for q10 in [0, 1, 2]:
                chars = [np.exp(2j * np.pi * q10 * m / 3.0) for m in G81_m10]
                block_specs.append((f"q11=0,q10={q10}", build_sym_block_chars(b27, H, G81_perms, chars)))
        else:
            for sgn in [+1, -1]:
                chars = [sgn ** mi for mi in G54_inv]
                block_specs.append((f"q11=0,I={sgn:+d}", build_sym_block_chars(b27, H, G54_perms, chars)))

        entries = []
        min_block_spacing = float("inf")
        tot_dim = 0
        tot_ov = 0.0
        for b_idx, (bname, (U, Hb)) in enumerate(block_specs):
            ev, vec = eigh(Hb)
            nz = np.sort(ev[np.abs(ev) > 1e-6])
            if len(nz) > 1:
                min_block_spacing = min(min_block_spacing, float(np.min(np.diff(nz))))
            psi_p = U.conj().T @ psi0
            ov = np.abs(vec.conj().T @ psi_p) ** 2
            tot_dim += len(ev)
            tot_ov += float(np.sum(ov))
            for k in range(len(ev)):
                entries.append((float(ov[k]), float(ev[k]), b_idx, bname, U, vec[:, k]))
        assert tot_dim == 979 and abs(tot_ov - 1.0) < 1e-11
        assert min_block_spacing > 1e-5, f"Unresolved degeneracy in {tag}: {min_block_spacing}"

        # Deterministic tie-safe sort by overlap descending, then energy, then sector
        entries_by_ov = sorted(entries, key=lambda e: (-round(e[0], 11), round(e[1], 9), e[2]))
        top12 = sorted(entries_by_ov[:12], key=lambda e: (round(e[1], 9), e[2]))
        tower_S = [bipartite_ee_vec(b27, e[4] @ e[5], maskA27) for e in top12]
        bulk_entries = sorted(
            [e for e in entries if abs(e[1]) < 1.5 and e[0] < 1e-3 and abs(e[1]) > 1e-6],
            key=lambda e: (round(e[1], 9), e[2]),
        )
        bulk_S = [bipartite_ee_vec(b27, e[4] @ e[5], maskA27) for e in bulk_entries[::max(1, len(bulk_entries) // 25)][:25]]

        # Real-time S_E(t) at t = 0, 3, 6, 9, 12, 15
        psi_t = expm_multiply(-1j * H, psi0, start=0.0, stop=15.0, num=16, endpoint=True)
        se_t = [bipartite_ee_vec(b27, psi_t[k], maskA27) for k in [0, 3, 6, 9, 12, 15]]
        se_pol = None
        if tag in ("pure_pxp", "sg_g0.15"):
            psi_pol = make_product_state(b27, np.zeros(n27), n27)
            pt_pol = expm_multiply(-1j * H, psi_pol, start=0.0, stop=15.0, num=16, endpoint=True)
            se_pol = [bipartite_ee_vec(b27, pt_pol[k], maskA27) for k in [0, 3, 6, 9, 12, 15]]

        scar_diag[tag] = {
            "sym_dim": tot_dim,
            "min_intra_block_E_spacing": float(f"{min_block_spacing:.3e}"),
            "sum_top15_overlap": float(sum(e[0] for e in entries_by_ov[:15])),
            "sum_top16_overlap": float(sum(e[0] for e in entries_by_ov[:16])),
            "bulk_SE_median": float(np.median(bulk_S)),
            "scar_SE_min": float(np.min(tower_S)),
            "scar_SE_median": float(np.median(tower_S)),
            "expected_dE_tdvp": float(2 * np.pi / td["T"]),
            "top12_E": [round(e[1], 4) for e in top12],
            "top12_sector": [e[3] for e in top12],
            "top12_ov": [round(e[0], 5) for e in top12],
            "top12_SE": [round(float(s), 4) for s in tower_S],
            "SE_t_0_3_6_9_12_15": [round(s, 4) for s in se_t],
            "SE_polarized_0_3_6_9_12_15": [round(s, 4) for s in se_pol] if se_pol else None,
        }
        print(
            f"  Tri27 {tag:14s}: sum_top16={scar_diag[tag]['sum_top16_overlap']:.4f} "
            f"(top15={scar_diag[tag]['sum_top15_overlap']:.4f}), bulk_SE={scar_diag[tag]['bulk_SE_median']:.3f}, "
            f"scar_SE_min={scar_diag[tag]['scar_SE_min']:.3f}, SE(t)={scar_diag[tag]['SE_t_0_3_6_9_12_15']}"
        )
    return scar_diag


if __name__ == "__main__":
    main()
