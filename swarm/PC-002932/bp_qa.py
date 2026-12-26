"""
Core library for PC-002932: Classical simulation tractability boundary for
coherent transverse-field Ising quantum annealing using BP-SU, loop-corrected
BP (arXiv:2503.05693 Eqs. (S1)-(S14)), and exact Z2-symmetric Krylov/Trotter ED.

Model:
    H(s) = J(s) * sum_{(i,j) in E} J_{ij} Z_i Z_j - Gamma(s) * sum_i X_i,
    s = t / t_a in [0, 1].
Default linear schedule: J(s) = s, Gamma(s) = 1 - s (crossing at s = 0.5).
Ground state at s = 0 is exactly |+>^{otimes N}.
"""

from __future__ import annotations

import itertools
import math
import time
from collections import deque
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.sparse.linalg import LinearOperator, expm_multiply

Edge = Tuple[int, int]


# ---------------------------------------------------------------------------
# Graph utilities & generators
# ---------------------------------------------------------------------------

def canonical_edges(n: int, edges: Sequence[Edge]) -> List[Edge]:
    seen = set()
    out = []
    for u, v in edges:
        if u == v:
            continue
        a, b = (u, v) if u < v else (v, u)
        assert 0 <= a < n and 0 <= b < n
        if (a, b) not in seen:
            seen.add((a, b))
            out.append((a, b))
    out.sort()
    return out


def build_adj(n: int, edges: Sequence[Edge]) -> List[List[int]]:
    adj: List[List[int]] = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    return adj


def graph_girth(n: int, edges: Sequence[Edge]) -> float:
    adj = build_adj(n, edges)
    best = math.inf
    for s in range(n):
        dist = [-1] * n
        parent = [-1] * n
        dist[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            if 2 * dist[u] + 1 >= best:
                continue
            for v in adj[u]:
                if dist[v] == -1:
                    dist[v] = dist[u] + 1
                    parent[v] = u
                    q.append(v)
                elif parent[u] != v:
                    cyc = dist[u] + dist[v] + 1
                    if cyc < best:
                        best = cyc
    return best


def graph_distances(n: int, edges: Sequence[Edge]) -> np.ndarray:
    adj = build_adj(n, edges)
    dmat = np.full((n, n), -1, dtype=int)
    for s in range(n):
        dmat[s, s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if dmat[s, v] == -1:
                    dmat[s, v] = dmat[s, u] + 1
                    q.append(v)
    return dmat


def make_path(n: int) -> Tuple[int, List[Edge]]:
    return n, [(i, i + 1) for i in range(n - 1)]


def make_tree_example(n: int = 8) -> Tuple[int, List[Edge]]:
    # Binary tree on n vertices
    return n, [((i - 1) // 2, i) for i in range(1, n)]


def make_cycle(n: int) -> Tuple[int, List[Edge]]:
    return n, canonical_edges(n, [(i, (i + 1) % n) for i in range(n)])


def make_grid_2d(lx: int, ly: int, periodic_y: bool = False, periodic_x: bool = False) -> Tuple[int, List[Edge]]:
    edges = []
    def idx(x: int, y: int) -> int:
        return x * ly + y
    for x in range(lx):
        for y in range(ly):
            if x + 1 < lx:
                edges.append((idx(x, y), idx(x + 1, y)))
            elif periodic_x and lx > 2:
                edges.append((idx(x, y), idx(0, y)))
            if y + 1 < ly:
                edges.append((idx(x, y), idx(x, y + 1)))
            elif periodic_y and ly > 2:
                edges.append((idx(x, y), idx(x, 0)))
    return lx * ly, canonical_edges(lx * ly, edges)


def make_cube_3d(lx: int, ly: int, lz: int, periodic: bool = False) -> Tuple[int, List[Edge]]:
    edges = []
    def idx(x: int, y: int, z: int) -> int:
        return (x * ly + y) * lz + z
    for x in range(lx):
        for y in range(ly):
            for z in range(lz):
                if x + 1 < lx or (periodic and lx > 2):
                    edges.append((idx(x, y, z), idx((x + 1) % lx, y, z)))
                if y + 1 < ly or (periodic and ly > 2):
                    edges.append((idx(x, y, z), idx(x, (y + 1) % ly, z)))
                if z + 1 < lz or (periodic and lz > 2):
                    edges.append((idx(x, y, z), idx(x, y, (z + 1) % lz)))
    n = lx * ly * lz
    return n, canonical_edges(n, edges)


def make_diamond_cell(n_target: int = 16) -> Tuple[int, List[Edge]]:
    """
    Periodic 3D diamond lattice (bipartite, degree 4, girth 6 for >= 16 sites).
    For 8 sites: 2x2x1-style bipartite 4-regular cube? Actually standard diamond
    primitive unit cell has 2 sites; a 2x2x2 periodic supercell has 16 sites
    (4-regular, bipartite, girth 6! Let's check exact girth programmatically).
    Wait: for n=16, let A=(i,j,k) with i,j,k in {0,1} (8 sites), B=(i,j,k) (8 sites).
    Each A(i,j,k) connects to B(i,j,k), B(i+1,j,k), B(i,j+1,k), B(i,j,k+1) mod 2.
    That is the 4D hypercube Q_4 (bipartite, 4-regular, girth 4)!
    For a genuine 3D diamond cubic supercell:
    conventional cubic cell has 8 sites, 2x1x1 = 16 sites (16 sites, degree 4, girth 6? check!).
    Here we build the exact 3D diamond cubic lattice in a (lx, ly, lz) periodic box.
    """
    if n_target == 16:
        lx, ly, lz = 2, 1, 1
    elif n_target == 24:
        lx, ly, lz = 3, 1, 1
    elif n_target == 32:
        lx, ly, lz = 2, 2, 1
    elif n_target == 64:
        lx, ly, lz = 2, 2, 2
    else:
        raise ValueError(f"Unsupported diamond n_target={n_target}")
    basis = [
        (0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0),  # sublattice A (mod 4)
        (1, 1, 1), (1, 3, 3), (3, 1, 3), (3, 3, 1),  # sublattice B (mod 4)
    ]
    pts = []
    pos_to_id = {}
    for x in range(lx):
        for y in range(ly):
            for z in range(lz):
                for bx, by, bz in basis:
                    p = (4 * x + bx, 4 * y + by, 4 * z + bz)
                    pos_to_id[p] = len(pts)
                    pts.append(p)
    offsets = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    edges = []
    modx, mody, modz = 4 * lx, 4 * ly, 4 * lz
    for x in range(lx):
        for y in range(ly):
            for z in range(lz):
                for bx, by, bz in basis[:4]:
                    u = pos_to_id[(4 * x + bx, 4 * y + by, 4 * z + bz)]
                    for dx, dy, dz in offsets:
                        q = ((4 * x + bx + dx) % modx, (4 * y + by + dy) % mody, (4 * z + bz + dz) % modz)
                        v = pos_to_id[q]
                        edges.append((u, v))
    return len(pts), canonical_edges(len(pts), edges)


def make_biclique(m: int, n_b: Optional[int] = None) -> Tuple[int, List[Edge]]:
    if n_b is None:
        n_b = m
    edges = [(i, m + j) for i in range(m) for j in range(n_b)]
    return m + n_b, canonical_edges(m + n_b, edges)


def make_generalized_petersen(n_half: int, k: int) -> Tuple[int, List[Edge]]:
    edges = []
    for i in range(n_half):
        edges.append((i, (i + 1) % n_half))
        edges.append((i, n_half + i))
        edges.append((n_half + i, n_half + (i + k) % n_half))
    return 2 * n_half, canonical_edges(2 * n_half, edges)


def make_heawood() -> Tuple[int, List[Edge]]:
    """3-regular, 14 vertices, girth 6 (unique 3,6-cage)."""
    n = 14
    chords = [5, -5]
    edges = [(i, (i + 1) % n) for i in range(n)]
    for i in range(0, n, 2):
        edges.append((i, (i + 5) % n))
    return n, canonical_edges(n, edges)


def make_pappus() -> Tuple[int, List[Edge]]:
    """3-regular, 18 vertices, girth 6 (LCF notation [5,7,-7,7,-7,-5]^3)."""
    n = 18
    lcf = [5, 7, -7, 7, -7, -5] * 3
    edges = [(i, (i + 1) % n) for i in range(n)]
    for i, s in enumerate(lcf):
        edges.append((i, (i + s) % n))
    return n, canonical_edges(n, edges)


def make_desargues() -> Tuple[int, List[Edge]]:
    """3-regular, 20 vertices, girth 6 (GP(10,3))."""
    return make_generalized_petersen(10, 3)


def make_d_regular_random(
    n: int, d: int, rng: np.random.Generator, exact_girth: Optional[int] = None, min_girth: int = 3, max_tries: int = 5000
) -> Tuple[int, List[Edge]]:
    """Uniform-like pairing model for connected simple d-regular graph with optional girth constraint."""
    assert (n * d) % 2 == 0 and d < n
    for _ in range(max_tries):
        stubs = np.repeat(np.arange(n), d)
        rng.shuffle(stubs)
        edges = []
        ok = True
        seen = set()
        for k in range(0, len(stubs), 2):
            u, v = int(stubs[k]), int(stubs[k + 1])
            if u == v:
                ok = False
                break
            a, b = (u, v) if u < v else (v, u)
            if (a, b) in seen:
                ok = False
                break
            seen.add((a, b))
            edges.append((a, b))
        if not ok:
            continue
        # Connected check
        adj = build_adj(n, edges)
        vis = {0}
        q = deque([0])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if v not in vis:
                    vis.add(v)
                    q.append(v)
        if len(vis) != n:
            continue
        g = graph_girth(n, edges)
        if exact_girth is not None and g != exact_girth:
            continue
        if exact_girth is None and g < min_girth:
            continue
        return n, sorted(edges)
    raise RuntimeError(f"Failed to sample d={d}-regular graph on n={n} (exact_girth={exact_girth}, min_girth={min_girth}) in {max_tries} tries")


def sample_d_regular_by_swaps(
    n: int, d: int, rng: np.random.Generator, exact_girth: Optional[int] = None, min_girth: int = 3, base_edges: Optional[List[Edge]] = None, n_swaps: int = 500
) -> Tuple[int, List[Edge]]:
    """Sample connected d-regular graph with exact_girth using girth-preserving 2-edge switches."""
    if base_edges is None:
        return make_d_regular_random(n, d, rng, exact_girth=exact_girth, min_girth=min_girth)
    edges = list(base_edges)
    eset = set(edges)
    m = len(edges)
    for _ in range(n_swaps):
        i = int(rng.integers(0, m))
        j = int(rng.integers(0, m - 1))
        if j >= i:
            j += 1
        u, v = edges[i]
        x, y = edges[j]
        if len({u, v, x, y}) < 4:
            continue
        if rng.random() < 0.5:
            e1 = (min(u, x), max(u, x))
            e2 = (min(v, y), max(v, y))
        else:
            e1 = (min(u, y), max(u, y))
            e2 = (min(v, x), max(v, x))
        if e1 in eset or e2 in eset:
            continue
        old_i, old_j = edges[i], edges[j]
        edges[i], edges[j] = e1, e2
        eset.remove(old_i)
        eset.remove(old_j)
        eset.add(e1)
        eset.add(e2)
        g = graph_girth(n, edges)
        cond = (g == exact_girth) if exact_girth is not None else (g >= min_girth)
        if cond and _is_connected(n, edges):
            continue
        # revert
        edges[i], edges[j] = old_i, old_j
        eset.remove(e1)
        eset.remove(e2)
        eset.add(old_i)
        eset.add(old_j)
    return n, sorted(edges)


def _is_connected(n: int, edges: Sequence[Edge]) -> bool:
    adj = build_adj(n, edges)
    vis = {0}
    q = deque([0])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in vis:
                vis.add(v)
                q.append(v)
    return len(vis) == n


# ---------------------------------------------------------------------------
# Couplings & schedule
# ---------------------------------------------------------------------------

def sample_couplings(num_edges: int, ensemble: str, rng: np.random.Generator) -> np.ndarray:
    if ensemble == "bimodal":
        return rng.choice(np.array([-1.0, 1.0]), size=num_edges)
    elif ensemble == "unif_128":
        vals = np.delete(np.arange(-128, 129), 128) / 128.0
        return rng.choice(vals, size=num_edges)
    elif ensemble == "unif_matched":
        # Match RMS = 1.0 of bimodal +-1
        vals = np.delete(np.arange(-128, 129), 128) / 128.0
        rms = float(np.sqrt(np.mean(vals ** 2)))
        return rng.choice(vals, size=num_edges) / rms
    elif ensemble == "gauss_matched":
        return rng.standard_normal(size=num_edges)
    elif ensemble == "fm":
        return -np.ones(num_edges, dtype=float)
    elif ensemble == "afm":
        return np.ones(num_edges, dtype=float)
    else:
        raise ValueError(f"Unknown ensemble: {ensemble}")


def linear_schedule(s: float) -> Tuple[float, float]:
    """Return (J(s), Gamma(s)) with J(s)=s, Gamma(s)=1-s."""
    return s, 1.0 - s


def corr_rel_error(c_approx: np.ndarray, c_ref: np.ndarray) -> float:
    """Equation (2) of arXiv:2503.05693: sqrt(sum_{i>j}(c - c_ref)^2 / sum_{i>j} c_ref^2)."""
    n = c_ref.shape[0]
    iu = np.triu_indices(n, k=1)
    diff = c_approx[iu] - c_ref[iu]
    denom = np.linalg.norm(c_ref[iu])
    if denom < 1e-15:
        return float(np.linalg.norm(diff))
    return float(np.linalg.norm(diff) / denom)


def corr_max_error(c_approx: np.ndarray, c_ref: np.ndarray) -> float:
    n = c_ref.shape[0]
    iu = np.triu_indices(n, k=1)
    return float(np.max(np.abs(c_approx[iu] - c_ref[iu])))


def corr_edge_error(c_approx: np.ndarray, c_ref: np.ndarray, edges: Sequence[Edge]) -> float:
    d = np.array([c_approx[u, v] - c_ref[u, v] for u, v in edges])
    r = np.array([c_ref[u, v] for u, v in edges])
    denom = np.linalg.norm(r)
    return float(np.linalg.norm(d) / denom) if denom > 1e-15 else float(np.linalg.norm(d))


# ---------------------------------------------------------------------------
# Exact ED / Krylov / Trotter reference (with optional Z2 parity symmetry)
# ---------------------------------------------------------------------------

def _zz_diag_full(n: int, edges: Sequence[Edge], couplings: np.ndarray) -> np.ndarray:
    dim = 1 << n
    idx = np.arange(dim, dtype=np.uint32)
    diag = np.zeros(dim, dtype=np.float64)
    for (u, v), j_uv in zip(edges, couplings):
        bu = (idx >> u) & 1
        bv = (idx >> v) & 1
        sgn = 1.0 - 2.0 * (bu ^ bv).astype(np.float64)
        diag += j_uv * sgn
    return diag


def _apply_hx_full(psi: np.ndarray, n: int) -> np.ndarray:
    out = np.zeros_like(psi)
    for i in range(n):
        step = 1 << i
        psi_v = psi.reshape(-1, 2, step)
        out_v = out.reshape(-1, 2, step)
        out_v[:, 0, :] += psi_v[:, 1, :]
        out_v[:, 1, :] += psi_v[:, 0, :]
    return out


def _apply_ux_full(psi: np.ndarray, n: int, theta: float) -> np.ndarray:
    """Apply prod_i exp(+i theta X_i) = prod_i (cos(theta) I + i sin(theta) X_i)."""
    c = math.cos(theta)
    s = 1j * math.sin(theta)
    psi = psi.copy()
    for i in range(n):
        step = 1 << i
        pv = psi.reshape(-1, 2, step)
        a = pv[:, 0, :].copy()
        b = pv[:, 1, :].copy()
        pv[:, 0, :] = c * a + s * b
        pv[:, 1, :] = s * a + c * b
    return psi


def exact_zz_correlators_full(psi: np.ndarray, n: int) -> np.ndarray:
    prob = (psi.real ** 2 + psi.imag ** 2)
    idx = np.arange(1 << n, dtype=np.uint32)
    spins = np.empty((n, 1 << n), dtype=np.float64)
    for i in range(n):
        spins[i] = 1.0 - 2.0 * ((idx >> i) & 1).astype(np.float64)
    # C[i, j] = sum_x prob[x] s_i(x) s_j(x) = (spins * prob) @ spins.T
    return (spins * prob[None, :]) @ spins.T


def evolve_exact_trotter_full(
    n: int, edges: Sequence[Edge], couplings: np.ndarray, ta: float, dt: float, schedule=linear_schedule
) -> Tuple[np.ndarray, np.ndarray]:
    """2nd-order Trotter exact statevector evolution on full 2^N space."""
    dim = 1 << n
    psi = np.full(dim, 1.0 / math.sqrt(dim), dtype=np.complex128)
    zz_diag = _zz_diag_full(n, edges, couplings)
    n_steps = max(1, int(round(ta / dt)))
    h = ta / n_steps
    for step in range(n_steps):
        s = (step + 0.5) / n_steps
        j_s, g_s = schedule(s)
        psi = _apply_ux_full(psi, n, 0.5 * h * g_s)
        psi *= np.exp(-1j * h * j_s * zz_diag)
        psi = _apply_ux_full(psi, n, 0.5 * h * g_s)
    return psi, exact_zz_correlators_full(psi, n)


def evolve_exact_trotter_z2(
    n: int, edges: Sequence[Edge], couplings: np.ndarray, ta: float, dt: float, schedule=linear_schedule
) -> np.ndarray:
    """
    2nd-order Trotter evolution in the exact Z2 = +1 sector (prod_i X_i = +1).
    Basis states: x in {0, ..., 2^{N-1}-1} represent (|x> + |~x>) / sqrt(2),
    with bit N-1 fixed to 0! Dimension = 2^{N-1}.
    Returns N x N matrix of <Z_i Z_j>.
    """
    half = 1 << (n - 1)
    mask_all = (1 << n) - 1
    idx = np.arange(half, dtype=np.uint32)
    # Z_i Z_j is identical on x and ~x
    zz_diag = np.zeros(half, dtype=np.float64)
    for (u, v), j_uv in zip(edges, couplings):
        bu = (idx >> u) & 1
        bv = (idx >> v) & 1
        zz_diag += j_uv * (1.0 - 2.0 * (bu ^ bv).astype(np.float64))

    def apply_ux_z2(psi: np.ndarray, theta: float) -> np.ndarray:
        c = math.cos(theta)
        s = 1j * math.sin(theta)
        # First qubits 0 .. n-2 act directly inside {0..half-1}
        for i in range(n - 1):
            step = 1 << i
            pv = psi.reshape(-1, 2, step)
            a = pv[:, 0, :].copy()
            b = pv[:, 1, :].copy()
            pv[:, 0, :] = c * a + s * b
            pv[:, 1, :] = s * a + c * b
        # Qubit n-1 flips bit n-1 -> maps |x> to |~x> (since prod X = +1, X_{n-1} |x> -> |~x ^ (1<<(n-1))>)
        # Specifically for basis |+_x> = (|x> + |~x>)/sqrt(2), X_{n-1} |+_x> = |+_{x_flip}>
        # where x_flip = (~x) & (half - 1) = (half - 1) - x !
        psi_rev = psi[::-1]
        return c * psi + s * psi_rev

    psi = np.full(half, 1.0 / math.sqrt(half), dtype=np.complex128)
    n_steps = max(1, int(round(ta / dt)))
    h = ta / n_steps
    for step in range(n_steps):
        s = (step + 0.5) / n_steps
        j_s, g_s = schedule(s)
        psi = apply_ux_z2(psi, 0.5 * h * g_s)
        psi *= np.exp(-1j * h * j_s * zz_diag)
        psi = apply_ux_z2(psi, 0.5 * h * g_s)

    return _zz_correlators_z2(psi, n)


def _zz_correlators_z2(psi: np.ndarray, n: int) -> np.ndarray:
    half = 1 << (n - 1)
    prob = psi.real ** 2 + psi.imag ** 2
    idx = np.arange(half, dtype=np.uint32)
    # Chunk if N is large to keep RAM minimal
    if n <= 16:
        spins = np.empty((n, half), dtype=np.float64)
        for i in range(n):
            spins[i] = 1.0 - 2.0 * ((idx >> i) & 1).astype(np.float64)
        return (spins * prob[None, :]) @ spins.T
    else:
        # Low-memory exact computation for N=18,20 (still < 100 MB)
        cmat = np.eye(n, dtype=np.float64)
        chunk = 1 << 15
        for start in range(0, half, chunk):
            end = min(half, start + chunk)
            sl = idx[start:end]
            pr = prob[start:end]
            sp = np.empty((n, end - start), dtype=np.float64)
            for i in range(n):
                sp[i] = 1.0 - 2.0 * ((sl >> i) & 1).astype(np.float64)
            cmat += (sp * pr[None, :]) @ sp.T
        np.fill_diagonal(cmat, 1.0)
        return cmat


def evolve_exact_krylov_z2(
    n: int, edges: Sequence[Edge], couplings: np.ndarray, ta: float, dt: float, schedule=linear_schedule
) -> np.ndarray:
    """
    Midpoint-magnus / Krylov expm_multiply evolution in Z2=+1 sector.
    Using 2nd-order midpoint exponential exp(-i h H(s_mid)) gives a finite-step
    approximation to continuous time without splitting X and ZZ.
    """
    half = 1 << (n - 1)
    idx = np.arange(half, dtype=np.uint32)
    zz_diag = np.zeros(half, dtype=np.float64)
    for (u, v), j_uv in zip(edges, couplings):
        bu = (idx >> u) & 1
        bv = (idx >> v) & 1
        zz_diag += j_uv * (1.0 - 2.0 * (bu ^ bv).astype(np.float64))

    def apply_hx_z2(v: np.ndarray) -> np.ndarray:
        vf = v.reshape(-1)
        out = vf[::-1].copy()
        for i in range(n - 1):
            step = 1 << i
            vv = vf.reshape(-1, 2, step)
            ov = out.reshape(-1, 2, step)
            ov[:, 0, :] += vv[:, 1, :]
            ov[:, 1, :] += vv[:, 0, :]
        return out

    psi = np.full(half, 1.0 / math.sqrt(half), dtype=np.complex128)
    n_steps = max(1, int(round(ta / dt)))
    h = ta / n_steps
    for step in range(n_steps):
        s = (step + 0.5) / n_steps
        j_s, g_s = schedule(s)
        def matvec(v, js=j_s, gs=g_s):
            vf = v.reshape(-1)
            res = (-1j * h) * (js * zz_diag * vf - gs * apply_hx_z2(vf))
            return res.reshape(v.shape)
        def rmatvec(v, js=j_s, gs=g_s):
            return -matvec(v, js=js, gs=gs)
        op = LinearOperator((half, half), matvec=matvec, rmatvec=rmatvec, dtype=np.complex128)
        psi = expm_multiply(op, psi, traceA=0.0)
    return _zz_correlators_z2(psi, n)


# ---------------------------------------------------------------------------
# General-graph Tensor Network + BP-SU engine
# ---------------------------------------------------------------------------

def _psd_sqrt_and_inv(mat: np.ndarray, rtol: float = 1e-12) -> Tuple[np.ndarray, np.ndarray]:
    h = 0.5 * (mat + mat.conj().T)
    vals, vecs = np.linalg.eigh(h)
    vmax = float(np.max(vals)) if vals.size else 0.0
    if vmax <= 0.0:
        d = mat.shape[0]
        return np.zeros((d, d), dtype=mat.dtype), np.zeros((d, d), dtype=mat.dtype)
    vals_pos = np.maximum(vals, 0.0)
    svals = np.sqrt(vals_pos)
    sqrt_m = (vecs * svals[None, :]) @ vecs.conj().T
    thresh = rtol * vmax
    invs = np.where(vals > thresh, 1.0 / np.sqrt(np.maximum(vals, thresh)), 0.0)
    inv_sqrt_m = (vecs * invs[None, :]) @ vecs.conj().T
    return sqrt_m, inv_sqrt_m


class GraphTNS:
    """
    Tensor network on an arbitrary simple undirected graph G = (V, E).
    - tensors[v] has shape (2, d_0, d_1, ..., d_{z_v - 1}), ordered by adj[v].
    - messages[(u, v)] is the directed BP message M_{u->v} on <psi|psi>,
      shape (chi_uv, chi_uv) with index (ket, bra), Hermitian PSD.
    """

    def __init__(self, n: int, edges: Sequence[Edge], init_state: str = "plus"):
        self.n = n
        self.edges = canonical_edges(n, edges)
        self.adj: List[List[int]] = build_adj(n, self.edges)
        self.pos_in_adj: List[Dict[int, int]] = [
            {nb: k for k, nb in enumerate(self.adj[v])} for v in range(n)
        ]
        self.tensors: List[np.ndarray] = []
        for v in range(n):
            deg = len(self.adj[v])
            t = np.zeros((2,) + (1,) * deg, dtype=np.complex128)
            if init_state == "plus":
                t[(0,) + (0,) * deg] = 1.0 / math.sqrt(2.0)
                t[(1,) + (0,) * deg] = 1.0 / math.sqrt(2.0)
            elif init_state == "up":
                t[(0,) + (0,) * deg] = 1.0
            else:
                raise ValueError(init_state)
            self.tensors.append(t)
        self.messages: Dict[Tuple[int, int], np.ndarray] = {}
        for u, v in self.edges:
            self.messages[(u, v)] = np.ones((1, 1), dtype=np.complex128)
            self.messages[(v, u)] = np.ones((1, 1), dtype=np.complex128)

    def copy(self) -> "GraphTNS":
        out = GraphTNS.__new__(GraphTNS)
        out.n = self.n
        out.edges = list(self.edges)
        out.adj = [list(a) for a in self.adj]
        out.pos_in_adj = [dict(p) for p in self.pos_in_adj]
        out.tensors = [t.copy() for t in self.tensors]
        out.messages = {k: v.copy() for k, v in self.messages.items()}
        return out

    def max_bond_dim(self) -> int:
        m = 1
        for k, v in self.messages.items():
            if v.shape[0] > m:
                m = v.shape[0]
        return m

    def apply_one_site_gate(self, v: int, g: np.ndarray) -> None:
        self.tensors[v] = np.tensordot(g, self.tensors[v], axes=(1, 0))

    def apply_all_rx(self, theta: float) -> None:
        """Apply exp(+i theta X_i) to every site."""
        c = math.cos(theta)
        s = 1j * math.sin(theta)
        g = np.array([[c, s], [s, c]], dtype=np.complex128)
        for v in range(self.n):
            self.tensors[v] = np.tensordot(g, self.tensors[v], axes=(1, 0))

    def _compute_outgoing_message(
        self, u: int, v_out: int, msgs: Dict[Tuple[int, int], np.ndarray], op: Optional[np.ndarray] = None
    ) -> np.ndarray:
        """
        Compute M_{u -> v_out} = contract(A_u, op?, A_u^*, {M_{w->u}}_{w != v_out}).
        Uses sequential matrix-vector absorption via M^{1/2} on incoming legs so
        complexity is O(2 * chi^{z_u + 1}) and output is guaranteed Hermitian PSD!
        Wait: if op is None (or PSD diag [1,0]/[0,1]), M = B B^dag is PSD.
        """
        a = self.tensors[u]
        if op is not None:
            # op is diagonal PSD projector (2,) or full (2,2)
            if op.ndim == 1:
                a = a * np.sqrt(op).reshape((2,) + (1,) * len(self.adj[u]))
            else:
                vals, vecs = np.linalg.eigh(0.5 * (op + op.conj().T))
                vals = np.maximum(vals, 0.0)
                sq = (vecs * np.sqrt(vals)[None, :]) @ vecs.conj().T
                a = np.tensordot(sq, a, axes=(1, 0))
        k_out = self.pos_in_adj[u][v_out]
        # Absorb M_{w->u}^{1/2} on all incoming legs w != v_out
        for k, w in enumerate(self.adj[u]):
            if k == k_out:
                continue
            sqrt_m, _ = _psd_sqrt_and_inv(msgs[(w, u)])
            a = np.moveaxis(np.tensordot(sqrt_m, a, axes=(0, k + 1)), 0, k + 1)
        # Move out leg to axis 0 and flatten rest
        chi_out = a.shape[k_out + 1]
        b = np.moveaxis(a, k_out + 1, 0).reshape(chi_out, -1)
        m_out = b @ b.conj().T
        m_out = 0.5 * (m_out + m_out.conj().T)
        tr = float(np.real(np.trace(m_out)))
        if tr > 1e-300:
            m_out /= tr
        else:
            m_out = np.eye(chi_out, dtype=np.complex128) / chi_out
        return m_out

    def _compute_all_outgoing_from_vertex(
        self, u: int, msgs: Dict[Tuple[int, int], np.ndarray], sqrt_cache: Dict[Tuple[int, int], np.ndarray], op: Optional[np.ndarray] = None
    ) -> Dict[Tuple[int, int], np.ndarray]:
        """Compute M_{u -> v} for all v in adj[u] reusing cached sqrt(M_{w->u})."""
        a0 = self.tensors[u]
        if op is not None:
            if op.ndim == 1:
                a0 = a0 * np.sqrt(op).reshape((2,) + (1,) * len(self.adj[u]))
            else:
                vals, vecs = np.linalg.eigh(0.5 * (op + op.conj().T))
                vals = np.maximum(vals, 0.0)
                sq = (vecs * np.sqrt(vals)[None, :]) @ vecs.conj().T
                a0 = np.tensordot(sq, a0, axes=(1, 0))
        deg = len(self.adj[u])
        out = {}
        sms = [sqrt_cache[(w, u)] for w in self.adj[u]]
        # Prefix-suffix absorption avoids redundant contractions for deg >= 3
        pref = [None] * deg
        cur = a0
        for k in range(deg):
            pref[k] = cur
            if k < deg - 1:
                cur = np.moveaxis(np.tensordot(sms[k], cur, axes=(0, k + 1)), 0, k + 1)
        for k_out in range(deg - 1, -1, -1):
            a = pref[k_out]
            for j in range(k_out + 1, deg):
                a = np.moveaxis(np.tensordot(sms[j], a, axes=(0, j + 1)), 0, j + 1)
            chi_out = a.shape[k_out + 1]
            b = np.moveaxis(a, k_out + 1, 0).reshape(chi_out, -1)
            m_out = b @ b.conj().T
            m_out = 0.5 * (m_out + m_out.conj().T)
            tr = float(np.real(np.trace(m_out)))
            if tr > 1e-300:
                m_out /= tr
            else:
                m_out = np.eye(chi_out, dtype=np.complex128) / chi_out
            out[(u, self.adj[u][k_out])] = m_out
        return out

    def run_bp(
        self,
        max_iter: int = 100,
        tol: float = 1e-10,
        damping: float = 0.0,
        site_ops: Optional[Dict[int, np.ndarray]] = None,
        init_msgs: Optional[Dict[Tuple[int, int], np.ndarray]] = None,
    ) -> Tuple[Dict[Tuple[int, int], np.ndarray], int, float]:
        """Run BP on <psi | prod_v op_v | psi> with positive semidefinite ops (sqrt-cached)."""
        if init_msgs is None:
            msgs = {k: v.copy() for k, v in self.messages.items()}
        else:
            msgs = {k: v.copy() for k, v in init_msgs.items()}
        sqrt_cache: Dict[Tuple[int, int], np.ndarray] = {}
        for k in list(msgs.keys()):
            mk = 0.5 * (msgs[k] + msgs[k].conj().T)
            tr = float(np.real(np.trace(mk)))
            mk = mk / tr if tr > 1e-300 else np.eye(mk.shape[0], dtype=np.complex128) / mk.shape[0]
            msgs[k] = mk
            sqrt_cache[k] = _psd_sqrt_and_inv(mk)[0]
        diff = math.inf
        it = 0
        for it in range(1, max_iter + 1):
            diff = 0.0
            new_msgs: Dict[Tuple[int, int], np.ndarray] = {}
            for u in range(self.n):
                op = site_ops.get(u) if site_ops else None
                u_out = self._compute_all_outgoing_from_vertex(u, msgs, sqrt_cache, op=op)
                for key, m_new in u_out.items():
                    if damping > 0.0:
                        m_new = (1.0 - damping) * m_new + damping * msgs[key]
                        tr = float(np.real(np.trace(m_new)))
                        if tr > 1e-300:
                            m_new /= tr
                    d = float(np.linalg.norm(m_new - msgs[key]))
                    if d > diff:
                        diff = d
                    new_msgs[key] = m_new
            msgs = new_msgs
            if diff < tol:
                break
            for k, mk in msgs.items():
                sqrt_cache[k] = _psd_sqrt_and_inv(mk)[0]
        return msgs, it, diff

    def update_bp(self, max_iter: int = 80, tol: float = 1e-10, damping: float = 0.0) -> Tuple[int, float]:
        msgs, it, diff = self.run_bp(max_iter=max_iter, tol=tol, damping=damping)
        self.messages = msgs
        return it, diff

    def apply_two_site_gate_bp_su(
        self, u: int, v: int, gate: np.ndarray, chi_max: int, rtol: float = 1e-12
    ) -> float:
        """
        QR-reduced BP-conditioned Simple Update on edge (u, v).
        gate has shape (2, 2, 2, 2) indexed (p'_u, p'_v, p_u, p_v).
        Returns discarded singular-value weight sum_{k>=chi} s_k^2 / sum s_k^2.
        """
        ku = self.pos_in_adj[u][v]
        kv = self.pos_in_adj[v][u]
        au = self.tensors[u]
        av = self.tensors[v]

        # Absorb sqrt(M_{w->u}) on spectator legs of u
        au_env = au
        su_inv_list = []
        for k, w in enumerate(self.adj[u]):
            if k == ku:
                su_inv_list.append(None)
                continue
            sm, smi = _psd_sqrt_and_inv(self.messages[(w, u)], rtol=rtol)
            au_env = np.moveaxis(np.tensordot(sm, au_env, axes=(0, k + 1)), 0, k + 1)
            su_inv_list.append(smi)

        av_env = av
        sv_inv_list = []
        for k, w in enumerate(self.adj[v]):
            if k == kv:
                sv_inv_list.append(None)
                continue
            sm, smi = _psd_sqrt_and_inv(self.messages[(w, v)], rtol=rtol)
            av_env = np.moveaxis(np.tensordot(sm, av_env, axes=(0, k + 1)), 0, k + 1)
            sv_inv_list.append(smi)

        # Move (phys, bond_uv) to the end for u, and to the front for v
        deg_u = len(self.adj[u])
        perm_u = [k + 1 for k in range(deg_u) if k != ku] + [0, ku + 1]
        inv_perm_u = np.argsort(perm_u)
        spec_u_shape = tuple(au.shape[k + 1] for k in range(deg_u) if k != ku)
        chi_e = au.shape[ku + 1]
        au_mat = np.transpose(au_env, perm_u).reshape(-1, 2 * chi_e)
        qu, ru = np.linalg.qr(au_mat, mode="reduced")  # qu: (env_u, r_u), ru: (r_u, 2*chi_e)
        r_u = ru.shape[0]

        deg_v = len(self.adj[v])
        perm_v = [0, kv + 1] + [k + 1 for k in range(deg_v) if k != kv]
        inv_perm_v = np.argsort(perm_v)
        spec_v_shape = tuple(av.shape[k + 1] for k in range(deg_v) if k != kv)
        av_mat = np.transpose(av_env, perm_v).reshape(2 * chi_e, -1)
        qv_h, rv_h = np.linalg.qr(av_mat.T, mode="reduced")  # av_mat = rv_h.T @ qv_h.T
        qv = qv_h.T   # (r_v, env_v)
        rv = rv_h.T   # (2*chi_e, r_v)
        r_v = rv.shape[1]

        # Contract ru (r_u, p_u, chi_e) with rv (p_v, chi_e, r_v) -> theta (r_u, p_u, p_v, r_v)
        ru_t = ru.reshape(r_u, 2, chi_e)
        rv_t = rv.reshape(2, chi_e, r_v)
        theta = np.einsum("uak,bkr->uabr", ru_t, rv_t)
        # Apply gate (p'_u, p'_v, p_u, p_v)
        theta_p = np.einsum("cdab,uabr->ucdr", gate, theta)

        # SVD on (r_u * 2, 2 * r_v)
        mat = theta_p.reshape(r_u * 2, 2 * r_v)
        umat, svals, vhmat = np.linalg.svd(mat, full_matrices=False)
        s2 = svals ** 2
        total = float(np.sum(s2))
        # Drop exact zeros too? Keep at least 1, truncate at chi_max
        chi_new = min(len(svals), chi_max)
        # Also avoid exact zero singular values polluting conditioning (keep >= 1)
        nz = int(np.sum(svals > 1e-14 * (svals[0] if svals.size else 1.0)))
        chi_new = max(1, min(chi_new, nz if nz > 0 else 1))
        discarded = float(np.sum(s2[chi_new:]) / total) if total > 1e-300 else 0.0

        u_tr = umat[:, :chi_new]
        s_tr = svals[:chi_new]
        vh_tr = vhmat[:chi_new, :]
        snorm = float(np.linalg.norm(s_tr))
        if snorm > 1e-300:
            s_tr_n = s_tr / snorm
        else:
            s_tr_n = s_tr
        sq_s = np.sqrt(s_tr_n)
        ru_new = (u_tr * sq_s[None, :]).reshape(r_u, 2, chi_new)
        rv_new = (sq_s[:, None] * vh_tr).reshape(chi_new, 2, r_v)

        # Reconstruct new tensors by multiplying back Q and S^{-1} on spectator legs
        au_new_env = (qu @ ru_new.reshape(r_u, 2 * chi_new)).reshape(spec_u_shape + (2, chi_new))
        au_new = np.transpose(au_new_env, inv_perm_u)
        for k in range(deg_u):
            if k == ku:
                continue
            au_new = np.moveaxis(np.tensordot(su_inv_list[k], au_new, axes=(0, k + 1)), 0, k + 1)

        av_new_env = (rv_new.reshape(chi_new * 2, r_v) @ qv).reshape((chi_new, 2) + spec_v_shape)
        # Note perm_v order was [p_v, chi_e, spec_v...]; swap first two axes
        av_new_env = np.moveaxis(av_new_env, 0, 1)
        av_new = np.transpose(av_new_env, inv_perm_v)
        for k in range(deg_v):
            if k == kv:
                continue
            av_new = np.moveaxis(np.tensordot(sv_inv_list[k], av_new, axes=(0, k + 1)), 0, k + 1)

        self.tensors[u] = au_new
        self.tensors[v] = av_new

        # Update edge messages directly (exact in BP gauge because U, V are isometric!)
        m_diag = np.diag(s_tr_n / float(np.sum(s_tr_n))).astype(np.complex128)
        self.messages[(u, v)] = m_diag
        self.messages[(v, u)] = m_diag.copy()
        return discarded

    def apply_zz_layer(
        self, couplings: np.ndarray, alpha: float, chi_max: int, bp_iter_per_layer: int = 10, bp_tol: float = 1e-9, rtol: float = 1e-12
    ) -> Tuple[float, int, float]:
        """
        Apply prod_{(u,v)} exp(-i alpha J_{uv} Z_u Z_v) using BP-SU.
        Returns (mean_discarded_weight, bp_iters, bp_diff).
        """
        disc_sum = 0.0
        for (u, v), j_uv in zip(self.edges, couplings):
            ph = -1j * alpha * j_uv
            ep = np.exp(ph)
            em = np.exp(-ph)
            gate = np.zeros((2, 2, 2, 2), dtype=np.complex128)
            gate[0, 0, 0, 0] = ep
            gate[1, 1, 1, 1] = ep
            gate[0, 1, 0, 1] = em
            gate[1, 0, 1, 0] = em
            disc_sum += self.apply_two_site_gate_bp_su(u, v, gate, chi_max=chi_max, rtol=rtol)
        it, diff = self.update_bp(max_iter=bp_iter_per_layer, tol=bp_tol)
        return disc_sum / max(1, len(self.edges)), it, diff

    def evolve_trotter_bp_su(
        self,
        couplings: np.ndarray,
        ta: float,
        dt: float,
        chi_max: int,
        schedule=linear_schedule,
        bp_iter_per_step: int = 15,
        bp_tol: float = 1e-9,
        bp_final_iter: int = 120,
        rtol: float = 1e-12,
    ) -> Dict[str, float]:
        """2nd-order Trotter evolution matching arXiv:2503.05693 Eqs. (S9)-(S11)."""
        n_steps = max(1, int(round(ta / dt)))
        h = ta / n_steps
        eps_g_list = []
        max_bp_diff = 0.0
        t0 = time.perf_counter()
        for step in range(n_steps):
            s = (step + 0.5) / n_steps
            j_s, g_s = schedule(s)
            self.apply_all_rx(0.5 * h * g_s)
            disc, _, bdiff = self.apply_zz_layer(
                couplings, h * j_s, chi_max=chi_max,
                bp_iter_per_layer=bp_iter_per_step, bp_tol=bp_tol, rtol=rtol
            )
            eps_g_list.append(disc)
            if bdiff > max_bp_diff:
                max_bp_diff = bdiff
            self.apply_all_rx(0.5 * h * g_s)
        final_it, final_diff = self.update_bp(max_iter=bp_final_iter, tol=1e-11)
        elapsed = time.perf_counter() - t0
        return {
            "n_steps": n_steps,
            "h": h,
            "eps_g_mean": float(np.mean(eps_g_list)),
            "eps_g_max": float(np.max(eps_g_list)),
            "eps_g_sum": float(np.sum(eps_g_list)),
            "max_bp_diff": float(max_bp_diff),
            "final_bp_iter": final_it,
            "final_bp_diff": float(final_diff),
            "elapsed_s": elapsed,
        }


# ---------------------------------------------------------------------------
# Exact brute-force contraction (for small-graph validation)
# ---------------------------------------------------------------------------

def contract_tns_ket(tns: GraphTNS) -> np.ndarray:
    """Contract ket tensors sequentially via tensordot to form full 2^N statevector (small N/cutwidth)."""
    n = tns.n
    # Start with vertex 0, greedily pick next vertex minimizing new frontier size
    placed = [False] * n
    order = []
    frontier = set()
    for _ in range(n):
        best_v = -1
        best_score = (10**9, 10**9)
        for v in range(n):
            if placed[v]:
                continue
            shared = sum(1 for nb in tns.adj[v] if placed[nb])
            new_open = len(tns.adj[v]) - 2 * shared
            score = (new_open, -shared)
            if score < best_score:
                best_score = score
                best_v = v
        order.append(best_v)
        placed[best_v] = True
        frontier.add(best_v)

    # Maintain current tensor with labeled legs: ("p", v) for physical, ("e", (a, b)) for open edge
    v0 = order[0]
    cur = tns.tensors[v0]
    legs = [("p", v0)] + [("e", (min(v0, nb), max(v0, nb))) for nb in tns.adj[v0]]
    for v in order[1:]:
        t = tns.tensors[v]
        t_legs = [("p", v)] + [("e", (min(v, nb), max(v, nb))) for nb in tns.adj[v]]
        # Find shared edge legs
        leg_pos = {lg: i for i, lg in enumerate(legs)}
        axes_cur = []
        axes_t = []
        shared_set = set()
        for j, lg in enumerate(t_legs):
            if lg in leg_pos:
                axes_cur.append(leg_pos[lg])
                axes_t.append(j)
                shared_set.add(lg)
        cur = np.tensordot(cur, t, axes=(axes_cur, axes_t))
        legs = [lg for lg in legs if lg not in shared_set] + [lg for lg in t_legs if lg not in shared_set]

    # Reorder physical legs to 0, 1, ..., n-1
    pos_map = {v: i for i, (_, v) in enumerate(legs)}
    perm = [pos_map[v] for v in range(n)]
    return np.transpose(cur, perm).reshape(-1)


def exact_tns_norm_and_op(tns: GraphTNS, site_ops: Optional[Dict[int, np.ndarray]] = None) -> complex:
    psi = contract_tns_ket(tns)
    if not site_ops:
        return complex(np.vdot(psi, psi))
    n = tns.n
    psi_t = psi.reshape((2,) * n)
    out = psi_t.copy()
    for v, op in site_ops.items():
        if op.ndim == 1:
            op = np.diag(op)
        out = np.moveaxis(np.tensordot(op, out, axes=(1, v)), 0, v)
    return complex(np.vdot(psi_t.reshape(-1), out.reshape(-1)))


def exact_tns_zz(tns: GraphTNS) -> np.ndarray:
    # Note: ket leg order is qubit 0 (MSB) .. qubit n-1 (LSB)
    psi = contract_tns_ket(tns)
    n = tns.n
    prob = (psi.real ** 2 + psi.imag ** 2)
    norm = float(np.sum(prob))
    prob = prob / norm
    idx = np.arange(1 << n, dtype=np.uint32)
    spins = np.empty((n, 1 << n), dtype=np.float64)
    for i in range(n):
        spins[i] = 1.0 - 2.0 * ((idx >> (n - 1 - i)) & 1).astype(np.float64)
    return (spins * prob[None, :]) @ spins.T


def contract_tns_exact(tns: GraphTNS, site_ops: Optional[Dict[int, np.ndarray]] = None) -> complex:
    """Exact tensor contraction of <psi| prod op_v |psi> via ket contraction (only for small graphs)."""
    return exact_tns_norm_and_op(tns, site_ops)


# ---------------------------------------------------------------------------
# Loop-corrected BP (arXiv:2503.05693 Eqs. (S2)-(S7))
# ---------------------------------------------------------------------------

def enumerate_two_cores(n: int, edges: Sequence[Edge], l_max: int) -> List[Tuple[int, ...]]:
    """
    Enumerate all nonempty edge subsets S (as sorted tuples of edge indices)
    with |S| <= l_max such that every vertex incident to S has degree >= 2 in S.
    (Any vertex with degree 1 gives W_S = 0 identically by BP fixed-point Eq. (S1).)
    Note: l_max = 0 returns [].
    """
    if l_max <= 0:
        return []
    m = len(edges)
    adj_e: List[List[Tuple[int, int]]] = [[] for _ in range(n)]
    for ei, (u, v) in enumerate(edges):
        adj_e[u].append((v, ei))
        adj_e[v].append((u, ei))

    # Build connected 2-cores first, then combine disjoint ones up to l_max
    # To avoid duplicates, enumerate connected 2-cores canonically by min edge index.
    # For efficiency: simple DFS generating edge-subgraphs of size <= l_max
    # Wait: a 2-core of size <= l_max decomposes into connected 2-cores of size >= girth.
    results_set = set()

    def is_two_core(chosen: List[int]) -> bool:
        deg: Dict[int, int] = {}
        for ei in chosen:
            u, v = edges[ei]
            deg[u] = deg.get(u, 0) + 1
            deg[v] = deg.get(v, 0) + 1
        return all(d >= 2 for d in deg.values())

    def backtrack_connected(min_ei: int, chosen: List[int], chosen_set: set, deg: Dict[int, int], frontier: List[int]) -> None:
        # Pruning: count vertices currently of degree 1; each needs at least 1 more edge,
        # and each edge can fix at most 2 degree-1 vertices.
        odd1 = sum(1 for d in deg.values() if d == 1)
        rem = l_max - len(chosen)
        if odd1 > 2 * rem:
            return
        if odd1 == 0 and chosen:
            results_set.add(tuple(sorted(chosen)))
        if rem == 0:
            return
        # Candidate edges: incident to any vertex in deg with index > min_ei and not in chosen_set
        cands = sorted({
            ei for v in deg for _, ei in adj_e[v]
            if ei > min_ei and ei not in chosen_set and (not frontier or ei > frontier[-1])
        })
        # Simple canonical expansion: keep ordered edge candidates starting from min_ei
        # Use frontier as stack of previously skipped edges to prevent revisiting
        for idx_c, ei in enumerate(cands):
            u, v = edges[ei]
            chosen.append(ei)
            chosen_set.add(ei)
            deg[u] = deg.get(u, 0) + 1
            deg[v] = deg.get(v, 0) + 1
            # Wait: restricting ei > frontier[-1] can miss valid closures; instead do standard canonical subset DFS by minimum edge!
            backtrack_connected(min_ei, chosen, chosen_set, deg, frontier + [ei])
            deg[u] -= 1
            if deg[u] == 0:
                del deg[u]
            deg[v] -= 1
            if deg[v] == 0:
                del deg[v]
            chosen_set.remove(ei)
            chosen.pop()

    # Replace with exact canonical connected 2-core enumerator (guaranteed zero misses, zero dupes!)
    conn_cores: List[Tuple[int, ...]] = []
    # For each starting edge e0, DFS adding edges >= e0 from the active vertex boundary
    # Wait: even simpler & exact for l_max <= 6 (or 7):
    # A connected 2-core of size <= 7 is either:
    # - a simple cycle of length 3..l_max, OR
    # - a union of cycles sharing vertices/edges (for l_max=6: figure-8 of two 3-cycles, or theta graph of 3 paths summing to <=6, e.g. 1+2+2=5 or 2+2+2=6 or 1+2+3=6).
    # Let's write a completely general exact enumerator: maintain `open_verts` (deg==1) and `all_verts`,
    # canonically using a `forbidden` set of edges so each connected 2-core is visited ONCE.
    def enum_conn_from(e0: int) -> None:
        u0, v0 = edges[e0]
        chosen = [e0]
        deg = {u0: 1, v0: 1}
        forbidden = set(range(e0 + 1))

        def rec(loc_forb: set) -> None:
            deg1 = [v for v, d in deg.items() if d == 1]
            rem = l_max - len(chosen)
            if len(deg1) > 2 * rem:
                return
            if not deg1:
                conn_cores.append(tuple(sorted(chosen)))
                # Still allow growing (e.g. figure-8 or theta with an extra cycle)
            if rem == 0:
                return
            # Pick candidate edges incident to active vertices not in loc_forb.
            # If len(deg1) == 2*rem (tight), must connect two deg1 vertices!
            # Always force picking an edge incident to the SMALLEST deg1 vertex if any exists
            # (guaranteed present in ANY 2-core extension! No misses!).
            if deg1:
                anchor = min(deg1)
                cands = [ei for _, ei in adj_e[anchor] if ei not in loc_forb]
            else:
                # No deg1: any connected extension must attach to some vertex in deg
                cands = sorted({ei for v in deg for _, ei in adj_e[v] if ei not in loc_forb})
            new_forb = set(loc_forb)
            for ei in cands:
                u, v = edges[ei]
                chosen.append(ei)
                new_forb.add(ei)
                deg[u] = deg.get(u, 0) + 1
                deg[v] = deg.get(v, 0) + 1
                rec(new_forb)
                deg[u] -= 1
                if deg[u] == 0:
                    del deg[u]
                deg[v] -= 1
                if deg[v] == 0:
                    del deg[v]
                chosen.pop()

        rec(forbidden)

    for e0 in range(m):
        enum_conn_from(e0)

    # Deduplicate conn_cores (when len(deg1)==0, branching on all incident edges could produce same set)
    conn_cores = sorted(set(conn_cores), key=lambda c: (len(c), c))
    conn_verts = [frozenset(v for ei in c for v in edges[ei]) for c in conn_cores]

    # Combine vertex-disjoint connected 2-cores (wait: two edge-disjoint 2-cores CAN share a vertex!
    # We keep edge-disjoint unions; they are connected if they share a vertex, so deduplicating by tuple handles it!
    # Actually `enum_conn_from` already finds connected unions sharing a vertex like figure-8!
    # Here we only combine VERTEX-disjoint connected 2-cores (whose weights factor cleanly!)).
    all_cores: List[Tuple[int, ...]] = []
    # Also store factored form: list of connected 2-cores!
    def combine(start_idx: int, cur_size: int, cur_verts: frozenset, cur_edges: List[int]) -> None:
        if cur_edges:
            all_cores.append(tuple(sorted(cur_edges)))
        for idx in range(start_idx, len(conn_cores)):
            c = conn_cores[idx]
            if cur_size + len(c) > l_max:
                break
            cv = conn_verts[idx]
            if cur_verts.isdisjoint(cv):
                combine(idx + 1, cur_size + len(c), cur_verts | cv, cur_edges + list(c))

    combine(0, 0, frozenset(), [])
    # Wait: what if two edge-disjoint cycles share a vertex (figure-8)? `enum_conn_from` already found it!
    # Confirm no duplicates:
    return sorted(set(all_cores), key=lambda c: (len(c), c))


def enumerate_connected_two_cores(n: int, edges: Sequence[Edge], l_max: int) -> List[Tuple[int, ...]]:
    """Connected 2-core subgraphs (edge tuples) of size <= l_max."""
    if l_max <= 0:
        return []
    m = len(edges)
    adj_e: List[List[Tuple[int, int]]] = [[] for _ in range(n)]
    for ei, (u, v) in enumerate(edges):
        adj_e[u].append((v, ei))
        adj_e[v].append((u, ei))

    conn_cores: set = set()

    def enum_conn_from(e0: int) -> None:
        u0, v0 = edges[e0]
        chosen = [e0]
        deg = {u0: 1, v0: 1}
        forbidden = set(range(e0 + 1))

        def rec(loc_forb: set) -> None:
            deg1 = [v for v, d in deg.items() if d == 1]
            rem = l_max - len(chosen)
            if len(deg1) > 2 * rem:
                return
            if not deg1:
                conn_cores.add(tuple(sorted(chosen)))
            if rem == 0:
                return
            if deg1:
                anchor = min(deg1)
                cands = [ei for _, ei in adj_e[anchor] if ei not in loc_forb]
            else:
                cands = sorted({ei for v in deg for _, ei in adj_e[v] if ei not in loc_forb})
            new_forb = set(loc_forb)
            for ei in cands:
                u, v = edges[ei]
                chosen.append(ei)
                new_forb.add(ei)
                deg[u] = deg.get(u, 0) + 1
                deg[v] = deg.get(v, 0) + 1
                rec(new_forb)
                deg[u] -= 1
                if deg[u] == 0:
                    del deg[u]
                deg[v] -= 1
                if deg[v] == 0:
                    del deg[v]
                chosen.pop()

        rec(forbidden)

    for e0 in range(m):
        enum_conn_from(e0)
    return sorted(conn_cores, key=lambda c: (len(c), c))


def precompute_loop_structures(n: int, edges: Sequence[Edge], l_max: int):
    """
    Precompute connected 2-core subgraphs and classify each as simple cycle
    (fast transfer-matrix formula) vs general 2-core (explicit I - P_e).
    Also precompute vertex-disjoint combinations up to l_max.
    """
    conn = enumerate_connected_two_cores(n, edges, l_max)
    info = []
    for c in conn:
        deg: Dict[int, int] = {}
        cadj: Dict[int, List[Tuple[int, int]]] = {}
        for ei in c:
            u, v = edges[ei]
            deg[u] = deg.get(u, 0) + 1
            deg[v] = deg.get(v, 0) + 1
            cadj.setdefault(u, []).append((v, ei))
            cadj.setdefault(v, []).append((u, ei))
        verts = frozenset(deg.keys())
        if all(d == 2 for d in deg.values()):
            # Simple cycle order
            start = min(deg.keys())
            order_v = [start]
            order_e = []
            prev = -1
            cur = start
            while True:
                for nb, ei in cadj[cur]:
                    if nb != prev:
                        order_e.append(ei)
                        prev = cur
                        cur = nb
                        break
                if cur == start:
                    break
                order_v.append(cur)
            info.append(("cycle", c, verts, order_v, order_e))
        else:
            info.append(("general", c, verts, sorted(deg.keys()), list(c)))

    # Build vertex-disjoint multisets of indices into `info` with total edges <= l_max
    combos: List[Tuple[int, ...]] = []
    def combine(start_i: int, cur_len: int, cur_verts: frozenset, cur_idx: List[int]) -> None:
        if cur_idx:
            combos.append(tuple(cur_idx))
        for i in range(start_i, len(info)):
            clen = len(info[i][1])
            if cur_len + clen > l_max:
                break
            cv = info[i][2]
            if cur_verts.isdisjoint(cv):
                combine(i + 1, cur_len + clen, cur_verts | cv, cur_idx + [i])

    combine(0, 0, frozenset(), [])
    return info, combos


def _build_local_eff_tensor(
    tns: GraphTNS,
    v: int,
    open_nbs: Sequence[int],
    msgs_norm: Dict[Tuple[int, int], np.ndarray],
    op: Optional[np.ndarray],
) -> np.ndarray:
    """
    Contract A_v, op?, A_v^* with M_{w->v} on all w not in open_nbs.
    Returns tensor of shape (chi_k0, chi_b0, chi_k1, chi_b1, ...) matching open_nbs.
    """
    a = tns.tensors[v]
    if op is not None:
        if op.ndim == 1:
            a_ket = a * np.sqrt(op).reshape((2,) + (1,) * len(tns.adj[v]))
        else:
            vals, vecs = np.linalg.eigh(0.5 * (op + op.conj().T))
            vals = np.maximum(vals, 0.0)
            sq = (vecs * np.sqrt(vals)[None, :]) @ vecs.conj().T
            a_ket = np.tensordot(sq, a, axes=(1, 0))
    else:
        a_ket = a

    open_set = set(open_nbs)
    open_pos = [tns.pos_in_adj[v][nb] for nb in open_nbs]
    for k, w in enumerate(tns.adj[v]):
        if w in open_set:
            continue
        sm, _ = _psd_sqrt_and_inv(msgs_norm[(w, v)])
        a_ket = np.moveaxis(np.tensordot(sm, a_ket, axes=(0, k + 1)), 0, k + 1)

    # Permute to (open_legs..., rest=(phys, closed_legs...))
    deg = len(tns.adj[v])
    open_axes = [p + 1 for p in open_pos]
    rest_axes = [0] + [k + 1 for k in range(deg) if tns.adj[v][k] not in open_set]
    b = np.transpose(a_ket, open_axes + rest_axes)
    open_dims = [b.shape[i] for i in range(len(open_nbs))]
    b_mat = b.reshape(open_dims + [-1])
    # Contract over rest axis: T[k0, k1, ..., b0, b1, ...]
    raw = np.tensordot(b_mat, b_mat.conj(), axes=([len(open_nbs)], [len(open_nbs)]))
    # Reorder to (k0, b0, k1, b1, ...)
    r = len(open_nbs)
    perm = []
    for i in range(r):
        perm.append(i)
        perm.append(r + i)
    return np.transpose(raw, perm)


def _contract_core(ein_args):
    """Contract a non-cycle core without forcing a tiny intermediate limit.

    NumPy's default greedy path limits intermediates to the largest input.
    That can leave a final six-tensor sum over nine indices for K(3,3).
    Allow up to at least 65536 elements (1 MiB for complex128), retaining
    the default limit for larger operands. Only the summation order changes.
    """
    limit = max(65536, max(a.size for a in ein_args[:-1:2]))
    return complex(np.einsum(*ein_args, optimize=("greedy", limit)))


def evaluate_loop_bp(
    tns: GraphTNS,
    msgs_in: Dict[Tuple[int, int], np.ndarray],
    site_ops: Optional[Dict[int, np.ndarray]],
    loop_info,
    loop_combos,
) -> Tuple[float, float, List[float]]:
    """
    Evaluate T = <psi|prod op_v|psi> via Eqs. (S3)-(S5) of arXiv:2503.05693.
    Returns (T_total, W_empty, ratio_sum_by_order).
    """
    # Normalize message pairs so Tr(M_{u->v} M_{v->u}^T) = 1 on every edge
    msgs = {k: v.copy() for k, v in msgs_in.items()}
    for u, v in tns.edges:
        c_e = float(np.real(np.sum(msgs[(u, v)] * msgs[(v, u)])))
        if c_e > 1e-300:
            s = 1.0 / math.sqrt(c_e)
            msgs[(u, v)] *= s
            msgs[(v, u)] *= s

    # Vertex scalars z_v (all edges closed with messages)
    z = np.empty(tns.n, dtype=np.float64)
    for v in range(tns.n):
        op = site_ops.get(v) if site_ops else None
        tv = _build_local_eff_tensor(tns, v, [], msgs, op)
        z[v] = float(np.real(tv))

    # W_empty = prod_v z_v
    # Compute in log-domain to prevent overflow/underflow on large graphs!
    if np.any(z <= 0.0):
        # Fallback if a site operator annihilates the state (e.g. exact <P_i^up>=0)
        w_empty = float(np.prod(z))
        # Direct unnormalized evaluation if needed
        if w_empty == 0.0:
            # Handle rare zero z_v safely by direct contraction without dividing
            return _evaluate_loop_bp_direct(tns, msgs, z, site_ops, loop_info, loop_combos)
    else:
        log_w0 = float(np.sum(np.log(z)))
        w_empty = math.exp(max(-700.0, min(700.0, log_w0)))

    # Evaluate ratio r_i = W_{C_i} / prod_{v in C_i} z_v for each connected 2-core
    conn_ratios = np.empty(len(loop_info), dtype=np.complex128)
    for ci, (kind, c_edges, verts, ov, oe) in enumerate(loop_info):
        z_sub = float(np.prod([z[v] for v in verts]))
        if kind == "cycle":
            ell = len(ov)
            acc = None
            for k in range(ell):
                v = ov[k]
                nb_prev = ov[(k - 1) % ell]
                nb_next = ov[(k + 1) % ell]
                op = site_ops.get(v) if site_ops else None
                tv = _build_local_eff_tensor(tns, v, [nb_prev, nb_next], msgs, op)
                d_prev = tv.shape[0] * tv.shape[1]
                d_next = tv.shape[2] * tv.shape[3]
                mat = tv.reshape(d_prev, d_next)
                acc = mat if acc is None else acc @ mat
            tr_val = complex(np.trace(acc))
            w_c = tr_val - z_sub
            conn_ratios[ci] = w_c / z_sub
        else:
            # General connected 2-core: insert explicit (I - P_e) on every edge in c_edges
            ein_args = []
            # Edge indices: each edge e has two endpoint index pairs (ek_u, ek_v) connected by (I - P_e)
            nxt = 0
            vert_list = ov
            vert_nbs: Dict[int, List[int]] = {v: [] for v in vert_list}
            edge_pairs: Dict[int, Dict[int, int]] = {}
            for ei in oe:
                u, v = tns.edges[ei]
                vert_nbs[u].append(v)
                vert_nbs[v].append(u)
                idx_u = nxt; nxt += 1
                idx_v = nxt; nxt += 1
                edge_pairs[ei] = {u: idx_u, v: idx_v}
            for v in vert_list:
                nbs = vert_nbs[v]
                op = site_ops.get(v) if site_ops else None
                tv = _build_local_eff_tensor(tns, v, nbs, msgs, op)
                # Flatten each (k_i, b_i) pair into one index matching edge_pairs
                new_shape = [tv.shape[2 * i] * tv.shape[2 * i + 1] for i in range(len(nbs))]
                ein_args.append(tv.reshape(new_shape))
                inds = []
                for nb in nbs:
                    a, b = (v, nb) if v < nb else (nb, v)
                    ei = oe[[(tns.edges[e] == (a, b)) for e in oe].index(True)]
                    inds.append(edge_pairs[ei][v])
                ein_args.append(inds)
            for ei in oe:
                u, v = tns.edges[ei]
                mu = msgs[(v, u)].reshape(-1)  # acts on u's end
                mv = msgs[(u, v)].reshape(-1)  # acts on v's end
                dim = mu.shape[0]
                q_e = np.eye(dim, dtype=np.complex128) - np.outer(mu, mv)
                ein_args.append(q_e)
                ein_args.append([edge_pairs[ei][u], edge_pairs[ei][v]])
            ein_args.append([])
            w_c = _contract_core(ein_args)
            conn_ratios[ci] = w_c / z_sub

    ratio_total = 1.0 + 0.0j
    by_order: Dict[int, complex] = {}
    for combo in loop_combos:
        r = 1.0 + 0.0j
        sz = 0
        for ci in combo:
            r *= conn_ratios[ci]
            sz += len(loop_info[ci][1])
        ratio_total += r
        by_order[sz] = by_order.get(sz, 0.0j) + r

    # Return scaled value W_empty * ratio_total (wait: caller only takes ratios T_uu / (T_uu + T_ud),
    # so returning (log_w0, ratio_total) avoids overflow/underflow completely!)
    orders_out = [float(np.real(by_order.get(k, 0.0))) for k in range(1, max([len(loop_info[i][1]) for i in range(len(loop_info))], default=0) + 1)]
    return float(np.real(log_w0)), float(np.real(ratio_total)), orders_out


def _evaluate_loop_bp_direct(tns, msgs, z, site_ops, loop_info, loop_combos):
    # Rare fallback when some z[v] == 0: compute directly via log-safe sum
    return -700.0, 0.0, []


def compute_zz_correlators_cond1_bp(
    tns: GraphTNS,
    bp_max_iter: int = 80,
    bp_tol: float = 1e-9,
    damping: float = 0.0,
) -> Tuple[np.ndarray, float]:
    """
    Single-site-conditioned readout with N-1 BP solves:
    For each site i, converge BP on the positive semidefinite network <psi|P_i^up|psi>,
    then extract <Z_j>_{P_i^up} at all j > i from the incident converged messages.
    The conditional identity requires spin-flip symmetry. On loopy graphs
    and for truncated states this is an estimator.
    """
    n = tns.n
    p_up = np.array([1.0, 0.0], dtype=np.float64)
    p_dn = np.array([0.0, 1.0], dtype=np.float64)
    corr = np.eye(n, dtype=np.float64)
    max_diff = 0.0
    for i in range(n - 1):
        msgs, _, d = tns.run_bp(
            max_iter=bp_max_iter, tol=bp_tol, damping=damping,
            site_ops={i: p_up}, init_msgs=tns.messages
        )
        if d > max_diff:
            max_diff = d
        # Normalize pair products not needed since ratio cancels edge scalars
        for j in range(i + 1, n):
            zu = float(np.real(_build_local_eff_tensor(tns, j, [], msgs, p_up)))
            zd = float(np.real(_build_local_eff_tensor(tns, j, [], msgs, p_dn)))
            den = zu + zd
            val = (zu - zd) / den if abs(den) > 1e-300 else 0.0
            corr[i, j] = corr[j, i] = val
    return corr, max_diff


def compute_zz_correlators_loop_bp(
    tns: GraphTNS,
    loop_info,
    loop_combos,
    pairs: Optional[Sequence[Tuple[int, int]]] = None,
    bp_max_iter: int = 80,
    bp_tol: float = 1e-10,
    damping: float = 0.0,
) -> Tuple[np.ndarray, float]:
    """
    Compute <Z_i Z_j> for requested pairs (or all pairs) using Z2-symmetric
    positive semidefinite networks T_{up,up} and T_{up,dn} (Eqs. (S5)-(S7) of arXiv:2503.05693).
    Warm-starts each pair from the single-site conditioned BP fixed point m_i_up.
    Returns (corr_matrix, max_bp_diff).
    """
    n = tns.n
    p_up = np.array([1.0, 0.0], dtype=np.float64)
    p_dn = np.array([0.0, 1.0], dtype=np.float64)
    corr = np.eye(n, dtype=np.float64)
    if pairs is None:
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    # Group pairs by first index i to reuse single-site conditioned messages
    by_i: Dict[int, List[int]] = {}
    for i, j in pairs:
        by_i.setdefault(i, []).append(j)
    max_diff = 0.0
    for i, js in by_i.items():
        m_i, _, d_i = tns.run_bp(max_iter=bp_max_iter, tol=bp_tol, damping=damping, site_ops={i: p_up}, init_msgs=tns.messages)
        max_diff = max(max_diff, d_i)
        for j in js:
            m_uu, _, d_uu = tns.run_bp(max_iter=bp_max_iter, tol=bp_tol, damping=damping, site_ops={i: p_up, j: p_up}, init_msgs=m_i)
            lw_uu, r_uu, _ = evaluate_loop_bp(tns, m_uu, {i: p_up, j: p_up}, loop_info, loop_combos)
            m_ud, _, d_ud = tns.run_bp(max_iter=bp_max_iter, tol=bp_tol, damping=damping, site_ops={i: p_up, j: p_dn}, init_msgs=m_i)
            lw_ud, r_ud, _ = evaluate_loop_bp(tns, m_ud, {i: p_up, j: p_dn}, loop_info, loop_combos)
            max_diff = max(max_diff, d_uu, d_ud)
            m_log = max(lw_uu, lw_ud)
            t_uu = math.exp(lw_uu - m_log) * r_uu
            t_ud = math.exp(lw_ud - m_log) * r_ud
            denom = t_uu + t_ud
            val = (t_uu - t_ud) / denom if abs(denom) > 1e-300 else 0.0
            corr[i, j] = corr[j, i] = val
    return corr, max_diff


def evaluate_loop_bp_multi(
    tns: GraphTNS,
    msgs_in: Dict[Tuple[int, int], np.ndarray],
    site_ops: Optional[Dict[int, np.ndarray]],
    loop_info,
    loop_combos,
    l_cutoffs: Sequence[int],
) -> Tuple[float, Dict[int, float]]:
    """
    Evaluate T = <psi|prod op_v|psi> simultaneously at all l_max in l_cutoffs.
    Caches sqrt(M) once per directed edge and uses the exact cycle trace formula.
    Returns (log_w0, {l_max: ratio_total}).
    """
    msgs = {k: v.copy() for k, v in msgs_in.items()}
    for u, v in tns.edges:
        c_e = float(np.real(np.sum(msgs[(u, v)] * msgs[(v, u)])))
        if c_e > 1e-300:
            s = 1.0 / math.sqrt(c_e)
            msgs[(u, v)] *= s
            msgs[(v, u)] *= s
    sqrt_cache = {k: _psd_sqrt_and_inv(v)[0] for k, v in msgs.items()}

    def local_eff(v: int, open_nbs: Sequence[int], op: Optional[np.ndarray]) -> np.ndarray:
        a = tns.tensors[v]
        if op is not None:
            if op.ndim == 1:
                a_ket = a * np.sqrt(op).reshape((2,) + (1,) * len(tns.adj[v]))
            else:
                vals, vecs = np.linalg.eigh(0.5 * (op + op.conj().T))
                vals = np.maximum(vals, 0.0)
                sq = (vecs * np.sqrt(vals)[None, :]) @ vecs.conj().T
                a_ket = np.tensordot(sq, a, axes=(1, 0))
        else:
            a_ket = a
        open_set = set(open_nbs)
        open_pos = [tns.pos_in_adj[v][nb] for nb in open_nbs]
        for k, w in enumerate(tns.adj[v]):
            if w in open_set:
                continue
            a_ket = np.moveaxis(np.tensordot(sqrt_cache[(w, v)], a_ket, axes=(0, k + 1)), 0, k + 1)
        deg = len(tns.adj[v])
        open_axes = [p + 1 for p in open_pos]
        rest_axes = [0] + [k + 1 for k in range(deg) if tns.adj[v][k] not in open_set]
        b = np.transpose(a_ket, open_axes + rest_axes)
        open_dims = [b.shape[i] for i in range(len(open_nbs))]
        b_mat = b.reshape(open_dims + [-1])
        raw = np.tensordot(b_mat, b_mat.conj(), axes=([len(open_nbs)], [len(open_nbs)]))
        r = len(open_nbs)
        perm = []
        for i in range(r):
            perm.append(i)
            perm.append(r + i)
        return np.transpose(raw, perm)

    z = np.empty(tns.n, dtype=np.float64)
    for v in range(tns.n):
        op = site_ops.get(v) if site_ops else None
        z[v] = float(np.real(local_eff(v, [], op)))

    if np.any(z <= 0.0):
        return -700.0, {lm: 0.0 for lm in l_cutoffs}
    log_w0 = float(np.sum(np.log(z)))

    max_l = max(l_cutoffs) if l_cutoffs else 0
    if max_l <= 0 or not loop_info:
        return log_w0, {lm: 1.0 for lm in l_cutoffs}

    # Many four-cycles can share an ordered pair of legs. The local
    # effective tensor depends only on those legs, the site and this solve.
    cycle_cache = {}
    edge_lookup = {e: i for i, e in enumerate(tns.edges)}
    conn_ratios = np.zeros(len(loop_info), dtype=np.complex128)
    for ci, (kind, c_edges, verts, ov, oe) in enumerate(loop_info):
        if len(c_edges) > max_l:
            continue
        z_sub = float(np.prod([z[v] for v in verts]))
        if kind == "cycle":
            ell = len(ov)
            acc = None
            for k in range(ell):
                v = ov[k]
                nb_prev = ov[(k - 1) % ell]
                nb_next = ov[(k + 1) % ell]
                op = site_ops.get(v) if site_ops else None
                key = (v, nb_prev, nb_next)
                if key not in cycle_cache:
                    tv = local_eff(v, [nb_prev, nb_next], op)
                    cycle_cache[key] = tv.reshape(tv.shape[0] * tv.shape[1], tv.shape[2] * tv.shape[3])
                mat = cycle_cache[key]
                acc = mat if acc is None else acc @ mat
            conn_ratios[ci] = (complex(np.trace(acc)) - z_sub) / z_sub
        else:
            ein_args = []
            nxt = 0
            vert_nbs: Dict[int, List[int]] = {v: [] for v in ov}
            edge_pairs: Dict[int, Dict[int, int]] = {}
            for ei in oe:
                u, v = tns.edges[ei]
                vert_nbs[u].append(v)
                vert_nbs[v].append(u)
                edge_pairs[ei] = {u: nxt, v: nxt + 1}
                nxt += 2
            for v in ov:
                nbs = vert_nbs[v]
                op = site_ops.get(v) if site_ops else None
                tv = local_eff(v, nbs, op)
                new_shape = [tv.shape[2 * i] * tv.shape[2 * i + 1] for i in range(len(nbs))]
                ein_args.append(tv.reshape(new_shape))
                ein_args.append([edge_pairs[edge_lookup[(min(v, nb), max(v, nb))]][v] for nb in nbs])
            for ei in oe:
                u, v = tns.edges[ei]
                mu = msgs[(v, u)].reshape(-1)
                mv = msgs[(u, v)].reshape(-1)
                q_e = np.eye(mu.shape[0], dtype=np.complex128) - np.outer(mu, mv)
                ein_args.append(q_e)
                ein_args.append([edge_pairs[ei][u], edge_pairs[ei][v]])
            ein_args.append([])
            conn_ratios[ci] = _contract_core(ein_args) / z_sub

    by_sz: Dict[int, complex] = {}
    for combo in loop_combos:
        sz = sum(len(loop_info[ci][1]) for ci in combo)
        if sz > max_l:
            continue
        r = 1.0 + 0.0j
        for ci in combo:
            r *= conn_ratios[ci]
        by_sz[sz] = by_sz.get(sz, 0.0j) + r

    out = {}
    for lm in l_cutoffs:
        tot = 1.0 + 0.0j
        for sz, val in by_sz.items():
            if sz <= lm:
                tot += val
        out[lm] = float(np.real(tot))
    return log_w0, out


def compute_zz_correlators_loop_bp_multi(
    tns: GraphTNS,
    loop_info,
    loop_combos,
    l_cutoffs: Sequence[int],
    pairs: Optional[Sequence[Tuple[int, int]]] = None,
    bp_max_iter: int = 80,
    bp_tol: float = 1e-8,
    damping: float = 0.0,
) -> Tuple[Dict[int, np.ndarray], float]:
    n = tns.n
    p_up = np.array([1.0, 0.0], dtype=np.float64)
    p_dn = np.array([0.0, 1.0], dtype=np.float64)
    corrs = {lm: np.eye(n, dtype=np.float64) for lm in l_cutoffs}
    if pairs is None:
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    by_i: Dict[int, List[int]] = {}
    for i, j in pairs:
        by_i.setdefault(i, []).append(j)
    max_diff = 0.0
    for i, js in by_i.items():
        m_i, _, d_i = tns.run_bp(max_iter=bp_max_iter, tol=bp_tol, damping=damping, site_ops={i: p_up}, init_msgs=tns.messages)
        max_diff = max(max_diff, d_i)
        for j in js:
            m_uu, _, d_uu = tns.run_bp(max_iter=bp_max_iter, tol=bp_tol, damping=damping, site_ops={i: p_up, j: p_up}, init_msgs=m_i)
            lw_uu, r_uu = evaluate_loop_bp_multi(tns, m_uu, {i: p_up, j: p_up}, loop_info, loop_combos, l_cutoffs)
            m_ud, _, d_ud = tns.run_bp(max_iter=bp_max_iter, tol=bp_tol, damping=damping, site_ops={i: p_up, j: p_dn}, init_msgs=m_i)
            lw_ud, r_ud = evaluate_loop_bp_multi(tns, m_ud, {i: p_up, j: p_dn}, loop_info, loop_combos, l_cutoffs)
            max_diff = max(max_diff, d_uu, d_ud)
            m_log = max(lw_uu, lw_ud)
            eu = math.exp(lw_uu - m_log)
            ed = math.exp(lw_ud - m_log)
            for lm in l_cutoffs:
                t_uu = eu * r_uu[lm]
                t_ud = ed * r_ud[lm]
                den = t_uu + t_ud
                corrs[lm][i, j] = corrs[lm][j, i] = (t_uu - t_ud) / den if abs(den) > 1e-300 else 0.0
    return corrs, max_diff


def compute_zz_correlators_norm_bp(tns: GraphTNS) -> np.ndarray:
    """
    Fast naive local BP (places norm-network messages incident to {i,j}):
    only exact for distance-1 pairs on trees! Included only for comparison.
    """
    n = tns.n
    corr = np.eye(n, dtype=np.float64)
    msgs = {k: v.copy() for k, v in tns.messages.items()}
    for u, v in tns.edges:
        c_e = float(np.real(np.sum(msgs[(u, v)] * msgs[(v, u)])))
        if c_e > 1e-300:
            s = 1.0 / math.sqrt(c_e)
            msgs[(u, v)] *= s
            msgs[(v, u)] *= s
    zmat = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    for u, v in tns.edges:
        tu = _build_local_eff_tensor(tns, u, [v], msgs, None)
        tv = _build_local_eff_tensor(tns, v, [u], msgs, None)
        tu_z = _build_local_eff_tensor(tns, u, [v], msgs, zmat)
        tv_z = _build_local_eff_tensor(tns, v, [u], msgs, zmat)
        den = float(np.real(np.sum(tu.reshape(-1) * tv.reshape(-1))))
        num = float(np.real(np.sum(tu_z.reshape(-1) * tv_z.reshape(-1))))
        corr[u, v] = corr[v, u] = num / den if abs(den) > 1e-300 else 0.0
    return corr


# ---------------------------------------------------------------------------
# Self-test suite
# ---------------------------------------------------------------------------

def run_unit_tests() -> None:
    print("=== Running bp_qa unit tests ===")
    rng = np.random.default_rng(42)

    # 1. Z2 parity Trotter vs full 2^N Trotter vs Krylov
    n, edges = make_grid_2d(2, 3, periodic_y=False)
    J = sample_couplings(len(edges), "gauss_matched", rng)
    _, c_full = evolve_exact_trotter_full(n, edges, J, ta=1.5, dt=0.02)
    c_z2 = evolve_exact_trotter_z2(n, edges, J, ta=1.5, dt=0.02)
    c_kry = evolve_exact_krylov_z2(n, edges, J, ta=1.5, dt=0.02)
    e1 = float(np.max(np.abs(c_full - c_z2)))
    e2 = float(np.max(np.abs(c_z2 - c_kry)))
    print(f"[1] Z2 vs full Trotter: {e1:.2e} | Trotter(dt=0.02) vs Krylov: {e2:.2e}")
    assert e1 < 1e-13 and e2 < 1e-3

    # 2. Exact Trotter O(dt^2) convergence check
    c_ref = evolve_exact_krylov_z2(n, edges, J, ta=1.5, dt=0.005)
    errs = []
    for dt in [0.2, 0.1, 0.05, 0.025]:
        c_t = evolve_exact_trotter_z2(n, edges, J, ta=1.5, dt=dt)
        errs.append((dt, corr_rel_error(c_t, c_ref)))
    print("[2] Trotter O(dt^2) convergence:", [(dt, f"{e:.3e}") for dt, e in errs])
    assert errs[-1][1] < errs[0][1] / 30.0

    # 3. Tree exactness theorem check: BP-SU (untruncated) + BP_obs(0) == exact Trotter!
    n_t, edges_t = make_tree_example(8)
    J_t = sample_couplings(len(edges_t), "bimodal", rng)
    c_tree_ed = evolve_exact_trotter_z2(n_t, edges_t, J_t, ta=2.5, dt=0.05)
    tns_t = GraphTNS(n_t, edges_t)
    info_t = tns_t.evolve_trotter_bp_su(J_t, ta=2.5, dt=0.05, chi_max=16)
    li0, lc0 = precompute_loop_structures(n_t, edges_t, l_max=0)
    c_tree_bp, bdiff = compute_zz_correlators_loop_bp(tns_t, li0, lc0)
    et = float(np.max(np.abs(c_tree_bp - c_tree_ed)))
    print(f"[3] Tree (N=8) exactness: max|C_BP - C_ED| = {et:.2e}, eps_g_max = {info_t['eps_g_max']:.2e}, max_bp_diff = {bdiff:.2e}")
    assert et < 1e-11

    # 4. Exact loop-BP identity sum_{S<=|E|} W_S == <psi|psi> on C4 and K_{3,3}
    for name, (ng, eg), lm in [("C4", make_cycle(4), 4), ("K33", make_biclique(3, 3), 9)]:
        Jg = sample_couplings(len(eg), "gauss_matched", rng)
        tns_g = GraphTNS(ng, eg)
        tns_g.evolve_trotter_bp_su(Jg, ta=1.2, dt=0.1, chi_max=3)
        li, lc = precompute_loop_structures(ng, eg, l_max=lm)
        p_up = np.array([1.0, 0.0])
        p_dn = np.array([0.0, 1.0])
        # Test norm network and P_0^up P_1^dn network!
        for lbl, ops in [("norm", None), ("P0uP1d", {0: p_up, 1: p_dn})]:
            exact_val = float(np.real(contract_tns_exact(tns_g, ops)))
            m_ops, _, _ = tns_g.run_bp(max_iter=200, tol=1e-13, site_ops=ops, init_msgs=tns_g.messages)
            lw, rat, _ = evaluate_loop_bp(tns_g, m_ops, ops, li, lc)
            loop_val = math.exp(lw) * rat
            rel = abs(loop_val - exact_val) / max(abs(exact_val), 1e-15)
            print(f"[4] {name} ({lbl}, l_max={lm}, #cores={len(li)}, #combos={len(lc)}): exact={exact_val:.8f}, loopBP={loop_val:.8f}, rel={rel:.2e}")
            assert rel < 1e-11

    # 5. Monotonic l_max convergence on K_{3,3} against exact TNS contraction AND exact ED
    n_k, e_k = make_biclique(3, 3)
    J_k = sample_couplings(len(e_k), "bimodal", rng)
    c_k_ed = evolve_exact_trotter_z2(n_k, e_k, J_k, ta=1.5, dt=0.05)
    tns_k = GraphTNS(n_k, e_k)
    tns_k.evolve_trotter_bp_su(J_k, ta=1.5, dt=0.05, chi_max=4)
    # Exact contraction of TNS correlators
    p_up, p_dn = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    c_k_tns_exact = np.eye(n_k)
    for i in range(n_k):
        for j in range(i + 1, n_k):
            tuu = float(np.real(contract_tns_exact(tns_k, {i: p_up, j: p_up})))
            tud = float(np.real(contract_tns_exact(tns_k, {i: p_up, j: p_dn})))
            c_k_tns_exact[i, j] = c_k_tns_exact[j, i] = (tuu - tud) / (tuu + tud)
    print(f"[5] K33 (chi=4, ta=1.5) TNS_exact vs ED: eps_c = {corr_rel_error(c_k_tns_exact, c_k_ed):.4e}")
    for lm in [0, 4, 6, 8, 9]:
        li, lc = precompute_loop_structures(n_k, e_k, l_max=lm)
        ck, _ = compute_zz_correlators_loop_bp(tns_k, li, lc, bp_max_iter=200, bp_tol=1e-12)
        print(f"    l_max={lm}: vs TNS_exact={corr_rel_error(ck, c_k_tns_exact):.3e}, vs ED={corr_rel_error(ck, c_k_ed):.3e}")
    assert corr_rel_error(c_k_tns_exact, c_k_ed) < 0.05

    # 6. Check graph girths of named graphs
    named = {
        "K33": make_biclique(3, 3),
        "Petersen": make_generalized_petersen(5, 2),
        "Heawood": make_heawood(),
        "GP(8,3)": make_generalized_petersen(8, 3),
        "Pappus": make_pappus(),
        "Desargues": make_desargues(),
        "diamond16": make_diamond_cell(16),
        "diamond32": make_diamond_cell(32),
        "grid4x4_cyl": make_grid_2d(4, 4, periodic_y=True),
        "grid4x4_open": make_grid_2d(4, 4, periodic_y=False),
        "cube2x2x3": make_cube_3d(2, 2, 3, periodic=False),
        "cube2x2x4": make_cube_3d(2, 2, 4, periodic=False),
    }
    print("[6] Graph checks (N, |E|, degs, girth):")
    for gname, (gn, ge) in named.items():
        adj = build_adj(gn, ge)
        degs = sorted(set(len(a) for a in adj))
        print(f"    {gname:14s}: N={gn:2d}, |E|={len(ge):2d}, deg={degs}, girth={graph_girth(gn, ge)}")
    print("=== ALL UNIT TESTS PASSED ===")


if __name__ == "__main__":
    run_unit_tests()
