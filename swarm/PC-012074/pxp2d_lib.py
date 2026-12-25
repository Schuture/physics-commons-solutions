"""
pxp2d_lib.py — Exact symmetry-resolved 2D square-lattice PXP (+ vdW tail) library
for PC-012074 ("Scar revivals across the checkerboard quantum phase transition
of two-dimensional square-lattice Rydberg arrays").

Conventions (matching PC-012074 problem statement, Omega = 1):
    H(delta) = sum_i [ (1/2) Q_i sigma^x_i Q_i - delta n_i ]
               + V2 * sum_{<<i,j>>} n_i n_j + V3 * sum_{<<<i,j>>>} n_i n_j

Bipartite isotropic tilted square tori with spanning vectors L1=(a,b), L2=(-b,a),
a+b even, N = a^2 + b^2:
    N=16: (4,0), L=4.00, C4v x T_16 (|G|=128)
    N=18: (3,3), L=4.24, C4v x T_18 (|G|=144)
    N=20: (4,2), L=4.47, C4  x T_20 (|G|=80)
    N=26: (5,1), L=5.10, C4  x T_26 (|G|=104)
    N=32: (4,4), L=5.66, C4v x T_32 (|G|=256)
    N=36: (6,0), L=6.00, C4v x T_36 (|G|=288)

Symmetry sectors implemented:
    - (k=(0,0), A1): trivial representation (chi(g) = +1 for all g in G).
    - (k=(pi,pi), A1): checkerboard momentum representation (chi(g) = (-1)^{tx+ty}).
Note: The staggered magnetization operator M_stag = (1/N) sum_i (-1)^{x_i+y_i} n_i
is strictly invariant under the point group (which preserves sublattices on all
our bipartite tori) and flips sign under odd translations, hence it maps
(0, A1) <-> (pi,pi, A1) with exact diagonal matrix elements
    <rep0 | M_stag | repP> = delta_{rep0, repP} * ms(repP).
"""

import os
import time
import numpy as np
import numba as nb
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh, expm_multiply
from scipy.linalg import eigh

# Supported bipartite isotropic square tori
CLUSTERS = {
    16: (4, 0),
    18: (3, 3),
    20: (4, 2),
    26: (5, 1),
    32: (4, 4),
    36: (6, 0),
}

# Physical R_b / a = 1.2 van der Waals tail strengths (in units of Omega = 1)
RB_A = 1.2
V2_RB12 = (RB_A / np.sqrt(2.0)) ** 6   # 0.373248 exactly
V3_RB12 = (RB_A / 2.0) ** 6            # 0.046656 exactly


def make_square_torus(a, b):
    """Build bipartite tilted square torus spanned by L1=(a,b), L2=(-b,a)."""
    N = a * a + b * b
    assert (a + b) % 2 == 0, "Cluster must be bipartite (a+b even)"

    def reduce_pt(x, y):
        u = (a * x + b * y) // N
        v = (-b * x + a * y) // N
        return (x - u * a + v * b, y - u * b - v * a)

    pts = []
    pt_to_id = {}
    R = abs(a) + abs(b) + 1
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            rp = reduce_pt(x, y)
            if rp not in pt_to_id:
                pt_to_id[rp] = len(pts)
                pts.append(rp)
    assert len(pts) == N, f"Expected {N} points, got {len(pts)}"

    sublat = np.array([(x + y) & 1 for x, y in pts], dtype=np.int8)
    nn_masks = np.zeros(N, dtype=np.int64)
    for i, (x, y) in enumerate(pts):
        for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
            nn_masks[i] |= (1 << pt_to_id[reduce_pt(x + dx, y + dy)])
        assert bin(int(nn_masks[i])).count("1") == 4

    # Exact bond lists (2N undirected NNN bonds, 2N undirected N3 bonds; handles small-torus wraps cleanly)
    nnn_pairs = []
    n3_pairs = []
    for i, (x, y) in enumerate(pts):
        for dx, dy in [(1, 1), (1, -1)]:
            j = pt_to_id[reduce_pt(x + dx, y + dy)]
            nnn_pairs.append((i, j))
        for dx, dy in [(2, 0), (0, 2)]:
            j = pt_to_id[reduce_pt(x + dx, y + dy)]
            n3_pairs.append((i, j))
    nnn_pairs = np.array(nnn_pairs, dtype=np.int32)
    n3_pairs = np.array(n3_pairs, dtype=np.int32)

    d4_ops = [
        lambda x, y: (x, y),
        lambda x, y: (-y, x),
        lambda x, y: (-x, -y),
        lambda x, y: (y, -x),
        lambda x, y: (x, -y),
        lambda x, y: (-x, y),
        lambda x, y: (y, x),
        lambda x, y: (-y, -x),
    ]

    def in_lat(x, y):
        return (a * x + b * y) % N == 0 and (-b * x + a * y) % N == 0

    valid_pg = [op for op in d4_ops if in_lat(*op(a, b)) and in_lat(*op(-b, a))]
    perms = []
    chi_pipi = []
    for tx, ty in pts:
        sgn = -1 if ((tx + ty) & 1) else 1
        for op in valid_pg:
            p = np.empty(N, dtype=np.int32)
            for i, (x, y) in enumerate(pts):
                ox, oy = op(x, y)
                p[i] = pt_to_id[reduce_pt(ox + tx, oy + ty)]
            perms.append(p)
            chi_pipi.append(sgn)

    # Compact half-system strip bipartition (perimeter ~ 2L)
    coords = np.array([a * x + b * y for x, y in pts], dtype=np.int64)
    coords2 = np.array([-b * x + a * y for x, y in pts], dtype=np.int64)
    order = np.lexsort((coords2, coords))
    halfA = np.sort(order[: N // 2]).astype(np.int32)
    halfB = np.sort(order[N // 2 :]).astype(np.int32)

    return {
        "N": N,
        "a": a,
        "b": b,
        "L": float(np.sqrt(N)),
        "pts": pts,
        "sublat": sublat,
        "nn_masks": nn_masks,
        "nnn_pairs": nnn_pairs,
        "n3_pairs": n3_pairs,
        "perms": np.array(perms, dtype=np.int32),
        "chi_pipi": np.array(chi_pipi, dtype=np.int8),
        "halfA": halfA,
        "halfB": halfB,
    }


@nb.njit
def popcount64(x):
    c = 0
    while x:
        x &= x - 1
        c += 1
    return c


@nb.njit
def _gen_indep_states(N, nn_masks):
    N1 = N // 2
    N2 = N - N1
    mask1 = (np.int64(1) << N1) - 1

    s1_list = np.empty(1 << N1, dtype=np.int64)
    n1 = 0
    for s in range(1 << N1):
        ok = True
        tmp = np.int64(s)
        while tmp:
            lsb = tmp & -tmp
            idx = 0
            x = lsb
            while x > 1:
                x >>= 1
                idx += 1
            if (nn_masks[idx] & s) != 0:
                ok = False
                break
            tmp ^= lsb
        if ok:
            s1_list[n1] = s
            n1 += 1

    s2_list = np.empty(1 << N2, dtype=np.int64)
    s2_forb = np.empty(1 << N2, dtype=np.int64)
    n2 = 0
    for s in range(1 << N2):
        s_full = np.int64(s) << N1
        ok = True
        forb = np.int64(0)
        tmp = np.int64(s)
        while tmp:
            lsb = tmp & -tmp
            idx = N1
            x = lsb
            while x > 1:
                x >>= 1
                idx += 1
            m = nn_masks[idx]
            if (m & s_full) != 0:
                ok = False
                break
            forb |= (m & mask1)
            tmp ^= lsb
        if ok:
            s2_list[n2] = s_full
            s2_forb[n2] = forb
            n2 += 1

    total = 0
    for i in range(n2):
        f = s2_forb[i]
        for j in range(n1):
            if (s1_list[j] & f) == 0:
                total += 1

    out = np.empty(total, dtype=np.int64)
    pos = 0
    for i in range(n2):
        s2 = s2_list[i]
        f = s2_forb[i]
        for j in range(n1):
            s1 = s1_list[j]
            if (s1 & f) == 0:
                out[pos] = s1 | s2
                pos += 1
    return out


@nb.njit
def _apply_perm(s, perm_row):
    t = np.int64(0)
    tmp = s
    while tmp:
        lsb = tmp & -tmp
        idx = 0
        x = lsb
        while x > 1:
            x >>= 1
            idx += 1
        t |= (np.int64(1) << perm_row[idx])
        tmp ^= lsb
    return t


@nb.njit
def _canonicalize(s, perms, chi_pipi):
    G = perms.shape[0]
    best = s
    best_chi = np.int8(1)
    for g in range(G):
        t = _apply_perm(s, perms[g])
        if t < best:
            best = t
            best_chi = chi_pipi[g]
    return best, best_chi


@nb.njit
def _build_sectors_numba(states, perms, chi_pipi):
    M = len(states)
    G = perms.shape[0]
    reps0 = np.empty(M, dtype=np.int64)
    orb0 = np.empty(M, dtype=np.float64)
    c0 = 0
    repsP = np.empty(M, dtype=np.int64)
    orbP = np.empty(M, dtype=np.float64)
    cP = 0
    for i in range(M):
        s = states[i]
        is_min = True
        stab = 0
        stab_p = 0
        for g in range(G):
            t = _apply_perm(s, perms[g])
            if t < s:
                is_min = False
                break
            elif t == s:
                stab += 1
                stab_p += chi_pipi[g]
        if is_min:
            osize = float(G) / float(stab)
            reps0[c0] = s
            orb0[c0] = osize
            c0 += 1
            if stab_p == stab:
                repsP[cP] = s
                orbP[cP] = osize
                cP += 1
    reps0 = reps0[:c0]
    orb0 = orb0[:c0]
    repsP = repsP[:cP]
    orbP = orbP[:cP]
    i0 = np.argsort(reps0)
    iP = np.argsort(repsP)
    return reps0[i0], orb0[i0], repsP[iP], orbP[iP]


@nb.njit
def _binsearch(arr, val):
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


@nb.njit
def _build_H_sector_numba(reps, orbs, N, sublat, nn_masks, nnn_pairs, n3_pairs, perms, chi_pipi, is_pipi):
    D = len(reps)
    n_arr = np.empty(D, dtype=np.float64)
    v2_arr = np.empty(D, dtype=np.float64)
    v3_arr = np.empty(D, dtype=np.float64)
    ms_arr = np.empty(D, dtype=np.float64)
    subA_mask = np.int64(0)
    for i in range(N):
        if sublat[i] == 0:
            subA_mask |= (np.int64(1) << i)

    max_nnz = D * N
    rows = np.empty(max_nnz, dtype=np.int32)
    cols = np.empty(max_nnz, dtype=np.int32)
    vals = np.empty(max_nnz, dtype=np.float64)
    ptr = 0
    n_nnn = nnn_pairs.shape[0]
    n_n3 = n3_pairs.shape[0]

    for r in range(D):
        s = reps[r]
        n_val = popcount64(s)
        n_arr[r] = float(n_val)
        nA = popcount64(s & subA_mask)
        ms_arr[r] = float(2 * nA - n_val) / float(N)

        p2 = 0
        for k in range(n_nnn):
            u = nnn_pairs[k, 0]
            v = nnn_pairs[k, 1]
            if ((s >> u) & 1) and ((s >> v) & 1):
                p2 += 1
        v2_arr[r] = float(p2)

        p3 = 0
        for k in range(n_n3):
            u = n3_pairs[k, 0]
            v = n3_pairs[k, 1]
            if ((s >> u) & 1) and ((s >> v) & 1):
                p3 += 1
        v3_arr[r] = float(p3)

        for i in range(N):
            if (nn_masks[i] & s) == 0:
                s2 = s ^ (np.int64(1) << i)
                rep2, chi2 = _canonicalize(s2, perms, chi_pipi)
                c = _binsearch(reps, rep2)
                if c >= 0:
                    sgn = float(chi2) if is_pipi else 1.0
                    rows[ptr] = c
                    cols[ptr] = r
                    vals[ptr] = 0.5 * sgn * np.sqrt(orbs[r] / orbs[c])
                    ptr += 1

    return rows[:ptr], cols[:ptr], vals[:ptr], n_arr, v2_arr, v3_arr, ms_arr


@nb.njit
def _build_bipartition_maps(states, halfA, halfB):
    M = len(states)
    nA = len(halfA)
    nB = len(halfB)
    bitsA = np.empty(M, dtype=np.int32)
    bitsB = np.empty(M, dtype=np.int32)
    for k in range(M):
        s = states[k]
        a_val = 0
        for i in range(nA):
            if (s >> halfA[i]) & 1:
                a_val |= (1 << i)
        b_val = 0
        for i in range(nB):
            if (s >> halfB[i]) & 1:
                b_val |= (1 << i)
        bitsA[k] = a_val
        bitsB[k] = b_val
    return bitsA, bitsB


@nb.njit
def _expand_sym_state(vec, reps, orbs, perms, chi_pipi, is_pipi, states):
    M = len(states)
    G = perms.shape[0]
    psi_full = np.zeros(M, dtype=np.complex128)
    D = len(reps)
    for r in range(D):
        amp = vec[r]
        if amp == 0.0:
            continue
        s = reps[r]
        osize = orbs[r]
        stab = float(G) / osize
        pref = amp / (np.sqrt(osize) * stab)
        for g in range(G):
            t = _apply_perm(s, perms[g])
            idx = _binsearch(states, t)
            if is_pipi:
                psi_full[idx] += pref * float(chi_pipi[g])
            else:
                psi_full[idx] += pref
    return psi_full


class SquarePXP:
    """Exact symmetry-resolved 2D square-torus PXP system."""

    def __init__(self, N, keep_full_states=False):
        assert N in CLUSTERS, f"Unsupported N={N}; choose from {list(CLUSTERS.keys())}"
        a, b = CLUSTERS[N]
        self.geo = make_square_torus(a, b)
        self.N = N
        self.a = a
        self.b = b
        self.L = self.geo["L"]

        states = _gen_indep_states(N, self.geo["nn_masks"])
        self.full_dim = len(states)
        reps0, orb0, repsP, orbP = _build_sectors_numba(
            states, self.geo["perms"], self.geo["chi_pipi"]
        )
        self.reps0, self.orb0 = reps0, orb0
        self.repsP, self.orbP = repsP, orbP
        self.dim0 = len(reps0)
        self.dimP = len(repsP)

        r0, c0, v0, n0, v20, v30, ms0 = _build_H_sector_numba(
            reps0, orb0, N, self.geo["sublat"], self.geo["nn_masks"],
            self.geo["nnn_pairs"], self.geo["n3_pairs"],
            self.geo["perms"], self.geo["chi_pipi"], False
        )
        rP, cP, vP, nP, v2P, v3P, msP = _build_H_sector_numba(
            repsP, orbP, N, self.geo["sublat"], self.geo["nn_masks"],
            self.geo["nnn_pairs"], self.geo["n3_pairs"],
            self.geo["perms"], self.geo["chi_pipi"], True
        )

        self.HX0 = csr_matrix((v0, (r0, c0)), shape=(self.dim0, self.dim0))
        self.HXP = csr_matrix((vP, (rP, cP)), shape=(self.dimP, self.dimP))
        self.n0, self.v20, self.v30, self.ms0 = n0, v20, v30, ms0
        self.nP, self.v2P, self.v3P, self.msP = nP, v2P, v3P, msP

        # Cross-sector index mapping: repsP[rP] == reps0[p_to_0[rP]]
        self.p_to_0 = np.array([_binsearch(reps0, s) for s in repsP], dtype=np.int32)
        assert np.all(self.p_to_0 >= 0)

        # Locate vacuum |0> and checkerboard |Z2> representatives
        self.vac0 = int(np.argmin(n0))
        assert n0[self.vac0] == 0.0 and orb0[self.vac0] == 1.0
        self.neel0 = int(np.argmax(n0))
        self.neelP = int(np.argmax(nP))
        assert n0[self.neel0] == N // 2 and orb0[self.neel0] == 2.0
        assert nP[self.neelP] == N // 2 and orbP[self.neelP] == 2.0
        self.neel_sign = 1.0 if msP[self.neelP] > 0 else -1.0

        self._full_states = None
        self._bip_ready = False
        if keep_full_states:
            self._init_bipartition(states)

    def _init_bipartition(self, states=None):
        if self._bip_ready:
            return
        if states is None:
            states = _gen_indep_states(self.N, self.geo["nn_masks"])
        states = np.sort(states)
        self._full_states = states
        bitsA, bitsB = _build_bipartition_maps(states, self.geo["halfA"], self.geo["halfB"])
        uniqA, idxA = np.unique(bitsA, return_inverse=True)
        uniqB, idxB = np.unique(bitsB, return_inverse=True)
        self._dimA = len(uniqA)
        self._dimB = len(uniqB)
        self._idxA = idxA.astype(np.int32)
        self._idxB = idxB.astype(np.int32)
        self._bip_ready = True

    def H_sparse(self, sector, delta, V2=0.0, V3=0.0):
        if sector == "0":
            diag = V2 * self.v20 + V3 * self.v30 - delta * self.n0
            return self.HX0 + diags(diag, format="csr")
        elif sector == "P":
            diag = V2 * self.v2P + V3 * self.v3P - delta * self.nP
            return self.HXP + diags(diag, format="csr")
        else:
            raise ValueError(f"Unknown sector {sector}")

    def H_dense(self, sector, delta, V2=0.0, V3=0.0):
        return self.H_sparse(sector, delta, V2=V2, V3=V3).toarray()

    def eigh_sector(self, sector, delta, V2=0.0, V3=0.0):
        H = self.H_dense(sector, delta, V2=V2, V3=V3)
        return eigh(H, driver="evd")

    def ground_state(self, sector, delta, V2=0.0, V3=0.0, k=1, v0=None):
        """Exact lowest k eigenstates using dense or sparse Lanczos."""
        D = self.dim0 if sector == "0" else self.dimP
        if D <= 600:
            ev, ec = self.eigh_sector(sector, delta, V2=V2, V3=V3)
            return ev[:k], ec[:, :k]
        H = self.H_sparse(sector, delta, V2=V2, V3=V3)
        ev, ec = eigsh(H, k=k, which="SA", tol=1e-12, v0=v0, maxiter=5000)
        order = np.argsort(ev)
        return ev[order], ec[:, order]

    def extreme_energies(self, sector, delta, V2=0.0, V3=0.0):
        """Return (E_min, E_max) of the sector."""
        H = self.H_sparse(sector, delta, V2=V2, V3=V3)
        D = H.shape[0]
        if D <= 600:
            ev = np.linalg.eigvalsh(H.toarray())
            return float(ev[0]), float(ev[-1])
        emin = float(eigsh(H, k=1, which="SA", tol=1e-10, return_eigenvectors=False)[0])
        emax = float(eigsh(H, k=1, which="LA", tol=1e-10, return_eigenvectors=False)[0])
        return emin, emax

    def align_sb_ground_state(self, gs0, gsP):
        """Return sign-aligned (gs0, gsP, m_init) so <gs0 | M_stag | gsP> >= 0."""
        m0 = float(np.sum(gs0[self.p_to_0] * self.msP * gsP))
        if m0 < 0.0:
            gsP = -gsP
            m0 = -m0
        return gs0, gsP, m0

    def mstag_expectation(self, psi0, psiP):
        """Exact <psi_SB | M_stag | psi_SB> for |psi_SB> = (|psi0> + |psiP>)/sqrt(2)."""
        if psi0.ndim == 1:
            return float(np.real(np.sum(np.conj(psi0[self.p_to_0]) * self.msP * psiP)))
        return np.real(np.sum(np.conj(psi0[self.p_to_0, :]) * (self.msP[:, None] * psiP), axis=0))

    def evolve_sparse(self, sector, psi0, delta, ts, V2=0.0, V3=0.0):
        """Exact sparse Krylov time evolution on uniform grid ts."""
        H = self.H_sparse(sector, delta, V2=V2, V3=V3)
        dt = float(ts[1] - ts[0])
        assert np.allclose(np.diff(ts), dt, atol=1e-10), "ts must be uniform"
        res = expm_multiply(
            -1j * H, psi0.astype(np.complex128),
            start=float(ts[0]), stop=float(ts[-1]), num=len(ts), endpoint=True
        )
        return res.T

    def bipartite_entropy(self, vec, sector="0"):
        """Exact von Neumann half-system entanglement entropy S_A (nats) of a symmetry-sector state."""
        self._init_bipartition()
        if sector == "0":
            psi_full = _expand_sym_state(
                vec.astype(np.complex128), self.reps0, self.orb0,
                self.geo["perms"], self.geo["chi_pipi"], False, self._full_states
            )
        elif sector == "P":
            psi_full = _expand_sym_state(
                vec.astype(np.complex128), self.repsP, self.orbP,
                self.geo["perms"], self.geo["chi_pipi"], True, self._full_states
            )
        else:
            raise ValueError(f"Unknown sector {sector}")
        psi_full /= np.linalg.norm(psi_full)
        mat = np.zeros((self._dimA, self._dimB), dtype=np.complex128)
        mat[self._idxA, self._idxB] = psi_full
        sv = np.linalg.svd(mat, compute_uv=False)
        p = sv * sv
        p = p[p > 1e-15]
        return float(-np.sum(p * np.log(p)))

    def bipartite_entropy_sb(self, vec0, vecP):
        """Exact half-system entanglement entropy of |psi_SB> = (|vec0> + |vecP>)/sqrt(2)."""
        self._init_bipartition()
        psi0 = _expand_sym_state(
            vec0.astype(np.complex128), self.reps0, self.orb0,
            self.geo["perms"], self.geo["chi_pipi"], False, self._full_states
        )
        psiP = _expand_sym_state(
            vecP.astype(np.complex128), self.repsP, self.orbP,
            self.geo["perms"], self.geo["chi_pipi"], True, self._full_states
        )
        psi_full = (psi0 + psiP) / np.sqrt(2.0)
        psi_full /= np.linalg.norm(psi_full)
        mat = np.zeros((self._dimA, self._dimB), dtype=np.complex128)
        mat[self._idxA, self._idxB] = psi_full
        sv = np.linalg.svd(mat, compute_uv=False)
        p = sv * sv
        p = p[p > 1e-15]
        return float(-np.sum(p * np.log(p)))


def self_test():
    """Verify exactness of symmetry reduction, M_stag matrix elements, and entropy at N=16."""
    t0 = time.time()
    sys16 = SquarePXP(16, keep_full_states=True)
    states = sys16._full_states
    M = len(states)
    assert M == 743

    delta_t, V2_t, V3_t = 0.37, V2_RB12, V3_RB12
    nn_m = sys16.geo["nn_masks"]
    nnn_p = sys16.geo["nnn_pairs"]
    n3_p = sys16.geo["n3_pairs"]
    sublat = sys16.geo["sublat"]
    subA_mask = sum((1 << i) for i in range(16) if sublat[i] == 0)
    st_to_idx = {int(s): i for i, s in enumerate(states)}

    H_full = np.zeros((M, M), dtype=np.float64)
    ms_diag = np.zeros(M, dtype=np.float64)
    for r, s in enumerate(states):
        si = int(s)
        nv = bin(si).count("1")
        nA = bin(si & subA_mask).count("1")
        ms_diag[r] = (2 * nA - nv) / 16.0
        p2 = sum(1 for u, v in nnn_p if ((si >> u) & 1) and ((si >> v) & 1))
        p3 = sum(1 for u, v in n3_p if ((si >> u) & 1) and ((si >> v) & 1))
        H_full[r, r] = V2_t * p2 + V3_t * p3 - delta_t * nv
        for i in range(16):
            if (int(nn_m[i]) & si) == 0:
                c = st_to_idx[si ^ (1 << i)]
                H_full[c, r] += 0.5

    ev_full, _ = eigh(H_full)
    ev0, ec0 = sys16.eigh_sector("0", delta_t, V2=V2_t, V3=V3_t)
    evP, ecP = sys16.eigh_sector("P", delta_t, V2=V2_t, V3=V3_t)

    err0 = max(float(np.min(np.abs(ev_full - e))) for e in ev0)
    errP = max(float(np.min(np.abs(ev_full - e))) for e in evP)
    assert err0 < 1e-13, f"Sector (0,A1) eigenvalue mismatch: {err0}"
    assert errP < 1e-13, f"Sector (pi,pi,A1) eigenvalue mismatch: {errP}"

    gs0, gsP, m_sym = sys16.align_sb_ground_state(ec0[:, 0], ecP[:, 0])
    psi0_full = _expand_sym_state(
        gs0.astype(np.complex128), sys16.reps0, sys16.orb0,
        sys16.geo["perms"], sys16.geo["chi_pipi"], False, states
    )
    psiP_full = _expand_sym_state(
        gsP.astype(np.complex128), sys16.repsP, sys16.orbP,
        sys16.geo["perms"], sys16.geo["chi_pipi"], True, states
    )
    psi_sb_full = (psi0_full + psiP_full) / np.sqrt(2.0)
    m_full = float(np.real(np.vdot(psi_sb_full, ms_diag * psi_sb_full)))
    err_m = abs(m_sym - m_full)
    assert err_m < 1e-14, f"M_stag mismatch: {err_m}"

    neel0_vec = np.zeros(sys16.dim0)
    neel0_vec[sys16.neel0] = 1.0
    neelP_vec = np.zeros(sys16.dimP)
    neelP_vec[sys16.neelP] = sys16.neel_sign
    S_cat = sys16.bipartite_entropy(neel0_vec, "0")
    S_prod = sys16.bipartite_entropy_sb(neel0_vec, neelP_vec)
    assert abs(S_cat - np.log(2.0)) < 1e-13, f"Neel cat entropy mismatch: {S_cat}"
    assert abs(S_prod) < 1e-13, f"Neel product entropy mismatch: {S_prod}"

    ts = np.linspace(0.0, 5.0, 51)
    psi_kry = sys16.evolve_sparse("0", neel0_vec, delta_t, ts, V2=V2_t, V3=V3_t)
    c0 = ec0.T @ neel0_vec
    psi_ed = ec0 @ (c0[:, None] * np.exp(-1j * np.outer(ev0, ts)))
    err_t = float(np.max(np.abs(psi_kry - psi_ed)))
    assert err_t < 1e-11, f"Time evolution mismatch: {err_t}"

    print(
        f"[pxp2d_lib self_test PASS in {time.time()-t0:.2f}s] "
        f"err_ev0={err0:.2e}, err_evP={errP:.2e}, err_Mstag={err_m:.2e}, "
        f"S_cat={S_cat:.6f} (ln2={np.log(2):.6f}), S_prod={S_prod:.2e}, err_evolve={err_t:.2e}"
    )


if __name__ == "__main__":
    self_test()
