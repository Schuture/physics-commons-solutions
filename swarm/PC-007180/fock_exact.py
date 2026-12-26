"""Exact Fock-space diagonalization and independent Fock-space verification tools.

Used strictly for benchmarking and verifying the polynomial-scaling quasiparticle
PBCCSD solver (never called inside the PBCCSD solver itself).
"""
from __future__ import annotations

from typing import Dict, List, Tuple
import numpy as np
from scipy.sparse import csr_matrix, lil_matrix
from scipy.sparse.linalg import eigsh


def _popcount_below(state: int, p: int) -> int:
    return (state & ((1 << p) - 1)).bit_count()


def apply_create_annihilate(state: int, p: int, q: int) -> Tuple[int, float]:
    """Apply c_p^dag c_q to bitstring |state>."""
    if not ((state >> q) & 1):
        return -1, 0.0
    s1 = state ^ (1 << q)
    sign1 = -1.0 if (_popcount_below(state, q) & 1) else 1.0
    if (s1 >> p) & 1:
        return -1, 0.0
    s2 = s1 | (1 << p)
    sign2 = -1.0 if (_popcount_below(s1, p) & 1) else 1.0
    return s2, sign1 * sign2


def apply_two_body(state: int, p: int, q: int, r: int, s: int) -> Tuple[int, float]:
    """Apply c_p^dag c_q^dag c_s c_r to bitstring |state>."""
    if not ((state >> r) & 1) or r == s or not ((state >> s) & 1):
        return -1, 0.0
    sgn = 1.0
    if _popcount_below(state, r) & 1:
        sgn = -sgn
    st = state ^ (1 << r)
    if _popcount_below(st, s) & 1:
        sgn = -sgn
    st ^= (1 << s)
    if p == q or ((st >> q) & 1) or ((st >> p) & 1):
        return -1, 0.0
    if _popcount_below(st, q) & 1:
        sgn = -sgn
    st |= (1 << q)
    if _popcount_below(st, p) & 1:
        sgn = -sgn
    st |= (1 << p)
    return st, sgn


class FockBasis:
    """Fock basis for fixed particle number N (or full 2^M if N is None),
    optionally restricted to a fixed M_J = two_M/2 sector (for fast exact diag).
    """
    def __init__(self, M: int, N: int | None = None, two_m_vec: np.ndarray | None = None,
                 two_M: int | None = None, pi_vec: np.ndarray | None = None, parity: int | None = None):
        self.M = M
        self.N = N
        states: List[int] = []
        if N is None:
            raw = range(1 << M)
        else:
            from itertools import combinations
            raw = (sum(1 << b for b in comb) for comb in combinations(range(M), N))
        for st in raw:
            if two_M is not None and two_m_vec is not None:
                m_sum = 0
                x = st
                while x:
                    lsb = x & -x
                    m_sum += int(two_m_vec[lsb.bit_length() - 1])
                    x ^= lsb
                if m_sum != two_M:
                    continue
            if parity is not None and pi_vec is not None:
                par = 1
                x = st
                while x:
                    lsb = x & -x
                    par *= int(pi_vec[lsb.bit_length() - 1])
                    x ^= lsb
                if par != parity:
                    continue
            states.append(st)
        self.states = np.array(states, dtype=np.int64)
        self.index: Dict[int, int] = {int(s): i for i, s in enumerate(states)}
        self.dim = len(states)

    def one_body_matrix(self, o1: np.ndarray, sparse: bool = False):
        """Matrix of sum_{pq} o1_{pq} c_p^dag c_q in this basis."""
        M = self.M
        rows, cols = np.nonzero(np.abs(o1) > 1e-15)
        nz = [(int(p), int(q), complex(o1[p, q])) for p, q in zip(rows, cols)]
        if sparse:
            mat = lil_matrix((self.dim, self.dim), dtype=np.complex128)
        else:
            mat = np.zeros((self.dim, self.dim), dtype=np.complex128)
        for j, st in enumerate(self.states):
            st_i = int(st)
            for p, q, val in nz:
                st2, sgn = apply_create_annihilate(st_i, p, q)
                if st2 >= 0:
                    i = self.index.get(st2)
                    if i is not None:
                        mat[i, j] += val * sgn
        return mat.tocsr() if sparse else mat

    def two_body_matrix(self, v: np.ndarray, sparse: bool = False):
        """Matrix of (1/4) sum_{pqrs} v_{pqrs} c_p^dag c_q^dag c_s c_r in this basis."""
        M = self.M
        # Collect unique p<q, r<s pairs since v is antisymmetric -> factor 1.0!
        nz = []
        for p in range(M):
            for q in range(p + 1, M):
                for r in range(M):
                    for s in range(r + 1, M):
                        val = v[p, q, r, s]
                        if abs(val) > 1e-15:
                            nz.append((p, q, r, s, complex(val)))
        if sparse:
            r_idx, c_idx, d_val = [], [], []
            for j, st in enumerate(self.states):
                st_i = int(st)
                for p, q, r, s, val in nz:
                    st2, sgn = apply_two_body(st_i, p, q, r, s)
                    if st2 >= 0:
                        i = self.index.get(st2)
                        if i is not None:
                            r_idx.append(i)
                            c_idx.append(j)
                            d_val.append(val * sgn)
            return csr_matrix((d_val, (r_idx, c_idx)), shape=(self.dim, self.dim), dtype=np.complex128)
        mat = np.zeros((self.dim, self.dim), dtype=np.complex128)
        for j, st in enumerate(self.states):
            st_i = int(st)
            for p, q, r, s, val in nz:
                st2, sgn = apply_two_body(st_i, p, q, r, s)
                if st2 >= 0:
                    i = self.index.get(st2)
                    if i is not None:
                        mat[i, j] += val * sgn
        return mat

    def hamiltonian(self, h: np.ndarray, v: np.ndarray, sparse: bool = False):
        return self.one_body_matrix(h, sparse=sparse) + self.two_body_matrix(v, sparse=sparse)

    def parity_diag(self, pi_vec: np.ndarray) -> np.ndarray:
        out = np.ones(self.dim, dtype=np.float64)
        for j, st in enumerate(self.states):
            par = 1.0
            x = int(st)
            while x:
                lsb = x & -x
                par *= pi_vec[lsb.bit_length() - 1]
                x ^= lsb
            out[j] = par
        return out

    def n_minus_diag(self, pi_vec: np.ndarray) -> np.ndarray:
        mask = 0
        for p, pv in enumerate(pi_vec):
            if pv < 0:
                mask |= (1 << p)
        return np.array([(int(st) & mask).bit_count() for st in self.states], dtype=np.int64)


def exact_parity_doublet_spectrum(model, N: int, max_states: int = 20, two_M: int | None = None) -> dict:
    """Exact diagonalization of NuclearModel at particle number N, returning states
    labeled by (J, pi, E) and eigenvectors in the M_J = two_M/2 sector.
    """
    if two_M is None:
        two_M = 0 if (N % 2 == 0) else 1
    two_m_vec = np.array([o.two_m for o in model.orbs], dtype=np.int64)
    results = {"N": N, "two_M": two_M, "sectors": {}}
    for par in (1, -1):
        fb = FockBasis(model.M, N=N, two_m_vec=two_m_vec, two_M=two_M, pi_vec=model.pi_vec, parity=par)
        if fb.dim == 0:
            continue
        use_sparse = fb.dim > 300
        Hmat = fb.hamiltonian(model.h, model.v, sparse=use_sparse)
        # Build J^2 in this sector
        Jx_m = fb.one_body_matrix(model.Jx, sparse=use_sparse) if use_sparse else None
        # For J^2: use full M_J+-1 trick or compute directly via J^2 = J_z^2 + J_z + J_- J_+
        # Actually build J_+, J_- from M_J to M_J+2!
        if use_sparse:
            k = min(max_states, fb.dim - 2)
            evals, evecs = eigsh(Hmat, k=k, which="SA", tol=1e-12)
            idx = np.argsort(evals.real)
            evals, evecs = evals.real[idx], evecs[:, idx]
        else:
            evals, evecs = np.linalg.eigh(Hmat)
            evals, evecs = evals[:max_states].real, evecs[:, :max_states]
        # Compute J^2 eigenvalue for each eigenstate using J^2 = J_z^2 + J_z + J_- J_+
        # (Need basis with two_M + 2)
        fb_p = FockBasis(model.M, N=N, two_m_vec=two_m_vec, two_M=two_M + 2, pi_vec=model.pi_vec, parity=par)
        Jp_1b = model.Jx + 1j * model.Jy
        Jm_1b = model.Jx - 1j * model.Jy
        # Apply J_+ directly from fb -> fb_p
        rows_jp, cols_jp = np.nonzero(np.abs(Jp_1b) > 1e-15)
        nz_jp = [(int(p), int(q), complex(Jp_1b[p, q])) for p, q in zip(rows_jp, cols_jp)]
        r_idx, c_idx, d_val = [], [], []
        for j, st in enumerate(fb.states):
            st_i = int(st)
            for p, q, val in nz_jp:
                st2, sgn = apply_create_annihilate(st_i, p, q)
                if st2 >= 0:
                    i = fb_p.index.get(st2)
                    if i is not None:
                        r_idx.append(i)
                        c_idx.append(j)
                        d_val.append(val * sgn)
        Jp_mat = csr_matrix((d_val, (r_idx, c_idx)), shape=(fb_p.dim, fb.dim), dtype=np.complex128)
        Mval = 0.5 * two_M
        J_list = []
        for i in range(len(evals)):
            v_i = evecs[:, i]
            jp_v = Jp_mat @ v_i
            j2 = Mval * (Mval + 1.0) + float(np.real(np.vdot(jp_v, jp_v)))
            two_J = int(round(np.sqrt(1.0 + 4.0 * max(0.0, j2)) - 1.0))
            J_list.append((two_J, j2))
        results["sectors"][par] = {
            "basis": fb,
            "evals": evals,
            "evecs": evecs,
            "two_J": [x[0] for x in J_list],
            "j2": [x[1] for x in J_list],
        }
    return results


def fock_bogoliubov_vacuum(U: np.ndarray, V: np.ndarray) -> np.ndarray:
    """Construct normalized Bogoliubov vacuum |Phi> in the full 2^M Fock space
    (for small M <= 12 verification only!) satisfying beta_k |Phi> = 0 for all k.

    Uses the exact canonical (rho = V^* V^T) eigenbasis decomposition:
      - fully occupied canonical modes (v_a^2 > 1 - tol): d_a^dag
      - empty canonical modes (v_a^2 < tol): unoccupied
      - partially occupied (paired) modes: exp(1/2 sum_{ab} Z_{ab} d_a^dag d_b^dag)
        with Z = V_P^* (U_P^*)^{-1} (skew-symmetric Thouless matrix in paired subspace).
    Handles even-A, odd-A blocked, mixed empty/full/paired, pure Slater determinants
    (even with ~1e-9 solver noise), and complex Bogoliubov transformations exactly.
    """
    from scipy.sparse import csc_matrix
    from scipy.sparse.linalg import expm_multiply

    M = U.shape[0]
    dim = 1 << M
    rho = V.conj() @ V.T
    rho = 0.5 * (rho + rho.conj().T)
    occ_vals, D = np.linalg.eigh(rho)

    # Transform (U, V) to canonical basis: d_a^dag = sum_p D_{pa} c_p^dag
    # beta_k = sum_a (U_t^*_{ak} d_a + V_t^*_{ak} d_a^dag)
    U_t = D.conj().T @ U
    V_t = D.T @ V

    tol = 1e-10
    full_idx = [a for a in range(M) if occ_vals[a] > 1.0 - tol]
    paired_idx = [a for a in range(M) if tol <= occ_vals[a] <= 1.0 - tol]

    def _apply_creator(vec: np.ndarray, coeffs: np.ndarray) -> np.ndarray:
        out = np.zeros(dim, dtype=np.complex128)
        nz = np.nonzero(np.abs(vec) > 1e-16)[0]
        for st in nz:
            sti = int(st)
            amp = vec[sti]
            for p in range(M):
                cp = coeffs[p]
                if abs(cp) > 1e-15 and not ((sti >> p) & 1):
                    sgn = -1.0 if (_popcount_below(sti, p) & 1) else 1.0
                    out[sti | (1 << p)] += cp * sgn * amp
        return out

    # Step 1: occupy all fully occupied canonical orbitals d_a^dag
    psi = np.zeros(dim, dtype=np.complex128)
    psi[0] = 1.0
    for a in full_idx:
        psi = _apply_creator(psi, D[:, a])
        nrm = np.linalg.norm(psi)
        if nrm > 0:
            psi /= nrm

    # Step 2: apply Thouless exponential exp(1/2 sum_{ab in P} Z_{ab} d_a^dag d_b^dag) on paired modes
    n_p = len(paired_idx)
    if n_p > 0:
        # Express canonical creators d_a^dag (a in paired_idx) in original Fock basis
        # and build exact pair-creation operator Z_op = 1/2 sum_{a,b} Z_{ab} d_a^dag d_b^dag.
        U_p_raw = U_t[paired_idx, :]  # (n_p, M)
        V_p_raw = V_t[paired_idx, :]  # (n_p, M)
        _, _, Vh = np.linalg.svd(U_p_raw, full_matrices=False)
        Q_r = Vh[:n_p, :].conj().T    # (M, n_p)
        U_p = U_p_raw @ Q_r           # (n_p, n_p), invertible
        V_p = V_p_raw @ Q_r           # (n_p, n_p)
        Z = V_p.conj() @ np.linalg.inv(U_p.conj())
        Z = 0.5 * (Z - Z.T)
        # Convert Z in canonical basis to original basis: Z_orig = D_p Z D_p^T
        D_p = D[:, paired_idx]
        Z_orig = D_p @ Z @ D_p.T
        Z_orig = 0.5 * (Z_orig - Z_orig.T)
        # Pairwise sparse operator: sum_{p<q} Z_orig[p,q] c_p^dag c_q^dag
        # If max|Z| is large (near-occupied mode inside paired_idx), factor via exact 2-mode
        # Bloch-Messiah pairs or sub-step expm_multiply — here use real-Schur / SVD check!
        # Better: split Z_orig into exact skew-diagonal canonical pairs using Takagi/Autonne:
        # For any complex skew-symmetric Z, there exists unitary W with W^T Z W = diag([[0, t_j], [-t_j, 0]]).
        # Even simpler and exact: apply exp(Z_op / n_sub) n_sub times if max|Z| is moderate,
        # or if max|Z| > 20 compute product of normalized pair factors via Takagi/Schur.
        max_z = float(np.max(np.abs(Z_orig)))
        # Build sparse matrix for sum_{p<q} Z_orig[p,q] c_p^dag c_q^dag
        # Wait: for large max_z, step directly in paired basis using canonical d_a^dag!
        if max_z <= 30.0:
            r_idx, c_idx, d_val = [], [], []
            pairs = [(p, q, Z_orig[p, q]) for p in range(M) for q in range(p + 1, M) if abs(Z_orig[p, q]) > 1e-15]
            for st in range(dim):
                if abs(psi[st]) == 0.0 and max_z < 0:  # unused guard
                    continue
                for p, q, zv in pairs:
                    if not ((st >> p) & 1) and not ((st >> q) & 1):
                        s1 = -1.0 if (_popcount_below(st, q) & 1) else 1.0
                        st1 = st | (1 << q)
                        s2 = -1.0 if (_popcount_below(st1, p) & 1) else 1.0
                        r_idx.append(st1 | (1 << p))
                        c_idx.append(st)
                        d_val.append(zv * s1 * s2)
            Z_sp = csc_matrix((d_val, (r_idx, c_idx)), shape=(dim, dim), dtype=np.complex128)
            psi = expm_multiply(Z_sp, psi)
        else:
            # Exact iterative Youla / Autonne decomposition of complex skew-symmetric Z:
            # Find orthonormal W = [u_0, v_0, u_1, v_1, ...] such that
            #   W^dag Z W^* = block-diag([[0, t_k], [-t_k, 0]]).
            # In basis d_new^dag = sum_a (D_p W)_{pa} c_p^dag:
            #   1/2 sum_{ab} Z_{ab} d_a^dag d_b^dag = sum_k t_k d_{new,2k}^dag d_{new,2k+1}^dag.
            Q = np.eye(n_p, dtype=np.complex128)
            while Q.shape[1] >= 2:
                Z_r = Q.conj().T @ Z @ Q.conj()
                Z_r = 0.5 * (Z_r - Z_r.T)
                Hz = Z_r @ Z_r.conj().T
                Hz = 0.5 * (Hz + Hz.conj().T)
                evals_z, vecs_z = np.linalg.eigh(Hz)
                lam_max = float(evals_z[-1])
                if lam_max < 1e-28:
                    break
                w1 = vecs_z[:, -1]
                # Z_r w1^* is orthogonal to w1^* because (w1^*)^T Z_r w1^* = 0;
                # define w2 = (Z_r^dag w1) / ||Z_r^dag w1|| = (-Z_r^* w1) / t,
                # so Z_r w2 = +t w1, w1^dag w2^* = 0, and w1^dag Z_r w2 = +t!
                y = Z_r.conj().T @ w1
                tk = float(np.linalg.norm(y))
                if tk < 1e-14:
                    break
                w2 = y / tk
                u_col = Q @ w1
                v_col = Q @ w2.conj()
                # Check exact pairing sign: u^dag Z v^* = w1^dag Z_r w2 = +tk
                t_eff = complex(u_col.conj().T @ (Z @ v_col.conj()))
                c_u = D_p @ u_col
                c_v = D_p @ v_col
                inv_n = 1.0 / np.sqrt(1.0 + abs(t_eff) ** 2)
                pair_psi = _apply_creator(_apply_creator(psi, c_v), c_u)
                psi = inv_n * (psi + t_eff * pair_psi)
                # Deflate span(w1, w2^*) from Q via orthonormal complement (SVD)
                P_blk = np.column_stack([w1, w2.conj()])
                proj_comp = np.eye(Q.shape[1], dtype=np.complex128) - P_blk @ P_blk.conj().T
                u_s, s_s, _ = np.linalg.svd(proj_comp)
                keep = s_s > 0.5
                Q = Q @ u_s[:, keep]
        psi /= np.linalg.norm(psi)

    # Verify exact vacuum condition beta_k |Phi> = 0
    betas_chk, _ = fock_build_qp_ops(U, V)
    max_res = max(float(np.linalg.norm(b @ psi)) for b in betas_chk)
    if max_res > 1e-7:
        raise RuntimeError(f"fock_bogoliubov_vacuum residual too large: {max_res:.3e}")
    return psi


def fock_apply_one_body_exp(psi: np.ndarray, M: int, r_mat: np.ndarray) -> np.ndarray:
    """Apply R = exp(sum_{pq} [log r_mat]_{pq} c_p^dag c_q) to full Fock vector psi
    by factoring via Schur/eigendecomposition of r_mat or direct single-particle action
    (exact using the transformation of creation operators on occupied bitstrings!).
    """
    from scipy.linalg import logm
    G = logm(r_mat)
    # Use exact Taylor/scaling-squaring on the linear action of d/dt = hat(G)
    # For M<=12 (dim<=4096), applying sparse hat(G) in expm_multiply is instant and exact!
    from scipy.sparse.linalg import expm_multiply
    rows, cols = np.nonzero(np.abs(G) > 1e-15)
    nz = [(int(p), int(q), complex(G[p, q])) for p, q in zip(rows, cols)]
    dim = 1 << M
    r_idx, c_idx, d_val = [], [], []
    # Only iterate over nonzero amplitudes in psi? No, G mixes all states with same N.
    # For M<=12, dim=4096 is fast; group by N? Build sparse Gmat directly.
    for st in range(dim):
        for p, q, val in nz:
            st2, sgn = apply_create_annihilate(st, p, q)
            if st2 >= 0:
                r_idx.append(st2)
                c_idx.append(st)
                d_val.append(val * sgn)
    Gmat = csr_matrix((d_val, (r_idx, c_idx)), shape=(dim, dim), dtype=np.complex128)
    return expm_multiply(Gmat, psi)


def fock_build_qp_ops(U: np.ndarray, V: np.ndarray) -> Tuple[List[csr_matrix], List[csr_matrix]]:
    """Build sparse beta_k, beta_k^dag in full 2^M Fock space (for small M <= 10)."""
    M = U.shape[0]
    dim = 1 << M
    betas, bds = [], []
    for k in range(M):
        r1, c1, d1 = [], [], []
        for st in range(dim):
            for p in range(M):
                uc = np.conj(U[p, k])
                vc = np.conj(V[p, k])
                if abs(uc) > 1e-16 and ((st >> p) & 1):
                    sgn = -1.0 if (_popcount_below(st, p) & 1) else 1.0
                    r1.append(st ^ (1 << p)); c1.append(st); d1.append(uc * sgn)
                if abs(vc) > 1e-16 and not ((st >> p) & 1):
                    sgn = -1.0 if (_popcount_below(st, p) & 1) else 1.0
                    r1.append(st | (1 << p)); c1.append(st); d1.append(vc * sgn)
        bk = csr_matrix((d1, (r1, c1)), shape=(dim, dim), dtype=np.complex128)
        betas.append(bk)
        bds.append(bk.conj().T.tocsr())
    return betas, bds
