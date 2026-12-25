#!/usr/bin/env python3
"""
Self-contained solver for the temporal entanglement (TE) of the Feynman-Vernon
influence matrix (IM) in the Trotterized spin-1/2 XXZ brickwork circuit quenched
from the Neel state |01>^{\otimes \infty}.

Includes:
  1. Exact dense statevector IM builder (left and right half-chains).
  2. Exact eps=0 Grassmann Schur-complement free-fermion IM solver (J_z = 0).
  3. U(1)-symmetric (Q = Q^+ - Q^-) light-cone growth algorithm (LCGA) MPS solver
     for both integrable uniform (J, J_z) and non-integrable dimerized circuits.

Gate convention (matching Giudice et al., PRL 128, 220401 (2022), arXiv:2112.14264):
  U = U_odd U_even,
  U_even = prod_n U_{2n-1, 2n},  U_odd = prod_n U_{2n, 2n+1},
  U_{a,b}(J, J_z) = exp[-i J (X_a X_b + Y_a Y_b) - i J_z Z_a Z_b].
Initial Neel state: |Psi_0> = \otimes_k |k mod 2> (site 0 in |0>, odd sites in |1>).
For site j = 0, U = U_int U_E with U_int = U_{0,1} and right environment k >= 1.
All entropies use natural logarithms (nats), matching Eq. (6) of arXiv:2112.14264.
"""

import time
import numpy as np
from scipy.linalg import expm

X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
# Local folded index f = 2*n+ + n- in {0,1,2,3}: delta_q = n+ - n-
DQ = np.array([0, -1, +1, 0], dtype=int)


def gate_U(J, Jz):
    return expm(-1j * (J * (np.kron(X, X) + np.kron(Y, Y)) + Jz * np.kron(Z, Z)))


def folded_gate_spatial(J, Jz):
    """Return spatial folded gate W_s[iL, oL, iR, oR] acting (iR, oR) -> (iL, oL)."""
    U = gate_U(J, Jz).reshape(2, 2, 2, 2)  # (oL, oR, iL, iR)
    W = np.einsum("abcd,efgh->aebfcgdh", U, U.conj()).reshape(4, 4, 4, 4)
    return W.transpose(2, 0, 3, 1)


def precompute_W_nz(Ws, tol=1e-15):
    nz_map = {}
    for i0 in range(4):
        for i1 in range(4):
            lst = []
            for o0 in range(4):
                for o1 in range(4):
                    v = Ws[o0, o1, i0, i1]
                    if abs(v) > tol:
                        lst.append((o0, o1, complex(v), int(DQ[o0]), int(DQ[o1])))
            if lst:
                nz_map[(i0, i1)] = lst
    return nz_map


def build_im_dense(J, Jz, t, side="R", N_env=None):
    """Exact statevector construction of the folded IM tensor of shape (4,)*(2*t).

    Index ordering: (sigma_1, s_1, sigma_2, s_2, ..., sigma_t, s_t), where each
    folded index is f = 2*plus + minus in {0, 1, 2, 3}.
    """
    if N_env is None:
        N_env = 2 * t
    g = gate_U(J, Jz)
    g4 = g.reshape(2, 2, 2, 2)  # (oL, oR, iL, iR)

    def apply_two(psi, gate, site, n):
        return np.einsum(
            "ab,ibj->iaj", gate, psi.reshape(2**site, 4, 2 ** (n - site - 2))
        ).reshape(2**n)

    def apply_one(psi, mat, site, n):
        return np.einsum(
            "ab,ibj->iaj", mat, psi.reshape(2**site, 2, 2 ** (n - site - 1))
        ).reshape(2**n)

    rho_site = [np.array([1, 0], dtype=complex), np.array([0, 1], dtype=complex)]
    psi0 = np.array([1.0], dtype=complex)
    for k in range(N_env):
        psi0 = np.kron(psi0, rho_site[(k + 1) % 2])  # site +-1=|1>, +-2=|0>, ...

    kets = [psi0]
    if side == "R":
        Uint_ops = [[g4[s, :, sig, :] for sig in range(2)] for s in range(2)]
        for _ in range(t):
            nk = []
            for v in kets:
                w = v
                for pos in range(0, N_env - 1, 2):
                    w = apply_two(w, g, pos, N_env)
                for pos in range(1, N_env - 1, 2):
                    w = apply_two(w, g, pos, N_env)
                for sig in range(2):
                    for s in range(2):
                        nk.append(apply_one(w, Uint_ops[s][sig], 0, N_env))
            kets = nk
    elif side == "L":
        Uint_ops = [[g4[:, s, :, sig] for sig in range(2)] for s in range(2)]
        for _ in range(t):
            nk = []
            for v in kets:
                w = v
                for pos in range(1, N_env - 1, 2):
                    w = apply_two(w, g, pos, N_env)
                for sig in range(2):
                    for s in range(2):
                        ww = apply_one(w, Uint_ops[s][sig], 0, N_env)
                        for pos in range(0, N_env - 1, 2):
                            ww = apply_two(ww, g, pos, N_env)
                        nk.append(ww)
            kets = nk
    else:
        raise ValueError("side must be 'R' or 'L'")

    K = np.stack(kets, axis=0)
    G = K @ K.conj().T
    dims = [2] * (2 * t)
    perm = []
    for idx in range(2 * t):
        perm.extend([idx, idx + 2 * t])
    return G.reshape(*(dims + dims)).transpose(perm).reshape([4] * (2 * t))


def dense_entropies(F, only_even=True):
    t = F.ndim // 2
    bonds = range(2, 2 * t, 2) if only_even else range(1, 2 * t)
    out = []
    for b in bonds:
        sv = np.linalg.svd(F.reshape(4**b, 4 ** (2 * t - b)), compute_uv=False)
        p = sv * sv
        p /= p.sum()
        p = p[p > 1e-30]
        out.append(float(-np.sum(p * np.log(p))))
    return out


def ff_im_exact_zero_eps(J, t_max):
    """Exact (regularization-free, eps=0) free-fermion IM entropies for J_z = 0.

    Uses the Jordan-Wigner Grassmann path integral with exact row scaling
    on the initial-time block ip(0): -(1-p_k) on (ip(0),ip(0)) and +p_k on
    (ip(0),im(0)), leaving the Schur complement strictly invariant for all
    p_k in [0, 1] including pure Neel states p_k in {0, 1} with O(1) conditioning.
    Returns even-cut von Neumann entropies [S_1(t), ..., S_{t-1}(t)].
    """
    c, s = np.cos(2 * J), np.sin(2 * J)
    N_env = 2 * t_max
    Ue = np.eye(N_env, dtype=complex)
    for k in range(0, N_env - 1, 2):
        Ue[k : k + 2, k : k + 2] = [[c, -1j * s], [-1j * s, c]]
    Uo = np.eye(1 + N_env, dtype=complex)
    for k in range(0, 1 + N_env - 1, 2):
        Uo[k : k + 2, k : k + 2] = [[c, -1j * s], [-1j * s, c]]
    Ue_full = np.eye(1 + N_env, dtype=complex)
    Ue_full[1:, 1:] = Ue
    M_f = Uo @ Ue_full
    M_b = M_f.conj().T

    n_int = (2 * t_max + 1) * N_env
    n_ext = 2 * t_max
    A_ee = np.zeros((n_ext, n_ext), dtype=complex)
    A_ei = np.zeros((n_ext, n_int), dtype=complex)
    A_ie = np.zeros((n_int, n_ext), dtype=complex)
    A_ii = -np.eye(n_int, dtype=complex)

    def ip(tau):
        return slice(tau * N_env, (tau + 1) * N_env)

    def im(tau):
        return slice((t_max + tau) * N_env, (t_max + tau + 1) * N_env)

    it = slice(2 * t_max * N_env, (2 * t_max + 1) * N_env)

    p_diag = np.array([1.0 if (k % 2 == 0) else 0.0 for k in range(N_env)])
    A_ii[ip(0), ip(0)] = np.diag(-(1.0 - p_diag))
    A_ii[ip(0), im(0)] = np.diag(p_diag)

    for tau in range(1, t_max + 1):
        es = tau - 1
        A_ee[es, es] += M_f[0, 0]
        A_ei[es, ip(tau - 1)] += M_f[0, 1:]
        if tau < t_max:
            A_ie[ip(tau), es] += M_f[1:, 0]
            A_ii[ip(tau), ip(tau - 1)] += M_f[1:, 1:]
        else:
            A_ie[it, es] -= M_f[1:, 0]
            A_ii[it, ip(tau - 1)] -= M_f[1:, 1:]

    for tau in range(1, t_max + 1):
        es = t_max + tau - 1
        A_ee[es, es] += M_b[0, 0]
        if tau < t_max:
            A_ei[es, im(tau)] += M_b[0, 1:]
            A_ie[im(tau - 1), es] += M_b[1:, 0]
            A_ii[im(tau - 1), im(tau)] += M_b[1:, 1:]
        else:
            A_ei[es, it] += M_b[0, 1:]
            A_ie[im(tau - 1), es] += M_b[1:, 0]
            A_ii[im(tau - 1), it] += M_b[1:, 1:]

    B = A_ee - A_ei @ np.linalg.solve(A_ii, A_ie)
    W = np.vstack([B.conj(), np.eye(n_ext, dtype=complex)])
    P = W @ np.linalg.solve(W.conj().T @ W, W.conj().T)
    mode_t = np.array([tau for tau in range(1, t_max + 1)] * 4)
    ents = []
    for cut in range(1, t_max):
        idx = np.where(mode_t <= cut)[0]
        ev = np.linalg.eigvalsh(P[np.ix_(idx, idx)])
        ev = ev[(ev > 1e-15) & (ev < 1.0 - 1e-15)]
        ents.append(float(-np.sum(ev * np.log(ev) + (1.0 - ev) * np.log(1.0 - ev))))
    return ents


class U1MPSFast:
    """Open-boundary MPS with exact U(1) charge Q = Q^+ - Q^- on physical dim 4."""

    def __init__(self, tensors, bond_dims, q_signs):
        self.tensors = tensors
        self.bond_dims = bond_dims
        self.q_signs = q_signs
        self.L = len(tensors)

    @staticmethod
    def from_Id_pair():
        t0, t1 = {}, {}
        idx_map = {0: (0, 0), 3: (0, 1), 1: (1, 0), 2: (-1, 0)}
        bd1 = {0: 2, 1: 1, -1: 1}
        for f in range(4):
            qm, pos = idx_map[f]
            a0 = np.zeros((1, bd1[qm]), dtype=complex)
            a0[0, pos] = 1.0
            a1 = np.zeros((bd1[qm], 1), dtype=complex)
            a1[pos, 0] = 1.0
            t0[(0, f)] = a0
            t1[(qm, f)] = a1
        return U1MPSFast([t0, t1], [{0: 1}, bd1, {0: 1}], [-1, +1])

    def copy(self):
        return U1MPSFast(
            [{k: v.copy() for k, v in t.items()} for t in self.tensors],
            [dict(bd) for bd in self.bond_dims],
            list(self.q_signs),
        )

    def flip_signs(self):
        self.q_signs = [-s for s in self.q_signs]
        self.bond_dims = [{-q: d for q, d in bd.items()} for bd in self.bond_dims]
        self.tensors = [{(-k[0], k[1]): v for k, v in t.items()} for t in self.tensors]

    def append_Id_pair(self):
        p = U1MPSFast.from_Id_pair()
        self.tensors.extend(p.tensors)
        self.bond_dims.extend(p.bond_dims[1:])
        self.q_signs.extend(p.q_signs)
        self.L += 2

    def contract_right_Id_and_prepend_rho(self, rho_vec, Id_vec):
        t_last = self.tensors.pop()
        self.bond_dims.pop()
        self.q_signs.pop()
        M = {}
        for (qL, p), arr in t_last.items():
            if Id_vec[p] != 0:
                M[qL] = arr * Id_vec[p] if qL not in M else M[qL] + arr * Id_vec[p]
        new_last = {}
        s_prev = self.q_signs[-1]
        for (qL, p), arr in self.tensors[-1].items():
            qR = qL + s_prev * int(DQ[p])
            if qR in M:
                new_last[(qL, p)] = arr @ M[qR]
        self.tensors[-1] = new_last
        self.bond_dims[-1] = {0: 1}
        self.flip_signs()
        t0 = {
            (0, p): np.array([[rho_vec[p]]], dtype=complex)
            for p in range(4)
            if rho_vec[p] != 0
        }
        self.tensors.insert(0, t0)
        self.bond_dims.insert(0, {0: 1})
        self.q_signs.insert(0, -1)

    def contract_left_rho_and_append_Id(self, rho_vec, Id_vec):
        t_first = self.tensors.pop(0)
        self.bond_dims.pop(0)
        self.q_signs.pop(0)
        M = {}
        for (qL, p), arr in t_first.items():
            if rho_vec[p] != 0:
                qR = qL - int(DQ[p])
                M[qR] = arr * rho_vec[p] if qR not in M else M[qR] + arr * rho_vec[p]
        self.tensors[0] = {
            (0, p): M[qL] @ arr for (qL, p), arr in self.tensors[0].items() if qL in M
        }
        self.bond_dims[0] = {0: 1}
        self.flip_signs()
        tl = {
            (0, p): np.array([[Id_vec[p]]], dtype=complex)
            for p in range(4)
            if Id_vec[p] != 0
        }
        self.tensors.append(tl)
        self.bond_dims.append({0: 1})
        self.q_signs.append(+1)

    def apply_gate(self, i, W_nz, max_D=None, cutoff=0.0, absorb="right", normalize_sv=True):
        t0, t1 = self.tensors[i], self.tensors[i + 1]
        t1_by_q = {}
        for (qM, i1), A1 in t1.items():
            t1_by_q.setdefault(qM, []).append((i1, A1))

        by_qM = {}
        for (qL, i0), A0 in t0.items():
            qM = qL - int(DQ[i0])
            lst1 = t1_by_q.get(qM)
            if lst1 is None:
                continue
            dL = A0.shape[0]
            for i1, A1 in lst1:
                outs = W_nz.get((i0, i1))
                if outs is None:
                    continue
                qR = qM + int(DQ[i1])
                dR = A1.shape[1]
                blk = A0 @ A1
                for o0, o1, val, dq0, dq1 in outs:
                    qM_new = qL + dq0
                    entry = by_qM.get(qM_new)
                    if entry is None:
                        entry = [{}, {}, {}]
                        by_qM[qM_new] = entry
                    rk = (qL, o0)
                    ck = (qR, o1)
                    entry[0][rk] = dL
                    entry[1][ck] = dR
                    bk = (rk, ck)
                    prev = entry[2].get(bk)
                    if prev is None:
                        entry[2][bk] = blk * val
                    else:
                        prev += blk * val

        svd_results = {}
        all_sv = []
        for qM_new, (rows, cols, blocks) in by_qM.items():
            row_keys = sorted(rows.keys())
            col_keys = sorted(cols.keys())
            row_off, r = {}, 0
            for rk in row_keys:
                row_off[rk] = r
                r += rows[rk]
            col_off, c = {}, 0
            for ck in col_keys:
                col_off[ck] = c
                c += cols[ck]
            M = np.zeros((r, c), dtype=complex)
            for (rk, ck), blk in blocks.items():
                ro, rs = row_off[rk], rows[rk]
                co, cs = col_off[ck], cols[ck]
                M[ro : ro + rs, co : co + cs] = blk
            U, S, Vh = np.linalg.svd(M, full_matrices=False)
            svd_results[qM_new] = (U, S, Vh, row_keys, row_off, rows, col_keys, col_off, cols)
            all_sv.append(S)

        norm = float(np.linalg.norm(np.concatenate(all_sv)))
        sv_scaled = {q: res[1] / norm for q, res in svd_results.items()}
        flat = np.concatenate(list(sv_scaled.values()))
        if max_D is not None and len(flat) > max_D:
            part = np.partition(flat, len(flat) - max_D)
            tval = max(cutoff, float(part[len(flat) - max_D]))
            keep_counts = {}
            kept_total = 0
            for q, s in sv_scaled.items():
                kc = int(np.sum(s > tval))
                keep_counts[q] = kc
                kept_total += kc
            if kept_total < max_D and tval > cutoff:
                for q in sorted(sv_scaled.keys()):
                    if kept_total >= max_D:
                        break
                    eq = int(np.sum(sv_scaled[q] == tval))
                    take = min(eq, max_D - kept_total)
                    keep_counts[q] += take
                    kept_total += take
        else:
            keep_counts = {q: int(np.sum(s > cutoff)) for q, s in sv_scaled.items()}

        trunc_err_sq = 0.0
        new_t0, new_t1, new_bd = {}, {}, {}
        kept_sv = []
        for qM_new, (U, S, Vh, row_keys, row_off, r_dims, col_keys, col_off, c_dims) in svd_results.items():
            k = keep_counts[qM_new]
            if k < len(S):
                sn = S[k:] / norm
                trunc_err_sq += float(np.dot(sn, sn))
            if k == 0:
                continue
            new_bd[qM_new] = k
            Sk = S[:k] / (norm if normalize_sv else 1.0)
            kept_sv.append(S[:k] / norm)
            if absorb == "right":
                U_k = U[:, :k]
                V_k = Sk[:, None] * Vh[:k, :]
            else:
                U_k = U[:, :k] * Sk[None, :]
                V_k = Vh[:k, :]
            for rk in row_keys:
                ro, rs = row_off[rk], r_dims[rk]
                new_t0[rk] = U_k[ro : ro + rs, :].copy()
            for qR, o1 in col_keys:
                co, cs = col_off[(qR, o1)], c_dims[(qR, o1)]
                new_t1[(qM_new, o1)] = V_k[:, co : co + cs].copy()

        self.tensors[i] = new_t0
        self.tensors[i + 1] = new_t1
        self.bond_dims[i + 1] = new_bd
        self.q_signs[i] = +1
        self.q_signs[i + 1] = -1
        sv_k = np.concatenate(kept_sv)
        p = sv_k * sv_k
        p /= p.sum()
        p = p[p > 1e-30]
        return norm, float(np.sqrt(max(trunc_err_sq, 0.0))), float(-np.sum(p * np.log(p))), sum(new_bd.values())

    def qr_right_step(self, i):
        t = self.tensors[i]
        by_qL = {}
        for (qL, p), arr in t.items():
            by_qL.setdefault(qL, []).append((p, arr))
        new_ti, new_bd, R_mats = {}, {}, {}
        for qL, lst in by_qL.items():
            M = np.concatenate([x[1] for x in lst], axis=1)
            Qh, Rh = np.linalg.qr(M.T.conj(), mode="reduced")
            Q = Qh.conj().T
            R_mats[qL] = Rh.conj().T
            new_bd[qL] = Q.shape[0]
            co = 0
            for p, arr in lst:
                cs = arr.shape[1]
                new_ti[(qL, p)] = Q[:, co : co + cs].copy()
                co += cs
        self.tensors[i] = new_ti
        self.bond_dims[i] = new_bd
        sp = self.q_signs[i - 1]
        self.tensors[i - 1] = {
            (qLp, pp): arrp @ R_mats[qLp + sp * int(DQ[pp])]
            for (qLp, pp), arrp in self.tensors[i - 1].items()
            if (qLp + sp * int(DQ[pp])) in R_mats
        }

    def qr_left_step(self, i):
        t = self.tensors[i]
        s = self.q_signs[i]
        by_qR = {}
        for (qL, p), arr in t.items():
            qR = qL + s * int(DQ[p])
            by_qR.setdefault(qR, []).append((qL, p, arr))
        new_ti, new_bd, R_mats = {}, {}, {}
        for qR, lst in by_qR.items():
            M = np.concatenate([x[2] for x in lst], axis=0)
            Q, R = np.linalg.qr(M, mode="reduced")
            R_mats[qR] = R
            new_bd[qR] = Q.shape[1]
            ro = 0
            for qL, p, arr in lst:
                rs = arr.shape[0]
                new_ti[(qL, p)] = Q[ro : ro + rs, :].copy()
                ro += rs
        self.tensors[i] = new_ti
        self.bond_dims[i + 1] = new_bd
        self.tensors[i + 1] = {
            (qLn, pn): R_mats[qLn] @ arrn
            for (qLn, pn), arrn in self.tensors[i + 1].items()
            if qLn in R_mats
        }

    def canonicalize_rtl(self, start=None, end=0):
        if start is None:
            start = self.L - 1
        for i in range(start, end, -1):
            self.qr_right_step(i)

    def canonicalize_ltr(self, start=0, end=None):
        if end is None:
            end = self.L - 1
        for i in range(start, end):
            self.qr_left_step(i)

    def entropies_all(self):
        m = self.copy()
        m.canonicalize_rtl(m.L - 1, 0)
        s1, s2, sh, si = [], [], [], []
        for i in range(m.L - 1):
            t = m.tensors[i]
            s = m.q_signs[i]
            by_qR = {}
            for (qL, p), arr in t.items():
                qR = qL + s * int(DQ[p])
                by_qR.setdefault(qR, []).append((qL, p, arr))
            new_ti, M_mats, sv_all = {}, {}, []
            for qR, lst in by_qR.items():
                M = np.concatenate([x[2] for x in lst], axis=0)
                U, S, Vh = np.linalg.svd(M, full_matrices=False)
                sv_all.append(S)
                M_mats[qR] = S[:, None] * Vh
                ro = 0
                for qL, p, arr in lst:
                    rs = arr.shape[0]
                    new_ti[(qL, p)] = U[ro : ro + rs, :].copy()
                    ro += rs
            sv = np.concatenate(sv_all)
            pv = sv * sv
            pv /= pv.sum()
            pv = pv[pv > 1e-30]
            s1.append(float(-np.sum(pv * np.log(pv))))
            s2.append(float(-np.log(np.sum(pv * pv))))
            sh.append(float(2.0 * np.log(np.sum(np.sqrt(pv)))))
            si.append(float(-np.log(np.max(pv))))
            m.tensors[i] = new_ti
            m.tensors[i + 1] = {
                (qLn, pn): M_mats[qLn] @ arrn
                for (qLn, pn), arrn in m.tensors[i + 1].items()
                if qLn in M_mats
            }
        return s1, s2, sh, si

    def to_dense(self):
        cur = {0: np.array([1.0], dtype=complex).reshape(1, 1)}
        prod = 1
        for i in range(self.L):
            t = self.tensors[i]
            s = self.q_signs[i]
            nxt = {}
            for qL, vec in cur.items():
                for p in range(4):
                    arr = t.get((qL, p))
                    if arr is None:
                        continue
                    qR = qL + s * int(DQ[p])
                    res = vec @ arr
                    if qR not in nxt:
                        nxt[qR] = np.zeros((prod, 4, arr.shape[1]), dtype=complex)
                    nxt[qR][:, p, :] += res
            prod *= 4
            cur = {qR: v.reshape(prod, v.shape[2]) for qR, v in nxt.items()}
        return cur[0].reshape([4] * self.L)


def run_im_dimer(J_e, Jz_e, J_o, Jz_o, t_max, max_D=256, cutoff=1e-11, report_ts=None, verbose=False):
    W_e = precompute_W_nz(folded_gate_spatial(J_e, Jz_e))
    W_o = precompute_W_nz(folded_gate_spatial(J_o, Jz_o))
    rho0 = np.array([1, 0, 0, 0], dtype=complex)
    rho1 = np.array([0, 0, 0, 1], dtype=complex)
    Id = np.array([1, 0, 0, 1], dtype=complex)
    mps = None
    log_norm = 0.0
    out = []
    t0 = time.time()
    for t in range(1, t_max + 1):
        mps = U1MPSFast.from_Id_pair() if mps is None else (mps.append_Id_pair() or mps)
        mps.contract_right_Id_and_prepend_rho(rho0, Id)
        mps.canonicalize_rtl(mps.L - 1, 0)
        te_e, sb_e = 0.0, 0.0
        for k in range(0, mps.L, 2):
            nrm, te, sb, _ = mps.apply_gate(k, W_e, max_D=max_D, cutoff=cutoff, absorb="right")
            log_norm += np.log(nrm)
            te_e = max(te_e, te)
            sb_e = max(sb_e, sb)
            if k + 2 < mps.L:
                mps.qr_left_step(k + 1)
        mps.flip_signs()
        mps.contract_left_rho_and_append_Id(rho1, Id)
        mps.canonicalize_ltr(0, mps.L - 1)
        te_o, sb_o = 0.0, 0.0
        for k in range(mps.L - 2, -1, -2):
            nrm, te, sb, _ = mps.apply_gate(k, W_o, max_D=max_D, cutoff=cutoff, absorb="left")
            log_norm += np.log(nrm)
            te_o = max(te_o, te)
            sb_o = max(sb_o, sb)
            if k - 1 >= 0:
                mps.qr_right_step(k)
        mps.flip_signs()
        if (report_ts is None) or (t in report_ts) or (t == t_max):
            s1, s2, sh, si = mps.entropies_all()
            ev = s1[1::2]
            Se = max(ev) if ev else 0.0
            ce = (ev.index(Se) + 1) if ev else 0
            rec = dict(
                t=t, Smax_e=Se, cut_e=ce, Smid_e=ev[len(ev) // 2] if ev else 0.0,
                Smax_all=max(s1) if s1 else 0.0,
                S2=max(s2[1::2]) if ev else 0.0,
                Sh=max(sh[1::2]) if ev else 0.0,
                Si=max(si[1::2]) if ev else 0.0,
                te_e=te_e, te_o=te_o, Sbar_e=sb_e, Sbar_o=sb_o,
                profile_e=ev, log_norm=log_norm, elapsed=time.time() - t0,
            )
            out.append(rec)
            if verbose:
                print(
                    f"t={t:2d} Se={Se:.6f} ({ce:2d}/{t:2d}) Sall={rec['Smax_all']:.6f} "
                    f"S2={rec['S2']:.5f} Sh={rec['Sh']:.5f} | te=({te_e:.2e},{te_o:.2e}) "
                    f"Sbar=({sb_e:.3f},{sb_o:.3f}) {rec['elapsed']:.1f}s",
                    flush=True,
                )
    return out


def run_im(J, Jz, t_max, max_D=256, cutoff=1e-11, report_ts=None, verbose=False):
    return run_im_dimer(J, Jz, J, Jz, t_max, max_D=max_D, cutoff=cutoff, report_ts=report_ts, verbose=verbose)
