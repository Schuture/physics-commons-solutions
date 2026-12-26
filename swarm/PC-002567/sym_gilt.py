"""Self-contained Z_p and U(1) symmetric Gilt-TNR2D engine (pure NumPy/SciPy).

Convention for 4-leg tensor A (legs 0=N/u, 1=E/r, 2=S/d, 3=W/l):
  dirs = (+1, +1, -1, -1), meaning every non-zero block (q0, q1, q2, q3) satisfies:
    q0 + q1 - q2 - q3 == 0   (mod p for Z_p, exact 0 for U(1)).
  Each leg i has charge_dims[i]: dict {q: d_q}.
  Note: A is stored with blocks[(q0,q1,q2,q3)] -> 4D float64 (or complex128) ndarray.

The block structure preserves charge conservation. The bond dimension and
environment filters still introduce numerical truncation errors.
"""
import numpy as np
import scipy.special as sp
import time
from collections import defaultdict


def _canon(q, p):
    return q % p if p > 0 else q


class SymTensor:
    """Abelian (Z_p for p>0, U(1) for p==0) block-sparse tensor."""
    __slots__ = ("dirs", "p", "blocks", "qdims")

    def __init__(self, dirs, p, blocks=None, qdims=None):
        self.dirs = tuple(dirs)
        self.p = int(p)
        self.blocks = {} if blocks is None else blocks
        if qdims is None:
            self.qdims = [{} for _ in self.dirs]
            for qs, arr in self.blocks.items():
                for i, (q, d) in enumerate(zip(qs, arr.shape)):
                    self.qdims[i][q] = d
        else:
            self.qdims = qdims

    def copy(self):
        return SymTensor(
            self.dirs, self.p,
            {k: v.copy() for k, v in self.blocks.items()},
            [dict(d) for d in self.qdims],
        )

    def conj(self):
        return SymTensor(
            tuple(-d for d in self.dirs), self.p,
            {k: v.conj() for k, v in self.blocks.items()},
            [dict(d) for d in self.qdims],
        )

    def transpose(self, perm):
        dirs = tuple(self.dirs[i] for i in perm)
        qdims = [dict(self.qdims[i]) for i in perm]
        blocks = {tuple(k[i] for i in perm): v.transpose(perm) for k, v in self.blocks.items()}
        return SymTensor(dirs, self.p, blocks, qdims)

    def norm(self):
        s = 0.0
        for v in self.blocks.values():
            s += float(np.sum(v.real * v.real + v.imag * v.imag))
        return np.sqrt(s)

    def scale(self, c):
        return SymTensor(
            self.dirs, self.p,
            {k: v * c for k, v in self.blocks.items()},
            [dict(d) for d in self.qdims],
        )

    def total_dim(self, leg):
        return sum(self.qdims[leg].values())

    def to_dense(self, legs_order=None):
        if legs_order is None:
            legs_order = [sorted(d.keys()) for d in self.qdims]
        offsets = []
        shapes = []
        for i, qs in enumerate(legs_order):
            off = {}
            pos = 0
            for q in qs:
                d = self.qdims[i].get(q, 0)
                if d > 0:
                    off[q] = (pos, pos + d)
                    pos += d
            offsets.append(off)
            shapes.append(pos)
        dtype = np.float64
        for v in self.blocks.values():
            if np.iscomplexobj(v):
                dtype = np.complex128
                break
        out = np.zeros(shapes, dtype=dtype)
        for qs, v in self.blocks.items():
            sl = tuple(slice(*offsets[i][qs[i]]) for i in range(len(qs)))
            out[sl] = v
        return out

    def svd_split(self, left_axes, right_axes, chi=None, eps=0.0, absorb_sqrt=True):
        """Split tensor along left_axes | right_axes.
        Returns (U, S_dict, V) if not absorb_sqrt, else (B1, B2, err, kept_chi).
        New leg on B1 has dir=-1, on B2 has dir=+1, with charge
          Q = canon(sum_{a in left} dir[a]*q[a], p).
        Check: sum_{a in left} dir[a]*q[a] - Q == 0, and Q + sum_{b in right} dir[b]*q[b] == 0.
        """
        n_l = len(left_axes)
        perm = list(left_axes) + list(right_axes)
        p = self.p
        dirs_l = [self.dirs[a] for a in left_axes]
        dirs_r = [self.dirs[a] for a in right_axes]

        # Group row/col multi-charge keys by Q
        left_groups = defaultdict(dict)   # Q -> {q_tuple_l: dim}
        right_groups = defaultdict(dict)  # Q -> {q_tuple_r: dim}
        for qs, arr in self.blocks.items():
            ql = tuple(qs[a] for a in left_axes)
            qr = tuple(qs[a] for a in right_axes)
            Q = _canon(sum(d * q for d, q in zip(dirs_l, ql)), p)
            dl = int(np.prod(arr.shape[:0] + tuple(arr.shape[a] for a in left_axes)))
            dr = int(np.prod(arr.shape[:0] + tuple(arr.shape[a] for a in right_axes)))
            left_groups[Q][ql] = dl
            right_groups[Q][qr] = dr

        svd_res = {}
        all_s = []
        tot_sq = 0.0
        for Q in sorted(left_groups.keys()):
            if Q not in right_groups:
                continue
            lkeys = sorted(left_groups[Q].keys())
            rkeys = sorted(right_groups[Q].keys())
            loff = {}
            pos = 0
            for k in lkeys:
                d = left_groups[Q][k]
                loff[k] = (pos, pos + d)
                pos += d
            nrows = pos
            roff = {}
            pos = 0
            for k in rkeys:
                d = right_groups[Q][k]
                roff[k] = (pos, pos + d)
                pos += d
            ncols = pos
            dtype = np.float64
            for qs, arr in self.blocks.items():
                if np.iscomplexobj(arr):
                    dtype = np.complex128
                    break
            mat = np.zeros((nrows, ncols), dtype=dtype)
            for qs, arr in self.blocks.items():
                ql = tuple(qs[a] for a in left_axes)
                Q2 = _canon(sum(d * q for d, q in zip(dirs_l, ql)), p)
                if Q2 != Q:
                    continue
                qr = tuple(qs[a] for a in right_axes)
                r0, r1 = loff[ql]
                c0, c1 = roff[qr]
                mat[r0:r1, c0:c1] = arr.transpose(perm).reshape(r1 - r0, c1 - c0)
            u, s, vh = np.linalg.svd(mat, full_matrices=False)
            tot_sq += float(np.sum(s * s))
            svd_res[Q] = (u, s, vh, lkeys, loff, rkeys, roff)
            for idx_s, sv in enumerate(s):
                all_s.append((sv, Q, idx_s))

        if not all_s:
            raise ValueError("Empty tensor in svd_split")

        all_s.sort(key=lambda x: -x[0])
        keep_n = len(all_s)
        if chi is not None:
            keep_n = min(keep_n, chi)
        if eps > 0.0 and tot_sq > 0.0:
            # find smallest k with sqrt(sum_{i>=k} s_i^2 / tot_sq) < eps
            svals = np.array([x[0] for x in all_s[:keep_n]])
            # Include the singular values beyond the bond dimension in the tail.
            full_svals = np.array([x[0] for x in all_s])
            tail_sq = np.cumsum((full_svals ** 2)[::-1])[::-1]
            # tail_sq[k] is sum_{i>=k} s_i^2
            rel = np.sqrt(tail_sq / tot_sq)
            idx_ok = np.where(rel < eps)[0]
            if len(idx_ok) > 0:
                keep_n = min(keep_n, max(1, int(idx_ok[0])))
        kept = all_s[:keep_n]
        kept_sq = sum(x[0] ** 2 for x in kept)
        err = np.sqrt(max(0.0, tot_sq - kept_sq) / max(tot_sq, 1e-300))

        count_Q = defaultdict(int)
        for _, Q, _ in kept:
            count_Q[Q] += 1

        b1_blocks = {}
        b2_blocks = {}
        qdims_b1 = [dict(self.qdims[a]) for a in left_axes] + [dict(count_Q)]
        qdims_b2 = [dict(count_Q)] + [dict(self.qdims[a]) for a in right_axes]

        for Q, kQ in count_Q.items():
            if kQ == 0:
                continue
            u, s, vh, lkeys, loff, rkeys, roff = svd_res[Q]
            u_k = u[:, :kQ]
            s_k = s[:kQ]
            vh_k = vh[:kQ, :]
            if absorb_sqrt:
                ss = np.sqrt(s_k)
                u_k = u_k * ss[None, :]
                vh_k = vh_k * ss[:, None]
            for ql in lkeys:
                r0, r1 = loff[ql]
                sh = tuple(self.qdims[a][q] for a, q in zip(left_axes, ql)) + (kQ,)
                blk = u_k[r0:r1, :].reshape(sh)
                if np.any(blk != 0):
                    b1_blocks[ql + (Q,)] = blk
            for qr in rkeys:
                c0, c1 = roff[qr]
                sh = (kQ,) + tuple(self.qdims[a][q] for a, q in zip(right_axes, qr))
                blk = vh_k[:, c0:c1].reshape(sh)
                if np.any(blk != 0):
                    b2_blocks[(Q,) + qr] = blk

        # Trim unused leg charges
        b1_qdims = [{} for _ in range(n_l + 1)]
        for qs, blk in b1_blocks.items():
            for i, (q, d) in enumerate(zip(qs, blk.shape)):
                b1_qdims[i][q] = d
        b2_qdims = [{} for _ in range(len(right_axes) + 1)]
        for qs, blk in b2_blocks.items():
            for i, (q, d) in enumerate(zip(qs, blk.shape)):
                b2_qdims[i][q] = d

        B1 = SymTensor(tuple(dirs_l) + (-1,), p, b1_blocks, b1_qdims)
        B2 = SymTensor((+1,) + tuple(dirs_r), p, b2_blocks, b2_qdims)
        return B1, B2, err, keep_n


def _contract_two(A, B, axA, axB):
    """Contract legs axA of A with axB of B (must have opposite dirs!)."""
    p = A.p
    assert p == B.p
    for a, b in zip(axA, axB):
        assert A.dirs[a] + B.dirs[b] == 0, f"Dir mismatch: {A.dirs[a]} vs {B.dirs[b]}"
    remA = [i for i in range(len(A.dirs)) if i not in axA]
    remB = [i for i in range(len(B.dirs)) if i not in axB]
    dirs = tuple(A.dirs[i] for i in remA) + tuple(B.dirs[i] for i in remB)

    # Index B blocks by contracted charges
    B_idx = defaultdict(list)
    for qb, vb in B.blocks.items():
        key = tuple(qb[b] for b in axB)
        B_idx[key].append((tuple(qb[i] for i in remB), vb))

    # Prepare transposed A, B blocks only once per matching
    B_prep = {}
    permB = list(axB) + remB
    n_c = len(axB)
    for key, lst in B_idx.items():
        B_prep[key] = [(qrb, vb.transpose(permB)) for qrb, vb in lst]

    permA = remA + list(axA)
    out = {}
    for qa, va in A.blocks.items():
        key = tuple(qa[a] for a in axA)
        blist = B_prep.get(key)
        if not blist:
            continue
        qra = tuple(qa[i] for i in remA)
        va_t = va.transpose(permA)
        shA_r = va_t.shape[:len(remA)]
        dA_r = int(np.prod(shA_r)) if shA_r else 1
        va_m = va_t.reshape(dA_r, -1)
        for qrb, vb_t in blist:
            shB_r = vb_t.shape[n_c:]
            dB_r = int(np.prod(shB_r)) if shB_r else 1
            res = (va_m @ vb_t.reshape(-1, dB_r)).reshape(shA_r + shB_r)
            ok = qra + qrb
            if ok in out:
                out[ok] = out[ok] + res
            else:
                out[ok] = res
    return SymTensor(dirs, p, out)


def sym_trace_1x1(A):
    # A has dirs (+1, +1, -1, -1): sum_{i,j} A_{i,j,i,j}
    s = 0.0
    for (q0, q1, q2, q3), v in A.blocks.items():
        if q0 == q2 and q1 == q3:
            s += np.einsum("ijij->", v)
    return s


def sym_trM2(A):
    # sum_{i,j,k,l} A_{i,j,k,l} A_{k,l,i,j}
    s = 0.0
    for (q0, q1, q2, q3), v in A.blocks.items():
        w = A.blocks.get((q2, q3, q0, q1))
        if w is not None:
            s += np.einsum("ijkl,klij->", v, w)
    return s


def sym_trg(A1, A2, log_fact, chi, cg_eps=0.0):
    # A1 split([0,1], [2,3]) -> B1(0,1,m:-1), B2(m:+1,2,3)
    B1, B2, err1, k1 = A1.svd_split([0, 1], [2, 3], chi=chi, eps=cg_eps, absorb_sqrt=True)
    # A2 split([2,1], [0,3]) -> C1(2,1,n:-1), C2(n:+1,0,3)
    C1, C2, err2, k2 = A2.svd_split([2, 1], [0, 3], chi=chi, eps=cg_eps, absorb_sqrt=True)
    # The two halves carry legs (m, l, n, l) and (r, m, r, n).
    # Connect each left leg to its neighboring right leg. The new tensor
    # again has directions (+1,+1,-1,-1).
    L = _contract_two(B2, C2, [1], [1])
    R = _contract_two(B1, C1, [0], [0])
    A_raw = _contract_two(L, R, [1, 3], [2, 0])
    # A_raw legs: (L0=-1, L2=-2, R1=-3, R3=-4)
    return A_raw, 2.0 * log_fact, max(err1, err2), max(k1, k2)


def _sym_envspec(A1, A2, where):
    """Plaquette environment. Pair each site tensor with its conjugate.
    Rotate the four corners so the open bond lies at the requested leg.
    """
    A1c = A1.conj()
    A2c = A2.conj()
    # Contract (0, 3) of A1 and A1* -> (1, 2, 1*, 2*) -> transpose to (1, 1*, 2, 2*)
    SW = _contract_two(A1, A1c, [0, 3], [0, 3]).transpose((0, 2, 1, 3))
    NW = _contract_two(A2, A2c, [0, 1], [0, 1]).transpose((0, 2, 1, 3))
    NE = _contract_two(A1, A1c, [1, 2], [1, 2]).transpose((1, 3, 0, 2))
    SE = _contract_two(A2, A2c, [2, 3], [2, 3]).transpose((0, 2, 1, 3))
    if where == "S":
        n0, n1, n2, n3 = SW, NW, NE, SE
    elif where == "W":
        n0, n1, n2, n3 = NW, NE, SE, SW
    elif where == "N":
        n0, n1, n2, n3 = NE, SE, SW, NW
    elif where == "E":
        n0, n1, n2, n3 = SE, SW, NW, NE
    # E = ncon((n0,n1,n2,n3), ([1,2,-1,-11],[3,4,1,2],[5,6,3,4],[-2,-12,5,6]))
    t = _contract_two(n1, n0, [2, 3], [0, 1])      # (3,4,-1,-11)
    t = _contract_two(n2, t, [2, 3], [0, 1])       # (5,6,-1,-11)
    E = _contract_two(n3, t, [2, 3], [0, 1])       # (-2,-12,-1,-11)
    E = E.transpose((2, 0, 3, 1))                  # (-1,-2,-11,-12)
    # Hermitian eigendecomposition grouped by Q = canon(d0*q0 + d1*q1, p)
    p = E.p
    d0, d1 = E.dirs[0], E.dirs[1]
    groups = defaultdict(dict)
    for qs, arr in E.blocks.items():
        q01 = (qs[0], qs[1])
        Q = _canon(d0 * qs[0] + d1 * qs[1], p)
        groups[Q][q01] = arr.shape[0] * arr.shape[1]

    # Only the zero-charge eigenvectors enter the trace and the
    # block-diagonal filter. The normalization uses all eigenvalues.
    S_sum = 0.0
    U0_blocks = {}
    S0 = None
    for Q in sorted(groups.keys()):
        keys = sorted(groups[Q].keys())
        off = {}
        pos = 0
        for k in keys:
            dd = groups[Q][k]
            off[k] = (pos, pos + dd)
            pos += dd
        dtype = np.float64
        for qs, arr in E.blocks.items():
            if np.iscomplexobj(arr):
                dtype = np.complex128
                break
        mat = np.zeros((pos, pos), dtype=dtype)
        for qs, arr in E.blocks.items():
            ql = (qs[0], qs[1])
            if _canon(d0 * qs[0] + d1 * qs[1], p) != Q:
                continue
            qr = (qs[2], qs[3])
            r0, r1 = off[ql]
            c0, c1 = off[qr]
            mat[r0:r1, c0:c1] = arr.reshape(r1 - r0, c1 - c0)
        mat = 0.5 * (mat + mat.conj().T)
        if Q == 0:
            vals, vecs = np.linalg.eigh(mat)
            s_q = np.sqrt(np.abs(vals))
            S_sum += float(np.sum(s_q))
            S0 = s_q
            U0_blocks = (keys, off, vecs, E.qdims[0], E.qdims[1])
        else:
            vals = np.linalg.eigvalsh(mat)
            S_sum += float(np.sum(np.sqrt(np.abs(vals))))
    return U0_blocks, S0, S_sum, d0, d1


def _sym_optimize_rp(U0_dict, S0, gilt_eps, depth=0, max_depth=30):
    """U0_dict: {q: ndarray(dq, dq, n_modes)} since Q==0 => q0==q1==q (d0 + d1 == 0)."""
    # t[k] = sum_q trace(U0_dict[q][:, :, k])
    n_k = len(S0)
    t = np.zeros(n_k, dtype=next(iter(U0_dict.values())).dtype)
    for q, uq in U0_dict.items():
        t += np.einsum("iik->k", uq)
    if gilt_eps != 0:
        ratio = S0 / gilt_eps
        weight = (ratio ** 2) / (1.0 + ratio ** 2)
        tp = t * weight
    else:
        tp = t
    Rp_dict = {}
    for q, uq in U0_dict.items():
        Rp_dict[q] = np.einsum("ijk,k->ij", uq.conj(), tp)

    spliteps = gilt_eps * 1e-3
    # SVD per q block
    svds = {}
    s_max = 0.0
    for q, rq in Rp_dict.items():
        u, s, vh = np.linalg.svd(rq, full_matrices=False)
        svds[q] = (u, s, vh)
        if len(s) > 0:
            s_max = max(s_max, float(s[0]))
    thresh = spliteps * max(1.0, s_max)
    all_kept = []
    svds_tr = {}
    for q, (u, s, vh) in svds.items():
        keep = s > thresh
        if np.any(keep):
            svds_tr[q] = (u[:, keep], s[keep], vh[keep, :])
            all_kept.append(s[keep])
    if not all_kept:
        return Rp_dict
    max_dev = max(float(np.max(np.abs(sk - 1.0))) for sk in all_kept)
    if max_dev >= 1e-2 and depth < max_depth:
        # Build UuvsS matrix stacked over q
        us_d, vs_d = {}, {}
        rows = []
        meta = []
        for q, (u, s, vh) in svds_tr.items():
            ss = np.sqrt(s)
            us = u * ss[None, :]
            vs = vh * ss[:, None]
            us_d[q] = us
            vs_d[q] = vs
            # Uuvs_q = einsum("ijk,ia,bj->abk", U0_dict[q], us, vs)
            uq_new = np.einsum("ijk,ia,bj->abk", U0_dict[q], us, vs, optimize=True)
            uq_new = uq_new * S0[None, None, :]
            d_new = uq_new.shape[0]
            rows.append(uq_new.reshape(d_new * d_new, n_k))
            meta.append((q, d_new))
        M = np.vstack(rows)
        Uin, Sin, _ = np.linalg.svd(M, full_matrices=False)
        ssum = float(np.sum(Sin))
        if ssum > 0:
            Sinner = Sin / ssum
            Uin_dict = {}
            pos = 0
            for q, d_new in meta:
                Uin_dict[q] = Uin[pos:pos + d_new * d_new, :].reshape(d_new, d_new, len(Sin))
                pos += d_new * d_new
            Rp_in = _sym_optimize_rp(Uin_dict, Sinner, gilt_eps, depth + 1, max_depth)
            Rp_new = {}
            for q, (u, s, vh) in svds_tr.items():
                if q in Rp_in:
                    Rp_new[q] = us_d[q] @ Rp_in[q] @ vs_d[q]
            return Rp_new
    return Rp_dict


def _apply_rp_dict(A1, A2, Rp1, Rp2, where):
    """Apply block-diagonal matrices Rp1[q] and Rp2[q] to A1 and A2.
    Equivalent dense contractions for each orientation:
      S: A1 = einsum("abce,cd->abde", A1, Rp1) [leg 2 of A1], A2 = einsum("abcd,ea->ebcd", A2, Rp2) [leg 0 of A2]
      W: A2 = einsum("abcd,de->abce", A2, Rp1) [leg 3 of A2], A1 = einsum("abcd,eb->aecd", A1, Rp2) [leg 1 of A1]
      N: A1 = einsum("abcd,ae->ebcd", A1, Rp1) [leg 0 of A1], A2 = einsum("abcd,ec->abed", A2, Rp2) [leg 2 of A2]
      E: A2 = einsum("abcd,be->aecd", A2, Rp1) [leg 1 of A2], A1 = einsum("abcd,ed->abce", A1, Rp2) [leg 3 of A1]
    """
    def _mul_leg(T, leg, mat_dict, right_contract=True):
        # right_contract=True: T[..., i, ...] * M[i, j] -> T[..., j, ...]
        # right_contract=False: T[..., i, ...] * M[j, i] -> T[..., j, ...]
        new_blocks = {}
        new_qdims = [dict(d) for d in T.qdims]
        new_qdims[leg] = {}
        for qs, arr in T.blocks.items():
            q = qs[leg]
            M = mat_dict.get(q)
            if M is None or M.shape[0] == 0 or M.shape[1] == 0:
                continue
            if right_contract:
                res = np.tensordot(arr, M, axes=([leg], [0]))
                # moved leg goes to end; move back to `leg`
                res = np.moveaxis(res, -1, leg)
            else:
                res = np.tensordot(arr, M, axes=([leg], [1]))
                res = np.moveaxis(res, -1, leg)
            new_blocks[qs] = res
            new_qdims[leg][q] = res.shape[leg]
        return SymTensor(T.dirs, T.p, new_blocks, new_qdims)

    if where == "S":
        return _mul_leg(A1, 2, Rp1, True), _mul_leg(A2, 0, Rp2, False)
    elif where == "W":
        return _mul_leg(A1, 1, Rp2, False), _mul_leg(A2, 3, Rp1, True)
    elif where == "N":
        return _mul_leg(A1, 0, Rp1, True), _mul_leg(A2, 2, Rp2, False)
    elif where == "E":
        return _mul_leg(A1, 3, Rp2, False), _mul_leg(A2, 1, Rp1, True)


def sym_gilt_plaq(A1, A2, gilt_eps):
    done_legs = {k: False for k in "SNEW"}
    idx = 0
    while idx < 40:
        leg = "SNEW"[idx % 4]
        idx += 1
        (keys, off, vecs, qd0, qd1), S0, S_sum, d0, d1 = _sym_envspec(A1, A2, leg)
        if S_sum == 0:
            break
        S0_n = S0 / S_sum
        U0_dict = {}
        for (q0, q1) in keys:
            assert q0 == q1, f"Expected q0==q1 in Q=0 block, got {(q0, q1)}"
            r0, r1 = off[(q0, q1)]
            dq = qd0[q0]
            U0_dict[q0] = vecs[r0:r1, :].reshape(dq, dq, len(S0))
        Rp_dict = _sym_optimize_rp(U0_dict, S0_n, gilt_eps)
        spliteps = gilt_eps * 1e-3
        Rp1, Rp2 = {}, {}
        s_max = 0.0
        tmp_s = {}
        for q, rq in Rp_dict.items():
            u, s, vh = np.linalg.svd(rq, full_matrices=False)
            tmp_s[q] = (u, s, vh)
            if len(s) > 0:
                s_max = max(s_max, float(s[0]))
        thresh = spliteps * max(1.0, s_max)
        max_dev = 0.0
        for q, (u, s, vh) in tmp_s.items():
            keep = s > thresh
            if np.any(keep):
                sk = s[keep]
                max_dev = max(max_dev, float(np.max(np.abs(sk - 1.0))))
                ss = np.sqrt(sk)
                Rp1[q] = u[:, keep] * ss[None, :]
                Rp2[q] = vh[keep, :] * ss[:, None]
        A1, A2 = _apply_rp_dict(A1, A2, Rp1, Rp2, leg)
        done_legs[leg] = (max_dev < 1e-2)
        if all(done_legs.values()):
            break
    return A1, A2


def sym_gilttnr_step(A, log_fact, chi, gilt_eps=6e-5, cg_eps=0.0):
    m = A.norm()
    if m != 0:
        A = A.scale(1.0 / m)
        log_fact += np.log(m)
    if gilt_eps >= 0:
        A1, A2 = sym_gilt_plaq(A, A, gilt_eps)
    else:
        A1, A2 = A, A
    A, log_fact, e1, k1 = sym_trg(A1, A2, log_fact, chi, cg_eps)
    A, log_fact, e2, k2 = sym_trg(A, A, log_fact, chi, cg_eps)
    # Restore orientation after two 45-degree rotations. Under the
    # permutation (3,0,1,2), the arrows become (-,+,+,-). Reverse both
    # vertical legs and their charges to return to (+,+,-,-) without
    # changing charge conservation or the bond match.
    p = A.p
    At = A.transpose((3, 0, 1, 2))
    new_blocks = {(_canon(-k[0], p), k[1], _canon(-k[2], p), k[3]): v for k, v in At.blocks.items()}
    A_out = SymTensor((+1, +1, -1, -1), p, new_blocks)
    return A_out, log_fact, max(e1, e2), max(k1, k2)


def sym_extract_cft(A, log_fact, beta, n_sites):
    """Return the two-site transfer spectrum by charge and translation parity.
    P swaps the two sites. Gap and central charge estimates are effective,
    since their conformal interpretation requires a scale-invariant regime.
    """
    p = A.p
    Z1 = sym_trace_1x1(A)
    logZ1 = np.log(np.abs(Z1)) + log_fact
    f = -logZ1 / (beta * n_sites)
    trM2 = sym_trM2(A)
    chi_inv = (Z1 ** 2) / trM2 if trM2 != 0 else np.nan

    # Contract A(p, r1, q, l1) * A(q, r2, p, l2) -> T2(r1, l1, r2, l2) -> (r1, r2, l1, l2)
    # Each contracted leg is paired with one of opposite direction.
    T2 = _contract_two(A, A, [0, 2], [2, 0]).transpose((0, 2, 1, 3))
    # T2 has dirs (+1, +1, -1, -1) = (r1, r2, l1, l2)
    # Group by Q = canon(r1 + r2, p)
    groups = defaultdict(dict)
    for qs, arr in T2.blocks.items():
        qr = (qs[0], qs[1])
        Q = _canon(qs[0] + qs[1], p)
        groups[Q][qr] = arr.shape[0] * arr.shape[1]

    sector_eigs = {}
    all_eigs = []
    Z22 = 0.0
    for Q in sorted(groups.keys()):
        # Project onto the symmetric and antisymmetric swap subspaces.
        keys = sorted(groups[Q].keys())
        off = {}
        pos = 0
        for k in keys:
            dd = groups[Q][k]
            off[k] = (pos, pos + dd)
            pos += dd
        dtype = np.float64
        for qs, arr in T2.blocks.items():
            if np.iscomplexobj(arr):
                dtype = np.complex128
                break
        M = np.zeros((pos, pos), dtype=dtype)
        for qs, arr in T2.blocks.items():
            qr = (qs[0], qs[1])
            if _canon(qs[0] + qs[1], p) != Q:
                continue
            ql = (qs[2], qs[3])
            r0, r1 = off[qr]
            c0, c1 = off[ql]
            M[r0:r1, c0:c1] = arr.reshape(r1 - r0, c1 - c0)
        # Build swap matrix P_swap: (r1, r2) -> (r2, r1)
        # Separate into symmetric/antisymmetric bases cleanly
        used = set()
        even_cols = []
        odd_cols = []
        for (q0, q1) in keys:
            if (q0, q1) in used:
                continue
            r0, r1 = off[(q0, q1)]
            d0 = T2.qdims[0][q0]
            d1 = T2.qdims[1][q1]
            if q0 == q1:
                used.add((q0, q1))
                for i in range(d0):
                    v = np.zeros(pos)
                    v[r0 + i * d0 + i] = 1.0
                    even_cols.append(v)
                    for j in range(i + 1, d0):
                        vp = np.zeros(pos)
                        vp[r0 + i * d0 + j] = 1.0 / np.sqrt(2.0)
                        vp[r0 + j * d0 + i] = 1.0 / np.sqrt(2.0)
                        even_cols.append(vp)
                        vm = np.zeros(pos)
                        vm[r0 + i * d0 + j] = 1.0 / np.sqrt(2.0)
                        vm[r0 + j * d0 + i] = -1.0 / np.sqrt(2.0)
                        odd_cols.append(vm)
            else:
                used.add((q0, q1))
                used.add((q1, q0))
                s0, s1 = off[(q1, q0)]
                for i in range(d0):
                    for j in range(d1):
                        vp = np.zeros(pos)
                        vp[r0 + i * d1 + j] = 1.0 / np.sqrt(2.0)
                        vp[s0 + j * d0 + i] = 1.0 / np.sqrt(2.0)
                        even_cols.append(vp)
                        vm = np.zeros(pos)
                        vm[r0 + i * d1 + j] = 1.0 / np.sqrt(2.0)
                        vm[s0 + j * d0 + i] = -1.0 / np.sqrt(2.0)
                        odd_cols.append(vm)
        for par, cols in ((+1, even_cols), (-1, odd_cols)):
            if not cols:
                continue
            B = np.column_stack(cols)
            Mp = B.T @ M @ B
            ev = np.linalg.eigvals(Mp)
            Z22 += np.sum(ev ** 2).real
            sector_eigs[(Q, par)] = ev
            for e in ev:
                all_eigs.append((abs(e), e, Q, par))

    # Note: for U(1) (p==0), map Q directly; for Z_p, map Q in (p/2, p) to Q-p for readability
    def pretty_q(Q):
        if p > 0 and Q > p // 2:
            return Q - p
        return Q

    all_eigs.sort(key=lambda x: -x[0])
    lam0 = all_eigs[0][0]
    log_alpha = (1.0 / 3.0) * (np.log(np.abs(Z22)) - np.log(np.abs(Z1)))
    c = (12.0 / np.pi) * (np.log(lam0) - 2.0 * log_alpha)

    spec = []
    for ae, ev, Q, par in all_eigs[:40]:
        delta = -(1.0 / np.pi) * np.log(max(ae, 1e-300) / lam0)
        spec.append((delta, pretty_q(Q), par, ev.real / lam0, ev.imag / lam0))

    # Also compute charge-0, charge-1, charge-2 lowest dimensions directly
    q_low = {}
    for (Q, par), evs in sector_eigs.items():
        pq = pretty_q(Q)
        abs_ev = np.sort(np.abs(evs))[::-1]
        ds = [float(-(1.0 / np.pi) * np.log(max(x, 1e-300) / lam0)) for x in abs_ev[:6]]
        q_low[(pq, par)] = ds

    return f, c, chi_inv, spec, q_low


def build_diluted_clock_sym(beta, mu, p, phantom=True):
    """Exact Z_p-symmetric initial tensor for diluted p-state clock model."""
    ang = 2.0 * np.pi * np.arange(p) / p
    w = np.exp(beta * np.cos(ang))
    c = np.fft.fft(w).real / p
    assert np.all(c > 0), f"Non-positive c_q: {c}"
    W0 = np.array([[1.0, 1.0], [1.0, c[0]]])
    ev, evec = np.linalg.eigh(W0)
    ev = np.maximum(ev, 0.0)
    M0 = evec * np.sqrt(ev)[None, :]  # M0[eta, a]
    m_occ = {0: M0[1, :]}
    for q in range(1, p):
        m_occ[q] = np.array([np.sqrt(c[q])])
    m_emp = {0: M0[0, :]}
    emp_w = float(p) if phantom else 1.0
    occ_w = float(p) * np.exp(beta * mu)

    blocks = {}
    for q0 in range(p):
        for q1 in range(p):
            for q2 in range(p):
                q3 = (q0 + q1 - q2) % p
                v = occ_w * np.einsum("i,j,k,l->ijkl", m_occ[q0], m_occ[q1], m_occ[q2], m_occ[q3])
                if q0 == 0 and q1 == 0 and q2 == 0 and q3 == 0:
                    v = v + emp_w * np.einsum("i,j,k,l->ijkl", m_emp[0], m_emp[0], m_emp[0], m_emp[0])
                blocks[(q0, q1, q2, q3)] = v
    return SymTensor((+1, +1, -1, -1), p, blocks)


def build_diluted_xy_sym(beta, mu, n_max=10):
    """U(1) tensor with Fourier modes |q| <= n_max and normalized angles.
    The empty-site integral is one. For an occupied site, take the
    weight exp(beta*mu) and use Bessel coefficients on the bonds.
    """
    c0 = float(sp.i0(beta))
    W0 = np.array([[1.0, 1.0], [1.0, c0]])
    ev, evec = np.linalg.eigh(W0)
    ev = np.maximum(ev, 0.0)
    M0 = evec * np.sqrt(ev)[None, :]
    m_occ = {0: M0[1, :]}
    for q in range(1, n_max + 1):
        val = np.sqrt(float(sp.iv(q, beta)))
        m_occ[q] = np.array([val])
        m_occ[-q] = np.array([val])
    m_emp = {0: M0[0, :]}
    occ_w = np.exp(beta * mu)
    emp_w = 1.0
    blocks = {}
    rng = range(-n_max, n_max + 1)
    for q0 in rng:
        for q1 in rng:
            for q2 in rng:
                q3 = q0 + q1 - q2
                if abs(q3) > n_max:
                    continue
                v = occ_w * np.einsum("i,j,k,l->ijkl", m_occ[q0], m_occ[q1], m_occ[q2], m_occ[q3])
                if q0 == 0 and q1 == 0 and q2 == 0 and q3 == 0:
                    v = v + emp_w * np.einsum("i,j,k,l->ijkl", m_emp[0], m_emp[0], m_emp[0], m_emp[0])
                blocks[(q0, q1, q2, q3)] = v
    return SymTensor((+1, +1, -1, -1), 0, blocks)


def build_blume_capel_sym(beta, D):
    """Z_2-symmetric Blume-Capel tensor: H = -sum s_i s_j + D sum s_i^2, s in {-1, 0, +1}."""
    # Even and odd combinations of the two occupied states have
    # charges zero and one. The empty state has charge zero.
    W0 = np.array([[1.0, np.sqrt(2.0)], [np.sqrt(2.0), 2.0 * np.cosh(beta)]])
    ev, evec = np.linalg.eigh(W0)
    M0 = evec * np.sqrt(np.maximum(ev, 0.0))[None, :]
    m_occ = {0: M0[1, :], 1: np.array([np.sqrt(2.0 * np.sinh(beta))])}
    m_emp = {0: M0[0, :]}
    # Each occupied spin contributes 1/sqrt(2) on each of four legs.
    # Summing the two allowed signs gives a factor of 1/2 on even blocks.
    w_occ = 0.5 * np.exp(-beta * D)
    blocks = {}
    for q0 in (0, 1):
        for q1 in (0, 1):
            for q2 in (0, 1):
                q3 = (q0 + q1 - q2) % 2
                v = w_occ * np.einsum("i,j,k,l->ijkl", m_occ[q0], m_occ[q1], m_occ[q2], m_occ[q3])
                if q0 == 0 and q1 == 0 and q2 == 0 and q3 == 0:
                    v = v + np.einsum("i,j,k,l->ijkl", m_emp[0], m_emp[0], m_emp[0], m_emp[0])
                blocks[(q0, q1, q2, q3)] = v
    return SymTensor((+1, +1, -1, -1), 2, blocks)


def run_sym_tnr(A0, beta, chi, gilt_eps=6e-5, max_iter=12, label="", verbose=True, stop_trivial=True):
    A = A0.copy()
    log_fact = 0.0
    rows = []
    t0 = time.time()
    for it in range(1, max_iter + 1):
        A, log_fact, err, kept = sym_gilttnr_step(A, log_fact, chi=chi, gilt_eps=gilt_eps)
        f, c, chi_inv, spec, q_low = sym_extract_cft(A, log_fact, beta, 4 ** it)
        rows.append({"it": it, "L": 2 ** it, "f": f, "c": c, "chi_inv": chi_inv,
                     "err": err, "kept": kept, "spec": spec, "q_low": q_low})
        if verbose:
            q0e = q_low.get((0, +1), [])[:3]
            q0o = q_low.get((0, -1), [])[:2]
            q1e = q_low.get((1, +1), [])[:2]
            q2e = q_low.get((2, +1), [])[:2]
            fmt = lambda xs: ",".join(f"{x:.4f}" for x in xs)
            print(f"[{label}] it={it:2d} L={2**it:4d} k={kept:2d} c={c:6.3f} chi={chi_inv:5.3f} "
                  f"q0+=[{fmt(q0e)}] q0-=[{fmt(q0o)}] q1+=[{fmt(q1e)}] q2+=[{fmt(q2e)}] "
                  f"err={err:.1e} ({time.time()-t0:.1f}s)", flush=True)
        if stop_trivial and it >= 5 and (abs(chi_inv - 1.0) < 1e-4 or (A.p > 0 and abs(chi_inv - A.p) < 1e-4)):
            if abs(c) < 1e-3:
                break
    return rows


if __name__ == "__main__":
    # A stand-alone example using only the shipped implementation.
    beta = 1.0 / 0.60858
    run_sym_tnr(build_blume_capel_sym(beta, 1.96582), beta, chi=24,
                max_iter=3, label="Blume-Capel")
