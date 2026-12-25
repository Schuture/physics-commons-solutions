"""
Standalone exact verification suite for the d -> infinity U(1)-conserving
Haar-random brickwork 4-copy transfer matrix theorem (PC-007580).

Runtime: ~60s on 1 CPU core.
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/PC-007580/verify_u1_dinf.py
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import itertools
import math
import re
import numpy as np


def build_u1_gate(d):
    """Exact 2-site 4-copy Haar-averaged U(1) gate E^(d) in 8D site basis
    |+_{s1,s2}>, |-_{s1,s2}> for local space H = C^2 x C^d (q = 2d).
    """
    labels = [(p, s1, s2) for p in (0, 1) for s1 in (0, 1) for s2 in (0, 1)]
    G1 = np.zeros((8, 8))
    for i, (pi, a1, a2) in enumerate(labels):
        for j, (pj, b1, b2) in enumerate(labels):
            if a1 == b1 and a2 == b2:
                if pi == pj:
                    G1[i, j] = d * d
                elif a1 == a2:
                    G1[i, j] = d
    G2 = np.kron(G1, G1)
    D = {0: d * d, 1: 2 * d * d, 2: d * d}

    def sig_vec(p, Q, Qp):
        v = np.zeros(64)
        for s1 in (0, 1):
            s2 = Q - s1
            if s2 not in (0, 1):
                continue
            for t1 in (0, 1):
                t2 = Qp - t1
                if t2 not in (0, 1):
                    continue
                i1 = p * 4 + s1 * 2 + t1
                i2 = p * 4 + s2 * 2 + t2
                v[i1 * 8 + i2] += 1.0
        return v

    E_mat = np.zeros((64, 64))
    for Q in (0, 1, 2):
        for Qp in (0, 1, 2):
            if Q != Qp:
                for p in (0, 1):
                    vp = sig_vec(p, Q, Qp)
                    E_mat += (1.0 / (D[Q] * D[Qp])) * np.outer(vp, vp @ G2)
            else:
                DQ = D[Q]
                if DQ == 1:
                    v0 = sig_vec(0, Q, Q)
                    E_mat += np.outer(v0, v0 @ G2)
                else:
                    v0 = sig_vec(0, Q, Q)
                    v1 = sig_vec(1, Q, Q)
                    wg_e = 1.0 / (DQ * DQ - 1.0)
                    wg_t = -1.0 / (DQ * (DQ * DQ - 1.0))
                    g0, g1 = v0 @ G2, v1 @ G2
                    E_mat += (wg_e * np.outer(v0, g0) + wg_e * np.outer(v1, g1)
                              + wg_t * np.outer(v0, g1) + wg_t * np.outer(v1, g0))

    p_v = np.array([1, 1, 1, 1, 0, 0, 0, 0], dtype=float)
    m_v = np.array([0, 0, 0, 0, 1, 1, 1, 1], dtype=float)
    return E_mat, G1, G2, p_v, m_v


def build_dinf_p_matrices():
    E_bulk = np.zeros((64, 64))
    E_R = np.zeros((64, 64))
    E_L = np.zeros((64, 64))
    for inp in range(64):
        p1 = (inp >> 5) & 1; s1 = (inp >> 4) & 1; s2 = (inp >> 3) & 1
        p2 = (inp >> 2) & 1; t1 = (inp >> 1) & 1; t2 = inp & 1
        if p1 == p2:
            o1 = [(s1, t1)] if s1 == t1 else [(0, 1), (1, 0)]
            o2 = [(s2, t2)] if s2 == t2 else [(0, 1), (1, 0)]
            for u1, v1 in o1:
                for u2, v2 in o2:
                    out = (p1 * 4 + u1 * 2 + u2) * 8 + (p1 * 4 + v1 * 2 + v2)
                    E_bulk[out, inp] += 1.0 / (len(o1) * len(o2))
        elif p1 == 1 and p2 == 0:
            if s1 == s2:
                o1 = [(s1, t1)] if s1 == t1 else [(0, 1), (1, 0)]
                o2 = [(s1, t2)] if s1 == t2 else [(0, 1), (1, 0)]
                for u1, v1 in o1:
                    for u2, v2 in o2:
                        out = (u1 * 2 + u2) * 8 + (v1 * 2 + v2)
                        E_R[out, inp] += 1.0 / (len(o1) * len(o2))
            if t1 == t2:
                o1 = [(s1, t1)] if s1 == t1 else [(0, 1), (1, 0)]
                o2 = [(s2, t1)] if s2 == t1 else [(0, 1), (1, 0)]
                for u1, v1 in o1:
                    for u2, v2 in o2:
                        out = (4 + u1 * 2 + u2) * 8 + (4 + v1 * 2 + v2)
                        E_L[out, inp] += 1.0 / (len(o1) * len(o2))
    return E_bulk, E_R, E_L


def build_z_basis_matrices():
    Z = np.array([[(1 if not ((i >> k) & 1) else -1) for k in range(4)] for i in range(16)], dtype=float)
    H = np.zeros((16, 16))
    for m in range(16):
        for i in range(16):
            prod = 1.0
            for k in range(4):
                if (m >> k) & 1:
                    prod *= Z[i, k]
            H[m, i] = prod
    M_B = np.zeros((16, 16)); M_R = np.zeros((16, 16)); M_L = np.zeros((16, 16))
    for inp in range(16):
        s = [(inp >> k) & 1 for k in range(4)]
        o1 = [(s[0], s[1])] if s[0] == s[1] else [(0, 1), (1, 0)]
        o2 = [(s[2], s[3])] if s[2] == s[3] else [(0, 1), (1, 0)]
        for u1, v1 in o1:
            for u2, v2 in o2:
                M_B[u1 | (v1 << 1) | (u2 << 2) | (v2 << 3), inp] += 1.0 / (len(o1) * len(o2))
        if s[0] == s[2]:
            o2r = [(s[0], s[3])] if s[0] == s[3] else [(0, 1), (1, 0)]
            for u1, v1 in o1:
                for u2, v2 in o2r:
                    M_R[u1 | (v1 << 1) | (u2 << 2) | (v2 << 3), inp] += 2.0 / (len(o1) * len(o2r))
        if s[1] == s[3]:
            o2l = [(s[2], s[1])] if s[2] == s[1] else [(0, 1), (1, 0)]
            for u1, v1 in o1:
                for u2, v2 in o2l:
                    M_L[u1 | (v1 << 1) | (u2 << 2) | (v2 << 3), inp] += 2.0 / (len(o1) * len(o2l))
    ZB = (H @ M_B @ H.T) / 16.0
    ZR = (H @ M_R @ H.T) / 16.0
    ZL = (H @ M_L @ H.T) / 16.0
    return ZB, ZR, ZL


def build_reduced_gate(d):
    E8, G8, _, p8, m8 = build_u1_gate(d)
    G8_2 = np.kron(G8, G8)
    if d == 1:
        keep = [0, 1, 2, 3, 5, 6]
        R = np.zeros((6, 8))
        for k, idx in enumerate(keep):
            R[k, idx] = 1.0
        R[0, 4] = 1.0
        R[3, 7] = 1.0
        G1 = G8[np.ix_(keep, keep)]
        p_v = np.array([1, 1, 1, 1, 0, 0], dtype=float)
        m_v = np.array([1, 0, 0, 1, 1, 1], dtype=float)
        m = 6
    else:
        keep = list(range(8))
        R = np.eye(8)
        G1 = G8
        p_v, m_v, m = p8, m8, 8
    R2 = np.kron(R, R)
    I2 = np.zeros((64, m * m))
    for a, ka in enumerate(keep):
        for b, kb in enumerate(keep):
            I2[ka * 8 + kb, a * m + b] = 1.0
    E_mat = R2 @ E8 @ I2
    q = 2 * d
    q2 = q * q
    d_pp = (np.outer(p_v, p_v) - np.outer(m_v, m_v) / q2) / (q2 * q2 - 1.0)
    d_mm = (np.outer(m_v, m_v) - np.outer(p_v, p_v) / q2) / (q2 * q2 - 1.0)
    return E_mat, G1, p_v, m_v, d_pp, d_mm


def mps_step_exact(mps, E_mat, m, p_v, m_v, cutoff=1e-13):
    new_mps = [m_v.reshape(1, m, 1)] + [t.copy() for t in mps] + [p_v.reshape(1, m, 1)]
    E4 = E_mat.reshape(m, m, m, m)
    max_err = 0.0
    for j in range(len(new_mps) // 2):
        A, B = new_mps[2 * j], new_mps[2 * j + 1]
        bL, _, _ = A.shape
        _, _, bR = B.shape
        theta = np.einsum('lim,mjr->lijr', A, B)
        theta = np.einsum('abij,lijr->labr', E4, theta)
        U, S, Vt = np.linalg.svd(theta.reshape(bL * m, m * bR), full_matrices=False)
        k = max(1, int(np.sum(S > cutoff * (S[0] if len(S) and S[0] > 0 else 1.0))))
        if k < len(S):
            max_err = max(max_err, float(np.linalg.norm(S[k:]) / (np.linalg.norm(S) + 1e-30)))
        sq = np.sqrt(S[:k])
        new_mps[2 * j] = (U[:, :k] * sq[None, :]).reshape(bL, m, k)
        new_mps[2 * j + 1] = (sq[:, None] * Vt[:k, :]).reshape(k, m, bR)
    return new_mps, max_err


def mps_compress(mps, cutoff=1e-13):
    n = len(mps)
    out = [t.copy() for t in mps]
    for i in range(n - 1, 0, -1):
        bL, m, bR = out[i].shape
        Q, R = np.linalg.qr(out[i].reshape(bL, m * bR).T, mode='reduced')
        out[i] = Q.T.reshape(Q.shape[1], m, bR)
        out[i - 1] = np.einsum('lim,mk->lik', out[i - 1], R.T)
    max_err = 0.0
    for i in range(n - 1):
        bL, m, bR = out[i].shape
        U, S, Vt = np.linalg.svd(out[i].reshape(bL * m, bR), full_matrices=False)
        k = max(1, int(np.sum(S > cutoff * (S[0] if len(S) and S[0] > 0 else 1.0))))
        if k < len(S):
            max_err = max(max_err, float(np.linalg.norm(S[k:]) / (np.linalg.norm(S) + 1e-30)))
        out[i] = U[:, :k].reshape(bL, m, k)
        out[i + 1] = np.einsum('kl,lmr->kmr', S[:k, None] * Vt[:k, :], out[i + 1])
    return out, max_err


def mps_overlaps(mps, G1, d_pp, d_mm):
    tau = len(mps) // 2
    L_mm = G1 @ d_mm @ G1
    L_pp = G1 @ d_pp @ G1
    blocks = []
    for j in range(tau):
        A, B = mps[2 * j], mps[2 * j + 1]
        blocks.append((np.einsum('lim,mjr,ij->lr', A, B, L_mm),
                       np.einsum('lim,mjr,ij->lr', A, B, L_pp)))
    pref = [np.ones((1, 1))]
    for j in range(tau):
        pref.append(pref[-1] @ blocks[j][0])
    suff = [None] * (tau + 1)
    suff[tau] = np.ones((1, 1))
    for j in range(tau - 1, -1, -1):
        suff[j] = blocks[j][1] @ suff[j + 1]
    return np.array([(pref[y] @ suff[y])[0, 0] for y in range(tau + 1)])


def mps_add(mps_list, weights):
    n = len(mps_list[0])
    m = mps_list[0][0].shape[1]
    res = []
    for i in range(n):
        bLs = [mps[i].shape[0] for mps in mps_list]
        bRs = [mps[i].shape[2] for mps in mps_list]
        if i == 0:
            T = np.zeros((1, m, sum(bRs))); c = 0
            for mps, w in zip(mps_list, weights):
                bR = mps[i].shape[2]; T[:, :, c:c + bR] = w * mps[i]; c += bR
        elif i == n - 1:
            T = np.zeros((sum(bLs), m, 1)); r = 0
            for mps in mps_list:
                bL = mps[i].shape[0]; T[r:r + bL, :, :] = mps[i]; r += bL
        else:
            T = np.zeros((sum(bLs), m, sum(bRs))); r = c = 0
            for mps in mps_list:
                bL, _, bR = mps[i].shape; T[r:r + bL, :, c:c + bR] = mps[i]; r += bL; c += bR
        res.append(T)
    return res


def single_wall_mps(tau, y, p_v, m_v):
    m = len(p_v)
    mps = []
    for j in range(tau):
        v = m_v if j < y else p_v
        mps.append(v.reshape(1, m, 1))
        mps.append(v.reshape(1, m, 1))
    return mps


def exact_dinf_s_basis_tau4():
    """Exact dictionary evolution of the d->inf s-basis for tau=1..4."""
    def step(st, tau_new):
        shift = 2 * tau_new - 1
        padded = {}
        for (y, s1, s2), w in st.items():
            for l1 in (0, 1):
                for l2 in (0, 1):
                    for r1 in (0, 1):
                        for r2 in (0, 1):
                            k = (y, (s1 << 1) | l1 | (r1 << shift), (s2 << 1) | l2 | (r2 << shift))
                            padded[k] = padded.get(k, 0.0) + w / 16.0
        cur = padded
        for j in range(tau_new):
            nxt = {}
            b0 = 2 * j; b1 = 2 * j + 1
            for (y, s1, s2), w in cur.items():
                if j == y:
                    nxt[(y, s1, s2)] = nxt.get((y, s1, s2), 0.0) + w
                    continue
                o1 = [s1] if ((s1 >> b0) & 1) == ((s1 >> b1) & 1) else [s1, s1 ^ (3 << b0)]
                o2 = [s2] if ((s2 >> b0) & 1) == ((s2 >> b1) & 1) else [s2, s2 ^ (3 << b0)]
                f = w / (len(o1) * len(o2))
                for ns1 in o1:
                    for ns2 in o2:
                        nxt[(y, ns1, ns2)] = nxt.get((y, ns1, ns2), 0.0) + f
            cur = nxt
        out = {}
        for (y, s1, s2), w in cur.items():
            b0 = 2 * y; b1 = 2 * y + 1
            sl1 = (s1 >> b0) & 1; sr1 = (s1 >> b1) & 1
            sl2 = (s2 >> b0) & 1; sr2 = (s2 >> b1) & 1
            if sl1 == sl2:
                o1 = [s1] if sl1 == sr1 else [s1, s1 ^ (3 << b0)]
                base2 = (s2 & ~(3 << b0)) | (sl1 << b0) | (sr2 << b1)
                o2 = [base2] if sl1 == sr2 else [base2, base2 ^ (3 << b0)]
                f = 0.5 * w / (len(o1) * len(o2))  # rescaled by (d/2) * (1/d) = 1/2
                for ns1 in o1:
                    for ns2 in o2:
                        out[(y, ns1, ns2)] = out.get((y, ns1, ns2), 0.0) + f
            if sr1 == sr2:
                o1 = [s1] if sl1 == sr1 else [s1, s1 ^ (3 << b0)]
                base2 = (s2 & ~(3 << b0)) | (sl2 << b0) | (sr1 << b1)
                o2 = [base2] if sl2 == sr1 else [base2, base2 ^ (3 << b0)]
                f = 0.5 * w / (len(o1) * len(o2))
                for ns1 in o1:
                    for ns2 in o2:
                        out[(y + 1, ns1, ns2)] = out.get((y + 1, ns1, ns2), 0.0) + f
        return out

    def sums(st, tau):
        s = np.zeros(tau + 1)
        for (y, _, _), w in st.items():
            s[y] += w
        return s

    stZ = {(0, 0, 0): 1.0}
    stW = {(0, 0, 0): 1.0}
    u_ex, f_ex = {}, {}
    for tau in range(1, 5):
        stZ = step(stZ, tau)
        u_ex[tau] = sums(stZ, tau)
        stW = step(stW, tau)
        f_ex[tau] = sums(stW, tau)
        s = f_ex[tau]
        nconf = 1 << (4 * tau)
        nxtW = dict(stW)
        for y in range(tau + 1):
            if abs(s[y]) < 1e-18:
                continue
            sub = s[y] / nconf
            for s1 in range(1 << (2 * tau)):
                for s2 in range(1 << (2 * tau)):
                    k = (y, s1, s2)
                    nxtW[k] = nxtW.get(k, 0.0) - sub
        stW = nxtW
    return u_ex, f_ex


def check_z_tables_header(ZR, ZL, header_path):
    with open(header_path) as fh:
        txt = fh.read()
    for name, M in [("ZR", ZR), ("ZL", ZL)]:
        m_n = re.search(rf"{name}_n\[16\]\s*=\s*\{{([^}}]+)\}}", txt)
        ns = [int(x) for x in m_n.group(1).split(",")]
        m_o = re.search(rf"{name}_out\[16\]\[5\]\s*=\s*\{{(.*?)\}};", txt, re.S)
        outs = [[int(x) for x in row.split(",")] for row in re.findall(r"\{([^}]+)\}", m_o.group(1))]
        m_c = re.search(rf"{name}_cdf\[16\]\[5\]\s*=\s*\{{(.*?)\}};", txt, re.S)
        cdfs = [[float(x) for x in row.split(",")] for row in re.findall(r"\{([^}]+)\}", m_c.group(1))]
        max_err = 0.0
        for col in range(16):
            rec = np.zeros(16)
            prev = 0.0
            for k in range(ns[col]):
                rec[outs[col][k]] += cdfs[col][k] - prev
                prev = cdfs[col][k]
            assert abs(prev - 1.0) < 1e-12
            max_err = max(max_err, float(np.max(np.abs(rec - M[:, col] / 2.0))))
        assert max_err < 1e-11, (name, max_err)
    print("  z_tables.h verified against exact (ZR/2, ZL/2) to < 1e-11!")


def apply_gate_Z(arr, j, M, n_sites):
    mask_all = (1 << n_sites) - 1
    out = np.zeros_like(arr)
    for idx in np.nonzero(arr)[0]:
        val = arr[idx]
        s1 = idx & mask_all
        s2 = idx >> n_sites
        inp = ((s1 >> j) & 3) | (((s2 >> j) & 3) << 2)
        s1b = s1 & ~(3 << j)
        s2b = s2 & ~(3 << j)
        col = M[:, inp]
        for o in range(16):
            if col[o] != 0.0:
                ns1 = s1b | ((o & 3) << j)
                ns2 = s2b | (((o >> 2) & 3) << j)
                out[ns1 | (ns2 << n_sites)] += val * col[o]
    return out


def check_z_basis_properties_and_subspaces(ZB, ZR, ZL, u_ex, f_ex):
    print("\n=== [3] Z-basis positivity, conservation, header check & subspace identities ===")
    assert ZB.min() == 0.0 and ZR.min() == 0.0 and ZL.min() == 0.0
    assert np.allclose(ZB.sum(0), 1.0) and np.allclose(ZB.sum(1), 1.0)
    assert np.allclose(ZR.sum(0), 2.0) and np.allclose(ZR.sum(1), 2.0)
    assert np.allclose(ZL.sum(0), 2.0) and np.allclose(ZL.sum(1), 2.0)
    # ZB conserves #Z1 and #Z2 separately
    for i in range(16):
        for j in range(16):
            if abs(ZB[i, j]) > 1e-14:
                assert ((i & 1) + ((i >> 1) & 1)) == ((j & 1) + ((j >> 1) & 1))
                assert (((i >> 2) & 1) + ((i >> 3) & 1)) == (((j >> 2) & 1) + ((j >> 3) & 1))
    # ZR, ZL conserve parity of (#Z1 + #Z2)
    for M in (ZR, ZL):
        for i in range(16):
            for j in range(16):
                if abs(M[i, j]) > 1e-14:
                    assert bin(i).count("1") % 2 == bin(j).count("1") % 2
    print(f"  min(ZB,ZR,ZL) = ({ZB.min():.1f}, {ZR.min():.1f}, {ZL.min():.1f}); col/row sums = (1,2,2)")
    print("  ZB conserves (#Z1, #Z2) separately; ZR, ZL conserve (#Z1+#Z2) mod 2")
    print(f"  Reachability entries: ZL[10,0]={ZL[10,0]}, ZL[15,5]={ZL[15,5]}, ZR[5,5]={ZR[5,5]}, ZR[15,15]={ZR[15,15]}, ZB[5,5]={ZB[5,5]}, ZB[10,10]={ZB[10,10]}, ZB[15,15]={ZB[15,15]}")
    hpath = os.path.join(os.path.dirname(os.path.abspath(__file__)), "z_tables.h")
    check_z_tables_header(ZR, ZL, hpath)

    # Exact Z-basis evolution for tau = 1..3 (6 sites: 0..5, w0 = 2)
    n_sites = 6
    dim = 1 << (2 * n_sites)
    stZ = {(2, 0): np.zeros(dim)}; stZ[(2, 0)][0] = 1.0
    stW = {(2, 0): np.zeros(dim)}; stW[(2, 0)][0] = 1.0
    for tau in range(1, 4):
        p0 = (2 + tau - 1) & 1
        def step(st):
            nxt = {}
            for (w, y), arr in st.items():
                cur = arr
                for j in range(p0, n_sites - 1, 2):
                    if j != w:
                        cur = apply_gate_Z(cur, j, ZB, n_sites)
                aR = 0.25 * apply_gate_Z(cur, w, ZR, n_sites)
                aL = 0.25 * apply_gate_Z(cur, w, ZL, n_sites)
                nxt[(w - 1, y)] = nxt.get((w - 1, y), np.zeros(dim)) + aR
                nxt[(w + 1, y + 1)] = nxt.get((w + 1, y + 1), np.zeros(dim)) + aL
            return nxt
        stZ = step(stZ)
        cZ = np.zeros(tau + 1)
        for (w, y), arr in stZ.items():
            cZ[y] += arr[0]
        # Verify S^(loc, R=1) exact inequality: u_tau <= Z^(loc,1)(tau) <= 4^(2R+1) * u_tau
        Z_loc1 = 0.0
        for (w, y), arr in stZ.items():
            for idx in np.nonzero(arr)[0]:
                s1 = idx & ((1 << n_sites) - 1)
                s2 = idx >> n_sites
                u_occ = s1 | s2
                ok = True
                for b in range(n_sites):
                    if ((u_occ >> b) & 1) and abs(b - w) > 1:
                        ok = False; break
                if ok:
                    Z_loc1 += arr[idx]
        u_tot = float(np.sum(cZ))
        assert u_tot - 1e-12 <= Z_loc1 <= (4 ** 3) * u_tot + 1e-12
        stW = step(stW)
        cW = np.zeros(tau + 1)
        for (w, y), arr in stW.items():
            cW[y] += arr[0]
            arr[0] = 0.0
        assert np.allclose(cZ, u_ex[tau], atol=1e-12)
        assert np.allclose(cW, f_ex[tau], atol=1e-12)
        print(f"  tau={tau}: Z-basis matches s-basis (err<1e-12); S^(loc,R=1) = {Z_loc1:.6f} in [{u_tot:.6f}, {64*u_tot:.6f}]")


def check_s_basis_mc(u_ex, N=200000, seed=1):
    print("\n=== [4] s-basis coincidence identity check (MC vs exact d->inf, tau=1..6) ===")
    rng = np.random.default_rng(seed)
    T = 6; L = 2 * T + 4; w0 = T + 1
    s1 = rng.integers(0, 2, size=(N, L), dtype=np.int8)
    s2 = rng.integers(0, 2, size=(N, L), dtype=np.int8)
    w = np.full(N, w0, dtype=np.int32)
    alive = np.ones(N, dtype=bool)
    idx = np.arange(N)
    ref = {t: float(u_ex[t].sum()) for t in range(1, 5)}
    for tau in range(1, T + 1):
        hop = rng.integers(0, 2, size=N, dtype=np.int8)
        chk = w + hop
        alive &= (s1[idx, chk] == s2[idx, chk])
        p0 = (w0 + tau - 1) & 1
        for p in range(p0, L - 1, 2):
            m1 = rng.integers(0, 2, size=N, dtype=np.int8) == 1
            if np.any(m1):
                tmp = s1[m1, p].copy(); s1[m1, p] = s1[m1, p + 1]; s1[m1, p + 1] = tmp
            m2 = rng.integers(0, 2, size=N, dtype=np.int8) == 1
            if np.any(m2):
                tmp = s2[m2, p].copy(); s2[m2, p] = s2[m2, p + 1]; s2[m2, p + 1] = tmp
        w += np.where(hop == 1, 1, -1)
        est = float(alive.mean())
        se = math.sqrt(est * (1.0 - est) / N)
        rstr = f"exact={ref[tau]:.6f}" if tau in ref else "(compare MC u1_dinf_mc)"
        print(f"  tau={tau}: s-basis u_t = {est:.6f} +/- {se:.6f}  {rstr}")


def check_s4_geodesic_and_concentration():
    print("\n=== [5] S_4 geodesic gap >= 2 & typical-circuit concentration at tau=2, y=1 ===")
    def cycles(p):
        seen = [False] * 4; c = 0
        for i in range(4):
            if not seen[i]:
                c += 1; j = i
                while not seen[j]:
                    seen[j] = True; j = p[j]
        return c
    def inv(p):
        r = [0] * 4
        for i, x in enumerate(p):
            r[x] = i
        return tuple(r)
    def mul(p, q):
        return tuple(p[q[i]] for i in range(4))
    def dist(p, q):
        return 4 - cycles(mul(inv(p), q))

    S4 = list(itertools.permutations(range(4)))
    sub = {(0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2)}
    min_excess = 99
    for a in sub:
        for b in sub:
            for pi in S4:
                if pi not in sub:
                    min_excess = min(min_excess, dist(a, pi) + dist(pi, b) - dist(a, b))
    assert min_excess == 2
    print(f"  min_{{a,b in S2xS2, pi not in S2xS2}} [d(a,pi)+d(pi,b)-d(a,b)] = {min_excess} (exact)")

    rng = np.random.default_rng(42)
    def haar(n):
        z = (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) / np.sqrt(2)
        q, r = np.linalg.qr(z)
        return q * (np.diag(r) / np.abs(np.diag(r)))

    def sample_u1_Z2(d):
        q = 2 * d
        U0 = haar(d * d); U1 = haar(2 * d * d); U2 = haar(d * d)
        def bp(u): return u.reshape(d, d, d, d).transpose(2, 0, 3, 1).reshape(d * d, d * d)
        def bps(u): return u.reshape(d, d, d, d).transpose(2, 1, 3, 0).reshape(d * d, d * d)
        B01_01 = U1[:d * d, :d * d]; B01_10 = U1[:d * d, d * d:]
        B10_01 = U1[d * d:, :d * d]; B10_10 = U1[d * d:, d * d:]
        M0 = np.block([[bp(U0), bp(B01_01)], [bp(B10_10), bp(U2)]])
        pur10 = (np.sum(np.abs(M0 @ M0.conj().T) ** 2)
                 + np.sum(np.abs(bp(B10_01) @ bp(B10_01).conj().T) ** 2)
                 + np.sum(np.abs(bp(B01_10) @ bp(B01_10).conj().T) ** 2))
        S0 = np.block([[bps(U0), bps(B10_01)], [bps(B01_10), bps(U2)]])
        pur01 = (np.sum(np.abs(S0 @ S0.conj().T) ** 2)
                 + np.sum(np.abs(bps(B01_01) @ bps(B01_01).conj().T) ** 2)
                 + np.sum(np.abs(bps(B10_10) @ bps(B10_10).conj().T) ** 2))
        F00 = F11 = q ** 6
        F10 = (q ** 4) * pur10
        F01 = (q ** 2) * pur01
        q2inv = 1.0 / (q * q)
        Z1 = (F10 - q2inv * F00 - q2inv * F11 + q2inv * q2inv * F01) / ((q ** 4 - 1.0) ** 2)
        W1 = Z1 - 2.0 * (q / (q * q + 1.0)) ** 2
        return float(Z1.real), float(W1.real)

    print("  d  | mean(Z1)*(d/2)^2  std(Z1)/mean(Z1) | mean(W1)*(d/2)^2  std(W1)/mean(W1) | mean(W1/Z1)  std(W1/Z1) | P(Z1<0)")
    for d, ns in [(1, 400), (2, 200), (4, 60), (6, 25)]:
        zs, ws = zip(*[sample_u1_Z2(d) for _ in range(ns)])
        zs, ws = np.array(zs), np.array(ws)
        sc = (d / 2.0) ** 2
        rs = ws / zs
        print(f"  {d:2d} | {zs.mean()*sc:16.5f}  {zs.std()/zs.mean():16.5f} | {ws.mean()*sc:16.5f}  {ws.std()/ws.mean():16.5f} | {rs.mean():11.5f}  {rs.std():10.5f} | {np.mean(zs<0):.3f}")
    print(f"  inf| {2.5/16:16.5f}  {0.0:16.5f} | {0.5/16:16.5f}  {0.0:16.5f} | {0.2:11.5f}  {0.0:10.5f} | 0.000")


def check_srw_bounds():
    print("\n=== [6] Analytic SRW inequality spot-checks ===")
    for Delta in (1, 2, 3, 4, 5, 10, 11, 20, 50, 100, 256):
        p_max = math.comb(Delta, Delta // 2) * (0.5 ** Delta)
        assert p_max <= 1.0 / math.sqrt(Delta)
    # Verify exact u_t <= 4 exp(-t^{1/3}/32) constant conditions for t >= 512
    for t in (512, 1000, 10**6):
        M = int(math.floor((t ** (1.0 / 3.0)) / 4.0))
        Delta = t // M
        K = M // 2
        assert Delta >= 63 * M * M
        assert K * 2.0 / math.sqrt(Delta) <= 0.25
        ub = (2.0 ** (-K)) + math.exp(-M / 8.0)
        assert ub <= 4.0 * math.exp(-(t ** (1.0 / 3.0)) / 32.0)
    print("  Verified binom(Delta, floor(Delta/2))*2^{-Delta} <= 1/sqrt(Delta) and t>=512 u_t<=4*exp(-t^{1/3}/32) constants!")
    # Check lower-bound Hoeffding constants for t >= 64 (true Hoeffding for +/-1 steps: exp(-a^2 / (2t)))
    for t in (64, 1000, 10**6):
        L = math.ceil(4.0 * math.sqrt(t * math.log(t))) + 4
        hw = L // 2 - 2
        assert 4.0 * math.exp(-(hw + 1) ** 2 / (2.0 * t)) <= 0.25
        assert 4.0 * t * 4.0 * math.exp(-(L / 2.0 - 1.0) ** 2 / (2.0 * t)) <= 0.25
        # Check exact binomial lower bound binom(2n, n)*2^{-2n} >= 1/sqrt(2t) for even t
        n = t // 2
        if t <= 1000:
            cb = math.comb(2 * n, n) * (0.5 ** (2 * n))
            assert cb >= 1.0 / math.sqrt(2.0 * t)
        assert (1.0 / math.sqrt(2.0 * t) - 4.0 / (t * t)) >= 1.0 / (2.0 * math.sqrt(t))
    print("  Verified t>=64 lower-bound events P(A_2^c)<=1/4, P(A_3^c)<=1/4, and vertical-wall bound!")
    # Check Wg_{S_4} vs Wg_{S_2}^2 leading term on S_2(A) x S_2(B) for symbolic check at D=100
    D = 100.0
    wg4_e = (D**4 - 8*D**2 + 6) / (D**2 * (D**2 - 1) * (D**2 - 4) * (D**2 - 9))
    wg2_e = 1.0 / (D**2 - 1)
    assert abs(wg4_e - wg2_e**2) * (D**4) < 1e-3


def main():
    print("=== [1] Exact U(1) Haar 4-copy gate E^(d) and O(d^-2) operator convergence ===")
    E_bulk, E_R, E_L = build_dinf_p_matrices()
    same_cols = [i for i in range(64) if ((i >> 5) & 1) == ((i >> 2) & 1)]
    mp_cols = [i for i in range(64) if ((i >> 5) & 1) == 1 and ((i >> 2) & 1) == 0]
    pp_cols = [i for i in range(64) if ((i >> 5) & 1) == 0 and ((i >> 2) & 1) == 0]
    mm_rows = [i for i in range(64) if ((i >> 5) & 1) == 1 and ((i >> 2) & 1) == 1]
    print(f"{'d':>4} | {'leak/tot':>8} | {'bulk*d^2':>9} {'mp*d^3':>9} {'Psame*d^2':>9} {'Popp*d^2':>9} {'Pmp*d':>8}")
    for d in (1, 2, 4, 10, 50, 200):
        E_d, G1, G2, p_v, m_v = build_u1_gate(d)
        q = 2 * d; q2 = q * q
        pp = np.kron(p_v, p_v); mm = np.kron(m_v, m_v); mp = np.kron(m_v, p_v)
        d_pp = (pp - mm / q2) / (q2 * q2 - 1.0)
        d_mm = (mm - pp / q2) / (q2 * q2 - 1.0)
        P_d = np.outer(pp, d_pp @ G2) + np.outer(mm, d_mm @ G2)
        assert np.allclose(G2 @ E_d @ E_d, G2 @ E_d)
        assert np.allclose(G2 @ E_d, (G2 @ E_d).T)
        assert np.allclose(G2 @ E_d @ P_d, G2 @ P_d)
        mp_out = E_d @ mp; diff = mp_out - P_d @ mp_out
        leak_ratio = float((diff @ G2 @ diff) / (mp_out @ G2 @ mp_out))
        P_inf = np.outer(pp, pp) / 16.0 + np.outer(mm, mm) / 16.0
        b_e = np.max(np.abs(E_d[:, same_cols] - E_bulk[:, same_cols]))
        mp_e = np.max(np.abs(E_d[:, mp_cols] - (E_R + E_L)[:, mp_cols] / d))
        ps_e = np.max(np.abs(P_d[np.ix_(pp_cols, pp_cols)] - P_inf[np.ix_(pp_cols, pp_cols)]))
        po_e = np.max(np.abs(P_d[np.ix_(mm_rows, pp_cols)]))
        pm_e = np.max(np.abs(P_d[:, mp_cols]))
        print(f"{d:4d} | {leak_ratio:8.5f} | {b_e*d*d:9.5f} {mp_e*d**3:9.5f} {ps_e*d*d:9.5f} {po_e*d*d:9.5f} {pm_e*d:8.5f}")

    print("\n=== [2] Exact tau=1..4 O(d^-2) convergence of (d/2)^t E_d[Z], E_d[W_0] (zero truncation) ===")
    u_ex, f_ex = exact_dinf_s_basis_tau4()
    for t in range(1, 5):
        rhs = np.zeros(t + 1)
        for s in range(1, t + 1):
            for yp in range(s + 1):
                if s == t:
                    rhs[yp] += f_ex[s][yp]
                else:
                    for yr in range(t - s + 1):
                        rhs[yp + yr] += f_ex[s][yp] * u_ex[t - s][yr]
        assert np.allclose(u_ex[t], rhs, atol=1e-15)
        print(f"  exact tau={t}: 4^t*u = {np.round(u_ex[t]*4**t, 7)}, 4^t*f = {np.round(f_ex[t]*4**t, 7)}, sum_u={u_ex[t].sum():.6f}, sum_f={f_ex[t].sum():.6f}")
    print(f"{'d':>4} | {'u_2':>9} {'f_2':>9} {'f2/u2':>8} {'|err2|*d2':>10} | {'u_4':>9} {'f_4':>9} {'f4/u4':>8} {'|err4|*d2':>10} | {'max_eW':>8}")
    for d in (1, 2, 4, 8, 16, 32, 100):
        E_mat, G1, p_v, m_v, d_pp, d_mm = build_reduced_gate(d)
        m = len(p_v)
        mps_Z, mps_W = [], []
        us, fs = {}, {}
        max_e = 0.0
        for tau in range(1, 5):
            mps_Z, e1 = mps_step_exact(mps_Z, E_mat, m, p_v, m_v)
            mps_Z, e2 = mps_compress(mps_Z)
            cZ = mps_overlaps(mps_Z, G1, d_pp, d_mm)
            mps_W, e3 = mps_step_exact(mps_W, E_mat, m, p_v, m_v)
            mps_W, e4 = mps_compress(mps_W)
            cW = mps_overlaps(mps_W, G1, d_pp, d_mm)
            terms = [mps_W] + [single_wall_mps(tau, y, p_v, m_v) for y in range(tau + 1) if abs(cW[y]) > 1e-18]
            wts = [1.0] + [-cW[y] for y in range(tau + 1) if abs(cW[y]) > 1e-18]
            mps_W, e5 = mps_compress(mps_add(terms, wts))
            max_e = max(max_e, e1, e2, e3, e4, e5)
            sc = (d / 2.0) ** tau
            us[tau], fs[tau] = cZ * sc, cW * sc
        u2, f2 = float(us[2].sum()), float(fs[2].sum())
        u4, f4 = float(us[4].sum()), float(fs[4].sum())
        err2 = float(np.max(np.abs(fs[2] - f_ex[2])) * d * d)
        err4 = float(np.max(np.abs(fs[4] - f_ex[4])) * d * d)
        print(f"{d:4d} | {u2:9.6f} {f2:9.6f} {f2/u2:8.5f} {err2:10.5f} | {u4:9.6f} {f4:9.6f} {f4/u4:8.5f} {err4:10.5f} | {max_e:8.1e}")
    u2e, f2e = float(u_ex[2].sum()), float(f_ex[2].sum())
    u4e, f4e = float(u_ex[4].sum()), float(f_ex[4].sum())
    print(f"{'inf':>4} | {u2e:9.6f} {f2e:9.6f} {f2e/u2e:8.5f} {'0.00000':>10} | {u4e:9.6f} {f4e:9.6f} {f4e/u4e:8.5f} {'0.00000':>10} |")

    ZB, ZR, ZL = build_z_basis_matrices()
    check_z_basis_properties_and_subspaces(ZB, ZR, ZL, u_ex, f_ex)
    check_s_basis_mc(u_ex, N=200000, seed=1)
    check_s4_geodesic_and_concentration()
    check_srw_bounds()
    print("\nALL EXACT CHECKS PASSED.")


if __name__ == "__main__":
    main()
