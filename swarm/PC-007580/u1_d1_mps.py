"""
Standalone MPS convergence table for finite-d U(1)-conserving Haar-random
brickwork circuits: d=1 (q=2, t=1..10) and d=2 (q=4, t=1..8) at chi_max = 60, 120, 220.

Runtime: ~2.8 min on 1 CPU core.
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/PC-007580/u1_d1_mps.py
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np


def build_u1_basis_and_gate(d=1):
    labels = [(p, s1, s2) for p in (0, 1) for s1 in (0, 1) for s2 in (0, 1)]
    G8 = np.zeros((8, 8))
    for i, (pi, a1, a2) in enumerate(labels):
        for j, (pj, b1, b2) in enumerate(labels):
            if a1 == b1 and a2 == b2:
                if pi == pj:
                    G8[i, j] = d * d
                elif a1 == a2:
                    G8[i, j] = d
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
        p_v = np.array([1, 1, 1, 1, 0, 0, 0, 0], dtype=float)
        m_v = np.array([0, 0, 0, 0, 1, 1, 1, 1], dtype=float)
        m = 8
    G8_2 = np.kron(G8, G8)
    D = {0: d * d, 1: 2 * d * d, 2: d * d}

    def sig_vec8(p, Q, Qp):
        v = np.zeros(64)
        for s1 in (0, 1):
            s2 = Q - s1
            if s2 not in (0, 1):
                continue
            for t1 in (0, 1):
                t2 = Qp - t1
                if t2 not in (0, 1):
                    continue
                v[(p * 4 + s1 * 2 + t1) * 8 + (p * 4 + s2 * 2 + t2)] += 1.0
        return v

    E8 = np.zeros((64, 64))
    for Q in (0, 1, 2):
        for Qp in (0, 1, 2):
            if Q != Qp:
                for p in (0, 1):
                    vp = sig_vec8(p, Q, Qp)
                    E8 += (1.0 / (D[Q] * D[Qp])) * np.outer(vp, vp @ G8_2)
            else:
                DQ = D[Q]
                if DQ == 1:
                    v0 = sig_vec8(0, Q, Q)
                    E8 += np.outer(v0, v0 @ G8_2)
                else:
                    v0 = sig_vec8(0, Q, Q); v1 = sig_vec8(1, Q, Q)
                    wg_e = 1.0 / (DQ * DQ - 1.0)
                    wg_t = -1.0 / (DQ * (DQ * DQ - 1.0))
                    g0, g1 = v0 @ G8_2, v1 @ G8_2
                    E8 += (wg_e * np.outer(v0, g0) + wg_e * np.outer(v1, g1)
                           + wg_t * np.outer(v0, g1) + wg_t * np.outer(v1, g0))
    R2 = np.kron(R, R)
    I2 = np.zeros((64, m * m))
    for a, ka in enumerate(keep):
        for b, kb in enumerate(keep):
            I2[ka * 8 + kb, a * m + b] = 1.0
    E_mat = R2 @ E8 @ I2
    q = 2 * d; q2 = q * q
    d_pp = (np.outer(p_v, p_v) - np.outer(m_v, m_v) / q2) / (q2 * q2 - 1.0)
    d_mm = (np.outer(m_v, m_v) - np.outer(p_v, p_v) / q2) / (q2 * q2 - 1.0)
    return E_mat, G1, p_v, m_v, d_pp, d_mm


def mps_pad_and_apply_layer(mps, E_mat, m, p_v, m_v, chi_max, cutoff):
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
        if k > chi_max:
            k = chi_max
        if k < len(S):
            max_err = max(max_err, float(np.linalg.norm(S[k:]) / (np.linalg.norm(S) + 1e-30)))
        sq = np.sqrt(S[:k])
        new_mps[2 * j] = (U[:, :k] * sq[None, :]).reshape(bL, m, k)
        new_mps[2 * j + 1] = (sq[:, None] * Vt[:k, :]).reshape(k, m, bR)
    return new_mps, max_err


def mps_canonical_compress(mps, chi_max, cutoff):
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
        if k > chi_max:
            k = chi_max
        if k < len(S):
            max_err = max(max_err, float(np.linalg.norm(S[k:]) / (np.linalg.norm(S) + 1e-30)))
        out[i] = U[:, :k].reshape(bL, m, k)
        out[i + 1] = np.einsum('kl,lmr->kmr', S[:k, None] * Vt[:k, :], out[i + 1])
    return out, max_err


def mps_overlaps_single_wall(mps, G1, d_pp, d_mm):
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
        mps.append(v.reshape(1, m, 1)); mps.append(v.reshape(1, m, 1))
    return mps


def run_converged(d, T_max, chi_max, cutoff=1e-10):
    E_mat, G1, p_v, m_v, d_pp, d_mm = build_u1_basis_and_gate(d)
    m = len(p_v)
    mps_Z, mps_W = [], []
    rows = []
    t0 = time.time()
    for tau in range(1, T_max + 1):
        mps_Z, eZ1 = mps_pad_and_apply_layer(mps_Z, E_mat, m, p_v, m_v, chi_max, cutoff)
        mps_Z, eZ2 = mps_canonical_compress(mps_Z, chi_max, cutoff)
        cZ = mps_overlaps_single_wall(mps_Z, G1, d_pp, d_mm)
        mps_W, eW1 = mps_pad_and_apply_layer(mps_W, E_mat, m, p_v, m_v, chi_max, cutoff)
        mps_W, eW2 = mps_canonical_compress(mps_W, chi_max, cutoff)
        cW = mps_overlaps_single_wall(mps_W, G1, d_pp, d_mm)
        terms = [mps_W] + [single_wall_mps(tau, y, p_v, m_v) for y in range(tau + 1) if abs(cW[y]) > 1e-18]
        wts = [1.0] + [-cW[y] for y in range(tau + 1) if abs(cW[y]) > 1e-18]
        mps_W, eW3 = mps_canonical_compress(mps_add(terms, wts), chi_max, cutoff)
        res = float(np.max(np.abs(mps_overlaps_single_wall(mps_W, G1, d_pp, d_mm))))
        y0 = tau // 2
        rows.append((tau, float(cZ[y0]), float(cW[y0]), float(np.sum(cZ)), float(np.sum(cW)),
                     max(eZ1, eZ2), max(eW1, eW2, eW3), res))
    print(f"Done d={d}, chi_max={chi_max} in {time.time()-t0:.1f}s", flush=True)
    return rows


def main():
    for d, tmax in ((1, 10), (2, 8)):
        print(f"\n================ d={d} (q={2*d}) ================", flush=True)
        res = {chi: run_converged(d, tmax, chi) for chi in (60, 120, 220)}
        print(f"{'t':>2} | {'Z0(220)':>11} {'W0(220)':>11} {'W0/Z0(60)':>10} {'W0/Z0(120)':>10} {'W0/Z0(220)':>10} | {'Wa/Za(120)':>10} {'Wa/Za(220)':>10} | {'Za/Za_p':>8} {'eW(220)':>8} {'res':>8}")
        prev_za = 1.0
        for i in range(tmax):
            t, z0, w0, za, wa, _, eW, rp = res[220][i]
            r60 = res[60][i][2] / res[60][i][1]
            r120 = res[120][i][2] / res[120][i][1]
            r220 = w0 / z0
            ra120 = res[120][i][4] / res[120][i][3]
            ra220 = wa / za
            print(f"{t:2d} | {z0:11.4e} {w0:11.4e} {r60:10.6f} {r120:10.6f} {r220:10.6f} | {ra120:10.6f} {ra220:10.6f} | {za/prev_za:8.5f} {eW:8.1e} {rp:8.1e}")
            prev_za = za


if __name__ == "__main__":
    main()
