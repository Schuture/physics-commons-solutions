#!/usr/bin/env python3
"""Control-variate Hubbard-Stratonovich exact verifier in d=2 and d=3 (PC-002951)."""
import numpy as np
from collections import defaultdict
import time

def build_half_k(d, k2_max):
    kmax = int(np.floor(np.sqrt(k2_max) + 1e-9))
    C = []
    if d == 2:
        for kx in range(-kmax, kmax + 1):
            for ky in range(-kmax, kmax + 1):
                k2 = kx*kx + ky*ky
                if 0 < k2 <= k2_max and (kx > 0 or (kx == 0 and ky > 0)):
                    C.append((kx, ky))
    elif d == 3:
        for kx in range(-kmax, kmax + 1):
            for ky in range(-kmax, kmax + 1):
                for kz in range(-kmax, kmax + 1):
                    k2 = kx*kx + ky*ky + kz*kz
                    if 0 < k2 <= k2_max and (kx > 0 or (kx == 0 and (ky > 0 or (ky == 0 and kz > 0)))):
                        C.append((kx, ky, kz))
    return C

def run_nd(d, N, k2_c, L, ns=60000, batch=2000, seed=42, q_targets=None):
    rng = np.random.default_rng(seed)
    C = build_half_k(d, k2_c)
    M = len(C)
    Klist = C + [tuple(-c for c in kv) for kv in C]
    Kset = set(Klist)

    w2 = defaultdict(int)
    for k1 in Klist:
        for k2 in Klist:
            w2[tuple(k1[a] + k2[a] for a in range(d))] += 1
    w3 = defaultdict(int)
    for s, c in w2.items():
        for k in Klist:
            w3[tuple(s[a] + k[a] for a in range(d))] += c

    info = {}
    for q in q_targets:
        c1 = w2[q] / 2.0
        cc = w3[q]
        cp = w2[q] ** 2
        ct = sum(w2[tuple(q[a] - k1[a] for a in range(d))]
                 for k1 in Klist if tuple(q[a] - k1[a] for a in range(d)) in Kset)
        if w2[q] == 0:
            cd = 0
        else:
            valid_k = [k for k in Klist if tuple(q[a] - k[a] for a in range(d)) in Kset]
            cd = sum(1 for k1 in valid_k for k2 in valid_k
                     if tuple(k1[a] - k2[a] for a in range(d)) in Kset)
        c2_shu = -cc / 6.0 + cp / 4.0 + ct / 2.0 - cd / 2.0
        c2_hs = -cc / 4.0 + cp / 8.0 + ct / 2.0 - cd / 8.0
        c3_4 = 0.0
        if cc == 0 and w2[q] == 0:
            w4q = sum(w3[tuple(q[a] - k[a] for a in range(d))] for k in Klist)
            c3_4 = w4q / (24.0 * N)
        info[q] = (c1, c2_shu, c2_hs, c3_4)

    shape = (L,) * d
    pos_idx = tuple(np.array([kv[a] % L for kv in C]) for a in range(d))
    neg_idx = tuple(np.array([(-kv[a]) % L for kv in C]) for a in range(d))

    nb = ns // batch
    nq = len(q_targets)
    q_idx = [tuple(q[a] % L for a in range(d)) for q in q_targets]
    mq_idx = [tuple((-q[a]) % L for a in range(d)) for q in q_targets]
    sum_W = 0.0; sum_W2 = 0.0
    sum_res = np.zeros(nq)
    blk_S = np.zeros((nb, nq))
    axes = tuple(range(1, d + 1))

    for b in range(nb):
        ar = rng.normal(0.0, np.sqrt(0.5), size=(batch, M))
        ai = rng.normal(0.0, np.sqrt(0.5), size=(batch, M))
        psi_hat = np.zeros((batch,) + shape, dtype=np.complex128)
        if d == 2:
            psi_hat[:, pos_idx[0], pos_idx[1]] = ar + 1j * ai
            psi_hat[:, neg_idx[0], neg_idx[1]] = ar - 1j * ai
        else:
            psi_hat[:, pos_idx[0], pos_idx[1], pos_idx[2]] = ar + 1j * ai
            psi_hat[:, neg_idx[0], neg_idx[1], neg_idx[2]] = ar - 1j * ai
        psi_r = np.fft.ifftn(psi_hat, axes=axes).real * (L ** d)
        psi2_sum = 2.0 * np.sum(ar * ar + ai * ai, axis=1)
        ep = np.exp(1j * psi_r / np.sqrt(N))
        Ihat = np.fft.fftn(ep, axes=axes) / (L ** d)
        I0 = Ihat[:, 0, 0] if d == 2 else Ihat[:, 0, 0, 0]
        W = np.exp(N * np.log(I0) + 0.5 * psi2_sum)
        f2 = -0.5 * np.fft.fftn(psi_r * psi_r, axes=axes) / ((L ** d) * N)
        invI02 = 1.0 / (I0 * I0)

        bW = np.sum(W.real)
        sum_W += bW; sum_W2 += np.sum(W.real ** 2)
        for i, q in enumerate(q_targets):
            c1 = info[q][0]; qi, mqi = q_idx[i], mq_idx[i]
            if d == 2:
                Iq = Ihat[:, qi[0], qi[1]]; Imq = Ihat[:, mqi[0], mqi[1]]
                f2q = f2[:, qi[0], qi[1]]; f2mq = f2[:, mqi[0], mqi[1]]
            else:
                Iq = Ihat[:, qi[0], qi[1], qi[2]]; Imq = Ihat[:, mqi[0], mqi[1], mqi[2]]
                f2q = f2[:, qi[0], qi[1], qi[2]]; f2mq = f2[:, mqi[0], mqi[1], mqi[2]]
            term = W * (N - 1) * Iq * Imq * invI02
            cv = (N - 1) * (f2q * f2mq).real
            Rq = term.real - cv - (c1 / N) * (W.real - 1.0)
            bR = np.sum(Rq); sum_res[i] += bR
            blk_S[b, i] = (bR / batch - c1 / (N * N)) / (bW / batch)

    W_mean = sum_W / ns
    ess_f = (sum_W ** 2) / (ns * sum_W2)
    chi = M / (d * (N - 1))
    print(f'\n=== d={d} HS-CV: N={N}, M={M} (k2<={k2_c}), L={L}, chi={chi:.5f}, ns={ns}, <W>={W_mean:.5f}, ESS/ns={ess_f:.3f} ===')
    print(f'  {"q":>12s} {"|q|":>5s} {"c2_meas":>10s} {"±SE":>7s} {"c2_SHU":>9s} {"c2_HS":>9s} {"z_SHU":>7s} {"z_HS":>7s} {"w4/24N":>8s}')
    for i, q in enumerate(q_targets):
        c1, c2s, c2h, c3_4 = info[q]
        dS = (sum_res[i] / ns - c1 / (N * N)) / W_mean
        se = np.std(blk_S[:, i], ddof=1) / np.sqrt(nb)
        c2m = dS * N * N; c2se = se * N * N
        zs = (c2m - c2s) / c2se; zh = (c2m - c2h) / c2se
        qn = np.sqrt(sum(a * a for a in q))
        print(f'  {str(q):>12s} {qn:5.2f} {c2m:+10.4f} {c2se:7.4f} {c2s:+9.4f} {c2h:+9.4f} {zs:+7.2f} {zh:+7.2f} {c3_4:+8.4f}')

if __name__ == '__main__':
    t0 = time.time()
    run_nd(2, 40, 2, 12, ns=60000, batch=2000, seed=11,
           q_targets=[(2,0), (2,1), (2,2), (3,0), (3,1), (3,2), (3,3), (4,0), (4,1)])
    run_nd(2, 200, 10, 24, ns=20000, batch=500, seed=12,
           q_targets=[(4,0), (4,2), (5,0), (5,3), (6,0), (7,0), (8,0), (10,0)])
    run_nd(3, 90, 3, 12, ns=16000, batch=400, seed=13,
           q_targets=[(2,0,0), (2,1,0), (2,1,1), (2,2,0), (3,0,0), (3,1,0), (3,2,0), (4,0,0)])
    run_nd(3, 90, 3, 16, ns=8000, batch=400, seed=14,
           q_targets=[(3,0,0), (3,1,0), (3,2,0), (4,0,0)])
    run_nd(3, 180, 3, 12, ns=24000, batch=400, seed=15,
           q_targets=[(2,0,0), (2,2,0), (3,0,0), (3,1,0), (3,2,0), (4,0,0)])
    run_nd(3, 360, 3, 12, ns=32000, batch=400, seed=16,
           q_targets=[(3,0,0), (3,1,0), (3,2,0), (4,0,0)])
    print(f'\nTotal elapsed: {time.time() - t0:.2f}s')
