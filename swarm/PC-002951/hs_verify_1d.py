#!/usr/bin/env python3
"""Control-variate Hubbard-Stratonovich exact verifier in d=1 (PC-002951)."""
import numpy as np
from collections import defaultdict
import time

def run_1d(N, M, ns=100000, seed=42, batch=5000):
    rng = np.random.default_rng(seed)
    L = 16 * M + 32
    pos_idx = np.arange(1, M + 1)
    neg_idx = L - pos_idx
    qmax = min(4 * M + 2, L // 2 - 1)

    Klist = [k for k in range(-M, M + 1) if k != 0]
    Kset = set(Klist)
    w2 = defaultdict(int)
    for k1 in Klist:
        for k2 in Klist:
            w2[k1 + k2] += 1
    w3 = defaultdict(int)
    for s, c in w2.items():
        for k in Klist:
            w3[s + k] += c
    w4 = defaultdict(int)
    for s, c in w3.items():
        for k in Klist:
            w4[s + k] += c

    c1 = np.zeros(qmax + 1)
    c2_shu = np.zeros(qmax + 1)
    c2_hs = np.zeros(qmax + 1)
    c3_4 = np.zeros(qmax + 1)
    for q in range(M + 1, qmax + 1):
        c1[q] = w2[q] / 2.0
        cc = w3[q]
        cp = w2[q] ** 2
        ct = sum(w2[q - k1] for k1 in Klist if (q - k1) in Kset)
        cd = sum(1 for k1 in Klist for k2 in Klist
                 if (q - k1) in Kset and (q - k2) in Kset and (k1 - k2) in Kset)
        c2_shu[q] = -cc / 6.0 + cp / 4.0 + ct / 2.0 - cd / 2.0
        c2_hs[q] = -cc / 4.0 + cp / 8.0 + ct / 2.0 - cd / 8.0
        if q > 3 * M - 1:
            c3_4[q] = w4[q] / (24.0 * N)

    sum_W = 0.0; sum_W2 = 0.0
    sum_res = np.zeros(qmax + 1)
    sum_W_in = np.zeros(M + 1)
    nb = ns // batch
    blk_S = np.zeros((nb, qmax + 1))

    for b in range(nb):
        ar = rng.normal(0.0, np.sqrt(0.5), size=(batch, M))
        ai = rng.normal(0.0, np.sqrt(0.5), size=(batch, M))
        psi_hat = np.zeros((batch, L), dtype=np.complex128)
        psi_hat[:, pos_idx] = ar + 1j * ai
        psi_hat[:, neg_idx] = ar - 1j * ai
        psi_r = np.fft.ifft(psi_hat, axis=1).real * L
        psi2_sum = 2.0 * np.sum(ar * ar + ai * ai, axis=1)
        ep = np.exp(1j * psi_r / np.sqrt(N))
        Ihat = np.fft.fft(ep, axis=1) / L
        I0 = Ihat[:, 0]
        W = np.exp(N * np.log(I0) + 0.5 * psi2_sum)
        f2 = -0.5 * np.fft.fft(psi_r * psi_r, axis=1) / (L * N)
        invI02 = 1.0 / (I0 * I0)

        bW = np.sum(W.real)
        sum_W += bW
        sum_W2 += np.sum(W.real ** 2)
        for q in range(M + 1, qmax + 1):
            term = W * (N - 1) * Ihat[:, q] * Ihat[:, L - q] * invI02
            cv = (N - 1) * (f2[:, q] * f2[:, L - q]).real
            Rq = term.real - cv - (c1[q] / N) * (W.real - 1.0)
            bR = np.sum(Rq)
            sum_res[q] += bR
            blk_S[b, q] = (bR / batch - c1[q] / (N * N)) / (bW / batch)
        for q in range(1, M + 1):
            term = W * (N - 1) * Ihat[:, q] * Ihat[:, L - q] * invI02
            sum_W_in[q] += np.sum(term.real)

    W_mean = sum_W / ns
    W_ess = (sum_W ** 2) / sum_W2
    chi = M / (N - 1)
    max_in = max(abs(1.0 + (sum_W_in[q] / ns) / W_mean) for q in range(1, M + 1))
    print(f'\n=== 1D HS-CV: N={N}, M={M}, chi={chi:.5f}, ns={ns}, <W>={W_mean:.5f}, ESS/ns={W_ess/ns:.3f}, max|S_in|={max_in:.2e} ===')
    res = {}
    for q in range(M + 1, qmax + 1):
        dS = (sum_res[q] / ns - c1[q] / (N * N)) / W_mean
        se = np.std(blk_S[:, q], ddof=1) / np.sqrt(nb)
        res[q] = (q / (M + 0.5), c1[q] / N + dS, se, dS * N * N, se * N * N, c2_shu[q], c2_hs[q], c3_4[q])
    return res

if __name__ == '__main__':
    t0 = time.time()
    print('--- A. Fixed chi ~ 0.05, growing N=40,100,200,400 ---')
    for N, M, ns in [(40, 2, 100000), (100, 5, 100000), (200, 10, 100000), (400, 20, 60000)]:
        res = run_1d(N, M, ns=ns, seed=1000 + N)
        step = max(1, M // 4)
        qs = sorted(set(list(range(M + 1, 3 * M + 2, step)) + [M + 1, 2 * M, 2 * M + 1, int(2.5 * M), 3 * M]))
        print(f'  {"q":>3s} {"x":>5s} {"c2_meas":>10s} {"±SE":>7s} {"c2_SHU":>9s} {"c2_HS":>9s} {"z_SHU":>7s} {"z_HS":>7s}')
        c2s_tot = c2h_tot = 0.0; nd = 0
        for q in qs:
            if q not in res: continue
            x, sm1, se, c2m, c2se, c2s, c2h, c34 = res[q]
            zs = (c2m - c2s) / c2se; zh = (c2m - c2h) / c2se
            if q <= 3 * M: c2s_tot += zs*zs; c2h_tot += zh*zh; nd += 1
            print(f'  {q:3d} {x:5.3f} {c2m:+10.3f} {c2se:7.3f} {c2s:+9.3f} {c2h:+9.3f} {zs:+7.2f} {zh:+7.2f}')
        print(f'  chi2/ndof (ndof={nd}): SHU_2={c2s_tot/nd:.2f}, HS_2={c2h_tot/nd:.2f}')

    print('\n--- B. Fixed M=10, chi -> 0 (N=200,400,800), plus n=4 shell at q=31,33,35 ---')
    for N in [200, 400, 800]:
        res = run_1d(N, 10, ns=100000, seed=2000 + N)
        print(f'  {"q":>3s} {"x":>5s} {"c2_meas":>10s} {"±SE":>7s} {"c2_SHU":>9s} {"c2_HS":>9s} {"w4/24N":>8s}')
        for q in [11, 15, 19, 21, 23, 25, 29, 31, 33, 35]:
            x, sm1, se, c2m, c2se, c2s, c2h, c34 = res[q]
            print(f'  {q:3d} {x:5.3f} {c2m:+10.4f} {c2se:7.4f} {c2s:+9.4f} {c2h:+9.4f} {c34:+8.4f}')
    print(f'\nTotal elapsed: {time.time() - t0:.2f}s')
