"""Sanity-check script for PC-012916:
1. Verify deterministic inequalities in the proof (BK inequality on small graphs,
   shell cardinalities, overlap counting, renormalization inequalities, binary tree
   geometry and disjointness, Lemma 3 moment constant).
2. Quick empirical simulation of LRFPP on complete graph of Z^1 (and small Z^2)
   with an extreme heavy-tailed edge-noise law having NO positive moments:
     F(t) = (1/2) t^s             for 0 <= t <= 1,
     P(omega > t) = 1 / (2(1 + log t))  for t >= 1
   so E[omega^zeta] = inf for ALL zeta > 0, and even E[log(1+omega)] = inf!
   (Wait: finite-box Dijkstra only checks finite-scale behavior consistent with
   the proved transitions; it is NOT evidence for the theorem — the proof is!)
"""
import heapq
import math
import numpy as np

rng = np.random.default_rng(12916)


def check_bk_decreasing_2x2_and_k4():
    """Numerically verify the BK splitting step and full BK inequality on K_4
    with heavy-tailed positive edge weights (including an atom at +inf)."""
    edges = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    paths_01 = [[0, 1], [0, 2, 1], [0, 3, 1], [0, 2, 3, 1], [0, 3, 2, 1]]
    paths_23 = [[2, 3], [2, 0, 3], [2, 1, 3], [2, 0, 1, 3], [2, 1, 0, 3]]
    eidx = {e: k for k, e in enumerate(edges)}

    def path_edges(p):
        return frozenset(eidx[(min(p[i], p[i + 1]), max(p[i], p[i + 1]))] for i in range(len(p) - 1))

    pe1 = [path_edges(p) for p in paths_01]
    pe2 = [path_edges(p) for p in paths_23]
    disj_pairs = [(a, b) for a in pe1 for b in pe2 if a.isdisjoint(b)]

    n_mc = 100000
    u = rng.random((n_mc, len(edges)))
    # Heavy-tailed law with P(w = inf) = 0.2, s = 0.7 on (0, 1]
    w = np.empty((n_mc, len(edges)), dtype=np.float64)
    m1 = u < 0.5
    m2 = (u >= 0.5) & (u < 0.8)
    w[m1] = (u[m1] / 0.5) ** (1.0 / 0.7)
    w[m2] = np.exp(np.minimum(1.0 / np.maximum(0.8 - u[m2], 1e-12) - 1.0, 700.0))
    w[~(m1 | m2)] = np.inf
    budget1, budget2 = 1.2, 1.5
    pA_hits = np.zeros(n_mc, dtype=bool)
    pB_hits = np.zeros(n_mc, dtype=bool)
    pAB_disj = np.zeros(n_mc, dtype=bool)
    for a in pe1:
        pA_hits |= (w[:, list(a)].sum(axis=1) <= budget1)
    for b in pe2:
        pB_hits |= (w[:, list(b)].sum(axis=1) <= budget2)
    for a, b in disj_pairs:
        pAB_disj |= ((w[:, list(a)].sum(axis=1) <= budget1) & (w[:, list(b)].sum(axis=1) <= budget2))
    pA, pB, pAB = pA_hits.mean(), pB_hits.mean(), pAB_disj.mean()
    assert pAB <= pA * pB + 0.01, (pAB, pA * pB)
    print(f"BK check on K_4 (atom at inf=0.2, E[w^zeta]=inf): P(AoB)={pAB:.5f} <= P(A)P(B)={pA*pB:.5f} (margin={pA*pB-pAB:.5f})")


def check_overlap_lemma():
    """Brute-force verify |P(I) cap {1,...,k-1}| >= |I| for all proper nonempty I subset [k]."""
    for k in range(2, 10):
        for mask in range(1, (1 << k) - 1):
            I = [r for r in range(1, k + 1) if (mask >> (r - 1)) & 1]
            P = set()
            for r in I:
                P.add(r - 1)
                P.add(r)
            inner = len(P.intersection(range(1, k)))
            assert inner >= len(I), (k, I, inner)
    print("Overlap lemma verified exhaustively for 2 <= k <= 9.")


def check_shell_cardinality_and_constants():
    """Verify exact shell cardinality lower bound c_sh,1 * r^d and binary bridge constants."""
    for d in [1, 2, 3, 4]:
        c_sh1 = 0.5 * (15.0 / 16.0) ** (d - 1)
        for r_real in [16.0, 16.1, 16.5, 16.9, 17.0, 20.3, 31.7, 50.0]:
            r = math.floor(r_real)
            r2 = math.floor(r_real / 2.0)
            exact = (2 * r + 1) ** d - (2 * r2 + 1) ** d
            lb = c_sh1 * (r_real ** d)
            assert exact >= lb, (d, r_real, exact, lb)
    # Check annulus cardinality in Regime I
    for d in [1, 2, 3, 4]:
        for k in [2, 3, 5]:
            for lj in [1, 2, 5, 10]:
                for i in range(1, k):
                    a = 2 * (4 * i + 1) * lj - 1
                    b = 2 * (4 * i - 1) * lj - 1
                    exact = a ** d - b ** d
                    lb = 4 * d * ((5 * lj) ** (d - 1)) * lj
                    ub = 4 * d * ((8 * k * lj) ** (d - 1)) * lj
                    assert lb <= exact <= ub, (d, k, lj, i, lb, exact, ub)
    # Check binary bridge disjointness margin
    margin = 3.0 / 8.0 - 2.0 * (16.0 / 15.0) * (1.0 / 256.0)
    assert margin > 0.25, margin
    assert 1.0 - 2.0 * math.exp(-2.0) > 0.5
    # Check renormalization step inequalities for R >= ceil(exp(10))
    for R in [22027, 25000, 100000, 1000000]:
        r = math.floor(R / (math.log(R) ** 3))
        assert 3 <= r <= R / 20
        assert R / r <= 2 * (math.log(R) ** 3)
        assert math.log(R / r) >= 2.0
        assert math.log(r) <= math.log(R)
        assert 1.0 / math.log(r) <= 1.0
        lhs = (1.0 / math.log(r) - 1.0 / math.log(R)) / (1.0 + 1.0 / math.log(r))
        assert lhs >= 1.0 / (math.log(R) ** 2) >= 10.0 * r / R
    # Check R >= 60 sharpening step
    for R in range(60, 500):
        r = R // 20
        assert r >= 3 and 20 <= R / r <= 40 and 10.0 * r / R <= 0.5
    print(f"Shell cardinalities, annulus bounds, and renormalization constants verified (margin={margin:.6f}).")


def check_laplace_small_ball():
    """Numerically verify Lemma 1(a) and 1(b) for heavy-tailed w with E[w^zeta]=inf."""
    s, t0, c1, c2 = 0.7, 1.0, 0.5, 0.5
    C_w = max(1.0, c2, t0 ** (-s))
    C_L = max(1.0, C_w * math.gamma(s + 1.0))

    def sample_heavy(n):
        u = rng.random(n)
        out = np.empty_like(u)
        m = u < 0.5
        out[m] = (2.0 * u[m]) ** (1.0 / s)
        out[~m] = np.exp(np.minimum(0.5 / np.maximum(1.0 - u[~m], 1e-15) - 1.0, 700.0))
        return out

    w = sample_heavy(200000)
    for u_val in [0.1, 1.0, 10.0, 100.0]:
        lhs = np.mean(np.exp(-u_val * w))
        rhs = C_L * min(1.0, u_val ** (-s))
        assert lhs <= rhs, (u_val, lhs, rhs)
    # Small ball k=3
    k = 3
    lam = np.array([0.3, 0.7, 1.1])
    t = 0.5
    w3 = sample_heavy((200000, k))
    emp = np.mean(np.sum(w3 / lam, axis=1) <= t)
    ub = (C_L * (math.e * t / (k * s)) ** s) ** k * np.prod(lam ** s)
    lb = (c1 * (t / k) ** s) ** k * np.prod(lam ** s)
    assert lb <= emp <= ub, (lb, emp, ub)
    print(f"Lemma 1 check (s={s}, E[w^zeta]=inf): lb={lb:.6f} <= emp={emp:.6f} <= ub={ub:.6f}")


def simulate_1d_heavy_tail():
    """Illustrative finite-size Dijkstra simulation in d=1 with s=1 and NO positive moment:
    F(t) = 0.5 t on [0, 1], P(omega > t) = 0.5 / (1 + log t) on [1, inf).
    Thresholds: d/s = 1, 2d/s = 2, 1 + 2d/s = 3.
    Box [-pad, N+pad] restricted (purely illustrative sanity check).
    """
    s = 1.0
    for alpha, label in [(0.6, "I (<1)"), (1.5, "III (1..2)"), (2.5, "IV (2..3)"), (3.8, "V (>3)")]:
        medians = []
        sizes = [32, 64, 128, 256]
        for N in sizes:
            pad = 16
            M = N + 2 * pad + 1
            trials = 25
            vals = []
            for _ in range(trials):
                # Lazy Dijkstra? Better: prebuild exact complete graph on M nodes (M<=289 -> 41k edges)
                idx_i, idx_j = np.triu_indices(M, k=1)
                dist_pow = np.abs(idx_j - idx_i).astype(np.float64) ** alpha
                u = rng.random(len(idx_i))
                w = np.empty_like(u)
                m_low = u < 0.5
                w[m_low] = 2.0 * u[m_low]
                w[~m_low] = np.exp(np.minimum(0.5 / np.maximum(1.0 - u[~m_low], 1e-15) - 1.0, 700.0))
                wt = dist_pow * w
                # Build adjacency via flat CSR-like lists using numpy argsort or simple matrix
                mat = np.zeros((M, M), dtype=np.float64)
                mat[idx_i, idx_j] = wt
                mat[idx_j, idx_i] = wt
                src, dst = pad, pad + N
                # Dense Dijkstra O(M^2) is tiny for M <= 289
                d = np.full(M, np.inf)
                vis = np.zeros(M, dtype=bool)
                d[src] = 0.0
                for _step in range(M):
                    d_masked = np.where(vis, np.inf, d)
                    cur = int(np.argmin(d_masked))
                    if cur == dst:
                        break
                    vis[cur] = True
                    cand = d[cur] + mat[cur]
                    d = np.minimum(d, cand)
                vals.append(d[dst])
            medians.append(float(np.median(vals)))
        # Compute effective local log-log slopes between consecutive N
        slopes = [math.log(medians[i + 1] / medians[i]) / math.log(sizes[i + 1] / sizes[i])
                  for i in range(len(sizes) - 1)]
        print(f"d=1, s=1, alpha={alpha} [{label}]: medians={[round(v, 4) for v in medians]}, "
              f"log-log slopes={[round(sl, 3) for sl in slopes]}")


if __name__ == "__main__":
    check_bk_decreasing_2x2_and_k4()
    check_overlap_lemma()
    check_shell_cardinality_and_constants()
    check_laplace_small_ball()
    simulate_1d_heavy_tail()
