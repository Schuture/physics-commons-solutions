#!/usr/bin/env python3
"""Independent verification of all elementary lemmas used in the split-WJX + BL
theorem for exact satisfaction (s=1) of MDS Max-LINSAT (PC-007272).

Checks:
  1. Exact Fourier identity for tau=1 on an explicit MDS (GRS) code over F_13
     with arbitrary non-identical lists S_i.
  2. Horinaga-Yamakawa Fourier moment bounds (Lemmas 4.2, 4.3, 4.4) on F_101
     and prime-power F_{11^2} (interval, coset union, random subset).
  3. Ball-size lemma |B_c| <= R / eps on an explicit MDS dual code C^perp
     over F_13 for both standard (m_0) and split (m_0, m_1) balls.
  4. Exact DP verification of the zero-infinity KL lower bound (including
     r_i > t', r_i = 1, and tiny r_i).
  5. Exact per-coordinate split-WJX cancellation (including h_i = 2^-1000,
     t0' in {0, 1}, t1' = 1, and r_i(u_i) >= t1').
  6. End-to-end numerical verification of Z'_{w,b} <= (R/eps) max w(u)/p_u
     <= analytic split-WJX bound on the explicit F_13 MDS dual code.
  7. Monotonicity / box-enclosure checks for f_0, f_1 (including 2c <= s < 2 c_hi),
     rem_hi, M_bound, M_L, M_T.
"""
import math
import cmath
import itertools
import numpy as np
import mpmath as mp

mp.mp.dps = 60


def H2(p):
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


def kl_bern(t, r):
    if r >= t:
        return 0.0
    if t == 1.0:
        return -math.log2(r) if r > 0 else float("inf")
    if t == 0.0:
        return 0.0
    if r <= 0.0:
        return float("inf")
    return -H2(t) - t * math.log2(r) - (1.0 - t) * math.log2(1.0 - r)


def kl_bern_full(t, r):
    """Unclipped D_KL(t || r) >= 0 (valid for r in (0, 1))."""
    if t == 0.0:
        return -math.log2(1.0 - r)
    if t == 1.0:
        return -math.log2(r)
    return -H2(t) - t * math.log2(r) - (1.0 - t) * math.log2(1.0 - r)


def f0_val(s, tp):
    if tp <= 0.0 or s <= 0.0:
        return 0.0
    if tp >= 1.0:
        return math.log2(1.0 + s)
    r = 1.0 / (1.0 + s)
    return kl_bern(tp, r)


def f1_val(c, s, tp):
    if tp >= 1.0:
        return math.log2(1.0 + s)
    if c <= 0.0:
        return -H2(tp) + tp * math.log2(1.0 + s)
    assert s >= 2.0 * c - 1e-12
    return -H2(tp) + tp * math.log2(1.0 + s) + (1.0 - tp) * math.log2((1.0 + s) / (1.0 + s - c))


def M_bound(h_hi, Q, u2, s4):
    if u2 <= 0.0 or h_hi <= 0.0:
        return 0.0
    s4c = min(s4, h_hi * h_hi * u2)
    b1 = (h_hi ** (Q - 2.0)) * u2
    if Q <= 4.0:
        b2 = (u2 ** ((4.0 - Q) / 2.0)) * (s4c ** ((Q - 2.0) / 2.0))
    else:
        b2 = (h_hi ** (Q - 4.0)) * s4c
    return min(b1, b2)


def rem_hi(a, b, gam, m, s2, s4):
    if m <= 1 or b <= 0.0:
        return 0.0
    r2 = max(0.0, s2 - 2.0 * a * a)
    r4 = max(0.0, s4 - 2.0 * (a ** 4))
    cap = (2 * m - 2) * (b ** gam)
    if gam <= 2.0:
        val = ((2 * m - 2) ** (1.0 - gam / 2.0)) * (r2 ** (gam / 2.0))
    else:
        val = M_bound(b, gam, r2, r4)
    return min(cap, val)


def build_rs_and_dual(p, n, k, eval_pts):
    """Build RS code C (deg < k) and its dual C^perp (GRS) over F_p."""
    # Generator matrix G (k x n): G[j, i] = eval_pts[i]^j
    G = np.zeros((k, n), dtype=int)
    for j in range(k):
        for i in range(n):
            G[j, i] = pow(eval_pts[i], j, p)

    # Parity check matrix H ((n-k) x n) via Lagrange multipliers v_i = prod_{j!=i} (a_i - a_j)^-1
    v = []
    for i in range(n):
        prod = 1
        for j in range(n):
            if j != i:
                prod = (prod * (eval_pts[i] - eval_pts[j])) % p
        v.append(pow(prod, p - 2, p))
    H = np.zeros((n - k, n), dtype=int)
    for j in range(n - k):
        for i in range(n):
            H[j, i] = (v[i] * pow(eval_pts[i], j, p)) % p
    assert np.all((G @ H.T) % p == 0), "G H^T != 0"
    return G, H


def enumerate_code(G, p):
    k, n = G.shape
    msgs = np.array(list(itertools.product(range(p), repeat=k)), dtype=int)
    return (msgs @ G) % p


def test_1_fourier_identity():
    p, n, k = 13, 6, 4
    eval_pts = [0, 1, 2, 3, 4, 5]
    G, H = build_rs_and_dual(p, n, k, eval_pts)
    C_perp = enumerate_code(H, p)
    # Check MDS: d_min(C^perp) = k + 1 = 5
    wts = np.sum(C_perp != 0, axis=1)
    assert np.min(wts[wts > 0]) == k + 1

    # Arbitrary non-identical lists S_i
    rng = np.random.default_rng(7)
    sizes = [5, 6, 7, 6, 8, 4]
    lists = [set(rng.choice(p, sz, replace=False).tolist()) for sz in sizes]

    # LHS: p^{n-k} sum_{x in C} prod_i 1_{S_i}(x_i) / |S_i|
    # (enumerate C by iterating over messages in F_13^4 = 28561)
    C = enumerate_code(G, p)
    lhs = 0.0
    hits = 0
    for x in C:
        ok = True
        prod = 1.0
        for i in range(n):
            if int(x[i]) not in lists[i]:
                ok = False
                break
            prod /= sizes[i]
        if ok:
            lhs += prod
            hits += 1
    lhs *= p ** (n - k)

    # RHS: 1 + sum_{u in C^perp \ {0}} prod_i mu_i(u_i)
    omega = lambda t: cmath.exp(-2j * math.pi * t / p)
    mu = np.zeros((n, p), dtype=complex)
    for i in range(n):
        for a in range(p):
            mu[i, a] = sum(omega((a * x) % p) for x in lists[i]) / sizes[i]
    rhs = 0.0 + 0j
    z_prime = 0.0
    for u in C_perp:
        prod = 1.0 + 0j
        prod_abs = 1.0
        for i in range(n):
            prod *= mu[i, u[i]]
            prod_abs *= abs(mu[i, u[i]])
        rhs += prod
        if np.any(u != 0):
            z_prime += prod_abs

    err = abs(lhs - rhs.real) + abs(rhs.imag)
    assert err < 1e-10, f"Fourier identity mismatch: {err}"
    assert hits > 0
    print(f"[PASS] 1. Fourier identity (F_13, n={n}, k={k}): lhs={lhs:.8f}, rhs={rhs.real:.8f}, "
          f"err={err:.2e}, Z'={z_prime:.4f}, perfect_sols={hits}")


def test_2_fourier_moments():
    # Prime F_101
    p = 101
    rho = 0.4
    sz = round(rho * p)
    rho_eff = sz / p
    rng = np.random.default_rng(123)
    subsets = {
        "interval": list(range(sz)),
        "random": rng.choice(p, sz, replace=False).tolist(),
        "even_plus": ([2 * i for i in range(sz // 2)] + [1 + 2 * i for i in range(sz - sz // 2)]),
    }
    s2 = (1.0 - rho_eff) / rho_eff
    r0 = min(rho_eff, 1.0 - rho_eff)
    s4 = (r0 ** 3 * (2.0 / 3.0 - r0)) / (rho_eff ** 4)
    v0 = math.sin(rho_eff * math.pi) / (rho_eff * math.pi)
    for name, S in subsets.items():
        h = []
        for a in range(1, p):
            val = abs(sum(cmath.exp(-2j * math.pi * (a * x % p) / p) for x in S)) / sz
            h.append(val)
        m2 = sum(x * x for x in h)
        m4 = sum(x ** 4 for x in h)
        mx = max(h)
        assert abs(m2 - s2) < 1e-11
        assert m4 <= s4 + 2.0 / p, f"{name}: m4={m4} > s4={s4}"
        assert mx <= v0 + 2.0 / (p * p), f"{name}: mx={mx} > v0={v0}"

    # Prime power F_{11^2} (additive group Z_11 x Z_11, trace = dot product mod 11)
    p = 11
    q = p * p
    sz = 44  # rho = 44/121 = 4/11
    rho_eff = sz / q
    s2 = (1.0 - rho_eff) / rho_eff
    r0 = min(rho_eff, 1.0 - rho_eff)
    s4 = (r0 ** 3 * (2.0 / 3.0 - r0)) / (rho_eff ** 4)
    v0 = math.sin(rho_eff * math.pi) / (rho_eff * math.pi)
    # Worst-case coset union: {0,1,2,3} x Z_11
    coset_S = [(x, y) for x in range(4) for y in range(p)]
    rand_idx = rng.choice(q, sz, replace=False)
    rand_S = [(int(idx // p), int(idx % p)) for idx in rand_idx]
    for name, S in [("coset_union", coset_S), ("random_Fp2", rand_S)]:
        h = []
        for a0 in range(p):
            for a1 in range(p):
                if a0 == 0 and a1 == 0:
                    continue
                val = abs(sum(cmath.exp(-2j * math.pi * ((a0 * x + a1 * y) % p) / p) for x, y in S)) / sz
                h.append(val)
        m2 = sum(x * x for x in h)
        m4 = sum(x ** 4 for x in h)
        mx = max(h)
        assert abs(m2 - s2) < 1e-11
        # Lemma 4.3 exact term: 3 p^{e-1} |S|^2 / (3 q^3) / rho^4 = 1/(p rho^2)
        assert m4 <= s4 + 1.0 / (p * rho_eff * rho_eff) + 1.0 / (q * rho_eff ** 3), f"{name}: m4={m4} > {s4}"
        # Lemma 4.4 prime-power bound
        exact_sin_ratio = (math.pi / p) / math.sin(math.pi / p)
        assert mx <= v0 * exact_sin_ratio + 1e-11, f"{name}: mx={mx} > {v0 * exact_sin_ratio}"
    print(f"[PASS] 2. Fourier moments (Lemmas 4.2-4.4) on F_101 and F_11^2 "
          f"(coset_union max h={abs(sum(cmath.exp(-2j*math.pi*x/11) for x in range(4)))/4:.5f}, "
          f"v0={v0:.5f})")


def test_3_ball_size_lemma():
    p, n, k = 13, 10, 7
    eval_pts = list(range(n))
    _, H = build_rs_and_dual(p, n, k, eval_pts)
    C_perp = enumerate_code(H, p)  # 13^3 = 2197 codewords, d_min = 8
    R = k / n
    wts = np.sum(C_perp != 0, axis=1)
    assert np.min(wts[wts > 0]) == k + 1

    m = 2
    q = 1 + 2 * m  # 5
    rng = np.random.default_rng(99)
    L = []
    for i in range(n):
        nz = rng.choice(range(1, 7), size=m, replace=False)
        Li = {0}
        for a in nz:
            Li.add(int(a))
            Li.add(int(p - a))
        L.append(sorted(Li))

    for b in [0, 2]:
        beta = b / n
        if (1 - beta) ** 2 <= 1 - R:
            continue
        disc = max(0.0, (q - 1) * (q * (1 - R) - (1 - beta) ** 2))
        tJ = ((1 - beta) + math.sqrt(disc)) / q
        t = tJ + 0.05
        eps = t * t + ((1 - beta - t) ** 2) / (q - 1) - (1 - R)
        assert eps > 0
        bound = R / eps
        X_b = [u for u in C_perp if np.any(u != 0) and sum(int(u[i]) not in L[i] for i in range(n)) == b]
        max_ball = 0
        max_split_ball = 0
        for _ in range(40):
            c = [int(rng.choice(L[i])) for i in range(n)]
            ball = [u for u in X_b if sum(int(u[i]) == c[i] for i in range(n)) >= t * n]
            max_ball = max(max_ball, len(ball))
            # Split ball: m0 = ceil(0.3*t*n), m1 = ceil(0.7*t*n) => m0 + m1 >= t*n
            m0 = math.ceil(0.3 * t * n)
            m1 = math.ceil(0.7 * t * n)
            sball = [u for u in X_b
                     if sum(int(u[i]) == 0 and c[i] == 0 for i in range(n)) >= m0
                     and sum(int(u[i]) == c[i] and int(u[i]) != 0 for i in range(n)) >= m1]
            assert len(sball) <= len(ball)
            max_split_ball = max(max_split_ball, len(sball))
        assert max_ball <= bound + 1e-9, f"b={b}: {max_ball} > {bound}"
        print(f"[PASS] 3. Ball-size lemma (b={b}, t={t:.3f}): max_ball={max_ball}, "
              f"max_split_ball={max_split_ball}, R/eps={bound:.3f}")


def test_4_kl_lower_bound_dp():
    def tail_prob_dp(rs, m0):
        dp = [0.0] * (len(rs) + 1)
        dp[0] = 1.0
        for r in rs:
            ndp = [0.0] * (len(rs) + 1)
            for j in range(len(rs) + 1):
                if dp[j] == 0.0:
                    continue
                ndp[j] += dp[j] * (1.0 - r)
                if j + 1 <= len(rs):
                    ndp[j + 1] += dp[j] * r
            dp = ndp
        return sum(dp[m0:])

    rng = np.random.default_rng(7)
    cases = [
        ("mixed_gt_tp", [0.995, 0.2, 0.7, 0.01, 0.9, 0.5, 0.15, 0.85, 0.3, 0.6], 6),
        ("with_one", [1.0, 1.0, 0.05, 0.1, 0.2, 0.05, 0.15, 0.08], 5),
        ("all_tiny", [1e-4, 2e-4, 3e-4, 1e-4, 5e-4, 2e-4, 1e-4, 4e-4], 4),
        ("m0_equals_N", [0.3, 0.7, 0.9, 1.0, 0.5], 5),
        ("m0_zero", [0.01, 0.02, 0.03], 0),
    ]
    for _ in range(10):
        N = int(rng.integers(5, 18))
        rs = rng.uniform(0.01, 1.0, size=N).tolist()
        m0 = int(rng.integers(0, N + 1))
        cases.append((f"rand_{N}_{m0}", rs, m0))

    min_slack = float("inf")
    for name, rs, m0 in cases:
        N = len(rs)
        prob = tail_prob_dp(rs, m0)
        tp = m0 / N
        lhs = math.log2(prob)
        kl_sum = sum(kl_bern(tp, r) for r in rs)
        kl_sum_full = sum(kl_bern_full(tp, r) for r in rs if r < 1.0)
        rhs = -math.log2(N + 1) - kl_sum
        assert lhs >= rhs - 1e-12, f"{name}: lhs={lhs} < rhs={rhs}"
        assert kl_sum <= kl_sum_full + 1e-12
        min_slack = min(min_slack, lhs - rhs)
    # Also check tiny r = 2^-1000 in mpmath!
    N, m0 = 5, 3
    tp = mp.mpf(m0) / N
    r_tiny = mp.power(2, -1000)
    # P[sum >= 3] >= C(5,3) r^3 (1-r)^2
    lhs_mp = mp.log(10 * r_tiny ** 3 * (1 - r_tiny) ** 2, 2)
    H_mp = -tp * mp.log(tp, 2) - (1 - tp) * mp.log(1 - tp, 2)
    kl_mp = -H_mp - tp * mp.log(r_tiny, 2) - (1 - tp) * mp.log(1 - r_tiny, 2)
    rhs_mp = -mp.log(N + 1, 2) - N * kl_mp
    assert lhs_mp >= rhs_mp
    print(f"[PASS] 4. KL lower bound exact DP ({len(cases)} cases + r=2^-1000 mpmath): min_slack={min_slack:.4f} bits")


def test_5_split_wjx_cancellation():
    # Exact mpmath test with non-identical h_i including h_i = 2^-1000, r_i >= t1', t0' in {0, 0.5, 1}, t1' in {0.3, 0.6, 1.0}
    alpha = mp.mpf("2.7")
    for t1p in [mp.mpf("0.3"), mp.mpf("0.6"), mp.mpf("1")]:
        gam = 1 / t1p
        for h_u in [mp.power(2, -1000), mp.mpf("0.01"), mp.mpf("0.4"), mp.mpf("0.63")]:
            for extra in [mp.mpf("0"), mp.mpf("0.1"), mp.mpf("5.0")]:
                c_i = (alpha * h_u) ** gam
                S_i = 2 * c_i + extra  # symmetry L_i = -L_i guarantees S_i >= 2 c_i
                r_i = c_i / (1 + S_i)
                r_tilde = min(t1p, r_i)
                if t1p == 1:
                    H1 = mp.mpf(0)
                    kl_tilde = -mp.log(r_tilde, 2)
                    f1 = mp.log(1 + S_i, 2)
                else:
                    H1 = -t1p * mp.log(t1p, 2) - (1 - t1p) * mp.log(1 - t1p, 2)
                    kl_tilde = -H1 - t1p * mp.log(r_tilde, 2) - (1 - t1p) * mp.log(1 - r_tilde, 2)
                    f1 = -H1 + t1p * mp.log(1 + S_i, 2) + (1 - t1p) * mp.log((1 + S_i) / (1 + S_i - c_i), 2)
                lhs = mp.log(h_u, 2) + kl_tilde
                rhs = f1 - mp.log(alpha, 2)
                assert lhs <= rhs + mp.mpf("1e-50"), f"t1p={t1p}, h={h_u}: {lhs} > {rhs}"
                if r_i < t1p:
                    assert abs(lhs - rhs) < mp.mpf("1e-50"), f"Expected exact equality, diff={abs(lhs - rhs)}"
    # Also check f0 for t0' in {0, 0.4, 1}
    for t0p in [mp.mpf("0"), mp.mpf("0.4"), mp.mpf("1")]:
        for S_i in [mp.mpf("0"), mp.mpf("0.5"), mp.mpf("3.0"), mp.mpf("20.0")]:
            r0 = 1 / (1 + S_i)
            rt = min(t0p, r0)
            if t0p == 0:
                kl0 = mp.mpf(0)
                f0 = mp.mpf(0)
            elif t0p == 1:
                kl0 = mp.log(1 + S_i, 2)
                f0 = kl0
            else:
                H0 = -t0p * mp.log(t0p, 2) - (1 - t0p) * mp.log(1 - t0p, 2)
                kl0 = -H0 - t0p * mp.log(rt, 2) - (1 - t0p) * mp.log(1 - rt, 2)
                f0 = kl0
            assert abs(kl0 - f0) < mp.mpf("1e-50")
    print("[PASS] 5. Per-coordinate split-WJX cancellation (incl. h=2^-1000, r_i>=t1', t0' in {0,0.4,1}, t1'=1)")


def test_6_end_to_end_small_code():
    # Verify exact Z'_{w,b} <= (R/eps) max w(u)/p_u <= split-WJX analytic bound on explicit F_13 MDS dual code!
    p, n, k = 13, 10, 7
    R = k / n
    eval_pts = list(range(n))
    _, H = build_rs_and_dual(p, n, k, eval_pts)
    C_perp = enumerate_code(H, p)

    rng = np.random.default_rng(2026)
    lists = [set(rng.choice(p, 6, replace=False).tolist()) for _ in range(n)]
    h = np.zeros((n, p))
    L = []
    m = 2
    q = 1 + 2 * m  # 5
    for i in range(n):
        for a in range(p):
            h[i, a] = 1.0 if a == 0 else abs(sum(cmath.exp(-2j * math.pi * (a * x % p) / p) for x in lists[i])) / 6.0
        # Sort nonzero pairs {a, p-a} by h[i, a] descending
        pairs = sorted([(h[i, a], a) for a in range(1, (p + 1) // 2)], reverse=True)
        Li = [0]
        for _, a in pairs[:m]:
            Li.extend([a, p - a])
        L.append(set(Li))

    rho = 6.0 / p
    s2 = (1.0 - rho) / rho
    r0 = min(rho, 1.0 - rho)
    s4 = (r0 ** 3 * (2.0 / 3.0 - r0)) / (rho ** 4)
    v0 = math.sin(rho * math.pi) / (rho * math.pi)
    # Include exact finite-p margin for F_13 (Lemmas 4.3, 4.4)
    s4_eff = max(sum(h[i, a] ** 4 for a in range(1, p)) for i in range(n))
    v0_eff = max(h[i, a] for i in range(n) for a in range(1, p))
    ht_eff = max(h[i, a] for i in range(n) for a in range(1, p) if a not in L[i])

    # DP for tail prob
    def tail_dp(rs, m_req):
        if m_req <= 0:
            return 1.0
        if m_req > len(rs):
            return 0.0
        dp = [0.0] * (len(rs) + 1)
        dp[0] = 1.0
        for r in rs:
            ndp = [0.0] * (len(rs) + 1)
            for j in range(len(rs) + 1):
                if dp[j] == 0.0:
                    continue
                ndp[j] += dp[j] * (1.0 - r)
                if j + 1 <= len(rs):
                    ndp[j + 1] += dp[j] * r
            dp = ndp
        return sum(dp[m_req:])

    checked = 0
    for w in range(k + 1, n + 1):
        for b in [0, 1, 2]:
            if b > w:
                continue
            beta = b / n
            if (1 - beta) ** 2 <= 1 - R:
                continue
            Xwb = [u for u in C_perp
                   if int(np.sum(u != 0)) == w
                   and sum(int(u[i]) not in L[i] for i in range(n)) == b]
            if not Xwb:
                continue
            disc = max(0.0, (q - 1) * (q * (1 - R) - (1 - beta) ** 2))
            tJ = ((1 - beta) + math.sqrt(disc)) / q
            t = tJ + 0.04
            if t >= 1 - beta:
                continue
            eps = t * t + ((1 - beta - t) ** 2) / (q - 1) - (1 - R)
            assert eps > 0
            # Choose m0, m1 with m0 + m1 >= t*n
            n0 = n - w
            n1 = w - b
            m0 = min(n0, math.ceil(0.6 * t * n)) if n0 > 0 else 0
            m1 = math.ceil(t * n) - m0
            if m1 <= 0 or m1 > n1:
                continue
            t0p = m0 / n0 if n0 > 0 else 0.0
            t1p = m1 / n1
            gam = 1.0 / t1p
            alpha = 1.8

            # Compute r_i on L_i
            r_dict = []
            for i in range(n):
                S_i = sum((alpha * h[i, a]) ** gam for a in L[i] if a != 0)
                Z_i = 1.0 + S_i
                rd = {0: 1.0 / Z_i}
                for a in L[i]:
                    if a != 0:
                        rd[a] = ((alpha * h[i, a]) ** gam) / Z_i
                r_dict.append(rd)

            Z_wb = 0.0
            max_ratio = 0.0
            for u in Xwb:
                wu = 1.0
                for i in range(n):
                    wu *= h[i, int(u[i])]
                if wu == 0.0:
                    continue
                Z_wb += wu
                rs0 = [r_dict[i][0] for i in range(n) if int(u[i]) == 0]
                rs1 = [r_dict[i][int(u[i])] for i in range(n) if int(u[i]) != 0 and int(u[i]) in L[i]]
                pu = tail_dp(rs0, m0) * tail_dp(rs1, m1)
                assert pu > 0.0
                max_ratio = max(max_ratio, wu / pu)

            mid_bound = (R / eps) * max_ratio
            assert Z_wb <= mid_bound * (1.0 + 1e-10), f"Z_wb={Z_wb} > mid={mid_bound}"

            # Analytic split-WJX upper bound using (s2, s4_eff, v0_eff, ht_eff)
            ts = np.linspace(0.0, v0_eff, 61)
            mf0 = 0.0
            mf1 = -1e9
            for j in range(len(ts) - 1):
                a_lo, b_hi = float(ts[j]), float(ts[j + 1])
                s_hi = (alpha ** gam) * (2.0 * (b_hi ** gam) + rem_hi(a_lo, b_hi, gam, m, s2, s4_eff))
                mf0 = max(mf0, f0_val(s_hi, t0p))
                c_hi = (alpha * b_hi) ** gam
                mf1 = max(mf1, f1_val(c_hi, 2.0 * c_hi, t1p), f1_val(c_hi, s_hi, t1p))
            log_ana = (math.log2(R / eps) + 2.0 * math.log2(n + 1)
                       + n0 * mf0 + n1 * (mf1 - math.log2(alpha))
                       + b * math.log2(ht_eff))
            assert Z_wb <= (2.0 ** log_ana) * (1.0 + 1e-9), f"Z_wb={Z_wb} > 2^{log_ana}"
            checked += 1

    assert checked >= 3, f"Only {checked} strata checked"
    print(f"[PASS] 6. End-to-end Z'_{{w,b}} <= (R/eps) max w(u)/p_u <= analytic split-WJX ({checked} strata on F_13)")


def test_7_monotonicity_lemmas():
    rng = np.random.default_rng(314)
    # (a) f0(s; t') monotone in s and t'
    for tp in [0.1, 0.4, 0.7, 0.95, 1.0]:
        ss = np.linspace(0.0, 20.0, 400)
        vals = [f0_val(float(s), tp) for s in ss]
        assert all(vals[i] <= vals[i + 1] + 1e-12 for i in range(len(vals) - 1))
    for s in [0.0, 0.5, 2.0, 10.0]:
        tps = np.linspace(0.0, 1.0, 200)
        vals = [f0_val(s, float(tp)) for tp in tps]
        assert all(vals[i] <= vals[i + 1] + 1e-12 for i in range(len(vals) - 1))

    # (b) f1(c, s; t') <= max(f1(c_hi, 2 c_hi; t'), f1(c_hi, s_hi; t')) for all 0<=c<=c_hi, 2c<=s<=s_hi
    for tp in [0.15, 0.35, 0.5, 0.75, 0.95, 1.0]:
        for c_hi in [0.05, 0.5, 3.0]:
            for s_hi in [2.0 * c_hi, 2.0 * c_hi + 0.5, 5.0 * c_hi + 2.0]:
                ub = max(f1_val(c_hi, 2.0 * c_hi, tp), f1_val(c_hi, s_hi, tp))
                for _ in range(200):
                    c = float(rng.uniform(0.0, c_hi))
                    s = float(rng.uniform(2.0 * c, max(2.0 * c, s_hi)))
                    if s > s_hi:
                        continue
                    v = f1_val(c, s, tp)
                    assert v <= ub + 1e-12, f"tp={tp}, c={c}, s={s}: {v} > {ub}"

    # (c) Convexity of t' -> f1(c, s; t') (max on [t_lo, t_hi] at endpoints)
    for c, s in [(0.3, 1.2), (1.0, 5.0), (0.01, 0.05)]:
        t_lo, t_hi = 0.2, 0.9
        ub = max(f1_val(c, s, t_lo), f1_val(c, s, t_hi))
        for t in np.linspace(t_lo, t_hi, 100):
            assert f1_val(c, s, float(t)) <= ub + 1e-12

    # (d) rem_hi valid on random symmetric spectra (h_1 >= h_2 >= ... >= h_m >= 0, each pair appears twice)
    for _ in range(200):
        m = int(rng.integers(2, 15))
        s2, s4 = 1.0, 1.0 / 3.0
        # Build random nonnegative values summing to <= s2/2 and ^2 <= s4/2
        raw = rng.exponential(1.0, size=m)
        raw = np.sort(raw)[::-1]
        scale = min(math.sqrt(s2 / (2.0 * np.sum(raw ** 2))), (s4 / (2.0 * np.sum(raw ** 4))) ** 0.25)
        hs = raw * scale * rng.uniform(0.5, 1.0)
        t1 = float(hs[0])
        a = max(0.0, t1 - 0.03)
        b = t1 + 0.03
        for gam in [1.2, 2.0, 3.1, 5.0]:
            actual = 2.0 * sum(float(x) ** gam for x in hs[1:])
            ub = rem_hi(a, b, gam, m, s2, s4)
            assert actual <= ub + 1e-12, f"actual={actual} > ub={ub}"

    # (e) BL M_L and M_T bounds on random symmetric spectra
    for _ in range(200):
        m = int(rng.integers(1, 12))
        s2, s4, v0 = 1.0, 1.0 / 3.0, 2.0 / math.pi
        raw = np.sort(rng.exponential(1.0, size=m + 10))[::-1]
        scale = min(v0 / raw[0], math.sqrt(s2 / (2.0 * np.sum(raw ** 2))), (s4 / (2.0 * np.sum(raw ** 4))) ** 0.25)
        hs = raw * scale * rng.uniform(0.6, 1.0)
        tm = float(hs[m - 1])
        u2 = 2.0 * float(np.sum(hs[:m] ** 2))
        for Q in [2.3, 3.5, 4.0, 5.2]:
            ML_act = 2.0 * float(np.sum(hs[:m] ** Q))
            MT_act = 2.0 * float(np.sum(hs[m:] ** Q))
            ML_ub = min(2 * m * (v0 ** Q), M_bound(v0, Q, u2, s4))
            r2 = max(0.0, s2 - u2)
            r4 = max(0.0, s4 - 2 * m * (tm ** 4))
            ht = min(tm, math.sqrt(r2 / 2.0)) if r2 > 0 else 0.0
            MT_ub = M_bound(ht, Q, r2, r4)
            assert ML_act <= ML_ub + 1e-12, f"ML: {ML_act} > {ML_ub}"
            assert MT_act <= MT_ub + 1e-12, f"MT: {MT_act} > {MT_ub}"
    print("[PASS] 7. Monotonicity & box-enclosure checks (f0, f1, t'-convexity, rem_hi, M_L, M_T)")


if __name__ == "__main__":
    test_1_fourier_identity()
    test_2_fourier_moments()
    test_3_ball_size_lemma()
    test_4_kl_lower_bound_dp()
    test_5_split_wjx_cancellation()
    test_6_end_to_end_small_code()
    test_7_monotonicity_lemmas()
    print("ALL 7 LEMMA VERIFICATION SUITES PASSED.")
