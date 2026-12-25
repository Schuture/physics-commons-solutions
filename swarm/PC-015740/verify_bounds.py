#!/usr/bin/env python3
"""Numerical and exact finite-case verification for PC-015740
(Barrett-Colbeck-Kent Countermeasure 3, arXiv:1201.4407v6 Table 2 & Appendix C).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015740/verify_bounds.py
"""

from math import comb, log2, sqrt
import numpy as np


def gf2_nullspace(A: np.ndarray) -> list[np.ndarray]:
    """Return a basis for ker(A) over GF(2), A shape (rows, cols)."""
    M = (A.copy() % 2).astype(np.uint8)
    rows, cols = M.shape
    pivots = []
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c]:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        for i in range(rows):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        pivots.append(c)
        r += 1
    free = [c for c in range(cols) if c not in pivots]
    basis = []
    for f in free:
        v = np.zeros(cols, dtype=np.uint8)
        v[f] = 1
        for row_idx, pc in enumerate(pivots):
            if M[row_idx, f]:
                v[pc] = 1
        basis.append(v)
    return basis


def gf2_rank(A: np.ndarray) -> int:
    return A.shape[1] - len(gf2_nullspace(A))


def toeplitz_matrix(seed: np.ndarray, t: int, cols: int) -> np.ndarray:
    idx = np.arange(cols)[None, :] - np.arange(t)[:, None] + (t - 1)
    return seed[idx].astype(np.uint8)


def gf2_poly_mul(a: int, b: int, mod_poly: int, deg: int) -> int:
    res = 0
    while b:
        if b & 1:
            res ^= a
        b >>= 1
        a <<= 1
        if a & (1 << deg):
            a ^= mod_poly
    return res


def find_irreducible_poly(deg: int) -> int:
    """Find a low-weight irreducible polynomial over GF(2) of degree deg."""
    # Check well-known small irreducibles first
    known = {
        4: 0b10011,
        6: 0b1000011,
        8: 0b100011101,
        10: 0b10000001001,
        12: 0b1000001010011,
        16: 0b10000000000101101,
        18: 0b1000000000000001001,
        20: 0b100000000000000001001,
        24: 0b1000000000000000000011011,
        30: 0b1000000000000000000000001010011,
    }
    if deg in known:
        p = known[deg]
        # quick irreducibility check via polynomial gcd? For small deg verify directly
        for d in range(1, deg // 2 + 1):
            # check x^{2^d} - x mod p
            # compute x^{2^d} mod p
            x = 2
            for _ in range(d):
                x = gf2_poly_mul(x, x, p, deg)
            u, v = p, x ^ 2
            while v:
                while u.bit_length() >= v.bit_length():
                    u ^= v << (u.bit_length() - v.bit_length())
                u, v = v, u
            if u != 1:
                raise ValueError(f"Poly {bin(p)} not irreducible for deg={deg}")
        return p
    raise ValueError(f"No cached polynomial for deg={deg}")


def gf2_mul_matrix(s: int, t: int, N: int, mod_poly: int) -> np.ndarray:
    """Matrix M in F_2^{t x N} mapping x -> top t bits of (s * x in GF(2^N))."""
    M = np.zeros((t, N), dtype=np.uint8)
    for j in range(N):
        prod = gf2_poly_mul(s, 1 << j, mod_poly, N)
        top = prod >> (N - t)
        for i in range(t):
            M[i, j] = (top >> i) & 1
    return M


def rs_hadamard_matrix(seed_pairs: list[tuple[int, int]], t: int, m: int, n: int, b: int) -> np.ndarray:
    """Toy Trevisan matrix using Reed-Solomon over GF(2^b) concatenated with Hadamard.

    Each output bit i evaluates <p_x(a_i), beta_i> mod 2 where p_x has coefficients in GF(2^b)
    formed from x in F_2^{mn} (assuming b | mn).
    """
    assert (m * n) % b == 0
    num_coeffs = (m * n) // b
    mod_p = find_irreducible_poly(b)
    M = np.zeros((t, m * n), dtype=np.uint8)
    for i, (alpha, beta) in enumerate(seed_pairs):
        apow = 1
        for c in range(num_coeffs):
            for bit in range(b):
                val = gf2_poly_mul(1 << bit, apow, mod_p, b)
                M[i, c * b + bit] = bin(val & beta).count("1") & 1
            apow = gf2_poly_mul(apow, alpha, mod_p, b)
    return M


def exact_d2_tv_from_matrix(M: np.ndarray, m: int, n: int, q: int = 2) -> tuple[float, int]:
    """Run the universal Theorem 1 D=2 kernel attack on M in F_2^{t x mn} for t > (m-q)n.

    Returns (exact TV distance of <alpha, K1> vs U_1 given A_2, q_prime = |S|).
    Exactness assumes X_1^{(1)},...,X_1^{(m)} i.i.d. Unif(F_2^n) and ideal Step 5 abort.
    """
    t = M.shape[0]
    assert M.shape[1] == m * n
    assert t > (m - q) * n
    if m > q:
        A = M[:, : (m - q) * n].T
        ns = gf2_nullspace(A)
        assert len(ns) >= t - (m - q) * n >= 1
        alpha = ns[0]
    else:
        alpha = np.zeros(t, dtype=np.uint8)
        alpha[0] = 1
    # Verify alpha is orthogonal to first m-q blocks
    if m > q:
        assert not ((M[:, : (m - q) * n].T @ alpha) % 2).any()
    S = []
    for j in range(m - q, m):
        vj = (M[:, j * n : (j + 1) * n].T @ alpha) % 2
        if vj.any():
            S.append(j)
    qp = len(S)
    tv = 0.5 if qp == 0 else 2.0 ** (-qp)
    return tv, qp


def verify_theorem1():
    print("=== 1. Theorem 1: Universal D=2 kernel attack on F_2-linear PA ===")
    rng = np.random.default_rng(20261225)
    for kind in ["random_linear", "toeplitz", "gf2_mult"]:
        for m, n, ell in [(2, 8, 2), (3, 6, 2), (4, 6, 2), (5, 4, 2)]:
            t = (m - 1) * n - ell
            trials = 200
            min_tv = 1.0
            sum_tv = 0.0
            qp_counts = {}
            mod_poly = find_irreducible_poly(m * n) if kind == "gf2_mult" else 0
            for _ in range(trials):
                if kind == "random_linear":
                    M = rng.integers(0, 2, size=(t, m * n), dtype=np.uint8)
                elif kind == "toeplitz":
                    seed = rng.integers(0, 2, size=t + m * n - 1, dtype=np.uint8)
                    M = toeplitz_matrix(seed, t, m * n)
                else:
                    s = int(rng.integers(1, 1 << (m * n)))
                    M = gf2_mul_matrix(s, t, m * n, mod_poly)
                tv, qp = exact_d2_tv_from_matrix(M, m, n, q=2)
                assert tv >= 0.25
                min_tv = min(min_tv, tv)
                sum_tv += tv
                qp_counts[qp] = qp_counts.get(qp, 0) + 1
            print(f"  {kind:13s} m={m}, n={n}, t={t:2d}: min_TV={min_tv:.4f}, mean_TV={sum_tv/trials:.4f}, |S|={qp_counts}")

    # Also test m=10 Toeplitz!
    m, n, ell = 10, 6, 2
    t = (m - 1) * n - ell
    min_tv, sum_tv = 1.0, 0.0
    for _ in range(100):
        seed = rng.integers(0, 2, size=t + m * n - 1, dtype=np.uint8)
        M = toeplitz_matrix(seed, t, m * n)
        tv, qp = exact_d2_tv_from_matrix(M, m, n, q=2)
        assert tv >= 0.25
        min_tv = min(min_tv, tv)
        sum_tv += tv
    print(f"  {'toeplitz':13s} m={m}, n={n}, t={t:2d}: min_TV={min_tv:.4f}, mean_TV={sum_tv/100:.4f}")

    # Also test RS+Hadamard Trevisan linear matrix (b=6, m=3, n=6, t=10)
    m, n, b, t = 3, 6, 6, 10
    min_tv, sum_tv = 1.0, 0.0
    qp_counts = {}
    for _ in range(100):
        # random (alpha, beta) evaluation pairs modeling weak-design substrings
        pairs = [(int(rng.integers(0, 1 << b)), int(rng.integers(0, 1 << b))) for _ in range(t)]
        M = rs_hadamard_matrix(pairs, t, m, n, b)
        tv, qp = exact_d2_tv_from_matrix(M, m, n, q=2)
        assert tv >= 0.25
        min_tv = min(min_tv, tv)
        sum_tv += tv
        qp_counts[qp] = qp_counts.get(qp, 0) + 1
    print(f"  {'RS+Hadamard':13s} m={m}, n={n}, t={t:2d}: min_TV={min_tv:.4f}, mean_TV={sum_tv/100:.4f}, |S|={qp_counts}")

    # Verify exact enumeration on a small m=3, n=4, t=6 Toeplitz instance (all 2^12 = 4096 raw inputs!)
    m, n, t = 3, 4, 6
    seed = rng.integers(0, 2, size=t + m * n - 1, dtype=np.uint8)
    M = toeplitz_matrix(seed, t, m * n)
    alpha = gf2_nullspace(M[:, :n].T)[0]
    v2 = (M[:, n : 2 * n].T @ alpha) % 2
    v3 = (M[:, 2 * n : 3 * n].T @ alpha) % 2
    assert v2.any() and v3.any()
    counts = np.zeros((2, 2), dtype=np.int64)  # (abort_2, <alpha, K1>)
    for x in range(1 << (m * n)):
        xv = np.array([(x >> i) & 1 for i in range(m * n)], dtype=np.uint8)
        k1 = (M @ xv) % 2
        par = int((alpha @ k1) % 2)
        b2 = int((v2 @ xv[n : 2 * n]) % 2)
        b3 = int((v3 @ xv[2 * n : 3 * n]) % 2)
        a2 = 0 if (b2 == 1 and b3 == 1) else 1
        counts[a2, par] += 1
    probs = counts / counts.sum()
    marg = probs.sum(axis=1, keepdims=True)
    tv_enum = 0.5 * np.abs(probs - marg / 2.0).sum()
    assert abs(tv_enum - 0.25) < 1e-12
    print(f"  Full 2^12 enumeration (m=3, n=4, t=6 Toeplitz): counts={counts.tolist()}, exact TV={tv_enum:.12f}")

    # Multi-bit D = 2^s + 1 attack: exact check of (1 - 2^{-2s})/3 and p_guess = (2 - 2^{-s}) 2^{-s}
    print("\n=== 2. Theorem 1 (multi-bit): D = 2^s + 1 kernel attack ===")
    for s in [1, 2, 3, 4]:
        N_s = 1 << s
        tv = 0.0
        pg = 0.0
        for z in range(N_s):
            p1 = (N_s - z) / (N_s * N_s)
            tv += p1 * (z / N_s)
            pg += p1 / (N_s - z)
            if z < N_s - 1:
                p2 = (N_s - z - 1) / (N_s * N_s)
                tv += p2 * ((z + 1) / N_s)
                pg += p2 / (N_s - z - 1)
        assert abs(tv - (1.0 - 2.0 ** (-2 * s)) / 3.0) < 1e-14
        assert abs(pg - (2.0 - 2.0 ** (-s)) * 2.0 ** (-s)) < 1e-14
        print(f"  s={s}: exact TV={tv:.8f} = (1-2^-{2*s})/3, p_guess={pg:.8f} = (2-2^-{s})*2^-{s}")

    # Concrete m=4, n=5, ell=2, s=3, t=13 Toeplitz full check over 2^(2n)=1024 pairs (M_1, M_2 drop out identically!)
    m, n, ell = 4, 5, 2
    t = (m - 1) * n - ell
    s = n - ell
    while True:
        seed = rng.integers(0, 2, size=t + m * n - 1, dtype=np.uint8)
        M = toeplitz_matrix(seed, t, m * n)
        ns = gf2_nullspace(M[:, : (m - 2) * n].T)
        Alpha = np.array(ns[:s], dtype=np.uint8)
        V1 = (Alpha @ M[:, (m - 2) * n : (m - 1) * n]) % 2
        V2 = (Alpha @ M[:, (m - 1) * n : m * n]) % 2
        if gf2_rank(V1) == s and gf2_rank(V2) == s:
            break
    # Verify M_1, M_2 really drop out
    assert not ((Alpha @ M[:, : (m - 2) * n]) % 2).any()
    X = np.array([[(i >> bit) & 1 for bit in range(n)] for i in range(1 << n)], dtype=np.uint8)
    w = 1 << np.arange(s)
    I1 = ((X @ V1.T) % 2) @ w
    I2 = ((X @ V2.T) % 2) @ w
    N_s = 1 << s
    joint = np.zeros((2, N_s, N_s), dtype=np.int64)
    for a in range(1 << n):
        for b in range(1 << n):
            i1, i2 = int(I1[a]), int(I2[b])
            if i1 <= i2:
                joint[0, i1, i1 ^ i2] += 1
            else:
                joint[1, i2, i1 ^ i2] += 1
    P = joint / joint.sum()
    tv_m4 = 0.5 * np.abs(P - P.sum(axis=2, keepdims=True) / N_s).sum()
    pg_m4 = P.max(axis=2).sum()
    assert abs(tv_m4 - (1.0 - 2.0 ** (-2 * s)) / 3.0) < 1e-12
    assert abs(pg_m4 - (2.0 - 2.0 ** (-s)) * 2.0 ** (-s)) < 1e-12
    print(f"  Concrete Toeplitz m=4, n=5, t=13, s=3, D=9: exact TV={tv_m4:.8f}, p_guess={pg_m4:.8f}")


def verify_cw_and_mult():
    print("\n=== 3. Non-F_2-linear 2-universal hashes: CW affine mod p & mult mod 2^N ===")
    # Actual domain x1, x2 in [0, 2^n), p > 2^(2n), averaged over ALL a in F_p^* and ALL b in F_p!
    # Verify exact CW mod p formulas: E[q] = (|S|/p)*(((L-1)/L)*(|S|-1)/(p-1) + 1/L) (since 0 in S)
    for n, p in [(2, 17), (3, 67), (3, 101)]:
        L = 1 << n
        # LSB of ((a*(x1*L + x2) + b) mod p)
        tv_lsb_sum = 0.0
        tv_top_sum = 0.0
        q_lsb_sum = 0.0
        q_top_sum = 0.0
        S_lsb = np.array([(z < p / 2) and (z % 2 == 0) for z in range(p)], dtype=bool)
        S_top = np.array([z < p / 4 for z in range(p)], dtype=bool)
        x = np.arange(L)
        for a in range(1, p):
            z2 = (a * x) % p
            ok2_lsb = S_lsb[z2]
            ok2_top = S_top[z2]
            for b in range(p):
                z1 = (a * L * x + b) % p
                ok1_lsb = S_lsb[z1]
                ok1_top = S_top[z1]
                # Exact joint (a2, k) counts over L x L pairs
                val = (z1[:, None] + z2[None, :]) % p
                # LSB
                no_lsb = ok1_lsb[:, None] & ok2_lsb[None, :]
                k_lsb = val & 1
                assert (k_lsb[no_lsb] == 0).all()
                c00 = int(no_lsb.sum())
                c01 = 0
                c10 = int(((k_lsb == 0) & (~no_lsb)).sum())
                c11 = int(((k_lsb == 1) & (~no_lsb)).sum())
                tot = float(L * L)
                p0_no, p1_no = c00 / tot, c01 / tot
                p0_ab, p1_ab = c10 / tot, c11 / tot
                q_lsb_sum += (p0_no + p1_no)
                tv_lsb_sum += 0.5 * (
                    abs(p0_no - 0.5 * (p0_no + p1_no))
                    + abs(p1_no - 0.5 * (p0_no + p1_no))
                    + abs(p0_ab - 0.5 * (p0_ab + p1_ab))
                    + abs(p1_ab - 0.5 * (p0_ab + p1_ab))
                )
                # Top bit: 1[val >= p/2]
                no_top = ok1_top[:, None] & ok2_top[None, :]
                k_top = (val >= p / 2).astype(np.int64)
                assert (k_top[no_top] == 0).all()
                c00t = int(no_top.sum())
                c10t = int(((k_top == 0) & (~no_top)).sum())
                c11t = int(((k_top == 1) & (~no_top)).sum())
                p_no_t = c00t / tot
                q_top_sum += p_no_t
                tv_top_sum += 0.5 * (
                    p_no_t
                    + abs(c10t / tot - 0.5 * (1 - p_no_t))
                    + abs(c11t / tot - 0.5 * (1 - p_no_t))
                )
        denom = (p - 1) * p
        s_lsb = int(S_lsb.sum())
        s_top = int(S_top.sum())
        q_lsb_ex = (s_lsb / p) * (((L - 1) / L) * ((s_lsb - 1) / (p - 1)) + 1.0 / L)
        q_top_ex = (s_top / p) * (((L - 1) / L) * ((s_top - 1) / (p - 1)) + 1.0 / L)
        assert abs(q_lsb_sum / denom - q_lsb_ex) < 1e-12
        assert abs(q_top_sum / denom - q_top_ex) < 1e-12
        print(
            f"  CW mod p={p:3d}, n={n} (2^2n={L*L:2d}): "
            f"LSB E[q]={q_lsb_sum/denom:.5f} (ex={q_lsb_ex:.5f}), E[TV]={tv_lsb_sum/denom:.5f}; "
            f"TOP E[q]={q_top_sum/denom:.5f} (ex={q_top_ex:.5f}), E[TV]={tv_top_sum/denom:.5f} (limit 1/16=0.06250)"
        )

    # Multiplicative mod 2^N (N = 2n, n >= 2), averaged over all odd a in [1, 2^N)
    for n in [2, 3, 4, 5]:
        L = 1 << n
        N = 2 * n
        MOD = 1 << N
        x = np.arange(L)
        odds = np.arange(1, MOD, 2)
        tv1_sum = 0.0
        tv2_sum = 0.0
        q1_sum = 0.0
        r2_sum = 0.0
        q2_sum = 0.0
        pE2_sum = 0.0
        for a in odds:
            z1 = (a * L * x) % MOD
            z2 = (a * x) % MOD
            val = (z1[:, None] + z2[None, :]) % MOD
            # t=1 top bit, A = B = {z < MOD/4}
            no1 = (z1 < MOD // 4)[:, None] & (z2 < MOD // 4)[None, :]
            k1 = val >> (N - 1)
            assert (k1[no1] == 0).all()
            tot = float(L * L)
            pno = no1.sum() / tot
            q1_sum += pno
            c10 = ((k1 == 0) & (~no1)).sum() / tot
            c11 = ((k1 == 1) & (~no1)).sum() / tot
            tv1_sum += 0.5 * (pno + abs(c10 - 0.5 * (1 - pno)) + abs(c11 - 0.5 * (1 - pno)))
            # t=2 top 2 bits, A = B = {z < MOD/2}
            no2 = (z1 < MOD // 2)[:, None] & (z2 < MOD // 2)[None, :]
            k2 = val >> (N - 2)
            pno2 = no2.sum() / tot
            E2 = (k2 == 1) | (k2 == 2)
            r2_sum += (E2 & no2).sum() / tot
            q2_sum += pno2
            pE2_sum += E2.sum() / tot
            t2 = 0.0
            for y in range(4):
                t2 += abs(((k2 == y) & no2).sum() / tot - 0.25 * pno2)
                t2 += abs(((k2 == y) & (~no2)).sum() / tot - 0.25 * (1 - pno2))
            tv2_sum += 0.5 * t2
        no_odds = len(odds)
        assert abs(q1_sum / no_odds - (1 / 16 + 3 / (16 * L))) < 1e-12
        assert abs(r2_sum / no_odds - (3 / 16 + 1 / (16 * L))) < 1e-12
        assert abs(q2_sum / no_odds - (1 / 4 + 1 / (4 * L))) < 1e-12
        assert abs(pE2_sum / no_odds - 0.5) < 1e-12
        lb2 = 2 * (r2_sum / no_odds) - (q2_sum / no_odds) + 0.5 - (pE2_sum / no_odds)
        assert abs(lb2 - (1 / 8 - 1 / (8 * L))) < 1e-12
        print(
            f"  Mult mod 2^{N} (n={n}): t=1 E[q]={q1_sum/no_odds:.5f}, E[TV]={tv1_sum/no_odds:.5f} (lb={1/16+3/(16*L):.5f}); "
            f"t=2 E[TV]={tv2_sum/no_odds:.5f} (lb=1/8-1/(8L)={lb2:.5f})"
        )


def verify_step6_ec_attack():
    print("\n=== 4. Literal Table 2 Step 6 fixed linear EC matrix H attack ===")
    # Systematic parity-check matrix H = [I_c | P] of size c x M (M=64, c=16, code corrects wt <= t_dec)
    # Alice's device flips <= k <= c bits in positions {0..k-1} so (H X2')[:k] == secret chunk of X1!
    rng = np.random.default_rng(11)
    M_len, c, k = 64, 16, 4
    P = rng.integers(0, 2, size=(c, M_len - c), dtype=np.uint8)
    H = np.hstack([np.eye(c, dtype=np.uint8), P])
    ok_leak = 0
    max_flips = 0
    trials = 500
    for _ in range(trials):
        Y2 = rng.integers(0, 2, size=M_len, dtype=np.uint8)
        X2 = Y2.copy()  # zero channel noise
        secret = rng.integers(0, 2, size=k, dtype=np.uint8)
        s_hon = (H @ X2) % 2
        delta = (secret ^ s_hon[:k]) % 2
        X2_cheat = X2.copy()
        X2_cheat[:k] ^= delta  # flips at most k bits; avg k/2
        s_A = (H @ X2_cheat) % 2
        flips = int((X2_cheat ^ Y2).sum())
        max_flips = max(max_flips, flips)
        # Eve reads s_A[:k] directly in the clear!
        if np.array_equal(s_A[:k], secret):
            ok_leak += 1
        # Verify Bob's syndrome difference equals H @ e (and since supp(e) subset {0..k-1}, Bob recovers e exactly)
        s_B = (H @ Y2) % 2
        assert np.array_equal((s_A ^ s_B) % 2, (H @ (X2_cheat ^ Y2)) % 2)
    print(f"  Exact k={k}-bit leak per run (M={M_len}, c={c}): {ok_leak}/{trials} exact matches, max_flips={max_flips} (rate <= {max_flips/M_len:.4f})")


def verify_zeroed_pe_bound():
    print("\n=== 5. Zeroed secret PE subset (size k) exact joint TV check ===")
    # Convention: X_tilde_1^{(j)} in F_2^n is the UNZEROED day-1 string (known to A_j);
    # X_1^{(j)} is obtained by setting coordinates in a uniform random k-subset P_j subset [n] to 0.
    # A_j computes bt_j = <v_j, X_tilde_1^{(j)}> and stays honest iff bt_j = 1;
    # the bit entering K_1 is b_j = <v_j, X_1^{(j)}>.
    from itertools import combinations, product

    def exact_zeroed_tv(n_len, kk, w1, w2):
        qd1 = comb(n_len - w1, kk) / comb(n_len, kk)
        qs1 = (comb(n_len - w1, kk - w1) / comb(n_len, kk)) if kk >= w1 else 0.0
        qd2 = comb(n_len - w2, kk) / comb(n_len, kk)
        qs2 = (comb(n_len - w2, kk - w2) / comb(n_len, kk)) if kk >= w2 else 0.0
        e0 = 0.25 * (qd1 - qs1) * (qd2 - qs2)
        e_tot = qs1 * qs2
        e1 = e_tot - e0
        tv_unif = 0.5 * (abs(e0) + abs(e1))
        tv_marg = 0.5 * (abs(e0 - 0.25 * e_tot) + abs(e1 - 0.75 * e_tot))
        return tv_unif, tv_marg

    # Exact brute-force verification on small cases including q_sub > 0!
    for n_s, k_s, w1_s, w2_s in [(2, 1, 1, 1), (3, 1, 1, 2), (3, 2, 1, 2)]:
        v1_s = [1] * w1_s + [0] * (n_s - w1_s)
        v2_s = [1] * w2_s + [0] * (n_s - w2_s)
        counts = np.zeros((2, 2))
        for x1 in product([0, 1], repeat=n_s):
            bt1 = sum(a * b for a, b in zip(v1_s, x1)) % 2
            for x2 in product([0, 1], repeat=n_s):
                bt2 = sum(a * b for a, b in zip(v2_s, x2)) % 2
                a2 = 0 if (bt1 == 1 and bt2 == 1) else 1
                for P1 in combinations(range(n_s), k_s):
                    b1 = sum(v1_s[i] * x1[i] for i in range(n_s) if i not in P1) % 2
                    for P2 in combinations(range(n_s), k_s):
                        b2 = sum(v2_s[i] * x2[i] for i in range(n_s) if i not in P2) % 2
                        counts[a2, b1 ^ b2] += 1
        P = counts / counts.sum()
        pA = P.sum(axis=1, keepdims=True)
        pK = P.sum(axis=0, keepdims=True)
        tv_u_br = 0.5 * np.abs(P - pA * 0.5).sum()
        tv_m_br = 0.5 * np.abs(P - pA * pK).sum()
        tv_u_ex, tv_m_ex = exact_zeroed_tv(n_s, k_s, w1_s, w2_s)
        assert abs(tv_u_br - tv_u_ex) < 1e-12
        assert abs(tv_m_br - tv_m_ex) < 1e-12
        print(f"  Brute match n={n_s}, k={k_s}, w1={w1_s}, w2={w2_s}: TV(vs U_1)={tv_u_ex:.6f}, TV(vs P_K)={tv_m_ex:.6f}")

    # Larger random linear hash example (n=32, ell=3, k=2) verified by joint MC
    rng = np.random.default_rng(99)
    n, ell, k = 32, 3, 2
    t = n - ell
    M = rng.integers(0, 2, size=(t, 2 * n), dtype=np.uint8)
    A = M[:, ell + 1 : n].T
    ns = gf2_nullspace(A)
    assert len(ns) >= 1
    alpha = ns[0]
    v1 = (M[:, :n].T @ alpha) % 2
    v2 = (M[:, n:].T @ alpha) % 2
    assert not v1[ell + 1 :].any()
    w1, w2 = int(v1.sum()), int(v2.sum())
    tv_u_ex, tv_m_ex = exact_zeroed_tv(n, k, w1, w2)
    # Monte Carlo on joint (A_2, b1^b2)
    trials = 40000
    counts = np.zeros((2, 2), dtype=np.int64)
    idx1 = np.where(v1 == 1)[0]
    idx2 = np.where(v2 == 1)[0]
    for _ in range(trials):
        x1 = rng.integers(0, 2, size=n, dtype=np.uint8)
        x2 = rng.integers(0, 2, size=n, dtype=np.uint8)
        bt1 = int(x1[idx1].sum() & 1)
        bt2 = int(x2[idx2].sum() & 1)
        a2 = 0 if (bt1 == 1 and bt2 == 1) else 1
        p1 = rng.choice(n, size=k, replace=False)
        p2 = rng.choice(n, size=k, replace=False)
        x1[p1] = 0
        x2[p2] = 0
        b1 = int(x1[idx1].sum() & 1)
        b2 = int(x2[idx2].sum() & 1)
        counts[a2, b1 ^ b2] += 1
    P = counts / counts.sum()
    tv_u_mc = 0.5 * np.abs(P - P.sum(axis=1, keepdims=True) * 0.5).sum()
    assert abs(tv_u_mc - tv_u_ex) < 0.015
    print(f"  n={n}, ell={ell}, k={k}, wt(v1)={w1}, wt(v2)={w2}: MC TV(vs U_1)={tv_u_mc:.5f} (exact={tv_u_ex:.6f}, vs P_K={tv_m_ex:.6f})")


def verify_upper_bounds_and_rates():
    print("\n=== 6. Fourier upper bound (m + 1/2) * 2^{-m} vs exact XOR TV (t <= n regime) ===")
    for m in [2, 3, 4, 5, 6, 8]:
        N = 8  # t = 3
        W = np.array([[(-1) ** (bin(a & b).count("1") & 1) for b in range(N)] for a in range(N)], dtype=np.float64)
        joint = np.zeros((m, N, N))
        for t in range(N):
            u = np.zeros(N); u[t:] = 1.0 / (N - t)
            uh = W @ u
            us = np.zeros(N)
            if t < N - 1:
                us[t + 1 :] = 1.0 / (N - t - 1)
            ush = W @ us
            for j in range(m):
                if j > 0 and t == N - 1:
                    continue
                p_ev = ((N - t - 1) / N) ** j * (1.0 / N) * ((N - t) / N) ** (m - 1 - j)
                dh = (ush ** j) * (uh ** (m - 1 - j)) * W[:, t]
                joint[j, t, :] += p_ev * (W @ dh) / N
        tv = 0.5 * np.abs(joint - joint.sum(axis=2, keepdims=True) / N).sum()
        ub = (m + 0.5) * (2.0 ** (-m))
        assert tv <= ub + 1e-12
        print(f"  m={m}, t=3 (D=9): exact TV={tv:.6f}, 2^-m={2**-m:.6f}, UB (m+0.5)*2^-m={ub:.6f}")

    print("\n=== 7. Theorem 4 representative finite-size penalty terms (priv Trevisan + OTP EC) ===")
    eps_tot = 1e-10
    for D in [10**3, 10**6, 10**9]:
        for m in [2, 3, 5, 10]:
            eps_ext = eps_tot / (6.0 * D)
            eps_s = eps_tot / (6.0 * m * D)
            c_tag = int(np.ceil(log2(3.0 * m * D / eps_tot)))
            pa_penalty = log2(m) + 5.0 * log2(6.0 * D / eps_tot)
            # Net penalty per run beyond (m-1)*r0 - m*c_EC (ignoring O(1) constant c0 and EAT sqrt term in r0)
            print(f"  D=10^{int(round(log2(D)/log2(10)))}, m={m:2d}: log2(m)+5*log2(6D/eps)={pa_penalty:.1f} bits, c_tag={c_tag} bits (eps_s={eps_s:.2e})")


if __name__ == "__main__":
    verify_theorem1()
    verify_cw_and_mult()
    verify_step6_ec_attack()
    verify_zeroed_pe_bound()
    verify_upper_bounds_and_rates()
    print("\nALL CHECKS PASSED.")
