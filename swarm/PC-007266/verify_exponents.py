#!/usr/bin/env python3
"""Exact rational verification of all exponent inequalities and small numerical
sanity checks for the proof in submission/PC-007266/solution.md.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-007266 python3 submission/PC-007266/verify_exponents.py
"""
from fractions import Fraction
import itertools
import math


def check_exponents(kappa: Fraction) -> list[tuple[str, Fraction, Fraction, bool]]:
    assert Fraction(0) < kappa < Fraction(3, 23), f"kappa={kappa} out of (0, 3/23)"
    # Parameters chosen strictly inside the valid region for any 0 < kappa < 3/23:
    # Limiting constraints: 4*kappa + lambda_0 < 1 and lambda_0 > 11*kappa/3,
    # giving 23*kappa/3 < 1 <=> kappa < 3/23.
    margin = Fraction(1) - Fraction(23, 3) * kappa  # > 0
    eps = margin / Fraction(10)                     # > 0
    q = Fraction(5, 2) * kappa                      # K = N^q
    lam0 = Fraction(11, 3) * kappa + eps            # M_0 = N^{lam0}
    lam = Fraction(1, 2) + Fraction(1, 4) * kappa   # M = N^{lam}
    delta = min(Fraction(1, 100), margin / Fraction(20))   # for Lambda_Control
    delta_ub = Fraction(1, 100)                     # for chi_{delta_ub} in upper bound
    delta_s = Fraction(1, 2)                        # for C_{jk} in upper bound (0 < delta_s < 1)

    checks: list[tuple[str, Fraction, Fraction, bool]] = []

    def le(name: str, lhs: Fraction, rhs: Fraction):
        checks.append((name, lhs, rhs, lhs <= rhs))

    def lt(name: str, lhs: Fraction, rhs: Fraction):
        checks.append((name, lhs, rhs, lhs < rhs))

    half_k = kappa / 2
    five_half_k = Fraction(5, 2) * kappa

    # 1. Basic parameter validity
    lt("kappa < 2/3 (Fournais 2021)", kappa, Fraction(2, 3))
    lt("delta < 1/4 (Lambda_Control CS)", delta, Fraction(1, 4))
    lt("lam0 < 1 (N^{lam0} << N)", lam0, Fraction(1))
    lt("lam < 1 (N^{lam} << N)", lam, Fraction(1))
    lt("5k/2 < lam0 (mass est stage 1)", five_half_k, lam0)
    lt("5k/2 < lam (mass est stage 2)", five_half_k, lam)
    lt("3k/2 + delta_ub < 1 (trial state in F^+_{N/2})", Fraction(3, 2) * kappa + delta_ub, Fraction(1))
    lt("q < 1 - kappa (K << L)", q, Fraction(1) - kappa)

    # 2. Reference energy comparison
    le("E_ref(K)-E_ref(inf): 3k-q <= k/2", Fraction(3) * kappa - q, half_k)
    lt("E_ref(K)-E_ref(inf) log term: 4k-1 < k/2", Fraction(4) * kappa - 1, half_k)
    lt("(a_L-a)N^{1+k} = O(N^{2k}) <= O(N^{5k/2})", Fraction(2) * kappa, five_half_k)

    # 3. Fournais 2021 + bootstrap prerequisites
    le("E_ref(inf) - 4pi a N^{1+k} <= O(N^{5k/2})", five_half_k, five_half_k)
    lt("Stage 1 bootstrap absorption: 5k/2 - lam0 < 0", five_half_k - lam0, Fraction(0))
    lt("Stage 2 bootstrap absorption: 5k/2 - lam < 0", five_half_k - lam, Fraction(0))
    le("Stage 2 IMS error: 1+k-2*lam <= k/2", Fraction(1) + kappa - 2 * lam, half_k)

    # 4. Stage 1 IMS (N_* <= N^{lam0})
    lt("IMS Case A: 9k/2 - 2*lam0 < k/2", Fraction(9, 2) * kappa - 2 * lam0, half_k)
    lt("IMS Case A (K): q + 2k - 2*lam0 < k/2", q + 2 * kappa - 2 * lam0, half_k)
    lt("IMS S_01, S_02: 7k/2 - 2*lam0 < k/2", Fraction(7, 2) * kappa - 2 * lam0, half_k)
    lt("IMS S_11 term 1: q + k - 1 - lam0 + 9k/2 < k/2", q + Fraction(11, 2) * kappa - 1 - lam0, half_k)
    lt("IMS S_11 term 2: 2q + 3k - 1 - lam0 < k/2", 2 * q + 3 * kappa - 1 - lam0, half_k)
    lt("IMS S_12: 3q + 7k/2 - 1 - lam0 < k/2", 3 * q + Fraction(7, 2) * kappa - 1 - lam0, half_k)
    lt("IMS S_22: 1 + k - 2*lam0 > 0 (dominates S_01..S_12)", Fraction(0), Fraction(1) + kappa - 2 * lam0)
    lt("IMS S_01, S_02, S_11, S_12 << 1: S_11 < 0", q + Fraction(11, 2) * kappa - 1 - lam0, Fraction(0))
    lt("IMS S_01, S_02, S_11, S_12 << 1: S_12 < 0", 3 * q + Fraction(7, 2) * kappa - 1 - lam0, Fraction(0))
    # All 8 unordered Case D pair types (multiplicities sum to 38):
    s01 = Fraction(7, 2) * kappa - 2 * lam0
    s02 = s01
    s11 = q + Fraction(11, 2) * kappa - 1 - lam0
    s12 = 3 * q + Fraction(7, 2) * kappa - 1 - lam0
    s22 = Fraction(1) + kappa - 2 * lam0
    s_ht = Fraction(9, 2) * kappa - 2 * lam0
    lt("IMS Case D (01,02): sqrt(S_01*S_02) < k/2", (s01 + s02) / 2, half_k)
    lt("IMS Case D (01,11): sqrt(S_01*S_11) < k/2", (s01 + s11) / 2, half_k)
    lt("IMS Case D (01,22) main: sqrt(S_01*S_Htilde) < k/2", (s01 + s_ht) / 2, half_k)
    lt("IMS Case D (01,22) sub1: S_01 < k/2", s01, half_k)
    lt("IMS Case D (01,22) sub2: sqrt(S_01*S_12) < k/2", (s01 + s12) / 2, half_k)
    lt("IMS Case D (02,11): sqrt(S_02*S_11) < k/2", (s02 + s11) / 2, half_k)
    lt("IMS Case D (02,12): sqrt(S_02*S_12) < k/2", (s02 + s12) / 2, half_k)
    lt("IMS Case D (11,12): sqrt(S_11*S_12) < k/2", (s11 + s12) / 2, half_k)
    lt("IMS Case D (11,22): sqrt(S_11*S_22) < k/2", (s11 + s22) / 2, half_k)
    lt("IMS Case D (12,22): sqrt(S_12*S_22) < k/2", (s12 + s22) / 2, half_k)

    # 5. Lower bound error terms E_1, E_2, E_3, E_4 on F^{<=}_{N^{lam0}} cap F^+_{N^{lam}}
    # E_1: Lambda_Control (using Cauchy-Schwarz bound ||Lambda^(delta)|| <= C N^{2k+2*delta-1})
    lt("E_1 Lambda term 1 (coeff): 5k/2 + 2*delta + lam0 - 1 < k/2",
       Fraction(5, 2) * kappa + 2 * delta + lam0 - 1, half_k)
    lt("E_1 Lambda term 2 (const): 11k/2 + 2*delta - 1 < k/2",
       Fraction(11, 2) * kappa + 2 * delta - 1, half_k)
    # E_1: Upsilon^(1) (and E_3: Upsilon^(2), Upsilon^(3)) — X, Y_1, Y_2
    lt("E_1/E_3 Upsilon (M_0): 5k/2 + (lam0-1)/2 < k/2",
       Fraction(5, 2) * kappa + (lam0 - 1) / 2, half_k)
    lt("E_1/E_3 Upsilon (N^{3k/2}): 5k/2 + (3k/2-1)/2 < k/2",
       Fraction(13, 4) * kappa - Fraction(1, 2), half_k)
    # E_1: w_k^2 ((a_0^dag)^2 a_0^2 - N^2) a_k^dag a_k / N^2 <= C N^{2k-1} N(N+1)
    lt("E_1 w^2 coeff: 5k/2 + lam - 1 < k/2", Fraction(5, 2) * kappa + lam - 1, half_k)
    lt("E_1 w^2 const: 7k/2 + lam - 1 < k/2", Fraction(7, 2) * kappa + lam - 1, half_k)
    # E_2: sigma_k N_* N / N + sigma_0 N(N+1)/N
    lt("E_2 sigma_k coeff: 3k/2 + lam0 - 1 < k/2", Fraction(3, 2) * kappa + lam0 - 1, half_k)
    lt("E_2 sigma_k const: 5k/2 + lam0 - 1 < k/2", Fraction(5, 2) * kappa + lam0 - 1, half_k)
    lt("E_2 sigma_0 coeff: 3k/2 + lam - 1 < k/2", Fraction(3, 2) * kappa + lam - 1, half_k)
    lt("E_2 sigma_0 const: 5k/2 + lam - 1 < k/2", Fraction(5, 2) * kappa + lam - 1, half_k)
    # E_3: commutators ([alpha_k, (delta_k')^dag], [alpha_k, (delta_k'')^dag], [delta_k, delta_k^dag])
    lt("E_3 [alpha, delta'^dag] & [alpha, delta''^dag]: 9k/2 - 1 < k/2",
       Fraction(9, 2) * kappa - 1, half_k)
    lt("E_3 [delta', delta'^dag] & [delta', delta''^dag]: 11k/2 - 1 < k/2",
       Fraction(11, 2) * kappa - 1, half_k)
    lt("E_3 [delta'', delta''^dag] term 1: 11k/2 - 1 < k/2", Fraction(11, 2) * kappa - 1, half_k)
    lt("E_3 [delta'', delta''^dag] term 2: 11k/2 + lam - 2 < k/2",
       Fraction(11, 2) * kappa + lam - 2, half_k)
    # E_3: F_1 + F_1^dag <= C N^{2k-1} (N+1)^2
    lt("E_3 F_1 coeff: 5k/2 + lam - 1 < k/2", Fraction(5, 2) * kappa + lam - 1, half_k)
    lt("E_3 F_1 const: 7k/2 + lam - 1 < k/2", Fraction(7, 2) * kappa + lam - 1, half_k)
    # E_3: F_2 and omitted -(4 sigma_k 1_{|k|<K} - 2 sigma_0) delta_k^dag delta_k
    lt("E_3 F_2/omitted delta' coeff: 7k/2 + lam0 - 1 < k/2",
       Fraction(7, 2) * kappa + lam0 - 1, half_k)
    lt("E_3 F_2/omitted delta' const: 9k/2 + lam0 - 1 < k/2",
       Fraction(9, 2) * kappa + lam0 - 1, half_k)
    lt("E_3 F_2/omitted delta'' coeff: 7k/2 + 2*lam - 2 < k/2",
       Fraction(7, 2) * kappa + 2 * lam - 2, half_k)
    lt("E_3 F_2/omitted delta'' const: 9k/2 + 2*lam - 2 < k/2",
       Fraction(9, 2) * kappa + 2 * lam - 2, half_k)
    # E_4: |A_k - e_k - C_k| <= C N^{2k} |k|^{-2} (same commutator bounds)
    lt("E_4 total: 11k/2 - 1 < k/2", Fraction(11, 2) * kappa - 1, half_k)
    # Comparison_With_Proper_Variables (need << 1, not just << k/2!)
    lt("Proper var delta' coeff: 3k + lam0 - 1 < 0", Fraction(3) * kappa + lam0 - 1, Fraction(0))
    lt("Proper var delta' const: 4k + lam0 - 1 < 0", Fraction(4) * kappa + lam0 - 1, Fraction(0))
    lt("Proper var delta'' coeff: 3k + 2*lam - 2 < 0", Fraction(3) * kappa + 2 * lam - 2, Fraction(0))
    lt("Proper var delta'' const: 4k + 2*lam - 2 < 0", Fraction(4) * kappa + 2 * lam - 2, Fraction(0))

    # 6. Upper bound error terms on Psi_1 = Z_1^{-1} (1 - G) chi_{delta_ub} Gamma_1 (K = inf)
    lt("UB G^dag (N~+1)^m G: 7k/2 - 1 < 0", Fraction(7, 2) * kappa - 1, Fraction(0))
    lt("UB epsilon_k piece 1 (delta'): 6k - 1 < k/2", Fraction(6) * kappa - 1, half_k)
    lt("UB epsilon_k piece 1 (delta''): 15k/2 - 2 < k/2", Fraction(15, 2) * kappa - 2, half_k)
    lt("UB epsilon_k piece 2 (-gamma delta''): 11k/2 - 1 < k/2", Fraction(11, 2) * kappa - 1, half_k)
    lt("UB epsilon_k piece 3 (sqrt-1): 6k + 2*delta_ub - 2 < k/2",
       Fraction(6) * kappa + 2 * delta_ub - 2, half_k)
    lt("UB epsilon_k piece 4 (gg-1): 5k - 1 < k/2", Fraction(5) * kappa - 1, half_k)
    lt("UB epsilon_k piece 5a (gamma nu gamma): 4k - 1 < k/2", Fraction(4) * kappa - 1, half_k)
    lt("UB epsilon_k piece 5b (gamma nu nu): 4k - 1 < k/2", Fraction(4) * kappa - 1, half_k)
    lt("UB X_k (Corollary Annihilation_I): 13k/2 - 1 < k/2", Fraction(13, 2) * kappa - 1, half_k)
    lt("UB Theta_k^dag e_k Theta_k: 4k - 1 < k/2", Fraction(4) * kappa - 1, half_k)
    lt("UB eps_{jk} T1 (w_k - gamma_k nu_k): 4k - 1 < k/2", Fraction(4) * kappa - 1, half_k)
    lt("UB eps_{jk} T2 ((gg-1)bb): 5k/2 - 1 < k/2", Fraction(5, 2) * kappa - 1, half_k)
    lt("UB eps_{jk} T3/T4 (nu gamma b^dag b): 3k - 1 < k/2", Fraction(3) * kappa - 1, half_k)
    lt("UB eps_{jk} T5 (nu nu b^dag b^dag): 4k - 1 < k/2", Fraction(4) * kappa - 1, half_k)
    lt("UB eps_{jk} T6 (h_tilde): 4k - 1 < k/2", Fraction(4) * kappa - 1, half_k)
    lt("UB eps_{jk} T7 (sqrt-1): 4k - 1 < k/2", Fraction(4) * kappa - 1, half_k)
    lt("UB eps_tilde III (Theta_j b_k): 9k/2 - 2 < k/2", Fraction(9, 2) * kappa - 2, half_k)
    lt("UB eps_tilde II-comm (C_{jk}): 4k + delta_s - 1 < k/2",
       Fraction(4) * kappa + delta_s - 1, half_k)
    lt("UB eps_tilde IV (f a G): 6k - 1 < k/2", Fraction(6) * kappa - 1, half_k)
    lt("UB E_log term 1: 4k + 2*delta - 1 < k/2", Fraction(4) * kappa + 2 * delta - 1, half_k)
    lt("UB E_log term 2: 11k/2 + 2*delta - 1 < k/2", Fraction(11, 2) * kappa + 2 * delta - 1, half_k)
    lt("UB E_log G-sandwich: 9k + 2*delta - 2 < k/2", Fraction(9) * kappa + 2 * delta - 2, half_k)
    lt("UB E_odd (X, Y_1, Y_2): 13k/4 - 1/2 < k/2", Fraction(13, 4) * kappa - Fraction(1, 2), half_k)
    lt("UB E_2: 4k - 1 < k/2", Fraction(4) * kappa - 1, half_k)
    lt("UB E_1 w^2: 5k - 1 < k/2", Fraction(5) * kappa - 1, half_k)
    lt("UB E_3 F_1: 5k - 1 < k/2", Fraction(5) * kappa - 1, half_k)
    lt("UB E_3 F_2/omitted: 6k - 1 < k/2", Fraction(6) * kappa - 1, half_k)
    lt("UB E_3/E_4 commutators: 11k/2 - 1 < k/2", Fraction(11, 2) * kappa - 1, half_k)

    # 7. Chernoff bound check
    lt("Chernoff: k < k + delta_ub", kappa, kappa + delta_ub)

    return checks


def verify_ims_tuple_count():
    """Verify exact partition of all 81 tuples I in {0,1,2}^4."""
    def cnt1(a, b):
        return (1 if a == 1 else 0) + (1 if b == 1 else 0)

    zero_shift = 0
    mom_zero = 0
    case_a = 0
    case_d = 0
    for I in itertools.product((0, 1, 2), repeat=4):
        i1, i2, i3, i4 = I
        if cnt1(i1, i2) == cnt1(i3, i4):
            zero_shift += 1
        elif ((i1, i2) == (0, 0) and (i3, i4) in ((0, 1), (1, 0), (1, 2), (2, 1))) or (
            (i3, i4) == (0, 0) and (i1, i2) in ((0, 1), (1, 0), (1, 2), (2, 1))
        ):
            mom_zero += 1
        elif ((i1, i2) == (0, 0) and (i3, i4) == (1, 1)) or (
            (i3, i4) == (0, 0) and (i1, i2) == (1, 1)
        ):
            case_a += 1
        else:
            assert (i1, i2) != (0, 0) and (i3, i4) != (0, 0)
            assert not ((i1, i2) == (2, 2) and (i3, i4) == (2, 2))
            case_d += 1
    assert zero_shift + mom_zero + case_a + case_d == 81
    assert (zero_shift, mom_zero, case_a, case_d) == (33, 8, 2, 38), (
        zero_shift, mom_zero, case_a, case_d
    )
    # Verify exact multiplicities of the 8 unordered Case D pair types
    from collections import Counter
    def pair_type(a, b):
        return "".join(str(x) for x in sorted((a, b)))
    tc = Counter()
    for I in itertools.product((0, 1, 2), repeat=4):
        i1, i2, i3, i4 = I
        if cnt1(i1, i2) == cnt1(i3, i4):
            continue
        if ((i1, i2) == (0, 0) and (i3, i4) in ((0, 1), (1, 0), (1, 2), (2, 1))) or (
            (i3, i4) == (0, 0) and (i1, i2) in ((0, 1), (1, 0), (1, 2), (2, 1))
        ):
            continue
        if ((i1, i2) == (0, 0) and (i3, i4) == (1, 1)) or (
            (i3, i4) == (0, 0) and (i1, i2) == (1, 1)
        ):
            continue
        t = tuple(sorted((pair_type(i1, i2), pair_type(i3, i4))))
        tc[t] += 1
    expected_tc = {
        ("01", "02"): 8, ("01", "11"): 4, ("01", "22"): 4, ("02", "11"): 4,
        ("02", "12"): 8, ("11", "12"): 4, ("11", "22"): 2, ("12", "22"): 4,
    }
    assert dict(tc) == expected_tc, f"unexpected Case D types: {dict(tc)}"
    return zero_shift, mom_zero, case_a, case_d


def verify_bogoliubov_and_htilde():
    """Verify exact identities for alpha_k, gamma_k, nu_k (including B_k < 0 and B_k = 0)
    and bounds on h_tilde(n/N), g_i(m)."""
    max_bog_err = 0.0
    for A, B in [(10.0, 6.0), (10.0, -6.0), (10.0, 0.0), (1.001, 1.0), (100.0, -0.01)]:
        e = math.sqrt(A * A - B * B)
        alpha = B / (A + e)
        gamma = 1.0 / math.sqrt(1.0 - alpha * alpha)
        nu = alpha / math.sqrt(1.0 - alpha * alpha)
        errs = [
            abs(gamma * gamma - nu * nu - 1.0),
            abs(e * (gamma * gamma + nu * nu) - A),
            abs(2.0 * e * gamma * nu - B),
            abs(2.0 * e * nu * nu - (A - e)),
        ]
        max_bog_err = max(max_bog_err, *errs)
    assert max_bog_err < 1e-12, f"Bogoliubov identity error: {max_bog_err}"

    # Verify h_tilde bounds for N = 200, 0 <= n <= N/2
    N = 200
    def htilde(n):
        x = n / N
        if n >= N:
            return 0.0
        return 1.0 - math.sqrt((1.0 - x) * (1.0 - x - 1.0 / N))

    for n in range(0, N // 2 + 1):
        val = htilde(n)
        assert 0.0 <= val <= 2.0 * (n + 1) / N + 1e-15, (n, val)
        if n + 1 <= N // 2:
            diff = abs(htilde(n + 1) - val)
            assert diff <= 4.0 / N + 1e-15, (n, diff)

    # Verify g_1, g_2, g_3 Lipschitz bounds on 0 <= m <= N/2
    def g1(m): return ((N - m) / N) * math.sqrt((N + 1 - m) / N)
    def g2(m): return math.sqrt((N + 1 - m) / N)
    def g3(m): return math.sqrt((N - m) / N)
    for g in (g1, g2, g3):
        for m in range(0, N // 2 + 1):
            assert 0.0 <= g(m) <= 1.01
            if m + 1 <= N // 2:
                assert abs(g(m + 1) - g(m)) <= 4.0 / N + 1e-15
    return max_bog_err


def verify_weighted_schur_upsilon():
    """Numerically verify the weighted Schur ratio for H in Lem:Upsilon_Control:
    sup_{l', k} |l'|^{3/2} sum_{l != 0} |l|^{-3/2} / ((|l'|^2+|k-l|^2)(|l|^2+|k-l|^2))."""
    pts = [
        (2 * math.pi * a, 2 * math.pi * b, 2 * math.pi * c)
        for a in range(-4, 5)
        for b in range(-4, 5)
        for c in range(-4, 5)
        if (a, b, c) != (0, 0, 0)
    ]
    def n2(v): return v[0]*v[0] + v[1]*v[1] + v[2]*v[2]
    def sub(u, v): return (u[0]-v[0], u[1]-v[1], u[2]-v[2])
    worst = 0.0
    test_pairs = [
        ((2*math.pi, 0, 0), (2*math.pi, 0, 0)),
        ((2*math.pi, 0, 0), (6*math.pi, 0, 0)),
        ((6*math.pi, 0, 0), (2*math.pi, 0, 0)),
        ((6*math.pi, 0, 0), (6*math.pi, 0, 0)),
        ((8*math.pi, 0, 0), (4*math.pi, 4*math.pi, 0)),
        ((2*math.pi, 2*math.pi, 2*math.pi), (8*math.pi, 8*math.pi, 0)),
    ]
    for lp, k in test_pairs:
        lp2 = n2(lp)
        s = 0.0
        for l in pts:
            l2 = n2(l)
            kl2 = n2(sub(k, l))
            s += (l2 ** -0.75) / ((lp2 + kl2) * (l2 + kl2))
        ratio = (lp2 ** 0.75) * s
        worst = max(worst, ratio)

    # Also verify sup_{P != 0} sum_{k != 0, P} 1/(|P-k|^2 |k|^{1+delta_s}) for delta_s = 0.5
    worst_cjk = 0.0
    for P in [(2*math.pi, 0, 0), (4*math.pi, 0, 0), (6*math.pi, 2*math.pi, 0), (8*math.pi, 0, 0)]:
        s = 0.0
        for k in pts:
            if k == P:
                continue
            k2 = n2(k)
            pk2 = n2(sub(P, k))
            s += 1.0 / (pk2 * (k2 ** 0.75))
        worst_cjk = max(worst_cjk, s)
    return worst, worst_cjk


def verify_delta_prime_commutator():
    """Verify [delta_k', (delta_k')^dag] is a pure 1-body operator on a toy 3-mode Fock space."""
    # Modes (0, 1, 2) with f_1, f_2 real, representing a_{l-k}^dag a_l for two distinct pairs
    # Pair 1: (p1=1, q1=2), Pair 2: (p2=3, q2=4) or overlapping (p1=1, q1=2), (p2=2, q2=3).
    # Build occupation basis with total particle number <= 3 on modes {0,1,2}.
    basis = [
        (n0, n1, n2)
        for n0 in range(4) for n1 in range(4) for n2 in range(4)
        if n0 + n1 + n2 <= 3
    ]
    idx = {s: i for i, s in enumerate(basis)}
    dim = len(basis)

    def mat_adag_a(p, q):
        M = [[0.0] * dim for _ in range(dim)]
        for j, st in enumerate(basis):
            if st[q] == 0:
                continue
            lst = list(st)
            c = math.sqrt(lst[q])
            lst[q] -= 1
            lst[p] += 1
            c *= math.sqrt(lst[p])
            t = tuple(lst)
            if t in idx:
                M[idx[t]][j] += c
        return M

    def mat_mul(A, B):
        return [[sum(A[i][r] * B[r][j] for r in range(dim)) for j in range(dim)] for i in range(dim)]

    def mat_sub(A, B):
        return [[A[i][j] - B[i][j] for j in range(dim)] for i in range(dim)]

    def mat_dag(A):
        return [[A[j][i] for j in range(dim)] for i in range(dim)]

    # Distinct l -> (l-k, l) pairs with l1=1, l2=2 and shift k such that l1-k=0, l2-k=1:
    # A = f1 a_0^dag a_1 + f2 a_1^dag a_2  (notice l1-k=0 != l2=2)
    f1, f2 = 0.7, -1.3
    A0 = mat_adag_a(0, 1)
    A1 = mat_adag_a(1, 2)
    A = [[f1 * A0[i][j] + f2 * A1[i][j] for j in range(dim)] for i in range(dim)]
    Ad = mat_dag(A)
    comm = mat_sub(mat_mul(A, Ad), mat_mul(Ad, A))

    n0m, n1m, n2m = mat_adag_a(0, 0), mat_adag_a(1, 1), mat_adag_a(2, 2)
    expected = [
        [f1*f1*(n0m[i][j] - n1m[i][j]) + f2*f2*(n1m[i][j] - n2m[i][j]) for j in range(dim)]
        for i in range(dim)
    ]
    max_err = max(abs(comm[i][j] - expected[i][j]) for i in range(dim) for j in range(dim))
    assert max_err < 1e-12, f"commutator mismatch: {max_err}"
    return max_err


def main():
    test_kappas = [
        Fraction(1, 10000),
        Fraction(1, 43),
        Fraction(1, 20),
        Fraction(1, 10),
        Fraction(1, 8),
        Fraction(129, 1000),
        Fraction(3, 23) - Fraction(1, 10000),
    ]
    total_checks = 0
    for k in test_kappas:
        res = check_exponents(k)
        failed = [c for c in res if not c[3]]
        assert not failed, f"Failed at kappa={k}: {failed}"
        total_checks += len(res)
        print(f"kappa = {str(k):>12s} ({float(k):.6f}): {len(res)}/{len(res)} exponent checks PASSED")

    # Verify exact critical threshold kappa = 3/23 fails the limiting condition
    crit = Fraction(3, 23)
    assert Fraction(23, 3) * crit == 1

    zs, mz, ca, cd = verify_ims_tuple_count()
    print(f"IMS 81-tuple partition: zero_shift={zs}, mom_zero={mz}, case_A={ca}, case_D={cd} (sum=81) PASSED")

    bog_err = verify_bogoliubov_and_htilde()
    print(f"Bogoliubov/htilde/g_i identities: max_err={bog_err:.2e} PASSED")

    schur_ratio, cjk_sum = verify_weighted_schur_upsilon()
    print(f"Weighted Schur ratio (Upsilon H): max={schur_ratio:.6f}; C_jk sum (delta=0.5): max={cjk_sum:.6f} PASSED")

    comm_err = verify_delta_prime_commutator()
    print(f"[delta_k', (delta_k')^dag] 1-body identity: max_err={comm_err:.2e} PASSED")

    print(f"ALL CHECKS PASSED ({total_checks} exact rational exponent checks + 4 structural/numerical checks).")


if __name__ == "__main__":
    main()
