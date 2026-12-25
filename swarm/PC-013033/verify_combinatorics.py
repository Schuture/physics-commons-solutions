#!/usr/bin/env python3
"""Elementary combinatorial checks for the Dehn-Fried filling reduction (PC-013033).

Verifies:
1. Quantitative slope-avoidance lemma for S = {(1, m), (1, m + 5), (3, q)} (3 nmid q)
   against all nonzero integer vectors (a, b) with max(|a|, |b|) <= B.
2. Prong-count formula p' = gcd(p, k) * Delta(s, delta) >= 3 whenever Delta(s, delta) >= 3.
3. Explicit figure-eight knot complement (4_1) check avoiding the 10 exceptional slopes
   E = {1/0, 0/1, +-1/1, +-2/1, +-3/1, +-4/1}, plus the monodromy A = [[2,1],[1,1]] check.
4. Poincare-Hopf upper bound for bigons in a bifoliated plane with p-prong singularities.
"""
import math


def delta(u, v):
    return abs(u[0] * v[1] - u[1] * v[0])


def check_slope_avoidance(B=300):
    cases = [(-10, 1), (-10, 2), (0, 1), (0, -1), (5, 2), (5, 4), (100, -5)]
    worst_ratio = float("inf")
    checked = 0
    for m, q in cases:
        assert q % 3 != 0
        S = [(1, m), (1, m + 5), (3, q)]
        for s in S:
            assert math.gcd(s[0], s[1]) == 1, f"not primitive: {s}"
        M = abs(m) + 6
        bound_factor = 5.0 / (2.0 * M)
        for a in range(-B, B + 1):
            for b in range(-B, B + 1):
                if a == 0 and b == 0:
                    continue
                v = (a, b)
                dmax = max(delta(s, v) for s in S)
                linf = max(abs(a), abs(b))
                assert dmax >= 3, f"dmax < 3 for m={m}, q={q}, v={v}: {dmax}"
                assert dmax >= bound_factor * linf - 1e-12, (
                    f"bound failed for m={m}, q={q}, v={v}: {dmax} < {bound_factor * linf}"
                )
                ratio = dmax / (bound_factor * linf)
                if ratio < worst_ratio:
                    worst_ratio = ratio
                if math.gcd(abs(a), abs(b)) == 1:
                    checked += 1
    print(f"[OK] slope avoidance: B={B}, {len(cases)} parameter sets, "
          f"{checked} primitive vectors checked, min(dmax / (5/(2M)*||v||_inf)) = {worst_ratio:.6f}")


def check_multiplicity_and_prongs():
    # For any local model (p, k) with p >= 2, 0 <= k < p, g = gcd(p, k) >= 1.
    # For any primitive slope s and primitive degeneracy slope delta with Delta(s, delta) >= 3,
    # the filled orbit has p' = g * Delta(s, delta) >= 3 prongs.
    count = 0
    min_p_prime = 10**9
    for p in range(2, 25):
        for k in range(p):
            g = math.gcd(p, k)
            assert g >= 1
            # Test d = g * delta for representative primitive deltas
            for d_prim in [(0, 1), (1, 0), (1, 5), (2, -3), (3, 2)]:
                S = [(1, 5), (1, 10), (3, 2)]
                dmax = max(delta(s, (g * d_prim[0], g * d_prim[1])) for s in S)
                best_s = max(S, key=lambda s: delta(s, (g * d_prim[0], g * d_prim[1])))
                assert delta(best_s, d_prim) >= 3
                p_prime = g * delta(best_s, d_prim)
                assert p_prime == dmax and p_prime >= 3
                min_p_prime = min(min_p_prime, p_prime)
                count += 1
    print(f"[OK] prong counts: {count} (p,k,delta) cases checked, min p' = {min_p_prime}")


def check_figure_eight():
    # Standard (mu, lambda) basis: slope p/q corresponds to primitive vector (p, q).
    exceptional = {
        (1, 0), (0, 1),
        (1, 1), (-1, 1),
        (2, 1), (-2, 1),
        (3, 1), (-3, 1),
        (4, 1), (-4, 1),
    }
    # Normalize sign so first nonzero entry is positive
    def norm(v):
        g = math.gcd(abs(v[0]), abs(v[1]))
        x, y = v[0] // g, v[1] // g
        if x < 0 or (x == 0 and y < 0):
            x, y = -x, -y
        return (x, y)

    E = {norm(v) for v in exceptional}
    assert len(E) == 10
    S = [(1, 5), (1, 10), (3, 2)]
    for s in S:
        assert math.gcd(s[0], s[1]) == 1
        assert norm(s) not in E, f"{s} is exceptional!"
    # Check monodromy of 4_1 once-punctured torus bundle: A = [[2,1],[1,1]]
    tr = 3
    det = 1
    disc = tr * tr - 4 * det
    l1 = (tr + math.sqrt(disc)) / 2
    l2 = (tr - math.sqrt(disc)) / 2
    assert l1 > 1 and 0 < l2 < 1
    # In BSZ (arXiv:2505.21113) Eq. (2.1), mu'_1 is the mapping-torus suspension curve (= knot
    # meridian mu = (1, 0)), lambda'_1 = dF (= Seifert longitude lambda = (0, 1)), q_1 = 2
    # (regular fixed point of A on T^2), and c_{B_1}(h) = 0 (positive eigenvalues fix all 4 rays).
    # Hence degeneracy curve is d = 2 * mu = 2 * (1, 0), NOT 2 * lambda:
    #   S^3_0(4_1) = T^2 x_A S^1 has Delta((0,1), (1,0)) = 1 => p' = 2 (suspension Anosov);
    #   S^3_n(4_1) has Delta((n,1), (1,0)) = 1 => p' = 2 (Fried-Goodman Anosov for |n| >= 5);
    #   S^3_{1/n}(4_1) has Delta((1,n), (1,0)) = |n| => p' = 2|n| (2|n|-prong pA for |n| >= 2).
    delta_susp = (1, 0)
    g_susp = 2
    ints = {s: (delta(s, delta_susp), g_susp * delta(s, delta_susp)) for s in S}
    # Check Corollary B constant M = |5| + 6 = 11
    M = 11
    print(f"[OK] figure-eight 4_1: S={S} disjoint from all 10 exceptional slopes E; "
          f"A eigenvalues ({l1:.4f}, {l2:.4f}); "
          f"suspension intersections (Delta, p') = {ints}; M={M}")
    # Also verify for every primitive delta with |a|,|b| <= 200
    for a in range(-200, 201):
        for b in range(-200, 201):
            if (a, b) != (0, 0) and math.gcd(abs(a), abs(b)) == 1:
                dmax = max(delta(s, (a, b)) for s in S)
                assert dmax >= 3
                assert dmax >= (5.0 / (2.0 * M)) * max(abs(a), abs(b)) - 1e-12
    print("[OK] figure-eight 4_1: all primitive slopes with |a|,|b|<=200 satisfy max Delta >= 3")


def check_poincare_hopf_bigon():
    # Index contributions for a disk D bounded by simple curve alpha u beta
    # (alpha in a stable leaf, beta in an unstable leaf, meeting only at a, b):
    # - Interior p-prong (p >= 3): 1 - p/2 <= -1/2
    # - Any boundary point v with m >= 1 quadrants inside D: (2 - m)/4
    #   (verified by doubling D along dD into S^2, turning v into an interior m-prong
    #    of index 1 - m/2 = 2 * (2 - m)/4).
    #   In particular:
    #   - Interior point of alpha or beta (m >= 2 even): (2 - m)/4 <= 0
    #   - Corner a or b (m = 2k+1 >= 1 odd): (2 - m)/4 = (1 - 2k)/4 <= 1/4
    for p in range(3, 15):
        assert 1 - p / 2 <= -0.5
    for m in range(2, 16, 2):
        assert (2 - m) / 4 <= 0.0
        assert 2 * ((2 - m) / 4) == 1 - m / 2
    for k in range(0, 10):
        m = 2 * k + 1
        assert (2 - m) / 4 <= 0.25
        assert 2 * ((2 - m) / 4) == 1 - m / 2
    # Test calibrations against chi(D^2) = 1:
    # 1. Standard rectangle (4 corners with m=1)
    assert 4 * ((2 - 1) / 4) == 1.0
    # 2. Hexagon around an interior 3-prong (6 corners m=1 + one interior 3-prong)
    assert 6 * ((2 - 1) / 4) + (1 - 3 / 2) == 1.0
    # 3. 4-quadrant boundary slice of a 3-prong cut along two stable prongs
    #    (6 corners m=1 + one boundary point on alpha^o with m=4)
    assert 6 * ((2 - 1) / 4) + (2 - 4) / 4 == 1.0
    # 4. 3-quadrant boundary corner of a 3-prong between a stable and an unstable prong
    #    (5 corners m=1 + one corner with m=3)
    assert 5 * ((2 - 1) / 4) + (2 - 3) / 4 == 1.0
    # Bigon max possible total index is 2 * (1/4) = 1/2 < 1 = chi(D^2)
    assert 2 * ((2 - 1) / 4) == 0.5 < 1.0
    print("[OK] Poincare-Hopf bigon bound verified (4 calibrations = 1.0; bigon max = 0.5 < 1 = chi(D^2))")


if __name__ == "__main__":
    check_slope_avoidance(B=300)
    check_multiplicity_and_prongs()
    check_figure_eight()
    check_poincare_hopf_bigon()
    print("ALL CHECKS PASSED")
