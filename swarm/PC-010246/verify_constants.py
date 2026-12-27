"""Supporting checks for PC-010246. Run with Python 3.8+ and NumPy, without -O.

Test selected constants in Lemmas 2 and 4, sampled quadtree subdivisions,
a filtration example, and the arithmetic and chart radii of Proposition C.
The proof of the Euclidean separation after pullback is in Section 7.
"""
import math
from fractions import Fraction
import numpy as np


def check_numerical_inequalities():
    assert (1.001 / 0.999) * 4.0 < 5.0
    assert 3.0 * math.sqrt(2.0) / 2.0 < 2.13
    assert 2.13 * math.exp(2.13 / 20.0) / 20.0 < 0.13
    assert 2.13 * 50.0 / 1000.0 < 0.13
    assert 0.0011 * 1.13 + 0.13 + 0.0011 < 0.133
    assert 0.133 * 1.001 < 0.14
    assert math.sqrt(2.0) < 1.5
    assert 1.25 * math.sqrt(2.0) < 1.9
    assert 1.0 + 3.0 * math.sqrt(2.0) / 2.0 * (1.0 / 16.0) < 1.5
    assert (2.0 + 2.0 / 16.0) ** 2 < 5.0
    assert 0.86 / 1.14 > 0.75 and 1.14 / 0.86 < 1.34
    assert 2.0 * 1.34 * 0.057 < 0.4
    assert 2.0 * 1.14 * 0.1 < 0.4
    assert (2.0 / 3.0) * 0.05 * 0.86 > 0.02 and 0.05 * 1.14 < 0.1
    assert 0.01 / 0.86 < 0.012
    assert math.sqrt(2.0) / 30.0 > 0.047
    assert math.sqrt(2.0) + (0.012 / 0.047) < 2.0
    assert 0.5 + math.sqrt(2.0) / 3.0 < 1.5
    assert 2.0 * math.sqrt(2.0) < 3.0

    # Lattice points (a, b) in Z^2 with a^2 + b^2 < 4
    pts = [(a, b) for a in range(-3, 4) for b in range(-3, 4) if a * a + b * b < 4]
    assert len(pts) == 9 and len(pts) <= 16

    # Large-image subdivision integer m = ceil(20 * x) for x > 0.1
    for x in np.linspace(0.10001, 100.0, 10000):
        m = math.ceil(20.0 * x)
        assert m >= 3 and m < 30.0 * x
        assert 0.02 <= (x / m) * 0.86 and (x / m) * 1.14 <= 0.1

    # Cauchy on h' and the relative Taylor error on a 1/16 grid.
    # Worst case at fixed L is M=2^L. Bound lambda by the side length.
    delta = Fraction(1, 16)
    for L in range(1, 257):
        r = 10 + L
        M = 2**L
        derivative = 2**r * math.factorial(r - 1) * M
        taylor = derivative * delta**r * 2**(r-1) / math.factorial(r - 1)
        relative = taylor / (delta / (2*M))
        assert relative == Fraction(1, 65536) < Fraction(1, 20000)

    # Count closed grid cells meeting the closed unit disc, including tangencies.
    def gap(i):
        return max(i, -i-1, 0)

    cells = sum(gap(i)**2 + gap(j)**2 <= 16**2
                for i in range(-17, 17) for j in range(-17, 17))
    assert cells <= 34**2 and cells * delta**2 < 5
    assert 1 + 2.9 * math.sqrt(2) / 32 < 1.13
    assert 2 * 0.001 + 0.13 * 1.001 < 0.14
    # Area sum for a leaf with m^2 subcells; squared radii use factors of 1/2.
    for j in range(2, 13):
        side = Fraction(1, 2**j)
        for m in (1, 3, 7, 32, 127):
            assert m**2 * (delta**2 / 2) * ((side/m)**2 / 2) == delta**2 * side**2 / 4

    # Lemma 4. A red descendant requires |alpha'|^2 > exp(-m Theta)/400.
    assert (Fraction(1, 100) / Fraction(1, 5))**2 == Fraction(1, 400)
    # Check the grouping by last red depth, using z=exp(Theta).
    for B in (1, 2, 5, 17, 1000):
        for z in (Fraction(101, 100), Fraction(2), Fraction(10)):
            total = 1
            for ell in range(1, 60):
                total = B * total + 400 * (5*z)**ell
                assert ell + 1 <= 2**ell
                assert total <= 400 * (ell+1) * (5*B*z)**ell <= 400 * (16*B*z)**ell
    # Quadtree scale count J_max - 1 <= 10 + 2 * log2(M) for all M >= 2
    for m_exp in np.linspace(1.0, 100.0, 1000):
        m_val = 2.0 ** m_exp
        j_max = math.ceil(math.log2(1000.0 * m_val * m_val))
        assert j_max - 1 <= 10.0 + 2.0 * m_exp

    print(f"[PASS] Lemmas 2 and 4: {cells} grid cells; Taylor bound {relative} "
          "(L=1..256); sampled area and neutral-block bounds.")


def check_quadtree_adversarial():
    rng = np.random.default_rng(2026)
    max_leaves = 0
    max_bad_ratio = 0.0
    cases = []

    # In this test r is the actual degree of the derivative pair plus 2.
    # This tests the root count with the smallest permissible degree bound.
    # Include a multiple-root case and a constant case.
    cases.append((2, [], lambda w: np.full_like(w, 1.0 + 0.5j, dtype=complex),
                  lambda w: np.full_like(w, 0.2 - 0.3j, dtype=complex)))
    r_mult = 5
    p1_mult = np.poly([0.1 + 0.1j, 0.1 + 0.1j, 0.1 + 0.1j]) * 100.0
    p2_mult = np.poly([0.1 + 0.1001j, -0.3 - 0.2j, -0.3 - 0.2j])
    cases.append((r_mult, [0.1 + 0.1j, 0.1 + 0.1001j, -0.3 - 0.2j],
                  lambda w, p=p1_mult: np.polyval(p, w),
                  lambda w, p=p2_mult: np.polyval(p, w)))

    # 10 random clustered-root polynomials
    for _ in range(10):
        r = int(rng.integers(3, 8))
        deg = r - 2
        m_scale = 10.0 ** rng.uniform(0.5, 2.5)
        roots1 = (0.1 + 0.1j) + rng.uniform(-1e-3, 1e-3, deg) + 1j * rng.uniform(-1e-3, 1e-3, deg)
        roots2 = rng.uniform(-0.8, 0.8, deg) + 1j * rng.uniform(-0.8, 0.8, deg)
        p1 = np.poly(roots1) * m_scale
        p2 = np.poly(roots2)
        cases.append((r, list(roots1) + list(roots2),
                      lambda w, p=p1: np.polyval(p, w),
                      lambda w, p=p2: np.polyval(p, w)))

    # Breadth first, grouping the squares of each side length. The sampled
    # test cannot certify goodness everywhere. Stop at the original 1/32 cutoff.
    axis = -1.0 + (np.arange(8) + 0.5) / 4
    initial = (axis[:, None] + 1j * axis[None, :]).ravel()
    grid = np.linspace(-1.5, 1.5, 5)
    offsets = (grid[:, None] + 1j * grid[None, :]).ravel()
    quarters = np.array([-1-1j, -1+1j, 1-1j, 1+1j]) / 4

    for r, roots, p1p, p2p in cases:
        def vec_pp(w, a=p1p, b=p2p):
            return np.stack([a(w), b(w)], axis=-1)

        centers, ell = initial, 0.25
        leaves, area = 0, 0.0
        while centers.size:
            if ell <= 1 / 32:
                leaves += centers.size
                area += centers.size * ell**2
                break

            pts = centers[:, None] + ell * offsets
            vc = vec_pp(centers)
            norms = np.linalg.norm(vc, axis=-1)
            variation = np.linalg.norm(vec_pp(pts) - vc[:, None, :], axis=-1)
            bad = (norms == 0) | (variation.max(axis=1) > 0.13 * norms)
            count = int(bad.sum())
            leaves += centers.size - count
            area += (centers.size - count) * ell**2
            if not count:
                break

            assert roots, "A nonzero constant derivative should pass the variation test"
            # Distances to the entire expanded square 3Q, not just sample points.
            v = centers[bad, None] - np.asarray(roots)[None, :]
            dx = np.maximum(np.abs(v.real) - 1.5 * ell, 0)
            dy = np.maximum(np.abs(v.imag) - 1.5 * ell, 0)
            d_min = np.hypot(dx, dy).min(axis=1)
            assert np.all(d_min < 20.0 * r * ell)
            bound = 2.0 * math.pi * (r - 2) * (20 * r + 3) ** 2
            max_bad_ratio = max(max_bad_ratio, count / bound)
            assert count <= bound
            centers = (centers[bad, None] + ell * quarters).ravel()
            ell /= 2

        assert area == 4.0  # all square areas are exact dyadic rationals
        max_leaves = max(max_leaves, leaves)

    print(f"[PASS] All {len(cases)} adversarial quadtree cases passed "
          f"(max_leaves={max_leaves}, max bad/bound={max_bad_ratio:.6f}).")


def check_proposition_c():
    # In the bidisc, the distance from (s exp(i theta), 0) to the boundary
    # is the minimum of r-s and r. Equality is attained along a radius.
    # Divide lengths by r. H need not preserve these distances.
    def chart_gap(s):
        assert 0 <= s <= 1
        return min(1 - s, 1)

    old, new = chart_gap(Fraction(1)), chart_gap(Fraction(1, 2))
    assert old == 0 and new == Fraction(1, 2)
    # Non-isometric linear charts H(z,w)=(cz*z,cw*w), r=1.
    for cz, cw in ((1, 1), (2, 1), (1, 5), (Fraction(1, 2), Fraction(1, 4))):
        eta = min(new/cz, Fraction(1)/cw)
        assert eta >= new / max(cz, cw)
    print(f"[PASS] Chart gap / r: radius r -> {old}, radius r/2 -> {new}.")

    # Integer arithmetic in Z[alpha] with alpha^2 = 1 - alpha.
    # The pair (u,v) represents u + v*alpha.
    def product(x, y):
        u, v = x
        s, t = y
        return u*s + v*t, u*t + v*s - v*t

    for q in range(1, 5000):
        # floor(q*alpha+1/2) using the integer part of q*sqrt(5)
        p = (math.isqrt(5*q*q) - q + 1) // 2
        norm = p*p + p*q - q*q
        assert product((p, -q), (p+q, q)) == (norm, 0)
        assert abs(norm) >= 1
        # 0 < p+q+q*alpha < 3q iff 0 < 2p+q+q*sqrt(5) < 6q.
        assert p >= 0 and 5*q-2*p > 0 and (5*q-2*p)**2 > 5*q*q

    # For k >= 5, use phi > 8/5 and enclose the Binet correction by (5/8)^12.
    root_lo, root_hi = Fraction(2236, 1000), Fraction(2237, 1000)
    assert root_lo**2 < 5 < root_hi**2 and (1 + root_lo) / 2 > Fraction(8, 5)
    err = Fraction(5, 8)**12
    assert (1 - err) / root_hi > Fraction(445, 1000)
    assert (1 + err) / root_lo < Fraction(450, 1000)

    # sin(9*pi/20) = cos(pi/20) >= 1 - (pi/20)^2/2 and pi < 22/7.
    pi_hi = Fraction(22, 7)
    amp_lo = (1 - (pi_hi / 20)**2 / 2) / (9 * pi_hi / 20)
    assert amp_lo > Fraction(69, 100)

    # Uniform coefficient left after the earlier and later frequencies.
    lower = Fraction(69, 200) - Fraction(3, 38) - Fraction(1, 19)
    assert lower > Fraction(1, 5)
    print(f"[PASS] Golden-mean factorization and bound for 1 <= q <= 4999; "
          f"lacunary lower coefficient {lower} > 1/5.")


def check_filtration_and_siegel():
    # Degree-6 composition of two generalized Henon maps
    def h1(x, y):
        return (0.3 * y + x * x + 0.25, x)

    def h2(x, y):
        return (-0.5 * y + x ** 3 - x + 1.0, x)

    def f(x, y):
        return h2(*h1(x, y))

    r_val = 10.0
    for ax in np.linspace(r_val, 3.0 * r_val, 8):
        for th1 in np.linspace(0.0, 2.0 * math.pi, 12, endpoint=False):
            x = ax * np.exp(1j * th1)
            for ry in (0.0, 0.5, 1.0):
                for th2 in np.linspace(0.0, 2.0 * math.pi, 6, endpoint=False):
                    y = ry * ax * np.exp(1j * th2)
                    xp, yp = f(x, y)
                    assert abs(xp) >= 4.0 * abs(x) and abs(xp) >= 2.0 * abs(yp) and abs(xp) >= 4.0 * r_val

    # Golden mean Dirichlet factor and Diophantine constant
    alpha = (math.sqrt(5.0) - 1.0) / 2.0
    min_c = min(n * abs(np.exp(2j * math.pi * n * alpha) - 1.0) for n in range(1, 5000))
    assert min_c >= 4.0 / 3.0
    dirichlet_lim = math.sqrt(5.0) * math.sin(math.pi / math.sqrt(5.0)) / math.pi
    assert dirichlet_lim > 0.70
    assert math.sin(0.45 * math.pi) / (0.45 * math.pi) > 0.69

    # Check Fibonacci convergents q_k approach dirichlet_lim
    a_prev, a_curr = 1, 1
    ratios = []
    for _ in range(16):
        a_prev, a_curr = a_curr, a_prev + a_curr
        q = a_curr
        amp = abs(np.sin(math.pi * q * q * alpha) / np.sin(math.pi * q * alpha)) / q
        if q >= 8:
            assert 0.445 < q * abs(q * alpha - round(q * alpha)) < 0.450
            assert amp > 0.69
        ratios.append(amp)
    assert abs(ratios[-1] - dirichlet_lim) < 1e-4

    print(f"[PASS] Sample k=2 filtration; min n|e^(2pi i n alpha)-1| (1..4999)={min_c:.5f}, "
          f"Dirichlet limit={dirichlet_lim:.5f} (last convergent={ratios[-1]:.5f}).")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please enable assertions by running Python without -O.")
    check_proposition_c()
    check_numerical_inequalities()
    check_quadtree_adversarial()
    check_filtration_and_siegel()
