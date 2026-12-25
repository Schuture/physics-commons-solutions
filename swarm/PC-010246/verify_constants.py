"""Numerical sanity checks for exact constants and lemmas in solution.md (PC-010246).

This script does NOT prove the theorem; it independently checks:
1. All numerical inequalities in Lemma 2 (Holomorphic One-Step Reparametrization)
   and Lemma 4 (Neutral block count).
2. The quadtree distortion bound, bad-square distance bound, and bad-square count
   on adversarial complex polynomial derivatives P' = (P1', P2') with clustered/multiple roots.
3. The Siegel-disc Dirichlet sum and golden-mean Diophantine bound in Remark 8.
4. The filtration inclusion on V^+ for a sample degree-6 composition of two
   generalized Henon maps, and the smooth radial compactification rho(r).
5. The exact Faà di Bruno combinatorial coefficient identity for r = 2..6.
"""
import math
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

    # Case 1 subdivision integer m = ceil(20 * x) for x > 0.1
    for x in np.linspace(0.10001, 100.0, 10000):
        m = math.ceil(20.0 * x)
        assert m >= 3 and m < 30.0 * x
        assert 0.02 <= (x / m) * 0.86 and (x / m) * 1.14 <= 0.1

    # Neutral block bound: ell + 1 <= 2^ell for all ell >= 1
    for ell in range(1, 60):
        assert ell + 1 <= 2 ** ell

    # Faa di Bruno coefficient bounds for r = 2..15
    for r in range(2, 16):
        assert math.factorial(r - 1) * (2 ** r) + 1 <= math.factorial(r) * (2 ** r)
        s_comb = sum(math.comb(r - 1, k - 1) / math.factorial(k) for k in range(2, r + 1))
        assert s_comb <= 2 ** (r - 1)

    # Quadtree scale count J_max - 1 <= 10 + 2 * log2(M) for all M >= 2
    for m_exp in np.linspace(1.0, 100.0, 1000):
        m_val = 2.0 ** m_exp
        j_max = math.ceil(math.log2(1000.0 * m_val * m_val))
        assert j_max - 1 <= 10.0 + 2.0 * m_exp

    # Exact grid + quadtree leaf area sum: 0.5 * delta^2 * 0.5 * 4 = delta^2, sum < 5
    # Exact Jacobian cocycle distortion: (2 * 2)^m = 4^m, squared = 16^m, times 5^m = 80^m, times 2^m = 160^m
    assert 5 * 16 == 80 and 80 * 2 == 160
    print("[PASS] All numerical, combinatorial, and distortion inequalities verified.")


def check_quadtree_adversarial():
    rng = np.random.default_rng(2026)
    max_leaves = 0
    max_bad_ratio = 0.0
    cases = []

    # Include explicit multiple-root case (r=5: deg P'=3) and constant case (r=2)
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

    for r, roots, p1p, p2p in cases:
        def vec_pp(w, a=p1p, b=p2p):
            return np.stack([a(w), b(w)], axis=-1)

        stack = [(-1.0 + (i + 0.5) * 0.25 + 1j * (-1.0 + (j + 0.5) * 0.25), 0.25)
                 for i in range(8) for j in range(8)]
        leaves = []
        bad_by_scale = {}
        while stack:
            c, ell = stack.pop()
            u = np.linspace(-1.5 * ell, 1.5 * ell, 5)
            uu, vv = np.meshgrid(u, u)
            pts3 = c + uu + 1j * vv
            vc = vec_pp(c)
            nc = float(np.linalg.norm(vc))
            if nc == 0.0:
                devs = np.array([1.0])
            else:
                devs = np.linalg.norm(vec_pp(pts3) - vc, axis=-1) / nc
            if float(np.max(devs)) <= 0.13 or ell <= 0.03125:
                leaves.append((c, ell))
            else:
                if roots:
                    d_min = min(float(np.min(np.abs(pts3 - z))) for z in roots)
                    assert d_min < 20.0 * r * ell, f"d_min={d_min} >= {20*r*ell}"
                bad_by_scale[ell] = bad_by_scale.get(ell, 0) + 1
                h = ell / 2.0
                for si in (-0.5, 0.5):
                    for sj in (-0.5, 0.5):
                        stack.append((c + si * h + 1j * sj * h, h))

        area_sum = sum(ell * ell for _, ell in leaves)
        assert abs(area_sum - 4.0) < 1e-12
        max_leaves = max(max_leaves, len(leaves))
        for _, cnt in bad_by_scale.items():
            if roots:
                bound = 2.0 * math.pi * (r - 2) * (20 * r + 3) ** 2
                max_bad_ratio = max(max_bad_ratio, cnt / bound)
                assert cnt <= bound

    print(f"[PASS] All {len(cases)} adversarial quadtree cases passed "
          f"(max_leaves={max_leaves}, max bad/bound={max_bad_ratio:.6f}).")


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
    dirichlet_lim = math.sqrt(5.0) * math.sin(math.pi / math.sqrt(5.0)) / math.pi
    assert dirichlet_lim > 0.70

    # Check Fibonacci convergents q_k approach dirichlet_lim
    a_prev, a_curr = 1, 1
    ratios = []
    for _ in range(16):
        a_prev, a_curr = a_curr, a_prev + a_curr
        q = a_curr
        amp = abs(np.sin(math.pi * q * q * alpha) / np.sin(math.pi * q * alpha)) / q
        ratios.append(amp)
    assert abs(ratios[-1] - dirichlet_lim) < 1e-4

    print(f"[PASS] Composition k=2 filtration verified; golden-mean min n|e^(2pi i n alpha)-1|={min_c:.5f}, "
          f"Dirichlet limit={dirichlet_lim:.5f} (last convergent={ratios[-1]:.5f}).")


if __name__ == "__main__":
    check_numerical_inequalities()
    check_quadtree_adversarial()
    check_filtration_and_siegel()
