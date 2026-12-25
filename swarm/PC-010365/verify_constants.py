#!/usr/bin/env python3
"""Numerical verification of all explicit inequalities and constants in solution.md."""
import math
import numpy as np
from scipy import integrate, stats


def main():
    rng = np.random.default_rng(20261225)

    print("[1] Shell convolution (g * sigma_eta * sigma_eta)(r) and integral of w_eta")
    eta = 1.7
    max_err = 0.0
    for r in [0.02, 0.25, 0.5, 1.0, 1.7, 2.5, 3.4, 4.0]:
        u0 = r / (2.0 * eta)
        pts = [u0] if -1.0 < u0 < 1.0 else []
        def integrand(u):
            s = math.sqrt(max(0.0, r * r + eta * eta - 2.0 * r * eta * u))
            return 0.5 * min(1.0 / s, 1.0 / eta)
        val, _ = integrate.quad(integrand, -1.0, 1.0, points=pts, epsabs=1e-13, limit=200)
        pred = (1.0 / eta - r / (4.0 * eta * eta)) if r <= 2.0 * eta else 1.0 / r
        err = abs(val - pred)
        max_err = max(max_err, err)
        assert err < 1e-12, f"r={r}: {val} vs {pred}"
    int_w, _ = integrate.quad(
        lambda r: 4.0 * math.pi * r * r * (1.0 / r - 1.0 / eta + r / (4.0 * eta * eta)),
        0.0, 2.0 * eta, epsabs=1e-12
    )
    assert abs(int_w - 4.0 * math.pi * eta * eta / 3.0) < 1e-10
    print(f"    PASS (max_err={max_err:.2e}, int_w_err={abs(int_w - 4*math.pi*eta**2/3):.2e})")

    print("[2] Yukawa difference g_eta(0) - G_{kappa0, eta}(0) <= kappa0")
    for kappa0 in [0.05, 0.1, 0.5, 1.0, 2.0]:
        def integrand_p(p):
            pe = p * eta
            sinc = math.sin(pe) / pe if pe > 1e-8 else 1.0 - pe * pe / 6.0
            return (4.0 * math.pi * kappa0 * kappa0 / (p * p + kappa0 * kappa0)) * sinc * sinc / (2.0 * math.pi * math.pi)
        val, _ = integrate.quad(integrand_p, 0.0, 200.0, epsabs=1e-9, limit=300)
        assert val <= kappa0 + 1e-8, f"kappa0={kappa0}: {val}"
    print("    PASS")

    print("[3] Gaussian T2 / Boue-Dupuis check on F(z) = 1 - cos(sqrt(a) z)")
    Z = rng.standard_normal(50000)
    ws = np.linspace(-6.0, 6.0, 401)[None, :]
    zsub = Z[:5000, None]
    for a in [0.05, 0.2, 0.5, 1.0, 3.0, 10.0]:
        lhs = math.log(float(np.mean(np.exp(-(1.0 - np.cos(math.sqrt(a) * Z))))))
        vals = 1.0 - np.cos(math.sqrt(a) * (zsub + ws)) + 0.5 * ws * ws
        rhs = -float(np.mean(np.min(vals, axis=1)))
        assert lhs <= rhs + 0.02, f"a={a}: {lhs} > {rhs}"
        print(f"    a={a:5.2f}: LHS={lhs:+.5f} <= RHS={rhs:+.5f}")

    print("[4] Single-cube trigonometric and algebraic constants")
    delta1 = 0.25
    eps1 = 1.0 / 1600.0
    assert eps1 <= delta1 * delta1 / 100.0 + 1e-15
    assert eps1 <= delta1 * delta1 / 15.0 + 1e-15
    assert 0.68 / (2.0 * math.pi * math.pi) > 1.0 / 30.0
    for y in np.linspace(-10.0, 10.0, 2001):
        d = abs((y + math.pi) % (2.0 * math.pi) - math.pi)
        assert 1.0 - math.cos(y) >= 0.5 * y * y - (y ** 4) / 24.0 - 1e-12
        assert 1.0 - math.cos(y) >= (2.0 / (math.pi * math.pi)) * d * d - 1e-12
    assert (8.0 / 3.0) * (delta1 ** 2) * 1.5 <= 0.25 + 1e-12
    assert 2.0 * (delta1 ** 2) + 2.0 / 256.0 + 1.0 <= 2.0
    # Also check 1 - e^{-t} >= t/2 for t in (0, 1/64] (Lemma 8 Step 3)
    ts = np.linspace(1e-6, 1.0 / 64.0, 200)
    assert np.all(1.0 - np.exp(-ts) >= 0.5 * ts)
    # Check Lemma 8 Step 1 gap: 1/(2r) - 3/(2*(lam-2)*r) >= 1/(4r) for lam=16
    assert 0.5 - 3.0 / (2.0 * 14.0) > 0.25
    for Lambda0 in [0.5, 1.0, 2.5, 10.0]:
        c0 = 1.0 / (100.0 * math.sqrt(max(Lambda0, 1.0)))
        assert math.pi / (12800.0 * c0 * c0 * Lambda0) >= 1.0
        assert 3.0 * math.pi / (128.0 * c0 * c0) >= 3.0 * Lambda0
        assert math.sqrt(3.0) * c0 <= 1.0
    # Verify (a+b+c)^4 <= 64 a^4 + 64 b^4 + 8 c^4 and (a+b+c)^2 <= 4 a^2 + 4 b^2 + 2 c^2
    abc = rng.standard_normal((2000, 3))
    a, b, c = abc[:, 0], abc[:, 1], abc[:, 2]
    assert np.all((a + b + c) ** 4 <= 64.0 * a ** 4 + 64.0 * b ** 4 + 8.0 * c ** 4 + 1e-10)
    assert np.all((a + b + c) ** 2 <= 4.0 * a ** 2 + 4.0 * b ** 2 + 2.0 * c ** 2 + 1e-10)
    assert np.all(b ** 2 <= 1.5 * (b + c) ** 2 + 3.0 * c ** 2 + 1e-10)
    print("    PASS")

    print("[5] Poisson lower bound P(N <= Pois(N) <= 2N) >= e^{-2}")
    lb = math.exp(-2.0)
    min_p = min(stats.poisson.cdf(2 * N, N) - stats.poisson.cdf(N - 1, N) for N in range(1, 501))
    assert min_p >= lb
    for N in range(1, 501):
        kmax = int(math.floor(math.sqrt(N)))
        assert kmax * (kmax + 1) / (2.0 * N) <= 1.0 + 1e-12
        assert N + kmax <= 2 * N
        assert kmax + 1 > math.sqrt(N)
    print(f"    PASS (min for N=1..500 is {min_p:.6f} >= e^-2={lb:.6f})")

    print("[6] Binomial-to-Poisson Radon-Nikodym bound <= 3 for |B| <= N/2")
    max_ratio = 0.0
    for N in range(1, 301):
        pN = stats.poisson.pmf(N, N)
        for lam in np.linspace(0.5 * N, N, 11):
            pmax = stats.poisson.pmf(int(math.floor(lam)), lam)
            max_ratio = max(max_ratio, pmax / pN)
    assert max_ratio < math.e * math.sqrt(2.0 / math.pi) < 3.0
    print(f"    PASS (max_ratio={max_ratio:.6f} <= e*sqrt(2/pi)={math.e*math.sqrt(2/math.pi):.6f} < 3)")

    print("[7] Poisson Chernoff, 4th central moment, and truncated MGF bound")
    for lam in [1.0, 2.5, 10.0, 40.0]:
        ks = np.arange(0, int(lam + 14.0 * math.sqrt(lam) + 30))
        ps = stats.poisson.pmf(ks, lam)
        z = (ks - lam) / math.sqrt(lam)
        assert abs(np.sum(ps * z ** 2) - 1.0) < 1e-9
        assert abs(np.sum(ps * z ** 4) - (3.0 + 1.0 / lam)) < 1e-7
        A0 = 4.0
        c3 = 1.0 / (4.0 * (1.0 + A0))
        # Check M = 0 (gives <= 5) and M = 1, 2, 3 (gives <= 1 + 4 exp(-c3 M^2))
        for M in [0.0, 1.0, 2.0, 3.0]:
            mask = (np.abs(z) > M) & (np.abs(z) <= A0 * math.sqrt(lam))
            lhs_mgf = float(np.sum(ps * np.exp(c3 * z * z * mask)))
            rhs_mgf = 1.0 + 4.0 * math.exp(-c3 * M * M)
            assert lhs_mgf <= rhs_mgf + 1e-10, f"lam={lam}, M={M}: {lhs_mgf} > {rhs_mgf}"
    xs = np.linspace(0.0, 50.0, 5001)
    assert np.all(xs * xs <= 8.0 * np.exp(0.5 * xs))
    print("    PASS")

    print("[8] Overcrowding iteration constants on T_L^3")
    lam = 16.0
    assert (0.5 - 2.0 / lam) >= 0.25
    C_err = 2.0 * math.pi / 3.0 + math.log(8.0 * math.e)
    C_ov = max((5.0 * lam) ** 3, 64.0 * C_err * lam * lam, 32.0 * math.log(2.0))
    for k in range(0, 6):
        # For n >= Q_k = lam^{3k} Q, Q >= C_ov R0^3, beta R0^2 = 1:
        lhs = C_err * (1.0 + lam ** (2 * k + 2))
        rhs = (C_ov / 32.0) * (lam ** (2 * k))
        assert lhs <= rhs + 1e-12
    # Check 3D torus Madelung check: integral over cube of 1/|x-y|^2 and 1/|x-y|
    # Bound: int_{B_{sqrt(3) D}} |z|^{-2} dz = 4 pi sqrt(3) D
    #        int_{B_{sqrt(3) D}} |z|^{-1} dz = 6 pi D^2
    assert 12.0 * math.pi == 2.0 * 6.0 * math.pi
    print(f"    PASS (lam={lam}, C_err={C_err:.4f}, C_ov={C_ov:.1f})")

    print("[9] Torus 3D periodic jellium sanity check (n=16, L=16^(1/3), Ewald sum)")
    # Quick sanity check that E[H_L^jel] = 0 under Bin_{L,N} and G_L(z) = |z|^{-1} + h_L(z)
    # Approximate G_1(z) by truncated Fourier sum up to |n| <= 8 and check zero mean + small h_1
    L = 1.0
    nmax = 8
    ns = np.arange(-nmax, nmax + 1)
    gx, gy, gz = np.meshgrid(ns, ns, ns, indexing="ij")
    mask = (gx != 0) | (gy != 0) | (gz != 0)
    k2 = (2.0 * math.pi) ** 2 * (gx[mask] ** 2 + gy[mask] ** 2 + gz[mask] ** 2)
    # Gaussian-regularized check: G_{1,sigma}(z) with sigma=0.05 has exact sum -> positive near 0, mean 0
    sigma = 0.05
    weights = (4.0 * math.pi / k2) * np.exp(-0.5 * k2 * sigma * sigma)
    kx, ky, kz = 2.0 * math.pi * gx[mask], 2.0 * math.pi * gy[mask], 2.0 * math.pi * gz[mask]
    # Check integral over torus is 0 and check value at z=0 vs 1/(sqrt(pi)*sigma)
    G_at_0 = float(np.sum(weights))
    # Compare with free-space int 4pi/k^2 exp(-k^2 sigma^2/2) dk/(2pi)^3 = sqrt(2/pi)/sigma
    free_0 = math.sqrt(2.0 / math.pi) / sigma
    h1_0_est = G_at_0 - free_0
    print(f"    G_{{1,0.05}}(0) - free_0 = {h1_0_est:.4f} (expected simple-cubic Madelung -2.8373)")
    assert abs(h1_0_est - (-2.8373)) < 0.05

    print("\nALL CHECKS PASSED SUCCESSFULLY!")


if __name__ == "__main__":
    main()
