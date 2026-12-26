#!/usr/bin/env python3
"""
Numerical and algebraic checks for PC-005375.

0. Boost orbit of the Lorentz-invariant profile in Piccione, Eq. (98).
1. Estimates used in Lemma 1 and an upper bound for smeared Weyl correlations.
2. Finite DVS examples, binomial/Poisson thresholds, CCR, and an illustration
   of the conditional second-order term in A3. These are not simulations of
   an infinite sprinkling or tests of all-orders invariant DVS-CPQM.
3. Spacelike Wightman function, coherent vs GPSL smearing, a negative
   energy-density trial vector, and the spectral weight in A3.
4. Nonlinear steering example.

"""

import math
from decimal import Decimal, localcontext
from fractions import Fraction
import numpy as np
from scipy import integrate, linalg, special


def check_profile_support():
    """Piccione Eq. (98) in units r_C=1, with and without a time cutoff."""
    print("=== 0. Scope of Theorem A: a boost of the past hyperboloid ===")

    def profile(t, x):
        u = t * t - x * x
        if t > 0 or u < 0:
            return 0.0
        return float(u * (96 - 24 * u + u * u)) * math.exp(-float(u) / 4) / (512 * math.pi)

    # exp(eta)=b gives cosh(eta)=(b+b^{-1})/2 and sinh(eta)=(b-b^{-1})/2.
    # Do the Minkowski subtraction exactly, including for a large boost.
    rest = (Fraction(-1), Fraction(0))
    cut_time = 2
    expected = 73 * math.exp(-0.25) / (512 * math.pi)
    assert profile(1, 0) == profile(-1, 2) == 0
    assert profile(*rest) == expected > 0
    # Any proper-time selection containing s=1 retains both points, while
    # an ordinary coordinate-time cutoff can distinguish them.
    for b in map(Fraction, (1, 2, 4, 16, 2**32)):
        t, x = -(b + 1 / b) / 2, (b - 1 / b) / 2
        assert t < 0 and t * t - x * x == 1
        assert profile(t, x) == expected
        cut_profile = profile(t, x) if t >= -cut_time else 0.0
        if b == 4:
            assert (t, x) == (Fraction(-17, 8), Fraction(15, 8))
            assert rest[0] >= -cut_time > t and cut_profile == 0
            print(f"  Eq. (98), r_C=1: (-1,0) -> ({t},{x}), z^2=1 in both cases.")
            print(
                f"  Invariant g={expected:.9f} in both, cutoff t>=-2 gives "
                f"{profile(*rest):.9f} and {cut_profile:.9f}."
            )


def check_lemma1_cluster_bound():
    print("\n=== 1. Lemma 1: Uniform Exponential Cluster Bound (Weyl operators) ===")
    m = 1.0
    # Integrals in the Gaussian proof, evaluated at several (mass, gap distance)
    # pairs. The estimates themselves are proved analytically in solution.md.

    sigma_test_cases = [(1.0, 2.0), (1.0, 5.0), (1.5, 4.0), (0.7, 10.0)]
    for m_val, R_val in sigma_test_cases:
        sigma = math.sqrt(m_val / R_val)
        lhs_tail = (1.0 / (math.pi * sigma**2 * R_val**2)) * math.exp(-(sigma**2) * R_val**2 / 2.0)
        # Exact integral (1/pi) * int_R^inf exp(-sigma^2 t^2 / 2) / t dt
        exact_tail, _ = integrate.quad(
            lambda t: math.exp(-0.5 * sigma**2 * t**2) / (math.pi * t),
            R_val,
            np.inf,
            epsabs=1e-14,
            epsrel=1e-12,
        )
        assert exact_tail <= lhs_tail * (1.0 + 1e-12), f"Tail bound failed: {exact_tail} > {lhs_tail}"
        # Check erfc bound: erfc(x) <= exp(-x^2)
        x = m_val / (math.sqrt(2.0) * sigma)
        erfc_val = math.erfc(x)
        erfc_bnd = math.exp(-(x**2))
        assert erfc_val <= erfc_bnd * (1.0 + 1e-12)
        # Check S_sigma(omega) = (1/pi) int_0^inf sin(omega t)/t exp(-sigma^2 t^2/2) dt == 0.5 erf(omega/(sqrt(2)*sigma))
        omega = 1.7 * m_val
        s_num, _ = integrate.quad(
            lambda t: (
                (math.sin(omega * t) / t if t > 1e-12 else omega)
                * math.exp(-0.5 * sigma**2 * t**2)
                / math.pi
            ),
            0.0,
            30.0 / sigma,
            limit=400,
        )
        s_exact = 0.5 * math.erf(omega / (math.sqrt(2.0) * sigma))
        assert abs(s_num - s_exact) < 1e-10, f"S_sigma mismatch: {s_num} vs {s_exact}"

    # For real, nonnegative equal-time test functions, each with integral
    # one and supports at least R apart, the cross inner product c lies
    # between 0 and Delta_+(0,R) by monotonicity of K_1(mr)/r. The absolute
    # connected Weyl expectation is exp(-(norm1^2+norm2^2)/2)*(1-exp(-c)).
    # Bounding the prefactor by one gives a genuine upper bound.
    for R_val in [1.0, 2.0, 4.0, 8.0]:
        dp = m / (4.0 * math.pi**2 * R_val) * special.kv(1, m * R_val)
        corr_upper = -math.expm1(-dp)
        rhs = (1.0 + 2.0 / (math.pi * m * R_val)) * math.exp(-0.5 * m * R_val)
        assert corr_upper < rhs
        print(
            f"  R={R_val:.1f}: |corr|_upper={corr_upper:.3e}, "
            f"bound={rhs:.3e}, ratio={corr_upper / rhs:.3e}"
        )

    # Sample the uniform S_sigma bound |S_{sigma,eps}(omega)| <= 3/pi
    for om, eps, sig in [(1.0, 0.01, 0.5), (10.0, 0.1, 0.2), (-3.5, 0.0, 1.0), (100.0, 0.005, 0.1)]:
        val, _ = integrate.quad(
            lambda t: (
                (math.sin(om * t) / t if t > 1e-12 else om) * math.exp(-0.5 * sig**2 * t**2) / math.pi
            ),
            eps,
            40.0 / sig,
            limit=500,
        )
        assert abs(val) <= 3.0 / math.pi + 1e-8
    print("  PASS: tail bound, erfc bound, S_sigma identity, and Weyl cluster check all passed.")


def check_theorem_a_dvs():
    print("\n=== 2. Finite DVS examples and checks for A2 to A4 ===")
    # (2a) Two independent oscillator modes with linear coupling
    # Commuting orthogonal smeared fields C1, C2 with variance sigma^2 = 1/2 (i.e. C_j = q_j = (a_j + a_j^dag)/sqrt(2))
    # State = |0_1, 1_2>
    for ups in [1e-4, 1e-2, 0.1, 0.5, 1.0, 2.0]:
        sigma2 = 0.5
        t2 = 2.0 * ups * sigma2  # alpha^2 / 4 = 2 ups sigma^2 (= ups for sigma^2 = 1/2)
        p0 = -0.5 * math.expm1(-t2)
        p2 = p0 + t2 * math.exp(-t2)
        p_dvs_11 = p0 * (p2 - p0)
        p_dvs_10 = -p0 * (p2 - p0)
        p_dvs_01 = (1.0 - p0) * (p2 - p0)
        p_dvs_00 = 1.0 - (1.0 - p0) * (p2 - p0)
        assert abs((p_dvs_11 + p_dvs_10 + p_dvs_01 + p_dvs_00) - 1.0) < 1e-15
        assert p_dvs_10 < 0.0 and p_dvs_11 > 0.0
        # Independent matrix check on truncated harmonic oscillator Fock space (N_cut = 40)
        if ups in (0.1, 0.5):
            N_cut = 40
            a = np.diag(np.sqrt(np.arange(1, N_cut)), 1)
            q = (a + a.T) / math.sqrt(2.0)
            E = linalg.expm(1j * 2.0 * math.sqrt(ups) * q)
            E_op = 0.5 * (np.eye(N_cut) - np.real(E))
            p0_num = E_op[0, 0]
            p2_num = E_op[1, 1]
            assert abs(p0_num - p0) < 1e-12 and abs(p2_num - p2) < 1e-12
        if ups == 0.5:
            print(
                f"  (2a) Linear Q=q, |0_1,1_2>, Upsilon={ups}: "
                f"p0={p0:.6f}, p2={p2:.6f}, p_DVS(1,0)={p_dvs_10:.6e} < 0"
            )

    # (2b) Quadratic coupling Q = :q^2:/2 on two decoupled single-mode sites
    # Q_j = (1/2) :q_j^2: = (1/2)(q_j^2 - 1/2)
    N_cut = 50
    a = np.diag(np.sqrt(np.arange(1, N_cut)), 1)
    q = (a + a.T) / math.sqrt(2.0)
    Q_quad = 0.5 * (q @ q - 0.5 * np.eye(N_cut))
    evals, evecs = linalg.eigh(Q_quad)
    for ups in [1e-4, 1e-2, 0.1, 0.3]:
        # E = sin^2(sqrt(ups) * Q_quad)
        E_op = evecs @ np.diag(np.sin(math.sqrt(ups) * evals) ** 2) @ evecs.T
        p0_q = float(E_op[0, 0])
        p1_q = float(E_op[1, 1])
        p_dvs_10_q = p0_q * ((1.0 - p1_q) - (1.0 - p0_q))
        p_dvs_11_q = p0_q * (p1_q - p0_q)
        assert p0_q > 0.0 and p1_q > p0_q and p_dvs_10_q < 0.0 < p_dvs_11_q
        assert abs(p_dvs_11_q + p_dvs_10_q) < 1e-14

        # Cross-check the truncated matrices with oscillator wave functions
        # |psi_0(x)|^2 = exp(-x^2)/sqrt(pi) and |psi_1(x)|^2 = 2x^2 |psi_0(x)|^2.
        def integrand(x):
            angle = 0.5 * math.sqrt(ups) * (x * x - 0.5)
            return math.exp(-x * x) * math.sin(angle) ** 2 / math.sqrt(math.pi)

        p_vac = integrate.quad(integrand, -np.inf, np.inf, epsabs=1e-13, epsrel=1e-12)[0]
        p_exc = integrate.quad(
            lambda x: 2 * x * x * integrand(x), -np.inf, np.inf, epsabs=1e-13, epsrel=1e-12
        )[0]
        assert abs(p0_q - p_vac) < 1e-12 and abs(p1_q - p_exc) < 1e-12
        # Also verify leading order p0_q ~ ups * <0|Q^2|0> = ups * 1/8, p1_q ~ ups * <1|Q^2|1> = ups * 5/8
        if ups == 1e-4:
            # <0|Q^2|0> = (1/4) <0|(q^2 - 1/2)^2|0> = (1/4)(3/4 - 1/2 + 1/4) = 1/8
            # <1|Q^2|1> = (1/4) <1|(q^2 - 1/2)^2|1> = (1/4)(15/4 - 3/2 + 1/4) = 5/8
            assert abs(p0_q / ups - 0.125) < 1e-3
            assert abs(p1_q / ups - 0.625) < 1e-3
            print(
                f"  (2b) Quadratic Q=:q^2:/2, |0_1,1_2>, Upsilon={ups}: p0={p0_q:.4e}, p1={p1_q:.4e}, p_DVS(1,0)={p_dvs_10_q:.4e} < 0"
            )

    # (2c) Assumed independent outcomes in the binomial and Poisson examples
    for p0_u, pinf_u in [(0.1, 0.3), (1e-4, 1.1e-4), (0.05, 1.0)]:
        if pinf_u < 1.0:
            N_crit = 1.0 + math.log(pinf_u / p0_u) / math.log((1.0 - p0_u) / (1.0 - pinf_u))
            N_test = int(math.floor(N_crit)) + 1
        else:
            N_test = 2
        val_neg = pinf_u * (1.0 - pinf_u) ** (N_test - 1) - p0_u * (1.0 - p0_u) ** (N_test - 1)
        val_prev = pinf_u * (1.0 - pinf_u) ** (N_test - 2) - p0_u * (1.0 - p0_u) ** (N_test - 2)
        assert val_neg < 0.0 and val_prev >= 0.0
        print(
            f"  (2c) Binomial uniform p0={p0_u}, p_inf={pinf_u}: first N with p_DVS(1,0^(N-1))<0 is N={N_test} (val={val_neg:.4e})"
        )
    # Independent Poisson counts: mu0 * V4 > delta / (exp(delta) - 1)
    delta_f = 0.01
    lam0_crit = delta_f / math.expm1(delta_f)
    lam0_test = lam0_crit + 0.05
    p_pois_dvs_1 = (lam0_test + delta_f) * math.exp(-(lam0_test + delta_f)) - lam0_test * math.exp(
        -lam0_test
    )
    assert p_pois_dvs_1 < 0.0
    print(
        f"  (2c) Poisson limit delta={delta_f}: lam0_crit={lam0_crit:.6f}, at lam0={lam0_test:.6f}, p_DVS(N_A=1)={p_pois_dvs_1:.4e} < 0"
    )

    # (2d) Single-mode CCR obstruction: q p^2 q - (q^2 p^2)_W = (1/2) I
    N_cut = 30
    a = np.diag(np.sqrt(np.arange(1, N_cut)), 1)
    q = (a + a.T) / math.sqrt(2.0)
    p = -1j * (a - a.T) / math.sqrt(2.0)
    q2 = q @ q
    p2 = p @ p
    qppq = q @ p2 @ q
    q2p2_weyl = (q2 @ p2 + p2 @ q2 + qppq + p @ q2 @ p + q @ p @ q @ p + p @ q @ p @ q) / 6.0
    diff = qppq - q2p2_weyl
    # Check on lower block [:20, :20] to avoid finite-cutoff boundary artifacts
    err = np.max(np.abs(diff[:20, :20] - 0.5 * np.eye(20)))
    assert err < 1e-12, f"CCR identity error: {err}"
    # Check coefficient of cos^2(t) sin^2(t) in (q cos t + p sin t)^4 == 6 (q^2 p^2)_W
    # Extract the homogeneous quartic coefficients at five angles.
    angles = np.array([0.0, math.pi / 4, math.pi / 2, math.pi / 6, math.pi / 3])
    M_c = np.array(
        [
            [
                math.cos(t) ** 4,
                math.cos(t) ** 3 * math.sin(t),
                math.cos(t) ** 2 * math.sin(t) ** 2,
                math.cos(t) * math.sin(t) ** 3,
                math.sin(t) ** 4,
            ]
            for t in angles
        ]
    )
    rhs_mats = np.array(
        [
            (q * math.cos(t) + p * math.sin(t))
            @ (q * math.cos(t) + p * math.sin(t))
            @ (q * math.cos(t) + p * math.sin(t))
            @ (q * math.cos(t) + p * math.sin(t))
            for t in angles
        ]
    )
    coeffs = np.linalg.solve(M_c, rhs_mats.reshape(5, -1)).reshape(5, N_cut, N_cut)
    err_w = np.max(np.abs(coeffs[2, :20, :20] - 6.0 * q2p2_weyl[:20, :20]))
    assert err_w < 1e-10
    # Check <0|qppq|0> = 3/4, <0|q2p2_weyl|0> = 1/4, <1|qppq|1> = 7/4
    # (note <1|qp^2q|1> = ||p (|0> + sqrt(2)|2>)/sqrt(2)||^2 = ||i(|1> - 2|1> + sqrt(6)|3>)/2||^2 = (1+6)/4 = 7/4)
    assert (
        abs(qppq[0, 0] - 0.75) < 1e-12
        and abs(q2p2_weyl[0, 0] - 0.25) < 1e-12
        and abs(qppq[1, 1] - 1.75) < 1e-12
    )
    # Check negative :q^2: on |Psi_eps> = (|0> - eps |2>) / sqrt(1 + eps^2) and squeezed state
    norm_q2 = q2 - 0.5 * np.eye(N_cut)
    eps = 0.1
    psi_eps = np.zeros(N_cut)
    psi_eps[0] = 1.0
    psi_eps[2] = -eps
    psi_eps /= math.sqrt(1.0 + eps**2)
    val_eps = float(np.real(psi_eps @ norm_q2 @ psi_eps))
    assert val_eps < 0.0
    r_sq = 0.5
    val_sq = -0.5 * (1.0 - math.exp(-2.0 * r_sq))
    assert val_sq < 0.0
    print(
        f"  (2d) CCR lower-block max entry error={err:.2e}; coeff err={err_w:.2e}; <Psi_0.1|:q^2:|Psi_0.1>={val_eps:.6f} < 0; squeezed r=0.5: {val_sq:.6f} < 0"
    )

    # (2e) Two correlated sites, then add the vacuum site in position 1.
    p0, q_exc = 0.1, 0.5
    # rho_12 = 0.5 |00><00| + 0.5 |11><11|
    p11 = 0.5 * (p0**2 + q_exc**2) - p0**2
    p10 = 0.5 * (p0 * (1 - p0) + q_exc * (1 - q_exc)) - p0 * (1 - p0)
    p01 = p10
    p00 = 1.0 + 0.5 * ((1 - p0) ** 2 + (1 - q_exc) ** 2) - (1 - p0) ** 2
    assert min(p11, p10, p01, p00) > 0 and abs(p11 + p10 + p01 + p00 - 1.0) < 1e-15
    p100 = p0 * (0.5 * ((1 - p0) ** 2 + (1 - q_exc) ** 2) - (1 - p0) ** 2)
    assert p100 < 0.0
    print(
        f"  (2e) 2-site correlated mixture: ({p11:.3f}, {p10:.3f}, {p01:.3f}, {p00:.3f}) all > 0; adding 3rd vacuum site gives p_DVS(1,0,0)={p100:.4f} < 0"
    )

    # (2f) Toy commuting quiet-state operator rho_tilde = Omega + c(rho_exc - rho_quiet)
    c_mix, p_e = 0.8, 0.3
    for N_q in [1, 2, 5, 20]:
        total = 0.0
        for k in range(N_q + 1):
            comb = math.comb(N_q, k)
            if k == 0:
                pk = 1.0 + c_mix * ((1.0 - p_e) ** N_q - 1.0)
            else:
                pk = c_mix * (p_e**k) * ((1.0 - p_e) ** (N_q - k))
            assert pk >= 0.0
            total += comb * pk
        assert abs(total - 1.0) < 1e-14
    print(
        f"  (2f) Toy commuting quiet-state mixture (c={c_mix}, p_e={p_e}): all probs >= 0 and sum=1 for N=1,2,5,20"
    )

    # (2g) Illustrate only the conditional coefficient in A3. Take two unit
    # volumes with independent Poisson counts before subtraction. The vacuum
    # intensity is lambda*v in each. The state changes it only in volume 2,
    # by lambda*d. The density at x in volume 1 for exactly one flash overall
    # is rate(x)*exp(-total mean) in each law. DVS takes the difference.
    v, d = 0.5, 1.0
    volume1 = volume2 = 1.0
    coeff = -v * d * volume2
    errors = []
    for lam in (1e-2, 1e-3, 1e-4):
        vac_mean = lam * v * (volume1 + volume2)
        j1 = lam * v * math.exp(-vac_mean) * math.expm1(-lam * d * volume2)
        errors.append(abs(j1 / lam**2 - coeff))
        assert j1 < 0 and errors[-1] < lam
        if lam == 1e-3:
            print(
                f"  (2g) Independent Poisson illustration, lambda={lam}: "
                f"j1={j1:.9e}, second-order term={lam**2 * coeff:.3e}"
            )
    assert errors[2] < errors[1] < errors[0]


def check_theorem_b2_and_prop_d():
    print("\n=== 3. Theorem B2, Proposition D, and 2610.10980 Vacuum Check ===")
    # (3a) Exact Wightman function Delta_+(0, r) vs 3D momentum quadrature (with regulator e^{-eps omega})
    m = 1.0
    r = 1.5
    eps = 0.02
    exact_dp = m / (4.0 * math.pi**2 * r) * special.kv(1, m * r)
    exact_dp_reg = (
        m / (4.0 * math.pi**2 * math.sqrt(r**2 + eps**2)) * special.kv(1, m * math.sqrt(r**2 + eps**2))
    )
    # 3D spherical integral: (1/(2 pi)^3) int_0^inf k^2 dk / (2 sqrt(k^2+m^2)) * (4 pi sin(kr)/(kr)) * exp(-eps sqrt(k^2+m^2))
    # = (1/(4 pi^2 r)) int_0^inf k sin(kr) / sqrt(k^2+m^2) exp(-eps sqrt(k^2+m^2)) dk
    quad_dp, _ = integrate.quad(
        lambda k: (
            k
            * math.sin(k * r)
            / math.sqrt(k**2 + m**2)
            * math.exp(-eps * math.sqrt(k**2 + m**2))
            / (4.0 * math.pi**2 * r)
        ),
        0.0,
        40.0 / eps,
        limit=1000,
        epsabs=1e-10,
        epsrel=1e-8,
    )
    rel_err = abs(quad_dp - exact_dp_reg) / exact_dp_reg
    assert rel_err < 1e-5 and exact_dp > 0.0
    print(
        f"  (3a) Delta_+(0, r={r}) exact={exact_dp:.6e}, reg(eps={eps}) exact={exact_dp_reg:.6e} vs quad={quad_dp:.6e} (rel_err={rel_err:.2e})"
    )
    # Signalling probability under local Weyl kick W(alpha f_B) for f_B >= 0 supported in ball around (0, r e_1) of radius 0.2
    # Use a nonnegative test function normalized to unit spacetime integral.
    dp_min = m / (4.0 * math.pi**2 * (r + 0.2)) * special.kv(1, m * (r + 0.2))
    assert dp_min > 0.0
    print(
        f"       Spacelike Weyl kick signal (integral f=1) >= 2 m^2 alpha^2 Delta_+(0, {r + 0.2:.1f})^2 = 2 m^2 alpha^2 * ({dp_min:.4e})^2 > 0"
    )

    # (3b) Coherent vs incoherent smeared mass density for Q = phi
    # 1D Gaussian wavepackets psi_L, psi_R centered at +/- d/2 with width sigma_w, smearing h(x) Gaussian width r_C
    r_C, d, sigma_w = 1.0, 1.0, 0.2

    # The smearing amplitude h is normalized so int |h(y)|^2 dy = 1.
    def h(y):
        return (1.0 / (math.pi * r_C**2)) ** 0.25 * math.exp(-(y**2) / (2.0 * r_C**2))

    def psi_c(y, x0):
        return (1.0 / (math.pi * sigma_w**2)) ** 0.25 * math.exp(-((y - x0) ** 2) / (2.0 * sigma_w**2))

    overlap_L, _ = integrate.quad(lambda y: h(y) * psi_c(y, -d / 2), -10, 10)
    overlap_R, _ = integrate.quad(lambda y: h(y) * psi_c(y, +d / 2), -10, 10)
    # Cross term <psi_L | psi_R>
    ov_LR, _ = integrate.quad(lambda y: psi_c(y, -d / 2) * psi_c(y, +d / 2), -10, 10)
    norm_plus = 2.0 * (1.0 + ov_LR)
    norm_minus = 2.0 * (1.0 - ov_LR)
    coh_plus = ((overlap_L + overlap_R) ** 2) / norm_plus
    coh_minus = ((overlap_L - overlap_R) ** 2) / norm_minus
    incoh_plus, _ = integrate.quad(
        lambda y: (h(y) ** 2) * ((psi_c(y, -d / 2) + psi_c(y, +d / 2)) ** 2) / norm_plus, -10, 10
    )
    incoh_minus, _ = integrate.quad(
        lambda y: (h(y) ** 2) * ((psi_c(y, -d / 2) - psi_c(y, +d / 2)) ** 2) / norm_minus, -10, 10
    )
    # Also test state-dependent sigma_w scaling for a single Gaussian wavepacket centered at x=0
    ratios_sw = []
    for sw in [0.05, 0.1, 0.2]:
        ov_sw, _ = integrate.quad(
            lambda y: h(y) * (1.0 / (math.pi * sw**2)) ** 0.25 * math.exp(-(y**2) / (2.0 * sw**2)),
            -10,
            10,
        )
        inc_sw, _ = integrate.quad(
            lambda y: (h(y) ** 2) * (1.0 / (math.pi * sw**2)) ** 0.5 * math.exp(-(y**2) / (sw**2)),
            -10,
            10,
        )
        exact_ratio = 2 * math.sqrt(math.pi) * sw * r_C / math.hypot(sw, r_C)
        assert abs(ov_sw**2 / inc_sw - exact_ratio) < 1e-10
        ratios_sw.append((sw, ov_sw**2 / inc_sw, 2.0 * math.sqrt(math.pi) * sw))
    # Check the spatial integrals independently by completing the square.
    width2 = r_C * r_C + sigma_w * sigma_w
    overlap = math.exp(-d * d / (4 * sigma_w**2))
    shift = math.exp(-d * d / (4 * width2))
    scale = 1 / math.sqrt(math.pi * width2)
    assert abs(ov_LR - overlap) < 1e-11
    assert abs(coh_plus - 4 * r_C * sigma_w * shift / (width2 * (1 + overlap))) < 1e-10
    assert abs(incoh_plus - scale * (shift + overlap) / (1 + overlap)) < 1e-10
    assert abs(incoh_minus - scale * (shift - overlap) / (1 - overlap)) < 1e-10
    assert (
        coh_plus > 0.1
        and coh_minus < 1e-14
        and incoh_minus > 0.1
        and abs(incoh_plus / incoh_minus - 1.0) < 0.02
    )
    print(
        f"  (3b) Linear Q=phi at x=0 (d=r_C=1, sigma_w=0.2): psi_+ coherent={coh_plus:.4f}, GPSL={incoh_plus:.4f}; psi_- coherent={coh_minus:.2e}, GPSL={incoh_minus:.4f}"
    )
    print(
        "       Single-packet width scaling coh/GPSL (approx 2 sqrt(pi) sigma_w): "
        + ", ".join(f"sw={s}: {r:.4f} (asym {a:.4f})" for s, r, a in ratios_sw)
    )

    # (3c) Gaussian-smeared normal-ordered energy density in 1+1 dimensions.
    # The momentum cutoff specifies the trial vector only.
    # The width w refers to the spatial test function at t=0.
    m_1d, w_f = 1.0, 0.5

    def amp2(k1, k2):
        # Coefficient of a^dag(k1) a^dag(k2) in :T_00(f):.
        w1, w2 = math.hypot(k1, m_1d), math.hypot(k2, m_1d)
        ft = math.exp(-0.5 * w_f**2 * (k1 + k2) ** 2)
        return ft * (m_1d**2 - w1 * w2 - k1 * k2) / (8 * math.pi * math.sqrt(w1 * w2))

    def energy_trial(limit, order):
        # Gauss-Legendre quadrature. Include a square root of each weight
        # per momentum argument, so ordinary products implement integration.
        t, weights = special.roots_legendre(order)
        k = limit * t
        wt = np.sqrt(limit * weights)
        omega = np.hypot(k, m_1d)
        ww = omega[:, None] * omega[None, :]
        kk = k[:, None] * k[None, :]
        prefactor = wt[:, None] * wt[None, :] / (4 * math.pi * np.sqrt(ww))
        pair = (
            0.5
            * prefactor
            * (m_1d**2 - ww - kk)
            * np.exp(-0.5 * w_f**2 * (k[:, None] + k[None, :]) ** 2)
        )
        one_body = (
            prefactor * (m_1d**2 + ww + kk) * np.exp(-0.5 * w_f**2 * (k[:, None] - k[None, :]) ** 2)
        )
        # Two contractions for the norm squared of a symmetric bosonic pair.
        norm_eta = math.sqrt(2.0 * np.sum(pair**2))
        psi = math.sqrt(2.0) * pair / norm_eta
        assert abs(np.sum(psi**2) - 1.0) < 1e-12
        diagonal = float(2 * np.sum(psi * (one_body @ psi)))

        # E(eps) for |Psi_eps> proportional to |0> - eps |chi>.
        def expectation(eps):
            return eps * (eps * diagonal - 2 * norm_eta) / (1 + eps**2)

        eps_opt = 2 * norm_eta / (diagonal + math.hypot(diagonal, 2 * norm_eta))
        val_min = expectation(eps_opt)
        trial = expectation(0.0416)
        # Independent check by diagonalizing the compression to |0>, |chi>.
        vals, vecs = np.linalg.eigh([[0.0, norm_eta], [norm_eta, diagonal]])
        assert abs(vals[0] - val_min) < 1e-13
        assert abs(-vecs[1, 0] / vecs[0, 0] - eps_opt) < 1e-13
        assert val_min < trial < 0
        print(
            f"  (3c) |k_i|<={limit}, n={order}: ||eta||={norm_eta:.9f}, "
            f"<chi|T|chi>={diagonal:.9f}, eps_opt={eps_opt:.9f}, "
            f"min={val_min:.9f}, E(0.0416)={trial:.9f}"
        )
        return np.array([norm_eta, diagonal, eps_opt, val_min, trial])

    # Compare resolutions for the same state, then change the trial state.
    vals_64 = energy_trial(8, 64)
    vals_128 = energy_trial(8, 128)
    vals_256 = energy_trial(8, 256)
    np.testing.assert_allclose(vals_64, vals_256, atol=5e-8, rtol=0)
    np.testing.assert_allclose(vals_128, vals_256, atol=1e-10, rtol=0)
    norm2, _ = integrate.dblquad(
        lambda k2, k1: 2.0 * amp2(k1, k2) ** 2,
        -8,
        8,
        lambda _: -8,
        lambda _: 8,
        epsabs=1e-10,
        epsrel=1e-9,
    )
    assert abs(math.sqrt(norm2) - vals_256[0]) < 1e-9
    energy_trial(16, 256)

    # (3d) Eq. (98), using its timelike power spectrum in Eqs. (113)-(114).
    # This is a check of the formal, unsubtracted, full-past expression only.
    # G_T(z) = [z^2 - 5z + 2 - z e^{-z} (z^2 - 6z + 6) Ei(z)]^2 + pi^2 z^2 e^{-2z} (z^2 - 6z + 6)^2
    def real_GT_large(z):
        # The real amplitude is O(z^-3) from a subtraction of two O(z^2)
        # terms. Use guard digits and Ei(z)=gamma+log z+sum z^k/(k*k!).
        # For z>=30 the uncertainty in the binary64 gamma is suppressed
        # by z*exp(-z)*(z^2-6z+6) in the amplitude.
        with localcontext() as ctx:
            ctx.prec = 40
            x = Decimal(str(z))
            ei = x.ln() + Decimal(str(np.euler_gamma))
            term = Decimal(1)
            for k in range(1, 3 * int(z) + 500):
                term = term * x / k
                updated = ei + term / k
                if k > z and updated == ei:
                    break
                ei = updated
            else:
                raise ArithmeticError("Ei series did not converge")
            return float(x * x - 5 * x + 2 - x * (-x).exp() * (x * x - 6 * x + 6) * ei)

    def GT_dimless(z):
        prefactor = z * math.exp(-z) * (z * z - 6 * z + 6)
        if z >= 30.0:
            real = real_GT_large(z)
        else:
            real = z * z - 5 * z + 2 - prefactor * special.expi(z)
        return real**2 + (math.pi * prefactor) ** 2

    val_GT_4 = GT_dimless(4.0)
    # Check asymptotic 144 / z^6 * (1 + 24/z) at z = 500
    z_big = 500.0
    val_GT_big = GT_dimless(z_big)
    asym_big = 144.0 / (z_big**6)
    assert val_GT_4 > 0.0 and abs(val_GT_big / asym_big - 1.0) < 0.06
    # Sample a finite s interval for m*r_C=1. The analytic lower bound in A3
    # gives positivity on an interval for every m and r_C greater than zero.
    s_int, _ = integrate.quad(lambda z: math.sqrt(1.0 - 4.0 / z) * GT_dimless(z), 4.0, 200.0, limit=400)
    # A second quadrature removes the square-root endpoint with z=4+t^2.
    s_check, _ = integrate.quad(
        lambda t: 2 * t * t * GT_dimless(4.0 + t * t) / math.sqrt(4.0 + t * t),
        0,
        14,
        epsabs=1e-11,
        epsrel=1e-11,
        limit=400,
    )
    assert s_int > 0.0 and abs(s_int - s_check) < 1e-9
    print(
        f"  (3d) Full-past integral, Eq. (98): G_T(4)={val_GT_4:.5f}, "
        f"G_T(500)/(144/500^6)={val_GT_big / asym_big:.4f}, "
        f"int_4^200 sqrt(1-4/z)G_T(z)dz={s_int:.5f}"
    )
    # At fixed invariant s, the remaining integral is over center-of-mass
    # momenta. Its quadratic growth is independent of the decay in s.
    s_fixed = 5.0
    ratios = []
    for limit in (8.0, 32.0, 128.0):
        radial = math.pi * (
            limit * math.hypot(limit, math.sqrt(s_fixed))
            - s_fixed * math.asinh(limit / math.sqrt(s_fixed))
        )
        direct, _ = integrate.quad(
            lambda q: 2 * math.pi * q * q / math.hypot(q, math.sqrt(s_fixed)),
            0,
            limit,
            epsabs=1e-11,
            epsrel=1e-11,
        )
        assert math.isclose(direct, radial, rel_tol=1e-11)
        ratios.append(radial / (math.pi * limit**2))
    assert 0 < ratios[0] < ratios[1] < ratios[2] < 1 and ratios[2] > 0.99
    print(
        "       Inner integral/(pi*Lambda^2), s=5, Lambda=8,32,128: "
        + ", ".join(f"{r:.6f}" for r in ratios)
    )


def check_prop_e_steering():
    print("\n=== 4. Proposition E: Nonlinear Vacuum-Damping Steering Signalling ===")
    # Entangled state (|0_A 0_B> + |1_A 1_B>) / sqrt(2), alpha(rho_B) = 1 - <0|rho_B|0>
    # Alice induces collapse in {|0>, |1>} vs {|+>, |->}
    p0, p1 = 0.2, 0.8
    rate_Z = 0.5 * 0.0 * p0 + 0.5 * 1.0 * p1  # 0.5 * p1
    rate_X = 0.5 * 0.5 * (0.5 * (p0 + p1)) + 0.5 * 0.5 * (0.5 * (p0 + p1))  # 0.25 * (p0 + p1)
    assert abs(rate_Z - 0.4) < 1e-15 and abs(rate_X - 0.25) < 1e-15 and rate_Z != rate_X
    print(
        f"  PASS: rate_Z = {rate_Z:.4f} vs rate_X = {rate_X:.4f} (difference = {rate_Z - rate_X:.4f} != 0)"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the verification assertions are active.")
    check_profile_support()
    check_lemma1_cluster_bound()
    check_theorem_a_dvs()
    check_theorem_b2_and_prop_d()
    check_prop_e_steering()
    print("\nALL CHECKS PASSED.")
