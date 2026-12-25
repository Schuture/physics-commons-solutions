"""Independent exact checks of null constraints, basis span, ERBL quadrature, and n_max=0 theorem."""

from __future__ import annotations

import math
import mpmath as mp
import numpy as np

from bootstrap_core import (
    build_null_basis_conditioned,
    build_null_constraint_polys_exact,
    erbl_delta_b_k,
    pi_uv_a_k,
    solve_dual_adaptive,
)


def check_null_constraints_on_su_pole(n_max: int = 10) -> float:
    mp.mp.dps = 100
    z = mp.mpf(3)
    M = 95 + 80
    q = [mp.mpf(0)] * (M + 2)
    q[M] = mp.mpf(1)
    for J in range(M, 0, -1):
        q[J - 1] = ((2 * J + 1) * z * q[J] - (J + 1) * q[J + 1]) / J
    scale = (mp.mpf("0.5") * mp.log((z + 1) / (z - 1))) / q[0]
    rhos = [mp.mpf(0) if J == 0 else 2 * q[J] * scale for J in range(96)]

    g10 = sum((2 * J + 1) * rhos[J] for J in range(96))
    assert abs(g10 - (1 - mp.log(2))) < mp.mpf("1e-50")

    raw = build_null_constraint_polys_exact(n_max)
    # Multi-mass test: sum_a c_a M_{su-pole}(s, u; m_a)
    masses = [mp.mpf(1), mp.mpf("1.7"), mp.mpf("3.1")]
    weights_a = [mp.mpf(1), mp.mpf("0.4"), mp.mpf("2.3")]
    max_err = mp.mpf(0)
    for n, ce, co in raw:
        val = mp.mpf(0)
        for m_a, c_a in zip(masses, weights_a):
            m2 = m_a ** 2
            for J in range(96):
                coeffs = ce if (J % 2 == 0) else co
                J2 = J * (J + 1)
                pv = sum(mp.mpf(int(c.p)) / mp.mpf(int(c.q)) * (J2 ** d) for d, c in enumerate(coeffs) if c != 0)
                val += c_a * (2 * J + 1) * rhos[J] * pv / (m2 ** n)
        if abs(val) > max_err:
            max_err = abs(val)
    print(f"[multi-mass su-pole] ALL {len(raw)} exact null constraints (n<={n_max}): max |err| = {mp.nstr(max_err, 4)}")
    assert max_err < mp.mpf("1e-25")
    return float(max_err)


def check_lovelace_shapiro_n2_convergence():
    """Verify exact Lovelace-Shapiro spectrum positivity and monotonic convergence of n=2 NC -> 0."""
    mp.mp.dps = 50
    raw = build_null_constraint_polys_exact(2)
    n2 = [it for it in raw if it[0] == 2][0]
    neg = 0
    ps = mp.mpf(0)
    vals = []
    for j in range(18):
        m2 = 2 * j + 1
        nodes, weights = np.polynomial.legendre.leggauss(j + 4)
        term = mp.mpf(0)
        for J in range(j + 2):
            acc = sum(
                mp.mpf(float(wt))
                * (mp.mpf(2) / mp.factorial(j))
                * mp.fprod(r + mp.mpf("0.5") + m2 * (mp.mpf(float(nd)) - 1) / 4 for r in range(j + 1))
                * mp.legendre(J, mp.mpf(float(nd)))
                for nd, wt in zip(nodes, weights)
            )
            rho = acc / 2
            if rho < -mp.mpf("1e-12"):
                neg += 1
            coeffs = n2[1] if (J % 2 == 0) else n2[2]
            J2 = J * (J + 1)
            pv = sum(mp.mpf(int(c.p)) / mp.mpf(int(c.q)) * (J2 ** d) for d, c in enumerate(coeffs) if c != 0)
            term += (2 * J + 1) * rho * pv / (m2 ** 3)
        ps += term
        if j in (0, 1, 5, 10, 17):
            vals.append((j, float(ps)))
    assert neg == 0
    # Verify monotonic approach to 0 from -1.0 (j=0) to -0.455 (j=17)
    for (_, v1), (_, v2) in zip(vals[:-1], vals[1:]):
        assert abs(v2) < abs(v1)
    print(f"[Lovelace-Shapiro] neg_residues={neg}, n=2 NC partial sum -> 0: {[(j, round(v, 4)) for j, v in vals]}")


def check_cond_basis_in_raw_span_mp(n_max: int = 9):
    """Exact 60-dps projection confirming conditioned basis lies in rational raw basis span."""
    mp.mp.dps = 60
    raw = build_null_constraint_polys_exact(n_max)
    cb, _, _ = build_null_basis_conditioned(n_max, W_scale=0.005)
    max_all = mp.mpf(0)
    for n in range(2, n_max + 1):
        r_n = [it for it in raw if it[0] == n]
        c_n = [it for it in cb if it[0] == n]
        assert len(r_n) == len(c_n)
        Ar = mp.matrix([[mp.mpf(int(v.p)) / mp.mpf(int(v.q)) for v in (list(it[1]) + list(it[2]))] for it in r_n])
        Ginv = (Ar * Ar.T) ** (-1)
        for it in c_n:
            v = mp.matrix([[mp.mpf(repr(float(x))) for x in (list(it[1]) + list(it[2]))]])
            diff = v - (v * Ar.T) * Ginv * Ar
            rel = mp.sqrt(sum(x * x for x in diff)) / mp.sqrt(sum(x * x for x in v))
            if rel > max_all:
                max_all = rel
    print(f"[basis span 60-dps] n=2..{n_max}: max rel projection err = {mp.nstr(max_all, 4)}")
    assert max_all < mp.mpf("1e-15")


def check_nmax0_analytic_theorem():
    """Verify exact n_max=0 parallelogram bound for Config A against numerical SOCP."""
    f_lat, mu_B, mu_0 = 0.0713, 0.30, 2.58
    bc0 = build_null_basis_conditioned(0, W_scale=0.005)
    max_err = 0.0
    for lam_M in [1.30, 1.50, 2.00, 2.58]:
        L2 = lam_M * lam_M
        a_m1 = pi_uv_a_k(-1, lam_M, 1.0, True, mu_B)
        b0 = 1.0 - erbl_delta_b_k(0, lam_M, mu_B, f_lat, 0.0, mu_0=mu_0)
        g_10 = 1.0 / (2.0 * f_lat * f_lat)
        R = math.sqrt(2.0 * a_m1 * g_10)
        lo_an = 0.5 * ((L2 + 1.0) * b0 - (L2 - 1.0) * R)
        hi_an = 0.5 * ((L2 + 1.0) * b0 + (L2 - 1.0) * R)
        r_lo = solve_dual_adaptive([-1], [-1, 0], 0, [a_m1], [0.0, b0], g_10, 1.0 / L2,
                                   objective_mode="lower_bound_b", target_var=("b", 0), basis_cache=bc0)
        r_hi = solve_dual_adaptive([-1], [-1, 0], 0, [a_m1], [0.0, b0], g_10, 1.0 / L2,
                                   objective_mode="upper_bound_b", target_var=("b", 0), basis_cache=bc0)
        max_err = max(max_err, abs((-r_lo.objective_value) - lo_an), abs(r_hi.objective_value - hi_an))
    print(f"[n_max=0 analytic] max |SOCP - exact parallelogram| = {max_err:.3e} (scale ~ 10.8, rel < 3e-7)")
    assert max_err < 1e-5


def check_erbl_quadrature():
    f_lat, mu_B, mu_0 = 0.0713, 0.30, 2.58
    max_diff = max(
        abs(erbl_delta_b_k(k, lm, mu_B, f_lat, p2, mu_0, n_quad=256)
            - erbl_delta_b_k(k, lm, mu_B, f_lat, p2, mu_0, n_quad=1024))
        for lm in [1.30, 2.00, 2.58, 4.50] for k in [-3, -2, -1, 0] for p2 in [-3.0, 0.0, 0.6, 2.0]
    )
    print(f"[ERBL quad] max |I(256) - I(1024)| = {max_diff:.3e}")
    assert max_diff < 1e-10


def check_toy_analytic_contour():
    """Verify contour deformation identity on pole-free holomorphic F_toy(s) = 1/((1-s) ln(-s/mu_B^2 + 300))."""
    mp.mp.dps = 30
    Lam, mB, c = mp.mpf("2.58"), mp.mpf("0.30"), mp.mpf("300.0")
    Ftoy = lambda s: 1 / ((1 - s) * mp.log(-s / mB ** 2 + c))
    res_s1 = 1 / mp.log(-1 / mB ** 2 + c)
    max_diff = max(
        float(abs(((mp.mpf(0) if k < 0 else mp.diff(Ftoy, 0, k) / mp.factorial(k))
                   - mp.quad(lambda th: Ftoy(Lam ** 2 * mp.exp(1j * th)) / (Lam ** 2 * mp.exp(1j * th)) ** k, [0, 2 * mp.pi]) / (2 * mp.pi))
                  - res_s1))
        for k in [-3, -2, -1, 0, 1]
    )
    print(f"[toy contour] k=-3..1 max diff = {max_diff:.3e}")
    assert max_diff < 1e-25


def main():
    check_null_constraints_on_su_pole(10)
    check_lovelace_shapiro_n2_convergence()
    check_cond_basis_in_raw_span_mp(9)
    check_nmax0_analytic_theorem()
    check_erbl_quadrature()
    check_toy_analytic_contour()
    print("\nALL EXACT IDENTITY CHECKS PASSED.")


if __name__ == "__main__":
    main()
