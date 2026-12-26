"""Neutral scalar self-energy diagnostics at zero external momentum.

See solution.md section 6 for the approximation and omitted thresholds.
All masses used as arguments to the functions D and W are SQUARED.
"""

import math
import numpy as np
from scipy.integrate import quad
from benchmark import M_G, PI, YE, VP

LOOP = 16 * PI**2
M_H = 125.0  # light neutral radial mass for the mixed propagator
BENCH_PORTAL = np.array([1.0, 0.8, 0.5, 0.0])


def D(x, y):
    """Divided difference of x log(x); the implicit unit is GeV^2."""
    hi, lo = max(x, y), min(x, y)
    assert hi > 0 and lo >= 0
    r = lo / hi
    if r == 1:
        return math.log(hi) + 1
    return math.log(hi) - (r * math.log(r) / (1 - r) if r else 0.0)


def W(x, y, z):
    """Integral of u du / ((u+x)(u+y)(u+z)) from 0 to infinity."""
    a, b, c = sorted((x, y, z))
    if c == a:
        return 0.5 / c
    return (D(c, b) - D(b, a)) / (c - a)


def check_integrals(pot, q):
    """Quadrature after scaling the integration variable by the largest mass^2."""
    checks = []
    for scalar2, higgs2, fermion2 in [
        (pot.masses2[-1], M_H**2, q.results["heavy_U_GeV"] ** 2),
        (pot.masses2[0], M_H**2, q.results["heavy_D_GeV"] ** 2),
        (pot.masses2[1], M_G**2, q.results["heavy_34_GeV"][1] ** 2),
        (pot.masses2[-1], M_G**2, q.results["heavy_34_GeV"][3] ** 2),
        (M_G**2, M_G**2, M_G**2),
    ]:
        masses2 = np.array([scalar2, higgs2, fermion2])
        scale = max(masses2)
        a, b, c = masses2 / scale

        def integrand(t):
            u = math.exp(t)
            return u * u / ((u + a) * (u + b) * (u + c))

        value, _ = quad(
            integrand,
            -140,
            75,
            epsabs=1.0e-13,
            epsrel=1.0e-12,
            points=sorted(set(np.log(masses2 / scale))),
            limit=300,
        )
        exact = W(*masses2)
        err = abs(value / scale / exact - 1)
        assert err < 1.0e-11
        checks.append(dict(masses_squared_GeV2=masses2, W_GeV_minus2=exact, relative_error=err))
    return checks


def portal_gradients(pot):
    """Columns correspond to gamma11, gamma22, gamma12, gamma_r."""
    u = pot.u
    g = np.zeros((6, 4))
    g[:2, 0], g[2:4, 1] = u[:2], u[2:4]
    g[:2, 2], g[2:4, 2] = u[2:4], u[:2]
    g[4:, 3] = u[4:]
    assert max(abs(pot.gauge @ g)) < 1.0e-14 * pot.scale
    assert max(abs(pot.pNGB @ g)) < 1.0e-14 * pot.scale
    return g


def yukawa_derivatives(pot, q):
    # Real fields are sqrt(2) times the real and imaginary parts.
    F = np.array([q.f1, 1j * q.f1, q.f2, 1j * q.f2, np.zeros(3), np.zeros(3)]) / math.sqrt(2)
    r = np.array([0.0, 0.0, 0.0, 0.0, 1.0, 1j]) / math.sqrt(2)
    return F, r * q.mass / pot.rho, r.conj() * YE


def reference_loop(pot, q, physical_log=False):
    """Submitted log+1 prescription only, to permit controlled comparisons.

    This uses its factor of two in the Higgs portal and neglects mixing
    of the pseudo-Goldstone with the four massive radial/relative modes.
    """
    A = np.column_stack((pot.gauge, pot.pNGB))
    Q = np.linalg.qr(A, mode="complete")[0][:, 2:]
    eig, U = np.linalg.eigh(Q.T @ pot.hess @ Q)
    modes = Q @ U
    assert min(eig) > 0.0
    F = yukawa_derivatives(pot, q)[0]
    im = ((modes.T @ F) @ q.B.conj()).imag
    m = q.results["heavy_U_GeV"] if physical_log else q.mass
    return 2 / LOOP * (im * (1 + np.log(eig / m**2)) / eig) @ (modes.T @ (2 * portal_gradients(pot)))


def neutral_thresholds(pot, q, m34_scalar=M_G):
    """Terms linear in the Higgs portal and pure singlet exchanges.

    The GUT-scale radial mass is an input, distinct from the fermion
    thresholds. All four sectors share the same singlet eigenvectors.
    """
    F, h, hE = yukawa_derivatives(pot, q)
    # The portals are exactly insensitive to the common phase orbit.
    # Drop that projection analytically before forming the dot product.
    gp = pot.invariant_modes.T @ portal_gradients(pot)
    gF, gh, ghE = pot.modes.T @ F, pot.modes.T @ h, pot.modes.T @ hE
    portal = np.zeros((4, 4))
    singlet = np.zeros(4)
    mu2 = pot.scale**2
    for k, mat in enumerate(q.matrices):
        # A simultaneous rephasing of D and D^c changes both mixing signs.
        sign = 1 if k in (0, 2) else -1
        vH2 = M_H**2 if k < 2 else m34_scalar**2
        _, masses, Vh = np.linalg.svd(mat)
        # V diag(f(t)) V^dagger M^dagger e_4, avoiding an ill-conditioned
        # explicit inverse when the X masses are much larger than M_D.
        columns = Vh.conj().T * (Vh @ mat[3].conj())
        np.testing.assert_allclose(columns.sum(axis=1), mat[3].conj(), rtol=1.0e-12)
        for a, s in enumerate(pot.masses2):
            kernel = np.array([W(s, vH2, t) for t in masses**2])
            K = columns @ kernel
            mix = sign * (gF[a] - gh[a] * q.B / q.mass)
            portal[k] += gp[a] * (mix @ K[:3]).imag / LOOP
            # B0(0;s,t) after subtracting a real common constant.
            # The imaginary trace of the constant vanishes in the sum.
            b0 = np.array([1 + math.log(mu2) - D(s, t) for t in masses**2])
            G = np.r_[sign * gF[a], gh[a]]
            singlet[k] -= ((gh[a] / q.mass) * (G @ (columns @ b0))).imag / LOOP
        const_terms = gh * (np.column_stack((sign * gF, gh)) @ mat[3].conj()) / q.mass
        assert abs(const_terms.sum().imag) < 1.0e-12 * np.sum(abs(const_terms))
    b0_E = np.array([1 + math.log(mu2) - D(s, q.mass_E**2) for s in pot.masses2])
    pure_E = -4 * ((ghE**2) @ b0_E).imag / LOOP
    # For E the phase of ghE^2 is proportional to U_rR U_rI. Its
    # constant part cancels by orthogonality, including the gauge mode.
    assert abs((ghE**2).sum().imag) < 1.0e-14
    return dict(
        portal_rows=portal,
        total_portal=portal.sum(axis=0),
        portal_34=portal[2:].sum(axis=0),
        pure_D_by_sector=singlet,
        pure_E=pure_E,
        pure_total=singlet.sum() + pure_E,
    )


def loop_record(pot, q, g6_squared):
    ref = reference_loop(pot, q)
    ref_v = reference_loop(pot, q, True)
    neu = neutral_thresholds(pot, q)
    g1 = BENCH_PORTAL
    # Retain the original dimensional estimates only as scales, not limits.
    f2mean = np.mean(q.f1**2 + q.f2**2)
    two = 4 * g6_squared * f2mean / LOOP**2
    three = (
        0.06
        / (4 * PI) ** 3
        * (2.38 / (math.sqrt(2) * VP)) ** 2
        * (138 / (math.sqrt(2) * VP)) ** 2
        * q.results["J_CKM"]
    )
    return dict(
        portal_order=["11", "22", "12", "rho"],
        gamma_benchmark=g1,
        reference_per_gamma=ref,
        reference_bench=ref @ g1,
        reference_physical_log_bench=ref_v @ g1,
        radial_mass_34_GeV=M_G,
        radial_mass_light_GeV=M_H,
        neutral=neu,
        neutral_portal_bench=neu["total_portal"] @ g1,
        neutral_portal_34_bench=neu["portal_34"] @ g1,
        neutral_portal_34_bench_vs_radial_mass=[
            [m, neutral_thresholds(pot, q, m)["portal_34"] @ g1] for m in (0.5 * M_G, M_G, 2 * M_G)
        ],
        indicative_2loop=two,
        indicative_3loop=three,
        integral_checks=check_integrals(pot, q),
    )
