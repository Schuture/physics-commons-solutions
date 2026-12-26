"""Exact equatorial Kerr geodesics in regular variables (p, y = e^2),
O(y) Taylor expansions, separatrix/ISCO asymptotics, and exact linear-in-spin
secondary-spin (MPD, Tulczyjew-Dixon SSC) conservative shifts.

Conventions: G = c = M = 1. Prograde orbits have a > 0 (L_z > 0 always),
retrograde orbits have a < 0. Bound equatorial orbit has turning points
r_p = p / (1 + e), r_a = p / (1 - e), with y = e^2 >= 0.
Secondary aligned spin parameter: s = epsilon * chi_2 (positive = aligned with +L_z).
"""

from __future__ import annotations
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq


def kerr_isco(a: float) -> float:
    """Exact Bardeen-Press-Teukolsky (1972) equatorial ISCO radius in M=1 units.
    a > 0 prograde, a < 0 retrograde, |a| < 1.
    """
    a = float(a)
    if abs(a) >= 1.0:
        raise ValueError(f"Expected |a| < 1, got {a}")
    z1 = 1.0 + (1.0 - a * a) ** (1.0 / 3.0) * (
        (1.0 + a) ** (1.0 / 3.0) + (1.0 - a) ** (1.0 / 3.0)
    )
    z2 = np.sqrt(3.0 * a * a + z1 * z1)
    sgn = 1.0 if a >= 0.0 else -1.0
    return 3.0 + z2 - sgn * np.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2))


def _kerr_eq_coefficients(p: float, y: float, a: float):
    """Exact Schmidt (2002) quadratic coefficients for X = x^2 = (L_z - a E)^2."""
    om_y = 1.0 - y
    F = (p - 3.0 - y) ** 2 - 4.0 * a * a * om_y * om_y / p
    N = p * (p - a * a) * (p - 3.0 - y) + 2.0 * a * a * p * (p - om_y)
    C = p * p * (p - a * a) ** 2
    return F, N, C


def kerr_EL_from_py(p: float, y: float, a: float) -> tuple[float, float, float, float]:
    """Return exact (E, L_z, x, u3) for equatorial Kerr orbit (p, y=e^2, a)."""
    om_y = 1.0 - y
    if abs(a) < 1e-15:
        X = p * p / (p - 3.0 - y)
        x = np.sqrt(X)
        E2 = 1.0 - (om_y / p) * (1.0 - om_y * X / (p * p))
        E = np.sqrt(E2)
        u3 = 0.5 * (p / X - om_y / p)
        return E, x, x, u3

    F, N, C = _kerr_eq_coefficients(p, y, a)
    # The discriminant factors into the horizon polynomials evaluated
    # at the turning points. This form also works for small nonzero spin.
    disc = 4*a*a*p*((p*p-2*p+a*a*(1+y))**2-4*y*(p-a*a)**2)
    if disc < -1e-12:
        raise ValueError(f"Unbound/invalid orbit: p={p}, y={y}, a={a}, disc={disc}")
    sdisc = np.sqrt(max(0.0, disc))
    # Rationalize the prograde branch: F=0 is not a physical boundary.
    X = C / (N + sdisc) if a > 0.0 else (N + sdisc) / F
    if X <= 0.0:
        raise ValueError(f"Non-positive X={X} at p={p}, y={y}, a={a}")
    x = np.sqrt(X)
    E2 = 1.0 - (om_y / p) * (1.0 - om_y * X / (p * p))
    if E2 <= 0.0:
        raise ValueError(f"Non-positive E^2={E2} at p={p}, y={y}, a={a}")
    E = np.sqrt(E2)
    Lz = x + a * E
    u3 = 0.5 * (p / X - om_y / p)
    return E, Lz, x, u3


def kerr_separatrix(e: float, a: float) -> float:
    """Numerical equatorial Kerr separatrix p_sep(e, a) where p u_3 = 1 + e."""
    if not (0 <= e < 1 and abs(a) < 1):
        raise ValueError("Expected 0 <= e < 1 and |a| < 1.")
    y = e * e
    if abs(a) < 1e-15:
        return 6.0 + 2.0 * e

    def cond(p):
        try:
            _, _, _, u3 = kerr_EL_from_py(p, y, a)
            return p * u3 - (1.0 + e)
        except (ValueError, ZeroDivisionError):
            return -1.0

    p_lo = max(1.0 + np.sqrt(1.0 - a * a) + 1e-6, kerr_isco(a) - 1e-4)
    p_hi = 12.0
    while cond(p_hi) <= 0.0:
        p_hi += 2.0
    ps = np.linspace(p_lo, p_hi, 500)
    vals = [cond(p) for p in ps]
    for i in range(len(ps) - 1):
        if vals[i] <= 0.0 and vals[i + 1] > 0.0:
            return float(brentq(cond, ps[i], ps[i + 1], xtol=1e-14, rtol=1e-14))
    raise RuntimeError(f"Could not bracket separatrix for e={e}, a={a}")


def kerr_circular(p: float, a: float) -> dict[str, float]:
    """Exact circular equatorial Kerr constants and fundamental frequencies (M=1)."""
    sq = np.sqrt(p)
    denom = np.sqrt(p * p - 3.0 * p + 2.0 * a * sq)
    E = (p - 2.0 + a / sq) / denom
    Lz = sq * (p - 2.0 * a / sq + a * a / p) / denom
    x = Lz - a * E
    Omega_phi = 1.0 / (p ** 1.5 + a)
    arg_r = 1.0 - 6.0 / p + 8.0 * a / p ** 1.5 - 3.0 * a * a / (p * p)
    Omega_r = Omega_phi * np.sqrt(max(0.0, arg_r)) if arg_r >= 0.0 else np.nan
    Delta = p * p - 2.0 * p + a * a
    K_term = E * (p * p + a * a) - a * Lz
    Gamma = (p * p + a * a) * K_term / Delta + a * x
    Ups_phi = a * K_term / Delta + x
    Ups_r = np.sqrt(max(0.0, p - (3.0 / p) * x * x))
    return dict(
        E=E, Lz=Lz, x=x, Omega_phi=Omega_phi, Omega_r=Omega_r,
        Gamma=Gamma, Ups_phi=Ups_phi, Ups_r=Ups_r,
    )


def kerr_frequencies_finite_e(
    p: float, e: float, a: float, n_chi: int = 64
) -> dict[str, float]:
    """Equatorial Kerr orbital constants and frequencies at finite e
    via exponentially convergent trapezoidal quadrature in relativistic anomaly chi.
    """
    y = e * e
    E, Lz, x, u3 = kerr_EL_from_py(p, y, a)
    X = x * x
    chi = np.linspace(0.0, 2.0 * np.pi, n_chi, endpoint=False)
    cosc = np.cos(chi)
    r = p / (1.0 + e * cosc)
    Delta = r * r - 2.0 * r + a * a
    K_term = E * (r * r + a * a) - a * Lz
    V_phi = a * K_term / Delta + x
    V_t = (r * r + a * a) * K_term / Delta + a * x
    arg = (p * p - (3.0 - y) * X - 2.0 * e * X * cosc) / p
    if np.any(arg <= 0.0):
        raise ValueError(f"Inside or at separatrix: p={p}, e={e}, a={a}, min_arg={arg.min()}")
    inv_dchi = 1.0 / np.sqrt(arg)
    Lam_r = 2.0 * np.pi * np.mean(inv_dchi)
    Ups_r = 2.0 * np.pi / Lam_r
    Ups_phi = np.mean(V_phi * inv_dchi) / np.mean(inv_dchi)
    Gamma = np.mean(V_t * inv_dchi) / np.mean(inv_dchi)
    return dict(
        E=E, Lz=Lz, x=x, u3=u3,
        Ups_r=Ups_r, Ups_phi=Ups_phi, Gamma=Gamma,
        Omega_r=Ups_r / Gamma, Omega_phi=Ups_phi / Gamma,
    )


def kerr_EL_y_expansion(p: float, a: float) -> dict[str, float]:
    """Exact closed-form O(y^0) and O(y^1) (y = e^2) Taylor coefficients of E, L_z, x
    obtained by exact implicit differentiation of the Schmidt quadratic at y = 0.
    """
    circ = kerr_circular(p, a)
    E0, L0, x0 = circ["E"], circ["Lz"], circ["x"]
    X0 = x0 * x0
    F0, N0, _ = _kerr_eq_coefficients(p, 0.0, a)
    Fy = -2.0 * (p - 3.0) + 8.0 * a * a / p
    Ny = -p * (p - a * a) + 2.0 * a * a * p
    if abs(a) < 1e-12:
        X1 = p * p / (p - 3.0) ** 2
    else:
        denom = 2.0 * (F0 * X0 - N0)
        X1 = -(Fy * X0 * X0 - 2.0 * Ny * X0) / denom
    x1 = X1 / (2.0 * x0)
    dE2_dy = 1.0 / p - 2.0 * X0 / (p ** 3) + X1 / (p ** 3)
    E1 = dE2_dy / (2.0 * E0)
    L1 = x1 + a * E1
    return dict(E0=E0, E1=E1, L0=L0, L1=L1, x0=x0, x1=x1, X0=X0, X1=X1)


def _evaluate_y_expansion(p: float, a: float) -> dict[str, float]:
    """Exact analytic O(y^0) and O(y^1) (y = e^2) coefficients of equatorial Kerr
    geodesic constants and frequencies: E, L_z, x, Ups_r, Ups_phi, Gamma, Omega_r, Omega_phi.
    """
    el = kerr_EL_y_expansion(p, a)
    E0, E1 = el["E0"], el["E1"]
    L0, L1 = el["L0"], el["L1"]
    x0, x1 = el["x0"], el["x1"]
    X0, X1 = el["X0"], el["X1"]

    A0 = (p * p - 3.0 * X0) / p
    if A0 <= 0.0:
        raise ValueError(f"p={p} <= p_ISCO={kerr_isco(a)} for a={a}")
    A1 = -2.0 * X0 / p
    A2 = (X0 - 3.0 * X1) / p
    c_inv = -0.5 * (A2 / A0) + (3.0 / 16.0) * (A1 / A0) ** 2
    Ups_r0 = np.sqrt(A0)
    Ups_r1 = -Ups_r0 * c_inv

    def expand_V(kind: str):
        D = p * p - 2.0 * p + a * a
        Dp = 2.0 * p - 2.0
        Dpp = 2.0
        K0 = E0 * (p * p + a * a) - a * L0
        Kp = 2.0 * p * E0
        Kpp = 2.0 * E0
        q0 = K0 / D
        qp = (Kp - q0 * Dp) / D
        qpp = (Kpp - 2.0 * qp * Dp - q0 * Dpp) / D
        if kind == "phi":
            V0 = a * q0 + x0
            Vr = a * qp
            Vrr = a * qpp
            V1_const = a * (E1 * (p * p + a * a) - a * L1) / D + x1
        else:
            P2 = p * p + a * a
            V0 = P2 * q0 + a * x0
            Vr = 2.0 * p * q0 + P2 * qp
            Vrr = 2.0 * q0 + 4.0 * p * qp + P2 * qpp
            V1_const = P2 * (E1 * P2 - a * L1) / D + a * x1
        v1 = -p * Vr
        v2_avg = V1_const + 0.5 * (p * Vr + 0.5 * p * p * Vrr)
        b1 = -0.5 * (A1 / A0)
        V_avg1 = v2_avg + 0.5 * b1 * v1
        return V0, V_avg1

    Ups_phi0, Ups_phi1 = expand_V("phi")
    Gamma0, Gamma1 = expand_V("t")

    Omega_r0 = Ups_r0 / Gamma0
    Omega_r1 = (Ups_r1 - Omega_r0 * Gamma1) / Gamma0
    Omega_phi0 = Ups_phi0 / Gamma0
    Omega_phi1 = (Ups_phi1 - Omega_phi0 * Gamma1) / Gamma0

    return dict(
        E0=E0, E1=E1, L0=L0, L1=L1, x0=x0, x1=x1, X0=X0, X1=X1,
        Ups_r0=Ups_r0, Ups_r1=Ups_r1,
        Ups_phi0=Ups_phi0, Ups_phi1=Ups_phi1,
        Gamma0=Gamma0, Gamma1=Gamma1,
        Omega_r0=Omega_r0, Omega_r1=Omega_r1,
        Omega_phi0=Omega_phi0, Omega_phi1=Omega_phi1,
    )


# The phase calculations revisit each radius with several different inputs.
# Cache the analytic coefficients, but keep the four off-grid finite
# difference samples out of this cache and return a copy to callers.
_y_grid = lru_cache(maxsize=4500, typed=True)(_evaluate_y_expansion)


def kerr_y_expansion(p: float, a: float) -> dict[str, float]:
    """Circular values and coefficients of y=e^2 at fixed p, a."""
    return _y_grid(p, a).copy()


def kerr_y_expansion_derivs(p: float, a: float, h: float = 1e-5) -> dict[str, float]:
    """Fourth-order central differences with a bounded cache for repeated grids."""
    return _cached_p_derivatives(float(p), float(a), float(h)).copy()


@lru_cache(maxsize=4500)
def _cached_p_derivatives(p, a, h):
    fm2 = _evaluate_y_expansion(p - 2 * h, a)
    fm1 = _evaluate_y_expansion(p - h, a)
    fp1 = _evaluate_y_expansion(p + h, a)
    fp2 = _evaluate_y_expansion(p + 2 * h, a)
    out = {}
    for k in fm1:
        out[k] = (-fp2[k] + 8.0 * fp1[k] - 8.0 * fm1[k] + fm2[k]) / (12.0 * h)
    return out


def kerr_mpd_circular_shifts(p: float, a: float) -> dict[str, float]:
    """Exact linear-in-secondary-spin (s = epsilon * chi_2, aligned with +L_z)
    circular equatorial Kerr MPD (Tulczyjew-Dixon SSC) conservative shifts.

    Symbolically derived from the exact Kerr equatorial metric, Killing
    spin-curvature invariants E_tot = -p_t + (1/2) S^{ab} nabla_b xi^{(t)}_a,
    J_{z,tot} = p_phi - (1/2) S^{ab} nabla_b xi^{(phi)}_a, and exact circular
    orbit identity dE_tot/dr = Omega_phi dJ_{z,tot}/dr (Tanaka et al. 1996;
    Saijo et al. 1998, PRD 58, 064005; Skoupy & Lukes-Gerakopoulos 2021):
      dOmega_phi/ds|_r   = -(3/2) u^6 (1 - a u) / (1 + a u^3)^2
      dE/ds|_Omega       = -u^5 (1 - a u) / sqrt(1 - 3 u^2 + 2 a u^3)
    with u = 1 / sqrt(p). The main program checks the circular differential identity.
    """
    u = 1.0 / np.sqrt(p)
    u2, u3 = u * u, u ** 3
    den = np.sqrt(1.0 - 3.0 * u2 + 2.0 * a * u3)
    Om0 = u3 / (1.0 + a * u3)
    dOm_ds_r = -1.5 * (u ** 6) * (1.0 - a * u) / ((1.0 + a * u3) ** 2)
    dE_ds_Om = -(u ** 5) * (1.0 - a * u) / den
    # Exact dE/ds|_r and dJz/ds|_r via e_s = (L0 - a E0) u^6, j_s = E0 + a e_s:
    E0 = (1.0 - 2.0 * u2 + a * u3) / den
    L0 = (1.0 - 2.0 * a * u3 + a * a * u2 * u2) / (u * den)
    ut0 = (1.0 + a * u3) / den
    g_pp = 1.0 / (u2 * u2) + a * a + 2.0 * a * a * u2
    B_k = (g_pp + L0 * L0) * ut0
    e_s = (L0 - a * E0) * (u ** 6)
    j_s = E0 + a * e_s
    dE_ds_r = Om0 * B_k * dOm_ds_r + e_s
    dJz_ds_r = B_k * dOm_ds_r + j_s
    # Vary the radius so the circular frequency stays fixed.
    dOm0_du = 3.0 * u2 / ((1.0 + a * u3) ** 2)
    du_ds_Om = -dOm_ds_r / dOm0_du
    dL0_du = (
        (-6.0 * a * u2 + 4.0 * a * a * u3) * u * den
        - (1.0 - 2.0 * a * u3 + a * a * u2 * u2) * (den + u * (-3.0 * u + 3.0 * a * u2) / den)
    ) / (u2 * den * den)
    dJz_ds_Om = dJz_ds_r + dL0_du * du_ds_Om
    return dict(
        dOm_ds_r=dOm_ds_r,
        dE_ds_Om=dE_ds_Om,
        dJz_ds_Om=dJz_ds_Om,
        dE_ds_r=dE_ds_r,
        dJz_ds_r=dJz_ds_r,
    )


def kerr_dE_da_fixed_Omega(p: float, a: float) -> float:
    """Numerical partial derivative (dE0/da)|_Omega for circular equatorial Kerr orbits.
    Used for 1PA primary-spin evolution delta_a^(1)(t) from horizon angular-momentum flux!
    """
    h = 1e-6
    Om0 = 1.0 / (p ** 1.5 + a)

    def E_of_a(av):
        # Solve p(av)^{3/2} + av = 1/Om0 => p(av) = (1/Om0 - av)^{2/3}
        pv = (1.0 / Om0 - av) ** (2.0 / 3.0)
        return kerr_circular(pv, av)["E"]

    return (-E_of_a(a + 2 * h) + 8.0 * E_of_a(a + h) - 8.0 * E_of_a(a - h) + E_of_a(a - 2 * h)) / (12.0 * h)


if __name__ == "__main__":
    print("=== ISCO checks ===")
    for a in [-0.998, -0.9, -0.5, 0.0, 0.5, 0.9, 0.998]:
        print(f"  a={a:+.3f}: p_ISCO={kerr_isco(a):.10f}")
    print("\n=== Separatrix checks (e=0.2) ===")
    for a in [-0.9, 0.0, 0.5, 0.9]:
        p = kerr_separatrix(0.2, a)
        err = abs(p * kerr_EL_from_py(p, 0.2**2, a)[3] - 1.2)
        print(f"  a={a:+.2f}: p_sep(0.2)={p:.10f}  root residual={err:.3g}")
        if err > 1.e-10:
            raise ArithmeticError("Failed separatrix root check.")
    print("\n=== Verify O(y=e^2) analytic expansion vs finite-e spectral quadrature ===")
    max_rel = 0.0
    for a in [-0.9, -0.5, 0.0, 0.5, 0.9]:
        p = kerr_isco(a) + 2.5
        exp = kerr_y_expansion(p, a)
        f0 = kerr_frequencies_finite_e(p, 0.0, a)
        e = 1e-3
        y = e * e
        fe = kerr_frequencies_finite_e(p, e, a)
        for key in ["E", "Lz", "Omega_phi", "Omega_r"]:
            num_d = (fe[key] - f0[key]) / y
            ana_d = exp[key + "1"] if key != "Lz" else exp["L1"]
            rel = abs(num_d - ana_d) / max(1e-15, abs(ana_d))
            max_rel = max(max_rel, rel)
            print(f"  a={a:+.1f} p={p:5.2f} {key:9s}: ana={ana_d:+.10e} num={num_d:+.10e} rel={rel:.2e}")
    print(f"MAX rel diff (expected O(e^2) ~ 1e-6): {max_rel:.2e}")
    print("\n=== Verify MPD circular shift vs 1PAT1R (a=0) and exact first law ===")
    for a in [-0.9, 0.0, 0.5, 0.9]:
        p = kerr_isco(a) + 3.0
        mpd = kerr_mpd_circular_shifts(p, a)
        Om0 = kerr_circular(p, a)["Omega_phi"]
        u = 1.0 / np.sqrt(p)
        if abs(a) < 1e-14:
            ref_1pat1r = -(u ** 5) / np.sqrt(1.0 - 3.0 * u * u)
            err = abs(mpd["dE_ds_Om"] - ref_1pat1r)
            print(f"  a=0.0 p={p:.2f}: dE/ds|_Om err vs 1PAT1R = {err:.2e}")
        # Check d(dE_r)/dp - Om0*d(dJz_r)/dp - dOm_ds_r * dL0/dp == 0
        h = 1e-5
        m_p = kerr_mpd_circular_shifts(p + h, a)
        m_m = kerr_mpd_circular_shifts(p - h, a)
        L_p = kerr_circular(p + h, a)["Lz"]
        L_m = kerr_circular(p - h, a)["Lz"]
        res = (m_p["dE_ds_r"] - m_m["dE_ds_r"]) / (2 * h) - Om0 * (m_p["dJz_ds_r"] - m_m["dJz_ds_r"]) / (2 * h) - mpd["dOm_ds_r"] * (L_p - L_m) / (2 * h)
        print(f"  a={a:+.1f} p={p:.2f}: dE_ds_Om={mpd['dE_ds_Om']:+.8e}, dOm_ds_r={mpd['dOm_ds_r']:+.8e}, circ_id_res={abs(res):.2e}")
