#!/usr/bin/env python3
"""Independent check of the B1 target and the fixed-affine redshift response.

This is a forward test with the known, driven tensor history. It is not a
replacement GW inversion. No benchmark output or archive is used as input.
"""
import argparse
import json

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.special import sph_harm_y, spherical_jn, spherical_yn

ETA_R, R = 4., 3.
ETA_E = float(np.cbrt(ETA_R**3 - 3*ETA_R*R))
L = ETA_R - ETA_E
H_R = ETA_R**-2
LS = np.arange(3, 7)


def history(eps, tol=2.e-13):
    """Cosine amplitudes of the k=1 and sqrt(5) tensor modes from two scalars."""
    def rhs(t, y):
        p, dp, q, dq, u, du, v, dv = y
        F = 2*p*q + (p+t*dp)*(q+t*dq)
        return (dp, -4*dp/t - p/3, dq, -4*dq/t - 2*q/3,
                du, F - 2*du/t - u, dv, F/5 - 2*dv/t - 5*v)
    sol = solve_ivp(rhs, (1., ETA_R), [eps, 0., .9*eps, 0., 0., 0., 0., 0.],
                    method="DOP853", rtol=tol, atol=tol*eps**2*1.e-2,
                    dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.sol


def power(derivative):
    # A cosine of amplitude d has Fourier coefficients d/2 at both signs.
    # Contraction of each polarization tensor with itself gives 2.
    return float(abs(derivative)**2/(12*ETA_R**2*H_R**2))


def green_derivative(k, eps, order):
    """Independent derivative from analytic scalars and the retarded Green function.

    In radiation domination the regular and irregular scalar basis functions
    are j_1(x)/x and y_1(x)/x. Both are needed for the stated initial data at
    finite eta_i=1. For a tensor cosine u the variable eta*u is a forced
    undamped oscillator with zero initial displacement and velocity.
    """
    def scalar(t, omega, amp):
        def basis(eta):
            x = omega*eta
            f = np.array([fun(1, x) for fun in (spherical_jn, spherical_yn)])
            df = np.array([fun(1, x, derivative=True)
                           for fun in (spherical_jn, spherical_yn)])
            return f/x, omega*(df/x - f/x**2)
        weights = np.linalg.solve(np.array(basis(1.)), [amp, 0.])
        f, df = basis(t)
        return weights @ f, weights @ df

    x, w = leggauss(order)
    t = 1+(ETA_R-1)*(1+x)/2
    p, dp = scalar(t, 1/np.sqrt(3), eps)
    q, dq = scalar(t, np.sqrt(2/3), .9*eps)
    source = (2*p*q + (p+t*dp)*(q+t*dq))/k**2
    phase = k*(ETA_R-t)
    kernel = np.cos(phase)-np.sin(phase)/(k*ETA_R)
    return float((ETA_R-1)/(2*ETA_R) * (w @ (t*source*kernel)))


def fit(M, b, ref):
    # Each column has unit conformal derivative at reception.
    c = np.linalg.lstsq(M, b, rcond=None)[0]
    T = power(c.sum())
    return {"template_power": T, "error_percent": 100*(T/ref-1),
            "relative_residual": float(np.linalg.norm(M@c-b)/np.linalg.norm(b)),
            "condition_2": float(np.linalg.cond(M))}


def response(k, index, sol, order):
    # The phi integral of cos(2 phi) exp(-2i phi) is pi.
    mu, wm = leggauss(order)
    ang = (np.pi/2)*(1-mu**2)*wm*sph_harm_y(LS[:, None], 2, np.arccos(mu), 0.).real
    s, ws = leggauss(order)
    chi = L*(s+1)/2
    eta = ETA_R-chi
    W = 1. + (eta**3-ETA_E**3)/(3*ETA_E**3)
    angular = ang @ np.exp(1j*k*np.outer(mu, chi))
    # The associated-Legendre integral also has a spherical Bessel form.
    ell = LS[:, None]
    ratio = (ell-1)*ell*(ell+1)*(ell+2)
    analytic = (np.pi*np.sqrt((2*ell+1)*ratio/(4*np.pi)) * (1j)**(ell-2)
                * spherical_jn(ell, k*chi)/(k*chi)**2)
    np.testing.assert_allclose(angular, analytic, atol=2.e-14, rtol=0.)
    projection = angular * (ws*L/2)
    hp = sol(eta)[index]
    hp0 = float(sol(ETA_R)[index])
    ref = power(hp0)
    # An independent check of exchanging the order of the endpoint integrals.
    # J(x) integrates the unweighted redshift from 0 to x.
    z = np.zeros(len(LS), dtype=complex)
    for x, a, w in zip(chi, eta, ws*L/2):
        interior = (s+1)*x/2
        J = (ang @ np.exp(1j*k*np.outer(mu, interior))) @ (ws*x/2*sol(ETA_R-interior)[index])
        z += w*a**2*J/ETA_E**3
    b_no_shift = projection @ hp
    b = projection @ (W*hp)
    swap_error = np.linalg.norm(b-b_no_shift-z)/np.linalg.norm(b)
    # The original transfer has a factor k, canceled by multiplication by k
    # when going from its fitted coefficients to h'(eta_r).
    sgn = np.array([1., -1.])
    branches = np.exp(1j*k*np.outer(chi, sgn))
    # In radiation domination h ~ exp(-i s k eta)/eta solves the *unforced*
    # tensor equation. Normalize h' to unity at reception for each sign.
    rd = branches * (ETA_R/eta[:, None]) * ((1/eta[:, None]+1j*k*sgn)/(1/ETA_R+1j*k*sgn))
    M0 = projection @ branches
    M1 = (projection*W) @ branches
    M2 = (projection*W) @ rd
    # Integrate the original constant-amplitude columns analytically in chi.
    denom = 1j*k*(mu[:, None]+sgn)
    direct = ang @ (np.expm1(denom*L)/denom)
    np.testing.assert_allclose(M0, direct, rtol=1.e-10, atol=1.e-15)
    assert swap_error < 1.e-10
    return {"k": float(k), "hprime_cosine": hp0, "omega_reference": ref,
            "m2_linear": float(np.vdot(b, b).real),
            "endpoint_double_integral_relative_difference": float(swap_error),
            "original_on_affine_sky": fit(M0, b, ref),
            "affine_constant_amplitude": fit(M1, b, ref),
            "affine_free_radiation": fit(M2, b, ref),
            "original_on_sky_without_shift": fit(M0, b_no_shift, ref)}


def compute(eps=.05, order=48, tol=2.e-13):
    sol = history(eps, tol)
    bins = {}
    for m, k, ix in [(1, 1., 5), (2, np.sqrt(5.), 7)]:
        mode = response(k, ix, sol, order)
        mode["hprime_green_integral"] = green_derivative(k, eps, order)
        np.testing.assert_allclose(mode["hprime_green_integral"], mode["hprime_cosine"],
                                   rtol=1.e-10, atol=0.)
        bins[str(m)] = mode
    return {"epsilon": eps, "eta_r": ETA_R, "R": R, "eta_e_background": ETA_E,
            "L_com": L, "quadrature_order": order,
            "bins": bins}


def checked_results():
    primary = compute()
    refined = compute(order=80, tol=5.e-14)
    weak = compute(.01)
    checks = {}
    for n in ("1", "2"):
        a, b = primary["bins"][n], refined["bins"][n]
        delta = [abs(a["omega_reference"]/b["omega_reference"]-1),
                 abs(a["m2_linear"]/b["m2_linear"]-1)]
        for key in ("original_on_affine_sky", "affine_constant_amplitude",
                    "affine_free_radiation", "original_on_sky_without_shift"):
            delta.append(abs(a[key]["template_power"]/b[key]["template_power"]-1))
        drift = abs(a["omega_reference"]/(5**4*weak["bins"][n]["omega_reference"])-1)
        checks[n] = {"max_relative_change_48_to_80_with_tighter_ode": max(delta),
                     "relative_scaling_error": drift}
        assert max(delta) < 1.e-9 and drift < 1.e-9
    return {"B1_0.05": primary, "B1_0.01": weak, "refinement": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = checked_results()
    if args.check:
        from runtime import ARCHIVE
        old = json.loads((ARCHIVE / "b1_response.json").read_text())
        for amp in ("B1_0.05", "B1_0.01"):
            for k, mode in result[amp]["bins"].items():
                stored = old[amp]["bins"][k]
                for field, val in mode.items():
                    if isinstance(val, dict):
                        for sub, x in val.items():
                            np.testing.assert_allclose(x, stored[field][sub], rtol=1.e-7, atol=1.e-15)
                    elif field.startswith("endpoint"):
                        assert val < 1.e-10
                    else:
                        np.testing.assert_allclose(val, stored[field], rtol=1.e-8, atol=1.e-18)
        print("B1 ODE, Green integral, angular kernel, fixed-affine response and scaling checks passed.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
