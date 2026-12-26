"""
Exact Limiting-Case Verification (all 5 benchmarks) + BC & Radial-Profile Robustness
+ Theorem 1 Analytic Continuation & Fractal Pinching + Theorem 2 Full Benchmark.
"""

import numpy as np
from scipy.optimize import brentq


def exact_on_axis_lsmq_2609_34858(T, Omega_I, p, N_quad=120):
    """
    Exact unbounded on-axis (rho = 0) LSM_q scalar condensate & gap equation
    from Patuleanu & Ambrus (arXiv:2609.34858 Eq. 77) at mu = 0:
      <psi_bar psi>|_{rho=0} = (Nc*Nf / (2*pi^2)) * 2 * int_M^inf dE * p*M * [ 1/(e^{bE - i*b*OmI/2} + 1) + 1/(e^{bE + i*b*OmI/2} + 1) ]
    Note: at mu = 0, sum_{varsigma=+-1} gives factor 2, and the bracket is:
      2 * Re[ 1 / (e^{bE - i*Otilde/2} + 1) ] = 2 * (e^{bE} cos(Otilde/2) + 1) / (e^{2bE} + 2 e^{bE} cos(Otilde/2) + 1)
    Gap equation (Eq. 12): lam * (sig^2 - v2) * sig - h + g * <psi_bar psi> = 0.
    """
    x_gl, w_gl = np.polynomial.legendre.leggauss(N_quad)
    th = 0.25 * np.pi * (x_gl + 1.0)
    w = 0.25 * np.pi * w_gl
    c_half = np.cos(0.5 * Omega_I / T)
    g, lam, v2, h, Nf, Nc = p["g"], p["lam"], p["v2"], p["h"], p["Nf"], p["Nc"]

    def gap(sig):
        M = g * sig
        # integrate over p in [0, inf): dE * p = p^2 dp / E
        p_val = T * np.tan(th)
        dp = T / (np.cos(th) ** 2)
        E = np.sqrt(p_val * p_val + M * M)
        u = np.exp(-E / T)
        # Re[ 1/(e^{bE - i*a} + 1) ] = (u*cos(a) + u^2) / (1 + 2*u*cos(a) + u^2)
        re_f = (u * c_half + u * u) / (1.0 + 2.0 * u * c_half + u * u)
        # Check factor: in Eq (77): (Nc*Nf/(2*pi^2)) * sum_{varsigma=+-1} int p*M dE * [2 * re_f]
        # = (2*Nc*Nf / pi^2) * M * int_0^inf (p^2 / E) * re_f dp!
        # Notice at Omega_I = 0 (c_half = 1): re_f = u/(1+u) = 1/(e^{bE}+1),
        # so g*<psi_bar psi> = (2*Nc*Nf*g^2*sig / pi^2) * int (p^2/E)/(e^{bE}+1) dp,
        # which MATCHES our exact static R->inf LSM_q gap equation!
        cond = (2.0 * Nc * Nf * M / (np.pi**2)) * np.sum(w * dp * (p_val * p_val / E) * re_f)
        return lam * sig * (sig * sig - v2) - h + g * cond

    return float(brentq(gap, 1e-7, 0.12, xtol=1e-13))


def extract_even_taylor_coeffs(fn_of_w, w_scale, n_deg=4):
    """
    Extract exact even Taylor coefficients c_0, c_2, c_4, c_6 of f(Omega) = F(w = Omega^2)
    on a one-sided Chebyshev/clustered grid w_k in [0, w_scale] (w_scale > 0 for real, < 0 for imag).
    Uses Vandermonde polynomial fit of degree n_deg in u = w / w_scale, scaled back to w.
    """
    # Chebyshev nodes mapped to [0, 1] for optimal conditioning
    k = np.arange(n_deg + 1)
    u = 0.5 * (1.0 - np.cos(np.pi * k / n_deg))
    ws = u * w_scale
    vals = np.array([fn_of_w(w) for w in ws], dtype=np.float64)
    # Fit polynomial in u: sum_{j=0}^{n_deg} a_j u^j
    V = np.vander(u, N=n_deg + 1, increasing=True)
    a = np.linalg.solve(V, vals)
    coeffs = np.array([a[j] / (w_scale**j) for j in range(n_deg + 1)])
    return coeffs  # [c0, c2, c4, c6, ...]


def pade_eval_from_coeffs(coeffs, w, order="2/2"):
    """
    Evaluate even Pade approximant in w = Omega^2 from exact Taylor coefficients [c0, c2, c4, c6]:
      - order='2/2' ([1/1] in w): (a0 + a1 w) / (1 + b1 w), pole at w_p = -1/b1
      - order='4/2' ([2/1] in w): (a0 + a1 w + a2 w^2) / (1 + b1 w), pole at w_p = -1/b1
    Returns (val, w_pole).
    """
    c0, c2, c4 = coeffs[0], coeffs[1], coeffs[2]
    if order == "2/2":
        if abs(c2) < 1e-18:
            return c0 + c2 * w, np.inf
        b1 = -c4 / c2
        a0 = c0
        a1 = c2 + a0 * b1
        val = (a0 + a1 * w) / (1.0 + b1 * w)
        w_pole = -1.0 / b1 if abs(b1) > 1e-18 else np.inf
        return val, w_pole
    elif order == "4/2":
        c6 = coeffs[3]
        if abs(c4) < 1e-18:
            return c0 + c2 * w + c4 * w * w, np.inf
        b1 = -c6 / c4
        a0 = c0
        a1 = c2 + a0 * b1
        a2 = c4 + c2 * b1
        val = (a0 + a1 * w + a2 * w * w) / (1.0 + b1 * w)
        w_pole = -1.0 / b1 if abs(b1) > 1e-18 else np.inf
        return val, w_pole
    else:
        raise ValueError(order)


def fit_window_continuations(w_imag_pts, y_imag_pts, w_real_targets):
    """
    Lattice-style analytic continuation from discrete imaginary-rotation data
    w_imag_pts <= 0 (with w_imag_pts[0] == 0) to real rotation w_real_targets > 0.
    Fits:
      - Taylor [2]: deg 1 in w (anchored at y(0))
      - Taylor [4]: deg 2 in w (anchored at y(0))
      - Taylor [6]: deg 3 in w (anchored at y(0))
      - Pade [2/2]: (y0 + a1 w) / (1 + b1 w) via exact linearized/nonlinear least squares
      - Pade [4/2]: (y0 + a1 w + a2 w^2) / (1 + b1 w) via exact nonlinear least squares
    """
    from scipy.optimize import least_squares
    w_im = np.asarray(w_imag_pts, dtype=np.float64)
    y_im = np.asarray(y_imag_pts, dtype=np.float64)
    y0 = y_im[0]
    w_re = np.asarray(w_real_targets, dtype=np.float64)

    out = {}
    for deg, name in [(1, "T2"), (2, "T4"), (3, "T6")]:
        # Anchored polynomial y(w) = y0 + sum_{j=1}^deg c_j w^j
        X = np.vstack([w_im[1:] ** j for j in range(1, deg + 1)]).T
        c, *_ = np.linalg.lstsq(X, y_im[1:] - y0, rcond=None)
        y_pred = y0 + sum(c[j - 1] * (w_re**j) for j in range(1, deg + 1))
        out[name] = y_pred

    # Pade [2/2]: y(w) = (y0 + a1 w) / (1 + b1 w) -> initial guess from T4
    X2 = np.vstack([w_im[1:], w_im[1:] ** 2]).T
    c2, *_ = np.linalg.lstsq(X2, y_im[1:] - y0, rcond=None)
    b1_0 = -c2[1] / c2[0] if abs(c2[0]) > 1e-14 else 0.0
    a1_0 = c2[0] + y0 * b1_0
    # Bound b1 so denominator stays > 0 on training interval w_im <= 0
    w_min = float(np.min(w_im))  # negative
    b1_max = 0.99 / abs(w_min) if w_min < 0 else 1e6
    res22 = least_squares(
        lambda p: (y0 + p[0] * w_im[1:]) / (1.0 + p[1] * w_im[1:]) - y_im[1:],
        [a1_0, np.clip(b1_0, -b1_max * 0.5, b1_max * 0.5)],
        bounds=([-np.inf, -np.inf], [np.inf, b1_max]),
        ftol=1e-14, xtol=1e-14,
    )
    a1, b1 = res22.x
    out["P22"] = (y0 + a1 * w_re) / (1.0 + b1 * w_re)
    out["P22_wpole"] = -1.0 / b1 if abs(b1) > 1e-14 else np.inf

    # Pade [4/2]: y(w) = (y0 + a1 w + a2 w^2) / (1 + b1 w) -> initial guess from T6
    X3 = np.vstack([w_im[1:], w_im[1:] ** 2, w_im[1:] ** 3]).T
    c3, *_ = np.linalg.lstsq(X3, y_im[1:] - y0, rcond=None)
    b1_0 = -c3[2] / c3[1] if abs(c3[1]) > 1e-14 else 0.0
    a1_0 = c3[0] + y0 * b1_0
    a2_0 = c3[1] + c3[0] * b1_0
    res42 = least_squares(
        lambda p: (y0 + p[0] * w_im[1:] + p[1] * w_im[1:] ** 2) / (1.0 + p[2] * w_im[1:]) - y_im[1:],
        [a1_0, a2_0, np.clip(b1_0, -b1_max * 0.5, b1_max * 0.5)],
        bounds=([-np.inf, -np.inf, -np.inf], [np.inf, np.inf, b1_max]),
        ftol=1e-14, xtol=1e-14,
    )
    a1, a2, b1 = res42.x
    out["P42"] = (y0 + a1 * w_re + a2 * w_re**2) / (1.0 + b1 * w_re)
    out["P42_wpole"] = -1.0 / b1 if abs(b1) > 1e-14 else np.inf
    return out
