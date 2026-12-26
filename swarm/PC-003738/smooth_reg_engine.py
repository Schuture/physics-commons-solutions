#!/usr/bin/env python3
"""Smooth exponential regulator (r(y) = 1/(e^y - 1)) and smoothed-Litim cross-check
engine for 3D SU(N_f) x SU(N_f) chiral sigma models (LPA and LPA').

Replaces the Litim threshold factor:
  (1 - eta/5) / (6 pi^2 (1 + M2)^(r+1))
by the exact 1D momentum integral:
  T_r(M2; eta) = (1 / (8 pi^2)) * int_0^inf y^(1/2) * (-eta y r(y) - 2 y^2 r'(y)) / (p(y) + M2)^(r+1) dy
where p(y) = y (1 + r(y)).

And replaces the Litim anomalous-dimension kernel:
  M_Litim(w1, w2) = 1 / (6 pi^2 (1 + w1)^2 (1 + w2)^2)
by the exact 1D integral:
  M(w1, w2; eta) = -(1 / (4 pi^2)) * int_0^inf y^(1/2) * (-eta y r(y) - 2 y^2 r'(y))
                   * G1(y)^2 * [-p'(y) G2(y)^2 + (2/3) y (2 p'(y)^2 G2(y)^3 - p''(y) G2(y)^2)] dy.
"""
import pickle
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.integrate import quad

OUT = Path(__file__).resolve().parent


def exp_reg_funcs(y):
    """Smooth Wetterich exponential regulator r(y) = 1/(e^y - 1) and exact derivatives.
    Careful with numerical stability for small y < 1e-4 and large y > 50!
    """
    y = np.asarray(y, dtype=float)
    scalar = y.ndim == 0
    y = np.atleast_1d(y)
    r = np.empty_like(y)
    rp = np.empty_like(y)
    p = np.empty_like(y)
    pp = np.empty_like(y)
    ppp = np.empty_like(y)

    small = y < 1e-3
    large = y > 50.0
    mid = ~(small | large)

    if np.any(small):
        ys = y[small]
        # p(y) = y e^y / (e^y - 1) = 1 + y/2 + y^2/12 - y^4/720 + y^6/30240 - ...
        p[small] = 1.0 + ys / 2.0 + ys**2 / 12.0 - ys**4 / 720.0 + ys**6 / 30240.0
        pp[small] = 0.5 + ys / 6.0 - ys**3 / 180.0 + ys**5 / 5040.0
        ppp[small] = 1.0 / 6.0 - ys**2 / 60.0 + ys**4 / 1008.0
        # y r(y) = p(y) - y
        # -2 y^2 r'(y): r(y) = (p-y)/y => y r' = p' - p/y, so -2 y^2 r' = 2(p - y p')
        # Store r and rp safely via y*r and -2*y^2*rp
        r[small] = (p[small] - ys) / ys
        rp[small] = -(p[small] - ys * pp[small]) / (ys**2)

    if np.any(mid):
        ym = y[mid]
        em = np.exp(-ym)
        d = 1.0 - em  # 1 - e^{-y}
        # r = e^{-y} / (1 - e^{-y})
        r[mid] = em / d
        # r' = -e^{-y} / (1 - e^{-y})^2
        rp[mid] = -em / (d * d)
        # p = y / (1 - e^{-y})
        p[mid] = ym / d
        # p' = (d - y em) / d^2
        pp[mid] = (d - ym * em) / (d * d)
        # p'' = d/dy [(d - y em)/d^2] = em * (y(1+em) - 2d) / d^3
        ppp[mid] = em * (ym * (1.0 + em) - 2.0 * d) / (d * d * d)

    if np.any(large):
        yl = y[large]
        em = np.exp(-yl)
        r[large] = em
        rp[large] = -em
        p[large] = yl * (1.0 + em)
        pp[large] = 1.0 + (1.0 - yl) * em
        ppp[large] = (yl - 2.0) * em

    if scalar:
        return r[0], rp[0], p[0], pp[0], ppp[0]
    return r, rp, p, pp, ppp


def exp_reg_dot_terms(y):
    """Return (y*r(y), -2*y^2*r'(y), p(y), p'(y), p''(y)) stably for all y >= 0."""
    r, rp, p, pp, ppp = exp_reg_funcs(y)
    if np.ndim(y) == 0:
        if y < 1e-3:
            yr = p - y
            m2y2rp = 2.0 * (p - y * pp)
            return float(yr), float(m2y2rp), float(p), float(pp), float(ppp)
        return float(y * r), float(-2.0 * y * y * rp), float(p), float(pp), float(ppp)
    yr = y * r
    m2y2rp = -2.0 * y * y * rp
    sm = y < 1e-3
    if np.any(sm):
        yr[sm] = p[sm] - y[sm]
        m2y2rp[sm] = 2.0 * (p[sm] - y[sm] * pp[sm])
    return yr, m2y2rp, p, pp, ppp


# Precompute Gauss-Legendre / mapped quadrature nodes for BLAZINGLY fast smooth-reg evaluation!
# Map y = t^2 / (1 - t)^2? Better: use composite Gauss-Legendre on y = u^2 with u in [0, 8]
# (since e^{-64} ~ 1e-28!) with 200 nodes -> 1e-15 accuracy across all M2 > -0.95!
def make_exp_quad(n_u=160, u_max=7.5):
    """Quadrature for int_0^inf y^{1/2} f(y) dy = 2 int_0^{u_max} u^2 f(u^2) du."""
    # Split [0, u_max] into [0, 1.5] and [1.5, u_max] for crisp small-y accuracy
    x1, w1 = np.polynomial.legendre.leggauss(n_u // 2)
    u1 = 0.75 * (x1 + 1.0)
    wu1 = 0.75 * w1
    x2, w2 = np.polynomial.legendre.leggauss(n_u // 2)
    u2 = 0.5 * (u_max - 1.5) * (x2 + 1.0) + 1.5
    wu2 = 0.5 * (u_max - 1.5) * w2
    u = np.concatenate([u1, u2])
    wu = np.concatenate([wu1, wu2])
    y = u * u
    yr, m2y2rp, p, pp, ppp = exp_reg_dot_terms(y)
    # Weight includes factor 2 * u^2 * wu for int_0^inf y^{1/2} (...) dy
    w_base = 2.0 * u * u * wu
    return {
        "y": y, "w": w_base,
        "A": w_base * m2y2rp,   # eta-independent part of (-eta yr - 2 y^2 r')
        "B": w_base * yr,       # coefficient of -eta
        "p": p, "pp": pp, "ppp": ppp,
    }


_QUAD_CACHE = {}


def get_quad(n_u=160, u_max=7.5):
    key = (n_u, u_max)
    if key not in _QUAD_CACHE:
        _QUAD_CACHE[key] = make_exp_quad(n_u, u_max)
    return _QUAD_CACHE[key]


def T_exp(r, M2, eta=0.0, n_u=160):
    """Exact smooth exponential threshold function T_r(M2; eta)."""
    q = get_quad(n_u)
    denom = (q["p"] + M2) ** (r + 1)
    return float(np.sum((q["A"] - eta * q["B"]) / denom) / (8.0 * np.pi**2))


def dT_exp_dM2(r, M2, eta=0.0, n_u=160):
    return -(r + 1) * T_exp(r + 1, M2, eta=eta, n_u=n_u)


def M_exp(w1, w2, eta=0.0, n_u=160):
    """Exact smooth exponential eta kernel M(w1, w2; eta) verified against 2D FD!"""
    q = get_quad(n_u)
    y, p, pp, ppp = q["y"], q["p"], q["pp"], q["ppp"]
    G1 = 1.0 / (p + w1)
    G2 = 1.0 / (p + w2)
    dp2_G2 = -pp * G2**2 + (2.0 / 3.0) * y * (2.0 * pp**2 * G2**3 - ppp * G2**2)
    return float(-np.sum((q["A"] - eta * q["B"]) * (G1**2) * dp2_G2) / (4.0 * np.pi**2))


def verify_smooth_kernels():
    """Verify M_exp(w1, w2; eta) against direct 2D (q, cos theta) finite-difference
    derivative lim_{p->0} (1/p^2) int d^3q/(2pi)^3 dotR(q) G1(q)^2 [G2(q+p) - G2(q)]!
    And verify T_exp against scipy.integrate.quad!
    """
    print("=== Verifying smooth exponential regulator kernels ===")
    for r in [1, 2, 3, 4]:
        for M2, eta in [(-0.3, 0.0), (-0.35, 0.1), (0.2, -0.05)]:
            t_gl = T_exp(r, M2, eta, n_u=160)
            def integrand(y):
                yr, m2y2rp, p, _, _ = exp_reg_dot_terms(y)
                return np.sqrt(y) * (m2y2rp - eta * yr) / ((p + M2) ** (r + 1)) / (8.0 * np.pi**2)
            t_q, _ = quad(integrand, 0.0, 60.0, epsabs=1e-13, epsrel=1e-12)
            err = abs(t_gl - t_q)
            assert err < 1e-11, f"T_exp err={err} at r={r}, M2={M2}"
    print("  T_exp matches scipy.quad to < 1e-11 for r=1..4!")

    # Verify M_exp vs 2D FD in (q, x=cos theta)
    for w1, w2, eta in [(0.0, 0.0, 0.0), (-0.3, -0.3, 0.05), (0.1, 0.8, 0.03), (0.8, 0.1, 0.03)]:
        m_ana = M_exp(w1, w2, eta, n_u=160)
        # Direct 2D integral for small p_ext using central (G2(q+p) + G2(q-p) - 2 G2(q)) / p^2
        p_ext = 1e-3
        xq, wq = np.polynomial.legendre.leggauss(200)
        # Map u in [0, 7.5], y = u^2
        u = 3.75 * (xq + 1.0)
        wu = 3.75 * wq
        xx, wx = np.polynomial.legendre.leggauss(32)
        U, X = np.meshgrid(u, xx, indexing="ij")
        WU, WX = np.meshgrid(wu, wx, indexing="ij")
        y0 = U * U
        yr0, m2rp0, p0, _, _ = exp_reg_dot_terms(y0)
        dotR = m2rp0 - eta * yr0
        G1 = 1.0 / (p0 + w1)
        yp = y0 + 2.0 * U * p_ext * X + p_ext**2
        ym = y0 - 2.0 * U * p_ext * X + p_ext**2
        _, _, pp_p, _, _ = exp_reg_dot_terms(yp)
        _, _, pp_m, _, _ = exp_reg_dot_terms(ym)
        d2G2 = (1.0 / (pp_p + w2) + 1.0 / (pp_m + w2) - 2.0 / (p0 + w2)) / (2.0 * p_ext**2)
        # Wait: (f(p) + f(-p) - 2 f(0)) / p^2 = 2 * d f / d(p^2) => divide by 2!
        # Wait: also int_{-1}^1 dx has factor 1/2 in int d^3q/(2pi)^3 = (1/(4 pi^2)) int q^2 dq int_{-1}^1 dx!
        # Check: f(p) = c p^2 => (c p^2 + c p^2 - 0)/(2 p^2) = c! EXACT!
        # int d^3q/(2pi)^3 = (1/(4 pi^2)) int_0^inf q^2 dq int_{-1}^1 dx
        m_fd = -float(np.sum(WU * WX * U * U * dotR * G1**2 * d2G2) / (4.0 * np.pi**2))
        err = abs(m_ana - m_fd)
        print(f"  M_exp({w1},{w2};eta={eta}): ana={m_ana:.10f}, 2D_FD={m_fd:.10f}, err={err:.2e}")
        assert err < 1e-5, f"M_exp mismatch: {err}"

    # Verify smoothed-Litim recovers exact Litim 1/(6 pi^2 (1+w1)^2 (1+w2)^2)!
    print("  Checking smoothed-Litim limit -> 1/(6 pi^2 (1+w1)^2 (1+w2)^2)...")
    for w1, w2 in [(0.0, 0.0), (-0.3, 0.4)]:
        litim = 1.0 / (6.0 * np.pi**2 * (1.0 + w1)**2 * (1.0 + w2)**2)
        for alpha in [20.0, 80.0]:
            # r(y) = (1/y - 1) * S(y), S(y) = 1/(1 + exp(alpha*(y-1)))
            yy, wy = np.polynomial.legendre.leggauss(400)
            y = 1.0 * (yy + 1.0) # [0, 2]
            wy = 1.0 * wy
            s = 1.0 / (1.0 + np.exp(alpha * (y - 1.0)))
            sp1 = -alpha * s * (1.0 - s)
            sp2 = -alpha * sp1 * (1.0 - 2.0 * s)
            # p(y) = y + (1 - y) s
            p = y + (1.0 - y) * s
            pp = 1.0 - s + (1.0 - y) * sp1
            ppp = -2.0 * sp1 + (1.0 - y) * sp2
            # -2 y^2 r' = -2 y^2 [ (-1/y^2) s + (1/y - 1) sp1 ] = 2 s - 2 y (1 - y) sp1
            m2rp = 2.0 * s - 2.0 * y * (1.0 - y) * sp1
            G1 = 1.0 / (p + w1)
            G2 = 1.0 / (p + w2)
            dp2_G2 = -pp * G2**2 + (2.0 / 3.0) * y * (2.0 * pp**2 * G2**3 - ppp * G2**2)
            val = -float(np.sum(wy * np.sqrt(y) * m2rp * G1**2 * dp2_G2) / (4.0 * np.pi**2))
            print(f"    (w1={w1},w2={w2}) alpha={alpha:4.0f}: smooth_litim={val:.8f}, exact_litim={litim:.8f}, rel={abs(val-litim)/litim:.2e}")


def decompose_beta_by_pole_power(expr, M2_sym, eta_sym, deg):
    """Decompose a cached Litim beta function:
      beta = (deg/2 - 3 + deg/2 * eta) * c + (1 - eta/5)/(6 pi^2) * sum_{r>=1} P_r(coups) / (1+M2)^(r+1)
    Returns list of (r, P_r_expr) for exact replacement by T_r(M2; eta)!
    """
    c_pref = (sp.Rational(deg - 6, 2) + sp.Rational(deg, 2) * eta_sym)
    # Extract loop part by setting eta -> 0 and subtracting canon_0 * c
    loop_eta0 = sp.expand(expr.subs(eta_sym, 0) - sp.Rational(deg - 6, 2) * sp.Symbol("DUMMY", real=True))
    # Caller passes c_sym
    raise NotImplementedError("Use compile_smooth_beta_system")


def compile_smooth_beta_system(nf, max_deg=6, n_u=160):
    """Compile exact smooth-exponential-regulator beta functions for (nf, max_deg)."""
    with open(OUT / f"betas_Nf{nf}_deg{max_deg}.pkl", "rb") as f:
        data = pickle.load(f)
    basis = data["basis"]
    betas = data["betas"]
    names = [nm for nm, _, _ in basis]
    syms = [sp.Symbol(nm, real=True) for nm in names]
    M2_sym = sp.Symbol("M2", real=True)
    eta_sym = sp.Symbol("eta", real=True)
    u_sym = sp.Symbol("_u", real=True)  # u = 1 / (1 + M2)

    terms_by_name = {}
    all_rs = set()
    for nm, _, deg in basis:
        c_sym = sp.Symbol(nm, real=True)
        d0 = sp.Rational(deg - 6, 2)
        # loop_litim = (beta(eta=0) - d0*c) * 6 pi^2
        loop_raw = sp.expand((betas[nm].subs(eta_sym, 0) - d0 * c_sym) * 6 * sp.pi**2)
        # Substitute (1 + M2) -> 1/u to extract powers of 1/(1+M2)
        expr_u = sp.expand(sp.cancel(loop_raw.subs(M2_sym, 1 / u_sym - 1)))
        pu = sp.Poly(expr_u, u_sym)
        r_list = []
        for (pw,), coef in pu.terms():
            r = pw - 1  # since 1/(1+M2)^(r+1) = u^(r+1)
            assert r >= 1, f"Unexpected power pw={pw} in {nm}"
            all_rs.add(r)
            fn = sp.lambdify(syms, coef, "numpy")
            r_list.append((r, fn))
        terms_by_name[nm] = (float(d0), float(deg) / 2.0, r_list)

    all_rs = sorted(all_rs)

    def eval_betas(vec, eta_val=0.0):
        M2 = float(vec[names.index("M2")])
        Tr = {r: T_exp(r, M2, eta=eta_val, n_u=n_u) for r in all_rs}
        out = np.empty(len(names))
        for i, nm in enumerate(names):
            d0, d_eta, r_list = terms_by_name[nm]
            val = (d0 + d_eta * eta_val) * vec[i]
            for r, fn in r_list:
                val += Tr[r] * float(fn(*vec))
            out[i] = val
        return out

    return basis, names, eval_betas


if __name__ == "__main__":
    verify_smooth_kernels()
