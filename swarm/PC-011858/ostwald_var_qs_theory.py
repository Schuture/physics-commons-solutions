#!/usr/bin/env python3
"""
Exact 3D O(grad^4) Active Cahn-Hilliard theory for variance/heterogeneity-sensitive
quorum-sensing 3D ABPs (tQSAP-ABP + variance-QS):
    v_i = v_bar(rho_eff(r_i)),
    rho_eff(r_i) = rho_K(r_i) - b0 * Var_K(rho_K)(r_i),
where K is a normalized isotropic Gaussian kernel of std sigma_s per axis:
    rho_K(r) = (K * rho)(r) = rho + (sigma_s^2 / 2) grad^2 rho + O(grad^4),
    Var_K(rho_K)(r) = int K(u) [rho_K(r+u) - rho_K(r)]^2 du
                    = sigma_s^2 |grad rho|^2 + O(grad^4).

Key results verified symbolically (SymPy, exact zero residuals) and numerically:
  1. Exact formal adjoint for general O(grad^4) current
       J = -grad[mu0(rho) - K(rho) grad^2 rho + lam(rho) |grad rho|^2]
           + zeta(rho) (grad^2 rho) grad rho + nu(rho) |grad rho|^2 grad rho
     is L*[psi] = K*psi'' + (K' + 2*lam_bar)*psi' + 2*nu_bar*psi = 0
     with lam_bar = lam - zeta/2 and nu_bar = nu - zeta'/2 (PLUS 2*nu_bar*psi,
     correcting the sign error -2*nu_bar*psi in the initial submission).
  2. Exact DD-O(grad^4) positivity theorem: in the diffusive-gradient limit
     J_DD = -T grad rho - (tau/6) v(rho_eff) grad(v(rho_eff) rho),
     rho*J_DD = -grad[T*rho^2/2 + (tau/12)(v*rho)^2] implies psi_1(rho) = rho is an
     exact solution for all b0, the second solution satisfies psi_2 = rho*u(rho)
     with u'(rho) = C*exp(-4*b0*rho)/(rho*K(rho)), and the Ostwald integrand is
       K*psi_V' - zeta*psi_V = C_V * exp(-4*b0*rho) > 0 pointwise everywhere.
     Therefore sigma_V > 0 and sigma_L > 0 strictly for ALL b0 in the DD limit.
  3. Exact finite-tau 3D 1-body multiple-scale (MS) O(grad^4) theory: finite-tau
     nematic/advective terms break rho*J = -grad(P_eff) and produce a qualitative
     sigma_V < 0, sigma_cw > 0 region with strictly monotonic profiles (w > 0, no
     clamping). At deep quench (T=0.5), every negative-sigma_V point (b0 >= 2.5)
     has min rho_eff <= -17.5 < 0, so the gradient theory does not support the
     clamped T=0.5 particle model. At shallower quenches (T=2.0, 3.0), MS O(grad^4)
     agrees quantitatively with the full nonlocal Fokker-Planck equation near Tc
     (T=4.3) and at b0=0, but breaks down quantitatively at the finite b0 needed
     to flip sigma_V < 0 (see full_nonlocal_fp_3d.py, which establishes the
     unclamped sigma_V < 0, sigma_cw > 0 window without gradient truncation, e.g.
     T=3.0, b0=5.0 and T=2.0, b0=2.75-3.0, and shows that the MS examples
     T=3.0, b0=10.0 and T=2.0, b0=6.0 actually have sigma_cw < 0 in full FP).
  4. Direct real-space 3D spherical bubble J_r = 0 solutions (R=100, 200, 400 and
     planar R=inf, residual < 1e-9) use the SAME truncated MS O(grad^4)
     coefficients and therefore cross-check the w(rho) BVP/adjoint solver against
     real-space PDE integration of the truncated model; they do NOT test the
     gradient truncation itself.
"""
import json
import os
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid
from scipy.linalg import solve_banded
from scipy.optimize import least_squares, root


def v_derivs(x, v0=8.0, v1=1.0, rw=1.5, sw=0.5):
    th = np.tanh((x - rw) / sw)
    sech2 = 1.0 - th * th
    v = v1 + 0.5 * (v0 - v1) * (1.0 - th)
    vp = -0.5 * (v0 - v1) * sech2 / sw
    vpp = (v0 - v1) * th * sech2 / (sw * sw)
    return v, vp, vpp


def make_var_qs_dd(v0=8.0, v1=1.0, rw=1.5, sw=0.5, tau=1.0, T=0.5, sigma_s=1.5, b0=0.0):
    """Exact 3D DD-O(grad^4) coefficients for rho_eff = rho_K - b0 * Var_K(rho_K)."""
    s2 = sigma_s * sigma_s

    def mu0p(x):
        v, vp, _ = v_derivs(x, v0, v1, rw, sw)
        return T + (tau / 6.0) * (v * v + x * v * vp)

    def K_f(x):
        v, vp, _ = v_derivs(x, v0, v1, rw, sw)
        return -(tau * s2 / 12.0) * x * v * vp

    def zeta_f(x):
        v, vp, _ = v_derivs(x, v0, v1, rw, sw)
        return -(tau * s2 / 12.0) * v * vp

    def lam_f(x):
        return 2.0 * b0 * K_f(x)

    def nu_f(x):
        return -2.0 * b0 * zeta_f(x)

    return mu0p, K_f, lam_f, zeta_f, nu_f


def make_var_qs_3d_ms(v0=8.0, v1=1.0, rw=1.5, sw=0.5, tau=1.0, T=2.0, sigma_s=1.5, b0=0.0):
    """Exact 3D full 1-body multiple-scale (finite-tau) O(grad^4) coefficients."""
    s2 = sigma_s * sigma_s

    def mu0p(x):
        v, vp, _ = v_derivs(x, v0, v1, rw, sw)
        return T + (tau / 6.0) * (v * v + x * v * vp)

    def K_f(x):
        v, vp, _ = v_derivs(x, v0, v1, rw, sw)
        return -tau * v * (
            90.0 * s2 * x * vp
            - 15.0 * tau**2 * x**2 * v * vp**2
            - 26.0 * tau**2 * x * v**2 * vp
            - 11.0 * tau**2 * v**3
        ) / 1080.0

    def lam_f(x):
        v, vp, vpp = v_derivs(x, v0, v1, rw, sw)
        return -tau * v * (
            -90.0 * T * tau * x * vpp - 180.0 * T * tau * vp
            + 180.0 * b0 * s2 * x * vp
            + 15.0 * tau**2 * x**2 * v * vp * vpp + 15.0 * tau**2 * x**2 * vp**3
            + 11.0 * tau**2 * x * v**2 * vpp + 53.0 * tau**2 * x * v * vp**2
            + 30.0 * tau**2 * v**2 * vp
        ) / 1080.0

    def zeta_f(x):
        v, vp, _ = v_derivs(x, v0, v1, rw, sw)
        return -tau * v * vp * (
            18.0 * s2 + 3.0 * tau**2 * x**2 * vp**2 + 4.0 * tau**2 * x * v * vp + tau**2 * v**2
        ) / 216.0

    def nu_f(x):
        v, vp, vpp = v_derivs(x, v0, v1, rw, sw)
        return tau * (
            90.0 * T * tau * x * vp * vpp + 180.0 * T * tau * vp**2
            + 180.0 * b0 * s2 * v * vp
            - 15.0 * tau**2 * x**2 * v * vp**2 * vpp - 15.0 * tau**2 * x**2 * vp**4
            - 5.0 * tau**2 * x * v**2 * vp * vpp - 50.0 * tau**2 * x * v * vp**3
            + 3.0 * tau**2 * v**3 * vpp - 21.0 * tau**2 * v**2 * vp**2
        ) / 1080.0

    return mu0p, K_f, lam_f, zeta_f, nu_f


def solve_Ograd4_exact(mu0p_fn, K_fn, lam_fn, zeta_fn, nu_fn, rmin, rmax,
                       n_grid=1200, M_bvp=1201, eps_fd=1e-5, init_guess=None,
                       sigma_s=1.5, b0=0.0, sw=0.5, v0=8.0, v1=1.0, rw=1.5, tau=1.0,
                       w_tol=1e-7):
    """Exact-adjoint tridiagonal BVP + midpoint-anchored RK4 solver for 3D O(grad^4) theory.
    Rejects any solution with w_rel_min < -w_tol (strictly admissible monotonic profiles only).
    """
    xs = np.linspace(rmin, rmax, n_grid)
    K_vals = np.array([K_fn(x) for x in xs])
    if np.any(~np.isfinite(K_vals)) or np.min(K_vals) <= 1e-12:
        return {"ok": False, "reason": "nonpositive_K", "K_min": float(np.nanmin(K_vals))}

    def coefs(x):
        e = min(eps_fd, 0.25 * max(x - rmin, 1e-7), 0.25 * max(rmax - x, 1e-7))
        K = K_fn(x)
        Kp = (K_fn(x + e) - K_fn(x - e)) / (2.0 * e)
        lam = lam_fn(x)
        z = zeta_fn(x)
        zp = (zeta_fn(x + e) - zeta_fn(x - e)) / (2.0 * e)
        lb = lam - 0.5 * z
        nb = nu_fn(x) - 0.5 * zp
        return K, Kp, lb, nb, z

    def rhs_psi(x, y):
        K, Kp, lb, nb, _ = coefs(x)
        # Exact formal adjoint: K*psi'' + (K' + 2*lb)*psi' + 2*nb*psi = 0
        return [y[1], (-2.0 * nb * y[0] - (Kp + 2.0 * lb) * y[1]) / K]

    mup_grid = np.array([mu0p_fn(x) for x in xs])
    neg_idx = np.where(mup_grid < 0.0)[0]
    if len(neg_idx) < 2:
        return {"ok": False, "reason": "no_spinodal"}
    rho_s1, rho_s2 = float(xs[neg_idx[0]]), float(xs[neg_idx[-1]])

    def rk4_psi(grid, y0, y1):
        n = len(grid)
        p = np.zeros(n)
        dp = np.zeros(n)
        p[0], dp[0] = y0, y1
        for i in range(n - 1):
            x = grid[i]
            h = grid[i + 1] - x
            k1 = rhs_psi(x, [p[i], dp[i]])
            k2 = rhs_psi(x + 0.5 * h, [p[i] + 0.5 * h * k1[0], dp[i] + 0.5 * h * k1[1]])
            k3 = rhs_psi(x + 0.5 * h, [p[i] + 0.5 * h * k2[0], dp[i] + 0.5 * h * k2[1]])
            k4 = rhs_psi(x + h, [p[i] + h * k3[0], dp[i] + h * k3[1]])
            p[i + 1] = p[i] + h / 6.0 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            dp[i + 1] = dp[i] + h / 6.0 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            if not (np.isfinite(p[i + 1]) and np.isfinite(dp[i + 1])) or abs(p[i + 1]) > 1e80:
                return None
        return p, dp

    rmid = 0.5 * (rho_s1 + rho_s2)
    i_mid = int(np.argmin(np.abs(xs - rmid)))
    xs_hi = xs[i_mid:]
    xs_lo = xs[:i_mid + 1][::-1]

    def build_basis(y0, y1):
        hi = rk4_psi(xs_hi, y0, y1)
        lo = rk4_psi(xs_lo, y0, y1)
        if hi is None or lo is None:
            return None
        return (np.concatenate([lo[0][::-1][:-1], hi[0]]),
                np.concatenate([lo[1][::-1][:-1], hi[1]]))

    b1 = build_basis(1.0, 0.0)
    b2 = build_basis(0.0, 1.0)
    if b1 is None or b2 is None:
        return {"ok": False, "reason": "psi_overflow"}

    Pi1 = CubicSpline(xs, mup_grid * b1[0]).antiderivative()(xs)
    Pi2 = CubicSpline(xs, mup_grid * b2[0]).antiderivative()(xs)
    sc1, sc2 = max(np.max(np.abs(Pi1)), 1e-12), max(np.max(np.abs(Pi2)), 1e-12)
    cs1 = CubicSpline(xs, Pi1 / sc1)
    cs2 = CubicSpline(xs, Pi2 / sc2)

    if init_guess is None:
        cv = np.linspace(rmin + 0.02 * (rmax - rmin), rho_s1 - 1e-3, 25)
        cl = np.linspace(rho_s2 + 1e-3, rmax - 0.02 * (rmax - rmin), 25)
        err2 = (cs1(cl)[None, :] - cs1(cv)[:, None]) ** 2 + (cs2(cl)[None, :] - cs2(cv)[:, None]) ** 2
        iv, il = np.unravel_index(np.argmin(err2), err2.shape)
        init_guess = [float(cv[iv]), float(cl[il])]

    sol = least_squares(lambda ab: [float(cs1(ab[1]) - cs1(ab[0])), float(cs2(ab[1]) - cs2(ab[0]))],
                        init_guess,
                        bounds=([rmin + 1e-4, rho_s2 + 1e-4], [rho_s1 - 1e-4, rmax - 1e-4]),
                        xtol=1e-13, ftol=1e-15, gtol=1e-13, max_nfev=2000)
    rv, rl = float(sol.x[0]), float(sol.x[1])
    rnorm = float(np.linalg.norm(sol.fun))
    if rnorm > 1e-5:
        return {"ok": False, "reason": "no_binodal_root", "rnorm": rnorm, "rv_try": rv, "rl_try": rl}
    if rv <= rmin + 2e-3 * (rmax - rmin) or rl >= rmax - 2e-3 * (rmax - rmin):
        return {"ok": False, "reason": "binodal_at_boundary", "rv": rv, "rl": rl}

    xc = np.linspace(rv, rl, M_bvp)
    h = xc[1] - xc[0]
    ab = np.zeros((3, M_bvp))
    rhs = np.zeros(M_bvp)
    ab[1, 0] = 1.0
    ab[1, -1] = 1.0
    for i in range(1, M_bvp - 1):
        x = xc[i]
        e = min(eps_fd, 0.25 * h)
        K, Kp, lb, nb, _ = coefs(x)
        lbp = ((lam_fn(x + e) - 0.5 * zeta_fn(x + e)) - (lam_fn(x - e) - 0.5 * zeta_fn(x - e))) / (2.0 * e)
        c2, c1, c0 = K, -(2.0 * lb - Kp), 2.0 * (nb - lbp)
        ab[2, i - 1] = c2 / h**2 - c1 / (2.0 * h)
        ab[1, i] = -2.0 * c2 / h**2 + c0
        ab[0, i + 1] = c2 / h**2 + c1 / (2.0 * h)
        rhs[i] = 2.0 * mu0p_fn(x)
    w = solve_banded((1, 1), ab, rhs)
    w_rel_min = float(np.min(w) / max(np.max(np.abs(w)), 1e-12))
    if w_rel_min < -w_tol or np.max(w) <= 0:
        return {"ok": False, "reason": "nonpositive_w", "rv": rv, "rl": rl, "w_rel_min": w_rel_min}
    w = np.maximum(w, 0.0)
    sqw = np.sqrt(w)

    c_p1, c_dp1 = CubicSpline(xs, b1[0]), CubicSpline(xs, b1[1])
    c_p2, c_dp2 = CubicSpline(xs, b2[0]), CubicSpline(xs, b2[1])

    def anchored(ra):
        a1, a2 = float(c_p2(ra)), -float(c_p1(ra))
        p = a1 * c_p1(xc) + a2 * c_p2(xc)
        dp = a1 * c_dp1(xc) + a2 * c_dp2(xc)
        if dp[0] < 0:
            p, dp = -p, -dp
        return p, dp

    psiV, psiVp = anchored(rv)
    psiL, psiLp = anchored(rl)
    Ks = np.array([K_fn(x) for x in xc])
    zs = np.array([zeta_fn(x) for x in xc])
    drho = rl - rv
    sigV = (drho / (psiV[-1] - psiV[0])) * float(np.trapezoid((Ks * psiVp - zs * psiV) * sqw, xc))
    sigL = (drho / (psiL[-1] - psiL[0])) * float(np.trapezoid((Ks * psiLp - zs * psiL) * sqw, xc))
    mup_L = float(mu0p_fn(rl))
    mup_V = float(mu0p_fn(rv))
    bub_shift_coef = -2.0 * sigV / (mup_L * drho)
    xi = drho / (2.0 * float(np.max(sqw)))
    wp = np.gradient(w, xc)
    s2 = sigma_s * sigma_s
    dreff = 0.25 * s2 * wp - b0 * s2 * w
    min_reff = float(np.min(xc + dreff))
    max_dreff_over_sw = float(np.max(np.abs(dreff)) / sw)
    v_rv = float(v_derivs(rv, v0, v1, rw, sw)[0])
    v_mid = float(v_derivs(0.5 * (rv + rl), v0, v1, rw, sw)[0])
    return {
        "ok": True, "rv": rv, "rl": rl, "drho": drho,
        "sigV": sigV, "sigL": sigL, "sigCW": 0.5 * (sigV + sigL),
        "xi": xi, "mup_V": mup_V, "mup_L": mup_L,
        "bub_shift_coef": bub_shift_coef, "w_rel_min": w_rel_min, "rnorm": rnorm,
        "min_rho_eff": min_reff, "max_dreff_over_sw": max_dreff_over_sw,
        "sigma_s_over_xi": sigma_s / xi,
        "lp_mid_over_xi": 0.5 * v_mid * tau / xi,
        "lp_rv_over_xi": 0.5 * v_rv * tau / xi,
    }


def solve_spherical_Jr0(T, b0, R_curv=None, W=40.0, N=321, rho_init=None,
                        v0=8.0, v1=1.0, rw=1.5, sw=0.5, tau=1.0, sigma_s=1.5):
    """Direct real-space solution of stationary J_r = 0 for a planar (R_curv=None) or
    3D spherical vapor bubble of radius R_curv, without assuming monotonicity."""
    dx = 2.0 * W / (N - 1)
    x = np.linspace(-W, W, N)
    r_arr = (R_curv + x) if R_curv is not None else None
    mu0p, K_f, lam_f, zeta_f, nu_f = make_var_qs_3d_ms(v0, v1, rw, sw, tau, T, sigma_s, b0)
    rg = np.linspace(0.1, 5.0, 3000)
    mu0_g = cumulative_trapezoid([mu0p(z) for z in rg], rg, initial=0.0)
    cs_mu0 = CubicSpline(rg, mu0_g)

    if rho_init is None:
        rv0, rl0 = (1.1, 2.3) if T <= 2.5 else (1.25, 2.0)
        rho0 = rv0 + (rl0 - rv0) * 0.5 * (1.0 + np.tanh(x / 3.0))
    else:
        rho0 = rho_init.copy()
    rho_pin = 0.5 * (rho0[0] + rho0[-1])

    def res(rho):
        rp = np.empty(N + 2)
        rp[1:-1] = rho
        rp[0] = rho[1]
        rp[-1] = rho[-2]
        rx = (rp[2:] - rp[:-2]) / (2.0 * dx)
        rxx = (rp[2:] - 2.0 * rp[1:-1] + rp[:-2]) / (dx * dx)
        lap = rxx + (2.0 / r_arr * rx if r_arr is not None else 0.0)
        mu = cs_mu0(rho) - K_f(rho) * lap + lam_f(rho) * (rx * rx)
        rho_f = 0.5 * (rho[1:] + rho[:-1])
        lap_f = 0.5 * (lap[1:] + lap[:-1])
        rx_f = (rho[1:] - rho[:-1]) / dx
        dmu_f = (mu[1:] - mu[:-1]) / dx
        J_f = -dmu_f + zeta_f(rho_f) * lap_f * rx_f + nu_f(rho_f) * (rx_f**3)
        out = np.empty(N)
        out[:-1] = J_f
        out[-1] = rho[N // 2] - rho_pin
        return out

    sol = root(res, rho0, method="hybr", tol=1e-12)
    rho = sol.x
    rp = np.empty(N + 2)
    rp[1:-1] = rho
    rp[0] = rho[1]
    rp[-1] = rho[-2]
    rx = (rp[2:] - rp[:-2]) / (2.0 * dx)
    rxx = (rp[2:] - 2.0 * rp[1:-1] + rp[:-2]) / (dx * dx)
    s2 = sigma_s * sigma_s
    reff = rho + 0.5 * s2 * rxx - b0 * s2 * rx * rx
    return {
        "ok": bool(sol.success),
        "max_res": float(np.max(np.abs(sol.fun))),
        "rho_in": float(rho[0]),
        "rho_out": float(rho[-1]),
        "monotonic": bool(np.all(np.diff(rho) >= -1e-10)),
        "min_rho_eff": float(np.min(reff)),
        "max_dreff_over_sw": float(np.max(np.abs(reff - rho)) / sw),
        "rho": rho,
    }


def verify_sympy_all():
    """Verify (1) exact adjoint sign, (2) DD positivity theorem, (3) 3D finite-tau MS coefficients."""
    import sympy as sp
    x, y, z, tau, T, s2, b0, C = sp.symbols("x y z tau T s2 b0 C", positive=True)

    # 1. Exact adjoint sign check for general J = -d_x(mu0 - K*rxx + lam*rx^2) + zeta*rxx*rx + nu*rx^3
    rho = sp.Function("rho")(x)
    rx, rxx, rxxx = sp.diff(rho, x), sp.diff(rho, x, 2), sp.diff(rho, x, 3)
    mu0, K, lam, zeta, nu, psi = [sp.Function(n)(rho) for n in ["mu0", "K", "lam", "zeta", "nu", "psi"]]
    J = -sp.diff(mu0 - K * rxx + lam * rx**2, x) + zeta * rxx * rx + nu * rx**3
    psip = sp.diff(psi, rho)
    psipp = sp.diff(psi, rho, 2)
    A = sp.Rational(1, 2) * (-psip * K + psi * zeta)
    tot = -sp.diff(mu0, rho) * psi * rx + sp.diff(psi * K * rxx - psi * lam * rx**2 + A * rx**2, x)
    rem = sp.simplify(sp.expand(psi * J - tot))
    adj_op = K * psipp + (sp.diff(K, rho) + 2 * lam - zeta) * psip + (2 * nu - sp.diff(zeta, rho)) * psi
    assert sp.simplify(rem - sp.Rational(1, 2) * adj_op * rx**3) == 0
    print("1. SymPy exact adjoint identity (+2*nu_bar*psi): residual = 0")

    # 2. Exact DD positivity theorem (sigma_V > 0 and sigma_L > 0 for all b0 in DD-O(grad^4))
    r_sym = sp.Symbol("r", positive=True)
    Kf = sp.Function("K")(r_sym)
    uf = sp.Function("u")(r_sym)
    zf = Kf / r_sym
    lf = 2 * b0 * Kf
    nf = -2 * b0 * zf
    def L_adj(p):
        return sp.simplify(Kf * sp.diff(p, r_sym, 2) + (sp.diff(Kf, r_sym) + 2 * lf - zf) * sp.diff(p, r_sym)
                           + (2 * nf - sp.diff(zf, r_sym)) * p)
    assert L_adj(r_sym) == 0
    up_sub = C * sp.exp(-4 * b0 * r_sym) / (r_sym * Kf)
    assert sp.simplify(L_adj(r_sym * uf).subs({sp.diff(uf, r_sym, 2): sp.diff(up_sub, r_sym),
                                               sp.diff(uf, r_sym): up_sub})) == 0
    ost_int = sp.simplify((Kf * sp.diff(r_sym * uf, r_sym) - zf * (r_sym * uf)).subs(sp.diff(uf, r_sym), up_sub))
    assert sp.simplify(ost_int - C * sp.exp(-4 * b0 * r_sym)) == 0
    print("2. SymPy DD-O(grad^4) positivity proof (K*psi' - zeta*psi = C*exp(-4*b0*rho) > 0): verified")

    # 3. Exact 3D vector calculus verification of finite-tau 1-body MS coefficients
    coords = (x, y, z)
    R = sp.Function("R")(x, y, z)
    v = sp.Function("v")
    vv = v(R)
    vp = sp.diff(vv, R)
    vpp = sp.diff(vv, R, 2)
    dR_vec = [sp.diff(R, c) for c in coords]
    lapR = sum(sp.diff(R, c, 2) for c in coords)
    g2R = sum(d**2 for d in dR_vec)
    v2 = s2 * vp * (sp.Rational(1, 2) * lapR - b0 * g2R)
    m1 = [-(tau / 6) * sp.diff(vv * R, c) for c in coords]
    J1 = [vv * m1[i] - T * dR_vec[i] for i in range(3)]
    dt0_R = -sum(sp.diff(J1[i], coords[i]) for i in range(3))
    dt0_m1x = -(tau / 6) * sp.diff((vv + R * vp) * dt0_R, x)
    div_vm1 = sum(sp.diff(vv * m1[k], coords[k]) for k in range(3))
    Q2 = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            term = sp.Rational(1, 5) * (sp.diff(vv * m1[j], coords[i]) + sp.diff(vv * m1[i], coords[j]))
            if i == j:
                term -= sp.Rational(2, 15) * div_vm1
            Q2[i][j] = -(tau / 6) * term
    div_vQ2_x = sum(sp.diff(vv * Q2[0][j], coords[j]) for j in range(3))
    lap_m1_x = sum(sp.diff(m1[0], c, 2) for c in coords)
    m3_x = -(tau / 6) * sp.diff(v2 * R, x) - (tau / 2) * div_vQ2_x + (tau / 2) * (T * lap_m1_x - dt0_m1x)
    J3_x = sp.expand(vv * m3_x + v2 * m1[0])

    K3 = -tau * vv * (90 * s2 * R * vp - 15 * tau**2 * R**2 * vv * vp**2 - 26 * tau**2 * R * vv**2 * vp - 11 * tau**2 * vv**3) / 1080
    lam3 = -tau * vv * (-90 * T * tau * R * vpp - 180 * T * tau * vp + 180 * b0 * s2 * R * vp
                        + 15 * tau**2 * R**2 * vv * vp * vpp + 15 * tau**2 * R**2 * vp**3
                        + 11 * tau**2 * R * vv**2 * vpp + 53 * tau**2 * R * vv * vp**2 + 30 * tau**2 * vv**2 * vp) / 1080
    zeta3 = -tau * vv * vp * (18 * s2 + 3 * tau**2 * R**2 * vp**2 + 4 * tau**2 * R * vv * vp + tau**2 * vv**2) / 216
    nu3 = tau * (90 * T * tau * R * vp * vpp + 180 * T * tau * vp**2 + 180 * b0 * s2 * vv * vp
                 - 15 * tau**2 * R**2 * vv * vp**2 * vpp - 15 * tau**2 * R**2 * vp**4
                 - 5 * tau**2 * R * vv**2 * vp * vpp - 50 * tau**2 * R * vv * vp**3
                 + 3 * tau**2 * vv**3 * vpp - 21 * tau**2 * vv**2 * vp**2) / 1080
    J3_ans = sp.expand(sp.diff(K3 * lapR, x) - sp.diff(lam3 * g2R, x) + zeta3 * lapR * dR_vec[0] + nu3 * g2R * dR_vec[0])
    assert sp.simplify(J3_x - J3_ans) == 0
    print("3. SymPy exact 3D finite-tau 1-body MS O(grad^4) J_x residual = 0")


def main():
    verify_sympy_all()

    print("\n=== 1. CORRECTED 3D DD-O(grad^4) SCAN AT T=0.5 (PROVES sigma_V > 0 FOR ALL b0) ===")
    dd_scan = []
    for b0 in [0.0, 0.2, 0.4, 0.49, 0.50, 0.55, 0.80, 1.0, 1.5]:
        f = make_var_qs_dd(8.0, 1.0, 1.5, 0.5, tau=1.0, T=0.5, sigma_s=1.5, b0=b0)
        r = solve_Ograd4_exact(*f, 0.05, 5.5, n_grid=1200, M_bvp=1201, sigma_s=1.5, b0=b0)
        r["b0"] = b0
        r["cg_var"] = b0 * 2.25
        dd_scan.append(r)
        print(f"  DD T=0.5 b0={b0:4.2f}: rv={r['rv']:.5f} rl={r['rl']:.5f} sigV={r['sigV']:+.5f} sigL={r['sigL']:+.5f} sigCW={r['sigCW']:+.5f} wmin={r['w_rel_min']:.1e} min_reff={r['min_rho_eff']:+.3f}")

    print("\n=== 2. EXACT FINITE-TAU 3D MS SCANS (T=0.5 deep, T=2.0 moderate, T=3.0 shallow) ===")
    ms_scans = {}
    configs = [
        ("T0.5", 0.5, [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0], 0.4, 4.5),
        ("T2.0", 2.0, [0.0, 2.0, 2.5, 2.75, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0], 0.7, 2.8),
        ("T3.0", 3.0, [0.0, 2.0, 4.0, 4.5, 5.0, 5.5, 6.0, 8.0, 9.0, 10.0], 0.9, 2.4),
    ]
    for label, Tval, bvals, rmin, rmax in configs:
        rows = []
        prev_guess = None
        print(f"\n--- Finite-tau 3D MS: T={Tval} (v0=8, v1=1, rw=1.5, sw=0.5, tau=1, sigma_s=1.5) ---")
        for b0 in bvals:
            f = make_var_qs_3d_ms(8.0, 1.0, 1.5, 0.5, tau=1.0, T=Tval, sigma_s=1.5, b0=b0)
            r = solve_Ograd4_exact(*f, rmin, rmax, n_grid=1200, M_bvp=1201, init_guess=prev_guess, sigma_s=1.5, b0=b0)
            r["T"] = Tval
            r["b0"] = b0
            r["cg_var"] = b0 * 2.25
            rows.append(r)
            if r["ok"]:
                prev_guess = [r["rv"], r["rl"]]
                print(f"  b0={b0:4.1f}: rv={r['rv']:.5f} rl={r['rl']:.5f} sigV={r['sigV']:+.5f} sigCW={r['sigCW']:+.5f} R*dout={r['bub_shift_coef']:+.5f} xi={r['xi']:.2f} wmin={r['w_rel_min']:.1e} min_reff={r['min_rho_eff']:+.4f} max|dr|/sw={r['max_dreff_over_sw']:.3f}")
            else:
                print(f"  b0={b0:4.1f}: FAIL {r}")
        ms_scans[label] = rows

    print("\n=== 3. GRID CONVERGENCE FOR POSITIVE-rho_eff NEGATIVE-sigma_V CASES ===")
    conv = []
    for Tval, b0, rmin, rmax in [(2.0, 0.0, 0.7, 2.8), (2.0, 6.0, 0.7, 2.8), (3.0, 0.0, 0.9, 2.4), (3.0, 10.0, 0.9, 2.4)]:
        for ng, mb in [(400, 401), (800, 801), (1600, 1601)]:
            f = make_var_qs_3d_ms(8.0, 1.0, 1.5, 0.5, tau=1.0, T=Tval, sigma_s=1.5, b0=b0)
            r = solve_Ograd4_exact(*f, rmin, rmax, n_grid=ng, M_bvp=mb, sigma_s=1.5, b0=b0)
            row = {"T": Tval, "b0": b0, "n_grid": ng, "M_bvp": mb,
                   **{k: r[k] for k in ["ok", "rv", "rl", "sigV", "sigL", "sigCW", "min_rho_eff", "max_dreff_over_sw", "w_rel_min"] if k in r}}
            conv.append(row)
            if r["ok"]:
                print(f"  T={Tval:.1f} b0={b0:4.1f} n={ng:4d}: rv={r['rv']:.6f} rl={r['rl']:.6f} sigV={r['sigV']:+.6f} sigCW={r['sigCW']:+.6f} min_reff={r['min_rho_eff']:+.5f}")
            else:
                print(f"  T={Tval:.1f} b0={b0:4.1f} n={ng:4d}: FAIL {r}")

    print("\n=== 4. DIRECT REAL-SPACE 3D SPHERICAL BUBBLE J_r=0 VERIFICATION ===")
    sph_checks = []
    for Tval, b0, rmin, rmax in [(2.0, 0.0, 0.7, 2.8), (2.0, 6.0, 0.7, 2.8), (3.0, 0.0, 0.9, 2.4), (3.0, 10.0, 0.9, 2.4)]:
        p0 = solve_spherical_Jr0(Tval, b0, R_curv=None, W=40.0, N=321)
        f = make_var_qs_3d_ms(8.0, 1.0, 1.5, 0.5, tau=1.0, T=Tval, sigma_s=1.5, b0=b0)
        th = solve_Ograd4_exact(*f, rmin, rmax, n_grid=1200, M_bvp=1201, sigma_s=1.5, b0=b0)
        entry = {
            "T": Tval, "b0": b0,
            "planar_rv": p0["rho_in"], "planar_rl": p0["rho_out"],
            "planar_res": p0["max_res"], "monotonic": p0["monotonic"],
            "min_rho_eff": p0["min_rho_eff"], "max_dreff_over_sw": p0["max_dreff_over_sw"],
            "theory_R_delta_out": th["bub_shift_coef"], "theory_sigV": th["sigV"],
            "bubbles": [],
        }
        print(f"  T={Tval:.1f} b0={b0:4.1f}: planar ({p0['rho_in']:.6f},{p0['rho_out']:.6f}) mono={p0['monotonic']} min_reff={p0['min_rho_eff']:.5f} pred R*dout={th['bub_shift_coef']:+.5f}")
        for R in [100.0, 200.0, 400.0]:
            pR = solve_spherical_Jr0(Tval, b0, R_curv=R, W=40.0, N=321, rho_init=p0["rho"])
            dout = pR["rho_out"] - p0["rho_out"]
            din = pR["rho_in"] - p0["rho_in"]
            entry["bubbles"].append({
                "R": R, "ok": pR["ok"], "max_res": pR["max_res"],
                "delta_in": din, "delta_out": dout, "R_delta_out": R * dout,
            })
            print(f"    R={R:5.1f}: res={pR['max_res']:.1e} delta_out={dout:+.6e} R*delta_out={R*dout:+.5f}")
        sph_checks.append(entry)

    out = {
        "dd_scan_T05_corrected": dd_scan,
        "finite_tau_ms_scans": ms_scans,
        "convergence": conv,
        "spherical_Jr0_verification": sph_checks,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ostwald_b0_scan.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
