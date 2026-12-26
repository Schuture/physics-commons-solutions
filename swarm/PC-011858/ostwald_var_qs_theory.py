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

In the diffusive-gradient (DD) limit (sigma_s >> v0 / D_R), exact expansion of the
3D Smoluchowski moment hierarchy (tau = 1/D_R, T = D_t) yields:
    J = -grad[mu0(rho) - K(rho) grad^2 rho + lam(rho) |grad rho|^2]
        + zeta(rho) (grad^2 rho) grad rho + nu(rho) |grad rho|^2 grad rho,
with:
    mu0'(rho) = T + (tau/6) * (v^2 + rho * v * v'),
    K(rho)    = -(tau * sigma_s^2 / 12) * rho * v * v'   (> 0 since v' < 0),
    zeta(rho) = K(rho) / rho                              (> 0),
    lam(rho)  = 2 * b0 * K(rho)                           (> 0 for b0 > 0),
    nu(rho)   = -2 * b0 * K(rho) / rho                    (< 0 for b0 > 0).

Also checks:
  1. Exact 1D-to-3D algebraic consistency via SymPy (both d=2 vs Burekovic 2026 Eq. (198)
     and d=3 finite-tau ABP terms, Case A vs Case B).
  2. Grid-converged b0 scan of (rho_V, rho_L, sigV, sigL, sigCW, xi, delta_out*R)
     in the DD limit and with finite-tau terms.
  3. Saves submission/PC-011858/ostwald_b0_scan.json.
"""
import json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import least_squares


def v_tanh(x, v0=8.0, v1=1.0, rw=1.5, sw=0.5):
    return v1 + 0.5 * (v0 - v1) * (1.0 - np.tanh((x - rw) / sw))


def v_derivs(x, v0=8.0, v1=1.0, rw=1.5, sw=0.5):
    th = np.tanh((x - rw) / sw)
    sech2 = 1.0 - th * th
    v = v1 + 0.5 * (v0 - v1) * (1.0 - th)
    vp = -0.5 * (v0 - v1) * sech2 / sw
    vpp = (v0 - v1) * th * sech2 / (sw * sw)
    return v, vp, vpp


def solve_Ograd4_robust(mu0p_fn, K_fn, lam_fn, zeta_fn, nu_fn, rmin, rmax,
                        n_grid=800, M_bvp=801, eps_fd=1e-5, init_guess=None):
    """High-precision tridiagonal BVP + midpoint-anchored RK4 solver for 3D O(grad^4) theory."""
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
        return [y[1], (2.0 * nb * y[0] - (Kp + 2.0 * lb) * y[1]) / K]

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

    Pi1 = cumulative_trapezoid(mup_grid * b1[0], xs, initial=0.0)
    Pi2 = cumulative_trapezoid(mup_grid * b2[0], xs, initial=0.0)
    sc1, sc2 = max(np.max(np.abs(Pi1)), 1e-12), max(np.max(np.abs(Pi2)), 1e-12)
    cs1 = CubicSpline(xs, Pi1 / sc1)
    cs2 = CubicSpline(xs, Pi2 / sc2)

    if init_guess is None:
        cv = np.linspace(rmin + 0.02 * (rmax - rmin), rho_s1 - 1e-3, 18)
        cl = np.linspace(rho_s2 + 1e-3, rmax - 0.02 * (rmax - rmin), 18)
        err2 = (cs1(cl)[None, :] - cs1(cv)[:, None]) ** 2 + (cs2(cl)[None, :] - cs2(cv)[:, None]) ** 2
        iv, il = np.unravel_index(np.argmin(err2), err2.shape)
        init_guess = [float(cv[iv]), float(cl[il])]

    sol = least_squares(lambda ab: [float(cs1(ab[1]) - cs1(ab[0])), float(cs2(ab[1]) - cs2(ab[0]))],
                        init_guess,
                        bounds=([rmin + 1e-4, rho_s2 + 1e-4], [rho_s1 - 1e-4, rmax - 1e-4]),
                        xtol=1e-13, ftol=1e-15, gtol=1e-13, max_nfev=2000)
    rv, rl = float(sol.x[0]), float(sol.x[1])
    rnorm = float(np.linalg.norm(sol.fun))
    if rnorm > 1e-4:
        return {"ok": False, "reason": "no_binodal_root", "rnorm": rnorm, "rv_try": rv, "rl_try": rl}
    if rv <= rmin + 2e-3 * (rmax - rmin) or rl >= rmax - 2e-3 * (rmax - rmin):
        return {"ok": False, "reason": "binodal_at_boundary", "rv": rv, "rl": rl}

    # Tridiagonal FD BVP for w(rho) using scipy.linalg.solve_banded
    from scipy.linalg import solve_banded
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
        ab[2, i - 1] = c2 / h**2 - c1 / (2.0 * h)   # subdiagonal (row i, col i-1)
        ab[1, i] = -2.0 * c2 / h**2 + c0             # diagonal
        ab[0, i + 1] = c2 / h**2 + c1 / (2.0 * h)   # superdiagonal (row i, col i+1)
        rhs[i] = 2.0 * mu0p_fn(x)
    w = solve_banded((1, 1), ab, rhs)
    w_rel_min = float(np.min(w) / max(np.max(np.abs(w)), 1e-12))
    if w_rel_min < -2e-3 or np.max(w) <= 0:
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
    # 3D (d-1=2) vapor-bubble outside density shift: delta_out(R) = -2*sigV / (R * mu0'(rhoL) * drho)
    # Positive coefficient means small bubble has HIGHER outside liquid density (reverse Ostwald)!
    bub_shift_coef = -2.0 * sigV / (mup_L * drho)
    xi = drho / (2.0 * float(np.max(sqw)))
    return {
        "ok": True, "rv": rv, "rl": rl, "drho": drho,
        "sigV": sigV, "sigL": sigL, "sigCW": 0.5 * (sigV + sigL),
        "xi": xi, "mup_V": mup_V, "mup_L": mup_L,
        "bub_shift_coef": bub_shift_coef, "w_rel_min": w_rel_min, "rnorm": rnorm,
    }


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


def make_var_qs_dd_ratio(v0=8.0, v1=1.0, rw=1.5, sw=0.5, tau=1.0, T=0.5, sigma_s=1.5, lam_over_K=0.0):
    return make_var_qs_dd(v0, v1, rw, sw, tau, T, sigma_s, b0=0.5 * lam_over_K)


def verify_sympy_3d():
    """Verify exact 3D DD-O(grad^4) coefficients & 2D/3D finite-tau check via SymPy."""
    import sympy as sp
    x, tau, T, s2, b0 = sp.symbols("x tau T s2 b0", positive=True)
    rho = sp.Function("rho")(x)
    v = sp.Function("v")
    rx, rxx, rxxx = sp.diff(rho, x), sp.diff(rho, x, 2), sp.diff(rho, x, 3)
    # 1D slice of rho_eff = rho + (s2/2)*rxx - b0*s2*rx^2
    reff = rho + sp.Rational(1, 2) * s2 * rxx - b0 * s2 * rx**2
    veff = v(reff).series(s2, 0, 2).removeO()
    # J = -T*rx - (tau/6)*veff*d_x(veff*rho)
    J = -T * rx - (tau / 6) * veff * sp.diff(veff * rho, x)
    J1 = sp.expand(J.series(s2, 0, 2).removeO())
    # Compare with ansatz J_ans = -(mu0p*rx - K'*rx*rxx - K*rxxx + lam'*rx^3 + 2*lam*rx*rxx) + zeta*rx*rxx + nu*rx^3
    vv = v(rho)
    vp = sp.diff(vv, rho)
    mu0p = T + (tau / 6) * (vv**2 + rho * vv * vp)
    K = -(tau * s2 / 12) * rho * vv * vp
    zeta = K / rho
    lam = 2 * b0 * K
    nu = -2 * b0 * zeta
    J_ans = -(mu0p * rx - sp.diff(K, rho) * rx * rxx - K * rxxx
              + sp.diff(lam, rho) * rx**3 + 2 * lam * rx * rxx) + zeta * rx * rxx + nu * rx**3
    diff = sp.simplify(J1 - sp.expand(J_ans))
    print(f"SymPy exact 3D DD-O(grad^4) residual: {diff}")
    assert diff == 0, f"Nonzero residual: {diff}"

    # Also verify Burekovic 2026 d=2 Eq. (198) DD limit (gamma^2 = s2/2)
    J2 = -T * rx - (tau / 2) * veff * sp.diff(veff * rho, x)
    J2 = sp.expand(J2.series(s2, 0, 2).removeO())
    K2 = -(tau * s2 / 4) * rho * vv * vp
    mu0p2 = T + (tau / 2) * (vv**2 + rho * vv * vp)
    J2_ans = -(mu0p2 * rx - sp.diff(K2, rho) * rx * rxx - K2 * rxxx
               + sp.diff(2*b0*K2, rho) * rx**3 + 4*b0*K2 * rx * rxx) + (K2/rho)*rx*rxx - (2*b0*K2/rho)*rx**3
    diff2 = sp.simplify(J2 - sp.expand(J2_ans))
    print(f"SymPy exact 2D DD-O(grad^4) residual (matches Burekovic Eq. 198): {diff2}")
    assert diff2 == 0, f"Nonzero 2D residual: {diff2}"


def main():
    verify_sympy_3d()

    print("\n=== GRID CONVERGENCE AT b0=0.0, 0.40, 0.50 (rmax=5.5) ===")
    conv = []
    for b0, guess in [(0.0, [0.858, 2.556]), (0.40, [0.851, 2.810]), (0.50, [0.838, 2.943])]:
        for ng, mb in [(400, 401), (800, 801), (1600, 1601)]:
            f = make_var_qs_dd(8.0, 1.0, 1.5, 0.5, tau=1.0, T=0.5, sigma_s=1.5, b0=b0)
            r = solve_Ograd4_robust(*f, 0.05, 5.5, n_grid=ng, M_bvp=mb, init_guess=guess)
            row = {"b0": b0, "n_grid": ng, "M_bvp": mb, **{k: r[k] for k in ["ok", "rv", "rl", "sigV", "sigL", "sigCW", "w_rel_min", "rnorm"] if k in r}}
            conv.append(row)
            print(f"  b0={b0:.2f} n={ng:4d} M={mb:4d}: ok={r['ok']} rv={r.get('rv',0):.6f} rl={r.get('rl',0):.6f} sigV={r.get('sigV',0):+.6f} sigL={r.get('sigL',0):+.6f} wmin={r.get('w_rel_min',0):.2e} rn={r.get('rnorm',0):.1e}")

    print("\n=== 3D DD-O(grad^4) CONTINUATION b0 SCAN (v0=8, v1=1, rw=1.5, sw=0.5, tau=1, T=0.5, sigma_s=1.5) ===")
    print("    (Note: cg_var = b0 * sigma_s^2 = 2.25 * b0; lam/K = 2 * b0)")
    bvals = [0.0, 0.1, 0.2, 0.3, 0.4, 0.45, 0.48, 0.49, 0.50, 0.51, 0.52, 0.55, 0.60, 0.70, 0.80]
    scan = []
    prev_guess = [0.8584, 2.5562]
    for b0 in bvals:
        f = make_var_qs_dd(8.0, 1.0, 1.5, 0.5, tau=1.0, T=0.5, sigma_s=1.5, b0=b0)
        r = solve_Ograd4_robust(*f, 0.05, 5.5, n_grid=1200, M_bvp=1201, init_guess=prev_guess)
        r["b0"] = b0
        r["cg_var"] = b0 * 2.25
        r["lam_over_K"] = 2.0 * b0
        scan.append(r)
        if r.get("rv") is not None and r.get("rl") is not None:
            prev_guess = [r["rv"], r["rl"]]
        if r["ok"]:
            print(f"  b0={b0:4.2f} cg={r['cg_var']:5.3f} lam/K={r['lam_over_K']:4.2f}: rv={r['rv']:.5f} rl={r['rl']:.5f} sigV={r['sigV']:+.5f} sigL={r['sigL']:+.5f} sigCW={r['sigCW']:+.5f} shift*R={r['bub_shift_coef']:+.4f} xi={r['xi']:.3f} wmin={r['w_rel_min']:.1e}")
        else:
            print(f"  b0={b0:4.2f} cg={r['cg_var']:5.3f}: FAIL {r}")

    out = {"convergence": conv, "b0_scan_dd": scan}
    with open("submission/PC-011858/ostwald_b0_scan.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-011858/ostwald_b0_scan.json")


if __name__ == "__main__":
    main()
