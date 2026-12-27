#!/usr/bin/env python3
"""
Exact 3D O(grad^4) Active Cahn-Hilliard Ostwald-tension solver
(following Bureković, De Luca, Cates & Nardini, PRL 2026, arXiv:2601.16539v2)
applied to:
  (1) Benchmark: Model B (exact sigma = 2*sqrt(2)/3) and AMB+ (Tjhung et al. 2018)
  (2) 3D purely repulsive ABPs (Langford & Omar 2025, JCP 163, 064901),
      including sweeps of run length, softness, thermal noise, and interaction-gradient terms
  (3) 3D tQSAP-ABPs (density-dependent speed v(rho_K), chi = 0)
  (4) 3D ABPs with density-gradient aligning torque chi*(I - q q)*grad(rho_K)
      (both with QS slowdown v(rho) and with repulsive pressure p_C(rho))
  (5) 3D ABPs with density-dependent rotational diffusion D_R(rho)
  (6) 3D ABPs with short-range attraction (vdW p_C(rho) = p_HS - a*rho^2 + K_int)

All runs single-threaded.
"""
import json
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid, solve_bvp
from scipy.optimize import least_squares


def solve_Ograd4(mu0p_fn, K_fn, lam_fn, zeta_fn, nu_fn, rmin, rmax, n_grid=400, init_guess=None, eps_fd=1e-5):
    """Solve flat-interface binodals (rho_V, rho_L) and Ostwald tensions (sigma_V, sigma_L)."""
    rgrid = np.linspace(rmin, rmax, n_grid)
    K_vals = np.array([K_fn(x) for x in rgrid])
    if np.any(~np.isfinite(K_vals)) or np.min(K_vals) <= 1e-12:
        return {"ok": False, "reason": "nonpositive_K_on_domain", "K_min": float(np.nanmin(K_vals))}

    def coefs(x):
        e = min(eps_fd, 0.25 * (x - rmin) if x > rmin else eps_fd, 0.25 * (rmax - x) if x < rmax else eps_fd)
        e = max(e, 1e-7)
        K = K_fn(x)
        Kp = (K_fn(x + e) - K_fn(x - e)) / (2.0 * e)
        lam = lam_fn(x)
        z = zeta_fn(x)
        zp = (zeta_fn(x + e) - zeta_fn(x - e)) / (2.0 * e)
        lb = lam - 0.5 * z
        nb = nu_fn(x) - 0.5 * zp
        return K, Kp, lb, nb, z

    def rhs_psi(x, y):
        if x < rmin or x > rmax:
            return [0.0, 0.0]
        K, Kp, lb, nb, _ = coefs(x)
        # Exact formal adjoint of w-ODE: K*psi'' + (K' + 2*lb)*psi' + 2*nb*psi = 0
        val = (-2.0 * nb * y[0] - (Kp + 2.0 * lb) * y[1]) / K
        return [y[1], val]

    # Rescale psi ODE by integrating log-derivative or normalizing periodically so no overflow!
    def integrate_psi_safe(rho_a, rho_b, npts=400):
        xs = np.linspace(rho_a, rho_b, npts)
        # Use RK45 on chunks with rescaling of (psi, psi') by max|y| only for binodal?
        # Wait: linear ODE is invariant to constant scaling of psi! So compute two independent
        # solutions using normalized shooting? Wait: Pi'(rho) = mu0'(rho)*psi(rho) scales linearly!
        # Scaling by a constant does NOT change the zeros of Pi(rho_L) - Pi(rho_V)!
        s = solve_ivp(rhs_psi, (rho_a, rho_b), [0.0, 1.0 if rho_b > rho_a else -1.0],
                      t_eval=xs, method="Radau", rtol=1e-8, atol=1e-10)
        if not s.success or np.any(~np.isfinite(s.y)):
            return None
        return xs, s.y[0], s.y[1]

    # Find spinodal region first
    mup_grid = np.array([mu0p_fn(x) for x in rgrid])
    neg_idx = np.where(mup_grid < 0.0)[0]
    if len(neg_idx) < 2:
        return {"ok": False, "reason": "no_spinodal"}
    rho_s1 = rgrid[neg_idx[0]]
    rho_s2 = rgrid[neg_idx[-1]]
    if rho_s1 <= rmin + 1e-3 or rho_s2 >= rmax - 1e-3:
        return {"ok": False, "reason": "spinodal_at_boundary"}

    # Use phase-space integration: solve psi^(1) from rmin->rmax and psi^(2) from rmax->rmin
    # Use small-step RK4 with fixed grid to avoid Radau stalling on weird functions
    def rk4_psi(xs, y0, y1):
        n = len(xs)
        p = np.zeros(n)
        dp = np.zeros(n)
        p[0], dp[0] = y0, y1
        for i in range(n - 1):
            x = xs[i]
            h = xs[i + 1] - x
            k1 = rhs_psi(x, [p[i], dp[i]])
            k2 = rhs_psi(x + 0.5 * h, [p[i] + 0.5 * h * k1[0], dp[i] + 0.5 * h * k1[1]])
            k3 = rhs_psi(x + 0.5 * h, [p[i] + 0.5 * h * k2[0], dp[i] + 0.5 * h * k2[1]])
            k4 = rhs_psi(x + h, [p[i] + h * k3[0], dp[i] + h * k3[1]])
            p[i + 1] = p[i] + h / 6.0 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            dp[i + 1] = dp[i] + h / 6.0 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            if not (np.isfinite(p[i + 1]) and np.isfinite(dp[i + 1])) or abs(p[i + 1]) > 1e80:
                return None
        return p, dp

    xs_up = np.linspace(rmin, rmax, n_grid)
    # Better: use TWO linearly independent solutions anchored at midpoint (never blow up as much!)
    rmid = 0.5 * (rho_s1 + rho_s2)
    i_mid = int(np.argmin(np.abs(xs_up - rmid)))
    rmid = xs_up[i_mid]
    xs_hi = xs_up[i_mid:]
    xs_lo = xs_up[:i_mid + 1][::-1]

    def build_basis(y0, y1):
        hi = rk4_psi(xs_hi, y0, y1)
        lo = rk4_psi(xs_lo, y0, y1)
        if hi is None or lo is None:
            return None
        p_full = np.concatenate([lo[0][::-1][:-1], hi[0]])
        dp_full = np.concatenate([lo[1][::-1][:-1], hi[1]])
        return p_full, dp_full

    b1 = build_basis(1.0, 0.0)
    b2 = build_basis(0.0, 1.0)
    if b1 is None or b2 is None:
        return {"ok": False, "reason": "psi_overflow"}

    Pi1 = cumulative_trapezoid(mup_grid * b1[0], xs_up, initial=0.0)
    Pi2 = cumulative_trapezoid(mup_grid * b2[0], xs_up, initial=0.0)
    sc1 = max(np.max(np.abs(Pi1)), 1e-12)
    sc2 = max(np.max(np.abs(Pi2)), 1e-12)

    if init_guess is None:
        # Coarse grid scan over (rv < rho_s1, rl > rho_s2) for best starting point!
        cand_v = np.linspace(rmin + 0.02 * (rmax - rmin), rho_s1 - 1e-3, 12)
        cand_l = np.linspace(rho_s2 + 1e-3, rmax - 0.02 * (rmax - rmin), 12)
        # Quick vectorized lookup via interpolation
        p1v = np.interp(cand_v, xs_up, Pi1) / sc1
        p1l = np.interp(cand_l, xs_up, Pi1) / sc1
        p2v = np.interp(cand_v, xs_up, Pi2) / sc2
        p2l = np.interp(cand_l, xs_up, Pi2) / sc2
        err2 = (p1l[None, :] - p1v[:, None]) ** 2 + (p2l[None, :] - p2v[:, None]) ** 2
        iv, il = np.unravel_index(np.argmin(err2), err2.shape)
        init_guess = [cand_v[iv], cand_l[il]]

    def res(ab):
        rv, rl = ab
        if rl <= rho_s2 or rv >= rho_s1 or rv <= rmin or rl >= rmax:
            return [10.0, 10.0]
        d1 = (np.interp(rl, xs_up, Pi1) - np.interp(rv, xs_up, Pi1)) / sc1
        d2 = (np.interp(rl, xs_up, Pi2) - np.interp(rv, xs_up, Pi2)) / sc2
        return [d1, d2]

    # Wait: linear interpolation creates tiny kinks -> use CubicSpline!
    from scipy.interpolate import CubicSpline
    cs1 = CubicSpline(xs_up, Pi1 / sc1)
    cs2 = CubicSpline(xs_up, Pi2 / sc2)
    def res_cs(ab):
        rv, rl = ab
        return [float(cs1(rl) - cs1(rv)), float(cs2(rl) - cs2(rv))]

    sol = least_squares(res_cs, init_guess,
                        bounds=([rmin + 1e-4, rho_s2 + 1e-4], [rho_s1 - 1e-4, rmax - 1e-4]),
                        xtol=1e-11, ftol=1e-13)
    rv, rl = float(sol.x[0]), float(sol.x[1])
    rnorm = float(np.linalg.norm(res_cs([rv, rl])))
    if rnorm > 1e-5:
        return {"ok": False, "reason": "no_binodal_root", "rnorm": rnorm, "rv_try": rv, "rl_try": rl}

    # Verify binodals are strictly inside domain (not pinned at boundary)
    if rv <= rmin + 2e-3 * (rmax - rmin) or rl >= rmax - 2e-3 * (rmax - rmin):
        return {"ok": False, "reason": "binodal_at_boundary", "rv": rv, "rl": rl}

    # Solve interface equation w(rho) on [rv, rl]:
    # K w'' - (2 lb - K') w' + 2(nb - lb') w = 2 mu0', w(rv)=w(rl)=0
    # Use finite differences (EXACT linear tridiagonal system — zero convergence failure!)
    M = 401
    xc = np.linspace(rv, rl, M)
    h = xc[1] - xc[0]
    A = np.zeros((M, M))
    rhs = np.zeros(M)
    A[0, 0] = 1.0
    A[-1, -1] = 1.0
    for i in range(1, M - 1):
        x = xc[i]
        e = min(eps_fd, 0.25 * h)
        K, Kp, lb, nb, z = coefs(x)
        lbp = ((lam_fn(x + e) - 0.5 * zeta_fn(x + e)) - (lam_fn(x - e) - 0.5 * zeta_fn(x - e))) / (2.0 * e)
        c2 = K
        c1 = -(2.0 * lb - Kp)
        c0 = 2.0 * (nb - lbp)
        A[i, i - 1] = c2 / h**2 - c1 / (2.0 * h)
        A[i, i] = -2.0 * c2 / h**2 + c0
        A[i, i + 1] = c2 / h**2 + c1 / (2.0 * h)
        rhs[i] = 2.0 * mu0p_fn(x)
    w = np.linalg.solve(A, rhs)
    if np.min(w) < -1e-4 * np.max(np.abs(w)) or np.max(w) <= 0:
        return {"ok": False, "reason": "nonpositive_w", "rv": rv, "rl": rl,
                "w_min": float(np.min(w)), "w_max": float(np.max(w))}
    w = np.maximum(w, 0.0)
    sqw = np.sqrt(w)

    # Construct phase-anchored psi_V(rv)=0 and psi_L(rl)=0 cleanly from linear combination of b1, b2!
    c_p1 = CubicSpline(xs_up, b1[0]); c_dp1 = CubicSpline(xs_up, b1[1])
    c_p2 = CubicSpline(xs_up, b2[0]); c_dp2 = CubicSpline(xs_up, b2[1])
    # psi_V = c_p2(rv)*b1 - c_p1(rv)*b2 (normalized so psi_V'(rv) > 0)
    def anchored(ra):
        a1 = float(c_p2(ra)); a2 = -float(c_p1(ra))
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
    # Eq (18) of Burekovic 2026:
    sigV = (drho / (psiV[-1] - psiV[0])) * float(np.trapezoid((Ks * psiVp - zs * psiV) * sqw, xc))
    sigL = (drho / (psiL[-1] - psiL[0])) * float(np.trapezoid((Ks * psiLp - zs * psiL) * sqw, xc))
    # Interface width estimate: xi ~ (rl - rv) / (2 * max(sqrt(w)))
    xi = drho / (2.0 * float(np.max(sqw)))
    # Check effective diffusivity mu0' at binodals
    mup_V = float(mu0p_fn(rv))
    mup_L = float(mu0p_fn(rl))
    # Also check Delta mu0 = int mu0' drho
    dmu0 = float(np.trapezoid([mu0p_fn(x) for x in xc], xc))
    return {
        "ok": True, "rv": rv, "rl": rl, "drho": drho,
        "sigV": sigV, "sigL": sigL, "sig_cw": 0.5 * (sigV + sigL),
        "xi": xi, "mup_V": mup_V, "mup_L": mup_L, "dmu0": dmu0,
        "rnorm": rnorm, "K_min": float(np.min(Ks)), "K_max": float(np.max(Ks)),
        "zeta_mid": float(zeta_fn(0.5 * (rv + rl))),
        "lam_mid": float(lam_fn(0.5 * (rv + rl))),
    }


def v_tanh(x, v0, v1, rw, sw):
    return v1 + 0.5 * (v0 - v1) * (1.0 - np.tanh((x - rw) / sw))


def make_3d_abp_tqsap_chi(v0, v1, rw, sw, tau=1.0, T=0.5, gamma_v=0.0, gamma_k=0.0, chi=0.0, case_A=False):
    """Exact 3D O(grad^4) coefficients for overdamped spherical ABPs with v(rho_V) and chi*(I-qq)*grad(rho_K)."""
    def vd(x):
        e = 1e-5
        vv = v_tanh(x, v0, v1, rw, sw)
        vp = (v_tanh(x + e, v0, v1, rw, sw) - v_tanh(x - e, v0, v1, rw, sw)) / (2.0 * e)
        vpp = (v_tanh(x + e, v0, v1, rw, sw) - 2.0 * vv + v_tanh(x - e, v0, v1, rw, sw)) / (e * e)
        return vv, vp, vpp

    def mu0p(x):
        vv, vp, _ = vd(x)
        return T + tau * (vv * vv / 6.0 + x * vv * vp / 6.0 - chi * x * vv / 3.0)

    def K_f(x):
        vv, vp, _ = vd(x)
        gv2 = gamma_v * gamma_v
        gk2 = gamma_k * gamma_k
        # True 1-body mean-field PDE (Case B) from exact SymPy derivation in d=3:
        K = (chi * gk2 * x * tau * vv / 3.0 - gv2 * x * tau * vv * vp / 6.0
             + chi**2 * x**2 * tau**3 * vv**2 / 18.0 - chi * x**2 * tau**3 * vv**2 * vp / 18.0
             - 13.0 * chi * x * tau**3 * vv**3 / 270.0 + x**2 * tau**3 * vv**2 * vp**2 / 72.0
             + 13.0 * x * tau**3 * vv**3 * vp / 540.0 + 11.0 * tau**3 * vv**4 / 1080.0)
        if case_A:
            # Remove dt0(v(rho)) contribution: delta(dt0 m1) = -(tau/(6)) d_r(rho v' dt0_rho)
            # In J3 = v * (tau/2) * (-dt0 m1), delta K = -tau^2/12 * rho * v * v' * mu0p
            K -= (tau**2 / 12.0) * x * vv * vp * mu0p(x)
        return K

    def lam_f(x):
        vv, vp, vpp = vd(x)
        return (T * tau**2 * (-chi * vv / 6.0 + x * vv * vpp / 12.0 + vv * vp / 6.0)
                + chi**2 * tau**3 * (-x**2 * vv * vp / 18.0 - x * vv**2 / 18.0)
                + chi * tau**3 * (x**2 * vv**2 * vpp / 36.0 + x**2 * vv * vp**2 / 18.0
                                  + 17.0 * x * vv**2 * vp / 135.0 + 11.0 * vv**3 / 540.0)
                + tau**3 * (-x**2 * vv**2 * vp * vpp / 72.0 - x**2 * vv * vp**3 / 72.0
                            - 11.0 * x * vv**3 * vpp / 1080.0 - 53.0 * x * vv**2 * vp**2 / 1080.0
                            - vv**3 * vp / 36.0))

    def zeta_f(x):
        vv, vp, _ = vd(x)
        gv2 = gamma_v * gamma_v
        gk2 = gamma_k * gamma_k
        return (-chi * gk2 * tau * vv / 3.0 - gv2 * tau * vv * vp / 6.0
                + chi**2 * tau**3 * (-x**2 * vv * vp / 18.0 - x * vv**2 / 27.0)
                + chi * tau**3 * (x**2 * vv * vp**2 / 18.0 + x * vv**2 * vp / 18.0 + vv**3 / 54.0)
                + tau**3 * (-x**2 * vv * vp**3 / 72.0 - x * vv**2 * vp**2 / 54.0 - vv**3 * vp / 216.0))

    def nu_f(x):
        vv, vp, vpp = vd(x)
        return (T * tau**2 * (-chi * vp / 6.0 + x * vp * vpp / 12.0 + vp**2 / 6.0)
                + chi**2 * tau**3 * (-x**2 * vp**2 / 18.0 - 8.0 * x * vv * vp / 135.0 - vv**2 / 270.0)
                + chi * tau**3 * (x**2 * vv * vp * vpp / 36.0 + x**2 * vp**3 / 18.0
                                  + x * vv**2 * vpp / 540.0 + 23.0 * x * vv * vp**2 / 180.0
                                  + vv**2 * vp / 27.0)
                - chi**3 * x * tau**3 * vv / 45.0
                + tau**3 * (-x**2 * vv * vp**2 * vpp / 72.0 - x**2 * vp**4 / 72.0
                            - x * vv**2 * vp * vpp / 216.0 - 5.0 * x * vv * vp**3 / 108.0
                            + vv**3 * vpp / 360.0 - 7.0 * vv**2 * vp**2 / 360.0))
    return mu0p, K_f, lam_f, zeta_f, nu_f


def make_3d_repulsive_abp(lo, alpha_soft=0.5, phi_max=0.645, T_th=0.0):
    """
    3D purely repulsive ABPs using Langford & Omar (2025) Eqs. (1.27)-(1.29),
    with optional softness exponent alpha_soft (0.5 = hard spheres, 1.0/2.0 = softer?
    Actually harmonic spheres have p_C ~ phi^2 -> alpha_soft=0, hard spheres alpha_soft=0.5)
    and optional thermal diffusion T_th.
    Mapped directly to O(grad^4) current: J = (1/zeta) div Sigma = -grad[mu0 - K lap + lam |grad|^2] + zeta lap grad + nu |grad|^2 grad!
    Let's derive the exact mapping from Langford & Omar Eq. (2):
      Sigma_rr = -P(rho) + (kappa1 + 2 kappa3) rho'' + 2 kappa1/r rho' + (kappa2 + 2 kappa4) rho'^2
      Sigma_tt = -P(rho) + kappa1 (rho'' + 2/r rho') + kappa2 rho'^2
      (div Sigma)_r = d_r Sigma_rr + 2/r (Sigma_rr - Sigma_tt)
      With kappa2 = kappa4 = 0:
      (div Sigma)_r = -P' rho' + (kappa1 + 2 kappa3) rho''' + (kappa1' + 2 kappa3') rho' rho''
                      + 2/r [ (kappa1 + 2 kappa3) rho'' - kappa1 rho'' ] ...
                      Wait! Use kappa3 = (kappa1' * U_bar...)? Check Eq. (8b)-(8c):
                      kappa1 = (lo^2/20) Ubar^2 pC',  kappa3 = (lo^2/20) Ubar (Ubar pC')'.
                      And in div Sigma (recall in d=3, Sigma_rr = -P + kappa1 (d^2/dr^2 + 2/r d/dr) rho + kappa2 (d/dr rho)^2 + kappa3 (d^2/dr^2 rho) + ...)!
    """
    # Use the exact pseudovariable E = p_C(rho) from Langford & Omar (2025)!
    # In Langford & Omar SI 1.1:
    #   div Sigma = 0 => E = p_C(rho), kappa1 = c_3 lo^2 Ubar^2 p_C', kappa3 = c_3 lo^2 Ubar (Ubar p_C')', kappa2=kappa4=0!
    # Look at J = -grad[P(rho)] + (lo^2/20) * Ubar * grad[ Ubar * lap(p_C) ]! Wait: CHECK!
    # In d=3, J = -(1/zeta) grad p_C - (lo^2/(6)) grad(rho Uo Ubar) + (lo^2/20) ...
    #   Let's derive from momentum balance of ABPs:
    #     J = Uo m - (1/zeta) grad p_C - T_th grad rho
    #     2 Dr m = -div(Uo Q + (Uo/3) rho I) + ... -> actually with steric slowing, effective speed is U_eff = Uo Ubar!
    #     At O(1): 2 Dr m = -(1/3) Uo grad(rho Ubar) - (1/zeta) grad(p_C) * (wait: force on m!)
    #     Specifically in Omar et al. 2023 (PRL 131, 088201) & Langford-Omar 2024/2025:
    #       sigma_ij^act = -p_act delta_ij + ...
    #       Exact pseudostress eq: J_r = (1/zeta)(div Sigma)_r with:
    #       J_r = -P' rho' + c_3 lo^2 * [ Ubar^2 pC' (rho''' + 2 rho''/r - 2 rho'/r^2) ... ]
    #     Notice comparing with O(grad^4) form:
    #       K(rho) = c_3 lo^2 Ubar(rho)^2 pC'(rho)  (Wait: check! For flat interface,
    #       sigma_rr = -P + kappa1 rho'' + kappa2 rho'^2 in Omar 2023 has kappa1 = kappa_1_LO, kappa2 = kappa_3_LO!
    #       Wait: in Langford & Omar 2025 Eq (2b):
    #         Sigma_tt = -P + kappa1 (rho'' + 2/r rho') + kappa2 rho'^2
    #         Sigma_rr = -P + (kappa1 + kappa3) rho'' + ... (check exact Eq (2a) below!).
    #       So we will read Eq (2a) of Langford & Omar 2025 and add the exact formula in a separate check!
    pass


if __name__ == "__main__":
    print("=== VERIFICATION BENCHMARKS ===")
    mb = solve_Ograd4(lambda x: -1 + 3*x*x, lambda x: 1.0, lambda x: 0.0, lambda x: 0.0, lambda x: 0.0, -2.0, 2.0)
    print("Model B (exact sig=0.942809):", mb)
    amb = solve_Ograd4(lambda x: -1 + 3*x*x, lambda x: 1.0, lambda x: 1.5, lambda x: 1.5, lambda x: 0.0, -2.0, 2.0)
    print("AMB+ (lam=zeta=1.5, K=1):", amb)
    amb_neg = solve_Ograd4(lambda x: -1 + 3*x*x, lambda x: 1.0, lambda x: -1.5, lambda x: -1.5, lambda x: 0.0, -2.0, 2.0)
    print("AMB+ (lam=zeta=-1.5, K=1):", amb_neg)

    print("\n=== 3D tQSAP-ABP (chi=0, v0=6, v1=1, rw=2.0, sw=0.8, tau=1) ===")
    for T in [1.0, 0.5, 0.25]:
        for gv in [0.5, 1.0, 2.0, 4.0]:
            f = make_3d_abp_tqsap_chi(6.0, 1.0, 2.0, 0.8, tau=1.0, T=T, gamma_v=gv, gamma_k=0.0, chi=0.0)
            r = solve_Ograd4(*f, 0.05, 6.0, n_grid=400)
            print(f"  T={T:4.2f} gv={gv:3.1f}: ok={r['ok']}",
                  f"rv={r['rv']:.3f} rl={r['rl']:.3f} sigV={r['sigV']:+.4f} sigL={r['sigL']:+.4f} xi={r['xi']:.3f}" if r['ok'] else r.get('reason'))

    print("\n=== 3D ABP + v(rho) + CHEMOTACTIC TORQUE chi (v0=6, v1=1, rw=2.0, sw=0.8, T=0.5, gv=1.0, gk=1.0) ===")
    for chi in [-0.4, -0.25, -0.15, -0.1, -0.05, 0.0, 0.1, 0.25, 0.5]:
        f = make_3d_abp_tqsap_chi(6.0, 1.0, 2.0, 0.8, tau=1.0, T=0.5, gamma_v=1.0, gamma_k=1.0, chi=chi)
        r = solve_Ograd4(*f, 0.05, 6.0, n_grid=400)
        print(f"  chi={chi:+.2f}: ok={r['ok']}",
              f"rv={r['rv']:.3f} rl={r['rl']:.3f} sigV={r['sigV']:+.4f} sigL={r['sigL']:+.4f} sigCW={r['sig_cw']:+.4f} xi={r['xi']:.3f}" if r['ok'] else r.get('reason'))

    print("\n=== 3D ABP + v(rho) + CHEMOTACTIC TORQUE chi (gv=2.0, gk=2.0, T=0.5) ===")
    for chi in [-0.6, -0.4, -0.2, -0.1, 0.0, 0.2, 0.5]:
        f = make_3d_abp_tqsap_chi(6.0, 1.0, 2.0, 0.8, tau=1.0, T=0.5, gamma_v=2.0, gamma_k=2.0, chi=chi)
        r = solve_Ograd4(*f, 0.05, 6.0, n_grid=400)
        print(f"  chi={chi:+.2f}: ok={r['ok']}",
              f"rv={r['rv']:.3f} rl={r['rl']:.3f} sigV={r['sigV']:+.4f} sigL={r['sigL']:+.4f} sigCW={r['sig_cw']:+.4f} xi={r['xi']:.3f}" if r['ok'] else r.get('reason'))

    print("\n=== 3D ABP + v(rho) + CHEMOTACTIC TORQUE chi (gv=3.0, gk=1.5, T=0.5, larger xi!) ===")
    for chi in [-1.5, -1.0, -0.6, -0.3, -0.1, 0.0, 0.3]:
        f = make_3d_abp_tqsap_chi(6.0, 1.0, 2.0, 0.8, tau=1.0, T=0.5, gamma_v=3.0, gamma_k=1.5, chi=chi)
        r = solve_Ograd4(*f, 0.05, 6.0, n_grid=400)
        print(f"  chi={chi:+.2f}: ok={r['ok']}",
              f"rv={r['rv']:.3f} rl={r['rl']:.3f} sigV={r['sigV']:+.4f} sigL={r['sigL']:+.4f} sigCW={r['sig_cw']:+.4f} xi={r['xi']:.3f}" if r['ok'] else r.get('reason'))
