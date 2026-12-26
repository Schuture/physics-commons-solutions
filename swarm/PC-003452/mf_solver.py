"""
1D / cylindrical multi-trap McNabb-Foster hydrogen transport solver
with Scharfetter-Gummel stress-drift discretization and exact closed-form
scalar Schur-complement elimination of trap occupancies.

Also provides:
  - 2nd-order TR-BDF2 Schur-complement integrator (for temporal convergence)
  - Independent coupled 2N-ODE scipy.integrate.solve_ivp(Radau) reference
  - Exact analytical solutions (Fickian slab, Stefan sharp front,
    closed-system Oriani roots, two-trap & two-mode optima, tail eigenvalue)
"""

import numpy as np
from scipy.linalg import solve_banded
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import diags, bmat
from scipy.special import erf

R_GAS = 8.314462618  # J / (mol K)


def bernoulli(z):
    """Numerically stable Bernoulli function B(z) = z / (exp(z) - 1)."""
    z = np.asarray(z, dtype=float)
    out = np.empty_like(z)
    small = np.abs(z) < 1e-5
    zs = z[small]
    out[small] = 1.0 - 0.5 * zs + zs**2 / 12.0 - zs**4 / 720.0
    # Avoid overflow for large positive z
    zl = z[~small]
    res = np.empty_like(zl)
    big_pos = zl > 500.0
    res[big_pos] = 0.0
    big_neg = zl < -500.0
    res[big_neg] = -zl[big_neg]
    mid = ~(big_pos | big_neg)
    zm = zl[mid]
    res[mid] = zm / np.expm1(zm)
    out[~small] = res
    return out


def build_grid_and_operator(
    L, N, DL, sigma_h=None, VH=2e-6, T=300.0,
    bc_left="open", cL_bc0_mult=1.0,
    bc_right="zero_flux", cL_bcL_mult=0.0,
    geom="slab", r0=None, stretch=1.0
):
    """
    Build finite-volume grid (uniform if stretch==1, geometrically graded
    toward x=0 if stretch>1) and Scharfetter-Gummel operator A, b such that
        d(cL)/dt + sum n_j d(theta_j)/dt = A cL + b
    for dimensionless cL = C_L / C_scale.
    """
    if stretch == 1.0:
        xf = np.linspace(0.0, L, N + 1)
    else:
        # Geometric grading: dx_{i+1} = stretch * dx_i, finer near x=0
        s = np.geomspace(1.0, stretch**(N - 1), N)
        dx_arr = L * s / np.sum(s)
        xf = np.concatenate([[0.0], np.cumsum(dx_arr)])
    dx_cell = np.diff(xf)
    x = 0.5 * (xf[:-1] + xf[1:])
    dx_int = np.diff(x)

    if geom == "slab":
        w_vol = dx_cell
        a_face = np.ones(N + 1)
    elif geom == "cyl":
        assert r0 is not None and r0 > 0.0
        rf = r0 + xf
        w_vol = 0.5 * (rf[1:]**2 - rf[:-1]**2)
        a_face = rf
    else:
        raise ValueError(f"Unknown geom: {geom}")

    if sigma_h is None:
        sig = np.zeros(N)
        sig0 = 0.0
        sigL = 0.0
    elif callable(sigma_h):
        sig = np.asarray(sigma_h(x), dtype=float)
        sig0 = float(sigma_h(0.0))
        sigL = float(sigma_h(L))
    elif isinstance(sigma_h, tuple):
        sig = np.asarray(sigma_h[0], dtype=float)
        sig0 = float(sigma_h[1])
        sigL = float(sigma_h[2])
    else:
        sig = np.asarray(sigma_h, dtype=float)
        sig0 = float(sig[0])
        sigL = float(sig[-1])

    phi = VH * sig / (R_GAS * T)
    phi0 = VH * sig0 / (R_GAS * T)
    phiL = VH * sigL / (R_GAS * T)

    # Scharfetter-Gummel flux from i to i+1 for J = -D*(dc/dx - c*dphi/dx):
    #   J_{i+1/2} = (D/dx) * [B(-dphi)*c_i - B(+dphi)*c_{i+1}],  dphi = phi_{i+1} - phi_i
    # At J = 0: c_{i+1}/c_i = B(-dphi)/B(+dphi) = exp(+dphi)  (exact Boltzmann equilibrium).
    dphi_int = phi[1:] - phi[:-1]
    c_from_left = a_face[1:-1] * bernoulli(-dphi_int) * (DL / dx_int)   # coeff of c_i
    c_from_right = a_face[1:-1] * bernoulli(dphi_int) * (DL / dx_int)   # coeff of c_{i+1}

    main = np.zeros(N)
    upper = np.zeros(N - 1)
    lower = np.zeros(N - 1)
    main[:-1] -= c_from_left / w_vol[:-1]
    upper += c_from_right / w_vol[:-1]
    main[1:] -= c_from_right / w_vol[1:]
    lower += c_from_left / w_vol[1:]
    b_vec = np.zeros(N)

    if bc_left == "open":
        d0 = x[0] - xf[0]
        dphi_0 = phi[0] - phi0
        b_in = a_face[0] * bernoulli(np.array([-dphi_0]))[0] * (DL / d0)
        b_out = a_face[0] * bernoulli(np.array([dphi_0]))[0] * (DL / d0)
        cL_bc0 = cL_bc0_mult * np.exp(phi0)
        main[0] -= b_out / w_vol[0]
        b_vec[0] += b_in * cL_bc0 / w_vol[0]
    elif bc_left not in ("zero_flux", "closed"):
        raise ValueError(f"Unknown bc_left: {bc_left}")

    if bc_right == "dirichlet":
        dL = xf[-1] - x[-1]
        dphi_L = phiL - phi[-1]
        b_out = a_face[-1] * bernoulli(np.array([-dphi_L]))[0] * (DL / dL)
        b_in = a_face[-1] * bernoulli(np.array([dphi_L]))[0] * (DL / dL)
        cL_bcL = cL_bcL_mult * np.exp(phiL)
        main[-1] -= b_out / w_vol[-1]
        b_vec[-1] += b_in * cL_bcL / w_vol[-1]
    elif bc_right != "zero_flux":
        raise ValueError(f"Unknown bc_right: {bc_right}")

    return x, xf, w_vol, main, upper, lower, b_vec, sig, phi


def prepare_traps(traps, x, N, C_scale, T):
    """Normalize list of trap dicts into dimensionless arrays and rate constants."""
    out = []
    if not traps:
        return out
    for tr in traps:
        NT = tr["NT"]
        if callable(NT):
            nt_arr = np.asarray(NT(x), dtype=float)
        elif np.isscalar(NT):
            nt_arr = np.full(N, float(NT))
        else:
            nt_arr = np.asarray(NT, dtype=float)
        nt = nt_arr / C_scale
        Eb = float(tr["Eb_J"])
        kappa0 = float(tr["kappa0"])
        Et = float(tr.get("Et_J", 0.0))
        alpha_t = float(tr.get("alpha_t", 0.0))
        oriani = bool(tr.get("oriani", False))
        if oriani:
            kappa = np.inf
            lam = np.inf
        else:
            kappa = kappa0 * np.exp(-(Et + alpha_t * Eb) / (R_GAS * T))
            lam = kappa * np.exp(-Eb / (R_GAS * T))
        KT = np.exp(Eb / (R_GAS * T))
        out.append({
            "nt": nt, "Eb_J": Eb, "kappa": kappa, "lam": lam, "KT": KT,
            "log_KT": Eb / (R_GAS * T),
            "oriani": oriani, "theta0": tr.get("theta0", None),
            "name": tr.get("name", "T"),
        })
    return out


def closed_eq_cL(C_tot, NL, trap_specs, w_vol):
    """Uniform closed-system Oriani equilibrium cL by numerical root finding in log(cL)."""
    if not trap_specs:
        return C_tot
    if C_tot <= 0.0:
        return 0.0
    Vtot = float(np.sum(w_vol))

    def residual_log(y):
        c = np.exp(y)
        s = c
        log_gap = np.log(max(NL - c, 1e-300)) - y
        for tr in trap_specs:
            nt_phys = tr["nt"]
            log_KT = tr["log_KT"] if "log_KT" in tr else (np.log(tr["KT"]) if np.isfinite(tr["KT"]) and tr["KT"] > 0 else 0.0)
            arg = np.clip(log_gap - log_KT, -700.0, 700.0)
            th = 1.0 / (1.0 + np.exp(arg))
            s += float(np.sum(w_vol * nt_phys * th)) / Vtot
        return s - C_tot

    hi = np.log(C_tot)
    lo = hi - 20.0
    while residual_log(lo) > 0.0 and lo > -700.0:
        lo -= 40.0
    if residual_log(lo) >= 0.0:
        return float(np.exp(lo))
    y_star = brentq(residual_log, lo, hi, xtol=1e-13, rtol=1e-13)
    return float(np.exp(y_star))


def _schur_trap_update(c, th_old, tr, nl, gamma_dt, include_one_minus_thetaL, rhs_extra=0.0):
    """
    Solve (theta - th_old) - rhs_extra = gamma_dt * [ (kappa/nl)*c*(1-theta) - lam*theta*(1 - c/nl) ]
    (or exact Oriani equilibrium if tr['oriani'] is True).
    Returns (theta_new, dtheta_dc).
    """
    if tr["oriani"]:
        KT = tr["KT"]
        if include_one_minus_thetaL:
            denom = nl + (KT - 1.0) * c
            th = (KT * c) / denom
            dth = (KT * nl) / (denom * denom)
        else:
            denom = nl + KT * c
            th = (KT * c) / denom
            dth = (KT * nl) / (denom * denom)
        return th, dth

    a = gamma_dt * tr["kappa"] / nl
    b = gamma_dt * tr["lam"]
    d = gamma_dt * (tr["kappa"] - tr["lam"]) / nl if include_one_minus_thetaL else a
    num = th_old + rhs_extra + a * c
    denom = 1.0 + b + d * c
    th = num / denom
    dth = (a * (1.0 + b) - d * (th_old + rhs_extra)) / (denom * denom)
    return th, dth


def _be_step(c_old, th_olds, dt, main, upper, lower, b_vec, t_list, nl,
             include_one_minus_thetaL, newton_tol=1e-12, max_iter=50,
             c_rhs_extra=0.0, th_rhs_extras=None, gamma_dt=None):
    """Single Backward-Euler-type implicit stage with exact scalar Schur complement + Armijo line search."""
    if gamma_dt is None:
        gamma_dt = dt
    if th_rhs_extras is None:
        th_rhs_extras = [0.0] * len(t_list)
    N = len(c_old)
    c = np.maximum(c_old.copy(), 0.0)
    ab = np.zeros((3, N))

    def eval_res(c_vec):
        Ac_b = (
            main * c_vec
            + np.concatenate([upper * c_vec[1:], [0.0]])
            + np.concatenate([[0.0], lower * c_vec[:-1]])
            + b_vec
        )
        res = (c_vec - c_old) - c_rhs_extra - gamma_dt * Ac_b
        diag_j = 1.0 - gamma_dt * main
        for j, tr in enumerate(t_list):
            th_new, dth_dc = _schur_trap_update(
                c_vec, th_olds[j], tr, nl, gamma_dt, include_one_minus_thetaL, th_rhs_extras[j]
            )
            res += tr["nt"] * (th_new - th_olds[j] - th_rhs_extras[j])
            diag_j += tr["nt"] * dth_dc
        return res, diag_j

    for _ in range(max_iter):
        res, diag_j = eval_res(c)
        rnrm = float(np.max(np.abs(res)))
        ab[0, 1:] = -gamma_dt * upper
        ab[1, :] = diag_j
        ab[2, :-1] = -gamma_dt * lower
        dc = solve_banded((1, 1), ab, -res, overwrite_ab=True, overwrite_b=True, check_finite=False)
        # Positive-preserving damping + backtracking line search
        neg = c + dc < 0.0
        step = min(1.0, 0.99 * float(np.min(c[neg] / (-dc[neg])))) if np.any(neg) else 1.0
        if step < 1e-6:
            c_try = np.maximum(c + dc, 0.0)
            res_try, _ = eval_res(c_try)
            c = c_try
            if np.max(np.abs(res_try)) <= newton_tol * (1.0 + np.max(np.abs(c))):
                break
            continue
        accepted = False
        rnrm2 = float(np.dot(res, res))
        for _ls in range(30):
            c_try = c + step * dc
            res_try, _ = eval_res(c_try)
            if float(np.dot(res_try, res_try)) <= (1.0 - 1e-4 * step) * rnrm2 or float(np.max(np.abs(res_try))) <= newton_tol:
                c = c_try
                accepted = True
                break
            step *= 0.5
        if not accepted:
            c = c + step * dc
        if np.max(np.abs(step * dc)) <= newton_tol * (1.0 + np.max(np.abs(c))) and float(np.max(np.abs(res_try))) <= 1e-9 * (1.0 + np.max(np.abs(c))):
            break
    else:
        raise RuntimeError(f"Newton failed to converge (max|dc|={np.max(np.abs(dc)):.3e}, max|res|={rnrm:.3e})")
    th_news = []
    for j, tr in enumerate(t_list):
        th_new, _ = _schur_trap_update(
            c, th_olds[j], tr, nl, gamma_dt, include_one_minus_thetaL, th_rhs_extras[j]
        )
        th_news.append(th_new)
    return c, th_news


def solve_mf(
    L=1e-3, N=120, DL=1.27e-8, NL=8.46e28, traps=None, T=300.0,
    C_env=2.66e22, bc_left="open", cL_bc0_mult=1.0,
    bc_right="zero_flux", cL_bcL_mult=0.0, C_tot0=None,
    sigma_h=None, VH=2e-6, geom="slab", r0=None, stretch=1.0,
    t_grid=None, t_end=100.0, n_steps=300, scheme="trbdf2",
    include_one_minus_thetaL=True, newton_tol=1e-12,
    init_cL=None, store_history=True
):
    """
    Solve multi-trap McNabb-Foster PDE with Backward Euler ('be') or
    L-stable 2nd-order TR-BDF2 ('trbdf2') using exact Schur complement.
    """
    if C_tot0 is None:
        C_tot0 = C_env
    C_scale = max(C_env if bc_left == "open" else C_tot0, 1.0)
    nl = NL / C_scale

    x, xf, w_vol, main, upper, lower, b_vec, sig, phi = build_grid_and_operator(
        L, N, DL, sigma_h=sigma_h, VH=VH, T=T,
        bc_left=bc_left, cL_bc0_mult=cL_bc0_mult,
        bc_right=bc_right, cL_bcL_mult=cL_bcL_mult,
        geom=geom, r0=r0, stretch=stretch
    )
    t_list = prepare_traps(traps, x, N, C_scale, T)

    # Initial conditions
    if init_cL is not None:
        cL = np.broadcast_to(np.asarray(init_cL, dtype=float) / C_scale, (N,)).copy()
    elif bc_left == "open":
        cL = np.zeros(N)
    else:
        # closed uniform equilibrium for fixed C_tot0
        c_eq = closed_eq_cL(1.0, nl, t_list, w_vol)
        cL = np.full(N, c_eq)

    thetas = []
    for tr in t_list:
        if tr["theta0"] is not None:
            thetas.append(np.broadcast_to(np.asarray(tr["theta0"], dtype=float), (N,)).copy())
        elif bc_left == "closed":
            KT = tr["KT"]
            if include_one_minus_thetaL:
                thetas.append((KT * cL) / (nl + (KT - 1.0) * cL))
            else:
                thetas.append((KT * cL) / (nl + KT * cL))
        else:
            thetas.append(np.zeros(N))

    if t_grid is None:
        tau_D = L * L / DL
        t_min = min(t_end * 1e-6, 1e-5 * tau_D)
        t_split = min(0.5 * t_end, max(t_min * 10.0, 0.2 * tau_D))
        n_geo = max(10, n_steps // 4)
        n_lin = max(10, n_steps - n_geo)
        t_grid = np.unique(np.concatenate([
            [0.0],
            np.geomspace(t_min, t_split, n_geo),
            np.linspace(t_split, t_end, n_lin + 1)[1:]
        ]))
    else:
        t_grid = np.asarray(t_grid, dtype=float)

    def _be_adaptive(c0, th0, dt_step, depth=0):
        try:
            return _be_step(
                c0, th0, dt_step, main, upper, lower, b_vec, t_list, nl,
                include_one_minus_thetaL, newton_tol=newton_tol
            )
        except RuntimeError:
            if depth >= 10:
                raise
            cm, thm = _be_adaptive(c0, th0, 0.5 * dt_step, depth + 1)
            return _be_adaptive(cm, thm, 0.5 * dt_step, depth + 1)

    if store_history:
        hist_cL = np.empty((len(t_grid), N))
        hist_th = [np.empty((len(t_grid), N)) for _ in t_list]
        hist_cL[0] = cL * C_scale
        for j, th in enumerate(thetas):
            hist_th[j][0] = th

    # TR-BDF2 constant: gamma = 2 - sqrt(2)
    gam = 2.0 - np.sqrt(2.0)
    w_tr = 0.5 * gam

    for k in range(1, len(t_grid)):
        dt = float(t_grid[k] - t_grid[k - 1])
        if dt == 0.0:
            if store_history:
                hist_cL[k] = cL * C_scale
                for j, th in enumerate(thetas):
                    hist_th[j][k] = th
            continue
        if scheme == "be":
            cL, thetas = _be_adaptive(cL, thetas, dt)
        elif scheme == "trbdf2":
            # Stage 1: Trapezoidal rule from t_n to t_n + gam*dt
            Ac_old = (
                main * cL
                + np.concatenate([upper * cL[1:], [0.0]])
                + np.concatenate([[0.0], lower * cL[:-1]])
                + b_vec
            )
            c_rhs1 = w_tr * dt * Ac_old
            th_rhs1 = []
            for j, tr in enumerate(t_list):
                if tr["oriani"]:
                    th_rhs1.append(0.0)
                else:
                    r_old = (tr["kappa"] / nl) * cL * (1.0 - thetas[j]) - tr["lam"] * thetas[j] * (
                        (1.0 - cL / nl) if include_one_minus_thetaL else 1.0
                    )
                    c_rhs1 = c_rhs1 - w_tr * dt * tr["nt"] * r_old
                    th_rhs1.append(w_tr * dt * r_old)
            used_fallback = False
            try:
                c_g, th_g = _be_step(
                    cL, thetas, dt, main, upper, lower, b_vec, t_list, nl,
                    include_one_minus_thetaL, newton_tol=newton_tol,
                    c_rhs_extra=c_rhs1, th_rhs_extras=th_rhs1, gamma_dt=w_tr * dt
                )
                if np.any(c_g < -1e-15) or any(np.any((th < -1e-12) | (th > 1.0 + 1e-12)) for th in th_g):
                    used_fallback = True
            except RuntimeError:
                used_fallback = True

            if not used_fallback:
                # Stage 2: BDF2 step from (n, n+gam) to n+1
                d_bdf = (1.0 - gam) / (2.0 - gam) * dt
                a0 = -(1.0 - gam)**2 / (gam * (2.0 - gam))
                a1 = 1.0 / (gam * (2.0 - gam))
                c_base = a1 * c_g + a0 * cL
                th_bases = [a1 * th_g[j] + a0 * thetas[j] for j in range(len(t_list))]
                try:
                    c_new, th_new = _be_step(
                        c_base, th_bases, dt, main, upper, lower, b_vec, t_list, nl,
                        include_one_minus_thetaL, newton_tol=newton_tol, gamma_dt=d_bdf
                    )
                    if np.any(c_new < -1e-15) or any(np.any((th < -1e-12) | (th > 1.0 + 1e-12)) for th in th_new):
                        used_fallback = True
                    else:
                        cL, thetas = c_new, th_new
                except RuntimeError:
                    used_fallback = True

            if used_fallback:
                # Unconditionally monotone positive-preserving BE substeps (adaptive if needed)
                n_sub = 4
                dt_sub = dt / n_sub
                c_sub, th_sub = cL, thetas
                for _s in range(n_sub):
                    c_sub, th_sub = _be_adaptive(c_sub, th_sub, dt_sub)
                cL, thetas = c_sub, th_sub
        else:
            raise ValueError(f"Unknown scheme: {scheme}")

        if store_history:
            hist_cL[k] = cL * C_scale
            for j, th in enumerate(thetas):
                hist_th[j][k] = th

    if store_history:
        return {
            "x": x, "xf": xf, "w_vol": w_vol, "t": t_grid,
            "cL": hist_cL, "theta": hist_th, "sigma_h": sig,
        }
    return {
        "x": x, "xf": xf, "w_vol": w_vol, "t": t_grid[-1],
        "cL": cL * C_scale, "theta": thetas, "sigma_h": sig,
    }


def solve_mf_radau_independent(
    L=1e-3, N=80, DL=1.27e-8, NL=8.46e28, traps=None, T=300.0,
    C_env=2.66e22, bc_left="open", cL_bc0_mult=1.0,
    bc_right="zero_flux", cL_bcL_mult=0.0, C_tot0=None,
    sigma_h=None, VH=2e-6, geom="slab", r0=None,
    t_end=100.0, rtol=1e-9, atol=1e-12, include_one_minus_thetaL=True
):
    """Coupled ODE solve via SciPy Radau (single trap), sharing the spatial operator."""
    assert len(traps) == 1
    if C_tot0 is None:
        C_tot0 = C_env
    C_scale = max(C_env if bc_left == "open" else C_tot0, 1.0)
    nl = NL / C_scale
    x, xf, w_vol, main, upper, lower, b_vec, sig, phi = build_grid_and_operator(
        L, N, DL, sigma_h=sigma_h, VH=VH, T=T,
        bc_left=bc_left, cL_bc0_mult=cL_bc0_mult,
        bc_right=bc_right, cL_bcL_mult=cL_bcL_mult,
        geom=geom, r0=r0
    )
    t_list = prepare_traps(traps, x, N, C_scale, T)
    tr = t_list[0]
    nt = tr["nt"]; kap = tr["kappa"]; lam = tr["lam"]
    A = diags([lower, main, upper], [-1, 0, 1], format="csc")
    has_t = nt > 0

    if bc_left == "open":
        c0 = np.zeros(N); th0 = np.zeros(N)
    else:
        c_eq = closed_eq_cL(1.0, nl, t_list, w_vol)
        c0 = np.full(N, c_eq)
        th0 = tr["KT"] * c0 / (nl + (tr["KT"] - 1.0) * c0)

    def rhs(t, y):
        c = y[:N]; th = y[N:]
        if include_one_minus_thetaL:
            r = (kap / nl) * c * (1.0 - th) - lam * th * (1.0 - c / nl)
        else:
            r = (kap / nl) * c * (1.0 - th) - lam * th
        r = np.where(has_t, r, 0.0)
        return np.concatenate([A @ c + b_vec - nt * r, r])

    def jac(t, y):
        c = y[:N]; th = y[N:]
        if include_one_minus_thetaL:
            dr_dc = np.where(has_t, (kap / nl) * (1.0 - th) + (lam / nl) * th, 0.0)
            dr_dth = np.where(has_t, -(kap / nl) * c - lam * (1.0 - c / nl), 0.0)
        else:
            dr_dc = np.where(has_t, (kap / nl) * (1.0 - th), 0.0)
            dr_dth = np.where(has_t, -(kap / nl) * c - lam, 0.0)
        return bmat([
            [A - diags(nt * dr_dc, 0, format="csc"), diags(-nt * dr_dth, 0, format="csc")],
            [diags(dr_dc, 0, format="csc"), diags(dr_dth, 0, format="csc")]
        ], format="csc")

    y0 = np.concatenate([c0, th0])
    sol = solve_ivp(rhs, (0.0, t_end), y0, method="Radau", jac=jac, rtol=rtol, atol=atol)
    assert sol.success, sol.message
    return x, w_vol, sol.y[:N, -1] * C_scale, sol.y[N:, -1]


# ---------------- Exact Analytical Solutions ---------------- #

def fick_slab_exact(x, t, L, D, C_env, n_terms=400):
    """Truncated Fourier series for c_t = D c_xx, c(0,t)=C_env, c_x(L,t)=0, c(x,0)=0."""
    n = np.arange(n_terms)[:, None]
    lam = (n + 0.5) * np.pi / L
    terms = (2.0 / (L * lam)) * np.sin(lam * x[None, :]) * np.exp(-D * lam**2 * t)
    return C_env * (1.0 - np.sum(terms, axis=0))


def stefan_front_exact(C_env, NT):
    """
    Exact similarity root xi for sharp-front irreversible trapping on x in [0, inf):
        c_L(x, t) = C_env * (1 - erf(x/(2 sqrt(D t))) / erf(xi))  for x < x_f = 2 xi sqrt(D t)
        sqrt(pi) * xi * exp(xi^2) * erf(xi) = C_env / NT
    """
    ratio = C_env / NT
    f = lambda xi: np.sqrt(np.pi) * xi * np.exp(xi * xi) * erf(xi) - ratio
    # Bracket: for small ratio, xi ~ sqrt(ratio/2)
    hi = max(1.0, np.sqrt(ratio))
    while f(hi) < 0:
        hi *= 2.0
    return brentq(f, 0.0, hi, xtol=1e-14, rtol=1e-14)


def stefan_profile_exact(x, t, D, C_env, NT):
    xi = stefan_front_exact(C_env, NT)
    xf = 2.0 * xi * np.sqrt(D * t)
    cL = np.zeros_like(x, dtype=float)
    m = x < xf
    cL[m] = C_env * (1.0 - erf(x[m] / (2.0 * np.sqrt(D * t))) / erf(xi))
    return cL, xf, xi


def Eb_buf_exact(T, NL, C_env):
    """Stationary energy of Díaz et al. Part II Eq. (49), interior for 0 < C_env/NL < 1/2."""
    return R_GAS * T * np.log((NL - C_env) / C_env)


def tau_tail_exact(L, DL, NT, C_env, NL, Eb_J, T):
    """Exact late-time exponential relaxation timescale at saturation C_env (Oriani limit)."""
    KT = np.exp(Eb_J / (R_GAS * T))
    theta_L = C_env / NL
    theta_T = (KT * theta_L) / (1.0 + (KT - 1.0) * theta_L)
    dCT_dCL = (NT / C_env) * theta_T * (1.0 - theta_T) / (1.0 - theta_L)
    Deff = DL / (1.0 + dCT_dCL)
    return 4.0 * L**2 / (np.pi**2 * Deff)


def two_mode_closed_optimum(C_tot, NT, NL, CL_c, CT_c, T):
    """
    Exact closed-system equilibrium optimum for max(C_L/C_{L,c}, C_T/C_{T,c}).
    For 0 < C_tot < NL and positive thresholds, NT, and T.
    Returns (exists_interior, Eb_opt_J_or_inf, C_L_opt, C_T_opt).
    """
    cL_star = C_tot * CL_c / (CL_c + CT_c)
    cT_star = C_tot * CT_c / (CL_c + CT_c)
    if NT <= cT_star or cL_star >= NL:
        return False, np.inf, max(C_tot - NT, 0.0), min(NT, C_tot)
    KT = ((NL - cL_star) / cL_star) * (cT_star / (NT - cT_star))
    if KT <= 1.0:
        # A crossing at or below E_b=0 makes the trap term limiting
        # throughout the admissible domain. Return the E_b=0 state.
        cL_zero = C_tot * NL / (NL + NT)
        return False, 0.0, cL_zero, C_tot - cL_zero
    Eb_star = R_GAS * T * np.log(KT)
    return True, Eb_star, cL_star, cT_star
