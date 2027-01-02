"""
Shared exact magneto-rotational physics & Liouville-pushforward primitives for PC-008073.

Implements:
  - Philippov et al. (2014) force-free spin-down + alignment (k0=k1=k2=1) and
    non-aligning control (k0=k1=1, k2=0).
  - Exact closed-form / machine-precision (1e-14) fluence-to-age maps for 6 models:
      0: M0  - Constant dipole B(t) = B0
      1: M1  - Unfloored exponential Ohmic decay B(t) = B0 exp(-t/tau_O)
      2: M2a - Time power-law decay B(t) = B0 (1 + t/t_m)^(-beta)
      3: M2b - Field-dependent Hall decay dB/dt = -f_B B^(1 + alpha_B)
      4: M3a - Universal superconducting core floor B^2 = B_f^2 + (B0^2 - B_f^2) exp(-2t/tau_O)
               (adaptive: stars with B <= B_f remain constant)
      5: M3b - Proportional persistent core fraction f_c:
               B(t)^2 = B0^2 [f_c^2 + (1 - f_c^2) exp(-2t/tau_O)]
  - Exact singularity-free Liouville pushforward density n(ln P, ln Pdot, alpha)
    using the exact change-of-variable cancellation:
      * k2 = 1: J_tot dt = tau_ch * [(1 + sin^2 a)/(sin a cos a)] * [J_B / (dT/dt)] d(alpha_0)
      * k2 = 0: J_tot dt = tau_ch * [J_B / (dT/dt)] d(ln P_0)
  - Conditional kinematic-age likelihood p(t_kin_obs | P, Pdot, alpha_obs, theta)
    retaining the true-angle TM98 beaming factor f_TM98(P, alpha) inside both
    alpha-integrals over obliquity measurement errors while canceling all purely
    (P, Pdot)-dependent visibility factors identically.
"""

import numpy as np
from numba import njit, prange

YR_S = 3.15576e7
C_LIGHT = 2.99792458e10
KAPPA_FF = (4.0 * np.pi**2 * (1.0e6) ** 6) / (1.0e45 * C_LIGHT**3)  # 1.464651513e-39 s / G^2
B_EFF_COEF = 3.2e19  # Canonical ATNF B_eff = 3.2e19 * sqrt(P * Pdot)
INV_SQRT2PI = 1.0 / np.sqrt(2.0 * np.pi)
LN10 = np.log(10.0)
INV_LN10 = 1.0 / LN10


@njit(cache=True)
def g_func(x):
    """Philippov (k0=k1=k2=1) obliquity integral g(x) = 1/x + ln(x), strictly decreasing on (0, 1]."""
    return 1.0 / x + np.log(x)


@njit(cache=True)
def invert_g_func(y):
    """Invert g(x) = 1/x + ln(x) = y for x in (0, 1] given y >= 1.0 to <1e-14."""
    if y <= 1.0:
        return 1.0
    if y > 1.0e12:
        return 1.0 / y
    # Accurate safeguarded initial guess across ALL y > 1 (no jump at y = 1.5!)
    if y < 1.35:
        x = max(0.3, 1.0 - np.sqrt(2.0 * (y - 1.0)))
    elif y < 5.0:
        x = 1.0 / (y + np.log(y) + 0.35)
    else:
        x = 1.0 / (y + np.log(y))
    x_lo = 1.0 / (y + max(0.0, np.log(y)) + 2.0)
    x_hi = min(1.0, 1.0 / max(1.0, y - 0.5))
    if x <= x_lo or x >= x_hi:
        x = 0.5 * (x_lo + x_hi)
    for _ in range(40):
        f = 1.0 / x + np.log(x) - y
        if abs(f) <= 1.0e-13 * y:
            break
        # g(x) is strictly decreasing: f > 0 => x too small; f < 0 => x too large
        if f > 0.0:
            x_lo = x
        else:
            x_hi = x
        df = -1.0 / (x * x) + 1.0 / x
        if abs(df) < 1.0e-30:
            x_new = 0.5 * (x_lo + x_hi)
        else:
            x_new = x - f / df
            if x_new <= x_lo or x_new >= x_hi:
                x_new = 0.5 * (x_lo + x_hi)
        dx = abs(x_new - x)
        x = x_new
        if dx <= 1.0e-14 * x:
            break
    return x


@njit(cache=True)
def theta_max_philippov(x):
    """Exact backward-consistency ceiling theta_max(x) = T(t) / tau_ch <= 1 for k0=k1=k2=1."""
    if x >= 1.0 - 1.0e-10 or x <= 1.0e-12:
        return 1.0
    return (x * (1.0 + x) / ((1.0 - x) ** 2)) * (1.0 / x + np.log(x) - 1.0)


@njit(cache=True)
def effective_age_and_B0(model_id, B_now, t_yr, p1, p2):
    """
    Forward-time-to-fluence map given present field B_now (G) and true age t_yr (yr).
    Returns (feasible, T_yr, B0_G, J_B).
    """
    if t_yr <= 0.0:
        return True, 0.0, B_now, 1.0

    if model_id == 0:
        return True, t_yr, B_now, 1.0

    elif model_id == 1:
        tau_O = p1
        x = 2.0 * t_yr / tau_O
        if x > 50.0:
            return False, 1.0e30, 1.0e30, 1.0
        B0 = B_now * np.exp(0.5 * x)
        T_yr = 0.5 * tau_O * np.expm1(x)
        return True, T_yr, B0, 1.0

    elif model_id == 2:
        beta = p1
        t_m = p2
        u = 1.0 + t_yr / t_m
        B0 = B_now * (u ** beta)
        if abs(beta - 0.5) < 1.0e-6:
            T_yr = t_m * u * np.log(u)
        else:
            T_yr = t_m * (u - (u ** (2.0 * beta))) / (1.0 - 2.0 * beta)
        return True, T_yr, B0, 1.0

    elif model_id == 3:
        alpha_B = p1
        tau_H12 = p2
        if alpha_B <= 1.0e-5:
            x = 2.0 * t_yr / tau_H12
            if x > 50.0:
                return False, 1.0e30, 1.0e30, 1.0
            return True, 0.5 * tau_H12 * np.expm1(x), B_now * np.exp(0.5 * x), 1.0
        eta = alpha_B * ((B_now / 1.0e12) ** alpha_B) * (t_yr / tau_H12)
        if eta >= 1.0 - 1.0e-11:
            return False, 1.0e30, 1.0e30, 1.0
        om = 1.0 - eta
        B0 = B_now * (om ** (-1.0 / alpha_B))
        if abs(alpha_B - 2.0) < 1.0e-5:
            T_yr = -(t_yr / eta) * np.log(om)
        else:
            q = 2.0 / alpha_B - 1.0
            T_yr = (t_yr / eta) * ((om ** (-q)) - 1.0) / q
        return True, T_yr, B0, 1.0 / om

    elif model_id == 4:
        # M3a: Universal core floor B_f (adaptive: B_now <= B_f stays constant)
        tau_O = p1
        B_f = p2
        if B_now <= B_f:
            return True, t_yr, B_now, 1.0
        fc2 = (B_f / B_now) ** 2
        x = 2.0 * t_yr / tau_O
        if x > 50.0:
            return False, 1.0e30, 1.0e30, 1.0
        ex = np.exp(x)
        r_inv = fc2 + (1.0 - fc2) * ex
        B0 = B_now * np.sqrt(r_inv)
        T_yr = fc2 * t_yr + (1.0 - fc2) * 0.5 * tau_O * np.expm1(x)
        J_B = ex / r_inv
        return True, T_yr, B0, J_B

    elif model_id == 5:
        # M3b: Proportional persistent core fraction f_c in [0, 1]
        tau_O = p1
        fc = p2
        if fc >= 1.0 - 1.0e-8:
            return True, t_yr, B_now, 1.0
        if fc <= 1.0e-8:
            x = 2.0 * t_yr / tau_O
            if x > 50.0:
                return False, 1.0e30, 1.0e30, 1.0
            return True, 0.5 * tau_O * np.expm1(x), B_now * np.exp(0.5 * x), 1.0
        a = fc * fc
        b = 1.0 - a
        x = 2.0 * t_yr / tau_O
        emx = np.exp(-x) if x < 100.0 else 0.0
        r = a + b * emx
        B0 = B_now / np.sqrt(r)
        T_yr = (a * t_yr + b * 0.5 * tau_O * (1.0 - emx)) / r
        return True, T_yr, B0, 1.0

    return False, 1.0e30, 1.0e30, 1.0


@njit(cache=True)
def invert_fluence_T(model_id, B_now, T_yr, p1, p2):
    """
    Exact inverse map from magnetic fluence T_yr > 0 at present field B_now (G)
    to (feasible, t_yr, B0_G, J_B_over_dTdt), where J_B_over_dTdt = J_B(B, t) / (dT/dt|_B).
    """
    if T_yr <= 0.0:
        return True, 0.0, B_now, 1.0

    if model_id == 0:
        return True, T_yr, B_now, 1.0

    elif model_id == 1:
        tau_O = p1
        y = 2.0 * T_yr / tau_O
        t_yr = 0.5 * tau_O * np.log1p(y)
        B0 = B_now * np.sqrt(1.0 + y)
        return True, t_yr, B0, 1.0 / (1.0 + y)

    elif model_id == 2:
        # M2a: T/t_m = F(u) = (u - u^(2*beta)) / (1 - 2*beta), u = 1 + t/t_m >= 1
        beta = p1
        t_m = p2
        if beta <= 1.0e-8:
            return True, T_yr, B_now, 1.0
        y = T_yr / t_m
        # Solve F(exp(s)) = y for s = ln(u) > 0 via safeguarded Newton on ln F(exp(s)) - ln y
        ly = np.log(y)
        # Bracket in s
        if abs(beta - 0.5) < 1.0e-6:
            # F(u) = u ln u = s e^s
            s = np.log1p(y) if y < 2.0 else max(0.5, ly - np.log(max(ly, 1.0)))
            s_lo = 0.0
            s_hi = max(2.0, ly + 2.0)
            for _ in range(40):
                u = np.exp(s)
                F = u * s
                dF_ds = u * (s + 1.0)
                err = np.log(F) - ly
                if abs(err) < 1.0e-13:
                    break
                if err < 0.0:
                    s_lo = s
                else:
                    s_hi = s
                ds = -err * F / dF_ds
                s_new = s + ds
                if s_new <= s_lo or s_new >= s_hi:
                    s_new = 0.5 * (s_lo + s_hi)
                s = s_new
            u = np.exp(s)
            dTdt = 1.0 + s
        else:
            om2b = 1.0 - 2.0 * beta
            # Initial guess
            if y < 0.5:
                s = np.log1p(y / (1.0 + beta * y))
            elif om2b > 0.0:
                s = np.log1p(om2b * y)
            else:
                s = np.log1p((-om2b) * y) / (2.0 * beta)
            s = max(s, 1.0e-12)
            # Establish strict upper bracket
            s_lo = 0.0
            s_hi = max(s * 2.0 + 1.0, 2.0)
            for _ in range(30):
                uh = np.exp(s_hi)
                Fh = (uh - (uh ** (2.0 * beta))) / om2b
                if Fh >= y:
                    break
                s_hi *= 2.0
            for _ in range(50):
                u = np.exp(s)
                u2b = u ** (2.0 * beta)
                F = (u - u2b) / om2b
                if F <= 0.0:
                    s = 0.5 * (s_lo + s_hi)
                    continue
                dF_ds = (u - 2.0 * beta * u2b) / om2b
                err = np.log(F) - ly
                if abs(err) < 1.0e-13:
                    break
                if err < 0.0:
                    s_lo = s
                else:
                    s_hi = s
                ds = -err * F / dF_ds
                s_new = s + ds
                if s_new <= s_lo or s_new >= s_hi:
                    s_new = 0.5 * (s_lo + s_hi)
                s = s_new
            u = np.exp(s)
            dTdt = (1.0 - 2.0 * beta * (u ** (2.0 * beta - 1.0))) / om2b

        t_yr = t_m * (u - 1.0)
        B0 = B_now * (u ** beta)
        return True, t_yr, B0, 1.0 / dTdt

    elif model_id == 3:
        # M2b: Field-dep Hall decay
        alpha_B = p1
        tau_H12 = p2
        if alpha_B <= 1.0e-5:
            y = 2.0 * T_yr / tau_H12
            return True, 0.5 * tau_H12 * np.log1p(y), B_now * np.sqrt(1.0 + y), 1.0 / (1.0 + y)
        c = alpha_B * ((B_now / 1.0e12) ** alpha_B) / tau_H12
        q = 2.0 / alpha_B - 1.0
        if abs(q) < 1.0e-5:
            cT = c * T_yr
            if cT > 60.0:
                return False, 1.0e30, 1.0e30, 0.0
            t_yr = -np.expm1(-cT) / c
            B0 = B_now * np.exp(0.5 * cT)
            return True, t_yr, B0, 1.0
        arg = 1.0 + q * c * T_yr
        if arg <= 1.0e-30:
            return False, 1.0e30, 1.0e30, 0.0
        om = arg ** (-1.0 / q)  # 1 - eta in (0, 1)
        t_yr = (1.0 - om) / c
        B0 = B_now * (om ** (-1.0 / alpha_B))
        ratio = 1.0 / arg  # = (1 - eta)^q = J_B / dTdt
        return True, t_yr, B0, ratio

    elif model_id == 4:
        # M3a: Universal floor B_f (adaptive)
        tau_O = p1
        B_f = p2
        if B_now <= B_f:
            return True, T_yr, B_now, 1.0
        fc2 = (B_f / B_now) ** 2
        om_fc2 = 1.0 - fc2
        y = 2.0 * T_yr / tau_O
        # Solve fc2 * x + om_fc2 * (exp(x) - 1) = y, strictly convex increasing
        x_lo = 0.0
        x_hi = min(y / fc2, np.log1p(y / om_fc2))
        x = 0.5 * x_hi
        if y < 0.1:
            x = y
        else:
            x = x_hi * 0.9
        for _ in range(40):
            if x > 60.0:
                x = 60.0
            ex = np.exp(x)
            f = fc2 * x + om_fc2 * np.expm1(x) - y
            if abs(f) <= 1.0e-13 * max(1.0, y):
                break
            if f < 0.0:
                x_lo = x
            else:
                x_hi = x
            df = fc2 + om_fc2 * ex
            x_new = x - f / df
            if x_new <= x_lo or x_new >= x_hi:
                x_new = 0.5 * (x_lo + x_hi)
            x = x_new
        ex = np.exp(x)
        r_inv = fc2 + om_fc2 * ex
        t_yr = 0.5 * tau_O * x
        B0 = B_now * np.sqrt(r_inv)
        ratio = ex / (r_inv * r_inv)  # J_B / dTdt
        return True, t_yr, B0, ratio

    elif model_id == 5:
        # M3b: Proportional persistent core fraction f_c in [0, 1]
        tau_O = p1
        fc = p2
        if fc >= 1.0 - 1.0e-8:
            return True, T_yr, B_now, 1.0
        if fc <= 1.0e-8:
            y = 2.0 * T_yr / tau_O
            return True, 0.5 * tau_O * np.log1p(y), B_now * np.sqrt(1.0 + y), 1.0 / (1.0 + y)
        a = fc * fc
        b = 1.0 - a
        y = 2.0 * T_yr / tau_O
        # Solve F(x) = a*x - a*y + b - b*(1+y)*exp(-x) = 0 on exact bracket (ln(1+y), y)
        x_lo = np.log1p(y)
        x_hi = y
        x = 0.5 * (x_lo + x_hi)
        if x_hi - x_lo > 1.0e-14:
            for _ in range(40):
                emx = np.exp(-x) if x < 100.0 else 0.0
                F = a * (x - y) + b * (1.0 - (1.0 + y) * emx)
                if abs(F) <= 1.0e-13 * max(1.0, a * y + b):
                    break
                if F < 0.0:
                    x_lo = x
                else:
                    x_hi = x
                dF = a + b * (1.0 + y) * emx
                x_new = x - F / dF
                if x_new <= x_lo or x_new >= x_hi:
                    x_new = 0.5 * (x_lo + x_hi)
                x = x_new
        emx = np.exp(-x) if x < 100.0 else 0.0
        r = a + b * emx
        t_yr = 0.5 * tau_O * x
        B0 = B_now / np.sqrt(r)
        dTdt = 1.0 + y * b * emx / r
        return True, t_yr, B0, 1.0 / dTdt

    return False, 1.0e30, 1.0e30, 0.0


@njit(cache=True)
def prior_alpha0(alpha0, alpha_prior_id):
    """
    Normalized initial obliquity PDF on [0, pi/2]:
      0 (A1): Isotropic p(a0) = sin(a0)
      1 (A2): Tokareva & Biryukov (2611.38210)-motivated non-isotropic suppressing a0 > 70 deg:
              p(a0) = sin(2 * a0) = 2 sin(a0) cos(a0), peaks at 45 deg, vanishes at 90 deg, int_0^{pi/2} = 1.
      2 (A2_trunc): Hard-truncated isotropic on [0, 67.5 deg]: sin(a0) / (1 - cos(67.5 deg)).
    """
    if alpha_prior_id == 0:
        return np.sin(alpha0)
    elif alpha_prior_id == 1:
        return 2.0 * np.sin(alpha0) * np.cos(alpha0)
    else:
        a_cut = 1.1780972450961724  # 67.5 deg in rad
        if alpha0 > a_cut:
            return 0.0
        return np.sin(alpha0) / (1.0 - np.cos(a_cut))


@njit(cache=True)
def beam_fraction_tm98(P, alpha):
    """
    Exact circular-cone geometric beaming probability (Emmering & Chevalier 1989;
    Tauris & Manchester 1998) with half-opening angle rho(P) = 5.4 deg * P^(-1/2).
    """
    rho = 0.09424777960769379 / np.sqrt(P)  # 5.4 deg in rad
    if rho > 0.5 * np.pi:
        rho = 0.5 * np.pi
    lo = alpha - rho
    if lo < 0.0:
        lo = 0.0
    hi = alpha + rho
    if hi > 0.5 * np.pi:
        hi = 0.5 * np.pi
    return np.cos(lo) - np.cos(hi)


@njit(cache=True)
def density_at_P_Pdot_alpha(
    P, Pdot, alpha,
    model_id, p1, p2,
    mu_logP0, sig_logP0, mu_logB0, sig_logB0,
    alpha_prior_id, k2_align, t_max_yr,
    gl_x, gl_w
):
    """
    Exact stationary phase-space density n(ln P, ln Pdot, alpha) [yr] via singularity-free
    Gauss-Legendre quadrature over the exact transformed birth variable!

    Coordinates:
      - k2_align == 1: integrate over u = -ln(cos(alpha_0)) in [u_lo, u_hi],
        d(alpha_0) = cot(alpha_0) du.
        For each u, P_0 = P * (sin a / cos^2 a) * (cos^2 a_0 / sin a_0),
        T = tau_ch * [x(1+x)/(1-x)^2] * (g(x) - g(x_0)).
      - k2_align == 0: integrate over s = log10(P_0) in [s_lo, s_hi],
        d(ln P_0) = ln(10) ds.
        For each s, T = tau_ch * (1 - (P_0/P)^2).

    Domain restriction: intersects birth-prior 6.5-sigma support in log10(P_0) with
    physical bounds (alpha_0 > alpha for k2=1; P_0 < P for k2=0), so quadrature
    concentrates 100% of nodes on the nonzero integrand even for P_0/P = 1e-4!
    """
    sa = np.sin(alpha)
    ca = np.cos(alpha)
    x = sa * sa
    if x <= 1.0e-12 or x >= 1.0 - 1.0e-12:
        return 0.0

    B_now = np.sqrt(P * Pdot / (KAPPA_FF * (1.0 + x)))
    tau_ch_yr = P / (2.0 * Pdot * YR_S)
    inv_ln10_sq = 1.0 / (LN10 * LN10)
    norm_P = INV_SQRT2PI / sig_logP0
    norm_B = INV_SQRT2PI / sig_logB0
    lp0_min_supp = max(-4.5, mu_logP0 - 6.5 * sig_logP0)
    lp0_max_supp = min(1.5, mu_logP0 + 6.5 * sig_logP0)

    if k2_align == 0:
        s_lo = lp0_min_supp
        s_hi = min(lp0_max_supp, np.log10(P) - 1.0e-12)
        if s_hi <= s_lo:
            return 0.0
        pa0 = prior_alpha0(alpha, alpha_prior_id)
        if pa0 <= 0.0:
            return 0.0
        half = 0.5 * (s_hi - s_lo)
        mid = 0.5 * (s_hi + s_lo)
        acc = 0.0
        for k in range(gl_x.shape[0]):
            lp0 = mid + half * gl_x[k]
            P0 = 10.0 ** lp0
            frac = 1.0 - (P0 / P) ** 2
            if frac <= 0.0:
                continue
            T_yr = tau_ch_yr * frac
            feas, t_yr, B0, ratio = invert_fluence_T(model_id, B_now, T_yr, p1, p2)
            if (not feas) or t_yr > t_max_yr or B0 <= 0.0:
                continue
            lb0 = np.log10(B0)
            zb = (lb0 - mu_logB0) / sig_logB0
            if abs(zb) > 8.0:
                continue
            zp = (lp0 - mu_logP0) / sig_logP0
            pi_PB = (norm_P * np.exp(-0.5 * zp * zp)) * (norm_B * np.exp(-0.5 * zb * zb)) * inv_ln10_sq
            acc += gl_w[k] * ratio * pi_PB
        return tau_ch_yr * pa0 * (LN10 * half * acc)

    # k2_align == 1 (exact Philippov force-free alignment)
    # Map log10(P0) support bounds to u = -ln(cos(alpha_0)) >= u_min = -ln(cos(alpha))!
    # Since P0 = K_a * cos^2(a0) / sin(a0) with K_a = P * sin(a) / cos^2(a):
    #   As a0 -> pi/2 (u -> inf): sin(a0) -> 1, so cos^2(a0) ~ P0 / K_a => u ~ 0.5 * ln(K_a / P0).
    #   Also exact invert K_a * (1 - s^2)/s = P0 => s = (-q + sqrt(q^2 + 4))/2 where q = P0 / K_a!
    K_a = P * sa / (ca * ca)
    u_alpha = -np.log(ca)

    # Lower bound on u (largest P0 <= min(P, 10^lp0_max_supp)):
    P0_hi = 10.0 ** lp0_max_supp
    if P0_hi >= P:
        u_lo = u_alpha
    else:
        q_hi = P0_hi / K_a
        s_lo_val = 0.5 * (-q_hi + np.sqrt(q_hi * q_hi + 4.0))
        c2_hi = max(1.0e-30, 1.0 - s_lo_val * s_lo_val)
        u_lo = max(u_alpha, -0.5 * np.log(c2_hi))

    # Upper bound on u (smallest P0 = 10^lp0_min_supp):
    P0_lo = 10.0 ** lp0_min_supp
    q_lo = P0_lo / K_a
    s_hi_val = 0.5 * (-q_lo + np.sqrt(q_lo * q_lo + 4.0))
    c2_lo = max(1.0e-30, 1.0 - s_hi_val * s_hi_val)
    u_hi = -0.5 * np.log(c2_lo)
    # Also respect hard truncation for A2_trunc (a0 <= 67.5 deg)
    if alpha_prior_id == 2:
        u_cut = -np.log(np.cos(1.1780972450961724))
        if u_hi > u_cut:
            u_hi = u_cut

    if u_hi <= u_lo + 1.0e-14:
        return 0.0

    # Also tighten u_hi using exact t <= t_max_yr bound!
    # Max fluence allowed by t <= t_max_yr is T_lim = T(B_now, t_max_yr).
    feas_lim, T_lim, _, _ = effective_age_and_B0(model_id, B_now, t_max_yr, p1, p2)
    pref_T = tau_ch_yr * x * (1.0 + x) / ((1.0 - x) ** 2)
    gx = g_func(x)
    if feas_lim and T_lim < 1.0e29:
        y0_lim = gx - T_lim / pref_T
        if y0_lim > 1.0:
            x0_lim = invert_g_func(y0_lim)
            if x0_lim < 1.0 - 1.0e-15:
                u_tlim = -0.5 * np.log(max(1.0e-30, 1.0 - x0_lim))
                if u_tlim < u_hi:
                    u_hi = u_tlim
    if u_hi <= u_lo + 1.0e-14:
        return 0.0

    half = 0.5 * (u_hi - u_lo)
    mid = 0.5 * (u_hi + u_lo)
    acc = 0.0
    for k in range(gl_x.shape[0]):
        u = mid + half * gl_x[k]
        ca0 = np.exp(-u)
        ca0_2 = ca0 * ca0
        x0 = 1.0 - ca0_2
        if x0 <= x or x0 >= 1.0:
            continue
        sa0 = np.sqrt(x0)
        if alpha_prior_id == 0:
            pa0 = sa0
        elif alpha_prior_id == 1:
            pa0 = 2.0 * sa0 * ca0
        else:
            if ca0 < 0.3826834323650898:  # cos(67.5 deg)
                continue
            pa0 = sa0 / 0.6173165676349102
        P0 = K_a * ca0_2 / sa0
        lp0 = np.log(P0) * INV_LN10
        zp = (lp0 - mu_logP0) / sig_logP0
        if abs(zp) > 8.0:
            continue

        # Exact fluence T_yr corresponding to a0
        dg = gx - (1.0 / x0 + np.log(x0))
        if dg <= 0.0:
            continue
        T_yr = pref_T * dg
        feas, t_yr, B0, ratio = invert_fluence_T(model_id, B_now, T_yr, p1, p2)
        if (not feas) or t_yr > t_max_yr * (1.0 + 1.0e-9) or B0 <= 0.0:
            continue
        lb0 = np.log(B0) * INV_LN10
        zb = (lb0 - mu_logB0) / sig_logB0
        if abs(zb) > 8.0:
            continue
        pi_PB = (norm_P * np.exp(-0.5 * zp * zp)) * (norm_B * np.exp(-0.5 * zb * zb)) * inv_ln10_sq
        # d(alpha_0) = (ca0 / sa0) du
        acc += gl_w[k] * ratio * pi_PB * pa0 * (ca0 / sa0)

    return tau_ch_yr * ((1.0 + x) / (sa * ca)) * (half * acc)


@njit(parallel=True, cache=True)
def conditional_kinematic_loglike(
    P_arr, Pdot_arr, alpha_rad_arr,
    logt_mean, logt_lo, logt_hi,
    model_id, p1, p2,
    mu_logP0, sig_logP0, mu_logB0, sig_logB0,
    alpha_prior_id, k2_align, t_max_yr,
    sigma_alpha_rad, eps_outlier,
    gh_x, gh_w, gl_x, gl_w,
    use_beam_factor=True
):
    """
    Conditional kinematic-age log-likelihood:
      L_i = [ int da p(a_obs|a) f_beam(P_i, a) int dt p_obs(t_kin_i | t) n(ln P_i, ln Pdot_i, a | t) ]
            / [ int da p(a_obs|a) f_beam(P_i, a) int dt n(ln P_i, ln Pdot_i, a | t) ]
    evaluated via Gauss-Hermite quadrature in alpha x singularity-free Gauss-Legendre in u = -ln(cos a0).
    Returns (lnL_per_psr, mean_logt_pred).
    Notes:
      - For any separable present-day radio visibility W_vis(P, Pdot, alpha) = W_{P,Pdot}(P, Pdot) * f_beam(P, alpha),
        the (P, Pdot)-dependent visibility factor W_{P,Pdot} (luminosity scaling, flux thresholds, death valley)
        cancels identically between numerator and denominator.
      - Because f_beam(P, alpha) = beam_fraction_tm98(P, alpha) depends on the true obliquity alpha, it does NOT
        cancel when marginalizing over sigma_alpha > 0 (it cancels identically only in the sigma_alpha -> 0 limit);
        setting use_beam_factor=True (default) retains f_TM98(P, alpha) in both numerator and denominator, while
        use_beam_factor=False evaluates the beam-omitted approximation for sensitivity comparison.
      - By Bayes' chain rule (assuming kinematic-age/obliquity measurement errors and sample selection introduce
        no additional t-dependence given (P, Pdot, alpha_obs)), this factorizes without double-counting into
        the Joint ATNF + Kinematic likelihood.
      - eps_outlier in [0, 0.1]: optional uniform contaminant on log10(t) in [4.0, 8.5] for Huber-like robustness.
    """
    N = P_arr.shape[0]
    lnL = np.zeros(N)
    mean_lt = np.zeros(N)
    inv_ln10_sq = 1.0 / (LN10 * LN10)
    norm_P = INV_SQRT2PI / sig_logP0
    norm_B = INV_SQRT2PI / sig_logB0
    lp0_min_supp = max(-4.5, mu_logP0 - 6.5 * sig_logP0)
    lp0_max_supp = min(1.5, mu_logP0 + 6.5 * sig_logP0)
    inv_sqrt_pi = 1.0 / np.sqrt(np.pi)
    unif_dens = 1.0 / 4.5  # uniform on log10(t) in [4.0, 8.5]

    for i in prange(N):
        P = P_arr[i]
        Pdot = Pdot_arr[i]
        a_obs = alpha_rad_arr[i]
        lt_m = logt_mean[i]
        lt_lo = logt_lo[i]
        lt_hi = logt_hi[i]
        sn_norm = np.sqrt(2.0 / np.pi) / (lt_hi + lt_lo)

        num = 0.0
        den = 0.0
        lt_num = 0.0

        for ia in range(gh_x.shape[0]):
            # Gauss-Hermite nodes for N(a_obs, sigma_alpha^2): a = a_obs + sqrt(2)*sigma*x_k
            a = a_obs + np.sqrt(2.0) * sigma_alpha_rad * gh_x[ia]
            if a <= 0.005 or a >= 0.5 * np.pi - 0.005:
                continue
            wa = gh_w[ia] * inv_sqrt_pi
            if use_beam_factor:
                wa = wa * beam_fraction_tm98(P, a)
                if wa <= 0.0:
                    continue

            sa = np.sin(a)
            ca = np.cos(a)
            x = sa * sa
            B_now = np.sqrt(P * Pdot / (KAPPA_FF * (1.0 + x)))
            tau_ch_yr = P / (2.0 * Pdot * YR_S)

            if k2_align == 0:
                s_lo = lp0_min_supp
                s_hi = min(lp0_max_supp, np.log10(P) - 1.0e-12)
                if s_hi <= s_lo:
                    continue
                pa0 = prior_alpha0(a, alpha_prior_id)
                if pa0 <= 0.0:
                    continue
                half = 0.5 * (s_hi - s_lo)
                mid = 0.5 * (s_hi + s_lo)
                pref = wa * tau_ch_yr * pa0 * LN10 * half
                for k in range(gl_x.shape[0]):
                    lp0 = mid + half * gl_x[k]
                    P0 = 10.0 ** lp0
                    frac = 1.0 - (P0 / P) ** 2
                    if frac <= 0.0:
                        continue
                    T_yr = tau_ch_yr * frac
                    feas, t_yr, B0, ratio = invert_fluence_T(model_id, B_now, T_yr, p1, p2)
                    if (not feas) or t_yr <= 1.0 or t_yr > t_max_yr or B0 <= 0.0:
                        continue
                    lb0 = np.log10(B0)
                    zb = (lb0 - mu_logB0) / sig_logB0
                    if abs(zb) > 8.0:
                        continue
                    zp = (lp0 - mu_logP0) / sig_logP0
                    w_pop = pref * gl_w[k] * ratio * (norm_P * np.exp(-0.5 * zp * zp)) * (norm_B * np.exp(-0.5 * zb * zb)) * inv_ln10_sq
                    lt = np.log10(t_yr)
                    sig_t = lt_hi if lt >= lt_m else lt_lo
                    zt = (lt - lt_m) / sig_t
                    p_sn = sn_norm * np.exp(-0.5 * zt * zt) if abs(zt) < 35.0 else 0.0
                    p_obs = (1.0 - eps_outlier) * p_sn + eps_outlier * unif_dens
                    den += w_pop
                    num += w_pop * p_obs
                    lt_num += w_pop * lt
            else:
                K_a = P * sa / (ca * ca)
                u_alpha = -np.log(ca)
                P0_hi = 10.0 ** lp0_max_supp
                if P0_hi >= P:
                    u_lo = u_alpha
                else:
                    q_hi = P0_hi / K_a
                    s_lo_val = 0.5 * (-q_hi + np.sqrt(q_hi * q_hi + 4.0))
                    c2_hi = max(1.0e-30, 1.0 - s_lo_val * s_lo_val)
                    u_lo = max(u_alpha, -0.5 * np.log(c2_hi))

                P0_lo = 10.0 ** lp0_min_supp
                q_lo = P0_lo / K_a
                s_hi_val = 0.5 * (-q_lo + np.sqrt(q_lo * q_lo + 4.0))
                c2_lo = max(1.0e-30, 1.0 - s_hi_val * s_hi_val)
                u_hi = -0.5 * np.log(c2_lo)
                if alpha_prior_id == 2:
                    u_cut = -np.log(np.cos(1.1780972450961724))
                    if u_hi > u_cut:
                        u_hi = u_cut
                feas_lim, T_lim, _, _ = effective_age_and_B0(model_id, B_now, t_max_yr, p1, p2)
                pref_T = tau_ch_yr * x * (1.0 + x) / ((1.0 - x) ** 2)
                gx = g_func(x)
                if feas_lim and T_lim < 1.0e29:
                    y0_lim = gx - T_lim / pref_T
                    if y0_lim > 1.0:
                        x0_lim = invert_g_func(y0_lim)
                        if x0_lim < 1.0 - 1.0e-15:
                            u_tlim = -0.5 * np.log(max(1.0e-30, 1.0 - x0_lim))
                            if u_tlim < u_hi:
                                u_hi = u_tlim
                if u_hi <= u_lo + 1.0e-14:
                    continue

                half = 0.5 * (u_hi - u_lo)
                mid = 0.5 * (u_hi + u_lo)
                pref = wa * tau_ch_yr * ((1.0 + x) / (sa * ca)) * half
                for k in range(gl_x.shape[0]):
                    u = mid + half * gl_x[k]
                    ca0 = np.exp(-u)
                    ca0_2 = ca0 * ca0
                    x0 = 1.0 - ca0_2
                    if x0 <= x or x0 >= 1.0:
                        continue
                    sa0 = np.sqrt(x0)
                    a0 = np.arccos(ca0)
                    pa0 = prior_alpha0(a0, alpha_prior_id)
                    if pa0 <= 0.0:
                        continue
                    P0 = K_a * ca0_2 / sa0
                    lp0 = np.log10(P0)
                    zp = (lp0 - mu_logP0) / sig_logP0
                    if abs(zp) > 8.0:
                        continue
                    dg = gx - (1.0 / x0 + np.log(x0))
                    if dg <= 0.0:
                        continue
                    T_yr = pref_T * dg
                    feas, t_yr, B0, ratio = invert_fluence_T(model_id, B_now, T_yr, p1, p2)
                    if (not feas) or t_yr <= 1.0 or t_yr > t_max_yr * (1.0 + 1.0e-9) or B0 <= 0.0:
                        continue
                    lb0 = np.log10(B0)
                    zb = (lb0 - mu_logB0) / sig_logB0
                    if abs(zb) > 8.0:
                        continue
                    w_pop = pref * gl_w[k] * ratio * (norm_P * np.exp(-0.5 * zp * zp)) * (norm_B * np.exp(-0.5 * zb * zb)) * inv_ln10_sq * pa0 * (ca0 / sa0)
                    lt = np.log10(t_yr)
                    sig_t = lt_hi if lt >= lt_m else lt_lo
                    zt = (lt - lt_m) / sig_t
                    p_sn = sn_norm * np.exp(-0.5 * zt * zt) if abs(zt) < 35.0 else 0.0
                    p_obs = (1.0 - eps_outlier) * p_sn + eps_outlier * unif_dens
                    den += w_pop
                    num += w_pop * p_obs
                    lt_num += w_pop * lt

        if den <= 1.0e-300:
            lnL[i] = -100.0
            mean_lt[i] = np.nan
        else:
            val = num / den
            lnL[i] = np.log(max(val, 1.0e-40))
            mean_lt[i] = lt_num / den

    return lnL, mean_lt
