#!/usr/bin/env python3
"""
theory.py: Analytical & numerical nonlocal constitutive theory for kinetic-bond soft glassy materials.

Implements:
  1. Homogeneous constitutive flow curve sigma_hom(gdot) and parameter fitting (HB + kinetic bond stress).
  2. Exact finite-size linear stability threshold L_c(gdot; p0, lam, D_eff) and finite-size phase diagram.
  3. Exact steady-state Hamiltonian reduction & generalized Maxwell equal-area stress selection sigma*
     for arbitrary state-dependent structural diffusivity D_alpha(gdot) = D0 + D1 * gdot,
     including the exact closed-form arrested-flowing limit k_minus = 0 (p0 = 1).
  4. Full 1D spatially resolved nonlocal PDE solver combining structural diffusion D_alpha(gdot)
     and mechanical/fluidity nonlocality (KEP cooperativity xi_mech) to compute steady-state
     coexistence profiles gdot(y), alpha(y), selected stress sigma*, and lever rule.
"""

import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.integrate import quad


def sigma_hom(gdot, sY, K, n, G, ba, bs, kp, km):
    """Steady homogeneous flow curve sigma_hom(gdot) = sY + K*gdot^n + sigma_k(gdot)."""
    g = np.asarray(gdot, dtype=float)
    lam = kp + km
    if lam <= 0.0:
        return sY + K * np.power(np.maximum(g, 0.0), n)
    p0 = kp / lam
    gt = g / lam
    sk = np.where(
        (km == 0.0) & (g == 0.0),
        G / bs,
        G * p0 * gt / ((1.0 + ba * gt) * ((1.0 - p0) + bs * gt)),
    )
    return sY + K * np.power(np.maximum(g, 0.0), n) + sk


def dsigma_hom_dgdot(gdot, sY, K, n, G, ba, bs, kp, km):
    """Exact derivative d(sigma_hom)/d(gdot)."""
    g = np.asarray(gdot, dtype=float)
    H = n * K * np.power(g, n - 1.0)
    lam = kp + km
    if lam <= 0.0:
        return H
    A = lam + ba * g
    B = km + bs * g
    dsk = G * kp * (lam * km - ba * bs * g * g) / (A * A * B * B)
    return H + dsk


def gdot_of_alpha(alpha, sigma, sY, K, n, G, bs, km):
    """
    Unique steady local shear rate Gamma(alpha; sigma) >= 0 satisfying
        sY + K * gdot^n + G * alpha * gdot / (km + bs * gdot) = sigma
    for fixed (alpha, sigma). Strictly decreasing in alpha.
    """
    if sigma <= sY:
        return 0.0
    if km == 0.0:
        excess = sigma - sY - (G / bs) * alpha
        if excess <= 0.0:
            return 0.0
        return (excess / K) ** (1.0 / n)
    # For km > 0, g(0+) = sY < sigma and g is strictly increasing -> unique root > 0
    # Upper bound: g_hi = ((sigma - sY)/K)^(1/n)
    g_hi = ((sigma - sY) / K) ** (1.0 / n)
    if alpha <= 0.0:
        return g_hi
    def f(g):
        return sY + K * (g ** n) + G * alpha * g / (km + bs * g) - sigma
    if f(g_hi) < 0.0:
        g_hi *= 2.0
    return brentq(f, 0.0, g_hi, xtol=1e-14, rtol=1e-13)


def reaction_R(alpha, sigma, sY, K, n, G, ba, bs, kp, km):
    """Local bond reaction rate R(alpha; sigma) = kp*(1 - alpha) - (km + ba*Gamma(alpha; sigma))*alpha."""
    g = gdot_of_alpha(alpha, sigma, sY, K, n, G, bs, km)
    return kp * (1.0 - alpha) - (km + ba * g) * alpha


def fixed_points_alpha(sigma, sY, K, n, G, ba, bs, kp, km):
    """Find all homogeneous steady-state roots alpha in [0, 1] at given stress sigma."""
    # Scan grid to bracket all roots
    if km == 0.0:
        ac = min(1.0, max(0.0, bs * (sigma - sY) / G))
        grid = np.unique(np.concatenate([np.linspace(0.0, max(1e-9, ac), 400), [ac, 1.0]]))
    else:
        grid = np.linspace(0.0, 1.0, 600)
    vals = np.array([reaction_R(a, sigma, sY, K, n, G, ba, bs, kp, km) for a in grid])
    roots = []
    for i in range(len(grid) - 1):
        if vals[i] == 0.0:
            roots.append(grid[i])
        elif vals[i] * vals[i + 1] < 0.0:
            r = brentq(reaction_R, grid[i], grid[i + 1],
                       args=(sigma, sY, K, n, G, ba, bs, kp, km), xtol=1e-14)
            roots.append(r)
    if abs(vals[-1]) < 1e-14:
        roots.append(grid[-1])
    # Deduplicate
    clean = []
    for r in sorted(roots):
        if not clean or abs(r - clean[-1]) > 1e-8:
            clean.append(r)
    return clean


def spinodal_extrema(sY, K, n, G, ba, bs, kp, km):
    """Find (gdot_max, sigma_max) and (gdot_min, sigma_min) of the non-monotonic flow curve."""
    lam = kp + km
    if lam <= 0.0:
        return None
    # Scan log grid of gdot spanning tiny rates (needed when km=0, n<1 produces a low-gdot hump)
    gs = np.logspace(-12, 2, 3000) * lam
    gs = np.unique(np.concatenate([gs, np.logspace(-12, 1, 3000)]))
    ds = dsigma_hom_dgdot(gs, sY, K, n, G, ba, bs, kp, km)
    neg = np.where(ds < 0.0)[0]
    if len(neg) == 0:
        return None
    i0, i1 = neg[0], neg[-1]
    if i0 == 0:
        g_max = 0.0
        s_max = float(sigma_hom(0.0, sY, K, n, G, ba, bs, kp, km))
    else:
        g_max = brentq(dsigma_hom_dgdot, gs[i0 - 1], gs[i0],
                       args=(sY, K, n, G, ba, bs, kp, km), xtol=1e-15, rtol=1e-13)
        s_max = float(sigma_hom(g_max, sY, K, n, G, ba, bs, kp, km))
    g_min = brentq(dsigma_hom_dgdot, gs[i1], gs[min(len(gs) - 1, i1 + 1)],
                   args=(sY, K, n, G, ba, bs, kp, km), xtol=1e-15, rtol=1e-13)
    s_min = float(sigma_hom(g_min, sY, K, n, G, ba, bs, kp, km))
    return dict(g_max=g_max, s_max=s_max, g_min=g_min, s_min=s_min)


def equal_area_integral(sigma, sY, K, n, G, ba, bs, kp, km, D0=1.0, D1=0.0, nu=1.0):
    """
    Generalized Maxwell equal-area integral I(sigma):
        I(sigma) = int_{alpha_-}^{alpha_+} D_alpha(Gamma(a; sigma)) * R(a; sigma) da
    where D_alpha(g) = D0 + D1 * g^nu (nu=1.0 default; nu in (0, 1] supports sublinear MSD scaling).
    I(sigma*) = 0 selects the unique flat-interface coexistence stress sigma*.
    """
    roots = fixed_points_alpha(sigma, sY, K, n, G, ba, bs, kp, km)
    if len(roots) < 3:
        return np.nan, roots
    a_lo, a_mid, a_hi = roots[0], roots[1], roots[-1]

    def integrand(a):
        g = gdot_of_alpha(a, sigma, sY, K, n, G, bs, km)
        D = D0 + (D1 * (g ** nu) if g > 0.0 else 0.0)
        R = kp * (1.0 - a) - (km + ba * g) * a
        return D * R

    if km == 0.0 and sigma <= sY + G / bs:
        ac = min(1.0, max(0.0, bs * (sigma - sY) / G))
        # Split cleanly at the yielding cusp ac
        val1, _ = quad(integrand, a_lo, ac, epsabs=1e-14, epsrel=1e-12, limit=200)
        # Analytic arrested-band integral on [ac, 1]: Gamma = 0 => D = D0, R = kp*(1-a)
        val2 = 0.5 * D0 * kp * ((1.0 - ac) ** 2)
        return val1 + val2, roots
    else:
        val1, _ = quad(integrand, a_lo, a_mid, epsabs=1e-14, epsrel=1e-12, limit=200)
        val2, _ = quad(integrand, a_mid, a_hi, epsabs=1e-14, epsrel=1e-12, limit=200)
        return val1 + val2, roots


def select_stress_hamiltonian(sY, K, n, G, ba, bs, kp, km, D0=1.0, D1=0.0, nu=1.0):
    """Solve I(sigma*) = 0 for the exact coexistence stress sigma* and coexisting (alpha_-, alpha_+, gdot_+, gdot_-)."""
    ext = spinodal_extrema(sY, K, n, G, ba, bs, kp, km)
    if ext is None:
        return None
    ds = ext["s_max"] - ext["s_min"]
    # Scan log-spaced offsets from s_min to bracket root reliably even when sigma* is close to s_min
    fracs = np.concatenate([np.logspace(-10, -1, 40), np.linspace(0.15, 1.0 - 1e-8, 25)])
    vals = []
    for fr in fracs:
        s = ext["s_min"] + fr * ds
        v, _ = equal_area_integral(s, sY, K, n, G, ba, bs, kp, km, D0, D1, nu=nu)
        vals.append((s, v))
    s_star = None
    for (s1, v1), (s2, v2) in zip(vals[:-1], vals[1:]):
        if np.isfinite(v1) and np.isfinite(v2) and v1 * v2 <= 0.0:
            s_star = brentq(
                lambda s: equal_area_integral(s, sY, K, n, G, ba, bs, kp, km, D0, D1, nu=nu)[0],
                s1, s2, xtol=1e-13, rtol=1e-12,
            )
            break
    if s_star is None:
        return None
    roots = fixed_points_alpha(s_star, sY, K, n, G, ba, bs, kp, km)
    a_flow, a_mid, a_slow = roots[0], roots[1], roots[-1]
    g_flow = gdot_of_alpha(a_flow, s_star, sY, K, n, G, bs, km)
    g_slow = gdot_of_alpha(a_slow, s_star, sY, K, n, G, bs, km)
    return dict(
        sigma_star=s_star,
        sigma_min=ext["s_min"],
        sigma_max=ext["s_max"],
        gdot_min_curve=ext["g_min"],
        gdot_max_curve=ext["g_max"],
        alpha_flow=a_flow,
        alpha_slow=a_slow,
        gdot_flow=g_flow,
        gdot_slow=g_slow,
    )


def select_stress_km0_fast(sY, K, n, dG, ba, kp, D0=1.0, D1=0.0, nu=1.0):
    """
    Fast exact equal-area solver at k_- = 0 (p0 = 1) using change of variables a -> gdot,
    removing the (ac - a)^(1/n) endpoint cusp for rapid Monte Carlo uncertainty propagation.
    Valid when sigma* <= sY + dG (strictly arrested coexistence branch).
    """
    inv_n = 1.0 / n
    gs = np.logspace(-8, 0, 400)
    ds = n * K * (gs ** (n - 1.0)) - dG * (ba / kp) / ((1.0 + ba * gs / kp) ** 2)
    neg = np.where(ds < 0.0)[0]
    if len(neg) == 0:
        return None
    i1 = neg[-1]
    g_min = brentq(
        lambda g: n * K * (g ** (n - 1.0)) - dG * (ba / kp) / ((1.0 + ba * g / kp) ** 2),
        gs[i1], gs[min(len(gs) - 1, i1 + 1)], xtol=1e-14,
    )
    s_min = sY + K * (g_min ** n) + dG / (1.0 + ba * g_min / kp)
    s_max = sY + dG
    if s_min >= s_max:
        return None

    def I_of_s(sig):
        ac = min(1.0, max(0.0, (sig - sY) / dG))
        g_hi = ((sig - sY) / K) ** inv_n
        g_flow = brentq(lambda g: sY + K * (g ** n) + dG / (1.0 + ba * g / kp) - sig,
                        g_min, g_hi, xtol=1e-14)
        a_lo = 1.0 / (1.0 + ba * g_flow / kp)

        def integrand_u(u):
            # Substitute u = g^n => n * g^(n-1) dg = du (smooth bounded integrand at u = 0!)
            g = u ** inv_n if u > 0.0 else 0.0
            a = (sig - sY - K * u) / dG
            D = D0 + (D1 * (g ** nu) if g > 0.0 else 0.0)
            R = kp * (1.0 - a) - ba * g * a
            return D * R * (K / dG)

        val1, _ = quad(integrand_u, 0.0, g_flow ** n, epsabs=1e-14, epsrel=1e-12, limit=150)
        val2 = 0.5 * D0 * kp * ((1.0 - ac) ** 2)
        return val1 + val2, g_flow, a_lo

    s_lo = s_min + 1e-9 * (s_max - s_min)
    s_hi = s_max - 1e-9 * (s_max - s_min)
    v_lo = I_of_s(s_lo)[0]
    v_hi = I_of_s(s_hi)[0]
    if v_lo * v_hi > 0.0:
        return None
    s_star = brentq(lambda s: I_of_s(s)[0], s_lo, s_hi, xtol=1e-13)
    _, gf, af = I_of_s(s_star)
    return dict(sigma_star=s_star, sigma_min=s_min, sigma_max=s_max, gdot_flow=gf, alpha_flow=af)


def critical_length_Lc(gdot, sY, K, n, G, ba, bs, kp, km, D0=0.0, D1=0.2, xi_mech=0.0):
    """
    Exact finite-size linear instability threshold L_c(gdot) = 2*pi / q_c(gdot)
    including BOTH structural diffusivity D_eff = D0 + D1*gdot AND mechanical/fluidity
    cooperativity length xi_mech (via H(q) = H*(1 + xi_mech^2 * q^2)).

    Exact dispersion threshold det J(q_c) = 0:
      [(A + D_eff*q^2)*B + G*alpha*km*(A + D_eff*q^2)/(B*H(q))] - G*ba*alpha*gdot/H(q) = 0
    which simplifies to a quadratic in X = q_c^2:
      (B^2*H*D_eff*xi^2) * X^2
      + [B^2*H*(D_eff + A*xi^2) + G*alpha*km*D_eff] * X
      + A*B^2*(d sigma_hom / d gdot) = 0.
    Returns np.inf where d(sigma_hom)/d(gdot) >= 0.
    """
    g = np.asarray(gdot, dtype=float)
    scalar = (g.ndim == 0)
    g1 = np.atleast_1d(g)
    ds = dsigma_hom_dgdot(g1, sY, K, n, G, ba, bs, kp, km)
    lam = kp + km
    A = lam + ba * g1
    B = km + bs * g1
    H = n * K * np.power(g1, n - 1.0)
    alpha = kp / A
    D_eff = D0 + D1 * g1

    c2 = (B ** 2) * H * D_eff * (xi_mech ** 2)
    c1 = (B ** 2) * H * (D_eff + A * (xi_mech ** 2)) + G * alpha * km * D_eff
    c0 = A * (B ** 2) * ds  # negative when unstable

    qc2 = np.zeros_like(g1)
    mask = ds < 0.0
    if np.any(mask):
        mask_quad = mask & (c2 > 0.0)
        mask_lin = mask & (c2 <= 0.0)
        if np.any(mask_lin):
            qc2[mask_lin] = -c0[mask_lin] / c1[mask_lin]
        if np.any(mask_quad):
            disc = np.maximum(c1[mask_quad] ** 2 - 4.0 * c2[mask_quad] * c0[mask_quad], 0.0)
            qc2[mask_quad] = (-c1[mask_quad] + np.sqrt(disc)) / (2.0 * c2[mask_quad])
    Lc = np.where(qc2 > 0.0, 2.0 * np.pi / np.sqrt(np.maximum(qc2, 1e-300)), np.inf)
    return float(Lc[0]) if scalar else Lc


def solve_nonlocal_pde(
    Ly, ny, gbar, sY, K, n, G, ba, bs, kp, km,
    D0=0.0, D1=0.05, xi_mech=0.0,
    gamma_end=300.0, dt_frac=0.2, seeded=True,
):
    """
    Time-dependent 1D periodic nonlocal constitutive PDE solver on [0, Ly]:
      d_t alpha = kp*(1 - alpha) - (km + ba*gdot)*alpha + d_y (D_alpha(gdot) d_y alpha)
      d_t sigma_k = G*alpha*gdot - (km + bs*gdot)*sigma_k
      Mechanical balance with optional KEP-like cooperativity length xi_mech:
        If xi_mech == 0:  sigma = sY + K*gdot^n + sigma_k = const(y), <gdot> = gbar.
        If xi_mech > 0:   Fluidity diffusion (1 - xi_mech^2 d_y^2) gdot = gdot_loc(sigma - sigma_k),
                          where gdot_loc(s_eff) = ((s_eff - sY)_+ / K)^(1/n), and <gdot> = gbar.
    Returns steady-state (y, gdot(y), alpha(y), sigma_k(y), sigma_tot).
    """
    dy = Ly / ny
    y = (np.arange(ny) + 0.5) * dy
    lam = kp + km
    p0 = kp / lam if lam > 0 else 0.0

    # Initial condition
    if seeded:
        # Smooth single fluidized band around Ly/2
        w = 0.25 * Ly
        prof = 0.5 * (np.tanh((y - (0.5 * Ly - 0.5 * w)) / (0.05 * Ly))
                      - np.tanh((y - (0.5 * Ly + 0.5 * w)) / (0.05 * Ly)))
        alpha = p0 * (1.0 - 0.85 * prof)
        gdot = gbar * (0.1 + 3.6 * prof)
        gdot *= gbar / np.mean(gdot)
    else:
        alpha = np.full(ny, kp / (lam + ba * gbar)) * (1.0 + 0.05 * np.cos(2.0 * np.pi * y / Ly))
        gdot = np.full(ny, gbar)
    sk = G * alpha * gdot / np.maximum(km + bs * gdot, 1e-12)

    # Precompute periodic Laplacian operator for (I - xi_mech^2 d_y^2)^(-1) in Fourier space
    k_fft = 2.0 * np.pi * np.fft.rfftfreq(ny, d=dy)
    inv_helm = 1.0 / (1.0 + (xi_mech ** 2) * (k_fft ** 2))

    sig_guess = sY + K * (gbar ** n) + float(np.mean(sk))

    def solve_sigma_and_gdot(sk_arr, s_init):
        """Find uniform sigma such that spatial average <gdot> == gbar (fast safeguarded Newton)."""
        inv_n = 1.0 / n
        inv_K = 1.0 / K
        s_lo = float(np.min(sk_arr)) + sY
        s_hi = float(np.max(sk_arr)) + sY + K * ((gbar * 20.0) ** n) + 1e-5
        sig = min(max(s_init, s_lo + 1e-12), s_hi)
        for _ in range(15):
            ex = np.maximum(sig - sk_arr - sY, 0.0)
            gloc = np.power(ex * inv_K, inv_n)
            err = float(np.mean(gloc)) - gbar
            if abs(err) < 1e-12 * gbar:
                break
            if err < 0.0:
                s_lo = max(s_lo, sig)
            else:
                s_hi = min(s_hi, sig)
            # Derivative d(gloc)/dsig = (1/(n*K)) * (ex/K)^(1/n - 1)
            mask = ex > 0.0
            deriv = float(np.mean(np.where(mask, inv_n * inv_K * np.power(np.maximum(ex * inv_K, 1e-30), inv_n - 1.0), 0.0)))
            if deriv > 1e-15:
                s_new = sig - err / deriv
                if s_lo < s_new < s_hi:
                    sig = s_new
                else:
                    sig = 0.5 * (s_lo + s_hi)
            else:
                sig = 0.5 * (s_lo + s_hi)
        gloc = np.power(np.maximum(sig - sk_arr - sY, 0.0) * inv_K, inv_n)
        if xi_mech > 0.0:
            g_arr = np.fft.irfft(np.fft.rfft(gloc) * inv_helm, n=ny)
            g_arr = np.maximum(g_arr, 0.0)
            mg = float(np.mean(g_arr))
            if mg > 0.0:
                g_arr *= gbar / mg
        else:
            g_arr = gloc
        return sig, g_arr

    t_end = gamma_end / gbar
    t = 0.0
    sig = sig_guess
    max_steps = 200000
    for step in range(max_steps):
        if t >= t_end:
            break
        sig, gdot = solve_sigma_and_gdot(sk, sig)
        D_arr = D0 + D1 * gdot
        D_max = max(float(np.max(D_arr)), 1e-12)
        rate_max = max(lam + ba * float(np.max(gdot)), km + bs * float(np.max(gdot)), 1e-9)
        dt_diff = dt_frac * dy * dy / D_max
        dt_rxn = 0.15 / rate_max
        dt = min(dt_diff, dt_rxn, t_end - t)
        if dt <= 0.0:
            break

        # Conservative finite-volume flux for d_y(D(gdot) d_y alpha)
        D_half = 0.5 * (D_arr + np.roll(D_arr, -1))
        flux_r = D_half * (np.roll(alpha, -1) - alpha) / dy
        diff_term = (flux_r - np.roll(flux_r, 1)) / dy

        dalpha = kp * (1.0 - alpha) - (km + ba * gdot) * alpha + diff_term
        dsk = G * alpha * gdot - (km + bs * gdot) * sk

        alpha = np.clip(alpha + dt * dalpha, 0.0, 1.0)
        sk = np.maximum(sk + dt * dsk, 0.0)
        t += dt

    sig, gdot = solve_sigma_and_gdot(sk, sig)
    return dict(y=y, gdot=gdot, alpha=alpha, sk=sk, sigma=sig)


if __name__ == "__main__":
    # Quick analytical verification on Yao-Mari-Martens-like parameters + k_minus = 0 test
    sY, K, n = 0.0023, 0.11, 0.59
    G, ba, bs = 0.24, 0.092, 9.6
    kp, km = 4e-4, 0.0
    print("=== Test k_minus=0 (p0=1, arrested-flowing coexistence) ===")
    for label, D0, D1 in [("Model A (const D0=0.01)", 0.01, 0.0), ("Model B (shear D1=1.0)", 0.0, 1.0)]:
        res = select_stress_hamiltonian(sY, K, n, G, ba, bs, kp, km, D0=D0, D1=D1)
        print(f"{label}: sigma*={res['sigma_star']:.6f} (range [{res['sigma_min']:.6f}, {res['sigma_max']:.6f}]), "
              f"gdot_flow={res['gdot_flow']:.5e}, gdot_slow={res['gdot_slow']:.5e}, a_flow={res['alpha_flow']:.4f}, a_slow={res['alpha_slow']:.4f}")
    # Cross-check PDE vs Hamiltonian exact integral for Model A and Model B
    for label, D0, D1 in [("PDE Model A", 0.01, 0.0), ("PDE Model B", 0.0, 1.0), ("PDE Model B+KEP(xi=3)", 0.0, 1.0)]:
        xi = 3.0 if "KEP" in label else 0.0
        pde = solve_nonlocal_pde(200.0, 200, 2e-3, sY, K, n, G, ba, bs, kp, km, D0=D0, D1=D1, xi_mech=xi, gamma_end=200.0)
        print(f"{label}: sigma_pde={pde['sigma']:.6f}, gdot_max={pde['gdot'].max():.5e}, gdot_min={pde['gdot'].min():.5e}, "
              f"a_min={pde['alpha'].min():.4f}, a_max={pde['alpha'].max():.4f}")
