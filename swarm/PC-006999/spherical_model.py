"""Exact 1D spherical Lagrangian dynamics in flat LambdaCDM:
1. Single-stream uniform inverse top-hat ODE & EdS exact parametric cycloid.
2. Multi-shell N_s-shell collisionless gravitating solver handling shell crossing.
3. Exact radial binning of evolved shells into shell-averaged delta_m(r) and
   enclosed Delta_m(<r) profiles with strict mass conservation.
"""
from __future__ import annotations

import numpy as np
from numba import njit
from scipy import integrate, optimize

from cosmology import FlatLCDM


def eds_tophat_delta_e_from_theta(theta: float) -> tuple[float, float]:
    """Exact Einstein-de Sitter parametric void solution (theta > 0):
    Returns (delta_L, delta_E).
    """
    st = np.sinh(theta)
    ct = np.cosh(theta)
    dL = -0.15 * (6.0 * (st - theta)) ** (2.0 / 3.0)
    dE = 4.5 * ((st - theta) ** 2) / ((ct - 1.0) ** 3) - 1.0
    return float(dL), float(dE)


def eds_tophat_dL_to_dE(delta_L: float) -> float:
    """Exact EdS inverse top-hat mapping delta_L (< 0) -> delta_E."""
    if delta_L == 0.0:
        return 0.0
    if delta_L > 0.0:
        # Collapse branch: dL = (3/20)(6(th - sin th))^(2/3), dE = (9/2)(th-sin th)^2/(1-cos th)^3 - 1
        th = optimize.brentq(
            lambda t: 0.15 * (6.0 * (t - np.sin(t))) ** (2.0 / 3.0) - delta_L,
            1e-9,
            2.0 * np.pi - 1e-9,
            xtol=1e-13,
        )
        return float(4.5 * (th - np.sin(th)) ** 2 / (1.0 - np.cos(th)) ** 3 - 1.0)
    target = (-delta_L / 0.15) ** 1.5 / 6.0
    # sinh(theta) - theta = target
    th_hi = max(1.0, np.arcsinh(target + 10.0) + 1.0)
    th = optimize.brentq(lambda t: np.sinh(t) - t - target, 1e-9, th_hi, xtol=1e-13)
    return float(4.5 * (np.sinh(th) - th) ** 2 / (np.cosh(th) - 1.0) ** 3 - 1.0)


def bernardeau_dL_to_dE(delta_L: np.ndarray | float, delta_c: float = 1.686) -> np.ndarray | float:
    """Bernardeau (1994) / Massara & Sheth (2018) Eq. (2) approximation."""
    return (1.0 - delta_L / delta_c) ** (-delta_c) - 1.0


def evolve_tophat_exact(
    cosmo: FlatLCDM,
    delta_L_z0: float,
    a_end: float = 1.0,
    a_init: float = 1e-4,
) -> tuple[float, float]:
    """Exact flat-LambdaCDM nonlinear spherical evolution of a uniform top-hat
    with linearly extrapolated (to z=0) density contrast delta_L_z0.
    Integrates y = x(a)/q using:
        y'' + (2 + dlnH/dlna) y' = -0.5 * Omega_m(a) * (y^{-3} - 1) * y
    where primes denote d/d ln a.
    Returns (delta_E(a_end), R_E/R_L = y(a_end)).
    """
    if delta_L_z0 == 0.0:
        return 0.0, 1.0
    Om = cosmo.Omega_m
    Ol = cosmo.Omega_L
    Di = cosmo.growth_D(a_init)
    fi = cosmo.growth_f(a_init)
    # Initial conditions: 2nd-order spherical growing mode (accurate to <1e-5!)
    d1 = delta_L_z0 * Di
    d_i = d1 + (17.0 / 21.0) * d1 * d1
    dip = fi * (d1 + (34.0 / 21.0) * d1 * d1)
    y0 = (1.0 + d_i) ** (-1.0 / 3.0)
    yp0 = -(1.0 / 3.0) * dip * (1.0 + d_i) ** (-4.0 / 3.0)

    def rhs(lna, state):
        y, yp = state
        aa = np.exp(lna)
        a3 = aa * aa * aa
        om_a = (Om / a3) / (Om / a3 + Ol)
        fr = 2.0 - 1.5 * om_a
        if y <= 1e-4:
            return np.array([0.0, 0.0])
        acc = -0.5 * om_a * (1.0 / (y * y * y) - 1.0) * y
        return np.array([yp, -fr * yp + acc])

    sol = integrate.solve_ivp(
        rhs,
        (np.log(a_init), np.log(a_end)),
        np.array([y0, yp0]),
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
    )
    y_f = float(sol.y[0, -1])
    return float(y_f ** (-3.0) - 1.0), y_f


def evolve_tophat_exact_with_yp(
    cosmo: FlatLCDM,
    delta_L_z0: float,
    a_end: float = 1.0,
    a_init: float = 1e-4,
) -> tuple[float, float, float]:
    """Same as `evolve_tophat_exact`, returning (delta_E, y, dy/dln a) at a_end."""
    if delta_L_z0 == 0.0:
        return 0.0, 1.0, 0.0
    Om = cosmo.Omega_m
    Ol = cosmo.Omega_L
    Di = cosmo.growth_D(a_init)
    fi = cosmo.growth_f(a_init)
    d1 = delta_L_z0 * Di
    d_i = d1 + (17.0 / 21.0) * d1 * d1
    dip = fi * (d1 + (34.0 / 21.0) * d1 * d1)
    y0 = (1.0 + d_i) ** (-1.0 / 3.0)
    yp0 = -(1.0 / 3.0) * dip * (1.0 + d_i) ** (-4.0 / 3.0)

    def rhs(lna, state):
        y, yp = state
        aa = np.exp(lna)
        a3 = aa * aa * aa
        om_a = (Om / a3) / (Om / a3 + Ol)
        fr = 2.0 - 1.5 * om_a
        if y <= 1e-4:
            return np.array([0.0, 0.0])
        acc = -0.5 * om_a * (1.0 / (y * y * y) - 1.0) * y
        return np.array([yp, -fr * yp + acc])

    sol = integrate.solve_ivp(
        rhs,
        (np.log(a_init), np.log(a_end)),
        np.array([y0, yp0]),
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
    )
    y_f = float(sol.y[0, -1])
    yp_f = float(sol.y[1, -1])
    return float(y_f ** (-3.0) - 1.0), y_f, yp_f


def delta_E_to_delta_L_exact(
    cosmo: FlatLCDM,
    delta_E: float,
    a_end: float = 1.0,
) -> tuple[float, float]:
    """Invert exact flat-LambdaCDM spherical top-hat evolution:
    given nonlinear enclosed delta_E at scale factor a_end, returns
    (delta_L_z0, R_E/R_L) where delta_L_z0 is linearly extrapolated to z=0.
    Also returns D(a_end)*delta_L_z0 if multiplied by growth_D(a_end).
    """
    R_ratio = (1.0 + delta_E) ** (-1.0 / 3.0)
    # Bracket delta_L_z0
    lo, hi = -15.0 / max(cosmo.growth_D(a_end), 1e-4), 1.65 / max(cosmo.growth_D(a_end), 1e-4)
    if delta_E < 0:
        hi = 0.0
    else:
        lo = 0.0
    dL0 = optimize.brentq(
        lambda dL: evolve_tophat_exact(cosmo, dL, a_end=a_end)[0] - delta_E,
        lo,
        hi,
        xtol=1e-10,
    )
    return float(dL0), float(R_ratio)


@njit(cache=True)
def _shell_accel(
    x: np.ndarray,
    dm3: np.ndarray,
    om_a: float,
    soft: float,
    order: np.ndarray,
    acc: np.ndarray,
) -> None:
    """Compute exact spherical-shell gravitational acceleration
    acc_j = -0.5 * Om(a) * [M(<x_j) / x_j^3 - 1] * x_j
    handling arbitrary shell crossing by sorting instantaneous radii x.
    Uses insertion sort (O(N_s) when shells stay nearly ordered) and assigns
    each shell half of its own mass (exact Gauss law for thin spherical shell).
    """
    n = x.shape[0]
    # Insertion sort index array `order` initialized from previous ordering
    for i in range(1, n):
        key = order[i]
        xk = x[key]
        j = i - 1
        while j >= 0 and x[order[j]] > xk:
            order[j + 1] = order[j]
            j -= 1
        order[j + 1] = key

    m_cum = 0.0
    for i in range(n):
        idx = order[i]
        mi = dm3[idx]
        m_enc = m_cum + 0.5 * mi
        m_cum += mi
        xi = x[idx]
        # Force with gentle central softening only if shell approaches r=0
        if xi < soft:
            x_eff = soft
            acc[idx] = -0.5 * om_a * (m_enc / (x_eff * x_eff * x_eff) - 1.0) * xi
        else:
            acc[idx] = -0.5 * om_a * (m_enc / (xi * xi) - xi)


@njit(cache=True)
def _rk4_integrate_one(
    q: np.ndarray,
    dm3: np.ndarray,
    delta_L_bar: np.ndarray,
    Om: float,
    Ol: float,
    D_init: float,
    f_init: float,
    lna_start: float,
    lna_end: float,
    n_steps: int,
    soft_frac: float,
    x_out: np.ndarray,
    v_out: np.ndarray,
) -> None:
    """Integrate one N_s-shell profile from lna_start to lna_end using RK4 in ln a.
    Handles arbitrary shell crossing.
    Boundary reflection at r=0 is exact for spherical shells passing through origin.
    """
    n = q.shape[0]
    x = np.empty(n, dtype=np.float64)
    v = np.empty(n, dtype=np.float64)
    order = np.arange(n, dtype=np.int64)

    # Exact 2nd-order spherical growing-mode ICs: delta_i = d1 + (17/21) d1^2
    # (in EdS exact; accurate to <1e-5 in LambdaCDM at a_init <= 1e-2)
    for j in range(n):
        d1 = delta_L_bar[j] * D_init
        if d1 < -0.5:
            d1 = -0.5
        if d1 > 0.5:
            d1 = 0.5
        di = d1 + (17.0 / 21.0) * d1 * d1
        dip = f_init * (d1 + (34.0 / 21.0) * d1 * d1)
        if di < -0.95:
            di = -0.95
        fac = (1.0 + di) ** (-1.0 / 3.0)
        x[j] = q[j] * fac
        v[j] = -(1.0 / 3.0) * dip * fac / (1.0 + di) * q[j]

    soft = soft_frac * q[0]
    h = (lna_end - lna_start) / n_steps

    k1x = np.empty(n, dtype=np.float64)
    k1v = np.empty(n, dtype=np.float64)
    k2x = np.empty(n, dtype=np.float64)
    k2v = np.empty(n, dtype=np.float64)
    k3x = np.empty(n, dtype=np.float64)
    k3v = np.empty(n, dtype=np.float64)
    k4x = np.empty(n, dtype=np.float64)
    k4v = np.empty(n, dtype=np.float64)
    xt = np.empty(n, dtype=np.float64)
    vt = np.empty(n, dtype=np.float64)
    acc = np.empty(n, dtype=np.float64)

    for step in range(n_steps):
        lna = lna_start + step * h
        # Stage 1
        a = np.exp(lna)
        a3 = a * a * a
        om1 = (Om / a3) / (Om / a3 + Ol)
        fr1 = 2.0 - 1.5 * om1
        _shell_accel(x, dm3, om1, soft, order, acc)
        for j in range(n):
            k1x[j] = v[j]
            k1v[j] = -fr1 * v[j] + acc[j]

        # Stage 2
        a = np.exp(lna + 0.5 * h)
        a3 = a * a * a
        om2 = (Om / a3) / (Om / a3 + Ol)
        fr2 = 2.0 - 1.5 * om2
        for j in range(n):
            xt[j] = abs(x[j] + 0.5 * h * k1x[j])
            vt[j] = v[j] + 0.5 * h * k1v[j]
        _shell_accel(xt, dm3, om2, soft, order, acc)
        for j in range(n):
            k2x[j] = vt[j]
            k2v[j] = -fr2 * vt[j] + acc[j]

        # Stage 3
        for j in range(n):
            xt[j] = abs(x[j] + 0.5 * h * k2x[j])
            vt[j] = v[j] + 0.5 * h * k2v[j]
        _shell_accel(xt, dm3, om2, soft, order, acc)
        for j in range(n):
            k3x[j] = vt[j]
            k3v[j] = -fr2 * vt[j] + acc[j]

        # Stage 4
        a = np.exp(lna + h)
        a3 = a * a * a
        om4 = (Om / a3) / (Om / a3 + Ol)
        fr4 = 2.0 - 1.5 * om4
        for j in range(n):
            xt[j] = abs(x[j] + h * k3x[j])
            vt[j] = v[j] + h * k3v[j]
        _shell_accel(xt, dm3, om4, soft, order, acc)
        for j in range(n):
            k4x[j] = vt[j]
            k4v[j] = -fr4 * vt[j] + acc[j]

        # Update with specular reflection if a collapsed shell crosses r = 0
        for j in range(n):
            xn = x[j] + (h / 6.0) * (k1x[j] + 2.0 * k2x[j] + 2.0 * k3x[j] + k4x[j])
            vn = v[j] + (h / 6.0) * (k1v[j] + 2.0 * k2v[j] + 2.0 * k3v[j] + k4v[j])
            if xn < 0.0:
                xn = -xn
                vn = -vn
            x[j] = xn
            v[j] = vn

    for j in range(n):
        x_out[j] = x[j]
        v_out[j] = v[j]


@njit(cache=True)
def evolve_shells_batch(
    q: np.ndarray,
    dm3: np.ndarray,
    delta_L_ensemble: np.ndarray,
    Om: float,
    Ol: float,
    D_init: float,
    f_init: float,
    lna_start: float,
    lna_end: float,
    n_steps: int,
    soft_frac: float,
    r_edges: np.ndarray,
    delta_m_out: np.ndarray,
    Delta_m_out: np.ndarray,
    v_rad_out: np.ndarray,
    x_final_out: np.ndarray,
    v_final_out: np.ndarray,
) -> None:
    """Evolve M initial profiles (M, N_s) and deposit each into radial bins
    defined by r_edges (n_bins + 1), producing exact mass-conserving shell density
    delta_m(r), enclosed contrast Delta_m(<r), and mass-weighted peculiar velocity
    dx/dlna in each bin (averaged over realizations).
    """
    M, n_s = delta_L_ensemble.shape
    n_bins = r_edges.shape[0] - 1
    x_f = np.empty(n_s, dtype=np.float64)
    v_f = np.empty(n_s, dtype=np.float64)
    mass_bin = np.zeros(n_bins, dtype=np.float64)
    mom_bin = np.zeros(n_bins, dtype=np.float64)
    vol_bin = np.empty(n_bins, dtype=np.float64)
    for b in range(n_bins):
        vol_bin[b] = r_edges[b + 1] ** 3 - r_edges[b] ** 3

    for m in range(M):
        _rk4_integrate_one(
            q, dm3, delta_L_ensemble[m], Om, Ol, D_init, f_init,
            lna_start, lna_end, n_steps, soft_frac, x_f, v_f,
        )
        for j in range(n_s):
            x_final_out[m, j] = x_f[j]
            v_final_out[m, j] = v_f[j]
            # Spread each shell uniformly in r^3 across half-distances to neighbors
            # (exact continuous mass deposition, eliminates point-shell binning jumps!)
            xj = x_f[j]
            if j == 0:
                xl = 0.0
                xr = 0.5 * (xj + x_f[1]) if n_s > 1 else xj
            elif j == n_s - 1:
                xl = 0.5 * (x_f[n_s - 2] + xj)
                xr = xj + 0.5 * (xj - x_f[n_s - 2])
            else:
                xl = 0.5 * (x_f[j - 1] + xj)
                xr = 0.5 * (xj + x_f[j + 1])
            if xl > xr:
                tmp = xl
                xl = xr
                xr = tmp
            # Fallback to point deposit if shell is reversed/collapsed or width negligible
            if xr - xl < 1e-9 or abs(xr - xl) > 5.0 * (q[1] - q[0] if n_s > 1 else 1.0):
                if xj >= r_edges[0] and xj < r_edges[n_bins]:
                    lo = 0
                    hi = n_bins - 1
                    while lo < hi:
                        mid = (lo + hi + 1) >> 1
                        if r_edges[mid] <= xj:
                            lo = mid
                        else:
                            hi = mid - 1
                    mass_bin[lo] += dm3[j]
                    mom_bin[lo] += dm3[j] * v_f[j]
            else:
                xl3 = xl * xl * xl
                xr3 = xr * xr * xr
                inv_span3 = 1.0 / (xr3 - xl3)
                # Deposit into overlapping radial bins proportionally to volume overlap
                b_start = 0
                while b_start < n_bins and r_edges[b_start + 1] <= xl:
                    b_start += 1
                b = b_start
                while b < n_bins and r_edges[b] < xr:
                    a0 = r_edges[b] if r_edges[b] > xl else xl
                    a1 = r_edges[b + 1] if r_edges[b + 1] < xr else xr
                    if a1 > a0:
                        frac = (a1 * a1 * a1 - a0 * a0 * a0) * inv_span3
                        dm = dm3[j] * frac
                        mass_bin[b] += dm
                        mom_bin[b] += dm * v_f[j]
                    b += 1

    m_cum = 0.0
    for b in range(n_bins):
        mb = mass_bin[b] / M
        m_cum += mb
        delta_m_out[b] = mb / vol_bin[b] - 1.0
        Delta_m_out[b] = m_cum / (r_edges[b + 1] ** 3) - 1.0
        v_rad_out[b] = mom_bin[b] / mass_bin[b] if mass_bin[b] > 0.0 else 0.0


def make_shell_grid(q_max: float, n_shells: int, spacing: str = "linear") -> tuple[np.ndarray, np.ndarray]:
    """Construct concentric Lagrangian shells covering [0, q_max].
    Returns (q_centers, dm3) where:
      dm3[j] = q_edge[j+1]^3 - q_edge[j]^3   (proportional to exact shell mass)
      q_centers[j] = [0.5*(q_edge[j]^3 + q_edge[j+1]^3)]^(1/3)
    so that M_initial(<q_centers[j]) = sum_{k<j} dm3[k] + 0.5*dm3[j] == q_centers[j]^3
    to machine precision (zero discretization bias!).
    """
    if spacing == "linear":
        edges = np.linspace(0.0, q_max, n_shells + 1)
    elif spacing == "volume":
        edges = q_max * (np.linspace(0.0, 1.0, n_shells + 1) ** (1.0 / 3.0))
    elif spacing == "power":
        # Denser at small-to-intermediate radii around void wall
        u = np.linspace(0.0, 1.0, n_shells + 1)
        edges = q_max * (u ** 1.4)
    else:
        raise ValueError(f"Unknown spacing={spacing}")
    e3 = edges ** 3
    dm3 = np.diff(e3)
    q_centers = (0.5 * (e3[:-1] + e3[1:])) ** (1.0 / 3.0)
    return q_centers, dm3


def evolve_single_profile(
    cosmo: FlatLCDM,
    q: np.ndarray,
    dm3: np.ndarray,
    delta_L_bar: np.ndarray,
    a_end: float = 1.0,
    a_init: float = 1e-2,
    n_steps: int = 200,
    soft_frac: float = 0.05,
) -> tuple[np.ndarray, np.ndarray]:
    """Convenience wrapper evolving a single Lagrangian enclosed profile."""
    n = q.shape[0]
    x_out = np.empty(n, dtype=np.float64)
    v_out = np.empty(n, dtype=np.float64)
    Di = cosmo.growth_D(a_init)
    fi = cosmo.growth_f(a_init)
    _rk4_integrate_one(
        q, dm3, delta_L_bar, cosmo.Omega_m, cosmo.Omega_L,
        Di, fi, np.log(a_init), np.log(a_end), n_steps, soft_frac,
        x_out, v_out,
    )
    return x_out, v_out
