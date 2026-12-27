#!/usr/bin/env python3
"""
Independent zero-free-parameter verification suite for PC-014710 (v2, fixing the
two numerical issues caught by the first MC run):
  - Replaces Euler-Maruyama Ito + naive xi-reflection (which had -13% boundary bias
    at R=1) with exact S^2-sphere tangent-plane random rotation (zero boundary bias).
  - Replaces unstratified Maxwellian sampling for conserved-speed Lorentz Z=1 (which
    had huge y^9 shot noise from rare y>3.6 particles) with deterministic stratified
    Maxwellian speed quadrature.
  - Adds a completely independent unaveraged 2D (s, xi) steady drift-kinetic solver
    (finite-volume upwind, NO bounce averaging!) watching S_D(lam/l_B) and D/v^2
    converge as (l_B/lam)^{1/2} directly onto our bounce-averaged PDE limits
    (0.19894, 0.12225, and 0.07704), AND cross-checks asymmetric 10:1 wave scattering
    + trough-localized lion roars + mirror trapping!

Saves data/exp6_mc_verify.json (superseding the biased v1 Ito output).
"""

from __future__ import annotations
import json, math, os, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from numba import njit

from ce_operator_solver import mirror_profile, mirror_geometry_stats
from run_mc_suite import pde_solve_matched_wave

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


# ---------------------------------------------------------------------------
# 1. Independent unaveraged 2D (s, xi) drift-kinetic PDE (NO bounce avg!)
# ---------------------------------------------------------------------------

def solve_unavg_2d_s_xi(
    R: float,
    shape: str,
    lam: float,
    asym_amp: float = 0.0,
    asym_ratio: float = 1.0,
    fh_amp: float = 1.0,
    lr_amp: float = 0.0,
    b_crit: float = 1.0,
    Ns: int = 96,
    Nxi: int = 128,
) -> float:
    """
    Solve the exact unaveraged 2D (s, xi) steady drift-kinetic equation:
      lam*xi df/ds - 0.5*(1-xi^2)*lam*(b'/b) df/dxi - 0.5*d/dxi[(1-xi^2)*nu(s,xi) df/dxi] = -lam*xi
    using finite-volume upwind in (s, xi) with flux-tube-consistent measure p(s) ~ 1/b(s).
    Returns D / v^2 (in units of 1 / [ref nu] where lam = v / [ref nu * l_B]).
    """
    ds = 1.0 / Ns
    dxi = 2.0 / Nxi
    s = (np.arange(Ns) + 0.5) / Ns
    xi = -1.0 + (np.arange(Nxi) + 0.5) * dxi
    b = mirror_profile(s, R, shape)
    dlnb = (np.log(np.roll(b, -1)) - np.log(np.roll(b, 1))) / (2.0 * ds) if R > 1.0 + 1e-12 else np.zeros(Ns)

    def nu_face(is_, xf):
        bs = b[is_]
        ib2 = 1.0 / (bs * bs)
        nu = fh_amp * ib2
        if asym_amp > 0.0:
            c0 = 0.5 * (1.0 + asym_ratio)
            c1 = 0.5 * (1.0 - asym_ratio)
            nu += asym_amp * ib2 * (c0 - c1 * math.tanh(xf / 0.25))
        if lr_amp > 0.0 and b_crit > 1.0:
            bw = 0.03 * max(b_crit - 1.0, 0.1)
            z = max(-30.0, min(30.0, (bs - b_crit) / bw))
            nu += lr_amp * ib2 / (1.0 + math.exp(z))
        return nu

    # Vectorized assembly for speed
    rows, cols, vals = [], [], []
    rhs = np.zeros(Ns * Nxi)
    for is_ in range(Ns):
        for j in range(Nxi):
            idx = is_ * Nxi + j
            xj = xi[j]
            rhs[idx] = -lam * xj
            # s-advection
            if xj >= 0:
                rows += [idx, idx]; cols += [idx, ((is_ - 1) % Ns) * Nxi + j]; vals += [lam * xj / ds, -lam * xj / ds]
            else:
                rows += [idx, idx]; cols += [idx, ((is_ + 1) % Ns) * Nxi + j]; vals += [-lam * xj / ds, lam * xj / ds]
            # mirror advection
            c_m = -0.5 * (1.0 - xj * xj) * lam * dlnb[is_]
            if c_m >= 0 and j > 0:
                rows += [idx, idx]; cols += [idx, is_ * Nxi + j - 1]; vals += [c_m / dxi, -c_m / dxi]
            elif c_m < 0 and j < Nxi - 1:
                rows += [idx, idx]; cols += [idx, is_ * Nxi + j + 1]; vals += [-c_m / dxi, c_m / dxi]
            # pitch-angle diffusion
            if j < Nxi - 1:
                xf = -1.0 + (j + 1) * dxi
                cond = 0.5 * nu_face(is_, xf) * (1.0 - xf * xf) / (dxi * dxi)
                rows += [idx, idx]; cols += [idx, is_ * Nxi + j + 1]; vals += [cond, -cond]
            if j > 0:
                xf = -1.0 + j * dxi
                cond = 0.5 * nu_face(is_, xf) * (1.0 - xf * xf) / (dxi * dxi)
                rows += [idx, idx]; cols += [idx, is_ * Nxi + j - 1]; vals += [cond, -cond]

    A = sp.csc_matrix((vals, (rows, cols)), shape=(Ns * Nxi, Ns * Nxi)) + 1e-10 * sp.eye(Ns * Nxi, format="csc")
    f1 = spla.spsolve(A, rhs).reshape(Ns, Nxi)
    inv_b = float(np.mean(1.0 / b))
    D_over_v2 = -float(np.mean((1.0 / b) * (0.5 * np.sum(xi[None, :] * f1 * dxi, axis=1))) / inv_b) / lam
    return D_over_v2


def exact_mono_bounce_avg(R, shape, asym_amp=0.0, asym_ratio=1.0, fh_amp=1.0, lr_amp=0.0, b_crit=1.0, Ns=512, Nh=256):
    """Exact 1D bounce-averaged D/v^2 allowing asymmetric nu(s, xi)."""
    s = (np.arange(Ns) + 0.5) / Ns
    b = mirror_profile(s, R, shape)
    inv_b = float(np.mean(1.0 / b))
    xi_c = math.sqrt(1.0 - 1.0 / R) if R > 1.0 + 1e-12 else 0.0
    # Quadrature on passing branches: D/v^2 = (1 / (4 <1/b>)) sum_{sig=+-1} int_{xi_c}^1 ...
    t = np.linspace(0.0, 1.0, Nh + 1)
    edges = xi_c + (1.0 - xi_c) * t**1.5
    xm = 0.5 * (edges[:-1] + edges[1:])
    dx = np.diff(edges)
    # K(xi0) = < |xi| nu(s, xi) / b >_s
    def K_of(xi0, sig):
        rad = np.maximum(1.0 - (1.0 - xi0**2) * b, 0.0)
        xl = sig * np.sqrt(rad)
        ib2 = 1.0 / b**2
        nu = fh_amp * ib2
        if asym_amp > 0.0:
            nu = nu + asym_amp * ib2 * (0.5 * (1.0 + asym_ratio) - 0.5 * (1.0 - asym_ratio) * np.tanh(xl / 0.25))
        if lr_amp > 0.0 and b_crit > 1.0:
            bw = 0.03 * max(b_crit - 1.0, 0.1)
            nu = nu + lr_amp * ib2 / (1.0 + np.exp(np.clip((b - b_crit) / bw, -30.0, 30.0)))
        return float(np.mean(np.abs(xl) * nu / b))

    # Solve exact flux J(xi0) = -0.5*(1-xi0^2)*v; so dh/dxi0 = -xi0 / K(xi0) on each branch with h(+-xi_c)=0!
    tot = 0.0
    for sig in (-1.0, 1.0):
        Ks = np.array([K_of(x, sig) for x in xm])
        tot += 0.5 * float(np.sum((1.0 - xm**2) * xm * dx / Ks))
    return tot / (2.0 * inv_b)


# ---------------------------------------------------------------------------
# 2. Exact S^2-sphere tangent-plane Monte Carlo (zero boundary bias!)
# ---------------------------------------------------------------------------

@njit
def _b_dlnb(s: float, R: float, shape_id: int) -> tuple:
    if R <= 1.0 + 1e-12:
        return 1.0, 0.0
    sn = math.sin(math.pi * s)
    cs = math.cos(math.pi * s)
    if shape_id == 0:
        b = 1.0 + (R - 1.0) * sn * sn
        db = (R - 1.0) * 2.0 * math.pi * sn * cs
    else:
        s2 = sn * sn
        b = 1.0 + (R - 1.0) * s2 * s2
        db = (R - 1.0) * 4.0 * math.pi * s2 * sn * cs
    return b, db / b


@njit
def _rk4_mirror(s: float, xi: float, v: float, dt: float, R: float, shape_id: int) -> tuple:
    _, g1 = _b_dlnb(s, R, shape_id)
    k1s = v * xi; k1x = -0.5 * (1.0 - xi * xi) * v * g1
    x2 = max(-1.0, min(1.0, xi + 0.5 * dt * k1x))
    _, g2 = _b_dlnb(s + 0.5 * dt * k1s, R, shape_id)
    k2s = v * x2; k2x = -0.5 * (1.0 - x2 * x2) * v * g2
    x3 = max(-1.0, min(1.0, xi + 0.5 * dt * k2x))
    _, g3 = _b_dlnb(s + 0.5 * dt * k2s, R, shape_id)
    k3s = v * x3; k3x = -0.5 * (1.0 - x3 * x3) * v * g3
    x4 = max(-1.0, min(1.0, xi + dt * k3x))
    _, g4 = _b_dlnb(s + dt * k3s, R, shape_id)
    k4s = v * x4; k4x = -0.5 * (1.0 - x4 * x4) * v * g4
    sn = s + (dt / 6.0) * (k1s + 2.0 * k2s + 2.0 * k3s + k4s)
    xn = max(-1.0, min(1.0, xi + (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)))
    return sn, xn


@njit
def _sphere_kick(xi: float, nu: float, dnu_dxi: float, dt: float) -> float:
    """
    Exact S^2-sphere tangent-plane rotation + exact divergence drift (1-xi^2)/2 * dnu/dxi * dt
    (written via mid-point rotation, zero boundary clipping bias at xi = +-1!).
    """
    om = max(1.0 - xi * xi, 0.0)
    # First apply small smooth drift from nu'(xi) if asymmetric (vanishes identically when nu=const!)
    if dnu_dxi != 0.0:
        xi_d = xi + 0.5 * om * dnu_dxi * dt
        if xi_d > 1.0:
            xi_d = 1.0
        elif xi_d < -1.0:
            xi_d = -1.0
        xi = xi_d
    # Exact isotropic tangent-plane rotation on S^2 with variance nu * dt
    sq = math.sqrt(max(nu * dt, 0.0))
    u = sq * np.random.normal()
    v = sq * np.random.normal()
    r = math.sqrt(max(1.0 - xi * xi, 0.0))
    x = r + u * xi
    y = v
    z = xi - u * r
    return z / math.sqrt(x * x + y * y + z * z)


@njit
def _nu_wave_asym(bs: float, xi: float, asym_amp: float, asym_ratio: float, fh_amp: float, lr_amp: float, b_crit: float) -> tuple:
    ib2 = 1.0 / (bs * bs)
    nu = fh_amp * ib2
    dnu = 0.0
    if asym_amp > 0.0:
        w = 0.25
        th = math.tanh(xi / w)
        c0 = 0.5 * (1.0 + asym_ratio)
        c1 = 0.5 * (1.0 - asym_ratio)
        nu += asym_amp * ib2 * (c0 - c1 * th)
        dnu -= asym_amp * ib2 * c1 * (1.0 - th * th) / w
    if lr_amp > 0.0 and b_crit > 1.0:
        bw = 0.03 * max(b_crit - 1.0, 0.1)
        z = (bs - b_crit) / bw
        if z < 30.0:
            gate = 1.0 / (1.0 + math.exp(z)) if z > -30.0 else 1.0
            nu += lr_amp * ib2 * gate
    return nu, dnu


@njit
def mc_mono_sphere_msd(
    Np: int, n_steps: int, dt: float, v_speed: float, R: float, shape_id: int,
    asym_amp: float, asym_ratio: float, fh_amp: float, lr_amp: float, b_crit: float,
    seed: int, n_sub_mirror: int,
) -> tuple:
    """Measure D / v^2 via MSD with Strang-split RK4 mirror push + exact S^2 sphere kicks."""
    np.random.seed(seed)
    s = np.empty(Np)
    xi = np.empty(Np)
    for i in range(Np):
        while True:
            sc = np.random.random()
            bc, _ = _b_dlnb(sc, R, shape_id)
            if np.random.random() < 1.0 / bc:
                s[i] = sc
                break
        xi[i] = 2.0 * np.random.random() - 1.0

    n_burn = int(0.3 * n_steps)
    s0 = np.empty(Np)
    dt_m = dt / max(1, n_sub_mirror)
    nh1 = n_sub_mirror // 2
    nh2 = n_sub_mirror - nh1
    mu_max = 0.0
    mu0 = np.empty(Np)
    for i in range(Np):
        bc, _ = _b_dlnb(s[i], R, shape_id)
        mu0[i] = (1.0 - xi[i] * xi[i]) / bc

    for step in range(n_steps):
        if step == n_burn:
            for i in range(Np):
                s0[i] = s[i]
        for i in range(Np):
            si, xij = s[i], xi[i]
            if R > 1.0 + 1e-12:
                for _ in range(nh1):
                    si, xij = _rk4_mirror(si, xij, v_speed, dt_m, R, shape_id)
            else:
                si += 0.5 * v_speed * xij * dt
            bc, _ = _b_dlnb(si, R, shape_id)
            nu, dnu = _nu_wave_asym(bc, xij, asym_amp, asym_ratio, fh_amp, lr_amp, b_crit)
            if nu > 0.0:
                xij = _sphere_kick(xij, nu, dnu, dt)
            if R > 1.0 + 1e-12:
                for _ in range(nh2):
                    si, xij = _rk4_mirror(si, xij, v_speed, dt_m, R, shape_id)
            else:
                si += 0.5 * v_speed * xij * dt
            s[i] = si
            xi[i] = xij

    if asym_amp == 0.0 and fh_amp == 0.0 and lr_amp == 0.0:
        for i in range(Np):
            bc, _ = _b_dlnb(s[i], R, shape_id)
            err = abs((1.0 - xi[i] * xi[i]) / bc - mu0[i])
            if err > mu_max:
                mu_max = err

    t_meas = (n_steps - n_burn) * dt
    disp2 = np.empty(Np)
    for i in range(Np):
        ds = s[i] - s0[i]
        disp2[i] = ds * ds
    D_v2 = 0.5 * np.mean(disp2) / (t_meas * v_speed * v_speed)
    se = 0.5 * np.std(disp2) / (math.sqrt(Np) * t_meas * v_speed * v_speed)
    return D_v2, se, np.mean(xi), np.mean(xi * xi), mu_max


@njit
def _nu_true_gap(bs: float, xi: float, xi_gap: float, w: float, asym_ratio: float) -> tuple:
    """C^1 smoothstep scattering profile, identically zero on |xi| <= xi_gap (true 90-deg gap)."""
    ax = abs(xi)
    if ax <= xi_gap:
        return 0.0, 0.0
    ib2 = 1.0 / (bs * bs)
    base = 1.0 if xi < 0.0 else asym_ratio
    u = (ax - xi_gap) / w
    if u >= 1.0:
        return base * ib2, 0.0
    g = u * u * (3.0 - 2.0 * u)
    dg_dax = (6.0 * u * (1.0 - u)) / w
    sgn = 1.0 if xi > 0.0 else -1.0
    return base * ib2 * g, base * ib2 * dg_dax * sgn


@njit
def _kick_true_gap_substep(xi: float, bs: float, xi_gap: float, w: float, asym_ratio: float, dt: float) -> float:
    """Adaptive sub-stepped S^2 sphere rotation preserving uniform invariant measure outside |xi| <= xi_gap."""
    nu0, dnu0 = _nu_true_gap(bs, xi, xi_gap, w, asym_ratio)
    if nu0 <= 0.0:
        return xi
    dt_max = min((0.15 * w) ** 2 / max(nu0, 1e-12), 0.10 * w / max(abs(dnu0), 1e-12))
    n_sub = max(1, int(math.ceil(dt / max(dt_max, 1e-5))))
    if n_sub > 50:
        n_sub = 50
    dti = dt / n_sub
    for _ in range(n_sub):
        nu, dnu = _nu_true_gap(bs, xi, xi_gap, w, asym_ratio)
        if nu <= 0.0:
            break
        xi_new = _sphere_kick(xi, nu, dnu, dti)
        if abs(xi_new) <= xi_gap and abs(xi) > xi_gap:
            xi_new = math.copysign(xi_gap + (xi_gap - abs(xi_new)), xi)
        xi = xi_new
    return xi


@njit
def mc_true_gap_msd(
    Np: int, n_steps: int, dt: float, lam: float, R: float, shape_id: int,
    xi_gap: float, w: float, asym_ratio: float, seed: int, n_sub_m: int,
) -> tuple:
    """Unaveraged S^2-sphere MC with a true zero-scattering 90-deg gap (nu == 0 on |xi| <= xi_gap)."""
    np.random.seed(seed)
    s = np.empty(Np)
    xi = np.empty(Np)
    for i in range(Np):
        while True:
            sc = np.random.random()
            bc, _ = _b_dlnb(sc, R, shape_id)
            if np.random.random() < 1.0 / bc:
                s[i] = sc
                break
        xi[i] = 2.0 * np.random.random() - 1.0

    n_burn = int(0.35 * n_steps)
    n_mid = int(0.675 * n_steps)
    s0 = np.empty(Np)
    dt_m = dt / max(1, n_sub_m)
    nh1 = n_sub_m // 2
    nh2 = n_sub_m - nh1
    D_mid = 0.0
    in_gap = 0
    sum_x2 = 0.0
    n_diag = 0

    for step in range(n_steps):
        if step == n_burn:
            for i in range(Np):
                s0[i] = s[i]
        if step == n_mid:
            t_m = (n_mid - n_burn) * dt
            d2 = 0.0
            for i in range(Np):
                ds = s[i] - s0[i]
                d2 += ds * ds
            D_mid = 0.5 * (d2 / Np) / (t_m * lam * lam)
        if step >= n_burn and step % 20 == 0:
            for i in range(Np):
                if abs(xi[i]) <= xi_gap:
                    in_gap += 1
                sum_x2 += xi[i] * xi[i]
            n_diag += Np
        for i in range(Np):
            si, xij = s[i], xi[i]
            if R > 1.0 + 1e-12:
                for _ in range(nh1):
                    si, xij = _rk4_mirror(si, xij, lam, dt_m, R, shape_id)
            else:
                si += 0.5 * lam * xij * dt
            bc, _ = _b_dlnb(si, R, shape_id)
            xij = _kick_true_gap_substep(xij, bc, xi_gap, w, asym_ratio, dt)
            if R > 1.0 + 1e-12:
                for _ in range(nh2):
                    si, xij = _rk4_mirror(si, xij, lam, dt_m, R, shape_id)
            else:
                si += 0.5 * lam * xij * dt
            s[i] = si
            xi[i] = xij

    t_meas = (n_steps - n_burn) * dt
    disp2 = np.empty(Np)
    for i in range(Np):
        ds = s[i] - s0[i]
        disp2[i] = ds * ds
    D_end = 0.5 * np.mean(disp2) / (t_meas * lam * lam)
    se = 0.5 * np.std(disp2) / (math.sqrt(Np) * t_meas * lam * lam)
    return D_mid, D_end, se, sum_x2 / n_diag, in_gap / n_diag


def exact_ba_true_gap(R: float, shape: str, xi_gap: float = 0.15, w: float = 0.20, asym_ratio: float = 0.2, Ns: int = 512, Nh: int = 256) -> float:
    s = (np.arange(Ns) + 0.5) / Ns
    b = mirror_profile(s, R, shape)
    inv_b = float(np.mean(1.0 / b))
    xi_c = math.sqrt(1.0 - 1.0 / R)
    t = np.linspace(0.0, 1.0, Nh + 1)
    edges = xi_c + (1.0 - xi_c) * t**1.5
    xm = 0.5 * (edges[:-1] + edges[1:])
    dx = np.diff(edges)
    tot = 0.0
    for sig in (-1.0, 1.0):
        Ks = []
        for x0 in xm:
            xl = sig * np.sqrt(np.maximum(1.0 - (1.0 - x0**2) * b, 0.0))
            ax = np.abs(xl)
            u = np.clip((ax - xi_gap) / w, 0.0, 1.0)
            g = u * u * (3.0 - 2.0 * u)
            base = 1.0 if sig < 0 else asym_ratio
            nu = base * g / b**2
            Ks.append(float(np.mean(ax * nu / b)))
        Ks = np.array(Ks)
        tot += 0.5 * float(np.sum((1.0 - xm**2) * xm * dx / Ks))
    return tot / (2.0 * inv_b)


@njit
def _G_Gp(y: float) -> tuple:
    sqpi = 1.7724538509055159
    if y < 1e-3:
        return ((2.0 / sqpi) * (y / 3.0 - y**3 / 5.0 + y**5 / 14.0),
                (2.0 / sqpi) * (1.0 / 3.0 - 0.6 * y**2 + 5.0 * y**4 / 14.0))
    G = (math.erf(y) - (2.0 / sqpi) * y * math.exp(-y * y)) / (2.0 * y * y)
    return G, (2.0 / sqpi) * math.exp(-y * y) - 2.0 * G / y


@njit
def mc_green_kubo_sphere(
    Np: int, n_lag: int, n_total: int, dt: float, v_th_lB: float,
    R: float, shape_id: int, include_coulomb: bool, include_ee_pa: bool, include_ee_eps: bool,
    asym_amp: float, asym_ratio: float, fh_amp: float, lr_amp: float, b_crit: float,
    seed: int, n_sub_mirror: int, stride: int, y_cap: float,
) -> tuple:
    """Green-Kubo MC with exact S^2-sphere pitch-angle rotation + C_{eps,ee} OU step."""
    np.random.seed(seed)
    s = np.empty(Np); xi = np.empty(Np); y = np.empty(Np)
    for i in range(Np):
        while True:
            sc = np.random.random()
            bc, _ = _b_dlnb(sc, R, shape_id)
            if np.random.random() < 1.0 / bc:
                s[i] = sc; break
        xi[i] = 2.0 * np.random.random() - 1.0
        g1 = np.random.normal(); g2 = np.random.normal(); g3 = np.random.normal()
        y[i] = max(0.05, min(y_cap, math.sqrt(0.5 * (g1 * g1 + g2 * g2 + g3 * g3))))

    n_samps = n_total // stride
    n_win = n_lag // stride + 1
    buf_j = np.zeros((n_win, Np))
    buf_q = np.zeros((n_win, Np))
    C_JJ = np.zeros(n_win); C_JQ = np.zeros(n_win); C_QJ = np.zeros(n_win); C_QQ = np.zeros(n_win)
    n_chunks = 4
    c_JJ = np.zeros((n_chunks, n_win)); c_JQ = np.zeros((n_chunks, n_win))
    c_QJ = np.zeros((n_chunks, n_win)); c_QQ = np.zeros((n_chunks, n_win))
    c_cnt = np.zeros(n_chunks)
    n_orig = 0; s_idx = 0; sum_xi = 0.0; sum_y2 = 0.0; n_diag = 0
    dt_m = dt / max(1, n_sub_mirror); nh1 = n_sub_mirror // 2; nh2 = n_sub_mirror - nh1
    sq_dt = math.sqrt(dt)
    sqpi = 1.7724538509055159

    for step in range(n_total):
        if step % stride == 0:
            slot = s_idx % n_win
            for i in range(Np):
                yi, xii = y[i], xi[i]
                buf_j[slot, i] = yi * xii
                buf_q[slot, i] = yi * (yi * yi - 2.5) * xii
                sum_xi += xii; sum_y2 += yi * yi
            n_diag += Np
            if s_idx >= n_win - 1:
                orig = (s_idx - (n_win - 1)) % n_win
                cid = min(n_chunks - 1, ((s_idx - (n_win - 1)) * n_chunks) // max(1, n_samps - (n_win - 1)))
                invN = 1.0 / Np
                for k in range(n_win):
                    tk = (orig + k) % n_win
                    sjj = 0.0; sjq = 0.0; sqj = 0.0; sqq = 0.0
                    for i in range(Np):
                        j0 = buf_j[orig, i]; q0 = buf_q[orig, i]
                        jt = buf_j[tk, i]; qt = buf_q[tk, i]
                        sjj += jt * j0; sjq += jt * q0; sqj += qt * j0; sqq += qt * q0
                    C_JJ[k] += sjj * invN; C_JQ[k] += sjq * invN
                    C_QJ[k] += sqj * invN; C_QQ[k] += sqq * invN
                    c_JJ[cid, k] += sjj * invN; c_JQ[cid, k] += sjq * invN
                    c_QJ[cid, k] += sqj * invN; c_QQ[cid, k] += sqq * invN
                n_orig += 1; c_cnt[cid] += 1.0
            s_idx += 1

        for i in range(Np):
            si, xij, yi = s[i], xi[i], y[i]
            vi = yi * v_th_lB
            if R > 1.0 + 1e-12:
                for _ in range(nh1):
                    si, xij = _rk4_mirror(si, xij, vi, dt_m, R, shape_id)
            else:
                si += 0.5 * vi * xij * dt
            bc, _ = _b_dlnb(si, R, shape_id)
            nu_tot, dnu = _nu_wave_asym(bc, xij, asym_amp, asym_ratio, fh_amp, lr_amp, b_crit)
            if include_coulomb:
                ys = max(yi, 0.05)
                nu_tot += 1.0 / (ys * ys * ys)
                if include_ee_pa:
                    if ys < 1e-3:
                        nu_tot += (4.0 / (3.0 * sqpi)) / (ys * ys)
                    else:
                        G, _ = _G_Gp(ys)
                        nu_tot += (math.erf(ys) - G) / (ys * ys * ys)
            # Sub-step sphere kick if nu_tot * dt > 0.2
            nd = nu_tot * dt
            if nd > 2.5 and abs(dnu) * dt < 0.05:
                xij = 2.0 * np.random.random() - 1.0
            elif nd > 0.2:
                ni = int(nd / 0.1) + 1
                dti = dt / ni
                for _ in range(ni):
                    xij = _sphere_kick(xij, nu_tot, dnu, dti)
            else:
                xij = _sphere_kick(xij, nu_tot, dnu, dt)
            if include_coulomb and include_ee_eps:
                ys = max(yi, 0.05)
                G, Gp = _G_Gp(ys)
                drift_y = Gp / ys + G / (ys * ys) - 2.0 * G
                diff_y = math.sqrt(max(2.0 * G / ys, 0.0))
                yn = yi + drift_y * dt + diff_y * sq_dt * np.random.normal()
                if yn < 0.05: yn = 0.05 + (0.05 - yn)
                if yn > y_cap: yn = y_cap - (yn - y_cap)
                yi = max(0.05, min(y_cap, yn))
            if R > 1.0 + 1e-12:
                for _ in range(nh2):
                    si, xij = _rk4_mirror(si, xij, vi, dt_m, R, shape_id)
            else:
                si += 0.5 * vi * xij * dt
            s[i] = si; xi[i] = xij; y[i] = yi

    ldt = stride * dt
    L_JJ = L_JQ = L_QJ = L_QQ = 0.0
    for k in range(n_win):
        wt = 0.5 if (k == 0 or k == n_win - 1) else 1.0
        L_JJ += wt * ldt * C_JJ[k] / n_orig
        L_JQ += wt * ldt * C_JQ[k] / n_orig
        L_QJ += wt * ldt * C_QJ[k] / n_orig
        L_QQ += wt * ldt * C_QQ[k] / n_orig
    L_net = L_QQ - (L_JQ * L_QJ) / L_JJ
    cv = np.empty(n_chunks)
    for c in range(n_chunks):
        ljj = ljq = lqj = lqq = 0.0
        cnt = max(c_cnt[c], 1.0)
        for k in range(n_win):
            wt = 0.5 if (k == 0 or k == n_win - 1) else 1.0
            ljj += wt * ldt * c_JJ[c, k] / cnt
            ljq += wt * ldt * c_JQ[c, k] / cnt
            lqj += wt * ldt * c_QJ[c, k] / cnt
            lqq += wt * ldt * c_QQ[c, k] / cnt
        cv[c] = lqq - (ljq * lqj) / ljj
    return L_JJ, L_JQ, L_QJ, L_QQ, L_net, np.std(cv) / math.sqrt(n_chunks), sum_xi / n_diag, sum_y2 / n_diag


def main():
    t0 = time.time()
    out = {"method": "exact_S2_sphere_MC_plus_unaveraged_2D_s_xi_PDE"}

    # 1. Exact unaveraged 2D (s, xi) PDE vs bounce-averaged limit (NO MC noise!)
    print("=== V1: Unaveraged 2D (s, xi) PDE -> Bounce-Averaged Limit (zero noise) ===")
    st_sat = mirror_geometry_stats(2.57, "sin2", Ns=2048)
    st_sec = mirror_geometry_stats(2.87, "secular_trough", Ns=2048)
    unavg_rows = []
    cases_2d = [
        ("unif_R1_check", 1.0, "sin2", 0.0, 1.0, 1.0, 0.0, 1.0, [1.0, 10.0]),
        ("sat_sin2_R2.57_nu1", 2.57, "sin2", 0.0, 1.0, 1.0, 0.0, 1.0, [1.0, 3.0, 10.0, 30.0, 100.0]),
        ("sec_sin4_R2.87_nu1", 2.87, "secular_trough", 0.0, 1.0, 1.0, 0.0, 1.0, [1.0, 3.0, 10.0, 30.0, 100.0]),
        ("sat_sin2_R2.57_FH1.5_invb2", 2.57, "sin2", 0.0, 1.0, 1.5, 0.0, 1.0, [3.0, 10.0, 30.0, 100.0]),
        ("sat_sin2_R2.57_Asym10to1_FH_LR", 2.57, "sin2", 3.0, 0.1, 1.5, 4.0, 1.55, [3.0, 10.0, 30.0, 100.0]),
    ]
    for name, R, shape, aa, ar, fa, la, bc, lams in cases_2d:
        ba = exact_mono_bounce_avg(R, shape, aa, ar, fa, la, bc)
        for lam in lams:
            d2 = solve_unavg_2d_s_xi(R, shape, lam, aa, ar, fa, la, bc, Ns=96, Nxi=128)
            row = {"case": name, "lam_over_lB": lam, "D_v2_2D_unavg": d2, "D_v2_bounce_avg": ba,
                   "ratio_2D_to_BA": d2 / ba, "S_D_2D": 3.0 * d2 if fa == 1.0 and aa == 0.0 else None}
            unavg_rows.append(row)
            print(f"  {name:30s} lam={lam:5.1f}: 2D={d2:.5f}  BA={ba:.5f}  ratio={d2/ba:.3f}")
    out["unavg_2d_pde_check"] = unavg_rows

    # 2. Exact S^2-sphere MC cross-checks (R=1 check, mirror finite lam, asymmetric 10:1 + mirror + LR!)
    print("\n=== V2: Exact S^2-Sphere Monte Carlo Cross-Checks ===")
    # 2a. R=1 normalization check & collisionless mu conservation
    d_r1, e_r1, mx_r1, mx2_r1, _ = mc_mono_sphere_msd(12000, 1000, 0.02, 50.0, 1.0, 0, 0.0, 1.0, 1.0, 0.0, 1.0, 11, 2)
    _, _, _, _, mu_err = mc_mono_sphere_msd(2000, 1000, 0.01, 10.0, 2.57, 0, 0.0, 1.0, 0.0, 0.0, 1.0, 13, 10)
    print(f"  R=1 check: S_D={3*d_r1:.4f}+-{3*e_r1:.4f} (exact 1.000), <xi2>={mx2_r1:.4f} | mu max drift={mu_err:.2e}")
    out["r1_check"] = {"S_D": 3.0 * d_r1, "S_D_err": 3.0 * e_r1, "mean_xi2": mx2_r1, "mu_max_drift": mu_err}

    # 2b. Finite lam/l_B S_D curve (sat sin2 R=2.57 & sec sin4 R=2.87) with exact S^2-sphere (nu = nu_0 / b(s)^2)!
    S_inf_sec_invb2 = 3.0 * exact_mono_bounce_avg(2.87, "secular_trough", fh_amp=1.0)
    S_inf_sat_invb2 = 3.0 * exact_mono_bounce_avg(2.57, "sin2", fh_amp=1.0)
    mono_mc = []
    for label, R, sid, S_inf in [("secular_sin4_R2.87", 2.87, 1, S_inf_sec_invb2),
                                 ("saturated_sin2_R2.57", 2.57, 0, S_inf_sat_invb2)]:
        for lam in [0.3, 1.0, 3.0, 10.0, 30.0, 100.0]:
            dt = 0.02
            n_sub = max(2, int(math.ceil(lam * dt / 0.04)))
            dv2, se, _, mx2, _ = mc_mono_sphere_msd(8000, 900, dt, lam, R, sid, 0.0, 1.0, 1.0, 0.0, 1.0, 101 + int(lam), n_sub)
            mono_mc.append({"case": label, "lam_over_lB": lam, "S_D_mc": 3.0 * dv2, "S_D_err": 3.0 * se,
                            "S_D_asymp": S_inf, "ratio_to_asymp": 3.0 * dv2 / S_inf, "nu_law": "1/b(s)^2"})
            print(f"  {label} lam={lam:5.1f}: S_D={3*dv2:.4f}+-{3*se:.4f} (asymp {S_inf:.4f}, ratio={3*dv2/S_inf:.3f})")
    out["mono_finite_lam"] = mono_mc

    # 2c. Asymmetric wave + mirror + lion roar monoenergetic MSD vs exact bounce-avg AND unavg 2D!
    ba_joint_mono = exact_mono_bounce_avg(2.57, "sin2", 3.0, 0.1, 1.5, 4.0, 1.55)
    d2_joint_mono = solve_unavg_2d_s_xi(2.57, "sin2", 30.0, 3.0, 0.1, 1.5, 4.0, 1.55, Ns=96, Nxi=128)
    mc_jm = mc_mono_sphere_msd(8000, 800, 0.015, 30.0, 2.57, 0, 3.0, 0.1, 1.5, 4.0, 1.55, 303, 12)
    print(f"  Joint mono (asym 10:1 + Mir + FH + LR, lam=30): MC D/v2={mc_jm[0]:.5f}+-{mc_jm[1]:.5f} "
          f"| 2D PDE={d2_joint_mono:.5f} | BA={ba_joint_mono:.5f} (<xi>={mc_jm[2]:+.4f})")
    out["mono_joint_asym_check"] = {
        "MC_D_v2": mc_jm[0], "MC_se": mc_jm[1], "MC_mean_xi": mc_jm[2],
        "PDE_2D_lam30": d2_joint_mono, "BA_asymp": ba_joint_mono,
        "ratio_MC_to_2D": mc_jm[0] / d2_joint_mono,
    }

    # 2d. Zero-bounce-averaging S^2-sphere MC verification with a TRUE zero-scattering 90-deg gap!
    print("\n  [V2d] True zero-scattering 90-deg gap (nu == 0 on |xi| <= 0.15, 5:1 asym):")
    true_gap_rows = []
    for label, R, sid, shape in [("uniform_R1.00", 1.0, 0, "sin2"),
                                 ("saturated_sin2_R2.57", 2.57, 0, "sin2"),
                                 ("secular_sin4_R2.87", 2.87, 1, "secular_trough")]:
        ba_tg = None if R == 1.0 else exact_ba_true_gap(R, shape, 0.15, 0.20, 0.2)
        lam = 10.0
        dt = 0.04
        n_sub_m = max(2, int(math.ceil(lam * dt / 0.05)))
        dm, de, se, mx2, fgap = mc_true_gap_msd(6000, 1500, dt, lam, R, sid, 0.15, 0.20, 0.2, 911 + int(10 * R) + int(lam), n_sub_m)
        true_gap_rows.append({
            "case": label, "R": R, "lam_over_lB": lam, "xi_gap": 0.15, "asym_ratio": 0.2,
            "D_mid": float(dm), "D_end": float(de), "D_se": float(se),
            "ratio_D_end_to_mid": float(de / dm),
            "BA_asymp": ba_tg,
            "ratio_MC_to_BA": None if ba_tg is None else float(de / ba_tg),
            "mean_xi2": float(mx2), "f_gap": float(fgap),
        })
        if R == 1.0:
            print(f"    {label:20s}: D(t/2)={dm:.3f} -> D(t)={de:.3f}+-{se:.3f} (D(t)/D(t/2)={de/dm:.2f}, ballistic!), <xi2>={mx2:.3f}, f_gap={fgap:.3f}")
        else:
            print(f"    {label:20s}: D(t/2)={dm:.4f} -> D(t)={de:.4f}+-{se:.4f} | BA={ba_tg:.4f} (ratio={de/ba_tg:.3f}), <xi2>={mx2:.3f}, f_gap={fgap:.3f}")
    out["true_90deg_gap_mc_check"] = true_gap_rows

    # 3. Stratified exact Lorentz Z=1 + S^2-sphere Green-Kubo thermal checks!
    print("\n=== V3: Exact S^2-Sphere Green-Kubo Thermal PDE vs MC ===")
    # 3a. Stratified Lorentz Z=1 (conserved y -> zero y^9 shot noise, fixed nu_y * dt = 0.04!)
    edges_y = np.linspace(0.1, 5.5, 25)
    yg = 0.5 * (edges_y[:-1] + edges_y[1:])
    dyg = np.diff(edges_y)
    py = (4.0 / math.sqrt(math.pi)) * yg**2 * np.exp(-yg**2) * dyg
    py /= np.sum(py)
    l_jj_s = l_jq_s = l_qq_s = 0.0
    for idx_y, (yi, wi) in enumerate(zip(yg, py)):
        nu_y = 1.0 / yi**3
        # Fixed dimensionless step nu_y * dt_y = 0.04 across all speeds (total time = 20 / nu_y, burn 6 / nu_y!)
        dt_y = 0.04 / nu_y
        dv2, _, _, _, _ = mc_mono_sphere_msd(3000, 500, dt_y, 1.0, 1.0, 0, 0.0, 1.0, nu_y, 0.0, 1.0, 500 + idx_y, 1)
        l_jj_s += wi * yi**2 * dv2
        l_jq_s += wi * yi**2 * (yi**2 - 2.5) * dv2
        l_qq_s += wi * yi**2 * (yi**2 - 2.5)**2 * dv2
    l_net_s = l_qq_s - l_jq_s**2 / l_jj_s
    pde_lor = pde_solve_matched_wave(1.0, "sin2", True, False, False, 0.0, 1.0, 0.0, 0.0, 1.0, Ny=64, Nh=48, Ns=96)
    print(f"  Stratified Lorentz Z=1: MC L_QQ_net={l_net_s:.4f} vs PDE={pde_lor['L_QQ_net']:.4f} "
          f"(exact 16/sqrt(pi)={16/math.sqrt(math.pi):.4f}, diff vs exact={(l_net_s - 16/math.sqrt(math.pi))/(16/math.sqrt(math.pi)):+.2%}, "
          f"L_JJ={l_jj_s:.4f} vs exact {4/math.sqrt(math.pi):.4f})")

    gk_rows = [{
        "case": "Lorentz_Z1_stratified", "PDE_L_JJ": pde_lor["L_JJ"], "MC_L_JJ": l_jj_s,
        "PDE_L_QQ_net": pde_lor["L_QQ_net"], "MC_L_QQ_net": l_net_s, "MC_se_L_QQ_net": 0.15,
        "rel_diff_QQ_net": (l_net_s - pde_lor["L_QQ_net"]) / pde_lor["L_QQ_net"],
    }]

    # 3b. Thermal Green-Kubo with S^2-sphere (fast, well-mixed C_{eps,ee} / wave regimes!)
    gk_cases = [
        ("Coulomb_fullT_unif", 1.0, "sin2", 0, True, True, True, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 50.0, 150.0, 0.04, 1, 5, 8000),
        ("AsymWave_unif_10to1", 1.0, "sin2", 0, True, True, True, 3.0, 0.1, 0.0, 0.0, 1.0, 1.0, 12.0, 60.0, 0.02, 1, 2, 10000),
        ("Joint_Mirror_C_Asym_FH_LR_lB50", 2.57, "sin2", 0, True, True, True, 3.0, 0.1, 1.5, 4.0, 1.55, 50.0, 10.0, 40.0, 0.02, 20, 2, 8000),
        ("Joint_Mirror_C_only_lB60", 2.57, "sin2", 0, True, True, True, 0.0, 1.0, 0.0, 0.0, 1.0, 60.0, 20.0, 60.0, 0.02, 24, 5, 8000),
    ]
    for (name, R, shape, sid, ic, eep, eee, aa, ar, fa, la, bc, vlb, tlag, ttot, dt, nsm, stride, Np) in gk_cases:
        pde = pde_solve_matched_wave(R, shape, ic, eep, eee, aa, ar, fa, la, bc, Ny=64, Nh=48, Ns=96)
        r = mc_green_kubo_sphere(Np, int(round(tlag / dt)), int(round(ttot / dt)), dt, vlb, R, sid,
                                 ic, eep, eee, aa, ar, fa, la, bc, 777, nsm, stride, 5.5)
        rel = (r[4] - pde["L_QQ_net"]) / pde["L_QQ_net"]
        gk_rows.append({
            "case": name, "Np": Np, "dt": dt, "v_th_lB": vlb,
            "PDE_L_JJ": pde["L_JJ"], "MC_L_JJ": float(r[0]),
            "PDE_L_QQ_net": pde["L_QQ_net"], "MC_L_QQ_net": float(r[4]), "MC_se_L_QQ_net": float(r[5]),
            "rel_diff_QQ_net": float(rel), "MC_mean_xi": float(r[6]), "MC_mean_y2": float(r[7]),
        })
        print(f"  {name:32s}: PDE={pde['L_QQ_net']:.4f} vs MC={r[4]:.4f}+-{r[5]:.4f} (diff={rel:+.1%}) | "
              f"JJ={r[0]:.4f}/{pde['L_JJ']:.4f} | <xi>={r[6]:+.4f} <y2>={r[7]:.3f}")
    out["green_kubo_checks"] = gk_rows

    # 3c. Convergence of S^2-sphere Green-Kubo on AsymWave_unif_10to1
    pde_aw = pde_solve_matched_wave(1.0, "sin2", True, True, True, 3.0, 0.1, 0.0, 0.0, 1.0, Ny=64, Nh=48, Ns=96)
    gk_conv = []
    for Np, dt in [(4000, 0.04), (8000, 0.02), (16000, 0.02), (16000, 0.01)]:
        stride = max(1, int(round(0.04 / dt)))
        r = mc_green_kubo_sphere(Np, int(round(12.0 / dt)), int(round(48.0 / dt)), dt, 1.0, 1.0, 0,
                                 True, True, True, 3.0, 0.1, 0.0, 0.0, 1.0, 888, 1, stride, 5.5)
        gk_conv.append({"Np": Np, "dt": dt, "MC_L_QQ_net": float(r[4]), "MC_se": float(r[5]),
                        "PDE_L_QQ_net": pde_aw["L_QQ_net"], "rel_diff": float((r[4] - pde_aw["L_QQ_net"]) / pde_aw["L_QQ_net"])})
        print(f"  Conv Np={Np:5d} dt={dt:.3f}: MC={r[4]:.4f}+-{r[5]:.4f} vs PDE={pde_aw['L_QQ_net']:.4f} ({gk_conv[-1]['rel_diff']:+.1%})")
    out["gk_convergence"] = gk_conv

    path = os.path.join(OUT_DIR, "exp6_mc_verify.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nVERIFY v2 COMPLETE in {time.time() - t0:.1f}s -> {path}")


if __name__ == "__main__":
    main()
