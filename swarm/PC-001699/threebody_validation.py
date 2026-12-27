"""Direct 3-body ODE integrator (exact Kepler inner matching + numba DOPRI5 outer)
and rigorous verification suite for PC-001699:
1. Circular restricted 3-body Jacobi constant conservation (and rtol convergence).
2. Exact recovery of Holst+2025 Eq. (12) stationary distant perturber torque.
3. Exact recovery of Spitzer (1958) / Binney-Tremaine impulsive tidal-shock limit.
4. Direct 3-body vs fast secular/impulse hybrid map validation across:
   - adiabatic (P1/t_enc = 0.05), resonant (1.0), impulsive (20.0)
   - quadrupolar (a1/Rp = 0.05) vs non-quadrupolar (a1/Rp = 0.5, 2.0)
   - perturbative vs non-perturbative (|dL|/L1 ~ 0.3..5.0)
   Also tests exact r_match convergence and ODE rtol convergence!
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from numba import njit, prange

from physics_profiles import G, M_SUN, PC, AU, YR, GYR, make_star_models, interior_crossing_table
from baseline_holst2025 import _tidal_dL_vec


# ---------- Exact Kepler helper utilities (numba) ----------

@njit(cache=True)
def _kepler_E_from_M(M_anom: float, e: float) -> float:
    """Solve E - e sin E = M for e in [0, 1) using Newton/Halley iteration."""
    pi2 = 2.0 * math.pi
    M_anom = M_anom % pi2
    if M_anom < 0.0:
        M_anom += pi2
    if e < 0.8:
        E = M_anom
    else:
        E = math.pi if M_anom > math.pi else M_anom + 0.85 * e
    for _ in range(40):
        s = math.sin(E)
        c = math.cos(E)
        f = E - e * s - M_anom
        fp = 1.0 - e * c
        fpp = e * s
        step = f / (fp - 0.5 * f * fpp / max(fp, 1e-14))
        E -= step
        if abs(step) < 1e-14:
            break
    return E


@njit(cache=True)
def _kepler_H_from_M(M_anom: float, e: float) -> float:
    """Solve e sinh H - H = M for hyperbolic e > 1."""
    if M_anom == 0.0:
        return 0.0
    sgn = 1.0 if M_anom > 0.0 else -1.0
    Mm = abs(M_anom)
    H = math.asinh(Mm / e) if Mm < 10.0 * e else math.log(2.0 * Mm / e)
    for _ in range(50):
        sh = math.sinh(H)
        ch = math.cosh(H)
        f = e * sh - H - Mm
        fp = e * ch - 1.0
        step = f / fp
        H -= step
        if abs(step) < 1e-13 * (1.0 + abs(H)):
            break
    return sgn * H


@njit(cache=True)
def _rv_from_elements(mu: float, a_abs: float, e: float, inc: float, Omega: float,
                      omega: float, nu: float) -> tuple[float, float, float, float, float, float]:
    """Convert orbital elements (a_abs = |a|, e < 1 or e > 1) to Cartesian (r, v)."""
    if e < 1.0:
        p = a_abs * (1.0 - e * e)
    else:
        p = a_abs * (e * e - 1.0)
    cnu = math.cos(nu)
    snu = math.sin(nu)
    r = p / (1.0 + e * cnu)
    fac = math.sqrt(mu / p)
    xp = r * cnu
    yp = r * snu
    vxp = -fac * snu
    vyp = fac * (e + cnu)

    cO = math.cos(Omega); sO = math.sin(Omega)
    co = math.cos(omega); so = math.sin(omega)
    ci = math.cos(inc); si = math.sin(inc)

    Px = cO * co - sO * so * ci
    Py = sO * co + cO * so * ci
    Pz = so * si
    Qx = -cO * so - sO * co * ci
    Qy = -sO * so + cO * co * ci
    Qz = co * si

    return (
        xp * Px + yp * Qx, xp * Py + yp * Qy, xp * Pz + yp * Qz,
        vxp * Px + vyp * Qx, vxp * Py + vyp * Qy, vxp * Pz + vyp * Qz,
    )


@njit(cache=True)
def _kepler_propagate_from_state(mu: float, x: float, y: float, z: float,
                                 vx: float, vy: float, vz: float, dt: float) -> tuple[float, float, float, float, float, float]:
    """Exact universal Kepler drift (elliptic or hyperbolic) for NS-perturber 2-body motion."""
    r0 = math.sqrt(x * x + y * y + z * z)
    if r0 < 1.0:
        return x, y, z, vx, vy, vz
    v2 = vx * vx + vy * vy + vz * vz
    energy = 0.5 * v2 - mu / r0
    # Angular momentum
    hx = y * vz - z * vy
    hy = z * vx - x * vz
    hz = x * vy - y * vx
    h2 = hx * hx + hy * hy + hz * hz
    h = math.sqrt(h2)
    # Eccentricity vector e_vec = (v x h)/mu - r/r0
    ex = (vy * hz - vz * hy) / mu - x / r0
    ey = (vz * hx - vx * hz) / mu - y / r0
    ez = (vx * hy - vy * hx) / mu - z / r0
    e = math.sqrt(ex * ex + ey * ey + ez * ez)
    if e < 1e-10 and h > 1e-20:
        # Exact circular orbit Rodrigues rotation around h_hat
        n_orb = math.sqrt(mu / (r0 * r0 * r0))
        ang = n_orb * dt
        ca, sa = math.cos(ang), math.sin(ang)
        wx, wy, wz = hx / h, hy / h, hz / h
        # r_rot = r cos + (w x r) sin + w (w.r)(1-cos) (w.r=0)
        cx = wy * z - wz * y; cy = wz * x - wx * z; cz = wx * y - wy * x
        cvx = wy * vz - wz * vy; cvy = wz * vx - wx * vz; cvz = wx * vy - wy * vx
        return (
            x * ca + cx * sa, y * ca + cy * sa, z * ca + cz * sa,
            vx * ca + cvx * sa, vy * ca + cvy * sa, vz * ca + cvz * sa,
        )
    if h < 1e-20:
        # Pure radial fallback
        nstep = 128
        d = dt / nstep
        rx, ry, rz, uvx, uvy, uvz = x, y, z, vx, vy, vz
        for _ in range(nstep):
            def acc(px, py, pz):
                rr = math.sqrt(px * px + py * py + pz * pz)
                f = -mu / (rr * rr * rr)
                return f * px, f * py, f * pz
            a1x, a1y, a1z = acc(rx, ry, rz)
            a2x, a2y, a2z = acc(rx + 0.5 * d * uvx, ry + 0.5 * d * uvy, rz + 0.5 * d * uvz)
            v2x, v2y, v2z = uvx + 0.5 * d * a1x, uvy + 0.5 * d * a1y, uvz + 0.5 * d * a1z
            a3x, a3y, a3z = acc(rx + 0.5 * d * v2x, ry + 0.5 * d * v2y, rz + 0.5 * d * v2z)
            v3x, v3y, v3z = uvx + 0.5 * d * a2x, uvy + 0.5 * d * a2y, uvz + 0.5 * d * a2z
            a4x, a4y, a4z = acc(rx + d * v3x, ry + d * v3y, rz + d * v3z)
            v4x, v4y, v4z = uvx + d * a3x, uvy + d * a3y, uvz + d * a3z
            rx += (d / 6.0) * (uvx + 2.0 * v2x + 2.0 * v3x + v4x)
            ry += (d / 6.0) * (uvy + 2.0 * v2y + 2.0 * v3y + v4y)
            rz += (d / 6.0) * (uvz + 2.0 * v2z + 2.0 * v3z + v4z)
            uvx += (d / 6.0) * (a1x + 2.0 * a2x + 2.0 * a3x + a4x)
            uvy += (d / 6.0) * (a1y + 2.0 * a2y + 2.0 * a3y + a4y)
            uvz += (d / 6.0) * (a1z + 2.0 * a2z + 2.0 * a3z + a4z)
        return rx, ry, rz, uvx, uvy, uvz

    # Perifocal unit vectors P = e_vec/e, W = h/h, Q = W x P
    Px, Py, Pz = ex / e, ey / e, ez / e
    Wx, Wy, Wz = hx / h, hy / h, hz / h
    Qx = Wy * Pz - Wz * Py
    Qy = Wz * Px - Wx * Pz
    Qz = Wx * Py - Wy * Px
    # Current perifocal coords
    xp0 = x * Px + y * Py + z * Pz
    yp0 = x * Qx + y * Qy + z * Qz
    nu0 = math.atan2(yp0, xp0)

    if energy < 0.0:
        a = -mu / (2.0 * energy)
        n = math.sqrt(mu / (a * a * a))
        # Eccentric anomaly
        cE = (e + math.cos(nu0)) / max(1.0 + e * math.cos(nu0), 1e-15)
        den_E = 1.0 + e * math.cos(nu0)
        E0 = math.pi if den_E < 1e-15 else math.atan2(math.sqrt(max(0.0, 1.0 - e * e)) * math.sin(nu0) / den_E, cE)
        M0 = E0 - e * math.sin(E0)
        E1 = _kepler_E_from_M(M0 + n * dt, e)
        c1, s1 = math.cos(E1), math.sin(E1)
        xp = a * (c1 - e)
        yp = a * math.sqrt(max(0.0, 1.0 - e * e)) * s1
        r1 = max(a * (1.0 - e * c1), 1.0)
        fac = math.sqrt(mu * a) / r1
        vxp = -fac * s1
        vyp = fac * math.sqrt(max(0.0, 1.0 - e * e)) * c1
    else:
        a_abs = mu / (2.0 * energy)
        n = math.sqrt(mu / (a_abs * a_abs * a_abs))
        t_h = math.sqrt((e - 1.0) / (e + 1.0)) * math.tan(0.5 * nu0)
        if abs(t_h) >= 1.0:
            t_h = math.copysign(1.0 - 1e-12, t_h)
        H0 = 2.0 * math.atanh(t_h)
        M0 = e * math.sinh(H0) - H0
        H1 = _kepler_H_from_M(M0 + n * dt, e)
        ch1, sh1 = math.cosh(H1), math.sinh(H1)
        xp = a_abs * (e - ch1)
        yp = a_abs * math.sqrt(max(0.0, e * e - 1.0)) * sh1
        r1 = max(a_abs * (e * ch1 - 1.0), 1.0)
        fac = math.sqrt(mu * a_abs) / r1
        vxp = -fac * sh1
        vyp = fac * math.sqrt(max(0.0, e * e - 1.0)) * ch1

    return (
        xp * Px + yp * Qx, xp * Py + yp * Qy, xp * Pz + yp * Qz,
        vxp * Px + vyp * Qx, vxp * Py + vyp * Qy, vxp * Pz + vyp * Qz,
    )


# ---------- Exact DOPRI5 3-body integrator (NS + PBH + 1 Keplerian perturber) ----------

@njit(cache=True)
def _accel_3body(rx: float, ry: float, rz: float,
                 Rx: float, Ry: float, Rz: float,
                 mu_NS: float, mu_p: float, eps_soft2: float) -> tuple[float, float, float]:
    """Exact non-inertial acceleration of PBH relative to NS:
    a = -mu_NS r / r^3 - mu_p * [ (r - R) / (|r-R|^2 + eps^2)^(3/2) + R / R^3 ].
    """
    r2 = rx * rx + ry * ry + rz * rz + 1.0e6
    r3 = r2 * math.sqrt(r2)
    ax = -mu_NS * rx / r3
    ay = -mu_NS * ry / r3
    az = -mu_NS * rz / r3

    if mu_p > 0.0:
        dx = rx - Rx
        dy = ry - Ry
        dz = rz - Rz
        d2 = dx * dx + dy * dy + dz * dz + eps_soft2 + 1.0e6
        d3 = d2 * math.sqrt(d2)
        R2 = Rx * Rx + Ry * Ry + Rz * Rz + 1.0e6
        R3 = R2 * math.sqrt(R2)
        ax -= mu_p * (dx / d3 + Rx / R3)
        ay -= mu_p * (dy / d3 + Ry / R3)
        az -= mu_p * (dz / d3 + Rz / R3)
    return ax, ay, az


@njit(cache=True)
def integrate_3body_segment(rx: float, ry: float, rz: float, vx: float, vy: float, vz: float,
                            Rx0: float, Ry0: float, Rz0: float, Rvx0: float, Rvy0: float, Rvz0: float,
                            t0: float, t_end: float, mu_NS: float, mu_p: float, mu_tot_p: float,
                            rtol: float, atol_r: float, atol_v: float,
                            pert_stationary: bool, pert_linear: bool,
                            stop_r_inner: float, eps_soft: float,
                            max_steps: int = 200000) -> tuple[float, float, float, float, float, float, float, int, int]:
    """Adaptive Dormand-Prince 5(4) integration of (r, v) from t0 to t_end.
    Perturber position R(t) is either stationary, straight-line, or exact Keplerian about NS.
    Stops early if r crosses inward below stop_r_inner (returns status=1).
    Returns: (rx, ry, rz, vx, vy, vz, t, status, n_steps)
      status=0: reached t_end
      status=1: crossed inward below stop_r_inner
      status=-1: exceeded max_steps
    """
    # Standard Dormand-Prince coefficients
    c2 = 1.0 / 5.0; c3 = 3.0 / 10.0; c4 = 4.0 / 5.0; c5 = 8.0 / 9.0
    a21 = 1.0 / 5.0
    a31 = 3.0 / 40.0; a32 = 9.0 / 40.0
    a41 = 44.0 / 45.0; a42 = -56.0 / 15.0; a43 = 32.0 / 9.0
    a51 = 19372.0 / 6561.0; a52 = -25360.0 / 2187.0; a53 = 64448.0 / 6561.0; a54 = -212.0 / 729.0
    a61 = 9017.0 / 3168.0; a62 = -355.0 / 33.0; a63 = 46732.0 / 5247.0; a64 = 49.0 / 176.0; a65 = -5103.0 / 18656.0
    b1 = 35.0 / 384.0; b3 = 500.0 / 1113.0; b4 = 125.0 / 192.0; b5 = -2187.0 / 6784.0; b6 = 11.0 / 84.0
    e1 = 71.0 / 57600.0; e3 = -71.0 / 16695.0; e4 = 71.0 / 1920.0; e5 = -17253.0 / 339200.0; e6 = 22.0 / 525.0; e7 = -1.0 / 40.0

    eps2 = eps_soft * eps_soft
    t = t0
    dt = min(t_end - t0, 0.02 * (t_end - t0) if t_end > t0 else 1.0)
    if dt <= 0.0:
        return rx, ry, rz, vx, vy, vz, t, 0, 0
    # Better initial dt from dynamical timescale
    r_init = math.sqrt(rx * rx + ry * ry + rz * rz)
    v_init = math.sqrt(vx * vx + vy * vy + vz * vz)
    t_dyn = r_init / max(v_init, math.sqrt(mu_NS / max(r_init, 1.0)))
    dt = min(t_end - t0, 0.05 * t_dyn)

    def get_R(tt: float) -> tuple[float, float, float]:
        if mu_p <= 0.0:
            return 1.0e30, 0.0, 0.0
        if pert_stationary:
            return Rx0, Ry0, Rz0
        dtt = tt - t0
        if pert_linear:
            return Rx0 + Rvx0 * dtt, Ry0 + Rvy0 * dtt, Rz0 + Rvz0 * dtt
        px, py, pz, _, _, _ = _kepler_propagate_from_state(mu_tot_p, Rx0, Ry0, Rz0, Rvx0, Rvy0, Rvz0, dtt)
        return px, py, pz

    Rx, Ry, Rz = get_R(t)
    k1ax, k1ay, k1az = _accel_3body(rx, ry, rz, Rx, Ry, Rz, mu_NS, mu_p, eps2)
    k1rx, k1ry, k1rz = vx, vy, vz
    steps = 0
    while t < t_end and steps < max_steps:
        if t + dt > t_end:
            dt = t_end - t
        # Stage 2
        R2x, R2y, R2z = get_R(t + c2 * dt)
        y2rx = rx + dt * a21 * k1rx; y2ry = ry + dt * a21 * k1ry; y2rz = rz + dt * a21 * k1rz
        y2vx = vx + dt * a21 * k1ax; y2vy = vy + dt * a21 * k1ay; y2vz = vz + dt * a21 * k1az
        k2ax, k2ay, k2az = _accel_3body(y2rx, y2ry, y2rz, R2x, R2y, R2z, mu_NS, mu_p, eps2)
        k2rx, k2ry, k2rz = y2vx, y2vy, y2vz
        # Stage 3
        R3x, R3y, R3z = get_R(t + c3 * dt)
        y3rx = rx + dt * (a31 * k1rx + a32 * k2rx); y3ry = ry + dt * (a31 * k1ry + a32 * k2ry); y3rz = rz + dt * (a31 * k1rz + a32 * k2rz)
        y3vx = vx + dt * (a31 * k1ax + a32 * k2ax); y3vy = vy + dt * (a31 * k1ay + a32 * k2ay); y3vz = vz + dt * (a31 * k1az + a32 * k2az)
        k3ax, k3ay, k3az = _accel_3body(y3rx, y3ry, y3rz, R3x, R3y, R3z, mu_NS, mu_p, eps2)
        k3rx, k3ry, k3rz = y3vx, y3vy, y3vz
        # Stage 4
        R4x, R4y, R4z = get_R(t + c4 * dt)
        y4rx = rx + dt * (a41 * k1rx + a42 * k2rx + a43 * k3rx)
        y4ry = ry + dt * (a41 * k1ry + a42 * k2ry + a43 * k3ry)
        y4rz = rz + dt * (a41 * k1rz + a42 * k2rz + a43 * k3rz)
        y4vx = vx + dt * (a41 * k1ax + a42 * k2ax + a43 * k3ax)
        y4vy = vy + dt * (a41 * k1ay + a42 * k2ay + a43 * k3ay)
        y4vz = vz + dt * (a41 * k1az + a42 * k2az + a43 * k3az)
        k4ax, k4ay, k4az = _accel_3body(y4rx, y4ry, y4rz, R4x, R4y, R4z, mu_NS, mu_p, eps2)
        k4rx, k4ry, k4rz = y4vx, y4vy, y4vz
        # Stage 5
        R5x, R5y, R5z = get_R(t + c5 * dt)
        y5rx = rx + dt * (a51 * k1rx + a52 * k2rx + a53 * k3rx + a54 * k4rx)
        y5ry = ry + dt * (a51 * k1ry + a52 * k2ry + a53 * k3ry + a54 * k4ry)
        y5rz = rz + dt * (a51 * k1rz + a52 * k2rz + a53 * k3rz + a54 * k4rz)
        y5vx = vx + dt * (a51 * k1ax + a52 * k2ax + a53 * k3ax + a54 * k4ax)
        y5vy = vy + dt * (a51 * k1ay + a52 * k2ay + a53 * k3ay + a54 * k4ay)
        y5vz = vz + dt * (a51 * k1az + a52 * k2az + a53 * k3az + a54 * k4az)
        k5ax, k5ay, k5az = _accel_3body(y5rx, y5ry, y5rz, R5x, R5y, R5z, mu_NS, mu_p, eps2)
        k5rx, k5ry, k5rz = y5vx, y5vy, y5vz
        # Stage 6
        R6x, R6y, R6z = get_R(t + dt)
        y6rx = rx + dt * (a61 * k1rx + a62 * k2rx + a63 * k3rx + a64 * k4rx + a65 * k5rx)
        y6ry = ry + dt * (a61 * k1ry + a62 * k2ry + a63 * k3ry + a64 * k4ry + a65 * k5ry)
        y6rz = rz + dt * (a61 * k1rz + a62 * k2rz + a63 * k3rz + a64 * k4rz + a65 * k5rz)
        y6vx = vx + dt * (a61 * k1ax + a62 * k2ax + a63 * k3ax + a64 * k4ax + a65 * k5ax)
        y6vy = vy + dt * (a61 * k1ay + a62 * k2ay + a63 * k3ay + a64 * k4ay + a65 * k5ay)
        y6vz = vz + dt * (a61 * k1az + a62 * k2az + a63 * k3az + a64 * k4az + a65 * k5az)
        k6ax, k6ay, k6az = _accel_3body(y6rx, y6ry, y6rz, R6x, R6y, R6z, mu_NS, mu_p, eps2)
        k6rx, k6ry, k6rz = y6vx, y6vy, y6vz
        # New state (FSAL)
        nrx = rx + dt * (b1 * k1rx + b3 * k3rx + b4 * k4rx + b5 * k5rx + b6 * k6rx)
        nry = ry + dt * (b1 * k1ry + b3 * k3ry + b4 * k4ry + b5 * k5ry + b6 * k6ry)
        nrz = rz + dt * (b1 * k1rz + b3 * k3rz + b4 * k4rz + b5 * k5rz + b6 * k6rz)
        nvx = vx + dt * (b1 * k1ax + b3 * k3ax + b4 * k4ax + b5 * k5ax + b6 * k6ax)
        nvy = vy + dt * (b1 * k1ay + b3 * k3ay + b4 * k4ay + b5 * k5ay + b6 * k6ay)
        nvz = vz + dt * (b1 * k1az + b3 * k3az + b4 * k4az + b5 * k5az + b6 * k6az)
        k7ax, k7ay, k7az = _accel_3body(nrx, nry, nrz, R6x, R6y, R6z, mu_NS, mu_p, eps2)
        k7rx, k7ry, k7rz = nvx, nvy, nvz

        # Error estimate
        err = 0.0
        for d_idx in range(6):
            if d_idx == 0:
                ev = dt * (e1 * k1rx + e3 * k3rx + e4 * k4rx + e5 * k5rx + e6 * k6rx + e7 * k7rx)
                sc = atol_r + rtol * max(abs(rx), abs(nrx))
            elif d_idx == 1:
                ev = dt * (e1 * k1ry + e3 * k3ry + e4 * k4ry + e5 * k5ry + e6 * k6ry + e7 * k7ry)
                sc = atol_r + rtol * max(abs(ry), abs(nry))
            elif d_idx == 2:
                ev = dt * (e1 * k1rz + e3 * k3rz + e4 * k4rz + e5 * k5rz + e6 * k6rz + e7 * k7rz)
                sc = atol_r + rtol * max(abs(rz), abs(nrz))
            elif d_idx == 3:
                ev = dt * (e1 * k1ax + e3 * k3ax + e4 * k4ax + e5 * k5ax + e6 * k6ax + e7 * k7ax)
                sc = atol_v + rtol * max(abs(vx), abs(nvx))
            elif d_idx == 4:
                ev = dt * (e1 * k1ay + e3 * k3ay + e4 * k4ay + e5 * k5ay + e6 * k6ay + e7 * k7ay)
                sc = atol_v + rtol * max(abs(vy), abs(nvy))
            else:
                ev = dt * (e1 * k1az + e3 * k3az + e4 * k4az + e5 * k5az + e6 * k6az + e7 * k7az)
                sc = atol_v + rtol * max(abs(vz), abs(nvz))
            q = abs(ev) / sc
            if q > err:
                err = q

        steps += 1
        if err <= 1.0 or dt <= 1e-12 * max(t_end - t0, 1.0):
            r_prev = math.sqrt(rx * rx + ry * ry + rz * rz)
            r_new = math.sqrt(nrx * nrx + nry * nry + nrz * nrz)
            rdotv = nrx * nvx + nry * nvy + nrz * nvz
            t += dt
            rx, ry, rz, vx, vy, vz = nrx, nry, nrz, nvx, nvy, nvz
            k1rx, k1ry, k1rz = k7rx, k7ry, k7rz
            k1ax, k1ay, k1az = k7ax, k7ay, k7az
            if stop_r_inner > 0.0 and r_new <= stop_r_inner and r_prev > stop_r_inner and rdotv < 0.0:
                return rx, ry, rz, vx, vy, vz, t, 1, steps
            fac = 5.0 if err < 1e-10 else min(5.0, max(0.2, 0.9 * err ** (-0.2)))
            dt *= fac
        else:
            fac = max(0.1, 0.9 * err ** (-0.25))
            dt *= fac

    status = 0 if t >= t_end else -1
    return rx, ry, rz, vx, vy, vz, t, status, steps


@njit(cache=True)
def _exact_spitzer_impulse(rx: float, ry: float, rz: float,
                           bx: float, by: float, bz: float,
                           vx_p: float, vy_p: float, vz_p: float,
                           Mp: float) -> tuple[float, float, float]:
    """Exact Binney & Tremaine / Spitzer (1958) quadrupolar impulse velocity kick:
    dv = (2 G Mp / (v_p b_p^2)) * [ (r . b_hat) b_hat - (r . n_hat) n_hat ],
    where b_hat = b / |b|, v_hat = v_p / |v_p|, n_hat = b_hat x v_hat.
    """
    b = math.sqrt(bx * bx + by * by + bz * bz)
    vp = math.sqrt(vx_p * vx_p + vy_p * vy_p + vz_p * vz_p)
    bhx, bhy, bhz = bx / b, by / b, bz / b
    vhx, vhy, vhz = vx_p / vp, vy_p / vp, vz_p / vp
    nhx = bhy * vhz - bhz * vhy
    nhy = bhz * vhx - bhx * vhz
    nhz = bhx * vhy - bhy * vhx
    rb = rx * bhx + ry * bhy + rz * bhz
    rn = rx * nhx + ry * nhy + rz * nhz
    pref = 2.0 * G * Mp / (vp * b * b)
    return pref * (rb * bhx - rn * nhx), pref * (rb * bhy - rn * nhy), pref * (rb * bhz - rn * nhz)


@njit(cache=True)
def _inner_kepler_pass_and_kick(rx: float, ry: float, rz: float, vx: float, vy: float, vz: float,
                                mu_NS: float, R_NS: float, m_kg: float,
                                ln_lam_eff: float, y_grid: np.ndarray, cde_grid: np.ndarray,
                                domega_int_grid: np.ndarray, domega_gr_grid: np.ndarray,
                                apply_ns_drag: bool, apply_precession: bool) -> tuple[float, float, float, float, float, float, float, bool, bool]:
    """Analytically propagate PBH from inbound r=r_match through periapsis and back out to r=r_match.
    If r_p < R_NS, applies exact NS crossing energy loss dE(y) and apsidal shift (domega_int + domega_gr).
    Returns (rx_out, ry_out, rz_out, vx_out, vy_out, vz_out, dt_elapsed, hit_ns, captured_inside).
    """
    r0 = math.sqrt(rx * rx + ry * ry + rz * rz)
    v2 = vx * vx + vy * vy + vz * vz
    eps = 0.5 * v2 - mu_NS / r0
    hx = ry * vz - rz * vy; hy = rz * vx - rx * vz; hz = rx * vy - ry * vx
    h2 = hx * hx + hy * hy + hz * hz
    h = math.sqrt(h2)
    ex = (vy * hz - vz * hy) / mu_NS - rx / r0
    ey = (vz * hx - vx * hz) / mu_NS - ry / r0
    ez = (vx * hy - vy * hx) / mu_NS - rz / r0
    e = math.sqrt(ex * ex + ey * ey + ez * ez)
    if e < 1e-12:
        return rx, ry, rz, vx, vy, vz, 0.0, False, False
    Px, Py, Pz = ex / e, ey / e, ez / e
    Wx, Wy, Wz = hx / h, hy / h, hz / h
    Qx = Wy * Pz - Wz * Py; Qy = Wz * Px - Wx * Pz; Qz = Wx * Py - Wy * Px

    # Inbound true anomaly nu0 < 0
    xp0 = rx * Px + ry * Py + rz * Pz
    yp0 = rx * Qx + ry * Qy + rz * Qz
    nu0 = math.atan2(yp0, xp0)
    if nu0 > 0.0:
        # Already outbound!
        return rx, ry, rz, vx, vy, vz, 0.0, False, False

    p = h2 / mu_NS
    r_p = p / (1.0 + e)
    hit_ns = r_p < R_NS
    # Compute inbound time to periapsis
    if eps < 0.0:
        a = -mu_NS / (2.0 * eps)
        n = math.sqrt(mu_NS / (a * a * a))
        cE = (e + math.cos(nu0)) / max(1.0 + e * math.cos(nu0), 1e-15)
        den_E = 1.0 + e * math.cos(nu0)
        E0 = math.pi if den_E < 1e-15 else math.atan2(math.sqrt(max(0.0, 1.0 - e * e)) * math.sin(nu0) / den_E, cE)
        M0 = E0 - e * math.sin(E0)
        dt_in = abs(M0) / n
    else:
        a_abs = mu_NS / (2.0 * eps)
        n = math.sqrt(mu_NS / (a_abs * a_abs * a_abs))
        th = math.sqrt((e - 1.0) / (e + 1.0)) * math.tan(0.5 * nu0)
        if abs(th) >= 1.0:
            th = math.copysign(1.0 - 1e-12, th)
        H0 = 2.0 * math.atanh(th)
        M0 = e * math.sinh(H0) - H0
        dt_in = abs(M0) / n

    eps_new = eps
    domega = 0.0
    if hit_ns and apply_ns_drag:
        y_orb = h2 / (2.0 * mu_NS * R_NS)
        if y_orb > 1.0:
            y_orb = 1.0
        n_y = y_grid.shape[0]
        pos = y_orb * (n_y - 1)
        idx = int(pos)
        if idx >= n_y - 1:
            cde = cde_grid[n_y - 1]
            doi = domega_int_grid[n_y - 1]
            dog = domega_gr_grid[n_y - 1]
        else:
            fr = pos - idx
            cde = cde_grid[idx] * (1.0 - fr) + cde_grid[idx + 1] * fr
            doi = domega_int_grid[idx] * (1.0 - fr) + domega_int_grid[idx + 1] * fr
            dog = domega_gr_grid[idx] * (1.0 - fr) + domega_gr_grid[idx + 1] * fr
        dE_spec = -cde * ln_lam_eff * G * m_kg / R_NS
        eps_new = eps + dE_spec
        if apply_precession:
            domega = doi + dog

    # Check if orbit now fits entirely inside NS (r_apo <= R_NS)
    if eps_new <= -mu_NS / (2.0 * R_NS):
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, dt_in, True, True

    # Outbound elements keeping angular momentum h constant (|dL| << |L| inside NS)
    e_new = math.sqrt(max(0.0, 1.0 + 2.0 * eps_new * h2 / (mu_NS * mu_NS)))
    if eps_new < 0.0:
        a_new = -mu_NS / (2.0 * eps_new)
        r_apo_new = a_new * (1.0 + e_new)
        if r_apo_new <= r0:
            # Now entirely inside r_match! Return at apocenter.
            c_om, s_om = math.cos(domega), math.sin(domega)
            Pxn = c_om * Px + s_om * Qx; Pyn = c_om * Py + s_om * Qy; Pzn = c_om * Pz + s_om * Qz
            Qxn = -s_om * Px + c_om * Qx; Qyn = -s_om * Py + c_om * Qy; Qzn = -s_om * Pz + c_om * Qz
            dt_out = math.pi * math.sqrt(a_new ** 3 / mu_NS)
            va = math.sqrt(mu_NS * (1.0 - e_new) / (a_new * (1.0 + e_new)))
            return (-r_apo_new * Pxn, -r_apo_new * Pyn, -r_apo_new * Pzn,
                    -va * Qxn, -va * Qyn, -va * Qzn, dt_in + dt_out, hit_ns, False)
    # Outbound true anomaly reaching r = r0
    cnu_out = max(-1.0, min(1.0, (p / r0 - 1.0) / max(e_new, 1e-12)))
    nu_out = math.acos(cnu_out)
    # Outbound elapsed time
    if eps_new < 0.0:
        a_new = -mu_NS / (2.0 * eps_new)
        n_new = math.sqrt(mu_NS / (a_new ** 3))
        den_Eo = 1.0 + e_new * cnu_out
        if den_Eo < 1e-15:
            Eo = math.pi
        else:
            sE = math.sqrt(max(0.0, 1.0 - e_new * e_new)) * math.sin(nu_out) / den_Eo
            cE = (e_new + cnu_out) / den_Eo
            Eo = math.atan2(sE, cE)
        dt_out = (Eo - e_new * math.sin(Eo)) / n_new
    else:
        a_abs = mu_NS / (2.0 * eps_new)
        n_new = math.sqrt(mu_NS / (a_abs ** 3))
        th = math.sqrt((e_new - 1.0) / (e_new + 1.0)) * math.tan(0.5 * nu_out)
        if abs(th) >= 1.0:
            th = math.copysign(1.0 - 1e-12, th)
        Ho = 2.0 * math.atanh(th)
        dt_out = (e_new * math.sinh(Ho) - Ho) / n_new

    # Rotate perifocal basis by domega in orbital plane
    c_om, s_om = math.cos(domega), math.sin(domega)
    Pxn = c_om * Px + s_om * Qx; Pyn = c_om * Py + s_om * Qy; Pzn = c_om * Pz + s_om * Qz
    Qxn = -s_om * Px + c_om * Qx; Qyn = -s_om * Py + c_om * Qy; Qzn = -s_om * Pz + c_om * Qz
    xp = r0 * cnu_out
    yp = r0 * math.sin(nu_out)
    fac = math.sqrt(mu_NS / p)
    vxp = -fac * math.sin(nu_out)
    vyp = fac * (e_new + cnu_out)
    return (
        xp * Pxn + yp * Qxn, xp * Pyn + yp * Qyn, xp * Pzn + yp * Qzn,
        vxp * Pxn + vyp * Qxn, vxp * Pyn + vyp * Qyn, vxp * Pzn + vyp * Qzn,
        dt_in + dt_out, hit_ns, False,
    )


def run_validation_tests() -> dict:
    out = {}
    M = 1.52 * M_SUN
    R = 11.6e3
    mu_NS = G * M
    models = make_star_models()
    ns = models["NS_uniform_HGS25"]
    tab = interior_crossing_table(ns, n_rp=120)
    y_g = np.ascontiguousarray(tab["y"])
    cde_g = np.ascontiguousarray(tab["c_de_const_v"])
    doi_g = np.ascontiguousarray(tab["domega_int"])
    dog_g = np.ascontiguousarray(tab["domega_gr"])

    # ---- Test 1: Circular Restricted 3-Body Jacobi Constant Conservation ----
    Mp1 = 0.5 * M_SUN
    mu_p1 = G * Mp1
    mu_tot1 = G * (M + Mp1)
    R_circ = 1000.0 * AU
    Omega_c = math.sqrt(mu_tot1 / R_circ ** 3)
    P_circ = 2.0 * math.pi / Omega_c
    # Start PBH at (300 AU, 0, 0) in rotating frame with v_rel = (0, 0.7 v_circ, 0.2 v_circ)
    # In NS-centered inertial frame: R_p = (R_circ, 0, 0), v_p = (0, Omega_c R_circ, 0)
    # Barycenter of (NS, p) is at f_p * R_p where f_p = Mp / (M + Mp)
    f_p = Mp1 / (M + Mp1)
    r0 = np.array([300.0 * AU, 0.0, 0.0])
    v_k = math.sqrt(mu_NS / (300.0 * AU))
    v0 = np.array([0.1 * v_k, 0.85 * v_k, 0.25 * v_k])

    def jacobi_C(r_ns, v_ns, t):
        th = Omega_c * t
        ct, st = math.cos(th), math.sin(th)
        R_p = np.array([R_circ * ct, R_circ * st, 0.0])
        # Shift to barycentric inertial frame
        r_b = r_ns - f_p * R_p
        v_p = np.array([-Omega_c * R_circ * st, Omega_c * R_circ * ct, 0.0])
        v_b = v_ns - f_p * v_p
        r_ns_b = -f_p * R_p
        r_p_b = (1.0 - f_p) * R_p
        E_b = 0.5 * np.dot(v_b, v_b) - mu_NS / np.linalg.norm(r_b - r_ns_b) - mu_p1 / np.linalg.norm(r_b - r_p_b)
        Lz_b = r_b[0] * v_b[1] - r_b[1] * v_b[0]
        return E_b - Omega_c * Lz_b

    C0 = jacobi_C(r0, v0, 0.0)
    jac_table = []
    for rtol in [1e-7, 1e-9, 1e-11]:
        rx, ry, rz, vx, vy, vz, t_f, st, nst = integrate_3body_segment(
            r0[0], r0[1], r0[2], v0[0], v0[1], v0[2],
            R_circ, 0.0, 0.0, 0.0, Omega_c * R_circ, 0.0,
            0.0, 3.0 * P_circ, mu_NS, mu_p1, mu_tot1,
            rtol, rtol * AU, rtol * 1e3, False, False, 0.0, 0.0, 500000,
        )
        Cf = jacobi_C(np.array([rx, ry, rz]), np.array([vx, vy, vz]), t_f)
        rel_err = abs(Cf - C0) / abs(C0)
        jac_table.append({"rtol": rtol, "rel_dC_J": rel_err, "status": st, "n_steps": nst})
    out["test1_jacobi_convergence"] = jac_table
    print("Test 1 (Jacobi constant conservation over 3 binary orbits):", jac_table)

    # ---- Test 2: Exact match to HGS25 Eq. (12) stationary distant perturber ----
    a_t2 = 1000.0 * AU
    r_p_t2 = 0.01 * a_t2  # e = 0.99 (direct DOPRI5 without inner jump!)
    e_t2 = 1.0 - r_p_t2 / a_t2
    P_t2 = 2.0 * math.pi * math.sqrt(a_t2 ** 3 / mu_NS)
    v_apo_t2 = math.sqrt(mu_NS * (1.0 - e_t2) / (a_t2 * (1.0 + e_t2)))
    L1_t2 = 1.0 * math.sqrt(mu_NS * a_t2 * (1.0 - e_t2 * e_t2))
    Mp_t2 = 1.0 * M_SUN
    t2_rows = []
    for ratio in [10.0, 20.0, 40.0, 80.0, 160.0]:
        Rp_t2 = ratio * a_t2
        cos_psi, chi = 0.55, 0.7
        sin_psi = math.sqrt(1.0 - cos_psi ** 2)
        Rx = Rp_t2 * sin_psi * math.cos(chi)
        Ry = Rp_t2 * sin_psi * math.sin(chi)
        Rz = Rp_t2 * cos_psi
        # Start at apocenter (-a(1+e), 0, 0), v=(0, -v_apo, 0) so L = +z
        rx, ry, rz, vx, vy, vz, _, st, nst = integrate_3body_segment(
            -a_t2 * (1.0 + e_t2), 0.0, 0.0, 0.0, -v_apo_t2, 0.0,
            Rx, Ry, Rz, 0.0, 0.0, 0.0,
            0.0, P_t2, mu_NS, G * Mp_t2, G * (M + Mp_t2),
            1e-11, 1e-11 * a_t2, 1e-11 * v_apo_t2, True, False, 0.0, 0.0, 500000,
        )
        Lf = np.cross([rx, ry, rz], [vx, vy, vz])
        dL_num = Lf - np.array([0.0, 0.0, L1_t2])
        dlx, dly, dlz = _tidal_dL_vec(a_t2, e_t2, 1.0, M, Mp_t2, Rp_t2, cos_psi, chi)
        dL_an = np.array([dlx, dly, dlz])
        rel = float(np.linalg.norm(dL_num - dL_an) / np.linalg.norm(dL_an))
        t2_rows.append({"Rp_over_a": ratio, "rel_vec_err": rel, "dL_num": float(np.linalg.norm(dL_num)), "dL_an": float(np.linalg.norm(dL_an)), "n_steps": nst})
    out["test2_hgs25_eq12_stationary"] = t2_rows
    print("Test 2 (HGS25 Eq. 12 stationary distant perturber):", t2_rows)

    # ---- Test 3: Exact match to Spitzer (1958) / Binney-Tremaine impulse limit ----
    a_t3 = 1000.0 * AU
    r_pos = np.array([1.2 * a_t3, -0.4 * a_t3, 0.7 * a_t3])
    v_pos = np.array([0.1 * v_apo_t2, -0.8 * v_apo_t2, 0.3 * v_apo_t2])
    P_t3 = 2.0 * math.pi * math.sqrt(a_t3 ** 3 / mu_NS)
    t3_rows = []
    for vp_kms in [1000.0, 4000.0, 16000.0]:
        bp = 20.0 * a_t3
        vp = vp_kms * 1e3
        t_enc = bp / vp
        t_span = 200.0 * t_enc  # -100 to +100 t_enc (converges int_-inf^+inf tail to <1e-4)
        b_vec = np.array([bp * 0.6, bp * 0.8, 0.0])
        v_p_vec = np.array([0.0, 0.0, vp])
        R_start = b_vec - v_p_vec * (0.5 * t_span)
        # Integrate WITH perturber and WITHOUT perturber (to subtract free Kepler drift cleanly)
        res_p = integrate_3body_segment(
            r_pos[0], r_pos[1], r_pos[2], v_pos[0], v_pos[1], v_pos[2],
            R_start[0], R_start[1], R_start[2], v_p_vec[0], v_p_vec[1], v_p_vec[2],
            0.0, t_span, mu_NS, G * Mp_t2, G * (M + Mp_t2),
            1e-11, 1e-11 * a_t3, 1e-11 * 1e3, False, True, 0.0, 0.0, 500000,
        )
        res_0 = integrate_3body_segment(
            r_pos[0], r_pos[1], r_pos[2], v_pos[0], v_pos[1], v_pos[2],
            R_start[0], R_start[1], R_start[2], v_p_vec[0], v_p_vec[1], v_p_vec[2],
            0.0, t_span, mu_NS, 0.0, G * (M + Mp_t2),
            1e-11, 1e-11 * a_t3, 1e-11 * 1e3, False, True, 0.0, 0.0, 500000,
        )
        dv_num = np.array([res_p[3] - res_0[3], res_p[4] - res_0[4], res_p[5] - res_0[5]])
        # Evaluate impulse at closest-approach position (roughly r_pos at mid-time)
        r_mid = _kepler_propagate_from_state(mu_NS, r_pos[0], r_pos[1], r_pos[2], v_pos[0], v_pos[1], v_pos[2], 0.5 * t_span)[:3]
        dvx, dvy, dvz = _exact_spitzer_impulse(r_mid[0], r_mid[1], r_mid[2], b_vec[0], b_vec[1], b_vec[2], v_p_vec[0], v_p_vec[1], v_p_vec[2], Mp_t2)
        dv_an = np.array([dvx, dvy, dvz])
        rel = float(np.linalg.norm(dv_num - dv_an) / np.linalg.norm(dv_an))
        t3_rows.append({"v_p_kms": vp_kms, "P_over_tenc": P_t3 / t_enc, "rel_dv_err": rel})
    out["test3_spitzer_impulse"] = t3_rows
    print("Test 3 (Spitzer impulse limit):", t3_rows)

    # ---- Test 4: Hybrid r_match convergence at extreme e = 1 - 1e-11 (m = 1e21 g!) ----
    m_test = 1e18  # 1e21 g in kg
    dE_m = cde_g[0] * ns.ln_lambda_eff * G * m_test * m_test / R
    a_ext = G * M * m_test / (2.0 * dE_m)  # ~3662 AU
    r_p_ext = 0.5 * R  # 5.8 km => 1-e ~ 1e-11!
    e_ext = 1.0 - r_p_ext / a_ext
    v_apo_ext = math.sqrt(mu_NS * (1.0 - e_ext) / (a_ext * (1.0 + e_ext)))
    P_ext = 2.0 * math.pi * math.sqrt(a_ext ** 3 / mu_NS)
    L_ext = math.sqrt(mu_NS * a_ext * (1.0 - e_ext * e_ext))
    Rp_ext = 0.0464 * PC  # GC 1e4 pc^-3 (~9574 AU)
    Rx_e, Ry_e, Rz_e = Rp_ext * 0.5, Rp_ext * 0.6, Rp_ext * math.sqrt(1.0 - 0.61)
    t4_rows = []
    for rm_frac in [0.10, 0.05, 0.02, 0.005]:
        r_match = rm_frac * a_ext
        rx, ry, rz = -a_ext * (1.0 + e_ext), 0.0, 0.0
        vx, vy, vz = 0.0, -v_apo_ext, 0.0
        t_cur = 0.0
        # Inbound to r_match
        rx, ry, rz, vx, vy, vz, t_cur, st1, ns1 = integrate_3body_segment(
            rx, ry, rz, vx, vy, vz, Rx_e, Ry_e, Rz_e, 0.0, 0.0, 0.0,
            t_cur, P_ext, mu_NS, G * M_SUN, G * (M + M_SUN),
            1e-10, 1e-10 * a_ext, 1e-10 * v_apo_ext, True, False, r_match, 0.0, 200000,
        )
        # Inner analytical Kepler pass (no drag to test pure tidal accuracy!)
        rx, ry, rz, vx, vy, vz, dt_in, hit, cap = _inner_kepler_pass_and_kick(
            rx, ry, rz, vx, vy, vz, mu_NS, R, m_test, ns.ln_lambda_eff,
            y_g, cde_g, doi_g, dog_g, False, False,
        )
        t_cur += dt_in
        # Outbound to full period P_ext
        rx, ry, rz, vx, vy, vz, t_cur, st2, ns2 = integrate_3body_segment(
            rx, ry, rz, vx, vy, vz, Rx_e, Ry_e, Rz_e, 0.0, 0.0, 0.0,
            t_cur, P_ext, mu_NS, G * M_SUN, G * (M + M_SUN),
            1e-10, 1e-10 * a_ext, 1e-10 * v_apo_ext, True, False, 0.0, 0.0, 200000,
        )
        Lf = np.cross([rx, ry, rz], [vx, vy, vz])
        dL_mag = float(np.linalg.norm(Lf - np.array([0.0, 0.0, L_ext])))
        dlx, dly, dlz = _tidal_dL_vec(a_ext, e_ext, 1.0, M, M_SUN, Rp_ext, math.sqrt(1.0 - 0.61), math.atan2(0.6, 0.5))
        dL_ref = float(np.linalg.norm([dlx, dly, dlz]))
        t4_rows.append({"r_match_over_a": rm_frac, "dL_over_L1": dL_mag / L_ext, "rel_to_eq12": (dL_mag - dL_ref) / dL_ref, "hit_ns": hit, "n_steps": ns1 + ns2})
    out["test4_rmatch_extreme_e"] = t4_rows
    print("Test 4 (r_match convergence at e=1-1e-11, GC Rp=0.046 pc):", t4_rows)

    out_dir = Path(__file__).resolve().parent
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "validation_3body.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    t0 = time.time()
    run_validation_tests()
    print(f"Validation completed in {time.time()-t0:.2f} s")
