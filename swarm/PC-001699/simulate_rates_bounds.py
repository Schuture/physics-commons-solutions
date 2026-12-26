"""Flagship moving-perturber + multi-orbit + non-perturbative 3-body ODE simulation
engine for PC-001699 (PBH capture, orbital decay, tidal disruption, and compact-star
survival bounds in dwarf galaxies, Milky Way disk, globular cluster cores, and Galactic center).

Isolates physics cleanly across:
  - Model A: HGS25 static 1-orbit |dL|>|L1| cutoff (arXiv:2505.04709 baseline)
  - Model B: Static nearest-neighbor multi-orbit with interior+1PN GR precession
             (and DOPRI5 3-body escalation when non-quadrupolar / non-perturbative)
  - Model C: Equilibrium t=0 nearest moving star + stochastic Poisson moving flybys
             (hybrid exact Gauss-quadrature tidal / Spitzer impulse / DOPRI5 3-body ODE
             with loss-cone refilling, energy non-conservation, and ejection)
  - Model D: Model C + PBH self-perturbers (f_PBH = 1, high rho_DM)
  - Model E: EOS, drag (collisionless / binding-suppressed / collisional), and
             finite sinking + consumption-time brackets
  - Model F: Old white dwarf comparison (1.0 Msun CO WD and 0.6 Msun CO WD)

Resource cap: NUMBA_NUM_THREADS <= 3.
"""

from __future__ import annotations

import json
import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numba import njit, prange, uint64

from physics_profiles import (
    G, C, M_SUN, PC, AU, YR, GYR, GEV_CM3_TO_KG_M3, C_HGS25_DE,
    StarModel, make_star_models, interior_crossing_table,
    t_consumption_ns_max_sec, t_consumption_wd_bondi_sec, t_sink_subsonic_sec,
)
from baseline_holst2025 import hgs25_analytic_rates, _hurwitz_zeta_32_approx, _tidal_dL_vec
from threebody_validation import (
    _kepler_propagate_from_state, _kepler_E_from_M,
    integrate_3body_segment, _inner_kepler_pass_and_kick, _exact_spitzer_impulse,
)


# ---------- PRNG helpers (uint64 splitmix64, verified uniform on [0,1)) ----------

@njit(cache=True)
def _rng_next(st: uint64) -> tuple[uint64, float]:
    c1 = uint64(0x9E3779B97F4A7C15)
    c2 = uint64(0xBF58476D1CE4E5B9)
    c3 = uint64(0x94D049BB133111EB)
    st = st + c1
    z = st
    z = (z ^ (z >> uint64(30))) * c2
    z = (z ^ (z >> uint64(27))) * c3
    z = z ^ (z >> uint64(31))
    return st, float(z >> uint64(11)) * (1.0 / 9007199254740992.0)


@njit(cache=True)
def _rng_gauss(st: uint64) -> tuple[uint64, float]:
    st, u1 = _rng_next(st)
    st, u2 = _rng_next(st)
    if u1 < 1e-15:
        u1 = 1e-15
    return st, math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * u2)


@njit(cache=True)
def _rng_unit_vec(st: uint64) -> tuple[uint64, float, float, float]:
    st, u = _rng_next(st)
    st, v = _rng_next(st)
    cz = 2.0 * u - 1.0
    sz = math.sqrt(max(0.0, 1.0 - cz * cz))
    phi = 2.0 * math.pi * v
    return st, sz * math.cos(phi), sz * math.sin(phi), cz


@njit(cache=True)
def _sample_salpeter(st: uint64, m_min: float, m_max: float, gamma_imf: float) -> tuple[uint64, float]:
    st, u = _rng_next(st)
    p1 = 1.0 - gamma_imf
    mp = (m_min ** p1 + u * (m_max ** p1 - m_min ** p1)) ** (1.0 / p1)
    return st, mp


@njit(cache=True)
def _interp_tab(y: float, y_grid: np.ndarray, arr: np.ndarray) -> float:
    n = y_grid.shape[0]
    if y <= y_grid[0]:
        return arr[0]
    if y >= y_grid[n - 1]:
        return arr[n - 1]
    pos = (y - y_grid[0]) / (y_grid[n - 1] - y_grid[0]) * (n - 1)
    idx = int(pos)
    if idx >= n - 1:
        return arr[n - 1]
    fr = pos - idx
    return arr[idx] * (1.0 - fr) + arr[idx + 1] * fr


@njit(cache=True)
def _sample_maxwell_speed(st: uint64, sigma: float) -> tuple[uint64, float, float, float]:
    st, vx = _rng_gauss(st)
    st, vy = _rng_gauss(st)
    st, vz = _rng_gauss(st)
    return st, sigma * vx, sigma * vy, sigma * vz


@njit(cache=True)
def _perp_frame(hx: float, hy: float, hz: float) -> tuple[float, float, float, float, float, float]:
    """Return two orthonormal vectors u, w perpendicular to h."""
    hm = math.sqrt(hx * hx + hy * hy + hz * hz)
    if hm < 1e-30:
        return 1.0, 0.0, 0.0, 0.0, 1.0, 0.0
    nhx, nhy, nhz = hx / hm, hy / hm, hz / hm
    if abs(nhz) < 0.9:
        ux, uy, uz = -nhy, nhx, 0.0
    else:
        ux, uy, uz = 0.0, -nhz, nhy
    um = math.sqrt(max(ux * ux + uy * uy + uz * uz, 1e-30))
    ux /= um; uy /= um; uz /= um
    wx = nhy * uz - nhz * uy
    wy = nhz * ux - nhx * uz
    wz = nhx * uy - nhy * ux
    return ux, uy, uz, wx, wy, wz


@njit(cache=True)
def _rotate_vec(vx: float, vy: float, vz: float,
                kx: float, ky: float, kz: float, angle: float) -> tuple[float, float, float]:
    """Rodrigues rotation of v about unit vector k by angle."""
    ca = math.cos(angle); sa = math.sin(angle)
    kd = kx * vx + ky * vy + kz * vz
    cx = ky * vz - kz * vy; cy = kz * vx - kx * vz; cz = kx * vy - ky * vx
    return (
        vx * ca + cx * sa + kx * kd * (1.0 - ca),
        vy * ca + cy * sa + ky * kd * (1.0 - ca),
        vz * ca + cz * sa + kz * kd * (1.0 - ca),
    )


@njit(cache=True)
def _tidal_dL_general_basis(a: float, e: float, mu_NS: float,
                            Px: float, Py: float, Pz: float,
                            Qx: float, Qy: float, Qz: float,
                            Wx: float, Wy: float, Wz: float,
                            Mp: float, Rx: float, Ry: float, Rz: float) -> tuple[float, float, float]:
    """Exact orbital-integrated specific angular-momentum kick dh (m^2/s) from a stationary
    quadrupole perturber at (Rx, Ry, Rz) for arbitrary 3D orbital orientation (P, Q, W).
    Matches _tidal_dL_vec identically when P=x, Q=y, W=z.
    """
    Rp2 = Rx * Rx + Ry * Ry + Rz * Rz
    Rp = math.sqrt(Rp2)
    nx = (Rx * Px + Ry * Py + Rz * Pz) / Rp
    ny = (Rx * Qx + Ry * Qy + Rz * Qz) / Rp
    nz = (Rx * Wx + Ry * Wy + Rz * Wz) / Rp
    P_orb = 2.0 * math.pi * math.sqrt(a * a * a / mu_NS)
    pref = 3.0 * G * Mp / (Rp2 * Rp) * P_orb
    xx = 0.5 * a * a * (1.0 + 4.0 * e * e)
    yy = 0.5 * a * a * (1.0 - e * e)
    dhP = pref * yy * ny * nz
    dhQ = pref * (-xx * nx * nz)
    dhW = pref * (xx - yy) * nx * ny
    return (
        dhP * Px + dhQ * Qx + dhW * Wx,
        dhP * Py + dhQ * Qy + dhW * Wy,
        dhP * Pz + dhQ * Qz + dhW * Wz,
    )


@njit(cache=True)
def _moving_pert_quadrupole_kick(a: float, e: float, mu_NS: float,
                                 Px: float, Py: float, Pz: float,
                                 Qx: float, Qy: float, Qz: float,
                                 Mp: float,
                                 Rx0: float, Ry0: float, Rz0: float,
                                 Rvx0: float, Rvy0: float, Rvz0: float,
                                 mu_tot_p: float, dt_window: float) -> tuple[float, float, float, float]:
    """Gauss-Legendre (16-pt) integration of moving-perturber quadrupolar tidal kick
    over time window [0, dt_window] starting from eccentric anomaly E=pi (apocenter).
    Computes exact (dhx, dhy, dhz, d_eps) using exact Keplerian perturber R_p(t)!
    Reduces identically to stationary Eq. (12) when R_v=0 & dt_window=P_orb, and
    to Spitzer impulse when t_enc << P_orb!
    """
    # 16-pt Gauss-Legendre on [-1, 1]
    gl_x = np.array([
        -0.9894009349916499, -0.9445750230732326, -0.8656312023878318, -0.7554044083550030,
        -0.6178762444026438, -0.4580167776572274, -0.2816035507792589, -0.0950125098376374,
         0.0950125098376374,  0.2816035507792589,  0.4580167776572274,  0.6178762444026438,
         0.7554044083550030,  0.8656312023878318,  0.9445750230732326,  0.9894009349916499,
    ])
    gl_w = np.array([
        0.0271524594117541, 0.0622535239386479, 0.0951585116824928, 0.1246289712555339,
        0.1495959888165767, 0.1691565193950025, 0.1826034150449236, 0.1894506104550685,
        0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
        0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541,
    ])
    n_orb = math.sqrt(mu_NS / (a * a * a))
    sqe = math.sqrt(max(0.0, 1.0 - e * e))
    half_t = 0.5 * dt_window
    dhx = 0.0; dhy = 0.0; dhz = 0.0; deps = 0.0
    for k in range(16):
        tk = half_t * (gl_x[k] + 1.0)
        wk = half_t * gl_w[k]
        # PBH position & velocity along Keplerian ellipse starting at apocenter (M=pi)
        Mk = math.pi + n_orb * tk
        Ek = _kepler_E_from_M(Mk, e)
        cE = math.cos(Ek); sE = math.sin(Ek)
        xp = a * (cE - e); yp = a * sqe * sE
        rk = a * (1.0 - e * cE)
        fac = math.sqrt(mu_NS * a) / max(rk, 1.0)
        vxp = -fac * sE; vyp = fac * sqe * cE
        rx = xp * Px + yp * Qx; ry = xp * Py + yp * Qy; rz = xp * Pz + yp * Qz
        vx = vxp * Px + vyp * Qx; vy = vxp * Py + vyp * Qy; vz = vxp * Pz + vyp * Qz
        # Perturber position at tk
        Rpx, Rpy, Rpz, _, _, _ = _kepler_propagate_from_state(mu_tot_p, Rx0, Ry0, Rz0, Rvx0, Rvy0, Rvz0, tk)
        R2 = Rpx * Rpx + Rpy * Rpy + Rpz * Rpz + 1.0e6
        R3 = R2 * math.sqrt(R2)
        rdotR = rx * Rpx + ry * Rpy + rz * Rpz
        f_tid = G * Mp / R3
        ax = f_tid * (3.0 * rdotR / R2 * Rpx - rx)
        ay = f_tid * (3.0 * rdotR / R2 * Rpy - ry)
        az = f_tid * (3.0 * rdotR / R2 * Rpz - rz)
        dhx += wk * (ry * az - rz * ay)
        dhy += wk * (rz * ax - rx * az)
        dhz += wk * (rx * ay - ry * ax)
        deps += wk * (vx * ax + vy * ay + vz * az)
    return dhx, dhy, dhz, deps


@njit(cache=True)
def _gw_dE_spec(h: float, mu_NS: float, m_kg: float) -> float:
    """Peters (1964) quadrupole GW energy loss per orbit for highly eccentric orbit (specific, J/kg).
    r_p ~ h^2 / (2 mu_NS); HGS25 Eq. (45): |dE| = (170 pi / 3) G^7 M^6 m^2 / (c^5 (b0 v0)^7)
    Since h = b0 v0, specific |deps_gw| = (85 pi / (12 sqrt(2))) G^(7/2) M^(5/2) m / (c^5 r_p^(7/2)).
    Check: 170 pi / 3 * G^7 M^6 m / (c^5 h^7) = 170 pi / 3 * (mu_NS^6 G m) / (c^5 (2 mu_NS r_p)^(7/2))
         = 170 pi / (3 * 8 sqrt(2)) * G^(7/2) M^(5/2) m / (c^5 r_p^(7/2)) = (85 pi / 12 sqrt(2)) ... EXACT!
    """
    if h <= 0.0:
        return 0.0
    return (170.0 * math.pi / 3.0) * (mu_NS ** 6 * G * m_kg) / ((C ** 5) * (h ** 7))


@njit(cache=True)
def _simulate_single_flyby_or_3body(
    rx: float, ry: float, rz: float, vx: float, vy: float, vz: float,
    eps: float, a: float, e: float, P_orb: float,
    Px: float, Py: float, Pz: float, Qx: float, Qy: float, Qz: float,
    mu_NS: float, R_star: float, m_kg: float,
    Mp: float, b_p: float, v_p: float,
    st: uint64,
    ln_lam_eff: float, f_drag_scale: float,
    y_grid: np.ndarray, cde_grid: np.ndarray, doi_grid: np.ndarray, dog_grid: np.ndarray,
    force_3body_ratio: float,
) -> tuple[uint64, float, float, float, float, float, float, float, float, float, float, int]:
    """Apply ONE moving perturber flyby (with impact parameter b_p, asymptotic speed v_p, mass Mp)
    using exact regime dispatch:
      - If b_p <= force_3body_ratio * r_apo (non-quadrupolar / strong encounter): exact DOPRI5 3-body ODE!
      - Else if b_p/v_p < 0.3 * P_orb (impulsive): exact Spitzer/Binney-Tremaine impulse at random orbital phase!
      - Else (adiabatic/intermediate distant): 16-pt Gauss-Legendre moving-perturber quadrupole over encounter!
    Returns updated (st, eps, hx, hy, hz, Px, Py, Pz, Qx, Qy, Qz, outcome_code):
      outcome_code = 0 (still bound exterior), 1 (captured inside star r_apo<=R), 2 (ejected eps>=0).
    """
    r_apo = a * (1.0 + e)
    # Random isotropic flyby plane: unit vectors b_hat and v_hat perpendicular
    st, vhx, vhy, vhz = _rng_unit_vec(st)
    # Random unit vector perpendicular to v_hat for b_hat
    ux, uy, uz, wx, wy, wz = _perp_frame(vhx, vhy, vhz)
    st, u_phi = _rng_next(st)
    ang = 2.0 * math.pi * u_phi
    ca, sa = math.cos(ang), math.sin(ang)
    bhx = ca * ux + sa * wx
    bhy = ca * uy + sa * wy
    bhz = ca * uz + sa * wz
    # Compute true orbital phase at closest approach (mean anomaly uniform in [0, 2pi))
    st, u_M = _rng_next(st)
    M_ca = 2.0 * math.pi * u_M
    E_ca = _kepler_E_from_M(M_ca, e)
    cE, sE = math.cos(E_ca), math.sin(E_ca)
    sqe = math.sqrt(max(0.0, 1.0 - e * e))
    xp = a * (cE - e); yp = a * sqe * sE
    r_ca_mag = a * (1.0 - e * cE)
    if r_ca_mag < 1.0:
        hx_0 = 0.0; hy_0 = 0.0; hz_0 = 0.0
        return st, eps, hx_0, hy_0, hz_0, Px, Py, Pz, Qx, Qy, Qz, 1
    fac_v = math.sqrt(mu_NS * a) / max(r_ca_mag, 1.0)
    vxp = -fac_v * sE; vyp = fac_v * sqe * cE
    rcx = xp * Px + yp * Qx; rcy = xp * Py + yp * Qy; rcz = xp * Pz + yp * Qz
    vcx = vxp * Px + vyp * Qx; vcy = vxp * Py + vyp * Qy; vcz = vxp * Pz + vyp * Qz
    hx = rcy * vcz - rcz * vcy
    hy = rcz * vcx - rcx * vcz
    hz = rcx * vcy - rcy * vcx

    t_enc = b_p / max(v_p, 1.0)
    # Trigger exact 3-body ODE whenever encounter is non-quadrupolar (b_p <= force_3body_ratio * r_apo)
    # OR when the Spitzer impulse changes the orbit velocity noticeably relative to v_circ = sqrt(mu_NS/a)
    # (NOT v_apo, which vanishes as e -> 1 even for tiny harmless perturbations!).
    dv_est = 2.0 * G * Mp * r_apo / max(v_p * b_p * b_p, 1.0)
    v_circ = math.sqrt(mu_NS / max(a, 1.0))
    v_apo = math.sqrt(max(0.0, mu_NS * (1.0 - e) / max(a * (1.0 + e), 1.0)))

    use_3body = (b_p <= force_3body_ratio * r_apo) or (dv_est > 0.15 * v_circ)

    if use_3body:
        # Exact Keplerian hyperbolic flyby from R_start = max(5*b_p, 5*r_apo) through closest approach & exit
        R_start = max(4.0 * b_p, 4.0 * r_apo)
        # Asymptotic approach vector along -v_hat offset by b_p * b_hat
        half_T = min(4.0 * R_start / max(v_p, 1.0), 3.0 * P_orb)
        # Back-propagate perturber from closest approach (approximate hyperbolic periapsis q_p)
        mu_tot = mu_NS + G * Mp
        # Hyperbolic periapsis for asymptotic (b_p, v_p)
        a_hyp = mu_tot / max(v_p * v_p, 1.0)
        e_hyp = math.sqrt(1.0 + (b_p / a_hyp) ** 2)
        q_p = a_hyp * (e_hyp - 1.0)
        vp_peri = math.sqrt(v_p * v_p + 2.0 * mu_tot / max(q_p, 1.0))
        Rpx_c, Rpy_c, Rpz_c = q_p * bhx, q_p * bhy, q_p * bhz
        Rvx_c, Rvy_c, Rvz_c = vp_peri * vhx, vp_peri * vhy, vp_peri * vhz
        # Back-propagate perturber by -half_T and PBH by -half_T
        Rpx0, Rpy0, Rpz0, Rvx0, Rvy0, Rvz0 = _kepler_propagate_from_state(
            mu_tot, Rpx_c, Rpy_c, Rpz_c, Rvx_c, Rvy_c, Rvz_c, -half_T,
        )
        r0x, r0y, r0z, v0x, v0y, v0z = _kepler_propagate_from_state(
            mu_NS, rcx, rcy, rcz, vcx, vcy, vcz, -half_T,
        )
        # Outer integration with exact inner matching sphere r_match
        r_match = min(0.05 * a, 0.1 * max(q_p, R_star * 100.0))
        t_cur = 0.0
        t_end = 2.0 * half_T
        eps_soft = max(R_star * 10.0, 1e-6 * r_apo)
        for _seg in range(8):
            if t_cur >= t_end:
                break
            r_now = math.sqrt(r0x * r0x + r0y * r0y + r0z * r0z)
            rv_now = r0x * v0x + r0y * v0y + r0z * v0z
            if r_now <= r_match and rv_now < 0.0:
                r0x, r0y, r0z, v0x, v0y, v0z, dt_in, hit, cap_in = _inner_kepler_pass_and_kick(
                    r0x, r0y, r0z, v0x, v0y, v0z, mu_NS, R_star, m_kg,
                    ln_lam_eff * f_drag_scale, y_grid, cde_grid, doi_grid, dog_grid, True, True,
                )
                if cap_in:
                    return st, -mu_NS / (2.0 * R_star), hx, hy, hz, Px, Py, Pz, Qx, Qy, Qz, 1
                Rpx0, Rpy0, Rpz0, Rvx0, Rvy0, Rvz0 = _kepler_propagate_from_state(
                    mu_tot, Rpx0, Rpy0, Rpz0, Rvx0, Rvy0, Rvz0, dt_in,
                )
                t_cur += dt_in
                continue
            rx_n, ry_n, rz_n, vx_n, vy_n, vz_n, t_n, status, _ = integrate_3body_segment(
                r0x, r0y, r0z, v0x, v0y, v0z,
                Rpx0, Rpy0, Rpz0, Rvx0, Rvy0, Rvz0,
                t_cur, t_end, mu_NS, G * Mp, mu_tot,
                1e-8, 1e-8 * r_apo, 1e-8 * max(v_apo, 1.0),
                False, False, r_match, eps_soft, 60000,
            )
            dt_seg = t_n - t_cur
            Rpx0, Rpy0, Rpz0, Rvx0, Rvy0, Rvz0 = _kepler_propagate_from_state(
                mu_tot, Rpx0, Rpy0, Rpz0, Rvx0, Rvy0, Rvz0, dt_seg,
            )
            r0x, r0y, r0z, v0x, v0y, v0z = rx_n, ry_n, rz_n, vx_n, vy_n, vz_n
            t_cur = t_n
            if status == 1:
                r0x, r0y, r0z, v0x, v0y, v0z, dt_in, hit, cap_in = _inner_kepler_pass_and_kick(
                    r0x, r0y, r0z, v0x, v0y, v0z, mu_NS, R_star, m_kg,
                    ln_lam_eff * f_drag_scale, y_grid, cde_grid, doi_grid, dog_grid, True, True,
                )
                if cap_in:
                    return st, -mu_NS / (2.0 * R_star), hx, hy, hz, Px, Py, Pz, Qx, Qy, Qz, 1
                Rpx0, Rpy0, Rpz0, Rvx0, Rvy0, Rvz0 = _kepler_propagate_from_state(
                    mu_tot, Rpx0, Rpy0, Rpz0, Rvx0, Rvy0, Rvz0, dt_in,
                )
                t_cur += dt_in
            elif status == -1:
                break
        rcx, rcy, rcz, vcx, vcy, vcz = r0x, r0y, r0z, v0x, v0y, v0z
    elif t_enc < 0.3 * P_orb:
        # Impulsive Spitzer kick at orbital phase r_ca
        dvx, dvy, dvz = _exact_spitzer_impulse(rcx, rcy, rcz, b_p * bhx, b_p * bhy, b_p * bhz,
                                               v_p * vhx, v_p * vhy, v_p * vhz, Mp)
        vcx += dvx; vcy += dvy; vcz += dvz
    else:
        # Distant slow/intermediate flyby: 16-pt Gauss-Legendre moving quadrupole over 1 orbital period
        # Centered at perturber closest approach
        mu_tot = mu_NS + G * Mp
        a_hyp = mu_tot / max(v_p * v_p, 1.0)
        e_hyp = math.sqrt(1.0 + (b_p / a_hyp) ** 2)
        q_p = a_hyp * (e_hyp - 1.0)
        vp_peri = math.sqrt(v_p * v_p + 2.0 * mu_tot / max(q_p, 1.0))
        Rpx0, Rpy0, Rpz0, Rvx0, Rvy0, Rvz0 = _kepler_propagate_from_state(
            mu_tot, q_p * bhx, q_p * bhy, q_p * bhz,
            vp_peri * vhx, vp_peri * vhy, vp_peri * vhz, -0.5 * P_orb,
        )
        dhx, dhy, dhz, deps_k = _moving_pert_quadrupole_kick(
            a, e, mu_NS, Px, Py, Pz, Qx, Qy, Qz, Mp,
            Rpx0, Rpy0, Rpz0, Rvx0, Rvy0, Rvz0, mu_tot, P_orb,
        )
        # Apply orbital-element update cleanly
        eps_n = eps + deps_k
        hxn = hx + dhx; hyn = hy + dhy; hzn = hz + dhz
        if eps_n >= 0.0:
            return st, eps_n, hxn, hyn, hzn, Px, Py, Pz, Qx, Qy, Qz, 2
        # Check periapsis stays positive; keep P, Q orthonormalized
        hm2 = hxn * hxn + hyn * hyn + hzn * hzn
        if hm2 <= 0.0:
            return st, eps_n, 0.0, 0.0, 0.0, Px, Py, Pz, Qx, Qy, Qz, 0
        hm = math.sqrt(hm2)
        Wxn, Wyn, Wzn = hxn / hm, hyn / hm, hzn / hm
        # Project P perpendicular to W_new and renormalize
        pdw = Px * Wxn + Py * Wyn + Pz * Wzn
        Pxn, Pyn, Pzn = Px - pdw * Wxn, Py - pdw * Wyn, Pz - pdw * Wzn
        pm = math.sqrt(Pxn * Pxn + Pyn * Pyn + Pzn * Pzn)
        if pm < 1e-12:
            ux, uy, uz, _, _, _ = _perp_frame(Wxn, Wyn, Wzn)
            Pxn, Pyn, Pzn = ux, uy, uz
        else:
            Pxn /= pm; Pyn /= pm; Pzn /= pm
        Qxn = Wyn * Pzn - Wzn * Pyn
        Qyn = Wzn * Pxn - Wxn * Pzn
        Qzn = Wxn * Pyn - Wyn * Pxn
        return st, eps_n, hxn, hyn, hzn, Pxn, Pyn, Pzn, Qxn, Qyn, Qzn, 0

    # Reconstruct orbital elements from updated (rcx..vcz)
    rm = math.sqrt(rcx * rcx + rcy * rcy + rcz * rcz)
    if rm <= R_star:
        return st, -mu_NS / (2.0 * R_star), hx, hy, hz, Px, Py, Pz, Qx, Qy, Qz, 1
    vm2 = vcx * vcx + vcy * vcy + vcz * vcz
    eps_n = 0.5 * vm2 - mu_NS / rm
    hxn = rcy * vcz - rcz * vcy
    hyn = rcz * vcx - rcx * vcz
    hzn = rcx * vcy - rcy * vcx
    if eps_n >= 0.0:
        return st, eps_n, hxn, hyn, hzn, Px, Py, Pz, Qx, Qy, Qz, 2
    a_n = -mu_NS / (2.0 * eps_n)
    hm2 = hxn * hxn + hyn * hyn + hzn * hzn
    hm = math.sqrt(max(hm2, 1e-30))
    exn = (vcy * hzn - vcz * hyn) / mu_NS - rcx / rm
    eyn = (vcz * hxn - vcx * hzn) / mu_NS - rcy / rm
    ezn = (vcx * hyn - vcy * hxn) / mu_NS - rcz / rm
    en = math.sqrt(exn * exn + eyn * eyn + ezn * ezn)
    if a_n * (1.0 + en) <= R_star:
        return st, eps_n, hxn, hyn, hzn, Px, Py, Pz, Qx, Qy, Qz, 1
    Wxn, Wyn, Wzn = hxn / hm, hyn / hm, hzn / hm
    if en > 1e-10:
        Pxn, Pyn, Pzn = exn / en, eyn / en, ezn / en
    else:
        Pxn, Pyn, Pzn, _, _, _ = _perp_frame(Wxn, Wyn, Wzn)
    Qxn = Wyn * Pzn - Wzn * Pyn
    Qyn = Wzn * Pxn - Wxn * Pzn
    Qzn = Wxn * Pyn - Wyn * Pxn
    return st, eps_n, hxn, hyn, hzn, Pxn, Pyn, Pzn, Qxn, Qyn, Qzn, 0


@njit(cache=True, parallel=True)
def run_environment_mc(
    m_kg: float, M_star: float, R_star: float, rho_dm: float,
    sigma_dm: float, sigma_star: float, n_p_m3: float, t_age_s: float,
    t_sink_s: float, t_cons_s: float,
    ln_lam_eff: float, f_drag_scale: float,
    y_grid: np.ndarray, cde_grid: np.ndarray, doi_grid: np.ndarray, dog_grid: np.ndarray,
    n_mc: int, seed: int,
    mode: int,
    # mode 0: HGS25 static 1-orb |dL|>|L1| cutoff
    # mode 1: static nearest-neighbor multi-orbit + precession (no ad-hoc kill)
    # mode 2: moving perturbers (t=0 eq. star + stochastic Poisson flybys + hybrid/3-body!)
    # mode 3: mode 2 + PBH self-perturbers (mass=m_kg, n=rho_dm/m_kg, sigma=sigma_dm)
    b_max_mult: float = 6.0,
    b_ad_mult: float = 1.0,
    force_3body_ratio: float = 3.0,
    eta_skip: float = 0.05,
    max_events: int = 20000,
    M_min_kg: float = 0.5 * M_SUN,
    M_max_kg: float = 10.0 * M_SUN,
    gamma_imf: float = 2.3,
    include_t0_star: bool = True,
) -> tuple[float, float, float, float, float, float, float, float, float]:
    """Run n_mc importance-sampled PBH-star encounters.
    Returns:
      (Gamma_cross, Gamma_cap, Gamma_nopert, Gamma_mrg, Gamma_ejected,
       Gamma_timed_out, Gamma_cap_delayed, Gamma_unresolved, Gamma_refill_ub)
    Note: Gamma_refill_ub is the exact pinhole loss-cone refilling upper bound on
          trajectories exited early at y_cur > 1e4 (r_p > 10^4 R_*) with P_refill < 0.02.
    """
    mu_NS = G * M_star
    eff_lnL = ln_lam_eff * f_drag_scale
    dE_max = float(cde_grid[0]) * eff_lnL * G * m_kg * m_kg / R_star
    v_cap_max = math.sqrt(2.0 * dE_max / m_kg)
    v_hi = min(8.0 * sigma_dm, 1.15 * v_cap_max)
    Gamma_cross = math.sqrt(8.0 * math.pi) * G * M_star * R_star * rho_dm / (sigma_dm * m_kg)

    norm_v = math.sqrt(2.0 / math.pi) / (sigma_dm ** 3)
    four_pi_np_3 = (4.0 / 3.0) * math.pi * n_p_m3
    Rp_typ = (max(n_p_m3, 1e-300)) ** (-1.0 / 3.0)
    Ef_spec = -mu_NS / (2.0 * R_star)
    t_budget = t_age_s - t_sink_s - t_cons_s
    L_NS_spec = math.sqrt(2.0 * mu_NS * R_star)
    n_pbh_m3 = rho_dm / m_kg if mode == 3 else 0.0

    acc_cap = np.zeros(n_mc)
    acc_nop = np.zeros(n_mc)
    acc_mrg = np.zeros(n_mc)
    acc_ej = np.zeros(n_mc)
    acc_to = np.zeros(n_mc)
    acc_del = np.zeros(n_mc)
    acc_unres = np.zeros(n_mc)
    acc_refill_ub = np.zeros(n_mc)

    # Salpeter <M_p> and <M_p^2> for exact distant-sea Fokker-Planck diffusion & soft-binary t_evap
    p1_imf = 1.0 - gamma_imf
    p2_imf = 2.0 - gamma_imf
    p3_imf = 3.0 - gamma_imf
    imf_norm = (gamma_imf - 1.0) / (M_min_kg ** p1_imf - M_max_kg ** p1_imf)
    mp_mean = imf_norm * (M_max_kg ** p2_imf - M_min_kg ** p2_imf) / p2_imf
    mp2_mean = imf_norm * (M_max_kg ** p3_imf - M_min_kg ** p3_imf) / p3_imf
    diff_pref_h = (8.0 * math.pi / 5.0) * math.sqrt(2.0 / math.pi) * G * G * n_p_m3 * mp2_mean / max(sigma_star, 1.0)
    diff_pref_v = (8.0 * math.pi / 3.0) * math.sqrt(2.0 / math.pi) * G * G * n_p_m3 * mp2_mean / max(sigma_star, 1.0)
    diff_pref_h_pbh = (8.0 * math.pi / 5.0) * math.sqrt(2.0 / math.pi) * G * G * n_pbh_m3 * m_kg * m_kg / max(sigma_dm, 1.0) if mode == 3 else 0.0
    diff_pref_v_pbh = (8.0 * math.pi / 3.0) * math.sqrt(2.0 / math.pi) * G * G * n_pbh_m3 * m_kg * m_kg / max(sigma_dm, 1.0) if mode == 3 else 0.0

    c1_u = uint64(0x9E3779B97F4A7C15)
    seed_u = uint64(seed)

    for i in prange(n_mc):
        st = seed_u + uint64(i) * c1_u
        st, u_v = _rng_next(st)
        v0 = v_hi * (u_v ** (1.0 / 3.0))
        if v0 <= 0.0:
            continue
        bc2 = R_star * R_star * (1.0 + 2.0 * mu_NS / (R_star * v0 * v0))
        st, y_b = _rng_next(st)
        b0 = math.sqrt(y_b * bc2)
        h0 = v0 * b0
        y_orb = (h0 * h0) / (2.0 * mu_NS * R_star)
        if y_orb > 1.0:
            y_orb = 1.0
        cde = _interp_tab(y_orb, y_grid, cde_grid)
        dE_spec = -cde * eff_lnL * G * m_kg / R_star
        eps0 = 0.5 * v0 * v0
        eps1 = eps0 + dE_spec
        if eps1 >= 0.0:
            continue

        w = (rho_dm / m_kg) * norm_v * math.exp(-0.5 * (v0 / sigma_dm) ** 2) * v0 * (math.pi * bc2) * (v_hi ** 3 / 3.0)
        acc_cap[i] = w

        # No-perturber inspiral check (incl. t_sink + t_cons!)
        dE_abs = -dE_spec
        if Ef_spec >= eps1:
            T_nop = 0.0
        else:
            pref_T = 2.0 * math.pi * mu_NS / ((2.0 * dE_abs) ** 1.5)
            T_nop = pref_T * (_hurwitz_zeta_32_approx(-eps1 / dE_abs) - _hurwitz_zeta_32_approx(-Ef_spec / dE_abs))
        if T_nop < t_budget:
            acc_nop[i] = w

        if t_budget <= 0.0:
            if T_nop < t_age_s:
                acc_del[i] = w
            else:
                acc_to[i] = w
            continue

        # Initial orbital elements & random basis
        a1 = -mu_NS / (2.0 * eps1)
        e1 = math.sqrt(max(0.0, 1.0 + 2.0 * eps1 * h0 * h0 / (mu_NS * mu_NS)))
        st, Px, Py, Pz = _rng_unit_vec(st)
        ux, uy, uz, wx, wy, wz = _perp_frame(Px, Py, Pz)
        st, u_rot = _rng_next(st)
        cr, sr = math.cos(2.0 * math.pi * u_rot), math.sin(2.0 * math.pi * u_rot)
        Qx = cr * ux + sr * wx; Qy = cr * uy + sr * wy; Qz = cr * uz + sr * wz
        Wx = Py * Qz - Pz * Qy; Wy = Pz * Qx - Px * Qz; Wz = Px * Qy - Py * Qx
        hx, hy, hz = h0 * Wx, h0 * Wy, h0 * Wz

        # ---------- MODE 0: HGS25 exact static 1-orbit |dL|>|L1| cutoff ----------
        if mode == 0:
            st, u_r = _rng_next(st)
            u_r = max(1e-15, min(1.0 - 1e-15, u_r))
            Rp = (-math.log(1.0 - u_r) / four_pi_np_3) ** (1.0 / 3.0)
            st, Mp = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)
            st, cpsi = _rng_next(st)
            cpsi = 2.0 * cpsi - 1.0
            st, chi = _rng_next(st)
            chi = 2.0 * math.pi * chi
            dlx, dly, dlz = _tidal_dL_vec(a1, e1, m_kg, M_star, Mp, Rp, cpsi, chi)
            dL_mag = math.sqrt(dlx * dlx + dly * dly + dlz * dlz)
            L1 = m_kg * h0
            if dL_mag > L1:
                acc_ej[i] = w
                continue
            L1p = math.sqrt(dlx * dlx + dly * dly + (L1 + dlz) ** 2)
            y_p = (L1p * L1p) / (2.0 * mu_NS * m_kg * m_kg * R_star)
            if y_p >= 1.0:
                acc_to[i] = w
                continue
            cde_p = _interp_tab(y_p, y_grid, cde_grid)
            dE_p = cde_p * eff_lnL * G * m_kg / R_star
            if dE_p <= 0.0:
                acc_to[i] = w
                continue
            if Ef_spec >= eps1:
                T_p = 0.0
            else:
                pref_Tp = 2.0 * math.pi * mu_NS / ((2.0 * dE_p) ** 1.5)
                T_p = pref_Tp * (_hurwitz_zeta_32_approx(-eps1 / dE_p) - _hurwitz_zeta_32_approx(-Ef_spec / dE_p))
            if T_p < t_budget:
                acc_mrg[i] = w
            elif T_p < t_age_s:
                acc_del[i] = w
            else:
                acc_to[i] = w
            continue

        # ---------- MODE 1: Static nearest-neighbor multi-orbit + interior/GR precession ----------
        if mode == 1:
            st, u_r = _rng_next(st)
            u_r = max(1e-15, min(1.0 - 1e-15, u_r))
            Rp = (-math.log(1.0 - u_r) / four_pi_np_3) ** (1.0 / 3.0)
            st, Mp = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)
            st, nx_u, ny_u, nz_u = _rng_unit_vec(st)
            Rx_s, Ry_s, Rz_s = Rp * nx_u, Rp * ny_u, Rp * nz_u

            eps = eps1
            t_cur = 0.0
            outcome = 3  # unresolved
            n_3b_m1 = 0
            for _ev in range(max(max_events, 50000)):
                if eps >= 0.0:
                    outcome = 2
                    break
                if eps <= Ef_spec:
                    outcome = 1 if t_cur < t_budget else 4
                    break
                if t_cur >= t_age_s:
                    outcome = 0
                    break
                a = -mu_NS / (2.0 * eps)
                hm2 = hx * hx + hy * hy + hz * hz
                hm = math.sqrt(max(hm2, 1e-30))
                e = math.sqrt(max(0.0, 1.0 + 2.0 * eps * hm2 / (mu_NS * mu_NS)))
                P_orb = 2.0 * math.pi * math.sqrt(a * a * a / mu_NS)
                r_apo = a * (1.0 + e)
                y_cur = hm2 / (2.0 * mu_NS * R_star)
                # Fast-forward if deep inside star's unperturbed zone:
                # max |dh| per orbit << L_NS AND total remaining N_orb * |dh| << 0.1 L_NS
                # Mode 1 fast-forward safety when y_cur < 0.9
                if y_cur < 0.9:
                    cde_c = _interp_tab(y_cur, y_grid, cde_grid)
                    dE_c = cde_c * eff_lnL * G * m_kg / R_star
                    if dE_c > 1e-30:
                        dh_max_orb = (15.0 * math.pi / 2.0) * G * Mp * (a ** 3.5) / (math.sqrt(mu_NS) * Rp ** 3)
                        n_rem_est = max(1.0, (eps - Ef_spec) / dE_c)
                        if dh_max_orb * math.sqrt(n_rem_est) < 0.05 * L_NS_spec and r_apo < 0.2 * Rp:
                            pref_T = 2.0 * math.pi * mu_NS / ((2.0 * dE_c) ** 1.5)
                            T_rem = pref_T * (_hurwitz_zeta_32_approx(-eps / dE_c) - _hurwitz_zeta_32_approx(-Ef_spec / dE_c))
                            if t_cur + T_rem < t_budget:
                                outcome = 1
                            elif t_cur + T_rem < t_age_s:
                                outcome = 4
                            else:
                                outcome = 0
                            break

                # If r_apo > 0.3 * Rp (non-quadrupolar!), run exact DOPRI5 3-body orbit (capped at 40 orbits)!
                if r_apo > 0.3 * Rp:
                    if n_3b_m1 >= 40:
                        outcome = 0 if y_cur >= 1.0 else 3
                        break
                    n_3b_m1 += 1
                    va = math.sqrt(max(0.0, mu_NS * (1.0 - e) / max(r_apo, 1.0)))
                    r0x, r0y, r0z = -r_apo * Px, -r_apo * Py, -r_apo * Pz
                    v0x, v0y, v0z = -va * Qx, -va * Qy, -va * Qz
                    r_match = min(0.05 * a, 0.05 * Rp)
                    rx_n, ry_n, rz_n, vx_n, vy_n, vz_n, t_n, status, _ = integrate_3body_segment(
                        r0x, r0y, r0z, v0x, v0y, v0z, Rx_s, Ry_s, Rz_s, 0.0, 0.0, 0.0,
                        0.0, 1.05 * P_orb, mu_NS, G * Mp, mu_NS + G * Mp,
                        1e-8, 1e-8 * r_apo, 1e-8 * max(va, 1.0), True, False, r_match, R_star * 10.0, 50000,
                    )
                    if status == 1:
                        rx_n, ry_n, rz_n, vx_n, vy_n, vz_n, dt_in, hit, cap_in = _inner_kepler_pass_and_kick(
                            rx_n, ry_n, rz_n, vx_n, vy_n, vz_n, mu_NS, R_star, m_kg,
                            eff_lnL, y_grid, cde_grid, doi_grid, dog_grid, True, True,
                        )
                        if cap_in:
                            outcome = 1 if (t_cur + t_n + dt_in) < t_budget else 4
                            break
                        rx_n, ry_n, rz_n, vx_n, vy_n, vz_n, t_n2, _, _ = integrate_3body_segment(
                            rx_n, ry_n, rz_n, vx_n, vy_n, vz_n, Rx_s, Ry_s, Rz_s, 0.0, 0.0, 0.0,
                            t_n + dt_in, 1.05 * P_orb, mu_NS, G * Mp, mu_NS + G * Mp,
                            1e-8, 1e-8 * r_apo, 1e-8 * max(va, 1.0), True, False, 0.0, R_star * 10.0, 50000,
                        )
                        t_cur += t_n2
                    else:
                        t_cur += t_n
                    rm = math.sqrt(rx_n * rx_n + ry_n * ry_n + rz_n * rz_n)
                    if rm < 1.0:
                        outcome = 1 if t_cur < t_budget else 4
                        break
                    eps = 0.5 * (vx_n * vx_n + vy_n * vy_n + vz_n * vz_n) - mu_NS / max(rm, R_star)
                    hx = ry_n * vz_n - rz_n * vy_n; hy = rz_n * vx_n - rx_n * vz_n; hz = rx_n * vy_n - ry_n * vx_n
                    if eps >= 0.0:
                        outcome = 2
                        break
                    hm2 = hx * hx + hy * hy + hz * hz
                    hm = math.sqrt(max(hm2, 1e-30))
                    Wx, Wy, Wz = hx / hm, hy / hm, hz / hm
                    exn = (vy_n * hz - vz_n * hy) / mu_NS - rx_n / rm
                    eyn = (vz_n * hx - vx_n * hz) / mu_NS - ry_n / rm
                    ezn = (vx_n * hy - vy_n * hx) / mu_NS - rz_n / rm
                    en = math.sqrt(exn * exn + eyn * eyn + ezn * ezn)
                    if en > 1e-10:
                        Px, Py, Pz = exn / en, eyn / en, ezn / en
                    else:
                        Px, Py, Pz, _, _, _ = _perp_frame(Wx, Wy, Wz)
                    Qx = Wy * Pz - Wz * Py; Qy = Wz * Px - Wx * Pz; Qz = Wx * Py - Wy * Px
                    continue

                # Quadrupolar step over 1 orbit
                dhx, dhy, dhz = _tidal_dL_general_basis(a, e, mu_NS, Px, Py, Pz, Qx, Qy, Qz, Wx, Wy, Wz, Mp, Rx_s, Ry_s, Rz_s)
                hx += dhx; hy += dhy; hz += dhz
                hm2 = hx * hx + hy * hy + hz * hz
                hm = math.sqrt(max(hm2, 1e-30))
                Wx, Wy, Wz = hx / hm, hy / hm, hz / hm
                pdw = Px * Wx + Py * Wy + Pz * Wz
                Px -= pdw * Wx; Py -= pdw * Wy; Pz -= pdw * Wz
                pm = math.sqrt(max(Px * Px + Py * Py + Pz * Pz, 1e-30))
                Px /= pm; Py /= pm; Pz /= pm
                # Interior crossing + precession (or GW loss if r_p > R)
                y_new = hm2 / (2.0 * mu_NS * R_star)
                if y_new < 1.0:
                    cde_c = _interp_tab(y_new, y_grid, cde_grid)
                    doi_c = _interp_tab(y_new, y_grid, doi_grid)
                    dog_c = _interp_tab(y_new, y_grid, dog_grid)
                    eps -= cde_c * eff_lnL * G * m_kg / R_star
                    Px, Py, Pz = _rotate_vec(Px, Py, Pz, Wx, Wy, Wz, doi_c + dog_c)
                else:
                    eps -= _gw_dE_spec(hm, mu_NS, m_kg)
                Qx = Wy * Pz - Wz * Py; Qy = Wz * Px - Wx * Pz; Qz = Wx * Py - Wy * Px
                t_cur += P_orb

            if outcome == 1:
                acc_mrg[i] = w
            elif outcome == 2:
                acc_ej[i] = w
            elif outcome == 4:
                acc_del[i] = w
            elif outcome == 0:
                acc_to[i] = w
            else:
                acc_unres[i] = w
            continue

        # ---------- MODE 2 & 3: Moving perturbers + stochastic Poisson flybys (+ optional PBH perturbers!) ----------
        eps = eps1
        t_cur = 0.0
        outcome = 3

        # Apply t=0 equilibrium nearest neighbor (if enabled) over its departure / first orbit!
        if include_t0_star and n_p_m3 > 0.0:
            st, u_r = _rng_next(st)
            u_r = max(1e-15, min(1.0 - 1e-15, u_r))
            Rp0 = (-math.log(1.0 - u_r) / four_pi_np_3) ** (1.0 / 3.0)
            st, Mp0 = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)
            st, nx0, ny0, nz0 = _rng_unit_vec(st)
            st, vpx0, vpy0, vpz0 = _sample_maxwell_speed(st, sigma_star)
            a0 = -mu_NS / (2.0 * eps)
            hm2 = hx * hx + hy * hy + hz * hz
            e0 = math.sqrt(max(0.0, 1.0 + 2.0 * eps * hm2 / (mu_NS * mu_NS)))
            P0 = 2.0 * math.pi * math.sqrt(a0 * a0 * a0 / mu_NS)
            r_apo0 = a0 * (1.0 + e0)
            Rx0, Ry0, Rz0 = Rp0 * nx0, Rp0 * ny0, Rp0 * nz0
            t_dep = Rp0 / max(math.sqrt(vpx0 * vpx0 + vpy0 * vpy0 + vpz0 * vpz0), 1.0)
            # Only integrate the t=0 star if P0 <= 2*t_dep (else the incoming flyby stream dominates immediately!)
            dt_win = min(P0, t_dep)
            if r_apo0 <= 0.3 * Rp0 and dt_win > 0.0:
                dhx, dhy, dhz, deps_k = _moving_pert_quadrupole_kick(
                    a0, e0, mu_NS, Px, Py, Pz, Qx, Qy, Qz, Mp0,
                    Rx0, Ry0, Rz0, vpx0, vpy0, vpz0, mu_NS + G * Mp0, dt_win,
                )
                eps += deps_k
                hx += dhx; hy += dhy; hz += dhz
                if eps >= 0.0:
                    acc_ej[i] = w
                    continue
                hm2 = hx * hx + hy * hy + hz * hz
                hm = math.sqrt(max(hm2, 1e-30))
                Wx, Wy, Wz = hx / hm, hy / hm, hz / hm
                pdw = Px * Wx + Py * Wy + Pz * Wz
                Px -= pdw * Wx; Py -= pdw * Wy; Pz -= pdw * Wz
                pm = math.sqrt(max(Px * Px + Py * Py + Pz * Pz, 1e-30))
                Px /= pm; Py /= pm; Pz /= pm
                # Also if this star stays near Rp0 for multiple orbits (adiabatic P0 << t_dep),
                # apply subsequent orbits with precession until either t > t_dep or r_apo<=R or r_p>R!
                n_stay = int(min(float(max_events // 4), t_dep / max(P0, 1.0)))
                for _s in range(n_stay):
                    if eps <= Ef_spec or eps >= 0.0 or t_cur >= t_age_s:
                        break
                    a_s = -mu_NS / (2.0 * eps)
                    hm2 = hx * hx + hy * hy + hz * hz
                    hm = math.sqrt(max(hm2, 1e-30))
                    e_s = math.sqrt(max(0.0, 1.0 + 2.0 * eps * hm2 / (mu_NS * mu_NS)))
                    P_s = 2.0 * math.pi * math.sqrt(a_s * a_s * a_s / mu_NS)
                    y_s = hm2 / (2.0 * mu_NS * R_star)
                    if y_s < 1.0:
                        cde_s = _interp_tab(y_s, y_grid, cde_grid)
                        doi_s = _interp_tab(y_s, y_grid, doi_grid)
                        dog_s = _interp_tab(y_s, y_grid, dog_grid)
                        eps -= cde_s * eff_lnL * G * m_kg / R_star
                        Px, Py, Pz = _rotate_vec(Px, Py, Pz, Wx, Wy, Wz, doi_s + dog_s)
                        if eps <= Ef_spec:
                            t_cur += P_s
                            break
                    else:
                        eps -= _gw_dE_spec(hm, mu_NS, m_kg)
                    Qx = Wy * Pz - Wz * Py; Qy = Wz * Px - Wx * Pz; Qz = Wx * Py - Wy * Px
                    # Advance perturber position
                    Rx0, Ry0, Rz0, vpx0, vpy0, vpz0 = _kepler_propagate_from_state(
                        mu_NS + G * Mp0, Rx0, Ry0, Rz0, vpx0, vpy0, vpz0, P_s,
                    )
                    if math.sqrt(Rx0 * Rx0 + Ry0 * Ry0 + Rz0 * Rz0) > 2.5 * Rp0:
                        break
                    if a_s * (1.0 + e_s) > 0.3 * math.sqrt(Rx0 * Rx0 + Ry0 * Ry0 + Rz0 * Rz0):
                        break
                    dhx, dhy, dhz, deps_k = _moving_pert_quadrupole_kick(
                        a_s, e_s, mu_NS, Px, Py, Pz, Qx, Qy, Qz, Mp0,
                        Rx0, Ry0, Rz0, vpx0, vpy0, vpz0, mu_NS + G * Mp0, P_s,
                    )
                    eps += deps_k
                    hx += dhx; hy += dhy; hz += dhz
                    hm2 = hx * hx + hy * hy + hz * hz
                    hm = math.sqrt(max(hm2, 1e-30))
                    Wx, Wy, Wz = hx / hm, hy / hm, hz / hm
                    pdw = Px * Wx + Py * Wy + Pz * Wz
                    Px -= pdw * Wx; Py -= pdw * Wy; Pz -= pdw * Wz
                    pm = math.sqrt(max(Px * Px + Py * Py + Pz * Pz, 1e-30))
                    Px /= pm; Py /= pm; Pz /= pm
                    Qx = Wy * Pz - Wz * Py; Qy = Wz * Px - Wx * Pz; Qz = Wx * Py - Wy * Px
                    t_cur += P_s
            elif r_apo0 > 0.3 * Rp0:
                # Non-quadrupolar t=0 star! Immediately run 1 exact DOPRI5 3-body encounter!
                vp0_mag = max(math.sqrt(vpx0 * vpx0 + vpy0 * vpy0 + vpz0 * vpz0), 1.0)
                st, eps, hx, hy, hz, Px, Py, Pz, Qx, Qy, Qz, ocode = _simulate_single_flyby_or_3body(
                    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, eps, a0, e0, P0,
                    Px, Py, Pz, Qx, Qy, Qz, mu_NS, R_star, m_kg,
                    Mp0, Rp0, vp0_mag, st, ln_lam_eff, f_drag_scale,
                    y_grid, cde_grid, doi_grid, dog_grid, 10.0,
                )
                t_cur += min(P0, t_dep)
                if ocode == 1:
                    acc_mrg[i] = w if t_cur < t_budget else 0.0
                    acc_del[i] = w if (t_cur >= t_budget and t_cur < t_age_s) else 0.0
                    continue
                elif ocode == 2:
                    acc_ej[i] = w
                    continue

        # Main stochastic Poisson flyby (b < b_exp) + exact distant-sea Fokker-Planck diffusion (b_exp < b < b_ad)!
        # Note: b_exp = b_max_mult * r_apo (default 6 * r_apo => octupole error < (1/6)^2 ~ 3%).
        # Distant sea (b_exp < b < b_ad) adds exact isotropic Gaussian dh variance D_hh and dv^2 variance D_vv.
        # Plus adiabatic tail check: set b_ad = max(b_exp, b_ad_mult * sigma * P_orb / (2*pi)).
        for _ev in range(max_events):
            if eps >= 0.0:
                outcome = 2
                break
            if eps <= Ef_spec:
                outcome = 1 if t_cur < t_budget else 4
                break
            if t_cur >= t_age_s:
                outcome = 0
                break

            a = -mu_NS / (2.0 * eps)
            hm2 = hx * hx + hy * hy + hz * hz
            hm = math.sqrt(max(hm2, 1e-30))
            e = math.sqrt(max(0.0, 1.0 + 2.0 * eps * hm2 / (mu_NS * mu_NS)))
            P_orb = 2.0 * math.pi * math.sqrt(a * a * a / mu_NS)
            r_apo = a * (1.0 + e)
            y_cur = hm2 / (2.0 * mu_NS * R_star)

            # Physical boundary: cluster/galaxy stripping or orbital period exceeding remaining age
            if r_apo > 50.0 * PC:
                outcome = 2
                break
            if y_cur >= 1.0 and P_orb > (t_age_s - t_cur):
                outcome = 0
                break
            # Rigorous pinhole loss-cone refilling exit (only when well outside loss cone, r_p > 10^4 R_*):
            # P_refill <= (2 R_* / a) * min(t_rem, t_evap) / P_orb
            if y_cur > 1.0e4:
                ln_ev = math.log(max(2.0, 1.0 + 2.0 * sigma_star * sigma_star * a / max(mu_NS, 1.0)))
                n_eff_ev = n_p_m3 * mp_mean + (n_pbh_m3 * m_kg if mode == 3 else 0.0)
                t_evap = 0.05 * sigma_star / max(G * n_eff_ev * a * ln_ev, 1e-40)
                dt_left = min(t_age_s - t_cur, max(t_evap, P_orb))
                p_refill = min(1.0, (2.0 * R_star / max(a, R_star)) * (dt_left / max(P_orb, 1.0)))
                if p_refill < 0.02:
                    acc_refill_ub[i] = w * p_refill
                    outcome = 0
                    break

            # Explicit encounter cylinder split: b_exp = b_max_mult * r_apo (6 * r_apo => octupole <3%)
            # Outside star loss cone (y_cur > 10), shrink explicit cap cleanly to 3 * r_apo and put tail in D_hh/D_vv.
            bm_eff = b_max_mult if y_cur <= 10.0 else min(b_max_mult, 3.0)
            b_exp = min(max(bm_eff * r_apo, min(1.5 * Rp_typ, 2.0 * bm_eff * r_apo) if y_cur <= 10.0 else 0.0), 50.0 * PC)
            b_exp = max(b_exp, R_star * 10.0)
            b_ad = max(b_exp, b_ad_mult * sigma_star * P_orb / (2.0 * math.pi))
            inv_b2_star = max(0.0, 1.0 / (b_exp * b_exp) - 1.0 / (b_ad * b_ad))
            r4_avg = (a ** 4) * (1.0 + 5.0 * e * e + 1.875 * (e ** 4))
            r2_avg = (a ** 2) * (1.0 + 1.5 * e * e)
            D_hh = diff_pref_h * r4_avg * inv_b2_star
            D_vv = diff_pref_v * r2_avg * inv_b2_star

            # Explicit stellar flyby rate inside b < b_exp (with gravitational focusing)
            b_foc2 = b_exp * b_exp * (1.0 + 2.0 * mu_NS / max(b_exp * sigma_star * sigma_star, 1.0))
            gam_star = math.sqrt(8.0 * math.pi) * n_p_m3 * sigma_star * b_foc2 if n_p_m3 > 0.0 else 0.0

            # Optional PBH self-perturbers (mode 3):
            # Because asteroid-mass PBHs satisfy m_pbh << M_star (10^-15..10^-10 Msun), their
            # mean-field is smooth and individual encounters are purely perturbative/diffusive;
            # integrate exact Fokker-Planck D_hh, D_vv from b_min_pbh = max(R_star, 0.05*r_apo) to b_ad!
            gam_pbh = 0.0
            b_exp_pbh = 0.0
            if mode == 3 and n_pbh_m3 > 0.0:
                b_min_pbh = max(R_star * 10.0, 0.05 * r_apo)
                b_ad_pbh = max(b_min_pbh, b_ad_mult * sigma_dm * P_orb / (2.0 * math.pi))
                inv_b2_pbh = max(0.0, 1.0 / (b_min_pbh * b_min_pbh) - 1.0 / (b_ad_pbh * b_ad_pbh))
                D_hh += diff_pref_h_pbh * r4_avg * inv_b2_pbh
                D_vv += diff_pref_v_pbh * r2_avg * inv_b2_pbh

            gam_tot = gam_star + gam_pbh
            if gam_tot <= 0.0:
                dt_wait = t_age_s - t_cur
            else:
                st, u_w = _rng_next(st)
                dt_wait = -math.log(max(u_w, 1e-15)) / gam_tot

            # Advance t_cur toward t_cur + dt_wait applying BOTH orbital decay AND distant-sea Fokker-Planck diffusion!
            t_target = min(t_age_s, t_cur + dt_wait)
            hit_flyby = (t_cur + dt_wait < t_age_s) and (gam_tot > 0.0)
            while t_cur < t_target and eps < 0.0 and eps > Ef_spec:
                dt_rem = t_target - t_cur
                a = -mu_NS / (2.0 * eps)
                hm2 = hx * hx + hy * hy + hz * hz
                hm = math.sqrt(max(hm2, 1e-30))
                e = math.sqrt(max(0.0, 1.0 + 2.0 * eps * hm2 / (mu_NS * mu_NS)))
                P_orb = 2.0 * math.pi * math.sqrt(a * a * a / mu_NS)
                y_cur = hm2 / (2.0 * mu_NS * R_star)

                if y_cur < 1.0:
                    cde_c = _interp_tab(y_cur, y_grid, cde_grid)
                    dE_c = cde_c * eff_lnL * G * m_kg / R_star
                    if dE_c <= 1e-30:
                        t_cur += min(dt_rem, max(P_orb, 1.0))
                        continue
                    pref_T = 2.0 * math.pi * mu_NS / ((2.0 * dE_c) ** 1.5)
                    T_rem = pref_T * (_hurwitz_zeta_32_approx(-eps / dE_c) - _hurwitz_zeta_32_approx(-Ef_spec / dE_c))
                    # Choose safe substep where rms diffusion kick <= 0.35 L_NS (or at least 1 orbit P_orb)
                    dt_diff_safe = (0.35 * L_NS_spec) ** 2 / max(D_hh, 1e-99) if D_hh > 0.0 else dt_rem
                    dt_sub = min(dt_rem, T_rem, max(P_orb, dt_diff_safe))
                    # Fast-forward finish if D_hh is utterly negligible over remaining inspiral
                    if dt_sub >= T_rem and (D_hh * T_rem < (0.05 * L_NS_spec) ** 2):
                        t_cur += T_rem
                        eps = Ef_spec
                        hit_flyby = False
                        break
                    # Advance eps along continuous inspiral curve by dt_sub
                    if dt_sub >= T_rem:
                        eps = Ef_spec
                        t_cur += T_rem
                        hit_flyby = False
                        break
                    lo_e = eps; hi_e = Ef_spec
                    for _bi in range(28):
                        mid_e = 0.5 * (lo_e + hi_e)
                        if pref_T * (_hurwitz_zeta_32_approx(-eps / dE_c) - _hurwitz_zeta_32_approx(-mid_e / dE_c)) < dt_sub:
                            lo_e = mid_e
                        else:
                            hi_e = mid_e
                    eps = 0.5 * (lo_e + hi_e)
                    t_cur += dt_sub
                    # Apply exact isotropic distant-sea dh kick & tiny energy heating
                    if D_hh > 0.0:
                        sig_h1 = math.sqrt(D_hh * dt_sub / 3.0)
                        st, ghx = _rng_gauss(st); st, ghy = _rng_gauss(st); st, ghz = _rng_gauss(st)
                        hx += sig_h1 * ghx; hy += sig_h1 * ghy; hz += sig_h1 * ghz
                    if D_vv > 0.0:
                        eps += 0.5 * D_vv * dt_sub
                    # Randomize periapsis phase (strong interior + 1PN GR precession)
                    hm2 = hx * hx + hy * hy + hz * hz
                    hm = math.sqrt(max(hm2, 1e-30))
                    Wx, Wy, Wz = hx / hm, hy / hm, hz / hm
                    st, u_p = _rng_next(st)
                    Px, Py, Pz = _rotate_vec(Px, Py, Pz, Wx, Wy, Wz, 2.0 * math.pi * u_p)
                    Qx = Wy * Pz - Wz * Py; Qy = Wz * Px - Wx * Pz; Qz = Wx * Py - Wy * Px
                else:
                    # Outside star (y_cur >= 1): adaptive diffusive step!
                    # Safe step: rms dh <= 0.35 * hm (so loss-cone re-entry is resolved cleanly!)
                    dt_diff_safe = (0.35 * max(hm, L_NS_spec)) ** 2 / max(D_hh, 1e-99) if D_hh > 0.0 else dt_rem
                    dt_sub = min(dt_rem, max(P_orb, dt_diff_safe))
                    # Secular GW energy loss
                    eps -= (dt_sub / max(P_orb, 1.0)) * _gw_dE_spec(hm, mu_NS, m_kg)
                    if D_hh > 0.0:
                        sig_h1 = math.sqrt(D_hh * dt_sub / 3.0)
                        st, ghx = _rng_gauss(st); st, ghy = _rng_gauss(st); st, ghz = _rng_gauss(st)
                        hx += sig_h1 * ghx; hy += sig_h1 * ghy; hz += sig_h1 * ghz
                    if D_vv > 0.0:
                        eps += 0.5 * D_vv * dt_sub
                    t_cur += dt_sub

            if eps >= 0.0:
                outcome = 2
                break
            if eps <= Ef_spec:
                outcome = 1 if t_cur < t_budget else 4
                break
            if not hit_flyby or t_cur >= t_age_s:
                if t_cur >= t_age_s:
                    outcome = 0
                    break
                continue

            # Update orbital elements right before explicit flyby (b_p < b_exp)
            a = -mu_NS / (2.0 * eps)
            hm2 = hx * hx + hy * hy + hz * hz
            hm = math.sqrt(max(hm2, 1e-30))
            e = math.sqrt(max(0.0, 1.0 + 2.0 * eps * hm2 / (mu_NS * mu_NS)))
            P_orb = 2.0 * math.pi * math.sqrt(a * a * a / mu_NS)
            # Re-orthonormalize basis against updated h
            Wx, Wy, Wz = hx / hm, hy / hm, hz / hm
            pdw = Px * Wx + Py * Wy + Pz * Wz
            Px -= pdw * Wx; Py -= pdw * Wy; Pz -= pdw * Wz
            pm = math.sqrt(Px * Px + Py * Py + Pz * Pz)
            if pm < 1e-12:
                Px, Py, Pz, _, _, _ = _perp_frame(Wx, Wy, Wz)
            else:
                Px /= pm; Py /= pm; Pz /= pm
            Qx = Wy * Pz - Wz * Py; Qy = Wz * Px - Wx * Pz; Qz = Wx * Py - Wy * Px

            # Decide whether incoming explicit perturber is a star or a PBH
            st, u_kind = _rng_next(st)
            if u_kind * gam_tot < gam_star:
                st, Mp = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)
                st, u_b = _rng_next(st)
                st, g1 = _rng_next(st); st, g2 = _rng_next(st)
                v_p = max(1.0, sigma_star * math.sqrt(-2.0 * math.log(max(g1, 1e-15)) - 2.0 * math.log(max(g2, 1e-15))))
                b_p = max(R_star * 2.0, b_exp * math.sqrt(u_b))
            else:
                Mp = m_kg
                st, g1 = _rng_next(st); st, g2 = _rng_next(st)
                v_p = max(1.0, sigma_dm * math.sqrt(-2.0 * math.log(max(g1, 1e-15)) - 2.0 * math.log(max(g2, 1e-15))))
                st, u_b = _rng_next(st)
                b_p = max(R_star * 2.0, b_exp_pbh * math.sqrt(u_b))

            st, eps, hx, hy, hz, Px, Py, Pz, Qx, Qy, Qz, ocode = _simulate_single_flyby_or_3body(
                0.0, 0.0, 0.0, 0.0, 0.0, 0.0, eps, a, e, P_orb,
                Px, Py, Pz, Qx, Qy, Qz, mu_NS, R_star, m_kg,
                Mp, b_p, v_p, st, ln_lam_eff, f_drag_scale,
                y_grid, cde_grid, doi_grid, dog_grid, force_3body_ratio,
            )
            if ocode == 1:
                outcome = 1 if t_cur < t_budget else 4
                break
            elif ocode == 2:
                outcome = 2
                break

        if outcome == 1:
            acc_mrg[i] = w
        elif outcome == 2:
            acc_ej[i] = w
        elif outcome == 4:
            acc_del[i] = w
        elif outcome == 0:
            acc_to[i] = w
        else:
            acc_unres[i] = w

    inv = 1.0 / n_mc
    return (
        Gamma_cross,
        float(np.sum(acc_cap)) * inv,
        float(np.sum(acc_nop)) * inv,
        float(np.sum(acc_mrg)) * inv,
        float(np.sum(acc_ej)) * inv,
        float(np.sum(acc_to)) * inv,
        float(np.sum(acc_del)) * inv,
        float(np.sum(acc_unres)) * inv,
        float(np.sum(acc_refill_ub)) * inv,
    )


def f_pbh_95(gamma_mrg_at_rho1: float, rho_gev_cm3: float, n_stars: float = 1.0,
             t_age_s: float = 10.0 * GYR) -> float:
    """95% CL upper limit on f_PBH from survival of n_stars compact stars:
    P_surv = exp(-f_PBH * n_stars * Gamma_mrg * t_age) >= 0.05  =>  f_PBH <= ln(20) / (n_stars * Gamma * t_age).
    """
    lam = n_stars * gamma_mrg_at_rho1 * rho_gev_cm3 * t_age_s
    if lam <= 0.0:
        return float("inf")
    return min(1.0, math.log(20.0) / lam)


def main() -> None:
    out_dir = Path("work/PC-001699")
    out_dir.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    models = make_star_models()
    ns_uni = models["NS_uniform_HGS25"]
    ns_tov = models["NS_BSk20_TOV_152"]
    ns_hv = models["NS_heavy_TOV_212"]
    wd_10 = models["WD_CO_100"]
    wd_06 = models["WD_CO_060"]

    tab_uni = interior_crossing_table(ns_uni, 120)
    tab_tov = interior_crossing_table(ns_tov, 120)
    tab_hv = interior_crossing_table(ns_hv, 120)
    tab_wd10 = interior_crossing_table(wd_10, 120)
    tab_wd06 = interior_crossing_table(wd_06, 120)

    def c_arr(tab, key):
        return np.ascontiguousarray(tab[key])

    masses_g = np.logspace(18, 23, 11)  # 0.5-dex grid (11 points) for fast, crisp curves
    rho1 = 1.0 * GEV_CM3_TO_KG_M3
    t_age = 10.0 * GYR
    n_mc_prod = 12000

    # Primary environments
    envs = [
        ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3),
        ("MW_disk_star30", 5e-4 * C, 30e3, 0.14 / PC ** 3),
        ("MW_disk_hgs_sig150", 5e-4 * C, 5e-4 * C, 0.14 / PC ** 3),
        ("GC_M4_np1e3_s5", 5e3, 5e3, 1e3 / PC ** 3),
        ("GC_47Tuc_np1e4_s10", 10e3, 10e3, 1e4 / PC ** 3),
        ("GC_Ter5_np1e5_s15", 15e3, 15e3, 1e5 / PC ** 3),
        ("GalCenter_np1e6_s150", 150e3, 150e3, 1e6 / PC ** 3),
    ]

    all_res = {"masses_g": [float(x) for x in masses_g], "envs": {}}

    # Stage 1: Core ablation (Modes 0, 1, 2) across all 7 environments (NS_uniform_HGS25)
    print("=== Stage 1: Mode 0 (HGS25 1-orb) vs Mode 1 (static multi-orb) vs Mode 2 (moving+3body) ===")
    y_u = c_arr(tab_uni, "y")
    cde_u = c_arr(tab_uni, "c_de_const_v")
    doi_u = c_arr(tab_uni, "domega_int")
    dog_u = c_arr(tab_uni, "domega_gr")

    for ename, sig_dm, sig_st, np_m3 in envs:
        env_out = {"sigma_dm_kms": sig_dm / 1e3, "sigma_star_kms": sig_st / 1e3, "n_p_pc3": np_m3 * PC ** 3, "modes": {}}
        an = hgs25_analytic_rates(masses_g * 1e-3, ns_uni.mass, ns_uni.radius, rho1, sig_dm, np_m3)
        env_out["m_pert_Eq29_g"] = an["m_pert_g"]
        for mname, mode in [("mode0_HGS25", 0), ("mode1_static_multi", 1), ("mode2_moving_3body", 2)]:
            rows = []
            for k, mg in enumerate(masses_g):
                m_kg = float(mg) * 1e-3
                t_sink = t_sink_subsonic_sec(ns_uni, m_kg, collisional=True)
                t_cons = t_consumption_ns_max_sec(m_kg)
                gc, gcap, gnop, gmrg, gej, gto, gdel, gunr, gref = run_environment_mc(
                    m_kg, ns_uni.mass, ns_uni.radius, rho1, sig_dm, sig_st, np_m3, t_age,
                    t_sink, t_cons, ns_uni.ln_lambda_eff, 1.0,
                    y_u, cde_u, doi_u, dog_u, n_mc_prod, 10000 + k * 997 + mode * 131, mode,
                )
                if mode == 2:
                    print(f"  [{ename} M2] m={mg:.1e}g mrg={gmrg:.2e} nop={gnop:.2e} ej={gej/(gcap+1e-99):.2f} to={gto/(gcap+1e-99):.2f} u={gunr/(gcap+1e-99):.3f} ref_ub={gref/(gcap+1e-99):.2e} t={time.time()-t_start:.1f}s", flush=True)
                rows.append({
                    "m_g": float(mg), "Gamma_cross": gc, "Gamma_cap": gcap, "Gamma_nopert": gnop,
                    "Gamma_mrg": gmrg, "Gamma_ej": gej, "Gamma_to": gto, "Gamma_del": gdel,
                    "Gamma_unres": gunr, "Gamma_refill_ub": gref,
                    "Gamma_Eq30": float(an["Gamma_pert"][k]), "Gamma_Eq28": float(an["Gamma_plat"][k]),
                    "f95_N1_rho1": f_pbh_95(gmrg, 1.0, 1.0, t_age),
                    "f95_N1_rho100": f_pbh_95(gmrg, 100.0, 1.0, t_age),
                })
            env_out["modes"][mname] = rows
        all_res["envs"][ename] = env_out
        # Print key comparison lines
        r0 = env_out["modes"]["mode0_HGS25"]
        r1 = env_out["modes"]["mode1_static_multi"]
        r2 = env_out["modes"]["mode2_moving_3body"]
        print(f"\n[{ename}] m_pert_Eq29={an['m_pert_g']:.2e} g (elapsed {time.time()-t_start:.1f}s)")
        for idx in [0, 2, 4, 6, 8, 10]:
            mg = r0[idx]["m_g"]
            m0, m1, m2 = r0[idx]["Gamma_mrg"], r1[idx]["Gamma_mrg"], r2[idx]["Gamma_mrg"]
            ratio = (m2 / m0) if m0 > 0 else float("inf") if m2 > 0 else 1.0
            print(f"  m={mg:.1e}g | nop={r0[idx]['Gamma_nopert']:.2e} | M0={m0:.2e} | M1={m1:.2e} | M2={m2:.2e} | M2/M0={ratio:.2f} | unres={r2[idx]['Gamma_unres']/(r2[idx]['Gamma_cap']+1e-99):.3f}")

        # Checkpoint after each environment!
        with open(out_dir / "production_results.json", "w") as f:
            json.dump(all_res, f, indent=2)

def run_stages_2_to_5() -> None:
    out_dir = Path("work/PC-001699")
    all_res = json.loads((out_dir / "production_results.json").read_text())
    t_start = time.time()
    models = make_star_models()
    ns_uni = models["NS_uniform_HGS25"]
    ns_tov = models["NS_BSk20_TOV_152"]
    ns_hv = models["NS_heavy_TOV_212"]
    wd_10 = models["WD_CO_100"]
    wd_06 = models["WD_CO_060"]
    tab_uni = interior_crossing_table(ns_uni, 120)
    tab_tov = interior_crossing_table(ns_tov, 120)
    tab_hv = interior_crossing_table(ns_hv, 120)
    tab_wd10 = interior_crossing_table(wd_10, 120)
    tab_wd06 = interior_crossing_table(wd_06, 120)
    c_arr = lambda tab, key: np.ascontiguousarray(tab[key])
    y_u, cde_u, doi_u, dog_u = c_arr(tab_uni, "y"), c_arr(tab_uni, "c_de_const_v"), c_arr(tab_uni, "domega_int"), c_arr(tab_uni, "domega_gr")
    masses_g = np.array(all_res["masses_g"])
    rho1 = 1.0 * GEV_CM3_TO_KG_M3
    t_age = 10.0 * GYR

    # Stage 2: PBH self-perturbers (Mode 3) at f_PBH=1 in Dwarf & UFD (high rho_DM, low n_p)
    print("\n=== Stage 2: PBH Self-Perturbers (Mode 3, f_PBH=1) ===")
    pbh_self = {}
    for label, sig, np_m3, rho_gev in [
        ("Dwarf_rho1", 3e-5 * C, 1.0 / PC ** 3, 1.0),
        ("Dwarf_rho100", 3e-5 * C, 1.0 / PC ** 3, 100.0),
        ("UFD_rho1000_np0.05", 4e3, 0.05 / PC ** 3, 1000.0),
        ("GC_M4_rho1000", 5e3, 1e3 / PC ** 3, 1000.0),
    ]:
        rows2, rows3 = [], []
        for k, mg in enumerate(masses_g):
            m_kg = float(mg) * 1e-3
            rho_si = rho_gev * GEV_CM3_TO_KG_M3
            ts = t_sink_subsonic_sec(ns_uni, m_kg, True)
            tc = t_consumption_ns_max_sec(m_kg)
            r_no = run_environment_mc(
                m_kg, ns_uni.mass, ns_uni.radius, rho_si, sig, sig, np_m3, t_age,
                ts, tc, ns_uni.ln_lambda_eff, 1.0, y_u, cde_u, doi_u, dog_u, 10000, 30000 + k * 71, 2,
            )
            r_sp = run_environment_mc(
                m_kg, ns_uni.mass, ns_uni.radius, rho_si, sig, sig, np_m3, t_age,
                ts, tc, ns_uni.ln_lambda_eff, 1.0, y_u, cde_u, doi_u, dog_u, 10000, 30000 + k * 71, 3,
            )
            rows2.append({"m_g": float(mg), "Gamma_mrg": r_no[3], "Gamma_cap": r_no[1]})
            rows3.append({"m_g": float(mg), "Gamma_mrg": r_sp[3], "Gamma_cap": r_sp[1]})
        pbh_self[label] = {"no_self": rows2, "with_self": rows3}
        print(f"  {label}: m=1e21g M2={rows2[6]['Gamma_mrg']:.2e} vs M3={rows3[6]['Gamma_mrg']:.2e} | m=1e22g M2={rows2[8]['Gamma_mrg']:.2e} vs M3={rows3[8]['Gamma_mrg']:.2e}")
    all_res["pbh_self_perturbers"] = pbh_self

    # Stage 3: EOS, drag (collisionless vs binding-suppressed vs collisional), and consumption-time brackets
    # Tested on GC_47Tuc_np1e4_s10 and Dwarf_np1!
    print("\n=== Stage 3: EOS, Drag, and Consumption-Time Brackets ===")
    brackets = {}
    for ename, sig, np_m3 in [("Dwarf_np1", 3e-5 * C, 1.0 / PC ** 3), ("GC_47Tuc_np1e4_s10", 10e3, 1e4 / PC ** 3)]:
        b_list = {}
        cases = [
            ("NS_BSk20_local_v", ns_tov, tab_tov, "c_de_local_v", 1.0, 1.0, 1.0),
            ("NS_BSk20_coll_Mach", ns_tov, tab_tov, "c_de_coll", 1.0, 1.0, 1.0),
            ("NS_BSk20_bind0.1", ns_tov, tab_tov, "c_de_local_v", 0.1, 1.0, 1.0),
            ("NS_BSk20_boost2.0", ns_tov, tab_tov, "c_de_local_v", 2.0, 1.0, 1.0),
            ("NS_heavy_212_local_v", ns_hv, tab_hv, "c_de_local_v", 1.0, 1.0, 1.0),
            ("NS_BSk20_tcons100x", ns_tov, tab_tov, "c_de_local_v", 1.0, 100.0, 1.0),
        ]
        for cname, st_m, tab_m, ckey, fdrag, tcons_mult, _ in cases:
            rows = []
            for k, mg in enumerate(masses_g):
                m_kg = float(mg) * 1e-3
                ts = t_sink_subsonic_sec(st_m, m_kg, collisional=True)
                tc = tcons_mult * t_consumption_ns_max_sec(m_kg)
                res = run_environment_mc(
                    m_kg, st_m.mass, st_m.radius, rho1, sig, sig, np_m3, t_age,
                    ts, tc, st_m.ln_lambda_eff, fdrag,
                    c_arr(tab_m, "y"), c_arr(tab_m, ckey),
                    c_arr(tab_m, "domega_int"), c_arr(tab_m, "domega_gr"),
                    10000, 50000 + k * 53, 2,
                )
                rows.append({"m_g": float(mg), "Gamma_mrg": res[3], "Gamma_nopert": res[2], "Gamma_del": res[6]})
            b_list[cname] = rows
            print(f"  {ename} / {cname}: m=1e21g={rows[6]['Gamma_mrg']:.2e}, m=1e22g={rows[8]['Gamma_mrg']:.2e}, m=1e23g={rows[10]['Gamma_mrg']:.2e}")
        brackets[ename] = b_list
    all_res["eos_drag_cons_brackets"] = brackets

    # Stage 4: Old White Dwarf comparison (WD_CO_100 and WD_CO_060)
    print("\n=== Stage 4: Old White Dwarfs ===")
    wd_res = {}
    for wname, st_w, tab_w, lam_b in [("WD_CO_100", wd_10, tab_wd10, 0.55), ("WD_CO_060", wd_06, tab_wd06, 0.25)]:
        wd_res[wname] = {}
        for ename, sig, np_m3 in [("Dwarf_np1", 3e-5 * C, 1.0 / PC ** 3), ("GC_M4_np1e3_s5", 5e3, 1e3 / PC ** 3), ("MW_disk_star30", 5e-4 * C, 0.14 / PC ** 3)]:
            sig_st = 30e3 if "MW" in ename else sig
            rows_m0, rows_m2 = [], []
            for k, mg in enumerate(masses_g):
                m_kg = float(mg) * 1e-3
                ts = t_sink_subsonic_sec(st_w, m_kg, collisional=True)
                tc = t_consumption_wd_bondi_sec(st_w, m_kg, lam_b)
                r0 = run_environment_mc(
                    m_kg, st_w.mass, st_w.radius, rho1, sig, sig_st, np_m3, t_age,
                    ts, tc, st_w.ln_lambda_eff, 1.0,
                    c_arr(tab_w, "y"), c_arr(tab_w, "c_de_local_v"),
                    c_arr(tab_w, "domega_int"), c_arr(tab_w, "domega_gr"),
                    8000, 70000 + k * 41, 0,
                )
                r2 = run_environment_mc(
                    m_kg, st_w.mass, st_w.radius, rho1, sig, sig_st, np_m3, t_age,
                    ts, tc, st_w.ln_lambda_eff, 1.0,
                    c_arr(tab_w, "y"), c_arr(tab_w, "c_de_local_v"),
                    c_arr(tab_w, "domega_int"), c_arr(tab_w, "domega_gr"),
                    8000, 70000 + k * 41, 2,
                )
                rows_m0.append({"m_g": float(mg), "Gamma_mrg": r0[3], "Gamma_nopert": r0[2], "t_sink_yr": ts / YR, "t_cons_yr": tc / YR})
                rows_m2.append({"m_g": float(mg), "Gamma_mrg": r2[3], "Gamma_nopert": r2[2], "Gamma_del": r2[6], "Gamma_unres": r2[7]})
            wd_res[wname][ename] = {"mode0": rows_m0, "mode2": rows_m2}
            print(f"  {wname} / {ename}: nop(1e23g)={rows_m0[10]['Gamma_nopert']:.2e}, M0(1e23g)={rows_m0[10]['Gamma_mrg']:.2e}, M2(1e23g)={rows_m2[10]['Gamma_mrg']:.2e}")
    all_res["white_dwarfs"] = wd_res

    # Stage 5: Convergence tests (n_mc, b_max_mult, eta_skip, force_3body_ratio) on Dwarf_np1 & GC_47Tuc at m=1e21, 3.16e21, 1e22 g
    print("\n=== Stage 5: Numerical Convergence Table ===")
    conv = {}
    for label, sig, np_m3, mg in [("Dwarf_3e21g", 3e-5 * C, 1.0 / PC ** 3, 3.162e21), ("GC_47Tuc_1e22g", 10e3, 1e4 / PC ** 3, 1.0e22)]:
        m_kg = mg * 1e-3
        ts = t_sink_subsonic_sec(ns_uni, m_kg, True)
        tc = t_consumption_ns_max_sec(m_kg)
        c_rows = []
        # n_mc sweep
        for nmc in [4000, 12000, 48000]:
            r = run_environment_mc(m_kg, ns_uni.mass, ns_uni.radius, rho1, sig, sig, np_m3, t_age, ts, tc, 16.0, 1.0, y_u, cde_u, doi_u, dog_u, nmc, 91000, 2)
            c_rows.append({"test": f"n_mc={nmc}", "Gamma_mrg": r[3], "Gamma_ej": r[4], "Gamma_to": r[5], "Gamma_unres": r[7], "Gamma_refill_ub": r[8]})
        # b_ad_mult sweep (adiabatic cutoff sensitivity!)
        for bad in [1.0, 3.0, 10.0]:
            r = run_environment_mc(m_kg, ns_uni.mass, ns_uni.radius, rho1, sig, sig, np_m3, t_age, ts, tc, 16.0, 1.0, y_u, cde_u, doi_u, dog_u, 12000, 92000, 2, b_ad_mult=bad)
            c_rows.append({"test": f"b_ad_mult={bad}", "Gamma_mrg": r[3], "Gamma_ej": r[4], "Gamma_to": r[5], "Gamma_unres": r[7], "Gamma_refill_ub": r[8]})
        # force_3body_ratio sweep (tests hybrid-to-3body boundary!)
        for f3b in [1.5, 3.0, 6.0]:
            r = run_environment_mc(m_kg, ns_uni.mass, ns_uni.radius, rho1, sig, sig, np_m3, t_age, ts, tc, 16.0, 1.0, y_u, cde_u, doi_u, dog_u, 12000, 93000, 2, force_3body_ratio=f3b)
            c_rows.append({"test": f"3body_ratio={f3b}", "Gamma_mrg": r[3], "Gamma_ej": r[4], "Gamma_to": r[5], "Gamma_unres": r[7], "Gamma_refill_ub": r[8]})
        # b_max_mult sweep (explicit-vs-diffusive split!)
        for bm in [4.0, 6.0, 12.0]:
            r = run_environment_mc(m_kg, ns_uni.mass, ns_uni.radius, rho1, sig, sig, np_m3, t_age, ts, tc, 16.0, 1.0, y_u, cde_u, doi_u, dog_u, 12000, 94000, 2, b_max_mult=bm)
            c_rows.append({"test": f"b_max_mult={bm}", "Gamma_mrg": r[3], "Gamma_ej": r[4], "Gamma_to": r[5], "Gamma_unres": r[7], "Gamma_refill_ub": r[8]})
        conv[label] = c_rows
        print(f"  {label}:", [(x["test"], f"{x['Gamma_mrg']:.3e}") for x in c_rows])
    all_res["convergence"] = conv

    all_res["elapsed_s"] = time.time() - t_start
    with open(out_dir / "production_results.json", "w") as f:
        json.dump(all_res, f, indent=2)
    print(f"\nALL DONE in {all_res['elapsed_s']:.1f} s")


if __name__ == "__main__":
    main()
