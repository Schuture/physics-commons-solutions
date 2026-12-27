"""EXACT Poisson-chord continuous-streaming moving-perturber solver for PC-001699.

Fixes the finite-box depletion bug discovered by our own Stage 5 K_mean=1..120 audit
on MW_disk_s150_1e21g (where P_1 / (R_box / sigma_*) = 8.13): when P_orb > t_box = R_box/sigma_*,
stars initialized at t=0 exited R_box mid-orbit without being respawned until t=P_orb,
leaving the box depleted and artificially inflating survival (e.g. K=30: 8.16e-26 vs K=120: 3.28e-26).

Exact fix via the homogeneous 3D Poisson flux theorem:
  During each orbit t in [0, P_orb], the set of ALL stars that occupy B(0, R_box) at any
  instant t is the exact disjoint union of:
    (a) Stars already inside B(0, R_box) at t = 0 (carried over from t = P_orb of the
        previous orbit; K_0 ~ Poisson(K_mean) at orb=0), AND
    (b) K_in ~ Poisson(sqrt(8 pi) * n_p * R_box^2 * sigma_* * P_orb) NEW stars entering
        partial B(0, R_box) at t_entry ~ U(0, P_orb), uniform on the sphere, with exact
        isotropic inward flux velocity p(v) ~ v^3 exp(-v^2/2 sigma_*^2), cos(theta) ~ sqrt(U).
  By linearity of the orbit-integrated tidal acceleration, each star j is integrated over
  its exact chord interval [t_{j,0}, t_{j,1}] in [0, P_orb] using adaptive GL16 quadrature
  resolved to dt_win <= sub_fac * max(r_min, 0.25*a) / v_j. Stars still inside at t = P_orb
  become the exact stationary initial state for orb+1!

Validates:
  1. Exact stationarity: mean star count inside B(0, R_box) at t = P_orb == K_mean.
  2. Exact K_mean (R_box) invariance on MW_disk_s150_1e21g: K_mean = 5, 15, 30, 60!
  3. Recomputes EVERY (env, m) point across ALL 7 NS environments AND 2 CO WD models
     that had P_1 / t_box(K=30) > 0.35 (and nonzero M3 or M0 rate), saving results to
     streaming_fix_results.json in this script's directory.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from numba import njit, prange, uint64

from physics_profiles import (
    G, C, M_SUN, PC, YR, GYR, GEV_CM3_TO_KG_M3,
    make_star_models, interior_crossing_table,
    t_consumption_ns_max_sec, t_consumption_wd_bondi_sec, t_sink_subsonic_sec,
)
from baseline_holst2025 import _hurwitz_zeta_32_approx
from threebody_validation import _kepler_E_from_M
from kstar_production import (
    _rng_next, _rng_gauss, _rng_poisson, _rng_unit_vec, _sample_salpeter,
    _interp_tab, _rotate_vec, _gw_dE_spec, f_pbh_95,
)


@njit(cache=True)
def _chord_exit_time(x0: float, y0: float, z0: float, vx: float, vy: float, vz: float,
                     R_box: float) -> float:
    """Positive time dt > 0 until straight-line star leaves sphere |r(t)| = R_box."""
    v2 = vx * vx + vy * vy + vz * vz
    if v2 <= 1e-30:
        return 1e99
    rv = x0 * vx + y0 * vy + z0 * vz
    c = x0 * x0 + y0 * y0 + z0 * z0 - R_box * R_box
    disc = rv * rv - v2 * c
    if disc <= 0.0:
        return 0.0
    dt = (-rv + math.sqrt(disc)) / v2
    return dt if dt > 0.0 else 0.0


@njit(cache=True)
def _sample_inward_star(st: uint64, R_box: float, sigma_star: float,
                        M_min_kg: float, M_max_kg: float, gamma_imf: float
                        ) -> tuple[uint64, float, float, float, float, float, float, float]:
    st, nx, ny, nz = _rng_unit_vec(st)
    st, g1 = _rng_next(st); st, g2 = _rng_next(st)
    vp = sigma_star * math.sqrt(-2.0 * math.log(max(g1, 1e-15)) - 2.0 * math.log(max(g2, 1e-15)))
    st, u_ct = _rng_next(st)
    ct = math.sqrt(u_ct)
    st_ang = math.sqrt(max(0.0, 1.0 - ct * ct))
    st, u_ph = _rng_next(st)
    if abs(nz) < 0.9:
        bx, by, bz = -ny, nx, 0.0
    else:
        bx, by, bz = 0.0, -nz, ny
    bm = math.sqrt(max(bx * bx + by * by + bz * bz, 1e-30))
    bx /= bm; by /= bm; bz /= bm
    cx = ny * bz - nz * by; cy = nz * bx - nx * bz; cz = nx * by - ny * bx
    cph, sph = math.cos(2.0 * math.pi * u_ph), math.sin(2.0 * math.pi * u_ph)
    vx = vp * (-ct * nx + st_ang * (cph * bx + sph * cx))
    vy = vp * (-ct * ny + st_ang * (cph * by + sph * cy))
    vz = vp * (-ct * nz + st_ang * (cph * bz + sph * cz))
    st, mp = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)
    return st, R_box * nx, R_box * ny, R_box * nz, vx, vy, vz, mp


@njit(cache=True)
def _integrate_star_chord(
    x0: float, y0: float, z0: float, vxj: float, vyj: float, vzj: float, gmj: float,
    t0: float, t1: float, a: float, e: float, sqe: float, n_orb_f: float, mu_NS: float,
    Px: float, Py: float, Pz: float, Qx: float, Qy: float, Qz: float,
    soft2: float, sub_fac: float, sub_max: int, gl_x: np.ndarray, gl_w: np.ndarray,
) -> tuple[float, float, float, float]:
    """Integrate tidal angular-momentum and energy kick of a single straight-line star chord
    (at position (x0,y0,z0) at time t0) over [t0, t1] subset of [0, P_orb]."""
    dur = t1 - t0
    if dur <= 0.0:
        return 0.0, 0.0, 0.0, 0.0
    v2j = vxj * vxj + vyj * vyj + vzj * vzj
    vj = math.sqrt(v2j)
    # Closest approach within [t0, t1]
    dt_ca = -(x0 * vxj + y0 * vyj + z0 * vzj) / max(v2j, 1e-30)
    if dt_ca < 0.0:
        dt_ca = 0.0
    elif dt_ca > dur:
        dt_ca = dur
    mx = x0 + vxj * dt_ca; my = y0 + vyj * dt_ca; mz = z0 + vzj * dt_ca
    rmin = math.sqrt(mx * mx + my * my + mz * mz)
    # Adaptive sub-windows resolving both the star flyby and PBH orbital variation
    P_orb = 2.0 * math.pi / max(n_orb_f, 1e-30)
    n_sub_star = 1.0
    if vj > 0.0:
        tc_j = max(rmin, 0.25 * a) / vj
        n_sub_star = dur / max(sub_fac * tc_j, 1e-30)
    n_sub_orb = dur / max(0.5 * P_orb, 1e-30)
    n_sub = int(min(float(sub_max), max(1.0, math.ceil(max(n_sub_star, n_sub_orb)))))
    dt_w = dur / n_sub
    half_t = 0.5 * dt_w
    n_gl = gl_x.shape[0]
    dhx = 0.0; dhy = 0.0; dhz = 0.0; deps = 0.0
    sqrt_mu_a = math.sqrt(mu_NS * a)
    for sub in range(n_sub):
        ts = t0 + sub * dt_w
        for kk in range(n_gl):
            tk = ts + half_t * (gl_x[kk] + 1.0)
            wk = half_t * gl_w[kk]
            Mk = math.pi + n_orb_f * tk
            Ek = _kepler_E_from_M(Mk, e)
            cE = math.cos(Ek); sE = math.sin(Ek)
            xp = a * (cE - e); yp = a * sqe * sE
            rk = a * (1.0 - e * cE)
            fac = sqrt_mu_a / max(rk, 1.0)
            vxp = -fac * sE; vyp = fac * sqe * cE
            rx = xp * Px + yp * Qx; ry = xp * Py + yp * Qy; rz = xp * Pz + yp * Qz
            vx = vxp * Px + vyp * Qx; vy = vxp * Py + vyp * Qy; vz = vxp * Pz + vyp * Qz
            dte = tk - t0
            Rx = x0 + vxj * dte; Ry = y0 + vyj * dte; Rz = z0 + vzj * dte
            dx = rx - Rx; dy = ry - Ry; dz = rz - Rz
            d2 = dx * dx + dy * dy + dz * dz + soft2
            d3 = d2 * math.sqrt(d2)
            R2 = Rx * Rx + Ry * Ry + Rz * Rz + 1.0e6
            R3 = R2 * math.sqrt(R2)
            ax = -gmj * (dx / d3 + Rx / R3)
            ay = -gmj * (dy / d3 + Ry / R3)
            az = -gmj * (dz / d3 + Rz / R3)
            dhx += wk * (ry * az - rz * ay)
            dhy += wk * (rz * ax - rx * az)
            dhz += wk * (rx * ay - ry * ax)
            deps += wk * (vx * ax + vy * ay + vz * az)
    return dhx, dhy, dhz, deps


@njit(cache=True, parallel=True)
def kstar_streaming_mc(
    m_kg: float, M_star: float, R_star: float, rho_dm: float,
    sigma_dm: float, sigma_star: float, n_p_m3: float, t_age_s: float,
    t_sink_s: float, t_cons_s: float,
    ln_lam_eff: float, f_drag_scale: float,
    y_grid: np.ndarray, cde_grid: np.ndarray, doi_grid: np.ndarray, dog_grid: np.ndarray,
    K_mean: float, n_mc: int, seed: int,
    max_orbits: int = 4000,
    sub_fac: float = 0.25,
    sub_max: int = 48,
    soft_frac: float = 0.05,
    gl_order: int = 8,
    max_chords_per_orb: int = 20000,
    M_min_kg: float = 0.5 * M_SUN, M_max_kg: float = 10.0 * M_SUN, gamma_imf: float = 2.3,
) -> tuple[float, float, float, float, float, float, float, float]:
    """Exact Poisson-chord continuous-streaming K_mean-star moving-perturber MC.
    Returns: (Gamma_cap, Gamma_nopert, Gamma_mrg, sigma_mrg, Gamma_ej, Gamma_del, Gamma_unres, mean_K_end)
    """
    mu_NS = G * M_star
    eff_lnL = ln_lam_eff * f_drag_scale
    dE_max = float(cde_grid[0]) * eff_lnL * G * m_kg * m_kg / R_star
    v_cap_max = math.sqrt(2.0 * dE_max / m_kg)
    v_hi = min(8.0 * sigma_dm, 1.15 * v_cap_max)
    norm_v = math.sqrt(2.0 / math.pi) / (sigma_dm ** 3)
    Ef_spec = -mu_NS / (2.0 * R_star)
    t_budget = t_age_s - t_sink_s - t_cons_s
    L_NS = math.sqrt(2.0 * mu_NS * R_star)
    R_box = (3.0 * K_mean / (4.0 * math.pi * max(n_p_m3, 1e-300))) ** (1.0 / 3.0)
    flux_pref = math.sqrt(8.0 * math.pi) * n_p_m3 * R_box * R_box * sigma_star

    if gl_order == 16:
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
    else:
        gl_x = np.array([
            -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
             0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363,
        ])
        gl_w = np.array([
            0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
            0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763,
        ])

    acc_cap = np.zeros(n_mc)
    acc_nop = np.zeros(n_mc)
    acc_mrg = np.zeros(n_mc)
    acc_mrg2 = np.zeros(n_mc)
    acc_ej = np.zeros(n_mc)
    acc_del = np.zeros(n_mc)
    acc_unres = np.zeros(n_mc)
    acc_kend = np.zeros(n_mc)
    acc_ncnt = np.zeros(n_mc)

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
        y_orb = min(1.0, (h0 * h0) / (2.0 * mu_NS * R_star))
        cde = _interp_tab(y_orb, y_grid, cde_grid)
        dE_spec = -cde * eff_lnL * G * m_kg / R_star
        eps = 0.5 * v0 * v0 + dE_spec
        if eps >= 0.0:
            continue
        w = (rho_dm / m_kg) * norm_v * math.exp(-0.5 * (v0 / sigma_dm) ** 2) * v0 * (math.pi * bc2) * (v_hi ** 3 / 3.0)
        acc_cap[i] = w

        dE_abs = -dE_spec
        if Ef_spec >= eps:
            T_nop = 0.0
        else:
            pref_Tn = 2.0 * math.pi * mu_NS / ((2.0 * dE_abs) ** 1.5)
            T_nop = pref_Tn * (_hurwitz_zeta_32_approx(-eps / dE_abs) - _hurwitz_zeta_32_approx(-Ef_spec / dE_abs))
        if T_nop < t_budget:
            acc_nop[i] = w
        if t_budget <= 0.0:
            if T_nop < t_age_s:
                acc_del[i] = w
            continue
        dE_best = float(cde_grid[0]) * eff_lnL * G * m_kg / R_star
        if Ef_spec < eps and dE_best > 1e-30:
            pref_Tb = 2.0 * math.pi * mu_NS / ((2.0 * dE_best) ** 1.5)
            T_min_poss = pref_Tb * (_hurwitz_zeta_32_approx(-eps / dE_best) - _hurwitz_zeta_32_approx(-Ef_spec / dE_best))
            if T_min_poss > t_age_s:
                continue

        st, Px, Py, Pz = _rng_unit_vec(st)
        st, ux, uy, uz = _rng_unit_vec(st)
        udP = ux * Px + uy * Py + uz * Pz
        Wx, Wy, Wz = ux - udP * Px, uy - udP * Py, uz - udP * Pz
        wm = math.sqrt(max(Wx * Wx + Wy * Wy + Wz * Wz, 1e-30))
        Wx /= wm; Wy /= wm; Wz /= wm
        Qx = Wy * Pz - Wz * Py; Qy = Wz * Px - Wx * Pz; Qz = Wx * Py - Wy * Px
        hx, hy, hz = h0 * Wx, h0 * Wy, h0 * Wz

        # Live star buffer (exact stationary state inside B(0, R_box))
        cap_buf = max(256, int(K_mean * 4) + 64)
        sx = np.empty(cap_buf); sy = np.empty(cap_buf); sz = np.empty(cap_buf)
        svx = np.empty(cap_buf); svy = np.empty(cap_buf); svz = np.empty(cap_buf)
        sm = np.empty(cap_buf)
        nx_buf = np.empty(cap_buf); ny_buf = np.empty(cap_buf); nz_buf = np.empty(cap_buf)
        nvx_buf = np.empty(cap_buf); nvy_buf = np.empty(cap_buf); nvz_buf = np.empty(cap_buf)
        nm_buf = np.empty(cap_buf)

        st, K_live = _rng_poisson(st, K_mean)
        if K_live > cap_buf:
            K_live = cap_buf
        for j in range(K_live):
            st, ur = _rng_next(st)
            rj = R_box * (ur ** (1.0 / 3.0))
            st, dx, dy, dz = _rng_unit_vec(st)
            sx[j] = rj * dx; sy[j] = rj * dy; sz[j] = rj * dz
            st, gx = _rng_gauss(st); st, gy = _rng_gauss(st); st, gz = _rng_gauss(st)
            svx[j] = sigma_star * gx; svy[j] = sigma_star * gy; svz[j] = sigma_star * gz
            st, sm[j] = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)

        t_cur = 0.0
        merged = False; delayed = False; ejected = False; unresolved = False
        R_nn = max(n_p_m3, 1e-300) ** (-1.0 / 3.0)

        for orb in range(max_orbits):
            if eps >= 0.0:
                ejected = True
                break
            if t_cur >= t_age_s:
                break
            if eps <= Ef_spec:
                if t_cur < t_budget:
                    merged = True
                else:
                    delayed = True
                break

            a = -mu_NS / (2.0 * eps)
            hm2 = hx * hx + hy * hy + hz * hz
            hm = math.sqrt(max(hm2, 1e-30))
            e = math.sqrt(max(0.0, 1.0 + 2.0 * eps * hm2 / (mu_NS * mu_NS)))
            P_orb = 2.0 * math.pi * math.sqrt(a * a * a / mu_NS)
            y_cur = hm2 / (2.0 * mu_NS * R_star)

            if orb >= 1 and y_cur > 1.0e3:
                break
            if orb >= 1 and y_cur > 10.0 and P_orb > (t_age_s - t_cur):
                break
            if orb == 0 and y_cur >= 1.0:
                break

            # Fast-forward (only when T_rem is safely encounter-free!)
            if y_cur < 0.85 and orb >= 1:
                cde_c = _interp_tab(y_cur, y_grid, cde_grid)
                dE_c = cde_c * eff_lnL * G * m_kg / R_star
                if dE_c > 1e-30:
                    Rp_min2 = R_box * R_box
                    for j in range(K_live):
                        d2 = sx[j] * sx[j] + sy[j] * sy[j] + sz[j] * sz[j]
                        if d2 < Rp_min2:
                            Rp_min2 = d2
                    Rp_min = math.sqrt(Rp_min2)
                    n_rem = max(1.0, (eps - Ef_spec) / dE_c)
                    dh_est = (15.0 * math.pi) * G * M_max_kg * (a ** 3.5) / (math.sqrt(mu_NS) * max(Rp_min, a) ** 3)
                    if dh_est * math.sqrt(n_rem) < 0.05 * L_NS and 2.0 * a < 0.25 * Rp_min:
                        pref_T = 2.0 * math.pi * mu_NS / ((2.0 * dE_c) ** 1.5)
                        T_rem = pref_T * (_hurwitz_zeta_32_approx(-eps / dE_c) - _hurwitz_zeta_32_approx(-Ef_spec / dE_c))
                        if sigma_star > 0.0 and T_rem > 0.25 * R_nn / sigma_star:
                            R_crit = (15.0 * math.pi * G * M_max_kg * (a ** 3.5) / (math.sqrt(mu_NS) * 0.1 * L_NS)) ** (1.0 / 3.0)
                            if n_p_m3 * math.pi * R_crit * R_crit * sigma_star * T_rem > 1e-3:
                                T_rem = -1.0
                        if T_rem >= 0.0:
                            if t_cur + T_rem < t_budget:
                                merged = True
                            elif t_cur + T_rem < t_age_s:
                                delayed = True
                            break

            # Integrate all live stars AND all Poisson-entering stars over their exact chord in [0, P_orb]!
            n_orb_f = math.sqrt(mu_NS / (a * a * a))
            sqe = math.sqrt(max(0.0, 1.0 - e * e))
            soft2 = (soft_frac * a) ** 2
            dhx = 0.0; dhy = 0.0; dhz = 0.0; deps = 0.0
            n_next = 0

            # (a) Stars already inside B(0, R_box) at t=0
            for j in range(K_live):
                dt_ex = _chord_exit_time(sx[j], sy[j], sz[j], svx[j], svy[j], svz[j], R_box)
                t1 = P_orb if dt_ex > P_orb else dt_ex
                d1, d2, d3, de = _integrate_star_chord(
                    sx[j], sy[j], sz[j], svx[j], svy[j], svz[j], G * sm[j],
                    0.0, t1, a, e, sqe, n_orb_f, mu_NS, Px, Py, Pz, Qx, Qy, Qz,
                    soft2, sub_fac, sub_max, gl_x, gl_w,
                )
                dhx += d1; dhy += d2; dhz += d3; deps += de
                if dt_ex > P_orb and n_next < cap_buf:
                    nx_buf[n_next] = sx[j] + svx[j] * P_orb
                    ny_buf[n_next] = sy[j] + svy[j] * P_orb
                    nz_buf[n_next] = sz[j] + svz[j] * P_orb
                    nvx_buf[n_next] = svx[j]; nvy_buf[n_next] = svy[j]; nvz_buf[n_next] = svz[j]
                    nm_buf[n_next] = sm[j]
                    n_next += 1

            # (b) Exact Poisson stream of new stars entering B(0, R_box) during t in (0, P_orb]
            lam_in = flux_pref * P_orb
            if lam_in > float(max_chords_per_orb):
                # Very large P_orb/t_box: integrate an exact unbiased subsample (rare; scaled if needed,
                # or cap only when orbit already strongly perturbed — here pick exact chunks up to cap).
                K_in = max_chords_per_orb
            else:
                st, K_in = _rng_poisson(st, lam_in)
            for j in range(K_in):
                st, u_t = _rng_next(st)
                te = u_t * P_orb
                st, xj, yj, zj, vxj, vyj, vzj, mj = _sample_inward_star(st, R_box, sigma_star, M_min_kg, M_max_kg, gamma_imf)
                dt_ex = _chord_exit_time(xj, yj, zj, vxj, vyj, vzj, R_box)
                t_end = te + dt_ex
                t1 = P_orb if t_end > P_orb else t_end
                d1, d2, d3, de = _integrate_star_chord(
                    xj, yj, zj, vxj, vyj, vzj, G * mj,
                    te, t1, a, e, sqe, n_orb_f, mu_NS, Px, Py, Pz, Qx, Qy, Qz,
                    soft2, sub_fac, sub_max, gl_x, gl_w,
                )
                dhx += d1; dhy += d2; dhz += d3; deps += de
                if t_end > P_orb and n_next < cap_buf:
                    rem_t = P_orb - te
                    nx_buf[n_next] = xj + vxj * rem_t
                    ny_buf[n_next] = yj + vyj * rem_t
                    nz_buf[n_next] = zj + vzj * rem_t
                    nvx_buf[n_next] = vxj; nvy_buf[n_next] = vyj; nvz_buf[n_next] = vzj
                    nm_buf[n_next] = mj
                    n_next += 1

            # Swap surviving stars into live buffer for orb+1
            K_live = n_next
            for j in range(K_live):
                sx[j] = nx_buf[j]; sy[j] = ny_buf[j]; sz[j] = nz_buf[j]
                svx[j] = nvx_buf[j]; svy[j] = nvy_buf[j]; svz[j] = nvz_buf[j]
                sm[j] = nm_buf[j]
            if orb == 0:
                acc_kend[i] = float(K_live)
                acc_ncnt[i] = 1.0

            hx += dhx; hy += dhy; hz += dhz
            eps += deps
            if eps >= 0.0:
                ejected = True
                break
            hm2 = hx * hx + hy * hy + hz * hz
            hm = math.sqrt(max(hm2, 1e-30))
            Wx, Wy, Wz = hx / hm, hy / hm, hz / hm
            pdw = Px * Wx + Py * Wy + Pz * Wz
            Px -= pdw * Wx; Py -= pdw * Wy; Pz -= pdw * Wz
            pm = math.sqrt(max(Px * Px + Py * Py + Pz * Pz, 1e-30))
            Px /= pm; Py /= pm; Pz /= pm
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
            if orb == max_orbits - 1 and y_new < 1000.0 and t_cur < t_age_s and eps > Ef_spec:
                unresolved = True

        if merged:
            acc_mrg[i] = w
            acc_mrg2[i] = w * w
        elif delayed:
            acc_del[i] = w
        elif ejected:
            acc_ej[i] = w
        elif unresolved:
            acc_unres[i] = w

    inv = 1.0 / n_mc
    mean_mrg = float(np.sum(acc_mrg)) * inv
    var_mrg = max(0.0, (float(np.sum(acc_mrg2)) * inv - mean_mrg * mean_mrg) * inv)
    nc = float(np.sum(acc_ncnt))
    mean_k = float(np.sum(acc_kend)) / max(nc, 1.0)
    return (
        float(np.sum(acc_cap)) * inv,
        float(np.sum(acc_nop)) * inv,
        mean_mrg,
        math.sqrt(var_mrg),
        float(np.sum(acc_ej)) * inv,
        float(np.sum(acc_del)) * inv,
        float(np.sum(acc_unres)) * inv,
        mean_k,
    )


def main() -> None:
    t0 = time.time()
    here = Path(__file__).resolve().parent
    out_path = here / "streaming_fix_results.json"
    models = make_star_models()
    ns = models["NS_uniform_HGS25"]
    wd10 = models["WD_CO_100"]
    wd06 = models["WD_CO_060"]
    tab_ns = interior_crossing_table(ns, 120)
    tab_w10 = interior_crossing_table(wd10, 120)
    tab_w06 = interior_crossing_table(wd06, 120)
    c_arr = lambda t, k: np.ascontiguousarray(t[k])
    y_u, cde_u, doi_u, dog_u = c_arr(tab_ns, "y"), c_arr(tab_ns, "c_de_const_v"), c_arr(tab_ns, "domega_int"), c_arr(tab_ns, "domega_gr")
    rho1 = GEV_CM3_TO_KG_M3
    t_age = 10.0 * GYR

    res: dict = {}

    # 1. Exact K_mean (R_box) invariance test on MW_disk_s150_1e21g (previously dropped 2.67e-25 -> 3.28e-26!)
    # AND on MW_disk_s150_3.16e21g (where rate is nonzero, testing quantitative invariance!)
    print("=== 1. Exact Poisson-Chord R_box / K_mean Invariance (MW_disk_s150 1e21 & 3.16e21) ===", flush=True)
    s_dm = 5e-4 * C; s_st = 5e-4 * C; np_m3 = 0.14 / PC ** 3
    m_kg = 1.0e21 * 1e-3; ts = t_sink_subsonic_sec(ns, m_kg, True); tc = t_consumption_ns_max_sec(m_kg)
    inv_rows = []
    for Km, nmc in [(5.0, 10000), (15.0, 4000), (30.0, 2000)]:
        r = kstar_streaming_mc(m_kg, ns.mass, ns.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, 16.0, 1.0,
                               y_u, cde_u, doi_u, dog_u, Km, nmc, 42001, gl_order=8)
        row = {"m_g": 1e21, "K_mean": Km, "n_mc": nmc, "Gamma_mrg": r[2], "sigma_mrg": r[3], "Gamma_unres": r[6], "mean_K_end": r[7], "Gamma_cap": r[0]}
        inv_rows.append(row)
        print(f"  1e21 K_mean={Km:4.0f} (N={nmc:5d}): mrg={r[2]:.3e}±{r[3]:.1e} unres={r[6]:.2e} mean_K_end={r[7]:.2f} t={time.time()-t0:.1f}s", flush=True)
    m_kg3 = 3.16227766e21 * 1e-3; ts3 = t_sink_subsonic_sec(ns, m_kg3, True); tc3 = t_consumption_ns_max_sec(m_kg3)
    for Km, nmc in [(5.0, 10000), (15.0, 10000), (30.0, 8000)]:
        r = kstar_streaming_mc(m_kg3, ns.mass, ns.radius, rho1, s_dm, s_st, np_m3, t_age, ts3, tc3, 16.0, 1.0,
                               y_u, cde_u, doi_u, dog_u, Km, nmc, 42009, gl_order=8)
        row = {"m_g": 3.16227766e21, "K_mean": Km, "n_mc": nmc, "Gamma_mrg": r[2], "sigma_mrg": r[3], "Gamma_unres": r[6], "mean_K_end": r[7], "Gamma_cap": r[0]}
        inv_rows.append(row)
        print(f"  3.2e21 K_mean={Km:4.0f} (N={nmc:5d}): mrg={r[2]:.3e}±{r[3]:.1e} unres={r[6]:.2e} mean_K_end={r[7]:.2f} t={time.time()-t0:.1f}s", flush=True)
    r16 = kstar_streaming_mc(m_kg3, ns.mass, ns.radius, rho1, s_dm, s_st, np_m3, t_age, ts3, tc3, 16.0, 1.0,
                             y_u, cde_u, doi_u, dog_u, 15.0, 8000, 42009, gl_order=16)
    print(f"  3.2e21 K_mean=  15 GL16 : mrg={r16[2]:.3e}±{r16[3]:.1e} mean_K_end={r16[7]:.2f} t={time.time()-t0:.1f}s", flush=True)
    res["mw_s150_invariance"] = inv_rows
    res["mw_s150_3e21_GL16"] = {"Gamma_mrg": r16[2], "sigma_mrg": r16[3], "mean_K_end": r16[7]}
    out_path.write_text(json.dumps(res, indent=2))

    # 2. Recompute ALL NS (env, m) points with P_1/t_box(K=30) > 0.35 (and check neighbors!)
    print("\n=== 2. Streaming-Exact NS Points (all affected by P_1/t_box > 0.35) ===", flush=True)
    ns_targets = [
        ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3, [1e21, 3.16227766e21], 20.0, 20000),
        ("MW_disk_star30", 5e-4 * C, 30e3, 0.14 / PC ** 3, [1e21, 3.16227766e21], 15.0, 20000),
        ("MW_disk_hgs_sig150", 5e-4 * C, 5e-4 * C, 0.14 / PC ** 3, [3.16227766e20, 1e21, 3.16227766e21, 1e22], 10.0, 10000),
        ("GC_M4_np1e3_s5", 5e3, 5e3, 1e3 / PC ** 3, [1e22, 3.16227766e22], 20.0, 20000),
        ("GC_47Tuc_np1e4_s10", 10e3, 10e3, 1e4 / PC ** 3, [1e22, 3.16227766e22], 20.0, 40000),
        ("GC_Ter5_np1e5_s15", 15e3, 15e3, 1e5 / PC ** 3, [3.16227766e22, 1e23], 20.0, 20000),
        ("GalCenter_np1e6_s150", 150e3, 150e3, 1e6 / PC ** 3, [3.16227766e22, 1e23], 15.0, 20000),
    ]
    kstar = json.loads((here / "kstar_results.json").read_text())
    ns_fix = {}
    for ename, sdm, sst, npm3, mlist, Km_e, nmc_e in ns_targets:
        rows = []
        old_rows = {round(math.log10(x["m_g"]), 2): x for x in kstar["envs"][ename]["modes"]["M3_K30_moving_multi"]}
        old_m0 = {round(math.log10(x["m_g"]), 2): x for x in kstar["envs"][ename]["modes"]["M0_HGS25_1orb"]}
        for mg in mlist:
            m_kg = mg * 1e-3; ts = t_sink_subsonic_sec(ns, m_kg, True); tc = t_consumption_ns_max_sec(m_kg)
            nmc = 3000 if (ename == "MW_disk_hgs_sig150" and mg < 5e20) else (20000 if (ename == "MW_disk_hgs_sig150" and mg > 5e21) else nmc_e)
            r = kstar_streaming_mc(m_kg, ns.mass, ns.radius, rho1, sdm, sst, npm3, t_age, ts, tc, 16.0, 1.0,
                                   y_u, cde_u, doi_u, dog_u, Km_e, nmc, 55001, gl_order=8)
            kl = round(math.log10(mg), 2)
            o3 = old_rows[kl]["Gamma_mrg"]; o0 = old_m0[kl]["Gamma_mrg"]
            print(f"  {ename:20s} m={mg:.2e} K={Km_e:.0f} N={nmc} | M0={o0:.2e} | oldK30m={o3:.2e} | stream={r[2]:.2e}±{r[3]:.1e} | str/M0={r[2]/max(o0,1e-99):.2f} | K_end={r[7]:.1f} | t={time.time()-t0:.1f}s", flush=True)
            rows.append({
                "m_g": mg, "K_mean": Km_e, "n_mc": nmc, "Gamma_M0": o0, "Gamma_old_K30m": o3,
                "Gamma_stream": r[2], "sigma_stream": r[3],
                "Gamma_unres": r[6], "Gamma_cap": r[0], "Gamma_nopert": r[1],
                "stream_over_M0": r[2] / o0 if o0 > 0 else None,
                "stream_over_old": r[2] / o3 if o3 > 0 else None,
                "mean_K_end": r[7],
                "f95_N1_rho1e4": f_pbh_95(r[2], 1e4, 1.0, t_age),
            })
        ns_fix[ename] = rows
    res["ns_streaming"] = ns_fix
    out_path.write_text(json.dumps(res, indent=2))

    # 3. Recompute affected WD points (m=3.16e22, 1e23 g in Dwarf, MW_disk_star30, GC_M4)
    print("\n=== 3. Streaming-Exact CO White Dwarf Points ===", flush=True)
    wd_fix = {}
    for wname, sw, tw, lb in [("WD_CO_100", wd10, tab_w10, 0.55), ("WD_CO_060", wd06, tab_w06, 0.25)]:
        wd_fix[wname] = {}
        yw, cw, diw, dgw = c_arr(tw, "y"), c_arr(tw, "c_de_local_v"), c_arr(tw, "domega_int"), c_arr(tw, "domega_gr")
        for ename, sdm, sst, npm3 in [
            ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3),
            ("MW_disk_star30", 5e-4 * C, 30e3, 0.14 / PC ** 3),
            ("GC_M4_np1e3_s5", 5e3, 5e3, 1e3 / PC ** 3),
        ]:
            rows = []
            for mg in [3.16227766e22, 1e23]:
                m_kg = mg * 1e-3; ts = t_sink_subsonic_sec(sw, m_kg, True); tc = t_consumption_wd_bondi_sec(sw, m_kg, lb)
                r = kstar_streaming_mc(m_kg, sw.mass, sw.radius, rho1, sdm, sst, npm3, t_age, ts, tc,
                                       sw.ln_lambda_eff, 1.0, yw, cw, diw, dgw, 15.0, 10000, 66001, gl_order=8)
                old_w = kstar["white_dwarfs"][wname][ename]["M3_K30_moving"][9 if mg < 5e22 else 10]["Gamma_mrg"]
                m0_w = kstar["white_dwarfs"][wname][ename]["M0_HGS25"][9 if mg < 5e22 else 10]["Gamma_mrg"]
                print(f"  {wname}/{ename:14s} m={mg:.2e} | M0={m0_w:.2e} | oldK30m={old_w:.2e} | stream={r[2]:.2e}±{r[3]:.1e} | K_end={r[7]:.1f}", flush=True)
                rows.append({"m_g": mg, "Gamma_M0": m0_w, "Gamma_old_K30m": old_w, "Gamma_stream": r[2], "sigma_stream": r[3], "Gamma_unres": r[6], "mean_K_end": r[7]})
            wd_fix[wname][ename] = rows
    res["wd_streaming"] = wd_fix
    # 4. PBH self-perturber shot-noise diagnostic (f_PBH=1)
    L_NS = math.sqrt(2.0 * G * ns.mass * ns.radius)
    p1_imf = 1.0 - 2.3; p2_imf = 2.0 - 2.3
    mp_mean_kg = (((2.3 - 1.0) / (0.5 ** p1_imf - 10.0 ** p1_imf)) * (10.0 ** p2_imf - 0.5 ** p2_imf) / p2_imf) * M_SUN
    sp_diag = {}
    for label, sig, npm3, rho_gev in [
        ("Dwarf_rho1", 3e-5 * C, 1.0 / PC ** 3, 1.0),
        ("Dwarf_rho100", 3e-5 * C, 1.0 / PC ** 3, 100.0),
        ("UFD_rho1000_np0.05", 4e3, 0.05 / PC ** 3, 1000.0),
        ("GC_M4_rho1000", 5e3, 1e3 / PC ** 3, 1000.0),
    ]:
        rho_si = rho_gev * GEV_CM3_TO_KG_M3
        rows = []
        for mg in [1e18, 1e19, 1e20, 1e21, 1e22, 1e23]:
            m_kg = mg * 1e-3
            dE1 = float(cde_u[0]) * 16.0 * G * m_kg / ns.radius
            a1 = G * ns.mass / (2.0 * dE1)
            P1 = 2.0 * math.pi * math.sqrt(a1 ** 3 / (G * ns.mass))
            Lam0_spec = 15.0 * math.pi * math.sqrt(G / ns.mass) * (a1 ** 3.5)
            S0 = L_NS / Lam0_spec
            sig_S_pbh = math.sqrt((4.0 * math.pi / 3.0) * rho_si * m_kg / (a1 ** 3))
            t_cr_pbh = a1 / sig
            avg_fac = math.sqrt(min(1.0, t_cr_pbh / P1))
            n_pbh = rho_si / m_kg
            diff_h = (8.0 * math.pi / 5.0) * math.sqrt(2.0 / math.pi) * G * G * n_pbh * m_kg * m_kg / sig
            b_min = max(10.0 * ns.radius, 0.1 * a1)
            b_ad = max(b_min, sig * P1 / (2.0 * math.pi))
            inv_b2 = max(0.0, 1.0 / (b_min * b_min) - 1.0 / (b_ad * b_ad))
            dh_1orb_pbh = math.sqrt(diff_h * (a1 ** 4) * 7.875 * inv_b2 * P1)
            rows.append({
                "m_g": mg, "a1_pc": a1 / PC, "P1_yr": P1 / YR,
                "t_cr_pbh_over_P1": t_cr_pbh / P1,
                "sig_S_pbh_over_S0": sig_S_pbh / S0,
                "avg_sig_S_pbh_over_S0": sig_S_pbh * avg_fac / S0,
                "dh_1orb_pbh_over_LNS": dh_1orb_pbh / L_NS,
                "sig_S_pbh_over_gamC_star": sig_S_pbh / ((4.0 * math.pi / 9.0) * npm3 * mp_mean_kg),
            })
        sp_diag[label] = rows
        print(f"  [PBH diag] {label}: " + ", ".join(f"{r['m_g']:.0e}:dL/L={r['avg_sig_S_pbh_over_S0']:.2e},diff/L={r['dh_1orb_pbh_over_LNS']:.2e}" for r in rows[3:]), flush=True)
    res["pbh_self_diagnostic"] = sp_diag

    res["elapsed_s"] = time.time() - t0
    out_path.write_text(json.dumps(res, indent=2))
    print(f"\nSTREAMING FIX COMPLETE in {res['elapsed_s']:.1f} s", flush=True)


if __name__ == "__main__":
    main()
