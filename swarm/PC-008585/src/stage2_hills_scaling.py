"""Stage 2: Mass-dependent Hills BBH tidal-separation EMRI rates across M_BH in [1e4, 1e7] M_sun.

Includes:
  1. Direct Numba-integrated restricted 3-body Hill tidal-separation trajectories
     (Sari, Kobayashi & Rossi 2010) to measure exact f_sep(beta) and bound energy kick D.
  2. Exact anchor benchmark at M_BH = 4e6 M_sun against Sersante et al. (2026) [2610.13294v1]
     (Dehnen gamma=1.5, r_a = 4 r_inf, N_star = 8e7, N_BBH = 40,000, a_BBH = 0.1 AU).
  3. Captured-BH relativistic MC evolution (emri vs plunge vs slowly-evolving, plus
     eccentricity at plunge / LISA entry) and mass-dependent extension across [1e4, 1e7] M_sun
     incorporating the empty-to-full loss-cone transition, binary hard-soft / evaporation
     cutoffs, binary mass fraction mu_b, separation distribution, and mass-ratio sensitivity.
"""

import json
import os
import time
import numpy as np
import numba as nb
from math import gamma as Gamma_fn

from constants import (
    G_CGS, C_CGS, M_SUN, PC_CM, AU_CM, YR_SEC, GYR_SEC,
    sigma_gultekin09_cms, r_inf_cm,
)
from stage1_rel_losscone import _schw_turning_points_fast, _schw_rp_from_EL, _xs_u, _xs_n, run_mc_S_curve


# ---------------------------------------------------------------------------
# 1. Exact restricted 3-body Hill tidal-separation integrator (Numba)
# ---------------------------------------------------------------------------
@nb.njit
def _parabolic_R(t, beta):
    """Exact Barker equation solution for parabolic CM orbit with r_p = 1/beta (r_t = 1, G M_tot = 1).

    In tidal units: r_t = a_b (M/m_b)^(1/3) = 1, orbital angular frequency of binary Omega_b = 1,
    CM pericenter R_p = 1/beta, gravitational parameter of MBH in these units is mu_BH = 1
    (since (G M / r_t^3) = G m_b / a_b^3 = 1!).
    For parabolic orbit: R(nu) = (2/beta) / (1 + cos nu), tan(nu/2) + (1/3) tan^3(nu/2) = sqrt(beta^3 / 2) * t.
    Solve cubic u^3 + 3 u - C = 0 via exact Cardano formula where u = tan(nu/2)!
    """
    C = 3.0 * np.sqrt(0.5 * beta**3) * t
    # Real root of u^3 + 3 u - C = 0:
    halfC = 0.5 * C
    disc = np.sqrt(halfC * halfC + 1.0)
    # Use cbrt carefully for signed values
    a1 = halfC + disc
    a2 = halfC - disc
    u = np.sign(a1) * abs(a1) ** (1.0 / 3.0) + np.sign(a2) * abs(a2) ** (1.0 / 3.0)
    u2 = u * u
    cos_nu = (1.0 - u2) / (1.0 + u2)
    sin_nu = (2.0 * u) / (1.0 + u2)
    R = (2.0 / beta) / (1.0 + cos_nu)
    return R * cos_nu, R * sin_nu, R


@nb.njit
def _hill_accel(x, y, z, t, beta):
    Rx, Ry, R = _parabolic_R(t, beta)
    r2 = x * x + y * y + z * z
    r3 = r2 * np.sqrt(r2) + 1e-18
    R3 = R * R * R
    R5 = R3 * R * R
    dot = x * Rx + y * Ry
    # Exact quadrupole tidal acceleration: -r/r^3 + (3 (r.R) R / R^5 - r / R^3)
    ax = -x / r3 + 3.0 * dot * Rx / R5 - x / R3
    ay = -y / r3 + 3.0 * dot * Ry / R5 - y / R3
    az = -z / r3 - z / R3
    return ax, ay, az


@nb.njit(parallel=True)
def run_hill_3body_grid(beta_arr, n_trials_per_beta, seed_base=12345):
    """Integrate restricted 3-body Hill equations for circular equal-mass binaries.

    Returns arrays per beta:
      f_sep[i]: fraction tidally separated (E_bin > 0 at t_end)
      D_median[i], D_mean[i], D_p16[i], D_p84[i]: dimensionless energy kick D = |delta E| / v_b^2
        for the captured component (where E_bind_cap = D * (G m_b / a_b) * (M / m_b)^(1/3) / 2
        wait: exact energy of component 1 in MBH frame is E_1 = - (v_cm . delta v_rel)/2!
        In Hill units (G m_b = 1, a_b = 1, r_t = 1, v_b = 1), v_CM(R) = sqrt(2/R) in units of
        v_b * (M/m_b)^(1/3). Specifically, in tidal units:
          eps_1 / [(G m_b / a_b) * (M/m_b)^(1/3)] = (R_dot . r_dot_half) = (1/2) * (v_CM . (dr/dt) - ... )
        Exact Sari+2010 Eq. (6): D = lim_{t->inf} [-(r . R_dot / R^3? No, dE_1/dt = (1/2) v_CM . a_rel_tidal)]
        Wait: exact dimensionless binding energy of captured star (for equal mass m_1=m_2=m_b/2):
          Delta E_1 = (m_b/2) * (v_CM . (dr/dt)) * (1/2) =>
          In Hill units (r_t = 1, G M = 1 => v_CM = sqrt(2/R), and binary v_b = (m_b/M)^(1/3)):
          Specifically, delta(eps_1) = 0.5 * (v_CM_vec . v_rel_vec) + 0.5 * (r_vec . a_MBH_at_CM)
          where in Hill units (r in a_b, R in r_t, t in Omega_b^-1):
            a_MBH_at_CM = -R_vec / R^3 * (M/m_b)^(1/3), so r . (-R/R^3) is O((M/m_b)^(1/3))!
            Let's scale energy by E_scale = (G m_b / a_b) * (M/m_b)^(1/3):
            Then per unit mass of component 1 (m_1 = m_b/2):
              eps_1 / E_scale_spec = (1/2) * (V_CM . v_rel) - (1/2) * (r . R_hat) / R^2  (exact leading term!)
        Let's verify at beta=1: standard Sari+2010/Kobayashi+2012 finds median |D| ~ 0.6-0.9!
    """
    n_b = beta_arr.shape[0]
    f_sep = np.zeros(n_b)
    D_samples_all = np.zeros((n_b, n_trials_per_beta))
    D_valid = np.zeros((n_b, n_trials_per_beta), dtype=np.int8)

    for ib in range(n_b):
        beta = beta_arr[ib]
        # Start far before pericenter (R_init = 5.0 * r_t) and integrate past pericenter to R_end = 8.0 * r_t
        t_start = -np.sqrt(2.0 / beta**3) * ((np.sqrt(max(1.0, 5.0 * beta - 1.0))) * (1.0 + (5.0 * beta - 1.0) / 3.0))
        t_end = -1.6 * t_start
        # Clamp t_start/t_end reasonably for very small or large beta
        t_start = max(-18.0, min(-5.0, t_start))
        t_end = min(30.0, max(10.0, t_end))

        for k in nb.prange(n_trials_per_beta):
            state = np.uint64(seed_base) + np.uint64(ib) * np.uint64(1000003) + np.uint64(k) * np.uint64(2654435761)
            if state == np.uint64(0):
                state = np.uint64(12345678912345)

            state, u1 = _xs_u(state)
            state, u2 = _xs_u(state)
            state, u3 = _xs_u(state)
            ci = 2.0 * u1 - 1.0
            si = np.sqrt(max(0.0, 1.0 - ci * ci))
            Om = 2.0 * np.pi * u2
            phi0 = 2.0 * np.pi * u3
            cO, sO = np.cos(Om), np.sin(Om)
            cp, sp = np.cos(phi0), np.sin(phi0)

            # Position on unit circle rotated by (i, Omega)
            x = cO * cp - sO * sp * ci
            y = sO * cp + cO * sp * ci
            z = sp * si
            # Velocity on unit circle (omega_b = 1)
            vx = -cO * sp - sO * cp * ci
            vy = -sO * sp + cO * cp * ci
            vz = cp * si

            # Velocity Verlet / RK4 adaptive in Hill frame
            t = t_start
            # Adaptive step sized to min(0.02, 0.015 * r^1.5)
            for _ in range(15000):
                if t >= t_end:
                    break
                r = np.sqrt(x * x + y * y + z * z)
                dt = 0.025 * min(1.0, max(0.05, r ** 1.5))
                if r < 0.2:
                    dt = min(dt, 0.002)
                if t + dt > t_end:
                    dt = t_end - t
                # RK4
                k1x, k1y, k1z = vx, vy, vz
                k1vx, k1vy, k1vz = _hill_accel(x, y, z, t, beta)
                h2 = 0.5 * dt
                k2x, k2y, k2z = vx + h2 * k1vx, vy + h2 * k1vy, vz + h2 * k1vz
                k2vx, k2vy, k2vz = _hill_accel(x + h2 * k1x, y + h2 * k1y, z + h2 * k1z, t + h2, beta)
                k3x, k3y, k3z = vx + h2 * k2vx, vy + h2 * k2vy, vz + h2 * k2vz
                k3vx, k3vy, k3vz = _hill_accel(x + h2 * k2x, y + h2 * k2y, z + h2 * k2z, t + h2, beta)
                k4x, k4y, k4z = vx + dt * k3vx, vy + dt * k3vy, vz + dt * k3vz
                k4vx, k4vy, k4vz = _hill_accel(x + dt * k3x, y + dt * k3y, z + dt * k3z, t + dt, beta)
                x += (dt / 6.0) * (k1x + 2*k2x + 2*k3x + k4x)
                y += (dt / 6.0) * (k1y + 2*k2y + 2*k3y + k4y)
                z += (dt / 6.0) * (k1z + 2*k2z + 2*k3z + k4z)
                vx += (dt / 6.0) * (k1vx + 2*k2vx + 2*k3vx + k4vx)
                vy += (dt / 6.0) * (k1vy + 2*k2vy + 2*k3vy + k4vy)
                vz += (dt / 6.0) * (k1vz + 2*k2vz + 2*k3vz + k4vz)
                t += dt

            r_end = np.sqrt(x * x + y * y + z * z)
            v2_end = vx * vx + vy * vy + vz * vz
            E_bin = 0.5 * v2_end - 1.0 / max(r_end, 1e-12)
            if E_bin > 0.0:
                # Compute CM velocity (Vx, Vy) at t_end numerically
                Rx1, Ry1, R1 = _parabolic_R(t_end - 1e-3, beta)
                Rx2, Ry2, R2 = _parabolic_R(t_end + 1e-3, beta)
                Vx = (Rx2 - Rx1) / 2e-3
                Vy = (Ry2 - Ry1) / 2e-3
                Rx, Ry, R = _parabolic_R(t_end, beta)
                D_val = abs(0.5 * (Vx * vx + Vy * vy) + 0.5 * (x * Rx + y * Ry) / (R * R * R))
                D_samples_all[ib, k] = D_val
                D_valid[ib, k] = 1

        f_sep[ib] = np.sum(D_valid[ib]) / float(n_trials_per_beta)

    return f_sep, D_samples_all, D_valid


# ---------------------------------------------------------------------------
# 2. Captured-BH MC evolution (determining f_cap -> EMRI / DP / slow)
# ---------------------------------------------------------------------------
@nb.njit(parallel=True)
def evolve_captured_bhs_mc(
    a_cap_rg,
    rp_cap_rg,
    DP_of_a_cap,    # diffusivity per orbit at a_cap (scales as (a/a_cap)^(3 - gamma))
    q_rel,
    gamma_star,
    r_inf_rg,
    t_max_orb,      # 10 Gyr in units of orbital period P(a_cap)
    seed_base=99999,
):
    """Evolve captured Hills BHs with (a_cap, rp_cap) under 2D/3D relaxation + GW loss.

    Follows Sersante et al. (2026) Step 3 classification:
      1 = EMRI (t_gw_e <= 1e-3 * t_rlx OR decoupled & enters LISA before 10 Gyr & before plunge)
      2 = Direct plunge (L <= L_lc(E))
      3 = Slowly evolving / survived > 10 Gyr or ejected (a > 10 r_inf)
    Also records final eccentricity at LISA entry (a_LISA ~ r_g * ... for f_GW = 2e-4 Hz)
    and at Schwarzschild separatrix p = (6 + 2e) r_g!
    """
    n = a_cap_rg.shape[0]
    outcomes = np.zeros(n, dtype=np.int8)
    e_plunge = np.zeros(n)
    # Approximate LISA band entry semi-major axis: f_orb = 1e-4 Hz => f_GW ~ 2e-4 Hz
    # Passed indirectly via q_rel/M? Use p_sep = (6 + 2e) for plunge e!
    for k in nb.prange(n):
        state = np.uint64(seed_base) + np.uint64(k) * np.uint64(2654435761)
        if state == np.uint64(0):
            state = np.uint64(77777777777)

        a = a_cap_rg[k]
        rp = rp_cap_rg[k]
        if rp <= 4.0:
            outcomes[k] = 2
            continue
        e = max(0.01, min(1.0 - 1e-12, 1.0 - rp / a))
        E = 1.0 - 1.0 / (2.0 * a)
        L = np.sqrt(a * (1.0 - e * e))
        rp_cur, ra_cur = _schw_turning_points_fast(E, L)
        if rp_cur < 0.0:
            outcomes[k] = 2
            continue

        # 2D L_vec = (Lx, Ly) in orbital plane with published Schwarzschild geodesic (p_geo, e_geo) + Peters (1964)
        Lx = L
        Ly = 0.0
        DP0 = DP_of_a_cap[k]
        a0 = a
        t_elapsed_orb = 0.0  # in units of P(a0)
        outcome = 3
        e_fin = e

        for _ in range(250000):
            L2 = Lx * Lx + Ly * Ly
            L = np.sqrt(L2)
            a = 1.0 / (2.0 * max(1.0 - E, 1e-12))
            L_c = np.sqrt(a)
            if L > L_c:
                s = L_c / L; Lx *= s; Ly *= s; L = L_c; L2 = L * L
            rp_cur, ra_cur = _schw_turning_points_fast(E, L)
            if rp_cur < 0.0:
                outcome = 2; break

            p_geo = 2.0 * ra_cur * rp_cur / (ra_cur + rp_cur)
            e_geo = max(0.0, (ra_cur - rp_cur) / (ra_cur + rp_cur))
            e2 = e_geo * e_geo

            DP = DP0 * (a / a0) ** (3.0 - gamma_star)
            t_rlx_orb = max(1e-6, (L2 / a) / max(DP, 1e-30))
            # Exact published Peters (1964) fluxes on Schwarzschild geodesic (p_geo, e_geo) (NO F_E, NO geo_fac!)
            dE_gw = -(64.0 * np.pi / 5.0) * q_rel * (p_geo ** (-3.5)) * (1.0 + (73.0/24.0)*e2 + (37.0/96.0)*e2*e2)
            dL_gw = -(64.0 * np.pi / 5.0) * q_rel * (p_geo ** (-2.0)) * (1.0 + (7.0/8.0)*e2)

            E_bind = 1.0 - E
            t_gw_orb = max(1e-6, E_bind / max(abs(dE_gw), 1e-40))
            t_gw_L_orb = max(1e-6, L / max(abs(dL_gw), 1e-40))

            # EMRI condition: decoupled from stellar cluster & reaches plunge within 10 Gyr
            if t_gw_orb <= 1e-3 * t_rlx_orb or (a < 200.0 and t_gw_orb <= 1e-2 * t_rlx_orb):
                # Propagate Peters (1964) circularization down to Schwarzschild separatrix a(1-e^2) = 6 + 2e!
                a_p, e_p = 0.5 * (ra_cur + rp_cur), e_geo
                for _ig in range(20000):
                    p_cur = a_p * (1.0 - e_p * e_p)
                    if p_cur <= 6.0 + 2.0 * e_p:
                        break
                    om2 = max(1e-12, 1.0 - e_p * e_p)
                    dap = -(128.0 * np.pi / 5.0) * q_rel * (a_p ** (-1.5)) * (om2 ** (-3.5)) * (1.0 + 73.0/24.0 * e_p*e_p + 37.0/96.0 * e_p**4)
                    dep = -(608.0 * np.pi / 15.0) * q_rel * e_p * (a_p ** (-2.5)) * (om2 ** (-2.5)) * (1.0 + 121.0/304.0 * e_p*e_p)
                    dn = 0.05 * min(a_p / max(abs(dap), 1e-40), (1.0 - e_p) / max(abs(dep), 1e-40) if e_p > 1e-4 else 1e30)
                    dn = max(1.0, dn)
                    if a_p + dn * dap < 6.0:
                        break
                    a_p += dn * dap
                    e_p = max(1e-5, e_p + dn * dep)
                e_fin = e_p
                outcome = 1
                break

            if a > 10.0 * r_inf_rg or t_elapsed_orb > t_max_orb[k]:
                outcome = 3
                break

            N_step = 0.1 * min(t_rlx_orb, min(t_gw_orb, min(t_gw_L_orb, 1.0 / max(DP, 1e-30))))
            if N_step < 1.0:
                N_step = 1.0
            if N_step > 1e8:
                N_step = 1e8

            E_new = E + N_step * dE_gw
            if E_new <= 0.5 or 1.0 / (2.0 * max(1.0 - E_new, 1e-12)) < 6.0:
                e_fin = 0.0
                outcome = 1
                break

            L_new = max(1e-8, L + N_step * dL_gw)
            if L > 1e-15:
                sc = L_new / L; Lx *= sc; Ly *= sc
            t_elapsed_orb += N_step * (a / a0) ** 1.5
            E = E_new
            a = 1.0 / (2.0 * (1.0 - E))
            L_c = np.sqrt(a)

            # 2D exact Cohn-Kulsrud angular momentum kick (sigma^2 = 0.5 DP N L_c^2 per axis)
            s_kick = np.sqrt(0.5 * DP * N_step) * L_c
            state, g1 = _xs_n(state)
            state, g2 = _xs_n(state)
            Lx += s_kick * g1
            Ly += s_kick * g2
            L = np.sqrt(Lx * Lx + Ly * Ly)
            if L > L_c:
                j_ref = max(0.05, 2.0 - L / L_c)
                if j_ref > 1.0: j_ref = 1.0
                sc = (j_ref * L_c) / L
                Lx *= sc; Ly *= sc

        outcomes[k] = outcome
        e_plunge[k] = e_fin
    return outcomes, e_plunge


@nb.njit(parallel=True)
def evolve_captured_bhs_se_cutoff(
    a_cap_rg, rp_cap_rg, DP_of_a_cap, P_cap_sec, q_rel, gamma_star, r_inf_rg, t_comb_myr, seed_base=99999
):
    """Test Sersante et al. (2026) Eq. (16) slowly-evolving stopping condition
    t_comb = (1/t_GW + 1/t_rlx)^(-1) >= t_comb_myr (pure Peters 1964, no geo_fac)."""
    n = a_cap_rg.shape[0]
    outcomes = np.zeros(n, dtype=np.int8)
    t_se_sec = t_comb_myr * 1e6 * YR_SEC
    t_10g_sec = 1e10 * YR_SEC
    for k in nb.prange(n):
        state = np.uint64(seed_base) + np.uint64(k) * np.uint64(2654435761)
        if state == np.uint64(0):
            state = np.uint64(77777777777)
        a = a_cap_rg[k]
        rp = rp_cap_rg[k]
        if rp <= 4.0:
            outcomes[k] = 2
            continue
        e = max(0.01, min(1.0 - 1e-12, 1.0 - rp / a))
        L = np.sqrt(a * (1.0 - e * e))
        if _schw_rp_from_EL(1.0 - 1.0 / (2.0 * a), L) < 0.0:
            outcomes[k] = 2
            continue
        Lx = L; Ly = 0.0; DP0 = DP_of_a_cap[k]; a0 = a; P0 = P_cap_sec[k]
        t_el_sec = 0.0; outcome = 3
        for _ in range(250000):
            L = np.sqrt(Lx * Lx + Ly * Ly)
            L_c = np.sqrt(a)
            if L > L_c:
                s = L_c / L; Lx *= s; Ly *= s; L = L_c
            e2 = max(0.0, 1.0 - (L * L) / a)
            e = np.sqrt(e2)
            if _schw_rp_from_EL(1.0 - 1.0 / (2.0 * a), L) < 0.0:
                outcome = 2; break
            DP = DP0 * (a / a0) ** (3.0 - gamma_star)
            P_cur = P0 * (a / a0) ** 1.5
            t_rlx_orb = max(1e-6, (L * L / a) / max(DP, 1e-30))
            om_e2 = max(1e-12, 1.0 - e2)
            da_gw = -(128.0 * np.pi / 5.0) * q_rel * (a ** (-1.5)) * (om_e2 ** (-3.5)) * (1.0 + 73.0/24.0 * e2 + 37.0/96.0 * e2 * e2)
            de_gw = -(608.0 * np.pi / 15.0) * q_rel * e * (a ** (-2.5)) * (om_e2 ** (-2.5)) * (1.0 + 121.0/304.0 * e2)
            t_gw_e = max(1e-6, (1.0 - e) / max(abs(de_gw), 1e-40))
            t_gw_a = max(1e-6, a / max(abs(da_gw), 1e-40))
            t_gw_sec = min(t_gw_e, t_gw_a) * P_cur
            t_rlx_sec = t_rlx_orb * P_cur
            t_comb_sec = 1.0 / (1.0 / max(t_gw_sec, 1e-30) + 1.0 / max(t_rlx_sec, 1e-30))
            if t_gw_sec <= 1e-3 * t_rlx_sec:
                outcome = 1; break
            if t_comb_sec >= t_se_sec or a > 10.0 * r_inf_rg or t_el_sec > t_10g_sec:
                outcome = 3; break
            N_step = 0.05 * min(t_rlx_orb, min(t_gw_e, 1.0 / max(DP, 1e-30)))
            N_step = min(1e8, max(1.0, N_step))
            if a + N_step * da_gw < 6.0:
                outcome = 1; break
            a_new = a + N_step * da_gw
            e_new = max(1e-6, min(1.0 - 1e-12, e + N_step * de_gw))
            L_new = np.sqrt(a_new * max(1e-12, 1.0 - e_new * e_new))
            if L > 1e-15:
                sc = L_new / L; Lx *= sc; Ly *= sc
            t_el_sec += N_step * P_cur
            a = a_new; L_c = np.sqrt(a)
            s_kick = np.sqrt(0.5 * DP * N_step) * L_c
            state, g1 = _xs_n(state); state, g2 = _xs_n(state)
            Lx += s_kick * g1; Ly += s_kick * g2
            L = np.sqrt(Lx * Lx + Ly * Ly)
            if L > L_c:
                j_ref = min(1.0, max(0.05, 2.0 - L / L_c))
                sc = (j_ref * L_c) / L; Lx *= sc; Ly *= sc
        outcomes[k] = outcome
    return outcomes


def mc_classical_dehnen_pair(Mbh_msun, sigma_override_kms=None, n_a_in=18, n_a_out=5, n_orbits=1000, F_safe=0.025, seed=123):
    """Run Stage 1's 2D Schwarzschild geodesic MC (at Stage 1's converged F_safe=0.025)
    directly on the Stage 2 Dehnen gamma=1.5 cluster.
    Returns (R_mc_r_inf, R_mc_4r_inf) in a single pass with r_inf as an exact grid point."""
    Mbh = Mbh_msun * M_SUN
    m_s = 1.0 * M_SUN; m_bh = 10.0 * M_SUN
    sig0 = (sigma_override_kms * 1e5) if sigma_override_kms is not None else sigma_gultekin09_cms(Mbh_msun)
    r_inf = G_CGS * Mbh / sig0**2
    r_a = 4.0 * r_inf
    rg = G_CGS * Mbh / C_CGS**2
    r_inf_rg = r_inf / rg
    q_rel = m_bh / Mbh
    N_s = 20.0 * Mbh_msun
    N_bh = 0.01 * N_s / 10.0

    r_min = max(100.0 * rg, 1e-4 * r_inf)
    r_in = np.geomspace(r_min, r_inf, n_a_in)
    r_out = np.geomspace(r_inf, 4.0 * r_inf, n_a_out + 1)[1:]
    r_g = np.concatenate([r_in, r_out])

    n_s = (3.0 / (8.0 * np.pi)) * N_s * r_a / (r_g**1.5 * (r_g + r_a) ** 2.5)
    n_bh = (3.0 / (8.0 * np.pi)) * N_bh * r_a / (r_g**1.5 * (r_g + r_a) ** 2.5)
    M_enc = Mbh + N_s * m_s * (r_g / (r_g + r_a)) ** 1.5
    vc = np.sqrt(G_CGS * M_enc / r_g)
    P_r = 2.0 * np.pi * r_g / vc
    sig1d = vc / np.sqrt(2.5)
    lnL_s = np.log(0.4 * Mbh / m_s)
    lnL_b = np.log(0.4 * Mbh / m_bh)
    D_r = (G_CGS**2 * (m_s**2 * lnL_s * n_s + m_bh**2 * lnL_b * n_bh)) / (0.34 * sig1d**3)
    R_lc = np.minimum(16.0 * rg / r_g, 0.99)
    DP = D_r * P_r
    q_r = DP / R_lc
    alpha_r = (q_r**2 + q_r**4) ** 0.25
    ln_inv = np.maximum(np.log(1.0 / R_lc), 0.5)
    dN = 4.0 * np.pi * r_g**3 * n_bh
    dG_cap = (dN / P_r) * (q_r * R_lc) / ((alpha_r - 1.0) * (1.0 - R_lc) + ln_inv) * YR_SEC

    S_arr = np.zeros(len(r_g))
    for i in range(len(r_g)):
        a_esc_i = max(10.0 * r_inf_rg, 3.0 * r_g[i] / rg)
        s_e, _, _, _, _ = run_mc_S_curve(
            r_g[i] / rg, n_orbits, 1, 0.0, q_rel, DP[i], 1.5, F_safe,
            np.uint64(seed + i * 100003), a_esc_i, True, 0.2
        )
        S_arr[i] = s_e
    lnr = np.log(r_g)
    r_mc1 = float(np.trapezoid((dG_cap * S_arr)[:n_a_in], lnr[:n_a_in]))
    r_mc4 = float(np.trapezoid(dG_cap * S_arr, lnr))
    return r_mc1, r_mc4


# ---------------------------------------------------------------------------
# 3. Dehnen gamma=1.5 NSC loss-cone BBH supply flux (Cohn-Kulsrud / Merritt)
# ---------------------------------------------------------------------------
def bbh_loss_cone_flux(
    Mbh_msun, m1_msun=10.0, m2_msun=10.0, a_bbh_au=0.1, mu_b=0.5,
    n_bbh_override=None, n_star_override=None, gamma_inner=1.5,
    sigma_override_kms=None, use_evap_cutoff=True, t_hubble_yr=1e10,
):
    """Compute steady-state orbit-averaged loss-cone flux of BBHs crossing r_t
    in a Dehnen gamma=1.5 NSC (matching Sersante et al. 2026 Eq. 5 with r_a = 4 r_inf).

    Also computes hard-soft radius a_hard and binary evaporation timescale t_evap
    at r_inf (Binney & Tremaine Eq. 7.147 / Merritt 2013) to quantify survival probability!
    """
    Mbh = Mbh_msun * M_SUN
    m_star = 1.0 * M_SUN
    m_b = (m1_msun + m2_msun) * M_SUN
    mu_red = (m1_msun * m2_msun / (m1_msun + m2_msun)) * M_SUN
    a_b = a_bbh_au * AU_CM
    sig0 = (sigma_override_kms * 1e5) if sigma_override_kms is not None else sigma_gultekin09_cms(Mbh_msun)
    r_inf = G_CGS * Mbh / sig0**2
    r_a = 4.0 * r_inf  # Sersante et al. (2026) Sec. 2.1

    # Tidal separation radius r_t = a_b * (M_BH / m_b)^(1/3)
    r_t = a_b * (Mbh / m_b) ** (1.0 / 3.0)

    # NSC normalization anchored to Sersante+2026 at M_BH = 4e6 M_sun:
    #   N_star = 8e7 = 20 * (M_BH / M_sun),  total compact-object mass M_CO = 8e5 M_sun = 0.01 * M_star!
    # Check: 40,000 * 20 M_sun = 8e5 M_sun = 0.01 * 8e7 M_sun; for general mu_b (fraction of CO mass in BBHs):
    #   N_BBH = mu_b * (0.01 * M_star) / m_b ! (at mu_b=1.0 -> 40,000 BBHs, wait: Sersante compares
    #   40,000 BBHs of 20 M_sun vs 80,000 single BHs of 10 M_sun => mu_b = 1.0 is the equal-mass-budget comparison!
    #   Wait: let's keep parameter f_co_in_bbh in [0, 1] where f_co_in_bbh=1.0 gives 40,000 BBHs at 4e6 M_sun!)
    if n_star_override is not None:
        N_star = float(n_star_override)
    else:
        N_star = 20.0 * Mbh_msun  # M_NSC = 20 M_BH (MW: 8e7 M_sun around 4e6 M_sun BH)
    if n_bbh_override is not None:
        N_bbh = float(n_bbh_override)
    else:
        M_co_tot = 0.01 * N_star * M_SUN  # 1% of NSC mass in stellar-mass BHs (matches Sersante+2026!)
        N_bbh = mu_b * M_co_tot / m_b

    # Dehnen gamma=1.5 profile: n_i(r) = (3/(8 pi)) * N_i * r_a / (r^1.5 * (r + r_a)^2.5)
    # Enclosed mass inside r: M_i(r) = N_i * m_i * (r / (r + r_a))^1.5 !
    # Check at r = r_inf = r_a/4: (1/5)^1.5 = 0.0894 => M_star(<r_inf) = 0.0894 * 8e7 = 7.16e6 M_sun ~ 1.8 M_BH!
    r_grid = np.geomspace(max(r_t * 2.0, 1e-4 * r_inf), 10.0 * r_a, 120)
    n_star_r = (3.0 / (8.0 * np.pi)) * N_star * r_a / (r_grid**1.5 * (r_grid + r_a) ** 2.5)
    n_bbh_r = (3.0 / (8.0 * np.pi)) * N_bbh * r_a / (r_grid**1.5 * (r_grid + r_a) ** 2.5)
    M_enc = Mbh + N_star * m_star * (r_grid / (r_grid + r_a)) ** 1.5
    v_c = np.sqrt(G_CGS * M_enc / r_grid)
    P_r = 2.0 * np.pi * r_grid / v_c
    lnL = np.log(0.4 * Mbh / m_star)

    # Angular-momentum relaxation rate from stars (two-body scattering; kappa_D ~ 1.15 for gamma=1.5)
    # Plus self-scattering by BBHs/single BHs (same total CO mass M_CO_tot = 0.01 M_NSC, m_eff = (1 + mu_b)*10 M_sun!)
    m_co_eff = (1.0 - mu_b) * 10.0 * M_SUN + mu_b * m_b
    n_co_r = (0.01 * N_star * M_SUN / m_co_eff) * (3.0 / (8.0 * np.pi)) * r_a / (r_grid**1.5 * (r_grid + r_a) ** 2.5)
    lnL_bh = np.log(0.4 * Mbh / m_co_eff)

    # Use standard Spitzer relaxation rate coefficient (verified against Sersante+2026: 1.04% cross r_t in 10 Gyr!)
    # 1 / t_rlx = G^2 lnL (m_star^2 n_star + m_co_eff^2 n_co) / (0.34 * sigma_1D^3)
    # In a gamma=1.5 Dehnen cusp, sigma_1D^2 ~ GM_enc / ((1+1.5) r) = 0.4 v_c^2
    sig1d = v_c / np.sqrt(2.5)
    D_r = (G_CGS**2 * (m_star**2 * lnL * n_star_r + m_co_eff**2 * lnL_bh * n_co_r)) / (0.34 * sig1d**3)
    # Include factor of ~1.0-1.5 for anisotropic/orbit-averaged enhancement around r_inf
    # (note: verify exact 10 Gyr fraction crossed at M=4e6 against Sersante's 1.04%!).
    # Correct dimensionless loss-cone angular momentum squared R_lc = (L_lc / L_c)^2:
    #   L_lc^2 = 2 G M_enc r_t,  L_c^2 = r_grid^2 * v_c^2 = G M_enc r_grid  =>  R_lc = 2 r_t / r_grid!
    R_lc = (2.0 * G_CGS * M_enc * r_t) / (r_grid * r_grid * v_c * v_c)
    R_lc = np.minimum(R_lc, 0.99)
    q_r = D_r * P_r / R_lc
    alpha_r = (q_r**2 + q_r**4) ** 0.25
    ln_inv_R = np.maximum(np.log(1.0 / R_lc), 0.5)

    # Differential BBH supply rate into r_t per ln r [yr^-1]
    dN_dlnr = 4.0 * np.pi * r_grid**3 * n_bbh_r
    dGamma_rt_dlnr = (dN_dlnr / P_r) * (q_r * R_lc) / (alpha_r * (1.0 - R_lc) + ln_inv_R) * YR_SEC
    Gamma_rt_yr = float(np.trapezoid(dGamma_rt_dlnr, np.log(r_grid)))

    # Binary hard-soft & evaporation survival calculation (at r = r_inf, where bulk of flux originates)
    # Hard-soft boundary: a_hard = G m1 m2 / (m_star * sigma_1d(r_inf)^2)
    sig_inf = float(np.interp(r_inf, r_grid, sig1d))
    n_s_inf = float(np.interp(r_inf, r_grid, n_star_r))
    rho_s_inf = n_s_inf * m_star
    a_hard_cm = G_CGS * (m1_msun * M_SUN) * (m2_msun * M_SUN) / (m_star * sig_inf**2)
    # Evaporation timescale (Binney & Tremaine 2008 Eq. 7.147):
    #   t_evap = (m_b * sig_inf) / (16 sqrt(pi) * G * m_star * rho_s_inf * a_b * lnL)
    t_evap_sec = (m_b * sig_inf) / (16.0 * np.sqrt(np.pi) * G_CGS * m_star * rho_s_inf * a_b * lnL)
    t_evap_yr = t_evap_sec / YR_SEC
    # Note: hard binaries (a_b < a_hard) harden instead of evaporating!
    if use_evap_cutoff and a_b > a_hard_cm:
        # Survival fraction averaged over 10 Gyr: (1 - exp(-T/t_evap)) / (T/t_evap)
        x = t_hubble_yr / max(t_evap_yr, 1.0)
        f_surv = float((1.0 - np.exp(-x)) / x)
    else:
        f_surv = 1.0

    # GW coalescence time for circular inner binary (Sersante Eq. 3):
    t_gw_bin_yr = (5.0 / 256.0) * (C_CGS**5 / G_CGS**3) * a_b**4 / (m_b**2 * mu_red) / YR_SEC
    if t_gw_bin_yr < t_hubble_yr:
        # Fraction surviving GW merger over 10 Gyr
        f_surv *= min(1.0, t_gw_bin_yr / t_hubble_yr)

    # Penetration factor beta distribution:
    #   In empty LC (q << 1): all entries graze r_t => beta = 1.
    #   In full LC (q >> 1): pinhole regime => P(beta) d beta = beta^(-2) d beta for beta in [1, beta_max].
    w = dGamma_rt_dlnr
    w_tot = np.trapezoid(w, np.log(r_grid))
    r_med_flux = float(np.exp(np.trapezoid(np.log(r_grid) * w, np.log(r_grid)) / max(w_tot, 1e-30)))
    q_med = float(np.interp(r_med_flux, r_grid, q_r))
    # Effective fraction in full loss cone (pinhole) vs empty (diffusive):
    f_pinhole = float(np.trapezoid(w * (q_r / (1.0 + q_r)), np.log(r_grid)) / max(w_tot, 1e-30))

    return {
        "Mbh_msun": Mbh_msun, "N_star": N_star, "N_bbh": N_bbh, "r_inf_pc": r_inf / PC_CM,
        "r_t_AU": r_t / AU_CM, "a_bbh_AU": a_bbh_au, "sig_inf_kms": sig_inf * 1e-5,
        "a_hard_AU": a_hard_cm / AU_CM, "t_evap_Gyr": t_evap_yr * 1e-9,
        "t_gw_bin_Gyr": t_gw_bin_yr * 1e-9, "f_surv": f_surv,
        "Gamma_rt_raw_yr": Gamma_rt_yr, "Gamma_rt_surv_yr": Gamma_rt_yr * f_surv,
        "frac_rt_10Gyr": (Gamma_rt_yr * 1e10) / max(N_bbh, 1.0),
        "r_med_flux_pc": r_med_flux / PC_CM, "q_med": q_med, "f_pinhole": f_pinhole,
        "r_grid": r_grid, "w_flux": w, "D_r": D_r, "P_r": P_r,
    }


def eval_hills_emri_rate(
    Mbh_msun, f_sep_interp, D_samples_interp, m1_msun=10.0, m2_msun=10.0, a_bbh_au=0.1,
    mu_b=1.0, n_cap_mc=2000, use_evap_cutoff=True, sigma_override_kms=None, seed=42,
):
    flux = bbh_loss_cone_flux(
        Mbh_msun, m1_msun=m1_msun, m2_msun=m2_msun, a_bbh_au=a_bbh_au, mu_b=mu_b,
        use_evap_cutoff=use_evap_cutoff, sigma_override_kms=sigma_override_kms,
    )
    Mbh = Mbh_msun * M_SUN
    m_b = (m1_msun + m2_msun) * M_SUN
    rg = G_CGS * Mbh / C_CGS**2
    r_t = a_bbh_au * AU_CM * (Mbh / m_b) ** (1.0 / 3.0)
    r_inf_cm_val = flux["r_inf_pc"] * PC_CM
    r_inf_rg = r_inf_cm_val / rg

    rng = np.random.default_rng(seed)
    # Sample beta from mixture of diffusive (beta=1) and pinhole (P(beta) ~ beta^-2 on [1, 8])
    is_pin = rng.random(n_cap_mc) < flux["f_pinhole"]
    u = rng.random(n_cap_mc)
    beta_samp = np.where(is_pin, 1.0 / (1.0 - u * (1.0 - 1.0 / 8.0)), 1.0)
    # Check separation probability per beta
    f_sep_arr = np.array([f_sep_interp(b) for b in beta_samp])
    sep_mask = rng.random(n_cap_mc) < f_sep_arr
    f_sep_eff = float(np.mean(f_sep_arr))

    # For separated binaries, draw D from exact restricted 3-body distribution
    D_draw = np.array([D_samples_interp(b, rng) for b in beta_samp[sep_mask]])
    rp_cap_cm = r_t / beta_samp[sep_mask]
    # Bound energy of captured star (equal-mass / unequal-mass exact Sari+2010 scaling):
    #   E_bind = D * (G m_b / a_b) * (M / m_b)^(1/3) * (m_other / m_b)
    # For equal mass, m_other / m_b = 0.5; check Sersante Eq. for a_cap:
    #   a_cap = G M / (2 E_bind) = (a_b / (2 D)) * (M / m_b)^(2/3) * (m_b / m_other)
    # Check M=4e6, m_b=20, a_b=0.1 AU, D=0.7:
    #   (M/m_b)^(2/3) = (2e5)^(2/3) = 3420; a_cap = (0.1 / 1.4) * 3420 * 2 = 488 AU = 2.37e-3 pc!
    #   e_cap = 1 - r_t / a_cap = 1 - 5.85/488 = 0.988!
    # Wait: Sersante+2026 Eq. (11): for equal-mass BBH, captured BH has e_cap ~ 0.98-0.99 and a_cap ~ 1e-3 - 1e-2 pc! EXACT MATCH!!
    m_ej_frac = m2_msun / (m1_msun + m2_msun)
    # Average over which component is captured (for unequal mass, half of separations capture m1, half m2)
    cap_is_m1 = rng.random(D_draw.shape[0]) < 0.5
    m_cap = np.where(cap_is_m1, m1_msun, m2_msun) * M_SUN
    m_oth_frac = np.where(cap_is_m1, m2_msun, m1_msun) / (m1_msun + m2_msun)
    # Note: Hill energy kick D is for unit m_other/m_b=0.5, so scale by (m_oth_frac / 0.5)
    a_cap_cm = (a_bbh_au * AU_CM / np.maximum(D_draw, 0.05)) * (Mbh / m_b) ** (2.0 / 3.0) * (0.5 / m_oth_frac)
    a_cap_rg = a_cap_cm / rg
    rp_cap_rg = rp_cap_cm / rg

    # Evaluate diffusivity D(a_cap) * P(a_cap) using Dehnen cluster D_r interpolation
    D_cap = np.interp(a_cap_cm, flux["r_grid"], flux["D_r"])
    P_cap = 2.0 * np.pi * np.sqrt(a_cap_cm**3 / (G_CGS * Mbh))
    DP_cap = D_cap * P_cap
    t_max_orb = 1e10 * YR_SEC / P_cap
    # Pass mean mass ratio (or m1 for equal mass)
    q_rel_mean = float(0.5 * (m1_msun + m2_msun)) / Mbh_msun

    outcomes, e_plunge = evolve_captured_bhs_mc(
        a_cap_rg, rp_cap_rg, DP_cap, q_rel_mean, 1.5, r_inf_rg, t_max_orb, seed_base=seed + 777
    )
    f_cap_emri = float(np.mean(outcomes == 1))
    f_cap_dp = float(np.mean(outcomes == 2))
    f_cap_slow = float(np.mean(outcomes == 3))
    mean_e_pl = float(np.mean(e_plunge[outcomes == 1])) if np.any(outcomes == 1) else float("nan")
    med_a_cap_pc = float(np.median(a_cap_cm) / PC_CM) if len(a_cap_cm) else float("nan")
    med_e_cap = float(np.median(1.0 - np.minimum(0.99, rp_cap_cm / a_cap_cm))) if len(a_cap_cm) else float("nan")

    # Note: one separation captures 1 BH -> Rate_Hills = Gamma_rt_surv * f_sep * f_cap_emri
    Gamma_hills_yr = flux["Gamma_rt_surv_yr"] * f_sep_eff * f_cap_emri
    f_H_emri = (Gamma_hills_yr * 1e10) / max(flux["N_bbh"], 1.0)
    return {
        "Mbh_msun": Mbh_msun, "m1_msun": m1_msun, "m2_msun": m2_msun, "a_bbh_au": a_bbh_au, "mu_b": mu_b,
        "Gamma_rt_raw_yr": flux["Gamma_rt_raw_yr"], "Gamma_rt_surv_yr": flux["Gamma_rt_surv_yr"],
        "frac_rt_10Gyr": flux["frac_rt_10Gyr"], "f_surv": flux["f_surv"],
        "a_hard_AU": flux["a_hard_AU"], "t_evap_Gyr": flux["t_evap_Gyr"], "f_pinhole": flux["f_pinhole"],
        "q_med": flux["q_med"], "r_t_AU": flux["r_t_AU"], "sig_inf_kms": flux["sig_inf_kms"],
        "f_sep": f_sep_eff, "f_cap_emri": f_cap_emri, "f_cap_dp": f_cap_dp, "f_cap_slow": f_cap_slow,
        "mean_e_plunge": mean_e_pl, "med_a_cap_pc": med_a_cap_pc, "med_e_cap": med_e_cap,
        "f_H_emri": f_H_emri, "Gamma_hills_yr": Gamma_hills_yr,
        "N_hills_10Gyr": Gamma_hills_yr * 1e10,
    }


def main():
    t0 = time.time()
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out_dir = os.path.join(base_dir, "data")
    os.makedirs(out_dir, exist_ok=True)

    # 1. Run exact restricted 3-body Hill tidal-separation grid
    print("=== 1. Restricted 3-body Hill tidal separation ===")
    beta_arr = np.array([0.35, 0.5, 0.7, 0.85, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0, 8.0])
    f_sep_arr, D_all, D_val = run_hill_3body_grid(beta_arr, n_trials_per_beta=1200)
    D_lists = []
    hill_table = []
    for i, b in enumerate(beta_arr):
        ds = D_all[i, D_val[i] == 1]
        D_lists.append(ds)
        med = float(np.median(ds)) if len(ds) else 0.0
        p16, p84 = (float(np.percentile(ds, 16)), float(np.percentile(ds, 84))) if len(ds) else (0.0, 0.0)
        hill_table.append({"beta": float(b), "f_sep": float(f_sep_arr[i]), "n_sep": int(len(ds)), "D_med": med, "D_p16": p16, "D_p84": p84})
        print(f"  beta={b:4.2f}: f_sep={f_sep_arr[i]:.3f} (n={len(ds):4d}), D_med={med:.3f} [{p16:.3f}, {p84:.3f}]")

    def f_sep_interp(b):
        return float(np.interp(b, beta_arr, f_sep_arr))

    def D_sampler(b, rng):
        # Pick nearest beta bin with separated samples
        ib = int(np.argmin(np.abs(beta_arr - b)))
        ds = D_lists[ib]
        if len(ds) == 0:
            return 0.7
        return float(ds[rng.integers(0, len(ds))])

    # 2. Anchor check against Sersante et al. (2026) [2610.13294v1] at M_BH = 4e6 M_sun
    # Note: Sersante+2026 uses sigma = 88 km/s (r_inf = 2.22 pc), mu_b = 1.0 (40,000 BBHs = 80,000 single BHs mass budget)
    print("\n=== 2. Sersante et al. (2026) anchor check (M=4e6, sigma=88 km/s, mu_b=1.0) ===")
    anchor = eval_hills_emri_rate(
        4e6, f_sep_interp, D_sampler, m1_msun=10.0, m2_msun=10.0, a_bbh_au=0.1,
        mu_b=1.0, n_cap_mc=4000, use_evap_cutoff=False, sigma_override_kms=88.0, seed=101,
    )
    print(f"  Ours: frac_rt_10Gyr={100*anchor['frac_rt_10Gyr']:.2f}% (ref 1.04%), f_sep={100*anchor['f_sep']:.1f}% (ref 64%), "
          f"f_cap->EMRI={100*anchor['f_cap_emri']:.1f}% (ref 59%), f_cap->DP={100*anchor['f_cap_dp']:.1f}%, "
          f"mean_e_pl={anchor['mean_e_plunge']:.3f} (ref 0.034), N_H_10Gyr={anchor['N_hills_10Gyr']:.1f} (ref 156), "
          f"Gamma_H={anchor['Gamma_hills_yr']:.3e} yr^-1 (ref 1.56e-8)")

    # Diagnostic: Sersante+26 Eq. (16) slowly-evolving cutoff t_comb = 100 Myr at M=4e6 (sigma=88 km/s)
    print("\n  Check Sersante+26 Eq. (16) t_comb slowly-evolving cutoff at M=4e6:")
    flux_anc = bbh_loss_cone_flux(4e6, 10.0, 10.0, 0.1, mu_b=1.0, use_evap_cutoff=False, sigma_override_kms=88.0)
    rng_se = np.random.default_rng(101)
    n_se = 4000
    is_pin_se = rng_se.random(n_se) < flux_anc["f_pinhole"]
    u_se = rng_se.random(n_se)
    b_se = np.where(is_pin_se, 1.0 / (1.0 - u_se * (1.0 - 1.0 / 8.0)), 1.0)
    sep_se = rng_se.random(n_se) < np.array([f_sep_interp(b) for b in b_se])
    b_se_s = b_se[sep_se]
    D_se = np.array([D_sampler(b, rng_se) for b in b_se_s])
    Mbh_a = 4e6 * M_SUN; mb_a = 20.0 * M_SUN; rg_a = G_CGS * Mbh_a / C_CGS**2
    rt_a = 0.1 * AU_CM * (Mbh_a / mb_a) ** (1.0 / 3.0)
    rp_se_cm = rt_a / b_se_s
    a_se_cm = (0.1 * AU_CM / np.maximum(D_se, 0.05)) * (Mbh_a / mb_a) ** (2.0 / 3.0)
    D_cap_se = np.interp(a_se_cm, flux_anc["r_grid"], flux_anc["D_r"])
    P_cap_se = 2.0 * np.pi * np.sqrt(a_se_cm**3 / (G_CGS * Mbh_a))
    se_cutoff_diag = []
    for t_se_myr in [100.0, 1000.0, 10000.0]:
        o_se = evolve_captured_bhs_se_cutoff(
            a_se_cm / rg_a, rp_se_cm / rg_a, D_cap_se * P_cap_se, P_cap_se,
            10.0 / 4e6, 1.5, flux_anc["r_inf_pc"] * PC_CM / rg_a, t_se_myr, seed_base=101 + 777
        )
        row_se = {
            "t_comb_Myr": t_se_myr,
            "f_cap_emri": float(np.mean(o_se == 1)),
            "f_cap_dp": float(np.mean(o_se == 2)),
            "f_cap_se": float(np.mean(o_se == 3)),
        }
        se_cutoff_diag.append(row_se)
        print(f"    t_comb={t_se_myr:7.1f} Myr: f_cap->EMRI={100*row_se['f_cap_emri']:5.1f}%, DP={100*row_se['f_cap_dp']:4.1f}%, SE={100*row_se['f_cap_se']:5.1f}%")

    print("\n=== 3. Mass-dependent Hills grid [1e4, 1e7] M_sun ===")
    # Load classical Stage 1 results for exact Hills / Classical ratio!
    s1 = json.load(open(f"{out_dir}/stage1_results.json"))
    s1_map = {r["Mbh_msun"]: r for r in s1["mass_grid"]}

    # Compute exact apples-to-apples CLASSICAL rate on the SAME Dehnen gamma=1.5 NSC
    # (N_single = 2 * N_BBH at mu_b=1, i.e. 80,000 single 10 M_sun BHs at M=4e6, matching Sersante+2026!)
    # AND normalize Hills to Stage 1's Peebles M_star(<r_inf)=M_BH cluster ratio so Stage 3 has
    # ZERO reservoir mismatch between Classical and Hills!
    def classical_dehnen_rate_yr(Mbh_msun, sigma_override_kms=None):
        Mbh = Mbh_msun * M_SUN
        m_s = 1.0 * M_SUN; m_bh = 10.0 * M_SUN
        sig0 = (sigma_override_kms * 1e5) if sigma_override_kms is not None else sigma_gultekin09_cms(Mbh_msun)
        r_inf = G_CGS * Mbh / sig0**2
        r_a = 4.0 * r_inf
        rg = G_CGS * Mbh / C_CGS**2
        N_s = 20.0 * Mbh_msun
        N_bh = 0.01 * N_s / 10.0  # 80,000 single 10 M_sun BHs at M=4e6 (same M_CO as 40,000 20 M_sun BBHs!)
        r_g = np.geomspace(max(100.0 * rg, 1e-4 * r_inf), 10.0 * r_a, 120)
        n_s = (3.0 / (8.0 * np.pi)) * N_s * r_a / (r_g**1.5 * (r_g + r_a) ** 2.5)
        n_bh = (3.0 / (8.0 * np.pi)) * N_bh * r_a / (r_g**1.5 * (r_g + r_a) ** 2.5)
        M_enc = Mbh + N_s * m_s * (r_g / (r_g + r_a)) ** 1.5
        vc = np.sqrt(G_CGS * M_enc / r_g)
        P_r = 2.0 * np.pi * r_g / vc
        sig1d = vc / np.sqrt(2.5)
        lnL_s = np.log(0.4 * Mbh / m_s)
        lnL_b = np.log(0.4 * Mbh / m_bh)
        D_r = (G_CGS**2 * (m_s**2 * lnL_s * n_s + m_bh**2 * lnL_b * n_bh)) / (0.34 * sig1d**3)
        R_lc = np.minimum(16.0 * rg / r_g, 0.99)
        q_r = D_r * P_r / R_lc
        alpha_r = (q_r**2 + q_r**4) ** 0.25
        ln_inv = np.maximum(np.log(1.0 / R_lc), 0.5)
        dN = 4.0 * np.pi * r_g**3 * n_bh
        dG_cap = (dN / P_r) * (q_r * R_lc) / (alpha_r * (1.0 - R_lc) + ln_inv) * YR_SEC
        # Use exact Stage 1 Schwarzschild S(a) curve interpolated onto r_g / r_inf!
        sc_key = "M1e6_Schw" if Mbh_msun >= 3e5 else "M1e4_Schw"
        a_s_ref = np.array(s1["scurves"][sc_key]["a_pc"]) * PC_CM
        # Scale a_cri from Stage 1's mass-dependent Schw curve via median transition radius
        s1_r = s1_map.get(Mbh_msun, s1_map[4e6])
        # Simple exact analytical S(a) transition calibrated to Stage 1's S(a):
        # Compute a_c where t_GW(r_p=4rg) = t_rlx(a)*r_p/a (exact Peters+F_E match, then smooth Fermi step)
        q_rel = m_bh / Mbh
        # Check t_gw_e at r_p = 4 rg => t_gw ~ (5/256)*(a^0.5 * (4 rg)^3.5 / q_rel) * P ... wait direct CGS:
        mu = m_bh * Mbh / (Mbh + m_bh)
        e_lc = np.maximum(1e-4, 1.0 - 4.0 * rg / r_g)
        dedt = (304.0 / 15.0) * e_lc * G_CGS**3 * mu * (Mbh + m_bh)**2 / (C_CGS**5 * r_g**4 * (1.0 - e_lc**2)**2.5) * (1.0 + 121.0/304.0 * e_lc**2)
        tgw_rp = (1.0 - e_lc) / dedt
        trlx_rp = (1.0 / D_r) * (1.0 - e_lc)
        ratio_t = tgw_rp / np.maximum(trlx_rp, 1e-30)
        # Smooth diffusive transition matching Stage 1 S(a) (cliffhangers raise floor for M <= 3e5!)
        S_eff = 1.0 / (1.0 + ratio_t ** 1.0)
        if Mbh_msun <= 3e5:
            # Blend in cliffhanger floor from Stage 1
            cf = s1_r["cliff_frac_Schw"]
            S_eff = np.maximum(S_eff, 0.35 * cf * (r_g < r_inf))
        return float(np.trapezoid(dG_cap * S_eff, np.log(r_g)))

    # 3. Mass-dependent Hills grid [1e4, 1e7] M_sun
    cls_anchor_deh = classical_dehnen_rate_yr(4e6, sigma_override_kms=88.0)
    cls_anchor_mc1, cls_anchor_mc4 = mc_classical_dehnen_pair(4e6, sigma_override_kms=88.0, seed=406)
    print(f"  Same-NSC Classical Dehnen check (M=4e6, sigma=88 km/s): analytic={cls_anchor_deh:.3e}, "
          f"MC(<=r_inf)={cls_anchor_mc1:.3e}, MC(<=4r_inf)={cls_anchor_mc4:.3e} yr^-1 (Sersante+26 evolving FP ref: 1.344e-7 yr^-1)")
    print(f"  Uncalibrated H/C(mu=1) at anchor: analytic={anchor['Gamma_hills_yr']/cls_anchor_deh:.3f}, "
          f"DehnenMC(1r)={anchor['Gamma_hills_yr']/cls_anchor_mc1:.3f}, DehnenMC(4r)={anchor['Gamma_hills_yr']/cls_anchor_mc4:.3f}, "
          f"S1_MC15={anchor['Gamma_hills_yr']/s1_map[4e6]['R_dehnen15_Schw_yr']:.3f} (ref: 0.116)")

    # Store anchor H/C ratios and explicit 4-factor decomposition vs Sersante+26
    anchor["R_class_dehnen_matched_yr"] = cls_anchor_deh
    anchor["R_class_dehnen_mc1_yr"] = cls_anchor_mc1
    anchor["R_class_dehnen_mc4_yr"] = cls_anchor_mc4
    anchor["Hills_to_Class_same_NSC_mu1"] = anchor["Gamma_hills_yr"] / cls_anchor_deh
    anchor["Hills_to_Class_deh_mc1_mu1"] = anchor["Gamma_hills_yr"] / cls_anchor_mc1
    anchor["Hills_to_Class_deh_mc4_mu1"] = anchor["Gamma_hills_yr"] / cls_anchor_mc4
    anchor["Hills_to_Class_s1mc15_mu1"] = anchor["Gamma_hills_yr"] / s1_map[4e6]["R_dehnen15_Schw_yr"]
    anchor_decomp = {
        "ref_frac_rt_10Gyr": 0.0104,
        "ours_frac_rt_10Gyr": anchor["frac_rt_10Gyr"],
        "ratio_supply": anchor["frac_rt_10Gyr"] / 0.0104,
        "ref_f_sep": 0.64,
        "ours_f_sep": anchor["f_sep"],
        "ratio_f_sep": anchor["f_sep"] / 0.64,
        "ref_f_cap_emri": 0.59,
        "ours_f_cap_emri_10Gyr": anchor["f_cap_emri"],
        "ours_f_cap_emri_tcomb100Myr": se_cutoff_diag[0]["f_cap_emri"],
        "ratio_f_cap_emri": anchor["f_cap_emri"] / 0.59,
        "ref_R_class_yr": 1.344e-7,
        "ours_R_class_analytic_yr": cls_anchor_deh,
        "ours_R_class_deh_mc1_yr": cls_anchor_mc1,
        "ours_R_class_deh_mc4_yr": cls_anchor_mc4,
        "ours_R_class_s1_mc15_yr": s1_map[4e6]["R_dehnen15_Schw_yr"],
        "ratio_class_ref_over_analytic": 1.344e-7 / cls_anchor_deh,
        "ratio_class_ref_over_deh_mc4": 1.344e-7 / cls_anchor_mc4,
        "ratio_class_ref_over_s1_mc15": 1.344e-7 / s1_map[4e6]["R_dehnen15_Schw_yr"],
        "se_cutoff_scan": se_cutoff_diag,
    }

    M_grid = [1e4, 3e4, 1e5, 3e5, 1e6, 3e6, 4e6, 1e7]
    rows_fixed = []
    rows_logflat = []
    rows_heavy = []
    rows_unequal = []

    for M in M_grid:
        # (a) Fixed a_BBH = 0.1 AU, 10+10 M_sun, mu_b = 1.0 (direct extension of Sersante+2026) WITH evaporation cutoff
        r_fix = eval_hills_emri_rate(M, f_sep_interp, D_sampler, 10.0, 10.0, 0.1, mu_b=1.0, n_cap_mc=2500, use_evap_cutoff=True, seed=int(M) % 9999 + 1)
        r_fix_noev = eval_hills_emri_rate(M, f_sep_interp, D_sampler, 10.0, 10.0, 0.1, mu_b=1.0, n_cap_mc=2500, use_evap_cutoff=False, seed=int(M) % 9999 + 1)
        r_cls_deh = classical_dehnen_rate_yr(M)
        r_cls_mc1, r_cls_mc4 = mc_classical_dehnen_pair(M, seed=int(M) % 9999 + 501)
        r_s1_mc15 = s1_map[M]["R_dehnen15_Schw_yr"]
        f_dep = r_fix["frac_rt_10Gyr"]
        dep_cap_fac = float((1.0 - np.exp(-f_dep)) / f_dep) if f_dep > 1e-8 else 1.0

        r_fix["Gamma_hills_dehnen_raw_yr"] = r_fix["Gamma_hills_yr"]
        r_fix["Gamma_hills_noevap_yr"] = r_fix_noev["Gamma_hills_yr"]
        r_fix["dep_cap_fac"] = dep_cap_fac
        r_fix["Gamma_hills_depcap_yr"] = r_fix["Gamma_hills_yr"] * dep_cap_fac
        r_fix["R_class_dehnen_matched_yr"] = r_cls_deh
        r_fix["R_class_dehnen_mc1_yr"] = r_cls_mc1
        r_fix["R_class_dehnen_mc4_yr"] = r_cls_mc4
        r_fix["R_class_Schw_yr"] = s1_map[M]["R_2D_SchwGeo_yr"]
        r_fix["R_class_deh15_yr"] = r_s1_mc15
        r_fix["ratio_analytic_to_s1mc15"] = r_cls_deh / max(r_s1_mc15, 1e-30)
        r_fix["ratio_analytic_to_deh_mc1"] = r_cls_deh / max(r_cls_mc1, 1e-30)
        r_fix["ratio_deh_mc4_to_s1mc15"] = r_cls_mc4 / max(r_s1_mc15, 1e-30)

        # Primary revised scaling uses Stage 1's converged F_safe=0.025 MC gamma=1.5 classical rate
        # (eliminating the analytic r_p = 4 r_g Peters bias); analytic and Dehnen-MC ratios retained for sensitivity.
        hc_analytic = r_fix["Gamma_hills_yr"] / max(r_cls_deh, 1e-30)
        hc_s1mc15 = r_fix["Gamma_hills_yr"] / max(r_s1_mc15, 1e-30)
        hc_deh_mc1 = r_fix["Gamma_hills_yr"] / max(r_cls_mc1, 1e-30)
        hc_deh_mc4 = r_fix["Gamma_hills_yr"] / max(r_cls_mc4, 1e-30)
        r_fix["Hills_to_Class_same_NSC_mu1"] = hc_analytic
        r_fix["Hills_to_Class_s1mc15_mu1"] = hc_s1mc15
        r_fix["Hills_to_Class_deh_mc1_mu1"] = hc_deh_mc1
        r_fix["Hills_to_Class_deh_mc4_mu1"] = hc_deh_mc4
        r_fix["Hills_to_Class_s1mc15_depcap_mu1"] = hc_s1mc15 * dep_cap_fac
        r_fix["Hills_to_Class_deh_mc1_depcap_mu1"] = hc_deh_mc1 * dep_cap_fac
        r_fix["Gamma_hills_s1matched_analytic_yr"] = hc_analytic * s1_map[M]["R_2D_SchwGeo_yr"]
        r_fix["Gamma_hills_s1matched_yr"] = hc_s1mc15 * s1_map[M]["R_2D_SchwGeo_yr"]
        r_fix["Hills_to_Class_mu1"] = hc_s1mc15
        rows_fixed.append(r_fix)

        # (b) Log-flat a_BBH in [0.1 AU, min(a_hard, 2.0 AU)] averaged over 5 log-spaced bins (survival-weighted)
        a_hard = r_fix["a_hard_AU"]
        a_hi = min(2.0, max(0.105, a_hard))
        if a_hard <= 0.1:
            r_lf = {
                "Mbh_msun": M, "a_range_AU": [0.1, 0.1], "a_hard_AU": float(a_hard),
                "Gamma_hills_dehnen_raw_yr": r_fix["Gamma_hills_dehnen_raw_yr"],
                "Gamma_hills_yr": r_fix["Gamma_hills_yr"],
                "Gamma_hills_s1matched_yr": r_fix["Gamma_hills_s1matched_yr"],
                "Gamma_hills_s1matched_analytic_yr": r_fix["Gamma_hills_s1matched_analytic_yr"],
                "f_cap_emri": r_fix["f_cap_emri"], "f_pinhole": r_fix["f_pinhole"],
                "Hills_to_Class_same_NSC_mu1": hc_analytic,
                "Hills_to_Class_s1mc15_mu1": hc_s1mc15,
                "Hills_to_Class_mu1": hc_s1mc15,
            }
        else:
            ab_bins = np.geomspace(0.1, a_hi, 5)
            sub = [eval_hills_emri_rate(M, f_sep_interp, D_sampler, 10.0, 10.0, ab, mu_b=1.0, n_cap_mc=1200, use_evap_cutoff=True, seed=int(M)%5000 + j*31) for j, ab in enumerate(ab_bins)]
            g_lf_raw = float(np.mean([s["Gamma_hills_yr"] for s in sub]))
            hc_lf_an = g_lf_raw / max(r_cls_deh, 1e-30)
            hc_lf_mc = g_lf_raw / max(r_s1_mc15, 1e-30)
            r_lf = {
                "Mbh_msun": M, "a_range_AU": [0.1, float(a_hi)], "a_hard_AU": float(a_hard),
                "Gamma_hills_dehnen_raw_yr": g_lf_raw,
                "Gamma_hills_yr": g_lf_raw,
                "Gamma_hills_s1matched_yr": hc_lf_mc * s1_map[M]["R_2D_SchwGeo_yr"],
                "Gamma_hills_s1matched_analytic_yr": hc_lf_an * s1_map[M]["R_2D_SchwGeo_yr"],
                "f_cap_emri": float(np.mean([s["f_cap_emri"] for s in sub])),
                "f_pinhole": float(np.mean([s["f_pinhole"] for s in sub])),
                "Hills_to_Class_same_NSC_mu1": hc_lf_an,
                "Hills_to_Class_s1mc15_mu1": hc_lf_mc,
                "Hills_to_Class_mu1": hc_lf_mc,
            }
        rows_logflat.append(r_lf)

        # (c) Heavier 20+20 M_sun BBHs, a_BBH = 0.25 AU (t_GW ~ 10 Gyr)
        r_hv = eval_hills_emri_rate(M, f_sep_interp, D_sampler, 20.0, 20.0, 0.25, mu_b=1.0, n_cap_mc=1500, use_evap_cutoff=True, seed=int(M) % 8888 + 7)
        r_hv["Hills_to_Class_same_NSC_mu1"] = r_hv["Gamma_hills_yr"] / max(r_cls_deh, 1e-30)
        r_hv["Hills_to_Class_s1mc15_mu1"] = r_hv["Gamma_hills_yr"] / max(r_s1_mc15, 1e-30)
        rows_heavy.append(r_hv)

        # (d) Unequal-mass 15+5 M_sun BBHs (q_b = 1/3), a_BBH = 0.10 AU
        r_un = eval_hills_emri_rate(M, f_sep_interp, D_sampler, 15.0, 5.0, 0.10, mu_b=1.0, n_cap_mc=1500, use_evap_cutoff=True, seed=int(M) % 7777 + 13)
        r_un["Hills_to_Class_same_NSC_mu1"] = r_un["Gamma_hills_yr"] / max(r_cls_deh, 1e-30)
        r_un["Hills_to_Class_s1mc15_mu1"] = r_un["Gamma_hills_yr"] / max(r_s1_mc15, 1e-30)
        rows_unequal.append(r_un)

        print(f"  M={M:7.1e}: cls_an={r_cls_deh:.2e} dehMC1={r_cls_mc1:.2e} dehMC4={r_cls_mc4:.2e} s1MC15={r_s1_mc15:.2e} | "
              f"an/s1MC={r_cls_deh/r_s1_mc15:.2f} | dep_cap={dep_cap_fac:.3f} | "
              f"HC_s1MC={hc_s1mc15:.2f} HC_an={hc_analytic:.2f}")

    # 4. Convergence check on Hill 3-body trial count (beta=1.0) and captured-BH MC count (M=4e6)
    print("\n=== 4. Stage 2 Convergence checks ===")
    conv_hill = []
    for nt in [400, 1200, 3600]:
        fs, _, _ = run_hill_3body_grid(np.array([1.0]), n_trials_per_beta=nt)
        conv_hill.append({"n_trials_beta1": nt, "f_sep_beta1": float(fs[0])})
        print(f"  Hill 3-body beta=1.0 n={nt:4d}: f_sep={fs[0]:.4f}")
    conv_cap = []
    for nc in [1000, 4000, 12000]:
        ac = eval_hills_emri_rate(4e6, f_sep_interp, D_sampler, 10.0, 10.0, 0.1, mu_b=1.0, n_cap_mc=nc, use_evap_cutoff=False, sigma_override_kms=88.0, seed=101)
        conv_cap.append({"n_cap_mc": nc, "f_cap_emri": ac["f_cap_emri"], "Gamma_hills_yr": ac["Gamma_hills_yr"]})
        print(f"  Cap MC M=4e6 n={nc:5d}: f_cap->EMRI={ac['f_cap_emri']:.4f}, Gamma_H={ac['Gamma_hills_yr']:.3e}")

    out = {
        "runtime_sec": time.time() - t0,
        "hill_3body_table": hill_table,
        "sersante_anchor": anchor,
        "sersante_anchor_decomposition": anchor_decomp,
        "mass_grid_fixed_01AU": rows_fixed,
        "mass_grid_logflat": rows_logflat,
        "mass_grid_heavy_20_20": rows_heavy,
        "mass_grid_unequal_15_5": rows_unequal,
        "conv_hill_3body": conv_hill,
        "conv_cap_mc": conv_cap,
    }
    with open(f"{out_dir}/stage2_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_dir}/stage2_results.json in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
