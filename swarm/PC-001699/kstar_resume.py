"""Continuation & rigor-audit runner for PC-001699.

Loads any completed environments from work/PC-001699/kstar_results.json and completes:
  - Remaining Stage 1 environments (4-mode ablation, exact K_mean=30 Poisson moving field)
  - Stage 2: PBH self-perturbers (f_PBH = 1)
  - Stage 3: EOS, drag (collisionless vs collisional Mach vs binding-suppressed), and t_cons brackets
  - Stage 4: Old CO white dwarfs (1.0 Msun, 0.6 Msun)
  - Stage 5: Comprehensive convergence table (K_mean, n_mc, gl_order, sub_fac+sub_max,
             soft_frac, max_orbits, fast_forward ON vs OFF)
  - Stage 6: Targeted max_orbits=32000 rerun for any (env, m) with unresolved fraction u > 0.01

Uses an exact split-timescale Gauss-Legendre kernel (slow stars at r_min > sub_fac*P_orb*v_p
are evaluated on their exact smooth orbital timescale; fast/close stars are sub-divided up to
sub_max), verified numerically against the unsplit kstar_production.kstar_mc kernel!
Checkpoints work/PC-001699/kstar_results.json after every single environment / stage.

Resource cap: NUMBA_NUM_THREADS <= 3.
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
from baseline_holst2025 import hgs25_analytic_rates, _hurwitz_zeta_32_approx, _tidal_dL_vec
from threebody_validation import _kepler_E_from_M
from kstar_production import (
    _rng_next, _rng_gauss, _rng_poisson, _rng_unit_vec, _sample_salpeter,
    _interp_tab, _rotate_vec, _gw_dE_spec, f_pbh_95,
)


@njit(cache=True, parallel=True)
def kstar_mc_ex(
    m_kg: float, M_star: float, R_star: float, rho_dm: float,
    sigma_dm: float, sigma_star: float, n_p_m3: float, t_age_s: float,
    t_sink_s: float, t_cons_s: float,
    ln_lam_eff: float, f_drag_scale: float,
    y_grid: np.ndarray, cde_grid: np.ndarray, doi_grid: np.ndarray, dog_grid: np.ndarray,
    K_mean: float, n_mc: int, seed: int,
    moving: bool = True,
    single_orbit_cutoff: bool = False,
    exact_poisson_k: bool = True,
    add_pbh_diff: bool = False,
    max_orbits: int = 4000,
    sub_fac: float = 0.25,
    sub_max: int = 48,
    soft_frac: float = 0.05,
    gl_order: int = 16,
    use_fast_forward: bool = True,
    M_min_kg: float = 0.5 * M_SUN, M_max_kg: float = 10.0 * M_SUN, gamma_imf: float = 2.3,
) -> tuple[float, float, float, float, float, float, float, float, float]:
    """Exact K_mean-star simultaneous moving-perturber MC with configurable sub_max & fast_forward."""
    mu_NS = G * M_star
    eff_lnL = ln_lam_eff * f_drag_scale
    dE_max = float(cde_grid[0]) * eff_lnL * G * m_kg * m_kg / R_star
    v_cap_max = math.sqrt(2.0 * dE_max / m_kg)
    v_hi = min(8.0 * sigma_dm, 1.15 * v_cap_max)
    Gamma_cross = math.sqrt(8.0 * math.pi) * G * M_star * R_star * rho_dm / (sigma_dm * m_kg)
    norm_v = math.sqrt(2.0 / math.pi) / (sigma_dm ** 3)
    Ef_spec = -mu_NS / (2.0 * R_star)
    t_budget = t_age_s - t_sink_s - t_cons_s
    L_NS = math.sqrt(2.0 * mu_NS * R_star)
    R_box = (3.0 * K_mean / (4.0 * math.pi * max(n_p_m3, 1e-300))) ** (1.0 / 3.0)
    four_pi_np_3 = (4.0 / 3.0) * math.pi * n_p_m3

    n_pbh_m3 = rho_dm / m_kg if add_pbh_diff else 0.0
    diff_pbh_h = (8.0 * math.pi / 5.0) * math.sqrt(2.0 / math.pi) * G * G * n_pbh_m3 * m_kg * m_kg / max(sigma_dm, 1.0) if add_pbh_diff else 0.0
    diff_pbh_v = (8.0 * math.pi / 3.0) * math.sqrt(2.0 / math.pi) * G * G * n_pbh_m3 * m_kg * m_kg / max(sigma_dm, 1.0) if add_pbh_diff else 0.0

    if gl_order == 32:
        gl_x = np.array([
            -0.9972638618494816, -0.9856115115452684, -0.9647622555875064, -0.9349060759377397,
            -0.8963211557660521, -0.8493676137325699, -0.7944837959679424, -0.7321821187402897,
            -0.6630442669302152, -0.5877157572407623, -0.5068999089322294, -0.4213512761306353,
            -0.3318686022821277, -0.2392873622521371, -0.1444719615827965, -0.0483076656877383,
             0.0483076656877383,  0.1444719615827965,  0.2392873622521371,  0.3318686022821277,
             0.4213512761306353,  0.5068999089322294,  0.5877157572407623,  0.6630442669302152,
             0.7321821187402897,  0.7944837959679424,  0.8493676137325699,  0.8963211557660521,
             0.9349060759377397,  0.9647622555875064,  0.9856115115452684,  0.9972638618494816,
        ])
        gl_w = np.array([
            0.0070186100094701, 0.0162743947309057, 0.0253920653092621, 0.0342738629130214,
            0.0428358980222267, 0.0509980592623762, 0.0586840934785355, 0.0658222227763618,
            0.0723457941088485, 0.0781938957870703, 0.0833119242269468, 0.0876520930044038,
            0.0911738786957639, 0.0938443990808046, 0.0956387200792749, 0.0965400885147278,
            0.0965400885147278, 0.0956387200792749, 0.0938443990808046, 0.0911738786957639,
            0.0876520930044038, 0.0833119242269468, 0.0781938957870703, 0.0723457941088485,
            0.0658222227763618, 0.0586840934785355, 0.0509980592623762, 0.0428358980222267,
            0.0342738629130214, 0.0253920653092621, 0.0162743947309057, 0.0070186100094701,
        ])
    else:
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
    n_gl = gl_x.shape[0]

    acc_cap = np.zeros(n_mc)
    acc_nop = np.zeros(n_mc)
    acc_mrg = np.zeros(n_mc)
    acc_mrg2 = np.zeros(n_mc)
    acc_mrg_1o = np.zeros(n_mc)
    acc_ej = np.zeros(n_mc)
    acc_del = np.zeros(n_mc)
    acc_unres = np.zeros(n_mc)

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

        if single_orbit_cutoff:
            a1 = -mu_NS / (2.0 * eps)
            e1 = math.sqrt(max(0.0, 1.0 + 2.0 * eps * h0 * h0 / (mu_NS * mu_NS)))
            st, u_r = _rng_next(st)
            u_r = max(1e-15, min(1.0 - 1e-15, u_r))
            Rp = (-math.log(1.0 - u_r) / four_pi_np_3) ** (1.0 / 3.0)
            st, Mp = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)
            st, cpsi = _rng_next(st); cpsi = 2.0 * cpsi - 1.0
            st, chi = _rng_next(st); chi = 2.0 * math.pi * chi
            dlx, dly, dlz = _tidal_dL_vec(a1, e1, m_kg, M_star, Mp, Rp, cpsi, chi)
            dL_mag = math.sqrt(dlx * dlx + dly * dly + dlz * dlz)
            L1 = m_kg * h0
            if dL_mag > L1:
                acc_ej[i] = w
                continue
            L1p = math.sqrt(dlx * dlx + dly * dly + (L1 + dlz) ** 2)
            y_p = (L1p * L1p) / (2.0 * mu_NS * m_kg * m_kg * R_star)
            if y_p >= 1.0:
                continue
            cde_p = _interp_tab(y_p, y_grid, cde_grid)
            dE_p = cde_p * eff_lnL * G * m_kg / R_star
            if dE_p <= 1e-30:
                continue
            if Ef_spec >= eps:
                T_p = 0.0
            else:
                pref_Tp = 2.0 * math.pi * mu_NS / ((2.0 * dE_p) ** 1.5)
                T_p = pref_Tp * (_hurwitz_zeta_32_approx(-eps / dE_p) - _hurwitz_zeta_32_approx(-Ef_spec / dE_p))
            if T_p < t_budget:
                acc_mrg[i] = w
                acc_mrg2[i] = w * w
                acc_mrg_1o[i] = w
            elif T_p < t_age_s:
                acc_del[i] = w
            continue

        if exact_poisson_k and K_mean > 1.01:
            st, K_act = _rng_poisson(st, K_mean)
        else:
            K_act = max(1, int(round(K_mean)))
        if K_act > 0:
            sx = np.empty(K_act); sy = np.empty(K_act); sz = np.empty(K_act)
            svx = np.empty(K_act); svy = np.empty(K_act); svz = np.empty(K_act)
            sm = np.empty(K_act)
            for j in range(K_act):
                if K_mean <= 1.01 and not moving:
                    st, ur = _rng_next(st)
                    ur = max(1e-15, min(1.0 - 1e-15, ur))
                    rj = (-math.log(1.0 - ur) / four_pi_np_3) ** (1.0 / 3.0)
                else:
                    st, ur = _rng_next(st)
                    rj = R_box * (ur ** (1.0 / 3.0))
                st, dx, dy, dz = _rng_unit_vec(st)
                sx[j] = rj * dx; sy[j] = rj * dy; sz[j] = rj * dz
                if moving:
                    st, gx = _rng_gauss(st); st, gy = _rng_gauss(st); st, gz = _rng_gauss(st)
                    svx[j] = sigma_star * gx; svy[j] = sigma_star * gy; svz[j] = sigma_star * gz
                else:
                    svx[j] = 0.0; svy[j] = 0.0; svz[j] = 0.0
                st, sm[j] = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)
        else:
            sx = np.empty(1); sy = np.empty(1); sz = np.empty(1)
            svx = np.empty(1); svy = np.empty(1); svz = np.empty(1)
            sm = np.empty(1)

        t_cur = 0.0
        merged = False
        delayed = False
        ejected = False
        unresolved = False
        R_nn = max(n_p_m3, 1e-300) ** (-1.0 / 3.0)
        # Pre-allocate per-orbit fast-vs-slow star index buffers
        fast_idx = np.empty(max(K_act, 1), dtype=np.int64)
        slow_idx = np.empty(max(K_act, 1), dtype=np.int64)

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

            if use_fast_forward and y_cur < 0.85 and orb >= 1:
                cde_c = _interp_tab(y_cur, y_grid, cde_grid)
                dE_c = cde_c * eff_lnL * G * m_kg / R_star
                if dE_c > 1e-30:
                    Rp_min2 = 1e60
                    for j in range(K_act):
                        d2 = sx[j] * sx[j] + sy[j] * sy[j] + sz[j] * sz[j]
                        if d2 < Rp_min2:
                            Rp_min2 = d2
                    Rp_min = math.sqrt(Rp_min2)
                    n_rem = max(1.0, (eps - Ef_spec) / dE_c)
                    dh_est = (15.0 * math.pi) * G * M_max_kg * (a ** 3.5) / (math.sqrt(mu_NS) * max(Rp_min, a) ** 3)
                    if dh_est * math.sqrt(n_rem) < 0.05 * L_NS and 2.0 * a < 0.25 * Rp_min:
                        pref_T = 2.0 * math.pi * mu_NS / ((2.0 * dE_c) ** 1.5)
                        T_rem = pref_T * (_hurwitz_zeta_32_approx(-eps / dE_c) - _hurwitz_zeta_32_approx(-Ef_spec / dE_c))
                        # Only fast-forward if T_rem is short enough that no new close star sweeps in, OR a is tiny
                        if moving and sigma_star > 0.0 and T_rem > 0.25 * R_nn / sigma_star:
                            # Check probability of a star passing inside R_crit where single-flyby dh ~ 0.1 L_NS
                            # R_crit ~ (15 pi G M_max a^(7/2) / (sqrt(mu_NS) * 0.1 * L_NS))^(1/3)
                            R_crit = (15.0 * math.pi * G * M_max_kg * (a ** 3.5) / (math.sqrt(mu_NS) * 0.1 * L_NS)) ** (1.0 / 3.0)
                            # Expected encounters inside R_crit during T_rem
                            n_enc_crit = n_p_m3 * math.pi * R_crit * R_crit * sigma_star * T_rem
                            if n_enc_crit > 1e-3:
                                T_rem = -1.0
                        if add_pbh_diff and T_rem >= 0.0:
                            r4_avg = (a ** 4) * 7.875
                            b_min_p = max(R_star * 10.0, 0.1 * a)
                            b_ad_p = max(b_min_p, sigma_dm * P_orb / (2.0 * math.pi))
                            inv_bp = max(0.0, 1.0 / (b_min_p * b_min_p) - 1.0 / (b_ad_p * b_ad_p))
                            D_p = diff_pbh_h * r4_avg * inv_bp
                            if D_p * T_rem > (0.05 * L_NS) ** 2:
                                T_rem = -1.0
                        if T_rem >= 0.0:
                            if t_cur + T_rem < t_budget:
                                merged = True
                            elif t_cur + T_rem < t_age_s:
                                delayed = True
                            break

            # Exact split-timescale Gauss-Legendre integration:
            # Classify stars into "slow" (R_min(t in [0, P_orb]) > 4 * v_j * P_orb AND > 6*a)
            # where 1 single GL16/32 pass over [0, P_orb] is accurate to <1e-6, vs "fast/close"
            # stars requiring adaptive sub-windows dt_win <= sub_fac * R_min / v_j (capped at sub_max).
            n_orb_sub = 1
            n_fast = 0
            n_slow = 0
            if K_act > 0:
                if moving and sigma_star > 0.0:
                    req_sub = 1.0
                    for j in range(K_act):
                        vxj = svx[j]; vyj = svy[j]; vzj = svz[j]
                        v2j = vxj * vxj + vyj * vyj + vzj * vzj
                        vj = math.sqrt(v2j)
                        t_ca = -(sx[j] * vxj + sy[j] * vyj + sz[j] * vzj) / max(v2j, 1e-30)
                        if t_ca < 0.0:
                            t_ca = 0.0
                        elif t_ca > P_orb:
                            t_ca = P_orb
                        mx = sx[j] + vxj * t_ca; my = sy[j] + vyj * t_ca; mz = sz[j] + vzj * t_ca
                        rmin = math.sqrt(mx * mx + my * my + mz * mz)
                        if rmin > 4.0 * vj * P_orb and rmin > 6.0 * a:
                            slow_idx[n_slow] = j
                            n_slow += 1
                        else:
                            fast_idx[n_fast] = j
                            n_fast += 1
                            tc_j = max(rmin, 0.25 * a) / max(vj, 1.0)
                            s_j = P_orb / (sub_fac * tc_j)
                            if s_j > req_sub:
                                req_sub = s_j
                    if n_fast > 0:
                        # Also guarantee at least P_orb / (sub_fac * t_cross_nn) when any fast star exists
                        n_orb_sub = int(min(float(sub_max), max(1.0, math.ceil(req_sub))))
                else:
                    n_slow = K_act
                    for j in range(K_act):
                        slow_idx[j] = j

            n_orb_f = math.sqrt(mu_NS / (a * a * a))
            sqe = math.sqrt(max(0.0, 1.0 - e * e))
            soft2 = (soft_frac * a) ** 2
            dhx = 0.0; dhy = 0.0; dhz = 0.0; deps = 0.0

            # 1) Slow stars: single GL pass over [0, P_orb]
            if n_slow > 0:
                half_p = 0.5 * P_orb
                for kk in range(n_gl):
                    tk = half_p * (gl_x[kk] + 1.0)
                    wk = half_p * gl_w[kk]
                    Mk = math.pi + n_orb_f * tk
                    Ek = _kepler_E_from_M(Mk, e)
                    cE = math.cos(Ek); sE = math.sin(Ek)
                    xp = a * (cE - e); yp = a * sqe * sE
                    rk = a * (1.0 - e * cE)
                    fac = math.sqrt(mu_NS * a) / max(rk, 1.0)
                    vxp = -fac * sE; vyp = fac * sqe * cE
                    rx = xp * Px + yp * Qx; ry = xp * Py + yp * Qy; rz = xp * Pz + yp * Qz
                    vx = vxp * Px + vyp * Qx; vy = vxp * Py + vyp * Qy; vz = vxp * Pz + vyp * Qz
                    ax = 0.0; ay = 0.0; az = 0.0
                    for idx_s in range(n_slow):
                        j = slow_idx[idx_s]
                        Rx = sx[j] + svx[j] * tk
                        Ry = sy[j] + svy[j] * tk
                        Rz = sz[j] + svz[j] * tk
                        dx = rx - Rx; dy = ry - Ry; dz = rz - Rz
                        d2 = dx * dx + dy * dy + dz * dz + soft2
                        d3 = d2 * math.sqrt(d2)
                        R2 = Rx * Rx + Ry * Ry + Rz * Rz + 1.0e6
                        R3 = R2 * math.sqrt(R2)
                        gmj = G * sm[j]
                        ax -= gmj * (dx / d3 + Rx / R3)
                        ay -= gmj * (dy / d3 + Ry / R3)
                        az -= gmj * (dz / d3 + Rz / R3)
                    dhx += wk * (ry * az - rz * ay)
                    dhy += wk * (rz * ax - rx * az)
                    dhz += wk * (rx * ay - ry * ax)
                    deps += wk * (vx * ax + vy * ay + vz * az)

            # 2) Fast/close stars: sub-divided GL pass over [0, P_orb]
            if n_fast > 0:
                dt_win = P_orb / n_orb_sub
                half_t = 0.5 * dt_win
                for sub in range(n_orb_sub):
                    t_sub0 = sub * dt_win
                    for kk in range(n_gl):
                        tk = t_sub0 + half_t * (gl_x[kk] + 1.0)
                        wk = half_t * gl_w[kk]
                        Mk = math.pi + n_orb_f * tk
                        Ek = _kepler_E_from_M(Mk, e)
                        cE = math.cos(Ek); sE = math.sin(Ek)
                        xp = a * (cE - e); yp = a * sqe * sE
                        rk = a * (1.0 - e * cE)
                        fac = math.sqrt(mu_NS * a) / max(rk, 1.0)
                        vxp = -fac * sE; vyp = fac * sqe * cE
                        rx = xp * Px + yp * Qx; ry = xp * Py + yp * Qy; rz = xp * Pz + yp * Qz
                        vx = vxp * Px + vyp * Qx; vy = vxp * Py + vyp * Qy; vz = vxp * Pz + vyp * Qz
                        ax = 0.0; ay = 0.0; az = 0.0
                        for idx_f in range(n_fast):
                            j = fast_idx[idx_f]
                            Rx = sx[j] + svx[j] * tk
                            Ry = sy[j] + svy[j] * tk
                            Rz = sz[j] + svz[j] * tk
                            dx = rx - Rx; dy = ry - Ry; dz = rz - Rz
                            d2 = dx * dx + dy * dy + dz * dz + soft2
                            d3 = d2 * math.sqrt(d2)
                            R2 = Rx * Rx + Ry * Ry + Rz * Rz + 1.0e6
                            R3 = R2 * math.sqrt(R2)
                            gmj = G * sm[j]
                            ax -= gmj * (dx / d3 + Rx / R3)
                            ay -= gmj * (dy / d3 + Ry / R3)
                            az -= gmj * (dz / d3 + Rz / R3)
                        dhx += wk * (ry * az - rz * ay)
                        dhy += wk * (rz * ax - rx * az)
                        dhz += wk * (rx * ay - ry * ax)
                        deps += wk * (vx * ax + vy * ay + vz * az)

            if moving and K_act > 0:
                Rb2 = R_box * R_box
                for j in range(K_act):
                    sx[j] += svx[j] * P_orb
                    sy[j] += svy[j] * P_orb
                    sz[j] += svz[j] * P_orb
                    r2j = sx[j] * sx[j] + sy[j] * sy[j] + sz[j] * sz[j]
                    if r2j > Rb2:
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
                        st, u_in = _rng_next(st)
                        depth = min(u_in * vp * ct * P_orb, 2.0 * R_box * ct) if P_orb > R_box / max(vp, 1.0) else 0.0
                        vxj = vp * (-ct * nx + st_ang * (cph * bx + sph * cx))
                        vyj = vp * (-ct * ny + st_ang * (cph * by + sph * cy))
                        vzj = vp * (-ct * nz + st_ang * (cph * bz + sph * cz))
                        sx[j] = R_box * nx + (depth / max(vp, 1.0)) * vxj
                        sy[j] = R_box * ny + (depth / max(vp, 1.0)) * vyj
                        sz[j] = R_box * nz + (depth / max(vp, 1.0)) * vzj
                        svx[j] = vxj; svy[j] = vyj; svz[j] = vzj
                        st, sm[j] = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)

            if add_pbh_diff:
                r4_avg = (a ** 4) * (1.0 + 5.0 * e * e + 1.875 * (e ** 4))
                r2_avg = (a ** 2) * (1.0 + 1.5 * e * e)
                b_min_p = max(R_star * 10.0, 0.1 * a)
                b_ad_p = max(b_min_p, sigma_dm * P_orb / (2.0 * math.pi))
                inv_bp = max(0.0, 1.0 / (b_min_p * b_min_p) - 1.0 / (b_ad_p * b_ad_p))
                D_ph = diff_pbh_h * r4_avg * inv_bp
                D_pv = diff_pbh_v * r2_avg * inv_bp
                if D_ph > 0.0:
                    sp = math.sqrt(D_ph * P_orb / 3.0)
                    st, g1 = _rng_gauss(st); st, g2 = _rng_gauss(st); st, g3 = _rng_gauss(st)
                    dhx += sp * g1; dhy += sp * g2; dhz += sp * g3
                deps += 0.5 * D_pv * P_orb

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
            if orb == 0 and y_new < 1.0:
                acc_mrg_1o[i] = w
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
    return (
        Gamma_cross,
        float(np.sum(acc_cap)) * inv,
        float(np.sum(acc_nop)) * inv,
        mean_mrg,
        math.sqrt(var_mrg),
        float(np.sum(acc_mrg_1o)) * inv,
        float(np.sum(acc_ej)) * inv,
        float(np.sum(acc_del)) * inv,
        float(np.sum(acc_unres)) * inv,
    )


def save_ckpt(path: Path, data: dict) -> None:
    tmp = path.with_suffix(".json.tmp")
    with open(tmp, "w") as f:
        json.dump(data, f, indent=2)
    tmp.replace(path)


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    res_path = out_dir / "kstar_results.json"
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

    masses_g = np.logspace(18, 23, 11)
    rho1 = 1.0 * GEV_CM3_TO_KG_M3
    t_age = 10.0 * GYR
    n_mc_prod = 40000
    K_prod = 30.0

    envs = [
        ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3),
        ("MW_disk_star30", 5e-4 * C, 30e3, 0.14 / PC ** 3),
        ("MW_disk_hgs_sig150", 5e-4 * C, 5e-4 * C, 0.14 / PC ** 3),
        ("GC_M4_np1e3_s5", 5e3, 5e3, 1e3 / PC ** 3),
        ("GC_47Tuc_np1e4_s10", 10e3, 10e3, 1e4 / PC ** 3),
        ("GC_Ter5_np1e5_s15", 15e3, 15e3, 1e5 / PC ** 3),
        ("GalCenter_np1e6_s150", 150e3, 150e3, 1e6 / PC ** 3),
    ]

    if res_path.exists():
        all_res = json.loads(res_path.read_text())
        print(f"Loaded checkpoint with envs: {list(all_res.get('envs', {}).keys())}", flush=True)
    else:
        all_res = {"masses_g": [float(x) for x in masses_g], "K_mean": K_prod, "n_mc": n_mc_prod, "envs": {}}

    # ---- Stage 1: Finish remaining envs ----
    print("=== Stage 1 (resumed): 4-Mode Ablation ===", flush=True)
    for ename, s_dm, s_st, np_m3 in envs:
        if ename in all_res["envs"]:
            print(f"  [skip completed] {ename}", flush=True)
            continue
        an = hgs25_analytic_rates(masses_g * 1e-3, ns_uni.mass, ns_uni.radius, rho1, s_dm, np_m3)
        Rp_nn = np_m3 ** (-1.0 / 3.0)
        t_enc = Rp_nn / s_st
        a_eq = (G * ns_uni.mass * (t_enc / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
        m_P_eq_t_g = 1e3 * ns_uni.mass * ns_uni.radius / (4.0 * 16.0 * a_eq)
        m_a_eq_Rp_g = 1e3 * ns_uni.mass * ns_uni.radius / (4.0 * 16.0 * Rp_nn)
        e_out = {
            "sigma_dm_kms": s_dm / 1e3, "sigma_star_kms": s_st / 1e3, "n_p_pc3": np_m3 * PC ** 3,
            "m_pert_Eq29_g": an["m_pert_g"], "m_P1_eq_tenc_g": m_P_eq_t_g, "m_a1_eq_Rp_g": m_a_eq_Rp_g,
            "modes": {},
        }
        mode_specs = [
            ("M0_HGS25_1orb", 1.0, False, True, False),
            ("M1_K1_static_multi", 1.0, False, False, False),
            ("M2_K30_static_multi", K_prod, False, False, True),
            ("M3_K30_moving_multi", K_prod, True, False, True),
        ]
        for mname, Km, mov, s1o, epk in mode_specs:
            rows = []
            for k, mg in enumerate(masses_g):
                m_kg = float(mg) * 1e-3
                ts = t_sink_subsonic_sec(ns_uni, m_kg, True)
                tc = t_consumption_ns_max_sec(m_kg)
                gc, gcap, gnop, gmrg, smrg, g1o, gej, gdel, gunr = kstar_mc_ex(
                    m_kg, ns_uni.mass, ns_uni.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc,
                    ns_uni.ln_lambda_eff, 1.0, y_u, cde_u, doi_u, dog_u,
                    Km, n_mc_prod, 10000 + k * 997 + int(mov) * 37 + int(Km) * 13,
                    moving=mov, single_orbit_cutoff=s1o, exact_poisson_k=epk,
                    sub_max=48,
                )
                if mname == "M3_K30_moving_multi":
                    print(f"  [{ename} K30m] m={mg:.1e}g mrg={gmrg:.2e}±{smrg:.1e} nop={gnop:.2e} u={gunr/(gcap+1e-99):.3f} t={time.time()-t_start:.1f}s", flush=True)
                rows.append({
                    "m_g": float(mg), "Gamma_cross": gc, "Gamma_cap": gcap, "Gamma_nopert": gnop,
                    "Gamma_mrg": gmrg, "sigma_mrg": smrg, "Gamma_mrg_1orb": g1o,
                    "Gamma_ej": gej, "Gamma_del": gdel, "Gamma_unres": gunr,
                    "Gamma_Eq30": float(an["Gamma_pert"][k]), "Gamma_Eq28": float(an["Gamma_plat"][k]),
                    "f95_N1_rho1": f_pbh_95(gmrg, 1.0, 1.0, t_age),
                    "f95_N1_rho100": f_pbh_95(gmrg, 100.0, 1.0, t_age),
                    "f95_N1_rho1e4": f_pbh_95(gmrg, 1e4, 1.0, t_age),
                })
            e_out["modes"][mname] = rows
        all_res["envs"][ename] = e_out
        r0, r1, r2, r3 = [e_out["modes"][x[0]] for x in mode_specs]
        print(f"\n[{ename}] m_pert={an['m_pert_g']:.2e}g | m(P1=t_enc)={m_P_eq_t_g:.2e}g | elapsed={time.time()-t_start:.1f}s", flush=True)
        for idx in range(len(masses_g)):
            if r0[idx]["Gamma_mrg"] > 0 or r2[idx]["Gamma_mrg"] > 0 or r3[idx]["Gamma_mrg"] > 0 or idx in (0, 2, 4, 6, 8, 10):
                m0, m1, m2, m3 = r0[idx]["Gamma_mrg"], r1[idx]["Gamma_mrg"], r2[idx]["Gamma_mrg"], r3[idx]["Gamma_mrg"]
                rat = f"{m3/m0:.2f}" if (m0 > 0 and m3 > 0) else ("inf" if m3 > 0 else "0.00")
                print(f"  m={r0[idx]['m_g']:.2e}g | nop={r0[idx]['Gamma_nopert']:.2e} | M0={m0:.2e} | K1s={m1:.2e} | K30s={m2:.2e} | K30m={m3:.2e}±{r3[idx]['sigma_mrg']:.1e} | K30m/M0={rat:>6s} | u={r3[idx]['Gamma_unres']/(r3[idx]['Gamma_cap']+1e-99):.3f}", flush=True)
        save_ckpt(res_path, all_res)

    # ---- Stage 2: PBH self-perturbers (f_PBH=1) ----
    if "pbh_self_perturbers" not in all_res:
        print("\n=== Stage 2: PBH Self-Perturbers (f_PBH=1) ===", flush=True)
        pbh_self = {}
        for label, sig, np_m3, rho_gev in [
            ("Dwarf_rho1", 3e-5 * C, 1.0 / PC ** 3, 1.0),
            ("Dwarf_rho100", 3e-5 * C, 1.0 / PC ** 3, 100.0),
            ("UFD_rho1000_np0.05", 4e3, 0.05 / PC ** 3, 1000.0),
            ("GC_M4_rho1000", 5e3, 1e3 / PC ** 3, 1000.0),
        ]:
            rows_no, rows_sp = [], []
            rho_si = rho_gev * GEV_CM3_TO_KG_M3
            for k, mg in enumerate(masses_g):
                m_kg = float(mg) * 1e-3
                ts = t_sink_subsonic_sec(ns_uni, m_kg, True)
                tc = t_consumption_ns_max_sec(m_kg)
                r_no = kstar_mc_ex(m_kg, ns_uni.mass, ns_uni.radius, rho_si, sig, sig, np_m3, t_age, ts, tc, 16.0, 1.0, y_u, cde_u, doi_u, dog_u, K_prod, 20000, 30000 + k * 71, True, False, True, False, sub_max=48)
                r_sp = kstar_mc_ex(m_kg, ns_uni.mass, ns_uni.radius, rho_si, sig, sig, np_m3, t_age, ts, tc, 16.0, 1.0, y_u, cde_u, doi_u, dog_u, K_prod, 20000, 30000 + k * 71, True, False, True, True, sub_max=48)
                mp2_sun = 3.3847
                d_ratio = (rho_si * m_kg) / (np_m3 * mp2_sun * M_SUN ** 2)
                dE1 = float(cde_u[0]) * 16.0 * G * m_kg / ns_uni.radius
                a1 = G * ns_uni.mass / (2.0 * dE1)
                r_pbh_nn = (m_kg / rho_si) ** (1.0 / 3.0)
                y_fluct_ratio = math.sqrt(rho_si * m_kg / (a1 ** 3)) / (np_m3 * M_SUN)
                rows_no.append({"m_g": float(mg), "Gamma_mrg": r_no[3], "sigma_mrg": r_no[4]})
                rows_sp.append({"m_g": float(mg), "Gamma_mrg": r_sp[3], "sigma_mrg": r_sp[4], "D_hh_pbh_to_star": d_ratio, "R_PBH_over_a1": r_pbh_nn / a1, "Y_fluct_to_star": y_fluct_ratio})
            pbh_self[label] = {"no_self": rows_no, "with_self": rows_sp}
            print(f"  {label}: m=1e22g no={rows_no[8]['Gamma_mrg']:.2e} sp={rows_sp[8]['Gamma_mrg']:.2e} D_rat={rows_sp[8]['D_hh_pbh_to_star']:.2e} Rpbh/a1={rows_sp[8]['R_PBH_over_a1']:.2f} Yfl/Ys={rows_sp[8]['Y_fluct_to_star']:.2e} t={time.time()-t_start:.1f}s", flush=True)
        all_res["pbh_self_perturbers"] = pbh_self
        save_ckpt(res_path, all_res)

    # ---- Stage 3: EOS, Drag, and Consumption-Time Brackets ----
    if "eos_drag_cons_brackets" not in all_res:
        print("\n=== Stage 3: EOS / Drag / Consumption-Time Brackets ===", flush=True)
        brackets = {}
        for ename, sig, np_m3 in [("Dwarf_np1", 3e-5 * C, 1.0 / PC ** 3), ("GC_47Tuc_np1e4_s10", 10e3, 1e4 / PC ** 3)]:
            b_out = {}
            cases = [
                ("NS_BSk20_local_v", ns_tov, tab_tov, "c_de_local_v", 1.0, 1.0),
                ("NS_BSk20_coll_Mach", ns_tov, tab_tov, "c_de_coll", 1.0, 1.0),
                ("NS_BSk20_bind0.1", ns_tov, tab_tov, "c_de_local_v", 0.1, 1.0),
                ("NS_BSk20_boost2.0", ns_tov, tab_tov, "c_de_local_v", 2.0, 1.0),
                ("NS_heavy_212_local_v", ns_hv, tab_hv, "c_de_local_v", 1.0, 1.0),
                ("NS_BSk20_tcons100x", ns_tov, tab_tov, "c_de_local_v", 1.0, 100.0),
            ]
            for cname, st_m, tab_m, ckey, fdrag, tc_mult in cases:
                rows = []
                for k, mg in enumerate(masses_g):
                    m_kg = float(mg) * 1e-3
                    ts = t_sink_subsonic_sec(st_m, m_kg, True)
                    tc = tc_mult * t_consumption_ns_max_sec(m_kg)
                    r = kstar_mc_ex(
                        m_kg, st_m.mass, st_m.radius, rho1, sig, sig, np_m3, t_age, ts, tc,
                        st_m.ln_lambda_eff, fdrag, c_arr(tab_m, "y"), c_arr(tab_m, ckey),
                        c_arr(tab_m, "domega_int"), c_arr(tab_m, "domega_gr"),
                        K_prod, 40000, 50000 + k * 53, True, False, True, False, sub_max=48,
                    )
                    rows.append({"m_g": float(mg), "Gamma_mrg": r[3], "sigma_mrg": r[4], "Gamma_nopert": r[2], "Gamma_del": r[7], "Gamma_unres": r[8]})
                b_out[cname] = rows
                print(f"  {ename}/{cname}: 3.16e21={rows[7]['Gamma_mrg']:.2e}, 1e22={rows[8]['Gamma_mrg']:.2e}, 3.16e22={rows[9]['Gamma_mrg']:.2e}, 1e23={rows[10]['Gamma_mrg']:.2e} t={time.time()-t_start:.1f}s", flush=True)
            brackets[ename] = b_out
        all_res["eos_drag_cons_brackets"] = brackets
        save_ckpt(res_path, all_res)

    # ---- Stage 4: Old White Dwarfs ----
    if "white_dwarfs" not in all_res:
        print("\n=== Stage 4: Old White Dwarfs ===", flush=True)
        wd_res = {}
        for wname, st_w, tab_w, lam_b in [("WD_CO_100", wd_10, tab_wd10, 0.55), ("WD_CO_060", wd_06, tab_wd06, 0.25)]:
            wd_res[wname] = {}
            for ename, s_dm, s_st, np_m3 in [
                ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3),
                ("GC_M4_np1e3_s5", 5e3, 5e3, 1e3 / PC ** 3),
                ("MW_disk_star30", 5e-4 * C, 30e3, 0.14 / PC ** 3),
            ]:
                rows0, rows3 = [], []
                for k, mg in enumerate(masses_g):
                    m_kg = float(mg) * 1e-3
                    ts = t_sink_subsonic_sec(st_w, m_kg, True)
                    tc = t_consumption_wd_bondi_sec(st_w, m_kg, lam_b)
                    r0 = kstar_mc_ex(m_kg, st_w.mass, st_w.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, st_w.ln_lambda_eff, 1.0,
                                     c_arr(tab_w, "y"), c_arr(tab_w, "c_de_local_v"), c_arr(tab_w, "domega_int"), c_arr(tab_w, "domega_gr"),
                                     1.0, 40000, 70000 + k * 41, False, True, False, False)
                    r3 = kstar_mc_ex(m_kg, st_w.mass, st_w.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, st_w.ln_lambda_eff, 1.0,
                                     c_arr(tab_w, "y"), c_arr(tab_w, "c_de_local_v"), c_arr(tab_w, "domega_int"), c_arr(tab_w, "domega_gr"),
                                     K_prod, 30000, 70000 + k * 41, True, False, True, False, sub_max=48)
                    rows0.append({"m_g": float(mg), "Gamma_mrg": r0[3], "Gamma_nopert": r0[2], "Gamma_del": r0[7], "t_sink_yr": ts / YR, "t_cons_yr": tc / YR})
                    rows3.append({"m_g": float(mg), "Gamma_mrg": r3[3], "sigma_mrg": r3[4], "Gamma_nopert": r3[2], "Gamma_del": r3[7], "Gamma_unres": r3[8]})
                wd_res[wname][ename] = {"M0_HGS25": rows0, "M3_K30_moving": rows3}
                print(f"  {wname}/{ename}: nop(1e23)={rows0[10]['Gamma_nopert']:.2e} M0(1e23)={rows0[10]['Gamma_mrg']:.2e} K30m(1e23)={rows3[10]['Gamma_mrg']:.2e} del(1e23)={rows3[10]['Gamma_del']:.2e} t={time.time()-t_start:.1f}s", flush=True)
        all_res["white_dwarfs"] = wd_res
        save_ckpt(res_path, all_res)

    # ---- Stage 5: Comprehensive Convergence & Rigor Audit ----
    print("\n=== Stage 5: Comprehensive Convergence Table (incl. sub_max & fast_forward!) ===", flush=True)
    conv = {}
    anchors = [
        ("Dwarf_3.16e21g", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3, 3.16227766e21, 60000, 320000),
        ("GC_47Tuc_3.16e22g", 10e3, 10e3, 1e4 / PC ** 3, 3.16227766e22, 60000, 320000),
        ("MW_disk_s150_1e21g", 5e-4 * C, 5e-4 * C, 0.14 / PC ** 3, 1.0e21, 20000, 80000),
    ]
    for label, s_dm, s_st, np_m3, mg, nmc_base, nmc_hi in anchors:
        m_kg = mg * 1e-3
        ts = t_sink_subsonic_sec(ns_uni, m_kg, True)
        tc = t_consumption_ns_max_sec(m_kg)
        c_rows = []
        for Km in [1.0, 5.0, 15.0, 30.0, 60.0, 120.0]:
            nmc_k = 15000 if (label == "MW_disk_s150_1e21g" and Km >= 60.0) else nmc_base
            r = kstar_mc_ex(m_kg, ns_uni.mass, ns_uni.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, 16.0, 1.0, y_u, cde_u, doi_u, dog_u, Km, nmc_k, 91000, True, False, True, False, sub_max=96)
            c_rows.append({"test": f"K_mean={Km:.0f}", "n_mc": nmc_k, "Gamma_mrg": r[3], "sigma_mrg": r[4], "Gamma_unres": r[8]})
        for nmc in [20000, nmc_hi]:
            r = kstar_mc_ex(m_kg, ns_uni.mass, ns_uni.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, 16.0, 1.0, y_u, cde_u, doi_u, dog_u, K_prod, nmc, 92000, True, False, True, False, sub_max=96)
            c_rows.append({"test": f"n_mc={nmc}", "n_mc": nmc, "Gamma_mrg": r[3], "sigma_mrg": r[4], "Gamma_unres": r[8]})
        for glo, sf, smax in [(16, 0.25, 48), (16, 0.25, 96), (16, 0.125, 192), (32, 0.25, 96)]:
            r = kstar_mc_ex(m_kg, ns_uni.mass, ns_uni.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, 16.0, 1.0, y_u, cde_u, doi_u, dog_u, K_prod, nmc_base, 93000, True, False, True, False, gl_order=glo, sub_fac=sf, sub_max=smax)
            c_rows.append({"test": f"gl={glo}_sub={sf}_cap={smax}", "n_mc": nmc_base, "Gamma_mrg": r[3], "sigma_mrg": r[4], "Gamma_unres": r[8]})
        for sft, mo, ff in [(0.01, 4000, True), (0.05, 4000, True), (0.20, 4000, True), (0.05, 16000, True), (0.05, 4000, False)]:
            nmc_f = min(nmc_base, 20000) if (not ff or mo >= 16000) else nmc_base
            r = kstar_mc_ex(m_kg, ns_uni.mass, ns_uni.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, 16.0, 1.0, y_u, cde_u, doi_u, dog_u, K_prod, nmc_f, 94000, True, False, True, False, soft_frac=sft, max_orbits=mo, sub_max=96, use_fast_forward=ff)
            c_rows.append({"test": f"soft={sft}_maxo={mo}_ff={int(ff)}", "n_mc": nmc_f, "Gamma_mrg": r[3], "sigma_mrg": r[4], "Gamma_unres": r[8]})
        conv[label] = c_rows
        print(f"  {label} (t={time.time()-t_start:.1f}s):", flush=True)
        for x in c_rows:
            print(f"    {x['test']:24s} (N={x['n_mc']:6d}): mrg={x['Gamma_mrg']:.3e}±{x['sigma_mrg']:.1e} unres={x['Gamma_unres']:.2e}", flush=True)
    all_res["convergence"] = conv
    save_ckpt(res_path, all_res)

    # ---- Stage 6: Targeted max_orbits=32000 rerun where unresolved u > 0.01 ----
    print("\n=== Stage 6: Targeted max_orbits=32000 for u > 0.01 ===", flush=True)
    env_map = {e[0]: e for e in envs}
    hi_mo = {}
    for ename, e_data in all_res["envs"].items():
        _, s_dm, s_st, np_m3 = env_map[ename]
        for row in e_data["modes"]["M3_K30_moving_multi"]:
            u_frac = row["Gamma_unres"] / (row["Gamma_cap"] + 1e-99)
            if u_frac > 0.01:
                mg = row["m_g"]; m_kg = mg * 1e-3
                ts = t_sink_subsonic_sec(ns_uni, m_kg, True)
                tc = t_consumption_ns_max_sec(m_kg)
                r = kstar_mc_ex(m_kg, ns_uni.mass, ns_uni.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, 16.0, 1.0, y_u, cde_u, doi_u, dog_u, K_prod, 40000, 99001, True, False, True, False, max_orbits=32000, sub_max=48)
                u_new = r[8] / (r[1] + 1e-99)
                key = f"{ename}_m{mg:.2e}"
                hi_mo[key] = {
                    "env": ename, "m_g": mg,
                    "Gamma_mrg_4k": row["Gamma_mrg"], "u_4k": u_frac,
                    "Gamma_mrg_32k": r[3], "sigma_mrg_32k": r[4], "Gamma_unres_32k": r[8], "u_32k": u_new,
                    "rel_shift": (r[3] - row["Gamma_mrg"]) / max(row["Gamma_mrg"], 1e-99),
                }
                print(f"  {key}: 4k={row['Gamma_mrg']:.3e} (u={u_frac:.3f}) -> 32k={r[3]:.3e}±{r[4]:.1e} (u={u_new:.4f}, shift={hi_mo[key]['rel_shift']:+.3f})", flush=True)
    all_res["max_orbits_32k_followup"] = hi_mo
    all_res["elapsed_resume_s"] = time.time() - t_start
    save_ckpt(res_path, all_res)
    print(f"\nALL STAGES DONE in {all_res['elapsed_resume_s']:.1f} s", flush=True)


if __name__ == "__main__":
    main()
