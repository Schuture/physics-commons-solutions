"""High-statistics exact Poisson-chord streaming MC and high-N M0 baselines for PC-001699 revision.

Directly addresses reviewer request 2:
  - Computes 2,000,000-sample M0 (HGS25 1-star, 1-orbit) baselines across all 7 environments
    so denominator MC errors below m_pert are reduced from 17-46% to ~0.7-4%.
  - Runs high-statistics exact Poisson-chord continuous streaming MC (identical physics and
    algorithm to fix_streaming_respawn.py, additionally recording exact integer merger counts
    n_mrg_hits and mean survivor weights) across all points below m_pert in all 7 environments,
    including previously missing streaming runs for GC_47Tuc, GC_Ter5, and GalCenter (1e23 g),
    and 4x-5x higher statistics for MW_disk_star30 (1e21 g) and MW_disk_hgs_sig150 (1e21 g).
  - Computes combined propagated uncertainties on Stream/M0 ratios and 95% CL upper limits
    where zero mergers occur.

Checkpoints to revision_highstat_streaming.json in the script's directory after every row.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from numba import njit, prange, uint64

from physics_profiles import (
    G, C, M_SUN, PC, GYR, GEV_CM3_TO_KG_M3,
    make_star_models, interior_crossing_table,
    t_consumption_ns_max_sec, t_sink_subsonic_sec,
)
from baseline_holst2025 import _hurwitz_zeta_32_approx
from kstar_production import (
    _rng_next, _rng_gauss, _rng_poisson, _rng_unit_vec, _sample_salpeter,
    _interp_tab, _rotate_vec, _gw_dE_spec, f_pbh_95, kstar_mc,
)
from fix_streaming_respawn import _chord_exit_time, _sample_inward_star, _integrate_star_chord

HERE = Path(__file__).resolve().parent


@njit(cache=True, parallel=True)
def kstar_streaming_mc_hits(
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
) -> tuple[float, float, float, float, float, float, float, float, int, int]:
    """Identical physics/PRNG to fix_streaming_respawn.kstar_streaming_mc, also returning
    (n_mrg_hits, n_cap_hits) for exact Poisson / Clopper-Pearson uncertainty reporting.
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
    acc_mrg_hit = np.zeros(n_mc, dtype=np.int64)
    acc_cap_hit = np.zeros(n_mc, dtype=np.int64)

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
        acc_cap_hit[i] = 1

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

            n_orb_f = math.sqrt(mu_NS / (a * a * a))
            sqe = math.sqrt(max(0.0, 1.0 - e * e))
            soft2 = (soft_frac * a) ** 2
            dhx = 0.0; dhy = 0.0; dhz = 0.0; deps = 0.0
            n_next = 0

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

            lam_in = flux_pref * P_orb
            if lam_in > float(max_chords_per_orb):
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
            acc_mrg_hit[i] = 1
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
        int(np.sum(acc_mrg_hit)),
        int(np.sum(acc_cap_hit)),
    )


def save_atomic(path: Path, data: dict) -> None:
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(data, indent=2))
    tmp.replace(path)


def main() -> None:
    t0 = time.time()
    out_path = HERE / "revision_highstat_streaming.json"
    kstar = json.loads((HERE / "kstar_results.json").read_text())

    models = make_star_models()
    ns = models["NS_uniform_HGS25"]
    tab_ns = interior_crossing_table(ns, 120)
    c_arr = lambda t, k: np.ascontiguousarray(t[k])
    y_u, cde_u, doi_u, dog_u = c_arr(tab_ns, "y"), c_arr(tab_ns, "c_de_const_v"), c_arr(tab_ns, "domega_int"), c_arr(tab_ns, "domega_gr")
    rho1 = GEV_CM3_TO_KG_M3
    t_age = 10.0 * GYR

    res: dict = {"M0_highN": {}, "streaming_highN": {}, "metadata": {"n_mc_M0": 2000000}}

    # Step 1: High-N M0 (N=2,000,000) across all 7 environments for all relevant masses
    print("=== Step 1: High-N M0 (N=2,000,000) ===", flush=True)
    m0_specs = [
        ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3, [3.16227766e20, 1e21, 3.16227766e21, 1e22, 3.16227766e22, 1e23]),
        ("MW_disk_star30", 5e-4 * C, 30e3, 0.14 / PC ** 3, [3.16227766e20, 1e21, 3.16227766e21, 1e22, 3.16227766e22, 1e23]),
        ("MW_disk_hgs_sig150", 5e-4 * C, 5e-4 * C, 0.14 / PC ** 3, [3.16227766e20, 1e21, 3.16227766e21, 1e22, 3.16227766e22, 1e23]),
        ("GC_M4_np1e3_s5", 5e3, 5e3, 1e3 / PC ** 3, [1e22, 3.16227766e22, 1e23]),
        ("GC_47Tuc_np1e4_s10", 10e3, 10e3, 1e4 / PC ** 3, [1e22, 3.16227766e22, 1e23]),
        ("GC_Ter5_np1e5_s15", 15e3, 15e3, 1e5 / PC ** 3, [3.16227766e22, 1e23]),
        ("GalCenter_np1e6_s150", 150e3, 150e3, 1e6 / PC ** 3, [3.16227766e22, 1e23]),
    ]
    N_M0 = 2_000_000
    m0_lookup = {}
    for ename, sdm, sst, npm3, mlist in m0_specs:
        mp = kstar["envs"][ename]["m_pert_Eq29_g"]
        rows = []
        for mg in mlist:
            m_kg = mg * 1e-3
            ts = t_sink_subsonic_sec(ns, m_kg, True); tc = t_consumption_ns_max_sec(m_kg)
            r = kstar_mc(m_kg, ns.mass, ns.radius, rho1, sdm, sst, npm3, t_age, ts, tc, 16.0, 1.0,
                         y_u, cde_u, doi_u, dog_u, 1.0, N_M0, 777001, False, True, False, False)
            row = {
                "m_g": mg, "m_over_mpert": mg / mp, "n_mc": N_M0,
                "Gamma_cap": r[1], "Gamma_nopert": r[2],
                "Gamma_M0": r[3], "sigma_M0": r[4],
                "rel_err_M0": (r[4] / r[3]) if r[3] > 0 else None,
            }
            rows.append(row)
            m0_lookup[(ename, round(math.log10(mg), 2))] = row
            print(f"  M0 {ename:20s} m={mg:.2e} (m/mp={mg/mp:.2f}): {r[3]:.3e}±{r[4]:.1e} ({100*r[4]/max(r[3],1e-99):.1f}%)", flush=True)
        res["M0_highN"][ename] = rows
    save_atomic(out_path, res)

    # Step 2: High-statistics exact Poisson-chord streaming MC (fast points first, then MW_disk 1e21 g)
    print("\n=== Step 2: High-Statistics Exact Poisson-Chord Streaming MC ===", flush=True)
    stream_targets = [
        # (env, sdm, sst, npm3, m_g, K_mean, n_mc, seed)
        ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3, 3.16227766e21, 20.0, 100000, 81001),
        ("GC_Ter5_np1e5_s15", 15e3, 15e3, 1e5 / PC ** 3, 1e23, 20.0, 100000, 82001),
        ("GC_47Tuc_np1e4_s10", 10e3, 10e3, 1e4 / PC ** 3, 3.16227766e22, 20.0, 160000, 83001),
        ("GC_M4_np1e3_s5", 5e3, 5e3, 1e3 / PC ** 3, 1e22, 20.0, 60000, 84001),
        ("GC_Ter5_np1e5_s15", 15e3, 15e3, 1e5 / PC ** 3, 3.16227766e22, 20.0, 60000, 85001),
        ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3, 1e21, 20.0, 60000, 86001),
        ("GC_47Tuc_np1e4_s10", 10e3, 10e3, 1e4 / PC ** 3, 1e22, 20.0, 60000, 87001),
        ("GalCenter_np1e6_s150", 150e3, 150e3, 1e6 / PC ** 3, 1e23, 15.0, 50000, 88001),
        ("MW_disk_star30", 5e-4 * C, 30e3, 0.14 / PC ** 3, 1e21, 15.0, 80000, 89001),
        ("MW_disk_hgs_sig150", 5e-4 * C, 5e-4 * C, 0.14 / PC ** 3, 1e21, 10.0, 30000, 90001),
    ]

    for ename, sdm, sst, npm3, mg, Km, nmc, seed in stream_targets:
        t1 = time.time()
        m_kg = mg * 1e-3
        ts = t_sink_subsonic_sec(ns, m_kg, True); tc = t_consumption_ns_max_sec(m_kg)
        r = kstar_streaming_mc_hits(
            m_kg, ns.mass, ns.radius, rho1, sdm, sst, npm3, t_age, ts, tc, 16.0, 1.0,
            y_u, cde_u, doi_u, dog_u, Km, nmc, seed, gl_order=8,
        )
        kl = round(math.log10(mg), 2)
        m0_r = m0_lookup[(ename, kl)]
        g0, s0 = m0_r["Gamma_M0"], m0_r["sigma_M0"]
        gs, ss = r[2], r[3]
        hits, ncap = r[8], r[9]
        ratio = gs / g0 if g0 > 0 else None
        if ratio is not None and gs > 0:
            ratio_se = ratio * math.sqrt((ss / gs) ** 2 + (s0 / g0) ** 2)
        else:
            ratio_se = None
        # Mean weight per captured draw and conservative p=7 survival-weighted 95% CL upper limit when hits == 0
        w_bar_cap = (r[0] * nmc / ncap) if ncap > 0 else 0.0
        dE0_spec = float(cde_u[0]) * 16.0 * G * m_kg / ns.radius
        vcap_est = math.sqrt(2.0 * dE0_spec)
        u_grid = np.linspace(1e-5, 1.0, 4000)
        v_grid = vcap_est * (u_grid ** (1.0 / 3.0))
        w_grid = np.exp(-0.5 * (v_grid / sdm) ** 2) / v_grid
        s7_grid = (1.0 - (v_grid / vcap_est) ** 2) ** 7.0
        w_p7_over_cap = float((np.sum(w_grid * s7_grid) / np.sum(s7_grid)) / np.mean(w_grid))
        gamma_ul95_p7 = (2.995732273553991 / nmc) * w_bar_cap * w_p7_over_cap if hits == 0 else None
        ratio_ul95_p7 = (gamma_ul95_p7 / g0) if (gamma_ul95_p7 is not None and g0 > 0) else None

        mp = kstar["envs"][ename]["m_pert_Eq29_g"]
        old_m0_40k = {round(math.log10(x["m_g"]), 2): x["Gamma_mrg"] for x in kstar["envs"][ename]["modes"]["M0_HGS25_1orb"]}[kl]
        row = {
            "env": ename, "m_g": mg, "m_over_mpert": mg / mp,
            "K_mean": Km, "n_mc": nmc, "seed": seed,
            "n_cap_hits": ncap, "n_mrg_hits": hits,
            "Gamma_cap": r[0], "Gamma_nopert": r[1],
            "Gamma_stream": gs, "sigma_stream": ss,
            "Gamma_ej": r[4], "Gamma_del": r[5], "Gamma_unres": r[6],
            "mean_K_end": r[7],
            "Gamma_M0_2M": g0, "sigma_M0_2M": s0, "Gamma_M0_40k": old_m0_40k,
            "ratio_to_M0_2M": ratio, "ratio_se_to_M0_2M": ratio_se,
            "ratio_to_M0_40k": (gs / old_m0_40k) if old_m0_40k > 0 else None,
            "w_p7_over_cap": w_p7_over_cap,
            "gamma_ul95_p7": gamma_ul95_p7,
            "ratio_ul95_p7": ratio_ul95_p7,
            "f95_N1_rho1e4": f_pbh_95(gs, 1e4, 1.0, t_age),
            "elapsed_row_s": time.time() - t1,
        }
        res["streaming_highN"].setdefault(ename, []).append(row)
        res["elapsed_total_s"] = time.time() - t0
        save_atomic(out_path, res)
        if hits > 0:
            print(
                f"  {ename:20s} m={mg:.2e} (m/mp={mg/mp:.2f}) K={Km:2.0f} N={nmc:6d} hits={hits:4d} | "
                f"stream={gs:.3e}±{ss:.1e} ({100*ss/gs:4.1f}%) | str/M0_2M={ratio:.3f}±{ratio_se:.3f} | "
                f"K_end={r[7]:.2f} | dt={row['elapsed_row_s']:.1f}s",
                flush=True,
            )
        else:
            print(
                f"  {ename:20s} m={mg:.2e} (m/mp={mg/mp:.2f}) K={Km:2.0f} N={nmc:6d} hits=   0 | "
                f"stream=0 (UL95_p7<{gamma_ul95_p7:.2e}, <{ratio_ul95_p7:.3f}xM0) | "
                f"K_end={r[7]:.2f} | dt={row['elapsed_row_s']:.1f}s",
                flush=True,
            )

    print(f"\nALL HIGH-STAT STREAMING RUNS COMPLETE in {time.time() - t0:.1f} s", flush=True)


if __name__ == "__main__":
    main()
