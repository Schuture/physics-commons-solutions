"""Exact constant-weight (truncated-Rayleigh v_0 proposal) Clopper-Pearson verification
for PC-001699 deep-tail streaming upper limits.

Why this independent check is valuable:
  In the main importance-sampled streaming scripts, v_0 = v_hi * u^(1/3) produces a
  weight w(v_0) ~ exp(-v_0^2/(2 sigma_DM^2)) / v_0 that is unbounded as v_0 -> 0, so
  zero-hit upper limits require a survival-weighted mean-weight factor (w_p7/w_cap ~ 2.30
  in Stratum A, w_B <= w_cap in Stratum B).
  Instead, sampling v_0 from the exact truncated Rayleigh density
    p(v_0) = [v_0 / (sigma_DM^2 (1 - exp(-v_cap^2/(2 sigma_DM^2))))] exp(-v_0^2/(2 sigma_DM^2))
  on [0, v_cap_max] cancels v_0 * exp(-v_0^2/(2 sigma_DM^2)) / v_0^2 identically, leaving
    W(v_0) = const * (2 G M / R + v_0^2),
  which is strictly bounded with W_max / W_min <= 1.0001 across the entire capture domain!
  Consequently, observing k = 0 mergers in N unstratified draws gives a mathematically
  exact, distribution-free Clopper-Pearson 95% CL upper limit:
    Gamma_UL95_exact = (1 - 0.05^(1/N)) * W_max
  with ZERO stratification and ZERO survival-weight assumptions.

Checkpoints to constant_weight_clopper_pearson.json in this script's directory.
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
    _interp_tab, _rotate_vec, _gw_dE_spec,
)
from fix_streaming_respawn import _chord_exit_time, _sample_inward_star, _integrate_star_chord

HERE = Path(__file__).resolve().parent


@njit(cache=True, parallel=True)
def kstar_streaming_constant_weight(
    m_kg: float, M_star: float, R_star: float, rho_dm: float,
    sigma_dm: float, sigma_star: float, n_p_m3: float, t_age_s: float,
    t_sink_s: float, t_cons_s: float,
    ln_lam_eff: float,
    y_grid: np.ndarray, cde_grid: np.ndarray, doi_grid: np.ndarray, dog_grid: np.ndarray,
    K_mean: float, n_mc: int, seed: int,
    max_orbits: int = 4000,
    sub_fac: float = 0.25,
    sub_max: int = 48,
    soft_frac: float = 0.05,
    max_chords_per_orb: int = 20000,
    M_min_kg: float = 0.5 * M_SUN, M_max_kg: float = 10.0 * M_SUN, gamma_imf: float = 2.3,
) -> tuple[float, float, float, float, float, float, int, int]:
    """Unstratified exact Poisson-chord streaming with truncated-Rayleigh v_0 proposal.
    Every captured orbit has weight W in [W_min, W_max] with W_max/W_min <= 1.0001!
    Returns: (Gamma_cap, Gamma_mrg, sigma_mrg, W_min, W_max, mean_K_end, n_mrg_hits, n_cap_hits)
    """
    mu_NS = G * M_star
    dE_max_spec = float(cde_grid[0]) * ln_lam_eff * G * m_kg / R_star
    v_cap_max = math.sqrt(2.0 * dE_max_spec)
    # Truncated Rayleigh normalization Z = int_0^{v_cap_max} v exp(-v^2/(2 sig^2)) dv = sig^2 (1 - exp(-x_max))
    x_max = 0.5 * (v_cap_max / sigma_dm) ** 2
    one_m_exp = -math.expm1(-x_max)
    Z_ray = (sigma_dm * sigma_dm) * one_m_exp
    norm_v = math.sqrt(2.0 / math.pi) / (sigma_dm ** 3)
    # Weight per draw when captured:
    # dGamma = (rho/m) * norm_v * exp(-v^2/2s^2) * v^3 * pi * R^2 * (1 + 2 mu / (R v^2)) dv dy_b
    #        = (rho/m) * norm_v * pi * R^2 * (2 mu / R + v^2) * Z_ray * p_ray(v) dv dy_b
    pref_W = (rho_dm / m_kg) * norm_v * math.pi * R_star * R_star * Z_ray
    v_esc2 = 2.0 * mu_NS / R_star
    W_min = pref_W * v_esc2
    W_max = pref_W * (v_esc2 + v_cap_max * v_cap_max)

    Ef_spec = -mu_NS / (2.0 * R_star)
    t_budget = t_age_s - t_sink_s - t_cons_s
    L_NS = math.sqrt(2.0 * mu_NS * R_star)
    R_box = (3.0 * K_mean / (4.0 * math.pi * max(n_p_m3, 1e-300))) ** (1.0 / 3.0)
    flux_pref = math.sqrt(8.0 * math.pi) * n_p_m3 * R_box * R_box * sigma_star

    gl_x = np.array([
        -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
         0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363,
    ])
    gl_w = np.array([
        0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
        0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763,
    ])

    acc_cap = np.zeros(n_mc)
    acc_mrg = np.zeros(n_mc)
    acc_mrg2 = np.zeros(n_mc)
    acc_kend = np.zeros(n_mc)
    acc_ncnt = np.zeros(n_mc)
    acc_mrg_hit = np.zeros(n_mc, dtype=np.int64)
    acc_cap_hit = np.zeros(n_mc, dtype=np.int64)

    c1_u = uint64(0x9E3779B97F4A7C15)
    seed_u = uint64(seed)

    for i in prange(n_mc):
        st = seed_u + uint64(i) * c1_u
        st, u_v = _rng_next(st)
        # Exact inverse CDF of truncated Rayleigh on [0, v_cap_max]
        v02 = -2.0 * sigma_dm * sigma_dm * math.log1p(-u_v * one_m_exp)
        if v02 <= 0.0:
            continue
        v0 = math.sqrt(v02)
        bc2 = R_star * R_star * (1.0 + v_esc2 / v02)
        st, y_b = _rng_next(st)
        b0 = math.sqrt(y_b * bc2)
        h0 = v0 * b0
        y_orb = min(1.0, (h0 * h0) / (2.0 * mu_NS * R_star))
        cde = _interp_tab(y_orb, y_grid, cde_grid)
        dE_spec = -cde * ln_lam_eff * G * m_kg / R_star
        eps = 0.5 * v02 + dE_spec
        if eps >= 0.0:
            continue

        w = pref_W * (v_esc2 + v02)
        acc_cap[i] = w
        acc_cap_hit[i] = 1

        if t_budget <= 0.0:
            continue
        if Ef_spec < eps and dE_max_spec > 1e-30:
            pref_Tb = 2.0 * math.pi * mu_NS / ((2.0 * dE_max_spec) ** 1.5)
            T_min_poss = pref_Tb * (_hurwitz_zeta_32_approx(-eps / dE_max_spec) - _hurwitz_zeta_32_approx(-Ef_spec / dE_max_spec))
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
        merged = False
        R_nn = max(n_p_m3, 1e-300) ** (-1.0 / 3.0)

        for orb in range(max_orbits):
            if eps >= 0.0 or t_cur >= t_age_s:
                break
            if eps <= Ef_spec:
                if t_cur < t_budget:
                    merged = True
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
                dE_c = cde_c * ln_lam_eff * G * m_kg / R_star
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
                eps -= cde_c * ln_lam_eff * G * m_kg / R_star
                Px, Py, Pz = _rotate_vec(Px, Py, Pz, Wx, Wy, Wz, doi_c + dog_c)
            else:
                eps -= _gw_dE_spec(hm, mu_NS, m_kg)
            Qx = Wy * Pz - Wz * Py; Qy = Wz * Px - Wx * Pz; Qz = Wx * Py - Wy * Px
            t_cur += P_orb

        if merged:
            acc_mrg[i] = w
            acc_mrg2[i] = w * w
            acc_mrg_hit[i] = 1

    inv = 1.0 / n_mc
    mean_mrg = float(np.sum(acc_mrg)) * inv
    var_mrg = max(0.0, (float(np.sum(acc_mrg2)) * inv - mean_mrg * mean_mrg) * inv)
    nc = float(np.sum(acc_ncnt))
    mean_k = float(np.sum(acc_kend)) / max(nc, 1.0)
    return (
        float(np.sum(acc_cap)) * inv,
        mean_mrg,
        math.sqrt(var_mrg),
        W_min,
        W_max,
        mean_k,
        int(np.sum(acc_mrg_hit)),
        int(np.sum(acc_cap_hit)),
    )


def main() -> None:
    t0 = time.time()
    out_path = HERE / "constant_weight_clopper_pearson.json"
    rhigh = json.loads((HERE / "revision_highstat_streaming.json").read_text())
    kstar = json.loads((HERE / "kstar_results.json").read_text())

    models = make_star_models()
    ns = models["NS_uniform_HGS25"]
    tab_ns = interior_crossing_table(ns, 120)
    c_arr = lambda t, k: np.ascontiguousarray(t[k])
    y_u, cde_u, doi_u, dog_u = c_arr(tab_ns, "y"), c_arr(tab_ns, "c_de_const_v"), c_arr(tab_ns, "domega_int"), c_arr(tab_ns, "domega_gr")
    rho1 = GEV_CM3_TO_KG_M3
    t_age = 10.0 * GYR

    m0_lookup = {}
    for e, rows in rhigh["M0_highN"].items():
        for x in rows:
            m0_lookup[(e, round(math.log10(x["m_g"]), 2))] = x

    targets = [
        # (env, sdm, sst, npm3, m_g, K_mean, n_mc, seed)
        ("GC_M4_np1e3_s5", 5e3, 5e3, 1e3 / PC ** 3, 1e22, 20.0, 35000, 710001),
        ("GC_Ter5_np1e5_s15", 15e3, 15e3, 1e5 / PC ** 3, 3.16227766e22, 20.0, 25000, 720001),
        ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3, 1e21, 20.0, 12000, 730001),
    ]

    rows_out = []
    print("=== Exact Constant-Weight (Truncated-Rayleigh) Unstratified Clopper-Pearson Verification ===", flush=True)
    for ename, sdm, sst, npm3, mg, Km, nmc, seed in targets:
        t1 = time.time()
        m_kg = mg * 1e-3
        ts = t_sink_subsonic_sec(ns, m_kg, True); tc = t_consumption_ns_max_sec(m_kg)
        r = kstar_streaming_constant_weight(
            m_kg, ns.mass, ns.radius, rho1, sdm, sst, npm3, t_age, ts, tc, 16.0,
            y_u, cde_u, doi_u, dog_u, Km, nmc, seed,
        )
        dt = time.time() - t1
        gcap, gmrg, smrg, wmin, wmax, kend, hmrg, hcap = r
        kl = round(math.log10(mg), 2)
        m0 = m0_lookup[(ename, kl)]
        g0 = m0["Gamma_M0"]
        mp = kstar["envs"][ename]["m_pert_Eq29_g"]
        # Exact Clopper-Pearson one-sided 95% upper bound on p = P(hit):
        # For k=0: p_UL95 = 1 - 0.05^(1/N); for k>0: beta.ppf(0.95, k+1, N-k)
        from scipy.stats import beta as beta_dist
        p_ul95 = (1.0 - 0.05 ** (1.0 / nmc)) if hmrg == 0 else float(beta_dist.ppf(0.95, hmrg + 1, nmc - hmrg))
        gamma_ul95_exact = p_ul95 * wmax
        ratio_ul95_exact = gamma_ul95_exact / g0
        rec = {
            "env": ename, "m_g": mg, "m_over_mpert": mg / mp, "K_mean": Km,
            "n_mc_unstrat": nmc, "seed": seed, "n_cap_hits": hcap, "n_mrg_hits": hmrg,
            "Gamma_cap_rayleigh": gcap, "Gamma_cap_ref_M0_2M": m0["Gamma_cap"],
            "Gamma_cap_rel_diff": (gcap - m0["Gamma_cap"]) / m0["Gamma_cap"],
            "W_min": wmin, "W_max": wmax, "W_max_over_W_min": wmax / wmin,
            "Gamma_mrg": gmrg, "sigma_mrg": smrg, "mean_K_end": kend,
            "Gamma_M0_2M": g0,
            "p_ul95_clopper_pearson": p_ul95,
            "Gamma_ul95_exact_cp": gamma_ul95_exact,
            "ratio_ul95_exact_cp_to_M0": ratio_ul95_exact,
            "suppression_lower_bound_exact_cp": 1.0 / ratio_ul95_exact,
            "dt_s": dt,
        }
        rows_out.append(rec)
        print(
            f"  {ename:20s} m={mg:.2e} N={nmc:5d} hits={hmrg:2d} | W_max/W_min={wmax/wmin:.6f} | "
            f"Gcap_diff={100*rec['Gamma_cap_rel_diff']:+.2f}% | Exact CP 95% UL<{ratio_ul95_exact:.4f}xM0 (>{1/ratio_ul95_exact:.1f}x) | K={kend:.2f} ({dt:.1f}s)",
            flush=True,
        )
        out_path.write_text(json.dumps({"rows": rows_out, "elapsed_s": time.time() - t0}, indent=2))

    print(f"CONSTANT-WEIGHT CLOPPER-PEARSON VERIFICATION COMPLETE in {time.time() - t0:.1f} s", flush=True)


if __name__ == "__main__":
    main()
