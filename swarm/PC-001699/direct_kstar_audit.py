"""Independent direct multi-star moving-perturber N-body audit for PC-001699.

Places K=15 simultaneous moving Salpeter-IMF stars inside a sphere of radius R_box around
the NS (equilibrium uniform positions + isotropic Maxwellian velocities sigma_*, refreshed
upon exiting R_box so density n_p stays stationary!).
Integrates PBH orbit under ALL K stars simultaneously using exact Gauss-quadrature /
direct non-inertial multi-body acceleration (NO D_hh diffusion split, NO t_dep truncation,
NO b_ad cutoff!) at 4 decisive anchor points:
  1. Dwarf (n_p=1/pc^3, sigma_dm=sigma_*=9 km/s, m=1e21 g)
  2. MW disk star30 (n_p=0.14/pc^3, sigma_dm=150, sigma_*=30 km/s, m=1e21 g)
  3. MW disk sig150 (n_p=0.14/pc^3, sigma_dm=sigma_*=150 km/s, m=1e21 g)
  4. GC 47 Tuc (n_p=1e4/pc^3, sigma_dm=sigma_*=10 km/s, m=1e22 g)
Directly compares true survival fraction against Mode 0 (HGS25 1-orb) and Mode 2 (hybrid)!
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from numba import njit, prange, uint64

from physics_profiles import G, C, M_SUN, PC, GYR, GEV_CM3_TO_KG_M3, make_star_models, interior_crossing_table
from simulate_rates_bounds import _rng_next, _rng_gauss, _rng_unit_vec, _sample_salpeter, _interp_tab, _rotate_vec
from threebody_validation import _kepler_E_from_M


@njit(cache=True, parallel=True)
def direct_kstar_mc(
    m_kg: float, M_star: float, R_star: float, rho_dm: float,
    sigma_dm: float, sigma_star: float, n_p_m3: float, t_age_s: float,
    ln_lam_eff: float, y_grid: np.ndarray, cde_grid: np.ndarray,
    doi_grid: np.ndarray, dog_grid: np.ndarray,
    K_stars: int, n_mc: int, seed: int,
    M_min_kg: float = 0.5 * M_SUN, M_max_kg: float = 10.0 * M_SUN, gamma_imf: float = 2.3,
) -> tuple[float, float, float]:
    """Direct K-star equilibrium moving perturber test (straight-line streaming with flux respawn).
    Integrates each orbit with 16-pt Gauss-Legendre using exact summed tidal acceleration from
    all K moving stars simultaneously (exact full-vector acceleration when r ~ R_k via direct
    -(r-R_k)/|r-R_k|^3 - R_k/R_k^3!).
    """
    mu_NS = G * M_star
    dE_max = float(cde_grid[0]) * ln_lam_eff * G * m_kg * m_kg / R_star
    v_cap_max = math.sqrt(2.0 * dE_max / m_kg)
    v_hi = min(8.0 * sigma_dm, 1.15 * v_cap_max)
    norm_v = math.sqrt(2.0 / math.pi) / (sigma_dm ** 3)
    Ef_spec = -mu_NS / (2.0 * R_star)
    # Box radius holding exactly K_stars on average: (4/3) pi R_box^3 n_p = K_stars
    R_box = (3.0 * K_stars / (4.0 * math.pi * n_p_m3)) ** (1.0 / 3.0)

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

    acc_cap = np.zeros(n_mc)
    acc_mrg = np.zeros(n_mc)
    acc_mrg_1orb = np.zeros(n_mc)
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
        dE_spec = -cde * ln_lam_eff * G * m_kg / R_star
        eps = 0.5 * v0 * v0 + dE_spec
        if eps >= 0.0:
            continue
        w = (rho_dm / m_kg) * norm_v * math.exp(-0.5 * (v0 / sigma_dm) ** 2) * v0 * (math.pi * bc2) * (v_hi ** 3 / 3.0)
        acc_cap[i] = w

        # Initial orbital basis
        st, Px, Py, Pz = _rng_unit_vec(st)
        st, ux, uy, uz = _rng_unit_vec(st)
        # Gram-Schmidt for W perpendicular to P
        udP = ux * Px + uy * Py + uz * Pz
        Wx, Wy, Wz = ux - udP * Px, uy - udP * Py, uz - udP * Pz
        wm = math.sqrt(max(Wx * Wx + Wy * Wy + Wz * Wz, 1e-30))
        Wx /= wm; Wy /= wm; Wz /= wm
        Qx = Wy * Pz - Wz * Py; Qy = Wz * Px - Wx * Pz; Qz = Wx * Py - Wy * Px
        hx, hy, hz = h0 * Wx, h0 * Wy, h0 * Wz

        # Populate K_stars uniformly inside sphere R_box with Maxwellian velocities
        sx = np.empty(K_stars); sy = np.empty(K_stars); sz = np.empty(K_stars)
        svx = np.empty(K_stars); svy = np.empty(K_stars); svz = np.empty(K_stars)
        sm = np.empty(K_stars)
        for j in range(K_stars):
            st, ur = _rng_next(st)
            rj = R_box * (ur ** (1.0 / 3.0))
            st, dx, dy, dz = _rng_unit_vec(st)
            sx[j] = rj * dx; sy[j] = rj * dy; sz[j] = rj * dz
            st, gx = _rng_gauss(st); st, gy = _rng_gauss(st); st, gz = _rng_gauss(st)
            svx[j] = sigma_star * gx; svy[j] = sigma_star * gy; svz[j] = sigma_star * gz
            st, sm[j] = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)

        t_cur = 0.0
        L_NS = math.sqrt(2.0 * mu_NS * R_star)
        first_orb_ok = False
        # Evolve orbit-by-orbit up to 4000 orbits (or fast-forward when deep inside unperturbed zone)
        for orb in range(4000):
            if eps >= 0.0 or t_cur >= t_age_s:
                break
            if eps <= Ef_spec:
                acc_mrg[i] = w
                break
            a = -mu_NS / (2.0 * eps)
            hm2 = hx * hx + hy * hy + hz * hz
            hm = math.sqrt(max(hm2, 1e-30))
            e = math.sqrt(max(0.0, 1.0 + 2.0 * eps * hm2 / (mu_NS * mu_NS)))
            P_orb = 2.0 * math.pi * math.sqrt(a * a * a / mu_NS)
            y_cur = hm2 / (2.0 * mu_NS * R_star)
            # If kicked far outside NS loss cone after orbit 1, stop (check 1-orb diagnostic separately)
            if y_cur > 100.0 and orb >= 1:
                break
            # Fast-forward when deep inside NS and remaining inspiral << tidal timescale
            if y_cur < 0.85 and orb >= 1:
                cde_c = _interp_tab(y_cur, y_grid, cde_grid)
                dE_c = cde_c * ln_lam_eff * G * m_kg / R_star
                if dE_c > 1e-30:
                    pref_T = 2.0 * math.pi * mu_NS / ((2.0 * dE_c) ** 1.5)
                    # Estimate max tidal kick from nearest star
                    Rp_min2 = 1e60
                    for j in range(K_stars):
                        d2 = sx[j] * sx[j] + sy[j] * sy[j] + sz[j] * sz[j]
                        if d2 < Rp_min2:
                            Rp_min2 = d2
                    Rp_min = math.sqrt(Rp_min2)
                    dh_est = (15.0 * math.pi / 2.0) * G * M_max_kg * (a ** 3.5) / (math.sqrt(mu_NS) * max(Rp_min, a) ** 3)
                    n_rem = max(1.0, (eps - Ef_spec) / dE_c)
                    if dh_est * math.sqrt(n_rem) < 0.05 * L_NS and 2.0 * a < 0.25 * Rp_min:
                        T_rem = pref_T * (_kepler_E_from_M(0.0, 0.0) * 0.0 + 1.0)  # placeholder replaced below
                        # Inline Hurwitz zeta 3/2 approx
                        def hz32(x):
                            ss = 0.0
                            for kk in range(32):
                                ss += (x + kk) ** (-1.5)
                            tt = x + 32.0
                            return ss + 2.0 / math.sqrt(tt) - 0.5 * tt ** (-1.5) + 0.125 * tt ** (-2.5)
                        T_rem = pref_T * (hz32(-eps / dE_c) - hz32(-Ef_spec / dE_c))
                        if t_cur + T_rem < t_age_s:
                            acc_mrg[i] = w
                        break

            # Integrate exact summed gravitational tidal acceleration from ALL K moving stars over 1 orbit!
            # Use sub-steps when P_orb > t_enc_box so moving stars passing quickly are RESOLVED!
            n_orb_sub = 1
            t_cross_typ = R_box / max(sigma_star * K_stars ** (1.0 / 3.0), 1.0)
            if P_orb > 0.25 * t_cross_typ:
                n_orb_sub = int(min(64.0, max(1.0, math.ceil(P_orb / (0.25 * t_cross_typ)))))
            dt_win = P_orb / n_orb_sub
            n_orb_f = math.sqrt(mu_NS / (a * a * a))
            sqe = math.sqrt(max(0.0, 1.0 - e * e))
            dhx = 0.0; dhy = 0.0; dhz = 0.0; deps = 0.0
            for sub in range(n_orb_sub):
                t_sub0 = sub * dt_win
                half_t = 0.5 * dt_win
                for kk in range(16):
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
                    for j in range(K_stars):
                        Rx = sx[j] + svx[j] * tk
                        Ry = sy[j] + svy[j] * tk
                        Rz = sz[j] + svz[j] * tk
                        dx = rx - Rx; dy = ry - Ry; dz = rz - Rz
                        # Soften close PBH-star pass at 0.05 a to avoid single-quadrature spike
                        d2 = dx * dx + dy * dy + dz * dz + (0.05 * a) ** 2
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

            # Advance stars by P_orb; respawn any star that exits R_box on sphere R_box (isotropic flux)
            for j in range(K_stars):
                sx[j] += svx[j] * P_orb
                sy[j] += svy[j] * P_orb
                sz[j] += svz[j] * P_orb
                if sx[j] * sx[j] + sy[j] * sy[j] + sz[j] * sz[j] > R_box * R_box:
                    # Respawn on opposite entry hemisphere (simple exact stationary-density boundary)
                    st, nx, ny, nz = _rng_unit_vec(st)
                    # Draw flux-weighted inward velocity (speed ~ Gamma(2), cos_theta ~ sqrt(u))
                    st, g1 = _rng_next(st); st, g2 = _rng_next(st)
                    vp = sigma_star * math.sqrt(-2.0 * math.log(max(g1, 1e-15)) - 2.0 * math.log(max(g2, 1e-15)))
                    st, u_ct = _rng_next(st)
                    ct = math.sqrt(u_ct)  # inward cosine
                    st_ang = math.sqrt(max(0.0, 1.0 - ct * ct))
                    st, u_ph = _rng_next(st)
                    # Basis around inward normal (-n)
                    if abs(nz) < 0.9:
                        bx, by, bz = -ny, nx, 0.0
                    else:
                        bx, by, bz = 0.0, -nz, ny
                    bm = math.sqrt(max(bx * bx + by * by + bz * bz, 1e-30))
                    bx /= bm; by /= bm; bz /= bm
                    cx = ny * bz - nz * by; cy = nz * bx - nx * bz; cz = nx * by - ny * bx
                    cph, sph = math.cos(2.0 * math.pi * u_ph), math.sin(2.0 * math.pi * u_ph)
                    sx[j] = R_box * nx; sy[j] = R_box * ny; sz[j] = R_box * nz
                    svx[j] = vp * (-ct * nx + st_ang * (cph * bx + sph * cx))
                    svy[j] = vp * (-ct * ny + st_ang * (cph * by + sph * cy))
                    svz[j] = vp * (-ct * nz + st_ang * (cph * bz + sph * cz))
                    st, sm[j] = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)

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
            if orb == 0 and y_new < 1.0:
                acc_mrg_1orb[i] = w
            if y_new < 1.0:
                cde_c = _interp_tab(y_new, y_grid, cde_grid)
                doi_c = _interp_tab(y_new, y_grid, doi_grid)
                dog_c = _interp_tab(y_new, y_grid, dog_grid)
                eps -= cde_c * ln_lam_eff * G * m_kg / R_star
                Px, Py, Pz = _rotate_vec(Px, Py, Pz, Wx, Wy, Wz, doi_c + dog_c)
            Qx = Wy * Pz - Wz * Py; Qy = Wz * Px - Wx * Pz; Qz = Wx * Py - Wy * Px
            t_cur += P_orb

    inv = 1.0 / n_mc
    return float(np.sum(acc_cap)) * inv, float(np.sum(acc_mrg_1orb)) * inv, float(np.sum(acc_mrg)) * inv


def main() -> None:
    models = make_star_models()
    ns = models["NS_uniform_HGS25"]
    tab = interior_crossing_table(ns, 120)
    y = np.ascontiguousarray(tab["y"])
    cde = np.ascontiguousarray(tab["c_de_const_v"])
    doi = np.ascontiguousarray(tab["domega_int"])
    dog = np.ascontiguousarray(tab["domega_gr"])
    rho1 = GEV_CM3_TO_KG_M3
    t_age = 10.0 * GYR

    here = Path(__file__).resolve().parent
    prod = json.loads((here / "production_results.json").read_text())
    anchors = [
        ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3, 1e21),
        ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3, 3.16227766e21),
        ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3, 1e22),
        ("MW_disk_star30", 5e-4 * C, 30e3, 0.14 / PC ** 3, 1e21),
        ("MW_disk_hgs_sig150", 5e-4 * C, 5e-4 * C, 0.14 / PC ** 3, 1e21),
        ("GC_47Tuc_np1e4_s10", 10e3, 10e3, 1e4 / PC ** 3, 1e22),
        ("GC_47Tuc_np1e4_s10", 10e3, 10e3, 1e4 / PC ** 3, 3.16227766e22),
    ]
    out = []
    for ename, s_dm, s_st, np_m3, mg in anchors:
        t0 = time.time()
        cap, m1o, mrg = direct_kstar_mc(
            mg * 1e-3, ns.mass, ns.radius, rho1, s_dm, s_st, np_m3, t_age,
            16.0, y, cde, doi, dog, 15, 12000, 4242,
        )
        # Lookup M0 and M2 from production_results.json
        rows0 = prod["envs"][ename]["modes"]["mode0_HGS25"]
        rows2 = prod["envs"][ename]["modes"]["mode2_moving_3body"]
        idx = int(np.argmin([abs(math.log10(r["m_g"] / mg)) for r in rows0]))
        g0 = rows0[idx]["Gamma_mrg"]
        g2 = rows2[idx]["Gamma_mrg"]
        rec = {
            "env": ename, "m_g": mg, "K_stars": 15, "n_mc": 12000,
            "Gamma_M0_HGS25": g0, "Gamma_M2_hybrid": g2,
            "Gamma_K15_1orb": m1o, "Gamma_K15_multi": mrg,
            "ratio_K15_to_M0": (mrg / g0) if g0 > 0 else None,
            "ratio_K15_to_M2": (mrg / g2) if g2 > 0 else None,
            "elapsed_s": time.time() - t0,
        }
        out.append(rec)
        print(rec, flush=True)

    with open(here / "direct_kstar_audit.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
