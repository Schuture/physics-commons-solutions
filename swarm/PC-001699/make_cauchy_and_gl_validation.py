"""Verify the mass-spectrum adaptation of the Ali-Haimoud, Kovetz & Kamionkowski (2017,
arXiv:1709.06576, Eqs. 16-20 & Appendix) 2D isotropic Cauchy-Levy static tidal-torque
distribution for a homogeneous 3D Poisson field of stars, AND validate GL16 moving-perturber
integration against pure DOPRI5 3-body ODE across adiabatic, resonant, and impulsive regimes.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from numba import njit, prange, uint64

from physics_profiles import G, C, M_SUN, PC, AU, YR, GYR, GEV_CM3_TO_KG_M3, C_HGS25_DE, make_star_models, interior_crossing_table
from threebody_validation import _kepler_propagate_from_state, _kepler_E_from_M, integrate_3body_segment, _inner_kepler_pass_and_kick


def verify_2d_cauchy_theorem() -> dict:
    """Mass-spectrum adaptation of Ali-Haimoud, Kovetz & Kamionkowski (2017, arXiv:1709.06576,
    Eqs. 16-20 & Appendix) for an e -> 1 orbit in a static 3D Poisson field of stars:
      S = sum_j (M_j / R_j^3) * (-n_jx n_jz, n_jx n_jy)
    Characteristic function: Phi(k) = exp(-gamma_C * |k|)
      with gamma_C = (4 pi / 9) * n_p * <M_p>
      (for equal masses, matches AKK17 Eq. 20 j_X = 0.5 X = (2 pi / 3) n x^3 after
       dividing out their prefactor 1.5 x^3; extends linearly in M_p to a mass spectrum).
    CDF: P(|S| < S_0) = 1 - 1 / sqrt(1 + (S_0 / gamma_C)^2)
    For m << m_pert: P(|dL| < L_1) ~ 0.5 * (L_1 / (Lambda_0 * gamma_C))^2 ~ m^7 / (n_p <M_p>)^2
    (vs Holst+2025 1-star Eq. 30 scaling m^(7/2) / (n_p M_min)).

    Verifies this mass-spectrum CDF directly against K=200 Poisson field MC draws.
    """
    rng = np.random.default_rng(20261225)
    n_p = 1.0  # pc^-3
    m_min, m_max, gam = 0.5, 10.0, 2.3
    p1 = 1.0 - gam; p2 = 2.0 - gam
    mp_mean = ((gam - 1.0) / (m_min ** p1 - m_max ** p1)) * (m_max ** p2 - m_min ** p2) / p2
    gamma_C = (4.0 * math.pi / 9.0) * n_p * mp_mean

    K = 200
    R_box = (3.0 * K / (4.0 * math.pi * n_p)) ** (1.0 / 3.0)
    n_trials = 60000
    S_mag = np.empty(n_trials)
    S1_mag = np.empty(n_trials)  # nearest star only (HGS25!)
    # Process in chunks to keep RAM tiny
    chunk = 5000
    for start in range(0, n_trials, chunk):
        m_c = min(chunk, n_trials - start)
        r = R_box * rng.random((m_c, K)) ** (1.0 / 3.0)
        cz = 2.0 * rng.random((m_c, K)) - 1.0
        sz = np.sqrt(1.0 - cz * cz)
        phi = 2.0 * math.pi * rng.random((m_c, K))
        nx = sz * np.cos(phi); ny = sz * np.sin(phi); nz = cz
        mp = (m_min ** p1 + rng.random((m_c, K)) * (m_max ** p1 - m_min ** p1)) ** (1.0 / p1)
        fac = mp / (r ** 3)
        sy = np.sum(-fac * nx * nz, axis=1)
        sz_v = np.sum(fac * nx * ny, axis=1)
        S_mag[start:start + m_c] = np.sqrt(sy * sy + sz_v * sz_v)
        # Nearest star only
        idx_min = np.argmin(r, axis=1)
        rows = np.arange(m_c)
        f1 = fac[rows, idx_min]
        nx1 = nx[rows, idx_min]; ny1 = ny[rows, idx_min]; nz1 = nz[rows, idx_min]
        S1_mag[start:start + m_c] = f1 * np.sqrt((nx1 * nz1) ** 2 + (nx1 * ny1) ** 2)

    # Compare CDF P(|S| < S_0) against exact 2D Cauchy theorem!
    u_grid = [0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]
    rows_out = []
    for u in u_grid:
        s0 = u * gamma_C
        p_exact = 1.0 - 1.0 / math.sqrt(1.0 + u * u)
        p_mc = float(np.mean(S_mag < s0))
        p_1star = float(np.mean(S1_mag < s0))
        se = math.sqrt(max(p_mc * (1.0 - p_mc), 1e-12) / n_trials)
        rows_out.append({
            "S0_over_gammaC": u,
            "P_exact_Cauchy2D": p_exact,
            "P_MC_K200": p_mc,
            "MC_se": se,
            "rel_err": (p_mc - p_exact) / p_exact,
            "P_1star_HGS25": p_1star,
            "ratio_K200_to_1star": p_mc / max(p_1star, 1e-12),
        })
    print("=== AKK17 (2017) 2D Cauchy Static Tidal Field Adaptation Check (K=200 vs Analytic) ===", flush=True)
    for row in rows_out:
        print(f"  u={row['S0_over_gammaC']:4.2f} | exact={row['P_exact_Cauchy2D']:.5f} | K200={row['P_MC_K200']:.5f}±{row['MC_se']:.5f} (rel={row['rel_err']:+.3f}) | 1star={row['P_1star_HGS25']:.5f} | K200/1star={row['ratio_K200_to_1star']:.3f}", flush=True)

    # Exact closed-form Gamma_pert^Cauchy2D formula for m << m_pert (uniform NS, e->1, dE = C_HGS25 * lnL * G m^2 / R):
    #   Lambda_0 = 15 pi * G^(1/2) * m * a1^(7/2) / M^(1/2),  a1 = M R / (4 C_HGS25 lnL m)
    #   L1 = m * sqrt(2 G M R * y)  =>  average <L1^2> over y in [0,1] = 0.5 * 2 G M R m^2 = G M R m^2
    #   P(|dL|<L1) ~ 0.5 * L1^2 / (Lambda_0 * gamma_C)^2
    #   Multiply by Gamma_plat (Eq. 53) and <y> = 1/2:
    #   Wait: check the factor carefully! At fixed v0, b0:
    #     Gamma_Cauchy2D = Gamma_plat * 0.25 * (2 G M R m^2) / (Lambda_0 * gamma_C)^2
    #     (Wait: check v0 dependence: a1 depends slightly on v0 via E1 = E0 - dE, so at v0 << v_cap exact coeff is 0.5 * 2 G M R m^2 * 0.5 = 0.5 GMR m^2! Wait: <y>_u = 1/2 gives 0.5 * (L_NS^2 / 2) = 0.25 L_NS^2.)
    M_ns = 1.52 * M_SUN; R_ns = 11.6e3; rho1 = GEV_CM3_TO_KG_M3
    sig_dw = 3e-5 * C; np_dw = 1.0 / PC ** 3
    lnL = 16.0
    m_kg = 1.0e18  # 1e21 g
    dE = C_HGS25_DE * lnL * G * m_kg ** 2 / R_ns
    a1 = G * M_ns * m_kg / (2.0 * dE)
    Lam0 = 15.0 * math.pi * math.sqrt(G) * m_kg * a1 ** 3.5 / math.sqrt(M_ns)
    gamC_si = (4.0 * math.pi / 9.0) * np_dw * (mp_mean * M_SUN)
    g_plat = math.sqrt(8.0 * math.pi) * C_HGS25_DE * lnL * G ** 2 * M_ns * rho1 / sig_dw ** 3
    # Exact integral over y in [0,1] of [1 - 1/sqrt(1 + y * q^2)] where q = L_NS / (Lam0 * gamC_si):
    # int_0^1 (1 - (1 + q^2 y)^(-1/2)) dy = 1 - (2/q^2)*(sqrt(1 + q^2) - 1)
    q_val = (m_kg * math.sqrt(2.0 * G * M_ns * R_ns)) / (Lam0 * gamC_si)
    p_avg = 1.0 - (2.0 / (q_val * q_val)) * (math.sqrt(1.0 + q_val * q_val) - 1.0)
    # Critical mass where q = 1 (exact 2D-Cauchy turnover!)
    m_crit_c2d_g = 1e3 * m_kg * (1.0 / q_val) ** (2.0 / 7.0)
    print(f"Dwarf m=1e21g (flat Eq.52): q={q_val:.4f}, P_avg={p_avg:.4e}, Gamma_Cauchy2D={g_plat*p_avg:.4e}, m_crit(q=1)={m_crit_c2d_g:.3e} g", flush=True)
    return {
        "mp_mean_Msun": mp_mean,
        "gamma_C_pc3_Msun": gamma_C,
        "cdf_comparison": rows_out,
        "dwarf_1e21g_q": q_val,
        "dwarf_1e21g_P_avg": p_avg,
        "dwarf_1e21g_Gamma_Cauchy2D": g_plat * p_avg,
        "dwarf_m_crit_Cauchy2D_g": m_crit_c2d_g,
    }


def verify_gl16_vs_dopri5() -> dict:
    """Directly compare our GL16 Gauss-Legendre orbital kick against pure DOPRI5 3-body ODE
    across adiabatic (P/t_enc=0.2), resonant (1.0), and impulsive (10.0) moving perturbers.
    """
    models = make_star_models()
    ns = models["NS_uniform_HGS25"]
    tab = interior_crossing_table(ns, 120)
    y_g = np.ascontiguousarray(tab["y"])
    cde_g = np.ascontiguousarray(tab["c_de_const_v"])
    doi_g = np.ascontiguousarray(tab["domega_int"])
    dog_g = np.ascontiguousarray(tab["domega_gr"])
    M = ns.mass; R = ns.radius; mu_NS = G * M
    m_kg = 1e19  # 1e22 g
    dE = float(cde_g[0]) * 16.0 * G * m_kg / R
    a = mu_NS / (2.0 * dE)
    P_orb = 2.0 * math.pi * math.sqrt(a ** 3 / mu_NS)
    r_p = 0.5 * R; e = 1.0 - r_p / a; r_apo = a * (1.0 + e)
    v_circ = math.sqrt(mu_NS / a)
    Mp = 1.0 * M_SUN; mu_tot = mu_NS + G * Mp

    gl_x = np.polynomial.legendre.leggauss(16)[0]
    gl_w = np.polynomial.legendre.leggauss(16)[1]
    rng = np.random.default_rng(77)

    out = []
    for bp_rapo, p_over_t, n_sub, label in [
        (10.0, 0.2, 1, "adiabatic_10rapo"),
        (10.0, 1.0, 4, "resonant_10rapo"),
        (10.0, 10.0, 40, "impulsive_10rapo"),
        (4.0, 1.0, 4, "near_4rapo"),
    ]:
        b_p = bp_rapo * r_apo
        t_enc = P_orb / p_over_t
        v_p = b_p / t_enc
        rel_errs = []
        n_s = 12
        for _ in range(n_s):
            vh = rng.normal(size=3); vh /= np.linalg.norm(vh)
            ref = np.array([0., 0., 1.]) if abs(vh[2]) < 0.9 else np.array([1., 0., 0.])
            u = np.cross(vh, ref); u /= np.linalg.norm(u); w = np.cross(vh, u)
            ang = rng.uniform(0, 2 * math.pi)
            bh = u * math.cos(ang) + w * math.sin(ang)
            # Start perturber at t=-0.5*P_orb relative to closest approach at t=+0.5*P_orb (mid-orbit)
            Rpx0, Rpy0, Rpz0 = b_p * bh - (0.5 * P_orb) * v_p * vh
            Rvx0, Rvy0, Rvz0 = v_p * vh
            # PBH starts at apocenter (-a(1+e), 0, 0), v=(0, -v_apo, 0)
            v_apo = math.sqrt(mu_NS * (1.0 - e) / r_apo)
            r0 = np.array([-r_apo, 0.0, 0.0])
            v0 = np.array([0.0, -v_apo, 0.0])
            h0 = np.cross(r0, v0)
            # 1) Pure DOPRI5 3-body ODE over 1 full orbit (with straight-line perturber matching kstar_production)
            r_match = min(0.05 * a, 0.05 * b_p)
            r1 = integrate_3body_segment(r0[0], r0[1], r0[2], v0[0], v0[1], v0[2],
                                        Rpx0, Rpy0, Rpz0, Rvx0, Rvy0, Rvz0,
                                        0.0, P_orb, mu_NS, G * Mp, mu_tot,
                                        1e-10, 1e-10 * r_apo, 1e-10 * v_circ, False, True, r_match, R * 10.0, 200000)
            t1 = r1[6]
            if r1[7] == 1:
                ri = _inner_kepler_pass_and_kick(r1[0], r1[1], r1[2], r1[3], r1[4], r1[5], mu_NS, R, m_kg, 16.0, y_g, cde_g, doi_g, dog_g, False, False)
                t2 = t1 + ri[6]
                rf = integrate_3body_segment(ri[0], ri[1], ri[2], ri[3], ri[4], ri[5],
                                            Rpx0 + Rvx0 * t2, Rpy0 + Rvy0 * t2, Rpz0 + Rvz0 * t2, Rvx0, Rvy0, Rvz0,
                                            t2, P_orb, mu_NS, G * Mp, mu_tot,
                                            1e-10, 1e-10 * r_apo, 1e-10 * v_circ, False, True, 0.0, R * 10.0, 200000)
                dh_3b = np.cross(rf[:3], rf[3:6]) - h0
            else:
                dh_3b = np.cross(r1[:3], r1[3:6]) - h0

            # 2) GL16 sub-divided integral (identical to kstar_production.py!)
            dt_win = P_orb / n_sub
            n_f = math.sqrt(mu_NS / a ** 3)
            sqe = math.sqrt(1.0 - e * e)
            dh_gl = np.zeros(3)
            soft2 = (0.05 * a) ** 2
            for sub in range(n_sub):
                ts0 = sub * dt_win; ht = 0.5 * dt_win
                for kk in range(16):
                    tk = ts0 + ht * (gl_x[kk] + 1.0)
                    wk = ht * gl_w[kk]
                    Ek = _kepler_E_from_M(math.pi + n_f * tk, e)
                    rk_v = np.array([a * (math.cos(Ek) - e), a * sqe * math.sin(Ek), 0.0])
                    Rk_v = np.array([Rpx0 + Rvx0 * tk, Rpy0 + Rvy0 * tk, Rpz0 + Rvz0 * tk])
                    d = rk_v - Rk_v
                    d3 = (np.dot(d, d) + soft2) ** 1.5
                    R3 = (np.dot(Rk_v, Rk_v) + 1e6) ** 1.5
                    acc = -G * Mp * (d / d3 + Rk_v / R3)
                    dh_gl += wk * np.cross(rk_v, acc)
            rel_errs.append(float(np.linalg.norm(dh_gl - dh_3b) / max(np.linalg.norm(dh_3b), 1e-30)))
        rec = {
            "label": label, "bp_over_rapo": bp_rapo, "P_over_tenc": p_over_t, "n_sub": n_sub,
            "median_rel_dh_err": float(np.median(rel_errs)), "max_rel_dh_err": float(np.max(rel_errs)),
        }
        out.append(rec)
        print(rec, flush=True)
    return out


def main() -> None:
    t0 = time.time()
    c2d = verify_2d_cauchy_theorem()
    glv = verify_gl16_vs_dopri5()
    out_dir = Path(__file__).resolve().parent
    with open(out_dir / "cauchy_and_gl_validation.json", "w") as f:
        json.dump({"cauchy_2d_theorem": c2d, "gl16_vs_dopri5": glv, "elapsed_s": time.time() - t0}, f, indent=2)
    print(f"Done in {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
