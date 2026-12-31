#!/usr/bin/env python3
"""Module 4: Late dynamical GW capture R_L2(z) and 3-body binary formation R_L3(z)
in Press-Schechter and Sheth-Tormen + NFW evolving mixed PBH+CDM halos (z in [0, 30]).

Checks:
  1. Adiabatic-only halos (M in [1e4, 1e15] Msun, matching 2512.12227 halo range) vs
     adiabatic + PBH isocurvature + initial clustering halos (down to M_2 = 2m/f_eff).
  2. Exact Peters hyperbolic GW capture cross-section (170 pi / 3 -> b_max = (340 pi eta / 3)^(1/7);
     also compared with the 19 pi / 3 factor printed in 2404.08416 Eq. 88).
  3. Exact causal delay-time integral over formation redshift z_f >= z for R_L3(z).
  4. Inner NFW cusp regularization check for R_L3 (r_min/r_s sensitivity & relaxation-core cap).
  5. Formation-redshift microhalo concentration sensitivity (DM14 vs c_iso = min(10^3, max(c_DM14, 3.5(1+z_f)))),
     written reproducibly to late_captures_zf_boost.csv.
  6. Exact mixed PBH+CDM scaling: rho_PBH = f_PBH * (Om_DM/Om_M) * rho_env, v_disp set by rho_env.
"""
import argparse
import csv
import json
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cosmology_hmf import (
    G, c, Msun, Gpc, yr, Gyr, km_s, z_eq, delta_c_PS,
    rho_M0, rho_DM0, f_DM_frac,
    cosmic_time_s, H_of_z, hmf_dn_dlnM, nfw_shells,
    nfw_concentration_dm14, sigma2_xi_tophat_exact,
)


def avg_vsigma_L2(m1_Msun, m2_Msun, sigma_v_ms, use_exact_85pi=True):
    """Thermally averaged GW 2-body capture rate <v_rel sigma_2> [m^3/s]."""
    m1 = m1_Msun * Msun
    m2 = m2_Msun * Msun
    M = m1 + m2
    eta = m1 * m2 / (M * M)
    fac = (340.0 * np.pi * eta / 3.0) if use_exact_85pi else (19.0 * np.pi * eta / 3.0)
    sv = np.clip(sigma_v_ms, 1.0, c)
    return 2.0 * np.sqrt(np.pi) * (fac ** (2.0 / 7.0)) * (G ** 2) * (M ** 2) / ((c ** (10.0 / 7.0)) * (sv ** (11.0 / 7.0)))


def F_kappa_2404(kappa, gam):
    """2404.08416 Eq. (100) dimensionless integral for late 3-body binary formation."""
    return (kappa ** (-4.0 + 4.0 * gam / 7.0)) * (
        6.0 * np.sqrt(np.pi) / (7.0 - gam)
        + 72.0 / (63.0 - 8.0 * gam) * (kappa ** -0.5)
        + 15.0 * np.sqrt(np.pi) / (70.0 - 8.0 * gam) * (kappa ** -1.0)
        + 22.0 / (77.0 - 8.0 * gam) * (kappa ** -1.5)
    )


def dRL3_rate_density_local(m_Msun, rho_pbh_phys, sigma_v_ms, dt_delay_s, gam=1.0, kappa_min=5.0):
    """Local merger rate per unit physical volume [m^-3 s^-1] at delay time dt_delay_s."""
    m = m_Msun * Msun
    M = 2.0 * m
    eta = 0.25
    sv = np.clip(sigma_v_ms, 1.0, c)
    xi_t = 1360.0 * eta * (sv ** 8) * dt_delay_s / (3.0 * (c ** 5) * G * M)
    F_k = F_kappa_2404((m / (2.0 * eta * M)) * kappa_min, gam)
    pref = (7.0 * np.pi / 24.0) * (G ** 5) * (M ** 3) * (rho_pbh_phys ** 3) / (eta * m * (sv ** 9))
    R_cum = pref * (xi_t ** (gam / 7.0)) * F_k
    return (gam / (7.0 * max(dt_delay_s, 1.0))) * R_cum


def halo_RL2_and_RL3_kernel(
    M_Msun, z, f_pbh, m_pbh_Msun, n_shells=10, r_min_frac=1e-3,
    gam_L3=1.0, apply_core_cap=True, use_exact_85pi=True, c_override=None,
):
    """Per-halo physical merger rate R_L2,halo(M, z) [s^-1] and cumulative R_L3,halo(M, z) [s^-1]."""
    f_eff = f_pbh * f_DM_frac
    N_pbh_halo = M_Msun * f_eff / m_pbh_Msun
    if N_pbh_halo < 2.0:
        return 0.0, 0.0, 0.0

    sh = nfw_shells(M_Msun, z, n_shells=n_shells, c_override=c_override, r_min_frac=r_min_frac)
    rho_env = sh["rho_env"]
    rho_pbh = f_eff * rho_env
    v_disp = sh["v_disp"]
    r_edges = sh["r_edges"]
    V_shell = (4.0 * np.pi / 3.0) * (r_edges[1:] ** 3 - r_edges[:-1] ** 3)
    t_z = float(cosmic_time_s(z))

    if apply_core_cap:
        lnL = np.log(max(2.0, N_pbh_halo))
        t_r = 0.065 * (v_disp ** 3) / np.maximum(G ** 2 * (m_pbh_Msun * Msun) * rho_pbh * lnL, 1e-40)
        rho_pbh_L3 = np.where(t_r < t_z / 18.0, rho_pbh * (t_r / (t_z / 18.0)) ** 0.5, rho_pbh)
    else:
        rho_pbh_L3 = rho_pbh

    n_pbh = rho_pbh / (m_pbh_Msun * Msun)
    vsig = avg_vsigma_L2(m_pbh_Msun, m_pbh_Msun, v_disp, use_exact_85pi=use_exact_85pi)
    R_L2_halo = float(np.sum(0.5 * (n_pbh ** 2) * vsig * V_shell))

    if N_pbh_halo < 3.0:
        return R_L2_halo, 0.0, 0.0
    R_L3_local_cum = dRL3_rate_density_local(m_pbh_Msun, rho_pbh_L3, v_disp, t_z, gam=gam_L3) * (7.0 * t_z / gam_L3)
    R_L3_halo_cum = float(np.sum(0.5 * R_L3_local_cum * V_shell))
    W_L3_halo = R_L3_halo_cum / (t_z ** (gam_L3 / 7.0))
    return R_L2_halo, R_L3_halo_cum, W_L3_halo


def compute_late_rates_vs_z(
    z_grid, f_pbh, m_pbh_Msun=30.0, xi_c=0.0, alpha=1.5,
    hmf_model="PS", include_iso=True, n_M=50, n_shells=10,
    r_min_frac=1e-3, gam_L3=1.0, apply_core_cap=True, M_min_override=None,
):
    """Computes comoving R_L2(z), R_L3(z) (both instantaneous eq. 99 and exact z_f integral)."""
    f_eff = f_pbh * f_DM_frac
    M_min = (2.0 * m_pbh_Msun / f_eff) if (include_iso and M_min_override is None) else (1e4 if M_min_override is None else M_min_override)
    M_max = 1e15
    if M_min >= M_max:
        zeros = np.zeros_like(z_grid, dtype=float)
        return zeros, zeros, zeros, zeros

    lnM = np.linspace(np.log(M_min), np.log(M_max), n_M)
    Ms = np.exp(lnM)
    dlnM = lnM[1] - lnM[0]
    wM = np.full(n_M, dlnM); wM[0] *= 0.5; wM[-1] *= 0.5

    z_f_grid = np.unique(np.concatenate([z_grid, np.geomspace(0.05, 100.0, 28)]))
    z_f_grid = np.sort(z_f_grid)
    t_f_grid = cosmic_time_s(z_f_grid)

    R_L2_zf = np.zeros_like(z_f_grid)
    R_L3_inst_zf = np.zeros_like(z_f_grid)
    W_L3_zf = np.zeros_like(z_f_grid)
    delta_eff_L2_zf = np.zeros_like(z_f_grid)

    R_L2_1 = 0.5 * avg_vsigma_L2(m_pbh_Msun, m_pbh_Msun, km_s) * ((f_pbh * rho_DM0 / (m_pbh_Msun * Msun)) ** 2) * (Gpc ** 3) * yr

    for iz, zf in enumerate(z_f_grid):
        dn = hmf_dn_dlnM(Ms, zf, f_pbh, m_pbh_Msun, xi_c=xi_c, alpha=alpha,
                         model=hmf_model, include_ad=True, include_iso=include_iso)
        rl2_sum = 0.0
        rl3_sum = 0.0
        wl3_sum = 0.0
        for im, Mv in enumerate(Ms):
            if dn[im] <= 1e-120:
                continue
            r2h, r3h, w3h = halo_RL2_and_RL3_kernel(
                Mv, zf, f_pbh, m_pbh_Msun, n_shells=n_shells,
                r_min_frac=r_min_frac, gam_L3=gam_L3, apply_core_cap=apply_core_cap,
            )
            wt = wM[im] * dn[im] * (Gpc ** 3) * yr
            rl2_sum += wt * r2h
            rl3_sum += wt * r3h
            wl3_sum += wt * w3h
        R_L2_zf[iz] = rl2_sum
        R_L3_inst_zf[iz] = rl3_sum
        W_L3_zf[iz] = wl3_sum
        delta_eff_L2_zf[iz] = rl2_sum / max(R_L2_1, 1e-40)

    p = gam_L3 / 7.0
    R_L3_causal_zf = np.zeros_like(z_f_grid)
    t_asc = t_f_grid[::-1]
    W_asc = W_L3_zf[::-1]
    for it in range(1, len(t_asc)):
        t_cur = t_asc[it]
        tot = 0.0
        for j in range(it):
            ta, tb = t_asc[j], t_asc[j + 1]
            ua, ub = max(t_cur - ta, 0.0), max(t_cur - tb, 0.0)
            W_mid = 0.5 * (W_asc[j] + W_asc[j + 1])
            tot += W_mid * (ua ** p - ub ** p)
        R_L3_causal_zf[len(t_asc) - 1 - it] = tot

    R_L2 = np.array([R_L2_zf[np.argmin(np.abs(z_f_grid - zv))] for zv in z_grid])
    R_L3_inst = np.array([R_L3_inst_zf[np.argmin(np.abs(z_f_grid - zv))] for zv in z_grid])
    R_L3_causal = np.array([R_L3_causal_zf[np.argmin(np.abs(z_f_grid - zv))] for zv in z_grid])
    d_eff = np.array([delta_eff_L2_zf[np.argmin(np.abs(z_f_grid - zv))] for zv in z_grid])
    return R_L2, R_L3_causal, R_L3_inst, d_eff


def compute_zf_concentration_boost(out_dir, m_pbh_Msun=30.0, alpha=1.5, n_M=44, n_shells=10):
    """Compares z=0 R_L2 under DM14 concentration vs formation-redshift microhalo concentration
    c_iso(M) = min(10^3, max(c_DM14(M, 0), 3.5 * (1 + z_f(M)))), writing late_captures_zf_boost.csv.
    """
    rows = []
    for xi_c in [0.0, 1e-6, 1e-5, 1e-2, 1.0, 1e2]:
        for f_pbh in [1e-3, 1e-2, 1e-1, 1.0]:
            f_eff = f_pbh * f_DM_frac
            M_min = 2.0 * m_pbh_Msun / f_eff
            M_max = 1e15
            lnM = np.linspace(np.log(M_min), np.log(M_max), n_M)
            Ms = np.exp(lnM)
            dlnM = lnM[1] - lnM[0]
            wM = np.full(n_M, dlnM); wM[0] *= 0.5; wM[-1] *= 0.5
            dn = hmf_dn_dlnM(Ms, 0.0, f_pbh, m_pbh_Msun, xi_c=xi_c, alpha=alpha,
                             model="PS", include_ad=True, include_iso=True)
            rl2_dm, rl2_zf, rl3_zf = 0.0, 0.0, 0.0
            for im, Mv in enumerate(Ms):
                if dn[im] <= 1e-120:
                    continue
                wt = wM[im] * dn[im] * (Gpc ** 3) * yr
                r2_dm, _, _ = halo_RL2_and_RL3_kernel(Mv, 0.0, f_pbh, m_pbh_Msun, n_shells=n_shells)
                rl2_dm += wt * r2_dm
                # Formation redshift z_f of isocurvature halo: sigma_iso(M, z_f) = delta_c
                N_pbh = Mv * f_eff / m_pbh_Msun
                R_m = (3.0 * Mv * Msun / (4.0 * np.pi * rho_M0)) ** (1.0 / 3.0)
                delta_H = f_eff * np.sqrt(1.0 / max(N_pbh, 1e-30) + sigma2_xi_tophat_exact(R_m, xi_c, alpha))
                one_p_zf = max(1.0, (1.0 + z_eq) * delta_H / delta_c_PS)
                c_dm = float(nfw_concentration_dm14(Mv, 0.0))
                c_iso = min(1e3, max(c_dm, 3.5 * one_p_zf))
                r2_zf, r3_zf, _ = halo_RL2_and_RL3_kernel(Mv, 0.0, f_pbh, m_pbh_Msun, n_shells=n_shells, c_override=c_iso)
                rl2_zf += wt * r2_zf
                rl3_zf += wt * r3_zf
            rows.append({
                "xi_c": xi_c, "f_pbh": f_pbh,
                "R_L2_DM14": rl2_dm, "R_L2_zf_conc": rl2_zf,
                "R_L3_inst_zf_conc": rl3_zf,
                "boost_zf_DM14": rl2_zf / max(rl2_dm, 1e-40),
            })
    with open(os.path.join(out_dir, "late_captures_zf_boost.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print("[Late] Wrote late_captures_zf_boost.csv")


def run_all(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    # 1. Exact prefactor verification against 2404.08416 Eqs. (93) and (99)
    r2_85 = 0.5 * avg_vsigma_L2(30.0, 30.0, km_s, use_exact_85pi=True) * ((rho_DM0 / (30.0 * Msun)) ** 2) * (Gpc ** 3) * yr
    r2_19 = 0.5 * avg_vsigma_L2(30.0, 30.0, km_s, use_exact_85pi=False) * ((rho_DM0 / (30.0 * Msun)) ** 2) * (Gpc ** 3) * yr
    r3_ref = 0.5 * dRL3_rate_density_local(0.5, rho_DM0, km_s, 13.8 * Gyr, gam=1.0) * (7.0 * 13.8 * Gyr) * (Gpc ** 3) * yr
    print(f"[Late] Prefactor check (f=1, delta=1, sigma_v=1 km/s):")
    print(f"  R_L2 (85pi/6, 0.5 sym, m=30): {r2_85:.3e}  (19pi/3: {r2_19:.3e} vs 2404 Eq.93: {3.4e-6*0.25**(-5/7):.3e})")
    print(f"  R_L3 (M=1, eta=0.25, gam=1, t0, 0.5 sym): {r3_ref:.3e}  (2404 Eq.99: {1.3e-16*0.25**(-6/7)*F_kappa_2404(5.0,1.0):.3e})")

    # 2. Main redshift table z in [0, 30]
    z_grid = np.array([0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0])
    rows = []
    configs = []
    for xi_c in [0.0, 1e-6, 1e-5, 1e-2, 1.0, 1e2]:
        for f in [1e-3, 1e-2, 1e-1, 1.0]:
            configs.append((xi_c, f, "PS", True))
    for f in [1e-3, 1e-2, 1e-1, 1.0]:
        configs.append((0.0, f, "ST", True))
        configs.append((0.0, f, "PS", False))

    for xi_c, f, hmf, inc_iso in configs:
        rl2, rl3c, rl3i, deff = compute_late_rates_vs_z(
            z_grid, f, m_pbh_Msun=30.0, xi_c=xi_c, alpha=1.5,
            hmf_model=hmf, include_iso=inc_iso, n_M=44, n_shells=10,
        )
        for iz, zv in enumerate(z_grid):
            rows.append({
                "m_pbh": 30.0, "xi_c": xi_c, "alpha": 1.5, "f_pbh": f,
                "hmf": hmf, "include_iso": int(inc_iso), "z": zv,
                "R_L2": rl2[iz], "R_L3_causal": rl3c[iz], "R_L3_inst": rl3i[iz],
                "delta_eff_L2": deff[iz],
            })
    with open(os.path.join(out_dir, "late_captures_redshift.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print("[Late] Wrote late_captures_redshift.csv")

    # 3. Formation-redshift concentration boost check
    compute_zf_concentration_boost(out_dir)

    # 4. Convergence in (n_M, n_shells, r_min_frac, core_cap)
    conv = []
    for nM, nsh, rmf, cap in [
        (24, 6, 1e-3, True),
        (44, 10, 1e-3, True),
        (88, 20, 1e-3, True),
        (44, 10, 3e-4, True),
        (44, 10, 1e-2, True),
        (44, 10, 1e-3, False),
    ]:
        rl2, rl3c, rl3i, deff = compute_late_rates_vs_z(
            np.array([0.0, 2.0, 10.0]), 0.1, m_pbh_Msun=30.0, xi_c=1.0, alpha=1.5,
            hmf_model="PS", include_iso=True, n_M=nM, n_shells=nsh,
            r_min_frac=rmf, apply_core_cap=cap,
        )
        conv.append({
            "n_M": nM, "n_shells": nsh, "r_min_frac": rmf, "core_cap": int(cap),
            "R_L2_z0": rl2[0], "R_L3_z0": rl3c[0], "R_L2_z2": rl2[1], "R_L3_z2": rl3c[1],
            "R_L2_z10": rl2[2], "R_L3_z10": rl3c[2],
        })
    with open(os.path.join(out_dir, "convergence_late.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(conv[0].keys()))
        w.writeheader(); w.writerows(conv)

    with open(os.path.join(out_dir, "late_prefactor_check.json"), "w") as fp:
        json.dump({
            "R_L2_85pi6_05sym_m30_f1_d1_sv1": r2_85,
            "R_L2_19pi3_05sym_m30_f1_d1_sv1": r2_19,
            "R_L2_2404_eq93_eta025": 3.4e-6 * 0.25 ** (-5.0 / 7.0),
            "R_L3_exact_05sym_M1_eta025_gam1_t0": r3_ref,
            "R_L3_2404_eq99_M1_eta025_gam1_t0": 1.3e-16 * 0.25 ** (-6.0 / 7.0) * F_kappa_2404(5.0, 1.0),
        }, fp, indent=2)

    print("[Late] z=0 summary (m=30, PS, +iso):")
    for r in rows:
        if r["z"] == 0.0 and r["hmf"] == "PS" and r["include_iso"] == 1:
            print(f"  xi={r['xi_c']:5.2g} f={r['f_pbh']:.2e}: R_L2={r['R_L2']:.3e}  R_L3={r['R_L3_causal']:.3e}  delta_eff={r['delta_eff_L2']:.2e}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", default=os.path.join(os.path.dirname(__file__), "..", "data"))
    args = p.parse_args()
    run_all(args.out)
