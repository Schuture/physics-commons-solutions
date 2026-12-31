#!/usr/bin/env python3
"""
First-principles Ultra-Faint Dwarf (UFD) dynamical heating and encounter-counting
bounds for compact PBH clusters (PC-004941).

Replaces the unsupported flat extrapolation f <= 0.00317 above 1.16e4 M_sun with
validated, reproducible dynamical prescriptions:
  1. Brandt (2016, arXiv:1605.03665) Fig. 3 digitized curve (UFdwarfs.txt, single
     fiducial compact UFD: M_* = 3000 M_sun, r_h = 30 pc, rho = 1 M_sun/pc^3,
     sigma = 10 km/s, age 10 Gyr) up to 1e4 M_sun, joined to the published
     single-galaxy Eridanus II incredulity branch f < M / 1e6 M_sun above
     1e4 M_sun (Carr, Kohri, Sendouda & Yokoyama 2021, arXiv:2002.12778 Eq. 77);
  2. Literal Carr et al. (2021, arXiv:2002.12778) Eq. (77) Eridanus II star-cluster
     bound across all masses;
  3. First-principles Segue 1 direct + tidal dynamical heating ODE solver from
     Graham & Ramani (2024, arXiv:2311.07654, PRD 110, 075011, Eqs. 14-39),
     including explicit 3-pass encounter sampling b_samp, 3-object halo occupancy
     (f * M_UFD >= 3 M_cl), optional dynamical-friction migration (Eqs. 36-39),
     and halo-mass sensitivity M_UFD in {1e7, 1e8, 1e9} M_sun (using exact
     non-asymptotic Plummer+Dehnen energy derivatives for smaller halos), plus the
     UFD host-tidal clump-survival density criterion from Graham & Ramani Part II
     (2024, arXiv:2404.01378, rho_bar > 25 M_sun/pc^3);
  4. Globular cluster tidal disruption (Moore 1993; Carr & Sakellariadou 1999;
     Carr et al. 2021, arXiv:2002.12778 Eq. 76);
  5. Direct encounter-counting and Poisson halo-occupancy audit at optimal cluster
     masses across Brandt (2016) Table 1 (10 compact UFDs), Eridanus II (Li et al.
     2017 arXiv:1611.05052; Zoutendijk et al. 2020 arXiv:2001.08790), and Segue 1.

Single-core execution (OMP_NUM_THREADS=1).
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.integrate import quad

G_PC = 4.3009172706e-3       # pc (km/s)^2 / M_sun
YR_PER_PC_KMS = 9.77792e5    # yr / (pc / (km/s))
T_UFD_YR = 1.0e10            # 10 Gyr

# Table 1 of Brandt (2016, arXiv:1605.03665): 10 compact ultra-faint dwarf galaxies
# Columns: (name, r_h_pc, L_V_Lsun, rho_half_Msun_pc3_obs_or_fid, sigma_los_kms_or_None)
BRANDT_TABLE1_UFDS = [
    ("Wil I",   25.0, 1000.0, 4.0, 4.3),
    ("Seg I",   29.0,  300.0, 3.0, 3.9),
    ("Seg II",  35.0,  900.0, 1.0, 3.4),
    ("Ret II",  32.0, 1500.0, 2.0, 3.2),
    ("Hor I",   30.0, 2000.0, 5.0, 4.9),
    ("Pic I",   29.0, 2000.0, 1.0, None),
    ("Pho II",  26.0, 1500.0, 1.0, None),
    ("Ind I",   37.0, 1000.0, 1.0, None),
    ("Eri III", 14.0,  500.0, 1.0, None),
    ("Dra II",  19.0, 1000.0, 1.0, None),
]


def _exact_F2_plus_F4(R0: float, Ru: float) -> float:
    """Exact Plummer(R0) + Dehnen(gamma=0, Ru) cross-energy integral F2 + F4."""
    x = R0 / Ru
    def f2_u(t: float) -> float:
        u = t / (1.0 - t)
        return 1.5 * x**(-3.0) * (u**4) * (1.0 + (u / x)**2)**(-2.5) * (u + 1.0)**(-3.0) / (1.0 - t)**2
    def f4_u(t: float) -> float:
        u = t / (1.0 - t)
        return 1.5 * (u**4) * (1.0 + u)**(-4.0) * (u**2 + x**2)**(-1.5) / (1.0 - t)**2
    v2, _ = quad(f2_u, 0.0, 1.0, limit=100)
    v4, _ = quad(f4_u, 0.0, 1.0, limit=100)
    return (v2 + v4) / Ru


def _F5_dehnen(Ra: float, Rb: float) -> float:
    """Exact Dehnen(gamma=0, Ra) - Dehnen(gamma=0, Rb) energy integral F5."""
    y = Rb / Ra
    def ig(t: float) -> float:
        u = t / (1.0 - t)
        return 1.5 * (u**4) * (1.0 + u)**(-4.0) * (u + y)**(-3.0) / (1.0 - t)**2
    val, _ = quad(ig, 0.0, 1.0, limit=100)
    return val / Ra


_C_R2_PLUMMER: Optional[float] = None
_EXACT_DG_CACHE: Optional[Tuple[np.ndarray, np.ndarray]] = None


def _get_plummer_r2_coeff() -> float:
    global _C_R2_PLUMMER
    if _C_R2_PLUMMER is None:
        val, _ = quad(lambda u: 3.0 * u**4 * (1.0 + u**2)**(-2.5), 0.0, 2.5)
        _C_R2_PLUMMER = float(val)
    return _C_R2_PLUMMER


def _get_exact_dg_table() -> Tuple[np.ndarray, np.ndarray]:
    global _EXACT_DG_CACHE
    if _EXACT_DG_CACHE is None:
        x_g = np.geomspace(1e-3, 0.5, 90)
        g_x = np.array([_exact_F2_plus_F4(float(x), 1.0) for x in x_g])
        dg_dx = -np.gradient(g_x, x_g)
        _EXACT_DG_CACHE = (x_g, dg_dx)
    return _EXACT_DG_CACHE


def compute_gr24_segue1_curve(
    M_UFD: float = 1e9,
    include_migration: bool = False,
    use_paper_eq23: bool = True,
    R0_init: float = 2.0,
    n_mass: int = 85,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    First-principles Segue 1 dynamical heating bound from Graham & Ramani (2024,
    arXiv:2311.07654, PRD 110, 075011, Eqs. 14-39), combining direct heating
    (b <= 3 R_{0,*}) and tidal heating (3 R_{0,*} <= b <= R_UFD) with 3-pass
    encounter sampling b_samp and 3-object halo occupancy f * M_UFD >= 3 M_cl.

    Holds observed Segue 1 core properties fixed (R_{0,*} = 24.73 pc, M_* = 1e3 M_sun,
    rho_core = 2.46 M_sun/pc^3) and scales R_UFD = 446.3 * (M_UFD/1e9)^(1/3) pc,
    sigma_DM = 18.0 * (M_UFD/1e9)^(1/3) km/s.
    Returns (M_grid_Msun, f_max_grid) for finite excluded masses.
    """
    R0_obs = 24.73
    M_star = 1.0e3
    Ru = 446.3 * (M_UFD / 1e9)**(1.0 / 3.0)
    rho_core = 2.46
    sig_DM = 18.0 * (M_UFD / 1e9)**(1.0 / 3.0)
    v_DM = math.sqrt(8.0 / math.pi) * sig_DM
    c_r2 = _get_plummer_r2_coeff()
    x_g, dg_dx = _get_exact_dg_table()

    if include_migration:
        rm_grid = np.geomspace(max(4.0, 0.008 * Ru), Ru * 1.02, 70)
        em_grid = np.array([-(_F5_dehnen(float(rm), Ru) + _F5_dehnen(Ru, float(rm))) * G_PC * M_UFD for rm in rm_grid])
        dEm_dRm_grid = np.gradient(em_grid, rm_grid)

        def sig_dim(x_r: float, x_m: float) -> float:
            def ig(t: float) -> float:
                u = x_r + x_m * t / (1.0 - t)
                return (1.0 + u / x_m)**(-4.0) * u / (u + 1.0)**3 * x_m / (1.0 - t)**2
            v, _ = quad(ig, 0.0, 1.0, limit=50)
            return (1.0 + x_r / x_m)**4 * v

        C_cool_grid = np.zeros_like(rm_grid)
        sm0_grid = np.zeros_like(rm_grid)
        scale_v = math.sqrt(G_PC * M_UFD / Ru)
        for idx, rm in enumerate(rm_grid):
            xm = float(rm / Ru)
            xr_pts = np.geomspace(0.01 * xm, 20.0 * xm, 28)
            sm2_d = np.array([sig_dim(float(xr), xm) for xr in xr_pts])
            sd2_d = np.array([sig_dim(float(xr), 1.0) for xr in xr_pts])
            sm0_grid[idx] = scale_v * math.sqrt(sm2_d[0])
            integ = ((3.0 * xr_pts**2 / xm**3) * (1.0 + xr_pts / xm)**(-4.0)
                     * (1.0 + xr_pts)**(-4.0) * sm2_d / (sd2_d + sm2_d)**1.5)
            C_cool_grid[idx] = float(np.trapezoid(integ, xr_pts)) / scale_v

    def get_eta(M_cl: float, f_m: float) -> float:
        if not include_migration or f_m >= 0.99:
            return 1.0
        R_cut = Ru * (f_m**(1.0 / 3.0))
        Rm = Ru
        n_st = 100
        dt = T_UFD_YR / n_st
        s = 0.0
        for _ in range(n_st):
            Rm_eff = max(Rm, R_cut)
            s += ((Ru / Rm_eff)**3) * (((1.0 + R0_obs / Ru) / (1.0 + R0_obs / Rm_eff))**4)
            if Rm > R_cut:
                cc = float(np.interp(Rm, rm_grid, C_cool_grid))
                dE = float(np.interp(Rm, rm_grid, dEm_dRm_grid))
                sm0 = float(np.interp(Rm, rm_grid, sm0_grid))
                b90 = G_PC * M_cl / (sig_DM**2 + sm0**2)
                log_fac = math.log(1.0 + (Rm / max(b90, 1e-30))**2)
                H_rate = (2.0 * math.sqrt(2.0 * math.pi) * G_PC**2 * (1.0 - f_m)
                          * rho_core * M_cl * cc * log_fac / YR_PER_PC_KMS)
                Rm = max(R_cut, Rm - (H_rate / max(dE, 1e-30)) * dt)
        return s / n_st

    def dE_dR0(R0: float) -> float:
        star_term = 3.0 * math.pi * M_star / (64.0 * R0**2)
        if use_paper_eq23 and Ru > 250.0:
            dm_term = (M_UFD * R0 / (4.0 * Ru**3)) * (6.0 * math.log(Ru / R0) + (3.0 * math.log(4.0) - 17.0))
        else:
            dm_term = (M_UFD / Ru**2) * float(np.interp(R0 / Ru, x_g, dg_dx))
        return star_term + dm_term

    def sig_star_sq(R0: float) -> float:
        return (2.0 * G_PC * M_UFD * R0**2 / (3.0 * Ru**3)) + (G_PC * M_star / (6.0 * math.sqrt(2.0) * R0))

    r_nodes = np.geomspace(R0_init, R0_obs, 80)
    dE_nodes = np.array([G_PC * dE_dR0(float(r)) for r in r_nodes])
    ss2_nodes = np.array([sig_star_sq(float(r)) for r in r_nodes])
    ss_nodes = np.sqrt(ss2_nodes)
    L_dist = v_DM * T_UFD_YR / YR_PER_PC_KMS

    def is_excluded(M_cl: float, f_m: float) -> bool:
        if f_m * M_UFD < 3.0 * M_cl:
            return False
        eta = get_eta(M_cl, f_m)
        f_eff = min(1.0, f_m * eta)
        rho_m = f_eff * rho_core
        b_samp = math.sqrt(3.0 * M_cl / (math.pi * max(rho_m, 1e-300) * L_dist))
        rates = np.zeros_like(r_nodes)
        for k in range(len(r_nodes)):
            R0 = float(r_nodes[k])
            s_star2 = float(ss2_nodes[k])
            s_star = float(ss_nodes[k])
            v_rel = math.sqrt(8.0 / math.pi) * math.sqrt(sig_DM**2 + s_star2)
            b_90 = G_PC * M_cl / (v_rel**2)
            H_dir = 0.0
            b_max = 3.0 * R0
            if b_max > b_samp:
                H_dir = (2.0 * math.sqrt(2.0 * math.pi) * G_PC**2 * rho_m
                         * (M_cl * sig_DM**2) / ((s_star2 + sig_DM**2)**1.5)
                         * math.log((b_90**2 + b_max**2) / (b_90**2 + b_samp**2)))
            H_tid = 0.0
            b_min_t = max(b_samp, 3.0 * R0)
            if Ru > b_min_t:
                a = (s_star / R0) / sig_DM
                lb = np.linspace(math.log(b_min_t), math.log(Ru), 28)
                b_arr = np.exp(lb)
                integ = float(np.trapezoid((1.0 / b_arr**2) * (1.0 + (a * b_arr)**2)**(-1.5), lb))
                H_tid = (8.0 * math.pi / 3.0) * (G_PC**2 * M_cl * rho_m / v_DM) * (c_r2 * R0**2) * integ
            rates[k] = ((H_dir + H_tid) / YR_PER_PC_KMS) / float(dE_nodes[k])
        if np.any(rates <= 1e-30):
            return False
        t_grow = float(np.trapezoid(1.0 / rates, r_nodes))
        return t_grow < T_UFD_YR

    M_grid = np.geomspace(10.0, 3e8, n_mass)
    f_vals = []
    for M_cl in M_grid:
        mc = float(M_cl)
        f_min = 3.0 * mc / M_UFD
        if f_min >= 1.0 or not is_excluded(mc, 1.0):
            f_vals.append(np.inf)
            continue
        if is_excluded(mc, f_min):
            f_vals.append(f_min)
            continue
        lo, hi = math.log10(f_min), 0.0
        for _ in range(26):
            mid = 0.5 * (lo + hi)
            if is_excluded(mc, 10.0**mid):
                hi = mid
            else:
                lo = mid
        f_vals.append(10.0**hi)
    f_arr = np.array(f_vals, dtype=float)
    ok = np.isfinite(f_arr)
    return M_grid[ok], f_arr[ok]


def f_carr21_eq77_full(m: np.ndarray) -> np.ndarray:
    """
    Carr, Kohri, Sendouda & Yokoyama (2021, arXiv:2002.12778) Eq. (77):
    Single-galaxy Eridanus II star-cluster limit (rho=0.1 M_sun/pc^3,
    sigma=5 km/s, age 3 Gyr) with single-halo incredulity turnover M/1e6 M_sun
    above 1e4 M_sun.
    """
    m = np.asarray(m, dtype=float)
    lo = (np.maximum(m, 1e-30) / 3.7)**(-1.0) / np.maximum(1.1 - 0.1 * np.log(np.maximum(m, 1.0)), 0.05)
    hi = m / 1.0e6
    val = np.where(m < 1.0e4, lo, hi)
    return np.where((m >= 3.7) & (m <= 1.0e6), np.minimum(1.0, val), np.inf)


def f_gc_carr21_eq76(m: np.ndarray) -> np.ndarray:
    """
    Globular cluster tidal disruption limit (Moore 1993; Carr & Sakellariadou
    1999; Carr et al. 2021, arXiv:2002.12778 Eq. 76):
      f(M) < (M / 3e4 M_sun)^(-1)  for 3e4 < M < 1e6 M_sun,
      f(M) < 0.03                  for 1e6 <= M <= 1e11 M_sun.
    """
    m = np.asarray(m, dtype=float)
    return np.where(
        (m > 3.0e4) & (m < 1.0e6),
        3.0e4 / np.maximum(m, 1.0),
        np.where((m >= 1.0e6) & (m <= 1.0e11), 0.03, np.inf),
    )


def encounter_and_occupancy_audit(optima_records: List[Dict]) -> Dict:
    """
    Explicit encounter-counting and Poisson halo-occupancy audit for compact
    cluster optima, evaluating:
      - Cluster mean density rho_bar vs UFD core density (survival under UFD host tides,
        Graham & Ramani Part II arXiv:2404.01378);
      - Expected passages N_enc(<30 pc) and N_enc(<6 pc) over 10 Gyr in Brandt (2016)
        Fig. 3's fiducial compact UFD (rho=1 M_sun/pc^3, v=10 km/s) and in Segue 1
        (rho=2.46 M_sun/pc^3, v=28.7 km/s, arXiv:2311.07654);
      - Expected number of distinct clusters N_halo inside:
          (a) 1e6 M_sun inner core (Carr+21 Eq. 77 scale),
          (b) 5 kinematic Brandt Table 1 UFDs' measured half-light masses (1.59e6 M_sun),
          (c) 10 compact UFDs x 1e6 M_sun inner core (1e7 M_sun) / single 1e7 M_sun halo
              / Eridanus II measured half-light mass M_{1/2}(<277 pc) = 1.2e7 M_sun (1611.05052),
          (d) 1e8 M_sun UFD halo, and
          (e) 1e9 M_sun Segue 1 halo (Graham & Ramani 2024 arXiv:2311.07654);
      - Poisson null survival probabilities P(N=0) = exp(-N) and P(N<3).
    """
    m_half_5kin = sum((4.0 / 3.0) * math.pi * rh**3 * rho for _, rh, _, rho, sig in BRANDT_TABLE1_UFDS if sig is not None)
    m_half_10 = sum((4.0 / 3.0) * math.pi * rh**3 * rho for _, rh, _, rho, _ in BRANDT_TABLE1_UFDS)
    L_brandt = 10.0 * T_UFD_YR / YR_PER_PC_KMS
    v_seg1 = math.sqrt(8.0 / math.pi) * 18.0
    L_seg1 = v_seg1 * T_UFD_YR / YR_PER_PC_KMS

    rows = []
    for rec in optima_records:
        mc = rec.get("M_cl_opt")
        rc = rec.get("R_cl_opt_pc")
        if mc is None or rc is None:
            continue
        f_eff = rec["f_pbh_max"] * rec["f_cl_opt"] * rec["S_tot_opt"]
        m_surv = mc * rec["S_tot_opt"]
        rho_bar = 3.0 * m_surv / (4.0 * math.pi * rc**3)
        n_enc_b30 = math.pi * (30.0**2) * (f_eff * 1.0 / m_surv) * L_brandt
        n_enc_b6 = math.pi * (6.0**2) * (f_eff * 1.0 / m_surv) * L_brandt
        n_enc_s6 = math.pi * (6.0**2) * (f_eff * 2.46 / m_surv) * L_seg1

        def occ(M_env: float) -> Dict[str, float]:
            mu = f_eff * M_env / m_surv
            p0 = math.exp(-min(mu, 700.0))
            p_lt3 = math.exp(-min(mu, 700.0)) * (1.0 + mu + 0.5 * mu**2)
            return {"N_exp": round(mu, 3), "P_zero": float(f"{p0:.3e}"), "P_lt3": float(f"{p_lt3:.3e}")}

        rows.append({
            "M_pbh": rec["M_pbh"],
            "W_max": round(rec["W_max"], 4),
            "f_pbh_max": rec["f_pbh_max"],
            "f_eff_clustered_z0": f_eff,
            "M_cl_init": mc,
            "M_cl_surv": m_surv,
            "R_cl_pc": rc,
            "rho_bar_Msun_pc3": rho_bar,
            "N_enc_BrandtUFD_30pc": round(n_enc_b30, 2),
            "N_enc_BrandtUFD_6pc": round(n_enc_b6, 2),
            "N_enc_Segue1_6pc": round(n_enc_s6, 2),
            "occ_1e6_core_Eq77": occ(1.0e6),
            "occ_5kin_Mhalf_1p59e6": occ(m_half_5kin),
            "occ_10x1e6_or_1e7_halo": occ(1.0e7),
            "occ_EriII_Mhalf_1p2e7": occ(1.2e7),
            "occ_1e8_halo": occ(1.0e8),
            "occ_1e9_Segue1_GR24": occ(1.0e9),
        })

    return {
        "brandt_table1_summary": {
            "n_compact_ufds": len(BRANDT_TABLE1_UFDS),
            "n_with_measured_sigma": sum(1 for x in BRANDT_TABLE1_UFDS if x[4] is not None),
            "sum_M_half_5kin_Msun": round(m_half_5kin, 1),
            "sum_M_half_10_fid_rho1_Msun": round(m_half_10, 1),
        },
        "optima_audit": rows,
    }


def make_dehnen_dwarf(
    M_halo: float,
    rho_core: float,
    R0_obs: float,
    M_star: float,
    T_yr: float = T_UFD_YR,
    R0_init: float = 2.0,
) -> Dict[str, float]:
    """
    Jeans-consistent Dehnen (gamma=0) UFD halo matching Graham & Ramani (2024,
    arXiv:2311.07654): R_halo = (3 M_halo / (4 pi rho_core))^(1/3) and central
    1D velocity dispersion sigma_DM = sqrt(G M_halo / (30 R_halo)).
    """
    R_halo = (3.0 * M_halo / (4.0 * math.pi * rho_core))**(1.0 / 3.0)
    sig_DM = math.sqrt(G_PC * M_halo / (30.0 * R_halo))
    return {
        "M_halo": float(M_halo),
        "R_halo": float(R_halo),
        "rho_core": float(rho_core),
        "sig_DM": float(sig_DM),
        "R0_obs": float(R0_obs),
        "M_star": float(M_star),
        "T_yr": float(T_yr),
        "R0_init": float(R0_init),
    }


def mc_survival_prob_dwarf(
    M_cl: float,
    f_dm: float,
    M_halo: float,
    R_halo: float,
    rho_core: float,
    sig_DM: float,
    R0_obs: float,
    M_star: float,
    T_yr: float = T_UFD_YR,
    R0_init: float = 2.0,
    n_mc: int = 1800,
    n_slices: int = 10,
    rng: Optional[np.random.Generator] = None,
) -> float:
    """
    First-principles stochastic Monte Carlo survival probability P(R_0(T) <= R0_obs)
    for a UFD hosting Poisson-distributed compact objects (M_cl, f_dm), sampling:
      1. Discrete halo occupancy N_halo ~ Poisson(f_dm * M_halo / M_cl);
      2. Discrete inner encounters N_enc ~ Poisson(pi b_stoch^2 (rho_m/M_cl) v_DM dt)
         with exact flux-weighted Maxwellian relative speeds v ~ v^3 exp(-v^2/(2 s_rel^2))
         and impact parameters b = b_stoch sqrt(U), resolving the small-N_enc
         non-diffusive regime without any b_samp cutoff;
      3. Direct (b <= 3 R_0) and distant-tidal (3 R_0 < b <= R_halo) energy kicks,
         stepping R_0 forward via the exact Plummer+Dehnen binding energy curve.
    """
    if rng is None:
        rng = np.random.default_rng(20261231)
    c_r2 = _get_plummer_r2_coeff()
    x_g, dg_dx = _get_exact_dg_table()
    u_tid = np.linspace(0.0, 1.0, 20)[None, :]

    mu_halo = f_dm * M_halo / M_cl
    N_halo = rng.poisson(mu_halo, size=n_mc)
    has_obj = N_halo > 0
    if not np.any(has_obj):
        return 1.0

    R0 = np.full(n_mc, R0_init, dtype=float)
    dt = T_yr / n_slices
    v_DM = math.sqrt(8.0 / math.pi) * sig_DM
    L_dt = v_DM * dt / YR_PER_PC_KMS

    r_tab = np.geomspace(R0_init, R0_obs * 1.5, 100)
    dE_tab = G_PC * (
        3.0 * math.pi * M_star / (64.0 * r_tab**2)
        + (M_halo / R_halo**2) * np.interp(r_tab / R_halo, x_g, dg_dx)
    )
    E_cum = np.zeros_like(r_tab)
    E_cum[1:] = np.cumsum(0.5 * (dE_tab[:-1] + dE_tab[1:]) * np.diff(r_tab))
    E_thresh = float(np.interp(R0_obs, r_tab, E_cum))

    E_cur = np.zeros(n_mc, dtype=float)
    rho_m_arr = (N_halo * M_cl / M_halo) * rho_core
    b_max = R_halo
    ln_bmax = math.log(b_max)

    for _ in range(n_slices):
        active = has_obj & (E_cur < E_thresh)
        if not np.any(active):
            break
        idx = np.where(active)[0]
        r_now = R0[idx]
        rho_now = rho_m_arr[idx]
        s_star2 = (2.0 * G_PC * M_halo * r_now**2 / (3.0 * R_halo**3)) + (
            G_PC * M_star / (6.0 * math.sqrt(2.0) * r_now)
        )
        s_star = np.sqrt(s_star2)
        s_rel = np.sqrt(sig_DM**2 + s_star2)

        b_stoch = np.minimum(b_max, np.sqrt(100.0 / np.maximum(math.pi * (rho_now / M_cl) * L_dt, 1e-300)))
        mu_stoch = math.pi * (b_stoch**2) * (rho_now / M_cl) * L_dt
        n_enc = rng.poisson(mu_stoch)
        dE_slice = np.zeros(len(idx), dtype=float)
        tot_e = int(np.sum(n_enc))
        if tot_e > 0:
            rep = np.repeat(np.arange(len(idx)), n_enc)
            b_e = b_stoch[rep] * np.sqrt(rng.random(tot_e))
            v_e = s_rel[rep] * np.sqrt(2.0 * rng.gamma(2.0, 1.0, size=tot_e))
            r_e = r_now[rep]
            ss_e = s_star[rep]
            ss2_e = s_star2[rep]
            b90_e = G_PC * M_cl / np.maximum(v_e**2, 1e-30)
            is_dir = b_e <= 3.0 * r_e
            kick = np.empty(tot_e, dtype=float)
            if np.any(is_dir):
                kick[is_dir] = (
                    2.0 * G_PC**2 * M_cl**2 / (v_e[is_dir]**2 * (b_e[is_dir]**2 + b90_e[is_dir]**2))
                    * (sig_DM**2 / (sig_DM**2 + ss2_e[is_dir]))
                )
            if np.any(~is_dir):
                a_e = (ss_e[~is_dir] / r_e[~is_dir]) / np.maximum(v_e[~is_dir], 1e-30)
                acorr = (1.0 + (a_e * b_e[~is_dir])**2)**(-1.5)
                kick[~is_dir] = (
                    (4.0 / 3.0) * G_PC**2 * M_cl**2 / (v_e[~is_dir]**2 * b_e[~is_dir]**4)
                    * c_r2 * r_e[~is_dir]**2 * acorr
                )
            np.add.at(dE_slice, rep, kick)

        has_outer = b_stoch < b_max * 0.999999
        if np.any(has_outer):
            oi = np.where(has_outer)[0]
            bs = b_stoch[oi]
            rn = r_now[oi]
            rh = rho_now[oi]
            ss2 = s_star2[oi]
            ss = s_star[oi]
            v_r = math.sqrt(8.0 / math.pi) * np.sqrt(sig_DM**2 + ss2)
            b90 = G_PC * M_cl / v_r**2
            b_d_hi = 3.0 * rn
            has_d = b_d_hi > bs
            if np.any(has_d):
                di = oi[has_d]
                H_d = (
                    2.0 * math.sqrt(2.0 * math.pi) * G_PC**2 * rh[has_d] * M_cl * sig_DM**2
                    / ((ss2[has_d] + sig_DM**2)**1.5)
                    * np.log((b90[has_d]**2 + b_d_hi[has_d]**2) / (b90[has_d]**2 + bs[has_d]**2))
                )
                dE_slice[di] += H_d * dt / YR_PER_PC_KMS
            b_t_lo = np.maximum(bs, 3.0 * rn)
            has_t = b_max > b_t_lo
            if np.any(has_t):
                ti = oi[has_t]
                ln_lo = np.log(b_t_lo[has_t])[:, None]
                dln = ln_bmax - ln_lo
                lb = ln_lo + dln * u_tid
                ba = np.exp(lb)
                a_col = (ss[has_t] / rn[has_t])[:, None] / sig_DM
                y = (1.0 / ba**2) * (1.0 + (a_col * ba)**2)**(-1.5)
                integ = np.trapezoid(y, axis=1) * (dln[:, 0] / 19.0)
                H_t = (
                    (8.0 * math.pi / 3.0) * (G_PC**2 * M_cl * rh[has_t] / v_DM)
                    * (c_r2 * rn[has_t]**2) * integ
                )
                dE_slice[ti] += H_t * dt / YR_PER_PC_KMS

        E_cur[idx] += dE_slice
        R0[idx] = np.interp(E_cur[idx], E_cum, r_tab)

    return float(np.mean(E_cur < E_thresh))


def solve_f95_mc(
    M_cl: float,
    dwarf_list: List[Dict[str, float]],
    n_mc: int = 1800,
    seed: int = 20261231,
) -> float:
    """Solve for the 95% CL upper bound f_95 where prod_i P_surv_i(M_cl, f) = 0.05."""
    rng = np.random.default_rng(seed)

    def p_joint(f_val: float) -> float:
        p = 1.0
        for d in dwarf_list:
            p *= mc_survival_prob_dwarf(M_cl, f_val, **d, n_mc=n_mc, rng=rng)
            if p < 1e-4:
                return p
        return p

    if p_joint(1.0) > 0.05:
        return float("inf")
    lo, hi = -5.0, 0.0
    while p_joint(10.0**lo) < 0.05 and lo > -7.0:
        lo -= 1.0
    for _ in range(13):
        mid = 0.5 * (lo + hi)
        if p_joint(10.0**mid) <= 0.05:
            hi = mid
        else:
            lo = mid
    return float(10.0**hi)


def gr24_plummer_softened_fmax(M_cl: float, R_cl: float, M_UFD: float = 1e9) -> float:
    """
    Graham & Ramani (2024, arXiv:2311.07654 + Part II arXiv:2404.01378) Segue 1
    direct + tidal heating with continuous Plummer finite-size softening
    (b_eff^2 = b_90^2 + R_cl^2 in direct heating; b_min_tid = max(b_samp, 3 R_0, R_cl)).
    """
    R0_obs = 24.73
    M_star = 1.0e3
    Ru = 446.3 * (M_UFD / 1e9)**(1.0 / 3.0)
    rho_core = 2.46
    sig_DM = 18.0 * (M_UFD / 1e9)**(1.0 / 3.0)
    v_DM = math.sqrt(8.0 / math.pi) * sig_DM
    L_dist = v_DM * T_UFD_YR / YR_PER_PC_KMS
    c_r2 = _get_plummer_r2_coeff()
    r_nodes = np.geomspace(2.0, R0_obs, 45)
    dE_nodes = np.array([
        G_PC * (
            3.0 * math.pi * M_star / (64.0 * r**2)
            + (M_UFD * r / (4.0 * Ru**3)) * (6.0 * math.log(Ru / r) + (3.0 * math.log(4.0) - 17.0))
        )
        for r in r_nodes
    ])
    ss2_nodes = np.array([
        (2.0 * G_PC * M_UFD * r**2 / (3.0 * Ru**3)) + (G_PC * M_star / (6.0 * math.sqrt(2.0) * r))
        for r in r_nodes
    ])
    ss_nodes = np.sqrt(ss2_nodes)

    f_min = 3.0 * M_cl / M_UFD
    if f_min >= 1.0:
        return float("inf")

    def is_excl(f_m: float) -> bool:
        if f_m * M_UFD < 3.0 * M_cl:
            return False
        rho_m = f_m * rho_core
        b_samp = math.sqrt(3.0 * M_cl / (math.pi * max(rho_m, 1e-300) * L_dist))
        rates = np.zeros_like(r_nodes)
        for k in range(len(r_nodes)):
            R0 = float(r_nodes[k])
            s_star2 = float(ss2_nodes[k])
            s_star = float(ss_nodes[k])
            v_rel = math.sqrt(8.0 / math.pi) * math.sqrt(sig_DM**2 + s_star2)
            b_eff2 = (G_PC * M_cl / v_rel**2)**2 + R_cl**2
            H_dir = 0.0
            if 3.0 * R0 > b_samp:
                H_dir = (
                    2.0 * math.sqrt(2.0 * math.pi) * G_PC**2 * rho_m
                    * (M_cl * sig_DM**2) / ((s_star2 + sig_DM**2)**1.5)
                    * math.log((b_eff2 + (3.0 * R0)**2) / (b_eff2 + b_samp**2))
                )
            H_tid = 0.0
            b_min_t = max(b_samp, 3.0 * R0, R_cl)
            if Ru > b_min_t:
                a = (s_star / R0) / sig_DM
                lb = np.linspace(math.log(b_min_t), math.log(Ru), 22)
                ba = np.exp(lb)
                integ = float(np.trapezoid((1.0 / ba**2) * (1.0 + (a * ba)**2)**(-1.5), lb))
                H_tid = (8.0 * math.pi / 3.0) * (G_PC**2 * M_cl * rho_m / v_DM) * (c_r2 * R0**2) * integ
            rates[k] = ((H_dir + H_tid) / YR_PER_PC_KMS) / float(dE_nodes[k])
        if np.any(rates <= 1e-30):
            return False
        return float(np.trapezoid(1.0 / rates, r_nodes)) < T_UFD_YR

    if not is_excl(1.0):
        return float("inf")
    if is_excl(f_min):
        return float(f_min)
    lo, hi = math.log10(f_min), 0.0
    for _ in range(20):
        mid = 0.5 * (lo + hi)
        if is_excl(10.0**mid):
            hi = mid
        else:
            lo = mid
    return float(10.0**hi)


def run_ufd_validation(out_path: Optional[Path] = None) -> Dict:
    """
    Runs independent UFD dynamical validation checks:
      1. Stochastic Poisson-encounter + discrete halo-occupancy Monte Carlo (95% CL)
         for Segue 1 (1e9, 1e8, 1e7 M_sun), Eridanus II star cluster (3 Gyr & 10 Gyr,
         M_{1/2}=1.2e7 M_sun), and the Jeans-consistent 5-kinematic Brandt (2016) Table 1
         compact-UFD ensemble in 1e7 M_sun subhalos;
      2. Sightline-resolved W_max(M_PBH) cross-check under Seg1_MC(1e9) and
         Brandt5_Jeans_MC(1e7);
      3. Continuous finite-size Plummer softening check (arXiv:2404.01378) across
         R_cl in [0.01, 20] pc up to the tidal-survival radius R(rho_bar = 25 M_sun/pc^3).
    """
    import sys
    import time

    t0 = time.time()
    here = Path(__file__).resolve().parent
    if str(here) not in sys.path:
        sys.path.insert(0, str(here))
    from solve_pc004941 import ConstraintCurves, DisruptionEngine, ModelConfig, WideClusterLensing, DATA_DIR
    from sightline_resolved import SightlineLensing, optimize_branch_a_sr

    seg1_1e9 = [{"M_halo": 1e9, "R_halo": 446.3, "rho_core": 2.46, "sig_DM": 18.0, "R0_obs": 24.73, "M_star": 1e3}]
    seg1_1e8 = [{"M_halo": 1e8, "R_halo": 446.3 * 0.1**(1.0 / 3.0), "rho_core": 2.46,
                 "sig_DM": 18.0 * 0.1**(1.0 / 3.0), "R0_obs": 24.73, "M_star": 1e3}]
    seg1_1e7 = [{"M_halo": 1e7, "R_halo": 446.3 * 0.01**(1.0 / 3.0), "rho_core": 2.46,
                 "sig_DM": 18.0 * 0.01**(1.0 / 3.0), "R0_obs": 24.73, "M_star": 1e3}]
    eri2_3g = [{"M_halo": 1.2e7, "R_halo": 277.0, "rho_core": 0.15, "sig_DM": 6.9,
                "R0_obs": 13.0, "M_star": 4e3, "T_yr": 3e9, "R0_init": 2.0}]
    eri2_10g = [{"M_halo": 1.2e7, "R_halo": 277.0, "rho_core": 0.15, "sig_DM": 6.9,
                 "R0_obs": 13.0, "M_star": 4e3, "T_yr": 1e10, "R0_init": 2.0}]
    brandt5_1e7_jeans = [
        make_dehnen_dwarf(1e7, rho, rh, 2.0 * Lv)
        for _, rh, Lv, rho, sig in BRANDT_TABLE1_UFDS
        if sig is not None
    ]

    M_eval = [30.0, 100.0, 300.0, 1e3, 3e3, 1e4, 3e4, 5e4, 8.6e4, 1.5e5, 3e5, 1e6]
    mg_ode, fg_ode = compute_gr24_segue1_curve(1e9, False, True)
    mc_table = []
    f_seg1_9_arr = []
    f_b5_7_arr = []
    for mc in M_eval:
        ode_v = float(10.0**np.interp(math.log10(mc), np.log10(mg_ode), np.log10(fg_ode)))
        s9 = solve_f95_mc(mc, seg1_1e9, n_mc=1400)
        s8 = solve_f95_mc(mc, seg1_1e8, n_mc=1400)
        s7 = solve_f95_mc(mc, seg1_1e7, n_mc=1400)
        e3 = solve_f95_mc(mc, eri2_3g, n_mc=1400)
        e10 = solve_f95_mc(mc, eri2_10g, n_mc=1400)
        b5_7 = solve_f95_mc(mc, brandt5_1e7_jeans, n_mc=1000)
        f_seg1_9_arr.append(s9)
        f_b5_7_arr.append(b5_7)
        mc_table.append({
            "M_cl_Msun": mc,
            "GR24_ODE_1e9": round(ode_v, 6),
            "Seg1_MC_1e9": round(s9, 6) if np.isfinite(s9) else None,
            "MC_to_ODE_ratio": round(s9 / ode_v, 3) if np.isfinite(s9) else None,
            "Seg1_MC_1e8": round(s8, 6) if np.isfinite(s8) else None,
            "Seg1_MC_1e7": round(s7, 6) if np.isfinite(s7) else None,
            "EriII_MC_3Gyr": round(e3, 6) if np.isfinite(e3) else None,
            "EriII_MC_10Gyr": round(e10, 6) if np.isfinite(e10) else None,
            "Brandt5_Jeans_MC_1e7": round(b5_7, 6) if np.isfinite(b5_7) else None,
        })

    # Sightline-resolved W_max under exact MC curves
    curves = ConstraintCurves(DATA_DIR)
    wide = WideClusterLensing(curves)
    sl = SightlineLensing(wide, weight_mode="rate")
    orig_ufd = curves.f_ufd
    m_arr = np.array(M_eval, dtype=float)
    wmax_mc = {}
    test_mp = [1e-10, 1e-9, 1e-8, 1e-7, 3.16e-7, 2e-6, 1e-5, 1e-4, 5e-3, 1.0]
    for label, farr in [("Seg1_MC_1e9", np.array(f_seg1_9_arr)), ("Brandt5_Jeans_MC_1e7", np.array(f_b5_7_arr))]:
        ok = np.isfinite(farr)
        lm_t, lf_t = np.log10(m_arr[ok]), np.log10(farr[ok])

        def _custom(m, mode="custom", _lm=lm_t, _lf=lf_t, _m0=float(m_arr[ok][0]), _m1=float(m_arr[ok][-1])):
            m = np.asarray(m, dtype=float)
            val = 10.0**np.interp(np.log10(np.maximum(m, 1e-30)), _lm, _lf)
            return np.where((m >= _m0) & (m <= _m1), val, np.inf)

        curves.f_ufd = _custom
        cfg = ModelConfig(evap_mode="spitzer_linear", include_external_astro=True,
                          ufd_mode="gr24_nomig", ufd_rho_min=25.0, include_gc_eq76=True)
        dyn = DisruptionEngine(curves, cfg)
        wmax_mc[label] = {f"{mp:.2e}": round(optimize_branch_a_sr(mp, cfg, curves, dyn, sl)["W_max"], 4) for mp in test_mp}
    curves.f_ufd = orig_ufd

    # Continuous Plummer finite-size softening check (arXiv:2404.01378)
    soft_rows = []
    for mc in [300.0, 3e3, 1e4, 3e4, 1e5, 2e5, 1e6]:
        r25 = (3.0 * mc / (4.0 * math.pi * 25.0))**(1.0 / 3.0)
        f_pt = gr24_plummer_softened_fmax(mc, 1e-4)
        f_r1 = gr24_plummer_softened_fmax(mc, 1.0)
        f_r3 = gr24_plummer_softened_fmax(mc, 3.0)
        f_r25 = gr24_plummer_softened_fmax(mc, r25)
        soft_rows.append({
            "M_cl_Msun": mc,
            "R_rho25_pc": round(r25, 2),
            "f_point_mass": round(f_pt, 6),
            "f_R_1pc": round(f_r1, 6),
            "f_R_3pc": round(f_r3, 6),
            "f_at_R_rho25": round(f_r25, 6),
            "ratio_R_rho25_to_pt": round(f_r25 / f_pt, 3) if np.isfinite(f_pt) and np.isfinite(f_r25) else None,
        })

    # Conservative upper bound on how much continuous softening can relax A_GR24_nomig
    # (evaluates the softening envelope at R = R(rho=25) for all R_cl <= R(rho=25)):
    m_soft_g = np.geomspace(20.0, 1e7, 25)
    f_r25_g = np.array([gr24_plummer_softened_fmax(float(m), (3.0 * float(m) / (4.0 * math.pi * 25.0))**(1.0 / 3.0)) for m in m_soft_g])
    ok_s = np.isfinite(f_r25_g)
    lm_s, lf_s = np.log10(m_soft_g[ok_s]), np.log10(f_r25_g[ok_s])

    def _soft_env(m, mode="custom"):
        m = np.asarray(m, dtype=float)
        val = 10.0**np.interp(np.log10(np.maximum(m, 1e-30)), lm_s, lf_s)
        return np.where((m >= m_soft_g[ok_s][0]) & (m <= m_soft_g[ok_s][-1]), val, np.inf)

    curves.f_ufd = _soft_env
    cfg_s = ModelConfig(evap_mode="spitzer_linear", include_external_astro=True,
                        ufd_mode="gr24_nomig", ufd_rho_min=25.0, include_gc_eq76=True)
    dyn_s = DisruptionEngine(curves, cfg_s)
    wmax_soft_env = {f"{mp:.2e}": round(optimize_branch_a_sr(mp, cfg_s, curves, dyn_s, sl)["W_max"], 4) for mp in test_mp}
    curves.f_ufd = orig_ufd

    result = {
        "runtime_sec": round(time.time() - t0, 2),
        "stochastic_mc_95cl_curves": mc_table,
        "wmax_sightline_resolved_under_mc": wmax_mc,
        "finite_size_plummer_softening_gr24": soft_rows,
        "wmax_gr24_softened_envelope_at_R_rho25": wmax_soft_env,
    }
    if out_path is not None:
        out_path.write_text(json.dumps(result, indent=2))
    return result


if __name__ == "__main__":
    import sys
    import time
    t0 = time.time()
    if "--validate" in sys.argv:
        out_p = Path(__file__).resolve().parent / "ufd_mc_validation.json"
        res = run_ufd_validation(out_p)
        print(f"Wrote {out_p} in {res['runtime_sec']:.1f}s")
        print("W_max under MC curves:", json.dumps(res["wmax_sightline_resolved_under_mc"], indent=2))
        sys.exit(0)
    out = {}
    for label, Mu, mig, eq23 in [
        ("GR24_nomig_1e9", 1e9, False, True),
        ("GR24_mig_1e9",   1e9, True,  True),
        ("GR24_nomig_1e8", 1e8, False, False),
        ("GR24_nomig_1e7", 1e7, False, False),
    ]:
        mg, fg = compute_gr24_segue1_curve(Mu, mig, eq23)
        out[label] = {"M_Msun": [float(x) for x in mg], "f_max": [float(x) for x in fg]}
        sample = [30, 100, 1e3, 1e4, 3e4, 1e5, 3e5, 1e6]
        vals = [10.0**np.interp(math.log10(s), np.log10(mg), np.log10(fg)) if mg[0] <= s <= mg[-1] else float("inf") for s in sample]
        print(f"{label:16s}: " + " ".join(f"{s:.0e}:{v:.2e}" if np.isfinite(v) else f"{s:.0e}:inf" for s, v in zip(sample, vals)))
    print(f"Computed 4 GR24 tables in {time.time()-t0:.2f}s.")
