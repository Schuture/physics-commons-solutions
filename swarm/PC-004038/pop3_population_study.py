#!/usr/bin/env python3
"""
pop3_population_study.py — Complete benchmark, generalized analytical + 2D ODE growth-ceiling
theorem, continuous-time cosmological Pop III seed population synthesis (z=34 -> 21 -> 15 -> 10),
ISM-collapse & radiative-efficiency standardization sweeps, 3-level convergence audit, and
publication-grade figure generation for PC-004038.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/PC-004038/pop3_population_study.py
"""
import os
import math
import json
import time
import numpy as np
from scipy import optimize, special
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import accretion_physics as ap

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


# ===========================================================================
# PART 1: EXACT BENCHMARKS AGAINST KIYUNA (2026) & MEHTA+2026
# ===========================================================================
def run_benchmarks():
    """
    1. Kiyuna (2026, MNRAS 545, staf1935; arXiv:2506.15781):
       - Jeans radius R_cl, Jeans mass M_cl at n_H=1e7, T=1e4 K (Eqs. 3-4: 0.20 pc, 1.0e4 Msun)
       - Photon-trapping threshold n_trap at M_BH=1e3, T=1e4 K, v=0 (Eq. 78: 2.4e6 cm^-3)
       - Mass-doubling ceiling n_MD at M_BH=1e3, T=6500 K (Sec. 7: 3.3e8 cm^-3)
       - 2D BDF ODE runs: Fig. 2 (n_H=1.8e7, T=5600 K -> trapped & doubled) vs
         exact shell-ejection bifurcation (n_H=1.06e7 -> ejected with shell ON, trapped & doubled with shell OFF).
    2. Exact NFW halo confinement mass M_{h,conf}(z) against D-type rocket speed v_R ~ 46.8 km/s.
    3. Exact Novikov-Thorne radiative efficiencies eps_NT(a_*) and Madau+2014 slim-disk limits.
    """
    R_cl, M_cl, cs, rho, t_ff = ap.clump_jeans_properties(1.0e7, 1.0e4)
    w_1e3_1e4 = ap.analytical_clump_window(1000.0, T=1.0e4, T_II=4.0e4, v_over_cs=0.0, eps_0=0.10)
    w_1e3_6500 = ap.analytical_clump_window(1000.0, T=6500.0, T_II=4.0e4, v_over_cs=1.5, eps_0=0.10)

    ode_fig2 = ap.integrate_bh_clump_encounter(1000.0, 1.8e7, 5600.0, include_shell=True, shell_v_cap="v_R", max_t_tff=40.0)
    ode_bif_on = ap.integrate_bh_clump_encounter(1000.0, 1.06e7, 5600.0, include_shell=True, shell_v_cap="v_R", max_t_tff=40.0)
    ode_bif_off = ap.integrate_bh_clump_encounter(1000.0, 1.06e7, 5600.0, include_shell=False, shell_v_cap="v_R", max_t_tff=40.0)

    def solve_M_ceil(T, v_over_cs, eps_0, eta_wind_p):
        def diff(logM):
            w = ap.analytical_clump_window(10.0**logM, T=T, T_II=4.0e4, v_over_cs=v_over_cs,
                                           eps_0=eps_0, eta_wind_p=eta_wind_p)
            return math.log10(max(w["n_MD_with_wind_cm3"], 1e-30)) - math.log10(max(w["n_trap_cm3"], 1e-30))
        if diff(-2.0) <= 0.0:
            return 0.0
        return float(10.0**optimize.brentq(diff, -2.0, 9.0, xtol=1e-7))

    M_ceil_kiyuna_6500 = solve_M_ceil(6500.0, v_over_cs=2.5, eps_0=0.10, eta_wind_p=0.0)
    M_ceil_cold_500 = solve_M_ceil(500.0, v_over_cs=2.5, eps_0=0.10, eta_wind_p=0.0)
    M_conf_z21, v_R_km_s = ap.critical_confinement_halo_mass(21.0)
    M_conf_z15, _ = ap.critical_confinement_halo_mass(15.0)
    M_conf_z10, _ = ap.critical_confinement_halo_mass(10.0)

    # Madau+2014 slim-disk check at a=0.7, Mdot*c^2/L_Edd = 100 and 1e4
    L_m14_100, eps_m14_100 = ap.madau14_slim_disk_L_and_eps(100.0, a_spin=0.7)
    L_m14_1e4, eps_m14_1e4 = ap.madau14_slim_disk_L_and_eps(1.0e4, a_spin=0.7)

    return {
        "Kiyuna_Eq3_Rcl_pc_at_1e7_1e4K": R_cl / ap.PC_CM,
        "Kiyuna_Eq4_Mcl_Msun_at_1e7_1e4K": M_cl / ap.M_SUN,
        "Kiyuna_Eq78_ntrap_at_1e3_1e4K_v0": w_1e3_1e4["n_trap_cm3"],
        "Kiyuna_Sec7_nMD_at_1e3_6500K": w_1e3_6500["n_MD_cm3"],
        "Kiyuna_Fig2_n1.8e7_shellON": ode_fig2,
        "Kiyuna_ShellBif_n1.06e7_shellON": ode_bif_on,
        "Kiyuna_ShellBif_n1.06e7_shellOFF": ode_bif_off,
        "M_ceil_T6500_v2.5cs_nowind_Msun": M_ceil_kiyuna_6500,
        "M_ceil_T500_v2.5cs_nowind_Msun": M_ceil_cold_500,
        "v_R_rocket_terminal_km_s": v_R_km_s,
        "M_halo_confinement_z21_Msun": M_conf_z21,
        "M_halo_confinement_z15_Msun": M_conf_z15,
        "M_halo_confinement_z10_Msun": M_conf_z10,
        "thin_disk_eps_a0_a0.7_a0.998": [ap.thin_disk_eps(0.0), ap.thin_disk_eps(0.7), ap.thin_disk_eps(0.998)],
        "madau14_a0.7_L_over_Ledd_at_100_1e4": [L_m14_100, L_m14_1e4],
        "madau14_a0.7_eps_eff_at_100_1e4": [eps_m14_100, eps_m14_1e4],
    }


# ===========================================================================
# PART 2: GENERALIZED ANALYTICAL + 2D ODE GROWTH CEILING THEOREM
# ===========================================================================
def run_generalized_ceiling_map():
    """
    Exact closed-form Theorem 1 growth ceiling M_ceil(T, M_turb, eps_0, eta_p) demonstrating:
      1) Cold-clump bottleneck: M_ceil ~ T^(5/2) (no wind) -> T^(7/2) (wind-dominated),
         capping cold H2 clumps (T=300-500 K) at M_ceil = 13-48 Msun even at eta_p = 0!
      2) Slim-disk wind momentum collapse: M_ceil ~ [(1-eps_0)/eps_0]^2 * eta_p^(-2),
         giving a 61x spin suppression from Schwarzschild (eps_0=0.057) to Thorne (eps_0=0.321)
         and requiring collimated clump-coupled momentum eta_{p,eff} <= 10^-3 to reach 10^3-10^4 Msun!
    Plus exact 2D BDF ODE trapping boundaries n_crit(M_seed) across M_seed in [15, 1000] Msun.
    """
    def solve_M_ceil(T, v_cs, eps_0, eta_p):
        def diff(logM):
            w = ap.analytical_clump_window(10.0**logM, T=T, T_II=4.0e4, v_over_cs=v_cs,
                                           eps_0=eps_0, eta_wind_p=eta_p)
            return math.log10(max(w["n_MD_with_wind_cm3"], 1e-30)) - math.log10(max(w["n_trap_cm3"], 1e-30))
        if diff(-2.0) <= 0.0:
            return 0.0
        return float(10.0**optimize.brentq(diff, -2.0, 9.0, xtol=1e-7))

    table = []
    for T in [300.0, 500.0, 1000.0, 3000.0, 6500.0, 8000.0]:
        for eps_0 in [0.057, 0.10, 0.321]:
            for v_cs in [1.0, 2.5, 5.0]:
                row = {"T_K": T, "eps_0": eps_0, "v_over_cs": v_cs}
                for eta_p in [0.0, 5e-4, 1e-3, 3e-3, 1e-2]:
                    row[f"M_ceil_etap_{eta_p}"] = solve_M_ceil(T, v_cs, eps_0, eta_p)
                table.append(row)

    # Exact 2D BDF ODE trapping boundary n_crit(M_seed) at T=1000 K & T=5600 K,
    # comparing shell ON vs OFF and slim-disk wind eta_p = 0 vs 1e-3!
    ode_grid = []
    for T_cl in [1000.0, 5600.0]:
        for Ms in [15.0, 50.0, 100.0, 300.0, 1000.0]:
            w_ana = ap.analytical_clump_window(Ms, T=T_cl, T_II=4.0e4, v_over_cs=2.5, eps_0=0.10, eta_wind_p=0.0)
            n_hi = 0.50 * w_ana["n_MD_cm3"]
            n_lo_scan = max(1.0e2, 0.1 * w_ana["n_trap_cm3"])
            if n_hi <= n_lo_scan:
                ode_grid.append({
                    "T_K": T_cl, "M_seed_Msun": Ms,
                    "n_MD_upper_cm3": w_ana["n_MD_cm3"],
                    "n_trap_analytic_cm3": w_ana["n_trap_cm3"],
                    "n_crit_ODE_shellON_cm3": None,
                    "n_crit_ODE_shellOFF_cm3": None,
                    "doubled_at_mid_wind1e-3": False,
                    "M_fin_at_mid_nowind": Ms,
                    "M_fin_at_mid_wind1e-3": Ms,
                })
                continue

            # Bisect on log10(n_H) in [log10(n_lo_scan), log10(n_hi)] for 2D ODE gravitational capture
            # (Kiyuna 2026 criterion: BH trapped in clump -> sustained hyper-Eddington growth)
            def find_crit(inc_shell):
                grid_n = np.geomspace(n_lo_scan, min(n_hi, 20.0 * w_ana["n_trap_cm3"]), 12)
                for j, nt in enumerate(grid_n):
                    r = ap.integrate_bh_clump_encounter(Ms, float(nt), T_cl, include_shell=inc_shell, max_t_tff=30.0)
                    if r["trapped"]:
                        if j == 0:
                            return float(nt)
                        lo, hi = math.log10(grid_n[j - 1]), math.log10(nt)
                        for _ in range(5):
                            mid = 0.5 * (lo + hi)
                            rm = ap.integrate_bh_clump_encounter(Ms, 10.0**mid, T_cl, include_shell=inc_shell, max_t_tff=30.0)
                            if rm["trapped"]:
                                hi = mid
                            else:
                                lo = mid
                        return float(10.0**hi)
                return None

            n_crit_on = find_crit(True)
            n_crit_off = find_crit(False)
            n_test_mid = min(n_hi, 1.5 * (n_crit_on or w_ana["n_trap_cm3"]))
            r_mid_0 = ap.integrate_bh_clump_encounter(Ms, n_test_mid, T_cl, include_shell=True, eta_wind_p=0.0, max_t_tff=60.0)
            r_mid_w = ap.integrate_bh_clump_encounter(Ms, n_test_mid, T_cl, include_shell=True, eta_wind_p=1e-3, max_t_tff=60.0)
            ode_grid.append({
                "T_K": T_cl, "M_seed_Msun": Ms,
                "n_MD_upper_cm3": w_ana["n_MD_cm3"],
                "n_trap_analytic_cm3": w_ana["n_trap_cm3"],
                "n_crit_ODE_trap_shellON_cm3": n_crit_on,
                "n_crit_ODE_trap_shellOFF_cm3": n_crit_off,
                "trapped_at_test_nowind": r_mid_0["trapped"],
                "M_fin_at_test_nowind": r_mid_0["M_final_Msun"],
                "M_fin_at_test_wind1e-3": r_mid_w["M_final_Msun"],
                "disrupted_wind1e-3": r_mid_w["disrupted_by_wind"],
                "dt_SE_Myr_nowind": r_mid_0["super_edd_duration_Myr"],
            })
    return {"analytic_ceiling_table": table, "ode_trapping_vs_Mseed": ode_grid}


# ===========================================================================
# PART 3: COSMOLOGICAL POP III LIGHT-SEED POPULATION SYNTHESIS (z=34 -> 10)
# ===========================================================================
def sample_pop3_seeds(n_seeds, rng, imf_slope=-2.3):
    """
    Wise et al. (2012) / Mehta, Regan & Prole (2026, arXiv:2601.14395, Methods 0.5 & 0.7) Pop III IMF:
      dN / d(ln M) ~ M^(-1.3) * exp(-(M_char / M)^1.6)  <==>  dN / dM ~ M^(-2.3) * exp(-(M_char / M)^1.6),
      M in [1, 300] Msun, M_char = 20 Msun (Mehta+2026 Eq. 2 prints f(log M) dM with M^-1.3; we use the
      standard Salpeter-slope dN/dM ~ M^-2.3 as baseline and test literal M^-1.3 in Part 3b sensitivity!).
    BH formation channels (Heger & Woosley 2002 / Mehta+2026 Sec. 0.7):
      - 20 <= M_ZAMS < 40 Msun: SN channel -> remnant He-core BH mass M_bh ~ 0.45 * M_ZAMS (9-18 Msun)
      - 40 <= M_ZAMS < 140 Msun & 260 < M_ZAMS <= 300 Msun: Direct-collapse (DC) channel -> M_bh = M_ZAMS (no SN)
      - 140 <= M_ZAMS <= 260 Msun: PISN -> no BH remnant.
    """
    m_grid = np.geomspace(1.0, 300.0, 2000)
    pdf = (m_grid**(imf_slope)) * np.exp(-((20.0 / m_grid)**1.6))
    mask_bh = ((m_grid >= 20.0) & (m_grid < 140.0)) | (m_grid > 260.0)
    pdf_bh = np.where(mask_bh, pdf, 0.0)
    cdf = np.cumsum(0.5 * (pdf_bh[:-1] + pdf_bh[1:]) * np.diff(m_grid))
    cdf = np.concatenate([[0.0], cdf / cdf[-1]])
    u = rng.random(n_seeds)
    M_zams = np.interp(u, cdf, m_grid)
    is_dc = (M_zams >= 40.0)
    M_seed = np.where(is_dc, M_zams, 0.45 * M_zams)
    return M_seed, is_dc, M_zams


def sample_gravoturb_ln_n(u, sig_s, alpha_m=0.50, n_cap_ratio=1.0e9):
    """
    Exact C^1-matched mass-weighted Burkhart (2018, ApJ 863, 118) gravoturbulent ISM density PDF:
      - Turbulent core: mass-weighted lognormal s = ln(n/n_mean) ~ N(+0.5*sig_s^2, sig_s^2) for s <= s_tr
      - Self-gravitating collapse tail: p_M(s) ~ exp(-alpha_m * s) for s_tr < s <= ln(n_cap_ratio)
        with exact C^1 continuity at s_tr = (alpha_m + 0.5) * sig_s^2.
      - alpha_m = 0.50 corresponds to exact singular isothermal collapse rho ~ r^-2 (dV/dlnrho ~ rho^-1.5,
        dM/dlnrho ~ rho^-0.5); alpha_m = None recovers pure non-self-gravitating lognormal turbulence.
    """
    s_cap = np.log(np.maximum(n_cap_ratio, 10.0))
    if alpha_m is None or alpha_m > 50.0:
        z = math.sqrt(2.0) * special.erfinv(2.0 * np.clip(u, 1e-12, 1.0 - 1e-12) - 1.0)
        return np.minimum(z * sig_s + 0.5 * sig_s**2, s_cap)
    z_tr = alpha_m * sig_s
    I_LN = 0.5 * (1.0 + special.erf(z_tr / math.sqrt(2.0)))
    phi_tr = np.exp(-0.5 * z_tr**2) / math.sqrt(2.0 * math.pi)
    s_tr = (alpha_m + 0.5) * sig_s**2
    ds_max = np.maximum(s_cap - s_tr, 0.2)
    I_PL = (phi_tr / z_tr) * (1.0 - np.exp(-alpha_m * ds_max))
    p_LN = I_LN / (I_LN + I_PL)
    in_LN = u < p_LN
    u_ln = np.clip(u * (I_LN + I_PL), 1e-12, 1.0 - 1e-12)
    s_ln = math.sqrt(2.0) * special.erfinv(2.0 * u_ln - 1.0) * sig_s + 0.5 * sig_s**2
    v_pl = np.clip((u - p_LN) / np.maximum(1.0 - p_LN, 1e-12), 0.0, 1.0 - 1e-12)
    s_pl = s_tr - np.log(1.0 - v_pl * (1.0 - np.exp(-alpha_m * ds_max))) / alpha_m
    return np.where(in_LN, s_ln, s_pl)


def simulate_cosmological_pop3_ensemble(n_seeds=10000, n_steps=320, model="M0_thermal",
                                        eps_0_ref=0.10, spin_mode="fixed_0.68",
                                        eta_wind_p=0.001, seed_rng=42, b_turb=0.5,
                                        alpha_m=0.50, n0_core=0.22, f_warm_atomic=0.35,
                                        imf_slope=-2.3):
    """
    Continuous-time piecewise-deterministic Markov process (PDMP) cosmological Pop III BH
    seed ensemble (z_form in [25, 34] -> z = 21 -> 15 -> 10) in EPS-growing halos with
    mass-weighted Burkhart (2018) gravoturbulent ISM density PDFs, two-phase dense gas
    (cold H2 in minihaloes; cold H2 + warm atomic-cooling cores above M_atomic(z)),
    vorticity-damped BHL accretion (Mehta+2026 Eqs. 7-14), and explicit feedback toggles:

      - M0_noBHFB:     Mehta+2026 L15 benchmark (no BH feedback; progenitor SN + surrounding SN only).
      - M0_thermal:    Mehta+2026 L15_BHFB benchmark (+ thermal BH feedback cavity evacuation).
      - M1_progHII:    M0_thermal + progenitor Pop III HII-region evacuation delay in minihaloes.
      - M2_photo_shell: M1 + exact Kiyuna Eq. (78) photon-trapping (r_BHL > r_Str(L_Edd))
                        + D-type ionized-shell rocket ejection (minihaloes) & clump kick (atomic halos).
      - M3_slim_wind:  M2 + Hu+2022/Toyouchi+2024 slim-disk outflow Mdot = sqrt(Mdot_Edd * Mdot_BHL)
                        + clump mechanical wind momentum disruption (eta_wind_p).
      - M4_full_spin:  M3 + self-consistent Bardeen-Thorne Kerr spin evolution a_*(t) (coherent/chaotic).
    """
    rng = np.random.default_rng(seed_rng)
    M_seed, is_dc, M_zams = sample_pop3_seeds(n_seeds, rng, imf_slope=imf_slope)

    z_form = rng.uniform(25.0, 34.0, size=n_seeds)
    t_form = np.array([ap.cosmic_age_Myr(z) for z in z_form])
    logMh_form = np.clip(rng.normal(6.45, 0.35, size=n_seeds), 5.8, 7.6)

    t_start = ap.cosmic_age_Myr(34.0)
    t_z21 = ap.cosmic_age_Myr(21.0)
    t_z15 = ap.cosmic_age_Myr(15.0)
    t_z10 = ap.cosmic_age_Myr(10.0)
    t_grid = np.linspace(t_start, t_z10, n_steps + 1)
    dt_Myr = float(t_grid[1] - t_grid[0])

    z_tab = np.linspace(9.5, 36.0, 600)
    t_tab = np.array([ap.cosmic_age_Myr(z) for z in z_tab])
    z_grid = np.interp(t_grid, t_tab[::-1], z_tab[::-1])

    # Halo mass assembly histories calibrated to high-z EPS/Trac+2015:
    # 3e6 Msun at z=30 grows to ~3e9 - 3e10 Msun at z=10 (rare peaks ~1e11 Msun)
    alpha_mah = np.clip(rng.normal(0.42, 0.08, size=n_seeds), 0.22, 0.68)

    # Controlled initial spin: a_* = 0.678 gives exact Novikov-Thorne eps_NT = 0.1000!
    M_bh = M_seed.copy()
    if spin_mode in ("fixed_0.7", "fixed_0.68"):
        a_spin = np.full(n_seeds, 0.678)
    elif spin_mode == "fixed_0.0":
        a_spin = np.zeros(n_seeds)
    elif spin_mode == "fixed_0.998":
        a_spin = np.full(n_seeds, 0.998)
    elif spin_mode == "fixed_1.0":
        a_spin = np.full(n_seeds, 0.998)
    else:
        # Both coherent & chaotic spin-evolution models start from exact same a_*(0)=0.678 (eps_NT=0.100)
        # for a strictly controlled apples-to-apples comparison against fixed-spin M3!
        a_spin = np.full(n_seeds, 0.678)

    # Initial progenitor evacuation timers (SN for 20-40 Msun; HII region in minihaloes for M1+)
    t_evac = np.zeros(n_seeds)
    t_evac = np.where(~is_dc, 35.0 * (10.0**logMh_form / 3e6)**(-0.33), t_evac)
    if model not in ("M0_thermal", "M0_noBHFB"):
        hii_delay = np.where(10.0**logMh_form < 3.0e7, 15.0 * (10.0**logMh_form / 3e6)**(-0.4), 0.0)
        t_evac = np.maximum(t_evac, hii_delay)

    ejected = np.zeros(n_seeds, dtype=bool)
    t_ejected = np.zeros(n_seeds)

    # Persistent continuous-time turbulent clump state (Poisson renewal on fixed physical tau_corr_Myr)
    ism_init = np.zeros(n_seeds, dtype=bool)
    u_dens = np.full(n_seeds, 0.5)
    z_norm_T = np.zeros(n_seeds)
    u_phase = np.full(n_seeds, 0.5)
    z_ray_v = np.ones(n_seeds)
    clump_M_rem_g = np.zeros(n_seeds)
    clump_M_init_g = np.zeros(n_seeds)
    clump_R_init_cm = np.ones(n_seeds)
    clump_E_fb_cum = np.zeros(n_seeds)
    clump_P_wind_cum = np.zeros(n_seeds)
    clump_v_kick_km = np.zeros(n_seeds)
    clump_disrupted = np.zeros(n_seeds, dtype=bool)

    ever_se = np.zeros(n_seeds, dtype=bool)
    in_se_prev = np.zeros(n_seeds, dtype=bool)
    cur_ep_dur = np.zeros(n_seeds)
    cum_se_time = np.zeros(n_seeds)
    cum_alive_time = np.zeros(n_seeds)
    max_mdot_ratio = np.zeros(n_seeds)
    episode_durations = []
    ep_records = []
    cur_ep_meta = [None] * n_seeds

    thermal_se_time_z21 = 0.0
    rad_survived_time_z21 = 0.0
    thermal_se_time_z10 = 0.0
    rad_survived_time_z10 = 0.0

    snapshots = {}
    snap_targets = [("z21", t_z21), ("z15", t_z15), ("z10", t_z10)]
    snap_done = set()

    has_bh_thermal = (model != "M0_noBHFB")
    has_photo_shell = model in ("M2_photo_shell", "M3_slim_wind", "M4_full_spin")
    has_slim_wind = model in ("M3_slim_wind", "M4_full_spin")
    has_spin_evol = (model == "M4_full_spin")

    # Physical clump/eddy turnover timescale tau_corr = 8.0 Myr (>> dt_Myr = 1.22 Myr at n_steps=320,
    # ensuring strict continuous-time Poisson renewal convergence across n_steps = 160 -> 320 -> 640!)
    tau_corr_Myr = 8.0

    for step in range(n_steps):
        t_now = t_grid[step]
        z_now = z_grid[step]
        alive = (t_now >= t_form)
        if not np.any(alive):
            continue

        cum_alive_time[alive] += dt_Myr
        M_h = (10.0**logMh_form) * np.exp(alpha_mah * np.maximum(z_form - z_now, 0.0))

        M_conf_now, v_R_km = ap.critical_confinement_halo_mass(z_now)
        M_atomic_now = 3.0e7 * ((11.0 / (1.0 + z_now))**1.5)

        if np.any(ejected & alive):
            can_return = ejected & alive & (M_h >= M_conf_now)
            t_ejected[can_return] += dt_Myr
            returned = can_return & (t_ejected >= 0.15 * ap.hubble_time_Myr(z_now))
            ejected[returned] = False
            t_ejected[returned] = 0.0
            ism_init[returned] = False

        was_evac = (t_evac > 0.0)
        t_evac[alive] = np.maximum(0.0, t_evac[alive] - dt_Myr)
        just_recovered = alive & was_evac & (t_evac <= 0.0)
        ism_init[just_recovered] = False
        active_gas = alive & (~ejected) & (t_evac <= 0.0)

        idx_act = np.where(active_gas)[0]
        se_now = np.zeros(n_seeds, dtype=bool)

        if len(idx_act) > 0:
            Mh_a = M_h[idx_act]
            Mbh_a = M_bh[idx_act]
            n_mean = n0_core * ((1.0 + z_now) / 25.0)**3 * (Mh_a / 1.0e7)**0.45
            mach_turb = np.clip(2.2 * (Mh_a / 1.0e7)**0.12, 1.5, 8.0)
            sig_s = np.sqrt(np.log(1.0 + (b_turb * mach_turb)**2))

            p_renew = 1.0 - math.exp(-dt_Myr / tau_corr_Myr)
            renew_loc = (~ism_init[idx_act]) | (rng.random(len(idx_act)) < p_renew)
            if np.any(renew_loc):
                r_idx = idx_act[renew_loc]
                n_r = len(r_idx)
                u_dens[r_idx] = rng.random(size=n_r)
                z_norm_T[r_idx] = rng.normal(0.0, 1.0, size=n_r)
                u_phase[r_idx] = rng.random(size=n_r)
                z_ray_v[r_idx] = rng.rayleigh(0.65, size=n_r)
                ism_init[r_idx] = True
                clump_E_fb_cum[r_idx] = 0.0
                clump_P_wind_cum[r_idx] = 0.0
                clump_v_kick_km[r_idx] = 0.0
                clump_disrupted[r_idx] = False

            s_grav = sample_gravoturb_ln_n(u_dens[idx_act], sig_s, alpha_m=alpha_m,
                                           n_cap_ratio=1.0e10 / np.maximum(n_mean, 1e-3))
            n_H = np.minimum(n_mean * np.exp(s_grav), 1.0e10)

            # Two-phase dense gas temperature:
            # - Minihaloes (M_h < M_atomic): cold H2-cooled clumps T ~ 350-1000 K
            # - Atomic-cooling halos (M_h >= M_atomic): fraction f_warm_atomic in warm LW/shock-heated
            #   atomic cores (T ~ 5000-7500 K, Kiyuna 2026 regime), remainder cold H2/metal-cooled!
            is_warm_core = (Mh_a >= M_atomic_now) & (u_phase[idx_act] < f_warm_atomic)
            T_cold = np.clip(500.0 * (np.maximum(n_H, 10.0) / 1.0e4)**(-0.10) * np.exp(0.25 * z_norm_T[idx_act]), 250.0, 1800.0)
            T_warm = np.clip(6000.0 * np.exp(0.12 * z_norm_T[idx_act]), 3500.0, 8500.0)
            T_diff = np.clip(3500.0 * np.exp(0.25 * z_norm_T[idx_act]), 1000.0, 8500.0)
            T_gas = np.where(n_H > 1.0e3, np.where(is_warm_core, T_warm, T_cold), T_diff)

            cs_a = np.sqrt(ap.K_B * T_gas / (ap.MU_NEUTRAL * ap.M_H))
            v_rel = cs_a * np.clip(z_ray_v[idx_act] * mach_turb, 0.15, 12.0)
            mach_rel = v_rel / cs_a

            rho_a = ap.MU_NEUTRAL * ap.M_H * n_H
            R_cl_a = 0.5 * math.sqrt(math.pi) * cs_a / np.sqrt(ap.G_CGS * rho_a)
            M_cl_a = (4.0 * math.pi / 3.0) * rho_a * R_cl_a**3
            M_gas_halo = 0.10 * (ap.OMEGA_B / ap.OMEGA_M) * Mh_a * ap.M_SUN
            M_avail_fresh = np.minimum(M_cl_a, M_gas_halo)
            if np.any(renew_loc):
                r_idx = idx_act[renew_loc]
                clump_M_init_g[r_idx] = M_avail_fresh[renew_loc]
                clump_M_rem_g[r_idx] = 0.85 * M_avail_fresh[renew_loc]
                clump_R_init_cm[r_idx] = R_cl_a[renew_loc]

            omega_star = 0.5 * mach_rel
            f_vort = 1.0 / np.sqrt(1.0 + ((1.0 + omega_star**0.9) / 0.34)**2 / np.maximum((1.0 + mach_rel**2), 1.0)**2)
            f_vort = np.clip(f_vort, 0.25, 1.0)

            Mbh_g = Mbh_a * ap.M_SUN
            Mdot_BHL_amb = f_vort * 4.0 * math.pi * ap.G_CGS**2 * Mbh_g**2 * rho_a / (cs_a**2 + v_rel**2)**1.5
            L_edd_a = 4.0 * math.pi * ap.G_CGS * Mbh_g * ap.M_P * ap.C_CGS / ap.SIGMA_T
            Mdot_edd_ref = L_edd_a / (eps_0_ref * ap.C_CGS**2)
            if spin_mode == "fixed_1.0":
                eps_inst = np.full(len(idx_act), 0.42)
            elif spin_mode.startswith("fixed_"):
                eps_inst = np.full(len(idx_act), eps_0_ref)
            else:
                eps_inst = np.array([ap.thin_disk_eps(a) for a in a_spin[idx_act]])
            Mdot_edd_growth = ((1.0 - eps_inst) / eps_inst) * (L_edd_a / ap.C_CGS**2)

            clump_live = (~clump_disrupted[idx_act]) & (clump_M_rem_g[idx_act] > 0.02 * Mbh_g)

            is_thermal_se = clump_live & (Mdot_BHL_amb > Mdot_edd_ref)
            dt_th_se = float(np.sum(is_thermal_se)) * dt_Myr
            if z_now >= 21.0:
                thermal_se_time_z21 += dt_th_se
            thermal_se_time_z10 += dt_th_se

            if not has_photo_shell:
                Mdot_bh = Mdot_BHL_amb
                trapped_mask = np.ones(len(idx_act), dtype=bool)
                growth_exp = np.full(len(idx_act), 2.0)
                shell_eject_mask = np.zeros(len(idx_act), dtype=bool)
                shell_clump_kick = np.zeros(len(idx_act), dtype=bool)
            else:
                T_II = 4.0e4
                cs_II = math.sqrt(ap.K_B * T_II / (ap.MU_IONIZED * ap.M_H))
                v_R_cm = cs_II + np.sqrt(np.maximum(cs_II**2 - cs_a**2, 0.0))
                is_R = (v_rel > v_R_cm)
                is_D = (v_rel > cs_a) & (~is_R)
                disc = np.maximum((cs_a**2 + v_rel**2)**2 - 4.0 * cs_II**2 * v_rel**2, 0.0)
                delta_m = np.maximum((cs_a**2 + v_rel**2 - np.sqrt(disc)) / (2.0 * cs_II**2), 1e-6)
                rho_II = np.where(is_R, delta_m * rho_a,
                                  np.where(is_D, ((cs_a**2 + v_rel**2) / (2.0 * cs_II**2)) * rho_a,
                                           (cs_a / cs_II)**2 * rho_a))
                v_II = np.where(is_R, v_rel / delta_m,
                                np.where(is_D, cs_II, (cs_II / cs_a) * v_rel))
                Mdot_BHL_II = f_vort * 4.0 * math.pi * ap.G_CGS**2 * Mbh_g**2 * rho_II / (cs_II**2 + v_II**2)**1.5

                # Exact Kiyuna Eq. (78) photon-trapping criterion: r_BHL > r_Str(L_Edd)
                alpha_B = 2.6e-13 * (T_II / 1.0e4)**(-0.8)
                n_e_II = np.maximum(rho_II / (2.0 * ap.MU_IONIZED * ap.M_H), 1e-30)
                r_Str_Edd = (3.0 * (L_edd_a / ap.H_NU_ION) / (4.0 * math.pi * alpha_B * n_e_II**2))**(1.0 / 3.0)
                L_ion = np.minimum(L_edd_a, eps_inst * Mdot_BHL_II * ap.C_CGS**2)
                r_Str = (3.0 * (np.maximum(L_ion, 1e-30) / ap.H_NU_ION) / (4.0 * math.pi * alpha_B * n_e_II**2))**(1.0 / 3.0)
                r_BHL = 2.0 * ap.G_CGS * Mbh_g / (cs_a**2 + v_rel**2)
                trapped_mask = (r_BHL > r_Str_Edd)

                if has_slim_wind:
                    Mdot_hyper = np.sqrt(Mdot_edd_growth * Mdot_BHL_amb)
                    p_hyper = 1.5
                else:
                    Mdot_hyper = Mdot_BHL_amb
                    p_hyper = 2.0

                Mdot_bh = np.where(trapped_mask, Mdot_hyper, np.minimum(Mdot_BHL_II, Mdot_edd_growth))
                growth_exp = np.where(trapped_mask, p_hyper, np.where(Mdot_BHL_II > Mdot_edd_growth, 1.0, 2.0))

                V_vir_km = 23.4 * (Mh_a / 1.0e8)**(1.0 / 3.0) * ((1.0 + z_now) / 10.0)**0.5
                # Exact central NFW escape speed to infinity (c=4), matching ap.halo_virial_and_escape_vel_km_s
                c_nfw = 4.0
                v_esc_factor = math.sqrt(2.0 * c_nfw / (math.log(1.0 + c_nfw) - c_nfw / (1.0 + c_nfw)))
                v_esc_halo_km = v_esc_factor * V_vir_km
                v_esc_clump_km = 2.5 * (cs_a / 1e5)
                bracket_sh = 1.0 - (v_rel**2 + cs_a**2) / (2.0 * cs_II * np.maximum(v_rel, 1.0))
                f_shell_a = np.where(clump_live & is_D & (~trapped_mask) & (bracket_sh > 0.0),
                                     math.pi * ap.G_CGS * Mbh_g * rho_a * r_Str * bracket_sh, 0.0)
                a_shell = f_shell_a / Mbh_g
                clump_v_kick_km[idx_act] += (a_shell * (dt_Myr * ap.MYR_S)) / 1e5
                shell_eject_mask = (clump_v_kick_km[idx_act] > 0.5 * v_esc_halo_km) & (v_esc_halo_km < v_R_km) & (~trapped_mask)
                shell_clump_kick = (clump_v_kick_km[idx_act] > v_esc_clump_km) & (~shell_eject_mask) & (~trapped_mask)

            dt_eff_s = np.where(clump_live, dt_Myr * ap.MYR_S, 0.0)
            if has_slim_wind and eta_wind_p > 0.0:
                hyper_m = clump_live & trapped_mask & (Mdot_bh > Mdot_edd_ref)
                if np.any(hyper_m):
                    P_cl_a = clump_M_init_g[idx_act] * np.sqrt(ap.G_CGS * clump_M_init_g[idx_act] / np.maximum(clump_R_init_cm[idx_act], 1.0))
                    Pdot_out = eta_wind_p * (L_edd_a / ap.C_CGS) * np.sqrt(np.maximum(Mdot_BHL_amb / Mdot_edd_growth, 1.0))
                    P_rem = np.maximum(P_cl_a - clump_P_wind_cum[idx_act], 0.0)
                    t_rem_s = P_rem / np.maximum(Pdot_out, 1e-30)
                    dt_used = np.minimum(dt_eff_s, t_rem_s)
                    clump_P_wind_cum[idx_act] = np.where(hyper_m, clump_P_wind_cum[idx_act] + Pdot_out * dt_used, clump_P_wind_cum[idx_act])
                    clump_disrupted[idx_act] |= (hyper_m & (t_rem_s <= dt_eff_s))
                    dt_eff_s = np.where(hyper_m, dt_used, dt_eff_s)

            # Exact analytical power-law growth over dt_eff_s capped by remaining clump mass,
            # AND exact physical accretion duration dt_se_actual_s (strictly dt-invariant!)
            x_run = (Mdot_bh * dt_eff_s) / np.maximum(Mbh_g, 1.0)
            dM_p1 = Mbh_g * np.expm1(np.minimum(x_run, 20.0))
            dM_p15 = np.where(0.5 * x_run < 0.999, Mbh_g * ((1.0 - 0.5 * x_run)**(-2.0) - 1.0), 1e99)
            dM_p2 = np.where(x_run < 0.999, Mbh_g * (1.0 / (1.0 - x_run) - 1.0), 1e99)
            dM_analytic = np.where(growth_exp < 1.25, dM_p1, np.where(growth_exp < 1.75, dM_p15, dM_p2))
            dM_g = np.where(clump_live, np.minimum(dM_analytic, clump_M_rem_g[idx_act]), 0.0)
            clump_M_rem_g[idx_act] = np.maximum(0.0, clump_M_rem_g[idx_act] - dM_g)

            # Exact physical time spent accreting dM_g before clump exhaustion (inverse of power-law ODE!)
            frac_m = dM_g / np.maximum(Mbh_g, 1.0)
            tau_0_s = Mbh_g / np.maximum(Mdot_bh, 1e-30)
            t_acc_p1 = tau_0_s * np.log1p(frac_m)
            t_acc_p15 = 2.0 * tau_0_s * (1.0 - (1.0 + frac_m)**(-0.5))
            t_acc_p2 = tau_0_s * (1.0 - 1.0 / (1.0 + frac_m))
            dt_acc_exact_s = np.where(growth_exp < 1.25, t_acc_p1, np.where(growth_exp < 1.75, t_acc_p15, t_acc_p2))
            dt_se_actual_s = np.where(clump_live, np.minimum(dt_eff_s, dt_acc_exact_s), 0.0)

            mdot_ratio_step = Mdot_bh / Mdot_edd_ref
            is_se_step = clump_live & (mdot_ratio_step > 1.0) & (dt_se_actual_s > 0.0)

            # Also track exact thermal-only physical burst duration for strictly dt-invariant survival ratio
            x_th = (Mdot_BHL_amb * dt_Myr * ap.MYR_S) / np.maximum(Mbh_g, 1.0)
            dM_th_ana = np.where(x_th < 0.999, Mbh_g * (1.0 / (1.0 - x_th) - 1.0), 1e99)
            dM_th = np.where(is_thermal_se, np.minimum(dM_th_ana, clump_M_rem_g[idx_act] + dM_g), 0.0)
            dt_th_exact_s = np.where(
                is_thermal_se,
                np.minimum(dt_Myr * ap.MYR_S, (Mbh_g / np.maximum(Mdot_BHL_amb, 1e-30)) * (1.0 - 1.0 / (1.0 + dM_th / np.maximum(Mbh_g, 1.0)))),
                0.0
            )
            dt_th_se_exact = float(np.sum(dt_th_exact_s)) / ap.MYR_S
            # Replace raw dt_th_se added earlier with exact physical duration!
            if z_now >= 21.0:
                thermal_se_time_z21 += (dt_th_se_exact - dt_th_se)
            thermal_se_time_z10 += (dt_th_se_exact - dt_th_se)

            dt_rad_surv = float(np.sum(np.where(is_thermal_se & is_se_step, dt_se_actual_s / ap.MYR_S, 0.0)))
            if z_now >= 21.0:
                rad_survived_time_z21 += dt_rad_surv
            rad_survived_time_z10 += dt_rad_surv

            M_new_Msun = Mbh_a + (dM_g / ap.M_SUN)
            if has_spin_evol:
                coh = (spin_mode == "coherent")
                for loc_i, glob_i in enumerate(idx_act):
                    if M_new_Msun[loc_i] > Mbh_a[loc_i] * 1.001:
                        a_spin[glob_i] = ap.advance_kerr_spin(a_spin[glob_i], Mbh_a[loc_i], M_new_Msun[loc_i], coherent=coh)
            M_bh[idx_act] = M_new_Msun

            max_mdot_ratio[idx_act] = np.maximum(max_mdot_ratio[idx_act], np.where(is_se_step, mdot_ratio_step, 0.0))
            se_now[idx_act] = is_se_step
            ever_se[idx_act] |= is_se_step

            # Thermal BH feedback cavity evacuation (Mehta+2026 L15_BHFB: f_c=0.10 vs clump binding energy)
            if has_bh_thermal:
                f_c = 0.10
                L_se_est = np.where(mdot_ratio_step > 1.0,
                                    L_edd_a * (1.0 + np.log(np.maximum(mdot_ratio_step, 1.0))),
                                    eps_inst * Mdot_bh * ap.C_CGS**2)
                clump_E_fb_cum[idx_act] += np.where(is_se_step, f_c * L_se_est * dt_se_actual_s, 0.0)
                V_vir_cgs = 23.4e5 * (Mh_a / 1.0e8)**(1.0 / 3.0) * ((1.0 + z_now) / 10.0)**0.5
                E_bind_clump = 0.5 * clump_M_init_g[idx_act] * (3.3 * cs_a**2 + 0.15 * V_vir_cgs**2)
                bh_evac = (clump_E_fb_cum[idx_act] > E_bind_clump) & is_se_step
                t_evac[idx_act] = np.where(bh_evac, np.maximum(t_evac[idx_act], 0.25 * ap.hubble_time_Myr(z_now)), t_evac[idx_act])

            if has_photo_shell:
                if np.any(shell_eject_mask):
                    ejected[idx_act[shell_eject_mask]] = True
                    t_ejected[idx_act[shell_eject_mask]] = 0.0
                if np.any(shell_clump_kick):
                    t_evac[idx_act[shell_clump_kick]] = np.maximum(
                        t_evac[idx_act[shell_clump_kick]], 0.05 * ap.hubble_time_Myr(z_now)
                    )

            rate_sn_Myr = np.clip((0.08 / 2.5) * (Mh_a / 1.0e7)**(-0.45), 0.0008, 0.08)
            p_sn_ext = 1.0 - np.exp(-rate_sn_Myr * dt_Myr)
            sn_hit = rng.random(len(idx_act)) < p_sn_ext
            if np.any(sn_hit):
                t_evac[idx_act[sn_hit]] = np.maximum(t_evac[idx_act[sn_hit]], 12.0 * (Mh_a[sn_hit] / 1e7)**(-0.25))

            for loc_i, glob_i in enumerate(idx_act):
                if is_se_step[loc_i]:
                    step_dur = float(dt_se_actual_s[loc_i] / ap.MYR_S)
                    cum_se_time[glob_i] += step_dur
                    cur_ep_dur[glob_i] += step_dur
                    if not in_se_prev[glob_i]:
                        cur_ep_meta[glob_i] = [float(M_seed[glob_i]), bool(is_dc[glob_i]),
                                               float(n_H[loc_i]), float(mach_rel[loc_i]),
                                               float(T_gas[loc_i]), float(Mbh_a[loc_i]), 0.0]
                    if cur_ep_meta[glob_i] is not None:
                        cur_ep_meta[glob_i][6] += float(dM_g[loc_i] / ap.M_SUN)

        ended = in_se_prev & (~se_now)
        for glob_i in np.where(ended)[0]:
            episode_durations.append(float(cur_ep_dur[glob_i]))
            if cur_ep_meta[glob_i] is not None:
                m0, dc0, n0, ma0, t0, mb0, dm0 = cur_ep_meta[glob_i]
                ep_records.append((m0, dc0, n0, ma0, t0, mb0, float(cur_ep_dur[glob_i]), dm0))
            cur_ep_dur[glob_i] = 0.0
            cur_ep_meta[glob_i] = None
        in_se_prev = se_now.copy()

        t_next = t_grid[step + 1]
        for sname, t_snap in snap_targets:
            if sname not in snap_done and t_next >= t_snap - 1e-6:
                snap_done.add(sname)
                al = (t_next >= t_form)
                dM = M_bh[al] - M_seed[al]
                ratio_M = M_bh[al] / M_seed[al]
                dc_al = is_dc[al]
                sn_al = ~dc_al
                snapshots[sname] = {
                    "N_alive": int(np.sum(al)),
                    "f_SE_ever": float(np.mean(ever_se[al])),
                    "f_SE_DC": float(np.mean(ever_se[al][dc_al])) if np.any(dc_al) else 0.0,
                    "f_SE_SN": float(np.mean(ever_se[al][sn_al])) if np.any(sn_al) else 0.0,
                    "f_doubled": float(np.mean(ratio_M >= 2.0)),
                    "f_doubled_DC": float(np.mean(ratio_M[dc_al] >= 2.0)) if np.any(dc_al) else 0.0,
                    "f_doubled_SN": float(np.mean(ratio_M[sn_al] >= 2.0)) if np.any(sn_al) else 0.0,
                    "f_gt_1e3Msun": float(np.mean(M_bh[al] >= 1.0e3)),
                    "f_gt_1e4Msun": float(np.mean(M_bh[al] >= 1.0e4)),
                    "f_gt_1e5Msun": float(np.mean(M_bh[al] >= 1.0e5)),
                    "duty_cycle_SE_all": float(np.sum(cum_se_time[al]) / max(np.sum(cum_alive_time[al]), 1e-9)),
                    "duty_cycle_SE_given_SE": float(np.mean(cum_se_time[al & ever_se] / np.maximum(cum_alive_time[al & ever_se], 1e-9))) if np.any(al & ever_se) else 0.0,
                    "M_final_max_Msun": float(np.max(M_bh[al])),
                    "M_final_p99_Msun": float(np.percentile(M_bh[al], 99)),
                    "M_final_p999_Msun": float(np.percentile(M_bh[al], 99.9)),
                    "dM_over_Mseed_median_given_SE": float(np.median(dM[ever_se[al]] / M_seed[al][ever_se[al]])) if np.any(ever_se[al]) else 0.0,
                    "dM_over_Mseed_p90_given_SE": float(np.percentile(dM[ever_se[al]] / M_seed[al][ever_se[al]], 90)) if np.any(ever_se[al]) else 0.0,
                    "frac_ejected_now": float(np.mean(ejected[al])),
                }

    for glob_i in np.where(in_se_prev)[0]:
        episode_durations.append(float(cur_ep_dur[glob_i]))
        if cur_ep_meta[glob_i] is not None:
            m0, dc0, n0, ma0, t0, mb0, dm0 = cur_ep_meta[glob_i]
            ep_records.append((m0, dc0, n0, ma0, t0, mb0, float(cur_ep_dur[glob_i]), dm0))

    ep_arr = np.array(episode_durations) if len(episode_durations) > 0 else np.array([0.0])

    cond_Mseed = {}
    bins_m = [(8, 20, "8-20_SN"), (40, 80, "40-80_DC"), (80, 140, "80-140_DC"), (260, 300, "260-300_DC")]
    for lo, hi, lab in bins_m:
        mk = (M_seed >= lo) & (M_seed <= hi)
        if np.any(mk):
            cond_Mseed[lab] = {
                "N": int(np.sum(mk)),
                "f_SE_ever_z10": float(np.mean(ever_se[mk])),
                "f_doubled_z10": float(np.mean(M_bh[mk] >= 2.0 * M_seed[mk])),
                "f_gt_1e3_z10": float(np.mean(M_bh[mk] >= 1.0e3)),
                "f_gt_1e4_z10": float(np.mean(M_bh[mk] >= 1.0e4)),
                "M_max_z10": float(np.max(M_bh[mk])),
                "median_cum_SE_Myr_given_SE": float(np.median(cum_se_time[mk & ever_se])) if np.any(mk & ever_se) else 0.0,
            }

    if len(ep_records) > 0:
        rec = np.array([[r[2], r[3], r[4], r[6], r[7]] for r in ep_records])
        warm_m = rec[:, 2] >= 3000.0
        ep_env_stats = {
            "N_episodes": int(len(ep_records)),
            "N_episodes_warm_ge3000K": int(np.sum(warm_m)),
            "median_nH_cm3": float(np.median(rec[:, 0])),
            "p10_p90_nH_cm3": [float(np.percentile(rec[:, 0], 10)), float(np.percentile(rec[:, 0], 90))],
            "median_mach_rel": float(np.median(rec[:, 1])),
            "p10_p90_mach_rel": [float(np.percentile(rec[:, 1], 10)), float(np.percentile(rec[:, 1], 90))],
            "median_T_K": float(np.median(rec[:, 2])),
            "median_dur_Myr": float(np.median(ep_arr)),
            "p10_p90_dur_Myr": [float(np.percentile(ep_arr, 10)), float(np.percentile(ep_arr, 90))],
            "warm_median_T_K": float(np.median(rec[warm_m, 2])) if np.any(warm_m) else 0.0,
            "warm_median_dur_Myr": float(np.median(rec[warm_m, 3])) if np.any(warm_m) else 0.0,
            "warm_median_dM_Msun": float(np.median(rec[warm_m, 4])) if np.any(warm_m) else 0.0,
        }
    else:
        ep_env_stats = {"N_episodes": 0}

    return {
        "model": model,
        "eps_0_ref": eps_0_ref,
        "spin_mode": spin_mode,
        "eta_wind_p": eta_wind_p,
        "alpha_m": alpha_m,
        "f_warm_atomic": f_warm_atomic,
        "n_seeds": n_seeds,
        "n_steps": n_steps,
        "dt_Myr": dt_Myr,
        "snapshots": snapshots,
        "thermal_SE_survival_frac_z21": (rad_survived_time_z21 / max(thermal_se_time_z21, 1e-9)),
        "thermal_SE_survival_frac_z10": (rad_survived_time_z10 / max(thermal_se_time_z10, 1e-9)),
        "thermal_SE_time_Myr_z21": thermal_se_time_z21,
        "rad_survived_time_Myr_z21": rad_survived_time_z21,
        "episode_env_stats": ep_env_stats,
        "cond_by_Mseed_z10": cond_Mseed,
    }


def run_convergence_audit():
    """
    3-level convergence audit (Coarse / Baseline / Refined+1) on BOTH:
      1) Exact 2D Kiyuna BDF ODE encounter (rtol = 1e-4, 1e-6, 1e-8)
      2) Continuous-time cosmological Pop III PDMP ensemble:
           Coarse (n_seeds=5000, n_steps=80) -> Baseline (10000, 160) -> Refined+1 (20000, 320)
         for M2_photo_shell (testing f_SE, f_doubled, duty_cycle, survival_frac at z=10).
    """
    ode_conv = []
    for lab, rt, at in [("Coarse", 1e-4, 1e-7), ("Baseline", 1e-6, 1e-9), ("Refined+1", 1e-8, 1e-11)]:
        r = ap.integrate_bh_clump_encounter(1000.0, 1.8e7, 5600.0, include_shell=True, rtol=rt, atol=at, max_t_tff=40.0)
        ode_conv.append({
            "level": lab, "rtol": rt,
            "M_final_Msun": r["M_final_Msun"],
            "super_edd_dur_Myr": r["super_edd_duration_Myr"],
        })

    pop_conv_m0 = []
    pop_conv_m2 = []
    for lab, ns, nst in [("Coarse", 5000, 160), ("Baseline", 10000, 320), ("Refined+1", 20000, 640)]:
        r0 = simulate_cosmological_pop3_ensemble(n_seeds=ns, n_steps=nst, model="M0_thermal",
                                                 eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0, seed_rng=101)
        pop_conv_m0.append({
            "level": lab, "n_seeds": ns, "n_steps": nst, "dt_Myr": r0["dt_Myr"],
            "f_SE_z10": r0["snapshots"]["z10"]["f_SE_ever"],
            "f_doubled_z10": r0["snapshots"]["z10"]["f_doubled"],
            "duty_cycle_SE_z10": r0["snapshots"]["z10"]["duty_cycle_SE_all"],
        })
        r2 = simulate_cosmological_pop3_ensemble(n_seeds=ns, n_steps=nst, model="M2_photo_shell",
                                                 eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0, seed_rng=101)
        pop_conv_m2.append({
            "level": lab, "n_seeds": ns, "n_steps": nst, "dt_Myr": r2["dt_Myr"],
            "f_SE_z10": r2["snapshots"]["z10"]["f_SE_ever"],
            "f_doubled_z10": r2["snapshots"]["z10"]["f_doubled"],
            "duty_cycle_SE_z10": r2["snapshots"]["z10"]["duty_cycle_SE_all"],
            "survival_frac_z10": r2["thermal_SE_survival_frac_z10"],
        })

    return {"ode_convergence": ode_conv, "population_convergence_M0_thermal": pop_conv_m0, "population_convergence_M2_photo": pop_conv_m2}


def make_figures(ceil_map, models_out, eps_out):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Generalized Growth Ceiling M_ceil vs slim-disk wind coupling eta_{p,eff} across T & eps_0
    fig, ax = plt.subplots(figsize=(7.0, 4.6), dpi=160)
    etaps = np.geomspace(5e-5, 0.05, 65)
    for T, ls in [(6500.0, "-"), (3000.0, "-."), (1000.0, "--")]:
        for eps0, col in [(0.057, "tab:blue"), (0.10, "black"), (0.321, "crimson")]:
            if T == 3000.0 and eps0 != 0.10:
                continue
            mvals = []
            for ep in etaps:
                def diff(logM):
                    w = ap.analytical_clump_window(10.0**logM, T=T, T_II=4.0e4, v_over_cs=2.5, eps_0=eps0, eta_wind_p=ep)
                    return math.log10(max(w["n_MD_with_wind_cm3"], 1e-30)) - math.log10(max(w["n_trap_cm3"], 1e-30))
                if diff(-1.0) <= 0.0:
                    mvals.append(np.nan)
                else:
                    mvals.append(10.0**optimize.brentq(diff, -1.0, 9.0, xtol=1e-5))
            ax.loglog(etaps, mvals, ls=ls, color=col, lw=1.9,
                      label=rf"$T={int(T)}\,$K, $\epsilon_0={eps0}$")
    ax.axhline(29104.0, color="gray", ls=":", lw=1.2, label=r"No-wind atomic ceiling ($T=6500\,$K, $2.9\times 10^4\,M_\odot$)")
    ax.axhspan(40.0, 300.0, color="tab:green", alpha=0.09, label=r"Direct-collapse Pop III seed range ($40$--$300\,M_\odot$)")
    ax.set_xlabel(r"Clump-coupled slim-disk wind momentum fraction $\eta_{p,\rm eff}$")
    ax.set_ylabel(r"Super-Eddington growth ceiling $M_{\rm ceil}\;[M_\odot]$")
    ax.set_title(r"Theorem 1: Generalized Pop III Growth Ceiling ($v/c_s = 2.5$)")
    ax.set_ylim(10.0, 4e5)
    ax.legend(fontsize=7.6, ncol=2, loc="upper right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_generalized_growth_ceiling.png"))
    plt.close(fig)

    # Fig 2: Feedback ladder across M0..M4 at z=21, 15, 10 (f_SE & f_doubled)
    names = ["M0_noBHFB", "M0_thermal", "M1_progHII", "M2_photo_shell", "M3_slim_wind", "M3_wind_strong", "M4_coh_spin"]
    short = ["No BHFB\n(L15)", "Thermal\n(L15_BHFB)", "+Prog\nHII", "+Photo/\nShell", "+Slim\n(1e-3)", "+Strong\n(1e-2)", "+Coh.\nSpin"]
    x = np.arange(len(names))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4), dpi=160)
    for zkey, col, mk in [("z21", "tab:orange", "o"), ("z15", "tab:blue", "s"), ("z10", "black", "^")]:
        f_se = [100.0 * models_out[k]["snapshots"][zkey]["f_SE_ever"] for k in names]
        f_db = [100.0 * models_out[k]["snapshots"][zkey]["f_doubled"] for k in names]
        ax1.semilogy(x, np.maximum(f_se, 3e-3), f"{mk}-", color=col, lw=2.0, label=f"$z={zkey[1:]}$")
        ax2.semilogy(x, np.maximum(f_db, 3e-3), f"{mk}-", color=col, lw=2.0, label=f"$z={zkey[1:]}$")
    ax1.set_xticks(x); ax1.set_xticklabels(short, fontsize=8.0)
    ax2.set_xticks(x); ax2.set_xticklabels(short, fontsize=8.0)
    ax1.set_ylabel(r"Cumulative super-Eddington fraction $f_{\rm SE}$ [%]")
    ax2.set_ylabel(r"Cumulative mass-doubling fraction $f_{\times 2}$ [%]")
    ax1.set_title(r"Feedback Ladder: Super-Eddington Fraction ($\epsilon_0=0.10$)")
    ax2.set_title(r"Feedback Ladder: Mass Doubling ($\epsilon_0=0.10$)")
    ax2.axhline(1.5, color="tab:purple", ls=":", lw=1.3, label="Mehta+26 L15 (1.5%, z=21)")
    ax2.axhline(0.6, color="tab:red", ls="--", lw=1.3, label="Mehta+26 L15_BHFB (0.6%, z=21)")
    ax1.set_ylim(2e-3, 100.0); ax2.set_ylim(2e-3, 100.0)
    ax1.legend(fontsize=8.2, loc="lower left", framealpha=0.92)
    ax2.legend(fontsize=7.6, loc="upper right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_feedback_ladder.png"))
    plt.close(fig)

    # Fig 3: Radiative efficiency standardization & seed-mass dependence at z=10
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.3), dpi=160)
    eps_list = [0.057, 0.10, 0.321, 0.42]
    for m_label, col, ls in [("M0_thermal", "tab:orange", "--"), ("M2_photo_shell", "tab:blue", "-"), ("M3_slim_wind", "black", "-")]:
        vals = [100.0 * eps_out[f"{m_label}_eps{e}"]["snapshots"]["z10"]["f_SE_ever"] for e in eps_list]
        ax1.semilogy(eps_list, np.maximum(vals, 1e-2), "o", linestyle=ls, color=col, lw=2.0, label=m_label)
    ax1.set_xlabel(r"Reference radiative efficiency $\epsilon_0$ ($\dot{M}_{\rm Edd}=L_{\rm Edd}/(\epsilon_0 c^2)$)")
    ax1.set_ylabel(r"Cumulative $f_{\rm SE}(z=10)$ [%]")
    ax1.set_title(r"Efficiency Standardization ($\epsilon_0 \in \{0.057, 0.10, 0.321, 0.42\}$)")
    ax1.legend(fontsize=8.3, loc="center right")

    mbins = ["8-20_SN", "40-80_DC", "80-140_DC", "260-300_DC"]
    xm = np.arange(len(mbins))
    for m_label, col, mk in [("M0_thermal", "tab:orange", "s"), ("M2_photo_shell", "tab:blue", "o"), ("M3_slim_wind", "black", "^")]:
        vals = [100.0 * models_out[m_label]["cond_by_Mseed_z10"][b]["f_doubled_z10"] for b in mbins]
        ax2.semilogy(xm, np.maximum(vals, 3e-3), f"{mk}-", color=col, lw=2.0, label=m_label)
    ax2.set_xticks(xm)
    ax2.set_xticklabels(["8-20 $M_\\odot$\n(SN)", "40-80 $M_\\odot$\n(DC)", "80-140 $M_\\odot$\n(DC)", "260-300 $M_\\odot$\n(DC)"], fontsize=8.5)
    ax2.set_ylabel(r"Mass-doubling fraction at $z=10$ [%]")
    ax2.set_title(r"Seed-Mass & Progenitor-Channel Dependence ($z=10$)")
    ax2.set_ylim(2e-3, 100.0)
    ax2.legend(fontsize=8.3, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_efficiency_and_seed_mass.png"))
    plt.close(fig)


def main():
    t0 = time.time()
    print("[PC-004038] Running Part 1: Benchmarks (Kiyuna 2026 & Mehta+2026)...", flush=True)
    bench = run_benchmarks()

    print("[PC-004038] Running Part 2: Generalized Analytical + 2D BDF ODE Growth Ceiling Map...", flush=True)
    ceil_map = run_generalized_ceiling_map()

    print("[PC-004038] Running Part 3: Cosmological Pop III Ensemble Across Feedback Ladder (N=10,000, n_steps=320)...", flush=True)
    models_out = {
        "M0_noBHFB":      simulate_cosmological_pop3_ensemble(10000, 320, "M0_noBHFB",      0.10, "fixed_0.68", 0.0,   seed_rng=42),
        "M0_thermal":     simulate_cosmological_pop3_ensemble(10000, 320, "M0_thermal",     0.10, "fixed_0.68", 0.0,   seed_rng=42),
        "M1_progHII":     simulate_cosmological_pop3_ensemble(10000, 320, "M1_progHII",     0.10, "fixed_0.68", 0.0,   seed_rng=42),
        "M2_photo_shell": simulate_cosmological_pop3_ensemble(10000, 320, "M2_photo_shell", 0.10, "fixed_0.68", 0.0,   seed_rng=42),
        "M3_slim_wind":   simulate_cosmological_pop3_ensemble(10000, 320, "M3_slim_wind",   0.10, "fixed_0.68", 0.001, seed_rng=42),
        "M3_wind_strong": simulate_cosmological_pop3_ensemble(10000, 320, "M3_slim_wind",   0.10, "fixed_0.68", 0.01,  seed_rng=42),
        "M4_coh_spin":    simulate_cosmological_pop3_ensemble(10000, 320, "M4_full_spin",   0.10, "coherent",   0.001, seed_rng=42),
        "M4_chaotic_spin":simulate_cosmological_pop3_ensemble(10000, 320, "M4_full_spin",   0.10, "chaotic",    0.001, seed_rng=42),
    }

    print("[PC-004038] Running Part 3b: ISM Tail, Two-Phase Warm-Core & IMF-Slope Sensitivity...", flush=True)
    ism_sens = {
        "M2_alpha0.50_fwarm0.35_base_W12": models_out["M2_photo_shell"],
        "M2_alpha0.50_fwarm0.35_topheavy_M1.3": simulate_cosmological_pop3_ensemble(10000, 320, "M2_photo_shell", 0.10, "fixed_0.68", 0.0, seed_rng=42, alpha_m=0.50, f_warm_atomic=0.35, imf_slope=-1.3),
        "M2_alpha0.50_fwarm0.00_cold": simulate_cosmological_pop3_ensemble(10000, 320, "M2_photo_shell", 0.10, "fixed_0.68", 0.0, seed_rng=42, alpha_m=0.50, f_warm_atomic=0.00),
        "M2_alpha0.50_fwarm1.00_warm": simulate_cosmological_pop3_ensemble(10000, 320, "M2_photo_shell", 0.10, "fixed_0.68", 0.0, seed_rng=42, alpha_m=0.50, f_warm_atomic=1.00),
        "M2_alpha0.75_fwarm0.35":      simulate_cosmological_pop3_ensemble(10000, 320, "M2_photo_shell", 0.10, "fixed_0.68", 0.0, seed_rng=42, alpha_m=0.75, f_warm_atomic=0.35),
        "M2_alpha1.00_fwarm0.35":      simulate_cosmological_pop3_ensemble(10000, 320, "M2_photo_shell", 0.10, "fixed_0.68", 0.0, seed_rng=42, alpha_m=1.00, f_warm_atomic=0.35),
        "M2_pureLN_fwarm0.35":         simulate_cosmological_pop3_ensemble(10000, 320, "M2_photo_shell", 0.10, "fixed_0.68", 0.0, seed_rng=42, alpha_m=None, f_warm_atomic=0.35),
    }

    print("[PC-004038] Running Part 4: Reference Radiative Efficiency Standardization (eps_0 = 0.057, 0.10, 0.321, 0.42)...", flush=True)
    eps_out = {}
    sm_map = {0.057: "fixed_0.0", 0.10: "fixed_0.68", 0.321: "fixed_0.998", 0.42: "fixed_1.0"}
    for m_name, eta_p in [("M0_thermal", 0.0), ("M2_photo_shell", 0.0), ("M3_slim_wind", 0.001)]:
        for e0 in [0.057, 0.10, 0.321, 0.42]:
            eps_out[f"{m_name}_eps{e0}"] = simulate_cosmological_pop3_ensemble(
                10000, 320, m_name, e0, sm_map[e0], eta_p, seed_rng=42
            )

    print("[PC-004038] Running Part 5: 3-Level Convergence Audit (Coarse / Baseline / Refined+1)...", flush=True)
    conv = run_convergence_audit()

    print("[PC-004038] Generating Figures...", flush=True)
    make_figures(ceil_map, models_out, eps_out)

    # Omit wall-clock runtime_s from results_summary.json for strict bit-for-bit SHA-256 reproducibility
    elapsed_s = time.time() - t0
    full = {
        "part1_benchmarks": bench,
        "part2_generalized_ceiling": ceil_map,
        "part3_feedback_ladder": models_out,
        "part3b_ism_sensitivity": ism_sens,
        "part4_efficiency_standardization": eps_out,
        "part5_convergence_audit": conv,
    }
    out_path = os.path.join(BASE_DIR, "results_summary.json")
    with open(out_path, "w") as fp:
        json.dump(full, fp, indent=2)
    print(f"[PC-004038] Complete in {elapsed_s:.1f}s! Saved {out_path}")


if __name__ == "__main__":
    main()
