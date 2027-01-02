#!/usr/bin/env python3
"""
pop3_population_study.py — Complete benchmark, generalized analytical + 2D ODE growth-ceiling
upper bound, multi-seed continuous-time cosmological Pop III seed population synthesis
(z=34 -> 21 -> 15 -> 10), ISM/thermal-evacuation/IMF & radiative-efficiency standardization
sweeps, 3-level convergence audit, and publication-grade figure generation for PC-004038.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 pop3_population_study.py

Set PC004038_WORKERS=1 (or 2, default min(2, cpu_count)) to control worker processes;
all outputs are assembled in deterministic seed order for bit-for-bit reproducibility.
"""
import os
import math
import json
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy import optimize, special, stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import accretion_physics as ap

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

# 20 independent N=10,000 realizations (N_tot = 200,000 Pop III seeds):
# includes seed 42 (original single run), seeds [42, 1, 2] (reviewer 3-seed n_steps subset),
# seeds [42, 1..5] (reviewer 6-seed subset), plus 14 additional independent seeds 6..19.
ENSEMBLE_SEEDS_20 = [42] + list(range(1, 20))
REVIEWER_SUBSET_3 = [42, 1, 2]
REVIEWER_SUBSET_6 = [42, 1, 2, 3, 4, 5]
SENS_SEEDS_10 = [42] + list(range(1, 10))
BASELINE_N_STEPS = 640


# ===========================================================================
# STATISTICAL HELPERS (EXACT WILSON CI & PAIRED-SEED COMPARISONS)
# ===========================================================================
def wilson_ci(k, n, z=1.959963984540054):
    """Exact 95% Wilson score confidence interval [lo, hi] for binomial proportion k / n."""
    if n <= 0:
        return [0.0, 0.0]
    p = float(k) / float(n)
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n)) / denom
    return [float(max(0.0, center - half)), float(min(1.0, center + half))]


def dist_summary(vals):
    """Summary statistics across realizations: mean, std, median, IQR, min, max."""
    arr = np.asarray(vals, dtype=float)
    return {
        "mean": float(np.mean(arr)),
        "std": float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0,
        "median": float(np.median(arr)),
        "iqr": [float(np.percentile(arr, 25)), float(np.percentile(arr, 75))],
        "min": float(np.min(arr)),
        "max": float(np.max(arr)),
    }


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
       - Explicit contrast between our looser photon-trapping + mass-doubling upper bound
         (29,104 Msun at T=6500 K, v/c_s=2.5) and Kiyuna's stricter 3-condition BH-capture ceiling (~10^4 Msun).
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

    M_ceil_looser_6500 = solve_M_ceil(6500.0, v_over_cs=2.5, eps_0=0.10, eta_wind_p=0.0)
    M_ceil_cold_500 = solve_M_ceil(500.0, v_over_cs=2.5, eps_0=0.10, eta_wind_p=0.0)
    M_ceil_cold_300 = solve_M_ceil(300.0, v_over_cs=2.5, eps_0=0.10, eta_wind_p=0.0)
    kiyuna_ref = ap.kiyuna_capture_ceiling_reference(T=6500.0, T_II=4.0e4)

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
        "M_ceil_looser_PT_T6500_v2.5cs_nowind_Msun": M_ceil_looser_6500,
        "M_ceil_looser_PT_T500_v2.5cs_nowind_Msun": M_ceil_cold_500,
        "M_ceil_looser_PT_T300_v2.5cs_nowind_Msun": M_ceil_cold_300,
        "ceiling_comparison_vs_Kiyuna2026_T6500": kiyuna_ref,
        "v_R_rocket_terminal_km_s": v_R_km_s,
        "M_halo_confinement_z21_Msun": M_conf_z21,
        "M_halo_confinement_z15_Msun": M_conf_z15,
        "M_halo_confinement_z10_Msun": M_conf_z10,
        "thin_disk_eps_a0_a0.7_a0.998": [ap.thin_disk_eps(0.0), ap.thin_disk_eps(0.7), ap.thin_disk_eps(0.998)],
        "madau14_a0.7_L_over_Ledd_at_100_1e4": [L_m14_100, L_m14_1e4],
        "madau14_a0.7_eps_eff_at_100_1e4": [eps_m14_100, eps_m14_1e4],
    }


# ===========================================================================
# PART 2: GENERALIZED ANALYTICAL + 2D ODE GROWTH-CEILING UPPER BOUND
# ===========================================================================
def run_generalized_ceiling_map():
    """
    Closed-form necessary upper bound M_ceil(T, M_turb, eps_0, eta_p) combining mass doubling
    (Kiyuna Eq. 5), fixed-Mach photon trapping (Eq. 78 with D-type jump), and outflow momentum
    survival (Sec. 6.4 Eqs. 54-58). Deliberately omits Kiyuna's stricter clump-lifetime and
    dynamical BH-trapping (capture) conditions, so it is a looser upper bound than Kiyuna's
    ~10^4 Msun ceiling at 6500 K while ruling out cold H2 doubling and uncollimated winds a fortiori.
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
                    "n_crit_ODE_trap_shellON_cm3": None,
                    "n_crit_ODE_trap_shellOFF_cm3": None,
                    "trapped_at_test_nowind": False,
                    "M_fin_at_test_nowind": Ms,
                    "M_fin_at_test_wind1e-3": Ms,
                    "disrupted_wind1e-3": False,
                    "dt_SE_Myr_nowind": 0.0,
                })
                continue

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
    return {
        "ceiling_comparison_vs_Kiyuna2026_T6500": ap.kiyuna_capture_ceiling_reference(T=6500.0, T_II=4.0e4),
        "analytic_ceiling_table": table,
        "ode_trapping_vs_Mseed": ode_grid,
    }


# ===========================================================================
# PART 3: COSMOLOGICAL POP III LIGHT-SEED POPULATION SYNTHESIS (z=34 -> 10)
# ===========================================================================
def sample_pop3_seeds(n_seeds, rng, imf_slope=-2.3):
    """
    Wise et al. (2012) / Mehta, Regan & Prole (2026, arXiv:2601.14395, Methods 0.5 & 0.7) Pop III IMF:
      dN / dM ~ M^(-2.3) * exp(-(M_char / M)^1.6), M in [1, 300] Msun, M_char = 20 Msun
      (also tested at literal M^-1.3 dM in Part 3b sensitivity).
    BH formation channels (Heger & Woosley 2002 / Mehta+2026 Sec. 0.7):
      - 20 <= M_ZAMS < 40 Msun: SN channel -> M_bh = 0.45 * M_ZAMS (9-18 Msun)
      - 40 <= M_ZAMS < 140 Msun & 260 < M_ZAMS <= 300 Msun: Direct-collapse (DC) -> M_bh = M_ZAMS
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
      - alpha_m = 0.50 corresponds to singular isothermal collapse rho ~ r^-2; alpha_m = None is pure lognormal.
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


def simulate_cosmological_pop3_ensemble(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M0_thermal",
                                        eps_0_ref=0.10, spin_mode="fixed_0.68",
                                        eta_wind_p=0.0, seed_rng=42, b_turb=0.5,
                                        alpha_m=0.50, n0_core=0.22, f_warm_atomic=0.35,
                                        imf_slope=-2.3, bh_evac_mode="physical",
                                        tau_th_Myr=1.0, thermal_evac_when_trapped=None,
                                        crn_synced=False, cold_eos="baseline_250K",
                                        vel_scale=1.0, ext_sn_scale=1.0,
                                        kiyuna_strict_mode="none",
                                        return_raw_episodes=False):
    """
    Continuous-time piecewise-deterministic Markov process (PDMP) cosmological Pop III BH
    seed ensemble (z_form in [25, 34] -> z = 21 -> 15 -> 10) in EPS-growing halos with
    mass-weighted Burkhart (2018) gravoturbulent ISM density PDFs, two-phase dense gas,
    vorticity-damped BHL accretion (Mehta+2026 Eqs. 7-14), and cleanly separated feedback rungs:

      - M0_noBHFB:                Mehta+2026 L15 benchmark (no BH feedback; full BHL).
      - M0_thermal:               Mehta+2026 L15_BHFB benchmark (+ converged continuous-time
                                  thermal cavity blow-out tau_th_Myr = 1.0 Myr).
      - M1_progHII:               M0_thermal + progenitor Pop III HII evacuation in minihaloes.
      - M2a_photo_shell_fullBHL:  M1 + exact Kiyuna Eq. (78) photon-trapping + D-type shell kicks,
                                  keeping UNTHROTTLED full BHL rate Mdot_BHL for trapped seeds
                                  and eta_p = 0 (no unresolved M0_thermal bh_evac during trapped bursts).
      - M2b_photo_shell_Kiyuna:   M1 + photoionization + shell kicks + Kiyuna (2026) Eqs. (81, 83)
                                  outflow-reduced hyper-Eddington rate sqrt(Mdot_Edd_gr * Mdot_BHL)
                                  with ZERO clump-disrupting wind momentum (eta_p = 0).
      - M3_wind_weak:             M2b_photo_shell_Kiyuna + collimated wind momentum (eta_p = 1e-3),
                                  integrated analytically via exact dP_wind = zeta * c * dM.
      - M3_wind_strong:           M2b_photo_shell_Kiyuna + moderate wind momentum (eta_p = 1e-2).
      - M3_wind_iso:              M2b_photo_shell_Kiyuna + Hu+22/Kiyuna Sec. 6.4 isotropic wind (eta_p = 0.27, zeta = 0.03).
      - M4_full_spin:             M3_wind_weak + self-consistent Bardeen-Thorne spin evolution a_*(t).

    Thermal cavity evacuation prescriptions (`bh_evac_mode`):
      - "physical" (default, dt-convergent): Applies continuous-time hydrodynamic thermal-cavity
        blow-out (tau_th_Myr = 1.0 Myr, exact sub-step crossing) in non-radiative thermal models
        (M0_thermal, M1_progHII) calibrated to Mehta+2026 L15_BHFB, and disables this unresolved
        thermal surrogate in radiative models (M2a..M4), where untrapped BHs are governed by
        photoionization + D-type shell kicks and photon-trapped BHs (r_Str < r_BHL) trap thermal
        photons inward and couple to clumps via mechanical slim-disk winds (dP_wind = zeta c dM).
      - "hydro_cavity_all" (sensitivity bracket, dt-convergent): Applies the exact sub-step
        tau_th_Myr = 1.0 Myr hydrodynamic cavity blow-out even during photon-trapped bursts.
      - "adiabatic_substep" (diagnostic): Applies the legacy uncooled f_c = 0.10 E_fb > E_bind_clump
        threshold at its exact sub-step crossing time (< 0.001 Myr) before integrating growth.
    """
    # Backward-compatible aliases
    model_norm = {
        "M2_photo_shell": "M2a_photo_shell_fullBHL",
        "M3_slim_wind": "M3_wind_weak",
    }.get(model, model)
    if thermal_evac_when_trapped is not None:
        bh_evac_mode = "hydro_cavity_all" if thermal_evac_when_trapped else "physical"
    if bh_evac_mode not in ("physical", "hydro_cavity_all", "adiabatic_substep"):
        raise ValueError(f"Unknown bh_evac_mode: {bh_evac_mode}")

    rng = np.random.default_rng(seed_rng)
    M_seed, is_dc, M_zams = sample_pop3_seeds(n_seeds, rng, imf_slope=imf_slope)

    z_form = rng.uniform(25.0, 34.0, size=n_seeds)
    t_form = ap.cosmic_age_Myr(z_form)
    logMh_form = np.clip(rng.normal(6.45, 0.35, size=n_seeds), 5.8, 7.6)

    t_start = ap.cosmic_age_Myr(34.0)
    t_z21 = ap.cosmic_age_Myr(21.0)
    t_z15 = ap.cosmic_age_Myr(15.0)
    t_z10 = ap.cosmic_age_Myr(10.0)
    t_grid = np.linspace(t_start, t_z10, n_steps + 1)
    dt_Myr = float(t_grid[1] - t_grid[0])

    z_tab = np.linspace(9.5, 36.0, 600)
    t_tab = ap.cosmic_age_Myr(z_tab)
    z_grid = np.interp(t_grid, t_tab[::-1], z_tab[::-1])

    alpha_mah = np.clip(rng.normal(0.42, 0.08, size=n_seeds), 0.22, 0.68)

    # Exact Kerr spin giving thin_disk_eps = 0.100000 is a_* = 0.6743507878
    M_bh = M_seed.copy()
    if spin_mode in ("fixed_0.7", "fixed_0.68"):
        a_spin = np.full(n_seeds, 0.6743507878295504)
    elif spin_mode == "fixed_0.0":
        a_spin = np.zeros(n_seeds)
    elif spin_mode in ("fixed_0.998", "fixed_1.0"):
        a_spin = np.full(n_seeds, 0.998)
    else:
        a_spin = np.full(n_seeds, 0.6743507878295504)

    t_evac = np.zeros(n_seeds)
    t_evac = np.where(~is_dc, 35.0 * (10.0**logMh_form / 3e6)**(-0.33), t_evac)
    if model_norm not in ("M0_thermal", "M0_noBHFB"):
        hii_delay = np.where(10.0**logMh_form < 3.0e7, 15.0 * (10.0**logMh_form / 3e6)**(-0.4), 0.0)
        t_evac = np.maximum(t_evac, hii_delay)

    ejected = np.zeros(n_seeds, dtype=bool)
    t_ejected = np.zeros(n_seeds)

    ism_init = np.zeros(n_seeds, dtype=bool)
    u_dens = np.full(n_seeds, 0.5)
    z_norm_T = np.zeros(n_seeds)
    u_phase = np.full(n_seeds, 0.5)
    z_ray_v = np.ones(n_seeds)
    clump_M_rem_g = np.zeros(n_seeds)
    clump_M_init_g = np.zeros(n_seeds)
    clump_R_init_cm = np.ones(n_seeds)
    clump_E_fb_cum = np.zeros(n_seeds)
    clump_t_se_cum = np.zeros(n_seeds)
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

    has_bh_thermal = (model_norm != "M0_noBHFB")
    has_photo_shell = model_norm in (
        "M2a_photo_shell_fullBHL", "M2b_photo_shell_Kiyuna",
        "M3_wind_weak", "M3_wind_strong", "M3_wind_iso", "M4_full_spin"
    )
    use_kiyuna_slim_rate = model_norm in (
        "M2b_photo_shell_Kiyuna", "M3_wind_weak", "M3_wind_strong", "M3_wind_iso", "M4_full_spin"
    )
    has_wind_disruption = use_kiyuna_slim_rate and (eta_wind_p > 0.0)
    has_spin_evol = (model_norm == "M4_full_spin")

    tau_corr_Myr = 8.0
    tau_th_s = tau_th_Myr * ap.MYR_S
    c_nfw = 4.0
    v_esc_factor = math.sqrt(2.0 * c_nfw / (math.log(1.0 + c_nfw) - c_nfw / (1.0 + c_nfw)))
    T_II = 4.0e4
    cs_II = math.sqrt(ap.K_B * T_II / (ap.MU_IONIZED * ap.M_H))
    alpha_B = 2.6e-13 * (T_II / 1.0e4)**(-0.8)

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
        t_H_now = ap.hubble_time_Myr(z_now)

        if np.any(ejected & alive):
            can_return = ejected & alive & (M_h >= M_conf_now)
            t_ejected[can_return] += dt_Myr
            returned = can_return & (t_ejected >= 0.15 * t_H_now)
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
            if crn_synced:
                # Common Random Numbers (CRN): fixed-shape draws per step ensure every BH i
                # experiences the identical clump & external-SN sequence across compared models.
                u_ren_all = rng.random(n_seeds)
                u_d_all = rng.random(n_seeds)
                z_T_all = rng.normal(0.0, 1.0, size=n_seeds)
                u_p_all = rng.random(n_seeds)
                z_v_all = rng.rayleigh(0.65, size=n_seeds)
                renew_loc = (~ism_init[idx_act]) | (u_ren_all[idx_act] < p_renew)
                if np.any(renew_loc):
                    r_idx = idx_act[renew_loc]
                    u_dens[r_idx] = u_d_all[r_idx]
                    z_norm_T[r_idx] = z_T_all[r_idx]
                    u_phase[r_idx] = u_p_all[r_idx]
                    z_ray_v[r_idx] = z_v_all[r_idx]
                    ism_init[r_idx] = True
                    clump_E_fb_cum[r_idx] = 0.0
                    clump_t_se_cum[r_idx] = 0.0
                    clump_P_wind_cum[r_idx] = 0.0
                    clump_v_kick_km[r_idx] = 0.0
                    clump_disrupted[r_idx] = False
            else:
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
                    clump_t_se_cum[r_idx] = 0.0
                    clump_P_wind_cum[r_idx] = 0.0
                    clump_v_kick_km[r_idx] = 0.0
                    clump_disrupted[r_idx] = False

            s_grav = sample_gravoturb_ln_n(u_dens[idx_act], sig_s, alpha_m=alpha_m,
                                           n_cap_ratio=1.0e10 / np.maximum(n_mean, 1e-3))
            n_H = np.minimum(n_mean * np.exp(s_grav), 1.0e10)

            is_warm_core = (Mh_a >= M_atomic_now) & (u_phase[idx_act] < f_warm_atomic)
            if cold_eos == "omukai05":
                # Omukai et al. (2005, ApJ 626, 627 Fig. 1) Z=0 primordial 3-body H2 heating track:
                # ~350 K at 1e4 cm^-3 rising gently to ~608 K at 1e8, then 3-body heating to ~1270 K at 1e10
                T_cold_base = np.where(
                    n_H < 1.0e8,
                    350.0 * (np.maximum(n_H, 1.0e4) / 1.0e4)**0.06,
                    608.0 * (n_H / 1.0e8)**0.16,
                )
                T_cold = np.clip(T_cold_base * np.exp(0.20 * z_norm_T[idx_act]), 250.0, 2000.0)
            else:
                T_cold = np.clip(500.0 * (np.maximum(n_H, 10.0) / 1.0e4)**(-0.10) * np.exp(0.25 * z_norm_T[idx_act]), 250.0, 1800.0)
            T_warm = np.clip(6000.0 * np.exp(0.12 * z_norm_T[idx_act]), 3500.0, 8500.0)
            T_diff = np.clip(3500.0 * np.exp(0.25 * z_norm_T[idx_act]), 1000.0, 8500.0)
            T_gas = np.where(n_H > 1.0e3, np.where(is_warm_core, T_warm, T_cold), T_diff)

            cs_a = np.sqrt(ap.K_B * T_gas / (ap.MU_NEUTRAL * ap.M_H))
            v_rel = cs_a * np.clip(z_ray_v[idx_act] * mach_turb, 0.15, 12.0)
            if vel_scale != 1.0:
                v_rel = v_rel * vel_scale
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
                eps_inst = ap.thin_disk_eps(a_spin[idx_act])
            Mdot_edd_growth = ((1.0 - eps_inst) / eps_inst) * (L_edd_a / ap.C_CGS**2)

            clump_live = (~clump_disrupted[idx_act]) & (clump_M_rem_g[idx_act] > 0.02 * Mbh_g)

            is_thermal_se = clump_live & (Mdot_BHL_amb > Mdot_edd_ref)

            if not has_photo_shell:
                Mdot_bh = Mdot_BHL_amb
                trapped_mask = np.ones(len(idx_act), dtype=bool)
                growth_exp = np.full(len(idx_act), 2.0)
                shell_eject_mask = np.zeros(len(idx_act), dtype=bool)
                shell_clump_kick = np.zeros(len(idx_act), dtype=bool)
            else:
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

                n_e_II = np.maximum(rho_II / (2.0 * ap.MU_IONIZED * ap.M_H), 1e-30)
                r_Str_Edd = (3.0 * (L_edd_a / ap.H_NU_ION) / (4.0 * math.pi * alpha_B * n_e_II**2))**(1.0 / 3.0)
                L_ion = np.minimum(L_edd_a, eps_inst * Mdot_BHL_II * ap.C_CGS**2)
                r_Str = (3.0 * (np.maximum(L_ion, 1e-30) / ap.H_NU_ION) / (4.0 * math.pi * alpha_B * n_e_II**2))**(1.0 / 3.0)
                r_BHL = 2.0 * ap.G_CGS * Mbh_g / (cs_a**2 + v_rel**2)
                trapped_mask = (r_BHL > r_Str_Edd)
                if kiyuna_strict_mode != "none":
                    # Kiyuna (2026) Eqs. (29)-(32): dynamical BH-trapping requires photon trapping
                    # at the clump entry escape speed v_esc = sqrt(2 G (M_cl + M_BH) / R_cl).
                    v_esc_entry = np.sqrt(2.0 * ap.G_CGS * (M_cl_a + Mbh_g) / np.maximum(R_cl_a, 1.0))
                    v_eff = np.maximum(v_rel, v_esc_entry)
                    is_R_e = (v_eff > v_R_cm)
                    is_D_e = (v_eff > cs_a) & (~is_R_e)
                    disc_e = np.maximum((cs_a**2 + v_eff**2)**2 - 4.0 * cs_II**2 * v_eff**2, 0.0)
                    dm_e = np.maximum((cs_a**2 + v_eff**2 - np.sqrt(disc_e)) / (2.0 * cs_II**2), 1e-6)
                    rho_II_e = np.where(is_R_e, dm_e * rho_a,
                                        np.where(is_D_e, ((cs_a**2 + v_eff**2) / (2.0 * cs_II**2)) * rho_a,
                                                 (cs_a / cs_II)**2 * rho_a))
                    n_e_II_e = np.maximum(rho_II_e / (2.0 * ap.MU_IONIZED * ap.M_H), 1e-30)
                    r_Str_Edd_e = (3.0 * (L_edd_a / ap.H_NU_ION) / (4.0 * math.pi * alpha_B * n_e_II_e**2))**(1.0 / 3.0)
                    r_BHL_e = 2.0 * ap.G_CGS * Mbh_g / (cs_a**2 + v_eff**2)
                    trapped_mask = trapped_mask & (r_BHL_e > r_Str_Edd_e)
                    if kiyuna_strict_mode == "full_3cond":
                        # Also enforce Kiyuna Eq. (24) atomic-cooling lifetime cap (T <= 6500 K)
                        # and Eq. (5) mass-doubling clump reservoir (M_cl >= M_BH).
                        trapped_mask = trapped_mask & (T_gas <= 6500.0) & (M_cl_a >= Mbh_g)

                if use_kiyuna_slim_rate:
                    # Kiyuna (2026) Eqs. (81) & (83) / Hu+2022 / Toyouchi+2024 outflow-reduced rate
                    Mdot_hyper = np.sqrt(Mdot_edd_growth * Mdot_BHL_amb)
                    p_hyper = 1.5
                else:
                    # Full unthrottled BHL upper bound (no inner slim-disk mass-loss throttling)
                    Mdot_hyper = Mdot_BHL_amb
                    p_hyper = 2.0

                Mdot_bh = np.where(trapped_mask, Mdot_hyper, np.minimum(Mdot_BHL_II, Mdot_edd_growth))
                growth_exp = np.where(trapped_mask, p_hyper, np.where(Mdot_BHL_II > Mdot_edd_growth, 1.0, 2.0))

                V_vir_km = 23.4 * (Mh_a / 1.0e8)**(1.0 / 3.0) * ((1.0 + z_now) / 10.0)**0.5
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
            mdot_ratio_step = Mdot_bh / Mdot_edd_ref

            # Sub-step exact thermal cavity evacuation (enforced BEFORE integrating mass growth):
            # - "physical": continuous-time hydrodynamic cavity blow-out (tau_th_Myr = 1.0 Myr)
            #   ONLY in non-radiative thermal models (M0_thermal, M1_progHII); disabled in
            #   radiative models (M2a..M4) where photoionization/shell kicks govern untrapped BHs
            #   and photon-trapped BHs advect thermal photons inward while coupling via slim-disk winds.
            # - "hydro_cavity_all": exact sub-step tau_th_Myr blow-out across all BHFB models.
            # - "adiabatic_substep": legacy uncooled f_c = 0.10 E_fb > E_bind_clump enforced at
            #   its exact sub-step crossing time (< 0.001 Myr) before growth.
            use_hydro_evac = has_bh_thermal and (
                (bh_evac_mode == "hydro_cavity_all")
                or (bh_evac_mode == "physical" and not has_photo_shell)
            )
            use_adiabatic_evac = has_bh_thermal and (bh_evac_mode == "adiabatic_substep")
            if use_hydro_evac:
                ev_el = clump_live & (mdot_ratio_step > 1.0)
                t_rem_th_s = np.maximum(tau_th_s - clump_t_se_cum[idx_act], 0.0)
                dt_eff_s = np.where(ev_el, np.minimum(dt_eff_s, t_rem_th_s), dt_eff_s)
            elif use_adiabatic_evac:
                f_c_ad = 0.10
                ev_el = clump_live & (mdot_ratio_step > 1.0)
                L_se_ad = L_edd_a * (1.0 + np.log(np.maximum(mdot_ratio_step, 1.0)))
                V_vir_cgs = 23.4e5 * (Mh_a / 1.0e8)**(1.0 / 3.0) * ((1.0 + z_now) / 10.0)**0.5
                E_bind_clump = 0.5 * clump_M_init_g[idx_act] * (3.3 * cs_a**2 + 0.15 * V_vir_cgs**2)
                E_rem = np.maximum(E_bind_clump - clump_E_fb_cum[idx_act], 0.0)
                t_rem_E_s = E_rem / np.maximum(f_c_ad * L_se_ad, 1e-30)
                dt_eff_s = np.where(ev_el, np.minimum(dt_eff_s, t_rem_E_s), dt_eff_s)

            # Exact analytical slim-disk outflow momentum integration (Kiyuna Sec. 6.4 Eqs. 54-58):
            # In hyper-Eddington flow, Pdot_out = eta_p * (L_Edd/c) * sqrt(Mdot_BHL / Mdot_Edd_gr)
            # = zeta * Mdot_BH * c identically at every instant (zeta = eta_p * eps / (1 - eps)),
            # so dP_wind = zeta * c * dM exactly regardless of nonlinear M^(3/2) growth within a step.
            dM_wind_cap = np.full(len(idx_act), 1e99)
            hyper_m = clump_live & trapped_mask & (mdot_ratio_step > 1.0)
            if has_wind_disruption and np.any(hyper_m):
                P_cl_a = clump_M_init_g[idx_act] * np.sqrt(
                    ap.G_CGS * clump_M_init_g[idx_act] / np.maximum(clump_R_init_cm[idx_act], 1.0)
                )
                P_rem = np.maximum(P_cl_a - clump_P_wind_cum[idx_act], 0.0)
                zeta_a = eta_wind_p * (eps_inst / np.maximum(1.0 - eps_inst, 1e-9))
                dM_wind_cap = np.where(hyper_m, P_rem / np.maximum(zeta_a * ap.C_CGS, 1e-30), 1e99)

            # Exact analytical power-law growth over dt_eff_s capped by remaining clump mass & wind momentum
            x_run = (Mdot_bh * dt_eff_s) / np.maximum(Mbh_g, 1.0)
            dM_p1 = Mbh_g * np.expm1(np.minimum(x_run, 20.0))
            dM_p15 = np.where(0.5 * x_run < 0.999, Mbh_g * ((1.0 - 0.5 * x_run)**(-2.0) - 1.0), 1e99)
            dM_p2 = np.where(x_run < 0.999, Mbh_g * (1.0 / (1.0 - x_run) - 1.0), 1e99)
            dM_analytic = np.where(growth_exp < 1.25, dM_p1, np.where(growth_exp < 1.75, dM_p15, dM_p2))
            dM_pre_wind = np.minimum(dM_analytic, clump_M_rem_g[idx_act])
            dM_g = np.where(clump_live, np.minimum(dM_pre_wind, dM_wind_cap), 0.0)
            if has_wind_disruption and np.any(hyper_m):
                clump_P_wind_cum[idx_act] = np.where(
                    hyper_m, clump_P_wind_cum[idx_act] + zeta_a * ap.C_CGS * dM_g, clump_P_wind_cum[idx_act]
                )
                clump_disrupted[idx_act] |= (hyper_m & (dM_wind_cap <= dM_pre_wind * (1.0 + 1e-12)))
            clump_M_rem_g[idx_act] = np.maximum(0.0, clump_M_rem_g[idx_act] - dM_g)

            # Exact physical accretion duration dt_se_actual_s
            frac_m = dM_g / np.maximum(Mbh_g, 1.0)
            tau_0_s = Mbh_g / np.maximum(Mdot_bh, 1e-30)
            t_acc_p1 = tau_0_s * np.log1p(frac_m)
            t_acc_p15 = 2.0 * tau_0_s * (1.0 - (1.0 + frac_m)**(-0.5))
            t_acc_p2 = tau_0_s * (1.0 - 1.0 / (1.0 + frac_m))
            dt_acc_exact_s = np.where(growth_exp < 1.25, t_acc_p1, np.where(growth_exp < 1.75, t_acc_p15, t_acc_p2))
            dt_se_actual_s = np.where(clump_live, np.minimum(dt_eff_s, dt_acc_exact_s), 0.0)

            is_se_step = clump_live & (mdot_ratio_step > 1.0) & (dt_se_actual_s > 0.0)

            x_th = (Mdot_BHL_amb * dt_Myr * ap.MYR_S) / np.maximum(Mbh_g, 1.0)
            dM_th_ana = np.where(x_th < 0.999, Mbh_g * (1.0 / (1.0 - x_th) - 1.0), 1e99)
            dM_th = np.where(is_thermal_se, np.minimum(dM_th_ana, clump_M_rem_g[idx_act] + dM_g), 0.0)
            dt_th_exact_s = np.where(
                is_thermal_se,
                np.minimum(dt_Myr * ap.MYR_S, (Mbh_g / np.maximum(Mdot_BHL_amb, 1e-30)) * (1.0 - 1.0 / (1.0 + dM_th / np.maximum(Mbh_g, 1.0)))),
                0.0
            )
            dt_th_se_exact = float(np.sum(dt_th_exact_s)) / ap.MYR_S
            if z_now >= 21.0:
                thermal_se_time_z21 += dt_th_se_exact
            thermal_se_time_z10 += dt_th_se_exact

            dt_rad_surv = float(np.sum(np.where(is_thermal_se & is_se_step, dt_se_actual_s / ap.MYR_S, 0.0)))
            if z_now >= 21.0:
                rad_survived_time_z21 += dt_rad_surv
            rad_survived_time_z10 += dt_rad_surv

            M_new_Msun = Mbh_a + (dM_g / ap.M_SUN)
            if has_spin_evol:
                coh = (spin_mode == "coherent")
                grew_idx = np.where(M_new_Msun > Mbh_a * 1.001)[0]
                for loc_i in grew_idx:
                    glob_i = idx_act[loc_i]
                    a_spin[glob_i] = ap.advance_kerr_spin(a_spin[glob_i], Mbh_a[loc_i], M_new_Msun[loc_i], coherent=coh)
            M_bh[idx_act] = M_new_Msun

            max_mdot_ratio[idx_act] = np.maximum(max_mdot_ratio[idx_act], np.where(is_se_step, mdot_ratio_step, 0.0))
            se_now[idx_act] = is_se_step
            ever_se[idx_act] |= is_se_step

            if use_hydro_evac:
                clump_t_se_cum[idx_act] += np.where(is_se_step, dt_se_actual_s, 0.0)
                bh_evac = is_se_step & (clump_t_se_cum[idx_act] >= tau_th_s * (1.0 - 1e-9))
                t_evac[idx_act] = np.where(bh_evac, np.maximum(t_evac[idx_act], 0.25 * t_H_now), t_evac[idx_act])
            elif use_adiabatic_evac:
                clump_E_fb_cum[idx_act] += np.where(is_se_step, f_c_ad * L_se_ad * dt_se_actual_s, 0.0)
                bh_evac = is_se_step & (clump_E_fb_cum[idx_act] >= E_bind_clump * (1.0 - 1e-9))
                t_evac[idx_act] = np.where(bh_evac, np.maximum(t_evac[idx_act], 0.25 * t_H_now), t_evac[idx_act])

            if has_photo_shell:
                if np.any(shell_eject_mask):
                    ejected[idx_act[shell_eject_mask]] = True
                    t_ejected[idx_act[shell_eject_mask]] = 0.0
                if np.any(shell_clump_kick):
                    t_evac[idx_act[shell_clump_kick]] = np.maximum(
                        t_evac[idx_act[shell_clump_kick]], 0.05 * t_H_now
                    )

            rate_sn_Myr = np.clip((0.08 / 2.5) * (Mh_a / 1.0e7)**(-0.45), 0.0008, 0.08)
            if ext_sn_scale != 1.0:
                rate_sn_Myr = rate_sn_Myr * ext_sn_scale
            p_sn_ext = 1.0 - np.exp(-rate_sn_Myr * dt_Myr)
            if crn_synced:
                u_sn_all = rng.random(n_seeds)
                sn_hit = u_sn_all[idx_act] < p_sn_ext
            else:
                sn_hit = rng.random(len(idx_act)) < p_sn_ext
            if np.any(sn_hit):
                t_evac[idx_act[sn_hit]] = np.maximum(t_evac[idx_act[sn_hit]], 12.0 * (Mh_a[sn_hit] / 1e7)**(-0.25))

            se_loc_indices = np.where(is_se_step)[0]
            for loc_i in se_loc_indices:
                glob_i = idx_act[loc_i]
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
                ev_al = ever_se[al]
                dbl_al = (ratio_M >= 2.0)
                snapshots[sname] = {
                    "N_alive": int(np.sum(al)),
                    "N_DC": int(np.sum(dc_al)),
                    "N_SN": int(np.sum(sn_al)),
                    "n_SE_ever": int(np.sum(ev_al)),
                    "n_SE_DC": int(np.sum(ev_al[dc_al])),
                    "n_SE_SN": int(np.sum(ev_al[sn_al])),
                    "n_doubled": int(np.sum(dbl_al)),
                    "n_doubled_and_SE": int(np.sum(dbl_al & ev_al)),
                    "n_doubled_DC": int(np.sum(dbl_al[dc_al])),
                    "n_doubled_SN": int(np.sum(dbl_al[sn_al])),
                    "n_gt_1e3Msun": int(np.sum(M_bh[al] >= 1.0e3)),
                    "n_gt_1e4Msun": int(np.sum(M_bh[al] >= 1.0e4)),
                    "n_gt_1e5Msun": int(np.sum(M_bh[al] >= 1.0e5)),
                    "sum_se_time_Myr": float(np.sum(cum_se_time[al])),
                    "sum_alive_time_Myr": float(np.sum(cum_alive_time[al])),
                    "sum_se_time_given_SE_Myr": float(np.sum(cum_se_time[al & ever_se])),
                    "sum_alive_time_given_SE_Myr": float(np.sum(cum_alive_time[al & ever_se])),
                    "f_SE_ever": float(np.mean(ev_al)),
                    "f_SE_DC": float(np.mean(ev_al[dc_al])) if np.any(dc_al) else 0.0,
                    "f_SE_SN": float(np.mean(ev_al[sn_al])) if np.any(sn_al) else 0.0,
                    "f_doubled": float(np.mean(dbl_al)),
                    "f_doubled_and_SE": float(np.mean(dbl_al & ev_al)),
                    "f_doubled_DC": float(np.mean(dbl_al[dc_al])) if np.any(dc_al) else 0.0,
                    "f_doubled_SN": float(np.mean(dbl_al[sn_al])) if np.any(sn_al) else 0.0,
                    "f_gt_1e3Msun": float(np.mean(M_bh[al] >= 1.0e3)),
                    "f_gt_1e4Msun": float(np.mean(M_bh[al] >= 1.0e4)),
                    "f_gt_1e5Msun": float(np.mean(M_bh[al] >= 1.0e5)),
                    "duty_cycle_SE_all": float(np.sum(cum_se_time[al]) / max(np.sum(cum_alive_time[al]), 1e-9)),
                    "duty_cycle_SE_given_SE": float(np.mean(cum_se_time[al & ever_se] / np.maximum(cum_alive_time[al & ever_se], 1e-9))) if np.any(al & ever_se) else 0.0,
                    "M_final_max_Msun": float(np.max(M_bh[al])),
                    "M_final_p99_Msun": float(np.percentile(M_bh[al], 99)),
                    "M_final_p999_Msun": float(np.percentile(M_bh[al], 99.9)),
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
                "n_SE_ever_z10": int(np.sum(ever_se[mk])),
                "n_doubled_z10": int(np.sum(M_bh[mk] >= 2.0 * M_seed[mk])),
                "n_gt_1e3_z10": int(np.sum(M_bh[mk] >= 1.0e3)),
                "n_gt_1e4_z10": int(np.sum(M_bh[mk] >= 1.0e4)),
                "f_SE_ever_z10": float(np.mean(ever_se[mk])),
                "f_doubled_z10": float(np.mean(M_bh[mk] >= 2.0 * M_seed[mk])),
                "f_gt_1e3_z10": float(np.mean(M_bh[mk] >= 1.0e3)),
                "f_gt_1e4_z10": float(np.mean(M_bh[mk] >= 1.0e4)),
                "M_max_z10": float(np.max(M_bh[mk])),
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
        ep_env_stats = {"N_episodes": 0, "N_episodes_warm_ge3000K": 0}

    out = {
        "model": model_norm,
        "eps_0_ref": eps_0_ref,
        "spin_mode": spin_mode,
        "eta_wind_p": eta_wind_p,
        "alpha_m": alpha_m,
        "f_warm_atomic": f_warm_atomic,
        "imf_slope": imf_slope,
        "bh_evac_mode": bh_evac_mode,
        "tau_th_Myr": tau_th_Myr,
        "thermal_evac_when_trapped": (bh_evac_mode != "physical"),
        "crn_synced": crn_synced,
        "cold_eos": cold_eos,
        "seed_rng": seed_rng,
        "n_seeds": n_seeds,
        "n_steps": n_steps,
        "dt_Myr": dt_Myr,
        "snapshots": snapshots,
        "thermal_SE_survival_frac_z21": (rad_survived_time_z21 / max(thermal_se_time_z21, 1e-9)),
        "thermal_SE_survival_frac_z10": (rad_survived_time_z10 / max(thermal_se_time_z10, 1e-9)),
        "thermal_SE_time_Myr_z21": thermal_se_time_z21,
        "rad_survived_time_Myr_z21": rad_survived_time_z21,
        "thermal_SE_time_Myr_z10": thermal_se_time_z10,
        "rad_survived_time_Myr_z10": rad_survived_time_z10,
        "episode_env_stats": ep_env_stats,
        "cond_by_Mseed_z10": cond_Mseed,
    }
    if return_raw_episodes:
        out["_raw_ep_arr"] = np.array([[r[2], r[3], r[4], r[6], r[7]] for r in ep_records]) if len(ep_records) > 0 else np.empty((0, 5))
    return out


def _run_seed_worker(kwargs):
    return simulate_cosmological_pop3_ensemble(**kwargs)


def aggregate_multiseed(runs, seeds):
    """
    Aggregate a list of independent N=10,000 realizations into pooled statistics with exact
    95% Wilson CIs PLUS per-10^4-seed realization ranges (mean, std, median, IQR, min, max).
    Also preserves exact seed-42 and 6-seed reviewer subset [42, 1..5] summaries.
    """
    r0 = runs[0]
    n_real = len(runs)
    n_per = r0["n_seeds"]
    n_tot = n_real * n_per

    snaps_pooled = {}
    per_10k_snaps = {}
    for sname in ("z21", "z15", "z10"):
        N_al = sum(r["snapshots"][sname]["N_alive"] for r in runs)
        N_dc = sum(r["snapshots"][sname]["N_DC"] for r in runs)
        N_sn = sum(r["snapshots"][sname]["N_SN"] for r in runs)
        k_se = sum(r["snapshots"][sname]["n_SE_ever"] for r in runs)
        k_se_dc = sum(r["snapshots"][sname]["n_SE_DC"] for r in runs)
        k_se_sn = sum(r["snapshots"][sname]["n_SE_SN"] for r in runs)
        k_dbl = sum(r["snapshots"][sname]["n_doubled"] for r in runs)
        k_dbl_se = sum(r["snapshots"][sname]["n_doubled_and_SE"] for r in runs)
        k_dbl_dc = sum(r["snapshots"][sname]["n_doubled_DC"] for r in runs)
        k_dbl_sn = sum(r["snapshots"][sname]["n_doubled_SN"] for r in runs)
        k_1e3 = sum(r["snapshots"][sname]["n_gt_1e3Msun"] for r in runs)
        k_1e4 = sum(r["snapshots"][sname]["n_gt_1e4Msun"] for r in runs)
        k_1e5 = sum(r["snapshots"][sname]["n_gt_1e5Msun"] for r in runs)
        sum_se_t = sum(r["snapshots"][sname]["sum_se_time_Myr"] for r in runs)
        sum_al_t = sum(r["snapshots"][sname]["sum_alive_time_Myr"] for r in runs)
        sum_se_t_g = sum(r["snapshots"][sname]["sum_se_time_given_SE_Myr"] for r in runs)
        sum_al_t_g = sum(r["snapshots"][sname]["sum_alive_time_given_SE_Myr"] for r in runs)

        snaps_pooled[sname] = {
            "N_alive_total": int(N_al),
            "n_SE_ever": int(k_se),
            "f_SE_ever": float(k_se / max(N_al, 1)),
            "f_SE_ever_ci95": wilson_ci(k_se, N_al),
            "f_SE_DC": float(k_se_dc / max(N_dc, 1)),
            "f_SE_DC_ci95": wilson_ci(k_se_dc, N_dc),
            "f_SE_SN": float(k_se_sn / max(N_sn, 1)),
            "f_SE_SN_ci95": wilson_ci(k_se_sn, N_sn),
            "n_doubled": int(k_dbl),
            "f_doubled": float(k_dbl / max(N_al, 1)),
            "f_doubled_ci95": wilson_ci(k_dbl, N_al),
            "n_doubled_and_SE": int(k_dbl_se),
            "f_doubled_and_SE": float(k_dbl_se / max(N_al, 1)),
            "f_doubled_DC": float(k_dbl_dc / max(N_dc, 1)),
            "f_doubled_SN": float(k_dbl_sn / max(N_sn, 1)),
            "n_gt_1e3Msun": int(k_1e3),
            "f_gt_1e3Msun": float(k_1e3 / max(N_al, 1)),
            "f_gt_1e3Msun_ci95": wilson_ci(k_1e3, N_al),
            "n_gt_1e4Msun": int(k_1e4),
            "f_gt_1e4Msun": float(k_1e4 / max(N_al, 1)),
            "f_gt_1e4Msun_ci95": wilson_ci(k_1e4, N_al),
            "n_gt_1e5Msun": int(k_1e5),
            "f_gt_1e5Msun": float(k_1e5 / max(N_al, 1)),
            "duty_cycle_SE_all": float(sum_se_t / max(sum_al_t, 1e-9)),
            "duty_cycle_SE_given_SE": float(sum_se_t_g / max(sum_al_t_g, 1e-9)) if k_se > 0 else 0.0,
            "M_final_max_pooled_Msun": float(max(r["snapshots"][sname]["M_final_max_Msun"] for r in runs)),
        }
        per_10k_snaps[sname] = {
            "f_SE_ever": dist_summary([r["snapshots"][sname]["f_SE_ever"] for r in runs]),
            "f_doubled": dist_summary([r["snapshots"][sname]["f_doubled"] for r in runs]),
            "f_gt_1e3Msun": dist_summary([r["snapshots"][sname]["f_gt_1e3Msun"] for r in runs]),
            "duty_cycle_SE_all": dist_summary([r["snapshots"][sname]["duty_cycle_SE_all"] for r in runs]),
            "M_final_max_Msun": dist_summary([r["snapshots"][sname]["M_final_max_Msun"] for r in runs]),
        }

    # Pooled conditional M_seed stats at z=10
    cond_pooled = {}
    for lab in ("8-20_SN", "40-80_DC", "80-140_DC", "260-300_DC"):
        N_b = sum(r["cond_by_Mseed_z10"][lab]["N"] for r in runs if lab in r["cond_by_Mseed_z10"])
        if N_b > 0:
            k_se_b = sum(r["cond_by_Mseed_z10"][lab]["n_SE_ever_z10"] for r in runs if lab in r["cond_by_Mseed_z10"])
            k_db_b = sum(r["cond_by_Mseed_z10"][lab]["n_doubled_z10"] for r in runs if lab in r["cond_by_Mseed_z10"])
            k_1k_b = sum(r["cond_by_Mseed_z10"][lab]["n_gt_1e3_z10"] for r in runs if lab in r["cond_by_Mseed_z10"])
            k_10k_b = sum(r["cond_by_Mseed_z10"][lab]["n_gt_1e4_z10"] for r in runs if lab in r["cond_by_Mseed_z10"])
            mmax_list = [r["cond_by_Mseed_z10"][lab]["M_max_z10"] for r in runs if lab in r["cond_by_Mseed_z10"]]
            cond_pooled[lab] = {
                "N_total": int(N_b),
                "n_SE_ever_z10": int(k_se_b),
                "f_SE_ever_z10": float(k_se_b / N_b),
                "f_SE_ever_z10_ci95": wilson_ci(k_se_b, N_b),
                "n_doubled_z10": int(k_db_b),
                "f_doubled_z10": float(k_db_b / N_b),
                "f_doubled_z10_ci95": wilson_ci(k_db_b, N_b),
                "f_gt_1e3_z10": float(k_1k_b / N_b),
                "f_gt_1e3_z10_ci95": wilson_ci(k_1k_b, N_b),
                "f_gt_1e4_z10": float(k_10k_b / N_b),
                "M_max_pooled_z10": float(max(mmax_list)),
                "M_max_per10k_z10": dist_summary(mmax_list),
            }

    # Pooled episode stats across all realizations
    all_eps = [r["_raw_ep_arr"] for r in runs if "_raw_ep_arr" in r and len(r["_raw_ep_arr"]) > 0]
    if len(all_eps) > 0:
        rec = np.vstack(all_eps)
        warm_m = rec[:, 2] >= 3000.0
        ep_pooled = {
            "N_episodes_total": int(len(rec)),
            "N_episodes_warm_ge3000K_total": int(np.sum(warm_m)),
            "median_nH_cm3": float(np.median(rec[:, 0])),
            "p10_p90_nH_cm3": [float(np.percentile(rec[:, 0], 10)), float(np.percentile(rec[:, 0], 90))],
            "median_mach_rel": float(np.median(rec[:, 1])),
            "median_T_K": float(np.median(rec[:, 2])),
            "median_dur_Myr": float(np.median(rec[:, 3])),
            "p10_p90_dur_Myr": [float(np.percentile(rec[:, 3], 10)), float(np.percentile(rec[:, 3], 90))],
            "warm_median_T_K": float(np.median(rec[warm_m, 2])) if np.any(warm_m) else 0.0,
            "warm_median_dur_Myr": float(np.median(rec[warm_m, 3])) if np.any(warm_m) else 0.0,
            "warm_p10_p90_dur_Myr": [float(np.percentile(rec[warm_m, 3], 10)), float(np.percentile(rec[warm_m, 3], 90))] if np.any(warm_m) else [0.0, 0.0],
            "warm_median_dM_Msun": float(np.median(rec[warm_m, 4])) if np.any(warm_m) else 0.0,
            "warm_p10_p90_dM_Msun": [float(np.percentile(rec[warm_m, 4], 10)), float(np.percentile(rec[warm_m, 4], 90))] if np.any(warm_m) else [0.0, 0.0],
        }
    else:
        ep_pooled = {"N_episodes_total": 0, "N_episodes_warm_ge3000K_total": 0}

    th_z21 = sum(r["thermal_SE_time_Myr_z21"] for r in runs)
    rd_z21 = sum(r["rad_survived_time_Myr_z21"] for r in runs)
    th_z10 = sum(r["thermal_SE_time_Myr_z10"] for r in runs)
    rd_z10 = sum(r["rad_survived_time_Myr_z10"] for r in runs)

    # Compact per-seed table at z=10 for full transparency & exact reviewer-subset checks
    per_seed_z10 = [
        {
            "seed": int(r["seed_rng"]),
            "n_SE": int(r["snapshots"]["z10"]["n_SE_ever"]),
            "n_doubled": int(r["snapshots"]["z10"]["n_doubled"]),
            "n_gt_1e3": int(r["snapshots"]["z10"]["n_gt_1e3Msun"]),
            "M_max_Msun": float(r["snapshots"]["z10"]["M_final_max_Msun"]),
            "duty_SE": float(r["snapshots"]["z10"]["duty_cycle_SE_all"]),
        }
        for r in runs
    ]

    rev3 = [x for x in per_seed_z10 if x["seed"] in REVIEWER_SUBSET_3]
    rev3_summary = None
    if len(rev3) == 3:
        rev3_summary = {
            "seeds": REVIEWER_SUBSET_3,
            "f_SE_pooled_pct": 100.0 * sum(x["n_SE"] for x in rev3) / (3 * n_per),
            "f_doubled_pooled_pct": 100.0 * sum(x["n_doubled"] for x in rev3) / (3 * n_per),
            "M_max_median_Msun": float(np.median([x["M_max_Msun"] for x in rev3])),
            "M_max_range_Msun": [min(x["M_max_Msun"] for x in rev3), max(x["M_max_Msun"] for x in rev3)],
        }

    rev6 = [x for x in per_seed_z10 if x["seed"] in REVIEWER_SUBSET_6]
    rev6_summary = None
    if len(rev6) == 6:
        rev6_summary = {
            "seeds": REVIEWER_SUBSET_6,
            "f_SE_range_pct": [100.0 * min(x["n_SE"] for x in rev6) / n_per, 100.0 * max(x["n_SE"] for x in rev6) / n_per],
            "f_doubled_range_pct": [100.0 * min(x["n_doubled"] for x in rev6) / n_per, 100.0 * max(x["n_doubled"] for x in rev6) / n_per],
            "M_max_range_Msun": [min(x["M_max_Msun"] for x in rev6), max(x["M_max_Msun"] for x in rev6)],
        }

    return {
        "model": r0["model"],
        "eps_0_ref": r0["eps_0_ref"],
        "spin_mode": r0["spin_mode"],
        "eta_wind_p": r0["eta_wind_p"],
        "alpha_m": r0["alpha_m"],
        "f_warm_atomic": r0["f_warm_atomic"],
        "imf_slope": r0["imf_slope"],
        "bh_evac_mode": r0["bh_evac_mode"],
        "tau_th_Myr": r0["tau_th_Myr"],
        "thermal_evac_when_trapped": r0["thermal_evac_when_trapped"],
        "n_realizations": n_real,
        "n_seeds_per_realization": n_per,
        "n_seeds_total": n_tot,
        "seeds": [int(s) for s in seeds],
        "n_steps": r0["n_steps"],
        "dt_Myr": r0["dt_Myr"],
        "snapshots_pooled": snaps_pooled,
        "per_10k_realization_stats": per_10k_snaps,
        "thermal_SE_survival_frac_z21_pooled": float(rd_z21 / max(th_z21, 1e-9)),
        "thermal_SE_survival_frac_z10_pooled": float(rd_z10 / max(th_z10, 1e-9)),
        "thermal_SE_survival_frac_z10_per10k": dist_summary([r["thermal_SE_survival_frac_z10"] for r in runs]),
        "episode_env_stats_pooled": ep_pooled,
        "cond_by_Mseed_z10_pooled": cond_pooled,
        "reviewer_3seed_subset_z10": rev3_summary,
        "reviewer_6seed_subset_z10": rev6_summary,
        "per_seed_z10": per_seed_z10,
    }


def paired_seed_comparison(agg_A, agg_B, label_A, label_B):
    """Exact paired-seed comparison at z=10 across shared random seeds (B minus A)."""
    map_A = {x["seed"]: x for x in agg_A["per_seed_z10"]}
    map_B = {x["seed"]: x for x in agg_B["per_seed_z10"]}
    shared = [s for s in agg_A["seeds"] if s in map_B]
    dn_se = [map_B[s]["n_SE"] - map_A[s]["n_SE"] for s in shared]
    dn_dbl = [map_B[s]["n_doubled"] - map_A[s]["n_doubled"] for s in shared]
    dm_max = [map_B[s]["M_max_Msun"] - map_A[s]["M_max_Msun"] for s in shared]
    ratio_mmax = [map_B[s]["M_max_Msun"] / max(map_A[s]["M_max_Msun"], 1e-9) for s in shared]

    # Exact two-sided binomial sign test on non-zero paired differences in n_doubled and M_max
    def sign_test_p(diffs):
        n_pos = sum(1 for d in diffs if d > 0)
        n_neg = sum(1 for d in diffs if d < 0)
        n_nz = n_pos + n_neg
        if n_nz == 0:
            return 1.0, n_neg, len(diffs) - n_nz, n_pos
        p = float(stats.binomtest(min(n_pos, n_neg), n_nz, 0.5, alternative="two-sided").pvalue)
        return p, n_neg, len(diffs) - n_nz, n_pos

    p_dbl, neg_d, tie_d, pos_d = sign_test_p(dn_dbl)
    p_mmax, neg_m, tie_m, pos_m = sign_test_p([round(d, 3) for d in dm_max])

    return {
        "comparison": f"{label_B} minus {label_A}",
        "n_shared_seeds": len(shared),
        "n_seeds_total": len(shared) * agg_A["n_seeds_per_realization"],
        "delta_n_SE_pooled": int(sum(dn_se)),
        "delta_n_doubled_pooled": int(sum(dn_dbl)),
        "delta_n_doubled_per10k_range": [int(min(dn_dbl)), int(max(dn_dbl))],
        "delta_n_doubled_per10k_mean": float(np.mean(dn_dbl)),
        "delta_n_doubled_B_lt_eq_gt_A": [int(neg_d), int(tie_d), int(pos_d)],
        "delta_n_doubled_sign_test_p": p_dbl,
        "delta_M_max_Msun_per10k_range": [float(min(dm_max)), float(max(dm_max))],
        "ratio_M_max_B_over_A_median": float(np.median(ratio_mmax)),
        "delta_M_max_B_lt_eq_gt_A": [int(neg_m), int(tie_m), int(pos_m)],
        "delta_M_max_sign_test_p": p_mmax,
    }


def run_multiseed_batch(configs, executor=None, return_grouped=False):
    """
    Execute a list of (key, base_kwargs, seeds) deterministically (using up to 2 worker processes
    when executor is provided) and return dict key -> aggregated multi-seed summary.
    """
    jobs = []
    job_meta = []
    for key, base_kw, seeds in configs:
        for s in seeds:
            kw = dict(base_kw)
            kw["seed_rng"] = int(s)
            kw["return_raw_episodes"] = True
            jobs.append(kw)
            job_meta.append((key, int(s)))

    if executor is not None:
        raw_results = list(executor.map(_run_seed_worker, jobs))
    else:
        raw_results = [_run_seed_worker(kw) for kw in jobs]

    grouped = {key: [] for key, _, _ in configs}
    seed_map = {key: seeds for key, _, seeds in configs}
    for (key, _), res in zip(job_meta, raw_results):
        grouped[key].append(res)

    agg = {key: aggregate_multiseed(grouped[key], seed_map[key]) for key, _, _ in configs}
    if return_grouped:
        return agg, grouped
    return agg


def run_convergence_audit(executor=None, reuse_640=None):
    """
    3-level convergence audit (n_steps = 320, 640, 1280; dt = 1.221, 0.611, 0.305 Myr) on:
      1) Exact 2D Kiyuna BDF ODE encounter (rtol = 1e-4, 1e-6, 1e-8)
      2) Multi-seed (10 independent seeds x 10,000 = 100,000 seeds per level, seeds [42, 1..9],
         also reporting the exact 3-seed [42, 1, 2] subset) Pop III PDMP ensemble for:
           - M0_thermal (converged physical tau_th = 1.0 Myr)
           - M2a_photo_shell_fullBHL (converged physical baseline)
           - M2b_photo_shell_Kiyuna (converged physical baseline)
           - M3_wind_weak (eta_p = 1e-3, converged physical baseline + exact wind integral)
           - M3_wind_strong (eta_p = 1e-2, converged physical baseline + exact wind integral)
           - M2b_Kiyuna_hydroEvac1Myr (sensitivity bracket: 1.0 Myr hydro cavity even when trapped)
           - M2b_Kiyuna_adiabaticSubstep (diagnostic: legacy uncooled E_fb > E_bind at exact crossing)
    """
    ode_conv = []
    for lab, rt, at in [("Coarse", 1e-4, 1e-7), ("Baseline", 1e-6, 1e-9), ("Refined+1", 1e-8, 1e-11)]:
        r = ap.integrate_bh_clump_encounter(1000.0, 1.8e7, 5600.0, include_shell=True, rtol=rt, atol=at, max_t_tff=40.0)
        ode_conv.append({
            "level": lab, "rtol": rt,
            "M_final_Msun": r["M_final_Msun"],
            "super_edd_dur_Myr": r["super_edd_duration_Myr"],
        })

    levels = [("Coarse_320", 320), ("Baseline_640", 640), ("Refined_1280", 1280)]
    conv_specs = [
        ("population_convergence_M0_thermal",            "M0_thermal",               dict(model="M0_thermal",              eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="physical")),
        ("population_convergence_M2a_fullBHL",           "M2a_photo_shell_fullBHL",  dict(model="M2a_photo_shell_fullBHL", eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="physical")),
        ("population_convergence_M2b_Kiyuna",            "M2b_photo_shell_Kiyuna",   dict(model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="physical")),
        ("population_convergence_M3_wind_weak",          "M3_wind_weak",             dict(model="M3_wind_weak",            eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.001, bh_evac_mode="physical")),
        ("population_convergence_M3_wind_strong",        "M3_wind_strong",           dict(model="M3_wind_strong",          eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.01,  bh_evac_mode="physical")),
        ("population_convergence_M2b_hydroEvac1Myr",     "hydroEvac1Myr_M2b_Kiyuna", dict(model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="hydro_cavity_all")),
        ("population_convergence_M2b_adiabaticSubstep",  "adiabaticSubstep_M2b_Kiyuna", dict(model="M2b_photo_shell_Kiyuna", eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0, bh_evac_mode="adiabatic_substep")),
    ]

    batch_specs = []
    for key, reuse_k, base in conv_specs:
        for lab, nst in levels:
            if nst == BASELINE_N_STEPS and reuse_640 is not None and reuse_k in reuse_640:
                continue
            kw = dict(base)
            kw.update(n_seeds=10000, n_steps=nst)
            batch_specs.append((f"{key}__{lab}", kw, SENS_SEEDS_10))

    new_agg = run_multiseed_batch(batch_specs, executor=executor) if batch_specs else {}

    out = {"ode_convergence": ode_conv}
    for key, reuse_k, _ in conv_specs:
        out[key] = []
        for lab, nst in levels:
            if nst == BASELINE_N_STEPS and reuse_640 is not None and reuse_k in reuse_640:
                agg = reuse_640[reuse_k]
            else:
                agg = new_agg[f"{key}__{lab}"]
            p10 = agg["snapshots_pooled"]["z10"]
            p21 = agg["snapshots_pooled"]["z21"]
            r10 = agg["per_10k_realization_stats"]["z10"]
            ep = agg["episode_env_stats_pooled"]
            out[key].append({
                "level": lab,
                "n_seeds_total": agg["n_seeds_total"],
                "n_realizations": agg["n_realizations"],
                "n_steps": nst,
                "dt_Myr": agg["dt_Myr"],
                "f_doubled_z21": p21["f_doubled"],
                "f_SE_z10": p10["f_SE_ever"],
                "f_SE_z10_ci95": p10["f_SE_ever_ci95"],
                "f_doubled_z10": p10["f_doubled"],
                "f_doubled_z10_ci95": p10["f_doubled_ci95"],
                "n_doubled_z10": p10["n_doubled"],
                "M_max_per10k_median_z10": r10["M_final_max_Msun"]["median"],
                "M_max_per10k_range_z10": [r10["M_final_max_Msun"]["min"], r10["M_final_max_Msun"]["max"]],
                "M_max_pooled_z10": p10["M_final_max_pooled_Msun"],
                "duty_cycle_SE_z10": p10["duty_cycle_SE_all"],
                "survival_frac_z10": agg["thermal_SE_survival_frac_z10_pooled"],
                "warm_median_dur_Myr": ep.get("warm_median_dur_Myr", 0.0),
                "warm_median_dM_Msun": ep.get("warm_median_dM_Msun", 0.0),
                "reviewer_3seed_subset_z10": agg["reviewer_3seed_subset_z10"],
            })
    return out


# ===========================================================================
# PUBLICATION-GRADE FIGURES (UPDATED FOR MULTI-SEED CIs & KIYUNA COMPARISON)
# ===========================================================================
def make_figures(ceil_map, models_out, eps_out):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Looser Necessary Growth-Ceiling Upper Bound vs Kiyuna (2026) ~10^4 Msun Capture Ceiling
    fig, ax = plt.subplots(figsize=(7.4, 4.8), dpi=160)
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
    ax.axhline(29104.0, color="gray", ls=":", lw=1.3,
               label=r"Our looser PT+MD bound ($6500\,$K, $\eta_p=0$: $2.91\times 10^4\,M_\odot$)")
    ax.axhline(1.0e4, color="tab:purple", ls="-.", lw=1.5,
               label=r"Kiyuna (2026) 3-condition BH-capture ceiling ($\sim 10^4\,M_\odot$)")
    ax.axhspan(40.0, 300.0, color="tab:green", alpha=0.09,
               label=r"Direct-collapse Pop III seed range ($40$--$300\,M_\odot$)")
    ax.set_xlabel(r"Clump-coupled slim-disk wind momentum fraction $\eta_{p,\rm eff}$")
    ax.set_ylabel(r"Necessary growth-ceiling upper bound $M_{\rm ceil}\;[M_\odot]$")
    ax.set_title(r"Theorem 1: Looser Necessary Upper Bound ($v/c_s = 2.5$; omits lifetime & BH capture)", fontsize=10.0)
    ax.set_ylim(10.0, 4e5)
    ax.legend(fontsize=7.3, ncol=2, loc="upper right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_generalized_growth_ceiling.png"))
    plt.close(fig)

    # Fig 2: 3-panel Feedback Ladder (20 seeds x 10,000 = 200,000 seeds; 95% Wilson CIs & per-10k M_max range)
    names = [
        "M0_noBHFB", "M0_thermal", "M1_progHII",
        "M2a_photo_shell_fullBHL", "M2b_photo_shell_Kiyuna",
        "M3_wind_weak", "M3_wind_strong", "M3_wind_iso", "M4_coh_spin"
    ]
    short = [
        "No BHFB\n(L15)", "Thermal\n(L15_BHFB)", "+Prog\nHII",
        "+Photo/Shell\n(Full BHL)", "+Kiyuna Rate\n($\\eta_p=0$)",
        "+Wind\n($10^{-3}$)", "+Wind\n($10^{-2}$)", "+Iso Wind\n($\\zeta=0.03$)", "+Coh.\nSpin"
    ]
    x = np.arange(len(names))
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.4, 4.6), dpi=160)
    floor_pct = 2e-3
    for zkey, col, mk in [("z21", "tab:orange", "o"), ("z15", "tab:blue", "s"), ("z10", "black", "^")]:
        f_se = [100.0 * models_out[k]["snapshots_pooled"][zkey]["f_SE_ever"] for k in names]
        se_lo = [100.0 * models_out[k]["snapshots_pooled"][zkey]["f_SE_ever_ci95"][0] for k in names]
        se_hi = [100.0 * models_out[k]["snapshots_pooled"][zkey]["f_SE_ever_ci95"][1] for k in names]
        y_se = np.maximum(f_se, floor_pct)
        yerr_se = [np.maximum(0.0, y_se - np.maximum(se_lo, floor_pct)), np.maximum(0.0, np.maximum(se_hi, floor_pct) - y_se)]
        ax1.errorbar(x, y_se, yerr=yerr_se, fmt=f"{mk}-", color=col, lw=1.8, capsize=2.5, ms=4.5, label=f"$z={zkey[1:]}$")

        f_db = [100.0 * models_out[k]["snapshots_pooled"][zkey]["f_doubled"] for k in names]
        db_lo = [100.0 * models_out[k]["snapshots_pooled"][zkey]["f_doubled_ci95"][0] for k in names]
        db_hi = [100.0 * models_out[k]["snapshots_pooled"][zkey]["f_doubled_ci95"][1] for k in names]
        y_db = np.maximum(f_db, floor_pct)
        yerr_db = [np.maximum(0.0, y_db - np.maximum(db_lo, floor_pct)), np.maximum(0.0, np.maximum(db_hi, floor_pct) - y_db)]
        ax2.errorbar(x, y_db, yerr=yerr_db, fmt=f"{mk}-", color=col, lw=1.8, capsize=2.5, ms=4.5, label=f"$z={zkey[1:]}$")

    ax1.set_yscale("log"); ax2.set_yscale("log")
    ax1.set_xticks(x); ax1.set_xticklabels(short, fontsize=7.0, rotation=28, ha="right")
    ax2.set_xticks(x); ax2.set_xticklabels(short, fontsize=7.0, rotation=28, ha="right")
    ax1.set_ylabel(r"Pooled $f_{\rm SE}$ [%] (200k seeds, 95% Wilson CI)")
    ax2.set_ylabel(r"Pooled $f_{\times 2}$ [%] (200k seeds, 95% Wilson CI)")
    ax1.set_title(r"Super-Eddington Fraction ($\epsilon_0=0.10$)")
    ax2.set_title(r"Mass-Doubling Fraction ($\epsilon_0=0.10$)")
    ax2.axhline(1.5, color="tab:purple", ls=":", lw=1.2, label="Mehta+26 L15 (1.5%, z=21)")
    ax2.axhline(0.6, color="tab:red", ls="--", lw=1.2, label="Mehta+26 L15_BHFB (0.6%, z=21)")
    ax1.set_ylim(1.5e-3, 100.0); ax2.set_ylim(1.5e-3, 100.0)
    ax1.legend(fontsize=7.6, loc="lower left", framealpha=0.92)
    ax2.legend(fontsize=7.2, loc="upper right", framealpha=0.92)

    # Panel 3: Per-10k-seed M_max median + min-max range across 20 seeds at z=10
    med_m = [models_out[k]["per_10k_realization_stats"]["z10"]["M_final_max_Msun"]["median"] for k in names]
    min_m = [models_out[k]["per_10k_realization_stats"]["z10"]["M_final_max_Msun"]["min"] for k in names]
    max_m = [models_out[k]["per_10k_realization_stats"]["z10"]["M_final_max_Msun"]["max"] for k in names]
    yerr_m = [np.maximum(0.0, np.array(med_m) - np.array(min_m)), np.maximum(0.0, np.array(max_m) - np.array(med_m))]
    ax3.errorbar(x, med_m, yerr=yerr_m, fmt="D-", color="navy", lw=1.8, capsize=3.5, ms=5.0,
                 label=r"Per-$10^4$-seed median & [min, max] (20 seeds)")
    ax3.axhline(300.0, color="gray", ls=":", lw=1.2, label=r"Max initial seed mass ($300\,M_\odot$)")
    ax3.set_yscale("log")
    ax3.set_xticks(x); ax3.set_xticklabels(short, fontsize=7.0, rotation=28, ha="right")
    ax3.set_ylabel(r"$M_{\max}(z=10)$ per $10^4$ seeds [$M_\odot$]")
    ax3.set_title(r"Maximum Mass Spread Across 20 Seeds ($z=10$)")
    ax3.set_ylim(200.0, 1.0e8)
    ax3.legend(fontsize=7.3, loc="upper right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_feedback_ladder.png"))
    plt.close(fig)

    # Fig 3: Radiative efficiency standardization (10 seeds = 100k) & seed-mass dependence (20 seeds = 200k) at z=10
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5), dpi=160)
    eps_list = [0.057, 0.10, 0.321, 0.42]
    eff_specs = [
        ("M0_thermal", "M0_thermal", "tab:orange", "--", "s"),
        ("M2a_photo_shell_fullBHL", "M2a_fullBHL ($\\eta_p=0$)", "tab:blue", "-", "o"),
        ("M2b_photo_shell_Kiyuna", "M2b_Kiyuna ($\\eta_p=0$)", "tab:green", "-.", "D"),
        ("M3_wind_weak", "M3_wind ($\\eta_p=10^{-3}$)", "black", "-", "^"),
        ("M3_wind_strong", "M3_wind ($\\eta_p=10^{-2}$)", "crimson", ":", "v"),
    ]
    for m_key, m_lab, col, ls, mk in eff_specs:
        vals = [100.0 * eps_out[f"{m_key}_eps{e}"]["snapshots_pooled"]["z10"]["f_doubled"] for e in eps_list]
        lo = [100.0 * eps_out[f"{m_key}_eps{e}"]["snapshots_pooled"]["z10"]["f_doubled_ci95"][0] for e in eps_list]
        hi = [100.0 * eps_out[f"{m_key}_eps{e}"]["snapshots_pooled"]["z10"]["f_doubled_ci95"][1] for e in eps_list]
        yv = np.maximum(vals, 1.5e-3)
        yerr = [np.maximum(0.0, yv - np.maximum(lo, 1.5e-3)), np.maximum(0.0, np.maximum(hi, 1.5e-3) - yv)]
        ax1.errorbar(eps_list, yv, yerr=yerr, fmt=mk, linestyle=ls, color=col, lw=1.8, capsize=2.5, ms=4.8, label=m_lab)
    ax1.set_yscale("log")
    ax1.set_xlabel(r"Reference radiative efficiency $\epsilon_0$ ($\dot{M}_{\rm Edd}=L_{\rm Edd}/(\epsilon_0 c^2)$)")
    ax1.set_ylabel(r"Pooled $f_{\times 2}(z=10)$ [%] (100k seeds, 95% CI)")
    ax1.set_title(r"Efficiency Standardization: Mass Doubling ($z=10$)")
    ax1.set_ylim(1.2e-3, 15.0)
    ax1.legend(fontsize=7.5, loc="center right", framealpha=0.92)

    mbins = ["8-20_SN", "40-80_DC", "80-140_DC", "260-300_DC"]
    xm = np.arange(len(mbins))
    for m_key, m_lab, col, ls, mk in eff_specs:
        vals = [100.0 * models_out[m_key]["cond_by_Mseed_z10_pooled"][b]["f_doubled_z10"] for b in mbins]
        lo = [100.0 * models_out[m_key]["cond_by_Mseed_z10_pooled"][b]["f_doubled_z10_ci95"][0] for b in mbins]
        hi = [100.0 * models_out[m_key]["cond_by_Mseed_z10_pooled"][b]["f_doubled_z10_ci95"][1] for b in mbins]
        yv = np.maximum(vals, 1.5e-3)
        yerr = [np.maximum(0.0, yv - np.maximum(lo, 1.5e-3)), np.maximum(0.0, np.maximum(hi, 1.5e-3) - yv)]
        ax2.errorbar(xm, yv, yerr=yerr, fmt=mk, linestyle=ls, color=col, lw=1.8, capsize=2.5, ms=4.8, label=m_lab)
    ax2.set_yscale("log")
    ax2.set_xticks(xm)
    ax2.set_xticklabels(["8-20 $M_\\odot$\n(SN)", "40-80 $M_\\odot$\n(DC)", "80-140 $M_\\odot$\n(DC)", "260-300 $M_\\odot$\n(DC)"], fontsize=8.3)
    ax2.set_ylabel(r"Pooled $f_{\times 2}(z=10)$ [%] (200k seeds, 95% CI)")
    ax2.set_title(r"Seed-Mass & Progenitor-Channel Dependence ($z=10$)")
    ax2.set_ylim(1.2e-3, 100.0)
    ax2.legend(fontsize=7.5, loc="upper left", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_efficiency_and_seed_mass.png"))
    plt.close(fig)


def main():
    t0 = time.time()
    n_workers = int(os.environ.get("PC004038_WORKERS", str(min(2, os.cpu_count() or 1))))
    n_workers = max(1, min(2, n_workers))
    print(f"[PC-004038] Starting full revised study (workers={n_workers})...", flush=True)

    print("[PC-004038] Running Part 1: Benchmarks & Kiyuna (2026) Ceiling Comparison...", flush=True)
    bench = run_benchmarks()

    print("[PC-004038] Running Part 2: Generalized Analytical + 2D BDF ODE Growth-Ceiling Map...", flush=True)
    ceil_map = run_generalized_ceiling_map()

    with ProcessPoolExecutor(max_workers=n_workers) if n_workers > 1 else _DummyExec() as ex:
        exec_obj = ex if n_workers > 1 else None

        print(f"[PC-004038] Running Part 3: Feedback Ladder (10 models x {len(ENSEMBLE_SEEDS_20)} seeds = {10000*len(ENSEMBLE_SEEDS_20):,} seeds/model, n_steps={BASELINE_N_STEPS})...", flush=True)
        ladder_specs = [
            ("M0_noBHFB",               dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M0_noBHFB",               eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="physical"), ENSEMBLE_SEEDS_20),
            ("M0_thermal",              dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M0_thermal",              eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="physical"), ENSEMBLE_SEEDS_20),
            ("M1_progHII",              dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M1_progHII",              eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="physical"), ENSEMBLE_SEEDS_20),
            ("M2a_photo_shell_fullBHL", dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2a_photo_shell_fullBHL", eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="physical"), ENSEMBLE_SEEDS_20),
            ("M2b_photo_shell_Kiyuna",  dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="physical"), ENSEMBLE_SEEDS_20),
            ("M3_wind_weak",            dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M3_wind_weak",            eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.001, bh_evac_mode="physical"), ENSEMBLE_SEEDS_20),
            ("M3_wind_strong",          dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M3_wind_strong",          eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.01,  bh_evac_mode="physical"), ENSEMBLE_SEEDS_20),
            ("M3_wind_iso",             dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M3_wind_iso",             eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.27,  bh_evac_mode="physical"), ENSEMBLE_SEEDS_20),
            ("M4_coh_spin",             dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M4_full_spin",            eps_0_ref=0.10, spin_mode="coherent",   eta_wind_p=0.001, bh_evac_mode="physical"), ENSEMBLE_SEEDS_20),
            ("M4_chaotic_spin",         dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M4_full_spin",            eps_0_ref=0.10, spin_mode="chaotic",    eta_wind_p=0.001, bh_evac_mode="physical"), ENSEMBLE_SEEDS_20),
        ]
        models_out, ladder_grouped = run_multiseed_batch(ladder_specs, executor=exec_obj, return_grouped=True)

        paired_comps = {
            "KiyunaRate_vs_FullBHL_eta0": paired_seed_comparison(
                models_out["M2a_photo_shell_fullBHL"], models_out["M2b_photo_shell_Kiyuna"],
                "M2a_photo_shell_fullBHL", "M2b_photo_shell_Kiyuna"
            ),
            "WindWeak1e-3_vs_KiyunaRate0": paired_seed_comparison(
                models_out["M2b_photo_shell_Kiyuna"], models_out["M3_wind_weak"],
                "M2b_photo_shell_Kiyuna", "M3_wind_weak"
            ),
            "WindStrong1e-2_vs_KiyunaRate0": paired_seed_comparison(
                models_out["M2b_photo_shell_Kiyuna"], models_out["M3_wind_strong"],
                "M2b_photo_shell_Kiyuna", "M3_wind_strong"
            ),
            "WindIso0.27_vs_KiyunaRate0": paired_seed_comparison(
                models_out["M2b_photo_shell_Kiyuna"], models_out["M3_wind_iso"],
                "M2b_photo_shell_Kiyuna", "M3_wind_iso"
            ),
            "WindWeak1e-3_vs_FullBHL_legacy": paired_seed_comparison(
                models_out["M2a_photo_shell_fullBHL"], models_out["M3_wind_weak"],
                "M2a_photo_shell_fullBHL", "M3_wind_weak"
            ),
        }

        print(f"[PC-004038] Running Part 3c: Strictly Synchronized CRN Counterfactual Audit (5 models x {len(ENSEMBLE_SEEDS_20)} seeds = 200,000 seeds/model)...", flush=True)
        crn_specs = [
            ("M2a_photo_shell_fullBHL", dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2a_photo_shell_fullBHL", eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="physical", crn_synced=True), ENSEMBLE_SEEDS_20),
            ("M2b_photo_shell_Kiyuna",  dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="physical", crn_synced=True), ENSEMBLE_SEEDS_20),
            ("M3_wind_weak",            dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M3_wind_weak",            eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.001, bh_evac_mode="physical", crn_synced=True), ENSEMBLE_SEEDS_20),
            ("M3_wind_strong",          dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M3_wind_strong",          eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.01,  bh_evac_mode="physical", crn_synced=True), ENSEMBLE_SEEDS_20),
            ("M3_wind_iso",             dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M3_wind_iso",             eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.27,  bh_evac_mode="physical", crn_synced=True), ENSEMBLE_SEEDS_20),
        ]
        crn_out = run_multiseed_batch(crn_specs, executor=exec_obj)
        crn_paired = {
            "KiyunaRate_vs_FullBHL_eta0": paired_seed_comparison(
                crn_out["M2a_photo_shell_fullBHL"], crn_out["M2b_photo_shell_Kiyuna"],
                "M2a_photo_shell_fullBHL", "M2b_photo_shell_Kiyuna"
            ),
            "WindWeak1e-3_vs_KiyunaRate0": paired_seed_comparison(
                crn_out["M2b_photo_shell_Kiyuna"], crn_out["M3_wind_weak"],
                "M2b_photo_shell_Kiyuna", "M3_wind_weak"
            ),
            "WindStrong1e-2_vs_KiyunaRate0": paired_seed_comparison(
                crn_out["M2b_photo_shell_Kiyuna"], crn_out["M3_wind_strong"],
                "M2b_photo_shell_Kiyuna", "M3_wind_strong"
            ),
            "WindIso0.27_vs_KiyunaRate0": paired_seed_comparison(
                crn_out["M2b_photo_shell_Kiyuna"], crn_out["M3_wind_iso"],
                "M2b_photo_shell_Kiyuna", "M3_wind_iso"
            ),
        }

        print(f"[PC-004038] Running Part 3b: ISM Tail, Warm-Core, IMF, Omukai+05 EOS & Thermal-Evacuation Prescription Sensitivity ({len(SENS_SEEDS_10)} seeds = 100,000 seeds/variant)...", flush=True)
        sens_specs = [
            # ISM/Warm-core/IMF sensitivity on Kiyuna-rate baseline (M2b_photo_shell_Kiyuna, eta_p=0)
            ("M2b_Kiyuna_topheavy_M1.3",       dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   alpha_m=0.50, f_warm_atomic=0.35, imf_slope=-1.3, bh_evac_mode="physical"), SENS_SEEDS_10),
            ("M2b_Kiyuna_fwarm0.00_cold",      dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   alpha_m=0.50, f_warm_atomic=0.00, bh_evac_mode="physical"), SENS_SEEDS_10),
            ("M2b_Kiyuna_fwarm1.00_warm",      dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   alpha_m=0.50, f_warm_atomic=1.00, bh_evac_mode="physical"), SENS_SEEDS_10),
            ("M2b_Kiyuna_alpha0.75",           dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   alpha_m=0.75, f_warm_atomic=0.35, bh_evac_mode="physical"), SENS_SEEDS_10),
            ("M2b_Kiyuna_alpha1.00",           dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   alpha_m=1.00, f_warm_atomic=0.35, bh_evac_mode="physical"), SENS_SEEDS_10),
            ("M2b_Kiyuna_pureLN",              dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   alpha_m=None, f_warm_atomic=0.35, bh_evac_mode="physical"), SENS_SEEDS_10),
            # Same cold/warm/IMF checks on M2a_photo_shell_fullBHL for direct continuity
            ("M2a_fullBHL_topheavy_M1.3",      dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2a_photo_shell_fullBHL", eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   alpha_m=0.50, f_warm_atomic=0.35, imf_slope=-1.3, bh_evac_mode="physical"), SENS_SEEDS_10),
            ("M2a_fullBHL_fwarm0.00_cold",     dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2a_photo_shell_fullBHL", eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   alpha_m=0.50, f_warm_atomic=0.00, bh_evac_mode="physical"), SENS_SEEDS_10),
            ("M2a_fullBHL_fwarm1.00_warm",     dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2a_photo_shell_fullBHL", eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   alpha_m=0.50, f_warm_atomic=1.00, bh_evac_mode="physical"), SENS_SEEDS_10),
            # Omukai et al. (2005) 3-body H2 heating cold-gas EOS sensitivity
            ("omukai05_M2b_Kiyuna_cold0",      dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   f_warm_atomic=0.00, cold_eos="omukai05", bh_evac_mode="physical"), SENS_SEEDS_10),
            ("omukai05_M2b_Kiyuna_base",       dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   f_warm_atomic=0.35, cold_eos="omukai05", bh_evac_mode="physical"), SENS_SEEDS_10),
            ("omukai05_M3_wind_weak_base",     dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M3_wind_weak",            eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.001, f_warm_atomic=0.35, cold_eos="omukai05", bh_evac_mode="physical"), SENS_SEEDS_10),
            ("omukai05_M3_wind_strong_base",   dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M3_wind_strong",          eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.01,  f_warm_atomic=0.35, cold_eos="omukai05", bh_evac_mode="physical"), SENS_SEEDS_10),
            # Alternative converged bh_evac prescription #1: 1.0 Myr hydrodynamic cavity blow-out even during trapped bursts
            ("hydroEvac1Myr_M2a_fullBHL",      dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2a_photo_shell_fullBHL", eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="hydro_cavity_all"), SENS_SEEDS_10),
            ("hydroEvac1Myr_M2b_Kiyuna",       dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="hydro_cavity_all"), SENS_SEEDS_10),
            ("hydroEvac1Myr_M3_wind_weak",     dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M3_wind_weak",            eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.001, bh_evac_mode="hydro_cavity_all"), SENS_SEEDS_10),
            ("hydroEvac1Myr_M3_wind_strong",   dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M3_wind_strong",          eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.01,  bh_evac_mode="hydro_cavity_all"), SENS_SEEDS_10),
            ("hydroEvac1Myr_M3_wind_iso",      dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M3_wind_iso",             eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.27,  bh_evac_mode="hydro_cavity_all"), SENS_SEEDS_10),
            # Alternative bh_evac diagnostic #2: legacy uncooled f_c = 0.10 E_fb > E_bind enforced at exact sub-step crossing
            ("adiabaticSubstep_M0_thermal",    dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M0_thermal",              eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="adiabatic_substep"), SENS_SEEDS_10),
            ("adiabaticSubstep_M2a_fullBHL",   dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2a_photo_shell_fullBHL", eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="adiabatic_substep"), SENS_SEEDS_10),
            ("adiabaticSubstep_M2b_Kiyuna",    dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna",  eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0,   bh_evac_mode="adiabatic_substep"), SENS_SEEDS_10),
            ("adiabaticSubstep_M3_wind_weak",  dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model="M3_wind_weak",            eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.001, bh_evac_mode="adiabatic_substep"), SENS_SEEDS_10),
        ]
        ism_sens = run_multiseed_batch(sens_specs, executor=exec_obj)

        print(f"[PC-004038] Running Part 4: Radiative Efficiency Standardization ({len(SENS_SEEDS_10)} seeds = 100,000 seeds/point; reusing eps_0=0.10 from Part 3)...", flush=True)
        sm_map = {0.057: "fixed_0.0", 0.10: "fixed_0.68", 0.321: "fixed_0.998", 0.42: "fixed_1.0"}
        eff_models = [
            ("M0_thermal", 0.0),
            ("M2a_photo_shell_fullBHL", 0.0),
            ("M2b_photo_shell_Kiyuna", 0.0),
            ("M3_wind_weak", 0.001),
            ("M3_wind_strong", 0.01),
        ]
        eps_specs = []
        for m_name, eta_p in eff_models:
            for e0 in [0.057, 0.321, 0.42]:
                eps_specs.append((
                    f"{m_name}_eps{e0}",
                    dict(n_seeds=10000, n_steps=BASELINE_N_STEPS, model=m_name, eps_0_ref=e0, spin_mode=sm_map[e0], eta_wind_p=eta_p, bh_evac_mode="physical"),
                    SENS_SEEDS_10
                ))
        eps_new = run_multiseed_batch(eps_specs, executor=exec_obj)
        eps_out = {}
        for m_name, _ in eff_models:
            for e0 in [0.057, 0.10, 0.321, 0.42]:
                k = f"{m_name}_eps{e0}"
                if e0 == 0.10:
                    eps_out[k] = aggregate_multiseed(ladder_grouped[m_name][:len(SENS_SEEDS_10)], SENS_SEEDS_10)
                else:
                    eps_out[k] = eps_new[k]

        print("[PC-004038] Running Part 5: Multi-Seed 3-Level Convergence Audit (n_steps = 320, 640, 1280; 100,000 seeds/level)...", flush=True)
        reuse_640 = {
            "M0_thermal": eps_out["M0_thermal_eps0.1"],
            "M2a_photo_shell_fullBHL": eps_out["M2a_photo_shell_fullBHL_eps0.1"],
            "M2b_photo_shell_Kiyuna": eps_out["M2b_photo_shell_Kiyuna_eps0.1"],
            "M3_wind_weak": eps_out["M3_wind_weak_eps0.1"],
            "M3_wind_strong": eps_out["M3_wind_strong_eps0.1"],
            "hydroEvac1Myr_M2b_Kiyuna": ism_sens["hydroEvac1Myr_M2b_Kiyuna"],
            "adiabaticSubstep_M2b_Kiyuna": ism_sens["adiabaticSubstep_M2b_Kiyuna"],
        }
        conv = run_convergence_audit(executor=exec_obj, reuse_640=reuse_640)

    print("[PC-004038] Generating Updated Figures...", flush=True)
    make_figures(ceil_map, models_out, eps_out)

    elapsed_s = time.time() - t0
    full = {
        "part1_benchmarks": bench,
        "part2_generalized_ceiling": ceil_map,
        "part3_feedback_ladder_200k": models_out,
        "part3_paired_seed_comparisons": paired_comps,
        "part3c_crn_paired_counterfactual_200k": crn_out,
        "part3c_crn_paired_comparisons": crn_paired,
        "part3b_sensitivity_100k": ism_sens,
        "part4_efficiency_standardization_100k": eps_out,
        "part5_convergence_audit": conv,
    }
    out_path = os.path.join(BASE_DIR, "results_summary.json")
    with open(out_path, "w") as fp:
        json.dump(full, fp, indent=2)
    print(f"[PC-004038] Complete in {elapsed_s:.1f}s! Saved {out_path}")


class _DummyExec:
    def __enter__(self):
        return self
    def __exit__(self, *args):
        return False


if __name__ == "__main__":
    main()
