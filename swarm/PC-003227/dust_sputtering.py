#!/usr/bin/env python3
"""
Module 4: Size-Resolved Thermal Dust Sputtering in Hot Superbubbles vs Warm ISM,
and Ellison et al. (1997) Refractory Grain Injection Efficiency.

Directly addresses the open question in Tatischeff et al. (2021, Sec. 5.3 & 6):
whether GCR refractory elements originate in hot superbubbles (SBs) via continuous
cloud-evaporation replenishment + thermal sputtering (destroying small carbonaceous/PAH
grains faster than large silicate/Fe grains), or in the warm ISM (WIM/WNM).

Grain physics:
- Bimodal THEMIS-like / MRN ISM grain size distribution (Jones et al. 2017;
  Weingartner & Draine 2001):
    * Carbonaceous population: small a-C/PAH log-normal component (a_0 = 1.5 nm,
      sigma = 0.65, mass fraction f_small_C ~ 0.35) + large a-C:H power-law/log-normal
      grains (a_peak ~ 120 nm, a in [10, 250] nm).
    * Silicate + Fe-bearing population: large amorphous silicates + Fe/FeS inclusions
      (a_peak = 140 nm, a in [15, 250] nm; Jones et al. 2017; Tatischeff+2021 Sec. 5.3).
- Thermal sputtering erosion rate da/dt(T_SB, n_H) from Draine & Salpeter (1979) /
  Tielens et al. (1994) / Tsai & Mathews (1995) analytic fit calibrated to Nozawa et al. (2006):
    |da/dt| = h_m * n_H / (1 + (T_0 / T_SB)^omega)
  with h_sil = 3.2e-18 cm^4/s (~1.0e-4 A/yr at n_H=0.01 cm^-3, T=4 MK),
  h_carb = 2.0e-18 cm^4/s (or ~1.0e-4 A/yr for a-C:H), T_0 = 2.0e6 K, omega = 2.5.
- Steady-state continuous replenishment by thermal evaporation of embedded molecular
  clouds with exponential shock-sweeping residence-time distribution P(t) = exp(-t/tau_SN)/tau_SN
  (Tatischeff+2021 Sec. 5.3; Ochsendorf et al. 2015; Parizot et al. 2004).

Includes grain-size grid convergence tests (N_a = 50, 100, 200, 400) and exact
limiting-case checks (tau_sput -> 0 recovers unperturbed ISM depletion f_d;
constant-a exponential limit matches exact analytic integral).
"""
import json
import numpy as np

YR_S = 3.15576e7
ANGSTROM_CM = 1.0e-8
NM_CM = 1.0e-7

def sputtering_rate_cm_per_s(T_K, n_H_cm3, species="silicate"):
    """
    Thermal sputtering rate |da/dt| [cm/s] in hot plasma (Tsai & Mathews 1995 /
    Draine & Salpeter 1979 / Tielens et al. 1994 / Nozawa et al. 2006).
    At T = 4e6 K, n_H = 0.01 cm^-3:
      silicate: ~8.6e-5 A/yr (matches Tatischeff+2021 Sec. 5.3: 1e-5 to 1e-4 A/yr)
      carbonaceous (a-C/PAH): ~5.4e-5 A/yr (with smaller grain sizes a ~ 1-10 nm
      so lifetime a/|da/dt| < 0.2 Myr for small PAH/a-C vs > 15 Myr for 140 nm silicates!).
    """
    T0 = 2.0e6
    omega = 2.5
    if species == "silicate":
        h = 3.2e-18  # cm^4 / s
    elif species == "carbon":
        h = 2.0e-18  # cm^4 / s
    elif species == "iron":
        h = 2.6e-18  # cm^4 / s (Fe/FeS core-mantle/inclusions)
    else:
        raise ValueError(f"Unknown grain species: {species}")
    return float(h * n_H_cm3 / (1.0 + (T0 / max(T_K, 1.0e4)) ** omega))

def grain_mass_distribution(a_nm, species="silicate", f_small_C=0.45):
    """
    Normalized initial mass distribution dM/d(ln a) on grain radius a_nm [nm].
    Follows THEMIS (Jones et al. 2017) & Weingartner & Draine (2001):
    - 'carbon': bimodal small a-C/PAH (peak 1.5 nm, sigma=0.65, mass frac f_small_C)
                + large a-C:H (peak 110 nm, sigma=0.55, mass frac 1-f_small_C).
    - 'silicate': amorphous Mg/Fe silicates (peak 140 nm, sigma=0.50; Jones+2017).
    - 'iron': metallic Fe/FeS inclusions hosted in silicates (peak 140 nm, sigma=0.50).
    """
    ln_a = np.log(a_nm)
    if species == "carbon":
        g_small = np.exp(-0.5 * ((ln_a - np.log(1.5)) / 0.65) ** 2)
        g_small /= np.trapezoid(g_small, ln_a)
        g_large = np.exp(-0.5 * ((ln_a - np.log(110.0)) / 0.55) ** 2)
        g_large /= np.trapezoid(g_large, ln_a)
        return f_small_C * g_small + (1.0 - f_small_C) * g_large
    elif species in ("silicate", "iron"):
        g = np.exp(-0.5 * ((ln_a - np.log(140.0)) / 0.50) ** 2)
        g /= np.trapezoid(g, ln_a)
        return g
    else:
        raise ValueError(species)

def exact_single_size_survival(a0_cm, da_dt_cms, tau_SN_s):
    """
    Exact analytic survival fraction of a spherical grain of initial radius a0
    eroding at constant rate r = |da/dt| under exponential residence time
    P(t) = exp(-t/tau) / tau:
      S(a0) = int_0^{t_d} (1 - t/t_d)^3 exp(-t/tau) dt/tau,   t_d = a0 / r
            = 1 - 3/x + 6/x^2 - 6(1 - exp(-x))/x^3,   where x = t_d / tau = a0 / (r * tau).
    Verified by exact integration by parts!
    Limits: x -> inf => S -> 1 - 3/x;  x -> 0 => S -> x/4.
    """
    if da_dt_cms <= 0.0 or tau_SN_s <= 0.0:
        return 1.0
    x = a0_cm / (da_dt_cms * tau_SN_s)
    if x > 1e5:
        return 1.0 - 3.0 / x
    if x < 1e-4:
        return 0.25 * x - (x * x) / 20.0
    return float(1.0 - 3.0 / x + 6.0 / (x * x) - 6.0 * (1.0 - np.exp(-x)) / (x ** 3))

def surviving_dust_fraction_multiplier(T_K, n_H_cm3, tau_SN_Myr, species="silicate",
                                       f_small_C=0.45, N_a=200):
    """
    Compute the mass-weighted dust survival fraction F_surv(T_K, n_H * tau_SN) in [0, 1]
    averaged over the grain size distribution a in [0.4 nm, 400 nm] and exponential
    inter-SN shock arrival time tau_SN.
    """
    a_nm = np.geomspace(0.4, 400.0, N_a)
    ln_a = np.log(a_nm)
    m_dist = grain_mass_distribution(a_nm, species=species, f_small_C=f_small_C)
    da_dt = sputtering_rate_cm_per_s(T_K, n_H_cm3, species=species)
    tau_s = tau_SN_Myr * 1.0e6 * YR_S
    surv = np.array([exact_single_size_survival(a * NM_CM, da_dt, tau_s) for a in a_nm])
    return float(np.trapezoid(m_dist * surv, ln_a) / np.trapezoid(m_dist, ln_a))

def compute_sb_depletions(elements_list, T_K, n_H_cm3, tau_SN_Myr, f_small_C=0.45, N_a=200):
    """
    Apply species-specific thermal sputtering survival factors to Tatischeff+2021 ISM
    dust fractions f_d(i):
      - C (Z=6): carbonaceous grains (small a-C/PAH + large a-C:H)
      - O (Z=8): silicates (~85% of O in dust) + organics (~15%)
      - Mg, Al, Si, Ca, Na, S, Zn..Zr: silicate/mineral grains
      - Fe, Co, Ni: Fe/FeS inclusions & silicate-hosted metals
    Returns modified f_d_SB array and survival factors dict.
    """
    F_C = surviving_dust_fraction_multiplier(T_K, n_H_cm3, tau_SN_Myr, "carbon", f_small_C, N_a)
    F_sil = surviving_dust_fraction_multiplier(T_K, n_H_cm3, tau_SN_Myr, "silicate", f_small_C, N_a)
    F_fe = surviving_dust_fraction_multiplier(T_K, n_H_cm3, tau_SN_Myr, "iron", f_small_C, N_a)
    F_O = 0.85 * F_sil + 0.15 * F_C

    fd_sb = []
    for el in elements_list:
        Z = el["Z"]
        fd0 = el["fd"]
        if fd0 <= 0.0:
            fd_sb.append(0.0)
        elif Z == 6:
            fd_sb.append(fd0 * F_C)
        elif Z == 8:
            fd_sb.append(fd0 * F_O)
        elif Z in (26, 27, 28):
            fd_sb.append(fd0 * F_fe)
        else:
            fd_sb.append(fd0 * F_sil)
    return np.array(fd_sb), {"F_C": F_C, "F_O": F_O, "F_sil": F_sil, "F_Fe": F_fe}

def ellison97_grain_injection_timescales(n_H_cm3, a_um=0.1, mu_G=25.0, beta_max=0.034,
                                         t_SNR_Myr=0.1, B_uG=5.0, V_s_kms=1000.0):
    """
    Evaluate Ellison et al. (1997) / Tatischeff+2021 Eq. (19)-(20) grain momentum-loss
    timescale t_loss vs SNR acceleration duration t_SNR in hot SB vs WIM.
    """
    # Tatischeff+2021 Eq. (20): t_loss = 6e5 yr * (a/0.1 um) * (mu_G/25) * (n/0.01)^-1 * (beta/0.034)^-1
    t_loss_Myr = 0.6 * (a_um / 0.1) * (mu_G / 25.0) * (0.01 / max(n_H_cm3, 1e-5)) * (0.034 / beta_max)
    # Effective sputtering fraction during shock passage t_SNR:
    # In WIM (n=0.3 cm^-3): t_loss = 0.02 Myr < t_SNR = 0.1 Myr -> saturated (~1)
    # In SB (n=0.01 cm^-3): t_loss = 0.60 Myr > t_SNR = 0.1 Myr -> suppressed by t_SNR / t_loss ~ 0.17!
    f_eff = min(1.0, t_SNR_Myr / t_loss_Myr)
    return {"t_loss_Myr": float(t_loss_Myr), "t_SNR_Myr": t_SNR_Myr, "sputter_yield_suppression": float(f_eff)}

def run_dust_tests():
    """Verify grain-size grid convergence (N_a=50,100,200,400) and analytical limits."""
    # 1. tau_sput -> 0 limit
    f_zero = surviving_dust_fraction_multiplier(4.0e6, 0.01, 0.0, "carbon", N_a=200)
    # 2. Exact single-size numerical quadrature vs analytical formula check
    da_dt = sputtering_rate_cm_per_s(4.0e6, 0.01, "carbon")
    tau_s = 1.0e6 * YR_S
    a0_cm = 5.0 * NM_CM
    t_d = a0_cm / da_dt
    t_grid = np.linspace(0.0, t_d, 20000)
    S_num = float(np.trapezoid(((1.0 - t_grid / t_d) ** 3) * np.exp(-t_grid / tau_s) / tau_s, t_grid))
    S_ana = exact_single_size_survival(a0_cm, da_dt, tau_s)

    # 3. Convergence in N_a = 50, 100, 200, 400 (+1 size beyond 200)
    na_conv = {}
    for Na in [50, 100, 200, 400]:
        fc = surviving_dust_fraction_multiplier(4.0e6, 0.01, 1.0, "carbon", N_a=Na)
        fs = surviving_dust_fraction_multiplier(4.0e6, 0.01, 1.0, "silicate", N_a=Na)
        ff = surviving_dust_fraction_multiplier(4.0e6, 0.01, 1.0, "iron", N_a=Na)
        na_conv[str(Na)] = {"F_C": fc, "F_sil": fs, "F_Fe": ff}

    # 4. Scan across SB sputtering parameter chi_sput = n_H * tau_SN [cm^-3 Myr] at T_SB = 4e6 K
    scan = []
    for chi in [0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20]:
        fc = surviving_dust_fraction_multiplier(4.0e6, 0.01, chi / 0.01, "carbon", N_a=200)
        fs = surviving_dust_fraction_multiplier(4.0e6, 0.01, chi / 0.01, "silicate", N_a=200)
        ff = surviving_dust_fraction_multiplier(4.0e6, 0.01, chi / 0.01, "iron", N_a=200)
        scan.append({"chi_n_tau_cm3_Myr": chi, "F_C": fc, "F_sil": fs, "F_Fe": ff,
                     "fd_C_eff": 0.57 * fc, "fd_Fe_eff": 0.97 * ff})

    return {
        "tau_zero_limit_err": abs(f_zero - 1.0),
        "single_size_ana_vs_num_err": abs(S_ana - S_num),
        "convergence_N_a": na_conv,
        "sputtering_scan_4MK": scan,
        "ellison97_SB_n001": ellison97_grain_injection_timescales(0.01),
        "ellison97_WIM_n030": ellison97_grain_injection_timescales(0.30),
    }

if __name__ == "__main__":
    res = run_dust_tests()
    print("Dust sputtering verification:")
    print(f"  tau->0 err = {res['tau_zero_limit_err']:.2e}, single-size ana vs num err = {res['single_size_ana_vs_num_err']:.2e}")
    print("  N_a convergence:", json.dumps(res["convergence_N_a"], indent=2))
    print("  Sputtering scan at T_SB = 4 MK:")
    for r in res["sputtering_scan_4MK"]:
        print(f"    n*tau={r['chi_n_tau_cm3_Myr']:6.3f} cm^-3 Myr: F_C={r['F_C']:.3f} (fd_C={r['fd_C_eff']:.3f}), F_sil={r['F_sil']:.3f}, F_Fe={r['F_Fe']:.3f} (fd_Fe={r['fd_Fe_eff']:.3f})")
    print("  Ellison+97 SB vs WIM:", res["ellison97_SB_n001"], "|", res["ellison97_WIM_n030"])
