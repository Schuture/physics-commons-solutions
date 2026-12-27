"""
Quantitative Test of 2D/3D OTCS Reconnection Onset Criterion at Observed
Earth Magnetotail Downtail Distances (X in [-10, -35] R_E).

Uses ONLY opened empirical observations:
  - Artemyev et al. (2013, Ann. Geophys. 31, 1109): THEMIS Bz(X) & Te(X) profiles
    (both Model A: 7 nT / (-1 - X/5 R_E) and Model B: -1 + 8*(-1.3 - X/4.5)^-0.7).
  - Artemyev et al. (2011a, Ann. Geophys. 29, 2253): Cluster Tp = 11 * Te^0.62 (MK).
  - Sitnov et al. (2019, Space Sci. Rev. 215:31) & Runov et al. (2006, Ann. Geophys. 24, 247):
    lobe field B0(X), embedded TCS half-thickness (1-3 rho_i / 400-2000 km), and
    pre-onset Bz-hump observations (15-20 R_E, peak 6-8 nT, alpha ~ 1.5-4).
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["NUMBA_NUM_THREADS"] = "2"

import math
import numpy as np
from scipy.optimize import brentq
from otcs_2d_core import b_weak1_scalar, solve_2d_variational, flux_tube_volume_and_Cd
from otcs_3d_modes import solve_bici_local

# Physical constants (SI)
E_CHARGE = 1.602176634e-19
M_PROTON = 1.67262192369e-27
MU_0 = 4.0e-7 * math.pi
R_E_KM = 6371.0
KEV_TO_J = 1e3 * E_CHARGE
KEV_TO_MK = 11.604518  # 1 keV / k_B in 10^6 K


def empirical_magnetotail_profile(X_RE, model="A", growth_phase=True):
    """
    Return empirical magnetotail plasma-sheet parameters at downtail GSM X_RE (< 0).
    """
    r = abs(X_RE)
    # 1. Artemyev et al. (2013) THEMIS Bz(X) and Te(X)
    if model == "A":
        Bz_quiet_nT = 7.0 / (-1.0 + r / 5.0)
        Te_keV = 2.0 / (-1.0 + r / 5.0)
    else:
        Bz_quiet_nT = max(0.3, -1.0 + 8.0 * (-1.3 + r / 4.5) ** (-0.7))
        Te_keV = 1.7 * (-1.3 + r / 4.5) ** (-0.7)

    # 2. Artemyev et al. (2011a) Cluster proton temperature Tp(MK) = 11 * Te(MK)^0.62
    Te_MK = Te_keV * KEV_TO_MK
    Ti_MK = 11.0 * (Te_MK ** 0.62)
    Ti_keV = Ti_MK / KEV_TO_MK
    tau = Te_keV / Ti_keV

    # 3. Lobe magnetic field B0(X) matching Slavin+1985 (40-50 nT at 12 R_E, 10 nT at 60 R_E)
    #    and Runov+2006 (~25 nT at 19 R_E), with +25% open flux loading in late growth phase
    #    (Shukhtina+2014 / Gordeev+2017b in Sitnov et al. 2019 Sec. 2.3)
    B0_ref = 30.0 if growth_phase else 24.0
    B0_nT = B0_ref * (r / 20.0) ** (-0.85)

    # Late growth-phase equatorial stretching (closed flux depletion reduces Bz to ~0.55*Bz_quiet,
    # matching 1-3 nT at 15-25 R_E reported in Petrukovich+2007, 2013 & Sitnov+2019 Fig. 4)
    Bz_nT = (0.55 * Bz_quiet_nT) if growth_phase else Bz_quiet_nT
    bz_ratio = Bz_nT / B0_nT

    # Derived proton kinetic scales
    B0_T = B0_nT * 1e-9
    v_Ti_ms = math.sqrt(2.0 * Ti_keV * KEV_TO_J / M_PROTON)
    Omega_i0 = E_CHARGE * B0_T / M_PROTON  # rad/s
    rho_i0_km = (v_Ti_ms / Omega_i0) * 1e-3
    # Density from vertical pressure balance n0*(Ti + Te) = B0^2/(2*mu0)
    P_mag = B0_T * B0_T / (2.0 * MU_0)
    n0_m3 = P_mag / ((Ti_keV + Te_keV) * KEV_TO_J)
    n0_cm3 = n0_m3 * 1e-6
    # Ion inertial length d_i = c / omega_pi
    d_i_km = 227.7 / math.sqrt(max(n0_cm3, 1e-4))
    # Normal-field ion gyrofrequency Omega_zn = (Bz/B0) * Omega_i0
    Omega_zn = bz_ratio * Omega_i0

    return {
        "X_RE": X_RE,
        "B0_nT": B0_nT,
        "Bz_nT": Bz_nT,
        "bz_ratio": bz_ratio,
        "Ti_keV": Ti_keV,
        "Te_keV": Te_keV,
        "tau": tau,
        "n0_cm3": n0_cm3,
        "v_Ti_kms": v_Ti_ms * 1e-3,
        "Omega_i0": Omega_i0,
        "Omega_zn": Omega_zn,
        "rho_i0_km": rho_i0_km,
        "rho_i0_RE": rho_i0_km / R_E_KM,
        "d_i_km": d_i_km,
    }


def evaluate_downtail_onset(X_list=(-12, -15, -18, -20, -25, -30, -35),
                            delta1_list=(0.0, 0.08, 0.15, 0.25),
                            model="A", alpha_hump=2.5, ell_h_RE=2.5,
                            L_halo_RE=1.2, eta_sp_func=None, D_ion_slope_func=None):
    """
    Evaluate the exact 2D OTCS stability & reconnection onset criterion across
    downtail distances X_RE in [-12, -35] R_E.

    At each X_RE:
      - Outer plasma sheet half-thickness L_H(X) is constrained by observed tail plasma
        sheet thickness (L_halo ~ 1.0 - 1.5 R_E at 15-30 R_E, growing slowly downtail as
        L_H(X) = L_halo_RE * (|X|/20 R_E)^0.5, matching Sitnov+2019 Sec. 2.1).
      - Embedding parameter delta2(X) = rho_i0(X) / L_H(X) (~0.03 - 0.08 for quiet sheet,
        or ~0.12 - 0.25 for growth-phase thinned plasma sheet L_H ~ 0.25 - 0.5 R_E!).
      - For isotropic Harris (delta1 = 0), current-sheet thickness equals L_H(X);
        we ALSO track the exact Schindler inflation L_H_Schindler(X) from X0 = -10 R_E!
      - For OTCS (delta1 > 0), embedded Speiser current half-thickness L_TCS(X) = L_eff(X)
        stays ion-scale (1 - 3 rho_i) even when embedded inside a wide halo L_H(X)!
    """
    rows = []
    # Compute exact Schindler inflation integral from X0 = -10 R_E (starting at L0 = 0.20 R_E)
    X_fine = np.linspace(-10.0, -36.0, 261)
    p0 = empirical_magnetotail_profile(-10.0, model=model, growth_phase=True)
    L0_anchor_RE = 0.20  # 1274 km (~4 rho_i at -10 R_E)
    psi_int = np.zeros_like(X_fine)
    for i in range(1, len(X_fine)):
        pm = empirical_magnetotail_profile(0.5 * (X_fine[i - 1] + X_fine[i]), model=model, growth_phase=True)
        dX = abs(X_fine[i] - X_fine[i - 1])
        psi_int[i] = psi_int[i - 1] + (pm["Bz_nT"] / p0["B0_nT"]) * (dX / L0_anchor_RE)

    for X_RE in X_list:
        prof = empirical_magnetotail_profile(X_RE, model=model, growth_phase=True)
        # Interpolate Schindler inflation factor theta_Sch(X) for isotropic sheet
        idx_f = np.argmin(np.abs(X_fine - X_RE))
        theta_Sch = math.exp(min(psi_int[idx_f], 20.0))
        L_iso_Sch_RE = L0_anchor_RE * theta_Sch
        L_iso_Sch_rho = L_iso_Sch_RE / prof["rho_i0_RE"]

        # Observed growth-phase background plasma sheet half-thickness (~0.35 R_E at 15 R_E -> ~0.60 R_E at 30 R_E)
        L_H_RE = L_halo_RE * (abs(X_RE) / 20.0) ** 0.5
        delta2_loc = prof["rho_i0_RE"] / L_H_RE
        # Clamp delta2_loc for Sitnov-Arnold asymptotic regime (<= 0.35)
        delta2_loc = min(delta2_loc, 0.35)
        bz0 = prof["bz_ratio"]
        tau = prof["tau"]

        # Hump width in rho_i0 units and box length (~12 R_E localized section around X_RE)
        ell_h = ell_h_RE / prof["rho_i0_RE"]
        L_box = min(14.0 / prof["rho_i0_RE"], 45.0 / delta2_loc)
        ell_h = min(ell_h, 0.20 * L_box)

        for d1 in delta1_list:
            # Local effective current sheet thickness L_eff = 1 / jy(0) in rho_i0 units
            jy0 = b_weak1_scalar(1e-3, d1, delta2_loc, tau) / 1e-3
            L_eff_rho = 1.0 / jy0
            L_eff_km = L_eff_rho * prof["rho_i0_km"]
            kappa_i = bz0 * math.sqrt(L_eff_rho)

            # Finite-Bz chaotic-scattering preservation fraction f_cons(kappa_i)
            f_cons = eta_sp_func(kappa_i) if eta_sp_func is not None else 1.0

            # Solve 2D variational stability at fixed alpha_hump
            r_kin = solve_2d_variational(
                delta1=d1, delta2=delta2_loc, tau=tau,
                bz0=bz0, alpha_h=alpha_hump, zeta_h=0.5 * L_box, ell_h=ell_h,
                L_zeta=L_box, Nx=12, Nz=8, n_fl_a=72, n_fl_q=36, n_xi_z=90, n_zeta_eq=7,
                f_cons=f_cons
            )
            r_mhd = solve_2d_variational(
                delta1=d1, delta2=delta2_loc, tau=tau,
                bz0=bz0, alpha_h=alpha_hump, zeta_h=0.5 * L_box, ell_h=ell_h,
                L_zeta=L_box, Nx=12, Nz=8, n_fl_a=72, n_fl_q=36, n_xi_z=90, n_zeta_eq=7,
                gamma_eff_override=5.0 / 3.0, f_cons=f_cons
            )

            # Estimate ion-tearing / IDMR kinetic growth rate gamma / Omega_i0 when lam_kin < 0
            # Using calibrated finite-Bz Speiser-ion Landau dissipation slope D_i(gamma, bz) = -lam_kin
            # (or ideal-MHD Alfvenic growth when lam_mhd < 0)
            gamma_kin = 0.0
            if r_kin["lam_min"] < 0.0:
                if D_ion_slope_func is not None:
                    gamma_kin = D_ion_slope_func(-r_kin["lam_min"], d1, delta2_loc, bz0, kappa_i, r_kin)
                else:
                    # Fallback Schindler/Speiser estimate: D_i ~ c_D * gamma / (kx * v_Ti) * (rho_i / L_eff)^{1/2}
                    kx_eff = math.pi / L_box
                    gamma_kin = (-r_kin["lam_min"]) * kx_eff * math.sqrt(L_eff_rho) * 0.5
            tau_grow_s = (1.0 / (gamma_kin * prof["Omega_i0"])) if gamma_kin > 1e-7 else float("inf")

            rows.append({
                "X_RE": X_RE,
                "delta1": d1,
                "B0_nT": prof["B0_nT"],
                "Bz_nT": prof["Bz_nT"],
                "bz0": bz0,
                "Ti_keV": prof["Ti_keV"],
                "tau": tau,
                "rho_i0_km": prof["rho_i0_km"],
                "Omega_i0": prof["Omega_i0"],
                "L_iso_Sch_rho": L_iso_Sch_rho,
                "delta2_loc": delta2_loc,
                "L_eff_rho": L_eff_rho,
                "L_eff_km": L_eff_km,
                "kappa_i": kappa_i,
                "f_cons": f_cons,
                "Cd_max": r_kin["Cd_max"],
                "Cd_eff_max": r_kin["Cd_eff_max"],
                "lam_kin": r_kin["lam_min"],
                "lam_mhd": r_mhd["lam_min"],
                "gamma_kin": gamma_kin,
                "gamma_over_Ozn": gamma_kin / max(bz0, 1e-6),
                "tau_grow_s": tau_grow_s,
            })
    return rows
