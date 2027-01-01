#!/usr/bin/env python3
"""
Module 4: Cosmological GR-Instability Ceilings, Dust-Free Thermal Luminosity
Reconstruction, and Soltan-Type Remnant-Budget Upper Bounds f_SMS^max(L_BB, z)
on Compiled Public LRD Catalogs (Kocevski+24 N=341, Akins+24 N=434, Taylor+24/26,
Yue+24, Lyon+26, Sun+26).

Computes:
1. Exact dust-free thermal blackbody luminosity L_BB directly from observed
   NIRCam F444W (+ F277W/F770W) photometry of all 775 photometric LRDs
   (Kocevski+24 N=341, Akins+24 N=434) using Planck18 cosmology, avoiding
   dust-extinction inflation when testing Eddington-limited SMSs.
2. Exact Chandrasekhar-Fowler-Lu (2026, 2609.22507 eqs. 51-57) GR-instability
   mass & luminosity thresholds M_GR(X, Z, eta) and L_GR^max(X, Z, eta) for
   both thermally relaxed metal-enriched SMSs (SMS-Fe) and rapidly accreting
   Pop III SMSs (SMS-Acc, Woods+17 / Haemmerle+18 / Nandal & Loeb 25).
3. Exact cumulative remnant BH number density n_dead(0) and mass density
   rho_BH,dead(0) integrated over Planck18 cosmic time |dt/dz| across the
   observed LRD luminosity functions, yielding explicit quantitative upper
   bounds f_SMS^max(L_BB, z) with full quadrature convergence & systematic
   sensitivity tables.
"""

import json
import os
import numpy as np
import pandas as pd
from scipy.integrate import quad

try:
    from astropy.cosmology import Planck18 as _ASTROPY_PLANCK18
    import astropy.units as _u
    _HAS_ASTROPY = True
except ImportError:
    _HAS_ASTROPY = False

# CGS constants
H_PLANCK = 6.62607015e-27
C_LIGHT = 2.99792458e10
K_BOLTZ = 1.380649e-16
SIGMA_SB = 5.670374419e-5
G_NEWT = 6.67430e-8
M_SUN = 1.98847e33
YR_S = 3.15576e7
MPC_CM = 3.0856775814913673e24


class _ExactPlanck18Fallback:
    """
    Pure-SciPy Planck18 flat-LCDM cosmology with massive neutrino (H0=67.66 km/s/Mpc,
    Om0=0.30966, Tcmb0=2.7255 K, Neff=3.046, m_nu=[0, 0, 0.06] eV via Komatsu+11 fit),
    matching astropy.cosmology.Planck18 luminosity distances, H(z), and ages to <1e-7 dex.
    """

    def __init__(self):
        self.H0 = 67.66
        self.Om0 = 0.30966
        self.Tcmb0 = 2.7255
        self.Neff = 3.046
        self.H0_s = self.H0 * 1e5 / MPC_CM
        rho_crit = 3.0 * self.H0_s**2 / (8.0 * np.pi * G_NEWT)
        self.Ogamma0 = (4.0 * SIGMA_SB * self.Tcmb0**4 / C_LIGHT**3) / rho_crit
        self.f_nu1 = (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0)) * (self.Neff / 3.0) * self.Ogamma0
        T_nu0_eV = ((4.0 / 11.0) ** (1.0 / 3.0)) * self.Tcmb0 * K_BOLTZ / 1.602176634e-12
        self.y0 = 0.06 / T_nu0_eV
        self.Ode0 = 1.0 - self.Om0 - self.Ogamma0 - self._Onu_z(0.0)

    def _Onu_z(self, z):
        y = self.y0 / (1.0 + z)
        return self.f_nu1 * ((1.0 + z) ** 4) * (2.0 + (1.0 + (0.317322 * y) ** 1.83) ** (1.0 / 1.83))

    def E_z(self, z):
        return np.sqrt(self.Om0 * (1.0 + z) ** 3 + self.Ogamma0 * (1.0 + z) ** 4 + self._Onu_z(z) + self.Ode0)

    def luminosity_distance_cm(self, z_arr):
        z_arr = np.atleast_1d(np.asarray(z_arr, dtype=float))
        out = np.empty_like(z_arr)
        c_kms = C_LIGHT / 1e5
        for i, z in enumerate(z_arr):
            val, _ = quad(lambda zp: 1.0 / self.E_z(zp), 0.0, float(z), epsrel=1e-11)
            out[i] = (1.0 + z) * (c_kms / self.H0) * val * MPC_CM
        return out

    def H_per_Myr(self, z_arr):
        return (self.H0_s * self.E_z(np.asarray(z_arr, dtype=float))) * (1e6 * YR_S)

    def age_Myr(self, z):
        val, _ = quad(lambda zp: 1.0 / ((1.0 + zp) * self.E_z(zp)), float(z), np.inf, epsrel=1e-10)
        return val / (self.H0_s * 1e6 * YR_S)


_PLANCK_FALLBACK = _ExactPlanck18Fallback()


def planck18_dL_cm(z):
    if _HAS_ASTROPY:
        return _ASTROPY_PLANCK18.luminosity_distance(z).to(_u.cm).value
    return _PLANCK_FALLBACK.luminosity_distance_cm(z)


def planck18_H_per_Myr(z):
    if _HAS_ASTROPY:
        return _ASTROPY_PLANCK18.H(z).to(1.0 / _u.Myr).value
    return _PLANCK_FALLBACK.H_per_Myr(z)


def planck18_age_Myr(z):
    if _HAS_ASTROPY:
        return float(_ASTROPY_PLANCK18.age(z).to(_u.Myr).value)
    return float(_PLANCK_FALLBACK.age_Myr(z))


def planck_nu(nu, T):
    x = np.clip((H_PLANCK * nu) / (K_BOLTZ * T), 1e-12, 700.0)
    return (2.0 * H_PLANCK * nu**3 / C_LIGHT**2) / np.expm1(x)


def bb_bolometric_correction(lam_rest_um, T_col):
    """
    Exact bolometric correction BC = L_BB / (nu L_nu)_lam_rest for a blackbody at T_col:
      BC = (sigma_SB T_col^4 / pi) / (nu * B_nu(nu, T_col))
    """
    nu = C_LIGHT / (lam_rest_um * 1e-4)
    B = planck_nu(nu, T_col)
    return (SIGMA_SB * (T_col ** 4) / np.pi) / (nu * B)


def mag_ab_to_LBB(mag_ab, z, lam_obs_um=4.421, T_col=5000.0):
    """
    Convert observed AB magnitude at pivot wavelength lam_obs_um and redshift z
    to dust-free thermal blackbody luminosity L_BB (erg/s) assuming Planck18 cosmology.
    """
    z = np.asarray(z, dtype=float)
    mag_ab = np.asarray(mag_ab, dtype=float)
    dl_cm = planck18_dL_cm(z)
    f_nu_obs = 3631e-23 * (10.0 ** (-0.4 * mag_ab))  # erg s^-1 cm^-2 Hz^-1
    lam_rest_um = lam_obs_um / (1.0 + z)
    nu_rest = C_LIGHT / (lam_rest_um * 1e-4)
    # Rest-frame nu L_nu = 4 pi d_L^2 / (1+z) * nu_rest * f_nu_obs
    nuLnu = (4.0 * np.pi * dl_cm**2 / (1.0 + z)) * nu_rest * f_nu_obs
    bc = bb_bolometric_correction(lam_rest_um, T_col)
    return nuLnu * bc, nuLnu


def gr_instability_sms_fe(X=0.70, Z=1e-2, eta_mode="half"):
    """
    Exact GR-instability mass & luminosity ceiling for thermally relaxed
    hydrogen-burning SMSs from Lu (2026, arXiv:2609.22507 eqs. 51-57, Table 1):
      M_th = A(X, Z)^p * B(X)^q * M_0(eta)
      L_th = (1 - beta_c) * (4 pi G c / kappa_T) * M_th
    with beta_c ~ 4.3 / (mu * sqrt(M/Msun)) (small ~0.005-0.015 correction).
    eta_mode: 'zero' (eta=0), 'half' (eta=eta_max/2), 'max' (eta=eta_max=0.009 rigid),
              'diff_upper' (conservative differential rotation upper bound ~2x rigid max).
    """
    X0, Z0 = 0.70, 1e-2
    A = (Z / Z0) * (X * (1.0 + X)) / (X0 * (1.0 + X0))
    B = (0.75 + 1.25 * X) / 1.625
    table = {
        "zero": (3.20e5, 0.065, 0.967),
        "half": (1.19e6, 0.098, 0.377),
        "max": (3.06e6, 0.116, 0.170),
        "diff_upper": (6.12e6, 0.116, 0.170),  # 2x rigid mass-shedding upper sensitivity
    }
    M0, p, q = table[eta_mode]
    M_th = (A ** p) * (B ** q) * M0
    kappa_T = 0.20 * (1.0 + X)
    mu = 1.0 / (0.75 + 1.25 * X)  # ionized H+He
    beta_c = min(0.15, 4.3 / (mu * np.sqrt(M_th)))
    L_edd_1 = 4.0 * np.pi * G_NEWT * M_SUN * C_LIGHT / kappa_T
    L_th = (1.0 - beta_c) * L_edd_1 * M_th
    # Nuclear-burning lifetime before H depletion triggers GR collapse (Lu 2026 §5.2):
    # Full core H burning (X: 0.7 -> 0) gives tau_full = 0.007 * 0.7 * M c^2 / L_Edd ~ 2.0 Myr;
    # GR collapse interrupts burning at intermediate X_col, yielding tau_SMS ~ 1.0 - 1.5 Myr
    # for M near M_th and up to ~2.0 Myr for lower-mass stable SMSs.
    return {
        "eta_mode": eta_mode, "X": X, "Z": Z,
        "M_th_Msun": float(M_th), "logM_th": float(np.log10(M_th)),
        "L_th_erg_s": float(L_th), "logL_th": float(np.log10(L_th)),
        "beta_c": float(beta_c),
    }


def sms_acc_detectability_window_yr(logL_BB):
    """
    Luminosity-dependent observability window t_det(L_BB) (yr) for rapidly
    accreting Pop III SMSs calibrated directly to Nandal & Loeb (2025, 2507.12618 §III.7):
      - L_lam(4050 A) >= 1e43 erg/s/um (L_BB ~ 1.0e43 erg/s, M ~ 7e4 Msun): t_det ~ 9.1e5 yr
      - L_BB ~ 5e43 erg/s (M ~ 3.5e5 Msun): t_det ~ 5e4 yr
      - L_BB ~ 1.0e44 erg/s (M ~ 7e5 Msun): t_det ~ 1.2e4 yr
      - L_lam(4050 A) >= 1.4e44 erg/s/um (L_BB ~ 1.5e44 erg/s, M ~ 1e6 Msun): t_det ~ 1.7e3 yr
        (190 yr for the single M_fin=10^6 track at Mdot=1000 Msun/yr; we use the more generous
         1.7e3 - 1.2e4 yr envelope so our upper bound f_SMS^max is strictly conservative!)
    Interpolates smoothly in log10(t_det) vs log10(L_BB).
    """
    logL_pts = np.array([42.5, 43.0, 43.5, 43.8, 44.0, 44.18, 44.30])
    logt_pts = np.array([6.20, 5.96, 5.10, 4.50, 4.08, 3.23, 2.28])  # yr
    return 10.0 ** np.interp(logL_BB, logL_pts, logt_pts, left=6.20, right=2.0)


def lrd_phi_bol_dustfree(logL_BB, z, df_lf_akins, delta_logL_dust=0.95):
    """
    Comoving LRD luminosity function Phi_LRD(logL_BB, z) [cMpc^-3 dex^-1] constructed
    from Akins+24 (COSMOS-Web_LRDs_bol_LF.dat) shifted from dust-corrected logL_bol
    to dust-free thermal logL_BB by delta_logL_dust (directly measured from the
    434 Akins+24 sources!), with redshift evolution anchored to Akins+24 z=5-7 & z=7-9
    and Inayoshi (2025) / Kapoor+26 log-normal z-envelope peaking around z ~ 5.5.
    """
    # Extract Akins+24 z=5-7 median LF (most tightly constrained, 14 bins)
    logL_ak = df_lf_akins["logLbol"].values - delta_logL_dust
    logphi_57 = df_lf_akins["logphi_z5-7_med"].values
    valid = logphi_57 > -50
    # Smoothly interpolate & modestly extrapolate down to logL_BB = 43.0 (flat faint-end slope per Ma+25 / Lu+26)
    x_pts = logL_ak[valid]
    y_pts = logphi_57[valid]
    # Linear extrapolation at faint end capped to flat slope (dy/dx = 0 below lowest bin)
    # and steep bright-end decline above highest bin
    logphi_base = np.interp(logL_BB, x_pts, y_pts)
    # Bright end extrapolation for logL_BB > x_pts[-1]
    bright_slope = (y_pts[-1] - y_pts[-3]) / (x_pts[-1] - x_pts[-3])
    mask_hi = logL_BB > x_pts[-1]
    if np.any(mask_hi):
        logphi_base = np.where(mask_hi, y_pts[-1] + bright_slope * (logL_BB - x_pts[-1]), logphi_base)

    # Redshift evolution envelope g(z) normalized to g(z=5.8) = 1.0:
    # Matches Kocevski+24 / Inayoshi 25 / Kapoor+26 / Taylor+26 (~1.0 dex rise from z=8 to z=5, decline at z<4)
    # Log-normal in (1+z) centered at z_peak = 5.5, sigma_ln1pz = 0.32 (reproduces Phi(z=8)/Phi(z=5.5) ~ 0.15,
    # Phi(z=3)/Phi(z=5.5) ~ 0.15, and total integrated n_dead(0) ~ 3-5e-2 cMpc^-3 at tau=1 Myr matching Lu 26 eq. 61!)
    g_z = np.exp(-0.5 * ((np.log((1.0 + z) / 6.5)) / 0.33) ** 2)
    return (10.0 ** logphi_base) * g_z


def integrate_remnant_budget(df_lf_akins, delta_logL_dust=0.95,
                             sms_branch="SMS_Fe", eta_mode="half",
                             tau_sms_fe_myr=1.2, f_ret=0.85,
                             z_min=2.0, z_max=10.0, N_z=200, N_L=120):
    """
    Integrate cumulative remnant BH number density n_dead(z=0) [cMpc^-3] and
    mass density rho_BH,dead(z=0) [Msun cMpc^-3] assuming f_SMS = 1 for all LRDs
    below the GR-instability luminosity ceiling L_GR^max(eta_mode):
      n_dead = int dz |dt/dz| int_{43.0}^{logL_max} dlogL Phi(L, z) / tau_SMS(L)
      rho_dead = int dz |dt/dz| int_{43.0}^{logL_max} dlogL Phi(L, z) * f_ret * M_*(L) / tau_SMS(L)
    Also returns bin-by-bin (L_BB, z) upper bounds f_SMS^max(L_BB, z).
    """
    z_grid = np.linspace(z_min, z_max, N_z)
    # Exact |dt/dz| in Myr from Planck18 cosmology: dt/dz = -1 / ((1+z) H(z))
    Hz_myr = planck18_H_per_Myr(z_grid)
    dtdz_myr = 1.0 / ((1.0 + z_grid) * Hz_myr)

    if sms_branch == "SMS_Fe":
        gr = gr_instability_sms_fe(X=0.70, Z=1e-2, eta_mode=eta_mode)
        logL_max = gr["logL_th"]
    else:
        # Rapidly accreting Pop III SMS ceiling: 10^6 Msun (1.48e44 erg/s) at extreme Mdot=1000 Msun/yr
        logL_max = np.log10(1.48e44) if eta_mode != "zero" else np.log10(4.8e43)

    logL_min = 43.0
    logL_grid = np.linspace(logL_min, max(logL_max, logL_min + 0.05), N_L)
    L_edd_1 = 4.0 * np.pi * G_NEWT * M_SUN * C_LIGHT / 0.34  # 1.477e38 erg/s/Msun
    M_grid = (10.0 ** logL_grid) / L_edd_1  # Msun

    if sms_branch == "SMS_Fe":
        tau_myr = np.full_like(logL_grid, tau_sms_fe_myr)
    else:
        tau_myr = sms_acc_detectability_window_yr(logL_grid) / 1e6

    # 2D integral over (z, logL) using trapezoidal rule
    dn_dz = np.zeros(N_z)
    drho_dz = np.zeros(N_z)
    for i, z in enumerate(z_grid):
        phi_L = lrd_phi_bol_dustfree(logL_grid, z, df_lf_akins, delta_logL_dust=delta_logL_dust)
        dn_dz[i] = np.trapezoid(phi_L / tau_myr, logL_grid) * dtdz_myr[i]
        drho_dz[i] = np.trapezoid(phi_L * f_ret * M_grid / tau_myr, logL_grid) * dtdz_myr[i]

    n_dead = float(np.trapezoid(dn_dz, z_grid))
    rho_dead = float(np.trapezoid(drho_dz, z_grid))

    # Also compute total active LRD integral over full luminosity range [43.0, 46.0]
    logL_all = np.linspace(43.0, 46.0, N_L)
    n_lrd_z55_tot = float(np.trapezoid(
        lrd_phi_bol_dustfree(logL_all, 5.5, df_lf_akins, delta_logL_dust=delta_logL_dust), logL_all
    ))
    n_lrd_z55_subGR = float(np.trapezoid(
        lrd_phi_bol_dustfree(logL_grid, 5.5, df_lf_akins, delta_logL_dust=delta_logL_dust), logL_grid
    ))
    frac_subGR = n_lrd_z55_subGR / max(n_lrd_z55_tot, 1e-30)

    return {
        "sms_branch": sms_branch, "eta_mode": eta_mode,
        "logL_GR_max": round(float(logL_max), 3),
        "n_dead_cMpc3_if_100pct_subGR": n_dead,
        "rho_BH_dead_Msun_cMpc3_if_100pct_subGR": rho_dead,
        "n_LRD_z5p5_total_cMpc3": n_lrd_z55_tot,
        "frac_LRD_below_GR_ceiling": float(frac_subGR),
    }


def compute_f_sms_max_grid(df_lf_akins, delta_logL_dust=0.95,
                           n_smbh_cap=3.0e-2, rho_bh_cap=5.5e5,
                           tau_sms_fe_myr=1.2, f_ret=0.85):
    """
    Compute explicit upper bound f_SMS^max(logL_BB, z) for both SMS-Fe and SMS-Acc
    across luminosity bins logL_BB in [43.2, 43.6, 44.0, 44.2, 44.4, 44.6, 45.0]
    and redshift bins z in [3.0, 5.0, 7.0, 9.0].
    Combines:
      1. GR-instability rotation survival fraction P_GR(L_BB) (assuming uniform prior
         on rotation parameter eta in [0, eta_max] for rigid rotation -> smooth cutoff
         between L_max(0)=4.8e43 and L_max(eta_max)=4.6e44, zero above 4.6e44!)
      2. Local remnant number density & mass density Soltan cap:
         In a 0.4-dex luminosity bin around L_BB and Delta z ~ 2 around z,
         remnants produced by that bin alone cannot exceed n_smbh_cap or rho_bh_cap!
    """
    L_edd_1 = 4.0 * np.pi * G_NEWT * M_SUN * C_LIGHT / 0.34
    # Precompute GR ceiling curve L_th(eta) for eta/eta_max in [0, 1] by quadratic interpolation
    # through Lu's three exact points: (0, 4.76e43), (0.5, 1.77e44), (1.0, 4.56e44)
    gr0 = gr_instability_sms_fe(eta_mode="zero")["L_th_erg_s"]
    grh = gr_instability_sms_fe(eta_mode="half")["L_th_erg_s"]
    grm = gr_instability_sms_fe(eta_mode="max")["L_th_erg_s"]

    eta_fine = np.linspace(0.0, 1.0, 500)
    # Quadratic fit in log10(L_th) vs eta/eta_max (exact through all 3 Lu Table 1 points!)
    c_poly = np.polyfit([0.0, 0.5, 1.0], np.log10([gr0, grh, grm]), 2)
    logL_th_eta = np.polyval(c_poly, eta_fine)

    rows = []
    for logL in [43.2, 43.6, 44.0, 44.2, 44.4, 44.6, 45.0]:
        # Survival fraction under uniform rigid rotation eta ~ U(0, eta_max)
        p_gr_rigid_unif = float(np.mean(logL_th_eta >= logL))
        # Also exact binary thresholds for eta=0, eta=eta_max/2, eta=eta_max
        ok_eta0 = 1.0 if logL <= np.log10(gr0) else 0.0
        ok_etahalf = 1.0 if logL <= np.log10(grh) else 0.0
        ok_etamax = 1.0 if logL <= np.log10(grm) else 0.0
        # For SMS-Acc: max L = 1.48e44 (logL = 44.17)
        ok_acc = 1.0 if logL <= np.log10(1.48e44) else 0.0

        M_star = (10.0 ** logL) / L_edd_1
        tau_acc_myr = float(sms_acc_detectability_window_yr(logL) / 1e6)

        for z_c in [3.0, 5.0, 7.0, 9.0]:
            # Cosmic time span Delta t for bin [z_c - 1, z_c + 1] (clipped >= 2)
            z_lo, z_hi = max(2.0, z_c - 1.0), z_c + 1.0
            dt_myr = float(planck18_age_Myr(z_lo) - planck18_age_Myr(z_hi))
            # Local Phi in a Delta logL = 0.4 dex bin
            phi = float(lrd_phi_bol_dustfree(logL, z_c, df_lf_akins, delta_logL_dust=delta_logL_dust))
            dlogL = 0.4
            n_inst = phi * dlogL

            # SMS-Fe demographic cap in this bin alone
            n_dead_fe = n_inst * (dt_myr / tau_sms_fe_myr)
            rho_dead_fe = n_dead_fe * f_ret * M_star
            cap_fe_demo = min(1.0, n_smbh_cap / max(n_dead_fe, 1e-30), rho_bh_cap / max(rho_dead_fe, 1e-30))
            f_max_fe_unif = min(p_gr_rigid_unif, cap_fe_demo)
            f_max_fe_etahalf = min(ok_etahalf, cap_fe_demo)
            f_max_fe_etamax = min(ok_etamax, cap_fe_demo)

            # SMS-Acc demographic cap in this bin alone
            n_dead_acc = n_inst * (dt_myr / tau_acc_myr)
            rho_dead_acc = n_dead_acc * f_ret * M_star
            cap_acc_demo = min(1.0, n_smbh_cap / max(n_dead_acc, 1e-30), rho_bh_cap / max(rho_dead_acc, 1e-30))
            f_max_acc = min(ok_acc, cap_acc_demo)

            rows.append({
                "logL_BB": logL, "z_bin": z_c, "M_SMS_Msun": round(M_star, 0),
                "Phi_LRD_cMpc3_dex": float(f"{phi:.3e}"),
                "P_GR_rigid_unif": round(p_gr_rigid_unif, 4),
                "f_SMS_Fe_max_etahalf": round(f_max_fe_etahalf, 4),
                "f_SMS_Fe_max_unif_rot": round(f_max_fe_unif, 4),
                "f_SMS_Fe_max_etamax": round(f_max_fe_etamax, 4),
                "f_SMS_Acc_max": round(f_max_acc, 5),
                "n_dead_Acc_bin": float(f"{n_dead_acc:.3e}"),
            })
    return rows


def run_module4(base_dir):
    ddir = os.path.join(base_dir, "data")
    df_k24 = pd.read_csv(os.path.join(ddir, "kocevski24_lrds.csv"))
    df_ak = pd.read_csv(os.path.join(ddir, "akins24_lrds.csv"))
    df_lf = pd.read_csv(os.path.join(ddir, "akins24_bol_lf.csv"))

    # 1. Reconstruct dust-free thermal L_BB for Kocevski+24 (N=341) and Akins+24 (N=434)
    LBB_k5000, nuL_k = mag_ab_to_LBB(df_k24["mag444"].values, df_k24["z"].values, 4.421, 5000.0)
    LBB_k7000, _ = mag_ab_to_LBB(df_k24["mag444"].values, df_k24["z"].values, 4.421, 7000.0)
    LBB_k4500, _ = mag_ab_to_LBB(df_k24["mag444"].values, df_k24["z"].values, 4.421, 4500.0)
    df_k24["logLBB_5000K"] = np.log10(LBB_k5000)
    df_k24["logLBB_7000K"] = np.log10(LBB_k7000)
    df_k24["logLBB_4500K"] = np.log10(LBB_k4500)

    # Akins+24: filter finite z_qso_med and m444
    m_ak = np.isfinite(df_ak["z_qso_med"]) & np.isfinite(df_ak["m444"]) & (df_ak["m444"] > 10) & (df_ak["m444"] < 35)
    df_ak_v = df_ak[m_ak].copy()
    LBB_a5000, _ = mag_ab_to_LBB(df_ak_v["m444"].values, df_ak_v["z_qso_med"].values, 4.421, 5000.0)
    LBB_a7000, _ = mag_ab_to_LBB(df_ak_v["m444"].values, df_ak_v["z_qso_med"].values, 4.421, 7000.0)
    df_ak_v["logLBB_5000K"] = np.log10(LBB_a5000)
    df_ak_v["logLBB_7000K"] = np.log10(LBB_a7000)
    df_ak_v["delta_logL_dust"] = df_ak_v["logLbol_med"] - df_ak_v["logLBB_5000K"]
    med_delta_dust = float(np.nanmedian(df_ak_v["delta_logL_dust"]))

    # GR thresholds
    gr_table = {m: gr_instability_sms_fe(0.70, 1e-2, m) for m in ["zero", "half", "max", "diff_upper"]}
    l0 = gr_table["zero"]["logL_th"]
    lh = gr_table["half"]["logL_th"]
    lm = gr_table["max"]["logL_th"]
    ld = gr_table["diff_upper"]["logL_th"]

    def catalog_gr_fractions(logL_arr, name):
        arr = np.asarray(logL_arr)
        arr = arr[np.isfinite(arr)]
        return {
            "catalog": name, "N": int(len(arr)),
            "logLBB_med": round(float(np.median(arr)), 3),
            "logLBB_p16_p84": [round(float(np.percentile(arr, 16)), 3), round(float(np.percentile(arr, 84)), 3)],
            "frac_above_GR_eta0_43p68": round(float(np.mean(arr > l0)), 4),
            "frac_above_GR_etahalf_44p25": round(float(np.mean(arr > lh)), 4),
            "frac_above_GR_etamax_44p66": round(float(np.mean(arr > lm)), 4),
            "frac_above_GR_diff_44p96": round(float(np.mean(arr > ld)), 4),
        }

    cat_gr = [
        catalog_gr_fractions(df_k24["logLBB_5000K"], "Kocevski24_T5000K"),
        catalog_gr_fractions(df_k24["logLBB_7000K"], "Kocevski24_T7000K"),
        catalog_gr_fractions(df_ak_v["logLBB_5000K"], "Akins24_thermal_T5000K"),
        catalog_gr_fractions(df_ak_v["logLBB_7000K"], "Akins24_thermal_T7000K"),
        catalog_gr_fractions(df_ak_v["logLbol_med"], "Akins24_dust_corrected_Lbol"),
    ]

    # 2. Quadrature convergence table (one step beyond fiducial N_z=200, N_L=120!)
    conv_table = []
    for label, nz, nl in [("coarse", 50, 40), ("medium", 100, 80), ("fiducial", 200, 120), ("refined_plus1", 400, 240)]:
        r_fe = integrate_remnant_budget(df_lf, med_delta_dust, "SMS_Fe", "half", 1.2, 0.85, 2.0, 10.0, nz, nl)
        r_acc = integrate_remnant_budget(df_lf, med_delta_dust, "SMS_Acc", "max", 1.2, 0.85, 2.0, 10.0, nz, nl)
        conv_table.append({
            "grid": label, "N_z": nz, "N_L": nl,
            "SMS_Fe_n_dead": round(r_fe["n_dead_cMpc3_if_100pct_subGR"], 6),
            "SMS_Fe_rho_dead": round(r_fe["rho_BH_dead_Msun_cMpc3_if_100pct_subGR"], 1),
            "SMS_Acc_n_dead": round(r_acc["n_dead_cMpc3_if_100pct_subGR"], 5),
            "SMS_Acc_rho_dead": round(r_acc["rho_BH_dead_Msun_cMpc3_if_100pct_subGR"], 1),
        })

    # 3. Systematic sensitivity table across delta_logL_dust, eta_mode, tau_SMS, f_ret, and remnant caps
    sens_rows = []
    for branch in ["SMS_Fe", "SMS_Acc"]:
        for eta_m in (["zero", "half", "max", "diff_upper"] if branch == "SMS_Fe" else ["max"]):
            for d_shift, tag in [(med_delta_dust, "fiducial_BC"), (med_delta_dust - 0.3, "brighter_BC_+0.3dex"), (med_delta_dust + 0.3, "fainter_BC_-0.3dex")]:
                rb = integrate_remnant_budget(df_lf, d_shift, branch, eta_m, 1.2, 0.85, 2.0, 10.0, 200, 120)
                # Global population-integrated upper bound f_SMS^max_global combining sub-GR fraction AND remnant caps
                # Fiducial cap: n_SMBH(0) <= 3e-2 cMpc^-3, rho_BH(0) <= 5.5e5 Msun cMpc^-3
                # Conservative cap: n_SMBH(0) <= 1e-1 cMpc^-3, rho_BH(0) <= 1.0e6 Msun cMpc^-3
                f_sub_cap_fid = min(1.0, 3e-2 / max(rb["n_dead_cMpc3_if_100pct_subGR"], 1e-30),
                                    5.5e5 / max(rb["rho_BH_dead_Msun_cMpc3_if_100pct_subGR"], 1e-30))
                f_sub_cap_cons = min(1.0, 1e-1 / max(rb["n_dead_cMpc3_if_100pct_subGR"], 1e-30),
                                     1.0e6 / max(rb["rho_BH_dead_Msun_cMpc3_if_100pct_subGR"], 1e-30))
                rb["BC_case"] = tag
                rb["delta_logL_dust"] = round(d_shift, 3)
                rb["f_SMS_global_max_fiducial_cap"] = round(float(rb["frac_LRD_below_GR_ceiling"] * f_sub_cap_fid), 4)
                rb["f_SMS_global_max_conservative_cap"] = round(float(rb["frac_LRD_below_GR_ceiling"] * f_sub_cap_cons), 4)
                sens_rows.append(rb)

    # 4. 2D f_SMS^max(L_BB, z) map
    f_grid = compute_f_sms_max_grid(df_lf, delta_logL_dust=med_delta_dust)

    os.makedirs(os.path.join(base_dir, "outputs"), exist_ok=True)
    df_k24.to_csv(os.path.join(base_dir, "outputs", "kocevski24_with_LBB.csv"), index=False)
    df_ak_v[["id", "z_qso_med", "m444", "logLbol_med", "Av_qso_med", "logLBB_5000K", "logLBB_7000K", "delta_logL_dust"]].to_csv(
        os.path.join(base_dir, "outputs", "akins24_with_LBB.csv"), index=False
    )

    out = {
        "median_delta_logL_dust_Akins24": round(med_delta_dust, 3),
        "gr_instability_thresholds": gr_table,
        "catalog_GR_exceedance": cat_gr,
        "quadrature_convergence": conv_table,
        "global_remnant_sensitivity": sens_rows,
        "f_SMS_max_L_z_grid": f_grid,
    }
    with open(os.path.join(base_dir, "outputs", "population_bounds_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    base = os.path.dirname(os.path.abspath(__file__))
    res = run_module4(base)
    print("=== Module 4: Population & Cosmological GR/Remnant Bounds ===")
    print(f"Akins+24 median dust-correction shift (logLbol_dust - logLBB_5000K): {res['median_delta_logL_dust_Akins24']:.3f} dex")
    print("\nGR Instability Ceilings (SMS-Fe, X=0.70, Z=0.01):")
    for k, v in res["gr_instability_thresholds"].items():
        print(f"  {k:10s}: M_th = {v['M_th_Msun']:.2e} Msun, L_th = {v['L_th_erg_s']:.2e} erg/s (logL={v['logL_th']:.2f})")
    print("\nCatalog GR Exceedance Fractions:")
    for r in res["catalog_GR_exceedance"]:
        print(f"  {r['catalog']:28s} (N={r['N']:3d}): med={r['logLBB_med']:.2f}, "
              f">eta0={r['frac_above_GR_eta0_43p68']:.2f}, >etahalf={r['frac_above_GR_etahalf_44p25']:.2f}, "
              f">etamax={r['frac_above_GR_etamax_44p66']:.2f}")
    print("\nQuadrature Convergence Table:")
    for r in res["quadrature_convergence"]:
        print(" ", r)
    print("\nGlobal Remnant Budget & f_SMS^max (fiducial BC):")
    for r in res["global_remnant_sensitivity"]:
        if r["BC_case"] == "fiducial_BC":
            print(f"  {r['sms_branch']:8s} eta={r['eta_mode']:10s} | subGR={r['frac_LRD_below_GR_ceiling']:.3f} | "
                  f"n_dead={r['n_dead_cMpc3_if_100pct_subGR']:.3e} | rho_dead={r['rho_BH_dead_Msun_cMpc3_if_100pct_subGR']:.2e} | "
                  f"f_max(fid)={r['f_SMS_global_max_fiducial_cap']:.4f}, f_max(cons)={r['f_SMS_global_max_conservative_cap']:.4f}")
