#!/usr/bin/env python3
"""
Module 2: Broad Balmer Line Energetics (L_Ha/L_bol), O I 8446 Bowen-Fluorescence
Budget, Photospheric Escape Velocity, and 3D Monte Carlo Thermal Thomson
Electron-Scattering Broadening for BH* vs Pre-Collapse SMS.

Directly evaluated on the compiled spectroscopic LRD sample:
- Yue+24 (N=19 broad-Ha LRDs)
- Taylor+24 (N=21 LRD-flagged broad-Ha sources + 42 non-LRD control)
- Taylor+26 (N=20 z>7 broad-Hb LRDs, magnification-corrected)
- Lyon+26 (N=4 Cosmic Noon LRDs + 2 AGN)
- Sun+26 (4 host-subtracted stacks, N=117)
- de Graaff+26 (146-LRD population scaling relations)
- Benchmarks: MoM-BH*-1, The Cliff, A2744-QSO1
"""

import json
import os
import numpy as np
import pandas as pd
from numpy.polynomial.legendre import leggauss
from scipy.stats import spearmanr, ks_2samp
from numba import njit
import rt_atmosphere as _rt_mod

# CGS constants
H_PLANCK = 6.62607015e-27
C_LIGHT = 2.99792458e10
K_BOLTZ = 1.380649e-16
M_E = 9.1093837015e-28
M_P = 1.67262192369e-24
SIGMA_SB = 5.670374419e-5
G_NEWT = 6.67430e-8
M_SUN = 1.98847e33
YR_S = 3.15576e7
EV_ERG = 1.602176634e-12

E_LYC = 13.598434 * EV_ERG
E_LYB = 12.0875 * EV_ERG
E_BALC = 3.3996 * EV_ERG
E_HA = 1.88865 * EV_ERG  # 6562.8 A
E_OI_8446 = 1.4680 * EV_ERG  # 8446.4 A (O I 3p 3P -> 3s 3So Bowen cascade)
KAPPA_T = 0.34  # cm^2 g^-1 for X = 0.70
L_EDD_1 = 4.0 * np.pi * G_NEWT * M_SUN * C_LIGHT / KAPPA_T  # 1.477e38 erg/s/Msun


def planck_photon_energy_fractions(T_eff, n_quad=800):
    """
    Exact Bose-Einstein integrals for a blackbody at temperature T_eff:
    Returns:
      - f_E_LyC: fraction of bolometric energy at h nu > 13.6 eV
      - f_E_LyB: fraction of bolometric energy at h nu > 12.09 eV (Ly-beta pump threshold)
      - L_OI_Lbol_Bowen_max: ABSOLUTE thermodynamic upper bound on Ly-beta-pumped
        O I 8446 / L_bol (100% of ALL photons with h nu > 12.09 eV converted into
        one 1.468 eV O I 8446 photon via Bowen cascade!)
      - f_E_BalC: fraction of bolometric energy at h nu > 3.40 eV
      - LHa_Lbol_LyC_caseB: Case-B Halpha/Lbol from Lyman continuum (eta_Ha = 0.452)
      - LHa_Lbol_BalC_caseB: Case-B Halpha/Lbol from 100%-absorbed Balmer continuum (eta_Ha = 0.452)
      - LHa_Lbol_BalC_thermo_max: ABSOLUTE thermodynamic upper bound (100% of ALL photons
        above 3.40 eV absorbed by H(n=2) and 100% converted into 1 escaping Halpha photon!)
    Uses Gauss-Legendre quadrature on mapped u in [0, 1] -> x = x0 + u/(1-u).
    """
    nodes, weights = leggauss(n_quad)
    u = 0.5 * (nodes + 1.0)
    wu = 0.5 * weights
    # Norm: int_0^inf x^3/(e^x - 1) dx = pi^4 / 15
    norm = (np.pi ** 4) / 15.0

    def integrate_tail(E_thresh, E_line=E_HA):
        x0 = E_thresh / (K_BOLTZ * T_eff)
        # Map u in (0, 1) -> t = u / (1 - u) in (0, inf), dt = du / (1 - u)^2
        s = 2.0
        t = s * u / (1.0 - u)
        jac = s / ((1.0 - u) ** 2)
        x = x0 + t
        # Avoid overflow in exp(x)
        mask = x < 700.0
        xm = x[mask]
        exm1 = np.expm1(xm)
        # Energy fraction integral: int_{x0}^inf x^3/(e^x - 1) dx / norm
        I_E = np.sum(wu[mask] * jac[mask] * (xm**3) / exm1) / norm
        # Photon-rate integral weighted by E_line / (kT): (E_line / kT) * int_{x0}^inf x^2/(e^x - 1) dx / norm
        I_N = np.sum(wu[mask] * jac[mask] * (xm**2) / exm1) / norm
        L_line_max_100 = (E_line / (K_BOLTZ * T_eff)) * I_N
        return float(I_E), float(L_line_max_100)

    f_E_LyC, LHa_LyC_100 = integrate_tail(E_LYC, E_HA)
    f_E_LyB, LOI_Bowen_100 = integrate_tail(E_LYB, E_OI_8446)
    f_E_BalC, LHa_BalC_100 = integrate_tail(E_BALC, E_HA)
    eta_caseB = 0.452  # Osterbrock & Ferland (2006) at T_e = 10^4 K

    return {
        "T_eff": float(T_eff),
        "f_E_LyC": f_E_LyC,
        "f_E_LyB": f_E_LyB,
        "L_OI_Lbol_Bowen_max": float(LOI_Bowen_100),
        "f_E_BalC": f_E_BalC,
        "LHa_Lbol_LyC_caseB": float(eta_caseB * LHa_LyC_100),
        "LHa_Lbol_LyC_100pct": float(LHa_LyC_100),
        "LHa_Lbol_BalC_caseB": float(eta_caseB * LHa_BalC_100),
        "LHa_Lbol_BalC_thermo_max": float(LHa_BalC_100),
    }


def sms_escape_velocity_kms(L_bol, T_eff, f_Edd=1.0):
    """
    Exact photospheric escape velocity (km/s) of an Eddington-limited SMS:
      L_bol = f_Edd * L_Edd,T(M_*) = 4 pi R_phot^2 sigma_SB T_eff^4
      v_esc = sqrt(2 G M_* / R_phot) = (kappa_T / (c f_Edd))^(1/2) * (L_bol sigma_SB / pi)^(1/4) * T_eff
    """
    v_cms = np.sqrt(KAPPA_T / (C_LIGHT * f_Edd)) * ((L_bol * SIGMA_SB / np.pi) ** 0.25) * T_eff
    return v_cms / 1e5


def sms_accretion_shock_budget(M_star_msun, T_eff, mdot_msun_yr):
    """
    For a rapidly accreting SMS (e.g. Nandal & Loeb 2025), compute:
      - L_Edd(M_*), R_phot(L_Edd, T_eff), v_esc
      - Accretion shock luminosity L_acc = G M_* Mdot / R_phot = 0.5 Mdot v_esc^2
      - Fraction L_acc / L_Edd and growth timescale tau_acc = M_* / Mdot (yr)
    """
    L_edd = M_star_msun * L_EDD_1
    v_esc_kms = sms_escape_velocity_kms(L_edd, T_eff, f_Edd=1.0)
    v_esc_cms = v_esc_kms * 1e5
    mdot_gs = mdot_msun_yr * M_SUN / YR_S
    L_acc = 0.5 * mdot_gs * v_esc_cms**2
    tau_acc_yr = M_star_msun / mdot_msun_yr
    return {
        "M_star_Msun": float(M_star_msun),
        "T_eff_K": float(T_eff),
        "Mdot_Msun_yr": float(mdot_msun_yr),
        "logL_Edd": float(np.log10(L_edd)),
        "v_esc_kms": float(v_esc_kms),
        "L_acc_over_L_Edd": float(L_acc / L_edd),
        "LHa_shock_max_over_L_Edd": float(0.10 * L_acc / L_edd),  # <=10% of shock power into Halpha
        "tau_acc_yr": float(tau_acc_yr),
    }


@njit
def mc_thomson_scattering_slab(tau_e, T_e, n_photons, geometry_mode, seed):
    """
    Exact 3D Monte Carlo thermal Thomson electron-scattering radiative transfer
    for monochromatic narrow line photons (v_0 = 0) passing through an ionized
    scattering medium of Thomson optical depth tau_e and electron temperature T_e.
    geometry_mode:
      0 = backlit slab (photons enter at z=0 with mu>0, escape at z=tau_e; reflected at z=0 also tracked)
      1 = optically thick reflection (semi-infinite slab tau_e=30, photons enter at z=0, escape back at z=0)
    Exact Doppler shift per scattering:
      dv = v_e . (n_hat_out - n_hat_in)
    with isotropic/Thomson dipole-weighted angular redistribution and 3D Maxwellian
    electron velocity distribution (sigma_1d = sqrt(k_B T_e / m_e)).
    Returns array of emergent velocity shifts (km/s) for escaping photons.
    """
    np.random.seed(seed)
    sigma_e_kms = np.sqrt(K_BOLTZ * T_e / M_E) / 1e5  # 1D thermal speed in km/s (v_th = sqrt(2)*sigma_e)
    v_out = np.empty(n_photons, dtype=np.float64)
    n_esc = 0
    tau_slab = tau_e if geometry_mode == 0 else 40.0

    for _ in range(n_photons):
        # Launch photon at z = 0 into +z hemisphere (isotropic flux-weighted mu = sqrt(U))
        z = 0.0
        mu = np.sqrt(np.random.random())
        phi = 2.0 * np.pi * np.random.random()
        st = np.sqrt(max(0.0, 1.0 - mu * mu))
        nx, ny, nz = st * np.cos(phi), st * np.sin(phi), mu
        v = 0.0
        n_scat = 0

        for step in range(4000):
            dtau = -np.log(max(np.random.random(), 1e-300))
            z_new = z + dtau * nz
            if geometry_mode == 0:
                if z_new >= tau_slab:
                    v_out[n_esc] = v
                    n_esc += 1
                    break
                elif z_new <= 0.0:
                    # Back-scattered at entry boundary: reflect in symmetric spherical shell
                    # (closed inner photosphere / spherical backlit shell!)
                    z = 1e-9
                    nz = abs(nz)
                    continue
            else:
                # Semi-infinite reflection: escape when z_new <= 0 after >=1 scattering
                if z_new <= 0.0:
                    if n_scat > 0:
                        v_out[n_esc] = v
                        n_esc += 1
                    break
                elif z_new >= tau_slab:
                    break

            z = z_new
            # Sample new direction from Rayleigh/Thomson dipole phase function P(cos theta) propto 1 + cos^2(theta)
            while True:
                c_th = 2.0 * np.random.random() - 1.0
                if np.random.random() <= 0.5 * (1.0 + c_th * c_th):
                    break
            # Construct orthonormal basis around (nx, ny, nz) and rotate by (c_th, phi_s)
            phi_s = 2.0 * np.pi * np.random.random()
            s_th = np.sqrt(max(0.0, 1.0 - c_th * c_th))
            if abs(nz) < 0.999:
                inv = 1.0 / np.sqrt(nx * nx + ny * ny)
                e1x, e1y, e1z = -ny * inv, nx * inv, 0.0
            else:
                e1x, e1y, e1z = 1.0, 0.0, 0.0
            e2x = ny * e1z - nz * e1y
            e2y = nz * e1x - nx * e1z
            e2z = nx * e1y - ny * e1x

            cp, sp = np.cos(phi_s), np.sin(phi_s)
            nx2 = c_th * nx + s_th * (cp * e1x + sp * e2x)
            ny2 = c_th * ny + s_th * (cp * e1y + sp * e2y)
            nz2 = c_th * nz + s_th * (cp * e1z + sp * e2z)

            # Exact 3D Maxwellian electron velocity
            vx = np.random.normal(0.0, sigma_e_kms)
            vy = np.random.normal(0.0, sigma_e_kms)
            vz = np.random.normal(0.0, sigma_e_kms)
            # Doppler shift dv = v_e . (n_out - n_in)
            v += vx * (nx2 - nx) + vy * (ny2 - ny) + vz * (nz2 - nz)
            nx, ny, nz = nx2, ny2, nz2
            n_scat += 1

    return v_out[:n_esc]


def measure_profile_fwhm(v_samples):
    """
    Measure FWHM and exponential wing scale w_exp of a symmetric scattered line
    profile using the scattered component (excluding the unscattered delta core
    at v == 0, which corresponds to the narrow unscattered peak in LRD fits).
    Also returns total-profile effective width (interquartile/68% converted to FWHM).
    """
    v_scat = v_samples[np.abs(v_samples) > 1e-6]
    if len(v_scat) < 200:
        return 0.0, 0.0, 0.0
    f_scat = len(v_scat) / len(v_samples)
    # Histogram on adaptive symmetric velocity grid
    vmax = np.percentile(np.abs(v_scat), 99.0)
    bins = np.linspace(-vmax, vmax, 121)
    hist, edges = np.histogram(v_scat, bins=bins, density=True)
    centers = 0.5 * (edges[:-1] + edges[1:])
    # Smooth slightly with 3-point kernel to suppress MC noise at peak
    h_sm = np.convolve(hist, [0.25, 0.5, 0.25], mode="same")
    h_max = np.max(h_sm)
    above = np.where(h_sm >= 0.5 * h_max)[0]
    if len(above) >= 2:
        fwhm = float(centers[above[-1]] - centers[above[0]])
    else:
        fwhm = float(2.0 * np.median(np.abs(v_scat)))
    # Fit exponential wing scale w_exp over 1..3 * MAD of |v_scat|: P(|v|) ~ exp(-|v|/w_exp)
    mad = float(np.median(np.abs(v_scat)))
    m_wing = (centers > 0.8 * mad) & (centers < 3.5 * mad) & (h_sm > 0)
    if np.sum(m_wing) >= 4:
        slope = np.polyfit(centers[m_wing], np.log(h_sm[m_wing]), 1)[0]
        w_exp = float(-1.0 / slope) if slope < -1e-9 else float(mad / np.log(2.0))
    else:
        w_exp = float(mad / np.log(2.0))
    return fwhm, w_exp, float(f_scat)


def build_convolved_scattering_lut(n_photons=200000):
    """
    Build exact universal dimensionless 2D lookup table mapping
      (tau_e, u_dyn = FWHM_dyn / v_th(T_e)) -> u_tot = FWHM_tot / v_th(T_e)
    by exact FFT convolution of a Gaussian dynamical core (FWHM_dyn) with our
    3D Monte Carlo thermal Thomson-scattering velocity distribution P_es(v; tau_e, T_e).
    Because thermal Thomson Doppler shifts scale strictly as v propto v_th(T_e) =
    sqrt(2 k_B T_e / m_e), computing the kernel once at T_ref = 10,000 K gives
    machine-exact scaling to any electron temperature T_e!
    Includes both backlit slabs (tau_e in [0, 0.03, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 3.0, 5.0])
    and optically thick semi-infinite reflection.
    """
    T_ref = 10000.0
    v_th_ref = np.sqrt(2.0 * K_BOLTZ * T_ref / M_E) / 1e5  # 550.56 km/s
    u_dyn_grid = np.array([0.2, 0.5, 0.8, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.5, 8.0, 12.0])
    tau_grid = [0.0, 0.03, 0.05, 0.10, 0.20, 0.50, 1.0, 2.0, 3.0, 5.0]

    def conv_row(v_samples):
        if v_samples is None:
            return [round(float(u), 5) for u in u_dyn_grid], 0.0
        u_scat = v_samples / v_th_ref
        f_scat = float(np.mean(np.abs(u_scat) > 1e-6))
        umax = max(float(np.percentile(np.abs(u_scat), 99.8)), 4.0)
        n_grid = 2048
        u_axis = np.linspace(-umax * 2.5, umax * 2.5, n_grid)
        du = u_axis[1] - u_axis[0]
        hist, _ = np.histogram(u_scat, bins=np.append(u_axis - 0.5 * du, u_axis[-1] + 0.5 * du), density=True)
        hist = 0.5 * (hist + hist[::-1])
        h_fft = np.fft.rfft(np.fft.ifftshift(hist))
        freqs = np.fft.rfftfreq(n_grid, d=du)
        out_u = []
        for ud in u_dyn_grid:
            sig = ud / 2.354820045
            g_fft = np.exp(-2.0 * (np.pi * freqs * sig) ** 2)
            prof = np.maximum(np.fft.fftshift(np.fft.irfft(h_fft * g_fft, n=n_grid)), 0.0)
            idx = np.where(prof >= 0.5 * prof.max())[0]
            utot = float(u_axis[idx[-1]] - u_axis[idx[0]]) if len(idx) >= 2 else float(ud)
            out_u.append(round(utot, 5))
        return out_u, round(f_scat, 4)

    backlit_mat = []
    f_scat_vec = []
    for idx_t, te in enumerate(tau_grid):
        if te <= 0.0:
            row, fs = conv_row(None)
        else:
            vs = mc_thomson_scattering_slab(te, T_ref, n_photons, 0, 500 + idx_t)
            row, fs = conv_row(vs)
        backlit_mat.append(row)
        f_scat_vec.append(fs)

    vs_refl = mc_thomson_scattering_slab(40.0, T_ref, n_photons, 1, 999)
    refl_row, _ = conv_row(vs_refl)

    return {
        "T_ref_K": T_ref,
        "v_th_ref_kms": round(float(v_th_ref), 3),
        "u_dyn_grid": [float(u) for u in u_dyn_grid],
        "tau_e_backlit_grid": tau_grid,
        "f_scat_backlit": f_scat_vec,
        "u_tot_backlit_matrix": backlit_mat,
        "u_tot_reflection_thick": refl_row,
    }


def analyze_sms_scattering_wind(M_msun, T_eff, T_wind, tau_e_target=2.0, Z_sol=0.7):
    """
    First-principles physical feasibility of a steady spherical ionized SMS wind
    rho(r) = Mdot_w / (4 pi r^2 v_w) (v_w = v_esc) achieving radial Thomson optical
    depth tau_e = int_{R_phot}^{100 R_phot} n_e(r) sigma_T dr = tau_e_target,
    solving exact charge-neutral Saha ionization equilibrium at every radius.
    Computes required Mdot_w, evaporation lifetime tau_evap = M_* / Mdot_w, implied
    Soltan remnant enhancement relative to tau_nuc = 1.2 Myr (using Module 4's
    fiducial n_dead = 0.06214 cMpc^-3 and sub-GR fraction 0.8269 at eta_max/2),
    wind kinetic power L_kin / L_Edd, and Case-B recombination energy budgets.
    """
    sigma_T = 6.6524587321e-25
    alpha_B_1e4 = 2.59e-13
    L_edd = M_msun * L_EDD_1
    R_ph = np.sqrt(L_edd / (4.0 * np.pi * SIGMA_SB * (T_eff ** 4)))
    v_w = sms_escape_velocity_kms(L_edd, T_eff, 1.0) * 1e5
    r_cm = np.geomspace(1.0, 100.0, 100) * R_ph

    def wind_integrals(log_mdot):
        mdot_gs = (10.0 ** log_mdot) * M_SUN / YR_S
        rho_r = mdot_gs / (4.0 * np.pi * (r_cm ** 2) * v_w)
        nH_tot_r = rho_r * 0.73 / M_P
        ne_r = np.empty_like(r_cm)
        for i in range(len(r_cm)):
            P_est = nH_tot_r[i] * 1.1 * K_BOLTZ * T_wind
            for _ in range(4):
                ne_i, _, _, _, _, _, rho_i, _ = _rt_mod.saha_equilibrium(T_wind, P_est, Z_solar=Z_sol)
                P_est *= rho_r[i] / max(rho_i, 1e-30)
            ne_i, _, _, _, _, _, _, _ = _rt_mod.saha_equilibrium(T_wind, P_est, Z_solar=Z_sol)
            ne_r[i] = ne_i
        tau_e = float(np.trapezoid(ne_r * sigma_T, r_cm))
        alpha_B = alpha_B_1e4 * ((T_wind / 10000.0) ** -0.75)
        ndot_rec = float(np.trapezoid(4.0 * np.pi * (r_cm ** 2) * (ne_r ** 2) * alpha_B, r_cm))
        return tau_e, ndot_rec, float(ne_r[0] / nH_tot_r[0]), float(nH_tot_r[0])

    lo, hi = -2.0, 4.0
    for _ in range(28):
        mid = 0.5 * (lo + hi)
        te, _, _, _ = wind_integrals(mid)
        if te < tau_e_target:
            lo = mid
        else:
            hi = mid
    log_mdot = 0.5 * (lo + hi)
    te, ndot, xe0, nH0 = wind_integrals(log_mdot)
    mdot = 10.0 ** log_mdot
    # Exact Module 1 continuum absorption & thermalization depth across the wind
    mdot_gs = mdot * M_SUN / YR_S
    rho_r = mdot_gs / (4.0 * np.pi * (r_cm ** 2) * v_w)
    nu_w = _rt_mod.C_LIGHT / np.array([3600e-8, 5500e-8])
    ka_3600 = np.empty_like(r_cm); ka_5500 = np.empty_like(r_cm); ke_r = np.empty_like(r_cm)
    for i in range(len(r_cm)):
        P_est = (rho_r[i] * 0.73 / M_P) * 1.1 * K_BOLTZ * T_wind
        for _ in range(4):
            _, _, _, _, _, _, rho_i, _ = _rt_mod.saha_equilibrium(T_wind, P_est, Z_solar=Z_sol)
            P_est *= rho_r[i] / max(rho_i, 1e-30)
        ka_i, ke_i, _, _, _ = _rt_mod.continuum_opacities(nu_w, T_wind, P_est, Z_solar=Z_sol, b2=1.0)
        ka_3600[i] = ka_i[0]; ka_5500[i] = ka_i[1]; ke_r[i] = ke_i
    tau_abs_5500 = float(np.trapezoid(ka_5500 * rho_r, r_cm))
    tau_eff_5500 = float(np.trapezoid(np.sqrt(ka_5500 * (ka_5500 + ke_r)) * rho_r, r_cm))
    tau_abs_3600 = float(np.trapezoid(ka_3600 * rho_r, r_cm))
    tau_evap_myr = (M_msun / mdot) / 1e6
    tau_eff_myr = min(1.2, tau_evap_myr)
    # Scaling Module 4's fiducial eta_max/2 n_dead = 0.062139 cMpc^-3 (at tau=1.2 Myr)
    n_dead_wind = 0.062139 * (1.2 / tau_eff_myr)
    f_soltan_fid = 0.826935 * min(1.0, 3.0e-2 / n_dead_wind)
    f_soltan_cons = 0.826935 * min(1.0, 1.0e-1 / n_dead_wind)
    L_kin = 0.5 * (mdot * M_SUN / YR_S) * (v_w ** 2)
    return {
        "M_star_Msun": float(M_msun), "T_eff_K": float(T_eff), "T_wind_K": float(T_wind),
        "tau_e_target": float(tau_e_target), "tau_e_achieved": round(te, 4),
        "Mdot_wind_Msun_yr": round(float(mdot), 3),
        "tau_evap_Myr": round(float(tau_evap_myr), 4),
        "xe_Rphot": round(xe0, 4), "nH_Rphot_cm3": float(f"{nH0:.3e}"),
        "tau_abs_5500A": round(tau_abs_5500, 5),
        "tau_eff_5500A": round(tau_eff_5500, 4),
        "tau_abs_3600A": round(tau_abs_3600, 4),
        "L_kin_over_L_Edd": round(float(L_kin / L_edd), 4),
        "L_LyC_rec_over_L_Edd": round(float(ndot * E_LYC / L_edd), 4),
        "L_BalC_rec_over_L_Edd": round(float(ndot * E_BALC / L_edd), 4),
        "n_dead_wind_cMpc3": round(float(n_dead_wind), 4),
        "f_Soltan_max_fiducial_cap": round(float(f_soltan_fid), 4),
        "f_Soltan_max_conservative_cap": round(float(f_soltan_cons), 4),
    }


def evaluate_spectroscopic_catalog(base_dir):
    """
    Evaluate all 62 strictly unique individual broad-line LRDs:
      - Yue+24 (17 unique after deduplicating CEERS_00672 & CEERS_00746 against Taylor+24)
      - Taylor+24 LRDs (21 LRDs, carrying over Chandra X-ray limits for CEERS-672 & CEERS-746)
      - Taylor+26 z>7 LRDs (20 magnification-corrected broad-Hb LRDs; J001419.16-302405.6 = A2744-QSO1)
      - Lyon+26 Cosmic Noon LRDs (4 confirmed LRDs; total Halpha = 1.10 * broad Halpha per Table 2)
    Also computes non-circular SMS thermal luminosities inferred at SMS Balmer-continuum
    ratios L_Ha/L_BB = 0.020 (5000 K 100% thermo ceiling) and 0.035 (7000 K Case B ceiling).
    """
    ddir = os.path.join(base_dir, "data")
    df_y = pd.read_csv(os.path.join(ddir, "yue24_xray_lrds.csv"))
    df_t24 = pd.read_csv(os.path.join(ddir, "taylor24_blagn.csv"))
    df_t26 = pd.read_csv(os.path.join(ddir, "taylor26_z7_lrds.csv"))
    df_ly = pd.read_csv(os.path.join(ddir, "lyon26_z2_lrds.csv"))

    # Map duplicate Yue+24 Chandra limits onto Taylor+24 observed rows (avoiding Harikane+23
    # dust-corrected logLHa inflation of +1.31 / +1.46 dex on CEERS_00672 and CEERS_00746!)
    dup_yue_names = {"CEERS_00672", "CEERS_00746"}
    t24_xray_carryover = {}
    for _, r in df_y[df_y["name"].isin(dup_yue_names)].iterrows():
        t24_key = r["name"].replace("_00", "-")
        if pd.notna(r["LX_lim_2_10_1e43_NH22"]):
            t24_xray_carryover[t24_key] = float(np.log10(r["LX_lim_2_10_1e43_NH22"] * 1e43))

    # Empirical de Graaff+26 (2511.21820, eq. 4) relation:
    #   log L_Ha = 42.82 + 0.94 * (log L_BB - 44.0)  =>  log L_BB = 44.0 + (log L_Ha - 42.82) / 0.94
    records = []
    # 1. Yue+24 (17 unique after dropping CEERS_00672 & CEERS_00746)
    for _, r in df_y[~df_y["name"].isin(dup_yue_names)].iterrows():
        logLHa = float(r["logLHa"])
        logLBB_est = 44.0 + (logLHa - 42.82) / 0.94
        records.append(dict(
            sample="Yue24", id=r["name"], z=float(r["z"]), line="Ha",
            FWHM_kms=float(r["FWHM_Ha_kms"]), logLHa_est=logLHa,
            logLBB_est=logLBB_est, logLBB_caseB=logLBB_est,
            logLBB_sms_balc02=logLHa - np.log10(0.020),
            logLBB_sms_balc035=logLHa - np.log10(0.035),
            has_xray_lim=1,
            logLX_lim=float(np.log10(r["LX_lim_2_10_1e43_NH22"] * 1e43)) if pd.notna(r["LX_lim_2_10_1e43_NH22"]) else np.nan,
            xray_detected=0,
        ))
    # 2. Taylor+24 LRDs (21 LRDs, strictly observed dust-free Halpha; carries Chandra limits for CEERS-672/746)
    t24_lrd = df_t24[df_t24["is_lrd"] == 1].copy()
    for _, r in t24_lrd.iterrows():
        logLHa = float(r["logLHa_tot"])
        logLBB_est = 44.0 + (logLHa - 42.82) / 0.94
        lx_val = t24_xray_carryover.get(r["id"], np.nan)
        records.append(dict(
            sample="Taylor24_LRD", id=r["id"], z=float(r["z"]), line="Ha",
            FWHM_kms=float(r["FWHM_Ha_kms"]), logLHa_est=logLHa,
            logLBB_est=logLBB_est, logLBB_caseB=logLBB_est,
            logLBB_sms_balc02=logLHa - np.log10(0.020),
            logLBB_sms_balc035=logLHa - np.log10(0.035),
            has_xray_lim=int(np.isfinite(lx_val)), logLX_lim=lx_val, xray_detected=0,
        ))
    # 3. Taylor+26 z>7 LRDs (20 broad-Hb LRDs, magnification-corrected; J001419.16-302405.6 = A2744-QSO1)
    for _, r in df_t26.iterrows():
        logLHa_med = float(r["logLHb_broad_obs"]) + np.log10(8.7 / 0.7)
        logLHa_min = float(r["logLHb_broad_obs"]) + np.log10(2.86 / 0.7)
        logLBB_med = 44.0 + (logLHa_med - 42.82) / 0.94
        logLBB_min = 44.0 + (logLHa_min - 42.82) / 0.94
        records.append(dict(
            sample="Taylor26_z7LRD", id=r["id"], z=float(r["z"]), line="Hb",
            FWHM_kms=float(r["FWHM_Hb_kms"]), logLHa_est=logLHa_med,
            logLBB_est=logLBB_med, logLBB_caseB=logLBB_min,
            logLBB_sms_balc02=logLHa_med - np.log10(0.020),
            logLBB_sms_balc035=logLHa_med - np.log10(0.035),
            has_xray_lim=0, logLX_lim=np.nan, xray_detected=0,
        ))
    # 4. Lyon+26 Cosmic Noon LRDs (4 confirmed LRDs; narrow Halpha is ~10% of broad per Table 2 -> total = 1.10 * broad)
    for _, r in df_ly[df_ly["is_lrd"] == 1].iterrows():
        logLHa = float(np.log10(1.10 * r["LHa_broad_1e42"] * 1e42))
        logLBB_est = 44.0 + (logLHa - 42.82) / 0.94
        records.append(dict(
            sample="Lyon26_z2LRD", id=r["id"], z=float(r["z"]), line="Ha",
            FWHM_kms=float(r["FWHM_Ha_kms"]), logLHa_est=logLHa,
            logLBB_est=logLBB_est, logLBB_caseB=logLBB_est,
            logLBB_sms_balc02=logLHa - np.log10(0.020),
            logLBB_sms_balc035=logLHa - np.log10(0.035),
            has_xray_lim=int(pd.notna(r["LX_1e42"])),
            logLX_lim=float(np.log10(r["LX_1e42"] * 1e42)) if pd.notna(r["LX_1e42"]) else np.nan,
            xray_detected=int(r["xray_detected"]),
        ))

    df_spec = pd.DataFrame(records)
    L_bb = 10.0 ** df_spec["logLBB_est"].values
    df_spec["vesc_SMS_5000K"] = sms_escape_velocity_kms(L_bb, 5000.0, f_Edd=1.0)
    df_spec["vesc_SMS_7000K"] = sms_escape_velocity_kms(L_bb, 7000.0, f_Edd=1.0)
    df_spec["FWHM_over_vesc_5000"] = df_spec["FWHM_kms"] / df_spec["vesc_SMS_5000K"]
    df_spec["FWHM_over_vesc_7000"] = df_spec["FWHM_kms"] / df_spec["vesc_SMS_7000K"]
    return df_spec


def run_module2(base_dir):
    # 1. Quadrature convergence check for Planck photon-budget integrals
    q_conv = []
    for nq in [100, 400, 800, 1600]:
        r5 = planck_photon_energy_fractions(5000.0, n_quad=nq)
        r7 = planck_photon_energy_fractions(7000.0, n_quad=nq)
        q_conv.append({
            "n_quad": nq,
            "T5000_LHa_BalC_max": r5["LHa_Lbol_BalC_thermo_max"],
            "T7000_LHa_BalC_max": r7["LHa_Lbol_BalC_thermo_max"],
            "T7000_f_E_LyC": r7["f_E_LyC"],
        })

    # 2. Full T_eff grid of Balmer-line & OI 8446 photon budgets
    T_grid = [4000, 4233, 4662, 4757, 5000, 5500, 6000, 6500, 7000, 7500, 8000, 10000, 15000]
    budget_table = [planck_photon_energy_fractions(T, n_quad=800) for T in T_grid]

    # 3. Accretion-shock power grid for rapidly accreting Pop III SMS (SMS-Acc)
    shock_table = []
    for M_star in [1e5, 3e5, 1e6]:
        for mdot in [0.05, 0.1, 1.0, 10.0, 100.0, 1000.0]:
            shock_table.append(sms_accretion_shock_budget(M_star, 5000.0, mdot))

    # 4. 3D Monte Carlo thermal Thomson electron-scattering convergence + parameter grid
    mc_conv = []
    for nph in [20000, 100000, 500000]:
        vs_b = mc_thomson_scattering_slab(2.0, 10000.0, nph, 0, 42)
        fwhm_b, w_b, fs_b = measure_profile_fwhm(vs_b)
        vs_r = mc_thomson_scattering_slab(40.0, 10000.0, nph, 1, 43)
        fwhm_r, w_r, _ = measure_profile_fwhm(vs_r)
        mc_conv.append({
            "N_photons": nph,
            "backlit_tau2_1e4K_FWHM_kms": round(fwhm_b, 2),
            "backlit_tau2_1e4K_wexp_kms": round(w_b, 2),
            "reflect_1e4K_FWHM_kms": round(fwhm_r, 2),
        })

    es_grid = []
    for T_e in [5000.0, 7000.0, 10000.0, 15000.0, 20000.0]:
        v_th = np.sqrt(2.0 * K_BOLTZ * T_e / M_E) / 1e5
        for tau_e in [0.5, 1.0, 2.0, 3.0, 5.0]:
            vs = mc_thomson_scattering_slab(tau_e, T_e, 100000, 0, int(T_e + 10 * tau_e))
            fwhm, w_exp, f_scat = measure_profile_fwhm(vs)
            es_grid.append({
                "geometry": "backlit", "T_e_K": T_e, "v_th_kms": round(v_th, 1),
                "tau_e": tau_e, "FWHM_kms": round(fwhm, 1), "w_exp_kms": round(w_exp, 1),
                "f_scat": round(f_scat, 4),
            })
        vs_r = mc_thomson_scattering_slab(40.0, T_e, 100000, 1, int(T_e + 999))
        fwhm_r, w_r, _ = measure_profile_fwhm(vs_r)
        es_grid.append({
            "geometry": "reflection_thick", "T_e_K": T_e, "v_th_kms": round(v_th, 1),
            "tau_e": 40.0, "FWHM_kms": round(fwhm_r, 1), "w_exp_kms": round(w_r, 1),
            "f_scat": 1.0,
        })

    # 4b. Universal exact FFT-convolved dynamical + MC Thomson-scattering LUT for Module 5
    conv_lut = build_convolved_scattering_lut(n_photons=200000)

    # 4c. First-principles spherical SMS electron-scattering wind feasibility (Lu 2026 scattering test)
    wind_table = []
    for M_s, tau_t in [(1.0e6, 2.0), (1.0e6, 1.0), (3.0e5, 2.0)]:
        for T_eff, T_w in [(4662.0, 4662.0), (5000.0, 5000.0), (5700.0, 5700.0),
                           (7000.0, 7000.0), (7000.0, 10000.0), (5000.0, 10000.0)]:
            if M_s == 3.0e5 and T_eff not in (5000.0, 7000.0):
                continue
            if tau_t == 1.0 and T_eff not in (4662.0, 5000.0, 7000.0):
                continue
            wind_table.append(analyze_sms_scattering_wind(M_s, T_eff, T_w, tau_e_target=tau_t, Z_sol=0.7))

    # 5. Evaluate spectroscopic LRD catalog (N=62 strictly unique)
    df_spec = evaluate_spectroscopic_catalog(base_dir)
    os.makedirs(os.path.join(base_dir, "outputs"), exist_ok=True)
    df_spec.to_csv(os.path.join(base_dir, "outputs", "spec_lrd_kinematics.csv"), index=False)

    # 5b. Empirical (L_BB, FWHM) correlation, per-survey breakdown, Taylor+24 non-LRD control, & surviving SMS candidates
    rng_bs = np.random.default_rng(42)
    r_sp, p_sp = spearmanr(df_spec["logLBB_est"], np.log10(df_spec["FWHM_kms"]))
    ols_slope = float(np.polyfit(df_spec["logLBB_est"], np.log10(df_spec["FWHM_kms"]), 1)[0])
    bs_idx = rng_bs.integers(0, len(df_spec), size=(2000, len(df_spec)))
    bs_slopes = [
        np.polyfit(df_spec["logLBB_est"].values[idx], np.log10(df_spec["FWHM_kms"].values[idx]), 1)[0]
        for idx in bs_idx
    ]
    per_survey = {}
    for samp, g in df_spec.groupby("sample"):
        rs, ps = spearmanr(g["logLBB_est"], np.log10(g["FWHM_kms"]))
        per_survey[samp] = {
            "N": int(len(g)), "med_logLBB": round(float(g["logLBB_est"].median()), 3),
            "med_FWHM_kms": round(float(g["FWHM_kms"].median()), 1),
            "spearman_rho": round(float(rs), 3), "spearman_p": float(f"{ps:.3e}"),
            "frac_gt_GR_etahalf": round(float((g["logLBB_est"] > 44.241).mean()), 3),
            "frac_gt_GR_etamax": round(float((g["logLBB_est"] > 44.651).mean()), 3),
        }
    df_t24_all = pd.read_csv(os.path.join(base_dir, "data", "taylor24_blagn.csv"))
    t24_lrd = df_t24_all[df_t24_all["is_lrd"] == 1]
    t24_non = df_t24_all[df_t24_all["is_lrd"] == 0]
    ks_t24 = ks_2samp(t24_lrd["FWHM_Ha_kms"], t24_non["FWHM_Ha_kms"])
    p_gr_h = df_spec["logLBB_est"] <= 44.241
    p_gr_m = df_spec["logLBB_est"] <= 44.651
    cands_1p2 = df_spec[p_gr_h & (df_spec["FWHM_kms"] <= 1.2 * df_spec["vesc_SMS_7000K"])]
    spec_diag = {
        "spearman_logLBB_logFWHM_rho": round(float(r_sp), 4),
        "spearman_p": float(f"{p_sp:.3e}"),
        "ols_slope_dlogFWHM_dlogLBB": round(ols_slope, 4),
        "ols_slope_boot_se": round(float(np.std(bs_slopes)), 4),
        "sms_vesc_predicted_slope": 0.25,
        "slope_tension_sigma_vs_0p25": round(float((0.25 - ols_slope) / np.std(bs_slopes)), 2),
        "per_survey_breakdown": per_survey,
        "taylor24_LRD_vs_nonLRD_control": {
            "N_LRD": int(len(t24_lrd)), "med_FWHM_LRD_kms": round(float(t24_lrd["FWHM_Ha_kms"].median()), 1),
            "N_nonLRD": int(len(t24_non)), "med_FWHM_nonLRD_kms": round(float(t24_non["FWHM_Ha_kms"].median()), 1),
            "ks_stat": round(float(ks_t24.statistic), 4), "ks_p": float(f"{ks_t24.pvalue:.3e}"),
        },
        "surviving_candidate_counts": {
            "N_le_GR_etahalf_and_FWHM_le_1p0_vesc7k": int((p_gr_h & (df_spec["FWHM_kms"] <= 1.0 * df_spec["vesc_SMS_7000K"])).sum()),
            "N_le_GR_etahalf_and_FWHM_le_1p2_vesc7k": int(len(cands_1p2)),
            "N_le_GR_etahalf_and_FWHM_le_1p5_vesc7k": int((p_gr_h & (df_spec["FWHM_kms"] <= 1.5 * df_spec["vesc_SMS_7000K"])).sum()),
            "N_le_GR_etamax_and_FWHM_le_1p5_vesc7k": int((p_gr_m & (df_spec["FWHM_kms"] <= 1.5 * df_spec["vesc_SMS_7000K"])).sum()),
        },
        "surviving_candidates_GRhalf_1p2vesc7k": [
            {"sample": r["sample"], "id": r["id"], "z": round(float(r["z"]), 3),
             "logLBB_est": round(float(r["logLBB_est"]), 3), "FWHM_kms": float(r["FWHM_kms"]),
             "vesc_7000K": round(float(r["vesc_SMS_7000K"]), 1)}
            for _, r in cands_1p2.iterrows()
        ],
    }

    # Summary statistics across all 62 broad-line LRDs
    spec_summary = {
        "N_total": int(len(df_spec)),
        "by_sample_counts": df_spec["sample"].value_counts().to_dict(),
        "FWHM_median_kms": float(df_spec["FWHM_kms"].median()),
        "FWHM_p16_p84_kms": [float(df_spec["FWHM_kms"].quantile(0.16)), float(df_spec["FWHM_kms"].quantile(0.84))],
        "FWHM_range_kms": [float(df_spec["FWHM_kms"].min()), float(df_spec["FWHM_kms"].max())],
        "frac_FWHM_gt_vesc_5000K": float((df_spec["FWHM_kms"] > df_spec["vesc_SMS_5000K"]).mean()),
        "frac_FWHM_gt_1p5_vesc_5000K": float((df_spec["FWHM_kms"] > 1.5 * df_spec["vesc_SMS_5000K"]).mean()),
        "frac_FWHM_gt_vesc_7000K": float((df_spec["FWHM_kms"] > df_spec["vesc_SMS_7000K"]).mean()),
        "frac_FWHM_gt_1p5_vesc_7000K": float((df_spec["FWHM_kms"] > 1.5 * df_spec["vesc_SMS_7000K"]).mean()),
        "frac_FWHM_gt_2000kms": float((df_spec["FWHM_kms"] > 2000.0).mean()),
        "frac_LBB_gt_GR_eta0_4p8e43": float((10**df_spec["logLBB_est"] > 4.8e43).mean()),
        "frac_LBB_gt_GR_etahalf_1p8e44": float((10**df_spec["logLBB_est"] > 1.8e44).mean()),
        "frac_LBB_gt_GR_etamax_4p6e44": float((10**df_spec["logLBB_est"] > 4.6e44).mean()),
    }

    out = {
        "quadrature_convergence": q_conv,
        "mc_scattering_convergence": mc_conv,
        "photon_budget_grid": budget_table,
        "accretion_shock_grid": shock_table,
        "electron_scattering_grid": es_grid,
        "convolved_scattering_lut": conv_lut,
        "sms_scattering_wind_feasibility": wind_table,
        "spectroscopic_lrd_summary": spec_summary,
        "spec62_correlation_and_candidate_census": spec_diag,
    }
    with open(os.path.join(base_dir, "outputs", "balmer_kinematics_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    base = os.path.dirname(os.path.abspath(__file__))
    res = run_module2(base)
    print("=== Module 2: Balmer Energetics & Kinematics Summary ===")
    print("Quadrature convergence:", res["quadrature_convergence"])
    print("MC Thomson scattering convergence:", res["mc_scattering_convergence"])
    print("\nPhotospheric Balmer-line energy budget (vs observed L_Ha/L_BB = 0.066, 1-sigma [0.039, 0.112]):")
    for r in res["photon_budget_grid"]:
        if r["T_eff"] in [4233, 4662, 5000, 6000, 7000, 8000, 10000]:
            print(f"  T={r['T_eff']:6.0f}K | f_LyC={r['f_E_LyC']:.2e} | f_LyB={r['f_E_LyB']:.2e} | "
                  f"LHa/Lbol(BalC CaseB)={r['LHa_Lbol_BalC_caseB']:.4f} | "
                  f"LHa/Lbol(BalC 100% max)={r['LHa_Lbol_BalC_thermo_max']:.4f}")
    print("\nElectron scattering FWHM (km/s) at tau=2 (backlit) and thick reflection:")
    for r in res["electron_scattering_grid"]:
        if (r["geometry"] == "backlit" and r["tau_e"] in [1.0, 2.0, 3.0]) or r["geometry"] == "reflection_thick":
            print(f"  {r['geometry']:16s} T_e={r['T_e_K']:6.0f}K tau={r['tau_e']:4.1f} -> FWHM={r['FWHM_kms']:6.1f} km/s (w_exp={r['w_exp_kms']:5.1f})")
    print("\nSpectroscopic LRD catalog summary (N=62):")
    for k, v in res["spectroscopic_lrd_summary"].items():
        print(f"  {k}: {v}")
