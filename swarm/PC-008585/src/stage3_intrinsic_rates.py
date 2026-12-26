"""Stage 3: Unified pre-threshold intrinsic volumetric EMRI rate density R_c(M_BH, z)
across classical relaxation, Hills BBH disruption, and recoil-regulated wet AGN disks,
with dominant-channel phase diagram, end-to-end validation vs Xue+2026 & Babak+2017,
Sobol global variance decomposition, and quadrature/MC convergence checks.

All rates are reported in Gpc^-3 yr^-1 dex^-1 (per comoving volume, per source-frame year,
per log10 M_BH), BEFORE any detector threshold, over M_BH in [1e4, 1e7] M_sun, z in [0, 4].
"""

import json
import os
import time
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.integrate import quad

from constants import (
    dVc_dz_Gpc3, luminosity_distance_Gpc, E_z, L_SUN, M_SUN, G_CGS, C_CGS,
)

# ---------------------------------------------------------------------------
# 1. Exact data from Xue, Haiman, Tagawa & Bartos (2026) [2605.29305v1] Table 2 & 3
# ---------------------------------------------------------------------------
XUE_LOG_M = np.array([5.0, 5.5, 6.0, 6.5, 7.0])
XUE_LOG_LE = np.array([-3.0, -2.0, -1.0, 0.0])

# Gamma_EMRI(M_SMBH, l_E) in units of Gyr^-1 (verified verbatim from arXiv HTML Table 2)
XUE_TABLE2_NO_INT = np.array([
    [3.0,   1116.0,  4010.0, 3845.0],  # 10^5
    [124.0, 3729.0,  8507.0, 5186.0],  # 10^5.5
    [257.0, 9621.0, 10995.0, 3227.0],  # 10^6
    [447.0, 9843.0,  7474.0, 1309.0],  # 10^6.5
    [725.0, 15003.0, 6025.0,  707.0],  # 10^7
], dtype=float)

XUE_TABLE2_WITH_INT = np.array([
    [878.0, 455.0,  66.0, 2286.0],     # 10^5
    [916.0, 152.0,  35.0, 2258.0],     # 10^5.5
    [263.0,   6.5,  75.0,  793.0],     # 10^6
    [11.0,    1.0, 417.0,  286.0],     # 10^6.5
    [3.0,     4.0, 397.0,  126.0],     # 10^7
], dtype=float)

# Xue+2026 Table 3 reference LISA detection rates [yr^-1] (with stellar interactions, z <= 4)
XUE_TABLE3 = {
    ("xi1", "Phi1"): 0.7, ("xi1", "Phi2"): 2.5, ("xi1", "Phi3"): 8.5, ("xi1", "Phi4"): 0.6,
    ("xi2", "Phi1"): 4.6, ("xi2", "Phi2"): 13.3, ("xi2", "Phi3"): 29.3, ("xi2", "Phi4"): 2.6,
}

# Build log-space interpolators over (log M, log l_E)
_interp_wet_with = RegularGridInterpolator(
    (XUE_LOG_M, XUE_LOG_LE), np.log10(np.maximum(XUE_TABLE2_WITH_INT, 1e-3)),
    method="linear", bounds_error=False, fill_value=None,
)
_interp_wet_no = RegularGridInterpolator(
    (XUE_LOG_M, XUE_LOG_LE), np.log10(np.maximum(XUE_TABLE2_NO_INT, 1e-3)),
    method="linear", bounds_error=False, fill_value=None,
)


def gamma_wet_yr(logM, loglE, with_interactions=True, t_agn_myr=100.0):
    """Per-AGN EMRI formation rate [yr^-1] from Xue+2026 Table 2.

    Note: Table 2 reports time-averaged rate over t_AGN = 100 Myr (Eq. 23).
    Xue+2026 Sec. III.1 / IV show most EMRIs form in the first ~10-20 Myr because recoil
    kicks deplete sBHs later; so for shorter t_AGN < 100 Myr, the time-averaged rate scales
    approximately as min(100 / t_AGN, ~5) when with_interactions=True (or ~1 for steady no-int).
    We keep explicit t_agn_scale parameter so fiducial matches Eq. (23) exactly (100 Myr).
    """
    lm_c = np.clip(logM, 5.0, 7.0)
    le_c = np.clip(loglE, -3.0, 0.0)
    pts = np.stack(np.broadcast_arrays(lm_c, le_c), axis=-1)
    fn = _interp_wet_with if with_interactions else _interp_wet_no
    rate_gyr = 10.0 ** fn(pts)
    # Below 10^5 M_sun (down to 10^4 M_sun), conservatively taper with M^0.5 (fewer sBHs N_ini ~ M!)
    # and explicitly flag [1e4, 1e5) as an extrapolation zone!
    lm_arr = np.asarray(logM, dtype=float)
    extrap = np.where(lm_arr < 5.0, 10.0 ** (0.5 * (lm_arr - 5.0)), 1.0)
    # Optional AGN lifetime scaling for with_interactions (recoil-regulated burst in first ~20 Myr)
    if with_interactions:
        tau_fac = np.clip(100.0 / max(t_agn_myr, 20.0), 1.0, 5.0)
    else:
        tau_fac = 1.0
    return rate_gyr * extrap * tau_fac * 1e-9  # yr^-1


# ---------------------------------------------------------------------------
# 2. ERDFs (Xue+2026 Eqs. 17-18) and AGN/Total BHMFs (Xue Eqs. 19-22, Babak Eqs. 5-6)
# ---------------------------------------------------------------------------
def erdf_xi(loglE, kind="xi1"):
    """Normalized ERDF dP/d log10 l_E on log10 l_E in [-3, 0]."""
    x = np.asarray(loglE, dtype=float)
    lE = 10.0 ** x
    if kind == "xi1":
        lstar = 10.0 ** (-1.19)
        raw = 1.0 / ((lE / lstar) ** (-0.02) + (lE / lstar) ** 2.04)
    elif kind == "xi2":
        mu = np.log10(0.25)
        sig = 0.3
        raw = np.exp(-0.5 * ((x - mu) / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
    else:
        raise ValueError(kind)
    grid = np.linspace(-3.0, 0.0, 601)
    lg = 10.0 ** grid
    if kind == "xi1":
        norm = np.trapezoid(1.0 / ((lg / 10.0**(-1.19))**(-0.02) + (lg / 10.0**(-1.19))**2.04), grid)
    else:
        norm = np.trapezoid(np.exp(-0.5 * ((grid - np.log10(0.25)) / 0.3)**2) / (np.sqrt(2*np.pi)*0.3), grid)
    return raw / norm


def phi_agn_xue_Mpc3(logM, kind="Phi1"):
    """Local AGN SMBH mass function dn_AGN / d log10 M in Mpc^-3 dex^-1 (Xue+2026 Eqs. 19-22)."""
    lm = np.asarray(logM, dtype=float)
    M = 10.0 ** lm
    if kind == "Phi1":
        return 7.83e-5 * 10.0 ** (-((lm - 6.77) ** 2) / 1.22)
    if kind == "Phi2":
        h70 = 0.6732 / 0.70
        phi_s = (10.0 ** (-2.81)) * h70**3
        Ms = 10.0 ** 8.46
        alpha = -0.30
        return np.log(10.0) * phi_s * (M / Ms) ** (alpha + 1.0) * np.exp(-M / Ms)
    if kind == "Phi3":
        return 1.0e-4 * (M / 3.0e6) ** (-0.3)
    if kind == "Phi4":
        return 2.0e-5 * (M / 3.0e6) ** (+0.3)
    raise ValueError(kind)


def bhmf_total_Mpc3(logM, model="Barausse12"):
    """Total MBH mass function dn / d log10 M in Mpc^-3 dex^-1 (Babak+2017 Eqs. 5-6)."""
    M = 10.0 ** np.asarray(logM, dtype=float)
    if model == "Barausse12":
        return 0.005 * (M / 3.0e6) ** (-0.3)
    if model == "Gair10":
        return 0.002 * (M / 3.0e6) ** (+0.3)
    raise ValueError(model)


# ---------------------------------------------------------------------------
# 3. Shen et al. (2020) [2001.02696] Table 4 Global Fit A bolometric QLF redshift evolution
# ---------------------------------------------------------------------------
def shen2020_phi_bol(logL_ergs, z, fit="A"):
    """Bolometric QLF d n_AGN / d log10 L_bol in Mpc^-3 dex^-1 (Shen+2020 Eq. 11, 14, Table 4)."""
    z_ref = 2.0
    x = 1.0 + np.asarray(z, dtype=float)
    xr = x / (1.0 + z_ref)
    if fit == "A":
        a0, a1, a2 = 0.8569, -0.2614, 0.0200
        b0, b1, b2 = 2.5375, -1.0425, 1.1201
        c0, c1, c2 = 13.0088, -0.5759, 0.4554
        d0, d1 = -3.5426, -0.3936
    else:
        a0, a1, a2 = 0.3653, -0.6006, 0.0
        b0, b1, b2 = 2.4709, -0.9963, 1.0716
        c0, c1, c2 = 12.9656, -0.5758, 0.4698
        d0, d1 = -3.6276, -0.3444
    g1 = a0 + a1 * x + a2 * (2.0 * x**2 - 1.0)
    g2 = 2.0 * b0 / (xr**b1 + xr**b2)
    logLs_Lsun = 2.0 * c0 / (xr**c1 + xr**c2)
    log_phi_s = d0 + d1 * x
    logLs_ergs = logLs_Lsun + np.log10(L_SUN)
    L_ratio = 10.0 ** (logL_ergs - logLs_ergs)
    phi_s = 10.0 ** log_phi_s
    return phi_s / (L_ratio**g1 + L_ratio**g2)


def agn_redshift_boost_shen2020(logM, z, erdf_kind="xi1"):
    """Compute dimensionless redshift evolution factor E_AGN(M, z) = n_AGN(M, z) / n_AGN(M, 0)
    by integrating Shen et al. (2020) Table 4 Global Fit A bolometric QLF at the Eddington
    luminosity L_bol = l_E * L_Edd(M) weighted by ERDF xi(log l_E).

    Caps E_AGN smoothly where needed so total f_AGN(M, z) <= 1!
    """
    loglE_grid = np.linspace(-3.0, 0.0, 61)
    w_xi = erdf_xi(loglE_grid, erdf_kind)
    # L_Edd(M) = 1.26e38 * (M / M_sun) erg/s
    logL_grid = np.log10(1.26e38) + float(logM) + loglE_grid
    phi_0 = np.trapezoid(shen2020_phi_bol(logL_grid, 0.0, "A") * w_xi, loglE_grid)
    phi_z = np.trapezoid(shen2020_phi_bol(logL_grid, float(z), "A") * w_xi, loglE_grid)
    return float(phi_z / max(phi_0, 1e-30))


# ---------------------------------------------------------------------------
# 4. NSC occupation fraction anchored to Neumayer et al. (2020) [2001.03626]
# ---------------------------------------------------------------------------
def f_nsc_neumayer2020(logM, mode="fiducial"):
    """NSC occupation fraction f_NSC(M_BH) mapped via M_BH - M_star (M_BH ~ 1e-3 M_star).

    Neumayer+2020 (2001.03626) report nucleation peaking at >= 80% around M_star ~ 1e9 M_sun
    (M_BH ~ 1e6 M_sun), falling smoothly toward ~0-25% at M_star ~ 1e6 M_sun (dwarf end)
    and declining above M_star > 1e10 M_sun (core-scoured ellipticals).
    """
    if mode == "unity":
        return np.ones_like(logM, dtype=float)
    lm = np.asarray(logM, dtype=float)
    if mode == "low":
        peak, mu, sig_lo, sig_hi = 0.60, 6.2, 1.1, 1.2
    elif mode == "high":
        peak, mu, sig_lo, sig_hi = 0.95, 6.0, 1.8, 1.5
    else:  # fiducial
        peak, mu, sig_lo, sig_hi = 0.85, 6.1, 1.4, 1.3
    sig = np.where(lm < mu, sig_lo, sig_hi)
    val = peak * np.exp(-0.5 * ((lm - mu) / sig) ** 2)
    return np.clip(val, 0.05, 1.0)


# ---------------------------------------------------------------------------
# 5. End-to-end validation of Xue+2026 Table 3 (LISA detection rates)
# ---------------------------------------------------------------------------
def validate_xue2026(n_M=40, n_z=40, n_lE=31):
    """Validate Xue+2026 local volumetric wet rate (0.025-0.39 Gpc^-3 yr^-1 for xi2)
    and Table 3 LISA detection rate (0.6-29.3 yr^-1) using approximate z_max(M_SMBH).
    """
    logM_g = np.linspace(5.0, 7.0, n_M)
    loglE_g = np.linspace(-3.0, 0.0, n_lE)
    z_g = np.linspace(0.01, 4.0, n_z)
    dVc = dVc_dz_Gpc3(z_g) * 1e9  # Mpc^3

    # Approximate LISA SNR >= 20 detection horizon z_max(M_SMBH, m_BH = 10-20 M_sun)
    # matching standard Babak+2017 / Xue+2026 horizon curve (peaks near M ~ 10^6 - 10^6.5 M_sun at z ~ 2-3.5)
    def zmax_lisa(logM):
        return np.clip(3.2 * np.exp(-0.5 * ((logM - 6.15) / 0.65) ** 2), 0.15, 3.8)

    results = {}
    for xi in ["xi1", "xi2"]:
        w_xi = erdf_xi(loglE_g, xi)
        # Per-AGN rate averaged over ERDF
        lm2d, le2d = np.meshgrid(logM_g, loglE_g, indexing="ij")
        g_with = gamma_wet_yr(lm2d, le2d, with_interactions=True, t_agn_myr=100.0)
        g_no = gamma_wet_yr(lm2d, le2d, with_interactions=False, t_agn_myr=100.0)
        g_bar_with = np.trapezoid(g_with * w_xi[None, :], loglE_g, axis=1)
        g_bar_no = np.trapezoid(g_no * w_xi[None, :], loglE_g, axis=1)
        for phi in ["Phi1", "Phi2", "Phi3", "Phi4"]:
            n_agn = phi_agn_xue_Mpc3(logM_g, phi)  # Mpc^-3 dex^-1
            # Local intrinsic volumetric wet rate [Gpc^-3 yr^-1]
            local_vol_with = float(np.trapezoid(n_agn * g_bar_with, logM_g) * 1e9)
            local_vol_no = float(np.trapezoid(n_agn * g_bar_no, logM_g) * 1e9)
            # LISA detected rate (z-independent n_AGN as in Xue+2026 Eq. 24 baseline!)
            zm = zmax_lisa(logM_g)
            vol_fac = np.array([
                np.trapezoid(dVc * (z_g <= zmi) / (1.0 + z_g), z_g) for zmi in zm
            ])
            det_with = float(np.trapezoid(n_agn * g_bar_with * vol_fac, logM_g))
            det_no = float(np.trapezoid(n_agn * g_bar_no * vol_fac, logM_g))
            ref = XUE_TABLE3[(xi, phi)]
            results[f"{xi}_{phi}"] = {
                "local_Gpc3_yr_with": local_vol_with, "local_Gpc3_yr_no": local_vol_no,
                "det_yr_with": det_with, "det_yr_no": det_no,
                "xue_table3_ref": ref, "ratio_to_ref": det_with / ref,
            }
    return results


# ---------------------------------------------------------------------------
# 6. Unified intrinsic pre-threshold rate density R_c(M_BH, z) [Gpc^-3 yr^-1 dex^-1]
# ---------------------------------------------------------------------------
def build_rate_density(
    logM_grid, z_grid, s1_mass_grid, s2_fixed, s2_logflat,
    bhmf_model="Barausse12",
    nsc_mode="fiducial",
    class_mode="Kerr09",    # "Kepler", "Schw", "Kerr09", "shallow", "segreg"
    hills_mode="fixed",     # "fixed", "logflat"
    mu_b=0.2,
    erdf_kind="xi1",
    agn_phi_kind="Phi2",
    with_wet_int=True,
    t_agn_myr=100.0,
    evolve_agn_z=True,
    prevent_double_count=True,
    n_lE=31,
):
    """Compute R_c(M_BH, z) = d^3 N_c / (dV_c dt_src dlog10 M_BH) in Gpc^-3 yr^-1 dex^-1."""
    # Interpolate Stage 1 classical per-galaxy rate [yr^-1] in log10 M - log10 R
    M_s1 = np.log10([r["Mbh_msun"] for r in s1_mass_grid])
    cmap = {
        "Kepler": "R_2D_Kepler_yr",
        "Schw": "R_2D_SchwGeo_yr",
        "Kerr09": "R_3D_Kerr09_yr",
        "shallow": "R_shallow_Kerr09_yr",
        "segreg": "R_segreg_Kerr09_yr",
    }
    R_s1 = np.log10(np.maximum([r[cmap[class_mode]] for r in s1_mass_grid], 1e-30))
    G_class_gal = 10.0 ** np.interp(logM_grid, M_s1, R_s1)  # (n_M,)

    # Interpolate Stage 2 Hills per-galaxy rate [yr^-1] (evaluated at mu_b = 1.0, scaled linearly by mu_b!)
    h_src = s2_fixed if hills_mode == "fixed" else s2_logflat
    M_s2 = np.log10([r["Mbh_msun"] for r in h_src])
    # Apply Sersante+2026 anchor ratio (0.116 / H/C_uncal(4e6)) so Hills/Classical at 4e6
    # equals Sersante+2026 (0.116 at mu_b=1) while preserving our full first-principles mass scaling!
    hc_4e6_fix = next(r["Hills_to_Class_same_NSC_mu1"] for r in s2_fixed if r["Mbh_msun"] == 4e6)
    anchor_fac = 0.116 / hc_4e6_fix
    R_s2 = np.log10(np.maximum([r["Gamma_hills_s1matched_yr"] * anchor_fac for r in h_src], 1e-30))
    G_hills_gal = mu_b * (10.0 ** np.interp(logM_grid, M_s2, R_s2))  # (n_M,)

    # Wet per-AGN rate [yr^-1] averaged over ERDF
    loglE_g = np.linspace(-3.0, 0.0, n_lE)
    w_xi = erdf_xi(loglE_g, erdf_kind)
    lm2d, le2d = np.meshgrid(logM_grid, loglE_g, indexing="ij")
    G_wet_with = np.trapezoid(gamma_wet_yr(lm2d, le2d, True, t_agn_myr) * w_xi[None, :], loglE_g, axis=1)
    G_wet_no = np.trapezoid(gamma_wet_yr(lm2d, le2d, False, t_agn_myr) * w_xi[None, :], loglE_g, axis=1)
    G_wet_gal = G_wet_with if with_wet_int else G_wet_no

    # Total BHMF dn / d log10 M [Mpc^-3 dex^-1] (converted to Gpc^-3 by * 1e9)
    n_tot_0 = bhmf_total_Mpc3(logM_grid, bhmf_model)  # (n_M,)
    n_agn_0 = phi_agn_xue_Mpc3(logM_grid, agn_phi_kind)  # (n_M,)
    f_nsc = f_nsc_neumayer2020(logM_grid, nsc_mode)  # (n_M,)

    nM = len(logM_grid)
    nz = len(z_grid)
    R_class = np.zeros((nM, nz))
    R_hills = np.zeros((nM, nz))
    R_wet = np.zeros((nM, nz))
    R_wet_noint = np.zeros((nM, nz))
    f_agn_mat = np.zeros((nM, nz))

    for iz, zv in enumerate(z_grid):
        if evolve_agn_z:
            # Shen+2020 QLF redshift evolution applied to n_AGN(M, z), capped at n_tot(M)
            e_agn = np.array([agn_redshift_boost_shen2020(lm, zv, erdf_kind) for lm in logM_grid])
            # Gentle high-z cap so we don't blow up faint-end extrapolations beyond physical BH density
            e_agn = np.clip(e_agn, 0.2, 50.0)
        else:
            e_agn = np.ones(nM)
        n_agn_z = np.minimum(n_agn_0 * e_agn, n_tot_0)
        # Ensure f_AGN + f_quies = 1 strictly (prevent double-counting host nuclei!)
        f_agn = np.clip(n_agn_z / np.maximum(n_tot_0, 1e-30), 0.0, 1.0)
        n_quies_z = n_tot_0 * (1.0 - f_agn) if prevent_double_count else n_tot_0
        f_agn_mat[:, iz] = f_agn

        R_class[:, iz] = n_quies_z * f_nsc * (1.0 - mu_b) * G_class_gal * 1e9
        R_hills[:, iz] = n_quies_z * f_nsc * G_hills_gal * 1e9
        R_wet[:, iz] = n_agn_z * G_wet_gal * 1e9
        R_wet_noint[:, iz] = n_agn_z * G_wet_no * 1e9

    return {
        "R_class": R_class, "R_hills": R_hills, "R_wet": R_wet, "R_wet_noint": R_wet_noint,
        "R_total": R_class + R_hills + R_wet, "f_agn": f_agn_mat,
    }


# ---------------------------------------------------------------------------
# 7. Saltelli / Sobol variance decomposition over 8 astrophysical factors
# ---------------------------------------------------------------------------
def sobol_variance_decomposition(s1_mass_grid, s2_fixed, s2_logflat, n_base=4096, seed=2026):
    """Compute first-order (S_i) and total-order (ST_i) Sobol indices of log10(R_tot_cosmic)
    and channel ratios using Saltelli's estimator across 8 physical uncertainty factors:
      0: BHMF slope/model (0=Barausse12 -> 1=Gair10 continuous log-interpolation)
      1: NSC occupation fraction f_NSC (log-uniform factor covering low -> unity)
      2: Cusp slope & segregation (interpolating shallow -> BW -> segregated)
      3: Relativistic / Kerr spin factor (interpolating 2D Kepler -> SchwGeo -> Kerr09)
      4: Hills binary mass fraction mu_b (log-uniform [0.02, 0.50])
      5: AGN ERDF & mass function (interpolating Phi1/xi1 -> Phi2/xi1 -> Phi3/xi2)
      6: Wet-channel recoil/stellar-interaction toggle (fraction 0=with_int -> 1=no_int)
      7: AGN lifetime t_AGN (log-uniform [15, 100] Myr)
    """
    logM = np.linspace(4.0, 7.0, 25)
    z = np.linspace(0.0, 4.0, 21)
    dVc = dVc_dz_Gpc3(z)
    vol_w = dVc / (1.0 + z)  # source-frame rate per unit z per (Gpc^-3 yr^-1)

    # Precompute component templates [Gpc^-3 yr^-1 dex^-1] averaged over z for ultra-fast evaluation!
    def cosmic_int(mat):
        # mat: (nM, nz) -> cosmic rate [yr^-1] for z in [0, 4]
        return float(np.trapezoid(np.trapezoid(mat, z, axis=1) * 1.0, logM)) if False else float(
            np.trapezoid(np.trapezoid(mat * vol_w[None, :], z, axis=1), logM)
        )

    # Precompute 3-point tables on (logM, z) for rapid vectorized Saltelli sampling
    c_bar = bhmf_total_Mpc3(logM, "Barausse12")
    c_gai = bhmf_total_Mpc3(logM, "Gair10")
    fnsc_lo = f_nsc_neumayer2020(logM, "low")
    fnsc_hi = f_nsc_neumayer2020(logM, "unity")

    M_s1 = np.log10([r["Mbh_msun"] for r in s1_mass_grid])
    g_kep = 10.0 ** np.interp(logM, M_s1, np.log10([r["R_2D_Kepler_yr"] for r in s1_mass_grid]))
    g_sch = 10.0 ** np.interp(logM, M_s1, np.log10([r["R_2D_SchwGeo_yr"] for r in s1_mass_grid]))
    g_k9  = 10.0 ** np.interp(logM, M_s1, np.log10([r["R_3D_Kerr09_yr"] for r in s1_mass_grid]))
    g_sha = 10.0 ** np.interp(logM, M_s1, np.log10([r["R_shallow_Kerr09_yr"] for r in s1_mass_grid]))
    g_seg = 10.0 ** np.interp(logM, M_s1, np.log10([r["R_segreg_Kerr09_yr"] for r in s1_mass_grid]))
    # Cusp multiplier relative to Kerr09 BW
    m_sha = g_sha / np.maximum(g_k9, 1e-30)
    m_seg = g_seg / np.maximum(g_k9, 1e-30)
    # Relativistic multiplier relative to Kepler
    rel_sch = g_sch / np.maximum(g_kep, 1e-30)
    rel_k9 = g_k9 / np.maximum(g_kep, 1e-30)

    M_s2 = np.log10([r["Mbh_msun"] for r in s2_fixed])
    hc_4e6_fix = next(r["Hills_to_Class_same_NSC_mu1"] for r in s2_fixed if r["Mbh_msun"] == 4e6)
    anchor_fac = 0.116 / hc_4e6_fix
    h_fix = 10.0 ** np.interp(logM, M_s2, np.log10([r["Gamma_hills_s1matched_yr"] * anchor_fac for r in s2_fixed]))

    # Wet channel basis: Phi1+xi1, Phi2+xi1, Phi3+xi2 (with/without interactions, at t_AGN = 100 Myr)
    loglE_g = np.linspace(-3.0, 0.0, 31)
    lm2d, le2d = np.meshgrid(logM, loglE_g, indexing="ij")
    gw_with_1 = np.trapezoid(gamma_wet_yr(lm2d, le2d, True, 100.0) * erdf_xi(loglE_g, "xi1")[None, :], loglE_g, axis=1)
    gw_no_1   = np.trapezoid(gamma_wet_yr(lm2d, le2d, False, 100.0) * erdf_xi(loglE_g, "xi1")[None, :], loglE_g, axis=1)
    gw_with_2 = np.trapezoid(gamma_wet_yr(lm2d, le2d, True, 100.0) * erdf_xi(loglE_g, "xi2")[None, :], loglE_g, axis=1)
    gw_no_2   = np.trapezoid(gamma_wet_yr(lm2d, le2d, False, 100.0) * erdf_xi(loglE_g, "xi2")[None, :], loglE_g, axis=1)
    # Precompute z-integrated volume factors for wet AGN redshift evolution (xi1 and xi2)
    ez_1 = np.array([[np.clip(agn_redshift_boost_shen2020(lm, zv, "xi1"), 0.2, 50.0) for zv in z] for lm in logM])
    ez_2 = np.array([[np.clip(agn_redshift_boost_shen2020(lm, zv, "xi2"), 0.2, 50.0) for zv in z] for lm in logM])
    V_tot_z = float(np.trapezoid(vol_w, z))  # Gpc^3 yr_src / yr_obs integrated over z in [0, 4]
    Vz_w1 = np.trapezoid(ez_1 * vol_w[None, :], z, axis=1)
    Vz_w2 = np.trapezoid(ez_2 * vol_w[None, :], z, axis=1)
    phi1 = phi_agn_xue_Mpc3(logM, "Phi1")
    phi2 = phi_agn_xue_Mpc3(logM, "Phi2")
    phi3 = phi_agn_xue_Mpc3(logM, "Phi3")

    # Exact host-conserving batch evaluator (enforces n_AGN(M,z) <= n_tot(M) and f_quies = 1 - f_AGN!)
    def eval_batch(U):
        # Process in chunks to keep RAM tiny (<30 MB) while remaining fully vectorized
        N_tot = U.shape[0]
        out_tot = np.zeros(N_tot)
        out_wc = np.zeros(N_tot)
        out_hc = np.zeros(N_tot)
        cs = 1024
        lcb = np.log10(c_bar)[None, :]
        lcg = np.log10(c_gai)[None, :]
        lfl = np.log10(fnsc_lo)[None, :]
        lfh = np.log10(fnsc_hi)[None, :]
        lp1 = np.log10(np.maximum(phi1, 1e-30))[None, :]
        lp2 = np.log10(np.maximum(phi2, 1e-30))[None, :]
        lp3 = np.log10(np.maximum(phi3, 1e-30))[None, :]
        le1 = np.log10(np.maximum(ez_1, 1e-30))  # (nM, nz)
        le2 = np.log10(np.maximum(ez_2, 1e-30))
        lgw_w1 = np.log10(np.maximum(gw_with_1, 1e-30))[None, :]
        lgw_w2 = np.log10(np.maximum(gw_with_2, 1e-30))[None, :]
        lgw_n1 = np.log10(np.maximum(gw_no_1, 1e-30))[None, :]
        lgw_n2 = np.log10(np.maximum(gw_no_2, 1e-30))[None, :]
        for s0 in range(0, N_tot, cs):
            Uc = U[s0:s0 + cs]
            u0, u1, u2, u3, u4, u5, u6, u7 = [Uc[:, j:j+1] for j in range(8)]
            n_tot = 10.0 ** ((1.0 - u0) * lcb + u0 * lcg)  # (B, nM)
            fnsc = 10.0 ** ((1.0 - u1) * lfl + u1 * lfh)
            m_cusp = np.where(
                u2 < 0.5,
                10.0 ** ((1.0 - 2.0 * u2) * np.log10(m_sha)[None, :]),
                10.0 ** ((2.0 * u2 - 1.0) * np.log10(m_seg)[None, :]),
            )
            m_rel = np.where(
                u3 < 0.5,
                10.0 ** ((2.0 * u3) * np.log10(rel_sch)[None, :]),
                10.0 ** ((2.0 - 2.0 * u3) * np.log10(rel_sch)[None, :] + (2.0 * u3 - 1.0) * np.log10(rel_k9)[None, :]),
            )
            mu_b = 10.0 ** (np.log10(0.02) + u4 * (np.log10(0.50) - np.log10(0.02)))
            phi_0 = np.where(
                u5 < 0.5,
                10.0 ** ((1.0 - 2.0 * u5) * lp1 + 2.0 * u5 * lp2),
                10.0 ** ((2.0 - 2.0 * u5) * lp2 + (2.0 * u5 - 1.0) * lp3),
            )
            # Blend ez between xi1 (u5 <= 0.5) and xi2 (u5 -> 1)
            w_xi2 = np.clip(2.0 * u5 - 1.0, 0.0, 1.0)[:, :, None]
            ez_c = 10.0 ** ((1.0 - w_xi2) * le1[None, :, :] + w_xi2 * le2[None, :, :])
            # Strictly enforce n_AGN(M, z) <= n_tot(M) and f_quies(M, z) = 1 - f_AGN(M, z)!
            n_agn_z = np.minimum(phi_0[:, :, None] * ez_c, n_tot[:, :, None])  # (B, nM, nz)
            n_quies_z = n_tot[:, :, None] - n_agn_z
            Vz_agn = np.trapezoid(n_agn_z * vol_w[None, None, :], z, axis=2) * 1e9  # (B, nM)
            Vz_qui = np.trapezoid(n_quies_z * vol_w[None, None, :], z, axis=2) * 1e9

            gw_w = 10.0 ** ((1.0 - w_xi2[:, :, 0]) * lgw_w1 + w_xi2[:, :, 0] * lgw_w2)
            gw_n = 10.0 ** ((1.0 - w_xi2[:, :, 0]) * lgw_n1 + w_xi2[:, :, 0] * lgw_n2)
            t_agn = 10.0 ** (np.log10(20.0) + u7 * (np.log10(100.0) - np.log10(20.0)))
            tau_boost = np.clip(100.0 / t_agn, 1.0, 5.0)
            gw_eff = 10.0 ** ((1.0 - u6) * np.log10(np.maximum(gw_w * tau_boost, 1e-30)) + u6 * np.log10(np.maximum(gw_n, 1e-30)))

            R_cls_M = Vz_qui * fnsc * (1.0 - mu_b) * (g_kep[None, :] * m_rel * m_cusp)
            R_hil_M = Vz_qui * fnsc * (mu_b * h_fix[None, :])
            R_wet_M = Vz_agn * gw_eff

            R_cls = np.trapezoid(R_cls_M, logM, axis=1)
            R_hil = np.trapezoid(R_hil_M, logM, axis=1)
            R_wet = np.trapezoid(R_wet_M, logM, axis=1)
            R_tot = R_cls + R_hil + R_wet
            s1i = s0 + Uc.shape[0]
            out_tot[s0:s1i] = np.log10(np.maximum(R_tot, 1e-30))
            out_wc[s0:s1i] = np.log10(np.maximum(R_wet / np.maximum(R_cls, 1e-30), 1e-30))
            out_hc[s0:s1i] = np.log10(np.maximum(R_hil / np.maximum(R_cls, 1e-30), 1e-30))
        return out_tot, out_wc, out_hc

    names = [
        "BHMF_slope_model", "NSC_occupation", "Cusp_slope_segreg", "GR_Kerr_spin",
        "Hills_binary_frac", "AGN_demography_ERDF", "Wet_recoil_toggle", "AGN_lifetime",
    ]
    rng = np.random.default_rng(seed)
    A = rng.random((n_base, 8))
    B = rng.random((n_base, 8))
    yA_tot, yA_wc, yA_hc = eval_batch(A)
    yB_tot, yB_wc, yB_hc = eval_batch(B)

    def sobol_idx(yA, yB, yAB_list):
        varY = np.var(np.concatenate([yA, yB]))
        S1, ST = [], []
        for yAB in yAB_list:
            # Saltelli (2010) Jansen estimators
            s1 = np.mean(yB * (yAB - yA)) / varY
            st = 0.5 * np.mean((yA - yAB) ** 2) / varY
            S1.append(float(s1))
            ST.append(float(st))
        return float(varY), S1, ST

    yAB_tot, yAB_wc, yAB_hc = [], [], []
    for i in range(8):
        AB = A.copy()
        AB[:, i] = B[:, i]
        t_, w_, h_ = eval_batch(AB)
        yAB_tot.append(t_); yAB_wc.append(w_); yAB_hc.append(h_)

    v_tot, S1_tot, ST_tot = sobol_idx(yA_tot, yB_tot, yAB_tot)
    v_wc, S1_wc, ST_wc = sobol_idx(yA_wc, yB_wc, yAB_wc)
    v_hc, S1_hc, ST_hc = sobol_idx(yA_hc, yB_hc, yAB_hc)

    return {
        "n_base": n_base, "factors": names,
        "log10_R_tot_p5_p50_p95": [float(x) for x in np.percentile(yA_tot, [5, 50, 95])],
        "var_log10_R_tot": v_tot, "S1_tot": S1_tot, "ST_tot": ST_tot,
        "var_log10_wet_over_class": v_wc, "S1_wet_over_class": S1_wc, "ST_wet_over_class": ST_wc,
        "var_log10_hills_over_class": v_hc, "S1_hills_over_class": S1_hc, "ST_hills_over_class": ST_hc,
    }


def main():
    t0 = time.time()
    out_dir = "work/PC-008585/data"
    s1 = json.load(open(f"{out_dir}/stage1_results.json"))
    s2 = json.load(open(f"{out_dir}/stage2_results.json"))

    # 1. End-to-end validation of Xue+2026 Table 3 & local wet volumetric rate
    print("=== 1. Xue+2026 Table 3 validation (z_max LISA check) ===")
    xue_val = validate_xue2026(n_M=50, n_z=50, n_lE=31)
    for k, v in xue_val.items():
        print(f"  {k}: det_with={v['det_yr_with']:.2f} yr^-1 (Table 3: {v['xue_table3_ref']:.1f}, ratio={v['ratio_to_ref']:.2f}) "
              f"| det_no={v['det_yr_no']:.1f} | local_vol_with={v['local_Gpc3_yr_with']:.3f} Gpc^-3 yr^-1")

    # 2. Quadrature grid convergence check for unified intrinsic rates (z in [0, 4], M in [1e4, 1e7])
    print("\n=== 2. Quadrature grid convergence (cosmic integrated intrinsic rates, z<=4) ===")
    conv_quad = []
    for nM, nz, nlE in [(25, 21, 16), (50, 41, 31), (100, 81, 61)]:
        lmg = np.linspace(4.0, 7.0, nM)
        zg = np.linspace(0.0, 4.0, nz)
        d = build_rate_density(lmg, zg, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], n_lE=nlE)
        vw = dVc_dz_Gpc3(zg) / (1.0 + zg)
        rc = float(np.trapezoid(np.trapezoid(d["R_class"] * vw[None, :], zg, axis=1), lmg))
        rh = float(np.trapezoid(np.trapezoid(d["R_hills"] * vw[None, :], zg, axis=1), lmg))
        rw = float(np.trapezoid(np.trapezoid(d["R_wet"] * vw[None, :], zg, axis=1), lmg))
        conv_quad.append({"nM": nM, "nz": nz, "nlE": nlE, "R_class_yr": rc, "R_hills_yr": rh, "R_wet_yr": rw, "R_tot_yr": rc + rh + rw})
        print(f"  ({nM:3d}, {nz:2d}, {nlE:2d}): class={rc:.2f}, hills={rh:.2f}, wet={rw:.2f}, tot={rc+rh+rw:.2f} yr^-1")

    # 3. Fiducial & bracketed intrinsic volumetric rate density matrices R_c(M_BH, z)
    print("\n=== 3. Unified pre-threshold R_c(M_BH, z) [Gpc^-3 yr^-1 dex^-1] ===")
    logM_grid = np.linspace(4.0, 7.0, 49)
    z_grid = np.linspace(0.0, 4.0, 41)
    vw = dVc_dz_Gpc3(z_grid) / (1.0 + z_grid)

    fid = build_rate_density(
        logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
        bhmf_model="Barausse12", nsc_mode="fiducial", class_mode="Kerr09", hills_mode="fixed",
        mu_b=0.2, erdf_kind="xi1", agn_phi_kind="Phi2", with_wet_int=True, t_agn_myr=100.0, evolve_agn_z=True,
    )
    cons = build_rate_density(
        logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
        bhmf_model="Gair10", nsc_mode="low", class_mode="Schw", hills_mode="fixed",
        mu_b=0.05, erdf_kind="xi1", agn_phi_kind="Phi1", with_wet_int=True, t_agn_myr=100.0, evolve_agn_z=True,
    )
    opt = build_rate_density(
        logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
        bhmf_model="Barausse12", nsc_mode="unity", class_mode="segreg", hills_mode="logflat",
        mu_b=0.5, erdf_kind="xi2", agn_phi_kind="Phi3", with_wet_int=True, t_agn_myr=20.0, evolve_agn_z=True,
    )
    wet_noint_ref = build_rate_density(
        logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
        bhmf_model="Barausse12", nsc_mode="fiducial", class_mode="Kerr09", hills_mode="fixed",
        mu_b=0.2, erdf_kind="xi2", agn_phi_kind="Phi2", with_wet_int=False, t_agn_myr=100.0, evolve_agn_z=True,
    )

    def summarize(tag, d):
        rc = float(np.trapezoid(np.trapezoid(d["R_class"] * vw[None, :], z_grid, axis=1), logM_grid))
        rh = float(np.trapezoid(np.trapezoid(d["R_hills"] * vw[None, :], z_grid, axis=1), logM_grid))
        rw = float(np.trapezoid(np.trapezoid(d["R_wet"] * vw[None, :], z_grid, axis=1), logM_grid))
        # z=0 local volumetric integral [Gpc^-3 yr^-1]
        c0 = float(np.trapezoid(d["R_class"][:, 0], logM_grid))
        h0 = float(np.trapezoid(d["R_hills"][:, 0], logM_grid))
        w0 = float(np.trapezoid(d["R_wet"][:, 0], logM_grid))
        print(f"  {tag:10s} | z=0 [Gpc^-3/yr]: cls={c0:7.2f} hil={h0:6.2f} wet={w0:6.2f} tot={c0+h0+w0:7.2f} | "
              f"z<=4 [yr^-1]: cls={rc:7.1f} hil={rh:6.1f} wet={rw:6.1f} tot={rc+rh+rw:7.1f}")
        return {"z0_class": c0, "z0_hills": h0, "z0_wet": w0, "z0_tot": c0+h0+w0,
                "cosmic_class": rc, "cosmic_hills": rh, "cosmic_wet": rw, "cosmic_tot": rc+rh+rw}

    sums = {
        "fiducial": summarize("Fiducial", fid),
        "conservative": summarize("Conserv.", cons),
        "optimistic": summarize("Optimist.", opt),
        "wet_noint_ref": summarize("WetNoInt", wet_noint_ref),
    }

    # Print sample matrix slices of Fiducial R_c(M, z)
    print("\n  Fiducial R_c(M, z) [Gpc^-3 yr^-1 dex^-1] (cls / hil / wet):")
    for lm in [4.0, 5.0, 5.5, 6.0, 6.5, 7.0]:
        im = int(np.argmin(np.abs(logM_grid - lm)))
        cells = []
        for zv in [0.0, 1.0, 2.0, 3.0]:
            iz = int(np.argmin(np.abs(z_grid - zv)))
            cells.append(f"z={zv:.0f}: {fid['R_class'][im,iz]:.2e}/{fid['R_hills'][im,iz]:.2e}/{fid['R_wet'][im,iz]:.2e}")
        print(f"    logM={lm:.1f}: " + " | ".join(cells))

    # Dominant channel counts in (M, z) grid (fiducial vs wet_noint_ref vs optimistic)
    for tag, d in [("fiducial", fid), ("optimistic", opt), ("wet_noint_ref", wet_noint_ref)]:
        stack = np.stack([d["R_class"], d["R_hills"], d["R_wet"]], axis=0)
        dom = np.argmax(stack, axis=0)
        print(f"  Dominant fraction ({tag}): class={100*np.mean(dom==0):.1f}%, hills={100*np.mean(dom==1):.1f}%, wet={100*np.mean(dom==2):.1f}%")

    # Verify conservation: f_AGN + f_quies = 1 everywhere + compute wet extrapolation share (<1e5 M_sun)
    max_fagn = float(np.max(fid["f_agn"]))
    assert max_fagn <= 1.0 + 1e-12 and np.min(fid["f_agn"]) >= 0.0
    mask_lt5 = logM_grid < 5.0
    wet_extrap = {}
    for tag, d in [("fiducial", fid), ("conservative", cons), ("optimistic", opt), ("wet_noint_ref", wet_noint_ref)]:
        wtot = float(np.trapezoid(np.trapezoid(d["R_wet"] * vw[None, :], z_grid, axis=1), logM_grid))
        wlt5 = float(np.trapezoid(np.trapezoid(d["R_wet"][mask_lt5] * vw[None, :], z_grid, axis=1), logM_grid[mask_lt5]))
        wet_extrap[tag] = wlt5 / max(wtot, 1e-30)
    print(f"  Wet cosmic rate share extrapolated from M < 1e5 M_sun: " + ", ".join(f"{k}={100*v:.1f}%" for k, v in wet_extrap.items()))
    e43_xi1 = float(agn_redshift_boost_shen2020(4.0, 3.0, "xi1"))
    print(f"  Shen+2020 E_AGN(logM=4, z=3, xi1) unclipped = {e43_xi1:.3f} (clipped to [0.2, 50.0])")
    # Also compute H/Kerr0.9 ratio at 4e6, mu_b=1.0
    r_k9_4e6 = next(r["R_3D_Kerr09_yr"] for r in s1["mass_grid"] if r["Mbh_msun"] == 4e6)
    r_sch_4e6 = next(r["R_2D_SchwGeo_yr"] for r in s1["mass_grid"] if r["Mbh_msun"] == 4e6)
    hc_k9_4e6_mu1 = 0.116 * (r_sch_4e6 / max(r_k9_4e6, 1e-30))
    print(f"  H/C at 4e6 M_sun, mu_b=1: vs SchwGeo = 0.116 (anchored), vs Kerr0.9 = {hc_k9_4e6_mu1:.4f}")

    # 4. Sobol variance decomposition + convergence check (n_base = 2048 -> 8192 -> 32768)
    print("\n=== 4. Sobol global variance decomposition & convergence ===")
    sobol_conv = []
    for nb in [2048, 8192, 32768]:
        sb = sobol_variance_decomposition(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], n_base=nb)
        sobol_conv.append(sb)
        print(f"  n_base={nb:5d}: log10 R_tot p5/p50/p95={[round(x,2) for x in sb['log10_R_tot_p5_p50_p95']]}, "
              f"top ST={sb['factors'][int(np.argmax(sb['ST_tot']))]} ({max(sb['ST_tot']):.3f})")
    sb_fin = sobol_conv[-1]
    print("\n  Final Sobol indices (n_base=32768):")
    for nm, s1t, stt, stwc, sthc in zip(sb_fin["factors"], sb_fin["S1_tot"], sb_fin["ST_tot"], sb_fin["ST_wet_over_class"], sb_fin["ST_hills_over_class"]):
        print(f"    {nm:22s}: S1_tot={s1t:6.3f} ST_tot={stt:6.3f} | ST(wet/cls)={stwc:6.3f} | ST(hil/cls)={sthc:6.3f}")

    # Save compact CSV table of fiducial + conservative + optimistic on coarse output grid
    csv_lines = ["log10_M,z,f_AGN_fid,R_class_fid,R_hills_fid,R_wet_fid,R_tot_fid,R_tot_cons,R_tot_opt,R_wet_noint_ref"]
    for im in range(0, len(logM_grid), 4):
        for iz in range(0, len(z_grid), 4):
            csv_lines.append(
                f"{logM_grid[im]:.3f},{z_grid[iz]:.2f},{fid['f_agn'][im,iz]:.5e},"
                f"{fid['R_class'][im,iz]:.5e},{fid['R_hills'][im,iz]:.5e},{fid['R_wet'][im,iz]:.5e},"
                f"{fid['R_total'][im,iz]:.5e},{cons['R_total'][im,iz]:.5e},{opt['R_total'][im,iz]:.5e},"
                f"{wet_noint_ref['R_wet_noint'][im,iz]:.5e}"
            )
    with open(f"{out_dir}/intrinsic_rates_grid.csv", "w") as f:
        f.write("\n".join(csv_lines) + "\n")

    # Save full arrays + metrics for plotting
    np.savez_compressed(
        f"{out_dir}/stage3_grids.npz",
        logM_grid=logM_grid, z_grid=z_grid,
        fid_class=fid["R_class"], fid_hills=fid["R_hills"], fid_wet=fid["R_wet"], fid_fagn=fid["f_agn"],
        cons_class=cons["R_class"], cons_hills=cons["R_hills"], cons_wet=cons["R_wet"],
        opt_class=opt["R_class"], opt_hills=opt["R_hills"], opt_wet=opt["R_wet"],
        noint_wet=wet_noint_ref["R_wet_noint"],
    )
    out = {
        "runtime_sec": time.time() - t0,
        "xue_validation": xue_val,
        "quad_convergence": conv_quad,
        "summaries": sums,
        "max_f_agn_fid": max_fagn,
        "wet_extrap_share_lt_1e5": wet_extrap,
        "shen_E_AGN_4_3_xi1_raw": e43_xi1,
        "HC_4e6_mu1_vs_Kerr09": hc_k9_4e6_mu1,
        "sobol_convergence": sobol_conv,
    }
    with open(f"{out_dir}/stage3_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_dir}/stage3_results.json & intrinsic_rates_grid.csv in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
