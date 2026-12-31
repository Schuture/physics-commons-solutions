"""Stage 3: Unified pre-threshold intrinsic volumetric EMRI rate density R_c(M_BH, z)
across classical relaxation, Hills BBH disruption, and recoil-regulated wet AGN disks,
with direct Xue+2026 local-rate audit, linear-vs-log Table 2 interpolation sensitivity,
Hills extrapolation sensitivity, dominant-channel phase diagram, Sobol global variance
decomposition, and quadrature/MC convergence checks.

All rates are reported in Gpc^-3 yr^-1 dex^-1 (per comoving volume, per source-frame year,
per log10 M_BH), BEFORE any detector threshold, over M_BH in [1e4, 1e7] M_sun, z in [0, 4].
"""

import json
import os
import time
import numpy as np
from scipy.interpolate import RegularGridInterpolator, RectBivariateSpline

from constants import (
    dVc_dz_Gpc3, luminosity_distance_Gpc, E_z, L_SUN, M_SUN, G_CGS, C_CGS,
)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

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

# Build BOTH linear-in-rate (matching Xue+26 Fig. 2's direct RegularGridInterpolator call)
# and log10-rate interpolators over (log10 M, log10 l_E)
_interp_wet_with_lin = RegularGridInterpolator(
    (XUE_LOG_M, XUE_LOG_LE), XUE_TABLE2_WITH_INT,
    method="linear", bounds_error=False, fill_value=None,
)
_interp_wet_no_lin = RegularGridInterpolator(
    (XUE_LOG_M, XUE_LOG_LE), XUE_TABLE2_NO_INT,
    method="linear", bounds_error=False, fill_value=None,
)
_interp_wet_with_log = RegularGridInterpolator(
    (XUE_LOG_M, XUE_LOG_LE), np.log10(np.maximum(XUE_TABLE2_WITH_INT, 1e-3)),
    method="linear", bounds_error=False, fill_value=None,
)
_interp_wet_no_log = RegularGridInterpolator(
    (XUE_LOG_M, XUE_LOG_LE), np.log10(np.maximum(XUE_TABLE2_NO_INT, 1e-3)),
    method="linear", bounds_error=False, fill_value=None,
)


def gamma_wet_yr(logM, loglE, with_interactions=True, t_agn_myr=100.0, interp_mode="linear"):
    """Per-AGN EMRI formation rate [yr^-1] from Xue+2026 Table 2.

    interp_mode:
      - "linear" (default): linear interpolation in rate Gamma_EMRI over (log10 M, log10 l_E),
        matching Xue+2026 Fig. 2 caption's direct RegularGridInterpolator usage.
      - "log10": linear interpolation in log10(Gamma_EMRI) (kept for explicit sensitivity).

    Note: Table 2 reports time-averaged rate over t_AGN = 100 Myr (Eq. 23).
    For shorter t_AGN < 100 Myr under with_interactions=True, we include an explicit
    phenomenological burst factor clip(100 / t_AGN, 1, 5) (so t_AGN = 20 Myr multiplies
    rates by 5x relative to Xue+2026's 100 Myr baseline).
    """
    lm_c = np.clip(logM, 5.0, 7.0)
    le_c = np.clip(loglE, -3.0, 0.0)
    pts = np.stack(np.broadcast_arrays(lm_c, le_c), axis=-1)
    if interp_mode == "linear":
        fn = _interp_wet_with_lin if with_interactions else _interp_wet_no_lin
        rate_gyr = np.maximum(0.0, fn(pts))
    elif interp_mode == "log10":
        fn = _interp_wet_with_log if with_interactions else _interp_wet_no_log
        rate_gyr = 10.0 ** fn(pts)
    else:
        raise ValueError(f"Unknown interp_mode: {interp_mode}")
    # Below 10^5 M_sun (down to 10^4 M_sun), taper with M^0.5 (flagged as extrapolation zone)
    lm_arr = np.asarray(logM, dtype=float)
    extrap = np.where(lm_arr < 5.0, 10.0 ** (0.5 * (lm_arr - 5.0)), 1.0)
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
    by integrating Shen et al. (2020) Table 4 Global Fit A bolometric QLF at L_bol = l_E * L_Edd(M)."""
    loglE_grid = np.linspace(-3.0, 0.0, 61)
    w_xi = erdf_xi(loglE_grid, erdf_kind)
    logL_grid = np.log10(1.26e38) + float(logM) + loglE_grid
    phi_0 = np.trapezoid(shen2020_phi_bol(logL_grid, 0.0, "A") * w_xi, loglE_grid)
    phi_z = np.trapezoid(shen2020_phi_bol(logL_grid, float(z), "A") * w_xi, loglE_grid)
    return float(phi_z / max(phi_0, 1e-30))


# ---------------------------------------------------------------------------
# 4. NSC occupation fraction anchored to Neumayer et al. (2020) [2001.03626]
# ---------------------------------------------------------------------------
def f_nsc_neumayer2020(logM, mode="fiducial"):
    """NSC occupation fraction f_NSC(M_BH) mapped via M_BH - M_star (M_BH ~ 1e-3 M_star)."""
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
# 5. Direct local-rate audit & Table 3 consistency check against Xue+2026
# ---------------------------------------------------------------------------
def audit_xue2026_local_rates():
    """Direct audit of local volumetric wet rates [Gpc^-3 yr^-1] from Xue+2026 Table 2 + Eqs. (17)-(22),
    comparing directly against Xue+2026 Sec. III.3's stated 0.025-0.39 Gpc^-3 yr^-1 for lognormal ERDF xi2,
    verifying Xue+2026 Fig. 2's dlog10(M) integration convention, and computing the strict piecewise-maximum
    ceiling of Table 2 on [1e5, 1e7] M_sun x [1e-3, 1]."""
    le = np.linspace(-3.0, 0.0, 301)
    w1 = erdf_xi(le, "xi1")
    w2 = erdf_xi(le, "xi2")
    phis = ["Phi1", "Phi2", "Phi3", "Phi4"]

    def integrate_scheme(lm_lo, lm_hi, interp_kind, xi_kind):
        lm = np.linspace(lm_lo, lm_hi, 201)
        w = w1 if xi_kind == "xi1" else w2
        lm_q = np.clip(lm, 5.0, 7.0)
        lm2, le2 = np.meshgrid(lm_q, le, indexing="ij")
        if interp_kind == "log10":
            G = 10.0 ** _interp_wet_with_log(np.stack([lm2, le2], axis=-1))
        elif interp_kind == "linear":
            G = np.maximum(0.0, _interp_wet_with_lin(np.stack([lm2, le2], axis=-1)))
        elif interp_kind == "cubic":
            spl = RectBivariateSpline(XUE_LOG_M, XUE_LOG_LE, XUE_TABLE2_WITH_INT, kx=3, ky=3)
            G = np.maximum(0.0, spl(lm_q, le))
        elif interp_kind == "linear_M_lE":
            fn = RegularGridInterpolator((10.0**XUE_LOG_M, 10.0**XUE_LOG_LE), XUE_TABLE2_WITH_INT, method="linear")
            G = np.maximum(0.0, fn(np.stack([10.0**lm2, 10.0**le2], axis=-1)))
        else:
            raise ValueError(interp_kind)
        gbar = np.trapezoid(G * w[None, :], le, axis=1)  # Gyr^-1 (and Mpc^-3 * Gyr^-1 = Gpc^-3 yr^-1)
        out = {p: float(np.trapezoid(phi_agn_xue_Mpc3(lm, p) * gbar, lm)) for p in phis}
        out["min"] = min(out[p] for p in phis)
        out["max"] = max(out[p] for p in phis)
        return out

    # Discrete 4-bin l_E weights on [-3, -2.5, -1.5, -0.5, 0] (matching Xue+26 Fig. 2 top panel)
    edges_le = [-3.0, -2.5, -1.5, -0.5, 0.0]
    w2_disc = np.array([np.trapezoid(w2[(le >= edges_le[j]) & (le <= edges_le[j+1])],
                                     le[(le >= edges_le[j]) & (le <= edges_le[j+1])]) for j in range(4)])
    w2_disc /= w2_disc.sum()
    w1_disc = np.array([np.trapezoid(w1[(le >= edges_le[j]) & (le <= edges_le[j+1])],
                                     le[(le >= edges_le[j]) & (le <= edges_le[j+1])]) for j in range(4)])
    w1_disc /= w1_disc.sum()

    def discrete_bins(edges_m, w_d):
        g_m = XUE_TABLE2_WITH_INT @ w_d
        out = {}
        for p in phis:
            tot = 0.0
            for i in range(5):
                grid_m = np.linspace(edges_m[i], edges_m[i+1], 101)
                tot += float(np.trapezoid(phi_agn_xue_Mpc3(grid_m, p), grid_m)) * float(g_m[i])
            out[p] = tot
        out["min"] = min(out[p] for p in phis)
        out["max"] = max(out[p] for p in phis)
        return out

    # Strict piecewise-maximum upper bounds on Table 2 over [5, 7] x [-3, 0]:
    # (a) l_E-cell max (replacing Gamma on each log10(l_E) cell by max of its two Table 2 endpoints)
    T_cell_max = np.maximum(XUE_TABLE2_WITH_INT[:, :-1], XUE_TABLE2_WITH_INT[:, 1:])
    w2_int = np.array([np.trapezoid(w2[(le >= a) & (le <= b)], le[(le >= a) & (le <= b)])
                       for a, b in [(-3.0, -2.0), (-2.0, -1.0), (-1.0, 0.0)]])
    g_upper_5 = T_cell_max @ w2_int
    edges_57 = [5.0, 5.25, 5.75, 6.25, 6.75, 7.0]
    upper_57 = {}
    for p in phis:
        tot = 0.0
        for i in range(5):
            gm = np.linspace(edges_57[i], edges_57[i+1], 101)
            tot += float(np.trapezoid(phi_agn_xue_Mpc3(gm, p), gm)) * float(g_upper_5[i])
        upper_57[p] = tot
    upper_57["min"] = min(upper_57[p] for p in phis)
    upper_57["max"] = max(upper_57[p] for p in phis)

    # (b) Strict 2D 4-corner cell maximum over every [M_i, M_{i+1}] x [l_j, l_{j+1}] cell on [5, 7] x [-3, 0]
    T_2d_max = np.maximum(T_cell_max[:-1, :], T_cell_max[1:, :])
    g_2d_max = T_2d_max @ w2_int
    upper_2d_57 = {}
    for p in phis:
        tot = 0.0
        for i in range(4):
            gm = np.linspace(XUE_LOG_M[i], XUE_LOG_M[i+1], 101)
            tot += float(np.trapezoid(phi_agn_xue_Mpc3(gm, p), gm)) * float(g_2d_max[i])
        upper_2d_57[p] = tot
    upper_2d_57["min"] = min(upper_2d_57[p] for p in phis)
    upper_2d_57["max"] = max(upper_2d_57[p] for p in phis)

    # (c) M-cell max with linear-in-log10(l_E) interpolation (isolates M vs l_E sensitivity)
    w2_le_lin = np.zeros(4)
    for j in range(3):
        m_le = (le >= -3.0 + j) & (le <= -2.0 + j)
        u_le = le[m_le] - (-3.0 + j)
        w2_le_lin[j] += np.trapezoid((1.0 - u_le) * w2[m_le], le[m_le])
        w2_le_lin[j+1] += np.trapezoid(u_le * w2[m_le], le[m_le])
    g_lin_le = XUE_TABLE2_WITH_INT @ w2_le_lin
    g_Mmax_lin_le = np.maximum(g_lin_le[:-1], g_lin_le[1:])
    mmax_lin_le_57 = {}
    for p in phis:
        tot = 0.0
        for i in range(4):
            gm = np.linspace(XUE_LOG_M[i], XUE_LOG_M[i+1], 101)
            tot += float(np.trapezoid(phi_agn_xue_Mpc3(gm, p), gm)) * float(g_Mmax_lin_le[i])
        mmax_lin_le_57[p] = tot
    mmax_lin_le_57["min"] = min(mmax_lin_le_57[p] for p in phis)
    mmax_lin_le_57["max"] = max(mmax_lin_le_57[p] for p in phis)

    # (d) Extended super-Eddington tail check: log10 l_E in [-3, +1] with linear extrapolation
    le_ext = np.linspace(-3.0, 1.0, 401)
    w2_ext = np.exp(-0.5 * ((le_ext - np.log10(0.25)) / 0.3) ** 2) / (np.sqrt(2.0 * np.pi) * 0.3)
    w2_ext /= np.trapezoid(w2_ext, le_ext)
    lm57 = np.linspace(5.0, 7.0, 201)
    lm2e, le2e = np.meshgrid(lm57, le_ext, indexing="ij")
    G_ext = np.maximum(0.0, _interp_wet_with_lin(np.stack([lm2e, le2e], axis=-1)))
    gb_ext = np.trapezoid(G_ext * w2_ext[None, :], le_ext, axis=1)
    ext_lE_57 = {p: float(np.trapezoid(phi_agn_xue_Mpc3(lm57, p) * gb_ext, lm57)) for p in phis}
    ext_lE_57["min"] = min(ext_lE_57[p] for p in phis)
    ext_lE_57["max"] = max(ext_lE_57[p] for p in phis)

    # Direct check against Xue+26 Fig. 2 side panels (Phi_1 integrated over log10 M in [5, 7], dlog10 M)
    wm_phi1 = phi_agn_xue_Mpc3(XUE_LOG_M, "Phi1")
    fig2_side_noint = [float(np.trapezoid(wm_phi1 * XUE_TABLE2_NO_INT[:, j], XUE_LOG_M)) for j in range(4)]
    fig2_side_with = [float(np.trapezoid(wm_phi1 * XUE_TABLE2_WITH_INT[:, j], XUE_LOG_M)) for j in range(4)]
    fig2_top_noint = [float(x) for x in (XUE_TABLE2_NO_INT @ w1_disc)]
    fig2_top_with = [float(x) for x in (XUE_TABLE2_WITH_INT @ w1_disc)]

    return {
        "xue_stated_xi2_range_Gpc3_yr": [0.025, 0.39],
        "xi2_log10_5_7": integrate_scheme(5.0, 7.0, "log10", "xi2"),
        "xi2_linear_5_7": integrate_scheme(5.0, 7.0, "linear", "xi2"),
        "xi2_linear_475_725": integrate_scheme(4.75, 7.25, "linear", "xi2"),
        "xi2_linear_4818_7318_fig6_edges": integrate_scheme(4.8183, 7.3183, "linear", "xi2"),
        "xi2_cubic_5_7": integrate_scheme(5.0, 7.0, "cubic", "xi2"),
        "xi2_linear_M_lE_5_7": integrate_scheme(5.0, 7.0, "linear_M_lE", "xi2"),
        "xi2_discrete_5_7": discrete_bins([5.0, 5.25, 5.75, 6.25, 6.75, 7.0], w2_disc),
        "xi2_discrete_475_725": discrete_bins([4.75, 5.25, 5.75, 6.25, 6.75, 7.25], w2_disc),
        "xi2_strict_piecewise_max_ceiling_5_7": upper_57,
        "xi2_strict_2d_4corner_ceiling_5_7": upper_2d_57,
        "xi2_Mmax_lin_lE_5_7": mmax_lin_le_57,
        "xi2_ext_to_lE10_lin_extrap_5_7": ext_lE_57,
        "xi2_w_mass_on_neg1_to_0": float(w2_int[2]),
        "xi1_log10_5_7": integrate_scheme(5.0, 7.0, "log10", "xi1"),
        "xi1_linear_5_7": integrate_scheme(5.0, 7.0, "linear", "xi1"),
        "fig2_side_panel_Phi1_dlog10M_noint": fig2_side_noint,
        "fig2_side_panel_Phi1_dlog10M_with": fig2_side_with,
        "fig2_top_panel_xi1_disc_noint": fig2_top_noint,
        "fig2_top_panel_xi1_disc_with": fig2_top_with,
    }


def validate_xue2026(n_M=50, n_z=50, n_lE=31, interp_mode="linear"):
    """Compute local volumetric wet rates [Gpc^-3 yr^-1] and approximate Table 3 LISA detection rates
    using an approximate chosen z_max(M) curve (rough consistency check only; see audit_xue2026_local_rates
    for the direct threshold-free local rate check)."""
    logM_g = np.linspace(5.0, 7.0, n_M)
    loglE_g = np.linspace(-3.0, 0.0, n_lE)
    z_g = np.linspace(0.01, 4.0, n_z)
    dVc = dVc_dz_Gpc3(z_g) * 1e9  # Mpc^3

    # Approximate chosen LISA horizon curve (NOT Xue+26's secondary-mass-dependent SNR calculation)
    def zmax_lisa(logM):
        return np.clip(3.2 * np.exp(-0.5 * ((logM - 6.15) / 0.65) ** 2), 0.15, 3.8)

    results = {}
    for xi in ["xi1", "xi2"]:
        w_xi = erdf_xi(loglE_g, xi)
        lm2d, le2d = np.meshgrid(logM_g, loglE_g, indexing="ij")
        g_with = gamma_wet_yr(lm2d, le2d, with_interactions=True, t_agn_myr=100.0, interp_mode=interp_mode)
        g_no = gamma_wet_yr(lm2d, le2d, with_interactions=False, t_agn_myr=100.0, interp_mode=interp_mode)
        g_bar_with = np.trapezoid(g_with * w_xi[None, :], loglE_g, axis=1)
        g_bar_no = np.trapezoid(g_no * w_xi[None, :], loglE_g, axis=1)
        for phi in ["Phi1", "Phi2", "Phi3", "Phi4"]:
            n_agn = phi_agn_xue_Mpc3(logM_g, phi)  # Mpc^-3 dex^-1
            local_vol_with = float(np.trapezoid(n_agn * g_bar_with, logM_g) * 1e9)
            local_vol_no = float(np.trapezoid(n_agn * g_bar_no, logM_g) * 1e9)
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
# 6. Helper for Hills scaling variants (explicitly tracking unvalidated extrapolation)
# ---------------------------------------------------------------------------
def hills_per_galaxy_grid(s1_mass_grid, s2_fixed, s2_logflat, hills_mode="fixed", hills_denom="s1_mc15"):
    """Return (M_s2_log10, G_hills_gal_mu1_yr, anchor_fac, uncal_4e6) anchored to Sersante+26 0.116
    vs Stage 1 SchwGeo at M_BH = 4e6 M_sun under the chosen scaling denominator."""
    s1m = {r["Mbh_msun"]: r for r in s1_mass_grid}
    M_s2 = np.log10([r["Mbh_msun"] for r in s2_fixed])

    def _raw_hc(rf, rlf):
        M = rf["Mbh_msun"]
        g_src = rf["Gamma_hills_yr"] if hills_mode == "fixed" else rlf["Gamma_hills_yr"]
        dep = rf.get("dep_cap_fac", 1.0)
        if hills_denom == "s1_mc15":
            return g_src / s1m[M]["R_dehnen15_Schw_yr"]
        if hills_denom == "analytic_orig":
            return g_src / rf["R_class_dehnen_matched_yr"]
        if hills_denom == "deh_mc1":
            return g_src / rf["R_class_dehnen_mc1_yr"]
        if hills_denom == "deh_mc4":
            return g_src / rf["R_class_dehnen_mc4_yr"]
        if hills_denom == "const_0116":
            scale_lf = 1.0 if hills_mode == "fixed" else (rlf["Gamma_hills_yr"] / max(rf["Gamma_hills_yr"], 1e-30))
            return 0.116 * scale_lf
        if hills_denom == "s1_mc15_depcap":
            return (g_src * dep) / s1m[M]["R_dehnen15_Schw_yr"]
        if hills_denom == "deh_mc1_depcap":
            return (g_src * dep) / rf["R_class_dehnen_mc1_yr"]
        raise ValueError(f"Unknown hills_denom: {hills_denom}")

    # Always anchor using the fixed 0.1 AU ratio at 4e6 M_sun (= Sersante+26 benchmark!)
    def _raw_hc_fix(rf):
        M = rf["Mbh_msun"]
        g = rf["Gamma_hills_yr"]
        dep = rf.get("dep_cap_fac", 1.0)
        if hills_denom == "s1_mc15":
            return g / s1m[M]["R_dehnen15_Schw_yr"]
        if hills_denom == "analytic_orig":
            return g / rf["R_class_dehnen_matched_yr"]
        if hills_denom == "deh_mc1":
            return g / rf["R_class_dehnen_mc1_yr"]
        if hills_denom == "deh_mc4":
            return g / rf["R_class_dehnen_mc4_yr"]
        if hills_denom == "const_0116":
            return 0.116
        if hills_denom == "s1_mc15_depcap":
            return (g * dep) / s1m[M]["R_dehnen15_Schw_yr"]
        if hills_denom == "deh_mc1_depcap":
            return (g * dep) / rf["R_class_dehnen_mc1_yr"]
        raise ValueError(hills_denom)

    rf_4e6 = next(r for r in s2_fixed if r["Mbh_msun"] == 4e6)
    uncal_4e6 = _raw_hc_fix(rf_4e6)
    anchor_fac = 0.116 / uncal_4e6
    g_hills = np.array([
        _raw_hc(rf, rlf) * anchor_fac * s1m[rf["Mbh_msun"]]["R_2D_SchwGeo_yr"]
        for rf, rlf in zip(s2_fixed, s2_logflat)
    ])
    hc_anc = np.array([_raw_hc(rf, rlf) * anchor_fac for rf, rlf in zip(s2_fixed, s2_logflat)])
    return M_s2, g_hills, hc_anc, anchor_fac, uncal_4e6


# ---------------------------------------------------------------------------
# 7. Unified intrinsic pre-threshold rate density R_c(M_BH, z) [Gpc^-3 yr^-1 dex^-1]
# ---------------------------------------------------------------------------
def build_rate_density(
    logM_grid, z_grid, s1_mass_grid, s2_fixed, s2_logflat,
    bhmf_model="Barausse12",
    nsc_mode="fiducial",
    class_mode="Kerr09",      # "Kepler", "Schw", "Kerr09", "shallow", "segreg"
    hills_mode="fixed",       # "fixed", "logflat"
    hills_denom="s1_mc15",    # "s1_mc15" (revised primary), "analytic_orig", "deh_mc1", "deh_mc4", "const_0116", "s1_mc15_depcap", "deh_mc1_depcap"
    mu_b=0.2,
    erdf_kind="xi1",
    agn_phi_kind="Phi2",
    with_wet_int=True,
    t_agn_myr=100.0,
    wet_interp="linear",      # "linear" (revised primary, matches Xue+26 Fig. 2) or "log10"
    evolve_agn_z=True,
    prevent_double_count=True,
    n_lE=31,
):
    """Compute R_c(M_BH, z) = d^3 N_c / (dV_c dt_src dlog10 M_BH) in Gpc^-3 yr^-1 dex^-1."""
    M_s1 = np.log10([r["Mbh_msun"] for r in s1_mass_grid])
    cmap = {
        "Kepler": "R_2D_Kepler_yr",
        "Schw": "R_2D_SchwGeo_yr",
        "Kerr09": "R_3D_Kerr09_yr",
        "Kerr09_GG06F": "R_3D_Kerr09_GG06F_yr",
        "Kerr09_KepPet": "R_3D_Kerr09_KepPet_yr",
        "shallow": "R_shallow_Kerr09_yr",
        "segreg": "R_segreg_Kerr09_yr",
    }
    R_s1 = np.log10(np.maximum([r[cmap[class_mode]] for r in s1_mass_grid], 1e-30))
    G_class_gal = 10.0 ** np.interp(logM_grid, M_s1, R_s1)

    M_s2, g_hills_mu1, _, _, _ = hills_per_galaxy_grid(
        s1_mass_grid, s2_fixed, s2_logflat, hills_mode=hills_mode, hills_denom=hills_denom
    )
    G_hills_gal = mu_b * (10.0 ** np.interp(logM_grid, M_s2, np.log10(np.maximum(g_hills_mu1, 1e-30))))

    loglE_g = np.linspace(-3.0, 0.0, n_lE)
    w_xi = erdf_xi(loglE_g, erdf_kind)
    lm2d, le2d = np.meshgrid(logM_grid, loglE_g, indexing="ij")
    G_wet_with = np.trapezoid(gamma_wet_yr(lm2d, le2d, True, t_agn_myr, wet_interp) * w_xi[None, :], loglE_g, axis=1)
    G_wet_no = np.trapezoid(gamma_wet_yr(lm2d, le2d, False, t_agn_myr, wet_interp) * w_xi[None, :], loglE_g, axis=1)
    G_wet_gal = G_wet_with if with_wet_int else G_wet_no

    n_tot_0 = bhmf_total_Mpc3(logM_grid, bhmf_model)
    n_agn_0 = phi_agn_xue_Mpc3(logM_grid, agn_phi_kind)
    f_nsc = f_nsc_neumayer2020(logM_grid, nsc_mode)

    nM = len(logM_grid)
    nz = len(z_grid)
    R_class = np.zeros((nM, nz))
    R_hills = np.zeros((nM, nz))
    R_wet = np.zeros((nM, nz))
    R_wet_noint = np.zeros((nM, nz))
    f_agn_mat = np.zeros((nM, nz))

    for iz, zv in enumerate(z_grid):
        if evolve_agn_z:
            e_agn = np.array([agn_redshift_boost_shen2020(lm, zv, erdf_kind) for lm in logM_grid])
            e_agn = np.clip(e_agn, 0.2, 50.0)
        else:
            e_agn = np.ones(nM)
        n_agn_z = np.minimum(n_agn_0 * e_agn, n_tot_0)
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
# 8. Saltelli / Sobol variance decomposition over 8 astrophysical factors
# ---------------------------------------------------------------------------
def sobol_variance_decomposition(
    s1_mass_grid, s2_fixed, s2_logflat, n_base=4096, seed=2026,
    wet_interp="linear", hills_denom="s1_mc15",
):
    """Compute first-order (S_i) and total-order (ST_i) Sobol indices of log10(R_tot_cosmic)
    and channel ratios using Saltelli's estimator across 8 physical uncertainty factors."""
    logM = np.linspace(4.0, 7.0, 25)
    z = np.linspace(0.0, 4.0, 21)
    dVc = dVc_dz_Gpc3(z)
    vol_w = dVc / (1.0 + z)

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
    m_sha = g_sha / np.maximum(g_k9, 1e-30)
    m_seg = g_seg / np.maximum(g_k9, 1e-30)
    rel_sch = g_sch / np.maximum(g_kep, 1e-30)
    rel_k9 = g_k9 / np.maximum(g_kep, 1e-30)

    M_s2, g_hills_mu1, _, _, _ = hills_per_galaxy_grid(
        s1_mass_grid, s2_fixed, s2_logflat, hills_mode="fixed", hills_denom=hills_denom
    )
    h_fix = 10.0 ** np.interp(logM, M_s2, np.log10(np.maximum(g_hills_mu1, 1e-30)))

    loglE_g = np.linspace(-3.0, 0.0, 31)
    lm2d, le2d = np.meshgrid(logM, loglE_g, indexing="ij")
    gw_with_1 = np.trapezoid(gamma_wet_yr(lm2d, le2d, True, 100.0, wet_interp) * erdf_xi(loglE_g, "xi1")[None, :], loglE_g, axis=1)
    gw_no_1   = np.trapezoid(gamma_wet_yr(lm2d, le2d, False, 100.0, wet_interp) * erdf_xi(loglE_g, "xi1")[None, :], loglE_g, axis=1)
    gw_with_2 = np.trapezoid(gamma_wet_yr(lm2d, le2d, True, 100.0, wet_interp) * erdf_xi(loglE_g, "xi2")[None, :], loglE_g, axis=1)
    gw_no_2   = np.trapezoid(gamma_wet_yr(lm2d, le2d, False, 100.0, wet_interp) * erdf_xi(loglE_g, "xi2")[None, :], loglE_g, axis=1)
    ez_1 = np.array([[np.clip(agn_redshift_boost_shen2020(lm, zv, "xi1"), 0.2, 50.0) for zv in z] for lm in logM])
    ez_2 = np.array([[np.clip(agn_redshift_boost_shen2020(lm, zv, "xi2"), 0.2, 50.0) for zv in z] for lm in logM])
    phi1 = phi_agn_xue_Mpc3(logM, "Phi1")
    phi2 = phi_agn_xue_Mpc3(logM, "Phi2")
    phi3 = phi_agn_xue_Mpc3(logM, "Phi3")

    def eval_batch(U):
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
        le1 = np.log10(np.maximum(ez_1, 1e-30))
        le2 = np.log10(np.maximum(ez_2, 1e-30))
        lgw_w1 = np.log10(np.maximum(gw_with_1, 1e-30))[None, :]
        lgw_w2 = np.log10(np.maximum(gw_with_2, 1e-30))[None, :]
        lgw_n1 = np.log10(np.maximum(gw_no_1, 1e-30))[None, :]
        lgw_n2 = np.log10(np.maximum(gw_no_2, 1e-30))[None, :]
        for s0 in range(0, N_tot, cs):
            Uc = U[s0:s0 + cs]
            u0, u1, u2, u3, u4, u5, u6, u7 = [Uc[:, j:j+1] for j in range(8)]
            n_tot = 10.0 ** ((1.0 - u0) * lcb + u0 * lcg)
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
            w_xi2 = np.clip(2.0 * u5 - 1.0, 0.0, 1.0)[:, :, None]
            ez_c = 10.0 ** ((1.0 - w_xi2) * le1[None, :, :] + w_xi2 * le2[None, :, :])
            n_agn_z = np.minimum(phi_0[:, :, None] * ez_c, n_tot[:, :, None])
            n_quies_z = n_tot[:, :, None] - n_agn_z
            Vz_agn = np.trapezoid(n_agn_z * vol_w[None, None, :], z, axis=2) * 1e9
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
        "n_base": n_base, "wet_interp": wet_interp, "hills_denom": hills_denom,
        "factors": names,
        "log10_R_tot_p5_p50_p95": [float(x) for x in np.percentile(yA_tot, [5, 50, 95])],
        "var_log10_R_tot": v_tot, "S1_tot": S1_tot, "ST_tot": ST_tot,
        "var_log10_wet_over_class": v_wc, "S1_wet_over_class": S1_wc, "ST_wet_over_class": ST_wc,
        "var_log10_hills_over_class": v_hc, "S1_hills_over_class": S1_hc, "ST_hills_over_class": ST_hc,
    }


def main():
    t0 = time.time()
    out_dir = os.path.join(BASE_DIR, "data")
    s1 = json.load(open(os.path.join(out_dir, "stage1_results.json")))
    s2 = json.load(open(os.path.join(out_dir, "stage2_results.json")))

    # 1. Direct local volumetric rate audit vs Xue+2026 (0.025-0.39 Gpc^-3 yr^-1 for xi2)
    print("=== 1. Direct local-rate audit vs Xue+2026 Table 2 (xi2 target: 0.025-0.39 Gpc^-3 yr^-1) ===")
    xue_local_audit = audit_xue2026_local_rates()
    for key in [
        "xi2_log10_5_7", "xi2_linear_5_7", "xi2_ext_to_lE10_lin_extrap_5_7", "xi2_linear_475_725",
        "xi2_linear_4818_7318_fig6_edges", "xi2_discrete_5_7", "xi2_discrete_475_725",
        "xi2_cubic_5_7", "xi2_linear_M_lE_5_7", "xi2_Mmax_lin_lE_5_7",
        "xi2_strict_piecewise_max_ceiling_5_7", "xi2_strict_2d_4corner_ceiling_5_7",
    ]:
        r = xue_local_audit[key]
        print(f"  {key:38s}: Phi4={r['Phi4']:.4f}, Phi1={r['Phi1']:.4f}, Phi2={r['Phi2']:.4f}, Phi3={r['Phi3']:.4f} "
              f"(range {r['min']:.4f}-{r['max']:.4f})")
    print(f"  Fig. 2 side panel (Phi1, dlog10M [5,7]): no_int={[round(x,4) for x in xue_local_audit['fig2_side_panel_Phi1_dlog10M_noint']]}, "
          f"with_int={[round(x,5) for x in xue_local_audit['fig2_side_panel_Phi1_dlog10M_with']]}")

    print("\n=== 1b. Table 3 rough LISA detection-rate check (approximate chosen z_max(M)) ===")
    xue_val_lin = validate_xue2026(n_M=50, n_z=50, n_lE=31, interp_mode="linear")
    xue_val_log = validate_xue2026(n_M=50, n_z=50, n_lE=31, interp_mode="log10")
    for k in xue_val_lin:
        vl = xue_val_lin[k]; vg = xue_val_log[k]
        print(f"  {k}: local(lin/log)={vl['local_Gpc3_yr_with']:.4f}/{vg['local_Gpc3_yr_with']:.4f} Gpc^-3/yr | "
              f"det_approx(lin/log)={vl['det_yr_with']:.2f}/{vg['det_yr_with']:.2f} (Table 3: {vl['xue_table3_ref']:.1f})")

    # 2. Quadrature grid convergence check (revised primary: linear Table 2 + s1_mc15 Hills)
    print("\n=== 2. Quadrature grid convergence (revised primary, z<=4) ===")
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
    print("\n=== 3. Unified pre-threshold R_c(M_BH, z) [Gpc^-3 yr^-1 dex^-1] (revised primary: linear Table 2, s1_mc15 Hills) ===")
    logM_grid = np.linspace(4.0, 7.0, 49)
    z_grid = np.linspace(0.0, 4.0, 41)
    vw = dVc_dz_Gpc3(z_grid) / (1.0 + z_grid)

    fid = build_rate_density(
        logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
        bhmf_model="Barausse12", nsc_mode="fiducial", class_mode="Kerr09", hills_mode="fixed",
        hills_denom="s1_mc15", mu_b=0.2, erdf_kind="xi1", agn_phi_kind="Phi2",
        with_wet_int=True, t_agn_myr=100.0, wet_interp="linear", evolve_agn_z=True,
    )
    cons = build_rate_density(
        logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
        bhmf_model="Gair10", nsc_mode="low", class_mode="Schw", hills_mode="fixed",
        hills_denom="s1_mc15", mu_b=0.05, erdf_kind="xi1", agn_phi_kind="Phi1",
        with_wet_int=True, t_agn_myr=100.0, wet_interp="linear", evolve_agn_z=True,
    )
    opt_100 = build_rate_density(
        logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
        bhmf_model="Barausse12", nsc_mode="unity", class_mode="segreg", hills_mode="logflat",
        hills_denom="s1_mc15", mu_b=0.5, erdf_kind="xi2", agn_phi_kind="Phi3",
        with_wet_int=True, t_agn_myr=100.0, wet_interp="linear", evolve_agn_z=True,
    )
    opt_20 = build_rate_density(
        logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
        bhmf_model="Barausse12", nsc_mode="unity", class_mode="segreg", hills_mode="logflat",
        hills_denom="s1_mc15", mu_b=0.5, erdf_kind="xi2", agn_phi_kind="Phi3",
        with_wet_int=True, t_agn_myr=20.0, wet_interp="linear", evolve_agn_z=True,
    )
    wet_noint_ref = build_rate_density(
        logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
        bhmf_model="Barausse12", nsc_mode="fiducial", class_mode="Kerr09", hills_mode="fixed",
        hills_denom="s1_mc15", mu_b=0.2, erdf_kind="xi2", agn_phi_kind="Phi2",
        with_wet_int=False, t_agn_myr=100.0, wet_interp="linear", evolve_agn_z=True,
    )

    def summarize(tag, d):
        rc = float(np.trapezoid(np.trapezoid(d["R_class"] * vw[None, :], z_grid, axis=1), logM_grid))
        rh = float(np.trapezoid(np.trapezoid(d["R_hills"] * vw[None, :], z_grid, axis=1), logM_grid))
        rw = float(np.trapezoid(np.trapezoid(d["R_wet"] * vw[None, :], z_grid, axis=1), logM_grid))
        c0 = float(np.trapezoid(d["R_class"][:, 0], logM_grid))
        h0 = float(np.trapezoid(d["R_hills"][:, 0], logM_grid))
        w0 = float(np.trapezoid(d["R_wet"][:, 0], logM_grid))
        print(f"  {tag:14s} | z=0 [Gpc^-3/yr]: cls={c0:6.3f} hil={h0:6.3f} wet={w0:6.4f} tot={c0+h0+w0:6.3f} | "
              f"z<=4 [yr^-1]: cls={rc:6.1f} hil={rh:5.1f} wet={rw:6.1f} tot={rc+rh+rw:6.1f}")
        return {"z0_class": c0, "z0_hills": h0, "z0_wet": w0, "z0_tot": c0+h0+w0,
                "cosmic_class": rc, "cosmic_hills": rh, "cosmic_wet": rw, "cosmic_tot": rc+rh+rw}

    sums = {
        "fiducial": summarize("Fiducial", fid),
        "conservative": summarize("Conserv.", cons),
        "optimistic_100Myr": summarize("Opt(100Myr)", opt_100),
        "optimistic_20Myr": summarize("Opt(20Myr,5x)", opt_20),
        "wet_noint_ref": summarize("WetNoInt", wet_noint_ref),
    }

    # Explicit sensitivity table: Table 2 interpolation (linear vs log10) & AGN lifetime (100 vs 20 Myr)
    print("\n=== 3b. Wet Table 2 interpolation (linear vs log10) & lifetime (100 vs 20 Myr) sensitivity ===")
    wet_sens = {}
    for w_interp in ["log10", "linear"]:
        wet_sens[w_interp] = {}
        for tag, kw in [
            ("fiducial_100Myr", dict(bhmf_model="Barausse12", nsc_mode="fiducial", class_mode="Kerr09", hills_mode="fixed", mu_b=0.2, erdf_kind="xi1", agn_phi_kind="Phi2", with_wet_int=True, t_agn_myr=100.0)),
            ("conservative_100Myr", dict(bhmf_model="Gair10", nsc_mode="low", class_mode="Schw", hills_mode="fixed", mu_b=0.05, erdf_kind="xi1", agn_phi_kind="Phi1", with_wet_int=True, t_agn_myr=100.0)),
            ("optimistic_100Myr", dict(bhmf_model="Barausse12", nsc_mode="unity", class_mode="segreg", hills_mode="logflat", mu_b=0.5, erdf_kind="xi2", agn_phi_kind="Phi3", with_wet_int=True, t_agn_myr=100.0)),
            ("optimistic_20Myr_5x", dict(bhmf_model="Barausse12", nsc_mode="unity", class_mode="segreg", hills_mode="logflat", mu_b=0.5, erdf_kind="xi2", agn_phi_kind="Phi3", with_wet_int=True, t_agn_myr=20.0)),
            ("wet_noint_100Myr", dict(bhmf_model="Barausse12", nsc_mode="fiducial", class_mode="Kerr09", hills_mode="fixed", mu_b=0.2, erdf_kind="xi2", agn_phi_kind="Phi2", with_wet_int=False, t_agn_myr=100.0)),
        ]:
            d = build_rate_density(logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], wet_interp=w_interp, hills_denom="s1_mc15", **kw)
            w0 = float(np.trapezoid(d["R_wet"][:, 0], logM_grid))
            w4 = float(np.trapezoid(np.trapezoid(d["R_wet"] * vw[None, :], z_grid, axis=1), logM_grid))
            tot4 = float(np.trapezoid(np.trapezoid(d["R_total"] * vw[None, :], z_grid, axis=1), logM_grid))
            wet_sens[w_interp][tag] = {"z0_wet": w0, "cosmic_wet": w4, "cosmic_tot_with_s1mc15": tot4}
            print(f"  [{w_interp:6s}] {tag:20s}: z=0 wet={w0:.4f} Gpc^-3/yr, z<=4 wet={w4:7.2f} yr^-1")

    # Explicit sensitivity table: Hills unvalidated extrapolation away from 4e6 M_sun
    print("\n=== 3c. Hills extrapolation sensitivity (away from 4e6 M_sun benchmark) ===")
    hills_sens = {}
    fid_hills_grids = {}
    for hd in ["analytic_orig", "s1_mc15", "deh_mc4", "deh_mc1", "const_0116", "s1_mc15_depcap", "deh_mc1_depcap"]:
        _, _, hc_anc, afac, uncal4 = hills_per_galaxy_grid(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], "fixed", hd)
        df = build_rate_density(logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], hills_denom=hd, wet_interp="linear")
        do = build_rate_density(logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
                                bhmf_model="Barausse12", nsc_mode="unity", class_mode="segreg", hills_mode="logflat",
                                hills_denom=hd, mu_b=0.5, erdf_kind="xi2", agn_phi_kind="Phi3", with_wet_int=True, t_agn_myr=100.0, wet_interp="linear")
        h0 = float(np.trapezoid(df["R_hills"][:, 0], logM_grid))
        h4 = float(np.trapezoid(np.trapezoid(df["R_hills"] * vw[None, :], z_grid, axis=1), logM_grid))
        hopt = float(np.trapezoid(np.trapezoid(do["R_hills"] * vw[None, :], z_grid, axis=1), logM_grid))
        fid_hills_grids[hd] = df["R_hills"]
        hills_sens[hd] = {
            "uncal_HC_4e6": float(uncal4), "anchor_fac": float(afac),
            "HC_anc_mu1_grid": [float(x) for x in hc_anc],
            "fid_z0_hills": h0, "fid_cosmic_hills": h4, "opt_logflat_cosmic_hills": hopt,
        }
        print(f"  {hd:15s}: uncal(4e6)={uncal4:5.3f}, afac={afac:.4f} | HC(1e4,1e5,1e6,4e6,1e7)="
              f"{hc_anc[0]:.3f},{hc_anc[2]:.3f},{hc_anc[4]:.3f},{hc_anc[6]:.3f},{hc_anc[7]:.3f} | "
              f"fid z=0={h0:.4f}, z<=4={h4:5.2f}/yr | opt_lf z<=4={hopt:5.2f}/yr")

    # Explicit sensitivity table: Classical GW flux prescription (published GG06 vs GG06*F_ELQ vs Keplerian Peters ablation)
    print("\n=== 3d. Classical GW flux-prescription sensitivity (fiducial setup) ===")
    class_flux_sens = {}
    for cm_tag, cm_lbl in [
        ("Kerr09",        "3D Kerr 0.9 GG06 (published primary)"),
        ("Kerr09_GG06F",  "3D Kerr 0.9 GG06*F_ELQ (Alush Eqs. 22-25)"),
        ("Kerr09_KepPet", "3D Kerr 0.9 IBSO + Keplerian Peters (ablation)"),
        ("Schw",          "2D SchwGeo geodesic Peters (published)"),
        ("Kepler",        "2D Keplerian Peters (published)"),
    ]:
        dc = build_rate_density(
            logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
            bhmf_model="Barausse12", nsc_mode="fiducial", class_mode=cm_tag, hills_mode="fixed",
            hills_denom="s1_mc15", mu_b=0.2, erdf_kind="xi1", agn_phi_kind="Phi2",
            with_wet_int=True, t_agn_myr=100.0, wet_interp="linear", evolve_agn_z=True,
        )
        c0 = float(np.trapezoid(dc["R_class"][:, 0], logM_grid))
        t0_c = float(np.trapezoid(dc["R_total"][:, 0], logM_grid))
        c4 = float(np.trapezoid(np.trapezoid(dc["R_class"] * vw[None, :], z_grid, axis=1), logM_grid))
        h4 = float(np.trapezoid(np.trapezoid(dc["R_hills"] * vw[None, :], z_grid, axis=1), logM_grid))
        w4 = float(np.trapezoid(np.trapezoid(dc["R_wet"] * vw[None, :], z_grid, axis=1), logM_grid))
        class_flux_sens[cm_tag] = {
            "label": cm_lbl, "z0_class": c0, "z0_tot": t0_c,
            "cosmic_class": c4, "cosmic_hills": h4, "cosmic_wet": w4, "cosmic_tot": c4 + h4 + w4,
        }
        print(f"  {cm_lbl:46s}: z=0 cls={c0:.3f} tot={t0_c:.3f} | z<=4 cls={c4:6.1f} tot={c4+h4+w4:6.1f} yr^-1")

    # Dominant channel counts in (M, z) grid
    dom_fracs = {}
    for tag, d in [("fiducial", fid), ("conservative", cons), ("optimistic_100Myr", opt_100), ("optimistic_20Myr", opt_20), ("wet_noint_ref", wet_noint_ref)]:
        stack = np.stack([d["R_class"], d["R_hills"], d["R_wet"]], axis=0)
        dom = np.argmax(stack, axis=0)
        dom_fracs[tag] = {"class": float(np.mean(dom == 0)), "hills": float(np.mean(dom == 1)), "wet": float(np.mean(dom == 2))}
        print(f"  Dominant fraction ({tag}): class={100*dom_fracs[tag]['class']:.1f}%, hills={100*dom_fracs[tag]['hills']:.1f}%, wet={100*dom_fracs[tag]['wet']:.1f}%")

    # Verify conservation + wet <1e5 M_sun extrapolation share
    max_fagn = float(np.max(fid["f_agn"]))
    assert max_fagn <= 1.0 + 1e-12 and np.min(fid["f_agn"]) >= 0.0
    mask_lt5 = logM_grid < 5.0
    wet_extrap = {}
    for tag, d in [("fiducial", fid), ("conservative", cons), ("optimistic_100Myr", opt_100), ("optimistic_20Myr", opt_20), ("wet_noint_ref", wet_noint_ref)]:
        wtot = float(np.trapezoid(np.trapezoid(d["R_wet"] * vw[None, :], z_grid, axis=1), logM_grid))
        wlt5 = float(np.trapezoid(np.trapezoid(d["R_wet"][mask_lt5] * vw[None, :], z_grid, axis=1), logM_grid[mask_lt5]))
        wet_extrap[tag] = wlt5 / max(wtot, 1e-30)
    print("  Wet cosmic rate share extrapolated from M < 1e5 M_sun: " + ", ".join(f"{k}={100*v:.1f}%" for k, v in wet_extrap.items()))
    wet_taper_sens = {}
    for tag, d in [("fiducial", fid), ("optimistic_100Myr", opt_100)]:
        Rw = d["R_wet"]
        wet_taper_sens[tag] = {
            "zero_below_1e5": float(np.trapezoid(np.trapezoid((Rw * np.where(logM_grid < 5.0, 0.0, 1.0)[:, None]) * vw[None, :], z_grid, axis=1), logM_grid)),
            "alpha_1.0": float(np.trapezoid(np.trapezoid((Rw * np.where(logM_grid < 5.0, 10.0**(0.5*(logM_grid - 5.0)), 1.0)[:, None]) * vw[None, :], z_grid, axis=1), logM_grid)),
            "alpha_0.5_default": float(np.trapezoid(np.trapezoid(Rw * vw[None, :], z_grid, axis=1), logM_grid)),
            "alpha_0.0_flat": float(np.trapezoid(np.trapezoid((Rw * np.where(logM_grid < 5.0, 10.0**(-0.5*(logM_grid - 5.0)), 1.0)[:, None]) * vw[None, :], z_grid, axis=1), logM_grid)),
        }
        print(f"  Wet <1e5 taper sensitivity ({tag}): " + ", ".join(f"{k}={v:.2f}" for k, v in wet_taper_sens[tag].items()))
    e43_xi1 = float(agn_redshift_boost_shen2020(4.0, 3.0, "xi1"))
    r_k9_4e6 = next(r["R_3D_Kerr09_yr"] for r in s1["mass_grid"] if r["Mbh_msun"] == 4e6)
    r_sch_4e6 = next(r["R_2D_SchwGeo_yr"] for r in s1["mass_grid"] if r["Mbh_msun"] == 4e6)
    hc_k9_4e6_mu1 = 0.116 * (r_sch_4e6 / max(r_k9_4e6, 1e-30))

    # 4. Sobol variance decomposition + convergence check (revised primary + sensitivity check)
    print("\n=== 4. Sobol global variance decomposition & convergence (revised primary) ===")
    sobol_conv = []
    for nb in [2048, 8192, 32768]:
        sb = sobol_variance_decomposition(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
                                          n_base=nb, wet_interp="linear", hills_denom="s1_mc15")
        sobol_conv.append(sb)
        print(f"  n_base={nb:5d}: log10 R_tot p5/p50/p95={[round(x,2) for x in sb['log10_R_tot_p5_p50_p95']]}, "
              f"top ST={sb['factors'][int(np.argmax(sb['ST_tot']))]} ({max(sb['ST_tot']):.3f})")
    sb_fin = sobol_conv[-1]
    print("\n  Final Sobol indices (revised primary, n_base=32768):")
    for nm, s1t, stt, stwc, sthc in zip(sb_fin["factors"], sb_fin["S1_tot"], sb_fin["ST_tot"], sb_fin["ST_wet_over_class"], sb_fin["ST_hills_over_class"]):
        print(f"    {nm:22s}: S1_tot={s1t:6.3f} ST_tot={stt:6.3f} | ST(wet/cls)={stwc:6.3f} | ST(hil/cls)={sthc:6.3f}")

    sb_orig_sens = sobol_variance_decomposition(
        s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
        n_base=16384, wet_interp="log10", hills_denom="analytic_orig"
    )
    print(f"  Sobol check (log10 + analytic_orig, n=16384): p5/p50/p95={[round(x,2) for x in sb_orig_sens['log10_R_tot_p5_p50_p95']]}, "
          f"AGN_demog={sb_orig_sens['ST_tot'][5]:.3f}, Wet_recoil={sb_orig_sens['ST_tot'][6]:.3f}")

    # Save compact CSV table on coarse output grid
    csv_lines = ["log10_M,z,f_AGN_fid,R_class_fid,R_hills_fid,R_wet_fid,R_tot_fid,R_tot_cons,R_tot_opt_100Myr,R_tot_opt_20Myr,R_wet_noint_ref"]
    for im in range(0, len(logM_grid), 4):
        for iz in range(0, len(z_grid), 4):
            csv_lines.append(
                f"{logM_grid[im]:.3f},{z_grid[iz]:.2f},{fid['f_agn'][im,iz]:.5e},"
                f"{fid['R_class'][im,iz]:.5e},{fid['R_hills'][im,iz]:.5e},{fid['R_wet'][im,iz]:.5e},"
                f"{fid['R_total'][im,iz]:.5e},{cons['R_total'][im,iz]:.5e},"
                f"{opt_100['R_total'][im,iz]:.5e},{opt_20['R_total'][im,iz]:.5e},"
                f"{wet_noint_ref['R_wet_noint'][im,iz]:.5e}"
            )
    with open(os.path.join(out_dir, "intrinsic_rates_grid.csv"), "w") as f:
        f.write("\n".join(csv_lines) + "\n")

    # Also save log10 fiducial wet grid for figure comparison
    fid_log10 = build_rate_density(
        logM_grid, z_grid, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"],
        bhmf_model="Barausse12", nsc_mode="fiducial", class_mode="Kerr09", hills_mode="fixed",
        hills_denom="s1_mc15", mu_b=0.2, erdf_kind="xi1", agn_phi_kind="Phi2",
        with_wet_int=True, t_agn_myr=100.0, wet_interp="log10", evolve_agn_z=True,
    )

    np.savez_compressed(
        os.path.join(out_dir, "stage3_grids.npz"),
        logM_grid=logM_grid, z_grid=z_grid,
        fid_class=fid["R_class"], fid_hills=fid["R_hills"], fid_wet=fid["R_wet"], fid_fagn=fid["f_agn"],
        fid_wet_log10=fid_log10["R_wet"],
        fid_hills_analytic=fid_hills_grids["analytic_orig"],
        fid_hills_depcap=fid_hills_grids["deh_mc1_depcap"],
        cons_class=cons["R_class"], cons_hills=cons["R_hills"], cons_wet=cons["R_wet"],
        opt100_class=opt_100["R_class"], opt100_hills=opt_100["R_hills"], opt100_wet=opt_100["R_wet"],
        opt_class=opt_20["R_class"], opt_hills=opt_20["R_hills"], opt_wet=opt_20["R_wet"],
        noint_wet=wet_noint_ref["R_wet_noint"],
    )
    out = {
        "runtime_sec": time.time() - t0,
        "primary_settings": {"wet_interp": "linear", "hills_denom": "s1_mc15"},
        "xue_local_rate_audit": xue_local_audit,
        "xue_validation_linear": xue_val_lin,
        "xue_validation_log10": xue_val_log,
        "quad_convergence": conv_quad,
        "summaries": sums,
        "dominant_fractions": dom_fracs,
        "wet_interp_and_lifetime_sensitivity": wet_sens,
        "hills_extrapolation_sensitivity": hills_sens,
        "classical_flux_sensitivity": class_flux_sens,
        "max_f_agn_fid": max_fagn,
        "wet_extrap_share_lt_1e5": wet_extrap,
        "wet_below_1e5_taper_sensitivity": wet_taper_sens,
        "shen_E_AGN_4_3_xi1_raw": e43_xi1,
        "HC_4e6_mu1_vs_Kerr09": hc_k9_4e6_mu1,
        "sobol_convergence": sobol_conv,
        "sobol_sensitivity_log10_analytic": sb_orig_sens,
    }
    with open(os.path.join(out_dir, "stage3_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved stage3_results.json & intrinsic_rates_grid.csv in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
