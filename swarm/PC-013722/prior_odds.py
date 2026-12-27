"""Astrophysical prior odds calculator for overlapping-image lensing of GW231123.

Combines:
  - Exact Chang-Refsdal embedded point-mass cross-sections (chang_refsdal.py)
  - Multi-star embedded field simulations in the non-dilute regime (stellar_field.py)
  - Planck 2018 cosmology, GWTC-5.0 BBH population, O4 H1-L1 selection effects,
    SDSS galaxy SIS and Sheth-Tormen cluster NFW macro-lens optical depths (cosmo_pop.py)
  - Published monochromatic compact-object bounds (data/pbh_bh_bounds.csv)

Computes both:
  1. Event-level conditional probabilities P(C | SL, mu_macro, branch) and marginal
     detection-weighted prior odds Pi_event(C) = R_L,det(C) / R_U,det.
  2. GW231123-conditioned Bayesian prior odds Pi_GW231123(C; mu_macro) and
     mu_macro-marginalized Pi_GW231123(C), including exact source-frame mass/redshift
     mapping, dL/sqrt(mu) Jacobian, GWTC-5.0 (m1, m2, z, a1, a2) reweighting, and
     comparison against isolated-lens benchmarks (Cheung et al. 2026 arXiv:2607.21834).
"""
from __future__ import annotations
import csv
import os
import numpy as np
from scipy import integrate

from cosmo_pop import (
    COSMO, BBHPopulation, O4DetectorNetwork, GalaxySISPopulation,
    ClusterNFWPopulation, T_E_1MSUN, RHO_DM_0_MSUN_MPC3, MPC_M
)
import chang_refsdal as cr


HERE = os.path.dirname(os.path.abspath(__file__))


def load_pbh_bh_bounds(csv_path: str | None = None):
    if csv_path is None:
        csv_path = os.path.join(HERE, 'data', 'pbh_bh_bounds.csv')
    ms, bh_all, bh_nl, ps, pc = [], [], [], [], []
    with open(csv_path) as fp:
        for line in fp:
            if line.startswith('#') or line.startswith('M_Msun'):
                continue
            parts = line.strip().split(',')
            ms.append(float(parts[0]))
            bh_all.append(float(parts[1]))
            bh_nl.append(float(parts[3]))
            ps.append(float(parts[4]))
            pc.append(float(parts[6]))
    return {
        'M': np.array(ms),
        'f_BH_all': np.array(bh_all),
        'f_BH_noLeoI': np.array(bh_nl),
        'f_PBH_strict': np.array(ps),
        'f_PBH_cons': np.array(pc),
    }


def interp_loglog(x, xs, ys):
    return float(10.0 ** np.interp(np.log10(np.clip(x, xs[0], xs[-1])), np.log10(xs), np.log10(ys)))


def chabrier_remnant_mass_pdf(m_grid: np.ndarray, f_rem_mass: float = 0.20, m_bh_max: float = 27.0):
    """Normalized mass-weighted PDF df_m/d(ln M) for Chabrier [0.1,1.5] + remnants [0.4, m_bh_max].

    Matches Zumalacarregui & Shan (2026) arXiv:2606.17765: remnants carry f_rem_mass = 20%
    of living-star mass (16.7% of total compact mass), with BH tail up to m_bh_max (27 M_sun).
    """
    m = m_grid
    # Living stars: dN/d(log10 m) -> mass-weighted df/d(ln m) ~ m * dN/d(ln m)
    lm = np.log10(m)
    lmc = np.log10(0.08)
    p1 = np.exp(-0.5 * ((lm - lmc) / 0.69) ** 2)
    p1_at_1 = np.exp(-0.5 * ((0.0 - lmc) / 0.69) ** 2)
    dn_dlnm_star = np.where((m >= 0.1) & (m <= 1.5), np.where(m <= 1.0, p1, p1_at_1 * m ** (-1.3)), 0.0)
    df_star = m * dn_dlnm_star
    n_star = integrate.trapezoid(df_star, np.log(m))
    if n_star > 0:
        df_star /= n_star

    # Remnants (by number: 80% WD N(0.65,0.15), 15% NS N(1.4,0.15), 5% BH m^-1.5 on [5, m_bh_max])
    p_wd = np.where((m >= 0.4) & (m <= 1.2), np.exp(-0.5 * ((m - 0.65) / 0.15) ** 2) / (0.15 * np.sqrt(2*np.pi)), 0.0)
    p_ns = np.where((m >= 1.1) & (m <= 2.1), np.exp(-0.5 * ((m - 1.40) / 0.15) ** 2) / (0.15 * np.sqrt(2*np.pi)), 0.0)
    bh_norm = (5.0**(-0.5) - m_bh_max**(-0.5)) / 0.5
    p_bh = np.where((m >= 5.0) & (m <= m_bh_max), m**(-1.5) / bh_norm, 0.0)
    dn_dm_rem = 0.80 * p_wd + 0.15 * p_ns + 0.05 * p_bh
    # mass-weighted df/d(ln m) ~ m^2 * dN/dm
    df_rem = m**2 * dn_dm_rem
    n_rem = integrate.trapezoid(df_rem, np.log(m))
    if n_rem > 0:
        df_rem /= n_rem

    w_rem = f_rem_mass / (1.0 + f_rem_mass)
    return (1.0 - w_rem) * df_star + w_rem * df_rem


def integrate_binned_dphi(h_vals: np.ndarray, dphi_bins: np.ndarray, lo: float, hi: float) -> float:
    """Integrate histogram bin values (area per bin) over [lo, hi] with fractional edge overlap."""
    if hi <= lo:
        return 0.0
    ll = np.log10(max(lo, 1e-30))
    lh = np.log10(max(hi, 1e-30))
    lb = np.log10(dphi_bins)
    dl = np.diff(lb)
    # Overlap of [ll, lh] with [lb[k], lb[k+1]]
    ov = np.maximum(0.0, np.minimum(lh, lb[1:]) - np.maximum(ll, lb[:-1]))
    frac = ov / dl
    return float(np.sum(h_vals * frac))


# Exact GW231123 posteriors (NRSur7dq4) from opened papers:
#   Unlensed: Goyal+2026 (2512.17631 Tab S1): Mc_det=139, q=0.83, m1=126, m2=105, z=0.38, dL=2099, a1=0.91, a2=0.91
#     (Consistent with Cheung+2026 2607.21834 Tab 2: Mc_det=138.3, q=0.83, m1=127.4, m2=105.5, dL=2015, a1=0.91, a2=0.91)
#   Lensed (embedded PL, NRSur): 2512.17631 Tab S1: Mc_det=125, q=0.48, dL=8880 (at mu=5 => dL_eff=3971), a1=0.81, a2=0.41
#   Lensed (phenom. 3-img, NRSur): 2611.31389 Fig 2: Mc_det~123, lower spins (a1~0.77, a2~0.46 from 2512.17631 isoPL)
GW231123_UNL = {
    'Mc_det': 139.0, 'q': 0.83, 'dL': 2099.0, 'a1': 0.91, 'a2': 0.91,
}
GW231123_L = {
    'Mc_det': 125.0, 'q': 0.48, 'dL_eff': 8880.0 / np.sqrt(5.0), 'a1': 0.81, 'a2': 0.41,
}
# Auxiliary matched-data-frame case (same dL_eff = 2099 Mpc, testing pure mu_macro shift without iota bias):
GW231123_L_FIXED_DL = {
    'Mc_det': 125.0, 'q': 0.48, 'dL_eff': 2099.0, 'a1': 0.81, 'a2': 0.41,
}
# Also Liu+2026 / Cheung+2026 lower-spin medians:
GW231123_L_LOWSPIN = {
    'Mc_det': 123.0, 'q': 0.50, 'dL_eff': 4376.0, 'a1': 0.71, 'a2': 0.49,
}

CONFIG_WINDOWS = {
    '2_broad':  ('h_2broad', 1.0, 100.0),    # Liu+2026 prior box: dt21 in [1,100] ms, mu21 in [0.01,100]
    '2_vuj':    ('h_2vuj',   0.1, 1000.0),   # Vujeva+2026 box: dt21 < 1 s, mu21 in [0.1, 1]
    '2_gw':     ('h_2gw',    15.0, 28.0),    # Liu+2026 NRSur 90% CI: dt21 in [15,28] ms, mu21 in [0.12,0.49]
    '2_gw_sp':  ('h_2gw_sp', 15.0, 28.0),    # Same + same parity (n1==n2)
    '2_goyal':  ('h_2gw',    15.0, 70.0),    # Goyal+2026 modes dt21 ~ 22, 44, 66 ms
    '3_any':    ('h_3any',   15.0, 28.0),    # >=3 imgs, mu21, mu31 in 90% CI, any parity & r
    '3_ssd':    ('h_3ssd',   15.0, 28.0),    # + SSD parity (n1==n2!=n3)
    '3_full':   ('h_3full',  15.0, 28.0),    # + dt32/dt21 in [1.0, 3.0]
}


def m1_m2_from_mc_q(mc, q):
    m1 = mc * (1.0 + q)**0.2 / q**0.6
    return m1, q * m1


def source_prior_ratio_at_mu(pop: BBHPopulation, mu_tot: float,
                             unl: dict = GW231123_UNL, lns: dict = GW231123_L):
    """Exact Bayesian prior density ratio [pi_astro/pi_PE]_L / [pi_astro/pi_PE]_U at fixed mu_tot.

    Uses pi_PE(m1d, m2d, dL_eff, a1, a2) ~ (dL_eff)^2 (flat in detector-frame masses & spins,
    Euclidean distance volume), matching GWTC-4/5 & Cheung+2026 / Goyal+2026 / Liu+2026.
    Returns (total_ratio, dict of factorized components, z_S, m1_src_L, m2_src_L).
    """
    m1d_u, m2d_u = m1_m2_from_mc_q(unl['Mc_det'], unl['q'])
    m1d_l, m2d_l = m1_m2_from_mc_q(lns['Mc_det'], lns['q'])
    z_u = float(COSMO.z_of_dL(unl['dL']))
    dL_l = float(np.sqrt(mu_tot) * lns['dL_eff'])
    if dL_l > COSMO.dL(COSMO.z_max * 0.99):
        return 0.0, {'mass': 0.0, 'z_vol': 0.0, 'spin': 0.0}, COSMO.z_max, 0.0, 0.0
    z_l = float(COSMO.z_of_dL(dL_l))
    m1_u, m2_u = m1d_u / (1.0 + z_u), m2d_u / (1.0 + z_u)
    m1_l, m2_l = m1d_l / (1.0 + z_l), m2d_l / (1.0 + z_l)

    pm_u = float(pop.p_m1_m2(m1_u, m2_u))
    pm_l = float(pop.p_m1_m2(m1_l, m2_l))
    f_mass = (pm_l / (1.0 + z_l)**2) / max(pm_u / (1.0 + z_u)**2, 1e-300)

    def z_fac(z, dL, mu):
        return (pop.R_z_gpc3_yr(z) / (1.0 + z) * COSMO.dVc_dz(z)
                * mu**1.5 / (COSMO.ddL_dz(z) * max(dL, 1e-30)**2))

    f_z = float(z_fac(z_l, dL_l, mu_tot) / max(z_fac(z_u, unl['dL'], 1.0), 1e-300))
    f_spin = float(pop.p_spins(lns['a1'], lns['a2']) / max(pop.p_spins(unl['a1'], unl['a2']), 1e-300))
    return f_mass * f_z * f_spin, {'mass': f_mass, 'z_vol': f_z, 'spin': f_spin}, z_l, m1_l, m2_l


def compute_isolated_pm_benchmarks(pop: BBHPopulation, bounds: dict):
    """Cross-check against Cheung et al. (2026) arXiv:2607.21834 Table 1 (isolated PM lens).

    For GW231123 isolated PM (NRSur): z_S = 0.85, M_Lz = 873 M_sun, y_cr = 2.
    """
    z_s = 0.85
    M_Lz = 873.0
    # Compute mean cosmic DM convergence to z_S = 0.85:
    # tau_iso(y < y_cr) = int_0^{z_S} dz_L (dV_c/dz_L)/(4 pi) * pi (xi_E y_cr / D_L)^2 * f_DM rho_DM,0 / M
    # Note xi_E^2 = 4 G M (1+z_L) D_L D_LS / (c^2 (1+z_L) D_S) = 4 G M D_L D_LS / (c^2 D_S).
    # Multiply by rho_DM,0 / M -> M cancels! (exact optical depth formula).
    zl = np.linspace(0.01, z_s - 0.01, 200)
    # 4 G / c^2 in Mpc / M_sun:
    fourG_c2 = 4.0 * 4.78548e-20  # GM_sun/c^2 = 1.4766e3 m = 4.78548e-20 Mpc
    dl = COSMO.dA(zl)
    dls = COSMO.dA_ls(zl, z_s)
    ds = COSMO.dA(z_s)
    # Check: (1+z_L)^2 * D_L^2 in dV_c/dz cancels D_L^2 in denominator, giving:
    # kappa_bar(z_S) = (3/2) H0^2/c^2 Omega_DM int_0^{z_S} dz_L (1+z_L)^2 / E(z_L) * D_L D_LS / D_S * c/H0
    integrand = (COSMO.dVc_dz(zl) / 4.0) * fourG_c2 * (dls / (dl * ds)) * RHO_DM_0_MSUN_MPC3
    # Wait check exact factor! pi*(xi_E*y_cr/D_L)^2 / (4 pi) = (y_cr^2 / 4) * 4G M D_LS / (c^2 D_L D_S).
    # And comoving number density n_0 = f_DM * rho_DM,0 / M. Total:
    kappa_dm = float(integrate.trapezoid(integrand, zl))  # = tau(y_cr=1) / f_DM!
    # Check benchmark: kappa_bar(z_S=1) ~ 0.03 * Omega_DM/Omega_m ~ 0.025 (Zumalacarregui+2018)!
    M_opt_pbh = 627.0
    M_opt_bh = 938.0
    f_pbh_s = interp_loglog(M_opt_pbh, bounds['M'], bounds['f_PBH_strict'])
    f_pbh_c = interp_loglog(M_opt_pbh, bounds['M'], bounds['f_PBH_cons'])
    f_bh_a = interp_loglog(M_opt_bh, bounds['M'], bounds['f_BH_all'])
    y_cr = 2.0
    # Source reweighting factor for isolated PM (2607.21834 Tab 2: Mc_det=118, q=0.48, dL=4376, a1=0.71, a2=0.49)
    f_src, comps, z_l, m1_l, m2_l = source_prior_ratio_at_mu(pop, 1.0, GW231123_UNL, GW231123_L_LOWSPIN)
    # Note: 2607.21834 computes uninformative->GWTC-5 shift of +2.24 dex (3.17 -> 5.41 in Tab 1)!
    # Plus Occam factor (log10 B_U^L ~ 3.17) and lens optical depth tau(y<2) * (dln M_Lz ~ 0.3):
    dlnM_window = 0.5  # approx posterior width in ln M_Lz relative to log-uniform [10, 1e5] (~9.2)
    tau_pbh_s = kappa_dm * f_pbh_s * y_cr**2
    tau_pbh_c = kappa_dm * f_pbh_c * y_cr**2
    tau_bh = kappa_dm * f_bh_a * y_cr**2
    # Wait: in 2607.21834, log10(B_uninfo) = 3.17, log10(source_reweight) = 5.41 - 3.17 = +2.24!
    return {
        'kappa_dm_zS0p85': kappa_dm,
        'f_PBH_strict_627': f_pbh_s,
        'f_PBH_cons_627': f_pbh_c,
        'f_BH_all_938': f_bh_a,
        'tau_y2_PBH_strict_627': tau_pbh_s,
        'tau_y2_PBH_cons_627': tau_pbh_c,
        'tau_y2_BH_938': tau_bh,
        'source_ratio_isoPL_GWTC5': f_src,
        'source_ratio_components': comps,
        'log10_Pi_iso_PBH_strict_plus_B3p17': float(np.log10(max(tau_pbh_s * f_src, 1e-300)) + 3.17),
        'log10_Pi_iso_BH_plus_B3p17': float(np.log10(max(tau_bh * f_src, 1e-300)) + 3.17),
        'cheung_2607_21834_log10O_PBH': -1.55,
        'cheung_2607_21834_log10O_BH': 2.02,
        'cheung_2607_21834_log10O_IMBH': -5.12,
    }


def integrate_binned_dphi_vec(h_vals: np.ndarray, lb: np.ndarray, dl: np.ndarray,
                              lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """Vectorized fractional-overlap bin integration for arrays lo, hi of shape (K,)."""
    ll = np.log10(np.maximum(lo, 1e-30))[:, None]
    lh = np.log10(np.maximum(hi, 1e-30))[:, None]
    ov = np.maximum(0.0, np.minimum(lh, lb[None, 1:]) - np.maximum(ll, lb[None, :-1]))
    return (ov / dl[None, :]) @ h_vals


def embedded_tau_at_mu_vec(
    cr_data: dict, i_mu: int, branch: str, kappa_p: float,
    z_L_arr: np.ndarray, m_grid: np.ndarray, df_dlnm: np.ndarray, config_key: str,
) -> np.ndarray:
    """Vectorized Poisson optical depth tau_C for an array of lens redshifts z_L_arr."""
    h_name, t_lo, t_hi = CONFIG_WINDOWS[config_key]
    h_vals = cr_data[branch][h_name][i_mu]
    if h_vals.sum() == 0.0 or kappa_p <= 0.0:
        return np.zeros(len(z_L_arr))
    lb = np.log10(cr_data['dphi_bins'])
    dl = np.diff(lb)
    mu_m = cr_data['mu_grid'][i_mu]
    T_ms = (T_E_1MSUN * 1e3) * (1.0 + z_L_arr)[:, None] * m_grid[None, :]  # (nz, nm)
    lo = (t_lo / T_ms).ravel()
    hi = (t_hi / T_ms).ravel()
    A_mat = integrate_binned_dphi_vec(h_vals, lb, dl, lo, hi).reshape(len(z_L_arr), len(m_grid))
    dlnm = np.gradient(np.log(m_grid))
    # Trapezoid weights match integrate.trapezoid exactly:
    lnm = np.log(m_grid)
    A_avg = integrate.trapezoid(A_mat * df_dlnm[None, :], lnm, axis=1)
    return (kappa_p / np.pi) * mu_m * A_avg


def embedded_tau_mono_vec(
    cr_data: dict, i_mu: int, branch: str, kappa_p: float,
    z_L_arr: np.ndarray, M_arr: np.ndarray, config_key: str,
) -> np.ndarray:
    """Vectorized Poisson optical depth matrix shape (len(z_L_arr), len(M_arr))."""
    h_name, t_lo, t_hi = CONFIG_WINDOWS[config_key]
    h_vals = cr_data[branch][h_name][i_mu]
    if h_vals.sum() == 0.0 or kappa_p <= 0.0:
        return np.zeros((len(z_L_arr), len(M_arr)))
    lb = np.log10(cr_data['dphi_bins'])
    dl = np.diff(lb)
    mu_m = cr_data['mu_grid'][i_mu]
    T_ms = (T_E_1MSUN * 1e3) * (1.0 + z_L_arr)[:, None] * M_arr[None, :]
    A_mat = integrate_binned_dphi_vec(h_vals, lb, dl, (t_lo / T_ms).ravel(), (t_hi / T_ms).ravel()).reshape(len(z_L_arr), len(M_arr))
    return (kappa_p / np.pi) * mu_m * A_mat


def embedded_tau_at_mu(
    cr_data: dict,
    i_mu: int,
    branch: str,
    kappa_p: float,
    z_L: float,
    m_grid: np.ndarray,
    df_dlnm: np.ndarray,
    config_key: str,
) -> float:
    """Exact Poisson optical depth tau_C(mu_macro, branch, z_L) in dilute limit.

    Uses mass-sheet-exact formula: tau = (kappa_p / pi) * |mu_macro| * <A_C(M, z_L)>.
    """
    h_name, t_lo, t_hi = CONFIG_WINDOWS[config_key]
    h_vals = cr_data[branch][h_name][i_mu]
    dphi_bins = cr_data['dphi_bins']
    mu_m = cr_data['mu_grid'][i_mu]
    T_1Msun_ms = T_E_1MSUN * 1e3 * (1.0 + z_L)
    A_of_m = np.empty_like(m_grid)
    for j, m in enumerate(m_grid):
        T_ms = T_1Msun_ms * m
        A_of_m[j] = integrate_binned_dphi(h_vals, dphi_bins, t_lo / T_ms, t_hi / T_ms)
    A_avg = float(integrate.trapezoid(A_of_m * df_dlnm, np.log(m_grid)))
    return (kappa_p / np.pi) * mu_m * A_avg


def embedded_tau_mono(
    cr_data: dict,
    i_mu: int,
    branch: str,
    kappa_p: float,
    z_L: float,
    M_lens: float,
    config_key: str,
) -> float:
    h_name, t_lo, t_hi = CONFIG_WINDOWS[config_key]
    h_vals = cr_data[branch][h_name][i_mu]
    dphi_bins = cr_data['dphi_bins']
    mu_m = cr_data['mu_grid'][i_mu]
    T_ms = T_E_1MSUN * 1e3 * (1.0 + z_L) * M_lens
    A = integrate_binned_dphi(h_vals, dphi_bins, t_lo / T_ms, t_hi / T_ms)
    return (kappa_p / np.pi) * mu_m * A


def compute_conditional_vs_mu(
    cr_data: dict,
    bounds: dict,
    kappa_star: float = 0.15,
    z_L: float = 0.5,
    m_bh_max: float = 27.0,
    f_rem_mass: float = 0.20,
    is_cluster: bool = False,
):
    """Tabulate conditional probability P(C | SL, mu_macro, branch) vs mu_macro for all lens families."""
    mu_grid = cr_data['mu_grid']
    m_grid = np.geomspace(0.08, max(30.0, m_bh_max * 1.1), 160)
    df_star = chabrier_remnant_mass_pdf(m_grid, f_rem_mass=f_rem_mass, m_bh_max=m_bh_max)
    # Stellar-BH-only sub-component (if 5% of remnant mass ~ 1% of total stellar mass -> check!)
    # Remnants are f_rem/(1+f_rem)=16.7% of mass; BH fraction of remnant MASS is higher than 5% by number!
    bh_norm = (5.0**(-0.5) - m_bh_max**(-0.5)) / 0.5
    m_bh_pdf = np.where((m_grid >= 5.0) & (m_grid <= m_bh_max), m_grid**2 * m_grid**(-1.5) / bh_norm, 0.0)
    # Mean mass of WD/NS/BH: 0.80*0.65 + 0.15*1.4 + 0.05*m_bh_mean
    m_bh_mean = (m_bh_max**0.5 - 5.0**0.5) / (0.5 * bh_norm)
    f_bh_of_rem = (0.05 * m_bh_mean) / (0.80 * 0.65 + 0.15 * 1.4 + 0.05 * m_bh_mean)
    f_bh_of_star = (f_rem_mass / (1.0 + f_rem_mass)) * f_bh_of_rem

    M_scan = np.geomspace(1.0, 1e4, 61)
    # For IMBHs: approximate cluster-formed NSC/GC mass density fraction relative to DM
    # (Vujeva+2026: N_IMBH = 2000 f_occ per 1e13 M_sun halo -> f_IMBH ~ 2e-7 for M=1e3 M_sun, f_occ=1;
    #  Cheung+2026 NSC mass function gives tau ~ 1e-9 at z_S=0.8 -> f_IMBH ~ 1e-8).
    f_imbh_gc = 2.0e-7  # optimistic Vujeva+2026 f_occ=1, M=1e3 M_sun
    M_imbh = 1e3

    results = {}
    for branch in ('I', 'II'):
        rows = []
        for i_mu, mu_m in enumerate(mu_grid):
            k_tot = float(cr_data[branch]['kappa'][i_mu])
            # Clamp kappa_star <= k_tot (cannot exceed total convergence; relevant for small mu_m if radial)
            k_s_eff = min(kappa_star, 0.90 * k_tot)
            k_dm = max(0.0, k_tot - k_s_eff)
            tau_tot_star = k_s_eff * mu_m
            row = {'mu_macro': float(mu_m), 'kappa_tot': k_tot, 'kappa_star': k_s_eff,
                   'kappa_dm': k_dm, 'tau_eff_star': float(tau_tot_star)}
            for cfg in CONFIG_WINDOWS:
                t_st = embedded_tau_at_mu(cr_data, i_mu, branch, k_s_eff, z_L, m_grid, df_star, cfg)
                p_st = float(1.0 - np.exp(-t_st))
                row[f'star_tau_{cfg}'] = float(t_st)
                row[f'star_p_{cfg}'] = p_st
                # Optimal PBH (strict & conservative) and general BH
                best_ps, best_pc, best_bh, best_m_ps, best_m_bh = 0.0, 0.0, 0.0, 0.0, 0.0
                best_per_f = 0.0
                best_m_per_f = 0.0
                for Ml in M_scan:
                    t_unit = embedded_tau_mono(cr_data, i_mu, branch, k_dm, z_L, Ml, cfg)
                    if t_unit > best_per_f:
                        best_per_f = t_unit
                        best_m_per_f = float(Ml)
                    fs = interp_loglog(Ml, bounds['M'], bounds['f_PBH_strict'])
                    fc = interp_loglog(Ml, bounds['M'], bounds['f_PBH_cons'])
                    fb = interp_loglog(Ml, bounds['M'], bounds['f_BH_all'])
                    ps = 1.0 - np.exp(-fs * t_unit)
                    pc = 1.0 - np.exp(-fc * t_unit)
                    pb = 1.0 - np.exp(-fb * t_unit)
                    if ps > best_ps:
                        best_ps, best_m_ps = float(ps), float(Ml)
                    if pc > best_pc:
                        best_pc = float(pc)
                    if pb > best_bh:
                        best_bh, best_m_bh = float(pb), float(Ml)
                row[f'pbh_strict_p_{cfg}'] = best_ps
                row[f'pbh_strict_Mopt_{cfg}'] = best_m_ps
                row[f'pbh_cons_p_{cfg}'] = best_pc
                row[f'bh_all_p_{cfg}'] = best_bh
                row[f'bh_all_Mopt_{cfg}'] = best_m_bh
                row[f'dm_unit_tau_{cfg}'] = float(best_per_f)
                row[f'dm_unit_Mopt_{cfg}'] = best_m_per_f
                t_im = embedded_tau_mono(cr_data, i_mu, branch, k_dm * f_imbh_gc, z_L, M_imbh, cfg)
                row[f'imbh_gc_p_{cfg}'] = float(1.0 - np.exp(-t_im))
            rows.append(row)
        results[branch] = rows
    return results


def _trapz_up_to(y: np.ndarray, x: np.ndarray, x_cut: float, axis: int = 0):
    """Exact trapezoid integral of y(x) over [x[0], min(x[-1], x_cut)] with linear endpoint interpolation."""
    if x_cut <= x[0]:
        if y.ndim == 1:
            return 0.0
        return np.zeros(y.shape[1], dtype=float)
    if x_cut >= x[-1] - 1e-12:
        return integrate.trapezoid(y, x, axis=axis)
    idx = int(np.searchsorted(x, x_cut, side='right')) - 1
    if abs(x[idx] - x_cut) < 1e-12:
        xs = x[:idx + 1]
        ys = y[:idx + 1]
    else:
        t = (x_cut - x[idx]) / (x[idx + 1] - x[idx])
        y_cut = (1.0 - t) * y[idx] + t * y[idx + 1]
        xs = np.append(x[:idx + 1], x_cut)
        if y.ndim == 1:
            ys = np.append(y[:idx + 1], y_cut)
        else:
            ys = np.vstack([y[:idx + 1], y_cut[None, :]])
    val = integrate.trapezoid(ys, xs, axis=axis)
    return float(val) if y.ndim == 1 else val


def compute_marginal_and_gw231123_odds(
    cr_data: dict,
    bounds: dict,
    pop: BBHPopulation,
    det: O4DetectorNetwork,
    gal: GalaxySISPopulation,
    cl: ClusterNFWPopulation,
    kappa_star_gal: float = 0.15,
    kappa_star_cl: float = 0.01,
    m_bh_max: float = 27.0,
    f_rem_mass: float = 0.20,
    unl: dict = GW231123_UNL,
    lns: dict = GW231123_L,
    n_mc_event: int = 80000,
    n_z_sl: int = 40,
    seed: int = 202612,
    radial_kappa_star: bool = False,
):
    """Compute:
      (A) Event-level marginal prior odds Pi_event(C) = R_L,det(C) / R_U,det (with O4 H1-L1 P_det)
      (B) GW231123-conditioned Bayesian prior odds Pi_GW231123(C) integrated over mu_macro,
          AND differential d(Pi_GW231123)/d(log10 mu_macro) curve!
    """
    rng = np.random.default_rng(seed)
    mu_grid = cr_data['mu_grid']
    lnmu = np.log(mu_grid)
    m_grid = np.geomspace(0.08, max(30.0, m_bh_max * 1.1), 120)
    df_star = chabrier_remnant_mass_pdf(m_grid, f_rem_mass=f_rem_mass, m_bh_max=m_bh_max)
    M_scan = np.geomspace(1.0, 1e4, 49)
    f_imbh_gc = 2.0e-7
    f_imbh_nsc = 1.0e-8  # Cheung+2026 order-of-magnitude match

    # Exact quadrature for R_U_det on fine z grid (eliminates 10% MC shot noise from rare low-z draws!)
    # Retain MC sampling check solely for R_tot_yr cross-check.
    _, r_tot = pop.sample_z(rng, 10, z_max=6.0)
    z_u_grid = np.unique(np.concatenate([np.geomspace(1e-3, 0.5, 40), np.linspace(0.5, 3.0, 40)]))
    n_u_m = max(20000, n_mc_event // 4)
    m1_u, m2_u = pop.sample_m1_m2(rng, n_u_m)
    pdet_u_z = np.empty(len(z_u_grid))
    for iz, z in enumerate(z_u_grid):
        r1_u = det.rho_opt_1mpc_vec(m1_u * (1.0 + z), m2_u * (1.0 + z)) / COSMO.dL(z)
        pdet_u_z[iz] = float(np.mean(det.p_det(r1_u)))
    R_U_det = float(integrate.trapezoid(pop.dN_dz_yr(z_u_grid) * pdet_u_z, z_u_grid))

    # Precompute tau_SL(z_S) and cluster tau_10(z_S) on a smooth grid once (memoized!)
    zs_grid = np.linspace(0.05, 5.5, n_z_sl)
    tau_gal_z = np.array([gal.tau_sl(z) for z in zs_grid])
    tau_cl10_z = np.array([cl.tau_mu_gt_10(z, 10.0) for z in zs_grid])
    zl_mean_z = np.array([
        float(integrate.trapezoid(
            np.linspace(0, z, 60) * gal.p_zl_given_zs_sl(np.linspace(0, z, 60), z),
            np.linspace(0, z, 60)
        )) for z in zs_grid
    ])
    _cl10_interp = lambda z: float(np.interp(z, zs_grid, tau_cl10_z))
    _zl_interp = lambda z: float(np.interp(z, zs_grid, zl_mean_z))

    # Precompute detection-averaged P_det(z_S, mu_macro) using fixed sample of (m1, m2)
    n_m_avg = 8000
    m1_a, m2_a = pop.sample_m1_m2(rng, n_m_avg)
    rho1_mat = np.empty((len(zs_grid), n_m_avg))
    for iz, z in enumerate(zs_grid):
        rho1_mat[iz] = det.rho_opt_1mpc_vec(m1_a * (1.0 + z), m2_a * (1.0 + z)) / COSMO.dL(z)
    pdet_z_mu = np.empty((len(zs_grid), len(mu_grid)))
    for im, mu_m in enumerate(mu_grid):
        pdet_z_mu[:, im] = np.mean(det.p_det(rho1_mat * np.sqrt(mu_m)), axis=1)
    dndz_grid = pop.dN_dz_yr(zs_grid)

    def get_k_star(lens_env, k_tot):
        base = kappa_star_gal if lens_env == 'galaxy' else kappa_star_cl
        if radial_kappa_star and lens_env == 'galaxy':
            return min(0.90 * k_tot, base * (2.0 * k_tot)**1.0)
        return min(0.90 * k_tot, base)

    out = {
        'R_U_det_yr': R_U_det,
        'R_tot_yr': r_tot,
        'environments': {},
    }
    cfgs_eval = ['2_broad', '2_vuj', '2_gw', '2_gw_sp', '2_goyal', '3_any', '3_ssd', '3_full']

    # Precompute bound vectors on M_scan once
    fs_arr = np.array([interp_loglog(M, bounds['M'], bounds['f_PBH_strict']) for M in M_scan])
    fc_arr = np.array([interp_loglog(M, bounds['M'], bounds['f_PBH_cons']) for M in M_scan])
    fa_arr = np.array([interp_loglog(M, bounds['M'], bounds['f_BH_all']) for M in M_scan])
    fn_arr = np.array([interp_loglog(M, bounds['M'], bounds['f_BH_noLeoI']) for M in M_scan])
    lgmu = np.log10(mu_grid)

    for lens_env in ('galaxy', 'cluster'):
        ks_base = kappa_star_gal if lens_env == 'galaxy' else kappa_star_cl
        mu_cut_star = 1.0 / max(ks_base, 1e-30)
        lgmu_cut_star = float(np.log10(mu_cut_star))
        lnmu_cut_star = float(np.log(mu_cut_star))
        env_out = {
            'kappa_star_base': ks_base,
            'mu_cut_controlled_dilute': mu_cut_star,
            'R_SL_det_yr': {},
            'event_prior_odds': {},
            'event_prior_odds_ctrl': {},
            'P_cond_SL_det': {},
            'gw231123': {},
        }
        for branch in ('I', 'II'):
            # Total discrete convergence kappa_tot * mu <= 1 cutoff (relevant for unit DM f=1)
            # For Type I SIS, kappa_tot = 0.5*(1 - 1/mu) -> kappa_tot*mu = 0.5*(mu - 1) <= 1 => mu <= 3.0.
            # For Type II SIS, kappa_tot = 0.5*(1 + 1/mu) -> kappa_tot*mu = 0.5*(mu + 1) <= 1 => mu <= 1.0 (below grid!).
            ktot_mu = cr_data[branch]['kappa'] * mu_grid
            if np.any(ktot_mu <= 1.0):
                mu_cut_tot = float(np.interp(1.0, ktot_mu, mu_grid)) if ktot_mu[-1] > 1.0 else float(mu_grid[-1])
            else:
                mu_cut_tot = 0.0
            lgmu_cut_tot = float(np.log10(mu_cut_tot)) if mu_cut_tot > 0 else -1e9
            if lens_env == 'galaxy':
                dtau_dlnmu = np.array([mu_grid * gal.dtau_dmu(mu_grid, z, branch) for z in zs_grid])
            else:
                dtau_dlnmu = np.array([
                    mu_grid * (0.5 * 2.0 * tau_cl10_z[iz] * 100.0 / mu_grid**3) * (mu_grid >= 5.0)
                    for iz in range(len(zs_grid))
                ])
            dR_sl_dlnmu = integrate.trapezoid(dndz_grid[:, None] * dtau_dlnmu * pdet_z_mu, zs_grid, axis=0)
            R_sl = float(integrate.trapezoid(dR_sl_dlnmu, lnmu))
            env_out['R_SL_det_yr'][branch] = R_sl

            src_ratio = np.empty(len(mu_grid))
            src_mass = np.empty(len(mu_grid))
            src_zvol = np.empty(len(mu_grid))
            src_spin = np.empty(len(mu_grid))
            zs_gw = np.empty(len(mu_grid))
            m1_gw = np.empty(len(mu_grid))
            m2_gw = np.empty(len(mu_grid))
            dtau_gw_dlnmu = np.empty(len(mu_grid))
            zl_gw = np.empty(len(mu_grid))
            for im, mu_m in enumerate(mu_grid):
                sr, comps, zs_i, m1_i, m2_i = source_prior_ratio_at_mu(pop, mu_m, unl, lns)
                src_ratio[im] = sr
                src_mass[im] = comps['mass']
                src_zvol[im] = comps['z_vol']
                src_spin[im] = comps['spin']
                zs_gw[im] = zs_i
                m1_gw[im] = m1_i
                m2_gw[im] = m2_i
                if lens_env == 'galaxy':
                    dtau_gw_dlnmu[im] = mu_m * float(gal.dtau_dmu(mu_m, zs_i, branch))
                else:
                    dtau_gw_dlnmu[im] = (mu_m * 0.5 * 2.0 * _cl10_interp(zs_i) * 100.0 / mu_m**3) if mu_m >= 5.0 else 0.0
                zl_gw[im] = _zl_interp(zs_i)

            base_gw_dlog10mu = np.log(10.0) * dtau_gw_dlnmu * src_ratio
            k_tot_arr = cr_data[branch]['kappa']
            k_s_arr = np.array([get_k_star(lens_env, float(kt)) for kt in k_tot_arr])
            k_d_arr = np.maximum(0.0, k_tot_arr - k_s_arr)
            # Determine actual kappa_star * mu <= 1 cutoff (handles radial_kappa_star too!)
            ksmu_arr = k_s_arr * mu_grid
            if not radial_kappa_star:
                mu_cut_eff = mu_cut_star
            elif np.any(ksmu_arr <= 1.0):
                mu_cut_eff = float(np.interp(1.0, ksmu_arr, mu_grid)) if ksmu_arr[-1] > 1.0 else float(mu_grid[-1])
            else:
                mu_cut_eff = 0.0
            lgmu_cut_eff = float(np.log10(mu_cut_eff)) if mu_cut_eff > 0 else -1e9
            lnmu_cut_eff = float(np.log(mu_cut_eff)) if mu_cut_eff > 0 else -1e9

            br_gw = {
                'mu_grid': mu_grid.tolist(),
                'mu_cut_controlled_dilute': mu_cut_eff,
                'kappa_star_mu': ksmu_arr.tolist(),
                'z_S': zs_gw.tolist(),
                'm1_src': m1_gw.tolist(),
                'm2_src': m2_gw.tolist(),
                'source_ratio': src_ratio.tolist(),
                'source_mass_fac': src_mass.tolist(),
                'source_zvol_fac': src_zvol.tolist(),
                'source_spin_fac': src_spin.tolist(),
                'dtau_SL_dlog10mu': (np.log(10.0) * dtau_gw_dlnmu).tolist(),
                'Pi_SL_only_dlog10mu': base_gw_dlog10mu.tolist(),
                'Pi_SL_only_total': float(integrate.trapezoid(base_gw_dlog10mu, lgmu)),
                'Pi_SL_only_ctrl': float(_trapz_up_to(base_gw_dlog10mu, lgmu, lgmu_cut_eff)),
                'configs': {},
            }

            M_imbh_arr = np.array([1000.0])

            for cfg in cfgs_eval:
                p_star_zmu = np.empty((len(zs_grid), len(mu_grid)))
                p_star_gw = np.empty(len(mu_grid))
                p_imbh_gc_gw = np.empty(len(mu_grid))
                p_imbh_nsc_gw = np.empty(len(mu_grid))
                tu_mat = np.empty((len(mu_grid), len(M_scan)))
                for im in range(len(mu_grid)):
                    ts_z = embedded_tau_at_mu_vec(cr_data, im, branch, k_s_arr[im], zl_mean_z, m_grid, df_star, cfg)
                    p_star_zmu[:, im] = 1.0 - np.exp(-ts_z)
                    ts_g = embedded_tau_at_mu_vec(cr_data, im, branch, k_s_arr[im], zl_gw[im:im+1], m_grid, df_star, cfg)[0]
                    p_star_gw[im] = 1.0 - np.exp(-ts_g)
                    ti_1 = embedded_tau_mono_vec(cr_data, im, branch, k_d_arr[im], zl_gw[im:im+1], M_imbh_arr, cfg)[0, 0]
                    p_imbh_gc_gw[im] = 1.0 - np.exp(-ti_1 * f_imbh_gc)
                    p_imbh_nsc_gw[im] = 1.0 - np.exp(-ti_1 * f_imbh_nsc)
                    tu_mat[im] = embedded_tau_mono_vec(cr_data, im, branch, k_d_arr[im], zl_gw[im:im+1], M_scan, cfg)[0]

                dR_star_dlnmu = integrate.trapezoid(dndz_grid[:, None] * dtau_dlnmu * pdet_z_mu * p_star_zmu, zs_grid, axis=0)
                R_star = float(integrate.trapezoid(dR_star_dlnmu, lnmu))
                R_star_ctrl = float(_trapz_up_to(dR_star_dlnmu, lnmu, lnmu_cut_eff))
                env_out['event_prior_odds'].setdefault('stars_rem', {})[f'{branch}_{cfg}'] = R_star / R_U_det
                env_out['event_prior_odds_ctrl'].setdefault('stars_rem', {})[f'{branch}_{cfg}'] = R_star_ctrl / R_U_det
                env_out['P_cond_SL_det'].setdefault('stars_rem', {})[f'{branch}_{cfg}'] = R_star / max(R_sl, 1e-300)

                pi_star_d = base_gw_dlog10mu * p_star_gw
                pi_imbh_gc_d = base_gw_dlog10mu * p_imbh_gc_gw
                pi_imbh_nsc_d = base_gw_dlog10mu * p_imbh_nsc_gw

                # Vectorized optimization over M_scan (axis=1) for full integral AND controlled kappa_*|mu|<=1
                best = {}
                for name, f_vec in [('pbh_strict', fs_arr), ('pbh_cons', fc_arr),
                                    ('bh_all', fa_arr), ('bh_noLeoI', fn_arr),
                                    ('dm_unit', np.ones_like(M_scan))]:
                    p_mat = 1.0 - np.exp(-tu_mat * f_vec[None, :])  # (nmu, nM)
                    integrand_mat = base_gw_dlog10mu[:, None] * p_mat
                    vals_full = integrate.trapezoid(integrand_mat, lgmu, axis=0)
                    j_opt = int(np.argmax(vals_full))
                    ctrl_at_opt = float(_trapz_up_to(integrand_mat[:, j_opt], lgmu, lgmu_cut_eff))
                    vals_ctrl = _trapz_up_to(integrand_mat, lgmu, lgmu_cut_eff, axis=0)
                    j_ctrl = int(np.argmax(vals_ctrl))
                    best[name] = {
                        'full': float(vals_full[j_opt]),
                        'Mopt': float(M_scan[j_opt]),
                        'p_opt': p_mat[:, j_opt],
                        'ctrl_at_Mopt': ctrl_at_opt,
                        'ctrl_reopt': float(vals_ctrl[j_ctrl]),
                        'ctrl_Mopt': float(M_scan[j_ctrl]),
                    }
                    if name == 'dm_unit':
                        best[name]['ctrl_disc_at_Mopt'] = float(_trapz_up_to(integrand_mat[:, j_opt], lgmu, lgmu_cut_tot))

                for name, M_use, f_use in [
                    ('pbh_strict', best['pbh_strict']['Mopt'], interp_loglog(best['pbh_strict']['Mopt'], bounds['M'], bounds['f_PBH_strict'])),
                    ('pbh_cons', best['pbh_cons']['Mopt'], interp_loglog(best['pbh_cons']['Mopt'], bounds['M'], bounds['f_PBH_cons'])),
                    ('bh_all', best['bh_all']['Mopt'], interp_loglog(best['bh_all']['Mopt'], bounds['M'], bounds['f_BH_all'])),
                    ('imbh_gc', 1000.0, f_imbh_gc),
                ]:
                    p_ev = np.empty((len(zs_grid), len(mu_grid)))
                    Mu_arr = np.array([M_use])
                    for im in range(len(mu_grid)):
                        t_z = embedded_tau_mono_vec(cr_data, im, branch, k_d_arr[im] * f_use, zl_mean_z, Mu_arr, cfg)[:, 0]
                        p_ev[:, im] = 1.0 - np.exp(-t_z)
                    dR_ev = integrate.trapezoid(dndz_grid[:, None] * dtau_dlnmu * pdet_z_mu * p_ev, zs_grid, axis=0)
                    R_ev = float(integrate.trapezoid(dR_ev, lnmu))
                    R_ev_ctrl = float(_trapz_up_to(dR_ev, lnmu, lnmu_cut_eff))
                    env_out['event_prior_odds'].setdefault(name, {})[f'{branch}_{cfg}'] = R_ev / R_U_det
                    env_out['event_prior_odds_ctrl'].setdefault(name, {})[f'{branch}_{cfg}'] = R_ev_ctrl / R_U_det
                    env_out['P_cond_SL_det'].setdefault(name, {})[f'{branch}_{cfg}'] = R_ev / max(R_sl, 1e-300)

                st_tot = float(integrate.trapezoid(pi_star_d, lgmu))
                st_ctrl = float(_trapz_up_to(pi_star_d, lgmu, lgmu_cut_eff))
                igc_tot = float(integrate.trapezoid(pi_imbh_gc_d, lgmu))
                igc_ctrl = float(_trapz_up_to(pi_imbh_gc_d, lgmu, lgmu_cut_eff))
                insc_tot = float(integrate.trapezoid(pi_imbh_nsc_d, lgmu))
                insc_ctrl = float(_trapz_up_to(pi_imbh_nsc_d, lgmu, lgmu_cut_eff))

                br_gw['configs'][cfg] = {
                    'stars_rem_total': st_tot,
                    'stars_rem_ctrl': st_ctrl,
                    'stars_rem_dlog10mu': pi_star_d.tolist(),
                    'stars_rem_p_cond': p_star_gw.tolist(),
                    'imbh_gc_total': igc_tot,
                    'imbh_gc_ctrl': igc_ctrl,
                    'imbh_nsc_total': insc_tot,
                    'imbh_nsc_ctrl': insc_ctrl,
                    'pbh_strict_total': best['pbh_strict']['full'],
                    'pbh_strict_Mopt': best['pbh_strict']['Mopt'],
                    'pbh_strict_ctrl': best['pbh_strict']['ctrl_at_Mopt'],
                    'pbh_strict_ctrl_reopt': best['pbh_strict']['ctrl_reopt'],
                    'pbh_strict_ctrl_Mopt': best['pbh_strict']['ctrl_Mopt'],
                    'pbh_cons_total': best['pbh_cons']['full'],
                    'pbh_cons_Mopt': best['pbh_cons']['Mopt'],
                    'pbh_cons_ctrl': best['pbh_cons']['ctrl_at_Mopt'],
                    'pbh_cons_ctrl_reopt': best['pbh_cons']['ctrl_reopt'],
                    'pbh_cons_ctrl_Mopt': best['pbh_cons']['ctrl_Mopt'],
                    'bh_all_total': best['bh_all']['full'],
                    'bh_all_Mopt': best['bh_all']['Mopt'],
                    'bh_all_ctrl': best['bh_all']['ctrl_at_Mopt'],
                    'bh_all_ctrl_reopt': best['bh_all']['ctrl_reopt'],
                    'bh_all_ctrl_Mopt': best['bh_all']['ctrl_Mopt'],
                    'bh_noLeoI_total': best['bh_noLeoI']['full'],
                    'bh_noLeoI_Mopt': best['bh_noLeoI']['Mopt'],
                    'bh_noLeoI_ctrl': best['bh_noLeoI']['ctrl_at_Mopt'],
                    'bh_noLeoI_ctrl_reopt': best['bh_noLeoI']['ctrl_reopt'],
                    'bh_noLeoI_ctrl_Mopt': best['bh_noLeoI']['ctrl_Mopt'],
                    'dm_unit_total': best['dm_unit']['full'],
                    'dm_unit_Mopt': best['dm_unit']['Mopt'],
                    'dm_unit_ctrl': best['dm_unit']['ctrl_at_Mopt'],
                    'dm_unit_ctrl_disc': best['dm_unit']['ctrl_disc_at_Mopt'],
                    'pbh_strict_dlog10mu': (base_gw_dlog10mu * best['pbh_strict']['p_opt']).tolist(),
                    'bh_all_dlog10mu': (base_gw_dlog10mu * best['bh_all']['p_opt']).tolist(),
                }
            env_out['gw231123'][branch] = br_gw
        out['environments'][lens_env] = env_out
    return out


def compute_three_image_box_sensitivity(
    bounds: dict, pop: BBHPopulation, gal: GalaxySISPopulation, cl: ClusterNFWPopulation,
    N1: int = 600, N2: int = 500,
) -> list[dict]:
    """Compute single-perturber Type I 3_full sliver cross-sections and dilute/controlled odds
    for the exact stated NRSur 90% CI box vs rounding-widened and relaxed boxes.
    """
    dphi_bins = np.geomspace(1e-2, 300.0, 73)
    lb = np.log10(dphi_bins)
    dl = np.diff(lb)
    mu_grid = np.array([
        2.2, 4.0, 1.0 / 0.15, 10.0, 22.0, 48.0, 60.0, 70.0, 75.0, 80.0, 90.0,
        100.0, 125.0, 150.0, 220.0, 320.0, 550.0, 1000.0
    ])
    lgmu = np.log10(mu_grid)
    m_grid = np.geomspace(0.08, 30.0, 120)
    df_star = chabrier_remnant_mass_pdf(m_grid, f_rem_mass=0.20, m_bh_max=27.0)
    M_scan = np.geomspace(1.0, 1e4, 49)
    fs_arr = np.array([interp_loglog(M, bounds['M'], bounds['f_PBH_strict']) for M in M_scan])
    fc_arr = np.array([interp_loglog(M, bounds['M'], bounds['f_PBH_cons']) for M in M_scan])
    fa_arr = np.array([interp_loglog(M, bounds['M'], bounds['f_BH_all']) for M in M_scan])
    fn_arr = np.array([interp_loglog(M, bounds['M'], bounds['f_BH_noLeoI']) for M in M_scan])

    zs_grid = np.linspace(0.05, 5.5, 40)
    tau_cl10_z = np.array([cl.tau_mu_gt_10(z, 10.0) for z in zs_grid])
    zl_mean_z = np.array([
        float(integrate.trapezoid(
            np.linspace(0, z, 60) * gal.p_zl_given_zs_sl(np.linspace(0, z, 60), z),
            np.linspace(0, z, 60)
        )) for z in zs_grid
    ])
    src_ratio = np.empty(len(mu_grid))
    dtau_gal = np.empty(len(mu_grid))
    dtau_cl = np.empty(len(mu_grid))
    zl_gw = np.empty(len(mu_grid))
    for im, mu_m in enumerate(mu_grid):
        sr, _, zs_i, _, _ = source_prior_ratio_at_mu(pop, mu_m)
        src_ratio[im] = sr
        dtau_gal[im] = mu_m * float(gal.dtau_dmu(mu_m, zs_i, 'I'))
        dtau_cl[im] = (mu_m * 0.5 * 2.0 * float(np.interp(zs_i, zs_grid, tau_cl10_z)) * 100.0 / mu_m**3) if mu_m >= 5.0 else 0.0
        zl_gw[im] = float(np.interp(zs_i, zs_grid, zl_mean_z))
    base_gal = np.log(10.0) * dtau_gal * src_ratio
    base_cl = np.log(10.0) * dtau_cl * src_ratio
    T_1Msun_ms = T_E_1MSUN * 1e3

    boxes = [
        ('exact_NRSur90',      0.12,  0.490, 0.010, 0.090),
        ('mu21_edge_0p495',    0.12,  0.495, 0.010, 0.090),
        ('rounding_2dec',      0.115, 0.495, 0.005, 0.095),
        ('relaxed_XPNR_like',  0.10,  0.520, 0.005, 0.100),
    ]
    rows = []
    for box_name, m21_lo, m21_hi, m31_lo, m31_hi in boxes:
        corner = cr.exact_type1_corner(m21_hi, m31_lo)
        p_st_gal = np.zeros(len(mu_grid))
        p_st_cl = np.zeros(len(mu_grid))
        tu_gal = np.zeros((len(mu_grid), len(M_scan)))
        tu_cl = np.zeros((len(mu_grid), len(M_scan)))
        max_A = 0.0
        max_r_grid = 0.0
        for im, mu_m in enumerate(mu_grid):
            a = 1.0 / mu_m
            if a > 0.025:
                continue
            # Focused high-resolution domain covering the entire r >= 1 corner neighborhood
            y1m = max(0.25, 2.5 * np.sqrt(a))
            y2m = 2.0
            r = cr.compute_cr_catalog(
                a, 1.0, y1m, y2m, N1, N2, dphi_bins,
                m21_lo=m21_lo, m21_hi=m21_hi, m31_lo=m31_lo, m31_hi=m31_hi,
                r_lo=1.0, r_hi=3.0, use_bl_y1=True, s1max=1.5, use_2d_strips=False
            )
            h3 = r[6]
            A3 = float(h3.sum())
            if A3 > max_A:
                max_A = A3
            if float(r[13]) > max_r_grid:
                max_r_grid = float(r[13])
            if A3 > 0.0:
                k_tot = 0.5 * (1.0 - 1.0 / mu_m)
                T_ms = T_1Msun_ms * (1.0 + zl_gw[im]) * m_grid
                A_m = integrate_binned_dphi_vec(h3, lb, dl, 15.0 / T_ms, 28.0 / T_ms)
                A_star_avg = float(integrate.trapezoid(A_m * df_star, np.log(m_grid)))
                T_M = T_1Msun_ms * (1.0 + zl_gw[im]) * M_scan
                A_M = integrate_binned_dphi_vec(h3, lb, dl, 15.0 / T_M, 28.0 / T_M)
                p_st_gal[im] = 1.0 - np.exp(-(0.15 / np.pi) * mu_m * A_star_avg)
                p_st_cl[im] = 1.0 - np.exp(-(0.01 / np.pi) * mu_m * A_star_avg)
                tu_gal[im] = (max(0.0, k_tot - 0.15) / np.pi) * mu_m * A_M
                tu_cl[im] = (max(0.0, k_tot - 0.01) / np.pi) * mu_m * A_M

        def opt_val(base, tu, f_vec, lg_cut=None):
            mat = base[:, None] * (1.0 - np.exp(-tu * f_vec[None, :]))
            vals = integrate.trapezoid(mat, lgmu, axis=0)
            j = int(np.argmax(vals))
            if lg_cut is None:
                return float(vals[j]), float(M_scan[j]) if vals[j] > 0 else 0.0
            return float(_trapz_up_to(mat[:, j], lgmu, lg_cut)), float(M_scan[j]) if vals[j] > 0 else 0.0

        gal_st = float(integrate.trapezoid(base_gal * p_st_gal, lgmu))
        gal_pbh_s, _ = opt_val(base_gal, tu_gal, fs_arr)
        gal_pbh_c, m_pc = opt_val(base_gal, tu_gal, fc_arr)
        gal_bh_a, m_ba = opt_val(base_gal, tu_gal, fa_arr)
        gal_bh_nl, m_bn = opt_val(base_gal, tu_gal, fn_arr)
        cl_bh_nl, _ = opt_val(base_cl, tu_cl, fn_arr)
        cl_bh_nl_ctrl, _ = opt_val(base_cl, tu_cl, fn_arr, lg_cut=2.0)  # mu <= 100
        cl_pbh_c_ctrl, _ = opt_val(base_cl, tu_cl, fc_arr, lg_cut=2.0)

        rows.append({
            'box': box_name,
            'mu21_lo': m21_lo, 'mu21_hi': m21_hi, 'mu31_lo': m31_lo, 'mu31_hi': m31_hi,
            'exact_corner_a_over_b': corner['a_over_b'],
            'exact_corner_mu_SIS': 1.0 / corner['a_over_b'],
            'exact_corner_dphi21': corner['dphi21'],
            'exact_corner_r': corner['r'],
            'grid_max_r': max_r_grid,
            'max_A_3full': max_A,
            'gal_I_dilute_stars': gal_st,
            'gal_I_dilute_pbh_strict': gal_pbh_s,
            'gal_I_dilute_pbh_cons': gal_pbh_c,
            'gal_I_dilute_bh_all': gal_bh_a,
            'gal_I_dilute_bh_noLeoI': gal_bh_nl,
            'gal_I_ctrl_all_species': 0.0,
            'cl_I_dilute_bh_noLeoI': cl_bh_nl,
            'cl_I_ctrl_bh_noLeoI': cl_bh_nl_ctrl,
            'cl_I_ctrl_pbh_cons': cl_pbh_c_ctrl,
        })
    return rows


def compute_sensitivity_suite(cr_data: dict, bounds: dict, gal: GalaxySISPopulation, cl: ClusterNFWPopulation):
    """Test sensitivity of GW231123 embedded prior odds to population, PSD, IMF, and mass-sheet assumptions."""
    det_lo = O4DetectorNetwork(os.path.join(HERE, 'data', 'aligo_O4low.txt'), snr_thresh=12.0)
    scenarios = [
        ('fiducial_GWTC5',       dict(alpha2=5.4, beta_q=1.0, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 27.0, False, GW231123_L),
        ('alpha2_low_3p8',       dict(alpha2=3.8, beta_q=1.0, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 27.0, False, GW231123_L),
        ('alpha2_high_6p8',      dict(alpha2=6.8, beta_q=1.0, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 27.0, False, GW231123_L),
        ('alpha2_4p8_FullPop',   dict(alpha2=4.8, beta_q=1.0, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 27.0, False, GW231123_L),
        ('m_high_200',           dict(alpha2=5.4, beta_q=1.0, spin_mode='trunc_gauss', m_high=200.0, redshift_mode='madau_dickinson'), 0.15, 27.0, False, GW231123_L),
        ('m_high_500',           dict(alpha2=5.4, beta_q=1.0, spin_mode='trunc_gauss', m_high=500.0, redshift_mode='madau_dickinson'), 0.15, 27.0, False, GW231123_L),
        ('beta_q_0p3',           dict(alpha2=5.4, beta_q=0.3, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 27.0, False, GW231123_L),
        ('beta_q_1p8',           dict(alpha2=5.4, beta_q=1.8, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 27.0, False, GW231123_L),
        ('spin_TGMM_15pct_hi',   dict(alpha2=5.4, beta_q=1.0, spin_mode='tgmm',        m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 27.0, False, GW231123_L),
        ('spin_flat',            dict(alpha2=5.4, beta_q=1.0, spin_mode='flat',        m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 27.0, False, GW231123_L),
        ('redshift_PL_zmax4',    dict(alpha2=5.4, beta_q=1.0, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='powerlaw', z_max_pl=4.0), 0.15, 27.0, False, GW231123_L),
        ('kstar_0p05',           dict(alpha2=5.4, beta_q=1.0, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.05, 27.0, False, GW231123_L),
        ('kstar_0p25',           dict(alpha2=5.4, beta_q=1.0, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.25, 27.0, False, GW231123_L),
        ('kstar_radial',         dict(alpha2=5.4, beta_q=1.0, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 27.0, True,  GW231123_L),
        ('m_bh_max_50',          dict(alpha2=5.4, beta_q=1.0, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 50.0, False, GW231123_L),
        ('m_bh_max_80',          dict(alpha2=5.4, beta_q=1.0, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 80.0, False, GW231123_L),
        ('fixed_dLeff_2099',     dict(alpha2=5.4, beta_q=1.0, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 27.0, False, GW231123_L_FIXED_DL),
        ('lowspin_4376',         dict(alpha2=5.4, beta_q=1.0, spin_mode='trunc_gauss', m_high=300.0, redshift_mode='madau_dickinson'), 0.15, 27.0, False, GW231123_L_LOWSPIN),
    ]
    rows = []
    for name, pkw, ks, mbh, rad, lns in scenarios:
        pop = BBHPopulation(**pkw)
        res = compute_marginal_and_gw231123_odds(
            cr_data, bounds, pop, det_lo, gal, cl,
            kappa_star_gal=ks, m_bh_max=mbh, lns=lns,
            n_mc_event=15000, n_z_sl=20, seed=777, radial_kappa_star=rad
        )
        g = res['environments']['galaxy']['gw231123']
        rows.append({
            'scenario': name,
            'I_SL_only': g['I']['Pi_SL_only_total'],
            'II_SL_only': g['II']['Pi_SL_only_total'],
            'I_2gw_stars': g['I']['configs']['2_gw']['stars_rem_total'],
            'I_2gw_stars_ctrl': g['I']['configs']['2_gw']['stars_rem_ctrl'],
            'II_2gw_stars': g['II']['configs']['2_gw']['stars_rem_total'],
            'I_2gw_sp_stars': g['I']['configs']['2_gw_sp']['stars_rem_total'],
            'I_2gw_pbh_cons': g['I']['configs']['2_gw']['pbh_cons_total'],
            'I_2gw_pbh_cons_ctrl': g['I']['configs']['2_gw']['pbh_cons_ctrl'],
            'I_2gw_pbh_strict': g['I']['configs']['2_gw']['pbh_strict_total'],
            'I_2gw_bh_all': g['I']['configs']['2_gw']['bh_all_total'],
            'I_2gw_bh_all_ctrl': g['I']['configs']['2_gw']['bh_all_ctrl'],
            'I_2broad_stars': g['I']['configs']['2_broad']['stars_rem_total'],
            'I_3ssd_stars': g['I']['configs']['3_ssd']['stars_rem_total'],
            'I_3ssd_bh_all': g['I']['configs']['3_ssd']['bh_all_total'],
            'I_3full_bh_all': g['I']['configs']['3_full']['bh_all_total'],
            'ev_I_2gw_stars': res['environments']['galaxy']['event_prior_odds']['stars_rem']['I_2_gw'],
        })
    return rows
