"""Parametric population-distinguishability study for PC-009008.

Compares rival PBH formation mechanisms in an overlapping stellar-mass window
m in [1, 100] M_sun (explicitly noting that concrete lattice-calibrated Q-ball
PBH models such as Kasuya et al. 2025, arXiv:2511.17075, predict asteroid masses
1e-15 to 5e-12 M_sun, so the LVK/3G comparison here is a parametric template
study):
  - Model A (horizon-reentry collapse): negligible birth spin (a_0 ~ 1e-3),
    evolved under Bondi/Salpeter thin-disk accretion spin-up (De Luca et al.
    2020, arXiv:2003.02778) and a fraction f_core of 1g+1g->2g dynamical
    capture/core mergers (Hofmann, Barausse & Rezzolla 2016, arXiv:1605.01938;
    motivated by Barcelo-Sastre & Garcia-Bellido 2026, arXiv:2609.01331).
    Mass template: critical-collapse low-mass tail m^(1/gamma) (gamma=0.36)
    with log-normal peak.
  - Model B (subhorizon scalar-lump / Q-ball collapse template): mixture of
    high-spin uncooled (mean ~0.63, Flores & Kusenko 2021, arXiv:2106.03237)
    and scalar-radiation-cooled (a -> 0) fraction f_cool. Mass template:
    rescaled broken power law m^(+5/6) / m^(-5/2) from arXiv:2511.17075
    Eqs. (60)-(61) (with beta_f(M) in Eqs. 58-59).
  - Observable 3 (redshift evolution): clustered PBH binary merger rate
    R(z) ~ t(z)^(-45/14) for t > t_sup (Stasenko 2025, arXiv:2506.11290
    Eq. 26) vs canonical isolated Poisson R(z) ~ t(z)^(-34/37) across 3G
    redshift horizons z_max and transition redshifts z_sup.

Usage (1 CPU core, <1 GB RAM, ~1-2 min):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-009008/solve_pc009008.py
"""
import os, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.stats import norm, beta as beta_dist
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))

# Planck18-like flat LCDM parameters
H0_S = 67.4 * 1e3 / 3.0856775814913673e22  # s^-1
OM_M = 0.315
OM_L = 1.0 - OM_M
SEC_PER_YR = 365.25 * 86400.0
TAU_SALP_YR = 4.5e8  # Salpeter timescale [yr], arXiv:2003.12589 / 2003.02778
C_KM_S = 299792.458


# ----------------------------------------------------------------------
# 1. Cosmology t(z), H(z), dVc/dz
# ----------------------------------------------------------------------
def E_z(z):
    return np.sqrt(OM_M * (1.0 + z) ** 3 + OM_L)


def t_of_z_yr(z):
    """Cosmic age t(z) [yr] in flat LCDM."""
    z = np.atleast_1d(np.asarray(z, dtype=float))
    # Analytic flat LCDM formula:
    # t(z) = (2 / (3 H0 sqrt(OM_L))) * arcsinh(sqrt(OM_L / OM_M) * (1+z)^(-3/2))
    pref = 2.0 / (3.0 * H0_S * np.sqrt(OM_L) * SEC_PER_YR)
    return pref * np.arcsinh(np.sqrt(OM_L / OM_M) * (1.0 + z) ** (-1.5))


def dVc_dz_shape(z):
    """Comoving volume element dVc/dz up to overall constant."""
    z = np.asarray(z, dtype=float)
    z_grid = np.linspace(0.0, max(float(np.max(z)), 1.0), 4000)
    Ez = E_z(z_grid)
    dc = np.cumsum(np.r_[0.0, 0.5 * (1.0 / Ez[:-1] + 1.0 / Ez[1:]) * np.diff(z_grid)])
    dc_z = np.interp(z, z_grid, dc)
    return (dc_z ** 2) / E_z(z)


# ----------------------------------------------------------------------
# 2. Bardeen (1970) Kerr ISCO & Thorne (1974) thin-disk spin-up ODE
# ----------------------------------------------------------------------
def r_isco_kerr(chi):
    """Prograde Kerr ISCO radius in units of GM/c^2 (0 <= chi <= 1)."""
    chi = np.clip(chi, 0.0, 1.0 - 1e-12)
    z1 = 1.0 + (1.0 - chi**2) ** (1.0 / 3.0) * ((1.0 + chi) ** (1.0 / 3.0) + (1.0 - chi) ** (1.0 / 3.0))
    z2 = np.sqrt(3.0 * chi**2 + z1**2)
    return 3.0 + z2 - np.sqrt(np.maximum((3.0 - z1) * (3.0 + z1 + 2.0 * z2), 0.0))


def E_isco_kerr(chi):
    r = r_isco_kerr(chi)
    return np.sqrt(1.0 - 2.0 / (3.0 * r))


def L_isco_kerr(chi):
    r = r_isco_kerr(chi)
    return (2.0 / (3.0 * np.sqrt(3.0))) * (1.0 + 2.0 * np.sqrt(np.maximum(3.0 * r - 2.0, 0.0)))


def F_bardeen(chi):
    """F(chi) = L_ISCO / (M E_ISCO) [De Luca et al. 2020, arXiv:2003.02778 Eq. 3.7]."""
    return L_isco_kerr(chi) / E_isco_kerr(chi)


def spin_vs_mass_ratio_ode(m_ratio_grid, chi0=1e-3, chi_max=0.998):
    """Integrate d chi / d ln M = F(chi) - 2 chi from M/M_0 = 1, capped at chi_max."""
    lnM_eval = np.log(m_ratio_grid)

    def rhs(lnM, y):
        c = float(np.clip(y[0], 0.0, chi_max))
        if c >= chi_max and (F_bardeen(c) - 2.0 * c) > 0.0:
            return [0.0]
        return [float(F_bardeen(c) - 2.0 * c)]

    sol = solve_ivp(rhs, (0.0, float(lnM_eval[-1])), [chi0], t_eval=lnM_eval,
                    method="RK45", rtol=1e-10, atol=1e-12)
    return np.clip(sol.y[0], 0.0, chi_max)


def bardeen_analytic_M_ratio(chi):
    """Exact Bardeen (1970) mass ratio M/M_0 to spin a BH up from chi_0=0 to chi.

    M / M_0 = sqrt(6 / r_ISCO(chi)) [exact for 0 <= chi <= 1; -> sqrt(6) = 2.44949 at chi=1].
    """
    return np.sqrt(6.0 / r_isco_kerr(chi))


def accretion_mdot(M_Msun, z, lambda_scale=1.0, z_cut=10.0):
    """Effective Bondi-Hoyle-Lyttleton Eddington ratio mdot(M, z).

    Follows the phenomenological scaling inspired by De Luca et al. (2020,
    arXiv:2003.02778 / 2003.12589): mdot = lambda_scale * 0.016 * (M / M_sun)
    * ((1 + z) / 20)^(-1.0) prior to structure-formation cutoff z_cut,
    modulated by lambda_scale (capturing baryon-velocity/feedback uncertainty)
    and capped at Eddington mdot <= 10. For lambda_scale=1 and z_cut=10, the
    transition from chi~0 to chi>=0.5 occurs at M ~ 25.1 M_sun (reproducing
    the O(20-35 M_sun) transition of Model I in arXiv:2003.02778). Note that
    at z_cut=7, lambda_scale=1, M_init=31.6 M_sun exhibits illustrative runaway
    growth (M_final = 8041 M_sun, Lambda=5.538) ignoring CMB accretion limits.
    """
    if z < z_cut:
        return 0.0
    md = lambda_scale * 0.016 * (M_Msun / 1.0) * ((1.0 + z) / 20.0) ** (-1.0)
    return float(np.clip(md, 0.0, 10.0))


def evolve_pbh_accretion(M_init, z_cut=10.0, lambda_scale=1.0, chi0=1e-3, chi_max=0.998, z_start=300.0):
    """Evolve (ln M, chi) from z_start down to z_cut using dM/dt = mdot * M / tau_Salp.

    Returns (M_final, chi_final, Lambda_acc) where Lambda_acc = ln(M_final / M_init).
    """
    if z_cut >= z_start or lambda_scale <= 0.0:
        return float(M_init), float(chi0), 0.0
    t_start = float(t_of_z_yr(z_start)[0])
    t_end = float(t_of_z_yr(z_cut)[0])
    # Map t -> z by interpolation table for speed
    z_tab = np.geomspace(max(z_cut, 0.05), z_start, 600)[::-1]
    t_tab = t_of_z_yr(z_tab)

    def rhs(t, y):
        lnM, chi = y
        M = np.exp(lnM)
        z = float(np.interp(t, t_tab, z_tab))
        md = accretion_mdot(M, z, lambda_scale=lambda_scale, z_cut=z_cut)
        dlnM_dt = md / TAU_SALP_YR
        # Thin-disk spin-up occurs when mdot >= 1 (2003.02778 Sec. 2/3)
        if md >= 1.0 and chi < chi_max:
            dchi_dt = (float(F_bardeen(max(chi, 0.0))) - 2.0 * chi) * dlnM_dt
        else:
            dchi_dt = 0.0
        return [dlnM_dt, dchi_dt]

    sol = solve_ivp(rhs, (t_start, t_end), [np.log(M_init), chi0],
                    method="RK45", rtol=1e-8, atol=1e-10)
    Mf = float(np.exp(sol.y[0, -1]))
    cf = float(np.clip(sol.y[1, -1], 0.0, chi_max))
    return Mf, cf, float(sol.y[0, -1] - np.log(M_init))


# ----------------------------------------------------------------------
# 3. Hofmann, Barausse & Rezzolla (2016, arXiv:1605.01938) final spin
# ----------------------------------------------------------------------
# Fit coefficients for n_M=1, n_J=2 (parallel spins) from Table / Eq. (11) of 1605.01938
HBR_K10 = 3.79245
HBR_K00 = 16.0 * (0.68646 - np.sqrt(3.0) / 2.0) - HBR_K10 / 4.0  # -3.82116
HBR_K01 = -1.2019
HBR_K02 = -1.20764
HBR_K11 = 1.18385
HBR_K12 = 4.90494
HBR_XI = 0.41616


def hbr16_final_spin_mag(q, a1_vec, a2_vec):
    """Final Kerr spin magnitude from HBR16 (arXiv:1605.01938 Eq. 7) for generic spins.

    q = m2 / m1 <= 1; a1_vec, a2_vec have shape (..., 3) with L_hat along z.
    """
    nu = q / (1.0 + q) ** 2
    a1z, a2z = a1_vec[..., 2], a2_vec[..., 2]
    a_tot = (a1z + a2z * q**2) / (1.0 + q) ** 2
    a_eff = a_tot + HBR_XI * nu * (a1z + a2z)
    # Clip a_eff to [-1, 1] for ISCO evaluation (prograde for >0, retrograde for <0)
    ae = np.clip(a_eff, -0.9999, 0.9999)
    # For retrograde spins (ae < 0), use r_isco(+|ae|) with '+' sign
    def _risco_signed(a):
        aa = np.abs(a)
        z1 = 1.0 + (1.0 - aa**2) ** (1.0 / 3.0) * ((1.0 + aa) ** (1.0 / 3.0) + (1.0 - aa) ** (1.0 / 3.0))
        z2 = np.sqrt(3.0 * aa**2 + z1**2)
        rt = np.sqrt(np.maximum((3.0 - z1) * (3.0 + z1 + 2.0 * z2), 0.0))
        return np.where(a >= 0.0, 3.0 + z2 - rt, 3.0 + z2 + rt)
    r = _risco_signed(ae)
    E_i = np.sqrt(1.0 - 2.0 / (3.0 * r))
    L_i = (2.0 / (3.0 * np.sqrt(3.0))) * (1.0 + 2.0 * np.sqrt(np.maximum(3.0 * r - 2.0, 0.0)))
    # Note sign: for retrograde, L_ISCO is positive relative to L_hat
    a_z = (a_tot + nu * (L_i - 2.0 * a_tot * (E_i - 1.0))
           + HBR_K00 * nu**2 + HBR_K01 * nu**2 * ae + HBR_K02 * nu**2 * ae**2
           + HBR_K10 * nu**3 + HBR_K11 * nu**3 * ae + HBR_K12 * nu**3 * ae**2)
    # Perpendicular spin vector contribution (in-plane components added in quadrature)
    qb = np.asarray(q, dtype=float)[..., None]
    a_perp = np.linalg.norm((a1_vec[..., :2] + a2_vec[..., :2] * qb**2) / (1.0 + qb) ** 2, axis=-1)
    return np.clip(np.sqrt(a_z**2 + a_perp**2), 0.0, 0.998)


# ----------------------------------------------------------------------
# 4. Population models & noise-convolved 2D/1D likelihoods
# ----------------------------------------------------------------------
M_LO, M_HI = 1.0, 100.0
LNM_GRID = np.linspace(np.log(M_LO), np.log(M_HI), 401)
M_GRID = np.exp(LNM_GRID)
DLNM = LNM_GRID[1] - LNM_GRID[0]
CHI_GRID = np.linspace(-1.0, 1.0, 241)
DCHI = CHI_GRID[1] - CHI_GRID[0]


def mass_pdf_A(lnm, m_c=15.0, sigma=0.6, gamma_cc=0.36):
    """Model A (horizon-reentry critical-collapse) mass PDF in ln m on [M_LO, M_HI].

    Combines low-mass critical-collapse scaling m^(1/gamma) with log-normal cutoff,
    re-centered via m0 = m_c * exp(-sigma^2 / gamma_cc) so the mode in ln m sits
    exactly at m = m_c (matching Model B's peak at m_c).
    """
    m0 = m_c * np.exp(-(sigma**2) / gamma_cc)
    m = np.exp(lnm)
    p = (m / m0) ** (1.0 / gamma_cc) * np.exp(-0.5 * ((lnm - np.log(m0)) / sigma) ** 2)
    w = np.full_like(lnm, lnm[1] - lnm[0]); w[0] *= 0.5; w[-1] *= 0.5
    return p / np.sum(p * w)


def mass_pdf_B(lnm, m_c=15.0):
    """Model B (Q-ball charge-distribution template, rescaled from arXiv:2511.17075 Eqs. 60-61).

    Broken power law: f(M) ~ (M/m_c)^(+5/6) for M < m_c, (M/m_c)^(-5/2) for M > m_c.
    """
    r = np.exp(lnm) / m_c
    p = np.where(r <= 1.0, r ** (5.0 / 6.0), r ** (-5.0 / 2.0))
    w = np.full_like(lnm, lnm[1] - lnm[0]); w[0] *= 0.5; w[-1] *= 0.5
    return p / np.sum(p * w)


def chi_eff_tri_pdf(a, chi_grid=CHI_GRID):
    """Exact PDF of chi_eff = (a/2)*(c1 + c2) for c1,c2 ~ U[-1,1] (symmetric equal-spin pair)."""
    if a <= 1e-12:
        p = np.zeros_like(chi_grid)
        idx = int(np.argmin(np.abs(chi_grid)))
        p[idx] = 1.0 / (chi_grid[1] - chi_grid[0])
        return p
    u = np.abs(chi_grid) / a
    p = np.where(u <= 1.0, (1.0 - u) / a, 0.0)
    dx = chi_grid[1] - chi_grid[0]
    s = np.sum(p) * dx
    if s <= 0.0:
        idx = int(np.argmin(np.abs(chi_grid)))
        p[idx] = 1.0 / dx
        return p
    return p / s


def chi_eff_pdf_from_spin_samples(a_samples, chi_grid=CHI_GRID, n_pairs=120000, seed=0):
    """Construct isotropic-orientation chi_eff PDF on chi_grid from component spin samples."""
    rng = np.random.default_rng(seed)
    a1 = rng.choice(a_samples, size=n_pairs, replace=True)
    a2 = rng.choice(a_samples, size=n_pairs, replace=True)
    c1 = rng.uniform(-1.0, 1.0, size=n_pairs)
    c2 = rng.uniform(-1.0, 1.0, size=n_pairs)
    chi_e = 0.5 * (a1 * c1 + a2 * c2)
    hist, _ = np.histogram(chi_e, bins=np.linspace(-1.0 - DCHI / 2.0, 1.0 + DCHI / 2.0, len(chi_grid) + 1), density=True)
    # Only smooth if spins have finite spread (avoid smearing a cold delta spike!)
    if float(np.std(a_samples)) > 1e-2:
        from scipy.ndimage import gaussian_filter1d
        p = gaussian_filter1d(hist, sigma=0.7)
    else:
        p = hist.astype(float)
    p = np.maximum(p, 0.0)
    w = np.full_like(chi_grid, DCHI); w[0] *= 0.5; w[-1] *= 0.5
    return p / np.sum(p * w)


def convolve_1d_gaussian(x_grid, p_x, sigma_x):
    """Exact Gaussian measurement-noise convolution on uniform grid x_grid."""
    dx = x_grid[1] - x_grid[0]
    # Kernel matrix K[i, j] = N(x_i; x_j, sigma_x)
    diff = x_grid[:, None] - x_grid[None, :]
    K = np.exp(-0.5 * (diff / sigma_x) ** 2) / (np.sqrt(2.0 * np.pi) * sigma_x)
    w = np.full_like(x_grid, dx); w[0] *= 0.5; w[-1] *= 0.5
    p_conv = K @ (p_x * w)
    # Renormalize on grid (edges slightly trimmed -> keep proper density)
    p_conv = np.maximum(p_conv, 1e-300)
    return p_conv / np.sum(p_conv * w)


def kl_div_1d(x_grid, p, q):
    """D_KL(p || q) in nats on uniform grid x_grid."""
    dx = x_grid[1] - x_grid[0]
    w = np.full_like(x_grid, dx); w[0] *= 0.5; w[-1] *= 0.5
    mask = p > 1e-30
    return float(np.sum(w[mask] * p[mask] * np.log(p[mask] / np.maximum(q[mask], 1e-300))))


def build_model_A_joint(z_cut, lambda_scale, f_core, sigma_lnm, sigma_chi, m_c=15.0,
                        a_2g_samples=None, n_m_sub=51, rng_seed=1):
    """Build exact noise-convolved joint PDF p_A(lnm_obs, chi_obs) incorporating M-spin correlation!

    Crucial physics (2003.02778): accretion spins up HEAVY PBHs above M_trans while
    light PBHs stay non-spinning, creating a mass-spin correlation! We compute
    chi_acc(m) on the mass grid directly rather than factorizing p(m)p(chi).
    """
    # Compute final (M_f, chi_acc) for each initial mass on M_GRID
    p_lnm = mass_pdf_A(LNM_GRID, m_c=m_c)
    if lambda_scale > 0.0 and z_cut < 300.0:
        Mf_arr = np.empty_like(M_GRID)
        cf_arr = np.empty_like(M_GRID)
        # Solve on 25 nodes and interpolate smoothly for speed
        m_nodes = np.geomspace(M_LO, M_HI, 25)
        mf_n, cf_n = np.empty(25), np.empty(25)
        for i, mi in enumerate(m_nodes):
            mf_n[i], cf_n[i], _ = evolve_pbh_accretion(mi, z_cut=z_cut, lambda_scale=lambda_scale)
        Mf_arr = np.exp(np.interp(np.log(M_GRID), np.log(m_nodes), np.log(mf_n)))
        cf_arr = np.interp(np.log(M_GRID), np.log(m_nodes), cf_n)
    else:
        Mf_arr = M_GRID.copy()
        cf_arr = np.full_like(M_GRID, 1e-3)

    # For each mass bin m_i, the component spin is either chi_acc(m_i) (prob 1-f_core)
    # or a 2g dynamically captured spin drawn from a_2g_samples (prob f_core).
    # Construct intrinsic 2D PDF p(lnm, chi_eff) (assuming equal-mass-pair approximation for speed
    # with random cos theta_1, cos theta_2).
    rng = np.random.default_rng(rng_seed)
    n_ang = 400
    c1 = rng.uniform(-1.0, 1.0, n_ang)
    c2 = rng.uniform(-1.0, 1.0, n_ang)
    chi_e_unit = 0.5 * (c1 + c2)  # distribution for a1=a2=1

    # Map evolved masses back to LNM_GRID (mass-conserving histogram)
    p_2d = np.zeros((len(LNM_GRID), len(CHI_GRID)), dtype=float)
    w_lnm = np.full_like(LNM_GRID, DLNM); w_lnm[0] *= 0.5; w_lnm[-1] *= 0.5

    # Precompute 2g chi_eff distribution once
    p_chi_2g_base = chi_eff_pdf_from_spin_samples(a_2g_samples, n_pairs=60000, seed=7)
    # Track fraction of initial PBHs that accrete beyond M_HI = 100 M_sun (dropped, NOT clamped!)
    f_exited = 0.0
    for i, mf in enumerate(Mf_arr):
        lnmf = np.log(mf)
        wt = p_lnm[i] * w_lnm[i]
        if lnmf < LNM_GRID[0] or lnmf > LNM_GRID[-1]:
            f_exited += wt
            continue
        im = int(np.argmin(np.abs(LNM_GRID - lnmf)))
        a_acc = cf_arr[i]
        # Exact analytic triangular PDF for equal-spin 1g+1g pair (zero MC noise!)
        p_11 = chi_eff_tri_pdf(a_acc, CHI_GRID)
        # 1g+2g: draw 1g angle + 2g spin*angle
        a2_draw = rng.choice(a_2g_samples, size=2000, replace=True)
        c1d = rng.uniform(-1.0, 1.0, 2000)
        c2d = rng.uniform(-1.0, 1.0, 2000)
        ce12 = 0.5 * (a_acc * c1d + a2_draw * c2d)
        p_12 = np.zeros_like(CHI_GRID)
        idx12 = np.clip(np.rint((ce12 + 1.0) / DCHI).astype(int), 0, len(CHI_GRID) - 1)
        np.add.at(p_12, idx12, 1.0 / (2000.0 * DCHI))
        p_c = ((1.0 - f_core) ** 2) * p_11 + 2.0 * f_core * (1.0 - f_core) * p_12 + (f_core**2) * p_chi_2g_base
        p_2d[im] += wt * p_c

    if np.sum(p_2d) <= 0.0:
        raise RuntimeError("All accreted PBHs exited [1, 100] M_sun window")
    # Renormalize strictly inside observation window [M_LO, M_HI]
    p_2d /= np.sum(p_2d) * DLNM * DCHI
    # Convolve in chi_eff then lnm (separable Gaussian kernel!)
    Km = np.exp(-0.5 * ((LNM_GRID[:, None] - LNM_GRID[None, :]) / sigma_lnm) ** 2) / (np.sqrt(2.0 * np.pi) * sigma_lnm)
    Kc = np.exp(-0.5 * ((CHI_GRID[:, None] - CHI_GRID[None, :]) / sigma_chi) ** 2) / (np.sqrt(2.0 * np.pi) * sigma_chi)
    p_obs = (Km @ (p_2d * DLNM)) @ (Kc.T * DCHI)
    p_obs = np.maximum(p_obs, 1e-300)
    p_obs /= np.sum(p_obs) * DLNM * DCHI
    return p_obs, Mf_arr, cf_arr, float(f_exited)


def build_model_B_joint(f_cool, sigma_lnm, sigma_chi, m_c=15.0, same_mass_as_A=False,
                        a_high_alpha=3.5, a_high_beta=2.0):
    """Build exact noise-convolved joint PDF p_B(lnm_obs, chi_obs).

    Spin mixture: (1 - f_cool) * Beta(alpha, beta) [mean = 3.5/5.5 = 0.636, matching
    Flores & Kusenko 2021 arXiv:2106.03237] + f_cool * delta(a = 1e-3) [radiative cooling].
    """
    p_m = mass_pdf_A(LNM_GRID, m_c=m_c) if same_mass_as_A else mass_pdf_B(LNM_GRID, m_c=m_c)
    rng = np.random.default_rng(123)
    n_s = 60000
    # Exact mixture: cooled-cooled (f_cool^2 -> tri(1e-3)), high-high ((1-f_cool)^2), cross (2*f_cool*(1-f_cool))
    p_cc = chi_eff_tri_pdf(1e-3, CHI_GRID)
    if f_cool >= 1.0:
        p_chi = p_cc
    else:
        a_hi = beta_dist.rvs(a_high_alpha, a_high_beta, size=60000, random_state=rng)
        p_hh = chi_eff_pdf_from_spin_samples(a_hi, n_pairs=60000, seed=19)
        c1d = rng.uniform(-1.0, 1.0, 60000)
        c2d = rng.uniform(-1.0, 1.0, 60000)
        ce_hc = 0.5 * (a_hi * c1d + 1e-3 * c2d)
        hist_hc, _ = np.histogram(ce_hc, bins=np.linspace(-1.0 - DCHI / 2.0, 1.0 + DCHI / 2.0, len(CHI_GRID) + 1), density=True)
        from scipy.ndimage import gaussian_filter1d
        p_hc = gaussian_filter1d(hist_hc, sigma=0.7)
        p_hc /= np.sum(p_hc) * DCHI
        p_chi = (f_cool**2) * p_cc + 2.0 * f_cool * (1.0 - f_cool) * p_hc + ((1.0 - f_cool) ** 2) * p_hh
    p_m_obs = convolve_1d_gaussian(LNM_GRID, p_m, sigma_lnm)
    p_c_obs = convolve_1d_gaussian(CHI_GRID, p_chi, sigma_chi)
    p_obs = p_m_obs[:, None] * p_c_obs[None, :]
    p_obs = np.maximum(p_obs, 1e-300)
    p_obs /= np.sum(p_obs) * DLNM * DCHI
    return p_obs, p_m_obs, p_c_obs


def mc_bayes_factor_stats(pA, pB, n_det_list, n_rep=800, seed=42):
    """Compute exact per-event KL, Var(ln L_A/L_B), and N_det required for P(ln BF > ln 10) >= 0.90."""
    # Exact 2D KL divergence & variance under A
    w_tot = DLNM * DCHI
    pm = pA * w_tot
    pm /= pm.sum()
    llr = np.log(np.maximum(pA, 1e-300) / np.maximum(pB, 1e-300))
    mu_1 = float(np.sum(pm * llr))
    var_1 = float(np.sum(pm * (llr - mu_1) ** 2))
    # Analytic CLT estimate of N_det^90: N * mu_1 - 1.28155 * sqrt(N * var_1) = ln(10)
    thr = np.log(10.0)
    if mu_1 <= 1e-9:
        n90_clt = np.inf
    else:
        b = -1.2815515655446004 * np.sqrt(var_1)
        disc = b**2 + 4.0 * mu_1 * thr
        sqN = (-b + np.sqrt(disc)) / (2.0 * mu_1)
        n90_clt = float(sqN**2)

    # Direct MC check at requested catalog sizes
    rng = np.random.default_rng(seed)
    flat_pm = pm.ravel()
    flat_llr = llr.ravel()
    mc_out = {}
    for nd in n_det_list:
        idx = rng.choice(len(flat_pm), size=(n_rep, nd), replace=True, p=flat_pm)
        lnbf = flat_llr[idx].sum(axis=1)
        mc_out[str(nd)] = {
            "mean_lnBF": float(lnbf.mean()),
            "std_lnBF": float(lnbf.std(ddof=1)),
            "se_mean": float(lnbf.std(ddof=1) / np.sqrt(n_rep)),
            "P_BF_gt_10": float(np.mean(lnbf > thr)),
        }
    return {"KL_nats": mu_1, "var_llr": var_1, "N90_analytic_CLT": n90_clt, "mc": mc_out}


# ----------------------------------------------------------------------
# 5. Redshift-evolution discriminator (Stasenko 2025 vs Poisson)
# ----------------------------------------------------------------------
def redshift_shape_pdf(z_grid, mode="poisson", z_sup=2.0):
    """Normalized observable merger redshift PDF dN/dz / N on [0, z_max].

    Poisson: R(z) ~ t(z)^(-34/37)
    Clustered (Stasenko 2025, arXiv:2506.11290 Eq. 26):
      R(z) ~ t(z)^(-34/37) for t(z) <= t(z_sup) (high z, unperturbed),
      R(z) ~ t(z)^(-45/14) for t(z) > t(z_sup) (low z, perturbed), matched continuously at z_sup.
    """
    tz = t_of_z_yr(z_grid)
    tsup = float(t_of_z_yr(z_sup)[0])
    if mode == "poisson":
        R = (tz / tz[0]) ** (-34.0 / 37.0)
    else:
        R = np.where(tz <= tsup,
                     (tsup / tz[0]) ** (-45.0 / 14.0) * (tz / tsup) ** (-34.0 / 37.0),
                     (tz / tz[0]) ** (-45.0 / 14.0))
    dN = R * dVc_dz_shape(z_grid) / (1.0 + z_grid)
    dz = z_grid[1] - z_grid[0]
    w = np.full_like(z_grid, dz); w[0] *= 0.5; w[-1] *= 0.5
    return dN / np.sum(dN * w)


def main():
    t0 = time.time()
    print("[1/4] Validating Bardeen-Thorne accretion ODE & HBR16 final-spin fit...")
    # Analytic Bardeen (1970) check below extremal clamp: chi_0 = 0 -> M/M_0 = sqrt(6 / r_ISCO(chi))
    mr_grid = np.linspace(1.0, 2.40, 100)
    chi_ode = spin_vs_mass_ratio_ode(mr_grid, chi0=0.0, chi_max=0.99999)
    mr_analytic = bardeen_analytic_M_ratio(chi_ode)
    bardeen_max_err = float(np.max(np.abs(mr_analytic - mr_grid)))
    # Also check HBR16 equal-mass non-spinning benchmark
    a_eq = float(hbr16_final_spin_mag(1.0, np.zeros(3), np.zeros(3)))
    # Generate 2g spin distribution from isotropic 1g+1g mergers (zero 1g spin)
    rng = np.random.default_rng(77)
    n_2g = 40000
    v1 = np.zeros((n_2g, 3)); v2 = np.zeros((n_2g, 3))
    q_2g = np.clip(rng.uniform(0.5, 1.0, n_2g), 0.1, 1.0)
    a_2g_0 = hbr16_final_spin_mag(q_2g, v1, v2)
    # Also check 1g+1g with modest spin (a=0.5, isotropic) for verification
    u1 = rng.normal(size=(n_2g, 3)); u1 /= np.linalg.norm(u1, axis=1, keepdims=True)
    u2 = rng.normal(size=(n_2g, 3)); u2 /= np.linalg.norm(u2, axis=1, keepdims=True)
    a_2g_iso = hbr16_final_spin_mag(q_2g, 0.5 * u1, 0.5 * u2)
    print(f"  Bardeen (1970) M/M_0 max abs err = {bardeen_max_err:.3e} | HBR16(q=1,0,0) = {a_eq:.5f} (ref 0.68646)")
    print(f"  2g spin from spinless 1g+1g (q in [0.5,1]): med={np.median(a_2g_0):.3f}, range=[{a_2g_0.min():.3f}, {a_2g_0.max():.3f}]")
    # Report exact peak and geometric mean of Model A and Model B intrinsic mass PDFs
    _w_m = np.full_like(LNM_GRID, DLNM); _w_m[0] *= 0.5; _w_m[-1] *= 0.5
    _pA0 = mass_pdf_A(LNM_GRID); _pB0 = mass_pdf_B(LNM_GRID)
    mass_stats = {
        "m_peak_A_Msun": float(M_GRID[np.argmax(_pA0)]),
        "m_peak_B_Msun": float(M_GRID[np.argmax(_pB0)]),
        "m_gmean_A_Msun": float(np.exp(np.sum(_pA0 * LNM_GRID * _w_m))),
        "m_gmean_B_Msun": float(np.exp(np.sum(_pB0 * LNM_GRID * _w_m))),
        "n_m_grid": int(len(LNM_GRID)),
        "dlnm": float(DLNM),
    }
    print("  Intrinsic mass templates:", {k: round(v, 4) if isinstance(v, float) else v for k, v in mass_stats.items()})

    # Model I accretion transition curve (reproducing 2003.02778 transition near ~20-35 M_sun)
    m_acc_tab = np.geomspace(1.0, 100.0, 21)
    acc_curves = {}
    for zc in [30.0, 15.0, 10.0, 7.0]:
        mf_l, cf_l, lam_l = [], [], []
        for mi in m_acc_tab:
            mf, cf, lam = evolve_pbh_accretion(mi, z_cut=zc, lambda_scale=1.0)
            mf_l.append(mf); cf_l.append(cf); lam_l.append(lam)
        acc_curves[f"zcut_{int(zc)}"] = {"M_init": m_acc_tab.tolist(), "M_final": mf_l, "chi_final": cf_l, "Lambda_acc": lam_l}
        # Report transition mass where chi > 0.5
        arr_c = np.array(cf_l)
        mt = float(m_acc_tab[np.argmax(arr_c >= 0.5)]) if np.any(arr_c >= 0.5) else np.inf
        print(f"  Accretion z_cut={zc:4.1f}: M(chi>=0.5) = {mt:5.1f} M_sun, chi(30)={cf_l[15]:.3f}, Lambda(30)={lam_l[15]:.3f}")

    print("[2/4] Computing hierarchical Bayesian distinguishability (LVK-O4 vs ET/CE)...")
    detectors = {
        "LVK_O4": {"sigma_lnm": 0.15, "sigma_chi": 0.12},
        "ET_CE":  {"sigma_lnm": 0.02, "sigma_chi": 0.02},
    }

    # Zero-separation null calibration test & MC convergence check
    pA_null, _, _, _ = build_model_A_joint(30.0, 0.0, 0.0, 0.12, 0.12, a_2g_samples=a_2g_0)
    null_test = mc_bayes_factor_stats(pA_null, pA_null, [100, 500], n_rep=800, seed=1)
    pB_conv, _, _ = build_model_B_joint(0.0, 0.02, 0.02)
    pA_conv, _, _, _ = build_model_A_joint(10.0, 1.0, 0.10, 0.02, 0.02, a_2g_samples=a_2g_0)
    mc_conv = {}
    for nrep in [50, 200, 800, 3200]:
        st = mc_bayes_factor_stats(pA_conv, pB_conv, [100], n_rep=nrep, seed=42)
        mc_conv[str(nrep)] = st["mc"]["100"]
    print(f"  Null test (pB=pA): KL={null_test['KL_nats']:.2e}, mean_lnBF(N=500)={null_test['mc']['500']['mean_lnBF']:.2e}")
    print("  MC conv (N_det=100, ET/CE):", {k: round(v["mean_lnBF"], 3) for k, v in mc_conv.items()})

    # Grid over (f_core, f_cool) at three accretion levels: none (z_cut=30), moderate (z_cut=10, lam=1), strong (z_cut=7, lam=2)
    f_cores = [0.0, 0.05, 0.10, 0.25, 0.50]
    f_cools = [0.0, 0.25, 0.50, 0.75, 0.90, 1.00]
    acc_regimes = {
        "none":     (30.0, 0.0),
        "moderate": (10.0, 1.0),
        "strong":   (7.0,  1.0),
    }

    dist_results = {}
    f_exited_map = {}
    for dname, dcfg in detectors.items():
        slnm, schi = dcfg["sigma_lnm"], dcfg["sigma_chi"]
        dist_results[dname] = {"spin_only": {}, "mass_only": {}, "joint": {}}

        # Mass-only (independent of f_cool; depends on accretion via M_final!)
        pB_j_tmp, pB_m_obs, _ = build_model_B_joint(0.0, slnm, schi, same_mass_as_A=False)
        for aname, (zc, lam) in acc_regimes.items():
            pA_j_0, _, _, f_ex = build_model_A_joint(zc, lam, 0.0, slnm, schi, a_2g_samples=a_2g_0)
            f_exited_map[aname] = f_ex
            pA_m_obs = pA_j_0.sum(axis=1) * DCHI
            kl_m = kl_div_1d(LNM_GRID, pA_m_obs, pB_m_obs)
            llr_m = np.log(np.maximum(pA_m_obs, 1e-300) / np.maximum(pB_m_obs, 1e-300))
            vm = float(np.sum(pA_m_obs * DLNM * (llr_m - kl_m) ** 2))
            sqN = (1.28155 * np.sqrt(vm) + np.sqrt(1.28155**2 * vm + 4 * kl_m * np.log(10.0))) / (2 * kl_m)
            dist_results[dname]["mass_only"][aname] = {"KL_nats": kl_m, "N90_CLT": float(sqN**2), "f_exited_100Msun": f_ex}

        # Spin-only and Joint grids over (acc_regime, f_core, f_cool)
        for aname, (zc, lam) in acc_regimes.items():
            dist_results[dname]["spin_only"][aname] = {}
            dist_results[dname]["joint"][aname] = {}
            for fc in f_cores:
                pA_j, _, _, _ = build_model_A_joint(zc, lam, fc, slnm, schi, a_2g_samples=a_2g_0)
                pA_c_obs = pA_j.sum(axis=0) * DLNM
                row_s, row_j = {}, {}
                for fcl in f_cools:
                    pB_j, _, pB_c_obs = build_model_B_joint(fcl, slnm, schi, same_mass_as_A=False)
                    # Spin-only KL & N90
                    kl_s = kl_div_1d(CHI_GRID, pA_c_obs, pB_c_obs)
                    llr_s = np.log(np.maximum(pA_c_obs, 1e-300) / np.maximum(pB_c_obs, 1e-300))
                    vs = float(np.sum(pA_c_obs * DCHI * (llr_s - kl_s) ** 2))
                    if kl_s > 1e-7:
                        sqNs = (1.28155 * np.sqrt(vs) + np.sqrt(1.28155**2 * vs + 4 * kl_s * np.log(10.0))) / (2 * kl_s)
                        n90_s = float(sqNs**2)
                    else:
                        n90_s = float("inf")
                    row_s[f"{fcl:.2f}"] = {"KL_nats": kl_s, "N90_CLT": n90_s}
                    # Joint (mass + spin)
                    st_j = mc_bayes_factor_stats(pA_j, pB_j, [50, 200, 1000], n_rep=400, seed=101)
                    row_j[f"{fcl:.2f}"] = {
                        "KL_nats": st_j["KL_nats"],
                        "N90_CLT": st_j["N90_analytic_CLT"],
                        "P_BF10_N50": st_j["mc"]["50"]["P_BF_gt_10"],
                        "P_BF10_N200": st_j["mc"]["200"]["P_BF_gt_10"],
                        "P_BF10_N1000": st_j["mc"]["1000"]["P_BF_gt_10"],
                    }
                dist_results[dname]["spin_only"][aname][f"{fc:.2f}"] = row_s
                dist_results[dname]["joint"][aname][f"{fc:.2f}"] = row_j
        print(f"  {dname} mass-only N90:", {k: round(v["N90_CLT"], 1) for k, v in dist_results[dname]["mass_only"].items()})
        print(f"  {dname} spin-only (f_core=0, f_cool=0) N90:", {k: round(dist_results[dname]["spin_only"][k]["0.00"]["0.00"]["N90_CLT"], 1) for k in acc_regimes})
        print(f"  {dname} spin-only (f_core=0.5, f_cool=0) N90:", {k: round(dist_results[dname]["spin_only"][k]["0.50"]["0.00"]["N90_CLT"], 1) for k in acc_regimes})
        print(f"  {dname} spin-only (f_core=0, f_cool=0.9) N90:", {k: round(dist_results[dname]["spin_only"][k]["0.00"]["0.90"]["N90_CLT"], 1) for k in acc_regimes})

    print("[3/4] Testing clustered merger-rate redshift evolution (Stasenko 2025 vs Poisson)...")
    z_max_list = [1.0, 2.0, 5.0, 10.0, 20.0, 30.0]
    z_sup_list = [0.5, 1.0, 2.0, 5.0, 10.0]
    z_results = {}
    for zmax in z_max_list:
        zg = np.linspace(0.01, zmax, 600)
        p_pois = redshift_shape_pdf(zg, mode="poisson")
        z_results[f"zmax_{zmax:.0f}"] = {}
        for zsup in z_sup_list:
            p_cl = redshift_shape_pdf(zg, mode="clustered", z_sup=zsup)
            kl_cp = kl_div_1d(zg, p_cl, p_pois)
            llr = np.log(np.maximum(p_cl, 1e-300) / np.maximum(p_pois, 1e-300))
            dz = zg[1] - zg[0]
            w = np.full_like(zg, dz); w[0] *= 0.5; w[-1] *= 0.5
            vc = float(np.sum(w * p_cl * (llr - kl_cp) ** 2))
            if kl_cp > 1e-8:
                sqN = (1.28155 * np.sqrt(vc) + np.sqrt(1.28155**2 * vc + 4 * kl_cp * np.log(10.0))) / (2 * kl_cp)
                n90 = float(sqN**2)
            else:
                n90 = float("inf")
            z_results[f"zmax_{zmax:.0f}"][f"zsup_{zsup:.1f}"] = {"KL_nats": kl_cp, "N90_CLT": n90}
    print("  Redshift N90 (z_sup=2.0):", {f"z<={z}": round(z_results[f"zmax_{z:.0f}"]["zsup_2.0"]["N90_CLT"], 1) for z in z_max_list})

    print("[4/4] Generating plots & saving outputs...")
    # Grid convergence check on KL(A||B) for both mass and spin
    grid_conv = {}
    for nx_m, nx_c in [(201, 121), (401, 241), (801, 481)]:
        lnm_g = np.linspace(np.log(M_LO), np.log(M_HI), nx_m)
        cg = np.linspace(-1.0, 1.0, nx_c)
        pmA = convolve_1d_gaussian(lnm_g, mass_pdf_A(lnm_g), 0.02)
        pmB = convolve_1d_gaussian(lnm_g, mass_pdf_B(lnm_g), 0.02)
        pcA = convolve_1d_gaussian(cg, chi_eff_tri_pdf(0.001, cg), 0.02)
        pcB = convolve_1d_gaussian(cg, chi_eff_tri_pdf(0.636, cg), 0.02)
        grid_conv[f"({nx_m},{nx_c})"] = {
            "KL_mass_ETCE": kl_div_1d(lnm_g, pmA, pmB),
            "KL_spin_ETCE_000_vs_064": kl_div_1d(cg, pcA, pcB),
        }

    # Plot 1: Spin-only N90 degeneracy heatmap (f_core vs f_cool) for ET/CE across accretion regimes
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), sharey=True)
    for ax, (aname, title) in zip(axes, [("none", "No Accretion ($z_{\\rm cut}=30$)"),
                                          ("moderate", "Moderate Accr. ($z_{\\rm cut}=10, \\lambda=1$)"),
                                          ("strong", "Strong Accr. ($z_{\\rm cut}=7, \\lambda=1$)")]):
        mat = np.array([[dist_results["ET_CE"]["spin_only"][aname][f"{fc:.2f}"][f"{fcl:.2f}"]["N90_CLT"]
                         for fcl in f_cools] for fc in f_cores])
        im = ax.imshow(np.log10(np.clip(mat, 1.0, 1e5)), origin="lower", aspect="auto",
                       cmap="viridis_r", vmin=0.5, vmax=4.0)
        ax.set_xticks(range(len(f_cools))); ax.set_xticklabels([f"{x:.2f}" for x in f_cools])
        ax.set_yticks(range(len(f_cores))); ax.set_yticklabels([f"{x:.2f}" for x in f_cores])
        ax.set_xlabel(r"Scalar cooling fraction $f_{\rm cool}$ (Model B)")
        if ax is axes[0]:
            ax.set_ylabel(r"2g core-capture fraction $f_{\rm core}$ (Model A)")
        ax.set_title(title, fontsize=10.5)
        for i in range(len(f_cores)):
            for j in range(len(f_cools)):
                val = mat[i, j]
                txt = f"{val:.0f}" if val < 1e4 else ">1e4"
                ax.text(j, i, txt, ha="center", va="center", fontsize=7.0,
                        color="white" if np.log10(min(val, 1e5)) > 2.2 else "black")
    fig.suptitle(r"ET/CE Spin-Only $N_{\rm det}^{90}$ (Bayes Factor $>10$, 90% prob.): Horizon-Reentry (A) vs Q-Ball Template (B)", fontsize=11.5)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(HERE, "fig1_spin_distinguishability_map.png"), dpi=160)
    plt.close(fig)

    # Plot 2: Accretion spin-up curves + Redshift-evolution N90
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4))
    for zc, col in [(30, "gray"), (15, "teal"), (10, "navy"), (7, "crimson")]:
        c = acc_curves[f"zcut_{zc}"]
        ax1.plot(c["M_init"], c["chi_final"], color=col, lw=1.8, label=rf"$z_{{\rm cut}} = {zc}$")
    ax1.set_xscale("log")
    ax1.set_xlabel(r"Initial PBH mass $M_i\,[M_\odot]$")
    ax1.set_ylabel(r"Final spin $\chi_f$ (at $z_{\rm cut}$)")
    ax1.set_title("Thin-Disk Accretion Spin-Up (Eq. 3.6, 2003.02778)")
    ax1.grid(alpha=0.3); ax1.legend()

    for zsup, col in [(0.5, "crimson"), (1.0, "darkorange"), (2.0, "navy"), (5.0, "teal"), (10.0, "gray")]:
        ys = [z_results[f"zmax_{zm:.0f}"][f"zsup_{zsup:.1f}"]["N90_CLT"] for zm in z_max_list]
        ax2.plot(z_max_list, ys, marker="o", color=col, lw=1.7, label=rf"$z_{{\rm sup}}={zsup:.1f}$")
    ax2.set_yscale("log")
    ax2.set_xlabel(r"Detector redshift horizon $z_{\max}$")
    ax2.set_ylabel(r"$N_{\rm det}^{90}$ (BF $>10$, 90% prob.)")
    ax2.set_title("Clustered ($t^{-45/14}$) vs Poisson ($t^{-34/37}$) Redshift Scaling")
    ax2.grid(alpha=0.3); ax2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_accretion_and_redshift.png"), dpi=160)
    plt.close(fig)

    out = {
        "benchmarks": {
            "bardeen_1970_M_ratio_max_abs_err": bardeen_max_err,
            "hbr16_q1_nonspinning_af": a_eq,
            "hbr16_ref": 0.68646,
            "spin_2g_from_spinless_median": float(np.median(a_2g_0)),
            "spin_2g_from_05_iso_median": float(np.median(a_2g_iso)),
        },
        "mass_template_stats": mass_stats,
        "null_calibration_test": null_test,
        "mc_convergence_N100_ETCE": mc_conv,
        "mass_grid_convergence_KL": grid_conv,
        "accretion_curves": acc_curves,
        "f_exited_100Msun": f_exited_map,
        "distinguishability": dist_results,
        "redshift_evolution": z_results,
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(HERE, "results_main.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {time.time()-t0:.1f}s -> submission/PC-009008/results_main.json")


if __name__ == "__main__":
    main()
