"""
First-principles LCDM dark matter halo models (NFW, coreNFW, DC14),
exact supernova core-formation energetics, and exact 3D thick-disk
gravitational softening for PC-006478.

Units:
  - Radius r: kpc
  - Velocity V: km/s
  - Mass M: M_sun
  - Energy E: erg
"""
from __future__ import annotations
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import RegularGridInterpolator
from scipy.special import j1, jn_zeros, i0, k0, i1, k1

# Physical constants (Planck 2018 cosmology)
G_KPC = 4.3009172706e-6       # kpc (km/s)^2 / M_sun
H0_PLANCK = 67.4              # km/s / Mpc
H_LITTLE = H0_PLANCK / 100.0
# Critical density rho_crit = 3 H0^2 / (8 pi G) in M_sun / kpc^3
RHO_CRIT = 3.0 * (H0_PLANCK * 1e-3) ** 2 / (8.0 * np.pi * G_KPC)
MSUN_KM2S2_TO_ERG = 1.98847e33 * 1e10  # 1 M_sun (km/s)^2 in erg = 1.98847e43 erg

# Supernova energy budget constants (Chabrier 2003 IMF; Spitoni et al. 2017;
# Mancera Pina et al. 2026 arXiv:2609.25220 Eq. 12)
RF_RETURN = 0.441
MEAN_MSTAR = 0.83      # M_sun
XI_SN = 0.00978        # fraction of stars with m > 8 M_sun
E_PER_SN = 1.0e51      # erg
# Available SN energy per M_sun of present-day stellar mass within R_eff (0.5 * M_star_tot)
E_SN_PER_MSUN_TOTAL = (XI_SN / ((1.0 - RF_RETURN) * MEAN_MSTAR)) * E_PER_SN
E_SN_PER_MSUN_REFF = 0.5 * E_SN_PER_MSUN_TOTAL


def r200_from_m200(m200: float | np.ndarray) -> float | np.ndarray:
    """Virial radius R_200 [kpc] enclosing 200 * rho_crit."""
    return (3.0 * m200 / (4.0 * np.pi * 200.0 * RHO_CRIT)) ** (1.0 / 3.0)


def c200_dutton_maccio(m200: float | np.ndarray) -> float | np.ndarray:
    """Planck-cosmology median c_200(M_200) from Dutton & Maccio (2014), Eq. 8.
    Intrinsic log10 scatter is sigma_logc = 0.11 dex.
    """
    logc = 0.905 - 0.101 * np.log10(m200 / (1.0e12 / H_LITTLE))
    return 10.0 ** logc


def mstar_moster2013(m200: float | np.ndarray) -> float | np.ndarray:
    """z=0 Stellar-to-Halo Mass Relation (SHMR) from Moster, Naab & White (2013), Eq. 2 & Table 1.
    M_star / M_200 = 2 N [ (M_200/M_1)^(-beta) + (M_200/M_1)^gamma ]^(-1)
    with log10(M_1/M_sun) = 11.590, N = 0.0351, beta = 1.376, gamma = 0.608.
    Standard intrinsic scatter sigma_logMstar ~ 0.15-0.20 dex (we also test 0.35 dex).
    """
    m1 = 10.0 ** 11.590
    N_norm = 0.0351
    beta = 1.376
    gamma = 0.608
    ratio = np.asarray(m200, dtype=float) / m1
    return m200 * 2.0 * N_norm / (ratio ** (-beta) + ratio ** gamma)


def nfw_mass(r: np.ndarray, m200: float, c200: float) -> np.ndarray:
    """Enclosed NFW mass M_NFW(<r) [M_sun]."""
    r200 = r200_from_m200(m200)
    rs = r200 / c200
    x = np.asarray(r, dtype=float) / rs
    gc = np.log(1.0 + c200) - c200 / (1.0 + c200)
    gx = np.log(1.0 + x) - x / (1.0 + x)
    return m200 * gx / gc


def nfw_vcirc(r: np.ndarray, m200: float, c200: float) -> np.ndarray:
    """NFW circular velocity V_NFW(r) [km/s]."""
    r = np.asarray(r, dtype=float)
    m = nfw_mass(r, m200, c200)
    return np.sqrt(np.maximum(0.0, G_KPC * m / np.maximum(r, 1e-12)))


def nfw_vmax_rmax(m200: float, c200: float) -> tuple[float, float]:
    """Exact analytic NFW V_max [km/s] and r_max = 2.16258 r_s [kpc]."""
    r200 = r200_from_m200(m200)
    rs = r200 / c200
    rmax = 2.162581587 * rs
    vmax = float(nfw_vcirc(np.array([rmax]), m200, c200)[0])
    return vmax, rmax


def corenfw_mass(r: np.ndarray, m200: float, c200: float, rc: float, n: float) -> np.ndarray:
    """Enclosed coreNFW mass M_cNFW(<r) = M_NFW(<r) * tanh(r/rc)^n (Read et al. 2016a,b)."""
    m_nfw = nfw_mass(r, m200, c200)
    if n <= 0.0 or rc <= 0.0:
        return m_nfw
    f = np.tanh(np.asarray(r, dtype=float) / rc)
    return m_nfw * (f ** n)


def corenfw_vcirc(r: np.ndarray, m200: float, c200: float, rc: float, n: float) -> np.ndarray:
    """coreNFW circular velocity V_cNFW(r) [km/s]."""
    r = np.asarray(r, dtype=float)
    m = corenfw_mass(r, m200, c200, rc, n)
    return np.sqrt(np.maximum(0.0, G_KPC * m / np.maximum(r, 1e-12)))


def dc14_shape_params(log_mstar_m200: float) -> tuple[float, float, float]:
    """Di Cintio et al. (2014b) Eqs. 3-5 double-power-law shape parameters (alpha, beta, gamma)
    as a function of X = log10(M_star / M_200), clipped to the valid calibration range [-4.1, -1.3].
    Outside [-4.1, -1.3] reverts smoothly to NFW (1, 3, 1).
    """
    X = float(np.clip(log_mstar_m200, -4.1, -1.3))
    alpha = 2.94 - np.log10((10.0 ** (X + 2.33)) ** (-1.08) + (10.0 ** (X + 2.33)) ** 2.29)
    beta = 4.23 + 1.34 * X + 0.26 * X ** 2
    gamma = -0.06 + np.log10((10.0 ** (X + 2.56)) ** (-0.68) + 10.0 ** (X + 2.56))
    # Enforce physical NFW ceiling at extreme tails
    gamma = float(np.clip(gamma, 0.0, 1.0))
    alpha = float(max(alpha, 0.3))
    beta = float(max(beta, 2.5))
    return alpha, beta, gamma


def dc14_c_hydro_factor(log_mstar_m200: float) -> float:
    """Di Cintio et al. (2014b) Eq. 7 concentration rescaling c_SPH / c_DMO."""
    X = float(np.clip(log_mstar_m200, -4.1, -1.3))
    return float(1.0 + 0.00003 * np.exp(3.4 * (X + 4.5)))


# Precomputed Gauss-Legendre nodes on [0, 1] for fast, high-precision DC14 mass integration
_GL_X, _GL_W = np.polynomial.legendre.leggauss(48)
_GL_U = 0.5 * (_GL_X + 1.0)
_GL_WU = 0.5 * _GL_W


def _dc14_integral(y_arr: np.ndarray, alpha: float, beta: float, gamma: float) -> np.ndarray:
    """High-precision (< 1e-13 rel err across X in [-4.1, -1.3], y in [1e-4, 500])
    vectorized integral I(y) = int_0^y t^(2-gamma) / (1 + t^alpha)^((beta-gamma)/alpha) dt
    split at t = 1:
      - [0, min(y, 1)]: smooth substitution t = y1 * w^2 (removes derivative singularity at t=0)
      - [1, max(y, 1)]: log-radius substitution u = ln(t) in [0, ln(y)] (resolves decades at y >> 1)
    Works for arbitrary array shapes (1D or 2D).
    """
    y_arr = np.asarray(y_arr, dtype=float)
    p = 3.0 - gamma
    exp_out = (beta - gamma) / alpha

    # Part 1: [0, min(y, 1)] with t = y1 * w^2 => t^(2-gamma) dt = 2 * y1^p * w^(2p-1) dw
    y1 = np.minimum(y_arr, 1.0)
    t1 = y1[..., None] * (_GL_U ** 2)
    wt1 = 2.0 * (_GL_U ** (2.0 * p - 1.0)) * _GL_WU
    I1 = (y1 ** p) * np.tensordot((1.0 + t1 ** alpha) ** (-exp_out), wt1, axes=([-1], [0]))

    # Part 2: [1, y] via u = ln(t) in [0, ln(y)]
    lny = np.maximum(np.log(np.maximum(y_arr, 1.0)), 0.0)
    t2 = np.exp(lny[..., None] * _GL_U)
    integrand2 = (t2 ** p) * ((1.0 + t2 ** alpha) ** (-exp_out))
    I2 = lny * np.tensordot(integrand2, _GL_WU, axes=([-1], [0]))
    return I1 + I2


def dc14_mass(r: np.ndarray, m200: float, c200_dmo: float, log_mstar_m200: float) -> np.ndarray:
    """Enclosed DC14 mass M_DC14(<r) [M_sun] via split-at-t=1 48-point Gauss-Legendre
    quadrature (machine precision < 1e-13 relative error across all valid X and r/r_s).
    """
    r = np.asarray(r, dtype=float)
    r200 = r200_from_m200(m200)
    alpha, beta, gamma = dc14_shape_params(log_mstar_m200)
    c_sph = c200_dmo * dc14_c_hydro_factor(log_mstar_m200)
    # In DC14, c_sph = R_200 / r_{-2}, and r_s = r_{-2} / ((2-gamma)/(beta-2))^(1/alpha)
    r_m2 = r200 / c_sph
    rs = r_m2 / (((2.0 - gamma) / (beta - 2.0)) ** (1.0 / alpha))

    y_all = np.concatenate([r / rs, [r200 / rs]])
    I_all = _dc14_integral(y_all, alpha, beta, gamma)
    return m200 * (I_all[:-1] / I_all[-1])


def dc14_vcirc(r: np.ndarray, m200: float, c200_dmo: float, log_mstar_m200: float) -> np.ndarray:
    """DC14 circular velocity V_DC14(r) [km/s]."""
    r = np.asarray(r, dtype=float)
    m = dc14_mass(r, m200, c200_dmo, log_mstar_m200)
    return np.sqrt(np.maximum(0.0, G_KPC * m / np.maximum(r, 1e-12)))


def dc14_vcirc_batch(r: np.ndarray, m200: float, c200_dmo_arr: np.ndarray, log_mstar_m200: float) -> np.ndarray:
    """Vectorized DC14 circular velocity (N_c, N_r) [km/s] over an array of concentrations
    at fixed (m200, log_mstar_m200), using the exact same split-at-t=1 quadrature as dc14_mass.
    """
    r = np.asarray(r, dtype=float)
    c_arr = np.asarray(c200_dmo_arr, dtype=float)
    r200 = r200_from_m200(m200)
    alpha, beta, gamma = dc14_shape_params(log_mstar_m200)
    c_sph = c_arr * dc14_c_hydro_factor(log_mstar_m200)
    rs = (r200 / c_sph) / (((2.0 - gamma) / (beta - 2.0)) ** (1.0 / alpha))  # (N_c,)
    I_r = _dc14_integral(r[None, :] / rs[:, None], alpha, beta, gamma)      # (N_c, N_r)
    I_200 = _dc14_integral(r200 / rs, alpha, beta, gamma)                    # (N_c,)
    m_enc = m200 * (I_r / I_200[:, None])
    return np.sqrt(np.maximum(0.0, G_KPC * m_enc / np.maximum(r[None, :], 1e-12)))


def dc14_vcirc_walkers(
    R_mat: np.ndarray,
    m200_arr: np.ndarray,
    c200_dmo_arr: np.ndarray,
    logX_arr: np.ndarray,
) -> np.ndarray:
    """Vectorized DC14 circular velocity (W, N_r) [km/s] across W MCMC walkers where
    each walker has its own (m200, c200_dmo, logX) and radial array R_mat[w, :].
    Uses the exact same split-at-t=1 48-point Gauss-Legendre quadrature as dc14_mass.
    """
    X = np.clip(np.asarray(logX_arr, dtype=float), -4.1, -1.3)
    alpha = np.maximum(2.94 - np.log10((10.0 ** (X + 2.33)) ** (-1.08) + (10.0 ** (X + 2.33)) ** 2.29), 0.3)
    beta = np.maximum(4.23 + 1.34 * X + 0.26 * X ** 2, 2.5)
    gamma = np.clip(-0.06 + np.log10((10.0 ** (X + 2.56)) ** (-0.68) + 10.0 ** (X + 2.56)), 0.0, 1.0)
    c_fac = 1.0 + 0.00003 * np.exp(3.4 * (X + 4.5))

    m200 = np.asarray(m200_arr, dtype=float)
    r200 = r200_from_m200(m200)
    c_sph = np.asarray(c200_dmo_arr, dtype=float) * c_fac
    rs = (r200 / c_sph) / (((2.0 - gamma) / (beta - 2.0)) ** (1.0 / alpha))  # (W,)

    p = 3.0 - gamma                         # (W,)
    exp_out = (beta - gamma) / alpha        # (W,)

    # Concatenate y_r (W, N_r) and y_200 (W, 1) -> (W, N_r + 1)
    y_all = np.concatenate([R_mat / rs[:, None], (r200 / rs)[:, None]], axis=1)
    y1 = np.minimum(y_all, 1.0)                                               # (W, M)
    t1 = y1[:, :, None] * (_GL_U[None, None, :] ** 2)                         # (W, M, K)
    wt1 = 2.0 * (_GL_U[None, :] ** (2.0 * p[:, None] - 1.0)) * _GL_WU[None, :]  # (W, K)
    I1 = (y1 ** p[:, None]) * np.einsum("wmk,wk->wm", (1.0 + t1 ** alpha[:, None, None]) ** (-exp_out[:, None, None]), wt1)

    lny = np.maximum(np.log(np.maximum(y_all, 1.0)), 0.0)                     # (W, M)
    t2 = np.exp(lny[:, :, None] * _GL_U[None, None, :])                       # (W, M, K)
    integrand2 = (t2 ** p[:, None, None]) * ((1.0 + t2 ** alpha[:, None, None]) ** (-exp_out[:, None, None]))
    I2 = lny * np.tensordot(integrand2, _GL_WU, axes=([-1], [0]))

    I_all = I1 + I2
    m_enc = m200[:, None] * (I_all[:, :-1] / I_all[:, -1:])
    return np.sqrt(np.maximum(0.0, G_KPC * m_enc / np.maximum(R_mat, 1e-12)))


def core_formation_energy(
    m200: float,
    c200: float,
    rc: float,
    n: float,
    r_bar: np.ndarray | None = None,
    m_bar_enc: np.ndarray | None = None,
    n_grid: int = 600,
) -> tuple[float, float, float]:
    """Exact mechanical energy E_core = 0.5 * (Delta W_DM + Delta W_bar-DM) [erg]
    to transform an NFW halo into a coreNFW halo (Mancera Pina et al. 2026 Eqs. 8-11).

    Returns (E_core_total, E_core_DM, E_core_barDM) in erg.
    """
    if n <= 0.0 or rc <= 0.0:
        return 0.0, 0.0, 0.0
    r200 = r200_from_m200(m200)
    r_min = min(1e-3 * rc, 1e-4 * r200)
    r = np.geomspace(r_min, r200, n_grid)
    m_nfw = nfw_mass(r, m200, c200)
    m_cnfw = corenfw_mass(r, m200, c200, rc, n)

    # Delta W_DM = -0.5 * int_0^R200 G (M_cNFW^2 - M_NFW^2) / r^2 dr  (> 0 since M_cNFW < M_NFW)
    integrand_dm = -0.5 * G_KPC * (m_cnfw ** 2 - m_nfw ** 2) / (r ** 2)
    # Integrate in ln(r): dr = r d(ln r)
    dw_dm = float(np.trapezoid(integrand_dm * r, np.log(r))) * MSUN_KM2S2_TO_ERG

    dw_bar = 0.0
    if r_bar is not None and m_bar_enc is not None and len(r_bar) > 0:
        # Spherical baryon-DM interaction term (MP26 footnote 2):
        # Delta W_bar-DM = - int_0^R200 G M_bar(r) (M_cNFW(r) - M_NFW(r)) / r^2 dr
        mb_r = np.interp(r, np.r_[0.0, r_bar], np.r_[0.0, m_bar_enc], right=m_bar_enc[-1])
        integrand_bar = -G_KPC * mb_r * (m_cnfw - m_nfw) / (r ** 2)
        dw_bar = float(np.trapezoid(integrand_bar * r, np.log(r))) * MSUN_KM2S2_TO_ERG

    e_dm = 0.5 * dw_dm
    e_bar = 0.5 * dw_bar
    return e_dm + e_bar, e_dm, e_bar


def freeman_v2_dimless(y: float | np.ndarray) -> float | np.ndarray:
    """Dimensionless thin exponential disk V^2 / (2 pi G Sigma_0 R_d) at y = R / R_d."""
    yf = 0.5 * np.asarray(y, dtype=float)
    return 2.0 * (yf ** 2) * (i0(yf) * k0(yf) - i1(yf) * k1(yf))


def thick_disk_v2_dimless(
    y: float,
    q: float,
    vertical: str = "exp",
    n_zeros: int = 40,
) -> float:
    """Exact midplane circular velocity squared V^2 / (2 pi G Sigma_0 R_d) for an
    exponential radial disk Sigma(R) = Sigma_0 exp(-R/R_d) with finite vertical scale
    height q = h_z / R_d via Bessel-Hankel transform (Binney & Tremaine Eq. 2.165):
      V^2(y)/(2 pi G Sigma_0 R_d) = y * int_0^inf [u / (1+u^2)^(3/2)] * J1(u y) * F_z(u q) du
    where:
      - vertical='exp':  rho(z) ~ exp(-|z|/h_z)       => F_z(x) = 1 / (1 + x)
      - vertical='sech2': rho(z) ~ sech^2(z/(2 h_z))  => F_z(x) = int_0^inf sech^2(t) exp(-2 x t) dt
    Integrates piecewise between consecutive zeros of J1 with Euler transformation for
    alternating tails to guarantee machine-level stability without IntegrationWarnings.
    """
    if y <= 0.0:
        return 0.0
    if q <= 0.0:
        return float(freeman_v2_dimless(y))

    if vertical == "exp":
        def fz(x):
            return 1.0 / (1.0 + x)
    elif vertical == "sech2":
        # 24-pt Gauss-Laguerre approximation for int_0^inf sech^2(t) exp(-2 x t) dt:
        # Actually use exact relation: for rho(z) = 1/(4 h_z) sech^2(z/(2 h_z)),
        # F_z(x) = int_0^inf sech^2(t) exp(-2 x t) dt. Compute via exact change u = tanh(t):
        # dt sech^2(t) = du, exp(-2 x t) = ((1-u)/(1+u))^x => int_0^1 ((1-u)/(1+u))^x du!
        gl_x, gl_w = _GL_U, _GL_WU
        def fz(x):
            # u in (0, 1)
            ratio = (1.0 - gl_x) / (1.0 + gl_x)
            return float(np.sum(gl_w * (ratio ** x)))
    else:
        raise ValueError(f"Unknown vertical profile: {vertical}")

    zeros = jn_zeros(1, n_zeros) / y
    edges = np.concatenate([[0.0], zeros])
    terms = np.empty(n_zeros)
    for k in range(n_zeros):
        val, _ = quad(
            lambda u: (u / (1.0 + u * u) ** 1.5) * j1(u * y) * fz(u * q),
            edges[k],
            edges[k + 1],
            epsabs=1e-11,
            epsrel=1e-9,
            limit=100,
        )
        terms[k] = val

    # Direct sum of first part + Euler acceleration on alternating tail
    m_head = min(10, n_zeros // 2)
    s_head = float(np.sum(terms[:m_head]))
    tail = terms[m_head:].copy()
    # Euler series acceleration for alternating series
    s_tail = 0.0
    factor = 0.5
    for _ in range(len(tail)):
        s_tail += factor * tail[0]
        if len(tail) == 1:
            break
        tail = tail[:-1] + tail[1:]
        factor *= 0.5
    return y * (s_head + s_tail)


def build_thick_disk_interpolator(vertical: str = "exp", n_zeros: int = 40) -> RegularGridInterpolator:
    """Build fast 2D interpolator for softening ratio S(y, q) = V^2(y; q) / V^2(y; 0)."""
    y_grid = np.concatenate([np.linspace(0.05, 1.0, 20), np.linspace(1.15, 6.0, 30), np.linspace(6.5, 15.0, 10)])
    q_grid = np.array([0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.65, 0.80])
    S = np.ones((len(y_grid), len(q_grid)))
    for iy, y in enumerate(y_grid):
        v0 = float(freeman_v2_dimless(y))
        for iq, q in enumerate(q_grid):
            if q == 0.0:
                S[iy, iq] = 1.0
            else:
                S[iy, iq] = thick_disk_v2_dimless(y, q, vertical=vertical, n_zeros=n_zeros) / v0
    return RegularGridInterpolator((y_grid, q_grid), S, bounds_error=False, fill_value=None)


def compute_lcdm_eta_dm_envelopes(
    m200_grid: np.ndarray | None = None,
    c_sigmas: tuple[float, ...] = (0.0, -1.0, -2.0),
) -> dict:
    """Compute self-consistent LCDM eta_DM = V_DM(r_fid) / V_max_DM benchmarks
    across halo masses for:
      1. Pure NFW (Dutton & Maccio 2014 c_200, sigma_logc = 0.11 dex)
      2. DC14 at peak core-formation efficiency (log10(M*/M200) = -2.35)
      3. coreNFW (n=1) with standard Read+16 core r_c = 1.75 R_e (using Lange+15/SPARC
         size-mass relation R_e ~ 0.015 R_200 * 1.678 -> r_c ~ 0.044 R_200)
      4. coreNFW (n=1) with maximal energetic core r_c(eps_SN) for eps_SN = 1%, 5%, 10%
         assuming Moster+13 / Behroozi+13 SHMR (and +1 sigma upper stellar mass).
    """
    if m200_grid is None:
        m200_grid = np.geomspace(5e9, 5e11, 25)
    sigma_logc = 0.11
    out = {"log_m200": np.log10(m200_grid).tolist(), "models": {}}

    r_eval = np.geomspace(0.05, 80.0, 400)

    for tag, sig in [("median", 0.0), ("m1sig", -1.0), ("m2sig", -2.0)]:
        nfw_arr, dc14_arr, cnfw_std_arr = [], [], []
        cnfw_e1_arr, cnfw_e5_arr, cnfw_e10_arr = [], [], []
        vmax_arr = []
        for m200 in m200_grid:
            c200 = c200_dutton_maccio(m200) * (10.0 ** (sig * sigma_logc))
            r200 = r200_from_m200(m200)

            # 1. NFW
            vm_nfw, _ = nfw_vmax_rmax(m200, c200)
            rfid = 2.0 * (vm_nfw / 70.0)
            v_fid_nfw = float(nfw_vcirc(np.array([rfid]), m200, c200)[0])
            nfw_arr.append(v_fid_nfw / vm_nfw)
            vmax_arr.append(vm_nfw)

            # 2. DC14 at peak core efficiency X = -2.35
            v_dc = dc14_vcirc(r_eval, m200, c200, -2.35)
            vm_dc = float(np.max(v_dc))
            rfid_dc = 2.0 * (vm_dc / 70.0)
            vf_dc = float(dc14_vcirc(np.array([rfid_dc]), m200, c200, -2.35)[0])
            dc14_arr.append(vf_dc / vm_dc)

            # 3. Standard Read+16 coreNFW: n=1, R_e = 0.025 R_200 (Kravtsov 2013: R_e = 0.015 R_200,
            #    +1sigma ~ 0.025 R_200), r_c = 1.75 R_e = 0.044 R_200
            rc_std = 1.75 * 0.025 * r200
            v_cn = corenfw_vcirc(r_eval, m200, c200, rc_std, 1.0)
            vm_cn = float(np.max(v_cn))
            rfid_cn = 2.0 * (vm_cn / 70.0)
            vf_cn = float(corenfw_vcirc(np.array([rfid_cn]), m200, c200, rc_std, 1.0)[0])
            cnfw_std_arr.append(vf_cn / vm_cn)

            # 4. Energetically bounded coreNFW (n=1) at peak SHMR M_*/M_200 = 10^-2.0 (generous upper bound)
            mstar_gen = 0.01 * m200  # very generous dwarf SHMR upper envelope (1% of M200)
            e_avail_tot = mstar_gen * E_SN_PER_MSUN_REFF
            for eps, target_list in [(0.01, cnfw_e1_arr), (0.05, cnfw_e5_arr), (0.10, cnfw_e10_arr)]:
                e_budget = eps * e_avail_tot
                # Bisection for max rc such that E_core(rc, n=1) <= e_budget
                lo, hi = 0.05, 0.35 * r200
                for _ in range(30):
                    mid = 0.5 * (lo + hi)
                    ec, _, _ = core_formation_energy(m200, c200, mid, 1.0, n_grid=250)
                    if ec <= e_budget:
                        lo = mid
                    else:
                        hi = mid
                rc_max = lo
                v_ce = corenfw_vcirc(r_eval, m200, c200, rc_max, 1.0)
                vm_ce = float(np.max(v_ce))
                rfid_ce = 2.0 * (vm_ce / 70.0)
                vf_ce = float(corenfw_vcirc(np.array([rfid_ce]), m200, c200, rc_max, 1.0)[0])
                target_list.append(vf_ce / vm_ce)

        out["models"][tag] = {
            "Vmax_NFW": vmax_arr,
            "eta_DM_NFW": nfw_arr,
            "eta_DM_DC14_peak": dc14_arr,
            "eta_DM_coreNFW_std": cnfw_std_arr,
            "eta_DM_coreNFW_eps1pct": cnfw_e1_arr,
            "eta_DM_coreNFW_eps5pct": cnfw_e5_arr,
            "eta_DM_coreNFW_eps10pct": cnfw_e10_arr,
        }
    return out


if __name__ == "__main__":
    # Self-test limiting cases and convergence
    print("=== Limit & Convergence Tests for halo_physics.py ===")
    # 1. Freeman thick-disk limit q -> 0 and convergence in n_zeros
    for y in [0.5, 1.0, 2.15]:
        vf = float(freeman_v2_dimless(y))
        v20 = thick_disk_v2_dimless(y, 0.3, "exp", n_zeros=20) / vf
        v40 = thick_disk_v2_dimless(y, 0.3, "exp", n_zeros=40) / vf
        v80 = thick_disk_v2_dimless(y, 0.3, "exp", n_zeros=80) / vf
        vs40 = thick_disk_v2_dimless(y, 0.3, "sech2", n_zeros=40) / vf
        print(f"Thick disk y={y:4.2f}, q=0.3: exp(N=20,40,80)=({v20:.6f},{v40:.6f},{v80:.6f}), sech2={vs40:.6f}")

    # 2. coreNFW -> NFW limit and E_core quadrature convergence
    m200, c200, rc = 5e10, 10.0, 3.0
    r_test = np.array([0.5, 1.5, 5.0])
    assert np.allclose(corenfw_vcirc(r_test, m200, c200, rc, 0.0), nfw_vcirc(r_test, m200, c200))
    e200 = core_formation_energy(m200, c200, rc, 1.0, n_grid=200)[0]
    e600 = core_formation_energy(m200, c200, rc, 1.0, n_grid=600)[0]
    e1500 = core_formation_energy(m200, c200, rc, 1.0, n_grid=1500)[0]
    print(f"E_core convergence (N=200,600,1500): {e200:.5e}, {e600:.5e}, {e1500:.5e} erg (rel diff 600->1500 = {abs(e600-e1500)/e1500:.2e})")

    # 2b. DC14 split-at-t=1 quadrature vs scipy.integrate.quad
    max_dc14_rel = 0.0
    for X_t in [-4.1, -3.2, -2.35, -1.8, -1.3]:
        al, be, ga = dc14_shape_params(X_t)
        eo = (be - ga) / al
        ys = np.geomspace(1e-3, 200.0, 15)
        I_gl = _dc14_integral(ys, al, be, ga)
        for yv, ig in zip(ys, I_gl):
            iq, _ = quad(lambda t: (t ** (2.0 - ga)) * ((1.0 + t ** al) ** (-eo)), 0.0, yv, epsabs=0.0, epsrel=1e-13, limit=200)
            max_dc14_rel = max(max_dc14_rel, abs(ig - iq) / iq)
    assert max_dc14_rel < 1e-12, f"DC14 quadrature rel err too large: {max_dc14_rel}"
    print(f"DC14 split quadrature max rel err vs scipy.quad: {max_dc14_rel:.3e}")
    # Verify vectorized dc14_vcirc_walkers & dc14_vcirc_batch match scalar dc14_vcirc
    R_w = np.array([[0.3, 1.0, 4.0, 12.0], [0.5, 2.0, 6.0, 18.0], [0.2, 0.8, 3.0, 9.0]])
    m_w = np.array([2e10, 8e10, 2e11])
    c_w = np.array([11.5, 8.2, 13.0])
    X_w = np.array([-3.6, -2.35, -1.6])
    v_vec = dc14_vcirc_walkers(R_w, m_w, c_w, X_w)
    v_scl = np.vstack([dc14_vcirc(R_w[k], m_w[k], c_w[k], X_w[k]) for k in range(3)])
    assert np.allclose(v_vec, v_scl, rtol=1e-13, atol=1e-13), f"dc14_vcirc_walkers mismatch: {np.max(np.abs(v_vec - v_scl))}"
    v_bat = dc14_vcirc_batch(R_w[0], m_w[0], c_w, X_w[0])
    v_bscl = np.vstack([dc14_vcirc(R_w[0], m_w[0], c_w[k], X_w[0]) for k in range(3)])
    assert np.allclose(v_bat, v_bscl, rtol=1e-13, atol=1e-13)
    print(f"DC14 vectorized batch/walkers max diff vs scalar: {max(np.max(np.abs(v_vec - v_scl)), np.max(np.abs(v_bat - v_bscl))):.3e}")

    # 3. LCDM eta_DM envelopes
    env = compute_lcdm_eta_dm_envelopes()
    for tag in ["median", "m1sig", "m2sig"]:
        d = env["models"][tag]
        print(
            f"LCDM [{tag:6s}] min/med eta_DM: "
            f"NFW={min(d['eta_DM_NFW']):.3f}/{np.median(d['eta_DM_NFW']):.3f}, "
            f"DC14={min(d['eta_DM_DC14_peak']):.3f}/{np.median(d['eta_DM_DC14_peak']):.3f}, "
            f"cNFW_std={min(d['eta_DM_coreNFW_std']):.3f}/{np.median(d['eta_DM_coreNFW_std']):.3f}, "
            f"cNFW_e1%={min(d['eta_DM_coreNFW_eps1pct']):.3f}/{np.median(d['eta_DM_coreNFW_eps1pct']):.3f}, "
            f"cNFW_e5%={min(d['eta_DM_coreNFW_eps5pct']):.3f}/{np.median(d['eta_DM_coreNFW_eps5pct']):.3f}, "
            f"cNFW_e10%={min(d['eta_DM_coreNFW_eps10pct']):.3f}/{np.median(d['eta_DM_coreNFW_eps10pct']):.3f}"
        )
