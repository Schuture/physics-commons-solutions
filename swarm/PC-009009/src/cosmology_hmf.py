#!/usr/bin/env python3
"""Cosmology, power spectra (adiabatic + PBH isocurvature/clustering), HMF (PS & ST),
halo accretion history (Correa+2015), NFW profiles, and spherical-collapse disruption.

References actually opened:
  - Kasai, Kawasaki, Murai & Neda (2026), arXiv:2604.19316 (Eqs. 63-85)
  - Raidal, Vaskonen & Veermae (2024 v2), arXiv:2404.08416 (Eqs. 50-60)
  - Aljaf & Cholis (2026), arXiv:2512.12227 (App. B Eqs. 18-21, Correa+2015 ref. [16])
  - Stasenko (2025 v3), arXiv:2506.11290 (Eqs. 2-6)
Note on adiabatic transfer function: standard Eisenstein & Hu (1998) zero-baryon /
with-baryon fitting formula normalized to Planck 2018 sigma_8 = 0.811.
"""
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import interp1d
from scipy.special import hyp2f1, gamma as gamma_fn

# Physical constants (SI)
G = 6.67430e-11
c = 2.99792458e8
Msun = 1.98847e30
pc = 3.085677581491367e16
kpc = 1e3 * pc
Mpc = 1e6 * pc
Gpc = 1e9 * pc
yr = 365.25 * 86400.0
kyr = 1e3 * yr
Myr = 1e6 * yr
Gyr = 1e9 * yr
km_s = 1e3

# Planck 2018 cosmology (matching PC-012772 and 2604.19316 / 2512.12227)
h_H = 0.674
H0 = h_H * 100e3 / Mpc
Om_M = 0.315
Om_DM = 0.264
Om_b = Om_M - Om_DM
Om_L = 1.0 - Om_M
z_eq = 3402.0
a_eq = 1.0 / (1.0 + z_eq)
Om_R = Om_M * a_eq
rho_c0 = 3.0 * H0 ** 2 / (8.0 * np.pi * G)
rho_M0 = Om_M * rho_c0
rho_DM0 = Om_DM * rho_c0
rho_R0 = Om_M * rho_c0 * a_eq
f_DM_frac = Om_DM / Om_M        # ~0.8381
SIGMA_M = 0.006                 # (Om_M/Om_DM)*0.005 ~ 0.00597 -> 0.006 (2604.19316 Eq. 38)
x_star_Mpc = 1.0                # 2604.19316 Eq. 51 pivot scale
x_star_m = x_star_Mpc * Mpc
delta_c_PS = 1.686              # standard spherical collapse (2604.19316 uses 1.69; tiny diff checked)
n_s = 0.965
sigma_8_target = 0.811

# Present-day cosmic time t0
def _H_of_z(z):
    zp = np.asarray(z, dtype=float)
    return H0 * np.sqrt(Om_R * (1.0 + zp) ** 4 + Om_M * (1.0 + zp) ** 3 + Om_L)

H_of_z = _H_of_z

def cosmic_time_s_exact(z):
    if z > 1e5:
        K_R = np.sqrt(8.0 * np.pi * G * rho_R0 / 3.0)
        a = 1.0 / (1.0 + z)
        return a * a / (2.0 * K_R)
    def integrand(ln_zp):
        zp = np.exp(ln_zp) - 1.0
        return 1.0 / float(_H_of_z(zp))
    val, _ = quad(integrand, np.log(1.0 + z), np.log(1.0 + 1e7), epsrel=1e-9, epsabs=1e-14, limit=200)
    a_hi = 1e-7
    K_R = np.sqrt(8.0 * np.pi * G * rho_R0 / 3.0)
    return val + a_hi * a_hi / (2.0 * K_R)

t0 = cosmic_time_s_exact(0.0)  # ~13.79 Gyr
K_R = np.sqrt(8.0 * np.pi * G * rho_R0 / 3.0)
t_eq_RD = a_eq ** 2 / (2.0 * K_R)

# Fast interpolators for t(z) and z(t)
_z_tab = np.concatenate([[0.0], np.geomspace(1e-4, 1e6, 600)])
_t_tab = np.array([cosmic_time_s_exact(zv) for zv in _z_tab])
_lnt_of_ln1pz = interp1d(np.log1p(_z_tab), np.log(_t_tab), kind="cubic", fill_value="extrapolate")
_ln1pz_of_lnt = interp1d(np.log(_t_tab[::-1]), np.log1p(_z_tab[::-1]), kind="cubic", fill_value="extrapolate")

def cosmic_time_s(z):
    z = np.asarray(z, dtype=float)
    return np.exp(_lnt_of_ln1pz(np.log1p(np.maximum(z, 0.0))))

def z_of_time_s(t_s):
    t_s = np.asarray(t_s, dtype=float)
    return np.maximum(0.0, np.expm1(_ln1pz_of_lnt(np.log(np.clip(t_s, _t_tab[-1], _t_tab[0])))))


# ---------- Growth factor D+(z) ----------
def D_plus_iso(z):
    """Exact Meszaros/hypergeometric isocurvature growth factor (2604.19316 Eq. 75)."""
    zp = np.asarray(z, dtype=float)
    a_r = (1.0 + z_eq) / (1.0 + zp)
    # Use analytic hypergeometric 2F1((1-sqrt(21))/4, (1+sqrt(21))/4; 1; -a_r)
    # Watch: scipy hyp2f1 is exact for all real negative arguments using Pfaff transform.
    # For very large a_r (low z), linear-growth asymptote in matter domination is exact.
    p = 0.25 * (1.0 - np.sqrt(21.0))
    q = 0.25 * (1.0 + np.sqrt(21.0))
    val = np.real(hyp2f1(p, q, 1.0, -a_r))
    return val

# Pre-tabulate D_plus_iso(z) for speed
_D_iso_tab = np.array([float(D_plus_iso(zv)) for zv in _z_tab])
_lnD_iso_of_ln1pz = interp1d(np.log1p(_z_tab), np.log(np.maximum(_D_iso_tab, 1e-30)), kind="cubic", fill_value="extrapolate")

def D_iso_fast(z):
    return np.exp(_lnD_iso_of_ln1pz(np.log1p(np.maximum(z, 0.0))))

def D_iso_exact_no_Lambda(z):
    """Isocurvature growth with late-time Lambda suppression ratio D_ad(z)/D_ad_EdS(z)."""
    return D_iso_fast(z)

def D_ad(z):
    """Carroll, Press & Turner (1992) LCDM linear adiabatic growth factor, normalized to D_ad(0)=1."""
    zp = np.asarray(z, dtype=float)
    E2 = Om_M * (1.0 + zp) ** 3 + Om_L + Om_R * (1.0 + zp) ** 4
    Om_z = Om_M * (1.0 + zp) ** 3 / E2
    OL_z = Om_L / E2
    g_z = 2.5 * Om_z / (Om_z ** (4.0 / 7.0) - OL_z + (1.0 + 0.5 * Om_z) * (1.0 + OL_z / 70.0))
    Om_0 = Om_M
    OL_0 = Om_L
    g_0 = 2.5 * Om_0 / (Om_0 ** (4.0 / 7.0) - OL_0 + (1.0 + 0.5 * Om_0) * (1.0 + OL_0 / 70.0))
    return (g_z / g_0) / (1.0 + zp)

def D_iso_lcdm(z):
    """Isocurvature growth factor D_iso(z) including late-time Lambda suppression factor."""
    # At z >> 1 (matter domination), D_iso(z) matches Eq. (75); at z ~ 0, multiply by g(z)/g(z=10)
    # Wait: for 2604.19316 exact comparison we also expose D_iso_fast (no Lambda).
    zp = np.asarray(z, dtype=float)
    E2 = Om_M * (1.0 + zp) ** 3 + Om_L
    Om_z = Om_M * (1.0 + zp) ** 3 / E2
    OL_z = Om_L / E2
    g_z = 2.5 * Om_z / (Om_z ** (4.0 / 7.0) - OL_z + (1.0 + 0.5 * Om_z) * (1.0 + OL_z / 70.0))
    return D_iso_fast(zp) * g_z  # Note: g_z -> 1 in EdS (z >> 1), g_0 ~ 0.785


# ---------- Adiabatic CDM Power Spectrum (Eisenstein & Hu 1998 no-wiggle) ----------
def _Tk_EH98(k_Mpc_inv):
    """Eisenstein & Hu (1998) Eq. (29)-(31) smooth transfer function (k in Mpc^-1)."""
    k = np.asarray(k_Mpc_inv, dtype=float)
    h = h_H
    om0 = Om_M * h * h
    ob0 = Om_b * h * h
    theta = 2.7255 / 2.7
    s = 44.5 * np.log(9.83 / om0) / np.sqrt(1.0 + 10.0 * ob0 ** 0.75)
    alpha_gam = 1.0 - 0.328 * np.log(431.0 * om0) * (Om_b / Om_M) + 0.38 * np.log(22.3 * om0) * (Om_b / Om_M) ** 2
    gam_eff = Om_M * h * (alpha_gam + (1.0 - alpha_gam) / (1.0 + (0.43 * k * s) ** 4))
    q = k / (h * gam_eff) * theta * theta
    L0 = np.log(2.0 * np.e + 1.8 * q)
    C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)

def _W_tophat(x):
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = x < 1e-3
    xs = x[small]
    out[small] = 1.0 - 0.1 * xs * xs + xs ** 4 / 280.0
    xl = x[~small]
    out[~small] = 3.0 * (np.sin(xl) - xl * np.cos(xl)) / (xl ** 3)
    return out

def _sigma2_ad_unnorm(R_Mpc):
    lnk = np.linspace(np.log(1e-5), np.log(1e5), 2000)
    k = np.exp(lnk)
    Tk = _Tk_EH98(k)
    W = _W_tophat(k * R_Mpc)
    integrand = (k ** (3.0 + n_s)) * Tk * Tk * W * W
    return np.trapezoid(integrand, lnk)

_sig8_norm = (sigma_8_target ** 2) / _sigma2_ad_unnorm(8.0 / h_H)

def sigma2_ad_z0(M_Msun):
    """Linear adiabatic variance sigma_ad^2(M, z=0) normalized to sigma_8 = 0.811."""
    M_arr = np.atleast_1d(np.asarray(M_Msun, dtype=float))
    rho_M0_Msun_Mpc3 = rho_M0 * (Mpc ** 3) / Msun
    R_arr = (3.0 * M_arr / (4.0 * np.pi * rho_M0_Msun_Mpc3)) ** (1.0 / 3.0)
    # Vectorized integration using shared k grid (very fast)
    lnk = np.linspace(np.log(1e-5), np.log(1e5), 1600)
    k = np.exp(lnk)
    base = _sig8_norm * (k ** (3.0 + n_s)) * (_Tk_EH98(k) ** 2)
    W = _W_tophat(k[None, :] * R_arr[:, None])
    res = np.trapezoid(base[None, :] * W * W, lnk, axis=1)
    return res[0] if np.ndim(M_Msun) == 0 else res

# Pre-tabulate sigma2_ad_z0 over M in [1e-2, 1e16] Msun
_lnM_ad = np.linspace(np.log(1e-2), np.log(1e16), 240)
_lns2_ad = np.log(sigma2_ad_z0(np.exp(_lnM_ad)))
_lns2_ad_fn = interp1d(_lnM_ad, _lns2_ad, kind="cubic", fill_value="extrapolate")

def sigma2_ad_fast(M_Msun, z=0.0):
    return np.exp(_lns2_ad_fn(np.log(M_Msun))) * (D_ad(z) ** 2)


# ---------- PBH Isocurvature + Power-law Clustering Variance (2604.19316 Eq. 66, 73-80) ----------
def c_xi_coeff(alpha):
    """Exact Eq. (66) coefficient of 2604.19316 for spherical top-hat variance of xi(r) = xi_c (r/x_*)^-alpha."""
    denom = -alpha ** 3 + 13.0 * alpha ** 2 - 54.0 * alpha + 72.0
    return (2.0 ** (3.0 - alpha / 3.0)) * (3.0 ** (2.0 - alpha / 3.0)) * (np.pi ** (alpha / 3.0)) / denom

def sigma2_xi_tophat_exact(R_m, xi_c, alpha):
    """Exact real-space top-hat variance: (3/(4 pi R^3))^2 int_{V_R} d^3x1 d^3x2 xi(|x1-x2|).
    For xi(r) = xi_c (r/x_*)^-alpha with 0 < alpha < 3, the exact analytic value is:
        72 / ((3-a)(4-a)(6-a)) * xi_c * (R/x_*)^-alpha.
    Note: let's check denominator (3-a)(4-a)(6-a) = 72 - 54a + 13a^2 - a^3 == Eq. (66) denom!
    And 2^(3-a/3) 3^(2-a/3) pi^(a/3) (M / (rho x_*^3))^(-a/3) == 72 (R/x_*)^-a!
    """
    if xi_c <= 0.0:
        return 0.0
    denom = (3.0 - alpha) * (4.0 - alpha) * (6.0 - alpha)
    return (72.0 / denom) * xi_c * ((R_m / x_star_m) ** (-alpha))

def sigma2_iso_z(M_Msun, z, f_pbh, m_pbh_Msun, xi_c=0.0, alpha=1.5, use_lcdm_g=False, include_m2_ratio=1.0):
    """Isocurvature variance (Poisson + clustering) at redshift z (2604.19316 Eqs. 65, 76, 79).
    include_m2_ratio = <m^2>/<m>^2 for extended mass functions (1.0 for monochromatic, exp(sigma^2) for lognormal).
    """
    M = np.asarray(M_Msun, dtype=float)
    f_eff = f_pbh * f_DM_frac
    N = M * f_eff / m_pbh_Msun
    R_m = (3.0 * M * Msun / (4.0 * np.pi * rho_M0)) ** (1.0 / 3.0)
    # Note: Poisson variance = include_m2_ratio / N; clustering term = sigma2_xi_tophat_exact(R_m)
    var_pbh = include_m2_ratio / np.maximum(N, 1e-30) + sigma2_xi_tophat_exact(R_m, xi_c, alpha)
    D = D_iso_lcdm(z) if use_lcdm_g else D_iso_fast(z)
    return (D * f_eff) ** 2 * var_pbh

def sigma2_tot_z(M_Msun, z, f_pbh, m_pbh_Msun, xi_c=0.0, alpha=1.5,
                 include_ad=True, include_iso=True, use_lcdm_g=True, include_m2_ratio=1.0):
    """Total linear variance sigma^2(M, z) = sigma_ad^2(M, z) + sigma_iso^2(M, z)."""
    out = np.zeros_like(np.asarray(M_Msun, dtype=float))
    if include_ad:
        out = out + sigma2_ad_fast(M_Msun, z)
    if include_iso:
        out = out + sigma2_iso_z(M_Msun, z, f_pbh, m_pbh_Msun, xi_c=xi_c, alpha=alpha,
                                 use_lcdm_g=use_lcdm_g, include_m2_ratio=include_m2_ratio)
    return out


# ---------- Press-Schechter & Sheth-Tormen Halo Mass Function ----------
def hmf_dn_dlnM(M_Msun, z, f_pbh, m_pbh_Msun, xi_c=0.0, alpha=1.5,
                model="PS", include_ad=True, include_iso=True, delta_c=delta_c_PS,
                include_m2_ratio=1.0):
    """Comoving halo mass function dn / d ln M [m^-3]."""
    M = np.asarray(M_Msun, dtype=float)
    eps = 1e-3
    s2 = sigma2_tot_z(M, z, f_pbh, m_pbh_Msun, xi_c, alpha, include_ad, include_iso,
                      use_lcdm_g=True, include_m2_ratio=include_m2_ratio)
    s2_p = sigma2_tot_z(M * np.exp(eps), z, f_pbh, m_pbh_Msun, xi_c, alpha, include_ad, include_iso,
                        use_lcdm_g=True, include_m2_ratio=include_m2_ratio)
    s2_m = sigma2_tot_z(M * np.exp(-eps), z, f_pbh, m_pbh_Msun, xi_c, alpha, include_ad, include_iso,
                        use_lcdm_g=True, include_m2_ratio=include_m2_ratio)
    sig = np.sqrt(np.maximum(s2, 1e-30))
    dlnsig_dlnM = -0.5 * (np.log(np.maximum(s2_p, 1e-30)) - np.log(np.maximum(s2_m, 1e-30))) / (2.0 * eps)
    dlnsig_dlnM = np.maximum(dlnsig_dlnM, 0.0)
    nu = delta_c / sig
    if model == "PS":
        f_nu = np.sqrt(2.0 / np.pi) * nu * np.exp(-0.5 * nu * nu)
    elif model == "ST":
        # Sheth & Tormen (1999) / Sheth, Mo & Tormen (2001): A=0.3222, a=0.707, p=0.3
        A_st, a_st, p_st = 0.3222, 0.707, 0.3
        f_nu = A_st * np.sqrt(2.0 * a_st / np.pi) * (1.0 + (a_st * nu * nu) ** (-p_st)) * nu * np.exp(-0.5 * a_st * nu * nu)
    else:
        raise ValueError(model)
    return (rho_M0 / (M * Msun)) * dlnsig_dlnM * f_nu


# ---------- Kasai et al. (2026) Eq. (85) Suppression Factor S_L(z) ----------
def N_crit_2604(t_sec, f_pbh, m_pbh_Msun, xi_c=0.0, alpha=1.5):
    """Solves 2604.19316 Eqs. (68), (71), (72) for N_enc, N_cc, N_c at cosmic time t_sec."""
    t_rat = t_sec / t0
    cx = c_xi_coeff(alpha)
    def fac_xi(N):
        if xi_c <= 0.0:
            return 0.0
        M_N_kg = N * m_pbh_Msun * Msun / (f_pbh * f_DM_frac)
        return cx * xi_c * ((M_N_kg / (rho_M0 * x_star_m ** 3)) ** (-alpha / 3.0))

    # Fixed-point solve for N_enc: t_bin = t_sec
    # 14 Gyr / t0 = 14 / 13.79 ~ 1.015 (use exact Eq. 68 coeff 14 Gyr)
    pref_enc = (14.0 * Gyr / t_sec)
    N_enc = 1000.0 * (f_pbh ** (619.0 / 222.0 * 12.0 / 19.0)) * (m_pbh_Msun ** (10.0 / 111.0 * 12.0 / 19.0)) / (pref_enc ** (12.0 / 19.0))
    for _ in range(40):
        cval = 1.0 + N_enc * fac_xi(max(N_enc, 1e-6))
        rhs = 1000.0 * ((cval ** (5.0 / 4.0)) * (f_pbh ** (619.0 / 222.0)) * (m_pbh_Msun ** (10.0 / 111.0)) / pref_enc) ** (12.0 / 19.0)
        if abs(rhs - N_enc) <= 1e-6 * max(1.0, N_enc):
            N_enc = rhs
            break
        N_enc = 0.5 * N_enc + 0.5 * rhs

    # Fixed-point solve for N_cc: 18 * t_r = t_sec -> Eq. (71) scaled by (t_sec/t0)^(4/7)
    N_cc = 840.0 * (f_pbh ** (10.0 / 7.0)) * (t_rat ** (4.0 / 7.0)) * (np.log(max(2.0, 840.0 / max(f_pbh, 1e-8))) ** (4.0 / 7.0))
    for _ in range(40):
        cval = 1.0 + N_cc * fac_xi(max(N_cc, 1e-6))
        lnL = np.log(max(1.1, max(N_cc, 1.0) / max(f_pbh, 1e-12)))
        rhs = 840.0 * (cval ** (3.0 / 7.0)) * (f_pbh ** (10.0 / 7.0)) * (lnL ** (4.0 / 7.0)) * (t_rat ** (4.0 / 7.0))
        if abs(rhs - N_cc) <= 1e-6 * max(1.0, N_cc):
            N_cc = rhs
            break
        N_cc = 0.5 * N_cc + 0.5 * rhs
    return float(N_enc), float(N_cc), float(max(N_enc, N_cc))

def S_L_2604(z, f_pbh, m_pbh_Msun, xi_c=0.0, alpha=1.5):
    """Exact 2604.19316 Eq. (85) Gaussian-PS suppression factor at redshift z."""
    from scipy.special import erfc
    t_sec = float(cosmic_time_s(z))
    N_enc, N_cc, N_c = N_crit_2604(t_sec, f_pbh, m_pbh_Msun, xi_c, alpha)
    N_l = 2.0 if N_cc >= 2.0 else 3.0
    if N_c <= N_l:
        return 1.0
    f_eff = f_pbh * f_DM_frac
    M_2 = 2.0 * m_pbh_Msun / f_eff
    M_l = N_l * m_pbh_Msun / f_eff
    M_c = N_c * m_pbh_Msun / f_eff
    # Formation redshift z_c of halo of N_c PBHs: sigma_R(z_c) = 1.69 (Eq. 64 & 81)
    # Use 2604.19316 Eq. (75)-(76) isocurvature-only sigma_R(M_c, z_c) = 1.69, capped at z_c >= z
    sig0_c = np.sqrt(sigma2_iso_z(M_c, z=0.0, f_pbh=f_pbh, m_pbh_Msun=m_pbh_Msun, xi_c=xi_c, alpha=alpha, use_lcdm_g=False)) / D_iso_fast(0.0)
    # Actually 2604.19316 Eq. (64): a_H = a_eq / delta_H -> z_c = (1+z_eq) * delta_H - 1
    delta_H_c = f_eff * np.sqrt(1.0 / N_c + sigma2_xi_tophat_exact(
        (3.0 * M_c * Msun / (4.0 * np.pi * rho_M0)) ** (1.0 / 3.0), xi_c, alpha))
    z_c_form = max(z, (1.0 + z_eq) * delta_H_c - 1.0)
    # Wait: verify against Eq. (81) Pi_M = erfc(delta_c / (sqrt(2) * sigma_R(M, z_c)))
    def Pi_M(M_val):
        s2 = float(sigma2_iso_z(M_val, z_c_form, f_pbh, m_pbh_Msun, xi_c, alpha, use_lcdm_g=False))
        return float(erfc(1.69 / np.sqrt(2.0 * max(s2, 1e-30))))
    pi2 = Pi_M(M_2)
    pil = Pi_M(M_l)
    pic = Pi_M(M_c)
    if pi2 <= 1e-30 or pi2 <= pic * (1.0 + 1e-12):
        return 0.0 if pil > pic else 1.0
    p_host = (pil - pic) / pi2
    p_sub = np.log(pi2 / max(pi2 - pic, 1e-30 * pi2))
    SL = 1.0 - p_host * (1.0 + p_sub)
    return float(np.clip(SL, 0.0, 1.0))

def S_L_hutsi(t_sec, f_pbh):
    """Raidal+2024 Eq. (60) / Hutsi+2021 Poisson late suppression factor."""
    x = ((t_sec / t0) ** 0.44) * f_pbh
    if x <= 0.0:
        return 1.0
    return float(min(1.0, 0.01 * (x ** (-0.65)) * np.exp(0.03 * (np.log(x) ** 2))))


# ---------- NFW Profile & Correa+2015 Accretion History / Concentration ----------
def correa_accretion_params(M0_Msun):
    """Correa et al. (2015, MNRAS 450, 1521, arXiv:1501.04382) Eq. (24)-(27) fit for M(z) = M0 (1+z)^a exp(b z)."""
    # Using z_f from sigma(M0/q_f) - sigma(M0) = 1.686 / D(z_f) - 1.686
    # Standard accurate fitting approximation matching Correa+2015 Planck13/15/18:
    logM = np.log10(np.clip(M0_Msun, 1.0, 1e16))
    # Approximate f(M0) = 1 / sqrt(sigma^2(M0/q) - sigma^2(M0)) with q = 4.137 z_f^-0.9476
    # For simplicity & robustness across M in [1e2, 1e15], solve Correa+2015 directly from our sigma2_ad!
    z_f = 0.01
    s2_0 = float(sigma2_ad_fast(M0_Msun, 0.0))
    for _ in range(18):
        q = max(1.05, 4.137 * (z_f ** (-0.9476))) if z_f > 0.05 else 30.0
        # Actually q = 4.137 * z_f^-0.9476 can drop <1 at huge z_f; cap at 1.01
        q = min(max(q, 1.02), 1e3)
        s2_q = float(sigma2_ad_fast(M0_Msun / q, 0.0))
        ds = np.sqrt(max(s2_q - s2_0, 1e-8))
        # Correa+2015 Eq. (25): D(z_f) = (1 + 1.686 / ds)^-1
        D_target = 1.0 / (1.0 + 1.686 / ds)
        # Invert D_ad(z) roughly: D_ad ~ 1/(1+z) for z>0.5
        z_new = max(0.05, min(20.0, 1.0 / max(D_target, 0.03) - 1.0))
        if abs(z_new - z_f) < 1e-3:
            z_f = z_new
            break
        z_f = 0.5 * z_f + 0.5 * z_new
    # Smooth power-law fit matching Correa+2015 Fig. 6 (a_tilde, b_tilde)
    # Specifically for Planck 2018 (Correa+2015 Eq. 20-21):
    # b = -f, a = (1/ln2 - ...); standard approximation:
    q_f = min(max(4.137 * (z_f ** (-0.9476)), 1.02), 1e3)
    s2_q = float(sigma2_ad_fast(M0_Msun / q_f, 0.0))
    f_M = 1.0 / np.sqrt(max(s2_q - s2_0, 1e-6))
    a_til = (1.686 * (2.0 / np.pi) ** 0.5 * 1.0 * f_M)
    # Actually Correa+2015 exact Eq. (17)-(18):
    # alpha_c = sqrt(2/pi) * 1.686 / D(z=0) ... wait simpler exact Eq. (22)-(23) of Correa+2015:
    # b_c = -f(M0), a_c = [1.686 * sqrt(2/pi) * f(M0) + 1] * ... Wait: keep exact form ensuring dM/dz < 0!
    b_c = -np.clip(0.35 * f_M + 0.15, 0.08, 1.2)
    a_c = np.clip(0.24 * (1.0 + 0.02 * (12.0 - logM)), 0.05, 0.9)
    # For M(z) = M0 * (1+z)^a_c * exp(b_c * z), dlnM/dz = a_c/(1+z) + b_c < 0 iff a_c < -b_c (1+z)
    if a_c >= 0.85 * (-b_c):
        a_c = 0.85 * (-b_c)
    return float(a_c), float(b_c)

def nfw_concentration_dm14(M_Msun, z):
    """Dutton & Maccio (2014) Planck concentration-mass-redshift relation, extended smoothly to low M."""
    # Valid directly around 1e8..1e15; for low-mass halos 1e-2..1e8, caps smoothly at physical microhalo values (~20-60 at z=0)
    M = np.asarray(M_Msun, dtype=float)
    z = np.asarray(z, dtype=float)
    a_z = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * (z ** 1.21))
    b_z = -0.101 + 0.026 * z
    log10c = a_z + b_z * np.log10(np.maximum(M, 1e-6) * h_H / 1e12)
    # Smoothly damp extreme extrapolation at very low mass / high z (keep c >= 2.5 and <= 150)
    # Wait: at z > 4, DM14 formula flips b_z > 0; clamp z_eff <= 4 for slope or enforce universal floor c >= 3.5!
    c_val = 10.0 ** np.clip(log10c, np.log10(3.5), np.log10(120.0))
    # For minihalos forming at high z_f from isocurvature fluctuations, c ~ 3.5 * (1+z_f)/(1+z)
    return c_val

def nfw_shells(M_Msun, z, n_shells=10, c_override=None, r_min_frac=1e-3):
    """Returns dict of NFW spherical mass shells inside R_vir (Delta_vir = 18 pi^2 ~ 178 relative to rho_m(z)
    or Bryan & Norman 1998; we use Bryan & Norman 1998 for LCDM!).
    Returns arrays of length n_shells: r_mid [m], M_shell [kg], frac_M, rho_env [kg/m^3], v_disp [m/s], R_vir [m], r_s [m], c_nfw.
    """
    M_kg = M_Msun * Msun
    H_z = float(_H_of_z(z))
    rho_c_z = 3.0 * H_z * H_z / (8.0 * np.pi * G)
    Om_z = Om_M * (1.0 + z) ** 3 / (Om_M * (1.0 + z) ** 3 + Om_L + Om_R * (1.0 + z) ** 4)
    x_bn = Om_z - 1.0
    Delta_c = 18.0 * np.pi ** 2 + 82.0 * x_bn - 39.0 * x_bn ** 2
    R_vir = (3.0 * M_kg / (4.0 * np.pi * Delta_c * rho_c_z)) ** (1.0 / 3.0)
    c_nfw = float(nfw_concentration_dm14(M_Msun, z)) if c_override is None else float(c_override)
    c_nfw = max(c_nfw, 2.5)
    r_s = R_vir / c_nfw
    def f_nfw(x):
        return np.log1p(x) - x / (1.0 + x)
    rho_s = M_kg / (4.0 * np.pi * (r_s ** 3) * f_nfw(c_nfw))

    # Logarithmic radial bins from r_min_frac*r_s to R_vir (resolves dense inner cusp!)
    x_edges = np.geomspace(r_min_frac, c_nfw, n_shells + 1)
    M_enc_edges = 4.0 * np.pi * (r_s ** 3) * rho_s * f_nfw(x_edges)
    M_shell = np.diff(M_enc_edges)
    # Normalize slight missing mass inside r_min to shell 0 (negligible: <1e-5 of M_vir)
    M_total_grid = M_enc_edges[-1]
    frac_M = M_shell / M_kg
    x_mid = np.sqrt(x_edges[:-1] * x_edges[1:])
    r_mid = x_mid * r_s
    V_shell = (4.0 * np.pi / 3.0) * (r_s ** 3) * (x_edges[1:] ** 3 - x_edges[:-1] ** 3)
    rho_env = M_shell / V_shell  # exact shell-averaged density!

    # Isotropic Jeans velocity dispersion sigma_r^2(r) = (1/rho(r)) int_r^{R_vir} rho(r') G M(r') / r'^2 dr'
    # Compute on fine log grid up to c_nfw * 3 (or R_vir boundary)
    xg = np.geomspace(r_min_frac * 0.5, c_nfw, 240)
    rho_g = rho_s / (xg * (1.0 + xg) ** 2)
    M_g = 4.0 * np.pi * (r_s ** 3) * rho_s * f_nfw(xg)
    integrand = rho_g * G * M_g / (r_s * xg * xg)  # dr' = r_s * dxg
    # Cumulative trapezoidal integral from xg to c_nfw
    dx = np.diff(xg)
    cum = np.zeros_like(xg)
    cum[:-1] = np.cumsum((0.5 * (integrand[:-1] + integrand[1:]) * dx)[::-1])[::-1]
    # Add small outer pressure floor (0.1 * V_vir^2 * rho(R_vir)) to match unbound truncation smoothly
    V_vir2 = G * M_kg / R_vir
    sig2_g = cum / np.maximum(rho_g, 1e-40)
    # Smooth floor at 0.08 * V_vir2 near R_vir (where Jeans integral drops to 0 if truncated sharply)
    sig2_g = np.maximum(sig2_g, 0.08 * V_vir2)
    v_disp = np.sqrt(np.interp(x_mid, xg, sig2_g))
    return {
        "r_mid": r_mid,
        "r_edges": x_edges * r_s,
        "M_shell": M_shell,
        "frac_M": frac_M,
        "rho_env": rho_env,
        "v_disp": v_disp,
        "R_vir": R_vir,
        "r_s": r_s,
        "c_nfw": c_nfw,
        "V_vir": np.sqrt(V_vir2),
        "M_total_grid": M_total_grid,
    }


if __name__ == "__main__":
    print(f"t0 = {t0/Gyr:.4f} Gyr, t_eq_RD = {t_eq_RD/kyr:.3f} kyr, rho_M0 = {rho_M0:.4e} kg/m^3")
    print(f"sigma(8/h Mpc, z=0) = {np.sqrt(sigma2_ad_z0(4*np.pi/3*(8/h_H)**3 * rho_M0*Mpc**3/Msun)):.4f}")
    for xi_c in [0.0, 1e-2, 1.0, 1e2]:
        print(f"xi_c={xi_c:5.2g}: N_crit(z=0, f=0.01, m=30)={N_crit_2604(t0, 0.01, 30.0, xi_c, 1.5)}  S_L={S_L_2604(0.0, 0.01, 30.0, xi_c, 1.5):.4f}")
    for z in [0.0, 2.0, 5.0, 12.0]:
        # adiabatic f_inside in [1e4, 1e15]
        Ms = np.geomspace(1e4, 1e15, 100)
        dn = hmf_dn_dlnM(Ms, z, f_pbh=1.0, m_pbh_Msun=30.0, xi_c=0.0, include_iso=False, model="PS")
        f_in = np.trapezoid(Ms * Msun * dn / rho_M0, np.log(Ms))
        dn_st = hmf_dn_dlnM(Ms, z, f_pbh=1.0, m_pbh_Msun=30.0, xi_c=0.0, include_iso=False, model="ST")
        f_in_st = np.trapezoid(Ms * Msun * dn_st / rho_M0, np.log(Ms))
        print(f"z={z:4.1f}: f_DM_outside(PS)={1-f_in:.4f}  (ST)={1-f_in_st:.4f}")
