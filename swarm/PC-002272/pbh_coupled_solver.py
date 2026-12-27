#!/usr/bin/env python3
"""
PC-002272: Joint accretion, Poisson-boosted halo assembly, and clustering
corrections to merger-rate bounds on extended PBH populations.

Implements a self-consistent continuous-redshift coupled population calculation
for an initial log-normal NUMBER distribution p_{N,i}(m_i; M_{c,N}, sigma) and
initial DM fraction f_i, with explicit initial spatial correlation (Poisson xi=0
vs Dizon 2025 arXiv:2506.06648 q-modulated G(q)), exact early three-body
mass-composition factor F_bar(m1, m2) (Raidal, Vaskonen & Veermae 2024/2025
arXiv:2404.08416 Eqs. 75 & 80; Andres-Carcasona et al. 2026 arXiv:2605.15749
Eq. 12, lightest BH ejected), and a clean 3-way ablation:
  - Model A: Fixed masses (no baryonic accretion)
  - Model B (matched separable): Accretion up to fixed z_cut (z_cut=7 for pure
             coupling isolation, and z_cut=10 for Konovalov & Postnov 2026
             comparison) with the SAME cosmic-baryon budget and the SAME
             accretion-driven binary hardening as Model C, but WITHOUT
             continuous halo-assembly cohort freezing or PBH Poisson seeding
             feedback during accretion. (Legacy unbudgeted, unhardened
             Model B_raw at z_cut=10 is retained solely as a diagnostic.)
  - Model C (jointly coupled): Continuous Sheth-Tormen + PBH compound-Poisson
             halo-assembly feedback (bracketing both f^1_evol and f^1_init),
             cohort-resolved mass memory, cosmic baryon depletion, channel-exact
             binary orbital hardening, evolving S1(t_eq)*S2(t, f_z) disruption,
             and collapsed-cohort-only late halo 2/3-body channels.

Accretion regimes:
  1. PR_23 (Park-Ricotti radiative feedback, c_{s,in}=23 km/s):
     Baryon-viable 95% CL bounds (<1e-8 of cosmic baryons consumed).
  2. BHL_edd01 (Sub-Eddington / outflow-regulated BHL, lambda_Edd=0.1, z_reion=7):
     Baryon-viable 95% CL GW merger-rate bounds (<2% of cosmic baryons consumed
     across all 20 grid points, leaving >98% intact; subject to independent
     CMB/21-cm radiative-efficiency assumptions).
  3. BHL_edd1 (Uninhibited Eddington-capped BHL, lambda_Edd=1.0, z_reion=7)
     and BHL_edd10 (super-Eddington check, lambda_Edd=10.0):
     Extreme-accretion MODEL SENSITIVITY STUDY (reporting the N_exp=3
     detection-threshold contour f_{i,3}, NOT 95% CL cosmological constraints,
     because 19-20/20 histories exhaust 100% of cosmic baryons).

Selection function:
  Calibrated semi-analytical LVK O1-O4a detection probability using official
  LIGO-T2000012 ASD curves (data/psd/), Ajith+2008 IMR waveform amplitude,
  Finn & Chernoff (1993) orientation projection CDF, and GWTC-4.0 public
  catalog (data/gwtc4_86_summary.json, 86 events).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/pbh_coupled_solver.py
"""
from __future__ import annotations
import json, math, time
from pathlib import Path
import numpy as np
from scipy import special
from scipy.stats import chi2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
PSD_DIR = DATA / "psd"
OUT = BASE / "results"
FIGS = BASE / "figures"
for d in (DATA, OUT, FIGS):
    d.mkdir(parents=True, exist_ok=True)

# Physical constants & Planck 2018 flat LambdaCDM (matching 2607.06737 Sec 2.2)
OMEGA_M = 0.315
OMEGA_L = 0.685
OMEGA_B = 0.0493
OMEGA_C = OMEGA_M - OMEGA_B
H_VAL = 0.674
H0_S = H_VAL * 100.0 * 1e3 / 3.085677581e22  # s^-1
SIGMA_8 = 0.811
N_S = 0.965
Z_EQ = 3400.0
Z_REC = 1100.0
Z_REION = 7.0
SIGMA_M = 0.005
G_SI = 6.67430e-11
C_SI = 2.99792458e8
M_SUN = 1.98847e30
MPC_M = 3.085677581e22
YR_S = 365.25 * 86400.0
M_P = 1.67262192e-27
K_B = 1.380649e-23
SIGMA_T = 6.6524587e-29
RHO_CRIT_0 = 3.0 * H0_S**2 / (8.0 * math.pi * G_SI)  # kg/m^3
RHO_B0 = OMEGA_B * RHO_CRIT_0
RHO_C0 = OMEGA_C * RHO_CRIT_0
RHO_M0 = OMEGA_M * RHO_CRIT_0
RHO_M0_MSUN_MPC3 = RHO_M0 * (MPC_M**3) / M_SUN
F_BARYON_MAX = OMEGA_B / OMEGA_C  # 0.1855476 max DM fraction increment from baryons
T_SALP_S = 45.0e6 * YR_S  # Eddington Salpeter timescale for eps_r = 0.1
T_UNIV_0 = (2.0 / (3.0 * H0_S * math.sqrt(OMEGA_L))) * math.asinh(math.sqrt(OMEGA_L / OMEGA_M))


def H_z(z: float | np.ndarray) -> float | np.ndarray:
    return H0_S * np.sqrt(OMEGA_M * (1.0 + z)**3 + OMEGA_L)


def t_cosmic(z: float | np.ndarray) -> float | np.ndarray:
    """Cosmic age t(z) in seconds (flat LambdaCDM, exact, matches 2607.06737 Eq. 22)."""
    return (2.0 / (3.0 * H0_S * math.sqrt(OMEGA_L))) * np.arcsinh(
        np.sqrt(OMEGA_L / OMEGA_M) * (1.0 + z)**(-1.5)
    )


def D_growth_norm(z: np.ndarray) -> np.ndarray:
    """Normalized linear growth factor D(z) with D(0)=1 (Carroll-Press-Turner fit, <0.5% err)."""
    ez2 = OMEGA_M * (1.0 + z)**3 + OMEGA_L
    om = OMEGA_M * (1.0 + z)**3 / ez2
    ol = OMEGA_L / ez2
    g = 2.5 * om / (om**(4.0 / 7.0) - ol + (1.0 + 0.5 * om) * (1.0 + ol / 70.0))
    ez2_0 = OMEGA_M + OMEGA_L
    om0, ol0 = OMEGA_M / ez2_0, OMEGA_L / ez2_0
    g0 = 2.5 * om0 / (om0**(4.0 / 7.0) - ol0 + (1.0 + 0.5 * om0) * (1.0 + ol0 / 70.0))
    return (g / g0) / (1.0 + z)


def dL_Mpc(z: np.ndarray) -> np.ndarray:
    """Luminosity distance in Mpc (exact flat LambdaCDM quadrature)."""
    z = np.atleast_1d(np.asarray(z, float))
    zg = np.linspace(0.0, max(float(z.max()), 1e-6), 600)
    inv_e = 1.0 / np.sqrt(OMEGA_M * (1.0 + zg)**3 + OMEGA_L)
    dc = np.concatenate([[0.0], np.cumsum(0.5 * (inv_e[:-1] + inv_e[1:]) * np.diff(zg))])
    chi = np.interp(z, zg, dc) * (C_SI / H0_S) / MPC_M
    return (1.0 + z) * chi


# ---------------------------------------------------------------------------
# 1. Background IGM & Accretion Models (ROM08 / SPIK20; BHL & Park-Ricotti)
# ---------------------------------------------------------------------------
def igm_params(z: float, profile: str = "ROM08") -> tuple[float, float, float]:
    """Return (c_s [m/s], v_rel_rms [m/s], x_e) at redshift z."""
    zp1 = 1.0 + z
    if profile == "SPIK20":
        v_rel = 30.0e3 * min(zp1 / 1000.0, 1.0)
        c_s = 5.7e3 * math.sqrt(zp1 / 1000.0)
        x_e = 2.0e-4 if z < 200.0 else min(0.15, 2.0e-4 + 0.10 * (zp1 / 1100.0)**10)
    else:
        T_gas = 2.7255 * zp1 * (1.0 / (1.0 + 137.0 / zp1))
        T_gas = max(T_gas, 2.7255 * zp1 * 0.01)
        mu = 1.22
        c_s = math.sqrt((5.0 / 3.0) * K_B * T_gas / (mu * M_P))
        v_rel = 30.0e3 * min(zp1 / 1000.0, 1.0)
        if z > 800.0:
            x_e = min(0.05 * math.exp((z - 1000.0) / 140.0), 0.9)
        elif z > 150.0:
            x_e = 2.5e-4 + 0.025 * ((z - 150.0) / 850.0)**3.0
        else:
            x_e = 2.5e-4
    return c_s, v_rel, x_e


def build_maxwell_v_grid(n_v: int = 40) -> tuple[np.ndarray, np.ndarray]:
    """Dimensionless x = v / sigma_v quadrature nodes & weights for 3D Maxwellian."""
    x = np.linspace(0.02, 5.5, n_v)
    dx = x[1] - x[0]
    w = math.sqrt(2.0 / math.pi) * (x * x) * np.exp(-0.5 * x * x) * dx
    w[0] *= 0.5
    w[-1] *= 0.5
    w /= w.sum()
    return x, w


def mdot_bhl_vec(M_msun: np.ndarray, z: float, f_pbh: float, rho_gas_frac: float,
                 v_extra_ms: float, x_v: np.ndarray, w_v: np.ndarray,
                 use_halo: bool = True, edd_cap: float | None = 1.0,
                 profile: str = "ROM08") -> np.ndarray:
    """BHL accretion rate dM/dt [Msun/s] (2607.06737 Eqs. 1-4, 10-11), Maxwell-averaged."""
    c_s, v_rel, x_e = igm_params(z, profile)
    zp1 = 1.0 + z
    rho_b = RHO_B0 * (zp1**3) * rho_gas_frac
    v_rms = math.sqrt(v_rel**2 + v_extra_ms**2)
    sig_v = v_rms / math.sqrt(3.0)
    vs = x_v * sig_v
    veff = np.sqrt(vs**2 + c_s**2)

    if use_halo and v_extra_ms == 0.0:
        M_eff_factor = 1.0 + (1.0 - min(f_pbh, 1.0)) * 3.0 * (1000.0 / zp1)
    else:
        M_eff_factor = 1.0
    M_eff = M_msun * M_eff_factor

    beta = (M_eff[:, None] / 1.0e4) * ((zp1 / 1000.0)**1.5) * ((veff[None, :] / 5740.0)**(-3.0)) * (
        0.257 + 1.45 * (x_e / 0.01) * ((zp1 / 1000.0)**2.5)
    )
    x_cr = 1.0 / (1.0 + np.sqrt(1.0 + beta))
    lam = np.exp(4.5 / (3.0 + beta**0.75)) * (x_cr * x_cr)
    pref = 4.0 * math.pi * (G_SI**2) * rho_b * M_SUN
    mdot_mv = pref * lam * (M_eff[:, None]**2) / (veff[None, :]**3)
    mdot = mdot_mv @ w_v
    if edd_cap is not None:
        mdot_edd = edd_cap * M_msun / T_SALP_S
        mdot = np.minimum(mdot, mdot_edd)
    return mdot


def mdot_pr_vec(M_msun: np.ndarray, z: float, f_pbh: float, rho_gas_frac: float,
                v_extra_ms: float, x_v: np.ndarray, w_v: np.ndarray,
                cs_in_kms: float | None = 23.0, cs_ratio: float | None = None,
                use_halo: bool = True, edd_cap: float | None = 1.0,
                profile: str = "ROM08") -> np.ndarray:
    """Park-Ricotti radiative-feedback accretion rate dM/dt [Msun/s] (2607.06737 Eqs. 6-9)."""
    c_s, v_rel, _ = igm_params(z, profile)
    zp1 = 1.0 + z
    rho_b = RHO_B0 * (zp1**3) * rho_gas_frac
    cs_in = (cs_ratio * c_s) if (cs_ratio is not None) else (cs_in_kms * 1.0e3)
    cs_in = max(cs_in, 1.01 * c_s)
    disc = math.sqrt(max(cs_in * cs_in - c_s * c_s, 0.0))
    v_D = cs_in - disc
    v_R = cs_in + disc

    v_rms = math.sqrt(v_rel**2 + v_extra_ms**2)
    sig_v = v_rms / math.sqrt(3.0)
    vs = x_v * sig_v
    Delta = np.maximum((c_s**2 + vs**2)**2 - 4.0 * (cs_in**2) * (vs**2), 0.0)
    sqD = np.sqrt(Delta)
    rho_in = np.where(
        vs <= v_D,
        rho_b * (vs**2 + c_s**2 + sqD) / (2.0 * cs_in**2),
        np.where(
            vs >= v_R,
            rho_b * (vs**2 + c_s**2 - sqD) / (2.0 * cs_in**2),
            rho_b * (vs**2 + c_s**2) / (2.0 * cs_in**2),
        ),
    )
    rho_in = np.maximum(rho_in, 1e-30 * rho_b)
    v_in = np.where((vs > v_D) & (vs < v_R), cs_in, (rho_b / rho_in) * vs)
    veff_in = np.sqrt(v_in**2 + cs_in**2)
    kernel = float(np.sum(w_v * rho_in / (veff_in**3)))
    if use_halo and v_extra_ms == 0.0:
        M_h = M_msun * (1.0 - min(f_pbh, 1.0)) * 3.0 * (1000.0 / zp1)
        r_B = G_SI * M_msun * M_SUN / (cs_in**2)
        r_h = 58.0 * 3.085677581e16 / zp1 * (np.maximum(M_h, 1e-10)**(1.0 / 3.0))
        frac_enc = np.minimum(1.0, (r_B / r_h)**0.75)
        M_eff = M_msun + M_h * frac_enc
    else:
        M_eff = M_msun
    mdot = 4.0 * math.pi * (G_SI**2) * M_SUN * (M_eff**2) * kernel
    if edd_cap is not None:
        mdot = np.minimum(mdot, edd_cap * M_msun / T_SALP_S)
    return mdot


# ---------------------------------------------------------------------------
# 2. Poisson-Boosted Halo Assembly (Eisenstein-Hu + Sheth-Tormen)
# ---------------------------------------------------------------------------
def build_ad_variance_interp():
    """Precompute adiabatic CDM sigma_ad(M_h) at z=0 using EH98 zero-baryon transfer."""
    ks = np.geomspace(1e-4, 1e5, 1600)
    gamma = OMEGA_M * H_VAL * math.exp(-OMEGA_B - math.sqrt(2.0 * H_VAL) * OMEGA_B / OMEGA_M)
    q = ks / gamma
    T = np.log(1.0 + 2.34 * q) / (2.34 * q) * (
        1.0 + 3.89 * q + (16.1 * q)**2 + (5.46 * q)**3 + (6.71 * q)**4
    )**(-0.25)
    Pk_raw = (ks**N_S) * (T**2)

    def sig2_of_R(R_hmpc):
        x = ks * R_hmpc
        W = np.where(x < 1e-3, 1.0 - x*x/10.0, 3.0 * (np.sin(x) - x * np.cos(x)) / (x**3))
        ig = (ks**3) * Pk_raw * (W**2) / (2.0 * math.pi**2)
        return float(np.trapezoid(ig, np.log(ks)))

    norm = (SIGMA_8**2) / sig2_of_R(8.0)
    logMh = np.linspace(0.0, 15.0, 160)
    rho_m_h = RHO_M0_MSUN_MPC3 / (H_VAL**3)
    sig2_ad = np.array([
        norm * sig2_of_R((3.0 * (10.0**lm) / (4.0 * math.pi * rho_m_h))**(1.0 / 3.0))
        for lm in logMh
    ])
    return logMh, sig2_ad


def sheth_tormen_hmf_and_frac(z: float, f_pbh: float, m_mean_N: float, m2_mean_N: float,
                              logMh_ad: np.ndarray, sig2_ad: np.ndarray,
                              n_Mh: int = 120, include_poisson: bool = True,
                              D_z_pre: float | None = None):
    """
    Compute Sheth-Tormen halo mass function dn/dlnM_h [Mpc^-3], collapsed fraction F_halo(z),
    and sigma_v(M_h, z) [m/s] including exact compound-Poisson PBH white-noise variance.
    """
    zp1 = 1.0 + z
    D_z = float(D_growth_norm(np.array([z]))[0]) if D_z_pre is None else D_z_pre
    D_iso = 1.0 + 1.5 * (1.0 + Z_EQ) / zp1

    Mh_min = max(2.0 * m_mean_N / max(f_pbh, 1e-10), 10.0)
    logMh = np.linspace(math.log10(min(Mh_min, 1e14)), 15.0, n_Mh)
    Mh = 10.0**logMh
    dlogM = math.log(10.0) * (logMh[1] - logMh[0])

    s2_ad = np.interp(logMh, logMh_ad, sig2_ad) * (D_z**2)
    if include_poisson and f_pbh > 0.0:
        m_eff_pois = m2_mean_N / m_mean_N
        s2_pois = f_pbh * (OMEGA_C / OMEGA_M) * (m_eff_pois / Mh) * (D_iso**2)
    else:
        s2_pois = 0.0
    sig2 = s2_ad + s2_pois
    sig = np.sqrt(np.maximum(sig2, 1e-30))
    lnMh = logMh * math.log(10.0)
    dlns_dlnM = -0.5 * np.gradient(np.log(np.maximum(sig2, 1e-30)), lnMh)
    dlns_dlnM = np.maximum(dlns_dlnM, 0.0)

    delta_c = 1.686
    nu = delta_c / sig
    a_st, A_st, p_st = 0.707, 0.3222, 0.3
    f_st = A_st * math.sqrt(2.0 * a_st / math.pi) * (1.0 + (a_st * nu**2)**(-p_st)) * nu * np.exp(-0.5 * a_st * nu**2)
    integrand = f_st * dlns_dlnM
    dn_dlnMh = (RHO_M0_MSUN_MPC3 / Mh) * integrand

    w_trap = np.zeros_like(lnMh)
    w_trap[0] = 0.5 * (lnMh[1] - lnMh[0])
    w_trap[-1] = 0.5 * (lnMh[-1] - lnMh[-2])
    w_trap[1:-1] = 0.5 * (lnMh[2:] - lnMh[:-2])
    w_h = integrand * w_trap
    F_halo = float(np.clip(np.sum(w_h), 0.0, 1.0))

    x_bn = (OMEGA_M * zp1**3 / (OMEGA_M * zp1**3 + OMEGA_L)) - 1.0
    D_vir = 18.0 * math.pi**2 + 82.0 * x_bn - 39.0 * x_bn**2
    rho_crit_z = RHO_CRIT_0 * (OMEGA_M * zp1**3 + OMEGA_L)
    R_vir = (3.0 * Mh * M_SUN / (4.0 * math.pi * D_vir * rho_crit_z))**(1.0 / 3.0)
    sig_v = np.sqrt(G_SI * Mh * M_SUN / (2.0 * R_vir))
    c_vir = np.clip(9.0 * ((Mh / 1e12)**(-0.10)) / zp1, 3.0, 40.0)
    gc = np.log(1.0 + c_vir) - c_vir / (1.0 + c_vir)
    nfw_boost = (c_vir**3 / 9.0) * (1.0 - (1.0 + c_vir)**(-3.0)) / (gc**2)
    delta_eff_h = (D_vir * (zp1**3) * (OMEGA_M / OMEGA_C)) * nfw_boost
    return logMh, Mh, dlogM, dn_dlnMh, w_h, F_halo, sig_v, delta_eff_h


# ---------------------------------------------------------------------------
# 3. Initial Spatial Correlation G(q), Suppression S1/S2, and Exact F_bar(m1,m2)
# ---------------------------------------------------------------------------
def corr_G_matrix(m1: np.ndarray, m2: np.ndarray, xi0: float = 0.0, mode: str = "dizon_fit") -> np.ndarray:
    """Mass-ratio-modulated local count multiplier G(q) (Dizon 2025 arXiv:2506.06648)."""
    if xi0 <= 0.0:
        return np.ones((len(m1), len(m2)), dtype=float)
    q = np.maximum(m1[:, None] / m2[None, :], m2[None, :] / m1[:, None])
    if mode == "dizon_fit":
        return (1.0 + xi0) * (q ** (-1.2))
    return 1.0 + xi0 * np.exp(-0.5 * (np.log(q) / 1.0)**2)


def S1_matrix(M_tot: np.ndarray, m_num: float, m2_num: float, f_pbh: float, G_mat: np.ndarray) -> np.ndarray:
    """Raidal+2019 Eq. (2.16)-(2.17) / Hutsi+2021 Eq. (A.4)-(A.5) with G(q)."""
    var_ratio = m2_num / (m_num * m_num)
    N_bar = (M_tot / m_num) * (f_pbh / (f_pbh + SIGMA_M)) * G_mat
    x_arg = 5.0 * f_pbh * f_pbh / (6.0 * SIGMA_M * SIGMA_M)
    if x_arg > 1e5:
        U_val = x_arg**(-21.0 / 74.0) * (1.0 - (21.0 / 74.0) * (21.0 / 74.0 + 0.5) / x_arg)
    else:
        U_val = float(special.hyperu(21.0 / 74.0, 0.5, x_arg))
    base = (special.gamma(29.0 / 37.0) / math.sqrt(math.pi)) * U_val
    denom = max(base**(-74.0 / 21.0) - 1.0, 1e-30)
    C = (f_pbh * f_pbh / (SIGMA_M * SIGMA_M)) * var_ratio / denom
    return 1.42 * (var_ratio / (N_bar + C) + (SIGMA_M / max(f_pbh, 1e-12))**2)**(-21.0 / 74.0) * np.exp(-N_bar)


def S2_of_tf(t_s: float, f_pbh: float) -> float:
    """Hutsi+2021 Eq. (A.6) late-time cluster disruption factor at cosmic time t_s."""
    x = max((t_s / T_UNIV_0)**0.44 * f_pbh, 1e-12)
    return min(1.0, 9.6e-3 * (x**(-0.65)) * math.exp(0.03 * (math.log(x)**2)))


def F_late3(kappa: np.ndarray, gamma_a: float = 2.0) -> np.ndarray:
    """2607.06737 Eq. (21) hardness kernel."""
    k = np.maximum(kappa, 1e-6)
    return (k**(-4.0 + 4.0 * gamma_a / 7.0)) * (
        6.0 * math.sqrt(math.pi) / (7.0 - gamma_a)
        + 72.0 / (63.0 - 8.0 * gamma_a) * k**(-0.5)
        + 15.0 * math.sqrt(math.pi) / (70.0 - 8.0 * gamma_a) * k**(-1.0)
        + 22.0 / (77.0 - 8.0 * gamma_a) * k**(-1.5)
    )


def F3_kernel(a: np.ndarray | float, b: np.ndarray | float, c: np.ndarray | float,
              m_mean: float) -> np.ndarray | float:
    """
    Three-body mass-composition kernel F(m1, m2, m3) from Raidal, Vaskonen &
    Veermae (2024/2025, arXiv:2404.08416) Eq. (75):
      F(m1,m2,m3) = m1^(5/3) m2^(5/3) m3^(7/9) ((m1+m2)/2)^(4/9) ((m1+m2+m3)/3)^(2/9) <m>^(-43/9).
    Reduces identically to 1 for monochromatic m1=m2=m3=<m>.
    """
    return (
        (a**(5.0 / 3.0))
        * (b**(5.0 / 3.0))
        * (c**(7.0 / 9.0))
        * (((a + b) * 0.5)**(4.0 / 9.0))
        * (((a + b + c) / 3.0)**(2.0 / 9.0))
        * (m_mean**(-43.0 / 9.0))
    )


_FBAR_CACHE: dict = {}


def compute_Fbar_matrix(m_i: np.ndarray, m_mean_i: float, sigma: float,
                        M_cN: float, n_gl: int = 64) -> np.ndarray:
    """
    Exact mass-composition factor F_bar(m1, m2) from arXiv:2605.15749 Eq. (12)
    and arXiv:2404.08416 Eqs. (75) & (80) with the lightest black hole ejected
    (lambda -> inf), symmetrized in surviving binary masses (m1, m2):
      F_bar(m1, m2) = int_0^{min(m1, m2)} (dn(m)/n) [ F(m,m1,m2) + F(m,m2,m1) + F(m1,m2,m) ].
    Note: F_bar is strictly scale-invariant in M_cN and reduces identically to 1
    for monochromatic distributions (sigma -> 0). Evaluated via 64-point
    Gauss-Legendre quadrature over u = ln(m/M_cN) in [-10*sigma, min(u1, u2)].
    """
    n_m = len(m_i)
    if sigma < 1e-4 or n_m == 1:
        return np.ones((n_m, n_m), dtype=float)

    u_i = np.log(m_i / M_cN)
    m_ratio = m_mean_i / M_cN
    key = (round(float(sigma), 8), n_m, round(float(u_i[-1]), 6), round(float(m_ratio), 12), n_gl)
    if key in _FBAR_CACHE:
        return _FBAR_CACHE[key]

    # Work in dimensionless scaled masses x = m / M_cN (exact scale invariance!)
    x_i = np.exp(u_i)
    u_lo = -10.0 * sigma
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_gl)
    inv_norm = 1.0 / (math.sqrt(2.0 * math.pi) * sigma)
    Fbar = np.zeros((n_m, n_m), dtype=float)
    for k in range(n_m):
        u_hi = float(u_i[k])
        if u_hi <= u_lo:
            continue
        half = 0.5 * (u_hi - u_lo)
        mid = 0.5 * (u_hi + u_lo)
        u_q = mid + half * gl_x  # (Q,)
        w_q = half * gl_w * np.exp(-0.5 * (u_q / sigma)**2) * inv_norm  # (Q,)
        x_q = np.exp(u_q)  # (Q,)
        x1 = x_i[k]
        x2 = x_i[k:, None]  # (n_m - k, 1)
        xq = x_q[None, :]   # (1, Q)
        integ = (
            F3_kernel(xq, x1, x2, m_ratio)
            + F3_kernel(xq, x2, x1, m_ratio)
            + F3_kernel(x1, x2, xq, m_ratio)
        )
        vals = integ @ w_q
        Fbar[k, k:] = vals
        Fbar[k:, k] = vals

    _FBAR_CACHE[key] = Fbar
    return Fbar


# ---------------------------------------------------------------------------
# 4. Population Evolution (Models A, B [matched separable], B_raw, C [coupled])
# ---------------------------------------------------------------------------
def evolve_population(
    M_cN: float, sigma: float, f_i: float,
    model_mode: str = "C",            # 'A' (fixed), 'B' (matched separable), 'B_raw' (unbudgeted legacy), 'C' (coupled)
    accretion: str = "PR",            # 'none', 'PR', 'BHL'
    cs_in_kms: float | None = 23.0,
    cs_ratio: float | None = None,
    edd_cap: float | None = 1.0,
    profile: str = "ROM08",
    z_cut_sep: float = 10.0,
    z_reion: float | None = None,     # defaults to module Z_REION (7.0)
    enforce_baryon_budget: bool | None = None,  # default True for C and B, False for B_raw
    use_halo_boost: bool = True,
    include_poisson: bool = True,
    poisson_mode: str = "evol",       # 'evol' uses (f_curr, m_curr); 'init' uses (f_i, m_i)
    torque_mode: str = "jeans",       # 'jeans' (a~r^-1, t~r^-7) vs 'zeroAM' (a~r^-3, t~r^-15)
    n_m: int = 41, n_sig_m: float = 5.5,
    n_z: int = 70, n_v: int = 32, n_Mh: int = 80,
    ad_cache=None,
) -> dict:
    """
    Evolve initial log-normal NUMBER distribution p_{N,i}(m_i; M_cN, sigma) from z_rec to z=0.
    Returns cohort weights, evolved masses m_k(m_i), F_halo(z), f_PBH(z), rho_gas_frac(z),
    and conservation diagnostics.
    """
    if ad_cache is None:
        ad_cache = build_ad_variance_interp()
    logMh_ad, sig2_ad = ad_cache
    x_v, w_v = build_maxwell_v_grid(n_v)
    z_reion_eff = Z_REION if z_reion is None else float(z_reion)
    if enforce_baryon_budget is None:
        use_budget = model_mode in ("C", "B")
    else:
        use_budget = bool(enforce_baryon_budget)

    if sigma < 1e-4:
        u = np.array([0.0])
        w_N = np.array([1.0])
    else:
        u = np.linspace(-n_sig_m * sigma, n_sig_m * sigma, n_m)
        du = u[1] - u[0]
        w_N = np.exp(-0.5 * (u / sigma)**2) / (math.sqrt(2.0 * math.pi) * sigma) * du
        w_N[0] *= 0.5
        w_N[-1] *= 0.5
        w_N /= w_N.sum()
    m_i = M_cN * np.exp(u)
    m_mean_i = float(w_N @ m_i)
    m2_mean_i = float(w_N @ (m_i * m_i))

    zp1_grid = np.geomspace(1.0 + Z_REC, 1.0, n_z)
    z_grid = zp1_grid - 1.0
    t_grid = t_cosmic(z_grid)
    D_grid = D_growth_norm(z_grid)

    m_field = m_i.copy()
    cohorts_z = []
    cohorts_dF = []
    cohorts_m = []

    F_halo_hist = np.zeros(n_z)
    f_pbh_hist = np.zeros(n_z)
    rho_gas_hist = np.ones(n_z)
    m_mean_hist = np.zeros(n_z)
    m2_mean_hist = np.zeros(n_z)
    m_field_hist = np.zeros((n_z, len(m_i)))
    delta_eff_L2_hist = np.zeros(n_z)
    delta_eff_L3_hist = np.zeros(n_z)
    sigv_eff_hist = np.zeros(n_z)

    F_prev = 0.0
    m_prev_field = m_field.copy()
    z_prev = float(z_grid[0])
    m_mean_frozen_acc = 0.0
    m2_mean_frozen_acc = 0.0

    is_sep_mode = model_mode in ("B", "B_raw")

    for iz in range(n_z):
        z = float(z_grid[iz])
        m_mean_f = float(w_N @ m_field)
        m2_mean_f = float(w_N @ (m_field * m_field))
        m_mean_tot = m_mean_frozen_acc + (1.0 - F_prev) * m_mean_f
        m2_mean_tot = m2_mean_frozen_acc + (1.0 - F_prev) * m2_mean_f
        f_curr = f_i * (m_mean_tot / m_mean_i)
        rho_gas_frac = max(1.0 - (f_curr - f_i) / F_BARYON_MAX, 0.0) if use_budget else 1.0

        # For separable Model B/B_raw, HMF does not drive F_halo (step at z_cut_sep)
        # and delta_eff is only needed within LVK redshift range (z <= 3.5).
        if is_sep_mode and z > 3.5:
            F_h_raw = 0.0
            de_l2, de_l3, sv_mean = 0.0, 0.0, 1.0
        else:
            if poisson_mode == "init":
                fp_h, mp_h, m2p_h = f_i, m_mean_i, m2_mean_i
            else:
                fp_h, mp_h, m2p_h = f_curr, m_mean_tot, m2_mean_tot
            _, Mh, dlogM, dn_dln, w_h, F_h_raw, sig_v_h, d_eff_h = sheth_tormen_hmf_and_frac(
                z, fp_h, mp_h, m2p_h, logMh_ad, sig2_ad,
                n_Mh=n_Mh, include_poisson=include_poisson, D_z_pre=float(D_grid[iz]),
            )
            w_h_sum = float(w_h.sum())
            if w_h_sum > 1e-12:
                w_hn = w_h / w_h_sum
                sigv_km = np.maximum(sig_v_h / 1e3, 0.2)
                de_l2 = float(np.sum(w_hn * d_eff_h * (sigv_km**(-11.0 / 7.0))))
                de_l3 = float(np.sum(w_hn * (d_eff_h**2) * (sigv_km**(-47.0 / 7.0))))
                sv_mean = float(np.sum(w_hn * sigv_km))
            else:
                de_l2, de_l3, sv_mean = 0.0, 0.0, 1.0

        if model_mode == "C":
            F_curr = max(F_prev, F_h_raw)
        elif is_sep_mode:
            F_curr = 1.0 if z <= z_cut_sep else 0.0
        else:  # Model A: fixed masses, halo assembly still tracked for late channels
            F_curr = max(F_prev, F_h_raw)

        dF = F_curr - F_prev
        if dF > 1e-9:
            if model_mode == "C" and iz > 0:
                m_coh = np.sqrt(m_prev_field * m_field)
                z_coh = math.sqrt((1.0 + z_prev) * (1.0 + z)) - 1.0
            else:
                m_coh = m_field.copy()
                z_coh = z
            cohorts_z.append(z_coh)
            cohorts_dF.append(dF)
            cohorts_m.append(m_coh)
            m_mean_frozen_acc += dF * float(w_N @ m_coh)
            m2_mean_frozen_acc += dF * float(w_N @ (m_coh * m_coh))
            F_prev = F_curr
            m_mean_tot = m_mean_frozen_acc + (1.0 - F_prev) * m_mean_f
            m2_mean_tot = m2_mean_frozen_acc + (1.0 - F_prev) * m2_mean_f
            f_curr = f_i * (m_mean_tot / m_mean_i)
            rho_gas_frac = max(1.0 - (f_curr - f_i) / F_BARYON_MAX, 0.0) if use_budget else 1.0

        m_prev_field = m_field.copy()
        z_prev = z

        F_halo_hist[iz] = F_prev
        f_pbh_hist[iz] = f_curr
        rho_gas_hist[iz] = rho_gas_frac
        m_mean_hist[iz] = m_mean_tot
        m2_mean_hist[iz] = m2_mean_tot
        m_field_hist[iz] = m_field
        # Store halo-internal average delta_eff (without extra F_prev factor,
        # since collapsed cohort weights dF already sum to F_prev in expected_detections!)
        delta_eff_L2_hist[iz] = de_l2
        delta_eff_L3_hist[iz] = de_l3
        sigv_eff_hist[iz] = sv_mean

        # Advance field PBH masses from z_grid[iz] -> z_end using exact exponential RK2
        # Clip step at exact z_stop (z_reion_eff or z_cut_sep) to eliminate discrete overshoot!
        if iz < n_z - 1 and accretion != "none" and model_mode != "A":
            z_next = float(z_grid[iz + 1])
            z_stop = z_reion_eff if model_mode == "C" else z_cut_sep
            if z > z_stop and rho_gas_frac > 1e-6 and F_prev < 1.0 - 1e-12:
                z_end = max(z_next, z_stop)
                dt = float(t_cosmic(z_end) - t_grid[iz])
                def rate(mv, zz):
                    if accretion == "PR":
                        return mdot_pr_vec(mv, zz, f_curr, rho_gas_frac, 0.0, x_v, w_v,
                                           cs_in_kms=cs_in_kms, cs_ratio=cs_ratio,
                                           use_halo=use_halo_boost, edd_cap=edd_cap, profile=profile)
                    return mdot_bhl_vec(mv, zz, f_curr, rho_gas_frac, 0.0, x_v, w_v,
                                        use_halo=use_halo_boost, edd_cap=edd_cap, profile=profile)
                k1 = rate(m_field, z) / np.maximum(m_field, 1e-30)
                z_mid = 0.5 * (z + z_end)
                m_mid = m_field * np.exp(np.clip(0.5 * dt * k1, 0.0, 20.0))
                k2 = rate(m_mid, z_mid) / np.maximum(m_mid, 1e-30)
                m_next = m_field * np.exp(np.clip(dt * k2, 0.0, 20.0))
                dm = m_next - m_field
                if use_budget:
                    dm_mean_field = float(w_N @ dm)
                    dm_allowed = max(0.0, (F_BARYON_MAX - (f_curr - f_i)) / max(f_i * (1.0 - F_prev), 1e-30) * m_mean_i)
                    if dm_mean_field > dm_allowed:
                        dm = dm * (dm_allowed / max(dm_mean_field, 1e-30))
                m_field = m_field + dm

    rem = max(0.0, 1.0 - F_prev)
    if rem > 1e-12:
        cohorts_z.append(0.0)
        cohorts_dF.append(rem)
        cohorts_m.append(m_field.copy())

    dF_arr = np.array(cohorts_dF)
    num_norm = float(dF_arr.sum() * w_N.sum())
    torque_exp = 7.0 if torque_mode == "jeans" else 15.0

    return {
        "M_cN": M_cN, "sigma": sigma, "f_i": f_i,
        "model_mode": model_mode, "accretion": accretion,
        "z_grid": z_grid, "t_grid": t_grid,
        "m_i": m_i, "w_N": w_N,
        "m_mean_i": m_mean_i, "m2_mean_i": m2_mean_i,
        "F_halo": F_halo_hist, "f_pbh": f_pbh_hist, "rho_gas_frac": rho_gas_hist,
        "m_mean": m_mean_hist, "m2_mean": m2_mean_hist,
        "m_field_hist": m_field_hist,
        "delta_eff_L2": delta_eff_L2_hist, "delta_eff_L3": delta_eff_L3_hist,
        "cohorts_z": np.array(cohorts_z), "cohorts_dF": dF_arr,
        "cohorts_m": np.array(cohorts_m),
        "torque_exp": torque_exp,
        "number_conservation_err": abs(num_norm - 1.0),
        "baryon_budget_ok": bool(float(f_pbh_hist[-1] - f_i) <= F_BARYON_MAX + 1e-6 or not use_budget),
        "baryon_frac_used": float((f_pbh_hist[-1] - f_i) / F_BARYON_MAX),
        "growth_ratio_z0": float(m_mean_hist[-1] / m_mean_i),
        "f_z0": float(f_pbh_hist[-1]),
    }


# ---------------------------------------------------------------------------
# 5. Merger-Rate Density R(z, m1, m2) & Selection Function (LVK O1-O4a + GWTC-4.0)
# ---------------------------------------------------------------------------
def build_lvk_selection(psd_dir: Path | None = None):
    """Build exact optimal SNR(m1, m2, z) & Finn-Chernoff p_det using LVK T2000012 ASDs."""
    if psd_dir is None:
        psd_dir = PSD_DIR

    def load_asd(fname):
        d = np.loadtxt(psd_dir / fname)
        return d[:, 0], d[:, 1]

    f_o3, asd_o3 = load_asd("aligo_O3actual_L1.txt")
    f_o4l, asd_o4l = load_asd("aligo_O4low.txt")
    fg = np.geomspace(10.0, 2048.0, 500)
    Sn_o3 = np.interp(fg, f_o3, asd_o3, left=1e-18, right=1e-18)**2
    Sn_o4 = np.interp(fg, f_o4l, asd_o4l, left=1e-18, right=1e-18)**2

    rng = np.random.default_rng(42)
    N_mc = 200000
    cth = rng.uniform(-1, 1, N_mc)
    phi = rng.uniform(0, 2*math.pi, N_mc)
    psi = rng.uniform(0, 2*math.pi, N_mc)
    ci = rng.uniform(-1, 1, N_mc)
    Fp = 0.5 * (1 + cth**2) * np.cos(2*phi) * np.cos(2*psi) - cth * np.sin(2*phi) * np.sin(2*psi)
    Fx = 0.5 * (1 + cth**2) * np.cos(2*phi) * np.sin(2*psi) + cth * np.sin(2*phi) * np.cos(2*psi)
    w_samples = np.sort(np.sqrt(Fp**2 * ((1 + ci**2)/2)**2 + Fx**2 * ci**2))

    def fc_pdet(w0):
        idx = np.searchsorted(w_samples, w0, side="left")
        return 1.0 - idx / N_mc

    def snr_opt_pair(m1_src, m2_src, z, Sn):
        M_det = (m1_src + m2_src) * (1.0 + z)
        eta = (m1_src * m2_src) / ((m1_src + m2_src)**2)
        Mc_det = M_det * (eta**0.6)
        DL = float(dL_Mpc(np.array([z]))[0]) * MPC_M
        c3_GM = C_SI**3 / (G_SI * M_det * M_SUN)
        f_m = c3_GM * (0.29740 * eta**2 + 0.044810 * eta + 0.095560) / math.pi
        f_r = c3_GM * (0.59411 * eta**2 + 0.089794 * eta + 0.19111) / math.pi
        sig_f = c3_GM * (0.50801 * eta**2 + 0.077515 * eta + 0.022369) / math.pi
        f_cut = c3_GM * (0.84845 * eta**2 + 0.12848 * eta + 0.27299) / math.pi
        G_Mc = G_SI * Mc_det * M_SUN / (C_SI**3)
        C0 = math.sqrt(5.0 / 24.0) * (math.pi**(-2.0 / 3.0)) * (C_SI / DL) * (G_Mc**(5.0 / 6.0)) * (f_m**(-7.0 / 6.0))
        amp = np.where(
            fg < f_m, (fg / f_m)**(-7.0 / 6.0),
            np.where(
                fg < f_r, (fg / f_m)**(-2.0 / 3.0),
                np.where(
                    fg < f_cut,
                    ((f_r / f_m)**(-2.0 / 3.0)) * ((sig_f * 0.5)**2) / ((fg - f_r)**2 + (0.5 * sig_f)**2),
                    0.0,
                ),
            ),
        )
        hf2 = (C0 * amp)**2
        snr2_single = 4.0 * float(np.trapezoid(hf2 / Sn, fg))
        return math.sqrt(2.0 * snr2_single)

    T_O3_eff = 0.90
    T_O4a = 126.5 / 365.25
    z_vt = np.geomspace(1e-3, 3.0, 28)
    dL_z = dL_Mpc(z_vt)
    dc_z = dL_z / (1.0 + z_vt) / 1000.0
    Hz_z = H_z(z_vt)
    dVc_dz = 4.0 * math.pi * (dc_z**2) * (C_SI / Hz_z / (MPC_M * 1e3))
    vol_w = dVc_dz / (1.0 + z_vt)

    return {
        "fg": fg, "Sn_o3": Sn_o3, "Sn_o4": Sn_o4,
        "z_vt": z_vt, "vol_w": vol_w,
        "T_O3_eff": T_O3_eff, "T_O4a": T_O4a,
        "snr_opt_pair": snr_opt_pair, "fc_pdet": fc_pdet,
    }


def compute_vt_pair_grid(sel: dict, m_vec: np.ndarray, snr_thr: float = 8.0,
                         cal_factor: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    z_vt = sel["z_vt"]
    n_z = len(z_vt)
    n_m = len(m_vec)
    vt_z = np.zeros((n_z, n_m, n_m), dtype=float)
    for iz, z in enumerate(z_vt):
        for i in range(n_m):
            for j in range(i, n_m):
                s3 = sel["snr_opt_pair"](m_vec[i], m_vec[j], z, sel["Sn_o3"])
                s4 = sel["snr_opt_pair"](m_vec[i], m_vec[j], z, sel["Sn_o4"])
                p3 = sel["fc_pdet"](snr_thr / max(s3, 1e-12))
                p4 = sel["fc_pdet"](snr_thr / max(s4, 1e-12))
                w = cal_factor * (sel["T_O3_eff"] * p3 + sel["T_O4a"] * p4) * sel["vol_w"][iz]
                vt_z[iz, i, j] = w
                vt_z[iz, j, i] = w
    return z_vt, vt_z


def build_vt_interp(sel: dict, cal_factor: float = 1.0, snr_thr: float = 8.0):
    """Precompute fast (z, m1, m2) VT weight table for O1-O4a (in log10 m in [-1.5, 3.2])."""
    lm = np.linspace(-1.5, 3.2, 26)
    mv = 10.0**lm
    z_vt, vt_z = compute_vt_pair_grid(sel, mv, snr_thr=snr_thr, cal_factor=cal_factor)
    dz = np.zeros_like(z_vt)
    dz[0] = 0.5 * (z_vt[1] - z_vt[0])
    dz[-1] = 0.5 * (z_vt[-1] - z_vt[-2])
    dz[1:-1] = 0.5 * (z_vt[2:] - z_vt[:-2])
    vt_tot = np.tensordot(dz, vt_z, axes=([0], [0]))
    lm0 = float(lm[0])
    inv_dlm = 1.0 / float(lm[1] - lm[0])
    n_tab = len(lm)
    return lm, z_vt, dz, vt_z, vt_tot, (lm0, inv_dlm, n_tab)


def _bilinear_vt_sym(vt_slice: np.ndarray, lm_vec: np.ndarray, lm0: float,
                     inv_dlm: float, n_tab: int) -> np.ndarray:
    """Bit-for-bit equivalent of RegularGridInterpolator((lm_tab, lm_tab), vt_slice)
    on clipped symmetric 1D vector lm_vec, returning (n_m, n_m)."""
    t = np.clip((lm_vec - lm0) * inv_dlm, 0.0, n_tab - 1.0)
    i0 = np.minimum(t.astype(np.intp), n_tab - 2)
    f = t - i0
    A = (1.0 - f)[:, None] * vt_slice[i0, :] + f[:, None] * vt_slice[i0 + 1, :]
    return (1.0 - f)[None, :] * A[:, i0] + f[None, :] * A[:, i0 + 1]


def expected_detections(evo: dict, vt_pack, xi0: float = 0.0,
                        include_early: bool = True, include_late: bool = True,
                        late_mode: str = "hmf", torque_on: bool = True,
                        gamma_a_late: float = 2.0, cluster_S2_zero: bool = False,
                        use_Fbar: bool = True, m_rat3_floor: float = 0.0,
                        q3_max: float | None = None, r_pair_cap: float = 100.0):
    """
    Compute R(z) [Gpc^-3 yr^-1] by channel (early2, early3, late2, late3) and
    expected O1-O4a detections N_exp for the evolved population `evo`.
    Default uses exact F_bar(m1, m2) (arXiv:2404.08416 Eqs. 75 & 80, lightest BH
    ejected) with NO artificial m_rat3_floor or q cutoff.
    """
    lm_tab, z_vt, dz_vt, vt_z, vt_tot, grid_meta = vt_pack
    lm0, inv_dlm, n_tab = grid_meta
    z_grid = evo["z_grid"]
    w_N = evo["w_N"]
    m_i = evo["m_i"]
    f_i = evo["f_i"]
    cohorts_dF = evo["cohorts_dF"]
    cohorts_m = evo["cohorts_m"]
    cohorts_z = evo["cohorts_z"]
    torque_exp = evo["torque_exp"] if torque_on else 0.0

    R_e2 = np.zeros(len(z_vt))
    R_e3 = np.zeros(len(z_vt))
    R_l2 = np.zeros(len(z_vt))
    R_l3 = np.zeros(len(z_vt))
    N_exp_e2 = N_exp_e3 = N_exp_l2 = N_exp_l3 = 0.0

    G_i = corr_G_matrix(m_i, m_i, xi0=xi0, mode="dizon_fit")
    pair_w = w_N[:, None] * w_N[None, :]
    m1_i = m_i[:, None]
    m2_i = m_i[None, :]
    M_i_mat = m1_i + m2_i
    eta_i_mat = (m1_i * m2_i) / (M_i_mat * M_i_mat)
    m_mean_i = float(evo["m_mean_i"])
    m2_mean_i = float(evo["m2_mean_i"])
    psi_w_i = pair_w * (m1_i * m2_i) / (m_mean_i**2)
    s1_i = S1_matrix(M_i_mat, m_mean_i, m2_mean_i, f_i, G_i)
    base_e2_w = 1.6e6 * (f_i**(53.0 / 37.0)) * (M_i_mat**(-32.0 / 37.0)) * (eta_i_mat**(-34.0 / 37.0)) * s1_i * psi_w_i

    # Early 3-body channel: arXiv:2605.15749 Eq. (12) + exact F_bar(m1, m2) (arXiv:2404.08416 Eqs. 75 & 80)
    exp_M3 = 179.0 / 259.0 - 2122.0 / 333.0
    m_rat3_raw = M_i_mat / (2.0 * m_mean_i)
    m_rat3_i = np.maximum(m_rat3_raw, m_rat3_floor) if m_rat3_floor > 0.0 else m_rat3_raw
    Fbar_i = compute_Fbar_matrix(m_i, m_mean_i, evo["sigma"], evo["M_cN"]) if use_Fbar else 1.0
    K3_pref = 7.9e4 * 4.0 * (9.0 / 19.0)
    base_e3_w = (
        K3_pref
        * (f_i**(144.0 / 259.0 + 47.0 / 37.0))
        * (m_mean_i**(-27.0 / 37.0))
        * (m_rat3_i**exp_M3)
        * ((4.0 * eta_i_mat)**(-10.0 / 7.0))
        * Fbar_i
        * psi_w_i
    )
    if q3_max is not None:
        q_i_mat = np.maximum(m1_i / m2_i, m2_i / m1_i)
        base_e3_w = np.where(q_i_mat <= q3_max, base_e3_w, 0.0)

    t_vt = t_cosmic(z_vt)
    idx_vt = np.array([int(np.argmin(np.abs(z_grid - zv))) for zv in z_vt])

    for iz, zv in enumerate(z_vt):
        tv = float(t_vt[iz])
        idx = int(idx_vt[iz])
        f_z_global = min(float(evo["f_pbh"][idx]), 1.0)
        m_field_zv = evo["m_field_hist"][idx]
        vt_slice = vt_z[iz]

        s2_z = 0.0 if cluster_S2_zero else S2_of_tf(tv, f_z_global)
        groups = []
        dF_field_zv = 0.0
        for ic in range(len(cohorts_z)):
            dF = float(cohorts_dF[ic])
            if dF <= 1e-10:
                continue
            if cohorts_z[ic] >= zv:
                groups.append((True, dF, cohorts_m[ic]))
            else:
                dF_field_zv += dF
        if dF_field_zv > 1e-10:
            groups.append((False, dF_field_zv, m_field_zv))
        merged = []
        for is_col, dF, mv in groups:
            if merged and merged[-1][0] == is_col and np.allclose(mv, merged[-1][2], rtol=1e-4, atol=1e-8):
                merged[-1] = (is_col, merged[-1][1] + dF, merged[-1][2])
            else:
                merged.append((is_col, dF, mv))

        t_fac_e2 = (tv / T_UNIV_0)**(-34.0 / 37.0)
        t_fac_e3 = (tv / T_UNIV_0)**(-6.0 / 7.0)
        t_fac_l3 = (tv / T_UNIV_0)**(gamma_a_late / 7.0)
        dz_i = float(dz_vt[iz])

        for is_col, dF, m_eff in merged:
            m_mean_c = float(w_N @ m_eff)
            f_c = min(f_i * (m_mean_c / m_mean_i), 1.0)
            m1 = m_eff[:, None]
            m2 = m_eff[None, :]
            M_mat = m1 + m2
            eta_mat = (m1 * m2) / (M_mat * M_mat)

            if torque_on:
                r_vec = m_eff / m_i
                r_pair = np.sqrt(r_vec[:, None] * r_vec[None, :])
                r_eff = np.minimum(r_pair, r_pair_cap) if (r_pair_cap is not None and math.isfinite(r_pair_cap)) else r_pair
                hard_fac_e2 = r_eff ** (3.0 / 37.0 * torque_exp)
                hard_fac_e3 = r_eff ** (torque_exp / 7.0)
            else:
                hard_fac_e2 = 1.0
                hard_fac_e3 = 1.0

            vt_mat = _bilinear_vt_sym(vt_slice, np.log10(m_eff), lm0, inv_dlm, n_tab)

            if include_early:
                k_e2 = base_e2_w * (t_fac_e2 * s2_z * dF) * hard_fac_e2
                R_e2[iz] += float(np.sum(k_e2))
                N_exp_e2 += float(np.sum(k_e2 * vt_mat)) * dz_i

                k_e3 = base_e3_w * (t_fac_e3 * dF) * hard_fac_e3
                R_e3[iz] += float(np.sum(k_e3))
                N_exp_e3 += float(np.sum(k_e3 * vt_mat)) * dz_i

            if include_late and is_col:
                psi_w_c = pair_w * (m1 * m2) / (m_mean_c**2)
                if late_mode == "fixed_2607":
                    de_l2 = 1.0e5 if zv <= 10.0 else 0.0
                    de_l3 = 1.0e14 if zv <= 10.0 else 0.0
                else:
                    de_l2 = float(evo["delta_eff_L2"][idx])
                    de_l3 = float(evo["delta_eff_L3"][idx])
                k_l2 = 3.4e-6 * (f_c**2) * de_l2 * (eta_mat**(-5.0 / 7.0)) * psi_w_c * dF
                kap = (m_mean_c / (2.0 * eta_mat * M_mat)) * 5.0
                k_l3 = (
                    1.3e-16 * math.exp(-6.0 * (gamma_a_late - 1.0)) * (f_c**3) * de_l3
                    * (eta_mat**(-1.0 + gamma_a_late / 7.0))
                    * (M_mat**(3.0 - gamma_a_late / 7.0))
                    * t_fac_l3 * F_late3(kap, gamma_a_late) * psi_w_c * dF
                )
                R_l2[iz] += float(np.sum(k_l2))
                R_l3[iz] += float(np.sum(k_l3))
                N_exp_l2 += float(np.sum(k_l2 * vt_mat)) * dz_i
                N_exp_l3 += float(np.sum(k_l3 * vt_mat)) * dz_i

    return {
        "z_vt": z_vt,
        "R_e2": R_e2, "R_e3": R_e3, "R_l2": R_l2, "R_l3": R_l3,
        "R_tot": R_e2 + R_e3 + R_l2 + R_l3,
        "N_exp_e2": N_exp_e2, "N_exp_e3": N_exp_e3,
        "N_exp_l2": N_exp_l2, "N_exp_l3": N_exp_l3,
        "N_exp_tot": N_exp_e2 + N_exp_e3 + N_exp_l2 + N_exp_l3,
    }


def solve_fmax_bound(M_cN: float, sigma: float, vt_pack, ad_cache,
                     N_crit: float = 3.0, **evo_and_rate_kw) -> tuple[float, dict]:
    """Bisect initial f_i in [1e-6, 1.0] so N_exp_tot(f_i) = N_crit."""
    rate_keys = {
        "xi0", "include_early", "include_late", "late_mode", "torque_on",
        "gamma_a_late", "cluster_S2_zero", "use_Fbar", "m_rat3_floor", "q3_max", "r_pair_cap",
    }
    rkw = {k: v for k, v in evo_and_rate_kw.items() if k in rate_keys}
    ekw = {k: v for k, v in evo_and_rate_kw.items() if k not in rate_keys}

    def eval_at(f_val):
        ev = evolve_population(M_cN, sigma, f_val, ad_cache=ad_cache, **ekw)
        rt = expected_detections(ev, vt_pack, **rkw)
        return rt["N_exp_tot"], ev, rt

    n_hi, ev_hi, rt_hi = eval_at(1.0)
    if n_hi <= N_crit:
        return 1.0, {"evo": ev_hi, "rt": rt_hi}
    lo, hi = -6.0, 0.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        nm, _, _ = eval_at(10.0**mid)
        if nm > N_crit:
            hi = mid
        else:
            lo = mid
    f_best = 10.0**(0.5 * (lo + hi))
    _, ev_best, rt_best = eval_at(f_best)
    return f_best, {"evo": ev_best, "rt": rt_best}


def _ch_fracs(rt: dict) -> list[float]:
    tot = max(rt["N_exp_tot"], 1e-30)
    return [
        float(rt["N_exp_e2"] / tot),
        float(rt["N_exp_e3"] / tot),
        float(rt["N_exp_l2"] / tot),
        float(rt["N_exp_l3"] / tot),
    ]


_W_CACHE = None


def _ablation_worker(args):
    global _W_CACHE
    acc_mode, acc_kw, nz_acc, xi0, mc, sg, fA_pre, N_crit_gwtc4_all, cal_factor = args
    if _W_CACHE is None:
        ad_c = build_ad_variance_interp()
        sel_c = build_lvk_selection(PSD_DIR)
        vt_c = build_vt_interp(sel_c, cal_factor=cal_factor, snr_thr=8.0)
        _W_CACHE = (ad_c, vt_c)
    ad_cache, vt_pack = _W_CACHE

    fA = fA_pre
    # Like-for-like separable Model B at SAME z_cut=7, SAME cosmic baryon budget, SAME Jeans/zero-AM hardening
    fBm7_j, dBm7j = solve_fmax_bound(
        mc, sg, vt_pack, ad_cache, model_mode="B", z_cut_sep=7.0,
        enforce_baryon_budget=True, xi0=xi0, torque_on=True, torque_mode="jeans",
        include_poisson=False, n_m=31, n_z=nz_acc, n_v=24, n_Mh=80, **acc_kw,
    )
    fBm7_0, dBm70 = solve_fmax_bound(
        mc, sg, vt_pack, ad_cache, model_mode="B", z_cut_sep=7.0,
        enforce_baryon_budget=True, xi0=xi0, torque_on=True, torque_mode="zeroAM",
        include_poisson=False, n_m=31, n_z=nz_acc, n_v=24, n_Mh=80, **acc_kw,
    )
    # Like-for-like separable Model B at z_cut=10 (same baryon budget & Jeans hardening, Konovalov+2026 z_cut=10)
    fBm10_j, dBm10j = solve_fmax_bound(
        mc, sg, vt_pack, ad_cache, model_mode="B", z_cut_sep=10.0,
        enforce_baryon_budget=True, xi0=xi0, torque_on=True, torque_mode="jeans",
        include_poisson=False, n_m=31, n_z=nz_acc, n_v=24, n_Mh=80, **acc_kw,
    )
    # Legacy unbudgeted, unhardened Model B_raw at z_cut=10 (diagnostic only; violates f_PBH<=1 for BHL_edd1!)
    fBraw10 = fz0_Braw10 = None
    bar_viol_Braw10 = None
    if xi0 == 0.0 and acc_mode in ("BHL_edd01", "BHL_edd1"):
        fBraw10, dBraw = solve_fmax_bound(
            mc, sg, vt_pack, ad_cache, model_mode="B_raw", z_cut_sep=10.0,
            enforce_baryon_budget=False, xi0=xi0, torque_on=False,
            include_poisson=False, n_m=31, n_z=nz_acc, n_v=24, n_Mh=80, **acc_kw,
        )
        fz0_Braw10 = dBraw["evo"]["f_z0"]
        bar_viol_Braw10 = bool((fz0_Braw10 - fBraw10) > F_BARYON_MAX)

    # Jointly coupled Model C (z_reion=7, continuous ST + compound-Poisson halo assembly)
    fC_j, dCj = solve_fmax_bound(
        mc, sg, vt_pack, ad_cache, model_mode="C",
        xi0=xi0, torque_on=True, torque_mode="jeans", include_poisson=True,
        poisson_mode="evol", n_m=31, n_z=nz_acc, n_v=24, n_Mh=80, **acc_kw,
    )
    fC_0, dC0 = solve_fmax_bound(
        mc, sg, vt_pack, ad_cache, model_mode="C",
        xi0=xi0, torque_on=True, torque_mode="zeroAM", include_poisson=True,
        poisson_mode="evol", n_m=31, n_z=nz_acc, n_v=24, n_Mh=80, **acc_kw,
    )

    fC_j_pinit = fC_0_pinit = None
    bar_Cj_pinit = None
    if acc_mode in ("BHL_edd01", "BHL_edd1") and xi0 == 0.0:
        fC_j_pinit, dCjp = solve_fmax_bound(
            mc, sg, vt_pack, ad_cache, model_mode="C",
            xi0=xi0, torque_on=True, torque_mode="jeans", include_poisson=True,
            poisson_mode="init", n_m=31, n_z=nz_acc, n_v=24, n_Mh=80, **acc_kw,
        )
        bar_Cj_pinit = dCjp["evo"]["baryon_frac_used"]
        fC_0_pinit, _ = solve_fmax_bound(
            mc, sg, vt_pack, ad_cache, model_mode="C",
            xi0=xi0, torque_on=True, torque_mode="zeroAM", include_poisson=True,
            poisson_mode="init", n_m=31, n_z=nz_acc, n_v=24, n_Mh=80, **acc_kw,
        )

    fC_gwtc4 = None
    bar_gwtc4 = None
    if acc_mode in ("PR_23", "BHL_edd01") and xi0 == 0.0 and mc in (10.0, 30.0) and sg in (0.0, 0.6, 1.0):
        fC_gwtc4, dCgw = solve_fmax_bound(
            mc, sg, vt_pack, ad_cache, N_crit=N_crit_gwtc4_all,
            model_mode="C", xi0=xi0, torque_on=True, torque_mode="jeans",
            include_poisson=True, poisson_mode="evol",
            n_m=31, n_z=nz_acc, n_v=24, n_Mh=80, **acc_kw,
        )
        bar_gwtc4 = dCgw["evo"]["baryon_frac_used"]

    return {
        "acc_mode": acc_mode, "xi0": xi0, "M_cN": mc, "sigma": sg,
        "fA_fixed": fA,
        "fB_matched_z7_j": fBm7_j, "fB_matched_z7_0": fBm7_0,
        "fB_matched_z10_j": fBm10_j, "fB_raw_z10": fBraw10,
        "fC_coupled_jeans": fC_j, "fC_coupled_zeroAM": fC_0,
        "fC_j_pinit": fC_j_pinit, "fC_0_pinit": fC_0_pinit,
        "fC_gwtc4_ultra_cons": fC_gwtc4,
        "baryon_frac_used_gwtc4": bar_gwtc4,
        "shift_Cj_over_A": fC_j / fA,
        "shift_C0_over_A": fC_0 / fA,
        "shift_Cj_over_Bm7": fC_j / fBm7_j,
        "shift_C0_over_Bm7": fC_0 / fBm7_0,
        "shift_Cj_over_Bm10": fC_j / fBm10_j,
        "shift_Cj_over_Braw10": (fC_j / fBraw10) if fBraw10 is not None else None,
        "shift_Cj_pinit_over_A": (fC_j_pinit / fA) if fC_j_pinit is not None else None,
        "shift_Cj_pinit_over_Bm7": (fC_j_pinit / fBm7_j) if fC_j_pinit is not None else None,
        "shift_Cj_pinit_over_Bm10": (fC_j_pinit / fBm10_j) if fC_j_pinit is not None else None,
        "growth_Bm7": dBm7j["evo"]["growth_ratio_z0"],
        "growth_Bm10": dBm10j["evo"]["growth_ratio_z0"],
        "growth_Cj": dCj["evo"]["growth_ratio_z0"],
        "f_z0_Bm7": dBm7j["evo"]["f_z0"],
        "f_z0_Bm10": dBm10j["evo"]["f_z0"],
        "f_z0_Braw10": fz0_Braw10,
        "f_z0_Cj": dCj["evo"]["f_z0"],
        "baryon_violated_Braw10": bar_viol_Braw10,
        "baryon_frac_used_Bm7": dBm7j["evo"]["baryon_frac_used"],
        "baryon_frac_used_Bm10": dBm10j["evo"]["baryon_frac_used"],
        "baryon_frac_used_Cj": dCj["evo"]["baryon_frac_used"],
        "baryon_frac_used_Cj_pinit": bar_Cj_pinit,
        "num_cons_err_Cj": dCj["evo"]["number_conservation_err"],
        "F_halo_z0_Cj": float(dCj["evo"]["F_halo"][-1]),
        "ch_frac_Cj_e2_e3_l2_l3": _ch_fracs(dCj["rt"]),
        "ch_frac_Bm7_e2_e3_l2_l3": _ch_fracs(dBm7j["rt"]),
    }


def main():
    t0 = time.time()
    print("=== PC-002272 Coupled Population Evolution Solver (Revised) Starting ===")
    ad_cache = build_ad_variance_interp()
    sel = build_lvk_selection(PSD_DIR)

    # Load self-contained GWTC-4.0 86-event summary & 2605.15749 O4a reference tables
    gwtc4_clean = json.loads((DATA / "gwtc4_86_summary.json").read_text())
    o4a_ref = json.loads((DATA / "o4a_2605_reference.json").read_text())
    print(f"Loaded self-contained GWTC-4.0 ({len(gwtc4_clean)} events) and O4a reference tables.")

    # [1] Calibrate semi-analytic LVK O1-O4a selection function against 2605.15749 Fig. 1 mono
    print("\n[1] Calibrating LVK O1-O4a selection function against 2605.15749 mono (exact F_bar)...")
    vt_raw = build_vt_interp(sel, cal_factor=1.0, snr_thr=8.0)
    mono_map = {r["M_Msun"]: r["f_pub"] for r in o4a_ref["mono"]}
    cal_ms = [1.0, 3.0, 10.0, 30.0, 100.0]
    raw_N = []
    for m in cal_ms:
        f_pub = mono_map[m]
        ev = evolve_population(m, 0.0, f_pub, model_mode="A", accretion="none", ad_cache=ad_cache, n_z=40)
        rt = expected_detections(ev, vt_raw, include_early=True, include_late=False)
        raw_N.append(rt["N_exp_tot"])
        print(f"  raw M={m:5.1f} Msun, f_pub={f_pub:.3e} -> raw N_exp={rt['N_exp_tot']:.3f} (target=3.0)")
    cal_factor = 3.0 / float(np.exp(np.mean(np.log(raw_N))))
    print(f"  -> Adopted single scalar calibration factor c_cal = {cal_factor:.4f}")
    vt_pack = build_vt_interp(sel, cal_factor=cal_factor, snr_thr=8.0)

    cal_report = {"c_cal": cal_factor, "mono": [], "sig06_blind": []}
    for row in o4a_ref["mono"]:
        m, f_pub = row["M_Msun"], row["f_pub"]
        f_mod, _ = solve_fmax_bound(m, 0.0, vt_pack, ad_cache, model_mode="A", accretion="none", include_late=False, n_z=40)
        cal_report["mono"].append({"M_Msun": m, "f_pub": f_pub, "f_model": f_mod, "ratio": f_mod / f_pub})
        print(f"  cal mono M={m:5.1f}: pub={f_pub:.3e}, model={f_mod:.3e}, ratio={f_mod/f_pub:.3f}")
    for row in o4a_ref["sig06_blind"]:
        m_cN, m_num, f_pub = row["M_cN"], row["m_num_mean"], row["f_pub"]
        f_mod, _ = solve_fmax_bound(m_cN, 0.6, vt_pack, ad_cache, model_mode="A", accretion="none", include_late=False, n_m=31, n_z=40)
        cal_report["sig06_blind"].append({"M_cN": m_cN, "m_num_mean": m_num, "f_pub": f_pub, "f_model": f_mod, "ratio": f_mod / f_pub})
        print(f"  blind sig=0.6 M_cN={m_cN:5.1f} (<m>={m_num:5.1f}): pub={f_pub:.3e}, model={f_mod:.3e}, ratio={f_mod/f_pub:.3f}")
    (OUT / "selection_calibration.json").write_text(json.dumps(cal_report, indent=2))

    N_tot_cat = len(gwtc4_clean)
    N_crit_gwtc4_all = 0.5 * float(chi2.ppf(0.95, 2 * (N_tot_cat + 1)))
    print(f"  GWTC-4.0 ultra-conservative total-catalog upper bound: N_obs={N_tot_cat}, N_95={N_crit_gwtc4_all:.1f}")

    # [2] Limiting-Case, Conservation & Exact F_bar Verification Checks
    print("\n[2] Limiting-Case, Conservation & F_bar Verification Checks:")
    lim = {}
    ev_a = evolve_population(20.0, 0.6, 1e-3, model_mode="A", accretion="none", ad_cache=ad_cache)
    ev_c0 = evolve_population(20.0, 0.6, 1e-3, model_mode="C", accretion="none", ad_cache=ad_cache)
    rt_a = expected_detections(ev_a, vt_pack)
    rt_c0 = expected_detections(ev_c0, vt_pack)
    lim["zero_acc_C_vs_A_rel_diff"] = abs(rt_c0["N_exp_tot"] - rt_a["N_exp_tot"]) / max(rt_a["N_exp_tot"], 1e-30)
    lim["number_conservation_err_C0"] = ev_c0["number_conservation_err"]

    # Limit 2: legacy unbudgeted 2607.06737-style B_raw at z_cut=10
    sig_2607 = 1.0 / math.sqrt(2.0)
    mcN_2607 = 20.0 * math.exp(-0.25) * math.exp(-0.5)
    for acc_m, edd_c, f_ref in [("PR", None, 1e-4), ("BHL", None, 1e-6), ("BHL", 1.0, 1e-6), ("BHL", None, 1e-4)]:
        ev_2607 = evolve_population(
            mcN_2607, sig_2607, f_ref, model_mode="B_raw", accretion=acc_m, z_cut_sep=10.0,
            enforce_baryon_budget=False, cs_ratio=25.0, cs_in_kms=None, edd_cap=edd_c,
            ad_cache=ad_cache, n_z=120,
        )
        rt_2607 = expected_detections(ev_2607, vt_pack, include_early=False, include_late=True, late_mode="fixed_2607", torque_on=False)
        kname = f"limit2_2607_{acc_m}_edd{edd_c}_f{f_ref:.0e}"
        lim[kname] = {
            "f_ref": f_ref, "growth_ratio": ev_2607["growth_ratio_z0"], "f_z0": ev_2607["f_z0"],
            "R_l2_z0": float(rt_2607["R_l2"][0]), "R_l3_z0": float(rt_2607["R_l3"][0]),
            "num_cons_err": ev_2607["number_conservation_err"],
        }
        print(f"  Limit 2 (2607-style B_raw z=10, {acc_m}, edd={edd_c}, f={f_ref:.0e}): growth={ev_2607['growth_ratio_z0']:.3e}x, R_L2={rt_2607['R_l2'][0]:.2e}, R_L3={rt_2607['R_l3'][0]:.2e}")

    # Limit 3: Dizon (2025) xi0=1 vs Poisson xi0=0
    ev_l3 = evolve_population(10.0, 1.2, 1e-2, model_mode="A", accretion="none", ad_cache=ad_cache)
    rt_p = expected_detections(ev_l3, vt_pack, xi0=0.0, include_late=False)
    rt_c = expected_detections(ev_l3, vt_pack, xi0=1.0, include_late=False)
    lim["limit3_xi1_vs_xi0_early2_ratio"] = float(rt_c["R_e2"][0] / max(rt_p["R_e2"][0], 1e-30))

    # Limit 4: Exact F_bar(m1, m2) benchmarks (arXiv:2404.08416 Eqs. 75 & 80, lightest ejected)
    gl_x, gl_w = np.polynomial.legendre.leggauss(128)
    sigma_b = 0.6
    m_mean_ex = math.exp(0.5 * sigma_b**2)
    fbar_eq_sig06 = {}
    for x_val in [0.25, 0.5, 1.0, 2.0, 3.0]:
        m_pair = x_val * m_mean_ex
        u_hi = math.log(m_pair)
        u_lo = -10.0 * sigma_b
        half = 0.5 * (u_hi - u_lo); mid = 0.5 * (u_hi + u_lo)
        u_q = mid + half * gl_x
        w_q = half * gl_w * np.exp(-0.5 * (u_q / sigma_b)**2) / (math.sqrt(2.0 * math.pi) * sigma_b)
        m_q = np.exp(u_q)
        val = float(np.sum(w_q * (2.0 * F3_kernel(m_q, m_pair, m_pair, m_mean_ex) + F3_kernel(m_pair, m_pair, m_q, m_mean_ex))))
        fbar_eq_sig06[str(x_val)] = val
    # Narrow-width expectation E[F_bar] -> 1 as sigma -> 0
    narrow_E_Fbar = {}
    for sig_t in [0.01, 0.05, 0.1, 0.6]:
        u_t = np.linspace(-6.0 * sig_t, 6.0 * sig_t, 61)
        du_t = u_t[1] - u_t[0]
        w_t = np.exp(-0.5 * (u_t / sig_t)**2) / (math.sqrt(2.0 * math.pi) * sig_t) * du_t
        w_t[0] *= 0.5; w_t[-1] *= 0.5; w_t /= w_t.sum()
        m_t = np.exp(u_t); mm_t = float(w_t @ m_t)
        Fb_t = compute_Fbar_matrix(m_t, mm_t, sig_t, 1.0)
        narrow_E_Fbar[str(sig_t)] = float(w_t @ Fb_t @ w_t)
    lim["limit4_Fbar_eq_mass_sig06"] = fbar_eq_sig06
    lim["limit4_narrow_E_Fbar"] = narrow_E_Fbar
    print(f"  Limit 1 (zero-acc C vs A): rel diff = {lim['zero_acc_C_vs_A_rel_diff']:.3e}")
    print(f"  Limit 3 (xi0=1 vs 0 at Mc=10,sig=1.2,f=1e-2): R_e2 ratio = {lim['limit3_xi1_vs_xi0_early2_ratio']:.3f}x")
    print(f"  Limit 4 (F_bar eq-mass sig=0.6): x=0.5 -> {fbar_eq_sig06['0.5']:.5f}, x=1.0 -> {fbar_eq_sig06['1.0']:.5f}, x=3.0 -> {fbar_eq_sig06['3.0']:.3f}")
    print(f"  Limit 4 (narrow E[F_bar]): sig=0.01 -> {narrow_E_Fbar['0.01']:.6f}, sig=0.05 -> {narrow_E_Fbar['0.05']:.6f}")
    (OUT / "limiting_case_checks.json").write_text(json.dumps(lim, indent=2))

    # [3] Exact 3-Way Ablation Grid (2 workers; A, B_matched[z7 & z10], B_raw[diag], C[evol & init])
    print("\n[3] Running 3-Way Ablation (2 workers; PR_23, BHL_edd01 [viable], BHL_edd1 & BHL_edd10 [sensitivity])...")
    from concurrent.futures import ProcessPoolExecutor
    Mc_list = [1.0, 3.0, 10.0, 30.0, 100.0]
    sig_list = [0.0, 0.6, 1.0, 1.5]

    # Precompute fixed-mass Model A bounds once for all (xi0, M_cN, sigma)
    fA_cache = {}
    for xi0 in (0.0, 1.0):
        for mc in Mc_list:
            for sg in sig_list:
                fA_val, _ = solve_fmax_bound(
                    mc, sg, vt_pack, ad_cache, model_mode="A", accretion="none",
                    xi0=xi0, torque_on=False, n_m=31, n_z=55, n_v=24, n_Mh=80,
                )
                fA_cache[(xi0, mc, sg)] = fA_val

    jobs = []
    for acc_mode, acc_kw, nz_acc in [
        ("PR_23", dict(accretion="PR", cs_in_kms=23.0, cs_ratio=None, edd_cap=1.0), 55),
        ("BHL_edd01", dict(accretion="BHL", cs_in_kms=None, cs_ratio=None, edd_cap=0.1), 160),
        ("BHL_edd1", dict(accretion="BHL", cs_in_kms=None, cs_ratio=None, edd_cap=1.0), 220),
        ("BHL_edd10", dict(accretion="BHL", cs_in_kms=None, cs_ratio=None, edd_cap=10.0), 220),
    ]:
        xi_list = [0.0, 1.0] if acc_mode in ("PR_23", "BHL_edd01", "BHL_edd1") else [0.0]
        for xi0 in xi_list:
            for mc in Mc_list:
                for sg in sig_list:
                    if acc_mode == "BHL_edd10" and (mc not in (3.0, 10.0, 30.0) or sg not in (0.0, 1.0)):
                        continue
                    jobs.append((acc_mode, acc_kw, nz_acc, xi0, mc, sg, fA_cache[(xi0, mc, sg)], N_crit_gwtc4_all, cal_factor))

    with ProcessPoolExecutor(max_workers=2) as ex:
        ablation = list(ex.map(_ablation_worker, jobs))

    for acc_show in ("BHL_edd01", "BHL_edd1"):
        print(f"\n  --- Summary: {acc_show} (xi0=0.0) ---")
        n_w7 = n_w10 = 0
        for r in ablation:
            if r["acc_mode"] == acc_show and r["xi0"] == 0.0:
                if r["shift_Cj_over_Bm7"] > 1.0:
                    n_w7 += 1
                if r["shift_Cj_over_Bm10"] > 1.0:
                    n_w10 += 1
                print(
                    f"    ({r['M_cN']:5.1f},{r['sigma']:.1f}): fA={r['fA_fixed']:.2e} "
                    f"Bm7={r['fB_matched_z7_j']:.2e} Bm10={r['fB_matched_z10_j']:.2e} "
                    f"Cj={r['fC_coupled_jeans']:.2e} | C/A={r['shift_Cj_over_A']:6.3f} "
                    f"C/Bm7={r['shift_Cj_over_Bm7']:5.3f} C/Bm10={r['shift_Cj_over_Bm10']:5.3f} "
                    f"| barC={r['baryon_frac_used_Cj']*100:5.2f}% e3={r['ch_frac_Cj_e2_e3_l2_l3'][1]*100:4.1f}%"
                )
        print(f"    -> C weaker than B_matched(z7): {n_w7}/20 | C weaker than B_matched(z10): {n_w10}/20")
    (OUT / "ablation_3way.json").write_text(json.dumps(ablation, indent=2))

    # [4] Detailed R(z) redshift evolution & PR c_{s,in} sensitivity at (M_cN=20, sigma=0.6, f_i=1e-4)
    print("\n[4] Detailed R(z) profiles and c_{s,in} sensitivity...")
    sens = {"cs_in_PR": [], "Rz_profiles": {}}
    for cs_v, cs_r in [(10.0, None), (23.0, None), (40.0, None), (None, 25.0)]:
        ev = evolve_population(
            20.0, 0.6, 1e-4, model_mode="C", accretion="PR", cs_in_kms=cs_v, cs_ratio=cs_r,
            edd_cap=1.0, torque_mode="jeans", ad_cache=ad_cache, n_m=31, n_z=110, n_v=24, n_Mh=80,
        )
        rt = expected_detections(ev, vt_pack, xi0=0.0, torque_on=True)
        lbl = f"cs={cs_v}kms" if cs_v is not None else f"ratio={cs_r}"
        sens["cs_in_PR"].append({"label": lbl, "growth_z0": ev["growth_ratio_z0"], "N_exp_tot": rt["N_exp_tot"], "R_tot_z0": float(rt["R_tot"][0])})
        print(f"  PR {lbl:12s}: growth={ev['growth_ratio_z0']:.6f}x, N_exp={rt['N_exp_tot']:.5f}")

    for tag, kw in [
        ("A_fixed", dict(model_mode="A", accretion="none", torque_on=False)),
        ("C_coupled_PR23", dict(model_mode="C", accretion="PR", cs_in_kms=23.0, edd_cap=1.0, torque_mode="jeans", include_poisson=True)),
        ("B_matched_z7_BHL01", dict(model_mode="B", accretion="BHL", edd_cap=0.1, z_cut_sep=7.0, torque_on=True, torque_mode="jeans", include_poisson=False)),
        ("C_coupled_BHL01", dict(model_mode="C", accretion="BHL", edd_cap=0.1, torque_on=True, torque_mode="jeans", include_poisson=True)),
        ("B_matched_z7_BHL1", dict(model_mode="B", accretion="BHL", edd_cap=1.0, z_cut_sep=7.0, torque_on=True, torque_mode="jeans", include_poisson=False)),
        ("B_matched_z10_BHL1", dict(model_mode="B", accretion="BHL", edd_cap=1.0, z_cut_sep=10.0, torque_on=True, torque_mode="jeans", include_poisson=False)),
        ("C_coupled_BHL1", dict(model_mode="C", accretion="BHL", edd_cap=1.0, torque_on=True, torque_mode="jeans", include_poisson=True)),
        ("C_coupled_BHL1_zeroAM", dict(model_mode="C", accretion="BHL", edd_cap=1.0, torque_on=True, torque_mode="zeroAM", include_poisson=True)),
        ("C_coupled_BHL1_xi1", dict(model_mode="C", accretion="BHL", edd_cap=1.0, torque_on=True, torque_mode="jeans", include_poisson=True, xi0=1.0)),
    ]:
        rkw = {k: v for k, v in kw.items() if k in ("xi0", "torque_on")}
        ekw = {k: v for k, v in kw.items() if k not in ("xi0", "torque_on")}
        ev = evolve_population(20.0, 0.6, 1e-4, ad_cache=ad_cache, n_m=31, n_z=220, n_v=24, n_Mh=80, **ekw)
        rt = expected_detections(ev, vt_pack, **rkw)
        sens["Rz_profiles"][tag] = {
            "z": rt["z_vt"].tolist(),
            "R_tot": rt["R_tot"].tolist(), "R_e2": rt["R_e2"].tolist(),
            "R_e3": rt["R_e3"].tolist(), "R_l2": rt["R_l2"].tolist(), "R_l3": rt["R_l3"].tolist(),
            "growth_z0": ev["growth_ratio_z0"], "baryon_frac_used": ev["baryon_frac_used"],
            "N_exp_tot": rt["N_exp_tot"],
            "N_exp_e2": rt["N_exp_e2"], "N_exp_e3": rt["N_exp_e3"],
            "N_exp_l2": rt["N_exp_l2"], "N_exp_l3": rt["N_exp_l3"],
            "F_halo_z": np.interp(rt["z_vt"], ev["z_grid"][::-1], ev["F_halo"][::-1]).tolist(),
        }
    (OUT / "sensitivity_and_Rz.json").write_text(json.dumps(sens, indent=2))

    # [5] Convergence Tables (both baryon-viable BHL_edd01 and extreme BHL_edd1 at Mc=20, sig=0.6, f_i=1e-4)
    print("\n[5] Convergence Tables (Mc=20, sig=0.6, f_i=1e-4, exact F_bar):")
    conv = {"BHL_edd1": [], "BHL_edd01": []}
    configs = [
        ("coarse", 17,  55, 14,  40, 4.5),
        ("mid",    25, 110, 20,  60, 5.0),
        ("prod",   31, 220, 24,  80, 5.5),
        ("fine",   61, 440, 48, 160, 6.5),
    ]
    for acc_lbl, edd_v in [("BHL_edd1", 1.0), ("BHL_edd01", 0.1)]:
        print(f"  -- {acc_lbl} --")
        for cname, nm, nz, nv, nMh, nsig in configs:
            nz_use = (160 if (acc_lbl == "BHL_edd01" and cname == "prod") else nz)
            ev = evolve_population(
                20.0, 0.6, 1e-4, model_mode="C", accretion="BHL", edd_cap=edd_v,
                n_m=nm, n_z=nz_use, n_v=nv, n_Mh=nMh, n_sig_m=nsig, ad_cache=ad_cache,
            )
            rt = expected_detections(ev, vt_pack, xi0=0.0, torque_on=True)
            rec = {
                "level": cname, "n_m": nm, "n_z": nz_use, "n_v": nv, "n_Mh": nMh, "n_sig_m": nsig,
                "growth_z0": ev["growth_ratio_z0"], "F_halo_z0": float(ev["F_halo"][-1]),
                "baryon_frac_used": ev["baryon_frac_used"],
                "R_tot_z0": float(rt["R_tot"][0]), "N_exp_tot": rt["N_exp_tot"],
                "N_exp_e2": rt["N_exp_e2"], "N_exp_e3": rt["N_exp_e3"],
                "num_cons_err": ev["number_conservation_err"],
            }
            conv[acc_lbl].append(rec)
            print(f"    {cname:6s} ({nm:2d},{nz_use:3d},{nv:2d},{nMh:3d},{nsig:.1f}): growth={ev['growth_ratio_z0']:9.4f}, F_h={ev['F_halo'][-1]:.5f}, N_exp={rt['N_exp_tot']:.6f} (e2={rt['N_exp_e2']:.5f}, e3={rt['N_exp_e3']:.5f}), cons={ev['number_conservation_err']:.2e}")
    (OUT / "convergence_tables.json").write_text(json.dumps(conv, indent=2))

    # [6] Plots: Figure 1 (coupled_ablation_and_Rz.png) & Figure 2 (Fbar_and_Rz_channels.png)
    make_figures(ablation, cal_report, sens, ad_cache)
    print(f"\nDONE in {time.time() - t0:.1f} s! Saved outputs to {OUT}/ and {FIGS}/")


def make_figures(ablation, cal_report, sens, ad_cache):
    # --- Figure 1: 2x2 Summary ---
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))

    # Panel (a): Coupled vs Fixed-Mass ratio f_C / f_A (baryon-viable bounds vs extreme sensitivity)
    ax = axes[0, 0]
    for acc_m, col, lbl, alpha in [
        ("PR_23", "#1f77b4", "PR-23 (viable 95% CL)", 1.0),
        ("BHL_edd01", "#2ca02c", "BHL $\\lambda_{\\rm Edd}=0.1$ (viable 95% CL)", 1.0),
        ("BHL_edd1", "#d62728", "BHL $\\lambda_{\\rm Edd}=1$ (sens. only; bar. exh.)", 0.85),
    ]:
        for sg, ls, mk in [(0.0, "-", "o"), (1.0, "--", "s")]:
            rs = sorted([r for r in ablation if r["acc_mode"] == acc_m and r["xi0"] == 0.0 and r["sigma"] == sg], key=lambda x: x["M_cN"])
            ax.loglog([r["M_cN"] for r in rs], [r["shift_Cj_over_A"] for r in rs],
                      color=col, ls=ls, marker=mk, lw=1.7, alpha=alpha, label=f"{lbl}, $\\sigma={sg}$")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_xlabel("Initial $M_{c,N}\\;[M_\\odot]$")
    ax.set_ylabel("Coupled / Fixed-Mass Ratio $f_i^{(C)} / f_i^{(A)}$")
    ax.set_title("(a) Coupled vs. Fixed-Mass Shift (Exact $\\bar{\\mathcal{F}}$, $\\xi_0=0$)", fontweight="bold")
    ax.legend(fontsize=6.8, frameon=True, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (b): Pure coupling isolation: C / B_matched(z7) and C / B_matched(z10)
    ax = axes[0, 1]
    for acc_m, col, lbl in [
        ("BHL_edd01", "#2ca02c", "BHL $\\lambda_{\\rm Edd}=0.1$ (viable)"),
        ("BHL_edd1", "#d62728", "BHL $\\lambda_{\\rm Edd}=1$ (sens.)"),
    ]:
        for sg, mk, ls in [(0.0, "o", "-"), (0.6, "s", "--"), (1.5, "^", ":")]:
            rs = sorted([r for r in ablation if r["acc_mode"] == acc_m and r["xi0"] == 0.0 and r["sigma"] == sg], key=lambda x: x["M_cN"])
            ax.loglog([r["M_cN"] for r in rs], [r["shift_Cj_over_Bm7"] for r in rs],
                      color=col, ls=ls, marker=mk, lw=1.6, label=f"{lbl} $C/B_{{\\rm match}}(z_7)$, $\\sigma={sg}$")
    rs_b10 = sorted([r for r in ablation if r["acc_mode"] == "BHL_edd1" and r["xi0"] == 0.0 and r["sigma"] == 0.6], key=lambda x: x["M_cN"])
    ax.loglog([r["M_cN"] for r in rs_b10], [r["shift_Cj_over_Bm10"] for r in rs_b10],
              color="#ff7f0e", ls="-.", marker="d", lw=1.7, label="BHL $\\lambda_{\\rm Edd}=1$ $C/B_{\\rm match}(z_{10})$, $\\sigma=0.6$")
    ax.axhline(1.0, color="k", ls="-", lw=1.0, alpha=0.7)
    ax.fill_between([0.8, 130], 1.0, 10.0, color="#ff9896", alpha=0.08)
    ax.text(1.08, 3.8, "Coupling WEAKENS $f_i$ ($C > B_{\\rm match}$)", fontsize=7.5, color="#8c1d18")
    ax.text(14.0, 0.065, "Coupling TIGHTENS $f_i$ ($C < B_{\\rm match}$)", fontsize=7.5, color="#1b5e20")
    ax.set_xlim(0.85, 120.0); ax.set_ylim(0.03, 7.0)
    ax.set_xlabel("Initial $M_{c,N}\\;[M_\\odot]$")
    ax.set_ylabel("Coupled / Like-for-Like Separable Ratio $f_i^{(C)} / f_i^{(B_{\\rm match})}$")
    ax.set_title("(b) Pure Coupling Isolation (Same Baryon Budget & Hardening)", fontweight="bold")
    ax.legend(fontsize=6.5, frameon=True, loc="lower left")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (c): Baryon-viable 95% CL bounds vs extreme sensitivity contours at sigma=0.6
    ax = axes[1, 0]
    rs_p = sorted([r for r in ablation if r["acc_mode"] == "PR_23" and r["xi0"] == 0.0 and r["sigma"] == 0.6], key=lambda x: x["M_cN"])
    rs_v = sorted([r for r in ablation if r["acc_mode"] == "BHL_edd01" and r["xi0"] == 0.0 and r["sigma"] == 0.6], key=lambda x: x["M_cN"])
    rs_e = sorted([r for r in ablation if r["acc_mode"] == "BHL_edd1" and r["xi0"] == 0.0 and r["sigma"] == 0.6], key=lambda x: x["M_cN"])
    ax.loglog([r["M_cN"] for r in rs_p], [r["fA_fixed"] for r in rs_p], "k-o", lw=1.6, label="A: Fixed-mass 95% CL ($\\xi_0=0$)")
    ax.loglog([r["M_cN"] for r in rs_p], [r["fC_coupled_jeans"] for r in rs_p], color="#1f77b4", marker="s", ls="--", lw=1.5, label="C: PR-23 95% CL (bar. $<10^{-8}$)")
    ax.loglog([r["M_cN"] for r in rs_v], [r["fC_coupled_jeans"] for r in rs_v], color="#2ca02c", marker="d", lw=1.9, label="C: BHL $\\lambda_{\\rm Edd}=0.1$ 95% CL (bar. $<2\\%$)")
    ax.loglog([r["M_cN"] for r in rs_v], [r["fB_matched_z7_j"] for r in rs_v], color="#2ca02c", ls=":", marker="^", ms=4.5, lw=1.4, label="$B_{\\rm match}(z_7)$: BHL $\\lambda_{\\rm Edd}=0.1$")
    ax.loglog([r["M_cN"] for r in rs_e], [r["fC_coupled_jeans"] for r in rs_e], color="#d62728", ls="-.", marker="v", lw=1.5, alpha=0.85, label="C: BHL $\\lambda_{\\rm Edd}=1$ $f_{i,3}$ sens. ($f^1_{\\rm evol}$, bar. exh.)")
    ax.loglog([r["M_cN"] for r in rs_e], [r["fB_matched_z10_j"] for r in rs_e], color="#ff7f0e", ls=":", marker="x", lw=1.4, alpha=0.85, label="$B_{\\rm match}(z_{10})$: BHL $\\lambda_{\\rm Edd}=1$ $f_{i,3}$ sens.")
    o4_ms = [r["M_cN"] for r in cal_report["sig06_blind"]]
    o4_fs = [r["f_pub"] for r in cal_report["sig06_blind"]]
    ax.loglog(o4_ms, o4_fs, color="#17becf", ls=":", lw=2.2, label="2605.15749 O4a ($\\sigma=0.6$)")
    gw_pts = [(r["M_cN"], r["fC_gwtc4_ultra_cons"]) for r in rs_p if r["fC_gwtc4_ultra_cons"] is not None]
    if gw_pts:
        ax.loglog([x[0] for x in gw_pts], [x[1] for x in gw_pts], "ks", ms=7, mfc="none", lw=1.5, label="GWTC-4.0 ultra-cons. ($N_{95}=102.9$)")
    ax.set_xlabel("Initial $M_{c,N}\\;[M_\\odot]$")
    ax.set_ylabel("Initial fraction $f_{i,\\max}$ (bounds) or $f_{i,3}$ (sens.)")
    ax.set_title("(c) Viable O1–O4a Bounds & Extreme-BHL Sensitivity ($\\sigma=0.6$)", fontweight="bold")
    ax.legend(fontsize=6.3, frameon=True, loc="best")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (d): Smooth cohort-resolved z=0 mass reshaping (high n_m=121 display pass, no binning notches!)
    ax = axes[1, 1]
    ev_disp_01 = evolve_population(20.0, 0.6, 1e-4, model_mode="C", accretion="BHL", edd_cap=0.1,
                                   n_m=121, n_z=160, n_v=24, n_Mh=80, n_sig_m=5.5, ad_cache=ad_cache)
    ev_disp_10 = evolve_population(20.0, 0.6, 1e-4, model_mode="C", accretion="BHL", edd_cap=1.0,
                                   n_m=121, n_z=220, n_v=24, n_Mh=80, n_sig_m=5.5, ad_cache=ad_cache)
    bins = np.geomspace(1.0, 2.0e5, 65)
    centers = np.sqrt(bins[:-1] * bins[1:])
    dlnm = np.log(bins[1:] / bins[:-1])
    # Exact analytical lognormal PDF for initial p_{N,i}(m)
    pdf_init = np.exp(-0.5 * (np.log(centers / 20.0) / 0.6)**2) / (math.sqrt(2.0 * math.pi) * 0.6)
    ax.axvspan(1.0, 300.0, color="#2ca02c", alpha=0.11, label="LVK sensitive mass window")
    ax.loglog(centers, np.maximum(pdf_init, 1e-12), "k--", lw=1.6, label="Initial $p_{N,i}(m)$ ($M_{c,N}=20\\,M_\\odot,\\,\\sigma=0.6$)")
    for ev_d, col, lbl in [
        (ev_disp_01, "#2ca02c", "Evolved $z=0$: BHL $\\lambda_{\\rm Edd}=0.1$ (viable)"),
        (ev_disp_10, "#d62728", "Evolved $z=0$: BHL $\\lambda_{\\rm Edd}=1$ (sens., bar. exh.)"),
    ]:
        h_fin = np.zeros(len(centers))
        for dF, mv in zip(ev_d["cohorts_dF"], ev_d["cohorts_m"]):
            idx_c = np.clip(np.searchsorted(bins, mv) - 1, 0, len(centers) - 1)
            np.add.at(h_fin, idx_c, dF * ev_d["w_N"])
        mask = h_fin > 0
        ax.loglog(centers[mask], h_fin[mask] / dlnm[mask], color=col, lw=1.9, label=lbl)
    ax.set_ylim(1e-6, 2.0)
    ax.set_xlim(1.0, 2.0e5)
    ax.set_xlabel("PBH Mass $m\\;[M_\\odot]$")
    ax.set_ylabel("Number density $dF/d\\ln m$")
    ax.set_title("(d) Cohort-Resolved Mass Reshaping ($f_i=10^{-4}$)", fontweight="bold")
    ax.legend(fontsize=6.9, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIGS / "coupled_ablation_and_Rz.png", dpi=160)
    plt.close(fig)

    # --- Figure 2: Channel-resolved R(z) & exact F_bar(m, m) audit ---
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.8))
    ax = axes[0]
    for tag, lbl, col, ls in [
        ("A_fixed", "A / C: PR-23 early ($e2{+}e3$)", "#1f77b4", "-"),
        ("C_coupled_BHL01", "C: BHL $\\lambda_{\\rm Edd}=0.1$ early (viable)", "#2ca02c", "-"),
        ("B_matched_z7_BHL01", "$B_{\\rm match}(z_7)$: BHL $\\lambda_{\\rm Edd}=0.1$ early", "#2ca02c", "--"),
        ("C_coupled_BHL1", "C: BHL $\\lambda_{\\rm Edd}=1$ early (sens.)", "#d62728", "-"),
        ("B_matched_z10_BHL1", "$B_{\\rm match}(z_{10})$: BHL $\\lambda_{\\rm Edd}=1$ early", "#ff7f0e", "--"),
    ]:
        p = sens["Rz_profiles"][tag]
        zp1 = 1.0 + np.array(p["z"])
        re = np.array(p["R_e2"]) + np.array(p["R_e3"])
        rl = np.array(p["R_l2"]) + np.array(p["R_l3"])
        ax.loglog(zp1, np.maximum(re, 1e-12), color=col, ls=ls, lw=1.7, label=lbl)
        if tag in ("C_coupled_BHL1", "C_coupled_BHL01"):
            ax.loglog(zp1, np.maximum(rl, 1e-12), color=col, ls=":", lw=1.5, label=lbl.replace("early", "late ($l2{+}l3$)"))
    ax.set_xlabel("$1 + z$")
    ax.set_ylabel("$\\mathcal{R}(z)\\;[\\mathrm{Gpc}^{-3}\\,\\mathrm{yr}^{-1}]$")
    ax.set_ylim(1e-6, 1e10)
    ax.set_title("(a) Channel-Resolved $\\mathcal{R}(z)$ ($M_{c,N}=20\\,M_\\odot,\\,\\sigma=0.6,\\,f_i=10^{-4}$)", fontweight="bold")
    ax.legend(fontsize=6.6, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    ax = axes[1]
    gl_x, gl_w = np.polynomial.legendre.leggauss(128)
    xs = np.geomspace(0.2, 4.5, 60)
    for sg, col in [(0.3, "#1f77b4"), (0.6, "#d62728"), (1.0, "#2ca02c"), (1.5, "#9467bd")]:
        mm = math.exp(0.5 * sg**2)
        vals = []
        for xv in xs:
            mp = xv * mm
            uhi = math.log(mp); ulo = -10.0 * sg
            half = 0.5 * (uhi - ulo); mid = 0.5 * (uhi + ulo)
            uq = mid + half * gl_x
            wq = half * gl_w * np.exp(-0.5 * (uq / sg)**2) / (math.sqrt(2.0 * math.pi) * sg)
            mq = np.exp(uq)
            vals.append(float(np.sum(wq * (2.0 * F3_kernel(mq, mp, mp, mm) + F3_kernel(mp, mp, mq, mm)))))
        ax.loglog(xs, vals, color=col, lw=1.9, label=f"Exact $\\bar{{\\mathcal{{F}}}}(m,m)$, $\\sigma={sg}$")
    # Compare old P(m3<m) proxy for sigma=0.6
    mm06 = math.exp(0.5 * 0.6**2)
    p_proxy = 0.5 * (1.0 + special.erf(np.log(xs * mm06) / (math.sqrt(2.0) * 0.6)))
    ax.loglog(xs, p_proxy, "k--", lw=1.5, label="Old $P(m_3 < m)$ proxy ($\\sigma=0.6$)")
    ax.axhline(1.0, color="gray", ls=":", lw=1.2, label="Monochromatic ($\\bar{\\mathcal{F}}=1$)")
    ax.set_xlabel("Equal-mass pair ratio $M / (2\\langle m\\rangle_N)$")
    ax.set_ylabel("Mass-composition factor $\\bar{\\mathcal{F}}(m, m)$")
    ax.set_title("(b) Exact $\\bar{\\mathcal{F}}(m,m)$ (arXiv:2404.08416 Eqs. 75 & 80)", fontweight="bold")
    ax.set_ylim(1e-4, 5e3)
    ax.legend(fontsize=7.1, frameon=True, loc="lower right")
    ax.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIGS / "Fbar_and_Rz_channels.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
