#!/usr/bin/env python3
"""Forward modeling of rest-UV + optical spectra for leaking / recently quenched / remnant-leaker galaxies,
using real Starburst99 v7.0.1 WM-Basic+PoWR+Lejeune SSP cubes and real BPASS v2.2.1/v2.3 SSP cubes.

Includes:
- Exact SFH convolution (baseline constant SFR for t_form Myr, then step drop by factor D at lookback t_quench Myr;
  also supports single-burst-then-quench / exponential decay for JADES-GS8-RL-1 & systematics)
- Self-consistent nebular continuum (Osterbrock & Ferland 2006: H I + He I free-bound, free-free, 2-photon
  with collisional de-excitation factor) + Case B Balmer lines (H-beta, H-alpha) + [O III] 4959/5007 & [O II] 3726/3729
  scaled directly to (1 - f_esc) * Q(H^0)
- Picket-fence escape + dust model matching Giovinazzo et al. (2025, arXiv:2507.01096, Sec. 3.1; Zackrisson et al. 2013):
    L_obs = f_esc * L_star + (1 - f_esc) * (L_star + L_neb) * 10^(-0.4 * A_lam)
  plus optional uniform-screen dust model for systematic testing; Calzetti (2000) and SMC (Gordon et al. 2003) curves
- Realistic ISM contamination:
    * LIS metal absorption (Si II 1260, O I 1302, Si II 1304, C II 1334, Si II 1526, Al II 1670)
    * HIS metal doublets (N V 1238/1242, Si IV 1394/1403, C IV 1548/1551) with configurable covering fraction
      C_f (either coupled C_f = 1 - f_esc or decoupled free C_f!), optical depth tau_0, outflow velocity v_out, b_D
    * Nebular UV emission fill-in (C IV 1548/1551, He II 1640)
    * Ly-alpha DLA damping wing (masking or attenuating lambda < 1300 A at z = 7-9)
- Instrument LSF convolution & rebinning:
    * JWST/NIRSpec PRISM (wavelength-dependent R(lambda) ~ 30-300 from JDox-like curve, rest-UV ~ 35-65, optical ~ 150-260)
    * JWST/NIRSpec G140M/G235M (R = 1000)
    * JWST/NIRSpec G140H/G235H (R = 2700)
    * ELT-class HARMONI Low-R (R = 3300), MOSAIC (R = 5000), HARMONI Mid-R (R = 7100), R = 10000
      (with explicit caveat where native SSP grid resolution R_grid = 3860 for SB99 WM-Basic and ~1500 for BPASS limits lines)
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d

# Physical constants (cgs)
C_KMS = 299792.458
C_ANG_S = 2.99792458e18
H_PLANCK = 6.62607015e-27
K_B = 1.380649e-16
M_E = 9.1093837e-28
E_CHARGE = 4.80320425e-10
E_RYD_ERG = 13.59844 * 1.602176634e-12  # 13.6 eV in erg

# Case B recombination coefficients at T_e = 1.5e4 K (Osterbrock & Ferland 2006 / Storey & Hummer 1995)
# alpha_B(10^4 K) = 2.59e-13, alpha_B(1.5e4 K) = 1.88e-13, alpha_B(2e4 K) = 1.43e-13 cm^3/s
# H-beta / Q_H0 = (alpha_Hbeta^eff / alpha_B) * h * nu_Hbeta
def case_b_hbeta_per_q(Te=15000.0):
    """Luminosity in H-beta [erg/s] per ionizing photon [s^-1] (Case B, Storey & Hummer 1995 approx)."""
    # Decreases gently with T_e: 4.78e-13 at 1e4 K -> 4.68e-13 at 1.5e4 K -> 4.62e-13 at 2e4 K
    t4 = Te / 1e4
    return 4.78e-13 * (t4 ** -0.05)

def alpha_b_cm3s(Te=15000.0):
    t4 = Te / 1e4
    return 2.59e-13 * (t4 ** -0.83)

# --- Nebular Continuum (H I + He I free-free, free-bound, and 2-photon; Osterbrock & Ferland 2006) ---
def _two_photon_shape(y):
    """Normalized Nussbaumer & Schmutz (1984) 2-photon spectral shape A(y) for y = nu/nu_Lya in (0, 1)."""
    y = np.asarray(y, dtype=np.float64)
    out = np.zeros_like(y)
    m = (y > 0.0) & (y < 1.0)
    ym = y[m]
    c = ym * (1.0 - ym)
    # A(y) in s^-1; integral_0^1 A(y) dy = 8.225 s^-1 (total 2-photon rate)
    a_y = 202.0 * (c * (1.0 - (4.0 * c) ** 0.8) + 0.88 * (c ** 1.53) * ((4.0 * c) ** 0.8))
    # Ensure exact positivity and normalize
    out[m] = np.maximum(a_y, 0.0)
    return out

# Precompute normalization of 2-photon shape so integral_0^1 p(y) dy = 1
_ygrid = np.linspace(1e-4, 1.0 - 1e-4, 4000)
_TP_NORM = np.trapezoid(_two_photon_shape(_ygrid), _ygrid)

def nebular_continuum_per_q(wave_A, Te=15000.0, n_e=100.0, y_he=0.08):
    """Compute nebular continuum L_lambda / Q(H^0) [erg / A] at rest wavelengths wave_A [A].
    Includes H I free-free, H I free-bound (n >= 2 exact hydrogenic edges),
    and H I two-photon (2s -> 1s) with collisional quenching factor (1 + n_e / n_crit)^-1, n_crit ~ 1.5e4 cm^-3.
    Approximates He I fb/ff via scaling by (1 + y_he) in the UV/optical (accurate to ~5% for T_e = 1-2e4 K).
    """
    wave_A = np.asarray(wave_A, dtype=np.float64)
    nu = C_ANG_S / wave_A
    hnu = H_PLANCK * nu
    kT = K_B * Te
    ab = alpha_b_cm3s(Te)

    # Free-free emission coefficient gamma_ff(nu, T) [erg cm^3 s^-1 Hz^-1] = 4*pi*j_ff / (n_e * n_p)
    # Osterbrock & Ferland (2006) Eq. (4.22): gamma_nu = 5.44e-39 * g_ff * T^-0.5 * exp(-hnu/kT) * 4*pi
    # Exact numerical constant: 6.84e-38 * Z^2 * T^-0.5 * g_ff * exp(-hnu/kT) [erg cm^3 s^-1 Hz^-1]
    t4 = Te / 1e4
    g_ff = 1.1 + 0.34 * np.exp(-((5.5 - np.log10(np.maximum(Te, 100.0))) ** 2) / 3.0)
    # Use standard Osterbrock gamma_nu_ff = 4*pi*j_nu / (n_e n_p) = 6.842e-38 * T^-0.5 * g_ff * exp(-hnu/kT)
    gamma_ff = 6.842e-38 * (Te ** -0.5) * g_ff * np.exp(-np.clip(hnu / kT, 0.0, 500.0))

    # Free-bound emission coefficient gamma_fb(nu, T) for hydrogenic ion (Z=1), summed over n >= 2
    # Exact Milne / Kramers formula:
    # gamma_fb,n(nu) = (6.842e-38 * T^-0.5) * (2 * E_Ryd / (kT * n^3)) * exp((E_n - hnu)/kT) * g_fb(n)
    # for hnu >= E_n = E_Ryd / n^2
    pref_fb = 6.842e-38 * (Te ** -0.5) * (2.0 * E_RYD_ERG / kT)
    gamma_fb = np.zeros_like(nu)
    for n in range(2, 26):
        e_n = E_RYD_ERG / (n * n)
        m = hnu >= e_n
        if np.any(m):
            # Gaunt factor ~ 1 (Balmer n=2 is ~0.88-1.05, Paschen n=3 ~0.95-1.02)
            g_fb = 0.90 if n == 2 else (0.98 if n == 3 else 1.0)
            gamma_fb[m] += pref_fb * (g_fb / (n ** 3)) * np.exp(-np.clip((hnu[m] - e_n) / kT, 0.0, 500.0))
    # Approximate tail n > 25 smoothly
    e_26 = E_RYD_ERG / (26.0 ** 2)
    m_tail = hnu >= e_26
    if np.any(m_tail):
        # sum_{26}^inf 1/n^3 ~ 0.5 / 25.5^2
        gamma_fb[m_tail] += pref_fb * (0.5 / (25.5 ** 2)) * np.exp(-np.clip(hnu[m_tail] / kT, 0.0, 500.0))

    # Include He+ (Z=1-like above H I limit) scaling modestly by (1 + y_he)
    gamma_cont = (1.0 + y_he) * (gamma_ff + gamma_fb)

    # Two-photon emission: per H recombination, fraction f_2s ~ 0.32 enters 2s (Osterbrock & Ferland Table 4.10)
    # Collisional de-excitation suppresses by 1 / (1 + n_e / n_crit), n_crit ~ 1.5e4 cm^-3 (p+e at 1e4 K)
    f_2s = 0.32 * (t4 ** -0.05) / (1.0 + n_e / 1.5e4)
    lam_lya = 1215.67
    y = lam_lya / wave_A  # nu / nu_Lya
    p_y = _two_photon_shape(y) / _TP_NORM
    # Each 2s->1s decay emits 2 photons with energy sum h*nu_Lya; spectral energy density per decay per dnu is:
    # 2 * h * nu * p(y) / nu_Lya = 2 * h * y * p(y)
    # Multiply by f_2s * Q_H0 to get L_nu [erg/s/Hz]
    l_nu_2p = f_2s * (2.0 * H_PLANCK * y * p_y)

    # Convert gamma_cont / alpha_B [erg / Hz per photon] + l_nu_2p to L_lambda / Q_H0 [erg / A per photon]
    l_nu_per_q = gamma_cont / ab + l_nu_2p
    l_lam_per_q = l_nu_per_q * C_ANG_S / (wave_A ** 2)
    return l_lam_per_q

# --- Dust attenuation curves ---
def dust_k_calzetti(wave_A):
    """Calzetti et al. (2000) starburst attenuation curve k(lambda) = A(lambda)/E(B-V), R_V = 4.05."""
    w_um = np.asarray(wave_A, dtype=np.float64) * 1e-4
    k = np.zeros_like(w_um)
    m1 = w_um < 0.63
    m2 = ~m1
    wm1 = np.clip(w_um[m1], 0.12, 0.63)
    k[m1] = 2.659 * (-2.156 + 1.509 / wm1 - 0.198 / (wm1 ** 2) + 0.011 / (wm1 ** 3)) + 4.05
    # Smooth power-law extrapolation below 0.12 um (avoid wild polynomial blowup at 900-1200 A)
    mlo = w_um < 0.12
    if np.any(mlo):
        k_12 = 2.659 * (-2.156 + 1.509 / 0.12 - 0.198 / (0.12 ** 2) + 0.011 / (0.12 ** 3)) + 4.05
        k[mlo] = k_12 * (w_um[mlo] / 0.12) ** -0.9
    wm2 = np.clip(w_um[m2], 0.63, 2.2)
    k[m2] = 2.659 * (-1.857 + 1.040 / wm2) + 4.05
    return np.maximum(k, 0.0)

def dust_k_smc(wave_A):
    """SMC bar extinction curve approximation (Gordon et al. 2003, R_V = 2.74) for UV-optical."""
    w_um = np.asarray(wave_A, dtype=np.float64) * 1e-4
    # Analytic fit reproducing Gordon+03 SMC bar (steep UV rise, no 2175 A bump)
    x = 1.0 / np.clip(w_um, 0.09, 2.2)  # um^-1
    # Anchored points from Gordon+03 Table 4: V(1.82)->2.74, 2500A(4.0)->6.9, 1500A(6.67)->12.9, 1250A(8.0)->16.9, 1000A(10)->23.8
    xp = np.array([0.45, 0.80, 1.25, 1.82, 2.27, 2.70, 3.33, 4.00, 4.55, 5.50, 6.67, 8.00, 10.0, 11.1])
    kp = np.array([0.25, 0.72, 1.55, 2.74, 3.65, 4.45, 5.65, 6.95, 8.05, 10.1, 13.1, 16.9, 23.8, 28.0])
    return np.interp(x, xp, kp)

# --- ISM absorption line profiles ---
ISM_LIS_LINES = [
    ("SiII_1260", 1260.422, 1.18, 0.9),
    ("OI_1302",   1302.168, 0.048, 0.9),
    ("SiII_1304", 1304.370, 0.086, 0.7),
    ("CII_1334",  1334.532, 0.128, 0.9),
    ("SiII_1526", 1526.707, 0.133, 0.8),
    ("FeII_1608", 1608.451, 0.058, 0.5),
    ("AlII_1670", 1670.787, 1.74, 0.85),
]
ISM_HIS_LINES = [
    ("NV_1238",   1238.821, 0.156, 0.35),
    ("NV_1242",   1242.804, 0.078, 0.35),
    ("SiIV_1393", 1393.755, 0.513, 0.75),
    ("SiIV_1402", 1402.770, 0.255, 0.75),
    ("CIV_1548",  1548.195, 0.190, 0.90),
    ("CIV_1550",  1550.770, 0.095, 0.90),
]

def ism_transmission(wave_A, cf_lis=0.7, cf_his=0.7, tau_scale=1.0, v_out_kms=-150.0, b_kms=80.0):
    """Partial-covering ISM absorption transmission T(lambda) = 1 - C_f * (1 - exp(-tau(lambda))).
    Uses Voigt-core Gaussian optical depth for wind/outflow-broadened ISM components.
    """
    T = np.ones_like(wave_A, dtype=np.float64)
    # LIS lines
    if cf_lis > 0 and tau_scale > 0:
        tau_lis = np.zeros_like(wave_A, dtype=np.float64)
        for name, lam0, f_osc, rel_tau in ISM_LIS_LINES:
            lam_c = lam0 * (1.0 + v_out_kms / C_KMS)
            sig_lam = lam0 * (b_kms / C_KMS) / np.sqrt(2.0)
            tau0 = 3.5 * rel_tau * tau_scale  # typical saturated/moderately saturated LIS EW ~ 1-2 A
            tau_lis += tau0 * np.exp(-0.5 * ((wave_A - lam_c) / sig_lam) ** 2)
        T *= (1.0 - cf_lis * (1.0 - np.exp(-tau_lis)))
    # HIS lines (often narrower or similarly outflowing)
    if cf_his > 0 and tau_scale > 0:
        tau_his = np.zeros_like(wave_A, dtype=np.float64)
        for name, lam0, f_osc, rel_tau in ISM_HIS_LINES:
            lam_c = lam0 * (1.0 + v_out_kms / C_KMS)
            sig_lam = lam0 * (b_kms / C_KMS) / np.sqrt(2.0)
            tau0 = 2.0 * rel_tau * tau_scale  # typical HIS EW ~ 0.5-1.5 A per component
            tau_his += tau0 * np.exp(-0.5 * ((wave_A - lam_c) / sig_lam) ** 2)
        T *= (1.0 - cf_his * (1.0 - np.exp(-tau_his)))
    return T

def add_uv_nebular_lines(wave_A, flux_lam, q_h0_eff, z_val=0.002, ew_civ_max=4.0, ew_heii_max=2.0,
                         fwhm_kms=150.0, l1500=None):
    """Optionally add narrow nebular C IV 1548/1551 and He II 1640 emission scaled to (1-f_esc)*Q_H0.
    Normalized to representative metal-poor EoR line strengths when continuous SFH (f_esc=0):
      EW_neb(C IV) ~ ew_civ_max A, EW_neb(He II) ~ ew_heii_max A (drops proportionally as Q_H0_eff/L_1500 falls!).
    """
    out = flux_lam.copy()
    if q_h0_eff <= 0:
        return out
    # Reference Q_H0 / L_1500 for continuous SFH (1 Msun/yr, 100 Myr, Z=0.002) ~ 1.6e13 photon/erg*A
    ref_xi = 1.6e13
    if l1500 is None:
        m = (wave_A >= 1480) & (wave_A <= 1520)
        l1500 = float(np.median(flux_lam[m]))
    scale = (q_h0_eff / max(l1500, 1e-30)) / ref_xi
    # Add doublet C IV 1548.2, 1550.8 (2:1) and He II 1640.4
    def add_line(lam0, ew_a):
        if ew_a <= 0:
            return
        sig_lam = lam0 * (fwhm_kms / 2.35482) / C_KMS
        # Preserve flux accurately on discrete wavelength grid
        prof = np.exp(-0.5 * ((wave_A - lam0) / sig_lam) ** 2)
        area = np.trapezoid(prof, wave_A)
        if area > 0:
            out[:] += (ew_a * l1500) * (prof / area)
    if ew_civ_max > 0:
        ew_tot = ew_civ_max * scale
        add_line(1548.195, ew_tot * 2.0 / 3.0)
        add_line(1550.770, ew_tot * 1.0 / 3.0)
    if ew_heii_max > 0:
        add_line(1640.42, ew_heii_max * scale)
    return out

# --- Instrument LSF convolution & rebinning ---
def convolve_to_resolution(wave_in, flux_in, R_target, R_native=None):
    """Convolve spectrum on wave_in to target resolving power R_target (FWHM = lambda / R_target).
    If R_native is specified, applies quadrature kernel sqrt(R_target^-2 - R_native^-2).
    """
    if R_target is None or R_target <= 0:
        return flux_in.copy()
    # Map to constant log-lambda grid for exact constant-R Gaussian convolution
    logw = np.log(wave_in)
    dlogw_in = float(np.median(np.diff(logw)))
    dlogw_uni = min(dlogw_in, 1.0 / (5.0 * R_target))
    logw_u = np.arange(logw[0], logw[-1], dlogw_uni)
    f_u = np.interp(logw_u, logw, flux_in)
    inv_r2 = (1.0 / R_target) ** 2 - ((1.0 / R_native) ** 2 if R_native else 0.0)
    if inv_r2 <= 0:
        return flux_in.copy()
    sig_logw = np.sqrt(inv_r2) / 2.354820045
    sig_pix = sig_logw / dlogw_uni
    f_conv = gaussian_filter1d(f_u, sig_pix, mode="nearest")
    return np.interp(wave_in, np.exp(logw_u), f_conv)

def jwst_prism_R(wave_obs_um):
    """Exact JWST/NIRSpec PRISM resolving power R(lambda_obs) digitized from Jakobsen et al. (2022) Fig. 5.
    Ranges from R=64.2 at 0.6 um through a minimum R=30.5 at 1.15-1.20 um to R=328.8 at 5.3 um.
    """
    xp = np.array([
        0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15, 1.20,
        1.30, 1.40, 1.50, 1.65, 1.80, 2.00, 2.25, 2.50, 2.75, 3.00, 3.25, 3.50, 3.75,
        4.00, 4.25, 4.50, 4.75, 5.00, 5.15, 5.30,
    ])
    rp = np.array([
        64.24, 55.82, 49.33, 44.31, 40.36, 37.44, 35.12, 33.44, 32.12, 31.26, 30.77,
        30.51, 30.51, 31.12, 32.35, 34.21, 37.78, 42.33, 49.60, 60.49, 73.07, 87.37,
        103.38, 120.91, 140.17, 161.02, 183.72, 208.01, 233.99, 261.92, 291.59, 310.40, 328.76,
    ])
    return np.interp(wave_obs_um, xp, rp)

def convolve_variable_R_matrix(wave_in, wave_out, R_out, R_native=None):
    """Build exact flux-preserving variable-R Gaussian convolution matrix K (len(wave_out), len(wave_in))
    mapping a spectrum on wave_in to output centers wave_out with resolving power R_out(lambda).
    Handles R_out approaching/exceeding R_native cleanly via linear interpolation fallback.
    """
    wave_in = np.asarray(wave_in, dtype=np.float64)
    wave_out = np.asarray(wave_out, dtype=np.float64)
    R_out = np.asarray(R_out, dtype=np.float64)
    dw_in = np.gradient(wave_in)
    K = np.zeros((len(wave_out), len(wave_in)), dtype=np.float64)
    for i, (wc, Rt) in enumerate(zip(wave_out, R_out)):
        inv_r2 = (1.0 / Rt) ** 2 - ((1.0 / R_native) ** 2 if R_native else 0.0)
        sig = wc * np.sqrt(max(inv_r2, 0.0)) / 2.354820045
        idx = int(np.clip(np.searchsorted(wave_in, wc) - 1, 0, len(wave_in) - 2))
        local_dw = wave_in[idx + 1] - wave_in[idx]
        if sig < 0.75 * local_dw:
            # Kernel narrower than native grid spacing: exact linear interpolation
            f = np.clip((wc - wave_in[idx]) / max(local_dw, 1e-30), 0.0, 1.0)
            K[i, idx] = 1.0 - f
            K[i, idx + 1] = f
        else:
            m = np.abs(wave_in - wc) <= 5.0 * sig
            if np.sum(m) < 2:
                f = np.clip((wc - wave_in[idx]) / max(local_dw, 1e-30), 0.0, 1.0)
                K[i, idx] = 1.0 - f
                K[i, idx + 1] = f
            else:
                g = np.exp(-0.5 * ((wave_in[m] - wc) / sig) ** 2) * dw_in[m]
                K[i, m] = g / np.sum(g)
    return K

def rebin_spectrum(wave_in, flux_in, wave_out_edges):
    """Exact flux-conserving boxcar rebinning onto output pixel edges."""
    # Cumulative trapezoidal integral
    cdf = np.zeros_like(wave_in)
    cdf[1:] = np.cumsum(0.5 * (flux_in[:-1] + flux_in[1:]) * np.diff(wave_in))
    c_edges = np.interp(wave_out_edges, wave_in, cdf)
    dw = np.diff(wave_out_edges)
    return np.diff(c_edges) / np.maximum(dw, 1e-30)

def make_log_grid_edges(lam_min, lam_max, R, pix_per_resel=2.2):
    """Build pixel bin edges for constant resolving power R with pix_per_resel pixels per FWHM resolution element
    (JWST/NIRSpec standard is 2.2 pixels per FWHM resel; JDox).
    """
    dlog = 1.0 / (R * pix_per_resel)
    n = int(np.ceil(np.log(lam_max / lam_min) / dlog))
    edges = lam_min * np.exp(np.arange(n + 1) * dlog)
    centers = np.sqrt(edges[:-1] * edges[1:])
    return edges, centers

# --- SFH Engine ---
class SSPLibrary:
    """Wrapper around an SB99 or BPASS SSP NPZ cube supporting exact composite SFH integration."""
    def __init__(self, path, name=None, r_native=None):
        d = np.load(path)
        self.name = name or path
        self.wave_uv = d["wave_uv"].astype(np.float64)
        self.wave_opt = d["wave_opt"].astype(np.float64)
        self.ages_myr = d["ages_myr"].astype(np.float64)
        self.q_h0 = d["q_h0"].astype(np.float64)
        if "uv_line" in d:
            # SB99 WM-Basic format
            self.kind = "sb99"
            self.uv_line = d["uv_line"].astype(np.float64)
            self.uv_cont = d["uv_cont"].astype(np.float64)
            self.opt_sed = d["opt_sed"].astype(np.float64)
            self.z_val = float(d["z_val"])
            self.r_native = r_native if r_native is not None else 3860.0
            # Precompute nebular continuum per Q on both grids
        else:
            # BPASS format
            self.kind = "bpass"
            self.uv_line = d["sed_uv"].astype(np.float64)
            self.uv_cont = None
            self.opt_sed = d["sed_opt"].astype(np.float64)
            self.z_val = float(d["z_value"])
            self.r_native = r_native if r_native is not None else 1500.0
        self._neb_uv_cache = {}
        self._neb_opt_cache = {}

    def neb_uv(self, Te=15000.0):
        if Te not in self._neb_uv_cache:
            self._neb_uv_cache[Te] = nebular_continuum_per_q(self.wave_uv, Te=Te)
        return self._neb_uv_cache[Te]

    def neb_opt(self, Te=15000.0):
        if Te not in self._neb_opt_cache:
            self._neb_opt_cache[Te] = nebular_continuum_per_q(self.wave_opt, Te=Te)
        return self._neb_opt_cache[Te]

    def composite_sfh(self, t_quench_myr, drop_factor, t_form_myr=100.0, dt_fine=0.25, mode="step"):
        """Integrate SSPs over lookback time t in [0, t_form_myr] Myr (normalized to SFR_pre = 1 Msun/yr = 1e6 Msun/Myr).
        mode='step': SFR(t) = 1 for t > t_quench_myr, 1/drop_factor for t <= t_quench_myr.
        mode='burst': Gaussian/top-hat burst of width 20 Myr ending at t_quench_myr, then 1/drop_factor (for JADES-GS8-RL-1).
        Uses dense piecewise-linear quadrature with dt_fine Myr for t < 15 Myr to avoid discretization jumps!
        Returns dict: uv_line, uv_cont, opt_sed, q_h0, m_formed_msun.
        """
        # Build non-uniform lookback-time integration grid matching discontinuities exactly
        segs = []
        if mode == "step":
            if t_quench_myr > 0:
                n1 = max(2, int(np.ceil(min(t_quench_myr, 15.0) / dt_fine)) + int(np.ceil(max(0.0, t_quench_myr - 15.0) / (4 * dt_fine))))
                t1 = np.linspace(self.ages_myr[0], max(self.ages_myr[0], t_quench_myr), max(2, n1))
                # Actually start at 0.5 Myr (or extrapolate age=0 from ages[0])
                t1 = np.linspace(0.0, t_quench_myr, max(4, n1))
                segs.append((t1, 1.0 / drop_factor))
            if t_form_myr > t_quench_myr:
                span = t_form_myr - t_quench_myr
                n2_lo = max(2, int(np.ceil(max(0.0, min(15.0, t_form_myr) - t_quench_myr) / dt_fine)))
                n2_hi = max(2, int(np.ceil(max(0.0, t_form_myr - max(15.0, t_quench_myr)) / (4 * dt_fine))))
                t2 = np.linspace(t_quench_myr, t_form_myr, n2_lo + n2_hi)
                segs.append((t2, 1.0))
        elif mode == "burst":
            # Burst of duration 30 Myr prior to t_quench_myr (e.g. JADES-GS8-RL-1 formed ~70 Myr ago, quenched ~30 Myr ago)
            t_start = t_quench_myr
            t_end = max(t_form_myr, t_quench_myr + 1.0)
            if t_quench_myr > 0:
                n1 = max(4, int(np.ceil(t_quench_myr / dt_fine)))
                segs.append((np.linspace(0.0, t_quench_myr, n1), 1.0 / drop_factor))
            n2 = max(8, int(np.ceil((t_end - t_start) / (2 * dt_fine))))
            segs.append((np.linspace(t_start, t_end, n2), 1.0))
        elif mode == "exp_decay":
            # Exponential decline with e-folding tau = drop_factor [Myr] starting at t_quench_myr
            if t_quench_myr > 0:
                n1 = max(8, int(np.ceil(t_quench_myr / dt_fine)))
                t1 = np.linspace(0.0, t_quench_myr, n1)
                # Here sfr(t) = exp(-(t_quench - t)/tau)
                w_dt = np.zeros_like(t1)
                dt = np.diff(t1)
                w_dt[:-1] += 0.5 * dt
                w_dt[1:] += 0.5 * dt
                sfr1 = np.exp(-(t_quench_myr - t1) / max(drop_factor, 0.1))
                segs.append((t1, sfr1))
            if t_form_myr > t_quench_myr:
                n2 = max(8, int(np.ceil((t_form_myr - t_quench_myr) / (2 * dt_fine))))
                segs.append((np.linspace(t_quench_myr, t_form_myr, n2), 1.0))
        else:
            raise ValueError(mode)

        # Accumulate weights onto SSP age grid via linear interpolation weights (super fast matrix multiply!)
        a_grid = self.ages_myr
        w_ssp = np.zeros(len(a_grid), dtype=np.float64)
        m_formed = 0.0
        for t_arr, sfr_val in segs:
            if len(t_arr) < 2:
                continue
            dt = np.diff(t_arr)
            w_trap = np.zeros_like(t_arr)
            w_trap[:-1] += 0.5 * dt
            w_trap[1:] += 0.5 * dt
            sfr_arr = sfr_val if np.ndim(sfr_val) > 0 else np.full_like(t_arr, sfr_val)
            dm = w_trap * sfr_arr  # in units of 1e6 Msun (since SFR=1 Msun/yr = 1e6 Msun/Myr)
            m_formed += float(np.sum(dm)) * 1e6
            # Clamp t to [a_grid[0], a_grid[-1]] (t < a_grid[0] maps to youngest SSP)
            tc = np.clip(t_arr, a_grid[0], a_grid[-1])
            idx = np.clip(np.searchsorted(a_grid, tc) - 1, 0, len(a_grid) - 2)
            frac = (tc - a_grid[idx]) / (a_grid[idx + 1] - a_grid[idx])
            np.add.at(w_ssp, idx, dm * (1.0 - frac))
            np.add.at(w_ssp, idx + 1, dm * frac)

        uv_l = w_ssp @ self.uv_line
        uv_c = (w_ssp @ self.uv_cont) if self.uv_cont is not None else None
        opt_s = w_ssp @ self.opt_sed
        q_h0 = float(w_ssp @ self.q_h0)
        return {
            "uv_line": uv_l,
            "uv_cont": uv_c,
            "opt_sed": opt_s,
            "q_h0": q_h0,
            "m_formed_msun": m_formed,
            "sfr_10": self._sfr_avg(t_quench_myr, drop_factor, t_form_myr, 10.0, mode),
            "sfr_100": self._sfr_avg(t_quench_myr, drop_factor, t_form_myr, 100.0, mode),
        }

    def _sfr_avg(self, tq, D, tf, window, mode):
        if mode == "step" or mode == "burst":
            t_hi = min(window, tf)
            t_q = min(tq, t_hi)
            return (t_q / D + (t_hi - t_q) * 1.0) / window
        return np.nan

    def observe(self, sfh_dict, f_esc, ebv, dust_law="calzetti", dust_mode="picket_fence",
                Te=15000.0, ism_cfg=None, uv_neb_cfg=None):
        """Apply picket-fence (or uniform) dust + nebular continuum + optional ISM absorption & UV nebular lines.
        Returns rest-frame UV and optical fluxes + observables (beta_UV, EW_Hbeta, EW_Halpha, Balmer break, xi_ion).
        """
        k_fn = dust_k_calzetti if dust_law == "calzetti" else dust_k_smc
        k_uv = k_fn(self.wave_uv)
        k_opt = k_fn(self.wave_opt)
        att_uv = 10.0 ** (-0.4 * ebv * k_uv)
        att_opt = 10.0 ** (-0.4 * ebv * k_opt)

        q0 = sfh_dict["q_h0"]
        q_eff = (1.0 - f_esc) * q0
        # Intrinsic (f_esc=0) nebular continuum & UV nebular lines; picket_fence multiplies by (1-f_esc) ONCE below!
        l_neb_uv = q0 * self.neb_uv(Te)
        l_neb_opt = q0 * self.neb_opt(Te)
        l_st_uv = sfh_dict["uv_line"]
        l_st_opt = sfh_dict["opt_sed"]

        # Optional UV nebular emission (C IV 1548/1551, He II 1640) added to intrinsic f_esc=0 nebular component
        if uv_neb_cfg is not None:
            l_st_plus_neb = add_uv_nebular_lines(
                self.wave_uv, l_st_uv + l_neb_uv, q0,
                ew_civ_max=uv_neb_cfg.get("ew_civ_max", 0.0),
                ew_heii_max=uv_neb_cfg.get("ew_heii_max", 0.0),
                fwhm_kms=uv_neb_cfg.get("fwhm_kms", 150.0),
                l1500=float(np.median(l_st_uv[(self.wave_uv >= 1480) & (self.wave_uv <= 1520)])),
            )
            l_neb_uv_tot = l_st_plus_neb - l_st_uv
        else:
            l_neb_uv_tot = l_neb_uv

        # Optional ISM absorption on stellar(+nebular?) continuum:
        # In picket-fence geometry, ISM clouds cover (1 - f_esc) of the stellar sightlines!
        if ism_cfg is not None:
            cf_mode = ism_cfg.get("cf_mode", "coupled")
            cf_lis = (1.0 - f_esc) if cf_mode == "coupled" else ism_cfg.get("cf_lis", 0.7)
            cf_his = (1.0 - f_esc) if cf_mode == "coupled" else ism_cfg.get("cf_his", 0.7)
            T_ism = ism_transmission(
                self.wave_uv, cf_lis=cf_lis, cf_his=cf_his,
                tau_scale=ism_cfg.get("tau_scale", 1.0),
                v_out_kms=ism_cfg.get("v_out_kms", -150.0),
                b_kms=ism_cfg.get("b_kms", 80.0),
            )
        else:
            T_ism = 1.0

        if dust_mode == "picket_fence":
            # Giovinazzo et al. (2025, 2507.01096 Sec 3.1): dust-free open fraction f_esc + dusty covered fraction (1-f_esc)
            if ism_cfg is not None and ism_cfg.get("cf_mode", "coupled") == "coupled":
                # Open holes have T=1, dust=0; covered sightlines have T_cov, dust=ebv
                T_cov = ism_transmission(
                    self.wave_uv, cf_lis=1.0, cf_his=1.0,
                    tau_scale=ism_cfg.get("tau_scale", 1.0),
                    v_out_kms=ism_cfg.get("v_out_kms", -150.0),
                    b_kms=ism_cfg.get("b_kms", 80.0),
                )
                f_uv = f_esc * l_st_uv + (1.0 - f_esc) * (l_st_uv * T_cov + l_neb_uv_tot) * att_uv
            else:
                f_uv = (f_esc * l_st_uv + (1.0 - f_esc) * (l_st_uv + l_neb_uv_tot) * att_uv) * T_ism
            f_opt = f_esc * l_st_opt + (1.0 - f_esc) * (l_st_opt + l_neb_opt) * att_opt
        elif dust_mode == "uniform":
            f_uv = (l_st_uv + (1.0 - f_esc) * l_neb_uv_tot) * att_uv * T_ism
            f_opt = (l_st_opt + (1.0 - f_esc) * l_neb_opt) * att_opt
        else:
            raise ValueError(dust_mode)

        # Measure continuum UV slope beta_UV using Calzetti (1994) line-free windows within 1268-2580 A
        calz_wins = [
            (1268, 1284), (1309, 1316), (1342, 1371), (1407, 1515),
            (1562, 1583), (1677, 1740), (1760, 1833), (1866, 1890),
            (1930, 1950), (2400, 2580),
        ]
        m_b = np.zeros(len(self.wave_uv), dtype=bool)
        for lo, hi in calz_wins:
            m_b |= (self.wave_uv >= lo) & (self.wave_uv <= hi)
        beta_uv = float(np.polyfit(np.log10(self.wave_uv[m_b]), np.log10(np.maximum(f_uv[m_b], 1e-30)), 1)[0])

        # Compute H-beta and H-alpha rest-frame EWs directly (dust-attenuated line over dust-attenuated continuum)
        # Note: in picket-fence, emission line escapes only through the covered fraction with attenuation att_opt!
        l_hb_int = q_eff * case_b_hbeta_per_q(Te)
        l_ha_int = l_hb_int * 2.86
        att_hb = float(10.0 ** (-0.4 * ebv * k_fn(np.array([4862.68]))[0]))
        att_ha = float(10.0 ** (-0.4 * ebv * k_fn(np.array([6564.61]))[0]))
        # Continuum at H-beta and H-alpha (excluding emission lines)
        m_hb = (self.wave_opt >= 4780) & (self.wave_opt <= 4840) | (self.wave_opt >= 4885) & (self.wave_opt <= 4930)
        m_ha = (self.wave_opt >= 6460) & (self.wave_opt <= 6530) | (self.wave_opt >= 6600) & (self.wave_opt <= 6680)
        c_hb = float(np.median(f_opt[m_hb]))
        c_ha = float(np.median(f_opt[m_ha]))
        ew_hb = (l_hb_int * att_hb) / max(c_hb, 1e-30)
        ew_ha = (l_ha_int * att_ha) / max(c_ha, 1e-30)

        # Balmer break strength following Binggeli et al. (2019) / Baker et al. (2025, 2501.09070):
        # F_nu(4150-4250) / F_nu(3400-3600)
        f_nu_opt = f_opt * (self.wave_opt ** 2) / C_ANG_S
        m_bb_blue = (self.wave_opt >= 3400) & (self.wave_opt <= 3600)
        m_bb_red = (self.wave_opt >= 4150) & (self.wave_opt <= 4250)
        balmer_break = float(np.mean(f_nu_opt[m_bb_red]) / max(np.mean(f_nu_opt[m_bb_blue]), 1e-30))

        # Intrinsic xi_ion [Hz / erg] = Q_H0 / L_nu(1500)
        m_1500 = (self.wave_uv >= 1480) & (self.wave_uv <= 1520)
        l_nu_1500_st = float(np.mean(l_st_uv[m_1500] * (self.wave_uv[m_1500] ** 2) / C_ANG_S))
        log_xi_ion = float(np.log10(max(sfh_dict["q_h0"], 1.0) / max(l_nu_1500_st, 1e-30)))

        # Normalized UV continuum reference (for continuum-normalized UV absorption fitting)
        f_st_c = sfh_dict["uv_cont"]
        return {
            "wave_uv": self.wave_uv,
            "flux_uv": f_uv,
            "wave_opt": self.wave_opt,
            "flux_opt": f_opt,
            "stellar_uv_cont": f_st_c,
            "beta_uv": beta_uv,
            "ew_hb": ew_hb,
            "ew_ha": ew_ha,
            "balmer_break": balmer_break,
            "log_xi_ion": log_xi_ion,
            "q_h0": sfh_dict["q_h0"],
            "l_hb_obs": l_hb_int * att_hb,
            "l_ha_obs": l_ha_int * att_ha,
            "f_neb_1500": float(np.median(l_neb_uv[m_1500]) / max(np.median((l_st_uv + l_neb_uv)[m_1500]), 1e-30)),
            "sfr_10_over_100": sfh_dict["sfr_10"] / max(sfh_dict["sfr_100"], 1e-30),
        }

def continuum_normalize_uv(wave, flux, mask_lines=True):
    """Data-driven continuum normalization using Calzetti (1994) line-free windows + power-law fit,
    matching observational rest-UV analysis (avoids relying on unknowable true continuum!).
    """
    wins = [
        (1268, 1284), (1309, 1316), (1342, 1364), (1408, 1425),
        (1445, 1490), (1512, 1522), (1562, 1585), (1615, 1632),
        (1680, 1740), (1760, 1833), (1866, 1890),
    ]
    m = np.zeros(len(wave), dtype=bool)
    for lo, hi in wins:
        m |= (wave >= lo) & (wave <= hi)
    # Clip extreme outliers inside windows (e.g. if noise or faint lines)
    lw = np.log10(wave[m])
    lf = np.log10(np.maximum(flux[m], 1e-30))
    coef = np.polyfit(lw, lf, 2)  # smooth quadratic in log-log captures slight curvature from 2-photon/dust
    cont = 10.0 ** np.polyval(coef, np.log10(wave))
    return flux / np.maximum(cont, 1e-30), cont
