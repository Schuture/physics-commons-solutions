"""Stellar physics prescriptions for collisionally built VMSs/SMSs.

All prescriptions are transcribed strictly from opened papers:
- Rantala et al. (2026, MNRAS 549, 4, arXiv:2601.07917v2): Eqs. (2), (3), (5), (8)-(11), Tables 1, 4, 5.
- Vergara et al. (2025, A&A 704, A321, arXiv:2505.07491v2): Table 1 (absolute Z=0.01), Appendix D R_TMS.
- Costa et al. (2021, MNRAS 501, 4514, arXiv:2010.02242): Eqs. (1)-(3) Wolf-Rayet winds (Sander+2019 + Vink 2015).
- Costa et al. (2025, A&A, arXiv:2501.12917): PARSEC v2.0 tracks (Tables 4, F.1, F.2; f_He0 ~ 0.56, tau_He ~ 0.35 Myr).
- Iorio et al. (2023, MNRAS 524, 426, arXiv:2211.11774): SEVN (P)PISN remnant thresholds (32, 64, 135 M_sun).
- Gieles et al. (2018, MNRAS 478, 2461, arXiv:1804.04682): Eqs. (22)-(23) photon-momentum limit.
- Sabhahit et al. (2023, MNRAS 524, 1529, arXiv:2306.11785) & Sabhahit et al. (2025, arXiv:2512.13782v2):
  Eddington-parameter wind-kink transition scaling (illustrative bracket).
- Farmer et al. (2019, ApJ 887, 53, arXiv:1910.12874): PPISN / PISN / direct-collapse M_He thresholds.
- Woosley & Heger (2021, arXiv:2103.07933): lower-edge uncertainty bracket (65-70 M_sun).
- Nagele et al. (2022, arXiv:2205.10493v2) & Nagele et al. (2023, arXiv:2301.01941v3 Table 1):
  GR radial instability thresholds (Pop III He-core GRISN vs metal-enriched H-burning SMS).
"""
import numpy as np

# Physical constants (CGS / solar)
R_SUN_CM = 6.957e10
M_SUN_G = 1.98847e33
L_SUN_ERG_S = 3.828e33
C_CM_S = 2.99792458e10
G_CGS = 6.67430e-8
YR_S = 3.15576e7
PC_CM = 3.08567758e18

# Rantala et al. (2026, arXiv:2601.07917v2) Table 1: Z/Z_sun, a(Z), delta(Z)
# R_star / R_sun = a(Z) * (m_star / 100 M_sun) ** delta(Z)
_T1_Z = np.array([0.010, 0.018, 0.032, 0.056, 0.100, 0.178, 0.316, 0.562, 1.000])
_T1_A = np.array([9.588, 9.878, 10.276, 10.571, 10.154, 9.940, 8.689, 5.533, 5.793])
_T1_D = np.array([0.562, 0.571, 0.584, 0.606, 0.686, 0.765, 0.960, 1.458, 1.814])

# Solar metallicity reference in Rantala et al. (2026): Z = 0.0002 = 0.01 Z_sun -> Z_sun = 0.02
# Solar metallicity reference in PARSEC/GENEC (Costa+2021, Costa+2025): Z_sun = 0.014
Z_SUN_BIFROST = 0.02
Z_SUN_GENEC = 0.014
Z_SUN_PARSEC = 0.014

# Default PARSEC v2.0 He-core mass fraction (Costa+2025 Tables F.1-F.2: 0.55-0.60 across 200-2000 M_sun)
DEFAULT_F_HE0 = 0.56
# Default core-He burning post-MS duration [Myr] (Costa+2025 Fig. 2 & Rantala+2026 Fig. 2)
DEFAULT_TAU_HE_MYR = 0.35


def spitzer_seg_factor(Sigma_h, t_seg_hd9=0.09, t_crit_myr=2.5):
    """Smooth Spitzer mass-segregation dynamical gate f_seg(Sigma_h) in (0, 1].

    At fixed M_cl (or along the Rantala+2026 Eq. 7 mass-radius sequence), the massive-star
    segregation timescale scales as t_seg ~ Sigma_h^(-3/4). Anchoring t_seg = 0.09 Myr at
    HD9 (Sigma_h = 3.15e6 M_sun/pc^2, BIFROST Fig. 9) gives t_seg = 0.53 Myr at IM3D5
    (obs ~0.7 Myr in Sec. 3.1) and t_seg = 2.99 Myr > t_crit at IM3D2 (2.94e4), where
    runaway cascades fail to start before massive stars leave the main sequence (Sec. 3.2.1).
    """
    sh = np.maximum(np.asarray(Sigma_h, dtype=float), 1.0)
    t_seg = t_seg_hd9 * (sh / 3.15e6) ** (-0.75)
    return np.exp(-((t_seg / t_crit_myr) ** 2))


def he_star_luminosity_lsun(m_he):
    """Eddington-bounded luminosity of a pure-He/WR core [L_sun] (kappa_e = 0.2 cm^2/g)."""
    m = np.maximum(np.asarray(m_he, dtype=float), 1.0)
    gamma_he = m / (m + 25.0)
    return 6.53e4 * gamma_he * m


def wr_costa21_mdot(m_he, Z_rel, stage="WN"):
    """Costa et al. (2021, arXiv:2010.02242) Eqs. (1)-(3) Wolf-Rayet wind rate [M_sun/yr].

    Uses Sander et al. (2019) luminosity scaling plus the Vink (2015) metallicity factor
    implemented in PARSEC v2.0 (Costa+2025 Eq. 1) and SEVN (used by BIFROST).
    Z_rel is relative to BIFROST's Z_sun = 0.02 and converted to PARSEC's Z_sun = 0.014.
    """
    z_p = np.maximum(np.asarray(Z_rel, dtype=float) * (Z_SUN_BIFROST / Z_SUN_PARSEC), 1e-6)
    lz = np.log10(z_p)
    if stage == "WN":
        f_z = -1.0 + 1.9 * np.tanh(0.58 * (lz + 1.0))
    elif stage == "WCO":
        f_z = -0.3 + 1.2 * np.tanh(0.50 * (lz + 0.5))
    else:
        raise ValueError(f"Unknown WR stage: {stage}")
    lum = he_star_luminosity_lsun(m_he)
    return 10.0 ** (-8.31 + 0.68 * np.log10(lum) + f_z)


def bifrost_radius_params(Z_rel):
    """Linearly interpolate Table 1 a(Z) and delta(Z) in Z/Z_sun (clamped at bounds)."""
    z = np.clip(np.asarray(Z_rel, dtype=float), _T1_Z[0], _T1_Z[-1])
    a = np.interp(z, _T1_Z, _T1_A)
    d = np.interp(z, _T1_Z, _T1_D)
    return a, d


def stellar_radius_rsun(m_msun, Z_rel, f_R=1.0, mode="bifrost", t_myr=0.0, t_life_myr=3.5):
    """Stellar radius in R_sun.

    mode:
      - 'bifrost': Eq. (3) + Table 1 of Rantala+2026 scaled by f_R.
      - 'vergara_late': bifrost ZAMS radius multiplied by late-MS inflation matching
        Vergara+2025 Sec. 4.2 milestones (100 R_sun at 1.6 Myr, 200 at 2.36, 1000 at 3.25,
        1e4 at 3.91, up to RTMS cap 2e5 R_sun in Eq. D.2).
    """
    m = np.maximum(np.asarray(m_msun, dtype=float), 1.0)
    a, d = bifrost_radius_params(Z_rel)
    r_zams = a * (m / 100.0) ** d
    r_base = f_R * r_zams
    if mode == "bifrost":
        return r_base
    elif mode == "vergara_late":
        tau = np.clip(t_myr / max(t_life_myr, 0.5), 0.0, 1.0)
        xp = np.array([0.0, 0.36, 0.52, 0.72, 0.87, 0.98, 1.0])
        lp = np.log10(np.array([1.0, 1.0, 2.0, 8.0, 60.0, 800.0, 1200.0]))
        mult = 10.0 ** np.interp(tau, xp, lp)
        r_cap = np.minimum(6e4 + 2.8 * m, 2e5)  # Vergara+2025 Eq. (D.1)-(D.2)
        return np.minimum(r_base * mult, r_cap)
    else:
        raise ValueError(f"Unknown radius mode: {mode}")


def coll_loss_fraction_single(m1, m2, C=0.3, mode="both"):
    """BIFROST Eq. (2) fractional mass loss for a collision between m1>=m2.

    If mode == 'both': m_loss = (C*q/(1+q)^2) * (m1 + m2).
    If mode == 'secondary_only': m_loss = (C*q/(1+q)^2) * m2.
    Returns (m_loss, m_remnant).
    """
    hi = np.maximum(m1, m2)
    lo = np.minimum(m1, m2)
    q = np.where(hi > 0, lo / hi, 0.0)
    f = C * q / (1.0 + q) ** 2
    if mode == "both":
        m_loss = f * (hi + lo)
    elif mode == "secondary_only":
        m_loss = f * lo
    else:
        raise ValueError(f"Unknown coll loss mode: {mode}")
    return m_loss, hi + lo - m_loss


def eff_ejecta_per_gained(m1, m2_eff, C=0.3, mode="both"):
    """Effective ejecta ratio eps_ej = m_loss / m2_eff in the continuous ODE.

    For mode == 'both': eps_ej = C / (1 + q) -> C as q -> 0.
    For mode == 'secondary_only': eps_ej = C * q / (1 + q)^2 -> 0 as q -> 0.
    """
    q = np.minimum(m2_eff / np.maximum(m1, 1.0), 1.0)
    if mode == "both":
        return C / (1.0 + q)
    elif mode == "secondary_only":
        return C * q / (1.0 + q) ** 2
    else:
        raise ValueError(f"Unknown mode: {mode}")


def vink18_mdot(m_msun, Z_rel):
    """Rantala et al. (2026) Eq. (5) / Vink (2018) wind mass-loss rate [M_sun / yr]."""
    m = np.maximum(np.asarray(m_msun, dtype=float), 1.0)
    z = np.maximum(np.asarray(Z_rel, dtype=float), 1e-6)
    return 10.0 ** (-9.13 + 2.1 * np.log10(m) + 0.74 * np.log10(z))


def gieles18_mdot_limit(m_msun, Z_rel, f_mult=3.0, a_wind=2.6, f_R=1.0,
                        gamma_edd=0.8, z_scale_exp=0.0, X_s=0.70):
    """Gieles et al. (2018, arXiv:1804.04682) Eq. (22) photon-momentum wind limit [M_sun/yr]."""
    m = np.maximum(np.asarray(m_msun, dtype=float), 1.0)
    r_rsun = stellar_radius_rsun(m, Z_rel, f_R=f_R, mode="bifrost")
    r_cm = r_rsun * R_SUN_CM
    m_g = m * M_SUN_G
    kappa_e = 0.2 * (1.0 + X_s)
    l_edd = 4.0 * np.pi * G_CGS * C_CM_S * m_g / kappa_e
    l_sms = gamma_edd * l_edd
    v_esc_eff = np.sqrt(2.0 * G_CGS * m_g * max(1.0 - gamma_edd, 0.05) / r_cm)
    mdot_g_s = (f_mult * l_sms) / (a_wind * C_CM_S * v_esc_eff)
    mdot_msun_yr = mdot_g_s * YR_S / M_SUN_G
    if z_scale_exp != 0.0:
        mdot_msun_yr = mdot_msun_yr * np.maximum(Z_rel, 1e-6) ** z_scale_exp
    return mdot_msun_yr


def grafener11_ms_lum_gamma(m_msun, X_bar):
    """Gräfener et al. (2011, arXiv:1106.5361) Eqs. (8)-(9), Table A.1 Row 3 (60-4000 M_sun).

    Evaluates the homogeneous massive/VMS mass-luminosity relation and electron-scattering
    Eddington factor Gamma_e within its published validity range X_H in [0.10, 0.70].
    """
    m = np.maximum(np.asarray(m_msun, dtype=float), 10.0)
    x = np.clip(np.asarray(X_bar, dtype=float), 0.10, 0.70)
    lm = np.log10(m)
    log_l = (3.862 - 2.486 * x) + (1.527 + 1.247 * x) * lm + (-0.076 - 0.183 * x) * (lm ** 2)
    log_ge = -4.813 + np.log10(1.0 + x) + log_l - lm
    return 10.0 ** log_l, np.minimum(10.0 ** log_ge, 0.95)


def parsec_v01_v11_mdot(m_msun, Z_rel, X_bar=0.55):
    """PARSEC-like hot-star MS wind [M_sun/yr]: Vink et al. (2001) Eq. (24) + Vink et al. (2011)
    Eddington kink (Gamma_e^4.77 vs Gamma_e^2.2 above Gamma_e = 0.70), using Chen et al. (2015)
    Z_norm = 0.02 (= Z_sun_BIFROST) and Gräfener et al. (2011) L(M, X_bar).
    """
    m = np.maximum(np.asarray(m_msun, dtype=float), 1.0)
    z_p = np.maximum(np.asarray(Z_rel, dtype=float), 1e-6)
    lum, ge = grafener11_ms_lum_gamma(m, X_bar)
    lt = np.log10(45.0 / 40.0)
    log_v01 = (
        -6.697
        + 2.194 * np.log10(lum / 1e5)
        - 1.313 * np.log10(m / 30.0)
        - 1.226 * np.log10(2.6 / 2.0)
        + 0.933 * lt
        - 10.92 * (lt ** 2)
    )
    kink = np.where(ge > 0.70, (ge / 0.70) ** 2.57, 1.0)
    return (10.0 ** log_v01) * kink * (z_p ** 0.85)


def parsec_vink18_hybrid_mdot(m_msun, Z_rel, X_bar=0.55):
    """BIFROST Sec. 2.2.3 sub-/super-600 M_sun hybrid wind [M_sun/yr]:
    PARSEC (Vink+2001 + Vink+2011) below 600 M_sun smoothly blended (0.05 dex tanh)
    into Vink (2018) above 600 M_sun.
    """
    m = np.maximum(np.asarray(m_msun, dtype=float), 1.0)
    w_hi = 0.5 * (1.0 + np.tanh((np.log10(m) - np.log10(600.0)) / 0.05))
    return (1.0 - w_hi) * parsec_v01_v11_mdot(m, Z_rel, X_bar=X_bar) + w_hi * vink18_mdot(m, Z_rel)


def wind_mdot(m_msun, Z_rel, law="vink18", f_wind=1.0, m_boost_min=0.0,
              mdot_cap=np.inf, f_R=1.0, gieles_z_exp=0.0, gieles_f=3.0, gieles_a=2.6,
              gamma_kink=0.43, kink_m_ref=60.0, X_bar=0.55):
    """Unified MS mass-loss rate [M_sun / yr] supporting all laws tested in PC-004039."""
    m = np.maximum(np.asarray(m_msun, dtype=float), 1.0)
    boost = np.where(m > m_boost_min, f_wind, 1.0)
    mdot_v = vink18_mdot(m, Z_rel) * boost
    if law == "vink18":
        return mdot_v
    elif law == "parsec_hybrid":
        return parsec_vink18_hybrid_mdot(m, Z_rel, X_bar=X_bar) * boost
    elif law == "vink18_capped":
        return np.minimum(mdot_v, mdot_cap)
    elif law == "gieles18_pure":
        return gieles18_mdot_limit(m, Z_rel, f_mult=gieles_f, a_wind=gieles_a,
                                   f_R=f_R, z_scale_exp=gieles_z_exp) * boost
    elif law == "gieles18":
        lim = gieles18_mdot_limit(m, Z_rel, f_mult=gieles_f, a_wind=gieles_a,
                                  f_R=f_R, z_scale_exp=gieles_z_exp)
        return np.minimum(mdot_v, lim)
    elif law == "sabhahit_kink":
        c_g = kink_m_ref * (1.0 / gamma_kink - 1.0)
        gamma_e = m / (m + c_g)
        steep = np.where(gamma_e > gamma_kink, (gamma_e / gamma_kink) ** 10.0, 1.0)
        lim = gieles18_mdot_limit(m, Z_rel, f_mult=gieles_f, a_wind=gieles_a,
                                  f_R=f_R, z_scale_exp=gieles_z_exp)
        return np.minimum(mdot_v * steep, lim)
    else:
        raise ValueError(f"Unknown wind law: {law}")


def bifrost_piecewise_Mbh(Sigma_h, Z_rel):
    """Rantala et al. (2026) Eqs. (9)-(10) + Tables 4-5 fitted M_bullet [M_sun].

    Uses Eq. (9) for log10(Sigma_h) < 5.45 and Eq. (10) above, matching Fig. 8 caption.
    """
    ls = np.log10(Sigma_h)
    lz = np.log10(Z_rel)
    if ls < 5.45:
        if Z_rel < 0.126:
            A = -1790.07 * lz - 7392.65
            B = 162.46 * lz + 829.42
            C = 4734.11 * lz + 16556.82
            lSc = 0.0386 * lz + 4.53
        elif Z_rel < 0.398:
            A = 9707.84 * lz + 2627.71
            B = -1015.72 * lz - 211.38
            C = -23585.20 * lz - 7814.04
            lSc = 0.91 * lz + 5.22
        else:
            A = 1147.68 * lz - 721.18
            B = -166.92 * lz + 126.15
            C = -2002.25 * lz + 471.59
            lSc = 0.91 * lz + 5.22
        if ls <= lSc:
            return 0.0
        return max(0.0, A * ls + B * ls ** 2 + C)
    else:
        if ls <= 5.2:
            return 0.0
        if Z_rel < 0.079:
            D = -37.37 * lz + 1452.33
            E = 81.66 * lz - 6892.57
        elif Z_rel < 0.316:
            D = -922.15 * lz + 466.71
            E = 4242.58 * lz - 2280.02
        else:
            D = -611.27 * lz + 628.40
            E = 2620.25 * lz - 3137.93
        return max(0.0, D * ls + E)


def classify_remnant_fate(m_final, Z_rel, m_he=None, f_He=DEFAULT_F_HE0, nu_loss_frac=0.0,
                          pi_low_he=64.0, pi_high_he=135.0, ppisn_low_he=32.0,
                          gr_mode="nagele23_metal"):
    """Classify final pre-collapse VMS/SMS into collapse fate from opened literature.

    Parameters
    ----------
    m_final : float
        Pre-collapse total stellar mass [M_sun] (after MS + post-MS core-He-burning winds).
    Z_rel : float
        Metallicity Z / Z_sun (BIFROST scale, Z_sun = 0.02).
    m_he : float or None
        Explicit pre-SN helium-core mass [M_sun] evolved by the two-layer model.
        If None, falls back to f_He * m_final (for sensitivity brackets / legacy ablation).
    f_He : float
        Fallback He-core fraction M_He / m_final when m_he is None.
    nu_loss_frac : float
        Neutrino mass-loss fraction on BH collapse (0.0 Rantala+2026; 0.10 Vergara+2025).
    pi_low_he, pi_high_he, ppisn_low_he : float
        SEVN (Iorio+2023 Sec. 2.3.2) / Farmer+2019 / Costa+2025 M_He thresholds:
        32 (PPI lower edge), 64 (PISN lower edge), 135 M_sun (SEVN PISN-to-DCBH threshold;
        130 M_sun from Heger+2003/Farmer+2019 tested in sensitivity table).
    gr_mode : str
        - 'nagele23_metal': Nagele+2023 Table 1 mass-loss GR instability onset
          (34,680 at Z=1, 42,230 at Z=0.1, 49,230 at Z=0.01; clamped at 49,230 below Z=0.01).
        - 'nagele22_pop3': 26,000-30,000 M_sun Pop III GRISN window (2205.10493v2) bracket.

    Returns (fate_label, m_remnant_msun).
    """
    m_he_eff = float(m_he) if m_he is not None else float(f_He * m_final)
    if m_final <= 0.0 or m_he_eff <= 0.0:
        return ("disrupted_or_zero", 0.0)
    if m_he_eff < ppisn_low_he:
        return ("CC_BH", (1.0 - nu_loss_frac) * min(m_final, 45.0))
    if ppisn_low_he <= m_he_eff < pi_low_he:
        return ("PPISN_BH", (1.0 - nu_loss_frac) * min(m_he_eff, 45.0))
    if pi_low_he <= m_he_eff < pi_high_he:
        return ("PISN_disrupt", 0.0)

    if gr_mode == "nagele22_pop3":
        if 2.6e4 <= m_final <= 3.0e4:
            return ("GRISN_window_PopIII", 0.0)
        elif m_final > 3.0e4:
            return ("GR_DCBH", (1.0 - nu_loss_frac) * m_final)
        else:
            return ("DC_IMBH", (1.0 - nu_loss_frac) * m_final)
    elif gr_mode == "nagele23_metal":
        lz = np.clip(np.log10(max(Z_rel, 1e-4)), -2.0, 0.0)
        m_gr = float(np.interp(lz, [-2.0, -1.0, 0.0], [49230.0, 42230.0, 34680.0]))
        if m_final >= m_gr:
            return ("GR_instab_SMS", (1.0 - nu_loss_frac) * m_final)
        else:
            return ("DC_IMBH", (1.0 - nu_loss_frac) * m_final)
    else:
        raise ValueError(f"Unknown gr_mode: {gr_mode}")
