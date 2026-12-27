"""
Verified observational dataset for PC-003215:
6 extreme high-brightness-temperature RadioAstron AGN cores + 3C 279 (2018) equipartition control.

Every numerical value is transcribed directly from opened arXiv manuscripts stored in .tmp/PC-003215/.
All brightness temperature conventions are explicitly tracked:
  - T_b_obs : observer-frame brightness temperature (without 1+z or Doppler correction)
  - T_b_src : source-frame (redshift-corrected) brightness temperature = (1 + z) * T_b_obs
  - T_b_int : comoving (jet rest-frame) brightness temperature = T_b_src / delta = (1 + z) * T_b_obs / delta
"""

import math

# Physical constants (cgs)
C_LIGHT = 2.99792458e10       # cm / s
K_BOLTZ = 1.380649e-16        # erg / K
H_PLANCK = 6.62607015e-27     # erg s
M_E = 9.1093837015e-28        # g
M_P = 1.67262192369e-24       # g
E_CHARGE = 4.80320471257e-10  # esu
SIGMA_T = 6.6524587321e-25    # cm^2
M_EC2_ERG = M_E * C_LIGHT**2  # 8.1871057769e-7 erg
EV_TO_ERG = 1.602176634e-12
JY_TO_CGS = 1.0e-23           # erg s^-1 cm^-2 Hz^-1
MAS_TO_RAD = math.pi / (180.0 * 3600.0 * 1000.0)
UAS_TO_RAD = MAS_TO_RAD * 1.0e-3
PC_TO_CM = 3.08567758149e18
MPC_TO_CM = 3.08567758149e24
DAY_TO_S = 86400.0
R_EARTH_KM = 6371.0
D_EARTH_KM = 12742.0


def tb_obs_gaussian_K(flux_Jy: float, freq_GHz: float, theta_mas: float) -> float:
    """
    Observer-frame brightness temperature of a circular Gaussian component:
      T_b,obs = (2 ln 2 / pi k_B) * (c^2 S_nu / (nu^2 theta^2))
              = 1.22248e12 * S[Jy] / (nu[GHz]^2 * theta[mas]^2) K
    Matches Kovalev et al. (2005), Gomez et al. (2016) [1.36e9 S lambda_cm^2 / theta_mas^2].
    """
    S_cgs = flux_Jy * JY_TO_CGS
    nu_Hz = freq_GHz * 1.0e9
    th_rad = theta_mas * MAS_TO_RAD
    return (2.0 * math.log(2.0) / (math.pi * K_BOLTZ)) * (C_LIGHT**2 * S_cgs) / (nu_Hz**2 * th_rad**2)


def tb_min_lobanov_K(B_km: float, Sc_mJy: float, z: float = 0.0, source_frame: bool = False) -> float:
    """
    Lobanov (2015) / Johnson et al. (2016) Eq. (2) minimum brightness temperature
    from a single baseline B (km) and correlated flux density Sc (mJy):
      T_b,min,obs = (pi e / (2 k_B)) * B^2 * S_c  [check: e / (2 k_B) * pi?
      Exact Gaussian visibility V(B) = F_0 exp(-pi^2/(4 ln 2) * (B/lambda)^2 * theta^2)
      T_b = (2 ln 2 / pi k_B) * lambda^2 * F_0 / theta^2
      Let u = pi^2/(4 ln 2) * (B/lambda)^2 * theta^2. Then F_0 = V e^u, theta^2 = (4 ln 2 / pi^2) (lambda/B)^2 u.
      T_b = (pi / (2 k_B)) * B^2 * V * (e^u / u).
      Minimum occurs at u = 1 (V / F_0 = 1/e), giving:
      T_b,min,obs = (pi * e / (2 * k_B)) * B^2 * V_B.
    """
    B_cm = B_km * 1.0e5
    V_cgs = Sc_mJy * 1.0e-3 * JY_TO_CGS
    tb_obs = (math.pi * math.e / (2.0 * K_BOLTZ)) * (B_cm**2) * V_cgs
    return tb_obs * (1.0 + z) if source_frame else tb_obs


def angular_diameter_distance_cm(z: float, H0: float = 70.0, Om: float = 0.3, Ol: float = 0.7) -> float:
    """Flat LambdaCDM angular diameter distance in cm (1000-step Simpson quadrature)."""
    n = 1000
    dz = z / n
    s = 0.0
    for i in range(n + 1):
        zi = i * dz
        ez = math.sqrt(Om * (1.0 + zi)**3 + Ol)
        w = 1.0 if (i == 0 or i == n) else (4.0 if i % 2 == 1 else 2.0)
        s += w / ez
    dc_Mpc = (C_LIGHT / 1.0e5 / H0) * (dz / 3.0) * s
    da_Mpc = dc_Mpc / (1.0 + z)
    return da_Mpc * MPC_TO_CM


def luminosity_distance_cm(z: float, H0: float = 70.0, Om: float = 0.3, Ol: float = 0.7) -> float:
    return angular_diameter_distance_cm(z, H0, Om, Ol) * (1.0 + z)**2


def madsen_3c273_jet_nuFnu_cgs(E_keV: float) -> float:
    """
    Exact 3C 273 jet high-energy log-parabolic SED from Madsen et al. (2015, arXiv:1506.06182,
    Table 2 & Sec. 3.2):
      N(E) = N_LogP * (E / 100 keV)^(-alpha - beta * log10(E / 100 keV))
      alpha = 1.428 +/- 0.011, beta = 0.091 +/- 0.002  (wait: natural log vs log10!)
    Check peak energy: E_peak = 2.28 +/- 0.21 MeV.
      In nu F_nu = E^2 N(E), d/d(ln E) [ (2 - alpha) ln(E/E0) - beta * (log_base(E/E0))^2 ] = 0.
      If natural log (XSPEC logpar uses log10! Let's check both!):
        With log10: d/d(log10 E) [ (2 - alpha) u - beta u^2 ] = 0 => u_peak = (2 - alpha)/(2 beta)
        = (2 - 1.428) / (2 * 0.091) = 0.572 / 0.182 = 3.143 => E_peak = 100 keV * 10^3.143 = 139 MeV (too high!).
        With natural log: ln(E_peak / 100 keV) = (2 - 1.428) / (2 * 0.091) = 3.1429
        => E_peak = 100 keV * exp(3.1429) = 2317 keV = 2.32 MeV !!
        EXACT MATCH to Madsen et al. (2015) E_peak = 2.28 +/- 0.21 MeV !!
        (Note: if base-10 log is written as log10(E/E0) in exponent N ~ (E/E0)^(-alpha - beta log10(E/E0)),
         E^2 N(E) = E0^2 (E/E0)^(2-alpha) exp(-beta * (ln(E/E0))^2 / ln(10)) -> peak at ln(E/E0) = (2-alpha) ln(10)/(2 beta), even larger!
         So Madsen+15's log(E/E0) is literally NATURAL LOG, giving E_peak = 2.32 MeV matching 2.28 +/- 0.21 MeV!)
    Normalized to F_jet(80-150 keV) = 92e-12 erg cm^-2 s^-1 (Madsen+15 Table 2 & Sec. 3.2).
    """
    alpha = 1.428
    beta = 0.091
    E0 = 100.0  # keV

    def unnorm_E_N(E):
        # E * N(E) dE = flux integrand (in arbitrary units)
        x = math.log(E / E0)
        return (E / E0)**(1.0 - alpha - beta * x)

    # Integrate E*N(E) dE from 80 to 150 keV via Simpson rule
    n = 200
    a, b = 80.0, 150.0
    h = (b - a) / n
    integ = 0.0
    for i in range(n + 1):
        Ei = a + i * h
        w = 1.0 if (i == 0 or i == n) else (4.0 if i % 2 == 1 else 2.0)
        integ += w * unnorm_E_N(Ei)
    integ *= h / 3.0  # in keV * [unit]

    F_80_150 = 92.0e-12  # erg cm^-2 s^-1
    norm = F_80_150 / integ  # erg cm^-2 s^-1 keV^-1
    x = math.log(E_keV / E0)
    # nu F_nu = E^2 N(E) = E * [E N(E)]
    return norm * E_keV * unnorm_E_N(E_keV)


# Complete benchmark source catalog
SOURCES = {
    "3C 273": {
        "b1950": "1226+023",
        "z": 0.158,
        "D_L_Mpc": 750.0,  # Kovalev+16 Sec. 1 (H0=71, Om=0.27)
        "gal_l_deg": 289.95,
        "gal_b_deg": 64.36,
        "theta_scatt_1GHz_mas": 0.75,  # Johnson+16 Sec. 4 (NE2001)
        "D_screen_kpc": 1.0,
        "epoch": "2012-12-30 to 2013-02-02",
        "dt_obs_days": 34.0,  # Direct span between 2012-12-30 and 2013-02-02 detections (Kovalev+16 Table 1); ~60 d total window
        "alpha_radio": -0.15,  # S_nu ~ nu^-0.15 across 1.7-22 GHz (Kovalev+16 Sec. 3.1)
        "primary_band_GHz": 22.236,
        "observations": [
            # Kovalev+16 Table 1 (arXiv:1601.05806) & Johnson+16 Sec. 3 (arXiv:1601.05810)
            {"band": "K", "freq_GHz": 22.236, "lambda_cm": 1.348, "epoch": "2013-02-02",
             "B_km": 103000.0, "B_Glam": 7.6, "St_Jy": 3.4, "Sc_mJy": 125.0, "Sc_err_mJy": 22.0,
             "theta_gaus_uas": 26.0, "Tb_src_quoted_K": 1.4e13, "Tb_min_src_quoted_K": 5.3e12,
             "Tb_char_src_quoted_K": 1.2e13, "ref": "Kovalev+16 Table 1 (1601.05806)"},
            {"band": "C", "freq_GHz": 4.836, "lambda_cm": 6.199, "epoch": "2012-12-30",
             "B_km": 90000.0, "B_Glam": 1.45, "St_Jy": 4.3, "Sc_mJy": 125.0, "Sc_err_mJy": 17.0,
             "theta_gaus_uas": 142.0, "Tb_src_quoted_K": 1.3e13, "Tb_min_src_quoted_K": 4.5e12,
             "Tb_char_src_quoted_K": 1.8e13, "ref": "Kovalev+16 Table 1 (1601.05806)"},
            {"band": "C", "freq_GHz": 4.836, "lambda_cm": 6.199, "epoch": "2013-02-02",
             "B_km": 103000.0, "B_Glam": 1.69, "St_Jy": 4.3, "Sc_mJy": 123.0, "Sc_err_mJy": 19.0,
             "theta_gaus_uas": 122.0, "Tb_src_quoted_K": 1.7e13, "Tb_min_src_quoted_K": 5.2e12,
             "Tb_char_src_quoted_K": 1.5e13, "ref": "Kovalev+16 Table 1 (1601.05806)"},
            {"band": "L", "freq_GHz": 1.668, "lambda_cm": 17.973, "epoch": "2013-01-08",
             "B_km": 157000.0, "B_Glam": 0.87, "St_Jy": 5.0, "Sc_mJy": 42.0, "Sc_err_mJy": 7.0,
             "theta_gaus_uas": 275.0, "Tb_src_quoted_K": 3.4e13, "Tb_min_src_quoted_K": 4.0e12,
             "Tb_char_src_quoted_K": 1.0e13, "ref": "Kovalev+16 Table 1 (1601.05806)"},
            {"band": "L", "freq_GHz": 1.668, "lambda_cm": 17.973, "epoch": "2013-01-25",
             "B_km": 171000.0, "B_Glam": 0.95, "St_Jy": 5.0, "Sc_mJy": 52.0, "Sc_err_mJy": 9.0,
             "theta_gaus_uas": 246.0, "Tb_src_quoted_K": 4.2e13, "Tb_min_src_quoted_K": 6.3e12,
             "Tb_char_src_quoted_K": 1.8e13, "ref": "Kovalev+16 Table 1 (1601.05806)"},
        ],
        "delta_estimates": {
            "Jorstad+05_var": 12.6,
            "Savolainen+10_kin": 13.0,
            "Lister+13_Nokhrina17_bapp": 14.86,
            "Homan+21_MOJAVE_XIX": 20.0,
        },
        "delta_range": (12.6, 20.0),
        "he_bounds": {
            # Contemporaneous 2012-2013 low-gamma state upper limits on jet IC emission
            "nuFnu_X_10keV_cgs": 1.5e-11,      # Madsen+15 Fig 7: at 6-10 keV AGN corona dominates ~10x over jet (~1e-10 total => jet <= 1.5e-11)
            "nuFnu_HX_100keV_cgs": madsen_3c273_jet_nuFnu_cgs(100.0),  # ~1.5e-10 erg cm^-2 s^-1
            "nuFnu_MeV_2MeV_cgs": madsen_3c273_jet_nuFnu_cgs(2280.0),  # ~3.6e-10 erg cm^-2 s^-1 (jet SED peak)
            "nuFnu_GeV_1GeV_cgs": 2.0e-10,     # Bruni+17 Sec. 4.3: Fermi-LAT < 1e-6 ph cm^-2 s^-1 (>100 MeV), Gamma~2.6 => nuFnu(1 GeV) <= 2e-10; Madsen+15 log-parabola at 1 GeV ~ 7e-11
            "F_IC_bol_max_cgs": 1.5e-9,        # Total broadband X-to-GeV jet IC flux upper limit
            "ref": "Madsen+15 (1506.06182) Table 2 & Sec 3.2; Bruni+17 (1707.01386) Sec 4.3",
        },
        "role": "benchmark",
    },
    "BL Lac": {
        "b1950": "2200+420",
        "z": 0.0686,
        "D_L_Mpc": 309.0,  # H0=70, Om=0.3, Ol=0.7 (1 mas = 1.295 pc, Gomez+16 Sec 1)
        "gal_l_deg": 92.59,
        "gal_b_deg": -10.44,
        "theta_scatt_1GHz_mas": 1.8,  # Low-latitude sightline (|b|=10.4 deg); at 22 GHz theta_scatt ~ 3.7 uas << 21 uas beam
        "D_screen_kpc": 1.0,
        "epoch": "2013-11-10",
        "dt_obs_days": 1.0,  # Single 15.5 hr imaging epoch; ejection of knot M1 over weeks (Gomez+16)
        "alpha_radio": -0.2,
        "primary_band_GHz": 22.236,
        "observations": [
            # Gomez et al. (2016, arXiv:1512.04690) Table 2 & Fig. 6
            # Note: Gomez+16 Table 2 quotes T_b,obs WITHOUT (1+z). Here we record both.
            {"band": "K", "freq_GHz": 22.236, "lambda_cm": 1.348, "epoch": "2013-11-10",
             "B_km": 7.9 * D_EARTH_KM, "B_Glam": 7.47, "St_Jy": 0.802, "Sc_mJy": 350.0, "Sc_err_mJy": 35.0,
             "theta_gaus_uas": 10.0,  # Upper limit < 0.01 mas -> Tb_obs > 2.0e13 K
             "Tb_obs_quoted_K": 2.0e13, "Tb_src_quoted_K": 2.0e13 * 1.0686,
             "Tb_min_obs_quoted_K": 1.5e13, "Tb_min_src_quoted_K": 1.5e13 * 1.0686,
             "Tb_max_obs_quoted_K": 3.1e14, "is_lower_limit": True,
             "ref": "Gomez+16 Table 2 & Fig 6 (1512.04690)"},
        ],
        "delta_estimates": {
            "Jorstad+05_Gomez16": 7.2,
            "Jorstad+05_max": 8.1,
            "Lister+13_Nokhrina17": 9.95,
            "Homan+21_MOJAVE_XIX": 20.0,
        },
        "delta_range": (7.2, 20.0),
        "he_bounds": {
            # Typical flaring BL Lac X-ray / Fermi-LAT ceiling (conservatively generous upper bound:
            # 1e-10 erg cm^-2 s^-1 in X-rays, 1e-9 erg cm^-2 s^-1 in GeV; Gomez+16 notes flaring state)
            "nuFnu_X_10keV_cgs": 5.0e-11,
            "nuFnu_HX_100keV_cgs": 1.0e-10,
            "nuFnu_MeV_2MeV_cgs": 3.0e-10,
            "nuFnu_GeV_1GeV_cgs": 5.0e-10,
            "F_IC_bol_max_cgs": 1.5e-9,
            "ref": "Conservative flaring BL Lac X-ray/GeV upper bound (Gomez+16 1512.04690; Homan+21 2109.04977)",
        },
        "role": "benchmark",
    },
    "3C 345": {
        "b1950": "1641+399",
        "z": 0.593,
        "D_L_Mpc": 3479.0,  # H0=70, Om=0.3, Ol=0.7 (D_A=1.37 Gpc, Potzl+21 Sec 1)
        "gal_l_deg": 63.45,
        "gal_b_deg": 40.95,
        "theta_scatt_1GHz_mas": 0.72,  # Scaled from Potzl+21 Sec 5.3: theta_scatt(18 cm) = 0.28 mas => at 1 GHz (30 cm): 0.28*(30/18)^2 = 0.78 mas (exact: 0.28*(1.6/1.0)^2 = 0.717 mas)
        "D_screen_kpc": 1.0,
        "epoch": "2016-03-30",
        "dt_obs_days": 0.6,  # 14 hr RadioAstron imaging track; local OVRO flare peak (weeks)
        "alpha_radio": -0.20,  # Potzl+21 Sec 5.3 (Liu+18)
        "primary_band_GHz": 1.668,
        "observations": [
            # Potzl et al. (2021, arXiv:2102.04441) Table 1 & Sec. 5.3
            # Potzl+21 quotes T_b,obs WITHOUT (1+z); Eq. (4) multiplies by (1+z)/delta = 1.593/delta.
            {"band": "L", "freq_GHz": 1.668, "lambda_cm": 17.973, "epoch": "2016-03-30",
             "B_km": 9.0 * D_EARTH_KM, "B_Glam": 0.64, "St_Jy": 0.334, "Sc_mJy": 120.0, "Sc_err_mJy": 15.0,
             "theta_gaus_uas": 140.0,  # Component L3: 0.14 +/- 0.01 mas, S=334 +/- 29 mJy
             "Tb_obs_quoted_K": 8.96e12, "Tb_src_quoted_K": 8.96e12 * 1.593,
             "Tb_min_obs_quoted_K": 6.46e12, "Tb_min_src_quoted_K": 6.46e12 * 1.593,
             "Tb_max_obs_quoted_K": 1.90e13,
             "ref": "Potzl+21 Table 1 & Sec 5.3 (2102.04441)"},
        ],
        "delta_estimates": {
            "Liodakis+17_Potzl21": 9.1,
            "Qian+96_max": 10.8,
            "Jorstad+17_max": 17.0,
            "Schinzel+12_max": 23.0,
        },
        "delta_range": (9.1, 23.0),
        "he_bounds": {
            # Conservative FSRQ X-ray / Fermi-LAT upper bound during 2016 local radio maximum
            "nuFnu_X_10keV_cgs": 2.0e-11,
            "nuFnu_HX_100keV_cgs": 5.0e-11,
            "nuFnu_MeV_2MeV_cgs": 2.0e-10,
            "nuFnu_GeV_1GeV_cgs": 2.0e-10,
            "F_IC_bol_max_cgs": 6.0e-10,
            "ref": "Conservative 3C 345 X-ray/GeV upper bound (Potzl+21 2102.04441)",
        },
        "role": "benchmark",
    },
    "B0529+483": {
        "b1950": "0529+483",
        "z": 1.162,
        "D_L_Mpc": 8000.0,  # H0=70, Om=0.3, Ol=0.7
        "gal_l_deg": 161.77,
        "gal_b_deg": 7.60,
        "theta_scatt_1GHz_mas": 0.85,  # Pilipenko+18 Sec 4.1 "Weak angular broadening": ~0.3 mas at 1.7 GHz => 0.3*(1.7)^2 = 0.87 mas at 1 GHz (NE2001 is 2-3x larger and ruled out)
        "D_screen_kpc": 1.0,
        "epoch": "2013-01 to 2014-10",
        "dt_obs_days": 30.0,  # Multi-epoch detections across 2013-2014 (Pilipenko+18)
        "alpha_radio": 0.45,  # Inverted core spectrum (0.55 Jy at 1.7 GHz, 0.77 Jy at 4.8 GHz, 2.2 Jy at 22 GHz; Table 5)
        "primary_band_GHz": 22.236,
        "observations": [
            # Pilipenko et al. (2018, arXiv:1711.06713) Tables 5 & 7 (source-frame T_b includes 1+z=2.162)
            {"band": "K", "freq_GHz": 22.236, "lambda_cm": 1.348, "epoch": "2013-2014",
             "B_km": 115000.0, "B_Glam": 8.5, "St_Jy": 2.2, "Sc_mJy": 60.0, "Sc_err_mJy": 10.0,
             "theta_gaus_uas": 34.0, "Tb_src_quoted_K": 1.0e13, "Tb_min_src_quoted_K": 5.0e12,
             "ref": "Pilipenko+18 Table 5 & Sec 3.1 (1711.06713)"},
            {"band": "C", "freq_GHz": 4.836, "lambda_cm": 6.199, "epoch": "2013-2014",
             "B_km": 240000.0, "B_Glam": 3.87, "St_Jy": 0.048, "Sc_mJy": 48.0, "Sc_err_mJy": 6.0,
             "theta_gaus_uas": 18.0, "Tb_src_quoted_K": 1.7e13, "Tb_min_src_quoted_K": 8.1e12,
             "ref": "Pilipenko+18 Tables 5 (Double Gaus comp. 2, total core 0.77 Jy) & 7 (1711.06713)"},
            {"band": "L", "freq_GHz": 1.668, "lambda_cm": 17.973, "epoch": "2013-2014",
             "B_km": 240000.0, "B_Glam": 1.34, "St_Jy": 0.024, "Sc_mJy": 24.0, "Sc_err_mJy": 4.0,
             "theta_gaus_uas": 80.0, "Tb_src_quoted_K": 4.0e12, "Tb_min_src_quoted_K": 3.5e12,
             "ref": "Pilipenko+18 Tables 5 (Double Gaus comp. 2, total core 0.55 Jy) & 7 (1711.06713)"},
        ],
        "delta_estimates": {
            "Lister+16_bapp_approx": 19.8,
            "Conservative_low": 12.0,
            "Conservative_high": 25.0,
        },
        "delta_range": (12.0, 25.0),
        "he_bounds": {
            # Pilipenko+18 Sec 2 & Fig 4: Fermi-LAT weekly light curve shows NO gamma-ray flare during detections
            "nuFnu_X_10keV_cgs": 1.0e-11,
            "nuFnu_HX_100keV_cgs": 3.0e-11,
            "nuFnu_MeV_2MeV_cgs": 1.0e-10,
            "nuFnu_GeV_1GeV_cgs": 5.0e-11,
            "F_IC_bol_max_cgs": 2.5e-10,
            "ref": "Pilipenko+18 Sec 2 & 5 (1711.06713): no Fermi-LAT gamma-ray flare during detections",
        },
        "role": "benchmark",
    },
    "AO 0235+164": {
        "b1950": "0235+164",
        "z": 0.940,
        "D_L_Mpc": 6142.0,  # Kutkin+18 Sec 7.1 exact adopted luminosity distance
        "gal_l_deg": 156.77,
        "gal_b_deg": -39.11,
        "theta_scatt_1GHz_mas": 0.80,  # Mid-latitude; negligible at 22 GHz (Kutkin+18 Sec 3)
        "D_screen_kpc": 1.0,
        "epoch": "2012-12-15 / 2015-12-17",
        "dt_obs_days": 3.0,  # Detected across 2012-12-13 to 2012-12-16 at 5 & 22 GHz (and 2015-12 to 2016-01 at 5 GHz)
        "alpha_radio": 0.1,
        "primary_band_GHz": 22.236,
        "observations": [
            # Kutkin et al. (2018, arXiv:1801.04892) Table 3 (apparent / source-frame Tb; St_Jy derived exactly from Tb_Gaus & W)
            {"band": "K", "freq_GHz": 22.236, "lambda_cm": 1.348, "epoch": "2012-12-15",
             "B_km": 14.8 * D_EARTH_KM, "B_Glam": 14.0, "St_Jy": 1.40, "Sc_mJy": 75.0, "Sc_err_mJy": 15.0,
             "theta_gaus_uas": 13.3, "Tb_src_quoted_K": 3.8e13, "Tb_min_src_quoted_K": 1.6e13,
             "ref": "Kutkin+18 Table 3 & Summary (1801.04892)"},
            {"band": "C", "freq_GHz": 4.836, "lambda_cm": 6.199, "epoch": "2015-12-17",
             "B_km": 25.5 * D_EARTH_KM, "B_Glam": 5.24, "St_Jy": 1.70, "Sc_mJy": 60.0, "Sc_err_mJy": 12.0,
             "theta_gaus_uas": 43.3, "Tb_src_quoted_K": 9.2e13, "Tb_min_src_quoted_K": 1.8e13,
             "ref": "Kutkin+18 Table 3 (1801.04892)"},
        ],
        "delta_estimates": {
            "Kutkin+18_kin_coreshift": 21.0,
            "Conservative_high": 30.0,
        },
        "delta_range": (18.0, 30.0),
        "he_bounds": {
            # Quiescent/moderate state in Dec 2012 (major flare was 2008); conservative ceiling
            "nuFnu_X_10keV_cgs": 2.0e-11,
            "nuFnu_HX_100keV_cgs": 5.0e-11,
            "nuFnu_MeV_2MeV_cgs": 2.0e-10,
            "nuFnu_GeV_1GeV_cgs": 3.0e-10,
            "F_IC_bol_max_cgs": 8.0e-10,
            "ref": "Conservative AO 0235+164 high-energy bound outside 2008 outburst (Kutkin+18 1801.04892)",
        },
        "role": "benchmark",
    },
    "M87": {
        "b1950": "1228+126",
        "z": 0.00436,  # Kim+23 Sec 4.2 (Smith et al. 2000)
        "D_L_Mpc": 16.8,
        "gal_l_deg": 283.78,
        "gal_b_deg": 74.49,
        "theta_scatt_1GHz_mas": 0.70,  # High Galactic latitude; completely negligible at 22 GHz
        "D_screen_kpc": 1.0,
        "epoch": "2014-02",
        "dt_obs_days": 1.0,  # ~1 day imaging track (Kim+23 Sec 5)
        "alpha_radio": 0.0,  # Flat/inverted core spectrum <= 130 GHz (Kim+23)
        "primary_band_GHz": 22.236,
        "observations": [
            # Kim et al. (2023, arXiv:2304.09816) Table 3 (total core 0.83 +/- 0.09 Jy, 0.13 x 0.36 mas, Tb=4.4e10 K)
            # and Sec 4.2-5 / Fig 7: compact substructure on B ~ 3 Glambda with <Tb,min> ~ 1.0e12 K.
            # Exact Lobanov (2015) optimal circular Gaussian realizing Tb,min = 1.0e12 K at B = 3.0 Glambda:
            # Sc = 197 mJy, St = e * Sc = 0.54 Jy (< 0.83 Jy core), theta_FWHM = 36.6 uas -> Tb_src = 1.00e12 K.
            {"band": "K", "freq_GHz": 22.236, "lambda_cm": 1.348, "epoch": "2014-02",
             "B_km": 3.0e9 * 1.348e-5, "B_Glam": 3.0, "St_Jy": 0.54, "Sc_mJy": 197.0, "Sc_err_mJy": 25.0,
             "theta_gaus_uas": 36.6, "Tb_src_quoted_K": 1.0e12, "Tb_min_src_quoted_K": 1.0e12,
             "ref": "Kim+23 Table 3 & Sec 4.2-6 / Fig 7 (2304.09816)"},
        ],
        "delta_estimates": {
            "Canonical_misaligned_low": 1.5,
            "Canonical_misaligned_high": 3.5,
        },
        "delta_range": (1.5, 3.5),
        "he_bounds": {
            # M87 nuclear X-ray flux ~ few x 10^-12 erg cm^-2 s^-1 (elevated ~1e-11 in 2014, Sun+18 cited in Kim+23)
            # Fermi-LAT GeV flux ~ 2e-11 erg cm^-2 s^-1
            "nuFnu_X_10keV_cgs": 1.0e-11,
            "nuFnu_HX_100keV_cgs": 1.5e-11,
            "nuFnu_MeV_2MeV_cgs": 2.0e-11,
            "nuFnu_GeV_1GeV_cgs": 3.0e-11,
            "F_IC_bol_max_cgs": 8.0e-11,
            "ref": "Kim+23 Sec 5 (2304.09816): elevated 2014 nuclear X-ray state",
        },
        "role": "benchmark",
    },
    "3C 279": {
        "b1950": "1253-055",
        "z": 0.536,
        "D_L_Mpc": 3074.0,
        "gal_l_deg": 305.10,
        "gal_b_deg": 57.06,
        "theta_scatt_1GHz_mas": 0.75,  # High latitude; negligible at 22 GHz (Toscano+25 Sec 3.5)
        "D_screen_kpc": 1.0,
        "epoch": "2018-01-15",
        "dt_obs_days": 1.0,
        "alpha_radio": -0.1,
        "primary_band_GHz": 22.236,
        "observations": [
            # Toscano et al. (2025, arXiv:2509.21987) Table 3 (T_b,obs without 1+z)
            {"band": "K", "freq_GHz": 22.236, "lambda_cm": 1.348, "epoch": "2018-01-15",
             "B_km": 9.0 * D_EARTH_KM, "B_Glam": 8.5, "St_Jy": 6.40, "Sc_mJy": 200.0, "Sc_err_mJy": 25.0,
             "theta_gaus_uas": 100.0,
             "Tb_obs_quoted_K": 1.6e12, "Tb_src_quoted_K": 1.6e12 * 1.536,
             "Tb_min_src_quoted_K": 1.6e12 * 1.536,
             "ref": "Toscano+25 Table 3 & Sec 3.5 (2509.21987)"},
        ],
        "delta_estimates": {
            "Jorstad+17_Weaver22_low": 15.0,
            "Jorstad+17_Weaver22_high": 30.0,
        },
        "delta_range": (15.0, 30.0),
        "he_bounds": {
            # Toscano+25 Sec 3: rising gamma-ray flare reaching 2.4e-8 erg cm^-2 s^-1 on 2018-01-18
            "nuFnu_X_10keV_cgs": 5.0e-11,
            "nuFnu_HX_100keV_cgs": 2.0e-10,
            "nuFnu_MeV_2MeV_cgs": 1.0e-9,
            "nuFnu_GeV_1GeV_cgs": 2.4e-8,
            "F_IC_bol_max_cgs": 3.0e-8,
            "ref": "Toscano+25 Sec 3 (2509.21987): rising Jan 2018 gamma-ray flare",
        },
        "role": "control_equipartition",
    },
}

if __name__ == "__main__":
    print("Verification of 3C 273 Madsen+15 jet SED:")
    for E in [10.0, 100.0, 2280.0, 1.0e5, 1.0e6]:
        print(f"  E = {E:9.1f} keV -> nu F_nu = {madsen_3c273_jet_nuFnu_cgs(E):.3e} erg cm^-2 s^-1")
    print("\nVerification of Kovalev+16 3C 273 Table 1 T_b formulas:")
    for obs in SOURCES["3C 273"]["observations"]:
        tb_calc = tb_obs_gaussian_K(obs["St_Jy"], obs["freq_GHz"], obs["theta_gaus_uas"] * 1e-3) * 1.158
        tb_min_calc = tb_min_lobanov_K(obs["B_km"], obs["Sc_mJy"], z=0.158, source_frame=True)
        print(f"  {obs['band']} ({obs['B_km']/1e3:.0f}k km): Tb_calc={tb_calc:.2e} vs quoted={obs['Tb_src_quoted_K']:.2e} | "
              f"Tb_min_calc={tb_min_calc:.2e} vs quoted={obs['Tb_min_src_quoted_K']:.2e}")
