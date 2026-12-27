#!/usr/bin/env python3
"""
Two independent offline radiative-forcing estimators for PC-012976:

  Method A: Beer et al. (2024, ACP 24:3217-3240) GCM-calibrated transfer function.
            Loads traceable lookup tables directly from data/beer2024_fig8_digitized.json,
            extracted from the published Copernicus vector PDFs (Fig. 7 global bars and
            Fig. 8 64-latitude T42 Gaussian zonal curves) via extract_beer2024_vectors.py.
            Full zonal Fig. 8(a) ERF_all profiles span [-172.8, +137.1] mW m^-2 at 1 cm/s,
            [-200.8, +217.4] at 5 cm/s, and [-580.1, +252.1] at 10 cm/s (not [-60, +20]),
            and Gaussian-quadrature integration reproduces Fig. 7 global ERF_all
            (-42.16, -6.12, -31.24, -212.85, -340.28 mW m^-2) within <= 0.005 mW m^-2.
            Supports sensitivity evaluation across multiple defensible Beer (2024) tables:
              - vec_3band  : exact 64-lat Gaussian averages over SH/TR/NH (Beer Fig. 2 bands)
              - vec_5band  : separates polar (60-90 deg) from midlatitudes (30-60 deg)
              - vec_6band  : separates equatorial TTL (|lat|<=15) from subtropics (15-30),
                             midlatitudes (30-60), and polar (60-90)
              - sig95_zero : 3-band averages setting non-significant (<95%) latitudes to 0
              - fig7_global: Beer Fig. 7 global curve without zonal decomposition
              - legacy_raster_sig / legacy_rf_py_v1 : initial-submission audit tables
            Also propagates nudged vs free-running factor (1.38x, Sect. 4.3).

  Method B: Independent Fu-Liou-style two-stream analytical radiative transfer kernel
            (Meador & Weaver / Coakley & Chylek SW reflectance + Fu 1996 / Fu et al. 1998
            g(r_eff) and IR absorption ratio gamma_IR(r_eff) + diffusivity greybody LW).
            Computes CRE_SW, CRE_LW, and net Delta_RF = CRE_INP - CRE_HOM directly from
            simulated parcel ensemble (tau_mean, r_eff_mean, cirrus_frac), benchmarked
            against Beer et al. (2024) prescribed-w = 1..50 cm/s.

IMPORTANT SCOPE NOTE: Both methods are offline estimates on parcel/column outputs
and do NOT include interactive 3D GCM feedbacks (water-vapor redistribution,
dynamics, overlapping low-cloud adjustments, or radiative heating feedbacks on w).
"""
import json, os
import numpy as np

SIGMA_SB = 5.670374419e-8
BEER_FREE_RUNNING_FACTOR = 290.0 / 210.0  # Beer et al. (2024) Sect. 4.3: 1.38x (-290 vs -210 mW/m^2 at w=20)

_HERE = os.path.dirname(os.path.abspath(__file__))
_BEER_JSON_PATH = os.path.join(_HERE, "data", "beer2024_fig8_digitized.json")

with open(_BEER_JSON_PATH, "r") as _f:
    BEER_DATA = json.load(_f)

BEER_W_CMS = np.array(BEER_DATA["w_cms"], dtype=float)

# Exact vector-extracted Fig. 7 global bars (units: mW m^-2 for ERFs; fraction for f_hom)
BEER_FIG7 = {
    "ERF_all": np.array(BEER_DATA["fig7_global"]["ERF_all"], dtype=float),
    "SW_all":  np.array(BEER_DATA["fig7_global"]["SW_all"], dtype=float),
    "LW_all":  np.array(BEER_DATA["fig7_global"]["LW_all"], dtype=float),
    "f_hom":   np.array(BEER_DATA["fig7_global"]["f_hom"], dtype=float),
    "d_ICNC":  np.array(BEER_DATA["fig7_global"]["ICNC"], dtype=float),
    "d_cfreq": np.array(BEER_DATA["fig7_global"]["cld_frq"], dtype=float),
}

# Primary traceable 3-band lookup table (exact 64-latitude Gaussian averages of Fig. 8)
# Note: band area fractions on the T42 Gaussian grid are SH=0.2454, TR=0.5092, NH=0.2454
# (and 0.25/0.50/0.25 analytically for exact +-30 deg boundaries).
BEER_ZONAL_ERF = {b: np.array(BEER_DATA["bands_3"]["ERF_all"][b], dtype=float) for b in ("SH", "TR", "NH")}
BEER_ZONAL_FHOM = {b: np.array(BEER_DATA["bands_3"]["f_hom"][b], dtype=float) for b in ("SH", "TR", "NH")}

# Additional traceable lookup tables for sensitivity analysis
BEER_TABLES = {
    "vec_3band": {
        "ERF": BEER_ZONAL_ERF,
        "f_hom": BEER_ZONAL_FHOM,
        "scheme": "3band",
    },
    "vec_5band": {
        "ERF": {b: np.array(v, dtype=float) for b, v in BEER_DATA["bands_5"]["ERF_all"].items()},
        "f_hom": {b: np.array(v, dtype=float) for b, v in BEER_DATA["bands_5"]["f_hom"].items()},
        "scheme": "5band",
    },
    "vec_6band": {
        "ERF": {b: np.array(v, dtype=float) for b, v in BEER_DATA["bands_6"]["ERF_all"].items()},
        "f_hom": {b: np.array(v, dtype=float) for b, v in BEER_DATA["bands_6"]["f_hom"].items()},
        "scheme": "6band",
    },
    "sig95_zero": {
        "ERF": {b: np.array(v, dtype=float) for b, v in BEER_DATA["bands_3"]["ERF_all_sig95_zero"].items()},
        "f_hom": BEER_ZONAL_FHOM,
        "scheme": "3band",
    },
    "legacy_raster_sig_on_v1fhom": {
        "ERF": {b: np.array(BEER_DATA["legacy_raster_sig_only"]["ERF_all"][b], dtype=float) for b in ("SH", "TR", "NH")},
        "f_hom": {b: np.array(BEER_DATA["legacy_rf_py_v1"]["f_hom"][b], dtype=float) for b in ("SH", "TR", "NH")},
        "scheme": "3band",
    },
    "legacy_raster_sig_on_vec3fhom": {
        "ERF": {b: np.array(BEER_DATA["legacy_raster_sig_only"]["ERF_all"][b], dtype=float) for b in ("SH", "TR", "NH")},
        "f_hom": BEER_ZONAL_FHOM,
        "scheme": "3band",
    },
    "legacy_rf_py_v1": {
        "ERF": {b: np.array(BEER_DATA["legacy_rf_py_v1"]["ERF_all"][b], dtype=float) for b in ("SH", "TR", "NH")},
        "f_hom": {b: np.array(BEER_DATA["legacy_rf_py_v1"]["f_hom"][b], dtype=float) for b in ("SH", "TR", "NH")},
        "scheme": "3band",
    },
}


def regime_band_for_scheme(regime_id, regime_band, scheme="3band"):
    """Map one of the 11 model regimes to its latitude band under 3-, 5-, or 6-band tables."""
    if scheme == "3band":
        return regime_band
    if scheme == "5band":
        if regime_id == "SH_polar":
            return "SH_pol"
        if regime_id == "NH_polar":
            return "NH_pol"
        if regime_band == "SH":
            return "SH_mid"
        if regime_band == "NH":
            return "NH_mid"
        return "TR"
    if scheme == "6band":
        if regime_id == "SH_polar":
            return "SH_pol"
        if regime_id == "NH_polar":
            return "NH_pol"
        if regime_id in ("TTL_bg", "TTL_conv", "TR_orog"):
            return "TTL"
        if regime_id == "TR_UT":
            return "TR_sub"
        if regime_band == "SH":
            return "SH_mid"
        return "NH_mid"
    raise ValueError(f"Unknown band scheme: {scheme}")


def _monotone_xy(xs, ys):
    """
    Ensure strictly increasing x-knots for 1D lookup interpolation via adjacent isotonic
    pooling (Pool Adjacent Violators) when a sub-band exhibits a small non-monotonicity
    (specifically SH_pol 60-90S where w=5 f_hom=0.4099 slightly exceeds w=10 0.3401).
    """
    blocks = [[float(x), float(y), 1] for x, y in zip(xs, ys)]
    i = 0
    while i < len(blocks) - 1:
        if blocks[i][0] >= blocks[i + 1][0]:
            w1, w2 = blocks[i][2], blocks[i + 1][2]
            nx = (blocks[i][0] * w1 + blocks[i + 1][0] * w2) / (w1 + w2)
            ny = (blocks[i][1] * w1 + blocks[i + 1][1] * w2) / (w1 + w2)
            blocks[i] = [nx, ny, w1 + w2]
            blocks.pop(i + 1)
            i = max(0, i - 1)
        else:
            i += 1
    return np.array([b[0] for b in blocks]), np.array([b[1] for b in blocks])


def interp_beer_erf(region_band, w_eq_cms, include_free_run=False, table="vec_3band"):
    """Piecewise-linear interpolation in log(w) on Beer 2024 zonal ERF curve."""
    w_clip = float(np.clip(w_eq_cms, 1.0, 50.0))
    xs = np.log(BEER_W_CMS)
    ys = BEER_TABLES[table]["ERF"][region_band]
    val = float(np.interp(np.log(w_clip), xs, ys))
    if include_free_run:
        val *= BEER_FREE_RUNNING_FACTOR
    return val


def interp_beer_erf_from_fhom(region_band, f_hom_val, include_free_run=False, table="vec_3band"):
    """Map simulated f_hom to Beer 2024 ERF using the zonal f_hom(w) curve."""
    xs_raw = BEER_TABLES[table]["f_hom"][region_band]
    ys_raw = BEER_TABLES[table]["ERF"][region_band]
    xs, ys = _monotone_xy(xs_raw, ys_raw)
    f_clip = float(np.clip(f_hom_val, xs[0], xs[-1]))
    val = float(np.interp(f_clip, xs, ys))
    if include_free_run:
        val *= BEER_FREE_RUNNING_FACTOR
    return val


def interp_beer_global_erf(w_eq_cms, include_free_run=False):
    w_clip = float(np.clip(w_eq_cms, 1.0, 50.0))
    val = float(np.interp(np.log(w_clip), np.log(BEER_W_CMS), BEER_FIG7["ERF_all"]))
    if include_free_run:
        val *= BEER_FREE_RUNNING_FACTOR
    return val


def interp_beer_global_erf_from_fhom(f_hom_val, include_free_run=False):
    xs, ys = _monotone_xy(BEER_FIG7["f_hom"], BEER_FIG7["ERF_all"])
    f_clip = float(np.clip(f_hom_val, xs[0], xs[-1]))
    val = float(np.interp(f_clip, xs, ys))
    if include_free_run:
        val *= BEER_FREE_RUNNING_FACTOR
    return val


def two_stream_cre(tau_vis, r_eff_m, f_c, T_c, T_bg, S0_mean, alpha_sfc,
                   Ta2=0.75, mu0=0.50, D_lw=1.66, g_mode="fu96", gamma_scale=1.0):
    """
    Independent Fu-Liou-style two-stream analytical cloud radiative effect [W m^-2].

    Parameters
    ----------
    tau_vis : float or array
        Visible optical depth of the cirrus layer (geometric-optics limit).
    r_eff_m : float or array
        Effective radius [m].
    f_c : float or array
        Cloud occurrence fraction (0..1).
    T_c : float
        Cloud emitting temperature [K].
    T_bg : float
        Effective clear+lower-cloud OLR brightness temperature [K].
    S0_mean : float
        Diurnal- & annual-mean TOA incoming solar flux [W m^-2].
    alpha_sfc : float
        Effective underlying (surface + lower cloud) albedo.
    """
    tau = np.maximum(np.asarray(tau_vis, dtype=float), 0.0)
    r_um = np.maximum(np.asarray(r_eff_m, dtype=float) * 1e6, 0.5)
    fc = np.clip(np.asarray(f_c, dtype=float), 0.0, 1.0)

    # Asymmetry factor g_vis(r_eff) (Fu 1996 range for ice crystals)
    D_e = 2.0 * r_um
    if g_mode == "fu96":
        g = 0.745 + 0.0012 * np.minimum(D_e, 100.0)
    elif g_mode == "const0.75":
        g = 0.75
    elif g_mode == "const0.80":
        g = 0.80
    elif g_mode == "const0.85":
        g = 0.85
    else:
        g = 0.78

    # Shortwave Delta-Eddington conservative reflectance (Coakley & Chylek / Meador & Weaver)
    tau_star = (1.0 - g) * tau
    Rc = (tau_star / (2.0 * mu0)) / (1.0 + tau_star / (2.0 * mu0))
    d_alpha = Ta2 * Rc * (1.0 - alpha_sfc) ** 2 / np.maximum(1.0 - Rc * alpha_sfc, 1e-6)
    cre_sw = -fc * S0_mean * d_alpha

    # Longwave emissivity (anomalous-diffraction limit -> 0.5 * tau_vis for large r_eff,
    # reduced at small r_eff per Fu et al. 1998 IR bands)
    gamma_ir = gamma_scale * 0.5 * (1.0 - 0.55 * np.exp(-r_um / 8.0))
    eps_lw = 1.0 - np.exp(-D_lw * gamma_ir * tau)
    olr_diff = SIGMA_SB * (T_bg ** 4 - T_c ** 4)
    cre_lw = fc * eps_lw * olr_diff

    return cre_sw, cre_lw, cre_sw + cre_lw


def regime_radiative_props(lat_deg, is_ocean=True):
    """
    Representative annual-mean radiative background per latitude (Fu-Liou/CERES-consistent):
      S0_mean [W/m^2], T_bg [K] (clear+low-cloud OLR brightness T), alpha_sfc (eff. lower albedo).
    """
    alat = abs(lat_deg)
    # Approximate annual-mean insolation S0(phi) ~ 340*(1 - 0.478*P2(sin phi))
    s2 = np.sin(np.deg2rad(alat)) ** 2
    S0 = 340.0 * (1.0 - 0.478 * 0.5 * (3.0 * s2 - 1.0))
    if alat < 20.0:
        T_bg = 259.0  # ~255 W/m^2 OLR (tropics incl. water vapor & low clouds)
        alpha = 0.20 if is_ocean else 0.28
    elif alat < 35.0:
        T_bg = 260.0  # drier subtropics -> slightly higher OLR
        alpha = 0.22 if is_ocean else 0.30
    elif alat < 60.0:
        T_bg = 252.0  # ~229 W/m^2 midlat storm-track OLR
        alpha = 0.32 if is_ocean else 0.34
    else:
        T_bg = 238.0  # ~182 W/m^2 polar OLR
        alpha = 0.50 if is_ocean else 0.58
    return float(S0), float(T_bg), float(alpha)


def self_test():
    """Sanity-check Method B magnitude and exact Beer (2024) Fig. 8 vs Fig. 7 closure."""
    print("=== Radiative Transfer Kernel Self-Test ===")
    for name, tau, reff, fc, Tc, lat in [
        ("Thin TTL cirrus (tau=0.05)", 0.05, 10e-6, 0.35, 195.0, 5.0),
        ("Mod tropical cirrus (tau=0.3)", 0.30, 20e-6, 0.30, 212.0, 15.0),
        ("Storm-track cirrus (tau=0.6)", 0.60, 25e-6, 0.28, 219.0, 45.0),
        ("Thick anvil (tau=3.0)", 3.00, 30e-6, 0.10, 215.0, 10.0),
    ]:
        S0, Tbg, al = regime_radiative_props(lat)
        sw, lw, net = two_stream_cre(tau, reff, fc, Tc, Tbg, S0, al)
        print(f"  {name:30s}: SW={sw:+6.2f} LW={lw:+6.2f} Net={net:+6.2f} W/m^2 (S0={S0:.0f}, Tbg={Tbg:.0f}, a={al:.2f})")
    print("=== Beer 2024 Zonal Area-Mean Consistency Check (Exact T42 Gauss vs Analytic 0.25/0.50/0.25) ===")
    ga = BEER_DATA["bands_3"]["gauss_area_frac"]
    for i, w in enumerate(BEER_W_CMS):
        gl_gauss = ga["SH"] * BEER_ZONAL_ERF["SH"][i] + ga["TR"] * BEER_ZONAL_ERF["TR"][i] + ga["NH"] * BEER_ZONAL_ERF["NH"][i]
        gl_025 = 0.25 * BEER_ZONAL_ERF["SH"][i] + 0.50 * BEER_ZONAL_ERF["TR"][i] + 0.25 * BEER_ZONAL_ERF["NH"][i]
        print(f"  w={w:4.0f} cm/s: Fig7={BEER_FIG7['ERF_all'][i]:+7.2f} | Fig8(Gauss)={gl_gauss:+7.2f} (diff {gl_gauss-BEER_FIG7['ERF_all'][i]:+6.3f}) | Fig8(0.25/0.50/0.25)={gl_025:+7.2f} mW/m^2")


if __name__ == "__main__":
    self_test()
