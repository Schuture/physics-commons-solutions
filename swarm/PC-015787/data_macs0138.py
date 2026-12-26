"""Published observational data for MACS J0138.0-2155 (SNe Encore & Requiem)
and PLCK G165.7+67.0 (SN H0pe).

Sources (all opened directly during this study):
- Ertl et al. (2025), A&A 702, A157, arXiv:2503.09718 (.tex source for Table 4,
  Table 7, Table 10, Table 11; verified against \\phantom{$-$} rendering).
- Granata et al. (2025), A&A 697, A94, arXiv:2412.13250 (Table 1: stellar
  velocity dispersions of 14 cluster members incl. BCG + 2 LOS galaxies).
- Pierel et al. (2026), ApJ 998, 219, arXiv:2509.12301 (Sec. IV.3.3, Table 3,
  Table 5: SN Encore time delay and absolute magnifications).
- Suyu et al. (2026), A&A 708, A291, arXiv:2509.12319 (Tables 5 & 6: seven-model
  blind predictions for SNe Encore and Requiem).
- Pascale et al. (2025), ApJ 979, 13, arXiv:2403.18902 (Tables 1 & 2: SN H0pe
  7-model predictions and photometric/spectroscopic measurements).

Coordinate convention:
- (x, y) in arcseconds relative to BCG at (RA, Dec) = (24.51570318, -21.92547911) deg.
- +x is West, +y is North (matching Ertl+2025 Tables 4, 6, 10, 11 and Suyu+2026
  Tables 5, 6). Note: arXiv HTML mis-renders \\phantom{$-$} in Ertl Table 4 as a
  minus sign; values here are taken directly from 2503.09718.tex.
"""

import math
import numpy as np

# ---------------------------------------------------------------------------
# MACS J0138.0-2155: Cluster & Cosmology
# ---------------------------------------------------------------------------
Z_D_M0138 = 0.336
Z_FG_M0138 = 0.309
Z_BG_M0138 = 0.371
Z_REF_SN = 1.949
H0_FID = 70.0
OM_FID = 0.3
OL_FID = 0.7
RA_BCG_DEG = 24.51570318
DEC_BCG_DEG = -21.92547911


def radec_to_xy_wn(ra_deg: float, dec_deg: float) -> tuple[float, float]:
    """Convert (RA, Dec) in deg to (x_West, y_North) in arcsec relative to BCG."""
    dx_w = -(ra_deg - RA_BCG_DEG) * math.cos(math.radians(DEC_BCG_DEG)) * 3600.0
    dy_n = (dec_deg - DEC_BCG_DEG) * 3600.0
    return dx_w, dy_n


# Ertl et al. (2025) Table 4: 23 gold multiple images from 8 systems (4 distinct z_s).
# Elliptical uncertainty format: (sigma_major [arcsec], sigma_minor [arcsec], PA [deg EoN]).
GOLD_SYSTEMS = [
    {
        "name": "1_Encore",
        "z_s": 1.949,
        "images": [
            {"id": "1a", "x": 8.396, "y": -16.065, "smaj": 0.04, "smin": 0.04, "pa": 0.0},
            {"id": "1b", "x": 0.233, "y": -17.864, "smaj": 0.04, "smin": 0.04, "pa": 0.0},
        ],
    },
    {
        "name": "2_Requiem",
        "z_s": 1.949,
        "images": [
            {"id": "2a", "x": 11.329, "y": -15.482, "smaj": 0.08, "smin": 0.08, "pa": 0.0},
            {"id": "2b", "x": 1.955, "y": -18.604, "smaj": 0.08, "smin": 0.08, "pa": 0.0},
            {"id": "2c", "x": 18.843, "y": -6.677, "smaj": 0.08, "smin": 0.08, "pa": 0.0},
        ],
    },
    {
        "name": "3_Host",
        "z_s": 1.949,
        "images": [
            {"id": "3a", "x": 8.379, "y": -15.899, "smaj": 0.08, "smin": 0.04, "pa": 135.0},
            {"id": "3b", "x": -2.355, "y": -17.445, "smaj": 0.16, "smin": 0.04, "pa": 80.0},
            {"id": "3c", "x": 19.378, "y": -1.900, "smaj": 0.04, "smin": 0.08, "pa": 90.0},
            {"id": "3d", "x": -6.343, "y": 7.713, "smaj": 0.06, "smin": 0.12, "pa": 135.0},
            {"id": "3e", "x": -0.500, "y": 0.679, "smaj": 0.06, "smin": 0.12, "pa": 118.0},
        ],
    },
    {
        "name": "4.1_OII",
        "z_s": 0.767,
        "images": [
            {"id": "4.1a", "x": 1.959, "y": 8.454, "smaj": 0.6, "smin": 0.4, "pa": 75.3},
            {"id": "4.1b", "x": -3.720, "y": 7.260, "smaj": 0.6, "smin": 0.4, "pa": 154.6},
            {"id": "4.1c", "x": -8.870, "y": -3.653, "smaj": 0.6, "smin": 0.4, "pa": 45.0},
            {"id": "4.1d", "x": 3.488, "y": -2.648, "smaj": 0.6, "smin": 0.6, "pa": 0.0},
        ],
    },
    {
        "name": "4.2_OII",
        "z_s": 0.767,
        "images": [
            {"id": "4.2a", "x": 2.340, "y": 8.266, "smaj": 0.2, "smin": 0.08, "pa": 62.1},
            {"id": "4.2b", "x": -8.949, "y": -3.570, "smaj": 0.2, "smin": 0.08, "pa": 26.7},
        ],
    },
    {
        "name": "4.3_OII",
        "z_s": 0.767,
        "images": [
            {"id": "4.3a", "x": -0.003, "y": 8.193, "smaj": 0.6, "smin": 0.3, "pa": 84.5},
            {"id": "4.3b", "x": -2.038, "y": 7.959, "smaj": 0.6, "smin": 0.3, "pa": 117.8},
        ],
    },
    {
        "name": "5_Lya",
        "z_s": 3.152,
        "images": [
            {"id": "5a", "x": -7.844, "y": -0.313, "smaj": 0.5, "smin": 0.3, "pa": 106.8},
            {"id": "5b", "x": 24.787, "y": 9.526, "smaj": 0.4, "smin": 0.4, "pa": 0.0},
            {"id": "5c", "x": -3.677, "y": -0.662, "smaj": 0.5, "smin": 0.3, "pa": 51.4},
        ],
    },
    {
        "name": "6_Lya",
        "z_s": 3.420,
        "images": [
            {"id": "6a", "x": 26.135, "y": 4.617, "smaj": 0.4, "smin": 0.4, "pa": 0.0},
            {"id": "6b", "x": -5.773, "y": 1.846, "smaj": 0.4, "smin": 0.4, "pa": 0.0},
        ],
    },
]

# Ertl et al. (2025) Table 10: baseline model (single-plane, circular uncertainties)
# medians and fixed component locations.
ERTL_BASELINE_FIXED_GALAXIES = [
    # (name, x_W, y_N, theta_E_inf [arcsec], r_t [arcsec])
    ("BCG", 0.0, 0.0, 3.16, 33.0),
    ("G1_116", 0.314, 9.819, 1.60, 1.0),
    ("JF1", 19.094, -13.361, 0.13, 5.0),
    ("JF2", -5.114, 6.941, 0.57, 5.0),
    ("JF3", -1.649, 2.597, 1.40, 5.0),
    ("FG", -0.868, -16.564, 0.18, 8.0),
    ("BG", 6.871, 3.843, 1.64, 14.0),
]

ERTL_BASELINE_HALOS = {
    "DM1": {"x": 0.1, "y": -1.1, "q": 0.63, "pa": 45.0, "theta_E": 21.4, "r_c": 6.6},
    "DM2": {"x": 19.0, "y": -20.0, "q": 0.50, "pa": 148.0, "theta_E": 25.0, "r_c": 50.0},
}

# Granata et al. (2025) Table 1: stellar velocity dispersions (km/s).
# BCG extracted in circular aperture R_ap = 0.6 arcsec (Sec. 4.1).
# 13 cluster members extracted via F814W light-weighted 1.5 arcsec aperture (~R_e).
GRANATA_BCG = {
    "id_phot": 0, "id_muse": 827, "ra": 24.5157373, "dec": -21.9254784,
    "sigma_v": 321.9, "dsigma_v": 16.1, "r_ap_arcsec": 0.6,
}

GRANATA_MEMBERS = [
    # (id_phot, id_muse, ra, dec, sigma_v, dsigma_v)
    (55, 895, 24.5162254, -21.9326011, 114.7, 4.4),
    (58, 930, 24.5078679, -21.9329074, 97.1, 5.2),
    (69, 1032, 24.5090052, -21.9312181, 157.2, 5.3),
    (78, 1127, 24.5149459, -21.9276509, 148.0, 3.9),
    (102, 1210, 24.5213768, -21.9239768, 176.4, 3.1),
    (90, 1211, 24.5076178, -21.9271544, 88.0, 7.9),
    (115, 1308, 24.5114284, -21.9213096, 210.5, 3.1),
    (191, 1386, 24.5214401, -21.9183725, 175.5, 2.5),
    (203, 1433, 24.5164250, -21.9212544, 161.3, 3.4),
    (116, 1457, 24.5156388, -21.9227696, 155.1, 5.0),
    (154, 1498, 24.5129692, -21.9203716, 137.3, 2.9),
    (193, 1631, 24.5153499, -21.9192529, 214.8, 4.1),
    (156, 1633, 24.5162417, -21.9200615, 171.0, 5.2),
]

GRANATA_LOS = [
    # Background galaxies from Granata Table 1 (ID 82 is the z=0.371 BG galaxy in Ertl)
    (51, 751, 24.5201843, -21.9325380, 141.6, 3.7),
    (82, 873, 24.5136363, -21.9244078, 237.7, 1.8),
]

# Ertl et al. (2025) Table 7 (iso_halo / baseline comparison values at z_s = 1.949)
ERTL_TABLE7_ISO = {
    "1a": (0.75, 0.31),
    "1b": (0.66, 0.30),
    "1c": (0.63, 0.25),
    "1d": (1.08, 0.62),
}

# Pierel et al. (2026) arXiv:2509.12301, Sec. IV.3.3, Table 3, Table 5
SN_ENCORE_OBS = {
    # Final time delay (days), dt_{1b,1a} = t_1b - t_1a
    "dt_1b1a": -39.8,
    "dt_1b1a_plus": 3.9,
    "dt_1b1a_minus": 3.3,
    # Raw photometric absolute magnifications (Sec. IV.3.3, pre-micro/milli)
    "mu_1a_phot": 21.8, "mu_1a_phot_plus": 1.2, "mu_1a_phot_minus": 1.3,
    "mu_1b_phot": 32.4, "mu_1b_phot_plus": 2.4, "mu_1b_phot_minus": 2.2,
    # Full absolute magnifications incl. microlensing + millilensing (Table 5)
    "mu_1a_full": 21.8, "mu_1a_full_plus": 9.3, "mu_1a_full_minus": 8.6,
    "mu_1b_full": 32.4, "mu_1b_full_plus": 11.1, "mu_1b_full_minus": 11.0,
    # Additional systematic breakdown (Table 3)
    "dmu_1a_micro": (-4.2, 9.3),
    "dmu_1b_micro": (-5.9, 7.1),
    "dmu_1a_milli": (-6.2, 6.2),
    "dmu_1b_milli": (-9.2, 9.2),
}

# Suyu et al. (2026) arXiv:2509.12319, Tables 5 & 6 (H0=70, Om=0.3, flat LCDM)
SUYU_GLEE_BASELINE_PREDS = {
    "1a": {"x": 8.41, "y": -16.07, "mu": -26.6},
    "1b": {"x": 0.22, "y": -17.86, "mu": 39.6, "dt_1a": -36.9},
    "1c": {"x": 19.48, "y": -2.64, "mu": 11.0, "dt_1a": -340.0},
    "1d": {"x": -6.14, "y": 7.66, "mu": -2.6, "dt_1a": 3143.0},
    "2a": {"x": 11.29, "y": -15.49, "mu": -33.8},
    "2b": {"x": 2.01, "y": -18.62, "mu": 23.8, "dt_2a": -49.7},
    "2c": {"x": 18.86, "y": -6.64, "mu": 14.9, "dt_2a": -86.3},
    "2d": {"x": -4.23, "y": 5.80, "mu": -2.3, "dt_2a": 3850.0},  # abstract range 3700-4000
}

# ---------------------------------------------------------------------------
# PLCK G165.7+67.0 (SN H0pe): Pascale et al. (2025) arXiv:2403.18902, Table 1
# All model time delays in days at H0_fid = 70 km/s/Mpc.
# ---------------------------------------------------------------------------
H0PE_MODELS = [
    # (id, name, dt_ab, err_p, err_m, dt_cb, err_p, err_m, mu_a, err_p, err_m, mu_b, err_p, err_m, mu_c, err_p, err_m)
    (1, "GLAFIC",          -105.18,  5.16,  7.89, -50.71,  3.37,  5.09,  8.02, 0.64, 0.57, 12.23, 1.30, 1.51,  9.32, 0.80, 0.87),
    (2, "Zitrin-analytic", -105.52,  5.09,  6.32, -41.06, 14.27, 13.19, 11.25, 1.05, 0.90, 16.03, 1.77, 1.81, 14.48, 1.91, 1.65),
    (3, "LENSTOOL",        -102.68,  6.47,  6.80, -54.09,  3.18,  3.76,  8.75, 1.01, 0.60, 11.32, 1.29, 1.14, 10.47, 1.14, 0.74),
    (4, "MARS",            -136.27, 20.23, 20.32, -63.72, 29.24, 28.46,  6.82, 0.50, 0.44,  9.17, 0.80, 0.72,  7.55, 0.86, 0.70),
    (5, "Model5_ref16",    -112.25,  6.43,  6.57, -53.35,  2.71,  2.99,  6.52, 0.24, 0.22, 10.35, 0.46, 0.41,  6.68, 0.24, 0.22),
    (6, "WSLAP+",          -273.35, 95.30, 95.30, 342.75, 92.54, 92.54, 16.38, 0.71, 0.71, 47.54, 3.23, 3.23, 33.35, 0.74, 0.74),
    (7, "Zitrin-LTM",       -96.45,  5.41,  5.85, -27.64,  6.52,  4.80,  5.66, 0.15, 0.14,  9.77, 0.47, 0.51,  8.80, 0.67, 0.46),
]

H0PE_OBS_PHOT = {
    "dt_ab": (-116.60, 10.83, 9.29),
    "dt_cb": (-48.30, 3.58, 3.97),
    "mu_a": (4.43, 1.52, 1.60),
    "mu_b": (8.00, 3.42, 2.34),
    "mu_c": (6.43, 1.25, 1.13),
}

H0PE_OBS_SPEC = {
    "dt_ab": (-122.0, 43.7, 43.8),
    "dt_cb": (-49.3, 12.2, 14.7),
    "mu_a": (10.93, 8.63, 5.16),
    "mu_b": (13.22, 7.49, 2.33),
    "mu_c": (7.14, 1.53, 1.66),
}

# Published Pascale et al. (2025) headline posteriors (km/s/Mpc) for cross-check
H0PE_PUBLISHED = {
    "TD_only": (71.8, 9.2, 8.1),
    "phot_only": (76.7, 15.5, 6.7),
    "phot_spec": (75.7, 8.1, 5.5),
}


def get_flat_images():
    """Return stacked arrays of all 23 gold images and their inverse covariance matrices."""
    xs, ys, z_s, sys_idx, ids, inv_covs = [], [], [], [], [], []
    for k, sys in enumerate(GOLD_SYSTEMS):
        for im in sys["images"]:
            xs.append(im["x"])
            ys.append(im["y"])
            z_s.append(sys["z_s"])
            sys_idx.append(k)
            ids.append(im["id"])
            # Ertl Eq. (16)-(17): PA measured counterclockwise from +y axis (east of north).
            # In (+x=West, +y=North), east is -x, so counterclockwise from +y points to (-sin phi, cos phi).
            # Therefore major axis aligns with (-sin phi, cos phi) and minor axis with (cos phi, sin phi).
            phi = math.radians(im["pa"])
            c, s = math.cos(phi), math.sin(phi)
            R = np.array([[c, -s], [s, c]])
            C_diag = np.diag([im["smin"] ** 2, im["smaj"] ** 2])
            C = R @ C_diag @ R.T
            inv_covs.append(np.linalg.inv(C))
    return (
        np.array(xs, dtype=float),
        np.array(ys, dtype=float),
        np.array(z_s, dtype=float),
        np.array(sys_idx, dtype=int),
        ids,
        np.array(inv_covs, dtype=float),
    )
