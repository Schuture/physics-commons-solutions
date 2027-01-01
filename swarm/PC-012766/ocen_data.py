"""
Verified observational datasets for Omega Centauri (PC-012766):
1. Stellar kinematics & photometry from OCenKinematics (Banares-Hernandez+2025,
   A&A 693, A104, arXiv:2408.00939; github.com/dadams42/OCenKinematics)
   for three centers: Anderson+2010, Noyola+2008, Noyola+2010.
2. Millisecond pulsar timing:
   - 5 MSPs from Dai+2023 / Banares-Hernandez+2025 (Table 1 of arXiv:2408.00939)
   - 8 timed MSPs (A-E, G, H, K) & all 19 MSP positions (A-S) from TRAPUM 2026
     (Colom i Bernadich+2026, A&A, arXiv:2603.21845, Tables 1, A.1, A.2).
3. Seven central fast-moving stars (A-G) from Haberle+2024 (Nature 631, 285,
   arXiv:2405.06015), Henault-Brunet, Hayduk & Thompson 2026 (arXiv:2612.05975,
   Table A.1), and JWST/NIRSpec line-of-sight velocities from Goold et al. 2026
   (arXiv:2612.17784, Table 1; systemic velocity v_sys = 232.99 +/- 0.06 km/s
   from Nitschai et al. 2023).
"""
import os
import numpy as np

# Exact physical constants (IAU 2015 / CODATA 2018)
G_SI = 6.67430e-11
MSUN_KG = 1.98840987e30
GM_SUN_SI = 1.3271244e20          # m^3 s^-2 (IAU 2015 nominal)
PC_M = 3.0856775814913673e16      # m
KPC_M = 1e3 * PC_M
YR_S = 365.25 * 86400.0           # Julian year in s
C_SI = 299792458.0                # m s^-1
ARCSEC_RAD = np.pi / (180.0 * 3600.0)
ARCMIN_RAD = np.pi / (180.0 * 60.0)
MAS_RAD = ARCSEC_RAD * 1e-3

G_PC_KMS2 = (GM_SUN_SI / PC_M) * 1e-6       # 4.300917270e-3 pc (km/s)^2 Msun^-1
G_KPC_KMS2 = G_PC_KMS2 * 1e-3
K_MU_V = (MAS_RAD * KPC_M / YR_S) * 1e-3    # 4.740470463533348 km/s per (mas/yr * kpc)

DEFAULT_DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "OCenKinematics")

CENTERS = {
    "Anderson2010": (201.69683333, -47.47956944),  # 13:26:47.24, -47:28:46.45
    "Noyola2008":   (201.69184583, -47.47911111),
    "Noyola2010":   (201.69630208, -47.47835389),
}


def hms_to_deg(h, m, s):
    return 15.0 * (h + m / 60.0 + s / 3600.0)


def dms_to_deg(sign, d, m, s):
    return sign * (d + m / 60.0 + s / 3600.0)


def ang_sep_arcsec(ra1_deg, dec1_deg, ra2_deg, dec2_deg):
    r1, d1 = np.deg2rad(ra1_deg), np.deg2rad(dec1_deg)
    r2, d2 = np.deg2rad(ra2_deg), np.deg2rad(dec2_deg)
    sd = np.sin(0.5 * (d2 - d1))
    sr = np.sin(0.5 * (r2 - r1))
    a = sd * sd + np.cos(d1) * np.cos(d2) * sr * sr
    return 2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0))) / ARCSEC_RAD


def load_ocen_kinematics(base_dir=None, center="Anderson2010", dist_kpc=5.429):
    if base_dir is None:
        base_dir = DEFAULT_DATA_DIR
    cmap = {
        "Anderson2010": "Anderson Center",
        "Noyola2008":   "Noyola 2008 Center",
        "Noyola2010":   "Noyola 2010 Center",
    }
    cdir = os.path.join(base_dir, "Stellar kinematic data", cmap[center])
    scale = dist_kpc / 5.2

    pvals = []
    with open(os.path.join(cdir, "Ocen_p0best.txt")) as f:
        for line in f:
            s = line.split("#")[0].strip()
            if s:
                pvals.append(float(s))
    rho_c_arb, r_c_kpc, alpha_p, beta_p, gamma_p = pvals
    photo = {
        "rho_c": rho_c_arb,
        "r_c_pc": r_c_kpc * 1e3 * scale,
        "alpha": alpha_p,
        "beta": beta_p,
        "gamma": gamma_p,
    }

    def parse_disp(fname, is_pm):
        arr = np.loadtxt(os.path.join(cdir, fname))
        R_pc = arr[:, 0] * 1e3 * scale
        sig = arr[:, 4] * (scale if is_pm else 1.0)
        lo = arr[:, 5] * (scale if is_pm else 1.0)
        hi = arr[:, 6] * (scale if is_pm else 1.0)
        err = 0.5 * (hi - lo)
        return {"R_pc": R_pc, "sig": sig, "lo": lo, "hi": hi, "err": err}

    los = parse_disp("Ocen_vel.txt", is_pm=False)
    pmr = parse_disp("Ocen_velpropR.txt", is_pm=True)
    pmt = parse_disp("Ocen_velproptan.txt", is_pm=True)

    vsps_raw = np.loadtxt(os.path.join(cdir, "Ocen_vsps.txt"))
    vsp1 = {"val": vsps_raw[0, 0], "lo": vsps_raw[0, 1], "hi": vsps_raw[0, 2],
            "err": 0.5 * (vsps_raw[0, 2] - vsps_raw[0, 1])}
    vsp2 = {"val": vsps_raw[1, 0] * scale**2, "lo": vsps_raw[1, 1] * scale**2,
            "hi": vsps_raw[1, 2] * scale**2,
            "err": 0.5 * (vsps_raw[1, 2] - vsps_raw[1, 1]) * scale**2}

    return {
        "center": center, "dist_kpc": dist_kpc, "photo": photo,
        "los": los, "pmr": pmr, "pmt": pmt, "vsp1": vsp1, "vsp2": vsp2,
    }


def get_dai2023_pulsars(dist_kpc=5.2, center="Anderson2010"):
    ra_c, dec_c = CENTERS[center]
    rows = [
        ("A", 4.108786192190,  2.738, hms_to_deg(13, 26, 39.6699),  dms_to_deg(-1, 47, 30, 11.641), 2.89,  1.914, 0.011),
        ("B", 4.791869161014, -5.433, hms_to_deg(13, 26, 49.5688),  dms_to_deg(-1, 47, 29, 24.889), 1.14, -3.483, 0.011),
        ("C", 6.867859692327,  0.980, hms_to_deg(13, 26, 55.2219),  dms_to_deg(-1, 47, 30, 11.753), 2.96,  0.344, 0.012),
        ("D", 4.578833468410, -4.110, hms_to_deg(13, 26, 32.7130),  dms_to_deg(-1, 47, 28, 40.053), 3.72, -2.775, 0.012),
        ("E", 4.207717040741,  1.628, hms_to_deg(13, 26, 42.67844), dms_to_deg(-1, 47, 27, 23.999), 2.38,  1.076, 0.011),
    ]
    out = []
    for name, P_ms, Pdot20, ra, dec, R_tab, a9, da9 in rows:
        th_arcsec = ang_sep_arcsec(ra, dec, ra_c, dec_c)
        R_pc = th_arcsec * ARCSEC_RAD * dist_kpc * 1e3
        out.append({
            "name": name, "P_ms": P_ms, "Pdot_s_s": Pdot20 * 1e-20,
            "ra_deg": ra, "dec_deg": dec, "theta_arcmin": th_arcsec / 60.0,
            "R_pc": R_pc, "R_pc_tab": R_tab, "a_obs": a9 * 1e-9, "da_obs": da9 * 1e-9,
        })
    return out


def get_trapum2026_pulsars(dist_kpc=5.494, center="Anderson2010",
                           a_gal_ms2=-1.04e-10, da_gal_ms2=0.208e-10):
    ra_c, dec_c = CENTERS[center]
    rows = [
        ("A", hms_to_deg(13, 26, 39.66801), dms_to_deg(-1, 47, 30, 11.6668),
         4.108786195678,  2.7335e-20, 0.0002e-20, -3.8, 0.3, -5.8, 0.4,  1.91, 0.03),
        ("B", hms_to_deg(13, 26, 49.56780), dms_to_deg(-1, 47, 29, 24.9153),
         4.791869155592, -5.4337e-20, 0.0006e-20, -2.4, 0.5, -9.8, 0.7, -3.70, 0.06),
        ("C", hms_to_deg(13, 26, 55.22016), dms_to_deg(-1, 47, 30, 11.774),
         6.867859693595,  1.0150e-20, 0.0016e-20, -4.1, 0.9, -9.7, 1.5,  0.10, 0.12),
        ("D", hms_to_deg(13, 26, 32.71192), dms_to_deg(-1, 47, 28, 40.0746),
         4.578833464408, -4.1184e-20, 0.0007e-20, -4.3, 0.7, -8.3, 1.1, -2.94, 0.08),
        ("E", hms_to_deg(13, 26, 42.67711), dms_to_deg(-1, 47, 27, 24.0232),
         4.207717042324,  1.6268e-20, 0.0003e-20, -4.0, 0.3, -7.1, 0.5,  1.00, 0.04),
        ("G", hms_to_deg(13, 26, 37.26302), dms_to_deg(-1, 47, 29, 42.7712),
         3.304383288307,  2.7736e-20, 0.0005e-20, -2.7, 0.7, -6.8, 1.0,  2.41, 0.06),
        ("H", hms_to_deg(13, 26, 44.08334), dms_to_deg(-1, 47, 28, 55.0721),
         2.520427914342,  3.9874e-20, 0.0002e-20, -3.7, 0.4, -7.0, 0.6,  4.60, 0.04),
        ("K", hms_to_deg(13, 26, 38.26700), dms_to_deg(-1, 47, 27, 40.5446),
         4.715804827777, -9.077e-21,  0.008e-21,  -2.9, 0.7, -5.8, 1.0, -0.64, 0.05),
    ]
    nu_ddot = {"A": (5.0e-26, 1.0e-26), "H": (7.2e-26, 2.4e-26)}
    mu_to_rads = MAS_RAD / YR_S
    out = []
    for (name, ra, dec, P_ms, Pdot, dPdot, mura, dmura, mudec, dmudec, a_pub9, da_pub9) in rows:
        th_arcsec = ang_sep_arcsec(ra, dec, ra_c, dec_c)
        R_pc = th_arcsec * ARCSEC_RAD * dist_kpc * 1e3
        a_tot = C_SI * Pdot / (P_ms * 1e-3)
        da_tot = C_SI * dPdot / (P_ms * 1e-3)
        mu2 = mura**2 + mudec**2
        dmu2 = 2.0 * np.sqrt((mura * dmura)**2 + (mudec * dmudec)**2)
        d_m = dist_kpc * KPC_M
        a_sh = mu2 * (mu_to_rads**2) * d_m
        da_sh = np.sqrt((dmu2 * (mu_to_rads**2) * d_m)**2 + (a_sh * (0.061 / 5.494))**2)
        a_obs = a_tot - a_sh - a_gal_ms2
        da_obs = np.sqrt(da_tot**2 + da_sh**2 + da_gal_ms2**2)
        out.append({
            "name": name, "P_ms": P_ms, "Pdot_s_s": Pdot,
            "ra_deg": ra, "dec_deg": dec, "theta_arcmin": th_arcsec / 60.0,
            "R_pc": R_pc, "a_obs": a_obs, "da_obs": da_obs,
            "a_pub": a_pub9 * 1e-9, "da_pub": da_pub9 * 1e-9,
            "nu_ddot": nu_ddot.get(name, None),
        })
    return out


def get_all19_msp_radii(dist_kpc=5.494, center="Anderson2010"):
    timed = get_trapum2026_pulsars(dist_kpc=dist_kpc, center=center)
    untimed_arcmin = {
        "F": 1.0, "I": 3.53, "J": 1.80, "L": 3.32, "M": 2.4,
        "N": 2.66, "O": 1.5, "P": 1.0, "Q": 2.3, "R": 3.9, "S": 2.32,
    }
    untimed_R = [th * ARCMIN_RAD * dist_kpc * 1e3 for th in untimed_arcmin.values()]
    return timed, np.array(untimed_R)


V_SYS_KMS = 232.99     # Cluster systemic LOS velocity (Nitschai+2023; Goold+2026)
DV_SYS_KMS = 0.06      # Uncertainty on systemic LOS velocity (Nitschai+2023)


def get_fast_stars(include_goold2026=True, star_e_source="muse"):
    """
    Return the 7 central fast-moving stars (A-G) of Haberle+2024 / HB26.
    When include_goold2026=True (default), populates JWST/NIRSpec cluster-frame
    line-of-sight velocities (v_LOS - 232.99 km/s) and uncertainties from
    Goold et al. (2026, arXiv:2612.17784, Table 1) for Stars A, B, C, and D
    (and optionally Star E if star_e_source="nirspec"; default keeps the
    higher-precision multi-epoch MUSE velocity for Star E from Nitschai+2023 / HB26).
    """
    v_a = (286.05 - V_SYS_KMS) if include_goold2026 else None
    dv_a = float(np.hypot(23.51, DV_SYS_KMS)) if include_goold2026 else None
    v_b = (233.10 - V_SYS_KMS) if include_goold2026 else None
    dv_b = float(np.hypot(3.32, DV_SYS_KMS)) if include_goold2026 else None
    v_c = (148.29 - V_SYS_KMS) if include_goold2026 else None
    dv_c = float(np.hypot(5.43, DV_SYS_KMS)) if include_goold2026 else None
    v_d = (190.53 - V_SYS_KMS) if include_goold2026 else None
    dv_d = float(np.hypot(10.49, DV_SYS_KMS)) if include_goold2026 else None

    if include_goold2026 and star_e_source == "nirspec":
        v_e = 238.81 - V_SYS_KMS
        dv_e = float(np.hypot(6.76, DV_SYS_KMS))
    else:
        v_e = +28.9
        dv_e = float(np.hypot(2.7, 0.21))

    return [
        {"name": "A", "baseline": True,
         "dra_as": -0.260, "ddec_as": -0.051, "r_proj_as": 0.265,
         "mu_ra": 3.563, "dmu_ra": 0.038, "mu_dec": 2.564, "dmu_dec": 0.055,
         "acc_ra": -6.9e-3, "dacc_ra": 8.3e-3, "acc_dec": 8.5e-3, "dacc_dec": 9.8e-3,
         "v2d_pub": 113.0, "dv2d_pub": 1.1, "v_los": v_a, "dv_los": dv_a},
        {"name": "B", "baseline": False,
         "dra_as": +0.135, "ddec_as": -0.520, "r_proj_as": 0.537,
         "mu_ra": 2.167, "dmu_ra": 0.182, "mu_dec": 1.415, "dmu_dec": 0.081,
         "acc_ra": +70.2e-3, "dacc_ra": 23.9e-3, "acc_dec": +22.8e-3, "dacc_dec": 15.7e-3,
         "v2d_pub": 66.6, "dv2d_pub": 4.1, "v_los": v_b, "dv_los": dv_b},
        {"name": "C", "baseline": True,
         "dra_as": -0.476, "ddec_as": +0.728, "r_proj_as": 0.870,
         "mu_ra": 1.117, "dmu_ra": 0.127, "mu_dec": 3.514, "dmu_dec": 0.056,
         "acc_ra": +2.8e-3, "dacc_ra": 33.3e-3, "acc_dec": -6.0e-3, "dacc_dec": 12.3e-3,
         "v2d_pub": 94.9, "dv2d_pub": 1.7, "v_los": v_c, "dv_los": dv_c},
        {"name": "D", "baseline": True,
         "dra_as": +0.003, "ddec_as": +0.886, "r_proj_as": 0.886,
         "mu_ra": 2.559, "dmu_ra": 0.082, "mu_dec": -1.617, "dmu_dec": 0.061,
         "acc_ra": +35.7e-3, "dacc_ra": 17.7e-3, "acc_dec": -19.4e-3, "dacc_dec": 16.2e-3,
         "v2d_pub": 77.9, "dv2d_pub": 2.0, "v_los": v_d, "dv_los": dv_d},
        {"name": "E", "baseline": True,
         "dra_as": +1.155, "ddec_as": -0.666, "r_proj_as": 1.333,
         "mu_ra": -2.149, "dmu_ra": 0.025, "mu_dec": 1.638, "dmu_dec": 0.037,
         "acc_ra": +7.2e-3, "dacc_ra": 4.2e-3, "acc_dec": -0.9e-3, "dacc_dec": 7.5e-3,
         "v2d_pub": 69.6, "dv2d_pub": 0.8,
         "v_los": v_e, "dv_los": dv_e},
        {"name": "F", "baseline": True,
         "dra_as": +2.139, "ddec_as": +1.105, "r_proj_as": 2.408,
         "mu_ra": 0.436, "dmu_ra": 0.017, "mu_dec": -2.584, "dmu_dec": 0.016,
         "acc_ra": +5.2e-3, "dacc_ra": 3.8e-3, "acc_dec": -1.5e-3, "dacc_dec": 3.8e-3,
         "v2d_pub": 67.4, "dv2d_pub": 0.4,
         "v_los": -0.3, "dv_los": float(np.hypot(4.0, 0.21))},
        {"name": "G", "baseline": False,
         "dra_as": -1.702, "ddec_as": +1.839, "r_proj_as": 2.506,
         "mu_ra": -1.317, "dmu_ra": 0.098, "mu_dec": 2.207, "dmu_dec": 0.062,
         "acc_ra": -19.7e-3, "dacc_ra": 26.7e-3, "acc_dec": +17.3e-3, "dacc_dec": 17.0e-3,
         "v2d_pub": 66.2, "dv2d_pub": 1.9, "v_los": None, "dv_los": None},
    ]
