"""
Independently constrained ab-initio parameters and experimental T_c trajectories
for Ruddlesden-Popper bilayer nickelates. Zero parameters are fitted to T_c.

Sources for the input tables (locators in solution.md):
  [Yi25]  X.-W. Yi et al., Phys. Rev. B 112, L140504 (2025), arXiv:2505.12733v1
  [Ch26]  W.-Y. Chen et al., arXiv:2511.01801v2 (Nov 2026)
  [Zh26]  J. Zhou, R. Song, H. Lu, arXiv:2608.02261v1 (Aug 2026)
  [Ve26]  D. Verraes et al., arXiv:2502.19501v3 (Feb 2026)
  [Cr23]  V. Christiansson, F. Petocchi, P. Werner, PRL 131, 206501 (2023), arXiv:2306.07931
  [Cx24]  X. Chen et al., Nat. Commun. 15, 9597 (2024), arXiv:2401.12657v1
  [Zd25]  H. Zhong et al., arXiv:2502.03178v5 (2025)
  [Cx26]  X. Chen et al., arXiv:2604.21899v2 (Apr 2026)
  [Li25]  J. Li et al., Natl. Sci. Rev. 12, nwaf220 (2025), arXiv:2404.11369
  [Os26]  M. Osada et al., Nat. Mater. (2026), s41563-026-02695-3, arXiv:2608.17745
  [Lq26]  Q. Li et al., Nat. Commun. 17, 3276 (2026), arXiv:2507.10399
  [Lu26]  Y. Liu et al., arXiv:2603.12196 (2026)
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import brentq


# [Yi25] Table 1 (eV): (P_GPa, sg, tx, tz, txz, tpz, eps_xz)
YI25_TB_BULK_P = [
    (0.0,   'Amam',   -0.397, -0.073, 0.189, -0.618, 0.765),
    (10.0,  'Amam',   -0.475, -0.103, 0.230, -0.664, 0.742),
    (30.0,  'I4/mmm', -0.522, -0.112, 0.265, -0.714, 0.762),
    (50.0,  'I4/mmm', -0.556, -0.125, 0.286, -0.750, 0.772),
    (70.0,  'I4/mmm', -0.582, -0.137, 0.303, -0.780, 0.767),
    (100.0, 'I4/mmm', -0.614, -0.152, 0.324, -0.819, 0.750),
    (150.0, 'I4/mmm', -0.645, -0.167, 0.351, -0.861, 0.742),
]

# [Yi25] Table 1 (eV): (strain_pct, sg, tx, tz, txz, tpz, eps_xz) [U=4 eV]
YI25_TB_STRAIN = [
    (0.0,  'Amam',   -0.397, -0.073, 0.189, -0.618, 0.765),
    (-1.2, 'I4/mmm', -0.461, -0.085, 0.206, -0.643, 0.956),
    (-2.0, 'I4/mmm', -0.468, -0.078, 0.201, -0.650, 1.138),
    (-4.1, 'I4/mmm', -0.470, -0.063, 0.187, -0.667, 1.490),
]
YI25_TB_STRAIN_U2 = (-2.0, 'I4/mmm', -0.474, -0.075, 0.196, -0.633, 0.947)  # Table S1

# [Yi25] Fig. 3(a) TB2J J_perp(P) in eV (S=1/2 convention; anchored to [Cx24] at P=0)
YI25_JPERP_P = np.array([
    [0.0,   0.136],
    [5.4,   0.161],
    [10.0,  0.196],
    [15.3,  0.309],
    [20.3,  0.547],
    [25.3,  0.649],
    [30.5,  0.720],
    [40.3,  0.645],
    [50.4,  0.558],
    [60.4,  0.465],
    [70.3,  0.290],
    [80.0,  0.126],
    [90.4, -0.025],
    [100.0,-0.196],
])

# [Yi25] Fig. 3(b) TB2J J_perp(strain) in eV
YI25_JPERP_STRAIN = np.array([
    [ 1.87, 0.087],
    [ 1.37, 0.101],
    [ 0.66, 0.119],
    [ 0.00, 0.137],
    [-0.54, 0.150],
    [-0.93, 0.182],
    [-1.23, 0.223],
    [-1.53, 0.247],
    [-2.05, 0.288],
    [-2.53, 0.362],
    [-3.13, 0.456],
    [-3.44, 0.494],
    [-4.13, 0.597],
])

def yi_strain_exchange(strain_pct: float) -> float:
    """Interpolate [Yi25] Fig. 3(b) in percent, returning J_perp in eV.

    The digitization runs from tension to compression. Keep the two columns
    paired when ordering by increasing strain, as required by numpy.interp.
    """
    table = YI25_JPERP_STRAIN
    eps, exchange = table[np.argsort(table[:, 0])].T
    if not np.all(np.diff(eps) > 0):
        raise ValueError("Yi strain samples must be distinct")
    if not eps[0] <= strain_pct <= eps[-1]:
        raise ValueError("Strain outside digitized range in percent")
    return float(np.interp(strain_pct, eps, exchange))


# [Ch26] Table 1 (eV): (P, sg, ex, ez, tx, tz, tx2, tz2, tx3, tz3, txz, txz3, tpz, txzp)
CH26_TB_BULK_P = [
    (21.6,  'Fmmm',   0.891, 0.358, -0.493, -0.127, 0.066, -0.027, -0.071, -0.022, 0.240, 0.039, -0.678, -0.021),
    (39.7,  'Fmmm',   0.900, 0.345, -0.522, -0.140, 0.065, -0.023, -0.073, -0.018, 0.253, 0.040, -0.724, -0.026),
    (60.3,  'I4/mmm', 0.975, 0.428, -0.559, -0.155, 0.066, -0.028, -0.079, -0.012, 0.282, 0.042, -0.826, -0.038),
    (80.3,  'I4/mmm', 0.995, 0.465, -0.597, -0.169, 0.064, -0.032, -0.072, -0.016, 0.310, 0.038, -0.876, -0.030),
    (100.0, 'I4/mmm', 1.072, 0.534, -0.642, -0.162, 0.063, -0.020, -0.095, -0.005, 0.294, 0.049, -0.933, -0.055),
]

# [Zh26] Fig. 2 & Fig. 6 digitized: (P_GPa, U_z2_eV, J_H_eV, W_z2_eV, t_z2_eV, m_z2_muB, |J_z2_TB2J|_meV)
ZH26_CRPA_TB2J = np.array([
    [14.1, 4.030, 0.619, 1.274, -0.616, 0.596, 28.24],
    [30.0, 4.179, 0.630, 1.461, -0.664, 0.571, 35.76],
    [45.0, 4.186, 0.629, 1.550, -0.673, 0.546, 43.66],
    [60.0, 4.187, 0.638, 1.632, -0.706, 0.521, 40.73],
    [75.0, 3.918, 0.636, 1.700, -0.741, 0.412, 32.99],
    [90.0, 3.854, 0.629, 1.775, -0.771, 0.381, 14.64],
])

# [Ve26] Fig. 3(c,e) digitized: (P_GPa, t_z_eV, t_x_eV, Delta_cf_eV, U_z_eV, U_x_eV, U_12_eV)
VE26_CRPA = np.array([
    [0.0,   0.55, 0.41, 0.28, 2.55, 2.58, 1.43],
    [5.0,   0.60, 0.44, 0.29, 2.67, 2.74, 1.54],
    [10.0,  0.63, 0.47, 0.31, 3.03, 3.17, 1.89],
    [14.0,  0.64, 0.48, 0.31, 3.25, 3.45, 2.11],
    [18.0,  0.65, 0.49, 0.32, 3.32, 3.52, 2.18],
    [20.0,  0.66, 0.49, 0.32, 3.32, 3.53, 2.20],
    [30.0,  0.68, 0.51, 0.34, 3.38, 3.60, 2.26],
    [40.0,  0.70, 0.53, 0.35, 3.41, 3.62, 2.29],
    [50.0,  0.72, 0.55, 0.37, 3.42, 3.64, 2.29],
    [60.0,  0.74, 0.56, 0.38, 3.47, 3.64, 2.31],
    [70.0,  0.76, 0.57, 0.40, 3.45, 3.59, 2.29],
    [80.0,  0.77, 0.59, 0.41, 3.39, 3.55, 2.24],
    [90.0,  0.79, 0.60, 0.43, 3.32, 3.49, 2.18],
    [100.0, 0.80, 0.61, 0.45, 3.26, 3.43, 2.11],
])

# [Cr23] Table 1 at P = 29.5 GPa (total occupancy = 2 * per-spin)
CR23_OCC_29p5GPA = {
    'DFT':              {'n_x': 0.62, 'n_z': 0.88, 'delta_z': 0.12},
    'DMFT_static_cRPA': {'n_x': 0.64, 'n_z': 0.86, 'delta_z': 0.14},
    'DMFT_dyn_cRPA':    {'n_x': 0.74, 'n_z': 0.76, 'delta_z': 0.24},
    'scGW':             {'n_x': 0.46, 'n_z': 1.04, 'delta_z': -0.04},
}

# [Cx24] Bulk AP RIXS (Fig. 3a-b): J_z*S = 67.18 - 73.89 meV => J_perp(S=1/2) = 0.141 +- 0.007 eV
RIXS_BULK_AP_JPERP_S12 = (0.141, 0.007)

# [Zd25] Strained film AP RIXS (text & Fig. 1g): |J_z(eps)| / |J_z(0)| (convention-independent ratio)
# Text values (|S_i|=1): 44.4 (SLAO -2.0%), 38.1 (LAO -1.2%), 35.0 (bulk 0%), <=24.2 (STO +1.9%) meV
# Consistent with [Cx26] (arXiv:2604.21899v2): magnon dispersion overlaps bulk within ~10 meV across
# LNO/LAO, LNO/SLAO, and oxygen-annealed LPNO/SLAO (with 2x larger damping gamma ~ 40 meV).
RIXS_STRAIN_RATIO = {
    +1.9: (24.2 / 35.0, 2.5 / 35.0),
     0.0: (1.000,       0.030),
    -1.2: (38.1 / 35.0, 1.5 / 35.0),
    -2.0: (44.4 / 35.0, 2.5 / 35.0),
}

# Experimental T_c trajectories (matched criteria explicitly labeled)
EXP_BULK_LI25_ONSET = np.array([
    [10.6, 47.0, 20.0],
    [15.0, 67.7, 15.0],
    [18.2, 83.0,  5.0],
    [20.0, 76.1,  6.0],
    [22.0, 74.4,  6.0],
    [25.0, 71.2,  4.0],
    [30.0, 68.0,  5.0],
    [35.0, 64.4,  4.0],
    [40.0, 57.5,  3.5],
    [45.0, 56.4,  2.5],
    [50.0, 53.4,  2.0],
    [55.0, 50.9,  2.0],
    [65.0, 45.9,  2.0],
    [80.2, 38.0,  2.0],
])

EXP_BULK_LI25_MID = np.array([
    [10.0,  7.2],
    [15.0, 48.3],
    [20.0, 63.4],
    [22.0, 64.7],
    [25.0, 63.6],
    [30.0, 56.7],
    [40.0, 43.9],
    [50.0, 41.2],
    [60.0, 25.9],
    [70.0, 19.9],
    [80.0, 12.4],
])

EXP_BULK_LI25_ZERO = np.array([
    [15.0,  2.3],
    [18.0, 12.0],
    [22.0, 11.6],
    [26.0,  8.2],
    [30.0,  8.2],
    [45.0,  6.1],
    [50.0,  3.4],
])

EXP_FILM_OS26_SM_P = np.array([
    [0.0,  41.0, np.nan],
    [1.0,  42.7, np.nan],
    [4.0,  44.5, np.nan],
    [8.0,  53.9, 35.2],
    [12.0, 65.9, 31.5],
    [16.0, 67.0, 29.7],
    [20.0, 65.0, 28.1],
])

EXP_FILM_OS26_ND_P = np.array([
    [0.0,  42.0, np.nan],
    [1.0,  44.8, np.nan],
    [4.0,  52.4, np.nan],
    [8.0,  61.2, np.nan],
    [12.0, 69.6, 50.0],
    [16.0, 73.0, 49.1],
    [20.0, 68.9, 49.1],
])

# [Os26] Fig. 2(b,c) approximate c-axis (A, +-0.03 A from plot) and exact text T_c^onset (K)
EXP_FILM_OS26_LN_AP = [
    ('Pr', 47.0, 20.73),
    ('Nd', 42.0, 20.67),
    ('Sm', 41.0, 20.51),
    ('Dy', 20.0, 20.14),
    ('Eu', 10.0, 20.13),
    ('Y',   0.0, 19.85),
]

EXP_FILM_LQ26_P_ONSET = np.array([
    [0.0,  35.5],
    [2.0,  45.6],
    [3.5,  52.1],
    [5.0,  58.1],
    [7.0,  60.9],
    [9.0,  61.6],
    [11.0, 58.1],
    [13.0, 55.1],
])

# [Lu26] Fig. 4(f): (delta_O [+-0.05], Tc_onset_K, Tc_50_K)
EXP_FILM_LU26_DOPING = np.array([
    [-0.16, 48.1, 26.0],
    [-0.08, 47.4, 41.8],
    [ 0.00, 44.8, 39.2],
    [ 0.04, 42.0, 30.8],
    [ 0.16, 33.0, 14.5],
    [ 0.21,  0.0,  0.0],
])


def bilayer_tb_occupations(
    tx: float, tz: float, txz: float, tpz: float, eps_xz: float,
    n_tot: float = 1.5,
    tx2: float = 0.0, tz2: float = 0.0, tx3: float = 0.0, tz3: float = 0.0,
    txz3: float = 0.0, txz_perp: float = 0.0,
    nk: int = 96, T_eV: float = 0.01,
) -> dict:
    """Exact (n_x, n_z, delta_z = 1 - n_z, mu, E_gamma_top - E_F) per Ni."""
    k = (np.arange(nk) + 0.5) * np.pi / nk
    kx, ky = np.meshgrid(k, k, indexing='ij')
    cx, cy = np.cos(kx), np.cos(ky)
    c2x, c2y = np.cos(2.0 * kx), np.cos(2.0 * ky)
    ex = eps_xz + 2.0 * tx * (cx + cy) + 4.0 * tx2 * (cx * cy) + 2.0 * tx3 * (c2x + c2y)
    ez = 2.0 * tz * (cx + cy) + 4.0 * tz2 * (cx * cy) + 2.0 * tz3 * (c2x + c2y)
    v = 2.0 * txz * (cx - cy) + 2.0 * txz3 * (c2x - c2y)
    vp = 2.0 * txz_perp * (cx - cy)
    evals, wx = [], []
    for eta in (+1.0, -1.0):
        d1, d2 = ex, ez + eta * tpz
        off = v + eta * vp
        avg, diff = 0.5 * (d1 + d2), 0.5 * (d1 - d2)
        R = np.sqrt(diff * diff + off * off)
        c_m = np.where(R > 1e-12, 0.5 * (1.0 - diff / R), (diff < 0).astype(float))
        evals.extend([(avg - R).ravel(), (avg + R).ravel()])
        wx.extend([c_m.ravel(), (1.0 - c_m).ravel()])
    E, WX = np.concatenate(evals), np.concatenate(wx)
    Nk = nk * nk
    mu = brentq(
        lambda m: float(np.sum(1.0 / (np.exp(np.clip((E - m) / T_eV, -500.0, 500.0)) + 1.0)) / Nk) - n_tot,
        float(E.min()) - 1.0, float(E.max()) + 1.0, xtol=1e-10
    )
    f = 1.0 / (np.exp(np.clip((E - mu) / T_eV, -500.0, 500.0)) + 1.0)
    nx = float(np.sum(f * WX) / Nk)
    nz = float(np.sum(f * (1.0 - WX)) / Nk)
    E_gamma_top = (2.0 * tz * (-2.0) + 4.0 * tz2 + 2.0 * tz3 * 2.0 + tpz) - mu
    return {'n_x': nx, 'n_z': nz, 'delta_z': 1.0 - nz, 'mu': float(mu), 'E_gamma_top': float(E_gamma_top)}


def get_bulk_trajectory(P_grid=None) -> dict:
    """Independently constrained bulk La3Ni2O7 trajectories along hydrostatic pressure P (GPa).
    For P < 14 GPa (Amam phase), U_zh is scaled from U_ve, J_zh uses RIXS 0.141 eV at P=0,
    and dz_ch smoothly connects to Amam delta_z = 0.00 (no gamma pocket, Yang et al. 2024 ARPES).
    """
    if P_grid is None:
        P_grid = np.array([0.0, 10.0, 15.0, 18.0, 22.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0])
    yi_P = np.array([r[0] for r in YI25_TB_BULK_P])
    t_x = np.interp(P_grid, yi_P, [abs(r[2]) for r in YI25_TB_BULK_P])
    t_z = np.interp(P_grid, yi_P, [abs(r[3]) for r in YI25_TB_BULK_P])
    V_tb = np.interp(P_grid, yi_P, [r[4] for r in YI25_TB_BULK_P])
    t_perp = np.interp(P_grid, yi_P, [abs(r[5]) for r in YI25_TB_BULK_P])
    eps_xz = np.interp(P_grid, yi_P, [r[6] for r in YI25_TB_BULK_P])

    ch_P = np.array([r[0] for r in CH26_TB_BULK_P])
    t_x_ch = np.interp(P_grid, ch_P, [abs(r[4]) for r in CH26_TB_BULK_P])
    t2_ch = np.interp(P_grid, ch_P, [r[6] for r in CH26_TB_BULK_P])
    t3_ch = np.interp(P_grid, ch_P, [r[8] for r in CH26_TB_BULK_P])
    dz_ch_raw = [bilayer_tb_occupations(r[4], r[5], r[10], r[12], r[2] - r[3], 1.5,
                                        r[6], r[7], r[8], r[9], r[11], r[13])['delta_z']
                 for r in CH26_TB_BULK_P]
    nx_ch_raw = [1.5 - (1.0 - dz) for dz in dz_ch_raw]
    dz_yi_raw = [bilayer_tb_occupations(r[2], r[3], r[4], r[5], r[6], 1.5)['delta_z']
                 for r in YI25_TB_BULK_P]

    U_ve = np.interp(P_grid, VE26_CRPA[:, 0], VE26_CRPA[:, 4])
    # Extend U_zh below 14.1 GPa via ratio U_ve(P)/U_ve(14.1)
    U_zh_ext_P = np.concatenate([[0.0, 10.0], ZH26_CRPA_TB2J[:, 0]])
    U_zh_ext_V = np.concatenate([
        [4.030 * 2.55 / 3.25, 4.030 * 3.03 / 3.25],
        ZH26_CRPA_TB2J[:, 1]
    ])
    U_zh = np.interp(P_grid, U_zh_ext_P, U_zh_ext_V)

    # Four independently constrained J_perp(P) curves (eV, S=1/2 convention):
    J_yi = np.interp(P_grid, YI25_JPERP_P[:, 0], YI25_JPERP_P[:, 1])
    J_zh8_P = np.concatenate([[0.0], ZH26_CRPA_TB2J[:, 0]])
    J_zh8_V = np.concatenate([[0.141], 8.0 * ZH26_CRPA_TB2J[:, 6] / 1000.0])
    J_zh8 = np.interp(P_grid, J_zh8_P, J_zh8_V)
    J_zh4_V = np.concatenate([[0.141], 4.0 * ZH26_CRPA_TB2J[:, 6] / 1000.0])
    J_zh4 = np.interp(P_grid, J_zh8_P, J_zh4_V)
    SE_ve_raw = 4.0 * VE26_CRPA[:, 1] ** 2 / VE26_CRPA[:, 4]
    J_se_ve = np.interp(P_grid, VE26_CRPA[:, 0], SE_ve_raw * (0.141 / SE_ve_raw[0]))
    # Also scaled Yi25 shape anchored to 2x at peak? No, keep pure unscaled ab-initio curves!

    # Four independently constrained delta_z(P) curves (anchored at 0.00 in Amam P=0):
    dz_yi = np.interp(P_grid, yi_P, dz_yi_raw)
    dz_ch_ext_P = np.concatenate([[0.0, 10.0], ch_P])
    dz_ch_ext_V = np.concatenate([[0.00, 0.01], dz_ch_raw])
    dz_ch = np.interp(P_grid, dz_ch_ext_P, dz_ch_ext_V)
    shift_s = 0.14 - float(np.interp(29.5, ch_P, dz_ch_raw))
    shift_d = 0.24 - float(np.interp(29.5, ch_P, dz_ch_raw))
    # Smooth turn-on in I4/mmm phase (for Amam P=0, gamma pocket is absent: dz ~ 0)
    dz_dmft_s = np.where(P_grid < 12.0, 0.0, dz_ch + shift_s)
    dz_dmft_d = np.where(P_grid < 12.0, 0.0, dz_ch + shift_d)

    return {
        'P': P_grid,
        't_x': t_x, 't_z': t_z, 'V_tb': V_tb, 't_perp': t_perp, 'eps_xz': eps_xz,
        't_x_ch': t_x_ch, 't2_ch': t2_ch, 't3_ch': t3_ch,
        'U_ve': U_ve, 'U_zh': U_zh,
        'J_yi': J_yi, 'J_zh8': J_zh8, 'J_zh4': J_zh4, 'J_se_ve': J_se_ve,
        'dz_yi': dz_yi, 'dz_ch': dz_ch, 'dz_dmft_static': dz_dmft_s, 'dz_dmft_dyn': dz_dmft_d,
        'nx_ch': np.interp(P_grid, ch_P, nx_ch_raw),
    }
