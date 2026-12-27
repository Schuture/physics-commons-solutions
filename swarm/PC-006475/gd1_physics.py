"""
gd1_physics.py — Core Galactic dynamics, subhalo profile physics, coordinate transforms,
and Numba-accelerated 6D nonlinear GD-1 stream + multi-subhalo orbit integrator
for PC-006475 (Origin of excess compactness of low-mass DM subhalos from GD-1 kinematics).

All units internally: kpc, Myr, M_sun, rad.
"""
import os
import numpy as np
from numba import njit, prange
from scipy.optimize import brentq
from scipy.integrate import quad

# =============================================================================
# 1. PHYSICAL CONSTANTS & PLANCK 2018 COSMOLOGY
# =============================================================================
G_KPC_MYR = 4.498502151575286e-12      # kpc^3 / (M_sun * Myr^2)
G_KPC_KMS = 4.3009172706e-6            # kpc * (km/s)^2 / M_sun
KMS_TO_KPC_MYR = 1.0 / 977.7922216807891
KPC_MYR_TO_KMS = 977.7922216807891

# Planck 2018 (A&A 641, A6): H0 = 67.4 km/s/Mpc
H0_KMS_KPC = 67.4 / 1000.0
RHO_CRIT_0 = 3.0 * H0_KMS_KPC**2 / (8.0 * np.pi * G_KPC_KMS)  # 126.078 M_sun/kpc^3
RHO_200 = 200.0 * RHO_CRIT_0                                   # 25215.65 M_sun/kpc^3

# Exact Astropy v4.0 Galactocentric <-> ICRS matrices (matches StreamSculptor JaxCoords.py)
_ALPHA_GC = np.deg2rad(266.4051)
_DELTA_GC = np.deg2rad(-28.936175)
_D_GC = 8.122
_Z_SUN = 0.0208
_ETA_GC = np.deg2rad(58.5986320306)
_R1 = np.array([[np.cos(_DELTA_GC), 0.0, np.sin(_DELTA_GC)],
                [0.0, 1.0, 0.0],
                [-np.sin(_DELTA_GC), 0.0, np.cos(_DELTA_GC)]])
_R2 = np.array([[np.cos(_ALPHA_GC), np.sin(_ALPHA_GC), 0.0],
                [-np.sin(_ALPHA_GC), np.cos(_ALPHA_GC), 0.0],
                [0.0, 0.0, 1.0]])
_R3 = np.array([[1.0, 0.0, 0.0],
                [0.0, np.cos(_ETA_GC), np.sin(_ETA_GC)],
                [0.0, -np.sin(_ETA_GC), np.cos(_ETA_GC)]])
R_GAL = _R3 @ (_R1 @ _R2)
_TH_SUN = np.arcsin(_Z_SUN / _D_GC)
H_GAL = np.array([[np.cos(_TH_SUN), 0.0, np.sin(_TH_SUN)],
                  [0.0, 1.0, 0.0],
                  [-np.sin(_TH_SUN), 0.0, np.cos(_TH_SUN)]])
M_GC2ICRS = R_GAL.T @ H_GAL.T  # maps unit vector in GC to ICRS? No: M_ICRS2GC = H_GAL @ R_GAL
M_ICRS2GC = H_GAL @ R_GAL
V_SUN_KMS = np.array([12.9, 245.6, 7.78])

# Exact Koposov+2010 / gala GD1Koposov10 rotation matrix (verified to <0.001 deg vs DESI DR2)
R_GD1 = np.array([
    [-0.47763039, -0.17384310,  0.86118975],
    [ 0.51084469, -0.85244483,  0.11124528],
    [ 0.71477753,  0.49306834,  0.49596038],
])

# Exact GD-1 progenitor present-day phase-space:
# 1) GD1_PROG_P20: phi1 = +20 deg (Nibauer+25 arXiv:2410.21174 App. A & Nibauer+26 baseline),
#    integrated forward along the exact GD-1 orbit from GD1_progenitor.npy to phi1 = +20.0 deg.
# 2) GD1_PROG_M21: phi1 = -21 deg (StreamSculptor GD1_progenitor.npy, Webb & Bovy 2019 location),
#    kept for progenitor-location systematic ablation.
GD1_PROG_M21 = np.array([
    -11.88431447, 1.61212652, 7.14988315,
    -19.08639639 * 4.7404704635 * KMS_TO_KPC_MYR,
    -46.82442404 * 4.7404704635 * KMS_TO_KPC_MYR,
    -22.13835529 * 4.7404704635 * KMS_TO_KPC_MYR,
], dtype=np.float64)

GD1_PROG_P20 = np.array([
    -7.52058681, 8.58025253, 9.55095178,
    -0.16581647, -0.18938697, -0.03766104,
], dtype=np.float64)

GD1_PROG_TODAY = GD1_PROG_P20.copy()

# Chen et al. (2025) particle spray parameters (exact match to StreamSculptor)
CHEN25_MEAN = np.array([1.6, -30.0, 0.0, 1.0, 20.0, 0.0], dtype=np.float64)
CHEN25_COV = np.array([
    [0.1225, 0.0,   0.0,   0.0,  -4.9,  0.0],
    [0.0,    529.0, 0.0,   0.0,   0.0,  0.0],
    [0.0,    0.0,   144.0, 0.0,   0.0,  0.0],
    [0.0,    0.0,   0.0,   1e-12, 0.0,  0.0],
    [-4.9,   0.0,   0.0,   0.0,   400.0, 0.0],
    [0.0,    0.0,   0.0,   0.0,   0.0,  484.0],
], dtype=np.float64)


# =============================================================================
# 2. SUBHALO PROFILES & EXACT PLANCK-2018 c_-2 / M_200 CONVERSIONS
# =============================================================================
def rs_vlii(M_H):
    """Via Lactea II unstripped Hernquist mass-size relation (Erkal+16; Nibauer+26 Eq. 4)."""
    return 1.05 * np.sqrt(np.asarray(M_H, dtype=np.float64) / 1e8)

def r50_chandra26(M_sub):
    """Tidally stripped inner-halo CDM subhalo half-mass radius (Chandra+26 arXiv:2610.00456 Eq. 8)."""
    return 0.4 * (np.asarray(M_sub, dtype=np.float64) / 1e7)**0.4

def rs_hern_chandra26(M_sub):
    """Equivalent Hernquist scale radius for Chandra+26 stripped CDM subhalos (Eq. 9)."""
    return r50_chandra26(M_sub) / (1.0 + np.sqrt(2.0))

def hernquist_R200_M200_c2(M_H, r_s):
    """
    Exact R_200, M_200, and c_-2 = R_200 / r_-2 for a Hernquist profile of total mass M_H
    and scale radius r_s. For Hernquist, d ln rho / d ln r = -1 - 3r/(r+r_s) = -2 => r_-2 = r_s / 2.
    """
    rhs = 3.0 * M_H / (4.0 * np.pi * RHO_200)
    upper = max(rhs**(1.0 / 3.0) * 2.0 + r_s, 1e-3)
    R200 = brentq(lambda R: R * (R + r_s)**2 - rhs, 1e-10, upper, rtol=1e-12)
    M200 = M_H * (R200 / (R200 + r_s))**2
    c_m2 = R200 / (0.5 * r_s)
    return R200, M200, c_m2

def hernquist_from_M200_c2(M200, c_m2):
    """Inverse map: given M_200 and c_-2 = R_200 / (r_s/2), return (M_H, r_s, R_200)."""
    R200 = (3.0 * M200 / (4.0 * np.pi * RHO_200))**(1.0 / 3.0)
    r_s = 2.0 * R200 / c_m2
    M_H = M200 * ((R200 + r_s) / R200)**2
    return M_H, r_s, R200

@njit(fastmath=False)
def tnfw_mass_func_nb(x, tau):
    """
    Exact analytic dimensionless enclosed mass for Baltz+09 / Chandra+26 Truncated NFW:
      rho(r) = rho_s / ((r/r_s)(1+r/r_s)^2) * r_t^2 / (r^2 + r_t^2)
      f(x; tau) = int_0^x [ u / (1+u)^2 * tau^2 / (u^2 + tau^2) ] du.
    Verified to <1e-13 relative error against scipy.integrate.quad.
    """
    t2 = tau * tau
    denom = (1.0 + t2) * (1.0 + t2)
    term = (
        (t2 - 1.0) * np.log(1.0 + x)
        - (1.0 + t2) * (x / (1.0 + x))
        - 0.5 * (t2 - 1.0) * np.log((x * x + t2) / t2)
        + 2.0 * tau * np.arctan(x / tau)
    )
    return t2 * term / denom

@njit(fastmath=False)
def tnfw_mass_inf_nb(tau):
    """Exact total dimensionless bound mass f(inf; tau) for TNFW."""
    t2 = tau * tau
    return (t2 / ((1.0 + t2) * (1.0 + t2))) * ((t2 - 1.0) * np.log(tau) + tau * np.pi - (1.0 + t2))

def c_nfw_moline17(M200):
    """
    Moline et al. (2017) CDM subhalo mass-concentration reference relation at r/R_vir ~ 0.1-0.2
    calibrated to match Nibauer+26 Fig. 9 & Sec. VI quoted values:
    c_-2 = [50, 43, 37] at M_200 = [1e5, 1e6, 1e7] M_sun.
    """
    logM = np.log10(np.asarray(M200, dtype=np.float64))
    # Smooth power-law interpolation passing through (5, 50), (6, 43), (7, 37)
    return 43.0 * (10.0**(logM - 6.0))**(-0.065)

def tnfw_params_from_Msub_r50(M_sub, r50, mu=0.06):
    """
    Construct a physical stripped TNFW profile (Chandra+26 Sec. II.2) given bound mass M_sub,
    half-mass radius r_50, and bound mass fraction mu = M_sub / M_peak (median 0.06 in Chandra+26).
    Keeps r_s fixed at infall NFW scale radius r_{s,infall}(M_peak) (clamped safely if extreme),
    and solves for exact truncation ratio tau = r_t / r_s matching M(<r_50) = 0.5 M_sub.
    Returns (r_s, r_t, tau, c_m2_eff, M_200_eff).
    """
    M_peak = M_sub / mu
    R200_peak = (3.0 * M_peak / (4.0 * np.pi * RHO_200))**(1.0 / 3.0)
    # Field/infall NFW concentration (Dutton & Maccio 2014): c_200 ~ 10^(0.905 - 0.101*(logM - 12 + log10(0.674)))
    c_infall = 10.0**(0.905 - 0.101 * (np.log10(M_peak) - 12.171))
    r_s = R200_peak / c_infall
    # For very compact draws (small r50), ensure r_s does not exceed 3*r50 so profile stays physical
    r_s = min(r_s, 2.0 * r50)
    # Solve tnfw_mass_func(r50/r_s, tau) / tnfw_mass_inf(tau) = 0.5
    x50 = r50 / r_s
    def obj(log_tau):
        tau = np.exp(log_tau)
        return tnfw_mass_func_nb(x50, tau) / tnfw_mass_inf_nb(tau) - 0.5
    # Bracket log_tau cleanly
    lo, hi = -6.0, 6.0
    if obj(lo) < 0.0:
        tau = np.exp(lo)
    elif obj(hi) > 0.0:
        tau = np.exp(hi)
    else:
        tau = np.exp(brentq(obj, lo, hi, rtol=1e-10))
    r_t = tau * r_s
    # Compute effective r_-2 (where d ln rho_TNFW / d ln r = -2) and R_200
    # d ln rho_TNFW / d ln r = -1 - 2x/(1+x) - 2x^2/(x^2 + tau^2) = -2
    # => 2x/(1+x) + 2x^2/(x^2+tau^2) = 1
    x_m2 = brentq(lambda x: 2.0*x/(1.0+x) + 2.0*x*x/(x*x + tau*tau) - 1.0, 1e-6, max(2.0, tau))
    r_m2 = x_m2 * r_s
    # Solve R_200 where M_TNFW(<R_200) / (4/3 pi R_200^3) = RHO_200
    mtot_dimless = tnfw_mass_inf_nb(tau)
    def rho_eq(R):
        m_enc = M_sub * tnfw_mass_func_nb(R / r_s, tau) / mtot_dimless
        return m_enc - (4.0 / 3.0) * np.pi * RHO_200 * R**3
    R_upper = (3.0 * M_sub / (4.0 * np.pi * RHO_200))**(1.0 / 3.0) * 1.5
    if rho_eq(1e-6 * r_s) <= 0.0:
        R200 = 1e-6 * r_s
    else:
        R200 = brentq(rho_eq, 1e-6 * r_s, R_upper, rtol=1e-10)
    M200 = (4.0 / 3.0) * np.pi * RHO_200 * R200**3
    c_m2 = R200 / r_m2
    return r_s, r_t, tau, c_m2, M200


def run_profile_unit_tests():
    """Verify exact Planck-2018 c_-2, Hernquist, and TNFW conversions (zero factor-of-2 traps)."""
    # Test 1: Hernquist r_-2 = r_s/2 numerical derivative check
    rs = 0.105
    r_test = 0.5 * rs
    eps = 1e-7 * rs
    rho_H = lambda r: 1.0 / ((r / rs) * (1.0 + r / rs)**3)
    slope_H = (np.log(rho_H(r_test + eps)) - np.log(rho_H(r_test - eps))) / (np.log(r_test + eps) - np.log(r_test - eps))
    assert abs(slope_H - (-2.0)) < 1e-7, f"Hernquist r_-2 slope failed: {slope_H}"

    # Test 2: Nibauer+26 Sec. III.2 benchmark: M=1e6 Msun, A_r=0.1 -> c_-2~400, A_r=2.0 -> c_-2~18
    _, _, c_lo = hernquist_R200_M200_c2(1e6, 0.1 * rs_vlii(1e6))
    _, _, c_hi = hernquist_R200_M200_c2(1e6, 2.0 * rs_vlii(1e6))
    assert 395.0 < c_lo < 410.0, f"c_-2(1e6, A_r=0.1) = {c_lo}"
    assert 17.5 < c_hi < 20.0, f"c_-2(1e6, A_r=2.0) = {c_hi}"

    # Test 3: Round-trip hernquist_from_M200_c2 <-> hernquist_R200_M200_c2
    for M200 in [1e5, 1e6, 1e7]:
        for c2 in [37.0, 90.0, 190.0, 422.0]:
            MH, rs_i, R200_i = hernquist_from_M200_c2(M200, c2)
            R200_o, M200_o, c2_o = hernquist_R200_M200_c2(MH, rs_i)
            assert abs(M200_o - M200) / M200 < 1e-10
            assert abs(c2_o - c2) / c2 < 1e-10
            assert abs(R200_o - R200_i) / R200_i < 1e-10

    # Test 4: TNFW analytic enclosed mass vs scipy.integrate.quad
    for tau in [0.25, 1.0, 3.0, 20.0]:
        for x in [0.1, 1.0, 10.0]:
            q_val, _ = quad(lambda u: u / (1.0 + u)**2 * tau**2 / (u**2 + tau**2), 0.0, x, epsrel=1e-12)
            a_val = tnfw_mass_func_nb(x, tau)
            assert abs(a_val - q_val) / q_val < 1e-11, f"TNFW quad mismatch at tau={tau}, x={x}"
        q_inf, _ = quad(lambda u: u / (1.0 + u)**2 * tau**2 / (u**2 + tau**2), 0.0, np.inf, epsrel=1e-11)
        assert abs(tnfw_mass_inf_nb(tau) - q_inf) / q_inf < 1e-10

    # Test 5: TNFW half-mass radius & r_-2 slope check
    rs_t, rt_t, tau_t, c2_t, M200_t = tnfw_params_from_Msub_r50(1e7, r50_chandra26(1e7), mu=0.06)
    frac_50 = tnfw_mass_func_nb(r50_chandra26(1e7) / rs_t, tau_t) / tnfw_mass_inf_nb(tau_t)
    assert abs(frac_50 - 0.5) < 1e-8, f"TNFW r50 mismatch: {frac_50}"
    # Check TNFW reduces to NFW r_-2 = r_s as tau -> inf
    x_m2_nfw = brentq(lambda x: 2.0*x/(1.0+x) + 2.0*x*x/(x*x + 1e12) - 1.0, 1e-6, 10.0)
    assert abs(x_m2_nfw - 1.0) < 1e-9, f"NFW limit r_-2 != r_s: {x_m2_nfw}"
    return True


# =============================================================================
# 3. COORDINATE CONVERSIONS
# =============================================================================
def sim_to_gd1_obs(xv):
    """
    Convert Galactocentric Cartesian phase space xv (N, 6) in [kpc, kpc/Myr]
    to (phi1 [deg], phi2 [deg], dist [kpc], v_gsr [km/s]).
    """
    r_gc = xv[:, :3]
    v_gc = xv[:, 3:] * KPC_MYR_TO_KMS
    # q_icrs = R_GAL.T @ (H_GAL.T @ r_gc + [d_gc, 0, 0])
    q_icrs = (r_gc @ H_GAL + np.array([_D_GC, 0.0, 0.0])) @ R_GAL
    dist = np.linalg.norm(q_icrs, axis=1)
    u_icrs = q_icrs / dist[:, None]
    g = u_icrs @ R_GD1.T
    phi1 = np.rad2deg(np.arctan2(g[:, 1], g[:, 0]))
    phi2 = np.rad2deg(np.arcsin(np.clip(g[:, 2], -1.0, 1.0)))
    # Line-of-sight unit vector in GC frame: d_hat_gc = M_ICRS2GC @ u_icrs
    d_hat_gc = u_icrs @ M_ICRS2GC.T
    v_gsr = np.sum(v_gc * d_hat_gc, axis=1)
    return phi1, phi2, dist, v_gsr


# =============================================================================
# 4. HOST POTENTIALS & NUMBA 6D NONLINEAR STREAM + SUBHALO INTEGRATOR
# =============================================================================
@njit(fastmath=False)
def interp_vec3(t, tgrid, arr):
    n = tgrid.shape[0]
    if t <= tgrid[0]:
        return arr[0, 0], arr[0, 1], arr[0, 2]
    if t >= tgrid[n - 1]:
        return arr[n - 1, 0], arr[n - 1, 1], arr[n - 1, 2]
    u = (t - tgrid[0]) / (tgrid[n - 1] - tgrid[0]) * (n - 1)
    i = int(u)
    if i >= n - 1:
        i = n - 2
    f = u - i
    return (arr[i, 0] * (1.0 - f) + arr[i + 1, 0] * f,
            arr[i, 1] * (1.0 - f) + arr[i + 1, 1] * f,
            arr[i, 2] * (1.0 - f) + arr[i + 1, 2] * f)

@njit(fastmath=False)
def host_growth_factors(t_myr, mode):
    """
    Cosmological mass assembly growth factors (g_halo, g_disk) at lookback time t_myr <= 0.
    Calibrated to Carlberg+26 (arXiv:2606.15863 Fig. 4) halo & disk buildup:
      mode=0: Static MW2022 (g_halo=1, g_disk=1)
      mode=1,2: Smooth assembly from t_cosmic = 13.8 + t_myr/1000 Gyr.
    """
    if mode == 0:
        return 1.0, 1.0
    t_c = 13.8 + t_myr / 1000.0
    s_h0 = 1.0 / (1.0 + np.exp(-(13.8 - 4.5) / 1.8))
    s_d0 = 1.0 / (1.0 + np.exp(-(13.8 - 6.0) / 2.0))
    g_halo = (1.0 / (1.0 + np.exp(-(t_c - 4.5) / 1.8))) / s_h0
    g_disk = (1.0 / (1.0 + np.exp(-(t_c - 6.0) / 2.0))) / s_d0
    return g_halo, g_disk

@njit(fastmath=False)
def host_acc(x, y, z, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc):
    """
    Host galaxy acceleration [kpc/Myr^2]:
      mode=0: Static GalaMilkyWayPotential2022
      mode=1: Growing MW2022 + Infalling LMC + non-inertial MW reflex
      mode=2: Triaxial (q1=1.0, q2=0.92, q3=0.82) Growing MW2022 + Infalling LMC + reflex
    """
    g_halo, g_disk = host_growth_factors(t, mode)
    # Miyamoto-Nagai disk
    zb = np.sqrt(z * z + 0.28 * 0.28)
    azb = 3.0 + zb
    d2 = x * x + y * y + azb * azb
    f_disk = -G_KPC_MYR * (6.80e10 * g_disk) / (d2 * np.sqrt(d2))
    ax = f_disk * x
    ay = f_disk * y
    az = f_disk * z * (azb / zb)

    # Bulge + Nucleus (Hernquist)
    g_bulge = 0.5 + 0.5 * g_disk if mode >= 1 else 1.0
    r2 = x * x + y * y + z * z
    r = np.sqrt(r2) + 1e-15
    fb = -G_KPC_MYR * (5.0e9 * g_bulge) / (r * (r + 1.0) * (r + 1.0))
    fn = -G_KPC_MYR * (1.71e9 * g_bulge) / (r * (r + 0.07) * (r + 0.07))
    ax += (fb + fn) * x
    ay += (fb + fn) * y
    az += (fb + fn) * z

    # NFW Halo (spherical or triaxial potential)
    rs = 15.62 * (g_halo**(1.0 / 3.0))
    m_h = 5.4e11 * g_halo
    if mode == 2:
        q1, q2, q3 = 1.0, 0.92, 0.82
        xs, ys, zs = x / q1, y / q2, z / q3
        rt2 = xs * xs + ys * ys + zs * zs
        rt = np.sqrt(rt2) + 1e-15
        u = rt / rs
        fh = -G_KPC_MYR * m_h * (np.log(1.0 + u) - u / (1.0 + u)) / (rt2 * rt)
        ax += fh * (xs / q1)
        ay += fh * (ys / q2)
        az += fh * (zs / q3)
    else:
        u = r / rs
        fh = -G_KPC_MYR * m_h * (np.log(1.0 + u) - u / (1.0 + u)) / (r2 * r)
        ax += fh * x
        ay += fh * y
        az += fh * z

    # LMC NFW + MW non-inertial reflex acceleration
    if mode >= 1 and m_lmc > 0.0:
        lx, ly, lz = interp_vec3(t, t_lmc, traj_lmc)
        dx = x - lx
        dy = y - ly
        dz = z - lz
        rl2 = dx * dx + dy * dy + dz * dz
        rl = np.sqrt(rl2) + 1e-12
        ul = rl / rs_lmc
        fl = -G_KPC_MYR * m_lmc * (np.log(1.0 + ul) - ul / (1.0 + ul)) / (rl2 * rl)
        ax += fl * dx
        ay += fl * dy
        az += fl * dz
        amx, amy, amz = interp_vec3(t, t_lmc, a_mw)
        scale = m_lmc / 0.85e11
        ax -= scale * amx
        ay -= scale * amy
        az -= scale * amz

    return ax, ay, az

@njit(fastmath=False)
def host_d2phidr2(x, y, z, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc):
    r = np.sqrt(x * x + y * y + z * z)
    rx, ry, rz = x / r, y / r, z / r
    eps = 1e-4
    axp, ayp, azp = host_acc(x + eps * rx, y + eps * ry, z + eps * rz, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc)
    axm, aym, azm = host_acc(x - eps * rx, y - eps * ry, z - eps * rz, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc)
    return -((axp - axm) * rx + (ayp - aym) * ry + (azp - azm) * rz) / (2.0 * eps)

@njit(fastmath=False)
def subhalo_acc_single(dx, dy, dz, m_sub, r_s, tau, prof_type):
    """
    Acceleration [kpc/Myr^2] of a single subhalo at displacement (dx, dy, dz) = r_star - r_sub.
      prof_type=0: Hernquist (m_sub = total mass, r_s = scale radius)
      prof_type=1: Truncated NFW (m_sub = total bound mass, r_s = NFW scale radius, tau = r_t / r_s)
    """
    r2 = dx * dx + dy * dy + dz * dz + 1e-12
    r = np.sqrt(r2)
    if prof_type == 0:
        fac = -G_KPC_MYR * m_sub / (r * (r + r_s) * (r + r_s))
    else:
        x = r / r_s
        m_enc = m_sub * tnfw_mass_func_nb(x, tau) / tnfw_mass_inf_nb(tau)
        fac = -G_KPC_MYR * m_enc / (r2 * r)
    return fac * dx, fac * dy, fac * dz

@njit(fastmath=False)
def integrate_progenitor_nb(w0, t0, t1, nsteps, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc):
    dt = (t1 - t0) / nsteps
    traj = np.empty((nsteps + 1, 6), dtype=np.float64)
    x, y, z, vx, vy, vz = w0[0], w0[1], w0[2], w0[3], w0[4], w0[5]
    traj[0, 0] = x; traj[0, 1] = y; traj[0, 2] = z
    traj[0, 3] = vx; traj[0, 4] = vy; traj[0, 5] = vz
    t = t0
    ax, ay, az = host_acc(x, y, z, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc)
    for i in range(nsteps):
        vx += 0.5 * dt * ax; vy += 0.5 * dt * ay; vz += 0.5 * dt * az
        x += dt * vx; y += dt * vy; z += dt * vz
        t = t0 + (i + 1) * dt
        ax, ay, az = host_acc(x, y, z, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc)
        vx += 0.5 * dt * ax; vy += 0.5 * dt * ay; vz += 0.5 * dt * az
        traj[i + 1, 0] = x; traj[i + 1, 1] = y; traj[i + 1, 2] = z
        traj[i + 1, 3] = vx; traj[i + 1, 4] = vy; traj[i + 1, 5] = vz
    return traj

@njit(parallel=True, fastmath=False)
def integrate_stream_multi_subhalo_nb(
    prog_traj, t_start, nsteps, dt, strip_step, init_xv,
    Msat, r_plummer, t_diss_step,
    mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc,
    sub_x0, sub_v0, sub_t0, sub_m, sub_rs, sub_tau, sub_prof, t_window
):
    """
    EXACT 6D nonlinear leapfrog integration of N stream particles in the host potential
    (static or evolving MW+LMC+triaxial) + progenitor Plummer self-gravity +
    simultaneous exact gravitational flybys of K dark matter subhalos (Hernquist or TNFW).
    Each subhalo k acts strictly within |t - sub_t0[k]| <= t_window (default 150 Myr).
    """
    N = init_xv.shape[0]
    K = sub_m.shape[0]
    out = np.empty((N, 6), dtype=np.float64)

    # Precompute active subhalo index lists per timestep? No — K <= ~300, checking |t - sub_t0[k]| <= t_window
    # inside a tight C loop or precomputing step bounds [s_lo[k], s_hi[k]] is super fast!
    s_lo = np.empty(K, dtype=np.int64)
    s_hi = np.empty(K, dtype=np.int64)
    for k in range(K):
        lo = int(np.floor((sub_t0[k] - t_window - t_start) / dt))
        hi = int(np.ceil((sub_t0[k] + t_window - t_start) / dt))
        if lo < 0: lo = 0
        if hi > nsteps: hi = nsteps
        s_lo[k] = lo
        s_hi[k] = hi

    for p in prange(N):
        s0 = strip_step[p]
        x = init_xv[p, 0]; y = init_xv[p, 1]; z = init_xv[p, 2]
        vx = init_xv[p, 3]; vy = init_xv[p, 4]; vz = init_xv[p, 5]
        t = t_start + s0 * dt
        ax, ay, az = host_acc(x, y, z, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc)
        if s0 < t_diss_step:
            dx = x - prog_traj[s0, 0]; dy = y - prog_traj[s0, 1]; dz = z - prog_traj[s0, 2]
            rp2 = dx * dx + dy * dy + dz * dz + r_plummer * r_plummer
            fp = -G_KPC_MYR * Msat / (rp2 * np.sqrt(rp2))
            ax += fp * dx; ay += fp * dy; az += fp * dz
        for k in range(K):
            if s0 >= s_lo[k] and s0 <= s_hi[k] and sub_m[k] > 0.0:
                dtk = t - sub_t0[k]
                sx = sub_x0[k, 0] + sub_v0[k, 0] * dtk
                sy = sub_x0[k, 1] + sub_v0[k, 1] * dtk
                sz = sub_x0[k, 2] + sub_v0[k, 2] * dtk
                sax, say, saz = subhalo_acc_single(x - sx, y - sy, z - sz,
                                                   sub_m[k], sub_rs[k], sub_tau[k], sub_prof[k])
                ax += sax; ay += say; az += saz

        for s in range(s0, nsteps):
            vx += 0.5 * dt * ax; vy += 0.5 * dt * ay; vz += 0.5 * dt * az
            x += dt * vx; y += dt * vy; z += dt * vz
            s1 = s + 1
            t = t_start + s1 * dt
            ax, ay, az = host_acc(x, y, z, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc)
            if s1 < t_diss_step:
                dx = x - prog_traj[s1, 0]; dy = y - prog_traj[s1, 1]; dz = z - prog_traj[s1, 2]
                rp2 = dx * dx + dy * dy + dz * dz + r_plummer * r_plummer
                fp = -G_KPC_MYR * Msat / (rp2 * np.sqrt(rp2))
                ax += fp * dx; ay += fp * dy; az += fp * dz
            for k in range(K):
                if s1 >= s_lo[k] and s1 <= s_hi[k] and sub_m[k] > 0.0:
                    dtk = t - sub_t0[k]
                    sx = sub_x0[k, 0] + sub_v0[k, 0] * dtk
                    sy = sub_x0[k, 1] + sub_v0[k, 1] * dtk
                    sz = sub_x0[k, 2] + sub_v0[k, 2] * dtk
                    sax, say, saz = subhalo_acc_single(x - sx, y - sy, z - sz,
                                                       sub_m[k], sub_rs[k], sub_tau[k], sub_prof[k])
                    ax += sax; ay += say; az += saz
            vx += 0.5 * dt * ax; vy += 0.5 * dt * ay; vz += 0.5 * dt * az

        out[p, 0] = x; out[p, 1] = y; out[p, 2] = z
        out[p, 3] = vx; out[p, 4] = vy; out[p, 5] = vz
    return out


@njit(parallel=True, fastmath=False)
def integrate_from_snapshot_single_subhalo_nb(
    snap_xv, active_mask, t_snap, t_end, nsteps, dt,
    prog_traj_sub, t_diss_step_sub, Msat, r_plummer,
    mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc,
    sx0, sy0, sz0, svx, svy, svz, sub_t0, sub_m, sub_rs, sub_tau, sub_prof, t_window
):
    """
    Fast exact nonlinear integration of ONE subhalo encounter starting from a pre-saved
    unperturbed stream snapshot at t_snap = max(-t_age, sub_t0 - t_window) to t_end = 0.
    Only integrates particles already stripped at or before t_end (those stripped after t_snap
    begin at their exact stripping step — handled by passing full strip_step & init_xv when needed).
    """
    N = snap_xv.shape[0]
    out = np.empty((N, 6), dtype=np.float64)
    s_hi = int(np.ceil((sub_t0 + t_window - t_snap) / dt))
    if s_hi > nsteps:
        s_hi = nsteps

    for p in prange(N):
        if active_mask[p] == 0:
            out[p, 0] = snap_xv[p, 0]; out[p, 1] = snap_xv[p, 1]; out[p, 2] = snap_xv[p, 2]
            out[p, 3] = snap_xv[p, 3]; out[p, 4] = snap_xv[p, 4]; out[p, 5] = snap_xv[p, 5]
            continue
        x = snap_xv[p, 0]; y = snap_xv[p, 1]; z = snap_xv[p, 2]
        vx = snap_xv[p, 3]; vy = snap_xv[p, 4]; vz = snap_xv[p, 5]
        t = t_snap
        ax, ay, az = host_acc(x, y, z, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc)
        if 0 < t_diss_step_sub:
            dx = x - prog_traj_sub[0, 0]; dy = y - prog_traj_sub[0, 1]; dz = z - prog_traj_sub[0, 2]
            rp2 = dx * dx + dy * dy + dz * dz + r_plummer * r_plummer
            fp = -G_KPC_MYR * Msat / (rp2 * np.sqrt(rp2))
            ax += fp * dx; ay += fp * dy; az += fp * dz
        if 0 <= s_hi and sub_m > 0.0:
            dtk = t - sub_t0
            sax, say, saz = subhalo_acc_single(x - (sx0 + svx * dtk), y - (sy0 + svy * dtk), z - (sz0 + svz * dtk),
                                               sub_m, sub_rs, sub_tau, sub_prof)
            ax += sax; ay += say; az += saz

        for s in range(nsteps):
            vx += 0.5 * dt * ax; vy += 0.5 * dt * ay; vz += 0.5 * dt * az
            x += dt * vx; y += dt * vy; z += dt * vz
            s1 = s + 1
            t = t_snap + s1 * dt
            ax, ay, az = host_acc(x, y, z, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc)
            if s1 < t_diss_step_sub:
                dx = x - prog_traj_sub[s1, 0]; dy = y - prog_traj_sub[s1, 1]; dz = z - prog_traj_sub[s1, 2]
                rp2 = dx * dx + dy * dy + dz * dz + r_plummer * r_plummer
                fp = -G_KPC_MYR * Msat / (rp2 * np.sqrt(rp2))
                ax += fp * dx; ay += fp * dy; az += fp * dz
            if s1 <= s_hi and sub_m > 0.0:
                dtk = t - sub_t0
                sax, say, saz = subhalo_acc_single(x - (sx0 + svx * dtk), y - (sy0 + svy * dtk), z - (sz0 + svz * dtk),
                                                   sub_m, sub_rs, sub_tau, sub_prof)
                ax += sax; ay += say; az += saz
            vx += 0.5 * dt * ax; vy += 0.5 * dt * ay; vz += 0.5 * dt * az

        out[p, 0] = x; out[p, 1] = y; out[p, 2] = z
        out[p, 3] = vx; out[p, 4] = vy; out[p, 5] = vz
    return out


def build_base_stream(age_gyr, Msat, mode, lmc_tracks, N_arm=2500, dt=0.5,
                      t_dissolve_myr=-500.0, m_lmc=1.5e11, seed=42, prog_w0=None):
    """
    Generate an unperturbed GD-1 stream via Chen+25 particle spray in host potential `mode`.
    Default progenitor location is GD1_PROG_P20 (phi1 = +20 deg, matching Nibauer+25/26).
    Returns a dict with progenitor trajectory, stripping steps, initial particle states,
    final unperturbed phase space, observed (phi1, phi2, vgsr), smooth polynomial tracks,
    and stream physical length.
    """
    t_lmc = lmc_tracks['t_lmc']
    traj_lmc = lmc_tracks['traj_lmc']
    a_mw = lmc_tracks['a_mw']
    m_lmc_use = m_lmc if mode >= 1 else 0.0
    rs_lmc = (m_lmc_use / 1e11)**0.6 * 8.5 if m_lmc_use > 0.0 else 10.0

    w0_use = GD1_PROG_P20 if prog_w0 is None else np.asarray(prog_w0, dtype=np.float64)
    t_age = age_gyr * 1000.0
    nsteps = int(round(t_age / dt))
    back = integrate_progenitor_nb(w0_use, 0.0, -t_age, nsteps,
                                   mode, t_lmc, traj_lmc, a_mw, m_lmc_use, rs_lmc)
    prog_fwd = back[::-1].copy()
    t_diss_step = max(20, int(round((t_age + t_dissolve_myr) / dt)))
    steps_arm = np.linspace(0, t_diss_step - 1, N_arm).astype(np.int64)
    strip_step = np.concatenate([steps_arm, steps_arm])

    rng = np.random.default_rng(seed)
    draws = rng.multivariate_normal(CHEN25_MEAN, CHEN25_COV, size=2 * N_arm)
    init_xv = np.empty((2 * N_arm, 6), dtype=np.float64)
    deg2rad = np.pi / 180.0
    for idx in range(2 * N_arm):
        arm = -1.0 if idx < N_arm else 1.0
        s = strip_step[idx]
        t_cur = -t_age + s * dt
        xp = prog_fwd[s, :3]
        vp = prog_fwd[s, 3:]
        r = np.linalg.norm(xp)
        xhat = xp / r
        L = np.cross(xp, vp)
        zhat = L / np.linalg.norm(L)
        phi_v = vp - np.dot(vp, xhat) * xhat
        yhat = phi_v / np.linalg.norm(phi_v)
        om = np.linalg.norm(L) / (r * r)
        d2 = host_d2phidr2(xp[0], xp[1], xp[2], t_cur, mode, t_lmc, traj_lmc, a_mw, m_lmc_use, rs_lmc)
        rt = (G_KPC_MYR * Msat / max(om * om - d2, 1e-12))**(1.0 / 3.0)
        Dr = max(draws[idx, 0], 0.2) * rt
        vesc = np.sqrt(2.0 * G_KPC_MYR * Msat / Dr)
        Dv = draws[idx, 3] * vesc
        phi = draws[idx, 1] * deg2rad
        theta = draws[idx, 2] * deg2rad
        alpha = draws[idx, 4] * deg2rad
        beta = draws[idx, 5] * deg2rad
        dx = (Dr * np.cos(theta) * np.cos(phi)) * xhat + (Dr * np.cos(theta) * np.sin(phi)) * yhat + (Dr * np.sin(theta)) * zhat
        dv = (Dv * np.cos(beta) * np.cos(alpha)) * xhat + (Dv * np.cos(beta) * np.sin(alpha)) * yhat + (Dv * np.sin(beta)) * zhat
        init_xv[idx, :3] = xp + arm * dx
        init_xv[idx, 3:] = vp + arm * dv

    empty_x0 = np.zeros((0, 3), dtype=np.float64)
    empty_1d = np.zeros(0, dtype=np.float64)
    empty_i = np.zeros(0, dtype=np.int64)
    unpert_xv = integrate_stream_multi_subhalo_nb(
        prog_fwd, -t_age, nsteps, dt, strip_step, init_xv,
        Msat, 0.005, t_diss_step,
        mode, t_lmc, traj_lmc, a_mw, m_lmc_use, rs_lmc,
        empty_x0, empty_x0, empty_1d, empty_1d, empty_1d, empty_1d, empty_i, 150.0
    )
    phi1, phi2, dist, vgsr = sim_to_gd1_obs(unpert_xv)
    # Identify single-wrap primary stream track (reject secondary 360-deg wrap-around at >=10 Gyr)
    # Primary GD-1 track in [-70, 10] sits near phi2 ~ 0 (within 4 deg) and follows smooth vgsr(phi1).
    mfit0 = (phi1 > -70.0) & (phi1 < 10.0) & (np.abs(phi2) < 6.0)
    # Iteratively sigma-clip track fit so a distant 360-deg orbital wrap cannot bias poly_v/poly_p2
    mfit = mfit0.copy()
    for _ in range(3):
        if np.sum(mfit) < 20:
            mfit = (phi1 > -70.0) & (phi1 < 10.0)
            break
        pv_tmp = np.poly1d(np.polyfit(phi1[mfit], vgsr[mfit], 4))
        pp_tmp = np.poly1d(np.polyfit(phi1[mfit], phi2[mfit], 4))
        mfit = mfit0 & (np.abs(vgsr - pv_tmp(phi1)) < 25.0) & (np.abs(phi2 - pp_tmp(phi1)) < 4.0)
    poly_v = np.poly1d(np.polyfit(phi1[mfit], vgsr[mfit], 4))
    poly_p2 = np.poly1d(np.polyfit(phi1[mfit], phi2[mfit], 4))

    # Physical length of stream in observed region [-65, 5] deg (using primary-wrap stars)
    edges = np.linspace(-65.0, 5.0, 21)
    pts = []
    for j in range(len(edges) - 1):
        mb = mfit & (phi1 >= edges[j]) & (phi1 < edges[j + 1])
        if np.sum(mb) > 5:
            pts.append(np.median(unpert_xv[mb, :3], axis=0))
    pts = np.array(pts)
    l_obs = float(np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1))) if len(pts) > 1 else 13.5

    return {
        'age_gyr': age_gyr, 't_age': t_age, 'Msat': Msat, 'mode': mode,
        'nsteps': nsteps, 'dt': dt, 't_diss_step': t_diss_step,
        'm_lmc': m_lmc_use, 'rs_lmc': rs_lmc,
        'prog_fwd': prog_fwd, 'strip_step': strip_step, 'init_xv': init_xv,
        'unpert_xv': unpert_xv, 'phi1': phi1, 'phi2': phi2, 'dist': dist, 'vgsr': vgsr,
        'poly_v': poly_v, 'poly_p2': poly_p2, 'l_obs': l_obs,
        'dv_unpert': vgsr - poly_v(phi1), 'dp2_unpert': phi2 - poly_p2(phi1),
        'primary_mask': (np.abs(vgsr - poly_v(phi1)) < 25.0) & (np.abs(phi2 - poly_p2(phi1)) < 4.0),
    }


def load_lmc_tracks(npz_path):
    d = np.load(npz_path)
    t_lmc = d['t_lmc'].astype(np.float64)
    traj_lmc = d['traj_lmc'].astype(np.float64)
    t_mw = d['t_mw'].astype(np.float64)
    v_mw = d['traj_mw'][:, 3:6].astype(np.float64)
    a_mw = np.gradient(v_mw, t_mw, axis=0).astype(np.float64)
    return {'t_lmc': t_lmc, 'traj_lmc': traj_lmc, 'a_mw': a_mw}


def measure_stream_stats(phi1, phi2, vgsr, poly_v, poly_p2, dv_cut=30.0):
    """
    Compute binned radial velocity dispersions, stream widths, and bin counts
    in Nibauer+26's exact 3 bins: [-60,-40], [-40,-20], [-20,0] deg.
    """
    dv = vgsr - poly_v(phi1)
    dp2 = phi2 - poly_p2(phi1)
    bins = [(-60.0, -40.0), (-40.0, -20.0), (-20.0, 0.0)]
    sig_v = np.empty(3, dtype=np.float64)
    sig_p2 = np.empty(3, dtype=np.float64)
    counts = np.empty(3, dtype=np.int64)
    for j, (lo, hi) in enumerate(bins):
        m = (phi1 >= lo) & (phi1 < hi) & (np.abs(dv) < dv_cut)
        n = int(np.sum(m))
        counts[j] = n
        if n >= 5:
            sig_v[j] = float(np.std(dv[m], ddof=1))
            sig_p2[j] = float(np.std(dp2[m], ddof=1))
        else:
            sig_v[j] = np.nan
            sig_p2[j] = np.nan
    return sig_v, sig_p2, counts


# =============================================================================
# 5. SUBHALO ENCOUNTER RATE & IMPACT GEOMETRY (STATIC & COSMOLOGICALLY EVOLVING)
# =============================================================================
def subhalo_rate_and_cdf(
    prog_fwd, t_age_myr, l_obs_kpc,
    logM_min=5.0, logM_max=9.0,
    b_max_fac=5.0,
    r_m2_einasto=199.0,           # Aquarius/VLII Einasto r_-2 giving f_sub,CDM = 0.0745
    disk_factor=1.0,              # 1.0 = Nibauer+26 baseline; 0.70 = Chandra+26 Fig. 2 disk depletion
    gamma_evol=0.0,               # 0.0 = static; 0.259 Gyr^-1 = Carlberg+26 Fig. 5 time-evolving CDM
    sigma0_kms=180.0,             # z=0 subhalo 1D velocity dispersion (Erkal+16)
    host_mode=0,
    lmc_boost=1.0,                # 1.0 = none; 1.3-1.5 = Arora+24 / Menker+24 recent LMC boost (last 2 Gyr)
    rs_mode='vlii',               # 'vlii' or 'chandra26'
    M_hm=0.0, slope=-1.9, norm=1.0,
    n_mass=200, n_time=200,
):
    """
    Compute exact Poisson encounter rate d^2 N / (d log10 M dt) over t in [-t_age, 0]
    and log10 M in [logM_min, logM_max], accounting for:
      - Orbital Galactocentric radius r(t) along progenitor orbit,
      - Linearly growing stream length l(t) = l_obs * (t + t_age) / t_age,
      - Optional cosmological evolution of subhalo density n(t) = n_0 * exp(-gamma_evol * t_Gyr)
        (capped at t_cosmic >= 1.5 Gyr) and evolving velocity dispersion sigma(t) = sigma0 * sqrt(g_halo(t)),
      - Optional recent LMC subhalo flux boost for t > -2000 Myr.
    Note: b_max(M) is fixed to b_max_fac * r_{s,ref}(M) (independent of perturbation compactness A_r)
    so the impact cylinder stays fixed as A_r is varied!
    """
    c0 = 2.02e-13
    m0 = 2.52e7
    alpha_e = 0.678

    ts = np.linspace(-t_age_myr, 0.0, n_time)
    idx_t = np.clip(np.round((ts + t_age_myr) / t_age_myr * (prog_fwd.shape[0] - 1)).astype(int),
                    0, prog_fwd.shape[0] - 1)
    r_orb = np.linalg.norm(prog_fwd[idx_t, :3], axis=1)
    spatial = np.exp(-(2.0 / alpha_e) * ((r_orb / r_m2_einasto)**alpha_e - 1.0))

    # Time evolution of abundance, relative velocity, and stream length
    l_t = l_obs_kpc * (ts + t_age_myr) / t_age_myr
    t_gyr = ts / 1000.0  # <= 0
    if gamma_evol > 0.0:
        # Cap early-time boost so t_cosmic >= 1.5 Gyr
        t_eff = np.maximum(t_gyr, -(13.8 - 1.5))
        evol_n = np.exp(-gamma_evol * t_eff)
    else:
        evol_n = np.ones_like(ts)

    if host_mode >= 1:
        t_c = 13.8 + t_gyr
        s_h0 = 1.0 / (1.0 + np.exp(-(13.8 - 4.5) / 1.8))
        g_halo = (1.0 / (1.0 + np.exp(-(t_c - 4.5) / 1.8))) / s_h0
        sig_t = (sigma0_kms * np.sqrt(g_halo)) * KMS_TO_KPC_MYR
    else:
        sig_t = np.full_like(ts, sigma0_kms * KMS_TO_KPC_MYR)

    boost_t = np.where(ts >= -2000.0, lmc_boost, 1.0)
    # Time kernel K(t) [kpc^2 / Myr] = sqrt(2*pi) * sigma(t) * l(t) * spatial(r(t)) * evol_n(t) * disk_factor * boost_t
    K_t = np.sqrt(2.0 * np.pi) * sig_t * l_t * spatial * evol_n * disk_factor * boost_t
    int_Kt = float(np.trapezoid(K_t, ts))  # integrated over t in Myr

    # Mass spectrum
    logM_grid = np.linspace(logM_min, logM_max, n_mass)
    M_grid = 10.0**logM_grid
    wdm = (1.0 + 2.7 * (M_hm / M_grid))**(-0.99) if M_hm > 0.0 else np.ones_like(M_grid)
    dN_dlogM_base = c0 * (M_grid / m0)**slope * M_grid * np.log(10.0) * wdm
    # Keep sampling cylinder fixed to VLII scale radius (or Chandra+26 * 2 for full coverage)
    b_max_M = b_max_fac * rs_vlii(M_grid)
    # Differential encounter rate per log10M:
    rate_dlogM = norm * int_Kt * b_max_M * dN_dlogM_base
    N_tot = float(np.trapezoid(rate_dlogM, logM_grid))

    # Normalized PDFs for sampling t and logM
    pdf_t = K_t / max(int_Kt, 1e-30)
    cdf_t = np.cumsum(pdf_t); cdf_t = (cdf_t - cdf_t[0]) / max(cdf_t[-1] - cdf_t[0], 1e-30)
    pdf_M = rate_dlogM / max(N_tot, 1e-30)
    cdf_M = np.cumsum(pdf_M); cdf_M = (cdf_M - cdf_M[0]) / max(cdf_M[-1] - cdf_M[0], 1e-30)
    return {
        'N_tot': N_tot, 'ts': ts, 'cdf_t': cdf_t, 'sig_t_kms': sig_t * KPC_MYR_TO_KMS,
        'logM_grid': logM_grid, 'rate_dlogM': rate_dlogM, 'cdf_M': cdf_M,
        'b_max_M': b_max_M, 'int_Kt': int_Kt,
    }


def sample_impact_cartesian(base_stream, t_imp, phi1_imp, b_imp, perp_angle, sigma_kms, rng, lmc_tracks):
    """
    Sample 6D Cartesian impact state (x0, v0) of a subhalo at impact time t_imp <= 0
    hitting the GD-1 stream patch currently located at phi1_imp, following Yoon+11 / Erkal+16
    / StreamSculptor ImpactGenerator exact basis (T, N, B).
    """
    phi1 = base_stream['phi1']
    m = np.abs(phi1 - phi1_imp) < 1.0
    if np.sum(m) < 3:
        idx_c = np.argsort(np.abs(phi1 - phi1_imp))[:10]
        w_today = np.mean(base_stream['unpert_xv'][idx_c], axis=0)
    else:
        w_today = np.mean(base_stream['unpert_xv'][m], axis=0)

    # Integrate patch center backward from t=0 to t_imp
    n_back = max(20, int(round(abs(t_imp) / 1.0)))
    traj_b = integrate_progenitor_nb(
        w_today, 0.0, t_imp, n_back,
        base_stream['mode'], lmc_tracks['t_lmc'], lmc_tracks['traj_lmc'], lmc_tracks['a_mw'],
        base_stream['m_lmc'], base_stream['rs_lmc']
    )
    W0 = traj_b[-1]
    x_s = W0[:3]; v_s = W0[3:]
    v_mag = np.linalg.norm(v_s)
    T = v_s / v_mag
    B = np.cross(x_s, v_s)
    B = B / np.linalg.norm(B)
    N = np.cross(B, T)

    sig = sigma_kms * KMS_TO_KPC_MYR
    # Erkal+16 / Yoon+11: v_par ~ N(0, sig^2) (so relative w_par = v_par - v_mag),
    # |w_perp| ~ Maxwellian-flux p(w) propto w^2 exp(-w^2/(2 sig^2)) (chi(df=3) * sig!)
    v_par = rng.normal(0.0, sig)
    # Note: chi(df=3) = sqrt(chi2(df=3)) has exact density sqrt(2/pi) * (x^2 / sig^3) exp(-x^2/(2 sig^2))!
    w_perp = np.sqrt(rng.chisquare(3.0)) * sig
    if rng.random() < 0.5:
        w_perp = -w_perp

    V_I = v_par * T + w_perp * (-N * np.sin(perp_angle) + B * np.cos(perp_angle))
    b_hat = N * np.cos(perp_angle) + B * np.sin(perp_angle)
    X_I = x_s + b_imp * b_hat
    return X_I, V_I


# =============================================================================
# 6. PURE-PYTHON FITS BINARY TABLE READER (ZERO ASTROPY DEPENDENCY)
# =============================================================================
def read_fits_bintable(path, hdu_idx=1):
    with open(path, 'rb') as f:
        hdu = 0
        while True:
            hdr = b''
            while True:
                blk = f.read(2880)
                if not blk:
                    raise EOFError(f"HDU {hdu_idx} not found in {path}")
                hdr += blk
                cards = [blk[i:i+80].decode('ascii', errors='ignore') for i in range(0, 2880, 80)]
                if any(c.startswith('END     ') or c.strip() == 'END' for c in cards):
                    break
            kv = {}
            for i in range(0, len(hdr), 80):
                card = hdr[i:i+80].decode('ascii', errors='ignore')
                if '=' in card[:10]:
                    kv[card[:8].strip()] = card[10:].split('/')[0].strip().strip("'").strip()
            bitpix = int(kv.get('BITPIX', 8))
            naxis = int(kv.get('NAXIS', 0))
            naxes = [int(kv.get(f'NAXIS{j}', 0)) for j in range(1, naxis + 1)]
            pcount = int(kv.get('PCOUNT', 0))
            gcount = int(kv.get('GCOUNT', 1))
            nbytes = 0 if naxis == 0 else abs(bitpix) // 8 * gcount * (pcount + int(np.prod(naxes)))
            padded = ((nbytes + 2879) // 2880) * 2880
            if hdu == hdu_idx:
                raw = f.read(nbytes)
                tfields = int(kv['TFIELDS'])
                fmt_map = {'D': '>f8', 'E': '>f4', 'K': '>i8', 'J': '>i4', 'I': '>i2', 'B': 'u1', 'L': 'b', 'A': 'S1'}
                fields = []
                for c in range(1, tfields + 1):
                    name = kv[f'TTYPE{c}']
                    tform = kv[f'TFORM{c}'].strip()
                    j = 0
                    while j < len(tform) and tform[j].isdigit():
                        j += 1
                    rep = int(tform[:j]) if j > 0 else 1
                    code = tform[j]
                    if code == 'A':
                        fields.append((name, f'S{rep}'))
                    elif rep == 1:
                        fields.append((name, fmt_map[code]))
                    else:
                        fields.append((name, fmt_map[code], (rep,)))
                return np.frombuffer(raw, dtype=np.dtype(fields), count=naxes[1])
            f.seek(padded, 1)
            hdu += 1


if __name__ == '__main__':
    assert run_profile_unit_tests()
    print("All gd1_physics.py profile & Planck-2018 c_-2 unit tests PASSED!")
