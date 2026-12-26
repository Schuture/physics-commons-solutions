"""Shared physical constants (CGS) and cosmological utilities for PC-008585."""

import numpy as np
from scipy.integrate import quad

# CGS physical constants (CODATA / IAU 2015 exact conventions)
G_CGS = 6.67430e-8            # cm^3 g^-1 s^-2
C_CGS = 2.99792458e10         # cm s^-1
M_SUN = 1.98847e33            # g
PC_CM = 3.085677581491367e18  # cm
AU_CM = 1.495978707e13        # cm
MPC_CM = PC_CM * 1e6
GPC_CM = PC_CM * 1e9
YR_SEC = 3.15576e7            # Julian year in s
GYR_SEC = YR_SEC * 1e9
L_SUN = 3.828e33              # erg s^-1

# Flat LambdaCDM cosmology matching Xue et al. (2026) arXiv:2605.29305v1 Sec. II.8
OMEGA_M = 0.3158
OMEGA_L = 1.0 - OMEGA_M
H_LITTLE = 0.6732
H0_KM_S_MPC = 100.0 * H_LITTLE
C_KM_S = C_CGS * 1e-5
DH_MPC = C_KM_S / H0_KM_S_MPC  # Hubble distance in Mpc


def E_z(z):
    zp1 = 1.0 + np.asarray(z, dtype=float)
    return np.sqrt(OMEGA_M * zp1**3 + OMEGA_L)


def comoving_distance_Mpc(z):
    val, _ = quad(lambda zp: 1.0 / E_z(zp), 0.0, float(z), epsabs=1e-12, epsrel=1e-12)
    return DH_MPC * val


def dVc_dz_Gpc3(z):
    """Full-sky comoving volume element dV_c/dz in Gpc^3 per unit redshift."""
    z_arr = np.atleast_1d(np.asarray(z, dtype=float))
    dc = np.array([comoving_distance_Mpc(zi) for zi in z_arr])
    dvc_mpc3 = 4.0 * np.pi * DH_MPC * dc**2 / E_z(z_arr)
    res = dvc_mpc3 * 1e-9  # Gpc^3
    return float(res[0]) if np.ndim(z) == 0 else res


def luminosity_distance_Gpc(z):
    z_arr = np.atleast_1d(np.asarray(z, dtype=float))
    dc = np.array([comoving_distance_Mpc(zi) for zi in z_arr])
    res = (1.0 + z_arr) * dc * 1e-3  # Gpc
    return float(res[0]) if np.ndim(z) == 0 else res


def sigma_gultekin09_cms(Mbh_msun):
    """Gultekin et al. (2009) M-sigma relation as used in 2603.09547, 2409.09122, 2610.18964."""
    return 70.0e5 * (Mbh_msun / 1.53e6) ** (1.0 / 4.24)


def r_inf_cm(Mbh_msun):
    Mbh = Mbh_msun * M_SUN
    sig = sigma_gultekin09_cms(Mbh_msun)
    return G_CGS * Mbh / sig**2


def kerr_ibso_L_and_r(chi, cos_i):
    """Exact Kerr marginally bound (E=1) IBSO (L_tot / r_g, r_ibso / r_g) for any inclination.

    Solves R(r) = 0 and dR/dr = 0 simultaneously for E = 1, L_z = L cos_i, Q = L^2 sin^2 i:
      R(r) = (r^2 + a^2 - a L_z)^2 - (r^2 - 2 r + a^2)(r^2 + (L_z - a)^2 + Q)
           = 2 r^3 - L^2 r^2 + 2 K r - a^2 Q,   where K = (L_z - a)^2 + Q = L^2 - 2 a L cos_i + a^2.
    Notice:
      - Wait: expand R(r) carefully:
        (r^2 + a^2 - a L_z)^2 = r^4 + 2(a^2 - a L_z) r^2 + a^2 (a - L_z)^2.
        Delta * (r^2 + K) = r^4 - 2 r^3 + (a^2 + K) r^2 - 2 K r + a^2 K.
        Difference R(r) = 2 r^3 + [2 a^2 - 2 a L_z - a^2 - (L^2 - 2 a L_z + a^2)] r^2 + 2 K r + a^2[(L_z - a)^2 - K]
                        = 2 r^3 - L^2 r^2 + 2 K r - a^2 Q !
    """
    a = float(chi)
    ci = float(np.clip(cos_i, -1.0, 1.0))
    si2 = max(0.0, 1.0 - ci * ci)
    if abs(a) < 1e-12:
        return 4.0, 4.0
    if ci >= 1.0 - 1e-12:
        r = 2.0 - a + 2.0 * np.sqrt(max(0.0, 1.0 - a))
        L = 2.0 * (1.0 + np.sqrt(max(0.0, 1.0 - a)))
        return L, r
    if ci <= -1.0 + 1e-12:
        r = 2.0 + a + 2.0 * np.sqrt(1.0 + a)
        L = 2.0 * (1.0 + np.sqrt(1.0 + a))
        return L, r

    r_h = 1.0 + np.sqrt(max(0.0, 1.0 - a * a))

    def R_min_for_L(L):
        # Find local minimum of R(r) = 2 r^3 - L^2 r^2 + 2 K r - a^2 Q for r > r_h
        K = L * L - 2.0 * a * L * ci + a * a
        Q = L * L * si2
        # R'(r) = 6 r^2 - 2 L^2 r + 2 K = 0 => r = (L^2 + sqrt(L^4 - 12 K)) / 6
        disc = L**4 - 12.0 * K
        if disc <= 0.0:
            return 1e9, r_h
        r_min = (L * L + np.sqrt(disc)) / 6.0
        if r_min <= r_h:
            return -1e9, r_min
        R_val = 2.0 * r_min**3 - L * L * r_min**2 + 2.0 * K * r_min - a * a * Q
        return R_val, r_min

    # Bracket root between prograde and retrograde bounds
    L_lo = 1.5
    L_hi = 2.0 * (1.0 + np.sqrt(1.0 + abs(a))) + 0.1
    # For small L where disc <= 0, R(r) is monotonically increasing => particle plunges (treat as negative)
    def f(L):
        K = L * L - 2.0 * a * L * ci + a * a
        disc = L**4 - 12.0 * K
        if disc <= 0.0:
            return 1.0  # too small L -> barrier gone -> plunge -> we want R_min = 0 separating R_min>0 (plunge) from R_min<0 (reflect)
        val, r_min = R_min_for_L(L)
        return val

    # R(r_min) > 0 means no turning point (plunge); R(r_min) < 0 means barrier exists (reflect)
    for _ in range(90):
        L_mid = 0.5 * (L_lo + L_hi)
        if f(L_mid) > 0.0:
            L_lo = L_mid
        else:
            L_hi = L_mid
    L_sol = 0.5 * (L_lo + L_hi)
    _, r_sol = R_min_for_L(L_sol)
    return L_sol, r_sol
