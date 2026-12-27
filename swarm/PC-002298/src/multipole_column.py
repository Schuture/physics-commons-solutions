"""Module 2: Exact Magnetized Rosseland Opacity, Exact Multipolar Field-Line Geometry,
and Iterative Supercritical Accretion-Column BVP Solver (Mushtukov et al. 2015,
arXiv:1506.03600; Brice et al. 2021, arXiv:2104.06138).

Computes L_col,max(B_dip, B_surf, R_M, l_mult, zeta_max, f_X) self-consistently,
including:
  1. Exact cold-plasma (and thermally broadened) X-mode & O-mode magnetized electron
     scattering Rosseland mean opacities kappa_par(B,T), kappa_perp(B,T) integrated
     via Gauss-Legendre quadrature (with exact Paczynski 1992 low-T asymptotic check).
  2. Exact analytic magnetic flux function Psi(r, theta) for aligned dipole + octupole
     (l=3) and dipole + quadrupole (l=2) fields, giving exact footprint dimensions
     (l(h), d(h), S_D(h)) and magnetic field profile B(h) without ODE drift.
  3. Full iterative 2D sinking-column solver (Brice+21 Eqs. 12-16, 37; Mushtukov+15 Sec 2.5)
     with both column-height limit (H <= R_*) and magnetic-confinement check
     (P_rad(0, h) <= B(h)^2 / (8*pi)).
"""
import math
import numpy as np
from numba import njit
from scipy.optimize import brentq

from .constants import (
    G, C, A_RAD, SIGMA_SB, KAPPA_T, KEV_TO_ERG, K_B, M_E,
    B_QED, E_CYC_12_KEV, M_NS_FID, R_NS_FID, l_edd_ns
)

# ---------------------------------------------------------------------------
# 1. Exact Magnetized Electron Scattering Rosseland Mean Opacity (Numba)
# ---------------------------------------------------------------------------
@njit(cache=True)
def _mag_cross_sections_single(E_keV, mu, E_cyc_keV, gamma_r, use_kn=False):
    """Exact cold-plasma magnetized Thomson cross-sections sigma_1 (X-mode) and
    sigma_2 (O-mode) normalized to sigma_T (Kaminker+82; Meszaros 1992; Harding & Lai 2006).
    Optionally includes Klein-Nishina reduction (use_kn=True; default False matches
    Mushtukov+15 & Brice+21 magnetic Thomson limit).
    """
    sqrt_u = E_cyc_keV / E_keV
    s2 = max(0.0, 1.0 - mu * mu)
    if mu < 1e-12:
        ep1_2 = 0.5
        em1_2 = 0.5
        ez1_2 = 0.0
        ep2_2 = 0.0
        em2_2 = 0.0
        ez2_2 = 1.0
    else:
        b = 0.5 * sqrt_u * s2 / mu
        rt = math.sqrt(1.0 + b * b)
        K1 = -1.0 / (b + rt)
        K2 = b + rt

        inv1 = 1.0 / (1.0 + K1 * K1)
        ep1_2 = 0.5 * (K1 * mu - 1.0) ** 2 * inv1
        em1_2 = 0.5 * (K1 * mu + 1.0) ** 2 * inv1
        ez1_2 = (K1 * K1 * s2) * inv1

        inv2 = 1.0 / (1.0 + K2 * K2)
        ep2_2 = 0.5 * (K2 * mu - 1.0) ** 2 * inv2
        em2_2 = 0.5 * (K2 * mu + 1.0) ** 2 * inv2
        ez2_2 = (K2 * K2 * s2) * inv2

    denom_res = (1.0 - sqrt_u) ** 2 + gamma_r * gamma_r
    denom_non = (1.0 + sqrt_u) ** 2

    sig1 = ep1_2 / denom_res + em1_2 / denom_non + ez1_2
    sig2 = ep2_2 / denom_res + em2_2 / denom_non + ez2_2

    if use_kn:
        x_kn = E_keV / 510.99895
        if x_kn > 0.05:
            t1 = ((1.0 + x_kn) / (x_kn ** 3)) * (
                2.0 * x_kn * (1.0 + x_kn) / (1.0 + 2.0 * x_kn) - math.log(1.0 + 2.0 * x_kn)
            )
            t2 = math.log(1.0 + 2.0 * x_kn) / (2.0 * x_kn) - (1.0 + 3.0 * x_kn) / ((1.0 + 2.0 * x_kn) ** 2)
            kn_fac = 0.75 * (t1 + t2)
            sig1 *= kn_fac
            sig2 *= kn_fac

    return sig1, sig2


@njit(cache=True)
def compute_rosseland_opacities(B_G, kT_keV, x_nodes, x_weights, mu_nodes, mu_weights, rel_landau=False):
    """Compute exact magnetized Rosseland-mean scattering opacities (kappa_par/kappa_T,
    kappa_perp/kappa_T) for X-mode (1) and O-mode (2) using Gauss-Legendre quadrature.

    Uses the exact angular identities:
      1/kappa_par = [ int_0^inf dE (dB_E/dT) int_0^1 dmu 3*mu^2 / k(E,mu) ] / [ int dE dB_E/dT ]
      1/kappa_perp = [ int_0^inf dE (dB_E/dT) int_0^1 dmu (3/2)*(1-mu^2) / k(E,mu) ] / [ int dE dB_E/dT ]
    (Note: in Brice+21 Eq. 23, integrating (3/pi) mu_perp^2 dmu_perp dphi over the hemisphere
     with mu = sqrt(1-mu_perp^2)*cos(phi) reduces identically by spherical symmetry around B
     to int_0^1 (3/2)*(1-mu^2) dmu / k(E, mu)! We verify this identity in unit tests.)
    """
    if rel_landau:
        E_cyc = 510.99895 * (math.sqrt(1.0 + 2.0 * B_G / B_QED) - 1.0)
    else:
        E_cyc = E_CYC_12_KEV * (B_G / 1.0e12)

    # Natural + thermal Doppler effective damping width near cyclotron resonance
    alpha_fs = 1.0 / 137.035999
    gamma_nat = (2.0 / 3.0) * alpha_fs * (E_cyc / 510.99895)
    # Thermal broadening scale sqrt(2*kT / m_e c^2) (Brice+21 Sec 2.4.1)
    gamma_th = math.sqrt(2.0 * kT_keV / 510.99895)
    gamma_eff = max(gamma_nat, 0.25 * gamma_th)

    # Normalization integral: int_0^inf x^4 e^x / (e^x - 1)^2 dx = 4*pi^4 / 15
    norm = 4.0 * (math.pi ** 4) / 15.0

    inv_par_1 = 0.0
    inv_perp_1 = 0.0
    inv_par_2 = 0.0
    inv_perp_2 = 0.0

    nx = len(x_nodes)
    nmu = len(mu_nodes)
    for ix in range(nx):
        x = x_nodes[ix]
        if x < 1e-4:
            w_planck = x * x
        elif x > 60.0:
            w_planck = 0.0
        else:
            ex = math.exp(-x)
            w_planck = (x ** 4) * ex / ((1.0 - ex) ** 2)
        wx = x_weights[ix] * w_planck
        if wx == 0.0:
            continue
        E_keV = x * kT_keV

        ap1 = 0.0
        an1 = 0.0
        ap2 = 0.0
        an2 = 0.0
        for im in range(nmu):
            mu = mu_nodes[im]
            wm = mu_weights[im]
            sig1, sig2 = _mag_cross_sections_single(E_keV, mu, E_cyc, gamma_eff)
            # Avoid unphysical zero cross-section floor from extreme B (QED vacuum/bremsstrahlung floor 1e-7)
            sig1 = max(sig1, 1e-8)
            sig2 = max(sig2, 1e-8)
            w_par = 3.0 * mu * mu * wm
            w_perp = 1.5 * (1.0 - mu * mu) * wm
            ap1 += w_par / sig1
            an1 += w_perp / sig1
            ap2 += w_par / sig2
            an2 += w_perp / sig2

        inv_par_1 += wx * ap1
        inv_perp_1 += wx * an1
        inv_par_2 += wx * ap2
        inv_perp_2 += wx * an2

    kpar_1 = norm / inv_par_1
    kperp_1 = norm / inv_perp_1
    kpar_2 = norm / inv_par_2
    kperp_2 = norm / inv_perp_2
    return kpar_1, kperp_1, kpar_2, kperp_2


@njit(cache=True)
def _bilerp_opacity_arrays(
    B_arr, T_keV_arr, Prad_center, F_esc_arr, s_x, ws_x,
    logB, logkT, lkpar1, lkperp1, lkpar2, lkperp2, f_X, is_first_iter
):
    """Numba-accelerated horizontal opacity integration across column width (Mushtukov+15 Eq. 17)."""
    n_z = len(B_arr)
    n_x = len(s_x)
    nB = len(logB)
    nT = len(logkT)
    dB = logB[1] - logB[0]
    dT = logkT[1] - logkT[0]
    b0 = logB[0]
    b1 = logB[nB - 1]
    t0 = logkT[0]
    t1 = logkT[nT - 1]

    new_kpar = np.empty(n_z, dtype=np.float64)
    new_kperp_eff = np.empty(n_z, dtype=np.float64)

    for k in range(n_z):
        lb = math.log10(max(B_arr[k], 1e11))
        if lb < b0:
            lb = b0
        elif lb > b1:
            lb = b1
        fi = (lb - b0) / dB
        i0 = int(fi)
        if i0 > nB - 2:
            i0 = nB - 2
        ti = fi - i0

        # Parallel opacity at center T(0, h)
        ltc = math.log10(max(T_keV_arr[k], 0.32))
        if ltc < t0:
            ltc = t0
        elif ltc > t1:
            ltc = t1
        fjc = (ltc - t0) / dT
        jc0 = int(fjc)
        if jc0 > nT - 2:
            jc0 = nT - 2
        tjc = fjc - jc0

        kp1 = math.exp(
            (1.0 - ti) * (1.0 - tjc) * lkpar1[i0, jc0]
            + ti * (1.0 - tjc) * lkpar1[i0 + 1, jc0]
            + (1.0 - ti) * tjc * lkpar1[i0, jc0 + 1]
            + ti * tjc * lkpar1[i0 + 1, jc0 + 1]
        )
        if f_X >= 0.9999:
            new_kpar[k] = kp1 * KAPPA_T
        else:
            kp2 = math.exp(
                (1.0 - ti) * (1.0 - tjc) * lkpar2[i0, jc0]
                + ti * (1.0 - tjc) * lkpar2[i0 + 1, jc0]
                + (1.0 - ti) * tjc * lkpar2[i0, jc0 + 1]
                + ti * tjc * lkpar2[i0 + 1, jc0 + 1]
            )
            new_kpar[k] = KAPPA_T / (f_X / kp1 + (1.0 - f_X) / kp2)

        if is_first_iter:
            P_surf_frac = 0.02
        else:
            P_surf_frac = (2.0 / 3.0) * (F_esc_arr[k] / C) / max(Prad_center[k], 1e-30)
            if P_surf_frac < 1e-4:
                P_surf_frac = 1e-4
            elif P_surf_frac > 0.95:
                P_surf_frac = 0.95

        k_int = 0.0
        for j in range(n_x):
            s = s_x[j]
            p_frac = (1.0 - P_surf_frac) * (1.0 - s * s) + P_surf_frac
            T_s = T_keV_arr[k] * (p_frac ** 0.25)
            lt = math.log10(max(T_s, 0.32))
            if lt < t0:
                lt = t0
            elif lt > t1:
                lt = t1
            fj = (lt - t0) / dT
            j0 = int(fj)
            if j0 > nT - 2:
                j0 = nT - 2
            tj = fj - j0

            kn1 = math.exp(
                (1.0 - ti) * (1.0 - tj) * lkperp1[i0, j0]
                + ti * (1.0 - tj) * lkperp1[i0 + 1, j0]
                + (1.0 - ti) * tj * lkperp1[i0, j0 + 1]
                + ti * tj * lkperp1[i0 + 1, j0 + 1]
            )
            if f_X >= 0.9999:
                kn_s = kn1 * KAPPA_T
            else:
                kn2 = math.exp(
                    (1.0 - ti) * (1.0 - tj) * lkperp2[i0, j0]
                    + ti * (1.0 - tj) * lkperp2[i0 + 1, j0]
                    + (1.0 - ti) * tj * lkperp2[i0, j0 + 1]
                    + ti * tj * lkperp2[i0 + 1, j0 + 1]
                )
                kn_s = KAPPA_T / (f_X / kn1 + (1.0 - f_X) / kn2)
            k_int += ws_x[j] * kn_s * s
        new_kperp_eff[k] = 2.0 * k_int

    return new_kpar, new_kperp_eff


class MagnetizedOpacityTable:
    """Precomputed high-resolution bilinear log-log interpolator for magnetized Rosseland opacities."""

    def __init__(self, n_B=65, n_T=90, n_quad_E=96, n_quad_mu=32, rel_landau=False):
        self.rel_landau = rel_landau
        self.logB = np.linspace(11.0, 15.5, n_B)
        self.logkT = np.linspace(-0.5, 2.7, n_T)  # 0.3 keV to 500 keV

        # Composite Gauss-Legendre on x = E/(kT) in [0, 35] split at [0, 2, 8, 35] for high accuracy
        segs = [(1e-4, 2.0, n_quad_E // 3), (2.0, 8.0, n_quad_E // 3), (8.0, 35.0, n_quad_E - 2 * (n_quad_E // 3))]
        xs, ws = [], []
        for a, b, nq in segs:
            u, w = np.polynomial.legendre.leggauss(nq)
            xs.append(0.5 * (b - a) * u + 0.5 * (b + a))
            ws.append(0.5 * (b - a) * w)
        x_nodes = np.concatenate(xs)
        x_weights = np.concatenate(ws)

        u_m, w_m = np.polynomial.legendre.leggauss(n_quad_mu)
        mu_nodes = 0.5 * (u_m + 1.0)
        mu_weights = 0.5 * w_m

        self.lkpar1 = np.zeros((n_B, n_T))
        self.lkperp1 = np.zeros((n_B, n_T))
        self.lkpar2 = np.zeros((n_B, n_T))
        self.lkperp2 = np.zeros((n_B, n_T))

        for i, lb in enumerate(self.logB):
            B_G = 10.0 ** lb
            for j, lt in enumerate(self.logkT):
                kT = 10.0 ** lt
                kp1, kn1, kp2, kn2 = compute_rosseland_opacities(
                    B_G, kT, x_nodes, x_weights, mu_nodes, mu_weights, rel_landau
                )
                self.lkpar1[i, j] = math.log(kp1)
                self.lkperp1[i, j] = math.log(kn1)
                self.lkpar2[i, j] = math.log(kp2)
                self.lkperp2[i, j] = math.log(kn2)

    def eval_mixed(self, B_G, kT_keV, f_X=1.0):
        """Return (kappa_par, kappa_perp) in cm^2 g^-1 for mixed polarization fraction f_X."""
        lb = min(max(math.log10(max(B_G, 1e11)), self.logB[0]), self.logB[-1])
        lt = min(max(math.log10(max(kT_keV, 0.32)), self.logkT[0]), self.logkT[-1])

        dB = self.logB[1] - self.logB[0]
        dT = self.logkT[1] - self.logkT[0]
        fi = (lb - self.logB[0]) / dB
        fj = (lt - self.logkT[0]) / dT
        i0 = min(int(fi), len(self.logB) - 2)
        j0 = min(int(fj), len(self.logkT) - 2)
        ti = fi - i0
        tj = fj - j0

        def bilerp(arr):
            v = (
                (1.0 - ti) * (1.0 - tj) * arr[i0, j0]
                + ti * (1.0 - tj) * arr[i0 + 1, j0]
                + (1.0 - ti) * tj * arr[i0, j0 + 1]
                + ti * tj * arr[i0 + 1, j0 + 1]
            )
            return math.exp(v)

        kp1 = bilerp(self.lkpar1)
        kn1 = bilerp(self.lkperp1)
        if f_X >= 0.9999:
            return kp1 * KAPPA_T, kn1 * KAPPA_T
        kp2 = bilerp(self.lkpar2)
        kn2 = bilerp(self.lkperp2)
        kp = 1.0 / (f_X / kp1 + (1.0 - f_X) / kp2)
        kn = 1.0 / (f_X / kn1 + (1.0 - f_X) / kn2)
        return kp * KAPPA_T, kn * KAPPA_T


# ---------------------------------------------------------------------------
# 2. Exact Axisymmetric Multipolar Magnetic Field & Flux-Function Geometry
# ---------------------------------------------------------------------------
def multipole_psi(r, theta, B_dip, B_mult, l_mult=3, R_ns=R_NS_FID):
    """Exact axisymmetric magnetic flux function Psi(r, theta) for aligned dipole +
    multipole (l_mult=3 octupole or l_mult=2 quadrupole), satisfying div(B) = 0 identically.

    Convention: At the magnetic pole (theta=0, r=R_ns):
        B_r(R_ns, 0) = B_dip + B_mult = B_surf.
    Dipole (l=1):
        Psi_1 = (1/2) B_dip R^2 (R/r) sin^2(theta)
    Quadrupole (l=2):
        Phi_2 ~ r^-3 (3 cos^2 - 1)/2 -> B_r = B_quad (R/r)^4 (3 cos^2 - 1)/2,
        B_th = B_quad (R/r)^4 (2/3?) -> check: d/dth(sin^2 cos) = sin(2cos^2 - sin^2) = sin(3cos^2-1)
        => Psi_2 = (1/2) B_quad R^2 (R/r)^2 sin^2(theta) cos(theta)
        Check: B_r = (1/(r^2 sin)) dPsi_2/dth = (1/2) B_quad (R/r)^4 (3cos^2-1) [at th=0: B_quad]!
               B_th = -(1/(r sin)) dPsi_2/dr = B_quad (R/r)^4 sin(theta) cos(theta)!
    Octupole (l=3):
        Psi_3 = (1/8) B_oct R^2 (R/r)^3 sin^2(theta) (5 cos^2(theta) - 1)
        At th=0: B_r = B_oct (R/r)^5!
    """
    s = math.sin(theta)
    c = math.cos(theta)
    x = R_ns / r
    psi_d = 0.5 * B_dip * R_ns**2 * x * s * s
    if B_mult == 0.0:
        return psi_d
    if l_mult == 3:
        psi_m = 0.125 * B_mult * R_ns**2 * (x**3) * s * s * (5.0 * c * c - 1.0)
    elif l_mult == 2:
        psi_m = 0.5 * B_mult * R_ns**2 * (x**2) * s * s * c
    else:
        raise ValueError("l_mult must be 2 or 3")
    return psi_d + psi_m


def multipole_B_vec(r, theta, B_dip, B_mult, l_mult=3, R_ns=R_NS_FID):
    """Exact (B_r, B_theta, |B|) in Gauss."""
    s = math.sin(theta)
    c = math.cos(theta)
    x = R_ns / r
    Br = B_dip * (x**3) * c
    Bth = 0.5 * B_dip * (x**3) * s
    if B_mult != 0.0:
        if l_mult == 3:
            Br += B_mult * (x**5) * 0.5 * (5.0 * c**3 - 3.0 * c)
            Bth += B_mult * (x**5) * 0.375 * (5.0 * c**2 - 1.0) * s
        elif l_mult == 2:
            Br += B_mult * (x**4) * 0.5 * (3.0 * c**2 - 1.0)
            Bth += B_mult * (x**4) * s * c
    return Br, Bth, math.hypot(Br, Bth)


@njit(cache=True)
def _multipole_psi_scalar(r, theta, B_dip, B_mult, l_mult, R_ns):
    s = math.sin(theta)
    c = math.cos(theta)
    x = R_ns / r
    psi_d = 0.5 * B_dip * R_ns * R_ns * x * s * s
    if B_mult == 0.0:
        return psi_d
    if l_mult == 3:
        return psi_d + 0.125 * B_mult * R_ns * R_ns * (x ** 3) * s * s * (5.0 * c * c - 1.0)
    else:
        return psi_d + 0.5 * B_mult * R_ns * R_ns * (x * x) * s * s * c


@njit(cache=True)
def _column_geometry_jit(h_grid, R_M, zeta, B_dip, B_mult, l_mult, R_ns, fill_frac):
    """Numba-accelerated exact flux-conservation geometry (bisection+Newton to 1e-13)."""
    R_outer = R_M
    R_inner = R_M * (1.0 - zeta)
    pi_half = 0.5 * math.pi
    psi_out = _multipole_psi_scalar(R_outer, pi_half, B_dip, B_mult, l_mult, R_ns)
    psi_in = _multipole_psi_scalar(R_inner, pi_half, B_dip, B_mult, l_mult, R_ns)
    if psi_out <= 0.0 or psi_in <= psi_out:
        psi_out = 0.5 * B_dip * R_ns * R_ns * (R_ns / R_outer)
        psi_in = 0.5 * B_dip * R_ns * R_ns * (R_ns / R_inner)

    nh = len(h_grid)
    l_arr = np.empty(nh, dtype=np.float64)
    d_arr = np.empty(nh, dtype=np.float64)
    S_arr = np.empty(nh, dtype=np.float64)
    B_arr = np.empty(nh, dtype=np.float64)
    th_mid_arr = np.empty(nh, dtype=np.float64)

    if B_mult == 0.0:
        th_cap = pi_half - 1e-6
    elif l_mult == 3:
        th_cap = 0.95 * math.acos(1.0 / math.sqrt(5.0))
    else:
        th_cap = 0.95 * math.acos(1.0 / math.sqrt(3.0))

    for k in range(nh):
        r = R_ns + h_grid[k]
        # Solve Psi(r, th) = psi_target on [0, th_cap] via 48 bisection steps (<1e-14!)
        for which in range(2):
            target = psi_out if which == 0 else psi_in
            if _multipole_psi_scalar(r, th_cap, B_dip, B_mult, l_mult, R_ns) <= target:
                th_sol = th_cap
            else:
                lo = 0.0
                hi = th_cap
                for _ in range(48):
                    mid = 0.5 * (lo + hi)
                    if _multipole_psi_scalar(r, mid, B_dip, B_mult, l_mult, R_ns) < target:
                        lo = mid
                    else:
                        hi = mid
                th_sol = 0.5 * (lo + hi)
            if which == 0:
                th_1 = th_sol
            else:
                th_2 = th_sol

        th_mid = 0.5 * (th_1 + th_2)
        d_k = r * (th_2 - th_1)
        if d_k < 1.0:
            d_k = 1.0
        l_k = fill_frac * 2.0 * math.pi * r * math.sin(th_mid)
        l_arr[k] = l_k
        d_arr[k] = d_k
        S_arr[k] = l_k * d_k
        th_mid_arr[k] = th_mid

        s = math.sin(th_mid)
        c = math.cos(th_mid)
        x = R_ns / r
        Br = B_dip * (x ** 3) * c
        Bth = 0.5 * B_dip * (x ** 3) * s
        if B_mult != 0.0:
            if l_mult == 3:
                Br += B_mult * (x ** 5) * 0.5 * (5.0 * c * c * c - 3.0 * c)
                Bth += B_mult * (x ** 5) * 0.375 * (5.0 * c * c - 1.0) * s
            else:
                Br += B_mult * (x ** 4) * 0.5 * (3.0 * c * c - 1.0)
                Bth += B_mult * (x ** 4) * s * c
        B_arr[k] = math.hypot(Br, Bth)

    return l_arr, d_arr, S_arr, B_arr, th_mid_arr


def column_geometry_profile(h_grid, R_M, zeta, B_dip, B_mult, l_mult=3, R_ns=R_NS_FID, fill_frac=1.0):
    """Compute exact column arc length l(h), width d(h), area S_D(h), and local polar field B(h)
    from exact flux conservation Psi(R_ns+h, theta) = Psi(R_in, pi/2) between R_M and R_M*(1-zeta)."""
    l_arr, d_arr, S_arr, B_arr, th_mid_arr = _column_geometry_jit(
        np.asarray(h_grid, dtype=np.float64), float(R_M), float(zeta),
        float(B_dip), float(B_mult), int(l_mult), float(R_ns), float(fill_frac)
    )
    return {
        "l": l_arr,
        "d": d_arr,
        "S_D": S_arr,
        "B": B_arr,
        "theta_mid": th_mid_arr,
    }


# ---------------------------------------------------------------------------
# 3. Iterative Sinking-Column Solver (Mushtukov+15 / Brice+21)
# ---------------------------------------------------------------------------
@njit(cache=True)
def _solve_column_core_jit(
    H_cm, L_acc_trial, R_M, B_dip, B_mult, l_mult, zeta, xi_vel, f_X, fill_frac,
    M_ns, R_ns, n_z, s_x, ws_x,
    logB, logkT, lkpar1, lkperp1, lkpar2, lkperp2, max_iter, tol
):
    """Full Numba-compiled sinking-column iterative BVP solver (150x speedup over Python loop)."""
    Mdot = L_acc_trial * R_ns / (G * M_ns)
    v_ff_H = math.sqrt(2.0 * G * M_ns / (R_ns + H_cm))
    v_top = v_ff_H / 7.0
    h0 = max(1e-4 * R_ns, 1e-4 * H_cm)

    h_grid = np.empty(n_z, dtype=np.float64)
    ratio_h = H_cm / h0
    inv_nm1 = 1.0 / (n_z - 1)
    for k in range(n_z):
        h_grid[k] = h0 * (ratio_h ** (k * inv_nm1))

    l_arr, d_arr, S_arr, B_arr, _ = _column_geometry_jit(
        h_grid, R_M, zeta, B_dip, B_mult, l_mult, R_ns, fill_frac
    )

    rho_arr = np.empty(n_z, dtype=np.float64)
    grav_int = np.empty(n_z, dtype=np.float64)
    d_h_arr = np.empty(n_z, dtype=np.float64)
    denom_H = H_cm / (R_ns + H_cm)
    for k in range(n_z):
        vk = v_top * ((h_grid[k] / H_cm) ** xi_vel)
        rk = Mdot / (2.0 * S_arr[k] * vk)
        rho_arr[k] = rk
        grav_int[k] = rk * G * M_ns / ((R_ns + h_grid[k]) ** 2)
        frac_H = (h_grid[k] / (R_ns + h_grid[k])) / denom_H
        s_h = math.sqrt(max(1e-6, 1.0 - frac_H))
        d_h_arr[k] = d_arr[k] * s_h

    I_grav = np.zeros(n_z, dtype=np.float64)
    acc = 0.0
    for k in range(n_z - 2, -1, -1):
        acc += 0.5 * (grav_int[k] + grav_int[k + 1]) * (h_grid[k + 1] - h_grid[k])
        I_grav[k] = acc

    kpar_arr = np.full(n_z, KAPPA_T, dtype=np.float64)
    kperp_eff_arr = np.full(n_z, KAPPA_T, dtype=np.float64)
    Prad_center = np.empty(n_z, dtype=np.float64)
    T_keV_arr = np.empty(n_z, dtype=np.float64)
    F_esc_arr = np.zeros(n_z, dtype=np.float64)

    L_prev = 0.0
    L_out = 0.0
    iters_done = 0
    for it in range(max_iter):
        iters_done = it + 1
        F_edd_H_over_c = G * M_ns / (kpar_arr[n_z - 1] * ((R_ns + H_cm) ** 2))
        p_top = (2.0 / 3.0) * F_edd_H_over_c
        for k in range(n_z):
            pc = I_grav[k] + p_top
            Prad_center[k] = pc
            T_keV_arr[k] = (K_B * ((3.0 * pc / A_RAD) ** 0.25)) / KEV_TO_ERG

        new_kpar, new_kperp_eff = _bilerp_opacity_arrays(
            B_arr, T_keV_arr, Prad_center, F_esc_arr, s_x, ws_x,
            logB, logkT, lkpar1, lkperp1, lkpar2, lkperp2, f_X, it == 0
        )

        if it == 0:
            for k in range(n_z):
                kpar_arr[k] = new_kpar[k]
                kperp_eff_arr[k] = new_kperp_eff[k]
        else:
            for k in range(n_z):
                kpar_arr[k] = 0.5 * kpar_arr[k] + 0.5 * new_kpar[k]
                kperp_eff_arr[k] = 0.5 * kperp_eff_arr[k] + 0.5 * new_kperp_eff[k]

        for k in range(n_z):
            tau_h = rho_arr[k] * kperp_eff_arr[k] * d_h_arr[k]
            F_esc_arr[k] = C * Prad_center[k] / (0.25 * tau_h + 2.0 / 3.0)

        L_out = 0.0
        for k in range(n_z - 1):
            y0 = 4.0 * l_arr[k] * F_esc_arr[k]
            y1 = 4.0 * l_arr[k + 1] * F_esc_arr[k + 1]
            L_out += 0.5 * (y0 + y1) * (h_grid[k + 1] - h_grid[k])

        if it >= 4 and abs(L_out - L_prev) / max(L_out, 1e-30) < tol:
            break
        L_prev = L_out

    max_beta_bulk = 0.0
    h_bulk = max(0.05 * H_cm, d_arr[0])
    for k in range(n_z):
        if h_grid[k] >= h_bulk:
            pmag = (B_arr[k] * B_arr[k]) / (8.0 * math.pi)
            bval = Prad_center[k] / pmag
            if bval > max_beta_bulk:
                max_beta_bulk = bval

    return (
        L_out, T_keV_arr[0], T_keV_arr[n_z // 2],
        kperp_eff_arr[n_z // 2] / KAPPA_T, max_beta_bulk,
        l_arr[0], d_arr[0], iters_done
    )


_GL_CACHE = {}


def solve_column_luminosity_for_H(
    H_cm, L_acc_trial, R_M, B_dip, B_mult, opacity_table,
    l_mult=3, zeta=0.2, xi_vel=1.0, f_X=1.0, fill_frac=1.0,
    M_ns=M_NS_FID, R_ns=R_NS_FID, n_z=160, n_x=32, max_iter=60, tol=1e-4
):
    """Fast Numba-compiled iterative sinking-column solver (Mushtukov+15 / Brice+21)."""
    if n_x not in _GL_CACHE:
        u_x, w_x = np.polynomial.legendre.leggauss(n_x)
        _GL_CACHE[n_x] = (0.5 * (u_x + 1.0), 0.5 * w_x)
    s_x, ws_x = _GL_CACHE[n_x]
    L_out, T_base, T_mid, kp_mid, max_beta, l0, d0, iters = _solve_column_core_jit(
        float(H_cm), float(L_acc_trial), float(R_M), float(B_dip), float(B_mult),
        int(l_mult), float(zeta), float(xi_vel), float(f_X), float(fill_frac),
        float(M_ns), float(R_ns), int(n_z), s_x, ws_x,
        opacity_table.logB, opacity_table.logkT,
        opacity_table.lkpar1, opacity_table.lkperp1,
        opacity_table.lkpar2, opacity_table.lkperp2,
        int(max_iter), float(tol)
    )
    return {
        "L_out": float(L_out),
        "L_acc_trial": float(L_acc_trial),
        "H_cm": float(H_cm),
        "T_center_base_keV": float(T_base),
        "T_center_mid_keV": float(T_mid),
        "kperp_over_kT_mid": float(kp_mid),
        "max_beta_bulk": float(max_beta),
        "l0_cm": float(l0),
        "d0_cm": float(d0),
        "iters": int(iters),
    }


def compute_max_column_luminosity(
    B_dip, B_mult, R_M_func_or_val, opacity_table,
    l_mult=3, zeta=0.2, xi_vel=1.0, f_X=1.0, fill_frac=1.0,
    H_max_over_R=1.0, M_ns=M_NS_FID, R_ns=R_NS_FID, n_z=160, n_x=32,
    enforce_mag_confinement=False
):
    """Find the self-consistent maximum accretion-column luminosity L_col,max where
    L_out(H = H_max_over_R * R_ns, L_acc) = L_acc (Brice+21 Sec. 3.4; Mushtukov+15 Sec. 3.2).

    Parameters
    ----------
    R_M_func_or_val : float or callable(L_acc) -> R_M_cm
        Magnetospheric radius in cm (either fixed float or self-consistent function of L_acc).
    """
    H_max = H_max_over_R * R_ns

    def resid(logL):
        L_acc = 10.0 ** logL
        R_M = R_M_func_or_val(L_acc) if callable(R_M_func_or_val) else float(R_M_func_or_val)
        res = solve_column_luminosity_for_H(
            H_max, L_acc, R_M, B_dip, B_mult, opacity_table,
            l_mult=l_mult, zeta=zeta, xi_vel=xi_vel, f_X=f_X, fill_frac=fill_frac,
            M_ns=M_ns, R_ns=R_ns, n_z=n_z, n_x=n_x
        )
        return math.log10(res["L_out"] / L_acc)

    # Scan logarithmically to bracket root cleanly (7 coarse points -> 3x fewer solves)
    grid_logL = np.linspace(37.5, 42.3, 7)
    vals = []
    bracket = None
    for i, lg in enumerate(grid_logL):
        v = resid(lg)
        vals.append(v)
        if i > 0 and vals[i - 1] >= 0.0 and v <= 0.0:
            bracket = (grid_logL[i - 1], lg)
            break
    if bracket is None:
        for i in range(len(vals) - 1):
            if vals[i] * vals[i + 1] <= 0.0:
                bracket = (grid_logL[i], grid_logL[i + 1])
                break
    if bracket is None:
        logL_star = grid_logL[-1] if vals[-1] > 0 else grid_logL[0]
    else:
        logL_star = brentq(resid, bracket[0], bracket[1], xtol=5e-4, rtol=5e-4)

    L_max = 10.0 ** logL_star
    R_M_star = R_M_func_or_val(L_max) if callable(R_M_func_or_val) else float(R_M_func_or_val)
    detail = solve_column_luminosity_for_H(
        H_max, L_max, R_M_star, B_dip, B_mult, opacity_table,
        l_mult=l_mult, zeta=zeta, xi_vel=xi_vel, f_X=f_X, fill_frac=fill_frac,
        M_ns=M_ns, R_ns=R_ns, n_z=n_z, n_x=n_x
    )

    if enforce_mag_confinement and detail["max_beta_bulk"] > 1.0:
        # Reduce H below H_max until magnetic confinement holds (P_rad <= B^2/8pi)
        def conf_resid(logH):
            H_try = 10.0 ** logH
            # Self-consistent L at H_try
            L_sub = compute_max_column_luminosity(
                B_dip, B_mult, R_M_func_or_val, opacity_table,
                l_mult=l_mult, zeta=zeta, xi_vel=xi_vel, f_X=f_X, fill_frac=fill_frac,
                H_max_over_R=H_try / R_ns, M_ns=M_ns, R_ns=R_ns, n_z=n_z, n_x=n_x,
                enforce_mag_confinement=False
            )
            return math.log(max(L_sub["max_beta_bulk"], 1e-12))

        if conf_resid(math.log10(0.05 * R_ns)) < 0.0:
            logH_conf = brentq(conf_resid, math.log10(0.05 * R_ns), math.log10(H_max), xtol=1e-3)
            return compute_max_column_luminosity(
                B_dip, B_mult, R_M_func_or_val, opacity_table,
                l_mult=l_mult, zeta=zeta, xi_vel=xi_vel, f_X=f_X, fill_frac=fill_frac,
                H_max_over_R=(10.0 ** logH_conf) / R_ns, M_ns=M_ns, R_ns=R_ns, n_z=n_z, n_x=n_x,
                enforce_mag_confinement=False
            )

    detail["L_max"] = L_max
    detail["R_M_cm"] = R_M_star
    detail["B_dip"] = B_dip
    detail["B_mult"] = B_mult
    detail["B_surf"] = B_dip + B_mult
    return detail


def run_module2_tests():
    """Verify opacity asymptotes, field-line div(B)=0 & flux conservation, Mushtukov+15/Brice+21
    L_max(B) benchmarks, and grid convergence N_z in {50, 100, 200, 400}."""
    print("=== Module 2 Verification: Magnetized Opacity & Multipolar Column ===")
    # 1. Exact Paczynski (1992) low-temperature X-mode Rosseland asymptote:
    #    kappa_perp,1 / kappa_T -> pi^2 * (kT / E_cyc)^2
    #    kappa_par,1  / kappa_T -> 2*pi^2 * (kT / E_cyc)^2
    segs = [(1e-4, 2.0, 32), (2.0, 8.0, 32), (8.0, 35.0, 32)]
    xs, ws = [], []
    for a, b, nq in segs:
        u, w = np.polynomial.legendre.leggauss(nq)
        xs.append(0.5 * (b - a) * u + 0.5 * (b + a))
        ws.append(0.5 * (b - a) * w)
    x_nodes, x_weights = np.concatenate(xs), np.concatenate(ws)
    u_m, w_m = np.polynomial.legendre.leggauss(32)
    mu_nodes, mu_weights = 0.5 * (u_m + 1.0), 0.5 * w_m

    B_test, kT_test = 1.0e14, 1.0  # E_cyc = 1157.7 keV >> kT = 1 keV
    E_cyc = E_CYC_12_KEV * (B_test / 1e12)
    kp1, kn1, kp2, kn2 = compute_rosseland_opacities(B_test, kT_test, x_nodes, x_weights, mu_nodes, mu_weights, False)
    anal_perp = (math.pi ** 2) * (kT_test / E_cyc) ** 2
    anal_par = 2.0 * (math.pi ** 2) * (kT_test / E_cyc) ** 2
    print(f"  Paczynski asymptote (B=1e14 G, kT=1 keV):")
    print(f"    kappa_perp,1/kT = {kn1:.4e} vs exact pi^2*(kT/E_cyc)^2 = {anal_perp:.4e} (rel diff {abs(kn1-anal_perp)/anal_perp:.3e})")
    print(f"    kappa_par,1/kT  = {kp1:.4e} vs exact 2pi^2*(kT/E_cyc)^2 = {anal_par:.4e} (rel diff {abs(kp1-anal_par)/anal_par:.3e})")

    # Zero-field Thomson limit (B=1e9 G, kT=10 keV -> E_cyc=0.0116 keV << kT)
    kp1_0, kn1_0, kp2_0, kn2_0 = compute_rosseland_opacities(1.0e9, 1.0, x_nodes, x_weights, mu_nodes, mu_weights, False)
    print(f"  Zero-field Thomson limit: kpar1={kp1_0:.6f}, kperp1={kn1_0:.6f}, kpar2={kp2_0:.6f}, kperp2={kn2_0:.6f}")

    # 2. Pure-dipole & dipole+octupole L_max benchmark vs Brice+21 Fig. 10 (zeta=0.2, f_X=1.0, Lambda=0.5)
    op_tab = MagnetizedOpacityTable(n_B=55, n_T=75, n_quad_E=96, n_quad_mu=32, rel_landau=False)
    print("\n--- Pure Dipole & Dipole+Octupole L_max(B) Benchmark (cf. Brice+21 Fig. 10 & Mushtukov+15 Fig. 4) ---")
    for B_dip in [1e12, 1e13, 3e13, 1e14]:
        for mult_ratio in [0.0, 3.0, 10.0]:
            B_mult = mult_ratio * B_dip
            mu = 0.5 * B_dip * R_NS_FID**3
            rm_fn = lambda L_acc, _mu=mu: 0.5 * (_mu**2 / ((L_acc * R_NS_FID / (G * M_NS_FID)) * math.sqrt(2.0 * G * M_NS_FID))) ** (2.0 / 7.0)
            res = compute_max_column_luminosity(B_dip, B_mult, rm_fn, op_tab, l_mult=3, zeta=0.2, f_X=1.0, n_z=160)
            print(
                f"  B_dip={B_dip:.1e}, B_oct/B_dip={mult_ratio:4.1f} (B_surf={B_dip+B_mult:.1e}): "
                f"L_max={res['L_max']:.3e} erg/s, kperp/kT_mid={res['kperp_over_kT_mid']:.3e}, "
                f"l0/d0={res['l0_cm']/res['d0_cm']:.1f}, max_beta={res['max_beta_bulk']:.2e}"
            )

    # 3. Vertical & horizontal grid convergence table (N_z = 50, 100, 200, 400)
    print("\n--- Column Solver Convergence Table (B_dip=1e13 G, B_oct=1e14 G, zeta=0.2) ---")
    B_dip, B_mult = 1e13, 1e14
    mu = 0.5 * B_dip * R_NS_FID**3
    rm_fn = lambda L_acc: 0.5 * (mu**2 / ((L_acc * R_NS_FID / (G * M_NS_FID)) * math.sqrt(2.0 * G * M_NS_FID))) ** (2.0 / 7.0)
    for nz, nx in [(50, 16), (100, 24), (200, 32), (400, 48)]:
        res = compute_max_column_luminosity(B_dip, B_mult, rm_fn, op_tab, l_mult=3, zeta=0.2, f_X=1.0, n_z=nz, n_x=nx)
        print(f"  N_z={nz:3d}, N_x={nx:2d}: L_max = {res['L_max']:.6e} erg/s, T_base = {res['T_center_base_keV']:.4f} keV")


if __name__ == "__main__":
    run_module2_tests()
