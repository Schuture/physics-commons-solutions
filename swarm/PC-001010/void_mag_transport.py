#!/usr/bin/env python3
"""
Non-Markovian, Causal, Wall-Rest-Frame Shear, Inhomogeneous, and Population-Weighted
Bounds on Galactic-Dipole Turbulent Magnetization of Cosmic Voids (PC-001010).

Reproduces benchmark values of Lark, Durrer & Schober (2026, arXiv:2611.35097),
Yamashita, Tashiro & Ichiki (2026, arXiv:2607.09484), Seller & Sigl (2026, arXiv:2510.08025),
Ghosh et al. (2026, arXiv:2510.26918), and Moorman et al. (2015, arXiv:1508.04199),
then solves:
  1. Exact Cauchy-Schwarz & Taylor-Kraichnan non-Markovian turbulent dispersion
     (single-scale Ornstein-Uhlenbeck, Kolmogorov E(k) ~ k^-5/3 cascade, plus
     Strouhal, comoving-scale, and Yamashita Table-1 interpolation robustness checks);
  2. Exact expanding-Universe hyperbolic Cattaneo-telegraph dipole PDE
     (real-space 2nd-order finite-difference + exact closed-form I_1 Bessel check);
  3. Void-wall tidal shear in the wall galaxy's rest frame via FOUR independent methods:
     (a) exact 3D anisotropic linear-shear Kraichnan-Mehler dipole integral with
         wall-galaxy superposition and non-Markovian Lagrangian variance;
     (b) exact 2D axisymmetric divergence-free 3D wall-dipole ADI PDE with the FULL
         nonlinear 3D spherical HSW velocity field v_pec(r) r_hat - v_pec(R_v) n_hat;
     (c) fixed-R_v 1D spherical-void HSW Scharfetter-Gummel PDE using v_pec(r) - v_pec(R_v);
     (d) Lagrangian evolving-R_v(t) moving-wall 1D HSW PDE (plus exact nonlinear causal
         characteristic ODE), alongside interior-galaxy halo-infall + super-Hubble PDE;
  4. Spatially inhomogeneous CGM-to-void diffusivity eta(r) dipole flux PDE
     (exact uncurling c_pump=0 and FOSA diamagnetic pumping c_pump=1/2, plus
     wall-rest-frame HSW shear sensitivity);
  5. Luminosity-weighted Moorman et al. (2015) SDSS void-galaxy dipole population
     and combined synthesis (with direct Cauchy-Schwarz velocity floors);
  6. Complete convergence suite across all numerical discretizations (+1 step beyond).

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
      python3 void_mag_transport.py
"""
import json
import os
import time
import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve_banded
from scipy.special import erf, hyp2f1, i1e

# ---------------------------------------------------------------------------
# 1. Cosmology & Unit Conversions (matching Lark+ 2026: H0=67.7, Om=0.31)
# ---------------------------------------------------------------------------
H0 = 67.7  # km s^-1 Mpc^-1
OM = 0.31
OL = 0.69
MPC_IN_KM = 3.085677581491367e19
GYR_IN_S = 3.15576e16
MPC_PER_KMS_GYR = GYR_IN_S / MPC_IN_KM  # 1.022712165e-3 Mpc / (km/s * Gyr)
H0_GYR = H0 * MPC_PER_KMS_GYR  # Gyr^-1

# Fiducial Lark+ (2026) parameters
BG_FID = 1.0e-6       # G
RG_FID = 0.007        # Mpc (7 kpc)
BMIN_FID = 3.0e-17    # G
NG_FID = 5.0e-3       # Mpc^-3
FS_FID = 0.35
FREQ_FID = 0.65
ZI_FID = 2.0


def E_z(z):
    return np.sqrt(OM * (1.0 + z) ** 3 + OL)


def H_gyr(z):
    return H0_GYR * E_z(z)


def f_growth(z):
    om_z = OM * (1.0 + z) ** 3 / (OM * (1.0 + z) ** 3 + OL)
    return om_z ** 0.55


# Precompute exact linear growth factor D(z) and lookback time t_lb(z)
_Z_TAB = np.linspace(0.0, 12.0, 24001)
_DZ_TAB = _Z_TAB[1] - _Z_TAB[0]
_DT_DZ = 1.0 / ((1.0 + _Z_TAB) * H_gyr(_Z_TAB))
_TLB_TAB = np.zeros_like(_Z_TAB)
_TLB_TAB[1:] = np.cumsum(0.5 * (_DT_DZ[:-1] + _DT_DZ[1:]) * _DZ_TAB)
T_HUBBLE, _ = quad(lambda z: 1.0 / ((1.0 + z) * H_gyr(z)), 0.0, np.inf, epsrel=1e-12)


def _build_growth_table():
    # Exact Heath (1977) integral D(a) ~ E(a) * int_0^a da' / (a' E(a'))^3
    a_grid = np.linspace(1e-5, 1.0, 20001)
    Ea = np.sqrt(OM / a_grid ** 3 + OL)
    integ = 1.0 / (a_grid * Ea) ** 3
    da = a_grid[1] - a_grid[0]
    cum = np.zeros_like(a_grid)
    cum[1:] = np.cumsum(0.5 * (integ[:-1] + integ[1:]) * da)
    D_a = Ea * cum
    D_a /= D_a[-1]
    return a_grid, D_a


_A_GROW, _D_GROW = _build_growth_table()


def D_growth(z):
    a = 1.0 / (1.0 + np.asarray(z, dtype=float))
    return np.interp(a, _A_GROW, _D_GROW)


def q_H(zi):
    val, _ = quad(lambda z: (1.0 + z) / (H_gyr(z) * T_HUBBLE), 0.0, zi, epsrel=1e-12)
    return val


def tau_com_gyr(zi):
    """Comoving conformal lookback integral int_0^{zi} dz / H(z) [Gyr]."""
    val, _ = quad(lambda z: 1.0 / H_gyr(z), 0.0, zi, epsrel=1e-12)
    return val


# ---------------------------------------------------------------------------
# 2. Exact Seller & Sigl (2026) / Lark+ (2026) Dipole Profile & Void Filling
# ---------------------------------------------------------------------------
def F_ss(u, n):
    """Auxiliary function F(u; n) in Seller & Sigl (2026) Eq. (16) / Lark+ (2026) Eq. (17)."""
    u = np.asarray(u, dtype=float)
    return 1.0 - erf(0.5 * u) + (u / np.sqrt(np.pi)) * np.exp(-0.25 * u ** 2) * (1.0 + u ** 2 / n)


def Brms_exact_dipole(r, ds, BG=BG_FID, rG=RG_FID):
    """Exact RMS magnetic field B_rms(r) of a sustained point dipole (Lark+ Eq. 22)."""
    r = np.asarray(r, dtype=float)
    m = BG * rG ** 3 / np.sqrt(2.0)
    u = r / np.sqrt(ds)
    F6 = F_ss(u, 6.0)
    F2 = F_ss(u, 2.0)
    g = np.sqrt((1.0 / 3.0) * (3.0 * F6 - F2) ** 2 + (2.0 / 3.0) * F2 ** 2)
    return (m / r ** 3) * g


def rmag_exact_dipole(r_star, BG=BG_FID, rG=RG_FID, Bmin=BMIN_FID, n_pol=3):
    """Exact magnetized radius r_mag where B_rms(r_mag) = B_min."""
    if r_star <= 0.0:
        return 0.0
    if n_pol == 3:
        ds = 0.5 * r_star ** 2
        if Brms_exact_dipole(rG, ds, BG, rG) < Bmin:
            return 0.0
        lo = rG
        hi = max(2.0 * rG, 10.0 * r_star)
        while Brms_exact_dipole(hi, ds, BG, rG) > Bmin and hi < 100.0:
            hi *= 2.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if Brms_exact_dipole(mid, ds, BG, rG) > Bmin:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)
    if n_pol == 4:
        r_vac = rG * (BG / Bmin) ** 0.25
        r_star_peak = rG * (np.sqrt(2.0 / (3.0 * np.pi)) * (BG / Bmin) * np.exp(-2.0)) ** 0.25
        if r_star >= r_star_peak:
            return r_vac
        arg = np.sqrt(2.0 / (3.0 * np.pi)) * (BG / Bmin) * (rG / r_star) ** 4
        return min(r_vac, r_star * np.sqrt(2.0 * np.log(arg)))
    else:
        r_vac = rG * (BG / Bmin) ** (1.0 / n_pol)
        r_star_peak = rG * (np.sqrt(2.0 / (3.0 * np.pi)) * (BG / Bmin) * np.exp(-0.5 * n_pol)) ** (1.0 / n_pol)
        if r_star >= r_star_peak:
            return r_vac
        arg = np.sqrt(2.0 / (3.0 * np.pi)) * (BG / Bmin) * (rG / r_star) ** n_pol
        return min(r_vac, r_star * np.sqrt(2.0 * np.log(arg)))


def rmag_exact_dipole_vec(r_star, BG_arr, rG_arr, Bmin=BMIN_FID, n_pol=3):
    """Vectorized exact magnetized radius r_mag where B_rms(r_mag) = B_min."""
    BG_arr = np.asarray(BG_arr, dtype=float)
    rG_arr = np.asarray(rG_arr, dtype=float)
    if r_star <= 0.0:
        return np.zeros_like(BG_arr)
    if n_pol == 3:
        ds = 0.5 * r_star ** 2
        B_at_rG = Brms_exact_dipole(rG_arr, ds, BG_arr, rG_arr)
        valid = B_at_rG >= Bmin
        lo = rG_arr.copy()
        hi = np.maximum(2.0 * rG_arr, 12.0 * r_star)
        for _ in range(55):
            mid = 0.5 * (lo + hi)
            B_mid = Brms_exact_dipole(mid, ds, BG_arr, rG_arr)
            above = B_mid > Bmin
            lo = np.where(above, mid, lo)
            hi = np.where(above, hi, mid)
        return np.where(valid, 0.5 * (lo + hi), 0.0)
    else:
        arg = np.sqrt(2.0 / (3.0 * np.pi)) * (BG_arr / Bmin) * (rG_arr / r_star) ** n_pol
        r_vac = rG_arr * (BG_arr / Bmin) ** (1.0 / n_pol)
        return np.where(arg > 1.0, r_star * np.sqrt(2.0 * np.log(np.maximum(arg, 1.0))), np.minimum(r_vac, r_star))


def rmag_farfield(r_star, BG=BG_FID, rG=RG_FID, Bmin=BMIN_FID, n_pol=3):
    """Lark+ (2026) Eq. (26) far-field analytic reach."""
    if r_star <= 0.0:
        return 0.0
    arg = np.sqrt(2.0 / (3.0 * np.pi)) * (BG / Bmin) * (rG / r_star) ** n_pol
    if arg <= 1.0:
        return 0.0
    return r_star * np.sqrt(2.0 * np.log(arg))


def sdss_void_fV_grid(NR=200):
    """Volume-weighted SDSS DR7 VoidFinder radius distribution on [14.9, 34.8] Mpc."""
    R = np.linspace(14.9, 34.8, NR)
    mu_ln = np.log(23.5)
    sig_ln = 0.20
    w = np.exp(-0.5 * ((np.log(R) - mu_ln) / sig_ln) ** 2) / R
    w /= np.trapezoid(w, R)
    return R, w


def void_filling_factor(x_wall, r_in, nG=NG_FID, fs=FS_FID, R_mode="sdss", NR=200):
    """Compute f_shell, f_in, f_void, f_tot for wall penetration x_wall and interior reach r_in."""
    fin = 1.0 - np.exp(-(4.0 * np.pi / 3.0) * nG * (r_in ** 3))
    if R_mode == "sdss":
        R, fV = sdss_void_fV_grid(NR)
        fshell_R = np.where(x_wall >= R, 1.0, 1.0 - (1.0 - x_wall / R) ** 3)
        fshell = float(np.trapezoid(fshell_R * fV, R))
    else:
        R_val = float(R_mode)
        fshell = 1.0 if x_wall >= R_val else 1.0 - (1.0 - x_wall / R_val) ** 3
    fvoid = 1.0 - (1.0 - fshell) * (1.0 - fin)
    ftot = fs + (1.0 - fs) * fvoid
    return {"f_shell": fshell, "f_in": fin, "f_void": fvoid, "f_tot": ftot}


def solve_eta_req(target_ftot=FREQ_FID, nG=NG_FID, fs=FS_FID, R_mode="sdss",
                  zi=ZI_FID, BG=BG_FID, rG=RG_FID, Bmin=BMIN_FID, n_pol=3,
                  use_farfield=False):
    """Find Markovian eta_req [Mpc km/s] achieving target_ftot."""
    qH_val = q_H(zi)

    def ftot_of_eta(eta):
        r_star = np.sqrt(2.0 * qH_val * eta * MPC_PER_KMS_GYR * T_HUBBLE)
        rm = rmag_farfield(r_star, BG, rG, Bmin, n_pol) if use_farfield else rmag_exact_dipole(r_star, BG, rG, Bmin, n_pol)
        return void_filling_factor(rm, rm, nG=nG, fs=fs, R_mode=R_mode)["f_tot"]

    lo, hi = 1e-3, 1e3
    for _ in range(60):
        mid = np.sqrt(lo * hi)
        if ftot_of_eta(mid) < target_ftot:
            lo = mid
        else:
            hi = mid
    return np.sqrt(lo * hi)


# ---------------------------------------------------------------------------
# 3. Pillar 1: Non-Markovian Taylor-Kraichnan & Causal Cattaneo-Telegraph
# ---------------------------------------------------------------------------
def taylor_kraichnan_transport(u_fn, lam_fn, zi=ZI_FID, Nz=2000, strouhal=1.0, kolmogorov=False, Nk=120):
    """
    Compute exact expanding-Universe Lagrangian dispersion sigma_x^2(z_i):
      - Single-scale Ornstein-Uhlenbeck autocorrelation C(t1,t2) = exp(-|phi(t1)-phi(t2)|)
      - Optional Kolmogorov cascade E(k) ~ k^-5/3 for k >= k0 = 2*pi/lam, tau_c(k) = tau_0 (k/k0)^(-2/3)
      - Markovian limit 2*Delta_s = 2 * int_0^{zi} eta(z) (1+z)/H(z) dz
      - Exact Cauchy-Schwarz causal bound chi_max = int_0^{zi} u(z)/(sqrt(3) H(z)) dz
    """
    zs = np.linspace(0.0, zi, Nz + 1)
    dz = zi / Nz
    u = np.array([u_fn(z) for z in zs], dtype=float)
    lam = np.array([lam_fn(z) for z in zs], dtype=float)
    eta = (1.0 / 3.0) * strouhal * u * lam  # Mpc km/s
    tau_c = strouhal * lam / (u * MPC_PER_KMS_GYR)  # Gyr

    Hz = H_gyr(zs)
    Kdz = (u / (np.sqrt(3.0) * Hz)) * MPC_PER_KMS_GYR  # d chi / dz [Mpc]
    ds_dz = eta * (1.0 + zs) / Hz * MPC_PER_KMS_GYR    # d(Delta_s) / dz [Mpc^2]
    dphi_dz = 1.0 / ((1.0 + zs) * Hz * tau_c)

    phi = np.zeros(Nz + 1)
    phi[1:] = np.cumsum(0.5 * (dphi_dz[:-1] + dphi_dz[1:]) * dz)

    w = np.full(Nz + 1, dz)
    w[0] *= 0.5
    w[-1] *= 0.5
    Kw = Kdz * w

    chi_max = float(np.sum(Kw))
    r_ball = float(np.sqrt(3.0) * chi_max)
    Delta_s = float(np.trapezoid(ds_dz, zs))
    r_star_M = float(np.sqrt(2.0 * Delta_s))
    eta_bar_M = float(Delta_s / (q_H(zi) * T_HUBBLE * MPC_PER_KMS_GYR))

    def eval_sigma2_batch(rate_mults):
        rm = np.asarray(rate_mults, dtype=float)
        S = np.zeros_like(rm)
        total = np.zeros_like(rm)
        dphi_base = np.diff(phi)
        K_mid_arr = 0.5 * (Kdz[:-1] + Kdz[1:]) * dz
        for j in range(Nz):
            dphi = rm * dphi_base[j]
            K_mid = K_mid_arr[j]
            e_d = np.exp(-dphi)
            small = dphi <= 1e-6
            dp_safe = np.where(small, 1.0, dphi)
            f1 = np.where(small, 1.0 - 0.5 * dphi + dphi ** 2 / 6.0, (1.0 - e_d) / dp_safe)
            f2 = np.where(small, 1.0 - dphi / 3.0 + dphi ** 2 / 12.0, 2.0 * (dp_safe - 1.0 + e_d) / (dp_safe ** 2))
            total += 2.0 * S * K_mid * f1 + (K_mid ** 2) * f2
            S = S * e_d + K_mid * f1
        return total

    sigma_x2 = float(eval_sigma2_batch(np.array([1.0]))[0])
    sigma_x = float(np.sqrt(sigma_x2))
    eta_eff = float(sigma_x2 / (2.0 * q_H(zi) * T_HUBBLE * MPC_PER_KMS_GYR))
    eta_max_CS = float(chi_max ** 2 / (2.0 * q_H(zi) * T_HUBBLE * MPC_PER_KMS_GYR))

    res = {
        "zi": zi,
        "N_turnovers": float(phi[-1]),
        "tau_c0_Gyr": float(tau_c[0]),
        "eta_bar_Markov": eta_bar_M,
        "r_star_Markov": r_star_M,
        "r_mag_Markov": float(rmag_exact_dipole(r_star_M)),
        "sigma_x_TK": sigma_x,
        "eta_eff_TK": eta_eff,
        "suppression_TK": float(sigma_x2 / (2.0 * Delta_s)),
        "r_mag_TK": float(rmag_exact_dipole(sigma_x)),
        "chi_max_causal": chi_max,
        "r_ball_3D": r_ball,
        "eta_max_CS": eta_max_CS,
    }

    if kolmogorov:
        y_grid = np.geomspace(1.0, 1e3, Nk)
        pdf = (2.0 / 3.0) * y_grid ** (-5.0 / 3.0)
        pdf /= np.trapezoid(pdf, y_grid)
        sig2_k = eval_sigma2_batch(y_grid ** (2.0 / 3.0))
        sigma_x2_kolm = float(np.trapezoid(pdf * sig2_k, y_grid))
        sigma_x_kolm = float(np.sqrt(sigma_x2_kolm))
        res["sigma_x_Kolm"] = sigma_x_kolm
        res["eta_eff_Kolm"] = float(sigma_x2_kolm / (2.0 * q_H(zi) * T_HUBBLE * MPC_PER_KMS_GYR))
        res["suppression_Kolm"] = float(sigma_x2_kolm / (2.0 * Delta_s))
        res["r_mag_Kolm"] = float(rmag_exact_dipole(sigma_x_kolm))

    return res


def solve_telegraph_pde(chi_tot, ell_eff_fn, rmin=RG_FID, Rmax=4.0, dr=0.001, cfl=1.0,
                        BG=BG_FID, rG=RG_FID, ramp_width=None):
    """
    Exact dispersion-free real-space 2nd-order hyperbolic solver for the expanding-Universe
    Cattaneo-telegraph dipole flux-function PDE:
      d^2 psi / d chi^2 + (1 / ell_eff(chi)) d psi / d chi = d^2 psi / dr^2 - (2 / r^2) psi
    Uses exact CFL = 1 (dchi = dr) with time-centered implicit centrifugal stabilization
    preserving the exact discrete light cone r <= rmin + chi to machine zero.
    """
    Nchi = max(10, int(np.round(chi_tot / dr)))
    dchi = chi_tot / Nchi
    dr_eff = dchi / cfl
    r = np.arange(rmin, Rmax + 0.5 * dr_eff, dr_eff)
    Nr = len(r)

    m = BG * rG ** 3 / np.sqrt(2.0)
    psi_bc = m / rmin
    psi_prev = np.zeros(Nr)
    psi_curr = np.zeros(Nr)

    lam2 = cfl ** 2
    cent_dt2 = (dchi ** 2) / (r[1:-1] ** 2)
    chi_ramp = rG if ramp_width is None else ramp_width

    for n in range(Nchi):
        chi_n = n * dchi
        gam = 0.5 / ell_eff_fn(chi_n + 0.5 * dchi)
        bc_n = psi_bc * (1.0 - np.exp(-(chi_n / chi_ramp) ** 2)) if chi_n < 10.0 * chi_ramp else psi_bc
        psi_curr[0] = bc_n
        psi_curr[-1] = 0.0

        lap_dt2 = lam2 * (psi_curr[2:] - 2.0 * psi_curr[1:-1] + psi_curr[:-2])
        gd = gam * dchi
        psi_next = np.zeros(Nr)
        psi_next[1:-1] = (2.0 * psi_curr[1:-1] - (1.0 - gd + cent_dt2) * psi_prev[1:-1] + lap_dt2) / (1.0 + gd + cent_dt2)

        chi_np1 = (n + 1) * dchi
        psi_next[0] = psi_bc * (1.0 - np.exp(-(chi_np1 / chi_ramp) ** 2)) if chi_np1 < 10.0 * chi_ramp else psi_bc
        psi_prev, psi_curr = psi_curr, psi_next

    dpsi_dr = np.gradient(psi_curr, dr_eff, edge_order=2)
    Br0 = 2.0 * psi_curr / (r ** 2)
    Bth0 = -dpsi_dr / r
    Brms = np.sqrt((1.0 / 3.0) * Br0 ** 2 + (2.0 / 3.0) * Bth0 ** 2)
    return r, Brms


def telegraph_exact_bessel_1d_check(r_arr, chi, ell_eff):
    """Closed-form real-space 3D Cattaneo-telegraph Green's function wake (for r < chi)."""
    gam = 0.5 / ell_eff
    out = np.zeros_like(r_arr, dtype=float)
    for idx, r in enumerate(r_arr):
        if r >= chi:
            out[idx] = 0.0
        else:
            arg = gam * np.sqrt(chi ** 2 - r ** 2)
            out[idx] = (np.exp(-gam * (chi - np.sqrt(chi ** 2 - r ** 2)))
                        * (gam / (4.0 * np.pi * np.sqrt(chi ** 2 - r ** 2))) * i1e(arg))
    return out


def rmag_from_profile(r, B, Bmin=BMIN_FID):
    """Extract magnetized radius r_mag where B(r) crosses below B_min."""
    idx = np.where(B >= Bmin)[0]
    if len(idx) == 0:
        return 0.0
    last = idx[-1]
    if last == len(r) - 1:
        return float(r[-1])
    if B[last + 1] <= 0.0:
        return float(r[last])
    frac = (np.log(B[last]) - np.log(Bmin)) / (np.log(B[last]) - np.log(B[last + 1]))
    return float(r[last] + frac * (r[last + 1] - r[last]))


# ---------------------------------------------------------------------------
# 4. Pillar 2: Wall-Rest-Frame Void Tidal Shear & Interior-Galaxy Dynamics
# ---------------------------------------------------------------------------
def hsw_Delta(r_over_R, delta_c=-0.85, rs_over_R=0.95):
    """Hamaus, Sutter & Wandelt (2014, arXiv:1403.5499) enclosed void density contrast Delta(r)."""
    alpha = -2.0 * (rs_over_R - 2.0)
    beta = 17.5 * rs_over_R - 6.5 if rs_over_R < 0.91 else -9.8 * rs_over_R + 18.4
    x = np.asarray(r_over_R, dtype=float)
    t1 = delta_c * hyp2f1(1.0, 3.0 / beta, 3.0 / beta + 1.0, -(x ** beta))
    t2 = -3.0 * delta_c * ((x / rs_over_R) ** alpha) / (alpha + 3.0) * hyp2f1(
        1.0, (alpha + 3.0) / beta, (alpha + 3.0) / beta + 1.0, -(x ** beta)
    )
    return t1 + t2


def hsw_vpec_kms(r_Mpc, R_v=22.0, z=0.0, delta_c=-0.85, rs_over_R=0.95):
    """Radial peculiar outflow velocity v_pec(r, z) [km/s] about the void center (outward > 0)."""
    x = np.asarray(r_Mpc, dtype=float) / R_v
    Del = hsw_Delta(x, delta_c=delta_c, rs_over_R=rs_over_R)
    a = 1.0 / (1.0 + z)
    return -(1.0 / 3.0) * a * (H0 * E_z(z)) * f_growth(z) * D_growth(z) * Del * r_Mpc


def hsw_wall_shear_rates(R_v=22.0, delta_c=-0.85, rs_over_R=0.95):
    """
    Exact z=0 HSW wall kinematics in the wall galaxy's rest frame at r = R_v:
      - v_wall_0_kms: bulk outward speed v_pec(R_v) [km/s] carrying both wall gas and wall galaxies.
      - kappa_wall_0: normal inward-velocity compression rate -d(v_pec)/dr|_{R_v}
                      = (1/3) H0 f0 [3 delta_0(R_v) - 2 Delta_0(R_v)] [km/s/Mpc].
      - kappa_perp_0: tangential wall-stretching rate v_pec(R_v) / R_v
                      = -(1/3) H0 f0 Delta_0(R_v) [km/s/Mpc].
    Note that kappa_wall_0 and kappa_perp_0 are independent of R_v for fixed (delta_c, rs/R_v),
    and -kappa_wall_0 + 2*kappa_perp_0 = -H0 f0 delta_0(R_v) satisfies linear continuity identically.
    """
    alpha = -2.0 * (rs_over_R - 2.0)
    delta_Rv = delta_c * (1.0 - (1.0 / rs_over_R) ** alpha) / 2.0
    Delta_Rv = float(hsw_Delta(1.0, delta_c=delta_c, rs_over_R=rs_over_R))
    f0 = f_growth(0.0)
    kappa_wall_0 = (1.0 / 3.0) * H0 * f0 * (3.0 * delta_Rv - 2.0 * Delta_Rv)
    kappa_perp_0 = -(1.0 / 3.0) * H0 * f0 * Delta_Rv
    v_wall_0 = kappa_perp_0 * R_v
    return {
        "v_wall_0_kms": float(v_wall_0),
        "kappa_wall_0_kms_per_Mpc": float(kappa_wall_0),
        "kappa_perp_0_kms_per_Mpc": float(kappa_perp_0),
        "delta_Rv": float(delta_Rv),
        "Delta_Rv": float(Delta_Rv),
    }


def wall_dipole_restframe_3d(x_arr, eta_bar, kappa_wall0, kappa_perp0, zi=ZI_FID,
                             BG=BG_FID, rG=RG_FID, Nz=2000,
                             include_wall_superposition=False, d_wall=1.0):
    """
    Exact 3D divergence-free Kraichnan-Mehler / Fourier-characteristic dipole field
    for a wall galaxy at x=0 diffusing inward (+x) in its own rest frame under the
    linearized HSW tidal velocity tensor:
      v_rel(x, rho_perp, z) = (-kappa_wall(z) * x, +kappa_perp(z) * rho_perp),
    where kappa_i(z) = kappa_{i,0} * [a(z) E(z) f(z) D(z) / f(0)].
    Satisfies d_t B~ = (1/a) curl(v_rel x B~) + (eta/a^2) nabla^2 B~ + 4*pi*(eta/a^2) curl(curl M~)
    and div(B~) = 0 identically; reduces to Seller & Sigl (2026) at kappa=0 and to the
    exact Pillar 2B super-Hubble radial dipole PDE when kappa_wall = -kappa_perp = -kappa_sh.
    """
    zs = zi * (np.linspace(0.0, 1.0, Nz + 1) ** 2)
    dz = np.diff(zs)
    a = 1.0 / (1.0 + zs)
    Hz = H_gyr(zs)
    g_z = a * E_z(zs) * f_growth(zs) * D_growth(zs) / f_growth(0.0)
    dLx = kappa_wall0 * g_z / Hz * MPC_PER_KMS_GYR
    dLp = kappa_perp0 * g_z / Hz * MPC_PER_KMS_GYR
    Lx = np.zeros(Nz + 1)
    Lp = np.zeros(Nz + 1)
    Lx[1:] = np.cumsum(0.5 * (dLx[:-1] + dLx[1:]) * dz)
    Lp[1:] = np.cumsum(0.5 * (dLp[:-1] + dLp[1:]) * dz)
    Sx = np.exp(-Lx)
    Sp = np.exp(+Lp)

    ds_base = eta_bar * (1.0 + zs) / Hz * MPC_PER_KMS_GYR
    dsx_dz = ds_base * (Sx ** 2)
    dsp_dz = ds_base * (Sp ** 2)
    sx = np.zeros(Nz + 1)
    sp = np.zeros(Nz + 1)
    sx[1:] = np.cumsum(0.5 * (dsx_dz[:-1] + dsx_dz[1:]) * dz)
    sp[1:] = np.cumsum(0.5 * (dsp_dz[:-1] + dsp_dz[1:]) * dz)

    sx_m = 0.5 * (sx[:-1] + sx[1:])
    sp_m = 0.5 * (sp[:-1] + sp[1:])
    Sx_m = 0.5 * (Sx[:-1] + Sx[1:])
    Sp_m = 0.5 * (Sp[:-1] + Sp[1:])
    ds0_m = 0.5 * (ds_base[:-1] + ds_base[1:]) * dz

    m = BG * rG ** 3 / np.sqrt(2.0)
    x_arr = np.asarray(x_arr, dtype=float)

    def single_Brms_vec(x_vec, rho=0.0):
        x2 = x_vec[:, None] ** 2
        r2 = rho ** 2
        inv_sx = 1.0 / sx_m[None, :]
        inv_sp = 1.0 / sp_m[None, :]
        I = ((4.0 * np.pi * sx_m[None, :]) ** (-0.5)
             * (4.0 * np.pi * sp_m[None, :]) ** (-1.0)
             * np.exp(-0.25 * x2 * inv_sx - 0.25 * r2 * inv_sp))
        wI = (4.0 * np.pi * m) * I * ds0_m[None, :]
        Ax = 0.5 * inv_sx - 0.25 * x2 * (inv_sx ** 2)
        Ay = 0.5 * inv_sp - 0.25 * r2 * (inv_sp ** 2)
        Az = 0.5 * inv_sp
        Sx1 = Sx_m[None, :]
        Sp1 = Sp_m[None, :]
        Sx2 = Sx1 ** 2
        Sp2 = Sp1 ** 2
        Bxx = np.sum(Sx1 * Sp2 * (Ay + Az) * wI, axis=1)
        Byy = np.sum(Sp1 * (Sx2 * Ax + Sp2 * Az) * wI, axis=1)
        Bzz = np.sum(Sp1 * (Sx2 * Ax + Sp2 * Ay) * wI, axis=1)
        if rho == 0.0:
            return np.sqrt((1.0 / 3.0) * (Bxx ** 2 + Byy ** 2 + Bzz ** 2))
        Axy = -0.25 * x_vec[:, None] * rho * inv_sx * inv_sp
        Bxy = np.sum(Sx1 * (-Sx1 * Sp1 * Axy) * wI, axis=1)
        Byx = np.sum(Sp1 * (-Sx1 * Sp1 * Axy) * wI, axis=1)
        return np.sqrt((1.0 / 3.0) * (Bxx ** 2 + Byy ** 2 + Bzz ** 2 + Bxy ** 2 + Byx ** 2))

    if not include_wall_superposition:
        return single_Brms_vec(x_arr, 0.0)
    rhos = np.geomspace(0.05, 8.0, 50)
    rho_cut = d_wall / np.sqrt(np.pi)
    rhos_use = rhos[rhos >= rho_cut]
    B0_sq = single_Brms_vec(x_arr, 0.0) ** 2
    B_rho_sq = np.array([single_Brms_vec(x_arr, rh) ** 2 for rh in rhos_use])
    surf_sq = np.trapezoid(2.0 * np.pi * rhos_use[:, None] * B_rho_sq / (d_wall ** 2), rhos_use, axis=0)
    return np.sqrt(B0_sq + surf_sq)


def wall_xmag_restframe_3d(eta_bar, kappa_wall0, kappa_perp0, Bmin=BMIN_FID, zi=ZI_FID,
                           rG=RG_FID, Nz=2000, include_wall_superposition=False, d_wall=1.0):
    """Wall-galaxy magnetized reach x_wall [Mpc] in the wall galaxy's rest frame."""
    xs = np.geomspace(rG, 12.0, 260)
    Bs = wall_dipole_restframe_3d(xs, eta_bar, kappa_wall0, kappa_perp0, zi=zi, rG=rG, Nz=Nz,
                                  include_wall_superposition=include_wall_superposition, d_wall=d_wall)
    return max(rG, rmag_from_profile(xs, Bs, Bmin=Bmin))


def wall_xmag_nonmarkovian_tk_restframe(u_fn, lam_fn, kappa_wall0, kappa_perp0,
                                        Bmin=BMIN_FID, zi=ZI_FID, BG=BG_FID, rG=RG_FID,
                                        Nz=2000, strouhal=1.0):
    """
    Exact non-Markovian Taylor-Kraichnan 3D dipole penetration in the wall galaxy's
    rest-frame tidal shear flow v_rel = (-kappa_wall x, +kappa_perp rho_perp).
    Computes exact Lagrangian parcel variances sigma_{x,wall}^2(0, z_e) and
    sigma_{perp,wall}^2(0, z_e) along characteristics x_dot = -(kappa_wall/a)x + v'_x/a,
    plus the exact wall-rest-frame 1D causal horizon chi_max_wall = int_0^{z_i} S_x u/(sqrt(3) H) dz.
    Reduces identically to Pillar 1 TK when kappa=0 and to Markovian 3D shear as tau_c -> 0.
    """
    zs = zi * (np.linspace(0.0, 1.0, Nz + 1) ** 2)
    dz = np.diff(zs)
    a = 1.0 / (1.0 + zs)
    Hz = H_gyr(zs)
    u = np.array([u_fn(z) for z in zs], dtype=float)
    lam = np.array([lam_fn(z) for z in zs], dtype=float)
    tau_c = strouhal * lam / (u * MPC_PER_KMS_GYR)
    Kdz = (u / (np.sqrt(3.0) * Hz)) * MPC_PER_KMS_GYR
    dphi_dz = 1.0 / ((1.0 + zs) * Hz * tau_c)
    phi = np.zeros(Nz + 1)
    phi[1:] = np.cumsum(0.5 * (dphi_dz[:-1] + dphi_dz[1:]) * dz)

    g_z = a * E_z(zs) * f_growth(zs) * D_growth(zs) / f_growth(0.0)
    dLx = kappa_wall0 * g_z / Hz * MPC_PER_KMS_GYR
    dLp = kappa_perp0 * g_z / Hz * MPC_PER_KMS_GYR
    Lx = np.zeros(Nz + 1)
    Lp = np.zeros(Nz + 1)
    Lx[1:] = np.cumsum(0.5 * (dLx[:-1] + dLx[1:]) * dz)
    Lp[1:] = np.cumsum(0.5 * (dLp[:-1] + dLp[1:]) * dz)
    Sx = np.exp(-Lx)
    Sp = np.exp(+Lp)

    def cum_half_var(S_arr):
        out = np.zeros(Nz + 1)
        S_acc = 0.0
        tot = 0.0
        KS = Kdz * S_arr
        for j in range(Nz):
            dphi = phi[j + 1] - phi[j]
            K_mid = 0.5 * (KS[j] + KS[j + 1]) * dz[j]
            e_d = np.exp(-dphi)
            if dphi > 1e-6:
                f1 = (1.0 - e_d) / dphi
                f2 = 2.0 * (dphi - 1.0 + e_d) / (dphi ** 2)
            else:
                f1 = 1.0 - 0.5 * dphi + dphi ** 2 / 6.0
                f2 = 1.0 - dphi / 3.0 + dphi ** 2 / 12.0
            tot += 2.0 * S_acc * K_mid * f1 + (K_mid ** 2) * f2
            S_acc = S_acc * e_d + K_mid * f1
            out[j + 1] = 0.5 * tot
        return out

    s0 = cum_half_var(np.ones_like(Sx))
    sx = cum_half_var(Sx)
    sp = cum_half_var(Sp)
    chi_max_wall = float(np.trapezoid(Kdz * Sx, zs))

    sx_m = np.maximum(0.5 * (sx[:-1] + sx[1:]), 1e-30)
    sp_m = np.maximum(0.5 * (sp[:-1] + sp[1:]), 1e-30)
    Sx_m = 0.5 * (Sx[:-1] + Sx[1:])
    Sp_m = 0.5 * (Sp[:-1] + Sp[1:])
    ds0_m = s0[1:] - s0[:-1]

    m = BG * rG ** 3 / np.sqrt(2.0)
    xs = np.geomspace(rG, 10.0, 260)
    inv_sx = 1.0 / sx_m[None, :]
    inv_sp = 1.0 / sp_m[None, :]
    G_aniso = ((4.0 * np.pi * sx_m[None, :]) ** (-0.5)
               * (4.0 * np.pi * sp_m[None, :]) ** (-1.0)
               * np.exp(-0.25 * (xs[:, None] ** 2) * inv_sx))
    wG = (4.0 * np.pi * m) * G_aniso * ds0_m[None, :]
    Bx = np.sum((Sx_m[None, :] * (Sp_m[None, :] ** 2) * inv_sp) * wG, axis=1)
    By = np.sum(Sp_m[None, :] * ((Sx_m[None, :] ** 2) * (0.5 * inv_sx - 0.25 * (xs[:, None] ** 2) * (inv_sx ** 2))
                                 + (Sp_m[None, :] ** 2) * (0.5 * inv_sp)) * wG, axis=1)
    Bs = np.sqrt((1.0 / 3.0) * Bx ** 2 + (2.0 / 3.0) * By ** 2)
    return {
        "x_wall_TK": max(rG, rmag_from_profile(xs, Bs, Bmin=Bmin)),
        "sigma_x_wall": float(np.sqrt(2.0 * sx[-1])),
        "chi_max_wall": chi_max_wall,
    }


def _bernoulli(z):
    """Overflow-safe exact Bernoulli function B(z) = z / (exp(z) - 1) for Scharfetter-Gummel."""
    z = np.asarray(z, dtype=float)
    out = np.empty_like(z)
    small = np.abs(z) < 1e-4
    large_pos = z > 500.0
    large_neg = z < -500.0
    mid = ~(small | large_pos | large_neg)
    zs = z[small]
    out[small] = 1.0 - 0.5 * zs + (zs ** 2) / 12.0 - (zs ** 4) / 720.0
    out[large_pos] = 0.0
    out[large_neg] = -z[large_neg]
    zm = z[mid]
    out[mid] = zm / np.expm1(zm)
    return out


def solve_spherical_void_wall_pde(eta_bar, R_v=22.0, delta_c=-0.85, rs_over_R=0.95,
                                  zi=ZI_FID, BG=BG_FID, rG=RG_FID, Nr=1000, Nt=1600,
                                  alpha_stretch=5.0, moving_wall_Rv=False):
    """
    Independent 1D spherical-void radial advection-diffusion PDE in the WALL GALAXY'S
    REST FRAME for a transverse wall field diffusing inward from the void wall against
    the FULL nonlinear HSW relative velocity v_rel(r, z) = v_pec(r, z) - v_pec(R_v, z):
      d(chi)/dt + d/dr((v_rel(r, z)/a) * chi) = (eta/a^2) * [d^2(chi)/dr^2 - 2*chi/r^2]
    where chi = r * B_perp (exact flux-conserving toroidal induction equation).
    - moving_wall_Rv=False: fixed-grid wall rest frame on r in [0, R_v] with v_rel(R_v) = 0.
    - moving_wall_Rv=True:  exact Lagrangian moving-wall coordinate x = R_v(t) - r tracking
                            the super-Hubble expansion of R_v(t) from z_i to R_v(0) = R_v.
    Uses a wall-clustered stretched mesh, graded time steps, and conservative Scharfetter-Gummel
    exponential flux discretization.
    """
    t_tot = float(np.interp(zi, _Z_TAB, _TLB_TAB))
    t_grid = t_tot * (np.linspace(0.0, 1.0, Nt + 1) ** 2)
    z_grid = np.interp(t_tot - t_grid, _TLB_TAB, _Z_TAB)

    r_star = np.sqrt(2.0 * q_H(zi) * eta_bar * MPC_PER_KMS_GYR * T_HUBBLE)
    B_wall_bc = np.sqrt(2.0 / (3.0 * np.pi)) * BG * (rG / r_star) ** 3
    eta_u = eta_bar * MPC_PER_KMS_GYR
    Del_wall = float(hsw_Delta(1.0, delta_c=delta_c, rs_over_R=rs_over_R)) if delta_c != 0.0 else 0.0

    if not moving_wall_Rv:
        s = np.linspace(0.0, 1.0, Nr)
        x_from_wall = R_v * np.sinh(alpha_stretch * s) / np.sinh(alpha_stretch)
        r = R_v - x_from_wall[::-1]
        r[0] = 0.0
        r[-1] = R_v
        h_face = np.diff(r)
        r_mid = 0.5 * (r[:-1] + r[1:])
        dr_cell = np.diff(r_mid)
        ri = r[1:-1]
        h_m = h_face[:-1]
        h_p = h_face[1:]
        Del_mid = hsw_Delta(r_mid / R_v, delta_c=delta_c, rs_over_R=rs_over_R) if delta_c != 0.0 else np.zeros_like(r_mid)

        chi_bc = R_v * B_wall_bc
        chi = np.zeros(Nr)
        chi[-1] = chi_bc
        n_int = Nr - 2

        for n in range(Nt):
            dt = t_grid[n + 1] - t_grid[n]
            zm = 0.5 * (z_grid[n] + z_grid[n + 1])
            am = 1.0 / (1.0 + zm)
            theta = 1.0 if n < 6 else 0.5

            D_diff = eta_u / (am ** 2)
            v_fac = -(1.0 / 3.0) * H_gyr(zm) * f_growth(zm) * D_growth(zm)
            u_face = v_fac * (Del_mid * r_mid - Del_wall * R_v)

            P_face = u_face * h_face / D_diff
            B_pos = _bernoulli(P_face)
            B_neg = _bernoulli(-P_face)

            c_p = (D_diff / (dr_cell * h_p)) * B_pos[1:]
            c_m = (D_diff / (dr_cell * h_m)) * B_neg[:-1]
            c_0 = -(D_diff / dr_cell) * (B_neg[1:] / h_p + B_pos[:-1] / h_m) - 2.0 * D_diff / (ri ** 2)

            rhs = ((1.0 + (1.0 - theta) * dt * c_0) * chi[1:-1]
                   + (1.0 - theta) * dt * c_m * chi[:-2]
                   + (1.0 - theta) * dt * c_p * chi[2:])
            rhs[-1] += theta * dt * c_p[-1] * chi_bc

            ab = np.zeros((3, n_int))
            ab[0, 1:] = -theta * dt * c_p[:-1]
            ab[1, :] = 1.0 - theta * dt * c_0
            ab[2, :-1] = -theta * dt * c_m[1:]
            chi[1:-1] = solve_banded((1, 1), ab, rhs)
            chi[0] = 0.0
            chi[-1] = chi_bc

        B_prof = np.zeros(Nr)
        B_prof[1:] = chi[1:] / r[1:]
        return R_v - r[::-1], B_prof[::-1]
    else:
        # Exact Lagrangian moving-wall void radius R_v(z) integrating dR_v/dt = v_pec(R_v, z)/a
        zs_int = np.linspace(0.0, zi, 4001)
        dlnR_dz = (1.0 / 3.0) * f_growth(zs_int) * D_growth(zs_int) * Del_wall / (1.0 + zs_int)
        lnR = np.zeros_like(zs_int)
        lnR[1:] = np.cumsum(0.5 * (dlnR_dz[:-1] + dlnR_dz[1:]) * (zs_int[1] - zs_int[0]))
        Rv_of_z = R_v * np.exp(lnR)

        Xmax = min(18.0, 0.9 * float(Rv_of_z[-1]))
        s = np.linspace(0.0, 1.0, Nr)
        x = Xmax * np.sinh(alpha_stretch * s) / np.sinh(alpha_stretch)
        h_face = np.diff(x)
        x_mid = 0.5 * (x[:-1] + x[1:])
        dx_cell = np.diff(x_mid)
        xi_int = x[1:-1]
        h_m = h_face[:-1]
        h_p = h_face[1:]

        chi = np.zeros(Nr)
        chi[0] = float(Rv_of_z[-1]) * B_wall_bc
        n_int = Nr - 2

        for n in range(Nt):
            dt = t_grid[n + 1] - t_grid[n]
            zm = 0.5 * (z_grid[n] + z_grid[n + 1])
            am = 1.0 / (1.0 + zm)
            Rv_m = float(np.interp(zm, zs_int, Rv_of_z))
            Rv_np1 = float(np.interp(z_grid[n + 1], zs_int, Rv_of_z))
            chi_bc_np1 = Rv_np1 * B_wall_bc
            theta = 1.0 if n < 6 else 0.5

            D_diff = eta_u / (am ** 2)
            r_face = np.maximum(1e-3, Rv_m - x_mid)
            Del_face = hsw_Delta(r_face / Rv_m, delta_c=delta_c, rs_over_R=rs_over_R) if delta_c != 0.0 else np.zeros_like(r_face)
            v_fac = -(1.0 / 3.0) * H_gyr(zm) * f_growth(zm) * D_growth(zm)
            u_x = -v_fac * (Del_face * r_face - Del_wall * Rv_m)

            P_face = u_x * h_face / D_diff
            B_pos = _bernoulli(P_face)
            B_neg = _bernoulli(-P_face)
            r_int = np.maximum(1e-3, Rv_m - xi_int)

            c_p = (D_diff / (dx_cell * h_p)) * B_pos[1:]
            c_m = (D_diff / (dx_cell * h_m)) * B_neg[:-1]
            c_0 = -(D_diff / dx_cell) * (B_neg[1:] / h_p + B_pos[:-1] / h_m) - 2.0 * D_diff / (r_int ** 2)

            rhs = ((1.0 + (1.0 - theta) * dt * c_0) * chi[1:-1]
                   + (1.0 - theta) * dt * c_m * chi[:-2]
                   + (1.0 - theta) * dt * c_p * chi[2:])
            rhs[0] += theta * dt * c_m[0] * chi_bc_np1

            ab = np.zeros((3, n_int))
            ab[0, 1:] = -theta * dt * c_p[:-1]
            ab[1, :] = 1.0 - theta * dt * c_0
            ab[2, :-1] = -theta * dt * c_m[1:]
            chi[1:-1] = solve_banded((1, 1), ab, rhs)
            chi[0] = chi_bc_np1
            chi[-1] = 0.0

        B_in = chi / (R_v - x)
        return x, B_in


def solve_wall_pde_inhom_restframe(eta_cgm, R_cgm, eta_void, R_v=22.0, delta_c=-0.85,
                                   rs_over_R=0.95, zi=ZI_FID, BG=BG_FID, rG=RG_FID,
                                   Nr=600, Nt=800, alpha_stretch=5.0):
    """
    Uncurled (c_pump=0) 1D wall-rest-frame HSW PDE with spatially varying CGM-to-void
    diffusivity eta(x) for evaluating Pillar 3 wall-shear sensitivity directly.
    Uses node-local Scharfetter-Gummel flux fitting (strictly monotone for all cell Peclet
    numbers while preserving exact uncurled D(x) d^2 chi / dr^2 with zero spurious grad-eta drift).
    """
    s = np.linspace(0.0, 1.0, Nr)
    x_from_wall = R_v * np.sinh(alpha_stretch * s) / np.sinh(alpha_stretch)
    r = R_v - x_from_wall[::-1]
    r[0] = 0.0
    r[-1] = R_v
    h_face = np.diff(r)
    r_mid = 0.5 * (r[:-1] + r[1:])
    dr_cell = np.diff(r_mid)
    ri = r[1:-1]
    h_m = h_face[:-1]
    h_p = h_face[1:]

    t_tot = float(np.interp(zi, _Z_TAB, _TLB_TAB))
    t_grid = t_tot * (np.linspace(0.0, 1.0, Nt + 1) ** 2)
    z_grid = np.interp(t_tot - t_grid, _TLB_TAB, _Z_TAB)

    x_int = R_v - ri
    eta_int = (eta_void + (eta_cgm - eta_void) * 0.5 * (1.0 - np.tanh((x_int - R_cgm) / (0.15 * R_cgm)))) * MPC_PER_KMS_GYR
    Del_mid = hsw_Delta(r_mid / R_v, delta_c=delta_c, rs_over_R=rs_over_R) if delta_c != 0.0 else np.zeros_like(r_mid)
    Del_wall = float(hsw_Delta(1.0, delta_c=delta_c, rs_over_R=rs_over_R)) if delta_c != 0.0 else 0.0

    r_star = np.sqrt(2.0 * q_H(zi) * eta_cgm * MPC_PER_KMS_GYR * T_HUBBLE)
    B_wall_bc = np.sqrt(2.0 / (3.0 * np.pi)) * BG * (rG / r_star) ** 3
    chi_bc = R_v * B_wall_bc
    chi = np.zeros(Nr)
    chi[-1] = chi_bc
    n_int = Nr - 2

    for n in range(Nt):
        dt = t_grid[n + 1] - t_grid[n]
        zm = 0.5 * (z_grid[n] + z_grid[n + 1])
        am = 1.0 / (1.0 + zm)
        theta = 1.0 if n < 6 else 0.5

        D_int = eta_int / (am ** 2)
        v_fac = -(1.0 / 3.0) * H_gyr(zm) * f_growth(zm) * D_growth(zm)
        u_face = v_fac * (Del_mid * r_mid - Del_wall * R_v)

        P_p = u_face[1:] * h_p / D_int
        P_m = u_face[:-1] * h_m / D_int
        c_p = (D_int / (dr_cell * h_p)) * _bernoulli(P_p)
        c_m = (D_int / (dr_cell * h_m)) * _bernoulli(-P_m)
        c_0 = -(D_int / dr_cell) * (_bernoulli(-P_p) / h_p + _bernoulli(P_m) / h_m) - 2.0 * D_int / (ri ** 2)

        rhs = ((1.0 + (1.0 - theta) * dt * c_0) * chi[1:-1]
               + (1.0 - theta) * dt * c_m * chi[:-2]
               + (1.0 - theta) * dt * c_p * chi[2:])
        rhs[-1] += theta * dt * c_p[-1] * chi_bc

        ab = np.zeros((3, n_int))
        ab[0, 1:] = -theta * dt * c_p[:-1]
        ab[1, :] = 1.0 - theta * dt * c_0
        ab[2, :-1] = -theta * dt * c_m[1:]
        chi[1:-1] = solve_banded((1, 1), ab, rhs)
        chi[0] = 0.0
        chi[-1] = chi_bc

    B_prof = np.zeros(Nr)
    B_prof[1:] = chi[1:] / r[1:]
    return R_v - r[::-1], B_prof[::-1]


def solve_2d_axisym_wall_dipole(eta_bar=4.3, R_v=22.0, delta_c=-0.85, rs_over_R=0.95,
                                mode="nonlinear", zi=ZI_FID, Lx=6.0, Lrho=5.0,
                                Nx_half=80, Nrho=80, Nt=240, eps_src=0.10, alpha_g=2.5):
    """
    2nd-order stretched-grid Peaceman-Rachford ADI solver for the exact divergence-free
    2D axisymmetric 3D wall-normal dipole induction PDE in cylindrical coordinates (x, rho)
    centered on the wall galaxy (x = R_v - z_void inward into the void, rho tangent):
      dU/dt + (v_x/a) U_x + (v_rho/a) U_rho + (2 v_rho/(a rho)) U
        = (eta/a^2) [U_xx + U_rr + (3/rho) U_r] + S_U(x, rho, t),
    where Psi(x, rho, t) = rho * A~_phi = rho^2 U(x, rho, t), div(B~) = 0 identically,
    and the on-axis radial dipole field is B~_x(x, 0) = 2 U(x, 0).
    mode in {"zero", "linear", "nonlinear"} compares zero-flow, linearized HSW shear,
    and the FULL nonlinear 3D spherical HSW velocity v_pec(r_void) r_hat - v_pec(R_v) n_hat.
    """
    sx = np.linspace(0.0, 1.0, Nx_half + 1)
    x_pos = Lx * np.sinh(alpha_g * sx) / np.sinh(alpha_g)
    x = np.concatenate((-x_pos[:0:-1], x_pos))
    Nx = len(x)
    sr = np.linspace(0.0, 1.0, Nrho + 1)
    rho = Lrho * np.sinh(alpha_g * sr) / np.sinh(alpha_g)
    Nr = len(rho)

    hx = np.diff(x)
    hxm, hxp = hx[:-1], hx[1:]
    d2x_p = 2.0 / ((hxm + hxp) * hxp)
    d2x_m = 2.0 / ((hxm + hxp) * hxm)
    d2x_0 = -(d2x_p + d2x_m)
    d1x_p = hxm / (hxp * (hxm + hxp))
    d1x_m = -hxp / (hxm * (hxm + hxp))
    d1x_0 = (hxp - hxm) / (hxm * hxp)

    hr = np.diff(rho)
    nr_i = Nr - 1
    d2r_p = np.empty(nr_i)
    d2r_m = np.empty(nr_i)
    d2r_0 = np.empty(nr_i)
    d1r_p = np.empty(nr_i)
    d1r_m = np.empty(nr_i)
    d1r_0 = np.empty(nr_i)
    d2r_p[0] = 8.0 / (hr[0] ** 2)
    d2r_m[0] = 0.0
    d2r_0[0] = -8.0 / (hr[0] ** 2)
    d1r_p[0] = 0.0
    d1r_m[0] = 0.0
    d1r_0[0] = 0.0
    hrm, hrp = hr[:-1], hr[1:]
    r_pos = rho[1:-1]
    d1_p = hrm / (hrp * (hrm + hrp))
    d1_m = -hrp / (hrm * (hrm + hrp))
    d1_0 = (hrp - hrm) / (hrm * hrp)
    d2_p = 2.0 / ((hrm + hrp) * hrp)
    d2_m = 2.0 / ((hrm + hrp) * hrm)
    d2_0 = -(d2_p + d2_m)
    d2r_p[1:] = d2_p + (3.0 / r_pos) * d1_p
    d2r_m[1:] = d2_m + (3.0 / r_pos) * d1_m
    d2r_0[1:] = d2_0 + (3.0 / r_pos) * d1_0
    d1r_p[1:] = d1_p
    d1r_m[1:] = d1_m
    d1r_0[1:] = d1_0

    X, R = np.meshgrid(x, rho, indexing="ij")
    m = BG_FID * RG_FID ** 3 / np.sqrt(2.0)
    S_shape = ((4.0 * np.pi * m / (eps_src ** 2))
               * (2.0 * np.pi * eps_src ** 2) ** (-1.5)
               * np.exp(-0.5 * (X ** 2 + R ** 2) / (eps_src ** 2)))

    if mode == "zero":
        vx0 = np.zeros_like(X)
        vr0 = np.zeros_like(X)
        vror0 = np.zeros_like(X)
    elif mode == "linear":
        kin = hsw_wall_shear_rates(R_v=R_v, delta_c=delta_c, rs_over_R=rs_over_R)
        kw, kp = kin["kappa_wall_0_kms_per_Mpc"], kin["kappa_perp_0_kms_per_Mpc"]
        vx0 = -kw * X
        vr0 = +kp * R
        vror0 = np.full_like(X, kp)
    elif mode == "nonlinear":
        r_void = np.sqrt((R_v - X) ** 2 + R ** 2)
        v_void = hsw_vpec_kms(r_void, R_v=R_v, z=0.0, delta_c=delta_c, rs_over_R=rs_over_R)
        v_wall = float(hsw_vpec_kms(R_v, R_v=R_v, z=0.0, delta_c=delta_c, rs_over_R=rs_over_R))
        vx0 = v_wall - v_void * ((R_v - X) / r_void)
        vr0 = v_void * (R / r_void)
        vror0 = v_void / r_void
    else:
        raise ValueError(f"Unknown mode: {mode}")

    vx0_u = vx0[1:-1, :nr_i] * MPC_PER_KMS_GYR
    vr0_u = vr0[1:-1, :nr_i] * MPC_PER_KMS_GYR
    vror0_u = vror0[1:-1, :nr_i] * MPC_PER_KMS_GYR
    S_int = S_shape[1:-1, :nr_i]

    t_tot = float(np.interp(zi, _Z_TAB, _TLB_TAB))
    t_grid = t_tot * (np.linspace(0.0, 1.0, Nt + 1) ** 2)
    z_grid = np.interp(t_tot - t_grid, _TLB_TAB, _Z_TAB)
    eta_u = eta_bar * MPC_PER_KMS_GYR

    nx_i = Nx - 2
    U_int = np.zeros((nx_i, nr_i))
    d2x_p_b, d2x_m_b, d2x_0_b = d2x_p[:, None], d2x_m[:, None], d2x_0[:, None]
    d1x_p_b, d1x_m_b, d1x_0_b = d1x_p[:, None], d1x_m[:, None], d1x_0[:, None]
    d2r_p_b, d2r_m_b, d2r_0_b = d2r_p[None, :], d2r_m[None, :], d2r_0[None, :]
    d1r_p_b, d1r_m_b, d1r_0_b = d1r_p[None, :], d1r_m[None, :], d1r_0[None, :]

    for n in range(Nt):
        dt = t_grid[n + 1] - t_grid[n]
        zm = 0.5 * (z_grid[n] + z_grid[n + 1])
        am = 1.0 / (1.0 + zm)
        gm = am * E_z(zm) * f_growth(zm) * D_growth(zm) / f_growth(0.0)
        D = eta_u / (am ** 2)
        hdt = 0.5 * dt

        fac_v = gm / am
        ux = fac_v * vx0_u
        ur = fac_v * vr0_u
        react = -2.0 * fac_v * vror0_u
        src = D * S_int

        cx_p = D * d2x_p_b - ux * d1x_p_b
        cx_m = D * d2x_m_b - ux * d1x_m_b
        cx_0 = D * d2x_0_b - ux * d1x_0_b + 0.5 * react

        cr_p = D * d2r_p_b - ur * d1r_p_b
        cr_m = D * d2r_m_b - ur * d1r_m_b
        cr_0 = D * d2r_0_b - ur * d1r_0_b + 0.5 * react

        LrU = cr_0 * U_int
        LrU[:, :-1] += cr_p[:, :-1] * U_int[:, 1:]
        LrU[:, 1:] += cr_m[:, 1:] * U_int[:, :-1]
        rhs1 = U_int + hdt * LrU + hdt * src

        U_star = np.empty_like(U_int)
        for j in range(nr_i):
            ab = np.zeros((3, nx_i))
            ab[0, 1:] = -hdt * cx_p[:-1, j]
            ab[1, :] = 1.0 - hdt * cx_0[:, j]
            ab[2, :-1] = -hdt * cx_m[1:, j]
            U_star[:, j] = solve_banded((1, 1), ab, rhs1[:, j])

        LxUs = cx_0 * U_star
        LxUs[:-1, :] += cx_p[:-1, :] * U_star[1:, :]
        LxUs[1:, :] += cx_m[1:, :] * U_star[:-1, :]
        rhs2 = U_star + hdt * LxUs + hdt * src

        U_next = np.empty_like(U_int)
        for i in range(nx_i):
            ab = np.zeros((3, nr_i))
            ab[0, 1:] = -hdt * cr_p[i, :-1]
            ab[1, :] = 1.0 - hdt * cr_0[i, :]
            ab[2, :-1] = -hdt * cr_m[i, 1:]
            U_next[i, :] = solve_banded((1, 1), ab, rhs2[i, :])

        U_int = U_next

    U_axis = np.zeros(Nx)
    U_axis[1:-1] = U_int[:, 0]
    pos = x >= 0.0
    return x[pos], 2.0 * U_axis[pos]


def wall_nonlinear_causal_characteristic(u_fn, R_v=22.0, delta_c=-0.85, rs_over_R=0.95,
                                         zi=ZI_FID, Nt=2000):
    """
    Exact RK4 integration of the full nonlinear wall-rest-frame inward causal characteristic:
      dx/dt = [v_pec(R_v, z) - v_pec(R_v - x, z)] / a(z) + u_turb(z) / (sqrt(3) a(z)),
    starting at x(t_i) = 0 to z = 0, to verify the linearized wall-rest-frame causal horizon chi_max_wall.
    """
    t_tot = float(np.interp(zi, _Z_TAB, _TLB_TAB))
    dt = t_tot / Nt
    Del_w = float(hsw_Delta(1.0, delta_c=delta_c, rs_over_R=rs_over_R)) if delta_c != 0.0 else 0.0

    def rhs(t_cur, x_cur):
        z = float(np.interp(t_tot - t_cur, _TLB_TAB, _Z_TAB))
        a = 1.0 / (1.0 + z)
        K = (u_fn(z) / (np.sqrt(3.0) * a)) * MPC_PER_KMS_GYR
        if delta_c == 0.0:
            return K
        r_cur = max(1e-4, R_v - x_cur)
        Del_c = float(hsw_Delta(r_cur / R_v, delta_c=delta_c, rs_over_R=rs_over_R))
        v_fac = -(1.0 / 3.0) * H_gyr(z) * f_growth(z) * D_growth(z)
        ux = -v_fac * (Del_c * r_cur - Del_w * R_v)
        return ux + K

    x_val = 0.0
    t_val = 0.0
    for _ in range(Nt):
        k1 = rhs(t_val, x_val)
        k2 = rhs(t_val + 0.5 * dt, x_val + 0.5 * dt * k1)
        k3 = rhs(t_val + 0.5 * dt, x_val + 0.5 * dt * k2)
        k4 = rhs(t_val + dt, x_val + dt * k3)
        x_val += (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        t_val += dt
    return float(x_val)


# ---------------------------------------------------------------------------
# 5. Pillar 2B & Pillar 3: Radial Dipole Flux PDE (Inhomogeneous eta & Halo Flow)
# ---------------------------------------------------------------------------
def solve_radial_dipole_fv_pde(eta_rz_fn, vr_rz_fn, zi=ZI_FID, BG=BG_FID, rG=RG_FID,
                               Rmax=15.0, Nr=1600, Nt=1600, c_pump=0.0):
    """
    2nd-order stretched-grid PDE solver for the exact divergence-free axisymmetric
    expanding-Universe dipole flux function psi(r, t) in the galaxy's rest frame:
      dpsi/dt + ((v_r(r,z) - c_pump * eta'(r,z)/a) / a) dpsi/dr
        = (eta(r,z) / a^2) [ d^2 psi / dr^2 - 2 psi / r^2 ].
    c_pump = 0.0 : exact uncurling of pure spatially varying diffusivity (PRIMARY).
    c_pump = 0.5 : FOSA turbulent diamagnetic pumping upper bound.
    """
    y = np.linspace(0.0, np.log(Rmax / rG), Nr)
    r = rG * np.exp(y)
    dr_face = np.diff(r)
    r_mid = 0.5 * (r[:-1] + r[1:])
    dr_cell = np.diff(r_mid)
    ri = r[1:-1]

    t_tot = float(np.interp(zi, _Z_TAB, _TLB_TAB))
    t_grid = t_tot * (np.linspace(0.0, 1.0, Nt + 1) ** 2)
    z_grid = np.interp(t_tot - t_grid, _TLB_TAB, _Z_TAB)

    m = BG * rG ** 3 / np.sqrt(2.0)
    psi_bc = m / rG
    psi = np.zeros(Nr)
    psi[0] = psi_bc
    n_int = Nr - 2

    w_p_cent = dr_face[:-1] / (dr_face[1:] * (dr_face[:-1] + dr_face[1:]))
    w_m_cent = dr_face[1:] / (dr_face[:-1] * (dr_face[:-1] + dr_face[1:]))
    w_0_cent = (dr_face[1:] - dr_face[:-1]) / (dr_face[:-1] * dr_face[1:])

    for n in range(Nt):
        dt = t_grid[n + 1] - t_grid[n]
        zm = 0.5 * (z_grid[n] + z_grid[n + 1])
        am = 1.0 / (1.0 + zm)
        theta = 1.0 if n < 6 else 0.5

        eta_all = eta_rz_fn(r, zm) * MPC_PER_KMS_GYR
        eta_c = eta_all[1:-1]
        vr_c = vr_rz_fn(ri, zm) * MPC_PER_KMS_GYR

        inv_a2 = 1.0 / (am ** 2)
        c_p = inv_a2 * eta_c / (dr_cell * dr_face[1:])
        c_m = inv_a2 * eta_c / (dr_cell * dr_face[:-1])
        c_0 = -(c_p + c_m) - inv_a2 * 2.0 * eta_c / (ri ** 2)

        if c_pump != 0.0:
            deta_dr_c = np.gradient(eta_all, r, edge_order=2)[1:-1]
            u_c = vr_c / am - c_pump * deta_dr_c * inv_a2
        else:
            u_c = vr_c / am

        pe_cell = np.abs(u_c) * dr_cell / (inv_a2 * eta_c + 1e-30)
        up_blend = np.clip((pe_cell - 1.5) / 2.0, 0.0, 1.0)
        pos = u_c >= 0.0
        ap_c = -u_c * w_p_cent
        am_c = +u_c * w_m_cent
        a0_c = -u_c * w_0_cent

        ap_u = np.where(pos, 0.0, -u_c / dr_face[1:])
        am_u = np.where(pos, +u_c / dr_face[:-1], 0.0)
        a0_u = np.where(pos, -u_c / dr_face[:-1], +u_c / dr_face[1:])

        c_p += (1.0 - up_blend) * ap_c + up_blend * ap_u
        c_m += (1.0 - up_blend) * am_c + up_blend * am_u
        c_0 += (1.0 - up_blend) * a0_c + up_blend * a0_u

        rhs = ((1.0 + (1.0 - theta) * dt * c_0) * psi[1:-1]
               + (1.0 - theta) * dt * c_m * psi[:-2]
               + (1.0 - theta) * dt * c_p * psi[2:])
        rhs[0] += theta * dt * c_m[0] * psi_bc

        ab = np.zeros((3, n_int))
        ab[0, 1:] = -theta * dt * c_p[:-1]
        ab[1, :] = 1.0 - theta * dt * c_0
        ab[2, :-1] = -theta * dt * c_m[1:]
        psi[1:-1] = solve_banded((1, 1), ab, rhs)
        psi[0] = psi_bc
        psi[-1] = 0.0

    dpsi_dr = np.gradient(psi, r, edge_order=2)
    Br0 = 2.0 * psi / (r ** 2)
    Bth0 = -dpsi_dr / r
    Brms = np.sqrt((1.0 / 3.0) * Br0 ** 2 + (2.0 / 3.0) * Bth0 ** 2)
    return r, Brms


# ---------------------------------------------------------------------------
# 6. Pillar 4: Luminosity-Weighted Moorman+ (2015) Void-Galaxy Dipole Population
# ---------------------------------------------------------------------------
def moorman_luminosity_fin(r_star, gamma_R=0.30, gamma_B=0.0, M_ref=-21.0,
                           rG_ref=RG_FID, BG_ref=BG_FID, Bmin=BMIN_FID,
                           M_lim=-13.0, NM=200, n_pol=3, r_cap=0.010, B_cap=3e-6,
                           causal_cap=None):
    """
    Compute interior void filling fraction f_in integrating over Moorman et al. (2015)
    SDSS DR7 void Schechter luminosity function (-22 < M_r < M_lim):
      log10 Phi* = -3.40 Mpc^-3, M* = -19.88, alpha = -1.20.
    """
    Phi_star = 10.0 ** (-3.40)
    M_star = -19.88
    alpha = -1.20
    Ms = np.linspace(-22.0, M_lim, NM)
    x = 10.0 ** (0.4 * (M_star - Ms))
    Phi = 0.4 * np.log(10.0) * Phi_star * (x ** (alpha + 1.0)) * np.exp(-x)

    rGs = np.minimum(r_cap, rG_ref * 10.0 ** (-0.4 * gamma_R * (Ms - M_ref)))
    BGs = np.minimum(B_cap, BG_ref * 10.0 ** (-0.4 * gamma_B * (Ms - M_ref)))
    rms = rmag_exact_dipole_vec(r_star, BGs, rGs, Bmin=Bmin, n_pol=n_pol)
    if causal_cap is not None:
        rms = np.minimum(rms, rGs + causal_cap)
    V_occ = float(np.trapezoid(Phi * (4.0 * np.pi / 3.0) * (rms ** 3), Ms))
    nG_tot = float(np.trapezoid(Phi, Ms))
    return {"f_in": float(1.0 - np.exp(-V_occ)), "V_occ": V_occ, "nG_tot": nG_tot}


def solve_combined_u_cs_direct(kappa_wall0, kappa_perp0, gamma_R, gamma_B,
                               zi=ZI_FID, target=FREQ_FID, R_mode="sdss", Nz=1000):
    """
    Directly solve for the exact Cauchy-Schwarz (tau_c -> inf, Gaussian-tail) minimum
    void turbulent velocity u_turb [km/s] achieving f_tot = target when combining
    Moorman et al. (2015) void-galaxy scaling and wall-rest-frame HSW tidal shear.
    """
    zs = zi * (np.linspace(0.0, 1.0, Nz + 1) ** 2)
    dz = np.diff(zs)
    a = 1.0 / (1.0 + zs)
    Hz = H_gyr(zs)
    g_z = a * E_z(zs) * f_growth(zs) * D_growth(zs) / f_growth(0.0)
    dLx = kappa_wall0 * g_z / Hz * MPC_PER_KMS_GYR
    dLp = kappa_perp0 * g_z / Hz * MPC_PER_KMS_GYR
    Lx = np.zeros(Nz + 1)
    Lp = np.zeros(Nz + 1)
    Lx[1:] = np.cumsum(0.5 * (dLx[:-1] + dLx[1:]) * dz)
    Lp[1:] = np.cumsum(0.5 * (dLp[:-1] + dLp[1:]) * dz)
    Sx = np.exp(-Lx)
    Sp = np.exp(+Lp)

    K1 = (1.0 / (np.sqrt(3.0) * Hz)) * MPC_PER_KMS_GYR
    c0 = np.zeros(Nz + 1)
    cx = np.zeros(Nz + 1)
    cp = np.zeros(Nz + 1)
    c0[1:] = np.cumsum(0.5 * (K1[:-1] + K1[1:]) * dz)
    cx[1:] = np.cumsum(0.5 * (K1[:-1] * Sx[:-1] + K1[1:] * Sx[1:]) * dz)
    cp[1:] = np.cumsum(0.5 * (K1[:-1] * Sp[:-1] + K1[1:] * Sp[1:]) * dz)

    s0_u1 = 0.5 * (c0 ** 2)
    sx_u1 = 0.5 * (cx ** 2)
    sp_u1 = 0.5 * (cp ** 2)
    sx_m1 = np.maximum(0.5 * (sx_u1[:-1] + sx_u1[1:]), 1e-30)
    sp_m1 = np.maximum(0.5 * (sp_u1[:-1] + sp_u1[1:]), 1e-30)
    Sx_m = 0.5 * (Sx[:-1] + Sx[1:])
    Sp_m = 0.5 * (Sp[:-1] + Sp[1:])
    ds0_m1 = s0_u1[1:] - s0_u1[:-1]

    m = BG_FID * RG_FID ** 3 / np.sqrt(2.0)
    xs_w = np.geomspace(RG_FID, 12.0, 260)
    R_sdss, fV_sdss = sdss_void_fV_grid()

    def eval_ftot(u_kms):
        u2 = u_kms ** 2
        sx_m = u2 * sx_m1
        sp_m = u2 * sp_m1
        ds0_m = u2 * ds0_m1
        inv_sx = 1.0 / sx_m[None, :]
        inv_sp = 1.0 / sp_m[None, :]
        G_aniso = ((4.0 * np.pi * sx_m[None, :]) ** (-0.5)
                   * (4.0 * np.pi * sp_m[None, :]) ** (-1.0)
                   * np.exp(-0.25 * (xs_w[:, None] ** 2) * inv_sx))
        wG = (4.0 * np.pi * m) * G_aniso * ds0_m[None, :]
        Bx = np.sum((Sx_m[None, :] * (Sp_m[None, :] ** 2) * inv_sp) * wG, axis=1)
        By = np.sum(Sp_m[None, :] * ((Sx_m[None, :] ** 2) * (0.5 * inv_sx - 0.25 * (xs_w[:, None] ** 2) * (inv_sx ** 2))
                                     + (Sp_m[None, :] ** 2) * (0.5 * inv_sp)) * wG, axis=1)
        Bs = np.sqrt((1.0 / 3.0) * Bx ** 2 + (2.0 / 3.0) * By ** 2)
        xw = max(RG_FID, rmag_from_profile(xs_w, Bs, Bmin=BMIN_FID))
        fin = moorman_luminosity_fin(u_kms * c0[-1], gamma_R=gamma_R, gamma_B=gamma_B)["f_in"]
        if R_mode == "sdss":
            fsh = float(np.trapezoid(np.where(xw >= R_sdss, 1.0, 1.0 - (1.0 - xw / R_sdss) ** 3) * fV_sdss, R_sdss))
        else:
            Rv = float(R_mode)
            fsh = 1.0 if xw >= Rv else 1.0 - (1.0 - xw / Rv) ** 3
        return FS_FID + (1.0 - FS_FID) * (1.0 - (1.0 - fsh) * (1.0 - fin))

    lo, hi = 10.0, 200.0
    for _ in range(34):
        mid = np.sqrt(lo * hi)
        if eval_ftot(mid) < target:
            lo = mid
        else:
            hi = mid
    return float(np.sqrt(lo * hi))


# ---------------------------------------------------------------------------
# 7. Main Driver: Compute All Benchmarks, Pillars, Maps & Convergence Tables
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    out = {}

    # === A. Cosmology & Literature Benchmarks ===
    qH_vals = {str(z): q_H(z) for z in [1.5, 2.0, 2.6, 5.6, 10.0]}
    tau_vals = {str(z): tau_com_gyr(z) for z in [1.5, 2.0, 2.6, 5.6, 10.0]}

    # Yamashita+ (2026) Table 1 fit:
    # Their published u_turb = <|u_rot|> (their Eq. 17) = [20.7, 9.31, 3.64, 1.82] km/s
    # gives their Eq. 22 Markovian benchmark (~32 Mpc km/s at z_i=2).
    # Our Eq. (2) requires the rms speed sqrt(u_turb^2 + sigma_u^2) = [32.8, 13.9, 4.5, 2.05] km/s.
    zs_Y = np.array([0.01, 2.10, 5.23, 9.39])
    u_Y_mean = np.array([20.7, 9.31, 3.64, 1.82])
    u_Y = np.array([32.8, 13.9, 4.5, 2.05])
    lam_Y = np.array([13.1, 3.49, 1.45, 0.761])
    pu = np.polyfit(np.log(1.0 + zs_Y), np.log(u_Y), 1)
    pu_mean = np.polyfit(np.log(1.0 + zs_Y), np.log(u_Y_mean), 1)
    pl = np.polyfit(np.log(1.0 + zs_Y), np.log(lam_Y), 1)
    u_Y_fn = lambda z: float(np.exp(pu[1]) * (1.0 + z) ** pu[0])
    u_Y_mean_fn = lambda z: float(np.exp(pu_mean[1]) * (1.0 + z) ** pu_mean[0])
    lam_Y_fn = lambda z: float(np.exp(pl[1]) * (1.0 + z) ** pl[0])

    # Published mean-speed Markovian benchmark (Yamashita+ Eq. 22 / Lark+ Sec. VI.3)
    eta_Y_mean_zi2 = taylor_kraichnan_transport(u_Y_mean_fn, lam_Y_fn, zi=2.0, Nz=2000)["eta_bar_Markov"]
    eta_Y_mean_zi10 = taylor_kraichnan_transport(u_Y_mean_fn, lam_Y_fn, zi=10.0, Nz=2000)["eta_bar_Markov"]

    # Benchmark Lark+ (2026) Table 3
    eta_req_fid = solve_eta_req(FREQ_FID, NG_FID, FS_FID, "sdss", ZI_FID)
    r_star_fid = np.sqrt(2.0 * q_H(ZI_FID) * eta_req_fid * MPC_PER_KMS_GYR * T_HUBBLE)
    rmag_fid = rmag_exact_dipole(r_star_fid)
    fill_fid = void_filling_factor(rmag_fid, rmag_fid, NG_FID, FS_FID, "sdss")
    eta_req_nG0 = solve_eta_req(FREQ_FID, 0.0, FS_FID, "sdss", ZI_FID)
    eta_req_Rinf = solve_eta_req(FREQ_FID, NG_FID, FS_FID, 1e9, ZI_FID)
    eta_req_fs0 = solve_eta_req(FREQ_FID, NG_FID, 0.0, "sdss", ZI_FID)
    eta_req_f05 = solve_eta_req(0.50, NG_FID, FS_FID, "sdss", ZI_FID)
    eta_req_f09 = solve_eta_req(0.90, NG_FID, FS_FID, "sdss", ZI_FID)
    eta_req_R15 = solve_eta_req(FREQ_FID, NG_FID, FS_FID, 15.0, ZI_FID)
    eta_req_R35 = solve_eta_req(FREQ_FID, NG_FID, FS_FID, 35.0, ZI_FID)

    m15_15 = moorman_luminosity_fin(0.526, gamma_R=0.0, M_lim=-15.0)["nG_tot"]
    m15_13 = moorman_luminosity_fin(0.526, gamma_R=0.0, M_lim=-13.0)["nG_tot"]

    # Cross-check exact 3D linear-shear formula against Seller & Sigl (kappa=0) on [r_G, 4 Mpc] and
    # Pillar 2B isotropic super-Hubble radial dipole PDE (delta_v = -0.8, eta = 4.3)!
    xs_chk = np.geomspace(RG_FID, 4.0, 300)
    ds_43 = q_H(ZI_FID) * 4.3 * MPC_PER_KMS_GYR * T_HUBBLE
    B_3d_0 = wall_dipole_restframe_3d(xs_chk, 4.3, 0.0, 0.0, Nz=2000)
    B_ss_0 = Brms_exact_dipole(xs_chk, ds_43)
    rel_3d_ss = float(np.max(np.abs(B_3d_0 - B_ss_0) / B_ss_0))
    kappa_sh0 = (1.0 / 3.0) * H0 * f_growth(0.0) * 0.8
    rm_3d_sh = rmag_from_profile(xs_chk, wall_dipole_restframe_3d(xs_chk, 4.3, -kappa_sh0, +kappa_sh0, Nz=2000))

    out["benchmarks"] = {
        "tH_Gyr": T_HUBBLE,
        "qH": qH_vals,
        "tau_com_Gyr": tau_vals,
        "Yamashita_fit": {
            "u0_rms_kms": float(np.exp(pu[1])), "alpha_u_rms": float(pu[0]),
            "lam0_Mpc": float(np.exp(pl[1])), "alpha_lam": float(pl[0]),
            "u0_mean_kms": float(np.exp(pu_mean[1])), "alpha_u_mean": float(pu_mean[0]),
            "eta_bar_Markov_mean_zi2": float(eta_Y_mean_zi2),
            "eta_bar_Markov_mean_zi10": float(eta_Y_mean_zi10),
        },
        "Moorman15_nG_M15": m15_15,
        "Moorman15_nG_M13": m15_13,
        "Lark26_Table3_repro": {
            "eta_req_fid": eta_req_fid,
            "r_star_fid": r_star_fid,
            "r_mag_fid": rmag_fid,
            **fill_fid,
            "eta_req_nG0": eta_req_nG0,
            "eta_req_Rinf": eta_req_Rinf,
            "eta_req_fs0": eta_req_fs0,
            "eta_f05": eta_req_f05,
            "eta_f09": eta_req_f09,
            "eta_req_R15": eta_req_R15,
            "eta_req_R35": eta_req_R35,
        },
        "wall_3d_linear_shear_checks": {
            "max_rel_diff_vs_SellerSigl_kappa0": rel_3d_ss,
            "r_mag_isotropic_superHubble_eta43_Mpc": rm_3d_sh,
        },
    }
    print(f"[Benchmarks] eta_req={eta_req_fid:.3f} (Lark: 4.3), r_mag={rmag_fid:.3f} (2.4), "
          f"f_shell={fill_fid['f_shell']:.3f} (0.28), f_in={fill_fid['f_in']:.3f} (0.25), "
          f"f_void={fill_fid['f_void']:.3f} (0.46), 3D-shear vs Seller-Sigl rel={rel_3d_ss:.2e}")

    # === B. Pillar 1: Non-Markovian Taylor-Kraichnan & Causal Cattaneo-Telegraph ===
    scenarios = [
        ("Ghosh26_CosmicWeb", lambda z: 10.0, lambda z: 1.0, 2.0),
        ("Ghosh26_CosmicWeb_zi56", lambda z: 10.0, lambda z: 1.0, 5.6),
        ("Yamashita26_TNG50_zi2", u_Y_fn, lam_Y_fn, 2.0),
        ("Yamashita26_TNG50_zi10", u_Y_fn, lam_Y_fn, 10.0),
        ("Ghosh26_Outflow_uniform", lambda z: 300.0, lambda z: 0.1, 2.0),
        ("Crocker26_Halo_uniform", lambda z: 30.0, lambda z: 0.1, 2.0),
        ("Lark26_eta43_u13_lam1", lambda z: 12.9, lambda z: 1.0, 2.0),
        ("Lark26_eta43_u43_lam03", lambda z: 43.0, lambda z: 0.3, 2.0),
        ("Void_u15_lam2", lambda z: 15.0, lambda z: 2.0, 2.0),
    ]
    p1_results = {}
    for name, ufn, lfn, zi_s in scenarios:
        tk = taylor_kraichnan_transport(ufn, lfn, zi=zi_s, Nz=2000, kolmogorov=True)
        tk["ftot_Markov"] = void_filling_factor(tk["r_mag_Markov"], tk["r_mag_Markov"])["f_tot"]
        tk["ftot_TK"] = void_filling_factor(tk["r_mag_TK"], tk["r_mag_TK"])["f_tot"]
        tk["ftot_Kolm"] = void_filling_factor(tk["r_mag_Kolm"], tk["r_mag_Kolm"])["f_tot"]
        tk["ftot_causal_u_sqrt3"] = void_filling_factor(RG_FID + tk["chi_max_causal"], RG_FID + tk["chi_max_causal"])["f_tot"]
        tk["ftot_causal_u_3D"] = void_filling_factor(RG_FID + tk["r_ball_3D"], RG_FID + tk["r_ball_3D"])["f_tot"]
        if name == "Yamashita26_TNG50_zi2":
            tk["eta_bar_Markov_published_mean"] = float(eta_Y_mean_zi2)
            tk["suppression_TK_vs_published_mean"] = float(tk["eta_eff_TK"] / eta_Y_mean_zi2)
        elif name == "Yamashita26_TNG50_zi10":
            tk["eta_bar_Markov_published_mean"] = float(eta_Y_mean_zi10)
            tk["suppression_TK_vs_published_mean"] = float(tk["eta_eff_TK"] / eta_Y_mean_zi10)
        p1_results[name] = tk
        print(f"  [Pillar 1] {name:26s}: N_turn={tk['N_turnovers']:6.3f}, eta_M={tk['eta_bar_Markov']:5.2f} -> "
              f"eta_TK={tk['eta_eff_TK']:5.3f} (Kolm:{tk['eta_eff_Kolm']:5.3f}), "
              f"ftot: M={tk['ftot_Markov']:.3f}, TK={tk['ftot_TK']:.3f}, Kolm={tk['ftot_Kolm']:.3f}, Caus={tk['ftot_causal_u_sqrt3']:.3f}")

    def build_ell_of_chi(u_fn, lam_fn, zi=2.0, N=2000):
        zs = np.linspace(0.0, zi, N + 1)
        dz = zi / N
        u = np.array([u_fn(z) for z in zs])
        lam = np.array([lam_fn(z) for z in zs])
        Kdz = (u / (np.sqrt(3.0) * H_gyr(zs))) * MPC_PER_KMS_GYR
        chi_from_zi = np.zeros(N + 1)
        chi_from_zi[1:] = np.cumsum(0.5 * (Kdz[::-1][:-1] + Kdz[::-1][1:]) * dz)
        z_of_chi = zs[::-1]
        ell_of_chi = lam[::-1] * (1.0 + z_of_chi) / np.sqrt(3.0)
        return float(chi_from_zi[-1]), lambda ch: float(np.interp(ch, chi_from_zi, ell_of_chi))

    tel_results = {}
    for tname, ufn, lfn, zi_s, rmax_s, dr_s in [
        ("Ghosh26_CosmicWeb", lambda z: 10.0, lambda z: 1.0, 2.0, 0.5, 0.0005),
        ("Yamashita26_TNG50_zi2", u_Y_fn, lam_Y_fn, 2.0, 0.6, 0.0005),
        ("Lark26_eta43_u43_lam03", lambda z: 43.0, lambda z: 0.3, 2.0, 1.5, 0.001),
        ("HighTurb_u100_lam05", lambda z: 100.0, lambda z: 0.5, 2.0, 2.5, 0.0015),
        ("HighTurb_u200_lam05", lambda z: 200.0, lambda z: 0.5, 2.0, 3.5, 0.002),
    ]:
        chi_tot, ell_fn = build_ell_of_chi(ufn, lfn, zi=zi_s)
        rt, Bt = solve_telegraph_pde(chi_tot, ell_fn, rmin=RG_FID, Rmax=rmax_s, dr=dr_s)
        rm_tel = rmag_from_profile(rt, Bt)
        B_beyond = float(np.interp(RG_FID + chi_tot + 0.05, rt, Bt))
        tel_results[tname] = {
            "chi_tot_Mpc": chi_tot,
            "r_causal_Mpc": RG_FID + chi_tot,
            "r_mag_telegraph_Mpc": rm_tel,
            "B_at_rcausal_plus_50kpc_G": B_beyond,
            "ftot_telegraph": void_filling_factor(rm_tel, rm_tel)["f_tot"],
        }
        print(f"  [Telegraph PDE] {tname:24s}: r_causal={RG_FID+chi_tot:.4f}, r_mag_tel={rm_tel:.4f} Mpc, "
              f"B(r_c+50kpc)={B_beyond:.2e} G, ftot={tel_results[tname]['ftot_telegraph']:.3f}")

    rt_mk, Bt_mk = solve_telegraph_pde(2.76, lambda ch: 0.05, rmin=RG_FID, Rmax=3.2, dr=0.001)
    Bex_mk = Brms_exact_dipole(rt_mk, 0.138)
    tel_markov_check = {
        f"r_{rv}": {
            "B_telegraph_G": float(np.interp(rv, rt_mk, Bt_mk)),
            "B_Markov_exact_G": float(np.interp(rv, rt_mk, Bex_mk)),
            "ratio": float(np.interp(rv, rt_mk, Bt_mk) / np.interp(rv, rt_mk, Bex_mk)),
        }
        for rv in [0.1, 0.3, 0.5, 1.0, 1.5, 2.0, 2.4, 2.7, 2.8]
    }
    tel_results["Markovian_limit_ell005_chi276"] = tel_markov_check
    r_chk = np.array([0.5, 1.0, 2.0, 2.4, 2.75, 2.77])
    gw = telegraph_exact_bessel_1d_check(r_chk, 2.76, 0.05) * (2.0 * (0.5 / 0.05))
    gh = (4.0 * np.pi * 0.138) ** (-1.5) * np.exp(-r_chk ** 2 / (4.0 * 0.138))
    tel_results["exact_I1_Bessel_vs_HeatKernel"] = [
        {"r_Mpc": float(rv), "scaled_G_tel": float(gv), "G_heat": float(hv), "ratio": float(gv / hv) if hv > 0 else 0.0}
        for rv, gv, hv in zip(r_chk, gw, gh)
    ]

    u_floor_table = {}
    for zi_s in [1.5, 2.0, 2.6, 5.6]:
        tc = tau_com_gyr(zi_s)
        for n_pol in [2, 3, 4]:
            for R_m in ["sdss", 15.0, 35.0]:
                eta_r = solve_eta_req(FREQ_FID, NG_FID, FS_FID, R_m, zi_s, n_pol=n_pol)
                r_star_r = np.sqrt(2.0 * q_H(zi_s) * eta_r * MPC_PER_KMS_GYR * T_HUBBLE)
                r_mag_r = rmag_exact_dipole(r_star_r, n_pol=n_pol)
                u_CS_gauss = float(np.sqrt(3.0) * r_star_r / (tc * MPC_PER_KMS_GYR))
                u_causal_1D = float(np.sqrt(3.0) * max(0.0, r_mag_r - RG_FID) / (tc * MPC_PER_KMS_GYR))
                u_causal_3D = float(max(0.0, r_mag_r - RG_FID) / (tc * MPC_PER_KMS_GYR))
                key = f"zi{zi_s}_n{n_pol}_R{R_m}"
                u_floor_table[key] = {
                    "eta_req_Markov": eta_r, "r_star_req": r_star_r, "r_mag_req": r_mag_r,
                    "u_min_CS_Gauss_kms": u_CS_gauss,
                    "u_min_Causal_1D_kms": u_causal_1D,
                    "u_min_Causal_3D_kms": u_causal_3D,
                }
    print(f"  [Velocity Floors zi=2, n=3, SDSS]: u_min(CS+Gauss)={u_floor_table['zi2.0_n3_Rsdss']['u_min_CS_Gauss_kms']:.1f} km/s, "
          f"u_min(Causal 3D)={u_floor_table['zi2.0_n3_Rsdss']['u_min_Causal_3D_kms']:.1f} km/s, "
          f"u_min(Causal 1D)={u_floor_table['zi2.0_n3_Rsdss']['u_min_Causal_1D_kms']:.1f} km/s")

    lam_grid = [0.03, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0]
    u_req_vs_lam = []
    r_star_target = r_star_fid
    for lam_v in lam_grid:
        def find_u_for(use_kolm=False):
            lo, hi = 5.0, 2000.0
            for _ in range(36):
                mid = np.sqrt(lo * hi)
                tk = taylor_kraichnan_transport(lambda z, u=mid: u, lambda z, l=lam_v: l,
                                                zi=ZI_FID, Nz=400, kolmogorov=use_kolm, Nk=50)
                val = tk["sigma_x_Kolm"] if use_kolm else tk["sigma_x_TK"]
                if val < r_star_target:
                    lo = mid
                else:
                    hi = mid
            return float(np.sqrt(lo * hi))
        u_M = float(3.0 * eta_req_fid / lam_v)
        u_TK = find_u_for(False)
        u_Ko = find_u_for(True)
        u_req_vs_lam.append({"lam_Mpc": lam_v, "u_Markov_kms": u_M, "u_TK_kms": u_TK, "u_Kolm_kms": u_Ko})
    # Pillar 1 robustness checks: Strouhal St in [0.3, 3.0], comoving lam_turb, and Yamashita Table-1 piecewise interp
    log1pz_Y = np.log(1.0 + zs_Y)
    log_uY = np.log(u_Y)
    log_lY = np.log(lam_Y)

    def _pw_log_interp(z, ys_log):
        xv = np.log(1.0 + z)
        if xv <= log1pz_Y[0]:
            sl = (ys_log[1] - ys_log[0]) / (log1pz_Y[1] - log1pz_Y[0])
            return float(np.exp(ys_log[0] + sl * (xv - log1pz_Y[0])))
        if xv >= log1pz_Y[-1]:
            sl = (ys_log[-1] - ys_log[-2]) / (log1pz_Y[-1] - log1pz_Y[-2])
            return float(np.exp(ys_log[-1] + sl * (xv - log1pz_Y[-1])))
        return float(np.exp(np.interp(xv, log1pz_Y, ys_log)))

    u_Y_pw = lambda z: _pw_log_interp(z, log_uY)
    lam_Y_pw = lambda z: _pw_log_interp(z, log_lY)

    p1_robust = {"strouhal_scan": {}, "comoving_lambda_Ghosh26": {}, "Yamashita_table1_piecewise": {}}
    for st in [0.3, 1.0, 3.0]:
        tkg = taylor_kraichnan_transport(lambda z: 10.0, lambda z: 1.0, zi=2.0, Nz=1000, strouhal=st)
        tky = taylor_kraichnan_transport(u_Y_fn, lam_Y_fn, zi=2.0, Nz=1000, strouhal=st)
        p1_robust["strouhal_scan"][f"St_{st}"] = {
            "Ghosh_eta_TK": tkg["eta_eff_TK"], "Ghosh_ftot_TK": void_filling_factor(tkg["r_mag_TK"], tkg["r_mag_TK"])["f_tot"],
            "Yamashita_zi2_eta_TK": tky["eta_eff_TK"], "Yamashita_zi2_ftot_TK": void_filling_factor(tky["r_mag_TK"], tky["r_mag_TK"])["f_tot"],
        }
    tkg_com = taylor_kraichnan_transport(lambda z: 10.0, lambda z: 1.0 / (1.0 + z), zi=2.0, Nz=1000, strouhal=1.0)
    p1_robust["comoving_lambda_Ghosh26"] = {
        "N_turnovers": tkg_com["N_turnovers"], "eta_bar_Markov": tkg_com["eta_bar_Markov"],
        "eta_eff_TK": tkg_com["eta_eff_TK"], "ftot_TK": void_filling_factor(tkg_com["r_mag_TK"], tkg_com["r_mag_TK"])["f_tot"],
    }
    for zi_s in [2.0, 10.0]:
        tk_pw = taylor_kraichnan_transport(u_Y_pw, lam_Y_pw, zi=zi_s, Nz=2000)
        p1_robust["Yamashita_table1_piecewise"][f"zi_{int(zi_s)}"] = {
            "eta_bar_Markov": tk_pw["eta_bar_Markov"], "eta_eff_TK": tk_pw["eta_eff_TK"],
            "r_mag_TK": tk_pw["r_mag_TK"], "ftot_TK": void_filling_factor(tk_pw["r_mag_TK"], tk_pw["r_mag_TK"])["f_tot"],
        }

    out["pillar1_nonmarkovian"] = {
        "scenarios": p1_results,
        "telegraph_pde": tel_results,
        "velocity_floors": u_floor_table,
        "u_req_vs_lam": u_req_vs_lam,
        "robustness_checks": p1_robust,
    }

    # === C. Pillar 2: Wall-Rest-Frame Void Tidal Shear & Interior-Galaxy Flow ===
    hsw_profiles = {
        "comp_095": hsw_wall_shear_rates(R_v=22.0, delta_c=-0.85, rs_over_R=0.95),
        "bucket_115": hsw_wall_shear_rates(R_v=22.0, delta_c=-0.85, rs_over_R=1.15),
        "small_comp_080": hsw_wall_shear_rates(R_v=22.0, delta_c=-0.85, rs_over_R=0.80),
    }
    kw_c, kp_c = hsw_profiles["comp_095"]["kappa_wall_0_kms_per_Mpc"], hsw_profiles["comp_095"]["kappa_perp_0_kms_per_Mpc"]
    kw_b, kp_b = hsw_profiles["bucket_115"]["kappa_wall_0_kms_per_Mpc"], hsw_profiles["bucket_115"]["kappa_perp_0_kms_per_Mpc"]
    kw_s, kp_s = hsw_profiles["small_comp_080"]["kappa_wall_0_kms_per_Mpc"], hsw_profiles["small_comp_080"]["kappa_perp_0_kms_per_Mpc"]

    wall_rf_3d_table = {}
    for eta_v in [0.16, 0.33, 0.77, 1.0, 4.3, 10.0, 20.0, 32.3]:
        x0 = wall_xmag_restframe_3d(eta_v, 0.0, 0.0, Nz=2000)
        xc = wall_xmag_restframe_3d(eta_v, kw_c, kp_c, Nz=2000)
        xb = wall_xmag_restframe_3d(eta_v, kw_b, kp_b, Nz=2000)
        xs_v = wall_xmag_restframe_3d(eta_v, kw_s, kp_s, Nz=2000)
        xc_1d = wall_xmag_restframe_3d(eta_v, kw_c, 0.0, Nz=2000)
        x0_sup = wall_xmag_restframe_3d(eta_v, 0.0, 0.0, Nz=1000, include_wall_superposition=True, d_wall=1.0)
        xc_sup = wall_xmag_restframe_3d(eta_v, kw_c, kp_c, Nz=1000, include_wall_superposition=True, d_wall=1.0)
        wall_rf_3d_table[f"eta_{eta_v}"] = {
            "x_no_shear_Mpc": x0,
            "x_comp_095_Mpc": xc, "ratio_comp_095": xc / x0,
            "x_comp_095_1D_kp0_Mpc": xc_1d, "ratio_comp_095_1D_kp0": xc_1d / x0,
            "x_bucket_115_Mpc": xb, "ratio_bucket_115": xb / x0,
            "x_small_comp_080_Mpc": xs_v, "ratio_small_comp_080": xs_v / x0,
            "x_no_shear_superposed_Mpc": x0_sup,
            "x_comp_095_superposed_Mpc": xc_sup,
            "ratio_comp_095_superposed": xc_sup / x0_sup,
        }
    print(f"  [Pillar 2A 3D Wall-Rest-Frame eta=4.3]: no_shear={wall_rf_3d_table['eta_4.3']['x_no_shear_Mpc']:.4f}, "
          f"comp(0.95)={wall_rf_3d_table['eta_4.3']['x_comp_095_Mpc']:.4f} ({wall_rf_3d_table['eta_4.3']['ratio_comp_095']:.4f}x, "
          f"sup:{wall_rf_3d_table['eta_4.3']['x_comp_095_superposed_Mpc']:.4f}), "
          f"bucket(1.15)={wall_rf_3d_table['eta_4.3']['x_bucket_115_Mpc']:.4f} ({wall_rf_3d_table['eta_4.3']['ratio_bucket_115']:.4f}x), "
          f"sm_comp(0.80)={wall_rf_3d_table['eta_4.3']['x_small_comp_080_Mpc']:.4f} ({wall_rf_3d_table['eta_4.3']['ratio_small_comp_080']:.4f}x) Mpc")

    # Independent 1D spherical-void HSW SG-PDE in the wall rest frame: v_rel(r,z) = v_pec(r,z) - v_pec(R_v,z)
    # Solve BOTH fixed-R_v wall rest frame AND Lagrangian evolving-R_v(t) moving wall!
    hsw_pde_check = {}
    for eta_v in [0.16, 0.33, 0.77, 1.0, 4.3, 10.0]:
        x0, B0 = solve_spherical_void_wall_pde(eta_v, R_v=22.0, delta_c=0.0, Nr=1000, Nt=1600, moving_wall_Rv=False)
        x1, B1 = solve_spherical_void_wall_pde(eta_v, R_v=22.0, delta_c=-0.85, rs_over_R=0.95, Nr=1000, Nt=1600, moving_wall_Rv=False)
        x2, B2 = solve_spherical_void_wall_pde(eta_v, R_v=22.0, delta_c=-0.85, rs_over_R=1.15, Nr=1000, Nt=1600, moving_wall_Rv=False)
        x3, B3 = solve_spherical_void_wall_pde(eta_v, R_v=22.0, delta_c=-0.85, rs_over_R=0.80, Nr=1000, Nt=1600, moving_wall_Rv=False)
        xw0 = rmag_from_profile(x0, B0)
        xw1 = rmag_from_profile(x1, B1)
        xw2 = rmag_from_profile(x2, B2)
        xw3 = rmag_from_profile(x3, B3)
        entry = {
            "x_wall_v0_Mpc": xw0,
            "x_wall_HSW_comp_Mpc": xw1, "ratio_comp": xw1 / xw0,
            "x_wall_HSW_bucket_Mpc": xw2, "ratio_bucket": xw2 / xw0,
            "x_wall_HSW_small_comp_Mpc": xw3, "ratio_small_comp": xw3 / xw0,
        }
        if eta_v in [1.0, 4.3, 10.0]:
            xm1, Bm1 = solve_spherical_void_wall_pde(eta_v, R_v=22.0, delta_c=-0.85, rs_over_R=0.95, Nr=1000, Nt=1600, moving_wall_Rv=True)
            xm2, Bm2 = solve_spherical_void_wall_pde(eta_v, R_v=22.0, delta_c=-0.85, rs_over_R=1.15, Nr=1000, Nt=1600, moving_wall_Rv=True)
            xwm1 = rmag_from_profile(xm1, Bm1)
            xwm2 = rmag_from_profile(xm2, Bm2)
            entry["x_wall_movingRv_comp_Mpc"] = xwm1
            entry["ratio_movingRv_comp"] = xwm1 / xw0
            entry["x_wall_movingRv_bucket_Mpc"] = xwm2
            entry["ratio_movingRv_bucket"] = xwm2 / xw0
        hsw_pde_check[f"eta_{eta_v}"] = entry
        print(f"  [Pillar 2A 1D HSW Rest-Frame PDE eta={eta_v:4.2f}]: v=0->{xw0:.4f}, "
              f"comp(0.95)->{xw1:.4f} ({xw1/xw0:.4f}x), bucket(1.15)->{xw2:.4f} ({xw2/xw0:.4f}x), "
              f"sm_comp(0.80)->{xw3:.4f} ({xw3/xw0:.4f}x) Mpc")

    # Nonlinear 1D HSW wall-rest-frame radius invariance check across SDSS radii R_v = 15, 35 Mpc (eta=4.3)
    hsw_Rv_check = {}
    for Rv_s in [15.0, 35.0]:
        xr0, Br0 = solve_spherical_void_wall_pde(4.3, R_v=Rv_s, delta_c=0.0, Nr=1000, Nt=1600, moving_wall_Rv=False)
        xrc, Brc = solve_spherical_void_wall_pde(4.3, R_v=Rv_s, delta_c=-0.85, rs_over_R=0.95, Nr=1000, Nt=1600, moving_wall_Rv=False)
        xrb, Brb = solve_spherical_void_wall_pde(4.3, R_v=Rv_s, delta_c=-0.85, rs_over_R=1.15, Nr=1000, Nt=1600, moving_wall_Rv=False)
        rw0, rwc, rwb = rmag_from_profile(xr0, Br0), rmag_from_profile(xrc, Brc), rmag_from_profile(xrb, Brb)
        hsw_Rv_check[f"Rv_{int(Rv_s)}"] = {
            "x_wall_v0_Mpc": rw0,
            "x_wall_comp_Mpc": rwc, "ratio_comp": rwc / rw0,
            "x_wall_bucket_Mpc": rwb, "ratio_bucket": rwb / rw0,
        }
    hsw_pde_check["Rv_invariance_eta4p3"] = hsw_Rv_check

    # Pillar 2B: Interior galaxy with local halo infall + super-Hubble void expansion (already in galaxy rest frame)
    interior_flow = {}
    for eta_v in [0.16, 0.33, 0.77, 4.3]:
        for label, vp, rv, rt, dv in [
            ("static_uniform", 0.0, 0.1, 0.4, 0.0),
            ("superHubble_only_d08", 0.0, 0.1, 0.4, -0.8),
            ("dwarf_halo_infall_plus_void", 45.0, 0.065, 0.25, -0.8),
            ("Lstar_halo_infall_plus_void", 150.0, 0.22, 0.85, -0.8),
        ]:
            def vr_fn(r, z, vp=vp, rv=rv, rt=rt, dv=dv):
                a = 1.0 / (1.0 + z)
                v_sh = -(1.0 / 3.0) * a * (H0 * E_z(z)) * f_growth(z) * (dv * D_growth(z)) * r
                v_in = -2.0 * vp * (r / rv) / (1.0 + (r / rv) ** 2) * np.exp(-(r / rt) ** 2)
                return v_sh + v_in
            rp, Bp = solve_radial_dipole_fv_pde(lambda r, z, ev=eta_v: np.full_like(r, ev), vr_fn, Nr=1600, Nt=1600, c_pump=0.0)
            rm = rmag_from_profile(rp, Bp)
            interior_flow[f"eta{eta_v}_{label}"] = rm
            print(f"  [Pillar 2B eta={eta_v:4.2f}] {label:30s}: r_mag = {rm:.4f} Mpc")

    # Exact 2D axisymmetric divergence-free 3D wall-dipole ADI PDE with FULL nonlinear 3D spherical HSW velocity!
    wall_2d_adi = {}
    for eta_v, Lx_s, Lr_s, eps_s in [(4.3, 6.0, 5.0, 0.10), (0.77, 3.0, 2.5, 0.06), (0.33, 2.2, 2.0, 0.04)]:
        x_z, B_z = solve_2d_axisym_wall_dipole(eta_v, mode="zero", Lx=Lx_s, Lrho=Lr_s, Nx_half=80, Nrho=80, Nt=240, eps_src=eps_s)
        r_z = rmag_from_profile(x_z, B_z)
        sub = {"r_zero_Mpc": r_z}
        for pname, rs_R in [("comp_095", 0.95), ("bucket_115", 1.15), ("small_comp_080", 0.80)]:
            x_l, B_l = solve_2d_axisym_wall_dipole(eta_v, rs_over_R=rs_R, mode="linear", Lx=Lx_s, Lrho=Lr_s, Nx_half=80, Nrho=80, Nt=240, eps_src=eps_s)
            x_n, B_n = solve_2d_axisym_wall_dipole(eta_v, rs_over_R=rs_R, mode="nonlinear", Lx=Lx_s, Lrho=Lr_s, Nx_half=80, Nrho=80, Nt=240, eps_src=eps_s)
            r_l, r_n = rmag_from_profile(x_l, B_l), rmag_from_profile(x_n, B_n)
            sub[pname] = {
                "r_lin_Mpc": r_l, "ratio_lin": r_l / r_z,
                "r_nonlin_Mpc": r_n, "ratio_nonlin": r_n / r_z,
                "nonlin_over_lin": r_n / r_l,
            }
        wall_2d_adi[f"eta_{eta_v}"] = sub
        print(f"  [Pillar 2A 2D-Axisym 3D-Dipole ADI eta={eta_v:4.2f}]: "
              f"comp nonlin={sub['comp_095']['ratio_nonlin']:.4f}x (nl/lin={sub['comp_095']['nonlin_over_lin']:.5f}), "
              f"buck nonlin={sub['bucket_115']['ratio_nonlin']:.4f}x (nl/lin={sub['bucket_115']['nonlin_over_lin']:.5f}), "
              f"sm_comp nonlin={sub['small_comp_080']['ratio_nonlin']:.4f}x (nl/lin={sub['small_comp_080']['nonlin_over_lin']:.5f})")

    # Exact nonlinear wall-rest-frame causal characteristics vs analytic linearized chi_max_wall
    wall_nl_char = {}
    for label, ufn, lfn, zi_s in [
        ("Ghosh26_CosmicWeb", lambda z: 10.0, lambda z: 1.0, 2.0),
        ("Yamashita26_TNG50_zi2", u_Y_fn, lam_Y_fn, 2.0),
        ("Yamashita26_TNG50_zi10", u_Y_fn, lam_Y_fn, 10.0),
    ]:
        ch_nl = wall_nonlinear_causal_characteristic(ufn, R_v=22.0, delta_c=-0.85, rs_over_R=0.95, zi=zi_s)
        ch_lin = wall_xmag_nonmarkovian_tk_restframe(ufn, lfn, kw_c, kp_c, zi=zi_s, Nz=2000)["chi_max_wall"]
        wall_nl_char[label] = {
            "chi_nonlin_comp095_Mpc": ch_nl,
            "chi_lin_comp095_Mpc": ch_lin,
            "rel_diff": abs(ch_nl - ch_lin) / ch_lin,
        }

    out["pillar2_advection"] = {
        "hsw_wall_kinematics": hsw_profiles,
        "wall_restframe_3d_linear_shear": wall_rf_3d_table,
        "wall_2d_axisym_full_nonlinear_adi": wall_2d_adi,
        "wall_hsw_1d_restframe_pde": hsw_pde_check,
        "wall_nonlinear_causal_characteristics": wall_nl_char,
        "interior_halo_superhubble": interior_flow,
    }

    # === D. Pillar 3: Spatially Inhomogeneous CGM-to-Void Diffusivity eta(r) ===
    inhom_table = {}
    for eta_cgm in [10.0, 30.0]:
        for R_cgm in [0.2, 0.5, 1.0, 1.5]:
            for eta_void in [0.16, 0.33, 0.77, 1.0, 4.3]:
                def eta_fn(r, z, Rc=R_cgm, ec=eta_cgm, ev=eta_void):
                    return ev + (ec - ev) * 0.5 * (1.0 - np.tanh((r - Rc) / (0.15 * Rc)))
                rp0, Bp0 = solve_radial_dipole_fv_pde(eta_fn, lambda r, z: np.zeros_like(r), Nr=1600, Nt=1600, c_pump=0.0)
                rm0 = rmag_from_profile(rp0, Bp0)
                rp5, Bp5 = solve_radial_dipole_fv_pde(eta_fn, lambda r, z: np.zeros_like(r), Nr=1600, Nt=1600, c_pump=0.5)
                rm5 = rmag_from_profile(rp5, Bp5)
                ftot0_no_sh = void_filling_factor(rm0, rm0)["f_tot"]
                ftot5_no_sh = void_filling_factor(rm5, rm5)["f_tot"]
                # Exact uncurled 1D wall-rest-frame HSW shear ratio (comp, rs/R=0.95) for inhomogeneous eta(x)
                xw0_in, Bw0_in = solve_wall_pde_inhom_restframe(eta_cgm, R_cgm, eta_void, delta_c=0.0, Nr=600, Nt=800)
                xw1_in, Bw1_in = solve_wall_pde_inhom_restframe(eta_cgm, R_cgm, eta_void, delta_c=-0.85, rs_over_R=0.95, Nr=600, Nt=800)
                sh_ratio = rmag_from_profile(xw1_in, Bw1_in) / rmag_from_profile(xw0_in, Bw0_in)
                ftot0_sh = void_filling_factor(sh_ratio * rm0, rm0)["f_tot"]
                ftot5_sh = void_filling_factor(sh_ratio * rm5, rm5)["f_tot"]
                key = f"eCGM{int(eta_cgm)}_RCGM{R_cgm}_eV{eta_void}"
                inhom_table[key] = {
                    "r_mag_exact_c0_Mpc": rm0,
                    "ftot_exact_c0_no_shear": ftot0_no_sh,
                    "ftot_exact_c0_with_wall_shear": ftot0_sh,
                    "r_mag_FOSA_c05_Mpc": rm5,
                    "ftot_FOSA_c05_no_shear": ftot5_no_sh,
                    "ftot_FOSA_c05_with_wall_shear": ftot5_sh,
                    "wall_restframe_shear_ratio_comp": float(sh_ratio),
                }

    # Exact R_CGM threshold achieving f_tot = 0.65 at eta_CGM = 30 Mpc km/s (operating resolution)
    rcgm_thresh = {}
    for eta_void, (lo0, hi0) in [(0.16, (1.50, 1.70)), (0.33, (1.45, 1.65)), (0.77, (1.28, 1.52)), (1.0, (1.20, 1.45))]:
        sub_t = {}
        for c_tag, c_val in [("exact_c0", 0.0), ("FOSA_c05", 0.5)]:
            for sh_tag, use_sh in [("no_shear", False), ("with_wall_shear", True)]:
                def _eval_ft(Rc, ev=eta_void, cv=c_val, ush=use_sh):
                    def efn(r, z):
                        return ev + (30.0 - ev) * 0.5 * (1.0 - np.tanh((r - Rc) / (0.15 * Rc)))
                    rp, Bp = solve_radial_dipole_fv_pde(efn, lambda r, z: np.zeros_like(r), Nr=1600, Nt=1600, c_pump=cv)
                    rm = rmag_from_profile(rp, Bp)
                    if not ush:
                        return void_filling_factor(rm, rm)["f_tot"]
                    xw0_t, Bw0_t = solve_wall_pde_inhom_restframe(30.0, Rc, ev, delta_c=0.0, Nr=600, Nt=800)
                    xw1_t, Bw1_t = solve_wall_pde_inhom_restframe(30.0, Rc, ev, delta_c=-0.85, rs_over_R=0.95, Nr=600, Nt=800)
                    shr = rmag_from_profile(xw1_t, Bw1_t) / rmag_from_profile(xw0_t, Bw0_t)
                    return void_filling_factor(shr * rm, rm)["f_tot"]
                # Bracketed secant / bisection to < 2e-4 Mpc
                lo, hi = lo0, hi0
                flo, fhi = _eval_ft(lo) - FREQ_FID, _eval_ft(hi) - FREQ_FID
                for _ in range(12):
                    if hi - lo < 2e-4:
                        break
                    if fhi != flo:
                        mid = lo - flo * (hi - lo) / (fhi - flo)
                        if not (lo + 0.1 * (hi - lo) < mid < hi - 0.1 * (hi - lo)):
                            mid = 0.5 * (lo + hi)
                    else:
                        mid = 0.5 * (lo + hi)
                    fmid = _eval_ft(mid) - FREQ_FID
                    if fmid < 0.0:
                        lo, flo = mid, fmid
                    else:
                        hi, fhi = mid, fmid
                sub_t[f"R_CGM_req_{c_tag}_{sh_tag}_Mpc"] = float(0.5 * (lo + hi))
        rcgm_thresh[f"eV_{eta_void}"] = sub_t
    inhom_table["R_CGM_req_for_ftot065_eCGM30"] = rcgm_thresh

    print(f"  [Pillar 3 Inhom eta_CGM=30]: "
          f"R=0.5,eV=0.77->c0={inhom_table['eCGM30_RCGM0.5_eV0.77']['r_mag_exact_c0_Mpc']:.4f} "
          f"(FOSA={inhom_table['eCGM30_RCGM0.5_eV0.77']['r_mag_FOSA_c05_Mpc']:.4f}, "
          f"ftot0={inhom_table['eCGM30_RCGM0.5_eV0.77']['ftot_exact_c0_no_shear']:.3f}, "
          f"w/shear={inhom_table['eCGM30_RCGM0.5_eV0.77']['ftot_exact_c0_with_wall_shear']:.3f}); "
          f"R=1.5,eV=0.77->c0={inhom_table['eCGM30_RCGM1.5_eV0.77']['r_mag_exact_c0_Mpc']:.4f} "
          f"(ftot0={inhom_table['eCGM30_RCGM1.5_eV0.77']['ftot_exact_c0_no_shear']:.3f}, "
          f"w/shear={inhom_table['eCGM30_RCGM1.5_eV0.77']['ftot_exact_c0_with_wall_shear']:.3f}); "
          f"R_CGM_req(eV=0.77,c0)={rcgm_thresh['eV_0.77']['R_CGM_req_exact_c0_no_shear_Mpc']:.3f} Mpc "
          f"(w/sh:{rcgm_thresh['eV_0.77']['R_CGM_req_exact_c0_with_wall_shear_Mpc']:.3f})")
    out["pillar3_inhomogeneous"] = inhom_table

    # === E. Pillar 4: Luminosity-Weighted Void-Galaxy Population & Combined Synthesis ===
    pop_table = {}
    qH2 = q_H(ZI_FID)
    for eta_v in [0.16, 0.33, 0.77, 1.0, 4.3, 10.0, 20.0, 32.3]:
        rs_v = np.sqrt(2.0 * qH2 * eta_v * MPC_PER_KMS_GYR * T_HUBBLE)
        f_unif = moorman_luminosity_fin(rs_v, gamma_R=0.0, gamma_B=0.0)["f_in"]
        f_sz25 = moorman_luminosity_fin(rs_v, gamma_R=0.25, gamma_B=0.0)["f_in"]
        f_sz30 = moorman_luminosity_fin(rs_v, gamma_R=0.30, gamma_B=0.0)["f_in"]
        f_sz30_B20 = moorman_luminosity_fin(rs_v, gamma_R=0.30, gamma_B=0.20)["f_in"]
        pop_table[f"eta_{eta_v}"] = {
            "f_in_unif": f_unif, "f_in_gR025": f_sz25, "f_in_gR030": f_sz30, "f_in_gR030_gB020": f_sz30_B20,
        }

    R_sdss, fV_sdss = sdss_void_fV_grid()

    def solve_combined_markov_eta(kw, kp, gamma_R, gamma_B, R_mode="sdss", target=FREQ_FID):
        def eval_ftot(eta):
            rs_v = np.sqrt(2.0 * qH2 * eta * MPC_PER_KMS_GYR * T_HUBBLE)
            xw = wall_xmag_restframe_3d(eta, kw, kp, Nz=1000)
            fin = moorman_luminosity_fin(rs_v, gamma_R=gamma_R, gamma_B=gamma_B)["f_in"]
            if R_mode == "sdss":
                fshell = float(np.trapezoid(np.where(xw >= R_sdss, 1.0, 1.0 - (1.0 - xw / R_sdss) ** 3) * fV_sdss, R_sdss))
            else:
                Rv = float(R_mode)
                fshell = 1.0 if xw >= Rv else 1.0 - (1.0 - xw / Rv) ** 3
            fvoid = 1.0 - (1.0 - fshell) * (1.0 - fin)
            return FS_FID + (1.0 - FS_FID) * fvoid
        lo, hi = 0.5, 500.0
        for _ in range(34):
            mid = np.sqrt(lo * hi)
            if eval_ftot(mid) < target:
                lo = mid
            else:
                hi = mid
        return float(np.sqrt(lo * hi))

    combined_markov = {
        "Lark26_baseline_noshear_unif": solve_combined_markov_eta(0.0, 0.0, 0.0, 0.0),
        "WallShear_comp095_only": solve_combined_markov_eta(kw_c, kp_c, 0.0, 0.0),
        "WallShear_bucket115_only": solve_combined_markov_eta(kw_b, kp_b, 0.0, 0.0),
        "WallShear_smallcomp080_only": solve_combined_markov_eta(kw_s, kp_s, 0.0, 0.0),
        "SizeScale_gR030_only": solve_combined_markov_eta(0.0, 0.0, 0.30, 0.0),
        "SizeScale_gR030_gB020_only": solve_combined_markov_eta(0.0, 0.0, 0.30, 0.20),
        "Combined_comp095_gR030": solve_combined_markov_eta(kw_c, kp_c, 0.30, 0.0),
        "Combined_bucket115_gR030": solve_combined_markov_eta(kw_b, kp_b, 0.30, 0.0),
        "Combined_comp095_gR030_gB020": solve_combined_markov_eta(kw_c, kp_c, 0.30, 0.20),
        "Combined_comp095_gR030_R15": solve_combined_markov_eta(kw_c, kp_c, 0.30, 0.0, R_mode=15.0),
        "Combined_comp095_gR030_R35": solve_combined_markov_eta(kw_c, kp_c, 0.30, 0.0, R_mode=35.0),
    }
    print("  [Combined Markovian eta_req (Rest-Frame Wall Shear + Moorman LF)]:",
          {k: round(v, 3) for k, v in combined_markov.items()})

    # Exact direct Cauchy-Schwarz (tau_c -> inf, Gaussian tails) velocity floors
    combined_u_cs_floors = {
        "Moorman_baseline_unif_noshear": solve_combined_u_cs_direct(0.0, 0.0, 0.0, 0.0),
        "SizeScale_gR030_only": solve_combined_u_cs_direct(0.0, 0.0, 0.30, 0.0),
        "SizeScale_gR030_gB020_only": solve_combined_u_cs_direct(0.0, 0.0, 0.30, 0.20),
        "Combined_comp095_gR030": solve_combined_u_cs_direct(kw_c, kp_c, 0.30, 0.0),
        "Combined_bucket115_gR030": solve_combined_u_cs_direct(kw_b, kp_b, 0.30, 0.0),
        "Combined_comp095_gR030_gB020": solve_combined_u_cs_direct(kw_c, kp_c, 0.30, 0.20),
        "Combined_comp095_gR030_R15": solve_combined_u_cs_direct(kw_c, kp_c, 0.30, 0.0, R_mode=15.0),
        "Combined_comp095_gR030_R35": solve_combined_u_cs_direct(kw_c, kp_c, 0.30, 0.0, R_mode=35.0),
    }
    print("  [Direct CS+Gauss Velocity Floors (km/s)]:",
          {k: round(v, 2) for k, v in combined_u_cs_floors.items()})

    # Combined full realistic f_tot for published models
    # Reports Pillar 1 only, TK+LF (no shear), TK+LF+comp(0.95), TK+LF+bucket(1.15),
    # Causal+LF (no shear), Causal+LF+comp(0.95), plus +9.4% interior super-Hubble sensitivity!
    combined_published = {}

    def _fill_from(xw, fin):
        fsh = float(np.trapezoid(np.where(xw >= R_sdss, 1.0, 1.0 - (1.0 - xw / R_sdss) ** 3) * fV_sdss, R_sdss))
        fvoid = 1.0 - (1.0 - fsh) * (1.0 - fin)
        ftot = FS_FID + (1.0 - FS_FID) * fvoid
        return fsh, fvoid, ftot

    for label, ufn, lfn, zi_s in [
        ("Ghosh26_CosmicWeb", lambda z: 10.0, lambda z: 1.0, 2.0),
        ("Yamashita26_TNG50_zi2", u_Y_fn, lam_Y_fn, 2.0),
        ("Yamashita26_TNG50_zi10", u_Y_fn, lam_Y_fn, 10.0),
    ]:
        tk = p1_results[label]
        w_noshear = wall_xmag_nonmarkovian_tk_restframe(ufn, lfn, 0.0, 0.0, zi=zi_s, Nz=2000)
        w_comp = wall_xmag_nonmarkovian_tk_restframe(ufn, lfn, kw_c, kp_c, zi=zi_s, Nz=2000)
        w_buck = wall_xmag_nonmarkovian_tk_restframe(ufn, lfn, kw_b, kp_b, zi=zi_s, Nz=2000)

        fin_lf = moorman_luminosity_fin(tk["sigma_x_TK"], gamma_R=0.30, gamma_B=0.0)["f_in"]
        fin_lf_sh = float(1.0 - np.exp(-(-np.log(1.0 - fin_lf)) * (1.094 ** 3)))  # +9.4% pure super-Hubble upper check
        fin_c = moorman_luminosity_fin(tk["sigma_x_TK"], gamma_R=0.30, gamma_B=0.0, causal_cap=tk["chi_max_causal"])["f_in"]

        fsh_0, fvoid_0, ftot_0 = _fill_from(w_noshear["x_wall_TK"], fin_lf)
        _, fvoid_0_sh, ftot_0_sh = _fill_from(w_noshear["x_wall_TK"], fin_lf_sh)
        fsh_c, fvoid_c, ftot_c = _fill_from(w_comp["x_wall_TK"], fin_lf)
        fsh_b, fvoid_b, ftot_b = _fill_from(w_buck["x_wall_TK"], fin_lf)

        xw_tel_0 = RG_FID + w_noshear["chi_max_wall"]
        xw_tel_c = RG_FID + w_comp["chi_max_wall"]
        xw_tel_b = RG_FID + w_buck["chi_max_wall"]
        fsh_t0, fvoid_t0, ftot_t0 = _fill_from(xw_tel_0, fin_c)
        fsh_tc, fvoid_tc, ftot_tc = _fill_from(xw_tel_c, fin_c)
        fsh_tb, fvoid_tb, ftot_tb = _fill_from(xw_tel_b, fin_c)

        combined_published[label] = {
            "ftot_Lark_Markov": tk["ftot_Markov"],
            "fvoid_Lark_Markov": (tk["ftot_Markov"] - FS_FID) / (1.0 - FS_FID),
            "ftot_P1_TK_unif_noshear": tk["ftot_TK"],
            "fvoid_P1_TK_unif_noshear": (tk["ftot_TK"] - FS_FID) / (1.0 - FS_FID),
            "x_wall_TK_noshear": w_noshear["x_wall_TK"],
            "f_in_TK_gR030": fin_lf,
            "f_shell_TK_noshear": fsh_0, "f_void_TK_LF_noshear": fvoid_0, "f_tot_TK_LF_noshear": ftot_0,
            "f_tot_TK_LF_noshear_plusSH9p4": ftot_0_sh,
            "x_wall_TK_comp095": w_comp["x_wall_TK"],
            "ratio_xwall_TK_comp095": w_comp["x_wall_TK"] / w_noshear["x_wall_TK"],
            "f_shell_TK_comp095": fsh_c, "f_void_TK_LF_comp095": fvoid_c, "f_tot_TK_LF_comp095": ftot_c,
            "x_wall_TK_bucket115": w_buck["x_wall_TK"],
            "ratio_xwall_TK_bucket115": w_buck["x_wall_TK"] / w_noshear["x_wall_TK"],
            "f_shell_TK_bucket115": fsh_b, "f_void_TK_LF_bucket115": fvoid_b, "f_tot_TK_LF_bucket115": ftot_b,
            "x_wall_causal_noshear": xw_tel_0,
            "f_in_causal_gR030": fin_c,
            "f_shell_causal_noshear": fsh_t0, "f_void_causal_LF_noshear": fvoid_t0, "f_tot_causal_LF_noshear": ftot_t0,
            "x_wall_causal_comp095": xw_tel_c,
            "f_shell_causal_comp095": fsh_tc, "f_void_causal_LF_comp095": fvoid_tc, "f_tot_causal_LF_comp095": ftot_tc,
            "x_wall_causal_bucket115": xw_tel_b,
            "f_shell_causal_bucket115": fsh_tb, "f_void_causal_LF_bucket115": fvoid_tb, "f_tot_causal_LF_bucket115": ftot_tb,
        }
        print(f"  [FINAL COMBINED {label:22s}]: f_tot: Lark={tk['ftot_Markov']:.3f} | "
              f"TK+LF(noSh)={ftot_0:.4f}, comp={ftot_c:.4f}, buck={ftot_b:.4f} | "
              f"Causal+LF(noSh)={ftot_t0:.4f}, comp={ftot_tc:.4f}")

    out["pillar4_population_synthesis"] = {
        "moorman_fin_table": pop_table,
        "combined_markov_eta_req": combined_markov,
        "combined_u_cs_floors_kms": combined_u_cs_floors,
        "combined_published": combined_published,
    }

    # === F. Convergence Suite (+1 step beyond every operating resolution!) ===
    conv = {}
    # F1. Taylor-Kraichnan z-grid convergence (operating Nz=2000; test 250, 500, 1000, 2000, 4000)
    conv["TK_zgrid"] = []
    for Nz_c in [250, 500, 1000, 2000, 4000]:
        tk_c = taylor_kraichnan_transport(u_Y_fn, lam_Y_fn, zi=2.0, Nz=Nz_c, kolmogorov=False)
        conv["TK_zgrid"].append({"Nz": Nz_c, "sigma_x_TK": tk_c["sigma_x_TK"], "eta_eff_TK": tk_c["eta_eff_TK"], "chi_max": tk_c["chi_max_causal"]})

    # F2. Wall-rest-frame 3D linear-shear dipole convergence (operating Nz=2000; test 250..4000)
    conv["wall_rf_3d_Nz"] = []
    for Nz_c in [250, 500, 1000, 2000, 4000]:
        xw_mk = wall_xmag_restframe_3d(4.3, kw_c, kp_c, Nz=Nz_c)
        xw_tk = wall_xmag_nonmarkovian_tk_restframe(u_Y_fn, lam_Y_fn, kw_c, kp_c, zi=2.0, Nz=Nz_c)["x_wall_TK"]
        conv["wall_rf_3d_Nz"].append({"Nz": Nz_c, "x_wall_eta43_comp095": xw_mk, "x_wall_Yamashita_TK_comp095": xw_tk})

    # F3. Radial FV Dipole PDE convergence (operating Nr=Nt=1600; test 400, 800, 1600, 3200)
    conv["radial_FV_PDE"] = []
    ds_ex_43 = qH2 * 4.3 * MPC_PER_KMS_GYR * T_HUBBLE
    rm_ex_43 = rmag_exact_dipole(np.sqrt(2.0 * ds_ex_43))

    def eta_inh_conv(r, z):
        return 0.77 + (30.0 - 0.77) * 0.5 * (1.0 - np.tanh((r - 0.5) / 0.075))

    def eta_inh_conv_R15(r, z):
        return 0.77 + (30.0 - 0.77) * 0.5 * (1.0 - np.tanh((r - 1.5) / 0.225))

    Rc_req_077 = rcgm_thresh["eV_0.77"]["R_CGM_req_exact_c0_no_shear_Mpc"]

    def eta_inh_conv_Rreq(r, z):
        return 0.77 + (30.0 - 0.77) * 0.5 * (1.0 - np.tanh((r - Rc_req_077) / (0.15 * Rc_req_077)))

    def vr_dwarf_conv(r, z):
        a = 1.0 / (1.0 + z)
        v_sh = -(1.0 / 3.0) * a * (H0 * E_z(z)) * f_growth(z) * (-0.8 * D_growth(z)) * r
        v_in = -2.0 * 45.0 * (r / 0.065) / (1.0 + (r / 0.065) ** 2) * np.exp(-(r / 0.25) ** 2)
        return v_sh + v_in

    def vr_Lstar_conv(r, z):
        a = 1.0 / (1.0 + z)
        v_sh = -(1.0 / 3.0) * a * (H0 * E_z(z)) * f_growth(z) * (-0.8 * D_growth(z)) * r
        v_in = -2.0 * 150.0 * (r / 0.22) / (1.0 + (r / 0.22) ** 2) * np.exp(-(r / 0.85) ** 2)
        return v_sh + v_in

    for N_c in [400, 800, 1600, 3200]:
        rp_b, Bp_b = solve_radial_dipole_fv_pde(lambda r, z: np.full_like(r, 4.3), lambda r, z: np.zeros_like(r), Nr=N_c, Nt=N_c, c_pump=0.0)
        rm_b = rmag_from_profile(rp_b, Bp_b)
        Bex_b = Brms_exact_dipole(rp_b, ds_ex_43)
        B24_num = float(np.interp(2.4, rp_b, Bp_b))
        B24_ex = float(np.interp(2.4, rp_b, Bex_b))
        rp_i0, Bp_i0 = solve_radial_dipole_fv_pde(eta_inh_conv, lambda r, z: np.zeros_like(r), Nr=N_c, Nt=N_c, c_pump=0.0)
        rp_i5, Bp_i5 = solve_radial_dipole_fv_pde(eta_inh_conv, lambda r, z: np.zeros_like(r), Nr=N_c, Nt=N_c, c_pump=0.5)
        rp_i15, Bp_i15 = solve_radial_dipole_fv_pde(eta_inh_conv_R15, lambda r, z: np.zeros_like(r), Nr=N_c, Nt=N_c, c_pump=0.0)
        rp_ireq, Bp_ireq = solve_radial_dipole_fv_pde(eta_inh_conv_Rreq, lambda r, z: np.zeros_like(r), Nr=N_c, Nt=N_c, c_pump=0.0)
        rm_ireq = rmag_from_profile(rp_ireq, Bp_ireq)
        rp_dw, Bp_dw = solve_radial_dipole_fv_pde(lambda r, z: np.full_like(r, 0.77), vr_dwarf_conv, Nr=N_c, Nt=N_c, c_pump=0.0)
        rp_ls, Bp_ls = solve_radial_dipole_fv_pde(lambda r, z: np.full_like(r, 0.77), vr_Lstar_conv, Nr=N_c, Nt=N_c, c_pump=0.0)
        conv["radial_FV_PDE"].append({
            "Nr_Nt": N_c, "r_mag_bench": rm_b, "r_mag_bench_rel_err": abs(rm_b - rm_ex_43) / rm_ex_43,
            "B_rel_err_at_2p4Mpc": abs(B24_num - B24_ex) / B24_ex,
            "r_mag_inhom_c0_R05_e077": rmag_from_profile(rp_i0, Bp_i0),
            "r_mag_inhom_FOSA_c05_R05_e077": rmag_from_profile(rp_i5, Bp_i5),
            "r_mag_inhom_c0_R15_e077": rmag_from_profile(rp_i15, Bp_i15),
            "r_mag_inhom_c0_Rreq_e077": rm_ireq,
            "ftot_inhom_c0_Rreq_e077": void_filling_factor(rm_ireq, rm_ireq)["f_tot"],
            "r_mag_P2B_dwarf_e077": rmag_from_profile(rp_dw, Bp_dw),
            "r_mag_P2B_Lstar_e077": rmag_from_profile(rp_ls, Bp_ls),
        })

    # F4. Real-space Telegraph PDE convergence (operating dr=0.001; test 0.004..0.0005)
    conv["telegraph_PDE"] = []
    chi_43, ell_43 = build_ell_of_chi(lambda z: 43.0, lambda z: 0.3, zi=2.0)
    for dr_c in [0.004, 0.002, 0.001, 0.0005]:
        rt_c, Bt_c = solve_telegraph_pde(chi_43, ell_43, rmin=RG_FID, Rmax=0.8, dr=dr_c)
        conv["telegraph_PDE"].append({
            "dr_Mpc": dr_c, "r_mag_tel": rmag_from_profile(rt_c, Bt_c),
            "B_at_0p3Mpc": float(np.interp(0.3, rt_c, Bt_c)),
        })

    # F5. 1D Spherical-Void HSW Wall-Rest-Frame SG-PDE convergence (op 1000,1600; test up to 2000,3200)
    # Also converge Pillar 3 inhomogeneous wall-rest-frame shear ratio (op 600,800; test up to 1200,1600)
    conv["hsw_1d_restframe_PDE"] = []
    for Nr_c, Nt_c in [(250, 400), (500, 800), (1000, 1600), (2000, 3200)]:
        xh4c, Bh4c = solve_spherical_void_wall_pde(4.3, R_v=22.0, delta_c=-0.85, rs_over_R=0.95, Nr=Nr_c, Nt=Nt_c, moving_wall_Rv=False)
        xh4b, Bh4b = solve_spherical_void_wall_pde(4.3, R_v=22.0, delta_c=-0.85, rs_over_R=1.15, Nr=Nr_c, Nt=Nt_c, moving_wall_Rv=False)
        xh1c, Bh1c = solve_spherical_void_wall_pde(1.0, R_v=22.0, delta_c=-0.85, rs_over_R=0.95, Nr=Nr_c, Nt=Nt_c, moving_wall_Rv=False)
        xh4m, Bh4m = solve_spherical_void_wall_pde(4.3, R_v=22.0, delta_c=-0.85, rs_over_R=0.95, Nr=Nr_c, Nt=Nt_c, moving_wall_Rv=True)
        conv["hsw_1d_restframe_PDE"].append({
            "Nr": Nr_c, "Nt": Nt_c,
            "x_wall_eta43_comp": rmag_from_profile(xh4c, Bh4c),
            "x_wall_eta43_bucket": rmag_from_profile(xh4b, Bh4b),
            "x_wall_eta10_comp": rmag_from_profile(xh1c, Bh1c),
            "x_wall_eta43_movingRv_comp": rmag_from_profile(xh4m, Bh4m),
        })

    conv["p3_inhom_wall_shear_PDE"] = []
    for Nr_c, Nt_c in [(300, 400), (600, 800), (1200, 1600)]:
        xw0_i, Bw0_i = solve_wall_pde_inhom_restframe(30.0, 0.5, 0.77, delta_c=0.0, Nr=Nr_c, Nt=Nt_c)
        xw1_i, Bw1_i = solve_wall_pde_inhom_restframe(30.0, 0.5, 0.77, delta_c=-0.85, rs_over_R=0.95, Nr=Nr_c, Nt=Nt_c)
        r0_i = rmag_from_profile(xw0_i, Bw0_i)
        r1_i = rmag_from_profile(xw1_i, Bw1_i)
        xw0_15, Bw0_15 = solve_wall_pde_inhom_restframe(30.0, 1.5, 0.77, delta_c=0.0, Nr=Nr_c, Nt=Nt_c)
        xw1_15, Bw1_15 = solve_wall_pde_inhom_restframe(30.0, 1.5, 0.77, delta_c=-0.85, rs_over_R=0.95, Nr=Nr_c, Nt=Nt_c)
        r0_15 = rmag_from_profile(xw0_15, Bw0_15)
        r1_15 = rmag_from_profile(xw1_15, Bw1_15)
        conv["p3_inhom_wall_shear_PDE"].append({
            "Nr": Nr_c, "Nt": Nt_c,
            "x0_R05_e077_Mpc": r0_i, "x_comp_R05_e077_Mpc": r1_i, "ratio_R05_e077": r1_i / r0_i,
            "x0_R15_e077_Mpc": r0_15, "x_comp_R15_e077_Mpc": r1_15, "ratio_R15_e077": r1_15 / r0_15,
        })

    # F5b. 2D Axisymmetric Full-Nonlinear HSW 3D-Dipole ADI PDE convergence (op 161x81, Nt=240; test +1 step 241x121, Nt=360)
    conv["wall_2d_axisym_ADI_PDE"] = []
    for Nh_c, Nr_c, Nt_c in [(40, 40, 120), (80, 80, 240), (120, 120, 360)]:
        x2z, B2z = solve_2d_axisym_wall_dipole(4.3, mode="zero", Nx_half=Nh_c, Nrho=Nr_c, Nt=Nt_c)
        x2n, B2n = solve_2d_axisym_wall_dipole(4.3, rs_over_R=0.95, mode="nonlinear", Nx_half=Nh_c, Nrho=Nr_c, Nt=Nt_c)
        r2z, r2n = rmag_from_profile(x2z, B2z), rmag_from_profile(x2n, B2n)
        conv["wall_2d_axisym_ADI_PDE"].append({
            "grid": f"{2*Nh_c+1}x{Nr_c+1}", "Nt": Nt_c,
            "r_zero_Mpc": r2z, "r_nonlin_comp095_Mpc": r2n, "ratio": r2n / r2z,
        })

    # F6. Moorman LF magnitude quadrature convergence (operating NM=200; test 50..400)
    conv["moorman_NM"] = []
    for NM_c in [50, 100, 200, 400]:
        f_c = moorman_luminosity_fin(r_star_fid, gamma_R=0.30, gamma_B=0.0, NM=NM_c)["f_in"]
        conv["moorman_NM"].append({"NM": NM_c, "f_in_gR030": f_c})

    out["convergence"] = conv
    out["runtime_s"] = time.time() - t0

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['runtime_s']:.2f}s. Saved {out_path}")
    print("Convergence summary (Wall 3D RF):", conv["wall_rf_3d_Nz"])
    print("Convergence summary (HSW 1D RF PDE):", conv["hsw_1d_restframe_PDE"])


if __name__ == "__main__":
    main()
