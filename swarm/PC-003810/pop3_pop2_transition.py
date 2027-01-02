#!/usr/bin/env python3
"""
Coupled Non-Equilibrium One-Zone Cooling Thresholds and Full Binary EPS Merger-Tree
Enrichment-Channel Model of the Pop III to Pop II Transition (PC-003810).

Part A: Stiff BDF non-equilibrium one-zone gravitational collapse network
  (n_H = 0.1 -> 1e16 cm^-3) solving (ln T, y_e, y_H2, y_HD) with:
  - H2 ro-vibrational cooling (Glover & Abel 2008 / Ripamonti & Abel 2004 escape prob)
  - HD rotational cooling with exact CMB radiative pumping
  - H Ly-alpha and H2 collision-induced emission (CIE)
  - Exact 2-level [C II] 158 um & 3-level [O I] 63/145 um fine-structure
    cooling with CMB stimulated emission/absorption & Sobolev line trapping
  - Self-consistent grain energy balance T_dust(n, T, z) (safeguarded Newton-Raphson)
    + continuum trapping + dust-catalyzed H2 formation (Cazaux & Spaans 2004 / Omukai+ 2005)
  - Lyman-Werner H2 photodissociation with Wolcott-Green+ (2011) self-shielding
  Maps exact redshift- and abundance-dependent fine-structure discriminant
  D_trans,crit(z, [C/O], J21), effective CMB oxygen weight w_O(z), dust low-mass
  fragmentation threshold D_crit(z, S_gr, J21), and Meziani+ (2026) trace-enriched
  star (Z = 1.8e-5 Z_sun) dust-depletion diagnostic.

Part B: Full Binary Parkinson, Cole & Helly (2008) Continuous-Time EPS Cosmological
  Merger Trees (reproducing the Sheth-Tormen HMF across z = 5..20 to ~10%, with exact
  progenitor-merger metal inheritance and dz-invariant adaptive barrier substepping)
  coupled to:
  - Self-consistent global Lyman-Werner background J21(z) & Kulkarni+ (2021) M_crit(z, J21, v_bc)
  - Radiative Sedov-Taylor / snowplow SN blastwaves + Aeos-calibrated (Mead+ 2025,
    arXiv:2411.14209) metal-retention threshold M_ret,met ~ 1e7 M_sun vs classic 1e6 M_sun
  - Clustered external bubble cross-enrichment (bias-weighted 2-point matter correlation
    xi_mm(r, z)) separating Pop III SN bubbles and incremental Pop II galactic wind bubbles
  - Exact three-channel accounting: direct self-enrichment (f_self), progenitor-merger
    enrichment (f_merger), and external bubble cross-enrichment (f_ext), directly coupled
    to Part A's cooling channels (dust-only vs fine-structure+dust).
  Explores mono-energetic SN energy sweeps (E51 = 0.3..100), four Pop III IMFs (including
  Meziani+ 2026 alpha=1.9 no-PISN, Aeos20, top-heavy alpha=1.3 PISN, flat alpha=1.0 PISN),
  and full convergence verification (+1 step beyond every operating resolution).

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
      python3 pop3_pop2_transition.py
"""
import json
import os
import time
import numba as nb
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

# ---------------------------------------------------------------------------
# Physical & Cosmological Constants (CGS & Planck18 LambdaCDM)
# ---------------------------------------------------------------------------
KB = 1.380649e-16
MP = 1.67262192369e-24
G_N = 6.67430e-8
SIG_SB = 5.670374419e-5
EV_ERG = 1.602176634e-12
C_LIGHT = 2.99792458e10
H_PLANCK = 6.62607015e-27
MSUN = 1.98847e33
PC_CM = 3.085677581491367e18
MPC_CM = 1e6 * PC_CM
YR_S = 3.15576e7
MYR_S = 1e6 * YR_S

# Primordial & solar abundance benchmarks (Asplund+ 2009)
Y_HE = 0.0833
Y_D_TOT = 2.6e-5
MU_H = 1.0 + 4.0 * Y_HE  # 1.3332
A_C_SUN = 2.69e-4
A_O_SUN = 4.90e-4
Z_SUN = 0.0142
D_SUN = 0.0093           # Milky Way dust-to-gas mass ratio at Z_sun

# Cosmology (Planck18, matching Venditti+ 2026 / Aeos 2025)
H0_KMS_MPC = 67.74
h_COSMO = H0_KMS_MPC / 100.0
OM_M = 0.3089
OM_B = 0.0486
OM_L = 1.0 - OM_M
F_BARYON = OM_B / OM_M   # 0.1573
SIGMA8 = 0.8159
N_S = 0.9667
H0_S = H0_KMS_MPC * 1e5 / MPC_CM
RHO_CRIT0 = 3.0 * H0_S ** 2 / (8.0 * np.pi * G_N)
RHO_M0 = OM_M * RHO_CRIT0
RHO_M0_MSUN_MPC3 = RHO_M0 * (MPC_CM ** 3) / MSUN
DELTA_C0 = 1.686


# ===========================================================================
# PART A: NUMBA-ACCELERATED STIFF BDF ONE-ZONE THERMO-CHEMICAL SOLVER
# ===========================================================================
@nb.njit
def gamma_ad_and_mu(T, yH2, ye):
    ntot_r = 1.0 - yH2 + ye + Y_HE
    if ntot_r < 0.5:
        ntot_r = 0.5
    mu = MU_H / ntot_r
    Tm = T if T > 20.0 else 20.0
    x_v = 6100.0 / Tm
    if x_v < 50.0:
        exv = np.exp(x_v)
        f_vib = 2.0 * (x_v * x_v) * exv / ((exv - 1.0) * (exv - 1.0))
    else:
        f_vib = 0.0
    x_r = 170.0 / Tm
    f_rot = 2.0 / (1.0 + 0.5 * x_r * x_r)
    mono = 1.0 - 2.0 * yH2 + ye + Y_HE
    if mono < 0.0:
        mono = 0.0
    cv = 1.5 * mono + 0.5 * (3.0 + f_rot + f_vib) * yH2
    return 1.0 + ntot_r / cv, mu, ntot_r


@nb.njit
def lambda_H2(nH, T, yH, yH2):
    """Glover & Abel (2008) Table 8 piecewise H2-H (T<=1000 K & T>1000 K) + H2-H2 + LTE + escape prob."""
    if yH2 <= 1e-18 or T < 15.0:
        return 0.0
    t_rat = T / 1e3
    if t_rat < 0.1:
        t_rat = 0.1
    elif t_rat > 10.0:
        t_rat = 10.0
    lT = np.log10(t_rat)
    if T <= 1000.0:
        log_LH = (-24.311209 + 3.5692468 * lT - 11.332860 * lT ** 2
                  - 27.850082 * lT ** 3 - 21.328264 * lT ** 4 - 4.2519023 * lT ** 5)
    else:
        lTc = lT if lT < 0.95 else 0.95
        log_LH = (-24.311209 + 4.6450521 * lTc - 3.7209846 * lTc ** 2
                  + 5.9369081 * lTc ** 3 - 5.5108047 * lTc ** 4 + 1.5538288 * lTc ** 5)
    lT2 = lT if lT < 0.80 else 0.80
    log_LH2 = (-23.962112 + 2.0943374 * lT2 - 0.77151436 * lT2 ** 2
               + 0.43693353 * lT2 ** 3 - 0.14913216 * lT2 ** 4 - 0.033638326 * lT2 ** 5)
    if log_LH < -45.0:
        log_LH = -45.0
    elif log_LH > -15.0:
        log_LH = -15.0
    if log_LH2 < -45.0:
        log_LH2 = -45.0
    elif log_LH2 > -15.0:
        log_LH2 = -15.0
    L_H = 10.0 ** log_LH
    L_H2 = 10.0 ** log_LH2
    if T < 100.0:
        fac = np.exp(-512.0 * (1.0 / T - 1.0 / 100.0))
        L_H *= fac
        L_H2 *= fac
    L_n0 = nH * (yH * L_H + yH2 * L_H2)
    T3 = T / 1e3
    L_LTE = (((9.5e-22 * T3 ** 3.76) / (1.0 + 0.12 * T3 ** 2.1)) * np.exp(-(0.13 / T3) ** 3)
             + 3.0e-24 * np.exp(-0.51 / T3)
             + 6.7e-19 * np.exp(-5.86 / T3)
             + 1.6e-18 * np.exp(-11.7 / T3))
    f_esc = (nH / 8.0e9) ** (-0.45) if nH > 8.0e9 else 1.0
    if f_esc > 1.0:
        f_esc = 1.0
    return nH * yH2 * (L_LTE / (1.0 + L_LTE / (L_n0 + 1e-60))) * f_esc


@nb.njit
def lambda_HD(nH, T, yHD, Tcmb):
    if T <= Tcmb or yHD <= 1e-18:
        return 0.0
    T10 = 128.6
    A10 = 5.12e-8
    g1_g0 = 3.0
    q10 = 4.4e-12 * (T ** (1.0 / 3.0))
    q01 = q10 * g1_g0 * np.exp(-T10 / T)
    n_cmb = 1.0 / (np.exp(T10 / Tcmb) - 1.0)
    R10 = A10 * (1.0 + n_cmb) + nH * q10
    R01 = A10 * g1_g0 * n_cmb + nH * q01
    f1 = R01 / (R10 + R01)
    f0 = 1.0 - f1
    net = f1 * (1.0 + n_cmb) - f0 * g1_g0 * n_cmb
    return nH * yHD * A10 * KB * T10 * (net if net > 0.0 else 0.0)


@nb.njit
def lambda_CIE(nH, T, yH2):
    if nH < 1e11 or yH2 <= 1e-12:
        return 0.0
    tau = (nH / 1.4e16) ** 2.8
    f_esc = (1.0 - np.exp(-tau)) / tau if tau > 1e-4 else 1.0 - 0.5 * tau
    return 1.5e-36 * nH * (nH * yH2) * ((T / 1000.0) ** 4) * f_esc


@nb.njit
def lambda_CII_OI(nH, T, yH, yH2, ye, yC, yO, Tcmb, lam_J):
    """Exact 2-level [C II] 158um and 3-level [O I] 63/145um cooling with CMB pumping & escape prob."""
    L_CII = 0.0
    if yC > 0.0 and T > Tcmb:
        T10 = 91.21
        A10 = 2.29e-6
        g1_g0 = 2.0
        C10 = nH * (yH * 7.6e-10 * (T / 100.0) ** 0.14
                    + yH2 * 4.7e-10 * (T / 100.0) ** 0.12
                    + ye * 2.8e-7 * (T / 100.0) ** (-0.5))
        C01 = C10 * g1_g0 * np.exp(-T10 / T)
        n_cmb = 1.0 / (np.exp(T10 / Tcmb) - 1.0)
        beta = 1.0
        nu0 = KB * T10 / H_PLANCK
        v_th = np.sqrt(2.0 * KB * T / (12.0 * MP))
        pref_tau = (A10 * (C_LIGHT ** 3) / (8.0 * np.pi * (nu0 ** 3) * v_th)) * (nH * yC * lam_J)
        f0, f1 = 1.0, 0.0
        for _ in range(3):
            R10 = beta * A10 * (1.0 + n_cmb) + C10
            R01 = beta * A10 * g1_g0 * n_cmb + C01
            f1 = R01 / (R10 + R01)
            f0 = 1.0 - f1
            pop_d = f0 * g1_g0 - f1
            tau = pref_tau * (pop_d if pop_d > 0.0 else 0.0)
            beta = (1.0 - np.exp(-tau)) / tau if tau > 1e-4 else 1.0 - 0.5 * tau
        net = f1 * (1.0 + n_cmb) - f0 * g1_g0 * n_cmb
        L_CII = nH * yC * beta * A10 * KB * T10 * (net if net > 0.0 else 0.0)

    L_OI = 0.0
    if yO > 0.0 and T > Tcmb:
        E1, E2 = 227.71, 326.57
        g0, g1, g2 = 5.0, 3.0, 1.0
        A10, A21, A20 = 8.91e-5, 1.75e-5, 1.34e-10
        eff_n = nH * (yH + 0.5 * yH2)
        C10 = eff_n * 9.2e-11 * (T / 100.0) ** 0.67
        C01 = C10 * (g1 / g0) * np.exp(-E1 / T)
        C20 = eff_n * 4.3e-11 * (T / 100.0) ** 0.80
        C02 = C20 * (g2 / g0) * np.exp(-E2 / T)
        C21 = eff_n * 1.1e-10 * (T / 100.0) ** 0.44
        C12 = C21 * (g2 / g1) * np.exp(-(E2 - E1) / T)
        n10 = 1.0 / (np.exp(E1 / Tcmb) - 1.0)
        n21 = 1.0 / (np.exp((E2 - E1) / Tcmb) - 1.0)
        n20 = 1.0 / (np.exp(E2 / Tcmb) - 1.0)
        b10, b21 = 1.0, 1.0
        v_th = np.sqrt(2.0 * KB * T / (16.0 * MP))
        nu10 = KB * E1 / H_PLANCK
        nu21 = KB * (E2 - E1) / H_PLANCK
        pref10 = (A10 * (C_LIGHT ** 3) / (8.0 * np.pi * (nu10 ** 3) * v_th)) * (nH * yO * lam_J)
        pref21 = (A21 * (C_LIGHT ** 3) / (8.0 * np.pi * (nu21 ** 3) * v_th)) * (nH * yO * lam_J)
        f0, f1, f2 = 1.0, 0.0, 0.0
        for _ in range(3):
            R10 = b10 * A10 * (1.0 + n10) + C10
            R01 = b10 * A10 * (g1 / g0) * n10 + C01
            R21 = b21 * A21 * (1.0 + n21) + C21
            R12 = b21 * A21 * (g2 / g1) * n21 + C12
            R20 = A20 * (1.0 + n20) + C20
            R02 = A20 * (g2 / g0) * n20 + C02
            d11 = -(R10 + R12)
            d22 = -(R20 + R21)
            det = d11 * d22 - R21 * R12
            r1 = (-R01 * d22 + R21 * R02) / det
            r2 = (-d11 * R02 + R12 * R01) / det
            f0 = 1.0 / (1.0 + r1 + r2)
            f1 = r1 * f0
            f2 = r2 * f0
            p10 = f0 * (g1 / g0) - f1
            p21 = f1 * (g2 / g1) - f2
            tau10 = pref10 * (p10 if p10 > 0.0 else 0.0)
            tau21 = pref21 * (p21 if p21 > 0.0 else 0.0)
            b10 = (1.0 - np.exp(-tau10)) / tau10 if tau10 > 1e-4 else 1.0 - 0.5 * tau10
            b21 = (1.0 - np.exp(-tau21)) / tau21 if tau21 > 1e-4 else 1.0 - 0.5 * tau21
        net10 = f1 * (1.0 + n10) - f0 * (g1 / g0) * n10
        net21 = f2 * (1.0 + n21) - f1 * (g2 / g1) * n21
        L_OI = nH * yO * (
            b10 * A10 * KB * E1 * (net10 if net10 > 0.0 else 0.0)
            + b21 * A21 * KB * (E2 - E1) * (net21 if net21 > 0.0 else 0.0)
        )
    return L_CII + L_OI, L_CII, L_OI


@nb.njit
def solve_dust_cooling(nH, T, yH, yH2, D_ratio, Tcmb, lam_J, S_gr,
                       kappa_fac=1.0, facc_override=-1.0, td_zero=False):
    """
    Exact dust radiative-collisional balance via safeguarded Newton-Raphson;
    sublimation at Td >= 1500 K.
    Uses per-gram-of-DUST Planck-mean opacity kappa_P^dust(Td) = kappa_fac * 400*(Td/100)^2/(1+(Td/180)^2)
    [cm^2/g_dust] and Hollenbach & McKee (1989 Eq. 2.15) accommodation factor f_acc = 1 - 0.8*exp(-75/T).
    """
    if D_ratio <= 0.0 or T <= Tcmb:
        return 0.0, Tcmb
    rho = MU_H * MP * nH
    vH = np.sqrt(8.0 * KB * T / (np.pi * MP))
    f_acc = facc_override if facc_override > 0.0 else (1.0 - 0.8 * np.exp(-75.0 / T))
    spec_fac = yH + yH2 / np.sqrt(2.0) + Y_HE / 2.0
    C_gd = nH * spec_fac * (D_ratio * rho * S_gr) * vH * f_acc * 2.0 * KB
    if td_zero:
        return C_gd * T, Tcmb
    Dr_rho = D_ratio * rho  # g_dust / cm^3
    pref_rad = 4.0 * SIG_SB * Dr_rho
    Tcmb4 = Tcmb ** 4
    col_d = Dr_rho * lam_J  # g_dust / cm^2

    Tlo = Tcmb
    Thi = T if T < 1500.0 else 1500.0
    if Thi <= Tlo:
        return 0.0, Tcmb

    # Evaluate residual at Thi = min(T, 1500 K)
    u = Thi / 180.0
    denom = 1.0 + u * u
    kp = kappa_fac * 400.0 * ((Thi / 100.0) ** 2) / denom
    tau = kp * col_d
    beta = (1.0 - np.exp(-tau)) / tau if tau > 1e-4 else 1.0 - 0.5 * tau + tau * tau / 6.0
    fhi = pref_rad * kp * beta * (Thi ** 4 - Tcmb4) - C_gd * (T - Thi)
    if fhi <= 0.0:
        if T >= 1500.0:
            # Grain temperature exceeds sublimation temperature (1500 K) -> grains evaporate
            return 0.0, 1500.0
        return C_gd * (T - Thi), Thi

    Td_est = (C_gd * T / (pref_rad * 4.0e-2 * kappa_fac) + Tcmb ** 6) ** (1.0 / 6.0)
    Td = Td_est
    if Td <= Tlo + 1e-6 * (Thi - Tlo):
        Td = Tlo + 1e-6 * (Thi - Tlo)
    elif Td >= Thi - 1e-6 * (Thi - Tlo):
        Td = Thi - 1e-6 * (Thi - Tlo)

    for _ in range(24):
        u = Td / 180.0
        denom = 1.0 + u * u
        kp = kappa_fac * 400.0 * ((Td / 100.0) ** 2) / denom
        dkp = kp * (2.0 / Td - 2.0 * u / (180.0 * denom))
        tau = kp * col_d
        if tau > 1e-4:
            em = np.exp(-tau)
            beta = (1.0 - em) / tau
            dbeta = (em * (1.0 + tau) - 1.0) / (tau * tau)
        else:
            beta = 1.0 - 0.5 * tau + tau * tau / 6.0
            dbeta = -0.5 + tau / 3.0
        Td3 = Td * Td * Td
        Td4_diff = Td3 * Td - Tcmb4
        fv = pref_rad * kp * beta * Td4_diff - C_gd * (T - Td)
        if fv < 0.0:
            Tlo = Td
        else:
            Thi = Td
        if abs(fv) <= 1e-11 * (C_gd * T + 1e-30) or (Thi - Tlo) <= 1e-9 * Td:
            break
        d_kb = dkp * beta + kp * dbeta * dkp * col_d
        dfv = pref_rad * (d_kb * Td4_diff + kp * beta * 4.0 * Td3) + C_gd
        Td_new = Td - fv / dfv if dfv > 0.0 else 0.5 * (Tlo + Thi)
        if Td_new <= Tlo or Td_new >= Thi:
            Td = 0.5 * (Tlo + Thi)
        else:
            Td = Td_new
    diff = T - Td
    return C_gd * (diff if diff > 0.0 else 0.0), Td


@nb.njit
def _onezone_rhs_nb(ln_n, st0, st1, st2, st3, yC, yO, Dr, Tcmb, J21, S_gr, f_ff, k_pd_fac,
                    kappa_fac=1.0, facc_override=-1.0, td_zero=False):
    T_min = Tcmb if Tcmb > 10.0 else 10.0
    s0 = st0
    if s0 < np.log(T_min):
        s0 = np.log(T_min)
    elif s0 > np.log(1e5):
        s0 = np.log(1e5)
    s1 = st1
    if s1 < -45.0:
        s1 = -45.0
    elif s1 > -1e-6:
        s1 = -1e-6
    s2 = st2
    if s2 < -45.0:
        s2 = -45.0
    elif s2 > np.log(0.49999):
        s2 = np.log(0.49999)
    s3 = st3
    if s3 < -45.0:
        s3 = -45.0
    elif s3 > np.log(Y_D_TOT * 0.999):
        s3 = np.log(Y_D_TOT * 0.999)

    T = np.exp(s0)
    ye = np.exp(s1)
    yH2 = np.exp(s2)
    yHD = np.exp(s3)
    yH = 1.0 - 2.0 * yH2 - ye
    if yH < 1e-15:
        yH = 1e-15
    nH = np.exp(ln_n)
    rho = MU_H * MP * nH
    t_ff = np.sqrt(3.0 * np.pi / (32.0 * G_N * rho)) / f_ff
    gam, mu, ntot_r = gamma_ad_and_mu(T, yH2, ye)
    lam_J = np.sqrt(np.pi * KB * T / (G_N * mu * MP * rho))

    L_du, Td = solve_dust_cooling(nH, T, yH, yH2, Dr, Tcmb, lam_J, S_gr, kappa_fac, facc_override, td_zero)

    TeV = T / 11604.5
    k_rec = 2.753e-14 * ((315614.0 / T) ** 1.5) / ((1.0 + (115188.0 / T) ** 0.407) ** 2.242)
    k_ci = 5.85e-11 * np.sqrt(T) * np.exp(-157809.1 / T) / (1.0 + np.sqrt(T / 1e5)) if T > 3000.0 else 0.0
    k_Hm = 1.4e-18 * (T ** 0.928) * np.exp(-T / 16200.0)
    k_pd_Hm = k_pd_fac * J21
    f_Hm = (1.3e-9 * nH * yH) / (1.3e-9 * nH * yH + (7.0e-7 / np.sqrt(T / 100.0)) * nH * ye + k_pd_Hm + 1e-40)
    R_Hm = k_Hm * nH * yH * ye * f_Hm

    k_3b = 5.5e-29 / T
    R_3b = k_3b * (yH + yH2 / 8.0) * (nH * nH) * (yH * yH)

    if Dr > 0.0 and Td < 300.0:
        Td_c = Td if Td > 10.0 else 10.0
        fa_d = 1.0 / (1.0 + 1e4 * np.exp(-600.0 / Td_c))
        k_gr = (3.0e-17 * np.sqrt(T / 100.0) * (Dr / D_SUN) * (S_gr / 6.0e4) * fa_d
                / (1.0 + 0.4 * np.sqrt(T / 100.0 + Td / 100.0) + 0.2 * (T / 100.0) + 0.08 * (T / 100.0) ** 2))
        R_gr = k_gr * nH * yH
    else:
        R_gr = 0.0

    if T > 800.0:
        kdH = 1.067e-10 * (TeV ** 2.012) * np.exp(-4.463 / TeV) / ((1.0 + 0.2472 * TeV) ** 3.512)
        # Exact Saha detailed-balance K_eq = n_H^2 / n_H2 [cm^-3] & Martin+ (1996) log n_cr interpolation
        K_eq = 4.590e22 * np.sqrt(T) * (1.0 - np.exp(-6100.0 / T)) * np.exp(-51960.0 / T)
        kd3 = k_3b * K_eq
        lT4 = np.log10(T / 1e4)
        ncr_d = 10.0 ** (3.0 - 0.416 * lT4 - 0.327 * lT4 * lT4)
        flte = 1.0 / (1.0 + ncr_d / nH)
        k_dis_eff = (kdH ** (1.0 - flte)) * (kd3 ** flte)
        R_dis = k_dis_eff * (yH + 0.125 * yH2) * nH * yH2
    else:
        R_dis = 0.0

    if J21 > 0.0:
        NH2 = 0.5 * nH * yH2 * lam_J  # half-Jeans column (Wolcott-Green+ 2011 / Shang+ 2010)
        x_sh = NH2 / 5.0e14
        b5 = np.sqrt(2.0 * KB * T / (2.0 * MP)) / 1e5
        f_sh = 0.965 / ((1.0 + x_sh / b5) ** 1.1) + (0.035 / np.sqrt(1.0 + x_sh)) * np.exp(-8.5e-4 * np.sqrt(1.0 + x_sh))
        R_LW = 1.38e-12 * J21 * f_sh * yH2
    else:
        R_LW = 0.0

    dye_dt = nH * (k_ci * yH * ye - k_rec * ye * ye)
    dyH2_dt = R_Hm + R_3b + R_gr - R_dis - R_LW
    yDp = (Y_D_TOT - yHD) * (ye / (yH + ye)) * np.exp(-43.0 / T)
    dyHD_dt = nH * (1.6e-9 * yDp * yH2 - 1.6e-9 * np.exp(-464.0 / T) * yHD * ye)

    L_fs, _, _ = lambda_CII_OI(nH, T, yH, yH2, ye, yC, yO, Tcmb, lam_J)
    L_Lya = 7.5e-19 * np.exp(-118348.0 / T) / (1.0 + np.sqrt(T / 1e5)) * nH * yH * nH * ye if T > 3000.0 else 0.0
    L_tot = lambda_H2(nH, T, yH, yH2) + lambda_HD(nH, T, yHD, Tcmb) + lambda_CIE(nH, T, yH2) + L_Lya + L_fs + L_du

    ncr = 1e6 * (T ** (-0.5)) / (1.6 * yH * np.exp(-(400.0 / T) ** 2) + 1.4 * yH2 * np.exp(-12000.0 / (T + 1200.0)) + 1e-10)
    fh = 1.0 / (1.0 + ncr / nH)
    G_ch = nH * (4.48 * EV_ERG) * (R_3b * fh + R_gr * (0.33 + 0.67 * fh) + R_Hm * (0.2 + 0.8 * fh) - R_dis)

    u_th = nH * ntot_r * KB * T / (gam - 1.0)
    dlnT = (gam - 1.0) + (t_ff / u_th) * (G_ch - L_tot) - t_ff * (-dyH2_dt + dye_dt) / ntot_r
    yHD_c = yHD if yHD > 1e-25 else 1e-25
    return dlnT, t_ff * dye_dt / ye, t_ff * dyH2_dt / yH2, t_ff * dyHD_dt / yHD_c


@nb.njit
def _eval_fs_dom_nb(nH, T, ye_arr, yH2, lam_J_arr, yC, yO, Tcmb):
    fs_dom = np.zeros(len(nH), dtype=np.bool_)
    for i in range(len(nH)):
        if nH[i] > 1e7:
            break
        yH_i = 1.0 - 2.0 * yH2[i] - ye_arr[i]
        if yH_i < 1e-15:
            yH_i = 1e-15
        L_fs_i, _, _ = lambda_CII_OI(nH[i], T[i], yH_i, yH2[i], ye_arr[i], yC, yO, Tcmb, lam_J_arr[i])
        L_H2_i = lambda_H2(nH[i], T[i], yH_i, yH2[i])
        fs_dom[i] = L_fs_i >= L_H2_i
    return fs_dom


def run_onezone_collapse(log_CH=-99.0, log_OH=-99.0, D_solar=0.0, z=15.0, J21=0.0,
                         S_gr=2.5e5, f_ff=1.0, rtol=1e-7, n_eval=341, n_max=1e16, k_pd_fac=2.0e-11,
                         kappa_fac=1.0, facc_override=-1.0, td_zero=False):
    """
    Integrate non-equilibrium one-zone gravitational collapse from nH=0.1 to n_max cm^-3.
    log_CH = [C/H] (solar log10 units), log_OH = [O/H], D_solar = D / D_sun.
    k_pd_fac = 2.0e-11 (Pop II starburst T*~2e4 K) or 1.0e-12 (Pop III T*~1e5 K).
    """
    yC = (10.0 ** log_CH) * A_C_SUN if log_CH > -20.0 else 0.0
    yO = (10.0 ** log_OH) * A_O_SUN if log_OH > -20.0 else 0.0
    Dr = D_solar * D_SUN
    Tcmb = 2.725 * (1.0 + z)

    def rhs(ln_n, st):
        return _onezone_rhs_nb(ln_n, st[0], st[1], st[2], st[3], yC, yO, Dr, Tcmb, J21, S_gr, f_ff, k_pd_fac,
                               kappa_fac, facc_override, td_zero)

    T0 = max(Tcmb * 1.05, 200.0)
    ln_n = np.linspace(np.log(0.1), np.log(n_max), n_eval)
    sol = solve_ivp(rhs, (ln_n[0], ln_n[-1]), [np.log(T0), np.log(1e-4), np.log(1e-6), np.log(1e-9)],
                    method="BDF", t_eval=ln_n, rtol=rtol, atol=1e-10)
    nH = np.exp(sol.t)
    T = np.exp(sol.y[0])
    ye_arr = np.exp(sol.y[1])
    yH2 = np.exp(sol.y[2])
    rho = MU_H * MP * nH
    mu = MU_H / (1.0 - yH2 + ye_arr + Y_HE)
    lam_J_arr = np.sqrt(np.pi * KB * T / (G_N * mu * MP * rho))
    MJ = (np.pi / 6.0) * rho * (lam_J_arr ** 3) / MSUN
    gam_eff = 1.0 + np.gradient(np.log(T), sol.t)

    if yC > 0.0 or yO > 0.0:
        fs_dom = _eval_fs_dom_nb(nH, T, ye_arr, yH2, lam_J_arr, yC, yO, Tcmb)
    else:
        fs_dom = np.zeros(len(nH), dtype=bool)
    return nH, T, yH2, MJ, gam_eff, fs_dom


def find_fs_critical_abundance(z, C_over_O_dex=0.0, J21=0.0, gam_crit=0.70, rtol=1e-7, n_eval=181):
    """
    Find exact critical abundance (pure fine-structure, D_solar=0) where metal
    fine-structure cooling dominates over H2 (L_fs >= L_H2) on 0.2 <= nH <= 1e7 cm^-3,
    drives a fragmentation cooling phase min(gamma_eff) <= gam_crit, AND cools the cloud
    into the cold molecular/metal-line branch (T_min < 1000 K, ruling out spurious triggers
    on the 8000 K atomic-cooling plateau at J21 > J_crit).
    """
    def eval_fs(logA):
        if C_over_O_dex > 50:
            lC, lO = logA, -99.0
        elif C_over_O_dex < -50:
            lC, lO = -99.0, logA
        else:
            lC, lO = logA, logA - C_over_O_dex
        nH, T, _, MJ, ge, fs_dom = run_onezone_collapse(
            lC, lO, D_solar=0.0, z=z, J21=J21, rtol=rtol, n_eval=n_eval, n_max=1e8
        )
        m = (nH >= 0.2) & (nH <= 1e7) & fs_dom
        m_all = (nH >= 1e2) & (nH <= 1e7)
        i_min = int(np.argmin(T[m_all]))
        T_min = float(T[m_all][i_min])
        if not np.any(m) or T_min >= 1000.0:
            return 2.0, T_min, float(MJ[m_all][i_min]), float(nH[m_all][i_min])
        return float(np.min(ge[m])), T_min, float(MJ[m_all][i_min]), float(nH[m_all][i_min])

    lo, hi = -5.5, -2.0
    g_hi, _, _, _ = eval_fs(hi)
    if g_hi > gam_crit:
        hi = -1.2
        g_hi, _, _, _ = eval_fs(hi)
    if g_hi > gam_crit:
        return {"logA_crit": np.nan, "log_CH": np.nan, "log_OH": np.nan, "D_trans_Frebel": np.nan,
                "MJ_kink": np.nan, "T_kink": np.nan, "n_kink": np.nan, "min_gam_fs": g_hi}
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        gm, _, _, _ = eval_fs(mid)
        if gm <= gam_crit:
            hi = mid
        else:
            lo = mid
    # Evaluate final diagnostics at the guaranteed-passing upper bracket hi (within 1.5e-5 dex of midpoint)
    logA_c = hi
    gm, Tk, MJk, nk = eval_fs(logA_c)
    if C_over_O_dex > 50:
        lC, lO = logA_c, -99.0
    elif C_over_O_dex < -50:
        lC, lO = -99.0, logA_c
    else:
        lC, lO = logA_c, logA_c - C_over_O_dex
    D_freb = float(np.log10((10.0 ** lC if lC > -50 else 0.0) + 0.3 * (10.0 ** lO if lO > -50 else 0.0)))
    return {"logA_crit": logA_c, "log_CH": lC, "log_OH": lO, "D_trans_Frebel": D_freb,
            "T_kink": Tk, "MJ_kink": MJk, "n_kink": nk, "min_gam_fs": gm}


def find_dust_critical_D(z, J21=0.0, S_gr=2.5e5, gam_crit=0.80, logZ_gas=-99.0,
                         rtol=1e-7, n_eval=341, n_hi=1e15,
                         kappa_fac=1.0, facc_override=-1.0, td_zero=False, require_rebound=False):
    """
    Find exact critical dust-to-gas ratio D_crit / D_sun (and Sigma_dust,crit = D_crit * S_gr [cm^2/g])
    where high-density dust cooling (1e10 <= nH <= n_hi) yields min(gamma_eff) <= gam_crit,
    T_gas,min < 1500 K (cold molecular/dust-cooled gas), AND M_J <= 1 M_sun.
    When require_rebound=True, additionally enforces the Schneider & Omukai (2010) rebound
    gamma_eff >= 0.97 after the dip within [1e10, n_hi] with M_J <= 1 M_sun at rebound.
    """
    def eval_dust(logD):
        Ds = 10.0 ** logD
        nH, T, _, MJ, ge, _ = run_onezone_collapse(
            logZ_gas, logZ_gas, D_solar=Ds, z=z, J21=J21, S_gr=S_gr, rtol=rtol, n_eval=n_eval, n_max=1e16,
            kappa_fac=kappa_fac, facc_override=facc_override, td_zero=td_zero
        )
        m = (nH >= 1e10) & (nH <= n_hi)
        gm_arr, Tm, MJm, nm = ge[m], T[m], MJ[m], nH[m]
        if require_rebound:
            idip = int(np.argmin(gm_arr))
            reb = np.where((np.arange(len(gm_arr)) > idip) & (gm_arr >= 0.97))[0]
            if gm_arr[idip] <= gam_crit and len(reb) > 0:
                ir = int(reb[0])
                return float(gm_arr[idip]), float(Tm[ir]), float(MJm[ir]), float(nm[ir])
            return 2.0, float(Tm[idip]), float(MJm[idip]), float(nm[idip])
        i_minT = int(np.argmin(Tm))
        return float(np.min(gm_arr)), float(Tm[i_minT]), float(MJm[i_minT]), float(nm[i_minT])

    lo, hi = -8.0, -3.5
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        gm, Tk, MJk, _ = eval_dust(mid)
        if gm <= gam_crit and MJk <= 1.0 and Tk < 1500.0:
            hi = mid
        else:
            lo = mid
    # Evaluate final diagnostics at the guaranteed-passing upper bracket hi (within 1.7e-5 dex of midpoint)
    logD_c = hi
    Ds_c = 10.0 ** logD_c
    nH, T, yH2, MJ, ge, _ = run_onezone_collapse(
        logZ_gas, logZ_gas, D_solar=Ds_c, z=z, J21=J21, S_gr=S_gr, rtol=rtol, n_eval=n_eval, n_max=1e16,
        kappa_fac=kappa_fac, facc_override=facc_override, td_zero=td_zero
    )
    m = (nH >= 1e10) & (nH <= n_hi)
    i_minT = int(np.argmin(T[m]))
    i_dip = int(np.argmin(ge[m]))
    ge_m, n_m = ge[m], nH[m]
    reb_idx = np.where((np.arange(len(ge_m)) > i_dip) & (ge_m >= 1.0))[0]
    n_reb = float(n_m[reb_idx[0]]) if len(reb_idx) > 0 else None
    gm = float(ge_m[i_dip])
    Tk, MJk, nk = float(T[m][i_minT]), float(MJ[m][i_minT]), float(n_m[i_minT])
    n_dip, T_dip, yH2_dip = float(n_m[i_dip]), float(T[m][i_dip]), float(yH2[m][i_dip])
    D_abs = Ds_c * D_SUN
    Tcmb = 2.725 * (1.0 + z)
    rho_dip = MU_H * MP * n_dip
    ye_dip = 1e-14
    yH_dip = max(1e-15, 1.0 - 2.0 * yH2_dip - ye_dip)
    mu_dip = MU_H / (1.0 - yH2_dip + ye_dip + Y_HE)
    lam_J_dip = float(np.sqrt(np.pi * KB * T_dip / (G_N * mu_dip * MP * rho_dip)))
    L_du_dip, Td_dip = solve_dust_cooling(n_dip, T_dip, yH_dip, yH2_dip, D_abs, Tcmb, lam_J_dip, S_gr)
    L_cie_dip = float(lambda_CIE(n_dip, T_dip, yH2_dip))
    u_d = Td_dip / 180.0
    kp_dip = 400.0 * ((Td_dip / 100.0) ** 2) / (1.0 + u_d * u_d)
    tau_d_dip = float(kp_dip * D_abs * rho_dip * lam_J_dip)
    D_s12 = 1.4e-3 / S_gr
    return {
        "log10_D_over_Dsun": logD_c,
        "D_crit": D_abs,
        "Sigma_dust_crit_cm2_g": D_abs * S_gr,
        "D_over_S12_eq17": float(D_abs / D_s12),
        "T_kink": Tk, "MJ_kink": MJk, "n_kink": nk, "min_gam_du": gm,
        "n_dip": n_dip, "n_rebound_ge1": n_reb, "T_dip": T_dip, "Td_dip": float(Td_dip),
        "Td_over_T_dip": float(Td_dip / T_dip), "tau_d_dip": tau_d_dip,
        "Ldu_over_Lcie_dip": float(L_du_dip / max(L_cie_dip, 1e-99)),
    }


def analytic_cmb_wO_diagnostic(nH_ref=1e4, T_ref=150.0, z_list=(0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0)):
    """Exact optically thin [O I]/[C II] cooling efficiency ratio w_O,thin(T, z) at fixed (nH, T) for benchmark vs Frebel+07."""
    res = []
    for zv in z_list:
        Tcmb = 2.725 * (1.0 + zv)
        _, L_C, _ = lambda_CII_OI(nH_ref, T_ref, 1.0, 0.0, 1e-4, A_C_SUN * 1e-4, 0.0, Tcmb, 1e18)
        _, _, L_O = lambda_CII_OI(nH_ref, T_ref, 1.0, 0.0, 1e-4, 0.0, A_O_SUN * 1e-4, Tcmb, 1e18)
        res.append({"z": float(zv), "Tcmb_K": float(Tcmb), "wO_thin": float(L_O / max(L_C, 1e-60))})
    return res


# ===========================================================================
# PART B: FULL BINARY PCH EPS MERGER TREES + CLUSTERED SN BLASTWAVES + AEOS
# ===========================================================================
def E_z(z):
    return np.sqrt(OM_M * (1.0 + z) ** 3 + OM_L)


def H_s(z):
    return H0_S * E_z(z)


def _build_cosmo_tables():
    a_g = np.linspace(1e-4, 1.0, 20001)
    Ea = np.sqrt(OM_M / a_g ** 3 + OM_L)
    integ = 1.0 / (a_g * Ea) ** 3
    da = a_g[1] - a_g[0]
    cum = np.zeros_like(a_g)
    cum[1:] = np.cumsum(0.5 * (integ[:-1] + integ[1:]) * da)
    D_a = Ea * cum
    D_a /= D_a[-1]

    zs = np.linspace(0.0, 45.0, 9001)
    dz = zs[1] - zs[0]
    dt_dz = 1.0 / ((1.0 + zs) * H_s(zs))
    t_lb = np.zeros_like(zs)
    t_lb[1:] = np.cumsum(0.5 * (dt_dz[:-1] + dt_dz[1:]) * dz)
    t_age0, _ = quad(lambda z: 1.0 / ((1.0 + z) * H_s(z)), 0.0, np.inf)
    t_univ_Myr = (t_age0 - t_lb) / MYR_S
    return a_g, D_a, zs, t_univ_Myr


_A_G, _D_G, _Z_T, _T_UNIV_MYR = _build_cosmo_tables()


def D_growth(z):
    return np.interp(1.0 / (1.0 + np.asarray(z, dtype=float)), _A_G, _D_G)


def t_univ_Myr(z):
    return np.interp(z, _Z_T, _T_UNIV_MYR)


def _build_power_spectrum_tables():
    """Eisenstein & Hu (1998) no-wiggle transfer function + top-hat sigma(M) & linear xi_mm(r)."""
    Gamma = OM_M * h_COSMO * np.exp(-OM_B * (1.0 + np.sqrt(2.0 * h_COSMO) / OM_M))
    ks = np.geomspace(1e-4, 1e4, 4000)

    def T_eh(k):
        q = k / Gamma
        L0 = np.log(2.0 * np.e + 1.8 * q)
        C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
        return L0 / (L0 + C0 * q ** 2)

    Pk_unnorm = (ks ** N_S) * (T_eh(ks) ** 2)
    x8 = ks * 8.0
    W8 = 3.0 * (np.sin(x8) - x8 * np.cos(x8)) / (x8 ** 3)
    sig8_sq = np.trapezoid((ks ** 2) * Pk_unnorm * (W8 ** 2) / (2.0 * np.pi ** 2), ks)
    Pk = Pk_unnorm * (SIGMA8 ** 2) / sig8_sq

    Ms = np.geomspace(1e4, 1e14, 400)
    Rs_h = ((3.0 * Ms / (4.0 * np.pi * RHO_M0_MSUN_MPC3)) ** (1.0 / 3.0)) * h_COSMO
    sigs = np.zeros_like(Ms)
    for i, R in enumerate(Rs_h):
        x = ks * R
        W = np.where(x < 1e-3, 1.0 - x ** 2 / 10.0, 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3))
        sigs[i] = np.sqrt(np.trapezoid((ks ** 2) * Pk * (W ** 2) / (2.0 * np.pi ** 2), ks))
    lnM = np.log(Ms)
    lnsig = np.log(sigs)
    dlnsig_dlnM = np.gradient(lnsig, lnM)

    r_com = np.geomspace(1e-3, 20.0, 120)
    xi0 = np.zeros_like(r_com)
    k_mpc = ks * h_COSMO
    Pk_mpc = Pk / (h_COSMO ** 3)
    for i, rv in enumerate(r_com):
        kr = k_mpc * rv
        j0 = np.where(kr < 1e-4, 1.0 - kr ** 2 / 6.0, np.sin(kr) / kr)
        xi0[i] = np.trapezoid((k_mpc ** 2) * Pk_mpc * j0 * np.exp(-(k_mpc / 300.0) ** 2) / (2.0 * np.pi ** 2), k_mpc)
    # Precompute cumulative integral I_xi_cum(r) = int_0^r 4*pi*r'^2 * xi0(r') dr' for O(1) lookup!
    xi0 = np.maximum(xi0, 0.0)
    I_xi_cum = np.zeros_like(r_com)
    integrand_xi = 4.0 * np.pi * (r_com ** 2) * xi0
    I_xi_cum[1:] = np.cumsum(0.5 * (integrand_xi[:-1] + integrand_xi[1:]) * np.diff(r_com))
    return lnM, lnsig, dlnsig_dlnM, r_com, xi0, I_xi_cum


_LNM_TAB, _LNSIG_TAB, _DLNSIG_TAB, _RCOM_XI, _XI0_TAB, _IXI_CUM = _build_power_spectrum_tables()


def sigma_M(M):
    return np.exp(np.interp(np.log(M), _LNM_TAB, _LNSIG_TAB))


def dlnS_dlnM(M):
    return np.interp(np.log(M), _LNM_TAB, _DLNSIG_TAB)


def sheth_tormen_hmf_and_bias(M_arr, z):
    """Sheth & Tormen (2001) comoving dn/d ln M [cMpc^-3] and linear halo bias b(M, z)."""
    sig = sigma_M(M_arr)
    dlns = np.abs(dlnS_dlnM(M_arr))
    dc_z = DELTA_C0 / D_growth(z)
    nu = dc_z / sig
    a_st, p_st, A_st = 0.707, 0.3, 0.3222
    nup = np.sqrt(a_st) * nu
    f_st = A_st * np.sqrt(2.0 / np.pi) * (1.0 + nup ** (-2.0 * p_st)) * nup * np.exp(-0.5 * nup ** 2)
    dn_dlnM = (RHO_M0_MSUN_MPC3 / M_arr) * f_st * dlns
    bias = 1.0 + (a_st * nu ** 2 - 1.0) / DELTA_C0 + (2.0 * p_st / DELTA_C0) / (1.0 + (a_st * nu ** 2) ** p_st)
    return dn_dlnM, bias


def _build_pch_eps_tables(f_res=0.01, G0=0.57, gam1=0.38):
    """Precompute exact Parkinson, Cole & Helly (2008) continuous-time binary EPS tables."""
    lnM_grid = np.linspace(np.log(1e4), np.log(1e12), 160)
    M_grid = np.exp(lnM_grid)
    r_acc0 = np.zeros(len(M_grid))
    lam_sp0 = np.zeros(len(M_grid))
    u_cdf = np.linspace(0.0, 1.0, 65)
    q_inv_tab = np.zeros((len(M_grid), len(u_cdf)))

    q_grid = np.geomspace(f_res, 0.5, 160)
    t_quad = np.linspace(1e-6, 1.0, 120)
    pref = np.sqrt(2.0 / np.pi) * G0

    for i, M1 in enumerate(M_grid):
        s1 = float(sigma_M(M1))
        s_res = float(sigma_M(f_res * M1))
        u_max = min(0.9999, s1 / s_res)
        u_val = u_max * (t_quad ** (1.0 / (1.0 - gam1)))
        integ_acc = float(np.trapezoid((1.0 - u_val ** 2) ** (-1.5), t_quad))
        r_acc0[i] = (pref / s1) * ((u_max ** (1.0 - gam1)) / (1.0 - gam1)) * integ_acc

        M2 = q_grid * M1
        s2 = sigma_M(M2)
        dlns2 = np.abs(dlnS_dlnM(M2))
        dN_dq = (pref * (1.0 / (q_grid ** 2))
                 * ((s2 ** 2) / np.maximum(s2 ** 2 - s1 ** 2, 1e-12) ** 1.5)
                 * dlns2 * ((s2 / s1) ** gam1))
        cdf = np.zeros_like(q_grid)
        cdf[1:] = np.cumsum(0.5 * (dN_dq[:-1] + dN_dq[1:]) * np.diff(q_grid))
        lam_sp0[i] = float(cdf[-1])
        if lam_sp0[i] > 0.0:
            cdf /= lam_sp0[i]
            q_inv_tab[i, :] = np.interp(u_cdf, cdf, q_grid)
        else:
            q_inv_tab[i, :] = f_res
    return lnM_grid, r_acc0, lam_sp0, u_cdf, q_inv_tab


_PCH_LNM, _PCH_RACC0, _PCH_LAM0, _PCH_UCDF, _PCH_QINV = _build_pch_eps_tables()


@nb.njit
def _build_full_pch_trees_nb(M0_arr, w0_arr, dc_grid, M_res,
                             lnM_sig, lnsig_tab, pch_lnM, pch_racc0, pch_lam0, pch_ucdf, pch_qinv, seed):
    """
    Numba-compiled exact continuous-time Parkinson, Cole & Helly (2008) full binary EPS
    merger tree generator. Starts every secondary branch at its exact split barrier w_curr
    so both main AND secondary branches are strictly invariant to output redshift spacing dz.
    """
    np.random.seed(seed)
    Nz = len(dc_grid)
    max_nodes = 400000
    M_hist = np.zeros((max_nodes, Nz), dtype=np.float64)
    w_node = np.zeros(max_nodes, dtype=np.float64)
    merge_k_bwd = np.full(max_nodes, -1, dtype=np.int32)
    parent_id = np.full(max_nodes, -1, dtype=np.int32)
    start_k = np.zeros(max_nodes, dtype=np.int32)
    start_w = np.zeros(max_nodes, dtype=np.float64)
    start_M = np.zeros(max_nodes, dtype=np.float64)

    lnM0_tab = pch_lnM[0]
    dlnM_tab = pch_lnM[1] - pch_lnM[0]
    ntab = len(pch_lnM)
    lnMs0 = lnM_sig[0]
    dlnMs = lnM_sig[1] - lnM_sig[0]
    nsig = len(lnM_sig)
    nu = len(pch_ucdf)

    n_nodes = len(M0_arr)
    for i in range(n_nodes):
        M_hist[i, 0] = M0_arr[i]
        w_node[i] = w0_arr[i]
        start_k[i] = 0
        start_w[i] = dc_grid[0]
        start_M[i] = M0_arr[i]

    head = 0
    while head < n_nodes:
        k0 = start_k[head]
        M_curr = start_M[head]
        w_init = start_w[head]
        for k in range(k0, Nz - 1):
            if M_curr < M_res:
                break
            w_curr = w_init if k == k0 else dc_grid[k]
            w_targ = dc_grid[k + 1]
            while w_curr < w_targ and M_curr >= M_res:
                lnM = np.log(M_curr)
                is_f = (lnM - lnMs0) / dlnMs
                if is_f < 0.0:
                    is_f = 0.0
                if is_f > nsig - 1.0001:
                    is_f = nsig - 1.0001
                is0 = int(is_f)
                s1 = np.exp(lnsig_tab[is0] + (is_f - is0) * (lnsig_tab[is0 + 1] - lnsig_tab[is0]))

                it_f = (lnM - lnM0_tab) / dlnM_tab
                if it_f < 0.0:
                    it_f = 0.0
                if it_f > ntab - 1.0001:
                    it_f = ntab - 1.0001
                it0 = int(it_f)
                fr = it_f - it0
                r_acc0 = pch_racc0[it0] * (1.0 - fr) + pch_racc0[it0 + 1] * fr
                lam0 = pch_lam0[it0] * (1.0 - fr) + pch_lam0[it0 + 1] * fr
                w_fac = (w_curr / s1) ** (-0.01)
                r_acc = r_acc0 * w_fac
                lam_sp = lam0 * w_fac
                dw_max = 0.04 / max(lam_sp, max(r_acc, 1e-4))
                dw = min(w_targ - w_curr, dw_max)
                M_next = M_curr * max(0.5, 1.0 - r_acc * dw)
                if np.random.random() < lam_sp * dw:
                    u_r = np.random.random() * (nu - 1)
                    iu0 = int(u_r)
                    if iu0 >= nu - 1:
                        iu0 = nu - 2
                    fu = u_r - iu0
                    q0 = pch_qinv[it0, iu0] * (1.0 - fu) + pch_qinv[it0, iu0 + 1] * fu
                    q1 = pch_qinv[it0 + 1, iu0] * (1.0 - fu) + pch_qinv[it0 + 1, iu0 + 1] * fu
                    q_sp = q0 * (1.0 - fr) + q1 * fr
                    M_child = q_sp * M_curr
                    M_next = max(0.0, M_next - M_child)
                    if M_child >= M_res and n_nodes < max_nodes:
                        w_node[n_nodes] = w_node[head]
                        parent_id[n_nodes] = head
                        merge_k_bwd[n_nodes] = k
                        start_k[n_nodes] = k
                        start_w[n_nodes] = w_curr + dw
                        start_M[n_nodes] = M_child
                        n_nodes += 1
                M_curr = M_next
                w_curr += dw
            if M_curr >= M_res:
                M_hist[head, k + 1] = M_curr
        head += 1

    # Convert backward k index to forward time index (0 = z_start, Nz-1 = z_end)
    merge_k_fwd = np.full(n_nodes, -1, dtype=np.int32)
    for i in range(n_nodes):
        if merge_k_bwd[i] >= 0:
            merge_k_fwd[i] = (Nz - 1) - merge_k_bwd[i]
    return M_hist[:n_nodes, ::-1].copy(), w_node[:n_nodes].copy(), parent_id[:n_nodes].copy(), merge_k_fwd


def generate_cosmological_tree_forest(scale_factor=1.0, z_start=35.0, z_end=5.0, dz=0.25, M_res=2.0e5, seed=42):
    """
    Build a stratified full binary PCH merger-tree forest rooted at z_end=5 spanning
    M0 in [10^6, 10^11.5] M_sun (11 log-spaced bins), weighted by exact Sheth-Tormen HMF at z=5.
    scale_factor controls total tree count (0.5, 1.0, 2.0 for convergence testing).
    """
    logM_edges = np.linspace(6.0, 11.5, 12)  # 11 bins of 0.5 dex
    logM_cent = 0.5 * (logM_edges[:-1] + logM_edges[1:])
    dlnM = (logM_edges[1] - logM_edges[0]) * np.log(10.0)
    M0_bins = 10.0 ** logM_cent
    dn5, _ = sheth_tormen_hmf_and_bias(M0_bins, z_end)
    # Stratified root counts: more roots at low M0, fewer giant trees at high M0 so every mass bin is well-sampled
    base_N = np.array([120, 100, 80, 60, 44, 30, 18, 10, 6, 3, 2], dtype=float)
    N_bins = np.maximum(1, np.round(base_N * scale_factor)).astype(int)

    M0_list, w0_list = [], []
    for m0, dn, nb_i in zip(M0_bins, dn5, N_bins):
        w_tree = dn * dlnM / nb_i
        for _ in range(nb_i):
            M0_list.append(m0)
            w0_list.append(w_tree)

    z_bwd = np.arange(z_end, z_start + 0.5 * dz, dz)
    dc_g = DELTA_C0 / D_growth(z_bwd)
    M_arr, w_arr, parent_id, merge_k = _build_full_pch_trees_nb(
        np.array(M0_list, dtype=np.float64), np.array(w0_list, dtype=np.float64),
        dc_g, M_res, _LNM_TAB, _LNSIG_TAB, _PCH_LNM, _PCH_RACC0, _PCH_LAM0, _PCH_UCDF, _PCH_QINV, int(seed)
    )
    return z_bwd[::-1].copy(), M_arr, w_arr, parent_id, merge_k, int(np.sum(N_bins))


def r_vir_pc(M, z):
    """Physical virial radius [pc] matching Aeos (Mead+ 2025 Eq. 1)."""
    return 526.0 * ((M / 1e6) / (1.0 + z)) ** (1.0 / 3.0)


def M_crit_pop3(z, J21, v_bc=0.8, z_re_mid=8.5, no_reion=False):
    """
    Kulkarni, Visbal & Bryan (2021) critical minihalo mass M_crit(z, J21, v_bc)
    validated in Aeos (Mead+ 2025), capped smoothly at the atomic cooling mass
    M_atom(T_vir=1e4 K) and raised smoothly by reionization photoevaporation
    below z_re_mid (default 8.5, parameterized to test reionization sensitivity).
    """
    M_atom = 3.0e7 * ((1.0 + z) / 11.0) ** (-1.5)
    M_k = 2.0e5 * (1.0 + 1.2 * v_bc ** 2) * (((1.0 + z) / 21.0) ** (-1.5)) * (1.0 + 3.0 * (max(J21, 0.0) ** 0.5))
    M_min = min(M_k, M_atom)
    if (not no_reion) and z < z_re_mid:
        x_re = max(0.0, (z_re_mid - z) / 3.5)
        M_reion = 2.0e8 * (x_re ** 3)
        M_min = max(M_min, M_reion)
    return float(M_min)


def blastwave_stall_radius_pc(E51, M_h, z, f_rad_esc=0.30):
    """
    Radiative Sedov-Taylor -> pressure-driven snowplow blastwave stall radius [physical pc]
    expanding out of a halo of mass M_h into the mildly overdense surrounding IGM (Delta_out ~ 5).
    Also returns Magg+ (2020) / Klessen & Glover (2023 Eq. 25) dilution mass M_dil [M_sun].
    """
    n_igm = 1.9e-7 * ((1.0 + z) ** 3) * 5.0
    rv_pc = r_vir_pc(M_h, z)
    rv_cm = rv_pc * PC_CM
    E_bind_51 = 0.6 * G_N * ((M_h * MSUN) ** 2) * F_BARYON / (rv_cm * 1e51)
    E_esc_51 = max(0.0, f_rad_esc * E51 - E_bind_51)
    if E_esc_51 <= 1e-6:
        R_stall = 0.5 * rv_pc
        escaped = False
    else:
        R_stall = 72.0 * (E_esc_51 ** 0.31) * (n_igm ** (-0.37))
        # Physical Hubble/sound-crossing expansion cap (~150 Myr at 20 km/s)
        R_max_H = 3.0e3 * (16.0 / (1.0 + z))
        R_stall = min(R_stall, R_max_H)
        escaped = R_stall > rv_pc

    M_dil_min = 1.9e4 * (max(E51, 1e-3) ** 0.96)
    M_swept = (4.0 * np.pi / 3.0) * ((R_stall * PC_CM) ** 3) * (MU_H * MP * n_igm) / MSUN
    M_dil = max(M_dil_min, M_swept)
    return float(R_stall), float(M_dil), bool(escaped), float(E_bind_51)


def sample_pop3_sn_properties(rng, imf_mode, M_star_pop3, mono_E51=None, pop3_mass_mode="sampled_stop_after"):
    """
    Stochastically sample Pop III SN energy E51, metal yield M_Z, [C/O], dust depletion f_dep,
    and consistent burst stellar mass accounting.

    pop3_mass_mode controls how sampled stellar mass is reconciled with SFRD_III:
      - "sampled_stop_after"  (default, consistent): draw i.i.d. IMF stars while M_acc < M_target
                              and credit exact M_acc to both SN yields and SFRD_III; for mono_E51,
                              use progenitor-mass-consistent N_sn = max(1, round(M_target / max(60, m_sn)))
                              and credit M_burst = max(M_target, N_sn * m_sn).
      - "sampled_zt_poisson"  (consistent): draw N ~ Poisson(M_target/<m>) | N >= 1 i.i.d. IMF stars
                              and credit exact M_acc to both SN yields and SFRD_III.
      - "sampled_stop_nearest"(consistent, Haas & Anders 2010): draw while M_acc < M_target, keeping
                              at least 1 star and accepting subsequent draws only if closer to M_target,
                              crediting exact M_acc to both SN yields and SFRD_III.
      - "target_legacy"       (legacy comparison): stop-after SN sampling (or fixed 1 SN / 60 M_sun for
                              mono_E51) while crediting nominal M_target to SFRD_III.

    Returns (E_tot, MZ_tot, CO_dex, f_dep, M_star_sfrd, M_acc, m_last, m_max).
    """
    if mono_E51 is not None:
        if mono_E51 <= 0.5:
            yZ, CO_dex, f_dep, m_sn = 0.25, +0.7, 0.08, 25.0
        elif mono_E51 <= 2.0:
            yZ, CO_dex, f_dep, m_sn = 1.5, -0.3, 0.15, 15.0
        elif mono_E51 <= 15.0:
            yZ, CO_dex, f_dep, m_sn = 3.5, -0.4, 0.12, 25.0
        else:
            yZ, CO_dex, f_dep = 60.0 * (mono_E51 / 100.0) ** 0.7, -0.5, 0.20
            m_sn = 140.0 + 120.0 * min(1.0, (mono_E51 - 10.0) / 90.0)
        if pop3_mass_mode == "target_legacy":
            N_sn = max(1, int(np.round(M_star_pop3 / 60.0)))
            M_acc = float(max(M_star_pop3, N_sn * m_sn))
            M_sfrd = float(M_star_pop3)
        else:
            m_per_sn = max(60.0, m_sn)
            N_sn = max(1, int(np.round(M_star_pop3 / m_per_sn)))
            M_acc = float(max(M_star_pop3, N_sn * m_sn))
            M_sfrd = M_acc
        return float(N_sn * mono_E51), float(N_sn * yZ), CO_dex, f_dep, M_sfrd, M_acc, float(m_sn), float(m_sn)

    imf_specs = {
        "Meziani26_alpha1.9_noPISN": (1.9, 1.0, 100.0, False),
        "Aeos20_noPISN":             (2.3, 10.0, 100.0, False),
        "TopHeavy_alpha1.3_PISN":    (1.3, 10.0, 300.0, True),
        "Flat_alpha1.0_PISN":        (1.0, 10.0, 300.0, True),
    }
    alpha, m_lo, m_hi, allow_pisn = imf_specs[imf_mode]
    if abs(alpha - 1.0) < 1e-6:
        m_mean = (m_hi - m_lo) / np.log(m_hi / m_lo)
    else:
        p1, p2 = 1.0 - alpha, 2.0 - alpha
        m_mean = ((m_hi ** p2 - m_lo ** p2) / p2) / ((m_hi ** p1 - m_lo ** p1) / p1)

    E_tot, MZ_tot, MC_tot, MO_tot, Mdust_tot, M_acc, m_last, m_max = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0

    def _draw_one_star():
        u = rng.random()
        if abs(alpha - 1.0) < 1e-6:
            return m_lo * (m_hi / m_lo) ** u
        p = 1.0 - alpha
        return (m_lo ** p + u * (m_hi ** p - m_lo ** p)) ** (1.0 / p)

    def _accumulate_star(m):
        nonlocal E_tot, MZ_tot, MC_tot, MO_tot, Mdust_tot, M_acc, m_last, m_max
        M_acc += m
        m_last = m
        if m > m_max:
            m_max = m
        if 10.0 <= m < 25.0:
            E_tot += 1.0
            yZ = 0.10 * m
            MZ_tot += yZ
            MC_tot += 0.14 * yZ
            MO_tot += 0.55 * yZ
            Mdust_tot += 0.15 * yZ
        elif 25.0 <= m < 40.0:
            if rng.random() < 0.5:
                E_tot += 0.3
                yZ = 0.015 * m
                MZ_tot += yZ
                MC_tot += 0.55 * yZ
                MO_tot += 0.20 * yZ
                Mdust_tot += 0.08 * yZ
            else:
                E_tot += 10.0
                yZ = 0.15 * m
                MZ_tot += yZ
                MC_tot += 0.12 * yZ
                MO_tot += 0.58 * yZ
                Mdust_tot += 0.12 * yZ
        elif allow_pisn and 140.0 <= m <= 260.0:
            E_tot += 10.0 + 90.0 * (m - 140.0) / 120.0
            yZ = 0.45 * m
            MZ_tot += yZ
            MC_tot += 0.08 * yZ
            MO_tot += 0.55 * yZ
            Mdust_tot += 0.20 * yZ

    if pop3_mass_mode in ("sampled_stop_after", "target_legacy"):
        while M_acc < M_star_pop3:
            _accumulate_star(_draw_one_star())
    elif pop3_mass_mode == "sampled_stop_nearest":
        while M_acc < M_star_pop3:
            m = _draw_one_star()
            if M_acc > 0.0 and abs((M_acc + m) - M_star_pop3) >= abs(M_acc - M_star_pop3):
                break
            _accumulate_star(m)
    elif pop3_mass_mode == "sampled_zt_poisson":
        lam = M_star_pop3 / m_mean
        if lam < 20.0:
            p0 = np.exp(-lam)
            u_p = rng.uniform(p0, 1.0)
            k_p, cdf_p, pk = 1, p0, p0
            while True:
                pk *= lam / k_p
                cdf_p += pk
                if u_p <= cdf_p or k_p > 5000:
                    break
                k_p += 1
            N_stars = k_p
        else:
            N_stars = max(1, int(rng.poisson(lam)))
        for _ in range(N_stars):
            _accumulate_star(_draw_one_star())
    else:
        raise ValueError(f"Unknown pop3_mass_mode: {pop3_mass_mode}")

    M_sfrd = float(M_star_pop3) if pop3_mass_mode == "target_legacy" else float(M_acc)
    if MZ_tot <= 0.0:
        return 0.0, 0.0, 0.0, 0.0, M_sfrd, float(M_acc), float(m_last), float(m_max)
    CO_dex = float(np.log10((MC_tot / max(MO_tot, 1e-12)) / (A_C_SUN * 12.0 / (A_O_SUN * 16.0))))
    f_dep = float(Mdust_tot / MZ_tot)
    return float(E_tot), float(MZ_tot), CO_dex, f_dep, M_sfrd, float(M_acc), float(m_last), float(m_max)


def run_cosmological_enrichment(
    forest,
    partA_fits,
    imf_mode="Meziani26_alpha1.9_noPISN",
    mono_E51=None,
    cooling_mode="dust",
    aeos_retention=True,
    include_pop2_winds=True,
    patchy_reion=False,
    z_re_mid=8.5,
    patchy_range=(5.3, 9.5),
    no_reion=False,
    self_gas_mode="Mret",
    rec_gate_frac=0.5,
    f_ret_aeos=1.0,
    pop3_mass_mode="sampled_stop_after",
    seed=42,
    eps_pop3=1.0e-3,
    eps_pop2=0.02,
):
    """
    Evolve a full binary PCH cosmological merger-tree forest forward from z_start to z_end
    with self-consistent LW background J21(z), radiative SN blastwaves, Aeos two-threshold
    metal retention, progenitor-merger metal inheritance, clustered external bubble
    intersection (Pop III SNe + incremental Pop II winds), and Part A cooling thresholds.

    self_gas_mode controls the self-enrichment dilution gas mass M_gas_self:
      - "Mret":        max(0.25 * M_dil, f_b * max(M_h, M_ret,met))   [fiducial]
      - "Mrec_actual": max(0.25 * M_dil, f_b * max(M_h, M_rec))       [evaluated at actual recovery halo mass]
      - "0.5Mret":     max(0.25 * M_dil, f_b * max(M_h, 0.5*M_ret,met)) [min permitted recovery mass]
      - "Mh_SN":       max(0.25 * M_dil, f_b * M_h)                   [SN-epoch host halo mass]
      - "Mdil_full":   max(M_dil, f_b * M_h)                          [full snowplow dilution mass]

    pop3_mass_mode controls Pop III stellar-mass reconciliation between SN yields and SFRD_III:
      - "sampled_stop_after"   [default, consistent]: credit actual sampled mass M_acc to SFRD_III
      - "sampled_zt_poisson"   [consistent]: zero-truncated Poisson N>=1 draw, credit actual M_acc
      - "sampled_stop_nearest" [consistent]: Haas & Anders (2010) stop-nearest, credit actual M_acc
      - "target_legacy"        [legacy check]: credit nominal M_target while using stop-after SN draws
    """
    z_fwd, M_arr, w_arr, parent_id, merge_k, n_roots = forest
    rng = np.random.default_rng(seed)
    N_tot, Nz = M_arr.shape
    t_grid = t_univ_Myr(z_fwd)

    # Patchy reionization: use an isolated RNG stream so high-z SN draws (z > max(patchy_range)) are bit-for-bit identical!
    z_re_node = np.full(N_tot, z_re_mid)
    if patchy_reion:
        rng_re = np.random.default_rng(seed + 99991)
        z_re_root = rng_re.uniform(patchy_range[0], patchy_range[1], size=n_roots)
        z_re_node[:n_roots] = z_re_root
        for i in range(n_roots, N_tot):
            z_re_node[i] = z_re_node[parent_id[i]]

    # Pre-group merger events by forward step k for O(1) lookup per step
    mergers_at_k = [[] for _ in range(Nz)]
    for c_id in range(N_tot):
        mk = int(merge_k[c_id])
        if 0 <= mk < Nz and parent_id[c_id] >= 0:
            mergers_at_k[mk].append(c_id)

    # status: 0=pristine, 1=SN_recovering, 2=pop2_self_direct, 3=pop2_external, 4=BH_recovering, 5=pop2_merger
    status = np.zeros(N_tot, dtype=np.int8)
    merged_away = np.zeros(N_tot, dtype=bool)
    t_recover_ready = np.full(N_tot, 1e9)
    Z_halo = np.zeros(N_tot)       # gas metallicity [Z_sun]
    D_halo = np.zeros(N_tot)       # dust-to-gas [D_sun]
    CO_halo = np.zeros(N_tot)      # [C/O] dex
    M_ret_req = np.zeros(N_tot)
    MZ_saved = np.zeros(N_tot)
    Mdil_saved = np.zeros(N_tot)
    fdep_saved = np.zeros(N_tot)
    scat_saved = np.ones(N_tot)
    Msn_saved = np.zeros(N_tot)
    fret_saved = np.ones(N_tot)
    rec_mass_ratios = []
    E_cum_pop2 = np.zeros(N_tot)   # cumulative Pop II SN energy [10^51 erg]
    V_bub_pop2 = np.zeros(N_tot)   # max comoving Pop II bubble volume already added [cMpc^3]
    Ixi_bub_pop2 = np.zeros(N_tot) # max correlation integral already added

    # Exact Fry (1996) conserved-tracer bias evolution accumulators:
    # b_src(z) = 1 + [b_src(z_src) - 1] * D(z_src) / D(z)
    # => b_targ(z) * b_src(z) * D(z)^2 * I_xi = b_targ(z) * D(z) * [D(z) * I_xi + (b_src(z_src)-1)*D(z_src)*I_xi]
    cum_Q3_unb = 0.0
    cum_Q3_xi = 0.0
    cum_Q3_bm1Dxi = 0.0
    cum_Q2_unb = 0.0
    cum_Q2_xi = 0.0
    cum_Q2_bm1Dxi = 0.0
    Q_unb_z10 = 0.0
    Q_unb_z5 = 0.0
    bub3_Z_sum, bub3_D_sum, bub3_CO_sum, bub3_w_sum = 0.0, 0.0, 0.0, 0.0
    bub2_Z_sum, bub2_D_sum, bub2_w_sum = 0.0, 0.0, 0.0

    J21_hist = np.zeros(Nz)
    sfrd_pop3 = np.zeros(Nz)
    sfrd_pop2 = np.zeros(Nz)
    n_self_direct, n_merger, n_ext_pop3, n_ext_pop2 = 0.0, 0.0, 0.0, 0.0
    n_dust_only_self, n_fs_self = 0.0, 0.0
    n_dust_only_merger, n_fs_merger = 0.0, 0.0
    n_dust_only_ext, n_fs_ext = 0.0, 0.0
    M_trans_list = []
    # Pop III burst mass-accounting diagnostics
    sum_w_Mt_all, sum_w_Ms_all, sum_w_Macc_all = 0.0, 0.0, 0.0
    sum_w_Mt_hi, sum_w_Ms_hi, sum_w_Macc_hi = 0.0, 0.0, 0.0
    sum_w_MZ_all, sum_w_E51_all = 0.0, 0.0
    sum_w_burst_all, sum_w_last_gt_Mt_all = 0.0, 0.0
    sum_w_burst_hi, sum_w_last_gt_Mt_hi = 0.0, 0.0
    max_star_over_Msfrd, max_MZ_over_Msfrd, max_eps3_eff = 0.0, 0.0, 0.0

    z_tab_A = np.array(partA_fits["z_grid"])
    wO_tab_A = np.array(partA_fits["wO_eff"])
    Dfs_tab_A = np.array(partA_fits["Dfs_crit"])
    logD_tab_A = np.array(partA_fits["logD_crit"])
    l1pJ_tab = np.array(partA_fits["log1pJ_grid"])
    dZfs_J_tab = np.array(partA_fits["dlogZfs_J"])
    dD_J_tab = np.array(partA_fits["dlogD_J"])

    def classify_enrichment(Z_s, D_s, CO_dex, z_val, J_val):
        if Z_s <= 0.0 and D_s <= 0.0:
            return 0
        wO_z = float(np.interp(z_val, z_tab_A, wO_tab_A))
        Dfs_crit_z = float(np.interp(z_val, z_tab_A, Dfs_tab_A))
        logD_crit_z = float(np.interp(z_val, z_tab_A, logD_tab_A))
        lJ = np.log10(1.0 + max(J_val, 0.0))
        dZ_fs_J = float(np.interp(lJ, l1pJ_tab, dZfs_J_tab))
        dD_J = float(np.interp(lJ, l1pJ_tab, dD_J_tab))
        rCO = 10.0 ** CO_dex
        norm_Z = (A_C_SUN * 12.0 * rCO + A_O_SUN * 16.0) / (A_C_SUN * 12.0 + A_O_SUN * 16.0)
        OH_lin = Z_s / norm_Z
        CH_lin = rCO * OH_lin
        D_gen = np.log10(max(CH_lin + wO_z * OH_lin, 1e-30))
        passes_fs = D_gen >= (Dfs_crit_z + dZ_fs_J)
        passes_dust = (D_s > 0.0) and (np.log10(D_s) >= (logD_crit_z + dD_J))

        if cooling_mode == "dust":
            if passes_fs:
                return 2
            elif passes_dust:
                return 1
            return 0
        elif cooling_mode == "fine_structure":
            return 2 if passes_fs else 0
        else:
            if Z_s >= 1e-4:
                return 2 if passes_fs else 1
            return 0

    for k in range(Nz - 1):
        z = float(z_fwd[k])
        dt_Myr = float(t_grid[k + 1] - t_grid[k])
        if dt_Myr <= 0.0:
            continue
        Dz = float(D_growth(z))
        if k > 0:
            sfr_eff = 2.5 * sfrd_pop3[k - 1] + sfrd_pop2[k - 1]
            J21 = float(np.clip(1.2 * (((1.0 + z) / 16.0) ** 3) * (sfr_eff / 1e-2), 0.0, 200.0))
        else:
            J21 = 0.0
        J21_hist[k] = J21
        Mc = M_crit_pop3(z, J21, v_bc=0.8, z_re_mid=z_re_mid, no_reion=no_reion)

        M_k = M_arr[:, k]
        M_kp1 = M_arr[:, k + 1]

        # 0. Process progenitor mergers occurring at step k (exact metal inheritance without bypassing Aeos recovery!)
        if mergers_at_k[k]:
            for c_id in mergers_at_k[k]:
                merged_away[c_id] = True
                p_id = int(parent_id[c_id])
                if merged_away[p_id] or M_k[p_id] <= 0.0:
                    continue
                Mc_gas = M_arr[c_id, max(0, k - 1)]
                if Mc_gas <= 0.0:
                    continue
                # Only already-enriched Pop II progenitors (status in 2, 3, 5) carry retained ISM metals;
                # never trigger merger enrichment on a parent using the parent's own un-fallen-back SN metals!
                if status[c_id] in (2, 3, 5) and Z_halo[c_id] > 0.0:
                    Mp_gas = max(M_k[p_id], Mc_gas)
                    f_mix = min(1.0, Mc_gas / Mp_gas)
                    Z_from_c = Z_halo[c_id] * f_mix
                    D_from_c = D_halo[c_id] * f_mix
                    if status[p_id] in (0, 4):
                        # Genuinely pristine parent accreting an enriched Pop II subhalo!
                        Z_halo[p_id] = Z_from_c
                        D_halo[p_id] = D_from_c
                        CO_halo[p_id] = CO_halo[c_id]
                        cc = classify_enrichment(Z_from_c, D_from_c, CO_halo[c_id], z, J21)
                        if cc > 0:
                            status[p_id] = 5  # progenitor-merger enriched Pop II!
                            n_merger += w_arr[p_id]
                            if cc == 1:
                                n_dust_only_merger += w_arr[p_id]
                            else:
                                n_fs_merger += w_arr[p_id]
                            M_trans_list.append((Mp_gas, w_arr[p_id]))
                    elif status[p_id] == 1:
                        # Parent is recovering from its own Pop III SN: mix child metals in,
                        # and only convert immediately via merger if this is a substantial Pop II merger (f_mix>=0.25)
                        Z_halo[p_id] += Z_from_c
                        D_halo[p_id] += D_from_c
                        if f_mix >= 0.25:
                            cc = classify_enrichment(Z_from_c, D_from_c, CO_halo[c_id], z, J21)
                            if cc > 0:
                                status[p_id] = 5
                                n_merger += w_arr[p_id]
                                if cc == 1:
                                    n_dust_only_merger += w_arr[p_id]
                                else:
                                    n_fs_merger += w_arr[p_id]
                                M_trans_list.append((Mp_gas, w_arr[p_id]))
                    else:
                        # Already Pop II: update mass-weighted metallicity
                        Z_halo[p_id] = Z_halo[p_id] * (1.0 - f_mix) + Z_from_c
                        D_halo[p_id] = D_halo[p_id] * (1.0 - f_mix) + D_from_c

        active = (~merged_away) & (M_k >= 2.0e5)
        if not np.any(active):
            continue

        # Linear bias for active halos (computed once per step)
        _, b_k = sheth_tormen_hmf_and_bias(np.maximum(M_k, 2.0e5), z)

        # 1. Check BH recovery (status == 4 -> 0) and SN fallback recovery (status == 1 -> 2 or 0)
        bh_rec = np.where(active & (status == 4) & (t_grid[k] >= t_recover_ready))[0]
        if len(bh_rec) > 0:
            status[bh_rec] = 0

        rec_idx = np.where(active & (status == 1) & (t_grid[k] >= t_recover_ready) & (M_k >= rec_gate_frac * M_ret_req))[0]
        for idx in rec_idx:
            if M_ret_req[idx] > 0.0:
                rec_mass_ratios.append((float(M_k[idx] / M_ret_req[idx]), float(w_arr[idx])))
            if self_gas_mode == "Mrec_actual":
                M_gas_self = max(Mdil_saved[idx] * 0.25, F_BARYON * max(Msn_saved[idx], M_k[idx]))
                Z_add = (fret_saved[idx] * MZ_saved[idx] / (M_gas_self * Z_SUN)) * scat_saved[idx]
                D_add = Z_add * (fdep_saved[idx] / (D_SUN / Z_SUN))
                Z_halo[idx] += Z_add
                D_halo[idx] += D_add
            cc = classify_enrichment(Z_halo[idx], D_halo[idx], CO_halo[idx], z, J21)
            if cc > 0:
                status[idx] = 2  # direct self-enriched Pop II!
                n_self_direct += w_arr[idx]
                if cc == 1:
                    n_dust_only_self += w_arr[idx]
                else:
                    n_fs_self += w_arr[idx]
                M_trans_list.append((M_k[idx], w_arr[idx]))
            else:
                status[idx] = 0  # fell below critical threshold -> another Pop III episode

        # 2. Check pristine halos crossing M_crit(z, J21, v_bc) (including patchy local reionization if enabled)
        if patchy_reion and (not no_reion):
            M_atom = 3.0e7 * ((1.0 + z) / 11.0) ** (-1.5)
            M_k_base = min(M_atom, 2.0e5 * (1.0 + 1.2 * 0.64) * (((1.0 + z) / 21.0) ** (-1.5)) * (1.0 + 3.0 * (max(J21, 0.0) ** 0.5)))
            M_re_vec = np.where(z < z_re_node, 2.0e8 * (((z_re_node - z) / 3.5) ** 3), 0.0)
            Mc_vec = np.maximum(M_k_base, M_re_vec)
            pristine_idx = np.where(active & (status == 0) & (M_k >= Mc_vec))[0]
        else:
            pristine_idx = np.where(active & (status == 0) & (M_k >= Mc))[0]
        for idx in pristine_idx:
            Mh = M_k[idx]
            bh = b_k[idx]
            # Exact Fry (1996) conserved-tracer evolved Eulerian bias cross-correlation:
            N_hit3 = cum_Q3_unb + bh * Dz * (Dz * cum_Q3_xi + cum_Q3_bm1Dxi)
            N_hit2 = (cum_Q2_unb + bh * Dz * (Dz * cum_Q2_xi + cum_Q2_bm1Dxi)) if include_pop2_winds else 0.0
            N_hit_tot = max(0.0, N_hit3 + N_hit2)
            P_ext = 1.0 - np.exp(-N_hit_tot)

            if N_hit_tot > 0.0 and rng.random() < P_ext:
                # Choose whether hit came from Pop III SN bubble or Pop II galactic wind bubble
                from_pop3 = (rng.random() < (N_hit3 / N_hit_tot)) and (bub3_w_sum > 0.0)
                if from_pop3:
                    Z_base = bub3_Z_sum / bub3_w_sum
                    D_base = bub3_D_sum / bub3_w_sum
                    CO_base = bub3_CO_sum / bub3_w_sum
                elif bub2_w_sum > 0.0:
                    Z_base = bub2_Z_sum / bub2_w_sum
                    D_base = bub2_D_sum / bub2_w_sum
                    CO_base = -0.2
                else:
                    Z_base, D_base, CO_base = 0.0, 0.0, 0.0

                # External mixing dilution into target halo (0.5 dex scatter; Magg+ 2020/2022)
                ext_dil = 10.0 ** rng.normal(-0.8, 0.5)
                Z_ext = Z_base * ext_dil
                D_ext = D_base * ext_dil
                cc = classify_enrichment(Z_ext, D_ext, CO_base, z, J21)
                if cc > 0:
                    status[idx] = 3  # externally enriched Pop II!
                    Z_halo[idx] = Z_ext
                    D_halo[idx] = D_ext
                    CO_halo[idx] = CO_base
                    if from_pop3:
                        n_ext_pop3 += w_arr[idx]
                    else:
                        n_ext_pop2 += w_arr[idx]
                    if cc == 1:
                        n_dust_only_ext += w_arr[idx]
                    else:
                        n_fs_ext += w_arr[idx]
                    M_trans_list.append((Mh, w_arr[idx]))
                    continue

            # Otherwise forms Pop III star(s)!
            M_star_target = max(10.0, eps_pop3 * F_BARYON * Mh)
            E51, MZ, CO_dex, f_dep, M_star_3, M_acc_3, m_last_3, m_max_3 = sample_pop3_sn_properties(
                rng, imf_mode, M_star_target, mono_E51=mono_E51, pop3_mass_mode=pop3_mass_mode
            )
            sfrd_pop3[k] += w_arr[idx] * M_star_3 / (dt_Myr * 1e6)
            wi = w_arr[idx]
            sum_w_Mt_all += wi * M_star_target
            sum_w_Ms_all += wi * M_star_3
            sum_w_Macc_all += wi * M_acc_3
            sum_w_MZ_all += wi * MZ
            sum_w_E51_all += wi * E51
            sum_w_burst_all += wi
            if m_last_3 > M_star_target:
                sum_w_last_gt_Mt_all += wi
            if z >= 20.0:
                sum_w_Mt_hi += wi * M_star_target
                sum_w_Ms_hi += wi * M_star_3
                sum_w_Macc_hi += wi * M_acc_3
                sum_w_burst_hi += wi
                if m_last_3 > M_star_target:
                    sum_w_last_gt_Mt_hi += wi
            if M_star_3 > 0.0:
                max_star_over_Msfrd = max(max_star_over_Msfrd, m_max_3 / M_star_3)
                max_MZ_over_Msfrd = max(max_MZ_over_Msfrd, MZ / M_star_3)
            max_eps3_eff = max(max_eps3_eff, M_star_3 / (F_BARYON * Mh))

            if MZ <= 0.0 or E51 <= 0.0:
                t_dyn_bh = 15.0 * ((1.0 + z) / 16.0) ** (-1.5)
                status[idx] = 4
                t_recover_ready[idx] = t_grid[k] + t_dyn_bh
                continue

            R_stall_pc, M_dil, escaped, _ = blastwave_stall_radius_pc(E51, Mh, z, f_rad_esc=0.30)
            if aeos_retention:
                M_ret_met = 1.0e7 * (E51 ** 0.6) * (((1.0 + z) / 15.3) ** (-0.6))
            else:
                M_ret_met = 1.0e6 * (E51 ** 0.6) * (((1.0 + z) / 15.3) ** (-0.6))

            scat = 10.0 ** rng.normal(0.0, 0.35)
            f_ret_eff = f_ret_aeos if (aeos_retention and Mh < M_ret_met) else 1.0
            if self_gas_mode == "Mrec_actual":
                MZ_saved[idx] = MZ
                Mdil_saved[idx] = M_dil
                fdep_saved[idx] = f_dep
                scat_saved[idx] = scat
                Msn_saved[idx] = Mh
                fret_saved[idx] = f_ret_eff
                Z_self = 0.0
                D_self = 0.0
            else:
                if self_gas_mode == "Mret":
                    M_gas_self = max(M_dil * 0.25, F_BARYON * max(Mh, M_ret_met))
                elif self_gas_mode == "0.5Mret":
                    M_gas_self = max(M_dil * 0.25, F_BARYON * max(Mh, 0.5 * M_ret_met))
                elif self_gas_mode == "Mh_SN":
                    M_gas_self = max(M_dil * 0.25, F_BARYON * Mh)
                elif self_gas_mode == "Mdil_full":
                    M_gas_self = max(M_dil, F_BARYON * Mh)
                else:
                    raise ValueError(f"Unknown self_gas_mode: {self_gas_mode}")
                Z_self = (f_ret_eff * MZ / (M_gas_self * Z_SUN)) * scat
                D_self = Z_self * (f_dep / (D_SUN / Z_SUN))

            t_dyn = 15.0 * ((1.0 + z) / 16.0) ** (-1.5)
            t_rec = min(120.0, t_dyn * max(1.0, (M_ret_met / Mh) ** 0.5))
            status[idx] = 1
            t_recover_ready[idx] = t_grid[k] + t_rec
            M_ret_req[idx] = M_ret_met
            Z_halo[idx] = Z_self
            D_halo[idx] = D_self
            CO_halo[idx] = CO_dex

            if escaped:
                R_com_Mpc = (R_stall_pc * 1e-6) * (1.0 + z)
                rv_com = (r_vir_pc(Mh, z) * 1e-6) * (1.0 + z)
                V_com = (4.0 * np.pi / 3.0) * (R_com_Mpc ** 3)
                I_xi = max(0.0, float(np.interp(R_com_Mpc, _RCOM_XI, _IXI_CUM) - np.interp(rv_com, _RCOM_XI, _IXI_CUM)))
                cum_Q3_unb += w_arr[idx] * V_com
                cum_Q3_xi += w_arr[idx] * I_xi
                cum_Q3_bm1Dxi += w_arr[idx] * (bh - 1.0) * Dz * I_xi
                Z_bub = MZ / (M_dil * Z_SUN)
                D_bub = Z_bub * (f_dep / (D_SUN / Z_SUN))
                bub3_Z_sum += w_arr[idx] * V_com * Z_bub
                bub3_D_sum += w_arr[idx] * V_com * D_bub
                bub3_CO_sum += w_arr[idx] * V_com * CO_dex
                bub3_w_sum += w_arr[idx] * V_com

        # 3. Ongoing Pop II star formation (status in {2, 3, 5}) & incremental Pop II galactic winds
        pop2_idx = np.where(active & ((status == 2) | (status == 3) | (status == 5)) & (M_kp1 > M_k))[0]
        if len(pop2_idx) > 0:
            f_star = np.minimum(0.10, eps_pop2 * ((M_k[pop2_idx] / 1e8) ** 0.25))
            dM_star2 = f_star * F_BARYON * np.maximum(0.0, M_kp1[pop2_idx] - M_k[pop2_idx])
            sfr_i = w_arr[pop2_idx] * dM_star2 / (dt_Myr * 1e6)
            sfrd_pop2[k] += float(np.sum(sfr_i))
            if include_pop2_winds:
                # 1 CCSN (10^51 erg) per 100 M_sun of Pop II stars; wind mechanical coupling f_rad_esc=0.10
                E_cum_pop2[pop2_idx] += dM_star2 / 100.0
                for j_loc, idx in enumerate(pop2_idx):
                    if E_cum_pop2[idx] < 5.0:
                        continue
                    Mh = M_k[idx]
                    R_st, M_dl, esc2, _ = blastwave_stall_radius_pc(E_cum_pop2[idx], Mh, z, f_rad_esc=0.10)
                    if esc2:
                        R_c = (R_st * 1e-6) * (1.0 + z)
                        rv_c = (r_vir_pc(Mh, z) * 1e-6) * (1.0 + z)
                        V_c = (4.0 * np.pi / 3.0) * (R_c ** 3)
                        if V_c > V_bub_pop2[idx]:
                            dV = V_c - V_bub_pop2[idx]
                            V_bub_pop2[idx] = V_c
                            I_xi = max(0.0, float(np.interp(R_c, _RCOM_XI, _IXI_CUM) - np.interp(rv_c, _RCOM_XI, _IXI_CUM)))
                            dI = max(0.0, I_xi - Ixi_bub_pop2[idx])
                            Ixi_bub_pop2[idx] = max(Ixi_bub_pop2[idx], I_xi)
                            cum_Q2_unb += w_arr[idx] * dV
                            cum_Q2_xi += w_arr[idx] * dI
                            cum_Q2_bm1Dxi += w_arr[idx] * (b_k[idx] - 1.0) * Dz * dI
                            MZ2 = 0.02 * (E_cum_pop2[idx] * 100.0)
                            Z_b2 = min(1.0, MZ2 / (M_dl * Z_SUN))
                            D_b2 = Z_b2 * (0.25 / (D_SUN / Z_SUN))
                            bub2_Z_sum += w_arr[idx] * dV * Z_b2
                            bub2_D_sum += w_arr[idx] * dV * D_b2
                            bub2_w_sum += w_arr[idx] * dV

        if abs(z - 10.0) < 0.51 * abs(z_fwd[k + 1] - z_fwd[k]):
            Q_unb_z10 = float(1.0 - np.exp(-(cum_Q3_unb + cum_Q2_unb)))
        if abs(z - 5.0) < 0.51 * abs(z_fwd[k + 1] - z_fwd[k]):
            Q_unb_z5 = float(1.0 - np.exp(-(cum_Q3_unb + cum_Q2_unb)))

    # Smooth SFRD onto fixed dz_bin=0.5 grid down to z_end + 0.5 for dz-invariant peak & crossover comparison!
    z_end_f = float(z_fwd[-1])
    z_bins = np.arange(34.0, z_end_f, -0.5)
    sfr3_bin = np.zeros(len(z_bins))
    sfr2_bin = np.zeros(len(z_bins))
    for j, zb in enumerate(z_bins):
        msk = (z_fwd >= zb - 0.25) & (z_fwd < zb + 0.25)
        if np.any(msk):
            sfr3_bin[j] = float(np.mean(sfrd_pop3[msk]))
            sfr2_bin[j] = float(np.mean(sfrd_pop2[msk]))

    # Sustained global crossover z_cross: highest z where SFRD_II >= SFRD_III stays true for all lower z!
    z_cross = np.nan
    n_b = len(z_bins)
    for j in range(n_b):
        if sfr2_bin[j] > 1e-6 and np.all(sfr2_bin[j:] >= sfr3_bin[j:]):
            if j > 0 and sfr3_bin[j - 1] > sfr2_bin[j - 1]:
                r0 = np.log10(max(sfr2_bin[j - 1], 1e-20) / max(sfr3_bin[j - 1], 1e-20))
                r1 = np.log10(max(sfr2_bin[j], 1e-20) / max(sfr3_bin[j], 1e-20))
                frac = -r0 / max(r1 - r0, 1e-12)
                z_cross = float(z_bins[j - 1] + frac * (z_bins[j] - z_bins[j - 1]))
            else:
                z_cross = float(z_bins[j])
            break

    i_pk3 = int(np.argmax(sfr3_bin))
    z_pk3 = float(z_bins[i_pk3])
    sfrd3_pk = float(sfr3_bin[i_pk3])
    sfrd3_z6 = float(np.interp(6.0, z_bins[::-1], sfr3_bin[::-1]))
    sfrd2_z6 = float(np.interp(6.0, z_bins[::-1], sfr2_bin[::-1]))
    sfrd3_z5 = float(sfr3_bin[np.argmin(np.abs(z_bins - 5.0))]) if z_bins[-1] <= 5.01 else None
    sfrd3_z4p5 = float(sfr3_bin[np.argmin(np.abs(z_bins - 4.5))]) if z_bins[-1] <= 4.51 else None

    active2_1e6 = np.where(sfr2_bin > 1e-6)[0]
    active2_any = np.where(sfr2_bin > 0.0)[0]
    active3 = np.where(sfr3_bin > 1e-6)[0]
    active3_any = np.where(sfr3_bin > 0.0)[0]
    z_first2_1e6 = float(z_bins[active2_1e6[0]]) if len(active2_1e6) > 0 else np.nan
    z_first2_any = float(z_bins[active2_any[0]]) if len(active2_any) > 0 else np.nan
    z_end3 = float(z_bins[active3[-1]]) if len(active3) > 0 else np.nan
    z_end3_any = float(z_bins[active3_any[-1]]) if len(active3_any) > 0 else np.nan
    hit_boundary = bool((not np.isnan(z_end3)) and abs(z_end3 - float(z_bins[-1])) < 1e-6)
    coex_post_cross = float(t_univ_Myr(z_end3) - t_univ_Myr(z_cross)) if (not np.isnan(z_cross) and not np.isnan(z_end3)) else 0.0
    coex_full_1e6 = float(t_univ_Myr(z_end3) - t_univ_Myr(z_first2_1e6)) if (not np.isnan(z_first2_1e6) and not np.isnan(z_end3)) else 0.0
    coex_full_any = float(t_univ_Myr(z_end3_any) - t_univ_Myr(z_first2_any)) if (not np.isnan(z_first2_any) and not np.isnan(z_end3_any)) else 0.0

    n_ext = n_ext_pop3 + n_ext_pop2
    n_prog = n_self_direct + n_merger
    n_tot_pop2 = n_prog + n_ext
    n_dust_all = n_dust_only_self + n_dust_only_merger + n_dust_only_ext

    if M_trans_list:
        ms = np.array([x[0] for x in M_trans_list])
        ws = np.array([x[1] for x in M_trans_list])
        order = np.argsort(ms)
        cdf = np.cumsum(ws[order]) / np.sum(ws)
        M_trans_med = float(ms[order][np.searchsorted(cdf, 0.5)])
    else:
        M_trans_med = np.nan

    if rec_mass_ratios:
        rr = np.array([x[0] for x in rec_mass_ratios])
        rw = np.array([x[1] for x in rec_mass_ratios])
        o_r = np.argsort(rr)
        cdf_r = np.cumsum(rw[o_r]) / np.sum(rw)
        rec_p10_50_90 = [
            float(rr[o_r][np.searchsorted(cdf_r, 0.1)]),
            float(rr[o_r][np.searchsorted(cdf_r, 0.5)]),
            float(rr[o_r][np.searchsorted(cdf_r, 0.9)]),
        ]
    else:
        rec_p10_50_90 = [np.nan, np.nan, np.nan]

    Q_end_tot = float(1.0 - np.exp(-(cum_Q3_unb + cum_Q2_unb)))
    return {
        "N_branches": int(N_tot),
        "N_roots": int(n_roots),
        "z_end_forest": z_end_f,
        "z_last_bin": float(z_bins[-1]),
        "z_first_pop2_1e6": z_first2_1e6,
        "z_first_pop2_any": z_first2_any,
        "z_cross": z_cross,
        "z_peak_pop3": z_pk3,
        "sfrd3_peak": sfrd3_pk,
        "sfrd3_z6": sfrd3_z6,
        "sfrd3_z5": sfrd3_z5,
        "sfrd3_z4p5": sfrd3_z4p5,
        "sfrd2_z6": sfrd2_z6,
        "z_last_pop3_1e6": z_end3,
        "z_last_pop3_any": z_end3_any,
        "hit_z_end_boundary": hit_boundary,
        "coex_post_cross_Myr": coex_post_cross,
        "coex_full_1e6_Myr": coex_full_1e6,
        "coex_full_any_Myr": coex_full_any,
        "coexistence_Myr": coex_post_cross,
        "f_self_direct": float(n_self_direct / n_tot_pop2) if n_tot_pop2 > 0 else 0.0,
        "f_merger": float(n_merger / n_tot_pop2) if n_tot_pop2 > 0 else 0.0,
        "f_progenitor": float(n_prog / n_tot_pop2) if n_tot_pop2 > 0 else 0.0,
        "f_ext": float(n_ext / n_tot_pop2) if n_tot_pop2 > 0 else 0.0,
        "f_ext_from_pop3": float(n_ext_pop3 / n_tot_pop2) if n_tot_pop2 > 0 else 0.0,
        "f_ext_from_pop2": float(n_ext_pop2 / n_tot_pop2) if n_tot_pop2 > 0 else 0.0,
        "f_dust_only_all": float(n_dust_all / n_tot_pop2) if n_tot_pop2 > 0 else 0.0,
        "f_dust_only_given_self": float(n_dust_only_self / n_self_direct) if n_self_direct > 0 else 0.0,
        "f_dust_only_given_merger": float(n_dust_only_merger / n_merger) if n_merger > 0 else 0.0,
        "f_dust_only_given_ext": float(n_dust_only_ext / n_ext) if n_ext > 0 else 0.0,
        "M_trans_median_Msun": M_trans_med,
        "Mrec_over_Mret_p10_p50_p90": rec_p10_50_90,
        "pop3_mass_mode": pop3_mass_mode,
        "mean_Msfrd_over_Mtarget_all": float(sum_w_Ms_all / sum_w_Mt_all) if sum_w_Mt_all > 0.0 else 1.0,
        "mean_Msfrd_over_Mtarget_zge20": float(sum_w_Ms_hi / sum_w_Mt_hi) if sum_w_Mt_hi > 0.0 else 1.0,
        "mean_Macc_over_Mtarget_all": float(sum_w_Macc_all / sum_w_Mt_all) if sum_w_Mt_all > 0.0 else 1.0,
        "mean_Macc_over_Mtarget_zge20": float(sum_w_Macc_hi / sum_w_Mt_hi) if sum_w_Mt_hi > 0.0 else 1.0,
        "global_Msfrd_over_Macc": float(sum_w_Ms_all / sum_w_Macc_all) if sum_w_Macc_all > 0.0 else 1.0,
        "global_yZ_over_Msfrd": float(sum_w_MZ_all / sum_w_Ms_all) if sum_w_Ms_all > 0.0 else 0.0,
        "global_E51_over_Msfrd": float(sum_w_E51_all / sum_w_Ms_all) if sum_w_Ms_all > 0.0 else 0.0,
        "frac_last_gt_Mtarget_all": float(sum_w_last_gt_Mt_all / sum_w_burst_all) if sum_w_burst_all > 0.0 else 0.0,
        "frac_last_gt_Mtarget_zge20": float(sum_w_last_gt_Mt_hi / sum_w_burst_hi) if sum_w_burst_hi > 0.0 else 0.0,
        "max_star_over_Msfrd": float(max_star_over_Msfrd),
        "max_MZ_over_Msfrd": float(max_MZ_over_Msfrd),
        "max_eps3_eff": float(max_eps3_eff),
        "Q_Z_unbiased_z5": Q_unb_z5 if z_end_f < 4.9 else Q_end_tot,
        "Q_Z_unbiased_zend": Q_end_tot,
        "Q_Z_unbiased_z10": Q_unb_z10,
        "Q_Z3_unbiased_z5": float(1.0 - np.exp(-cum_Q3_unb)),
        "J21_z10": float(np.interp(10.0, z_fwd[::-1], J21_hist[::-1])),
        "J21_z15": float(np.interp(15.0, z_fwd[::-1], J21_hist[::-1])),
        "z_profile": [float(zv) for zv in z_bins[::2]],
        "sfrd_pop3_profile": [float(v) for v in sfr3_bin[::2]],
        "sfrd_pop2_profile": [float(v) for v in sfr2_bin[::2]],
    }


def main():
    t0 = time.time()
    out = {}

    # =========================================================================
    # PART A: ONE-ZONE THERMO-CHEMICAL COOLING & FRAGMENTATION THRESHOLDS
    # =========================================================================
    print("=== PART A: One-Zone Non-Equilibrium Cooling Thresholds ===")
    z_grid_A = [5.0, 10.0, 15.0, 20.0, 25.0, 30.0]

    # A0. Exact analytic Frebel+ (2007) benchmark & CMB-shifted optically thin w_O(T, z)
    wO_bench_100 = analytic_cmb_wO_diagnostic(1e4, 100.0, (0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0))
    wO_bench_150 = analytic_cmb_wO_diagnostic(1e4, 150.0, (0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0))
    print(f"  [Benchmark] Frebel+07 w_O(z=0, T=100K) = {wO_bench_100[0]['wO_thin']:.3f} (published: 0.3); "
          f"at T=150K: z=0->{wO_bench_150[0]['wO_thin']:.3f}, z=20->{wO_bench_150[4]['wO_thin']:.3f}, z=30->{wO_bench_150[6]['wO_thin']:.3f}")

    # A1. Primordial & solar-scaled benchmark trajectories at z=15 (matching Omukai+ 2005 / Klessen & Glover 2023 Fig. 3)
    bench_tracks = {}
    for Zs in [0.0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2]:
        nH, T, yH2, MJ, ge, _ = run_onezone_collapse(
            np.log10(Zs) if Zs > 0 else -99.0, np.log10(Zs) if Zs > 0 else -99.0,
            D_solar=Zs, z=15.0, J21=0.0, S_gr=2.5e5
        )
        m_fs = (nH >= 1e1) & (nH <= 1e7)
        m_du = (nH >= 1e10) & (nH <= 1e15)
        i_fs = int(np.argmin(T[m_fs]))
        i_du = int(np.argmin(T[m_du]))
        bench_tracks[f"Z_{Zs:.0e}"] = {
            "T_fs_min": float(T[m_fs][i_fs]), "n_fs_min": float(nH[m_fs][i_fs]),
            "MJ_fs_min": float(MJ[m_fs][i_fs]), "min_gam_fs": float(np.min(ge[m_fs])),
            "T_du_min": float(T[m_du][i_du]), "n_du_min": float(nH[m_du][i_du]),
            "MJ_du_min": float(MJ[m_du][i_du]), "min_gam_du": float(np.min(ge[m_du])),
            "yH2_at_1e12": float(np.interp(1e12, nH, yH2)),
        }
    print(f"  [Benchmark z=15] Z=0 loiter: T={bench_tracks['Z_0e+00']['T_fs_min']:.1f}K, MJ={bench_tracks['Z_0e+00']['MJ_fs_min']:.0f} Msun | "
          f"Z=1e-5 dust dip: T={bench_tracks['Z_1e-05']['T_du_min']:.1f}K, MJ={bench_tracks['Z_1e-05']['MJ_du_min']:.3f} Msun | "
          f"Z=1e-3 FS dip: T={bench_tracks['Z_1e-03']['T_fs_min']:.1f}K, MJ={bench_tracks['Z_1e-03']['MJ_fs_min']:.0f} Msun")

    # A2. Redshift dependence of Fine-Structure & Dust thresholds (z = 5..30)
    fs_vs_z = []
    dust_vs_z = []
    for zv in z_grid_A:
        rC = find_fs_critical_abundance(zv, C_over_O_dex=+99.0, J21=0.0, gam_crit=0.70)
        rO = find_fs_critical_abundance(zv, C_over_O_dex=-99.0, J21=0.0, gam_crit=0.70)
        rSol = find_fs_critical_abundance(zv, C_over_O_dex=0.0, J21=0.0, gam_crit=0.70)
        rCrich = find_fs_critical_abundance(zv, C_over_O_dex=+1.0, J21=0.0, gam_crit=0.70)
        rOrich = find_fs_critical_abundance(zv, C_over_O_dex=-0.5, J21=0.0, gam_crit=0.70)
        wO_eff = float(10.0 ** (rC["logA_crit"] - rO["logA_crit"]))
        Dfs_crit = float(np.log10(10.0 ** rSol["log_CH"] + wO_eff * 10.0 ** rSol["log_OH"]))
        fs_vs_z.append({
            "z": zv, "Tcmb_K": 2.725 * (1.0 + zv),
            "CH_crit_pureC": rC["logA_crit"], "OH_crit_pureO": rO["logA_crit"],
            "wO_eff_CMB": wO_eff, "Dfs_crit_gen": Dfs_crit,
            "Z_solar_fs_crit": rSol["log_CH"], "D_Frebel_solar": rSol["D_trans_Frebel"],
            "MJ_kink_fs_solar": rSol["MJ_kink"], "T_kink_fs_solar": rSol["T_kink"],
            "CH_crit_Crich_p1": rCrich["log_CH"], "OH_crit_Orich_m05": rOrich["log_OH"],
        })

        dSN = find_dust_critical_D(zv, J21=0.0, S_gr=2.5e5, gam_crit=0.80)
        dMRN = find_dust_critical_D(zv, J21=0.0, S_gr=8.5e4, gam_crit=0.80)
        dust_vs_z.append({
            "z": zv, "Tcmb_K": 2.725 * (1.0 + zv),
            "logD_SN_S2p5e5": dSN["log10_D_over_Dsun"], "Sigma_crit_SN": dSN["Sigma_dust_crit_cm2_g"],
            "MJ_kink_SN": dSN["MJ_kink"], "T_kink_SN": dSN["T_kink"],
            "logD_MRN_S8p5e4": dMRN["log10_D_over_Dsun"], "Sigma_crit_MRN": dMRN["Sigma_dust_crit_cm2_g"],
        })
        print(f"  z={zv:4.1f} (Tcmb={2.725*(1+zv):5.1f}K): [C/H]_c={rC['logA_crit']:.2f}, [O/H]_c={rO['logA_crit']:.2f}, "
              f"w_O={wO_eff:.2f}, D_fs={Dfs_crit:.2f} (MJ_fs={rSol['MJ_kink']:.0f} Msun) | "
              f"log(D/Dsun)_SN={dSN['log10_D_over_Dsun']:.2f} (Sigma={dSN['Sigma_dust_crit_cm2_g']:.2e}, MJ_du={dSN['MJ_kink']:.3f})")

    # A3. Lyman-Werner background J21 sensitivity at z=15 across BOTH H2-cooling & atomic-cooling (J > J_crit) regimes!
    lw_scan = []
    for Jv in [0.0, 0.1, 1.0, 10.0, 100.0, 1000.0, 3000.0]:
        rS_j = find_fs_critical_abundance(15.0, C_over_O_dex=0.0, J21=Jv, gam_crit=0.70)
        dS_j = find_dust_critical_D(15.0, J21=Jv, S_gr=2.5e5, gam_crit=0.80)
        lw_scan.append({
            "J21": Jv, "logZ_fs_solar": rS_j["log_CH"], "T_fs": rS_j["T_kink"], "MJ_fs": rS_j["MJ_kink"],
            "logD_dust_SN": dS_j["log10_D_over_Dsun"], "T_dust": dS_j["T_kink"], "MJ_dust": dS_j["MJ_kink"],
        })
    print("  [LW scan z=15]:", [(x["J21"], round(x["logZ_fs_solar"], 2), round(x["MJ_fs"], 1), round(x["logD_dust_SN"], 2), round(x["MJ_dust"], 3)) for x in lw_scan])

    # A3b. Dust grain specific surface-area S_gr scaling vs upper density window n_hi (z=15, J21=0)
    sgr_vals = [3.0e4, 8.5e4, 1.5e5, 2.5e5, 5.0e5]
    dust_sgr_window_sens = []
    sgr_scan = []
    for n_hi_v in [1e12, 3e12, 1e13, 3e13, 1e14, 1e15]:
        pts_w = []
        for sgr_v in sgr_vals:
            dS_g = find_dust_critical_D(15.0, J21=0.0, S_gr=sgr_v, gam_crit=0.80, n_hi=n_hi_v)
            pts_w.append({
                "S_gr_cm2_g": sgr_v,
                "log10_D_over_Dsun": dS_g["log10_D_over_Dsun"],
                "D_crit": dS_g["D_crit"],
                "Sigma_dust_crit": dS_g["Sigma_dust_crit_cm2_g"],
                "D_over_S12_eq17": dS_g["D_over_S12_eq17"],
                "n_dip": dS_g["n_dip"], "n_rebound_ge1": dS_g["n_rebound_ge1"], "T_dip": dS_g["T_dip"],
                "Td_dip": dS_g["Td_dip"], "Td_over_T_dip": dS_g["Td_over_T_dip"],
                "tau_d_dip": dS_g["tau_d_dip"], "Ldu_over_Lcie_dip": dS_g["Ldu_over_Lcie_dip"],
                "MJ_kink": dS_g["MJ_kink"], "T_kink": dS_g["T_kink"], "n_kink": dS_g["n_kink"],
            })
        p_w = np.polyfit(np.log10(sgr_vals), [x["log10_D_over_Dsun"] for x in pts_w], 1)
        dust_sgr_window_sens.append({
            "n_hi_cm3": float(n_hi_v),
            "slope_dlogD_dlogSgr": float(p_w[0]),
            "points": pts_w,
        })
        if abs(n_hi_v - 1e15) < 1.0:
            sgr_scan = pts_w
            p_sgr = p_w
        print(f"  [Dust S_gr window n_hi={n_hi_v:.0e}]: slope={p_w[0]:.4f}, D(2.5e5)={pts_w[3]['D_crit']:.3e} "
              f"(D/S12={pts_w[3]['D_over_S12_eq17']:.2f}), n_dip(3e4..5e5)={pts_w[0]['n_dip']:.1e}..{pts_w[4]['n_dip']:.1e}")

    # A3c. Thermal balance profile at z=15, S_gr=2.5e5 (comparing Schneider+12a Eq. 17 D=5.6e-9 vs our D_crit=8.49e-9)
    dust_thermal_diag = {}
    for lbl_tb, D_tb in [("S12_eq17_5p6e-9", 5.6e-9), ("our_nhi1e15_crit", sgr_scan[3]["D_crit"])]:
        nH_t, T_t, yH2_t, MJ_t, ge_t, _ = run_onezone_collapse(
            -99.0, -99.0, D_solar=D_tb / D_SUN, z=15.0, J21=0.0, S_gr=2.5e5, n_eval=341, n_max=1e16
        )
        rows_tb = []
        Tcmb_15 = 2.725 * 16.0
        for nt in [1e11, 1e12, 3e12, 1e13, 2e13, 5e13, 1e14, 3e14, 1e15]:
            i = int(np.argmin(np.abs(nH_t - nt)))
            rho_i = MU_H * MP * nH_t[i]
            ye_i = 1e-14
            yH_i = max(1e-15, 1.0 - 2.0 * yH2_t[i] - ye_i)
            gam_i, mu_i, ntot_i = gamma_ad_and_mu(T_t[i], yH2_t[i], ye_i)
            lam_J_i = float(np.sqrt(np.pi * KB * T_t[i] / (G_N * mu_i * MP * rho_i)))
            t_ff_i = float(np.sqrt(3.0 * np.pi / (32.0 * G_N * rho_i)))
            G_comp_i = (gam_i - 1.0) * (nH_t[i] * ntot_i * KB * T_t[i] / (gam_i - 1.0)) / t_ff_i
            L_du_i, Td_i = solve_dust_cooling(nH_t[i], T_t[i], yH_i, yH2_t[i], D_tb, Tcmb_15, lam_J_i, 2.5e5)
            L_cie_i = float(lambda_CIE(nH_t[i], T_t[i], yH2_t[i]))
            R_3b_i = (5.5e-29 / T_t[i]) * (yH_i + yH2_t[i] / 8.0) * (nH_t[i] ** 2) * (yH_i ** 2)
            G_3b_i = nH_t[i] * (4.48 * EV_ERG) * R_3b_i
            rows_tb.append({
                "n_H": float(nH_t[i]), "T_gas": float(T_t[i]), "T_dust": float(Td_i),
                "Td_over_T": float(Td_i / T_t[i]), "gamma_eff": float(ge_t[i]),
                "MJ": float(MJ_t[i]), "yH2": float(yH2_t[i]),
                "Ldu_over_Gcomp": float(L_du_i / G_comp_i),
                "G3b_over_Gcomp": float(G_3b_i / G_comp_i),
                "Lcie_over_Gcomp": float(L_cie_i / G_comp_i),
            })
        dust_thermal_diag[lbl_tb] = rows_tb

    # A3d. Point-1 physical ablation: dip-and-rebound (ge<=0.80 -> >=0.97), kappa_P scaling, f_acc & Td<<T decomposition
    dip_rebound_scan = []
    for n_hi_r in [1e13, 1e14, 1e15]:
        ds_r = [find_dust_critical_D(15.0, J21=0.0, S_gr=sv, gam_crit=0.80, n_hi=n_hi_r, require_rebound=True) for sv in sgr_vals]
        sl_r = float(np.polyfit(np.log10(sgr_vals), [x["log10_D_over_Dsun"] for x in ds_r], 1)[0])
        dip_rebound_scan.append({
            "n_hi_cm3": float(n_hi_r), "slope_dlogD_dlogSgr": sl_r,
            "D_crit_2p5e5": ds_r[3]["D_crit"], "D_over_S12_2p5e5": ds_r[3]["D_over_S12_eq17"],
            "D_crit_5p0e5": ds_r[4]["D_crit"], "D_over_S12_5p0e5": ds_r[4]["D_over_S12_eq17"],
        })
    kfacs = [0.5, 1.0, 2.0, 4.0]
    D_kfac = [find_dust_critical_D(15.0, J21=0.0, S_gr=2.5e5, gam_crit=0.80, n_hi=1e15, kappa_fac=kf)["D_crit"] for kf in kfacs]
    sl_kappa = float(np.polyfit(np.log10(kfacs), np.log10(D_kfac), 1)[0])
    offset_ablation = {}
    for ab_lbl, ab_kw in [
        ("facc_0p35", dict(kappa_fac=1.0, facc_override=0.35, td_zero=False, n_hi=1e15)),
        ("kfac2_facc0p35", dict(kappa_fac=2.0, facc_override=0.35, td_zero=False, n_hi=1e15)),
        ("Td_zero_nhi1e13_facc0p35", dict(kappa_fac=1.0, facc_override=0.35, td_zero=True, n_hi=1e13)),
    ]:
        r25 = find_dust_critical_D(15.0, J21=0.0, S_gr=2.5e5, gam_crit=0.80, **ab_kw)
        r50 = find_dust_critical_D(15.0, J21=0.0, S_gr=5.0e5, gam_crit=0.80, **ab_kw)
        offset_ablation[ab_lbl] = {
            "D_crit_2p5e5": r25["D_crit"], "D_over_S12_2p5e5": r25["D_over_S12_eq17"],
            "D_crit_5p0e5": r50["D_crit"], "D_over_S12_5p0e5": r50["D_over_S12_eq17"],
        }
    dust_physics_ablation = {
        "dip_rebound_ge097_scan": dip_rebound_scan,
        "kappa_P_scaling_S2p5e5": {"k_fac": kfacs, "D_crit": D_kfac, "slope_dlogD_dlogKappa": sl_kappa},
        "S12_offset_decomposition": offset_ablation,
    }
    print(f"  [Dust ablation z=15]: dlogD/dlog(kappa)={sl_kappa:.3f} (analytic -0.500); dip+rebound slopes={[(x['n_hi_cm3'], round(x['slope_dlogD_dlogSgr'],3)) for x in dip_rebound_scan]}")

    # A4. Meziani+ (2026) trace-enriched star diagnostic (Z = 1.8e-5 Z_sun at z=7, 10, 15)
    mez_diag = {}
    for zv in [7.0, 10.0, 15.0]:
        dSN_m = find_dust_critical_D(zv, J21=0.0, S_gr=2.5e5, gam_crit=0.80, logZ_gas=np.log10(1.8e-5))
        dMRN_m = find_dust_critical_D(zv, J21=0.0, S_gr=8.5e4, gam_crit=0.80, logZ_gas=np.log10(1.8e-5))
        f_dep_min_SN = float((10.0 ** dSN_m["log10_D_over_Dsun"]) / 1.8e-5 * (D_SUN / Z_SUN))
        f_dep_min_MRN = float((10.0 ** dMRN_m["log10_D_over_Dsun"]) / 1.8e-5 * (D_SUN / Z_SUN))
        mez_diag[f"z{int(zv)}"] = {
            "logD_crit_SN": dSN_m["log10_D_over_Dsun"], "f_dep_min_SN": f_dep_min_SN,
            "logD_crit_MRN": dMRN_m["log10_D_over_Dsun"], "f_dep_min_MRN": f_dep_min_MRN,
        }
    print("  [Meziani+26 Z=1.8e-5 Zsun min f_dep]:", {k: (round(v["f_dep_min_SN"], 3), round(v["f_dep_min_MRN"], 3)) for k, v in mez_diag.items()})

    gam_sens = {
        "fs_gam060": find_fs_critical_abundance(15.0, 0.0, 0.0, gam_crit=0.60)["log_CH"],
        "fs_gam070": find_fs_critical_abundance(15.0, 0.0, 0.0, gam_crit=0.70)["log_CH"],
        "fs_gam075": find_fs_critical_abundance(15.0, 0.0, 0.0, gam_crit=0.75)["log_CH"],
        "dust_gam075": find_dust_critical_D(15.0, 0.0, 2.5e5, gam_crit=0.75)["log10_D_over_Dsun"],
        "dust_gam080": find_dust_critical_D(15.0, 0.0, 2.5e5, gam_crit=0.80)["log10_D_over_Dsun"],
        "dust_gam085": find_dust_critical_D(15.0, 0.0, 2.5e5, gam_crit=0.85)["log10_D_over_Dsun"],
    }

    partA_fits = {
        "z_grid": [x["z"] for x in fs_vs_z],
        "wO_eff": [x["wO_eff_CMB"] for x in fs_vs_z],
        "Dfs_crit": [x["Dfs_crit_gen"] for x in fs_vs_z],
        "logD_crit": [x["logD_SN_S2p5e5"] for x in dust_vs_z],
        "log1pJ_grid": [float(np.log10(1.0 + x["J21"])) for x in lw_scan],
        "dlogZfs_J": [float(x["logZ_fs_solar"] - lw_scan[0]["logZ_fs_solar"]) for x in lw_scan],
        "dlogD_J": [float(x["logD_dust_SN"] - lw_scan[0]["logD_dust_SN"]) for x in lw_scan],
    }
    out["partA_onezone"] = {
        "frebel07_wO_thin_T100": wO_bench_100,
        "wO_thin_T150": wO_bench_150,
        "benchmark_tracks_z15": bench_tracks,
        "fine_structure_vs_z": fs_vs_z,
        "dust_vs_z": dust_vs_z,
        "dust_sgr_scaling_z15": {"slope_dlogD_dlogSgr": float(p_sgr[0]), "points": sgr_scan},
        "dust_sgr_window_sensitivity_z15": dust_sgr_window_sens,
        "dust_thermal_balance_z15": dust_thermal_diag,
        "dust_physics_ablation_z15": dust_physics_ablation,
        "lw_sensitivity_z15": lw_scan,
        "meziani26_trace_enriched_diagnostic": mez_diag,
        "gamma_crit_sensitivity_z15": gam_sens,
    }

    # =========================================================================
    # PART B: FULL BINARY PCH MERGER-TREE ENRICHMENT & SELF vs EXTERNAL CHANNELS
    # =========================================================================
    print(f"\n=== PART B: Full Binary PCH Merger-Tree Enrichment (Part A took {time.time()-t0:.1f}s) ===")
    tB0 = time.time()
    forest_op = generate_cosmological_tree_forest(scale_factor=1.0, dz=0.25, seed=42)
    z_f, M_f, w_f, _, _, n_roots_op = forest_op
    print(f"  Built operating forest: {n_roots_op} root trees -> {len(w_f)} full binary branches in {time.time()-tB0:.2f}s")

    # B0. Exact Sheth-Tormen HMF validation across z = 5, 10, 15, 20
    hmf_val = []
    for zv in [5.0, 10.0, 15.0, 20.0]:
        k_z = int(np.argmin(np.abs(z_f - zv)))
        for Mth in [1e6, 1e7, 1e8]:
            n_tree = float(np.sum(w_f[M_f[:, k_z] >= Mth]))
            m_int = np.geomspace(Mth, 1e13, 200)
            dn_st, _ = sheth_tormen_hmf_and_bias(m_int, zv)
            n_st = float(np.trapezoid(dn_st, np.log(m_int)))
            hmf_val.append({"z": zv, "M_min": Mth, "n_tree_cMpc3": n_tree, "n_ST_cMpc3": n_st, "ratio": n_tree / max(n_st, 1e-30)})
    print("  [HMF Benchmark M>1e6,1e7]:", [(x["z"], x["M_min"], round(x["ratio"], 2)) for x in hmf_val if x["M_min"] <= 1e7])

    # B1. Mono-energetic SN energy sweep (E51 = 0.3, 1, 3, 10, 30, 70, 100) under Dust vs Fine-Structure thresholds!
    sn_energy_sweep = []
    for E51_v in [0.3, 1.0, 3.0, 10.0, 30.0, 70.0, 100.0]:
        r_du = run_cosmological_enrichment(forest_op, partA_fits, mono_E51=E51_v, cooling_mode="dust", aeos_retention=True, seed=100)
        r_fs = run_cosmological_enrichment(forest_op, partA_fits, mono_E51=E51_v, cooling_mode="fine_structure", aeos_retention=True, seed=100)
        sn_energy_sweep.append({
            "E51": E51_v,
            "dust_z_cross": r_du["z_cross"], "dust_f_self": r_du["f_self_direct"],
            "dust_f_merger": r_du["f_merger"], "dust_f_ext": r_du["f_ext"],
            "dust_f_ext_pop3": r_du["f_ext_from_pop3"], "dust_f_ext_pop2": r_du["f_ext_from_pop2"],
            "dust_f_dust_only": r_du["f_dust_only_all"],
            "dust_f_dust_self": r_du["f_dust_only_given_self"],
            "dust_f_dust_ext": r_du["f_dust_only_given_ext"],
            "dust_coex_Myr": r_du["coexistence_Myr"], "dust_M_trans_med": r_du["M_trans_median_Msun"],
            "dust_mean_Ms_over_Mt_all": r_du["mean_Msfrd_over_Mtarget_all"],
            "dust_mean_Ms_over_Mt_zge20": r_du["mean_Msfrd_over_Mtarget_zge20"],
            "dust_max_MZ_over_Msfrd": r_du["max_MZ_over_Msfrd"],
            "fs_z_cross": r_fs["z_cross"], "fs_f_self": r_fs["f_self_direct"],
            "fs_f_merger": r_fs["f_merger"], "fs_f_ext": r_fs["f_ext"], "fs_coex_Myr": r_fs["coexistence_Myr"],
        })
        print(f"  [SN E51={E51_v:5.1f}] Dust: z_x={r_du['z_cross']:5.2f}, self/mrg/ext={r_du['f_self_direct']:.2f}/{r_du['f_merger']:.2f}/{r_du['f_ext']:.2f} "
              f"(ext3/2={r_du['f_ext_from_pop3']:.2f}/{r_du['f_ext_from_pop2']:.2f}), f_duOnly(all/S/E)={r_du['f_dust_only_all']:.2f}/{r_du['f_dust_only_given_self']:.2f}/{r_du['f_dust_only_given_ext']:.2f} | "
              f"FS: z_x={r_fs['z_cross']:5.2f}, f_ext={r_fs['f_ext']:.2f}")

    # Legacy fixed-rate (1 SN / 60 M_sun) comparison at PISN energies E51=30, 100
    sn_energy_legacy_check = []
    for E51_v in [30.0, 100.0]:
        r_leg = run_cosmological_enrichment(forest_op, partA_fits, mono_E51=E51_v, cooling_mode="dust",
                                            aeos_retention=True, pop3_mass_mode="target_legacy", seed=100)
        sn_energy_legacy_check.append({
            "E51": E51_v, "dust_z_cross": r_leg["z_cross"], "dust_f_self": r_leg["f_self_direct"],
            "dust_f_merger": r_leg["f_merger"], "dust_f_ext": r_leg["f_ext"],
            "dust_f_dust_only": r_leg["f_dust_only_all"], "max_MZ_over_Msfrd": r_leg["max_MZ_over_Msfrd"],
        })

    # B2. IMF comparison (Meziani+ 2026 alpha=1.9 no-PISN vs Aeos20 vs TopHeavy alpha=1.3 PISN vs Flat alpha=1.0 PISN)
    imf_comparison = {}
    for imf_name, eps3 in [
        ("Meziani26_alpha1.9_noPISN", 6.8e-4),
        ("Aeos20_noPISN", 1.0e-3),
        ("TopHeavy_alpha1.3_PISN", 1.0e-3),
        ("Flat_alpha1.0_PISN", 1.0e-3),
    ]:
        r_du_aeos = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="dust", aeos_retention=True, seed=200, eps_pop3=eps3)
        r_fs_aeos = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="fine_structure", aeos_retention=True, seed=200, eps_pop3=eps3)
        r_du_clas = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="dust", aeos_retention=False, seed=200, eps_pop3=eps3)
        r_du_now2 = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="dust", aeos_retention=True, include_pop2_winds=False, seed=200, eps_pop3=eps3)
        r_du_patchy = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="dust", aeos_retention=True, patchy_reion=True, seed=200, eps_pop3=eps3)
        imf_comparison[imf_name] = {
            "dust_AeosRet": r_du_aeos,
            "fineStruct_AeosRet": {k: v for k, v in r_fs_aeos.items() if "profile" not in k},
            "dust_ClassicRet": {k: v for k, v in r_du_clas.items() if "profile" not in k},
            "dust_AeosRet_Pop3BubblesOnly": {k: v for k, v in r_du_now2.items() if "profile" not in k},
            "dust_AeosRet_PatchyReion": {k: v for k, v in r_du_patchy.items() if "profile" not in k},
        }
        print(f"  [IMF {imf_name:25s}] Dust+Aeos: z_x={r_du_aeos['z_cross']:5.2f}, S/M/E={r_du_aeos['f_self_direct']:.2f}/{r_du_aeos['f_merger']:.2f}/{r_du_aeos['f_ext']:.2f}, "
              f"dt_postX={r_du_aeos['coex_post_cross_Myr']:.0f}Myr/dt_full={r_du_aeos['coex_full_1e6_Myr']:.0f}Myr "
              f"(patchy_z5_bound={r_du_patchy['hit_z_end_boundary']}:{r_du_patchy['coex_post_cross_Myr']:.0f}Myr), "
              f"sfr3_pk={r_du_aeos['sfrd3_peak']:.2e}@z={r_du_aeos['z_peak_pop3']:.1f}, f_du(S/E)={r_du_aeos['f_dust_only_given_self']:.2f}/{r_du_aeos['f_dust_only_given_ext']:.2f} | "
              f"FS: z_x={r_fs_aeos['z_cross']:5.2f}, f_ext={r_fs_aeos['f_ext']:.2f} | "
              f"ClassicRet: z_x={r_du_clas['z_cross']:5.2f}, f_ext={r_du_clas['f_ext']:.2f}")

    # B3. Extended z_end=4.0 forest for coexistence timing definition & reionization-prescription sensitivity
    print("\n=== PART B3: Extended z_end=4.0 Coexistence & Reionization Sensitivity ===")
    forest_z4 = generate_cosmological_tree_forest(scale_factor=1.0, z_start=35.0, z_end=4.0, dz=0.25, seed=42)
    z_f4, M_f4, w_f4, _, _, n_roots_z4 = forest_z4
    hmf_val_z4 = []
    for zv in [4.0, 5.0, 10.0, 15.0, 20.0]:
        k_z = int(np.argmin(np.abs(z_f4 - zv)))
        for Mth in [1e6, 1e7, 1e8]:
            n_tree = float(np.sum(w_f4[M_f4[:, k_z] >= Mth]))
            m_int = np.geomspace(Mth, 1e13, 200)
            dn_st, _ = sheth_tormen_hmf_and_bias(m_int, zv)
            n_st = float(np.trapezoid(dn_st, np.log(m_int)))
            hmf_val_z4.append({"z": zv, "M_min": Mth, "n_tree_cMpc3": n_tree, "n_ST_cMpc3": n_st, "ratio": n_tree / max(n_st, 1e-30)})
    print(f"  Built z_end=4.0 forest: {n_roots_z4} roots -> {len(w_f4)} branches | "
          f"HMF(M>1e6,1e7): {[(x['z'], x['M_min'], round(x['ratio'], 2)) for x in hmf_val_z4 if x['M_min'] <= 1e7]}")

    coex_reion_z4 = {}
    reion_specs = [
        ("uniform_zre8.5", dict(cooling_mode="dust", patchy_reion=False, z_re_mid=8.5, no_reion=False)),
        ("uniform_zre7.5", dict(cooling_mode="dust", patchy_reion=False, z_re_mid=7.5, no_reion=False)),
        ("uniform_zre7.0", dict(cooling_mode="dust", patchy_reion=False, z_re_mid=7.0, no_reion=False)),
        ("patchy_U5.3_9.5", dict(cooling_mode="dust", patchy_reion=True, patchy_range=(5.3, 9.5), no_reion=False)),
        ("no_reion", dict(cooling_mode="dust", patchy_reion=False, no_reion=True)),
        ("FS_only_uniform_zre8.5", dict(cooling_mode="fine_structure", patchy_reion=False, z_re_mid=8.5, no_reion=False)),
    ]
    for imf_name, eps3 in [
        ("Meziani26_alpha1.9_noPISN", 6.8e-4),
        ("Aeos20_noPISN", 1.0e-3),
        ("TopHeavy_alpha1.3_PISN", 1.0e-3),
        ("Flat_alpha1.0_PISN", 1.0e-3),
    ]:
        coex_reion_z4[imf_name] = {}
        for r_lbl, r_kw in reion_specs:
            rr = run_cosmological_enrichment(forest_z4, partA_fits, imf_mode=imf_name, aeos_retention=True,
                                             seed=200, eps_pop3=eps3, **r_kw)
            coex_reion_z4[imf_name][r_lbl] = {k: v for k, v in rr.items() if "profile" not in k}
        u85 = coex_reion_z4[imf_name]["uniform_zre8.5"]
        u70 = coex_reion_z4[imf_name]["uniform_zre7.0"]
        pat = coex_reion_z4[imf_name]["patchy_U5.3_9.5"]
        nor = coex_reion_z4[imf_name]["no_reion"]
        print(f"  [z4 {imf_name:25s}] u8.5: {u85['coex_post_cross_Myr']:.0f}/{u85['coex_full_1e6_Myr']:.0f} (zl={u85['z_last_pop3_1e6']}) | "
              f"u7.0: {u70['coex_post_cross_Myr']:.0f}/{u70['coex_full_1e6_Myr']:.0f} (zl={u70['z_last_pop3_1e6']}) | "
              f"patchy: {pat['coex_post_cross_Myr']:.0f}/{pat['coex_full_1e6_Myr']:.0f} (zl={pat['z_last_pop3_1e6']}, bound={pat['hit_z_end_boundary']}) | "
              f"noRe: >={nor['coex_post_cross_Myr']:.0f}/>={nor['coex_full_1e6_Myr']:.0f} (zl={nor['z_last_pop3_1e6']})")

    # B4. Self-enrichment gas-mass (M_gas_self) and metal-retention (f_ret) sensitivity across all 4 IMFs
    print("\n=== PART B4: Self-Enrichment Dilution-Mass Sensitivity (z_end=5.0) ===")
    dilution_sens = {}
    for imf_name, eps3 in [
        ("Meziani26_alpha1.9_noPISN", 6.8e-4),
        ("Aeos20_noPISN", 1.0e-3),
        ("TopHeavy_alpha1.3_PISN", 1.0e-3),
        ("Flat_alpha1.0_PISN", 1.0e-3),
    ]:
        # Reuse already-computed Classic_Mret, Aeos_Mret (Dust & FS) from imf_comparison
        r_clas_mret = imf_comparison[imf_name]["dust_ClassicRet"]
        r_aeos_mret = imf_comparison[imf_name]["dust_AeosRet"]
        r_aeos_mret_fs = imf_comparison[imf_name]["fineStruct_AeosRet"]
        r_clas_mh = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="dust",
                                                aeos_retention=False, self_gas_mode="Mh_SN", seed=200, eps_pop3=eps3)
        r_mrec = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="dust",
                                             aeos_retention=True, self_gas_mode="Mrec_actual", rec_gate_frac=0.5, seed=200, eps_pop3=eps3)
        r_mrec_fs = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="fine_structure",
                                                aeos_retention=True, self_gas_mode="Mrec_actual", rec_gate_frac=0.5, seed=200, eps_pop3=eps3)
        r_half = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="dust",
                                             aeos_retention=True, self_gas_mode="0.5Mret", rec_gate_frac=0.5, seed=200, eps_pop3=eps3)
        r_half_fs = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="fine_structure",
                                                aeos_retention=True, self_gas_mode="0.5Mret", rec_gate_frac=0.5, seed=200, eps_pop3=eps3)
        r_g1 = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="dust",
                                           aeos_retention=True, self_gas_mode="Mrec_actual", rec_gate_frac=1.0, seed=200, eps_pop3=eps3)
        r_g1_fs = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="fine_structure",
                                              aeos_retention=True, self_gas_mode="Mrec_actual", rec_gate_frac=1.0, seed=200, eps_pop3=eps3)
        r_mh = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="dust",
                                           aeos_retention=True, self_gas_mode="Mh_SN", rec_gate_frac=0.5, seed=200, eps_pop3=eps3)
        r_mh_fs = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="fine_structure",
                                              aeos_retention=True, self_gas_mode="Mh_SN", rec_gate_frac=0.5, seed=200, eps_pop3=eps3)
        r_mh_f25 = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="dust",
                                               aeos_retention=True, self_gas_mode="Mh_SN", rec_gate_frac=0.5, f_ret_aeos=0.25, seed=200, eps_pop3=eps3)
        r_mdil = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="dust",
                                             aeos_retention=True, self_gas_mode="Mdil_full", rec_gate_frac=0.5, seed=200, eps_pop3=eps3)

        def _trim(d_in):
            keys = ["z_cross", "f_self_direct", "f_merger", "f_ext", "f_dust_only_all",
                    "f_dust_only_given_self", "f_dust_only_given_ext", "Mrec_over_Mret_p10_p50_p90"]
            return {k: d_in[k] for k in keys}

        dilution_sens[imf_name] = {
            "Classic_Mret": _trim(r_clas_mret),
            "Classic_Mh_SN": _trim(r_clas_mh),
            "Aeos_Mret_fiducial": _trim(r_aeos_mret),
            "Aeos_Mret_fiducial_FS": _trim(r_aeos_mret_fs),
            "Aeos_Mrec_actual_gate0.5": _trim(r_mrec),
            "Aeos_Mrec_actual_gate0.5_FS": _trim(r_mrec_fs),
            "Aeos_0.5Mret_gate0.5": _trim(r_half),
            "Aeos_0.5Mret_gate0.5_FS": _trim(r_half_fs),
            "Aeos_Mrec_actual_gate1.0": _trim(r_g1),
            "Aeos_Mrec_actual_gate1.0_FS": _trim(r_g1_fs),
            "Aeos_Mh_SN_fret1.0": _trim(r_mh),
            "Aeos_Mh_SN_fret1.0_FS": _trim(r_mh_fs),
            "Aeos_Mh_SN_fret0.25": _trim(r_mh_f25),
            "Aeos_Mdil_full": _trim(r_mdil),
        }
        print(f"  [Dil {imf_name:25s}] Clas(Mret/Mh)={r_clas_mret['f_dust_only_all']:.3f}/{r_clas_mh['f_dust_only_all']:.3f} | "
              f"Aeos Mret={r_aeos_mret['f_dust_only_all']:.3f}, Mrec={r_mrec['f_dust_only_all']:.3f}, "
              f"0.5Mret={r_half['f_dust_only_all']:.3f}, g1.0={r_g1['f_dust_only_all']:.3f}, "
              f"Mh(f1/f0.25)={r_mh['f_dust_only_all']:.3f}/{r_mh_f25['f_dust_only_all']:.3f} | "
              f"FS dz(Mret/Mrec/0.5/Mh)={r_aeos_mret['z_cross']-r_aeos_mret_fs['z_cross']:.2f}/"
              f"{r_mrec['z_cross']-r_mrec_fs['z_cross']:.2f}/{r_half['z_cross']-r_half_fs['z_cross']:.2f}/"
              f"{r_mh['z_cross']-r_mh_fs['z_cross']:.2f}")

    # B4b. Mono-energetic SN crossover & Part B dust-threshold offset robustness checks
    sn_dil_check = []
    for E51_v in [1.0, 10.0, 30.0, 70.0, 100.0]:
        row_sd = {"E51": E51_v}
        for mode in ["Mrec_actual", "Mh_SN"]:
            rd = run_cosmological_enrichment(forest_op, partA_fits, mono_E51=E51_v, cooling_mode="dust",
                                             aeos_retention=True, self_gas_mode=mode, seed=100)
            rf = run_cosmological_enrichment(forest_op, partA_fits, mono_E51=E51_v, cooling_mode="fine_structure",
                                             aeos_retention=True, self_gas_mode=mode, seed=100)
            row_sd[mode] = {
                "dust_z_cross": rd["z_cross"], "dust_f_self": rd["f_self_direct"], "dust_f_ext": rd["f_ext"],
                "dust_f_dust_only": rd["f_dust_only_all"], "fs_z_cross": rf["z_cross"], "fs_f_ext": rf["f_ext"],
            }
        sn_dil_check.append(row_sd)

    # B5. Pop III Mass-Accounting & Stochastic Stopping-Rule Sensitivity across all 4 IMFs (including Flat)
    print("\n=== PART B5: Pop III Mass-Accounting & Stopping-Rule Sensitivity (all 4 IMFs) ===")
    mass_acct_sens = {"z_end_5": {}, "z_end_4": {}}
    mass_modes_check = ["sampled_stop_after", "sampled_zt_poisson", "sampled_stop_nearest", "target_legacy"]
    def _trim_mass(d_in):
        keys = [
            "z_first_pop2_1e6", "z_cross", "z_peak_pop3", "sfrd3_peak",
            "f_self_direct", "f_merger", "f_ext", "f_ext_from_pop3", "f_ext_from_pop2",
            "f_dust_only_all", "Q_Z_unbiased_z10", "Q_Z_unbiased_z5",
            "coex_post_cross_Myr", "coex_full_1e6_Myr", "z_last_pop3_1e6",
            "mean_Msfrd_over_Mtarget_all", "mean_Msfrd_over_Mtarget_zge20",
            "mean_Macc_over_Mtarget_all", "mean_Macc_over_Mtarget_zge20",
            "global_Msfrd_over_Macc", "global_yZ_over_Msfrd", "global_E51_over_Msfrd",
            "frac_last_gt_Mtarget_all", "frac_last_gt_Mtarget_zge20",
            "max_star_over_Msfrd", "max_MZ_over_Msfrd", "max_eps3_eff",
        ]
        return {k: d_in[k] for k in keys}

    for imf_name, eps3 in [
        ("Meziani26_alpha1.9_noPISN", 6.8e-4),
        ("Aeos20_noPISN", 1.0e-3),
        ("TopHeavy_alpha1.3_PISN", 1.0e-3),
        ("Flat_alpha1.0_PISN", 1.0e-3),
    ]:
        mass_acct_sens["z_end_5"][imf_name] = {}
        mass_acct_sens["z_end_4"][imf_name] = {}
        for mm in mass_modes_check:
            if mm == "sampled_stop_after":
                rm = imf_comparison[imf_name]["dust_AeosRet"]
                rm4 = coex_reion_z4[imf_name]["uniform_zre8.5"]
            else:
                rm = run_cosmological_enrichment(forest_op, partA_fits, imf_mode=imf_name, cooling_mode="dust",
                                                 aeos_retention=True, pop3_mass_mode=mm, seed=200, eps_pop3=eps3)
                rm4 = run_cosmological_enrichment(forest_z4, partA_fits, imf_mode=imf_name, cooling_mode="dust",
                                                  aeos_retention=True, z_re_mid=8.5, pop3_mass_mode=mm,
                                                  seed=200, eps_pop3=eps3)
            mass_acct_sens["z_end_5"][imf_name][mm] = _trim_mass(rm)
            mass_acct_sens["z_end_4"][imf_name][mm] = _trim_mass(rm4)
        s_a = mass_acct_sens["z_end_5"][imf_name]["sampled_stop_after"]
        s_p = mass_acct_sens["z_end_5"][imf_name]["sampled_zt_poisson"]
        s_n = mass_acct_sens["z_end_5"][imf_name]["sampled_stop_nearest"]
        s_l = mass_acct_sens["z_end_5"][imf_name]["target_legacy"]
        print(f"  [MassAcct {imf_name:25s}] z_x: stop_after={s_a['z_cross']:.2f} (<Ms/Mt>={s_a['mean_Msfrd_over_Mtarget_all']:.2f}/{s_a['mean_Msfrd_over_Mtarget_zge20']:.2f}), "
              f"zt_pois={s_p['z_cross']:.2f}, stop_near={s_n['z_cross']:.2f}, legacy={s_l['z_cross']:.2f} "
              f"| max_m/Ms={s_a['max_star_over_Msfrd']:.2f} vs leg {s_l['max_star_over_Msfrd']:.2f}")

    # B5b. Analytic Wald-identity IMF yield & energy conservation audit (M_target = 50, 100 M_sun; 30k draws each)
    imf_cons_audit = {}
    rng_aud = np.random.default_rng(777)
    imf_aud_specs = {
        "Meziani26_alpha1.9_noPISN": (1.9, 1.0, 100.0, False),
        "Aeos20_noPISN":             (2.3, 10.0, 100.0, False),
        "TopHeavy_alpha1.3_PISN":    (1.3, 10.0, 300.0, True),
        "Flat_alpha1.0_PISN":        (1.0, 10.0, 300.0, True),
    }
    for imf_name, (alpha_a, mlo_a, mhi_a, pisn_a) in imf_aud_specs.items():
        def _yZ_m(m):
            if 10.0 <= m < 25.0: return 0.10 * m
            if 25.0 <= m < 40.0: return 0.5 * (0.015 * m + 0.15 * m)
            if pisn_a and 140.0 <= m <= 260.0: return 0.45 * m
            return 0.0
        def _E51_m(m):
            if 10.0 <= m < 25.0: return 1.0
            if 25.0 <= m < 40.0: return 0.5 * (0.3 + 10.0)
            if pisn_a and 140.0 <= m <= 260.0: return 10.0 + 90.0 * (m - 140.0) / 120.0
            return 0.0
        norm_a, _ = quad(lambda m: m ** (-alpha_a), mlo_a, mhi_a)
        m_mean_a, _ = quad(lambda m: m * (m ** (-alpha_a)) / norm_a, mlo_a, mhi_a)
        segs_a = [(mlo_a, 10.0), (10.0, 25.0), (25.0, 40.0), (40.0, min(140.0, mhi_a)),
                  (min(140.0, mhi_a), min(260.0, mhi_a)), (min(260.0, mhi_a), mhi_a)]
        yZ_mean_a = sum(quad(lambda m: _yZ_m(m) * (m ** (-alpha_a)) / norm_a, a, b)[0] for a, b in segs_a if b > a)
        E_mean_a = sum(quad(lambda m: _E51_m(m) * (m ** (-alpha_a)) / norm_a, a, b)[0] for a, b in segs_a if b > a)
        yZ_per_M_a = float(yZ_mean_a / m_mean_a)
        E_per_M_a = float(E_mean_a / m_mean_a)
        imf_cons_audit[imf_name] = {
            "analytic_m_mean": float(m_mean_a),
            "analytic_yZ_per_Msun": yZ_per_M_a,
            "analytic_E51_per_Msun": E_per_M_a,
            "cosmo_yZ_over_analytic_z5": {
                mm: float(mass_acct_sens["z_end_5"][imf_name][mm]["global_yZ_over_Msfrd"] / yZ_per_M_a)
                for mm in mass_modes_check
            },
            "mc_30k": {},
        }
        for Mt_a in [50.0, 100.0]:
            k_mt = f"Mt_{int(Mt_a)}"
            imf_cons_audit[imf_name]["mc_30k"][k_mt] = {}
            for mm in mass_modes_check:
                tE, tMZ, tMs, tMa = 0.0, 0.0, 0.0, 0.0
                for _ in range(30000):
                    Ea, MZa, _, _, Msa, Maa, _, _ = sample_pop3_sn_properties(rng_aud, imf_name, Mt_a, pop3_mass_mode=mm)
                    tE += Ea; tMZ += MZa; tMs += Msa; tMa += Maa
                imf_cons_audit[imf_name]["mc_30k"][k_mt][mm] = {
                    "Msfrd_over_Macc": float(tMs / tMa),
                    "yZ_per_Msfrd_over_analytic": float((tMZ / tMs) / yZ_per_M_a),
                    "E51_per_Msfrd_over_analytic": float((tE / tMs) / E_per_M_a),
                }
    mass_acct_sens["imf_conservation_audit"] = imf_cons_audit

    dust_offset_check = {}
    for shift_lbl, d_shift in [("S12_eq17_m0p181dex", -0.181), ("nhi_1e13_p0p124dex", +0.124)]:
        pA_sh = dict(partA_fits)
        pA_sh["logD_crit"] = [x + d_shift for x in partA_fits["logD_crit"]]
        dust_offset_check[shift_lbl] = {}
        for imf_name, eps3 in [("Meziani26_alpha1.9_noPISN", 6.8e-4), ("TopHeavy_alpha1.3_PISN", 1.0e-3)]:
            r_sh = run_cosmological_enrichment(forest_op, pA_sh, imf_mode=imf_name, cooling_mode="dust",
                                               aeos_retention=True, seed=200, eps_pop3=eps3)
            dust_offset_check[shift_lbl][imf_name] = {
                "z_cross": r_sh["z_cross"], "f_self_direct": r_sh["f_self_direct"],
                "f_ext": r_sh["f_ext"], "f_dust_only_all": r_sh["f_dust_only_all"],
            }

    out["partB_enrichment"] = {
        "hmf_validation": hmf_val,
        "hmf_validation_z4": hmf_val_z4,
        "sn_energy_sweep": sn_energy_sweep,
        "sn_energy_legacy_check": sn_energy_legacy_check,
        "sn_energy_dilution_check": sn_dil_check,
        "dust_threshold_offset_check": dust_offset_check,
        "imf_comparison": imf_comparison,
        "coexistence_reionization_z4": coex_reion_z4,
        "self_enrichment_dilution_sensitivity": dilution_sens,
        "pop3_mass_accounting_sensitivity": mass_acct_sens,
    }

    # =========================================================================
    # PART C: FULL CONVERGENCE SUITE (+1 STEP BEYOND OPERATING RESOLUTION!)
    # =========================================================================
    print("\n=== PART C: Convergence Verification (+1 Step Beyond) ===")
    conv = {}

    # C1. One-zone BDF ODE tolerance convergence (operating rtol=1e-7; test 1e-5, 1e-6, 1e-7, 1e-8, 1e-9)
    conv["onezone_rtol"] = []
    for rt in [1e-5, 1e-6, 1e-7, 1e-8, 1e-9]:
        r_fs_c = find_fs_critical_abundance(20.0, 0.0, 0.0, gam_crit=0.70, rtol=rt, n_eval=181)
        r_du_c = find_dust_critical_D(20.0, 0.0, 2.5e5, gam_crit=0.80, rtol=rt, n_eval=341)
        conv["onezone_rtol"].append({
            "rtol": rt, "logZ_fs_z20": r_fs_c["log_CH"], "logD_du_z20": r_du_c["log10_D_over_Dsun"],
            "T_kink_du": r_du_c["T_kink"],
        })

    # C2. One-zone density grid n_eval convergence (operating 181 FS / 341 Dust; test 0.5x, 1x, 2x)
    conv["onezone_ngrid"] = []
    for ne_fs, ne_du in [(91, 171), (181, 341), (361, 681)]:
        r_fs_c = find_fs_critical_abundance(15.0, 0.0, 0.0, gam_crit=0.70, rtol=1e-7, n_eval=ne_fs)
        r_du_c = find_dust_critical_D(15.0, 0.0, 2.5e5, gam_crit=0.80, rtol=1e-7, n_eval=ne_du)
        conv["onezone_ngrid"].append({
            "n_eval_fs": ne_fs, "n_eval_du": ne_du,
            "logZ_fs_z15": r_fs_c["log_CH"], "logD_du_z15": r_du_c["log10_D_over_Dsun"],
        })

    # C3. Full Binary PCH Forest Size Convergence (operating scale=1.0; test 0.25, 0.5, 1.0, 2.0)
    conv["eps_forest_scale"] = []
    for sc in [0.25, 0.5, 1.0, 2.0]:
        fr_c = generate_cosmological_tree_forest(scale_factor=sc, dz=0.25, seed=300)
        rc = run_cosmological_enrichment(fr_c, partA_fits, imf_mode="TopHeavy_alpha1.3_PISN",
                                         cooling_mode="dust", aeos_retention=True, seed=300)
        conv["eps_forest_scale"].append({
            "scale": sc, "N_roots": rc["N_roots"], "N_branches": rc["N_branches"],
            "z_cross": rc["z_cross"], "f_ext": rc["f_ext"], "f_self_direct": rc["f_self_direct"],
            "f_merger": rc["f_merger"], "f_dust_only_all": rc["f_dust_only_all"], "sfrd3_peak": rc["sfrd3_peak"],
        })

    # C4. Redshift Timestep dz Convergence (operating dz=0.25; test 0.50, 0.25, 0.125)
    conv["eps_dz"] = []
    for dz_c in [0.50, 0.25, 0.125]:
        fr_c = generate_cosmological_tree_forest(scale_factor=1.0, dz=dz_c, seed=300)
        rc = run_cosmological_enrichment(fr_c, partA_fits, imf_mode="TopHeavy_alpha1.3_PISN",
                                         cooling_mode="dust", aeos_retention=True, seed=300)
        conv["eps_dz"].append({
            "dz": dz_c, "N_branches": rc["N_branches"], "z_cross": rc["z_cross"],
            "f_ext": rc["f_ext"], "f_self_direct": rc["f_self_direct"], "f_dust_only_all": rc["f_dust_only_all"],
        })

    # C5. Multi-seed Monte Carlo variance check (5 independent forests+seeds at operating scale=1.0)
    # Checks 5-seed MC stability of baseline, Point 3 dilution closures (TopHeavy), AND all 4 IMFs x 4 mass-accounting modes!
    mc5_seeds = [101, 202, 303, 404, 505]
    mc5_forests = [(s, generate_cosmological_tree_forest(scale_factor=1.0, dz=0.25, seed=s)) for s in mc5_seeds]
    seed_fext, seed_zx, seed_fdu, seed_pk, seed_q10 = [], [], [], [], []
    seed_dil_th = {"Mrec_actual": [], "0.5Mret": [], "Mh_SN": []}
    for s, fr_s in mc5_forests:
        rc = run_cosmological_enrichment(fr_s, partA_fits, imf_mode="TopHeavy_alpha1.3_PISN",
                                         cooling_mode="dust", aeos_retention=True, seed=s)
        seed_fext.append(rc["f_ext"])
        seed_zx.append(rc["z_cross"])
        seed_fdu.append(rc["f_dust_only_all"])
        seed_pk.append(rc["sfrd3_peak"])
        seed_q10.append(rc["Q_Z_unbiased_z10"])
        for dm in seed_dil_th:
            rc_d = run_cosmological_enrichment(fr_s, partA_fits, imf_mode="TopHeavy_alpha1.3_PISN",
                                               cooling_mode="dust", aeos_retention=True, self_gas_mode=dm, seed=s)
            seed_dil_th[dm].append(rc_d["f_dust_only_all"])

    mass_mc_5seeds = {}
    for imf_name, eps3 in [
        ("Meziani26_alpha1.9_noPISN", 6.8e-4),
        ("Aeos20_noPISN", 1.0e-3),
        ("TopHeavy_alpha1.3_PISN", 1.0e-3),
        ("Flat_alpha1.0_PISN", 1.0e-3),
    ]:
        mass_mc_5seeds[imf_name] = {}
        for mm in mass_modes_check:
            if imf_name == "TopHeavy_alpha1.3_PISN" and mm == "sampled_stop_after":
                mass_mc_5seeds[imf_name][mm] = {
                    "z_cross_mean_std": [float(np.mean(seed_zx)), float(np.std(seed_zx))],
                    "f_ext_mean_std": [float(np.mean(seed_fext)), float(np.std(seed_fext))],
                    "f_dust_only_mean_std": [float(np.mean(seed_fdu)), float(np.std(seed_fdu))],
                    "sfrd3_peak_mean_std": [float(np.mean(seed_pk)), float(np.std(seed_pk))],
                    "Q_Z_z10_mean_std": [float(np.mean(seed_q10)), float(np.std(seed_q10))],
                }
                continue
            zxs_m, fexts_m, fdus_m, pks_m, q10s_m = [], [], [], [], []
            for s, fr_s in mc5_forests:
                rm_s = run_cosmological_enrichment(fr_s, partA_fits, imf_mode=imf_name, cooling_mode="dust",
                                                   aeos_retention=True, pop3_mass_mode=mm, seed=s, eps_pop3=eps3)
                zxs_m.append(rm_s["z_cross"])
                fexts_m.append(rm_s["f_ext"])
                fdus_m.append(rm_s["f_dust_only_all"])
                pks_m.append(rm_s["sfrd3_peak"])
                q10s_m.append(rm_s["Q_Z_unbiased_z10"])
            mass_mc_5seeds[imf_name][mm] = {
                "z_cross_mean_std": [float(np.mean(zxs_m)), float(np.std(zxs_m))],
                "f_ext_mean_std": [float(np.mean(fexts_m)), float(np.std(fexts_m))],
                "f_dust_only_mean_std": [float(np.mean(fdus_m)), float(np.std(fdus_m))],
                "sfrd3_peak_mean_std": [float(np.mean(pks_m)), float(np.std(pks_m))],
                "Q_Z_z10_mean_std": [float(np.mean(q10s_m)), float(np.std(q10s_m))],
            }

    sn_cross_5seeds = {}
    for E51_c in [30.0, 70.0, 100.0]:
        fs_c, fe_c, zx_c = [], [], []
        for s, fr_s in mc5_forests:
            rc_e = run_cosmological_enrichment(fr_s, partA_fits, mono_E51=E51_c, cooling_mode="dust",
                                               aeos_retention=True, seed=s)
            fs_c.append(rc_e["f_self_direct"])
            fe_c.append(rc_e["f_ext"])
            zx_c.append(rc_e["z_cross"])
        sn_cross_5seeds[f"E51_{int(E51_c)}"] = {
            "f_self_mean_std": [float(np.mean(fs_c)), float(np.std(fs_c))],
            "f_ext_mean_std": [float(np.mean(fe_c)), float(np.std(fe_c))],
            "z_cross_mean_std": [float(np.mean(zx_c)), float(np.std(zx_c))],
        }

    conv["eps_mc_scatter_5seeds"] = {
        "f_ext_mean": float(np.mean(seed_fext)), "f_ext_std": float(np.std(seed_fext)),
        "z_cross_mean": float(np.mean(seed_zx)), "z_cross_std": float(np.std(seed_zx)),
        "f_dust_only_mean": float(np.mean(seed_fdu)), "f_dust_only_std": float(np.std(seed_fdu)),
        "f_dust_only_dilution_5seeds_TopHeavy": {
            "Mret": [float(np.mean(seed_fdu)), float(np.std(seed_fdu))],
            "Mrec_actual": [float(np.mean(seed_dil_th["Mrec_actual"])), float(np.std(seed_dil_th["Mrec_actual"]))],
            "0.5Mret": [float(np.mean(seed_dil_th["0.5Mret"])), float(np.std(seed_dil_th["0.5Mret"]))],
            "Mh_SN": [float(np.mean(seed_dil_th["Mh_SN"])), float(np.std(seed_dil_th["Mh_SN"]))],
        },
        "pop3_mass_accounting_5seeds": mass_mc_5seeds,
        "sn_energy_crossover_5seeds": sn_cross_5seeds,
    }

    # C6. Multi-seed z_end=4.0 patchy & uniform coexistence stability (5 seeds, Meziani26 & TopHeavy)
    coex_mc_z4 = {}
    z4_forests_mc = [(s, generate_cosmological_tree_forest(scale_factor=1.0, z_start=35.0, z_end=4.0, dz=0.25, seed=s))
                     for s in [101, 202, 303, 404, 505]]
    for imf_name, eps3 in [("Meziani26_alpha1.9_noPISN", 6.8e-4), ("TopHeavy_alpha1.3_PISN", 1.0e-3)]:
        zls_p, dtf_p, dtx_p, bnd_p, zls_u, dtf_u = [], [], [], [], [], []
        for s, fr4_s in z4_forests_mc:
            rp = run_cosmological_enrichment(fr4_s, partA_fits, imf_mode=imf_name, patchy_reion=True, seed=s, eps_pop3=eps3)
            ru = run_cosmological_enrichment(fr4_s, partA_fits, imf_mode=imf_name, patchy_reion=False, z_re_mid=8.5, seed=s, eps_pop3=eps3)
            zls_p.append(rp["z_last_pop3_1e6"]); dtf_p.append(rp["coex_full_1e6_Myr"]); dtx_p.append(rp["coex_post_cross_Myr"]); bnd_p.append(rp["hit_z_end_boundary"])
            zls_u.append(ru["z_last_pop3_1e6"]); dtf_u.append(ru["coex_full_1e6_Myr"])
        coex_mc_z4[imf_name] = {
            "patchy_z_last_5seeds": zls_p, "patchy_hit_boundary_5seeds": bnd_p,
            "patchy_dt_full_mean_std": [float(np.mean(dtf_p)), float(np.std(dtf_p))],
            "patchy_dt_postX_mean_std": [float(np.mean(dtx_p)), float(np.std(dtx_p))],
            "uniform85_z_last_5seeds": zls_u,
            "uniform85_dt_full_mean_std": [float(np.mean(dtf_u)), float(np.std(dtf_u))],
        }
    conv["coexistence_z4_mc_5seeds"] = coex_mc_z4

    out["convergence"] = conv
    out["runtime_s"] = time.time() - t0

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(out_dir, "results_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)

    print(f"\nDONE in {out['runtime_s']:.2f}s. Saved {out_path}")
    print("Conv onezone rtol:", conv["onezone_rtol"])
    print("Conv onezone ngrid:", conv["onezone_ngrid"])
    print("Conv EPS scale:", conv["eps_forest_scale"])
    print("Conv EPS dz:", conv["eps_dz"])
    print("Conv EPS 5-seed MC:", conv["eps_mc_scatter_5seeds"])


if __name__ == "__main__":
    main()
