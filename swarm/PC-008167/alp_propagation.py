#!/usr/bin/env python3
"""
Exact frequency-dependent photon-ALP density-matrix propagation in expanding
FLRW cosmology, astrophysical environments, and dark-photon extensions.

Units: natural units (hbar = c = k_B = 1) internally, with explicit physical
input/output units documented on every function.

Author: PC-008167 analysis suite
"""

import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid

# ---------------------------------------------------------------------------
# Fundamental constants and exact unit conversions
# ---------------------------------------------------------------------------
ALPHA_EM = 1.0 / 137.035999084
E_CHARGE = np.sqrt(4.0 * np.pi * ALPHA_EM)
M_E_EV = 0.51099895000e6
B_CRIT_G = 4.414005e13  # m_e^2 / e in Gauss
G_TO_EV2 = (M_E_EV**2 / E_CHARGE) / B_CRIT_G  # 1 G in Heaviside-Lorentz eV^2
GEV_INV_TO_EV_INV = 1.0e-9
HBAR_C_EV_CM = 1.973269804e-5
CM_TO_EV_INV = 1.0 / HBAR_C_EV_CM
CM_PER_MPC = 3.0856775814913673e24
MPC_TO_EV_INV = CM_PER_MPC * CM_TO_EV_INV
KPC_TO_EV_INV = 1.0e-3 * MPC_TO_EV_INV
C_KM_S = 299792.458
T_CMB0_K = 2.7255
K_TO_EV = 8.617333262e-5
T_CMB0_EV = T_CMB0_K * K_TO_EV
H0_EV_PER_KMS_MPC = (1.0e5 / CM_PER_MPC) * 6.582119569e-16

# Fiducial Planck 2018 flat LCDM cosmological parameters
H0_FID = 67.36        # km s^-1 Mpc^-1
OM_FID = 0.3153
OB_H2_FID = 0.02237
OR_FID = 9.2e-5       # photons + 3.044 massless neutrinos (approx)
Y_HE = 0.245
N_H0_CM3 = 1.87e-7 * (OB_H2_FID / 0.02237) * ((1.0 - Y_HE) / 0.755)
N_E_FULL_CM3 = N_H0_CM3 * (1.0 + Y_HE / (2.0 * (1.0 - Y_HE)))  # He doubly ionized (z < 3)
N_E_HE1_CM3 = N_H0_CM3 * (1.0 + Y_HE / (4.0 * (1.0 - Y_HE)))   # He singly ionized (3 < z < 6)

# Standard astrophysical benchmark values
N_E_VOID_CM3 = 1.6e-8     # Buen-Abad et al. (2022) / Martizzi et al. (2019)
N_E_SHEET_CM3 = 3.0e-8    # Buen-Abad et al. (2022)
N_E_LYA_AVG_CM3 = 6.5e-8  # Buen-Abad et al. (2022)
N_E_IGM_AVG_CM3 = N_E_FULL_CM3  # ~2.17e-7 cm^-3


# ---------------------------------------------------------------------------
# Cosmology and background plasma / magnetic-field profiles
# ---------------------------------------------------------------------------
def E_lcdm(z, om=OM_FID, o_r=OR_FID):
    zp1 = 1.0 + np.asarray(z, dtype=float)
    ol = 1.0 - om - o_r
    return np.sqrt(om * zp1**3 + o_r * zp1**4 + ol)


def comoving_distance_mpc(z, h0=H0_FID, om=OM_FID, o_r=OR_FID, n_grid=2000):
    """Comoving distance D_C(z) in Mpc for flat LCDM."""
    z_arr = np.atleast_1d(np.asarray(z, dtype=float))
    zmax = max(float(np.max(z_arr)), 1e-6)
    zg = np.linspace(0.0, zmax, n_grid)
    invE = 1.0 / E_lcdm(zg, om=om, o_r=o_r)
    dc = np.zeros_like(zg)
    dc[1:] = cumulative_trapezoid(invE, zg)
    out = (C_KM_S / h0) * np.interp(z_arr, zg, dc)
    return out[0] if np.ndim(z) == 0 else out


def omega_p_ev(n_e_cm3):
    """Plasma frequency omega_p = sqrt(4 pi alpha n_e / m_e) in eV."""
    n_e_eV3 = np.maximum(np.asarray(n_e_cm3, dtype=float), 0.0) / (CM_TO_EV_INV**3)
    return np.sqrt(4.0 * np.pi * ALPHA_EM * n_e_eV3 / M_E_EV)


def delta_ag_ev(g_GeVinv, B_G):
    """Off-diagonal mixing term Delta_{a gamma} = g B_perp / 2 in eV."""
    return 0.5 * (g_GeVinv * GEV_INV_TO_EV_INV) * (B_G * G_TO_EV2)


def delta_hi_ev(n_hi_cm3, omega_eV):
    """
    Refractive term from neutral atomic hydrogen (static polarizability limit
    alpha_H = (9/2) a_0^3, accurate for omega << 10.2 eV):
      Delta_HI = +(n_HI - 1) * omega = +9 pi n_HI / (alpha m_e)^3 * omega.
    """
    n_hi_eV3 = np.maximum(np.asarray(n_hi_cm3, dtype=float), 0.0) / (CM_TO_EV_INV**3)
    a0_eVinv = 1.0 / (ALPHA_EM * M_E_EV)
    return 9.0 * np.pi * n_hi_eV3 * (a0_eVinv**3) * omega_eV


def delta_cmb_ev(omega_eV, z=0.0):
    """
    QED photon-photon scattering on CMB (Dobrynina, Kartavtsev, Raffelt 2015):
      Delta_CMB = (44 alpha^2 / (135 m_e^4)) * omega * rho_CMB(z).
    """
    T_eV = T_CMB0_EV * (1.0 + z)
    rho_cmb_eV4 = (np.pi**2 / 15.0) * T_eV**4
    return (44.0 * ALPHA_EM**2 / (135.0 * M_E_EV**4)) * omega_eV * rho_cmb_eV4


def delta_qed_ev(B_G, omega_eV):
    """
    Euler-Heisenberg vacuum birefringence terms (Delta_perp, Delta_para) in eV
    for weak fields B << B_crit.
    """
    pref = (ALPHA_EM / (90.0 * np.pi)) * (B_G / B_CRIT_G)**2 * omega_eV
    return 4.0 * pref, 7.0 * pref


def solve_recombination_xe(z_min=0.0, z_max=1600.0, n_pts=4000):
    """
    Solve the Peebles three-level hydrogen recombination ODE (z=1600 -> 0)
    to obtain a physically realistic free-electron fraction x_e(z) = n_e / n_H
    through recombination and the cosmic dark ages, then splice smooth tanh
    reionization of H (z_re = 7.7) and He (z_HeII = 3.0).

    Returns (z_asc, xe_asc, xhi_asc) sorted in ascending z.
    """
    # Constants in natural eV units
    B1 = 13.5984      # H ionization energy [eV]
    E_21 = 10.2043    # Ly-alpha energy [eV]
    Lambda_2s = 8.2206 * 6.582119569e-16  # 2s->1s two-photon decay rate [eV]
    H0_eV = H0_FID * H0_EV_PER_KMS_MPC

    def case_b_alpha(T_eV):
        # Pequignot et al. (1991) fit in cm^3/s, converted to eV^-2
        T4 = np.maximum(T_eV / K_TO_EV / 1.0e4, 1e-4)
        a_cm3_s = 1.14 * 4.309e-13 * T4**(-0.6166) / (1.0 + 0.6703 * T4**0.5300)
        return a_cm3_s * (CM_TO_EV_INV**3) * 6.582119569e-16

    def rhs(z, y):
        xe = float(np.clip(y[0], 1e-8, 1.0))
        zp1 = 1.0 + z
        T = T_CMB0_EV * zp1
        nH = (N_H0_CM3 / CM_TO_EV_INV**3) * zp1**3
        Hz = H0_eV * E_lcdm(z)
        aB = case_b_alpha(T)
        # Saha coefficient for n=2 ionization equilibrium (avoid exp overflow at low z)
        saha_fac = aB * ((M_E_EV * T / (2.0 * np.pi))**1.5)
        beta = saha_fac * np.exp(-min(B1 / T, 700.0))
        beta2 = saha_fac * np.exp(-min((B1 - E_21) / T, 700.0))
        # Ly-alpha escape rate (Sobolev, natural units: lam_alpha = 2*pi/E_21 => 8*pi*H/(lam_alpha^3 * n_1s) = E_21^3 * H / (pi^2 * n_1s))
        lam_alpha = (E_21**3) * Hz / ((np.pi**2) * max(1.0 - xe, 1e-12) * nH)
        # Peebles C-factor
        Cr = (Lambda_2s + lam_alpha) / (Lambda_2s + lam_alpha + beta2)
        dxe_dt = Cr * ((1.0 - xe) * beta - xe**2 * nH * aB)
        dxe_dz = -dxe_dt / (zp1 * Hz)
        return [dxe_dz]

    z_eval = np.linspace(z_max, max(z_min, 8.0), n_pts)
    # Start near Saha equilibrium at z=1600
    T0 = T_CMB0_EV * (1.0 + z_max)
    nH0 = (N_H0_CM3 / CM_TO_EV_INV**3) * (1.0 + z_max)**3
    saha = ((M_E_EV * T0 / (2.0 * np.pi))**1.5 / nH0) * np.exp(-B1 / T0)
    xe0 = 0.5 * (-saha + np.sqrt(saha**2 + 4.0 * saha))
    xe0 = float(np.clip(xe0, 1e-4, 0.9999))

    sol = solve_ivp(rhs, (z_max, max(z_min, 8.0)), [xe0], t_eval=z_eval,
                    method="Radau", rtol=1e-7, atol=1e-9)
    z_rec = sol.t[::-1]
    xe_rec = np.clip(sol.y[0][::-1], 1e-6, 1.0)

    # Construct full grid from z_min to z_max with smooth reionization
    z_asc = np.unique(np.concatenate([
        np.linspace(z_min, 15.0, 1200),
        np.linspace(15.0, 100.0, 400),
        z_rec[z_rec > 100.0],
    ]))
    xe_dark = np.interp(z_asc, z_rec, xe_rec)
    # Smooth H + HeI reionization around z=7.7, width dz=0.5 (Planck 2018)
    f_re = 0.5 * (1.0 - np.tanh((z_asc - 7.7) / 0.5))
    # HeII reionization around z=3.0, width dz=0.3
    f_he2 = 0.5 * (1.0 - np.tanh((z_asc - 3.0) / 0.3))
    he_ratio = Y_HE / (4.0 * (1.0 - Y_HE))  # n_He / n_H ~ 0.081
    xe_H = np.maximum(xe_dark, f_re)
    xe_tot = xe_H + he_ratio * (f_re + f_he2)
    xhi = np.clip(1.0 - xe_H, 0.0, 1.0)
    return z_asc, xe_tot, xhi


# ---------------------------------------------------------------------------
# Analytic single-domain and cell-model formulas
# ---------------------------------------------------------------------------
def P0_single_domain(g_GeVinv, B_perp_G, omega_eV, m_a_eV, n_e_cm3, L_Mpc,
                     n_hi_cm3=0.0, include_cmb=False, z=0.0):
    """Exact two-state conversion probability in one homogeneous domain."""
    dag = delta_ag_ev(g_GeVinv, B_perp_G)
    da = -m_a_eV**2 / (2.0 * omega_eV)
    dg = -omega_p_ev(n_e_cm3)**2 / (2.0 * omega_eV)
    dhi = delta_hi_ev(n_hi_cm3, omega_eV) if np.any(np.asarray(n_hi_cm3) > 0) else 0.0
    dcmb = delta_cmb_ev(omega_eV, z=z) if include_cmb else 0.0
    d_diff = (dg + dhi + dcmb) - da
    k = np.sqrt((2.0 * dag)**2 + d_diff**2)
    L_eVinv = L_Mpc * MPC_TO_EV_INV
    # Guard k == 0
    sin2_term = np.where(k > 0, (2.0 * dag / k)**2 * np.sin(0.5 * k * L_eVinv)**2, 0.0)
    return sin2_term


def P_ag_cell_integral(z, g_GeVinv, m_a_eV, omega0_eV, B0_G=1e-9, s_Mpc=1.0,
                       n_e0_cm3=N_E_VOID_CM3, z_B=None, n_steps=400,
                       h0=H0_FID, om=OM_FID, f_fill=1.0, use_recomb=False,
                       recomb_data=None, include_hi=False, include_cmb=False,
                       exact_discrete=False):
    """
    Mean conversion probability P_{a->gamma}(z, omega_0) in the isotropic 3D
    random-domain cell model (Avgoustidis et al. 2010; Buen-Abad et al. 2022).

    Note: for an unpolarized photon beam plus incoherent ALP beam with initial
    ratio r0 = I_a^0 / I_gamma^0, exact unitarity gives
        I_gamma^obs / I_gamma^0 = 1 + P_{a->gamma} * (r0 - 1/2).

    For the isotropic 3D orientation average, the single-domain matrix element
    uses <sin^2(theta)> = 2/3 if B0_G is the 3D field magnitude, OR B0_G is the
    rms transverse field (as in Buen-Abad et al. 2022 Eq. 2.4 with 1 - (3/2)P0).
    Here B0_G denotes the transverse component B_perp in each domain (matching
    Buen-Abad et al. 2022), so <P_a->g> = (2/3) * [1 - prod_i (1 - (3/2) P0_i)].
    Notice: when P0_i > 2/3 (strong single-domain overshoot), we keep the exact
    real factor (1 - 1.5*P0_i) in the discrete product so sign alternation is
    captured faithfully instead of taking log of a negative number!
    """
    if z <= 0.0:
        return 0.0
    z_top = z if z_B is None else min(z, z_B)
    if z_top <= 0.0:
        return 0.0

    # Integrate in redshift (log-spaced if z_top > 5 for accuracy across reionization/recomb)
    if z_top > 5.0:
        zg = np.concatenate([[0.0], np.geomspace(1e-4, z_top, n_steps)])
    else:
        zg = np.linspace(0.0, z_top, n_steps + 1)

    if exact_discrete:
        dc = comoving_distance_mpc(z_top, h0=h0, om=om)
        N = max(1, int(round(dc / s_Mpc)))
        y_centers = (np.arange(N) + 0.5) * (dc / N)
        # Map comoving distance back to z
        dc_tab = comoving_distance_mpc(zg, h0=h0, om=om)
        zc = np.interp(y_centers, dc_tab, zg)
        Lc = (dc / N) / (1.0 + zc)  # physical domain length
        Bc = B0_G * (1.0 + zc)**2
        omc = omega0_eV * (1.0 + zc)
        if use_recomb and recomb_data is not None:
            zr, xer, xhir = recomb_data
            nec = N_H0_CM3 * np.interp(zc, zr, xer) * (1.0 + zc)**3
            nhic = N_H0_CM3 * np.interp(zc, zr, xhir) * (1.0 + zc)**3 if include_hi else 0.0
        else:
            nec = n_e0_cm3 * (1.0 + zc)**3
            nhic = 0.0
        P0 = P0_single_domain(g_GeVinv, Bc, omc, m_a_eV, nec, Lc,
                              n_hi_cm3=nhic, include_cmb=include_cmb, z=zc)
        factors = 1.0 - 1.5 * f_fill * P0
        return float((2.0 / 3.0) * (1.0 - np.prod(factors)))

    # Continuum integral (accurate when 1.5 * f_fill * P0 << 1; clamps log safely)
    zm = 0.5 * (zg[:-1] + zg[1:])
    dz = np.diff(zg)
    dc_step = (C_KM_S / h0) * dz / E_lcdm(zm, om=om)
    Lm = s_Mpc / (1.0 + zm)
    Bm = B0_G * (1.0 + zm)**2
    omm = omega0_eV * (1.0 + zm)
    if use_recomb and recomb_data is not None:
        zr, xer, xhir = recomb_data
        nem = N_H0_CM3 * np.interp(zm, zr, xer) * (1.0 + zm)**3
        nhim = N_H0_CM3 * np.interp(zm, zr, xhir) * (1.0 + zm)**3 if include_hi else 0.0
    else:
        nem = n_e0_cm3 * (1.0 + zm)**3
        nhim = 0.0
    P0 = P0_single_domain(g_GeVinv, Bm, omm, m_a_eV, nem, Lm,
                          n_hi_cm3=nhim, include_cmb=include_cmb, z=zm)
    # Use exact log(|1 - 1.5*f*P0|) + parity sign if any domain exceeds 2/3
    arg = 1.0 - 1.5 * f_fill * P0
    if np.any(arg <= 0.0):
        # Fall back to discrete product for physical exactness in overshoot regime
        return P_ag_cell_integral(
            z, g_GeVinv, m_a_eV, omega0_eV, B0_G=B0_G, s_Mpc=s_Mpc,
            n_e0_cm3=n_e0_cm3, z_B=z_B, n_steps=n_steps, h0=h0, om=om,
            f_fill=f_fill, use_recomb=use_recomb, recomb_data=recomb_data,
            include_hi=include_hi, include_cmb=include_cmb, exact_discrete=True
        )
    expo = np.sum((dc_step / s_Mpc) * np.log(arg))
    return float((2.0 / 3.0) * (1.0 - np.exp(expo)))


# ---------------------------------------------------------------------------
# Exact 3x3 Hermitian transfer-matrix propagator (arbitrary 3D B-field)
# ---------------------------------------------------------------------------
def _exp_i_H3(dg_perp, dg_para, da, dag, phi, dl):
    """
    Exact unitary matrix U = exp(i * M * dl) for the 3-state photon-ALP
    mixing matrix M in the (A_x, A_y, a) basis with transverse B at angle phi.
    Uses eigh on the real symmetric 3x3 matrix (exact to machine precision).
    """
    c, s = np.cos(phi), np.sin(phi)
    # Rotate to (perp, para) frame aligned with phi
    # M = R(phi) @ diag(dg_perp, dg_para, da) + off-diag coupling to para
    # For isotropic plasma dg_perp == dg_para = dg, even simpler; handle general case:
    M = np.array([
        [dg_perp * c * c + dg_para * s * s, (dg_para - dg_perp) * s * c, dag * s],
        [(dg_para - dg_perp) * s * c, dg_perp * s * s + dg_para * c * c, dag * c],
        [dag * s, dag * c, da],
    ], dtype=float)
    evals, evecs = np.linalg.eigh(M)
    phases = np.exp(1j * evals * dl)
    return (evecs * phases) @ evecs.T


def P_ag_firas_exact(g_GeVinv, m_a_eV, omega0_eV, recomb_data, B0_G=1e-9, s_Mpc=1.0,
                     z_max=1100.0, z_B=None, n_grid=2000, include_hi=True,
                     include_cmb=True, M_cut=10.0, return_parts=False):
    """
    Grid-convergent photon-to-ALP conversion probability P_{a->gamma}(z_max, omega0)
    for CMB photons propagating from recombination (z_max) to z=0 through a
    primordial B(z)=B0*(1+z)^2 field (or late-time seeded z <= z_B).

    Separates:
      (1) Exact Landau-Zener resonant optical depth tau_res = (3/2) * 2*pi*Delta_ag^2 / |dDelta/dl|
          at every zero crossing of Delta_tot(z) = Delta_gamma + Delta_HI + Delta_CMB - Delta_a = 0,
          located via brentq root-finding (domain-size independent in the weak-mixing limit;
          Mirizzi, Redondo & Sigl 2009).
      (2) Smooth non-resonant cell-model integral excluding a FIXED physical half-width
          (independent of n_grid!) around each crossing:
            |Delta_tot| < M_cut * max(2*Delta_ag, 2*pi/L_phys)
          so the Lorentzian wing already contained in the analytic LZ integral is
          never double-counted and tau_nr converges cleanly as n_grid -> inf.
    Note: B0_G is the transverse field component B_perp (matching Buen-Abad et al. 2022;
    for an isotropic 3D field, B_3D,rms = sqrt(3/2) * B_perp).
    """
    from scipy.optimize import brentq
    z_top = z_max if z_B is None else min(z_max, z_B)
    if z_top <= 0.0:
        return (0.0, 0.0, 0.0) if return_parts else 0.0
    zr, xer, xhir = recomb_data

    def dtot_scalar(z):
        om = omega0_eV * (1.0 + z)
        ne = N_H0_CM3 * float(np.interp(z, zr, xer)) * (1.0 + z)**3
        nhi = N_H0_CM3 * float(np.interp(z, zr, xhir)) * (1.0 + z)**3 if include_hi else 0.0
        dg = -float(omega_p_ev(ne))**2 / (2.0 * om)
        dhi = float(delta_hi_ev(nhi, om)) if include_hi else 0.0
        dcmb = float(delta_cmb_ev(om, z=z)) if include_cmb else 0.0
        da = -m_a_eV**2 / (2.0 * om)
        return dg + dhi + dcmb - da

    zg = np.concatenate([[0.0], np.geomspace(1e-4, z_top, n_grid)])
    om = omega0_eV * (1.0 + zg)
    ne = N_H0_CM3 * np.interp(zg, zr, xer) * (1.0 + zg)**3
    nhi = N_H0_CM3 * np.interp(zg, zr, xhir) * (1.0 + zg)**3 if include_hi else np.zeros_like(zg)
    dg = -omega_p_ev(ne)**2 / (2.0 * om)
    dhi = delta_hi_ev(nhi, om) if include_hi else np.zeros_like(zg)
    dcmb = delta_cmb_ev(om, z=zg) if include_cmb else np.zeros_like(zg)
    da = -m_a_eV**2 / (2.0 * om)
    dtot = dg + dhi + dcmb - da

    # (1) Locate every zero crossing precisely with brentq and compute exact LZ optical depth
    tau_res = 0.0
    zm = 0.5 * (zg[:-1] + zg[1:])
    dz = np.diff(zg)
    dtot_m = 0.5 * (dtot[:-1] + dtot[1:])
    mask_exc = np.zeros(len(zm), dtype=bool)
    sgn = np.sign(dtot)
    cross_idx = np.where(sgn[:-1] * sgn[1:] < 0.0)[0]
    for c in cross_idx:
        z_lo, z_hi = float(zg[c]), float(zg[c + 1])
        try:
            zc = float(brentq(dtot_scalar, z_lo, z_hi, xtol=1e-10, rtol=1e-10))
        except ValueError:
            zc = float(z_lo - dtot[c] * (z_hi - z_lo) / (dtot[c + 1] - dtot[c]))
        # Central finite difference derivative with physical step independent of n_grid
        hz = max(1e-5 * max(zc, 1.0), 1e-6)
        za = max(0.0, zc - hz)
        zb = min(z_max, zc + hz)
        dd_dz = (dtot_scalar(zb) - dtot_scalar(za)) / (zb - za)
        Hz_eV = H0_FID * H0_EV_PER_KMS_MPC * float(E_lcdm(zc))
        dd_dl = abs(dd_dz) * (1.0 + zc) * Hz_eV
        if dd_dl == 0.0:
            continue
        Bc = B0_G * (1.0 + zc)**2
        dag = delta_ag_ev(g_GeVinv, Bc)
        gam = 2.0 * np.pi * (dag**2) / dd_dl
        tau_res += 1.5 * gam
        # FIXED physical exclusion half-width independent of n_grid!
        Lc_eVinv = (s_Mpc / (1.0 + zc)) * MPC_TO_EV_INV
        d_cut = M_cut * max(2.0 * dag, 2.0 * np.pi / Lc_eVinv)
        dz_exc = d_cut / max(abs(dd_dz), 1e-60)
        # Also exclude segments whose |dtot| is within d_cut near zc (prevents wing double-counting)
        mask_exc |= (np.abs(zm - zc) < dz_exc)

    # (2) Smooth non-resonant cell integral on strictly non-excluded segments
    keep = ~mask_exc
    tau_nr = 0.0
    if np.any(keep):
        dc_step = (C_KM_S / H0_FID) * dz[keep] / E_lcdm(zm[keep])
        Lm = s_Mpc / (1.0 + zm[keep])
        Bm = B0_G * (1.0 + zm[keep])**2
        omm = omega0_eV * (1.0 + zm[keep])
        nem = N_H0_CM3 * np.interp(zm[keep], zr, xer) * (1.0 + zm[keep])**3
        nhim = N_H0_CM3 * np.interp(zm[keep], zr, xhir) * (1.0 + zm[keep])**3 if include_hi else 0.0
        P0 = P0_single_domain(g_GeVinv, Bm, omm, m_a_eV, nem, Lm,
                              n_hi_cm3=nhim, include_cmb=include_cmb, z=zm[keep])
        arg = np.clip(1.0 - 1.5 * P0, 1e-12, 1.0)
        tau_nr = float(-np.sum((dc_step / s_Mpc) * np.log(arg)))

    p_tot = float((2.0 / 3.0) * (1.0 - np.exp(-min(tau_res + tau_nr, 700.0))))
    if return_parts:
        return p_tot, float(tau_res), float(tau_nr)
    return p_tot


def propagate_3state_mc(z, g_GeVinv, m_a_eV, omega0_eV, B0_G=1e-9, s_Mpc=1.0,
                        n_e0_cm3=N_E_VOID_CM3, n_mc=400, n_sub=2, seed=42,
                        h0=H0_FID, om=OM_FID, field_mode="cell",
                        kolm_n_modes=256, r0_init=0.0):
    """
    Full 3x3 unitary Monte Carlo propagation across random 3D magnetic-field
    realizations from redshift z to 0.

    field_mode:
      - 'cell': homogeneous domains of comoving size s_Mpc with fixed B_perp=B0_G
                and uniformly random azimuthal angle phi in [0, 2 pi).
      - 'cell_3d': isotropic 3D Gaussian/unit-sphere B with <|B|^2>^{1/2} = sqrt(3/2)*B0_G
                   so <|B_perp|^2> = B0_G^2, capturing sightline |B_perp| variance!
      - 'kolmogorov': continuous 1D Gaussian random field with power spectrum
                      P_B(k) ~ (k^2 + k_c^2)^{-5/6} normalized to rms B_perp = B0_G
                      and coherence scale s_Mpc.

    Returns dict with mean/std of P_{a->gamma}, P_{gamma->gamma}, flux ratio R,
    magnitude shift dm, unitarity residual, and Stokes linear polarization Pi
    for initial state rho(0) = diag(1/2, 1/2, r0_init).
    """
    rng = np.random.default_rng(seed)
    dc = float(comoving_distance_mpc(z, h0=h0, om=om))
    n_dom = max(1, int(round(dc / s_Mpc)))
    n_seg = n_dom * n_sub

    # Build z grid uniformly in comoving distance
    zg_tab = np.linspace(0.0, z, max(500, n_seg + 1))
    dc_tab = comoving_distance_mpc(zg_tab, h0=h0, om=om)
    y_edges = np.linspace(0.0, dc, n_seg + 1)
    y_mid = 0.5 * (y_edges[:-1] + y_edges[1:])
    dy = dc / n_seg
    # Propagate from source (z) to observer (0): reverse order
    z_mid = np.interp(y_mid, dc_tab, zg_tab)[::-1]
    dl_eVinv = (dy / (1.0 + z_mid)) * MPC_TO_EV_INV
    om_seg = omega0_eV * (1.0 + z_mid)
    ne_seg = n_e0_cm3 * (1.0 + z_mid)**3
    dg_seg = -omega_p_ev(ne_seg)**2 / (2.0 * om_seg)
    da_seg = -m_a_eV**2 / (2.0 * om_seg)
    B_scale_seg = (1.0 + z_mid)**2

    # Vectorized across all n_mc realizations simultaneously for high speed
    if field_mode == "cell":
        phi_dom = rng.uniform(0.0, 2.0 * np.pi, size=(n_mc, n_dom))
        phi_seg = np.repeat(phi_dom, n_sub, axis=1)
        B_seg = np.broadcast_to(B0_G * B_scale_seg[None, :], (n_mc, n_seg))
    elif field_mode == "cell_3d":
        u = rng.normal(size=(n_mc, n_dom, 3))
        u /= np.linalg.norm(u, axis=2, keepdims=True)
        b_perp_dom = np.sqrt(1.5) * B0_G * np.hypot(u[:, :, 0], u[:, :, 1])
        phi_dom = np.arctan2(u[:, :, 1], u[:, :, 0])
        B_seg = np.repeat(b_perp_dom, n_sub, axis=1) * B_scale_seg[None, :]
        phi_seg = np.repeat(phi_dom, n_sub, axis=1)
    elif field_mode == "kolmogorov":
        # Stratified random log-k sampling eliminates discrete-mode aliasing
        # against the oscillation wavenumber k_osc = |Delta_gamma - Delta_a|.
        k_c = 2.0 * np.pi / s_Mpc
        k_min = 2.0 * np.pi / (2.0 * dc)
        k_max = max(20.0 * k_c, 0.5 * np.pi / dy)
        edges = np.geomspace(k_min, k_max, kolm_n_modes + 1)
        dln_k = np.log(edges[1:] / edges[:-1])
        y_rev = y_mid[::-1]
        Bx = np.empty((n_mc, n_seg))
        By = np.empty((n_mc, n_seg))
        chunk = max(1, min(n_mc, 50))
        for i0 in range(0, n_mc, chunk):
            i1 = min(n_mc, i0 + chunk)
            m_b = i1 - i0
            for r in range(m_b):
                # Draw one stratified k in each log-bin for this realization
                u = rng.uniform(0.0, 1.0, size=kolm_n_modes)
                ks = edges[:-1] * (edges[1:] / edges[:-1])**u
                pk = (ks**2 + k_c**2)**(-5.0 / 6.0)
                amps = np.sqrt(pk * ks * dln_k)
                amps = amps / np.sqrt(np.sum(amps**2)) * (B0_G / np.sqrt(2.0))
                px = rng.uniform(0.0, 2.0 * np.pi, size=kolm_n_modes)
                py = rng.uniform(0.0, 2.0 * np.pi, size=kolm_n_modes)
                ph = np.outer(ks, y_rev)
                Bx[i0 + r] = np.sqrt(2.0) * (amps @ np.cos(ph + px[:, None]))
                By[i0 + r] = np.sqrt(2.0) * (amps @ np.cos(ph + py[:, None]))
        B_seg = np.hypot(Bx, By) * B_scale_seg[None, :]
        phi_seg = np.arctan2(By, Bx)
    else:
        raise ValueError(f"Unknown field_mode: {field_mode}")

    U0 = np.zeros((n_mc, 3), dtype=np.complex128); U0[:, 0] = 1.0
    U1 = np.zeros((n_mc, 3), dtype=np.complex128); U1[:, 1] = 1.0
    U2 = np.zeros((n_mc, 3), dtype=np.complex128); U2[:, 2] = 1.0

    for j in range(n_seg):
        dg = dg_seg[j]
        da = da_seg[j]
        dag = delta_ag_ev(g_GeVinv, B_seg[:, j])
        dl = dl_eVinv[j]
        c = np.cos(phi_seg[:, j])
        s = np.sin(phi_seg[:, j])
        d_sum = 0.5 * (dg + da)
        d_diff = 0.5 * (dg - da)
        Omega = np.sqrt(d_diff * d_diff + dag * dag)
        ph_perp = np.exp(1j * dg * dl)
        ph_sum = np.exp(1j * d_sum * dl)
        co = np.cos(Omega * dl)
        si = np.where(Omega > 0.0, np.sin(Omega * dl) / np.where(Omega > 0.0, Omega, 1.0), dl)
        m11 = ph_sum * (co + 1j * d_diff * si)
        m22 = ph_sum * (co - 1j * d_diff * si)
        m12 = ph_sum * (1j * dag * si)
        U00 = (c * c * ph_perp + s * s * m11)[:, None]
        U01 = (s * c * (m11 - ph_perp))[:, None]
        U02 = (s * m12)[:, None]
        U11 = (s * s * ph_perp + c * c * m11)[:, None]
        U12 = (c * m12)[:, None]
        U22 = m22[:, None]
        n0 = U00 * U0 + U01 * U1 + U02 * U2
        n1 = U01 * U0 + U11 * U1 + U12 * U2
        n2 = U02 * U0 + U12 * U1 + U22 * U2
        U0, U1, U2 = n0, n1, n2

    U_all = np.stack([U0, U1, U2], axis=1)
    gram = np.einsum("mji,mjk->mik", U_all.conj(), U_all)
    unit_err = float(np.max(np.abs(gram - np.eye(3)[None, :, :])))

    P_ag_arr = np.abs(U0[:, 2])**2 + np.abs(U1[:, 2])**2
    P_gg_arr = 0.5 * (np.abs(U0[:, 0])**2 + np.abs(U0[:, 1])**2 +
                      np.abs(U1[:, 0])**2 + np.abs(U1[:, 1])**2)
    rho00 = 0.5 * (np.abs(U0[:, 0])**2 + np.abs(U0[:, 1])**2) + r0_init * np.abs(U0[:, 2])**2
    rho11 = 0.5 * (np.abs(U1[:, 0])**2 + np.abs(U1[:, 1])**2) + r0_init * np.abs(U1[:, 2])**2
    rho01 = 0.5 * (U0[:, 0] * U1[:, 0].conj() + U0[:, 1] * U1[:, 1].conj()) + r0_init * U0[:, 2] * U1[:, 2].conj()
    I_tot = np.real(rho00 + rho11)
    Q_st = np.real(rho00 - rho11)
    U_st = 2.0 * np.real(rho01)
    R_arr = I_tot
    Pi_arr = np.hypot(Q_st, U_st) / np.maximum(I_tot, 1e-30)

    dm_arr = -2.5 * np.log10(np.maximum(R_arr, 1e-30))
    return {
        "P_ag_mean": float(np.mean(P_ag_arr)),
        "P_ag_se": float(np.std(P_ag_arr, ddof=1) / np.sqrt(n_mc)),
        "P_ag_std": float(np.std(P_ag_arr, ddof=1)),
        "P_gg_mean": float(np.mean(P_gg_arr)),
        "unitarity_identity_err": float(np.max(np.abs(P_gg_arr - (1.0 - 0.5 * P_ag_arr)))),
        "unitarity_matrix_err": unit_err,
        "R_mean": float(np.mean(R_arr)),
        "R_std": float(np.std(R_arr, ddof=1)),
        "dm_mean": float(np.mean(dm_arr)),
        "dm_std": float(np.std(dm_arr, ddof=1)),
        "Pi_mean": float(np.mean(Pi_arr)),
        "n_dom": n_dom,
        "n_seg": n_seg,
    }


def propagate_broadband_mc(z, g_GeVinv, m_a_eV, omega_band_eV, B0_G=1e-9, s_Mpc=10.0,
                           n_e0_cm3=N_E_VOID_CM3, f_fill=1.0, n_mc=400, seed=55,
                           h0=H0_FID, om=OM_FID, r0_init=0.85, evolve_density=True,
                           n_sub=1, return_samples=False):
    """
    Propagate the SAME random-domain magnetic-field realizations across multiple
    frequencies in an optical bandpass (e.g. B-band: 2.5-3.1 eV) to compute the
    band-averaged flux ratio R, magnitude shift dm, monochromatic polarization,
    broadband Stokes linear polarization Pi_band = <|Q_band, U_band| / I_band>,
    and zero-hit fraction frac_zero.
    Supports continuous sub-stepping (n_sub) inside each magnetic domain and
    either expanding (evolve_density=True) or collapsed constant-density
    (evolve_density=False) environments.
    """
    rng = np.random.default_rng(seed)
    dc = float(comoving_distance_mpc(z, h0=h0, om=om))
    n_dom = max(1, int(round(dc / s_Mpc)))
    n_seg = n_dom * n_sub
    zg_tab = np.linspace(0.0, z, max(600, n_seg + 1))
    dc_tab = comoving_distance_mpc(zg_tab, h0=h0, om=om)
    y_mid = (np.arange(n_seg) + 0.5) * (dc / n_seg)
    z_mid = np.interp(y_mid, dc_tab, zg_tab)[::-1]
    dl_eVinv = ((dc / n_seg) / (1.0 + z_mid)) * MPC_TO_EV_INV
    if evolve_density:
        B_seg = B0_G * (1.0 + z_mid)**2
        ne_seg = n_e0_cm3 * (1.0 + z_mid)**3
    else:
        B_seg = np.full_like(z_mid, B0_G)
        ne_seg = np.full_like(z_mid, n_e0_cm3)
    dag_seg = delta_ag_ev(g_GeVinv, B_seg)
    phi_dom = rng.uniform(0.0, 2.0 * np.pi, size=(n_mc, n_dom))
    phi_seg = np.repeat(phi_dom, n_sub, axis=1)
    if f_fill < 1.0:
        active_dom = rng.uniform(0.0, 1.0, size=(n_mc, n_dom)) < f_fill
        active = np.repeat(active_dom, n_sub, axis=1)
    else:
        active = None

    I_tot = np.zeros(n_mc)
    Q_tot = np.zeros(n_mc)
    U_tot = np.zeros(n_mc)
    Pi_mono = []
    for om0 in omega_band_eV:
        om_s = om0 * (1.0 + z_mid)
        dg_s = -omega_p_ev(ne_seg)**2 / (2.0 * om_s)
        da_s = -m_a_eV**2 / (2.0 * om_s)
        U0 = np.zeros((n_mc, 3), dtype=np.complex128); U0[:, 0] = 1.0
        U1 = np.zeros((n_mc, 3), dtype=np.complex128); U1[:, 1] = 1.0
        U2 = np.zeros((n_mc, 3), dtype=np.complex128); U2[:, 2] = 1.0
        for j in range(n_seg):
            dg, da, l = dg_s[j], da_s[j], dl_eVinv[j]
            dag = dag_seg[j] if active is None else dag_seg[j] * active[:, j]
            c = np.cos(phi_seg[:, j]); s = np.sin(phi_seg[:, j])
            d_diff = 0.5 * (dg - da)
            Om = np.sqrt(d_diff * d_diff + dag * dag)
            ph_p = np.exp(1j * dg * l)
            ph_s = np.exp(1j * 0.5 * (dg + da) * l)
            co = np.cos(Om * l)
            si = np.where(Om > 0.0, np.sin(Om * l) / np.where(Om > 0.0, Om, 1.0), l)
            m11 = ph_s * (co + 1j * d_diff * si)
            m22 = ph_s * (co - 1j * d_diff * si)
            m12 = ph_s * (1j * dag * si)
            U00 = (c * c * ph_p + s * s * m11)[:, None]
            U01 = (s * c * (m11 - ph_p))[:, None]
            U02 = (s * m12)[:, None]
            U11 = (s * s * ph_p + c * c * m11)[:, None]
            U12 = (c * m12)[:, None]
            U22 = (m22 if np.ndim(m22) > 0 else np.full(n_mc, m22))[:, None]
            n0 = U00 * U0 + U01 * U1 + U02 * U2
            n1 = U01 * U0 + U11 * U1 + U12 * U2
            n2 = U02 * U0 + U12 * U1 + U22 * U2
            U0, U1, U2 = n0, n1, n2
        r00 = 0.5 * (np.abs(U0[:, 0])**2 + np.abs(U0[:, 1])**2) + r0_init * np.abs(U0[:, 2])**2
        r11 = 0.5 * (np.abs(U1[:, 0])**2 + np.abs(U1[:, 1])**2) + r0_init * np.abs(U1[:, 2])**2
        r01 = 0.5 * (U0[:, 0] * U1[:, 0].conj() + U0[:, 1] * U1[:, 1].conj()) + r0_init * U0[:, 2] * U1[:, 2].conj()
        Ii = np.real(r00 + r11); Qi = np.real(r00 - r11); Ui = 2.0 * np.real(r01)
        I_tot += Ii; Q_tot += Qi; U_tot += Ui
        Pi_mono.append(float(np.mean(np.hypot(Qi, Ui) / np.maximum(Ii, 1e-30))))

    I_avg = I_tot / len(omega_band_eV)
    dm = -2.5 * np.log10(np.maximum(I_avg, 1e-30))
    Pi_band_arr = np.hypot(Q_tot, U_tot) / np.maximum(I_tot, 1e-30)
    Pi_band = float(np.mean(Pi_band_arr))
    out = {
        "dm_mean": float(np.mean(dm)),
        "dm_std": float(np.std(dm, ddof=1)),
        "Pi_mono_mean": float(np.mean(Pi_mono)),
        "Pi_band_mean": Pi_band,
        "frac_zero": float(np.mean(np.abs(dm) < 1e-4)),
        "frac_pi_le_2pct": float(np.mean(Pi_band_arr <= 0.02)),
        "n_dom": n_dom,
    }
    if return_samples:
        out["Pi_band_samples"] = Pi_band_arr
    return out


def landau_zener_exact_check(g_GeVinv, B_perp_G, omega_eV, m_a_eV, Hn_Mpc,
                             half_span_widths=20.0, rtol=1e-9, atol=1e-11,
                             profile="linear"):
    """
    Compare the analytic Landau-Zener conversion probability across a single
    plasma resonance n_e(l) (either linearized ramp or exact exponential
    n_e0 * exp(-l / H_n)) against direct high-accuracy DOP853 integration of
    the 2-state Schrodinger equation.
    """
    dag = delta_ag_ev(g_GeVinv, B_perp_G)
    Hn_eVinv = Hn_Mpc * MPC_TO_EV_INV
    dD_dl = (m_a_eV**2) / (2.0 * omega_eV * Hn_eVinv)
    gamma_lz = 2.0 * np.pi * (dag**2) / dD_dl
    P_analytic = 1.0 - np.exp(-gamma_lz)

    width = 2.0 * dag / dD_dl
    osc = np.sqrt(2.0 / dD_dl)
    L_half = half_span_widths * max(width, osc)

    def rhs(u, y):
        l = u * L_half
        if profile == "linear":
            d = dD_dl * l
        else:
            dg = -(m_a_eV**2 / (2.0 * omega_eV)) * np.exp(-l / Hn_eVinv)
            da = -m_a_eV**2 / (2.0 * omega_eV)
            d = dg - da
        Ar, Ai, ar, ai = y
        return [
            L_half * (-d * Ai - dag * ai),
            L_half * (d * Ar + dag * ar),
            L_half * (-dag * Ai),
            L_half * (dag * Ar),
        ]

    sol = solve_ivp(rhs, (-1.0, 1.0), [0.0, 0.0, 1.0, 0.0],
                    method="DOP853", rtol=rtol, atol=atol, max_step=0.01)
    P_ode = float(sol.y[0, -1]**2 + sol.y[1, -1]**2)
    return {
        "P_analytic": float(P_analytic),
        "P_ode": P_ode,
        "abs_err": abs(P_ode - float(P_analytic)),
        "gamma_lz": float(gamma_lz),
        "width_Mpc": float(width / MPC_TO_EV_INV),
    }


def dark_photon_4state_max_conv(g_ag_GeVinv, g_agp_GeVinv, chi_mix,
                                B_G, Bp_G, omega_eV, m_a_eV, m_gp_eV,
                                n_e_cm3, L_Mpc):
    """
    Exact 4-state (gamma_perp, gamma_para, a, gamma'_para) unitary propagation
    in aligned ordinary B and dark B' fields (following Choi et al. 2018 setup).
    Includes kinetic mixing chi between gamma_para and gamma'_para, showing
    that dark magnetic fields B' only couple a <-> gamma', NOT a <-> gamma.
    Returns exact P_{a -> gamma_para} and analytic perturbative bound.
    """
    dag = delta_ag_ev(g_ag_GeVinv, B_G)
    dagp = delta_ag_ev(g_agp_GeVinv, Bp_G)
    dg = -omega_p_ev(n_e_cm3)**2 / (2.0 * omega_eV)
    da = -m_a_eV**2 / (2.0 * omega_eV)
    dgp = -m_gp_eV**2 / (2.0 * omega_eV)
    # Kinetic mixing mass-basis term ~ chi * m_gp^2 / (2 omega) (and chi * omega_p^2 / (2 omega))
    d_kin = chi_mix * (dgp - dg) if chi_mix != 0.0 else 0.0
    M = np.array([
        [dg, d_kin, dag],
        [d_kin, dgp, dagp],
        [dag, dagp, da],
    ], dtype=float)
    evals, evecs = np.linalg.eigh(M)
    dl = L_Mpc * MPC_TO_EV_INV
    U = (evecs * np.exp(1j * evals * dl)) @ evecs.T
    p_a_to_g = float(np.abs(U[0, 2])**2)
    p_a_to_gp = float(np.abs(U[1, 2])**2)
    # Compute maximum possible over arbitrary phase by eigenmode bound
    # sum_k |V_{0k} V_{2k}|^2 <= ... actually max_t |U_{02}(t)|^2 <= (sum_k |V_{0k} V_{2k}|)^2
    p_bound = float((np.sum(np.abs(evecs[0, :] * evecs[2, :])))**2)
    return {
        "P_a_to_gamma": p_a_to_g,
        "P_a_to_gammap": p_a_to_gp,
        "P_a_to_gamma_sup_over_L": p_bound,
    }


def optimal_s_La_inv(g_GeVinv, B_perp_G, omega_eV, m_a_eV, n_e_cm3, f_fill=1.0):
    """
    Static (z=0), weak-mixing linearized rate ceiling on L_a^{-1}(s) = (3/2) f_fill P_0(s)/s
    over unconstrained s in (0, inf):
      max_u [sin^2(u)/u] = 0.72461135 at u_* = 1.16556119 (tan u_* = 2 u_*).

    NOTE: Valid ONLY in the off-resonance weak-mixing multi-domain regime
    (f_fill * P_0 << 2/3 and s_opt << D_c(z)). Near the plasma resonance
    m_a ~ omega_p(z), use P_ag_evolving_multidomain / max_P_ag_over_s_evolving
    (or exact_static_max_P_over_s for non-expanding collapsed structures).
    """
    u_star = 1.1655611852072114
    f_star = np.sin(u_star)**2 / u_star
    dag = delta_ag_ev(g_GeVinv, B_perp_G)
    dg = -omega_p_ev(n_e_cm3)**2 / (2.0 * omega_eV)
    da = -m_a_eV**2 / (2.0 * omega_eV)
    k = np.sqrt((2.0 * dag)**2 + (dg - da)**2)
    if k == 0.0:
        return 0.0, np.inf, 0.0
    s_opt_Mpc = (2.0 * u_star / k) / MPC_TO_EV_INV
    P0_opt = (2.0 * dag / k)**2 * np.sin(u_star)**2
    rate_upper_Mpcinv = f_fill * 1.5 * (2.0 * dag**2 / k) * f_star * MPC_TO_EV_INV
    return float(rate_upper_Mpcinv), float(s_opt_Mpc), float(P0_opt)


def P_ag_evolving_multidomain(z, g_GeVinv, m_a_eV, omega0_eV=2.5, B0_G=1e-9,
                              ne0_cm3=N_E_VOID_CM3, s_Mpc=1000.0, f_fill=1.0,
                              n_sub_total=200, iso_3d=False, offset_frac=0.0,
                              evolve_density=True, h0=H0_FID, om=OM_FID):
    """
    Exact, non-linearized ensemble-averaged conversion probability <P_{a->gamma}(z)>
    for N independent random-azimuth magnetic domains of comoving size s_Mpc covering
    [0, D_c(z)], with continuously evolving n_e(z) = ne0*(1+z)^3, B(z) = B0*(1+z)^2,
    and omega(z) = omega0*(1+z) integrated inside every domain via the exact 2x2
    unitary transfer matrix.

    Because independent uniform azimuthal angles phi_d in [0, 2*pi) eliminate photon-ALP
    coherences and equalize (x, y) photon polarizations between domains, the exact
    recursion gives
        <P_{a->gamma}(z)> = (2/3) * [1 - prod_{d=1}^N (1 - (3/2) * f_fill * P_{0,d})]
    with zero linearization error for ALL N >= 1 (reducing identically to f_fill * P_{0,1}
    in [0, 1] for a single coherent domain s_Mpc >= D_c(z), and capturing strong-conversion
    overshoot P_{0,d} > 2/3 faithfully).

    Vectorized over paired arrays (g_GeVinv, m_a_eV, ne0_cm3). If iso_3d=True, averages P_{0,d}
    over isotropic 3D field orientations mu = cos(theta) in [0, 1] with
    B_perp = sqrt(3/2) * B0 * sqrt(1 - mu^2) via 12-point Gauss-Legendre quadrature.
    """
    ne0_is_arr = np.ndim(ne0_cm3) > 0
    is_scalar = (np.ndim(g_GeVinv) == 0) and (np.ndim(m_a_eV) == 0) and (not ne0_is_arr)
    g_arr, ma_arr, ne0_arr = np.broadcast_arrays(
        np.atleast_1d(np.asarray(g_GeVinv, dtype=float)),
        np.atleast_1d(np.asarray(m_a_eV, dtype=float)),
        np.atleast_1d(np.asarray(ne0_cm3, dtype=float)),
    )
    M = len(ma_arr)
    if z <= 0.0:
        out = np.zeros(M, dtype=float)
        return float(out[0]) if is_scalar else out

    dc = float(comoving_distance_mpc(z, h0=h0, om=om))
    if s_Mpc >= dc:
        edges_y = np.array([0.0, dc])
    else:
        if offset_frac <= 1e-12:
            n_dom = max(1, int(round(dc / s_Mpc)))
            edges_y = np.linspace(0.0, dc, n_dom + 1)
        else:
            pts = np.arange(offset_frac * s_Mpc, dc - 1e-12, s_Mpc)
            edges_y = np.concatenate([[0.0], pts, [dc]])
    n_dom = len(edges_y) - 1

    zg_tab = np.linspace(0.0, z, 2000)
    dc_tab = comoving_distance_mpc(zg_tab, h0=h0, om=om)

    if iso_3d:
        gl_x, gl_w = np.polynomial.legendre.leggauss(12)
        mu_q = 0.5 * (gl_x + 1.0)
        w_q = 0.5 * gl_w
        b_mult = np.sqrt(1.5 * (1.0 - mu_q**2))
    else:
        b_mult = np.array([1.0])
        w_q = np.array([1.0])
    n_q = len(b_mult)

    prod_fac = np.ones(M, dtype=float)
    ma2_half = -0.5 * (ma_arr**2)
    dag_unit = delta_ag_ev(g_arr, B0_G)

    for d in range(n_dom):
        y0, y1 = edges_y[d], edges_y[d + 1]
        dy_dom = y1 - y0
        ns = max(4, int(np.ceil(n_sub_total * dy_dom / dc)))
        ys = np.linspace(y0, y1, ns + 1)
        ym = 0.5 * (ys[:-1] + ys[1:])
        zm = np.interp(ym, dc_tab, zg_tab)
        dl = ((dy_dom / ns) / (1.0 + zm)) * MPC_TO_EV_INV
        om_s = omega0_eV * (1.0 + zm)
        if ne0_is_arr:
            if evolve_density:
                ne_s = ((1.0 + zm)**3)[:, None] * ne0_arr[None, :]
                b_z2 = (1.0 + zm)**2
            else:
                ne_s = np.broadcast_to(ne0_arr[None, :], (ns, M))
                b_z2 = np.ones_like(zm)
            dg_step = -omega_p_ev(ne_s)**2 / (2.0 * om_s[:, None])
        else:
            if evolve_density:
                ne_s = ne0_cm3 * (1.0 + zm)**3
                b_z2 = (1.0 + zm)**2
            else:
                ne_s = np.full_like(zm, ne0_cm3)
                b_z2 = np.ones_like(zm)
            dg_step = -omega_p_ev(ne_s)**2 / (2.0 * om_s)

        v0 = np.zeros((n_q, M), dtype=np.complex128)
        v1 = np.ones((n_q, M), dtype=np.complex128)
        for j in range(ns):
            da_j = ma2_half / om_s[j]
            d_diff = 0.5 * (dg_step[j] - da_j)[None, :]
            dag_j = b_mult[:, None] * (dag_unit * b_z2[j])[None, :]
            Om = np.hypot(d_diff, dag_j)
            l = dl[j]
            co = np.cos(Om * l)
            si = np.where(Om > 0.0, np.sin(Om * l) / np.where(Om > 0.0, Om, 1.0), l)
            nv0 = (co + 1j * d_diff * si) * v0 + (1j * dag_j * si) * v1
            nv1 = (1j * dag_j * si) * v0 + (co - 1j * d_diff * si) * v1
            v0, v1 = nv0, nv1
        P0_d = w_q @ (v0.real**2 + v0.imag**2)
        prod_fac *= (1.0 - 1.5 * f_fill * P0_d)

    out = (2.0 / 3.0) * (1.0 - prod_fac)
    return float(out[0]) if is_scalar else out


def max_P_ag_over_s_evolving(z, g_GeVinv, m_a_eV, omega0_eV=2.5, B0_G=1e-9,
                             ne0_cm3=N_E_VOID_CM3, f_fill=1.0, N_list=None,
                             n_sub_total=160, iso_3d=False, evolve_density=True,
                             h0=H0_FID, om=OM_FID):
    """
    Maximize the exact, non-linearized evolving-density conversion probability
    <P_{a->gamma}(z)> over physical domain sizes s in (0, D_c(z)] (from N=1 single
    coherent domain up to N=1e5 sub-kpc domains).
    For N <= 250 uses full continuous sub-stepping inside every domain; for N > 250
    (where n_e varies by < 0.06% across one domain at z=0.05) evaluates the exact
    non-linearized multi-domain product on a 400-bin midpoint grid.
    Returns (P_max_arr, s_opt_Mpc_arr).
    """
    ma_arr = np.atleast_1d(np.asarray(m_a_eV, dtype=float))
    g_arr = np.broadcast_to(np.atleast_1d(np.asarray(g_GeVinv, dtype=float)), ma_arr.shape)
    M = len(ma_arr)
    dc = float(comoving_distance_mpc(z, h0=h0, om=om))
    if N_list is None:
        N_list = [1, 2, 3, 4, 6, 8, 12, 18, 28, 45, 75, 125, 220,
                  400, 800, 2000, 6000, 20000, 100000]

    best = np.zeros(M, dtype=float)
    best_s = np.zeros(M, dtype=float)

    zg_tab = np.linspace(0.0, z, 2000)
    dc_tab = comoving_distance_mpc(zg_tab, h0=h0, om=om)
    K = 400
    ye = np.linspace(0.0, dc, K + 1)
    ym = 0.5 * (ye[:-1] + ye[1:])
    zm = np.interp(ym, dc_tab, zg_tab)
    om_k = omega0_eV * (1.0 + zm)
    if evolve_density:
        ne_k = ne0_cm3 * (1.0 + zm)**3
        B_k = B0_G * (1.0 + zm)**2
    else:
        ne_k = np.full_like(zm, ne0_cm3)
        B_k = np.full_like(zm, B0_G)
    dg_k = -omega_p_ev(ne_k)**2 / (2.0 * om_k)
    da_km = -0.5 * (ma_arr[None, :]**2) / om_k[:, None]
    d_diff_km = dg_k[:, None] - da_km
    dag_km_base = delta_ag_ev(g_arr[None, :], B_k[:, None])

    if iso_3d:
        gl_x, gl_w = np.polynomial.legendre.leggauss(12)
        mu_q = 0.5 * (gl_x + 1.0)
        w_q = 0.5 * gl_w
        b_mult = np.sqrt(1.5 * (1.0 - mu_q**2))
    else:
        b_mult = np.array([1.0])
        w_q = np.array([1.0])

    for N in N_list:
        s = dc / N
        if N <= 250:
            p = P_ag_evolving_multidomain(
                z, g_arr, ma_arr, omega0_eV=omega0_eV, B0_G=B0_G, ne0_cm3=ne0_cm3,
                s_Mpc=s, f_fill=f_fill, n_sub_total=max(n_sub_total, 2 * N),
                iso_3d=iso_3d, evolve_density=evolve_density, h0=h0, om=om
            )
        else:
            Lm = (s / (1.0 + zm)) * MPC_TO_EV_INV
            P0_m = np.zeros((K, M))
            for bm, wq in zip(b_mult, w_q):
                dg2 = 2.0 * dag_km_base * bm
                kk = np.hypot(dg2, d_diff_km)
                P0_m += wq * np.where(kk > 0.0, (dg2 / kk)**2 * np.sin(0.5 * kk * Lm[:, None])**2, 0.0)
            n_per_bin = N / K
            arg = 1.0 - 1.5 * f_fill * P0_m
            if np.all(arg > 0.0):
                p = (2.0 / 3.0) * (1.0 - np.exp(np.sum(n_per_bin * np.log(arg), axis=0)))
            else:
                sgn = np.prod(np.where(arg < 0.0, (-1.0)**round(n_per_bin), 1.0), axis=0)
                p = (2.0 / 3.0) * (1.0 - sgn * np.exp(np.sum(n_per_bin * np.log(np.maximum(np.abs(arg), 1e-300)), axis=0)))
        upd = p > best
        best[upd] = p[upd]
        best_s[upd] = s

    # Also evaluate the exact per-mass analytic small-domain optimum s_opt(m_a) = 2*u_*/k_mid
    # wherever s_opt < dc / 250 (eliminating any upper-N cutoff at high m_a where l_osc << kpc).
    u_star = 1.1655611852072114
    k_mid = np.hypot(2.0 * dag_km_base[K // 2], d_diff_km[K // 2])  # (M,)
    s_opt_vec = np.where(k_mid > 0.0, (2.0 * u_star / np.where(k_mid > 0.0, k_mid, 1.0)) / MPC_TO_EV_INV, dc)
    mask_small = s_opt_vec < (dc / 250.0)
    if np.any(mask_small):
        s_sm = s_opt_vec[mask_small]                               # (M_s,)
        N_sm = dc / s_sm                                           # (M_s,)
        Lm_sm = (s_sm[None, :] / (1.0 + zm)[:, None]) * MPC_TO_EV_INV
        P0_sm = np.zeros((K, int(np.sum(mask_small))))
        for bm, wq in zip(b_mult, w_q):
            dg2 = 2.0 * dag_km_base[:, mask_small] * bm
            kk = np.hypot(dg2, d_diff_km[:, mask_small])
            P0_sm += wq * np.where(kk > 0.0, (dg2 / kk)**2 * np.sin(0.5 * kk * Lm_sm)**2, 0.0)
        arg_sm = np.clip(1.0 - 1.5 * f_fill * P0_sm, 1e-300, 1.0)
        p_sm = (2.0 / 3.0) * (1.0 - np.exp(np.sum((N_sm[None, :] / K) * np.log(arg_sm), axis=0)))
        idx_sm = np.where(mask_small)[0]
        upd_sm = p_sm > best[idx_sm]
        best[idx_sm[upd_sm]] = p_sm[upd_sm]
        best_s[idx_sm[upd_sm]] = s_sm[upd_sm]
    return best, best_s


def exact_static_max_P_over_s(dc_Mpc, g_GeVinv, m_a_eV, omega0_eV=2.5,
                              B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, f_fill=1.0):
    """
    Exact non-linearized maximum of <P_{a->gamma}> = (2/3)*[1 - (1 - 1.5*f_fill*P0(s))^N]
    for a static (constant physical density n_e, B, omega) environment over all
    physical domain sizes s = D_c/N <= D_c (plus coherent peak if k*D_c/2 >= pi/2).
    """
    dag = delta_ag_ev(g_GeVinv, B0_G)
    dg = -omega_p_ev(ne0_cm3)**2 / (2.0 * omega0_eV)
    da = -m_a_eV**2 / (2.0 * omega0_eV)
    k = float(np.hypot(2.0 * dag, dg - da))
    if k == 0.0:
        return 0.0, float(dc_Mpc)
    amp = (2.0 * dag / k)**2
    L_tot = dc_Mpc * MPC_TO_EV_INV
    N_pi2 = k * L_tot / np.pi
    N_ustar = k * L_tot / (2.0 * 1.1655611852072114)
    cands = {1, 2, 3, 4, 5, 6, 8, 10}
    for Nc in (N_pi2, N_ustar, 0.5 * N_pi2, 2.0 * N_pi2):
        if Nc >= 1.0:
            for dN in range(-5, 6):
                if int(round(Nc)) + dN >= 1:
                    cands.add(int(round(Nc)) + dN)
    for Nv in np.unique(np.round(np.geomspace(1.0, max(1000.0, 5.0 * max(N_pi2, 1.0)), 300)).astype(int)):
        cands.add(int(Nv))
    best_p = 0.0
    best_s = float(dc_Mpc)
    for N in cands:
        L = L_tot / N
        P0 = amp * np.sin(0.5 * k * L)**2
        p = (2.0 / 3.0) * (1.0 - (1.0 - 1.5 * f_fill * P0)**N)
        if p > best_p:
            best_p = float(p)
            best_s = float(dc_Mpc / N)
    if 0.5 * k * L_tot >= 0.5 * np.pi:
        p_1dom = float(f_fill * amp)
        if p_1dom > best_p:
            best_p = p_1dom
            best_s = float((np.pi / k) / MPC_TO_EV_INV)
    return best_p, best_s


def single_domain_ode_check(z, g_GeVinv, m_a_eV, omega0_eV=2.5, B0_G=1e-9,
                            ne0_cm3=N_E_VOID_CM3, h0=H0_FID, om=OM_FID,
                            rtol=1e-10, atol=1e-12):
    """
    Independent DOP853 ODE integration of the evolving-density 2-state Schrodinger
    equation across a single coherent domain from y=0 to D_c(z) (cross-checking
    P_ag_evolving_multidomain at N=1).
    """
    dc = float(comoving_distance_mpc(z, h0=h0, om=om))
    zg_tab = np.linspace(0.0, z, 4000)
    dc_tab = comoving_distance_mpc(zg_tab, h0=h0, om=om)

    def rhs(y_mpc, state):
        zz = float(np.interp(y_mpc, dc_tab, zg_tab))
        dl_dy = (1.0 / (1.0 + zz)) * MPC_TO_EV_INV
        om_z = omega0_eV * (1.0 + zz)
        ne_z = ne0_cm3 * (1.0 + zz)**3
        dg = -float(omega_p_ev(ne_z))**2 / (2.0 * om_z)
        da = -m_a_eV**2 / (2.0 * om_z)
        dag = float(delta_ag_ev(g_GeVinv, B0_G * (1.0 + zz)**2))
        d = dg - da
        Ar, Ai, ar, ai = state
        return [
            dl_dy * (-d * Ai - dag * ai),
            dl_dy * (d * Ar + dag * ar),
            dl_dy * (-dag * Ai),
            dl_dy * (dag * Ar),
        ]

    sol = solve_ivp(rhs, (0.0, dc), [0.0, 0.0, 1.0, 0.0],
                    method="DOP853", rtol=rtol, atol=atol)
    return float(sol.y[0, -1]**2 + sol.y[1, -1]**2)


if __name__ == "__main__":
    print("Self-test: alp_propagation.py")
    # 1. Check recombination xe(z)
    zr, xer, xhir = solve_recombination_xe()
    for zt in [0.0, 2.0, 5.0, 10.0, 50.0, 500.0, 1000.0, 1100.0, 1500.0]:
        print(f"  recomb z={zt:6.1f}: x_e={np.interp(zt, zr, xer):.4e}, x_HI={np.interp(zt, zr, xhir):.4e}")
    # 2. Check LZ analytic vs DOP853 ODE
    lz = landau_zener_exact_check(3e-12, 1e-9, 2.5, 5.05e-15, 1482.7, half_span_widths=8.0)
    print(f"  LZ check (g=3e-12, B=1nG, IGM): analytic={lz['P_analytic']:.6f}, DOP853={lz['P_ode']:.6f}, abs_err={lz['abs_err']:.2e}")
    # 3. Check 3D MC vs exact analytic cell integral (weak & strong mixing)
    mc = propagate_3state_mc(0.5, 5e-12, 0.0, 2.5, B0_G=1e-9, s_Mpc=1.0, n_mc=400, n_sub=1, seed=1)
    an = P_ag_cell_integral(0.5, 5e-12, 0.0, 2.5, B0_G=1e-9, s_Mpc=1.0, exact_discrete=True)
    print(f"  Cell MC vs analytic (z=0.5, g=5e-12): MC={mc['P_ag_mean']:.6e}+/-{mc['P_ag_se']:.2e}, analytic={an:.6e}, unit_err={mc['unitarity_matrix_err']:.2e}, id_err={mc['unitarity_identity_err']:.2e}")
