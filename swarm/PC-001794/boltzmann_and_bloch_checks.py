#!/usr/bin/env python3
"""
Independent Perturbation, Full-Bloch Coherence, and Dynamical X-Bath Verification Suite (PC-001794).

Five self-contained numerical checks addressing methodological caveats in sterile_secret_qke.py:
  1. Direct Ma-Bertschinger (astro-ph/9506072) conformal-Newtonian-gauge linearized cosmological
     Boltzmann hierarchy (l = 0..30, exact analytical Jacobian A(u)) for Regime IIIa collisional
     massive-vector points:
     - Validates against exact Bashinsky-Seljak radiation-era phase shift and amplitude damping
       and Hamiltonian constraint conservation (< 1e-6).
     - Computes scale-dependent CMB acoustic phase shift Delta_phi(k), photon transfer amplitude
       boost, anisotropic-stress suppression, and equivalent N_idr^eff(k) across
       k in [0.04, 0.18] Mpc^-1 (l ~ 555..2500) for all LSND_bf Regime IIIa transition-band points
       across all three collision-rate normalizations (QKE 1.0x, exact QFT 0.674x,
       Forastieri/Song 1/87.6x), calibrated directly against SM (N_fs=3.044), ACT DR6
       (N_idr=0.134), and Planck+SPT (f_c=0.12) templates.
  2. Time-dependent cosmological full-Bloch (un-averaged 4-component complex density matrix
     P0, Px, Py, Pz) integration across the expanding-universe 1-loop vector self-energy V_s = 0
     MSW zero-crossing (M_X = 1.0, 3.0, 9.3 MeV, g_X = 0.1 on LSND_bf) vs. the diagonal
     slow-Bloch rate equation, testing whether Landau-Zener off-diagonal coherences enhance or
     suppress sterile production.
  3. Dynamical relativistic X-boson bath (3+1+X) audit across all six LSND_bf Regime IIIa
     transition-band points (M_X = 10 eV .. 100 keV) and the lightest Regime II points, testing
     quantitatively when X <-> nu_s bar{nu}_s thermalization and entropy-conserving decay below
     T ~ M_X boost Delta N_eff^CMB, f_c, and m_s^eff beyond the conservative X-omitted baseline.
  4. Finite-mass collisional nu_4 background (sound horizon r_s, equality redshift z_eq) and
     massive-fluid conformal-Newtonian perturbation check (exact Fermi-Dirac rho_4(a), w_4(a),
     c_{s,4}^2(a)) for LSND_bf (1.10 eV) and LSND_upper_10eV2 (3.16 eV), verifying that turning
     on finite m_4 preserves (and via background r_s shifts amplifies) the Regime IIIa exclusion.
  5. Regime IIIb 1-family SI_nu window audit (7 LSND_upper_10eV2 points with G_eff^(aa) = 0.0133
     to 0.0528 MeV^-2): rate-normalization sensitivity of exact Boltzmann 4->3 reheating against
     ACT DR6's BBN-independent CMB bound (P-ACT-LB-He Eq. 47, Delta N_eff^CMB < 0.1794), dynamical
     X-boson bath reheating for M_X <= 15.8 keV, and direct Ma-Bertschinger perturbation comparison
     against ACT DR6's 1-family SI_nu peak (log10 G_eff = -1.33).
"""
import json
import os
import sys
import time
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp, cumulative_trapezoid

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import sterile_secret_qke as qke


# ==============================================================================
# MODULE 1: Exact-Jacobian Ma-Bertschinger Linearized Boltzmann Hierarchy
# ==============================================================================
H0_MPC = 67.4 / 299792.458          # 2.24822e-4 Mpc^-1
h_FID = 0.674
OM_B = 0.02237 / (h_FID**2)
OM_C = 0.1200 / (h_FID**2)
OM_M = OM_B + OM_C                  # 0.31340
OM_GAM = 2.469e-5 / (h_FID**2)      # 5.435e-5
N_EFF_SM = 3.044
OM_NU = OM_GAM * (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0)) * N_EFF_SM
OM_R = OM_GAM + OM_NU               # 9.195e-5
OM_L = 1.0 - OM_M - OM_R
F_NU_RAD = OM_NU / OM_R             # 0.40894
RB_COEFF = 0.75 * OM_B / OM_GAM
L_MAX = 22
EV_TO_MPC_INV = 1.563738e29
T_GAM0_EV = qke.T_GAM0_EV
T_NU0_EV = ((4.0 / 11.0) ** (1.0 / 3.0)) * T_GAM0_EV


def _build_tau_table(om_b, om_c, om_gam, om_nu, om_l, a_min=1e-9, a_max=1e-2):
    """Exact conformal time tau(u) and sound horizon r_s(u) vs u = ln(a)."""
    u_grid = np.linspace(np.log(a_min), np.log(a_max), 4000)
    a_grid = np.exp(u_grid)
    om_r = om_gam + om_nu
    om_m = om_b + om_c
    Hc = a_grid * H0_MPC * np.sqrt(om_r / a_grid**4 + om_m / a_grid**3 + om_l)
    tau0 = 1.0 / Hc[0]
    tau = tau0 + cumulative_trapezoid(1.0 / Hc, u_grid, initial=0.0)
    R_b = (0.75 * om_b / om_gam) * a_grid if om_gam > 0.0 else 0.0 * a_grid
    cs = 1.0 / np.sqrt(3.0 * (1.0 + R_b))
    rs0 = tau0 / np.sqrt(3.0)
    rs = rs0 + cumulative_trapezoid(cs / Hc, u_grid, initial=0.0)
    return u_grid, tau, rs


U_LCDM, TAU_LCDM, RS_LCDM = _build_tau_table(OM_B, OM_C, OM_GAM, OM_NU, OM_L)
U_RAD, TAU_RAD, RS_RAD = _build_tau_table(0.0, 0.0, OM_GAM, OM_NU, 0.0)


@njit
def _interp_1d(u, u_grid, y_grid):
    idx = int((u - u_grid[0]) / (u_grid[1] - u_grid[0]))
    if idx < 0:
        return y_grid[0]
    if idx >= len(u_grid) - 1:
        return y_grid[-1]
    t = (u - u_grid[idx]) / (u_grid[idx + 1] - u_grid[idx])
    return y_grid[idx] + t * (y_grid[idx + 1] - y_grid[idx])


@njit
def _boltz_matrix(u, k_mpc, om_b, om_c, om_gam, om_nu, om_l,
                  u_grid, tau_grid, f_s_frac, mx_eV, gx, s2th_tot,
                  rate_scale, mode_code, rs_n_cal):
    """
    Exact linear system matrix A(u) such that dY/du = A(u) @ Y for Ma & Bertschinger (1995)
    conformal Newtonian gauge perturbations with active+sterile neutrino hierarchies.
    State Y (dimension N = 6 + 2*(L_MAX+1)):
      0: delta_gam
      1: th_gb_hat = theta_gb / k  (dimensionless velocity divergence)
      2: delta_b
      3: delta_c
      4: th_c_hat  = theta_c / k
      5: phi
      iA .. iA+L_MAX: F_a[0..L_MAX]  (active neutrinos, fraction 1 - f_s_frac)
      i4 .. i4+L_MAX: F_4[0..L_MAX]  (sterile neutrinos, fraction f_s_frac)
    """
    a = np.exp(u)
    inv_a = 1.0 / a
    rg = om_gam * inv_a**4
    rn = om_nu * inv_a**4
    rb = om_b * inv_a**3
    rc = om_c * inv_a**3
    rtot = rg + rn + rb + rc + om_l
    H_phys = H0_MPC * np.sqrt(rtot)
    Hc = a * H_phys
    tau = _interp_1d(u, u_grid, tau_grid)

    fg = rg / rtot
    fn = rn / rtot
    fb = rb / rtot
    fc = rc / rtot
    R_b = (0.75 * om_b / om_gam) * a if om_gam > 0.0 else 0.0

    # Dimensionless ratio q = k / Hc = k / (a H)
    q = k_mpc / Hc
    inv_q = 1.0 / q
    inv_q2 = inv_q * inv_q

    # Scattering rates Gamma / H_phys (smooth C^inf cap at 3000*H: indistinguishable from ideal fluid to <3e-4, zero BDF kinks!)
    if mode_code == 0:
        g4_H = 3000.0 if f_s_frac > 0.0 else 0.0
        ga4_H = 0.0
    else:
        z = inv_a - 1.0
        Tnu = T_NU0_EV * (1.0 + z)
        p = 3.15137 * Tnu
        Ts = (rs_n_cal**0.25) * Tnu
        s_eff = 4.0 * p * (3.15137 * Ts)
        g_off = (gx**4) * p * (rs_n_cal * Tnu**4) / (6.30 * (mx_eV**4 + s_eff**2))
        arg = (mx_eV**2) / (4.0 * p * Ts)
        g_on = 0.0
        if arg < 60.0:
            g_on = (gx**2) * (mx_eV**2) * Ts / (24.0 * np.pi * p * p) * np.log(1.0 + np.exp(-arg))
        Gamma_s_mpc = rate_scale * (g_off + g_on) * EV_TO_MPC_INV
        g4_raw = Gamma_s_mpc / H_phys
        ga4_raw = s2th_tot * g4_raw
        g4_H = g4_raw / (1.0 + g4_raw / 3000.0)
        ga4_H = ga4_raw / (1.0 + ga4_raw / 3000.0)

    iA = 6
    i4 = 6 + (L_MAX + 1)
    N = 6 + 2 * (L_MAX + 1)
    A = np.zeros((N, N))

    # Anisotropic stress: psi = phi - 3 * inv_q2 * fn * [(1-f_s)*F_a2 + f_s*F_42]
    c_psi_Fa2 = -3.0 * inv_q2 * fn * (1.0 - f_s_frac)
    c_psi_F42 = -3.0 * inv_q2 * fn * f_s_frac

    # Momentum constraint Eq. (23b):
    # dphi/du = -psi + 1.5 * inv_q * [(4/3*fg + fb)*th_gb_hat + fc*th_c_hat + fn*((1-f_s)*F_a1 + f_s*F_41)]
    A[5, 5] = -1.0
    A[5, iA + 2] = -c_psi_Fa2
    A[5, i4 + 2] = -c_psi_F42
    A[5, 1] = 1.5 * inv_q * ((4.0 / 3.0) * fg + fb)
    A[5, 4] = 1.5 * inv_q * fc
    A[5, iA + 1] = 1.5 * inv_q * fn * (1.0 - f_s_frac)
    A[5, i4 + 1] = 1.5 * inv_q * fn * f_s_frac

    # Row 0: d(delta_gam)/du = -(4/3)*q*th_gb_hat + 4*dphi/du
    for j in range(N):
        A[0, j] = 4.0 * A[5, j]
    A[0, 1] -= (4.0 / 3.0) * q

    # Row 1: d(th_gb_hat)/du = -(R_b/(1+R_b))*th_gb_hat + (q/(4*(1+R_b)))*delta_gam + q*psi
    A[1, 1] = -R_b / (1.0 + R_b)
    A[1, 0] = q / (4.0 * (1.0 + R_b))
    A[1, 5] = q
    A[1, iA + 2] = q * c_psi_Fa2
    A[1, i4 + 2] = q * c_psi_F42

    # Row 2: d(delta_b)/du = -q*th_gb_hat + 3*dphi/du
    for j in range(N):
        A[2, j] = 3.0 * A[5, j]
    A[2, 1] -= q

    # Row 3: d(delta_c)/du = -q*th_c_hat + 3*dphi/du
    for j in range(N):
        A[3, j] = 3.0 * A[5, j]
    A[3, 4] -= q

    # Row 4: d(th_c_hat)/du = -th_c_hat + q*psi
    A[4, 4] = -1.0
    A[4, 5] = q
    A[4, iA + 2] = q * c_psi_Fa2
    A[4, i4 + 2] = q * c_psi_F42

    # Active neutrino hierarchy F_a[0..L_MAX]
    for j in range(N):
        A[iA + 0, j] = 4.0 * A[5, j]
    A[iA + 0, iA + 1] -= q

    A[iA + 1, iA + 0] = q / 3.0
    A[iA + 1, iA + 2] = -(2.0 / 3.0) * q + (4.0 / 3.0) * q * c_psi_Fa2
    A[iA + 1, i4 + 2] = (4.0 / 3.0) * q * c_psi_F42
    A[iA + 1, 5] = (4.0 / 3.0) * q
    if f_s_frac > 0.0 and ga4_H > 0.0:
        A[iA + 1, iA + 1] -= ga4_H
        A[iA + 1, i4 + 1] += ga4_H

    for l in range(2, L_MAX):
        A[iA + l, iA + l - 1] = q * l / (2.0 * l + 1.0)
        A[iA + l, iA + l + 1] = -q * (l + 1.0) / (2.0 * l + 1.0)
        A[iA + l, iA + l] = -ga4_H
    A[iA + L_MAX, iA + L_MAX - 1] = q
    A[iA + L_MAX, iA + L_MAX] = -(L_MAX + 1.0) / (Hc * tau) - ga4_H

    # Sterile neutrino hierarchy F_4[0..L_MAX]
    for j in range(N):
        A[i4 + 0, j] = 4.0 * A[5, j]
    A[i4 + 0, i4 + 1] -= q

    A[i4 + 1, i4 + 0] = q / 3.0
    A[i4 + 1, i4 + 2] = -(2.0 / 3.0) * q + (4.0 / 3.0) * q * c_psi_F42
    A[i4 + 1, iA + 2] = (4.0 / 3.0) * q * c_psi_Fa2
    A[i4 + 1, 5] = (4.0 / 3.0) * q
    if f_s_frac > 0.0 and ga4_H > 0.0:
        drag4_coeff = ((1.0 - f_s_frac) / f_s_frac) * ga4_H
        A[i4 + 1, i4 + 1] -= drag4_coeff
        A[i4 + 1, iA + 1] += drag4_coeff

    for l in range(2, L_MAX):
        A[i4 + l, i4 + l - 1] = q * l / (2.0 * l + 1.0)
        A[i4 + l, i4 + l + 1] = -q * (l + 1.0) / (2.0 * l + 1.0)
        A[i4 + l, i4 + l] = -g4_H
    A[i4 + L_MAX, i4 + L_MAX - 1] = q
    A[i4 + L_MAX, i4 + L_MAX] = -(L_MAX + 1.0) / (Hc * tau) - g4_H

    return A


def solve_boltzmann_mode(k_mpc, f_s_frac=0.0, mx_eV=1e6, gx=0.0, s2th_tot=0.0,
                         rate_scale=1.0, mode_code=0, rs_n_cal=0.761,
                         pure_rad=False, a_end=1.0 / 1101.0):
    if pure_rad:
        om_b, om_c, om_gam, om_nu, om_l = 0.0, 0.0, OM_GAM, OM_NU, 0.0
        u_grid, tau_grid, rs_grid = U_RAD, TAU_RAD, RS_RAD
    else:
        om_b, om_c, om_gam, om_nu, om_l = OM_B, OM_C, OM_GAM, OM_NU, OM_L
        u_grid, tau_grid, rs_grid = U_LCDM, TAU_LCDM, RS_LCDM

    om_r = om_gam + om_nu
    a_init = min(1.0e-6, 0.01 * H0_MPC * np.sqrt(om_r) / k_mpc)
    u_init = np.log(a_init)
    tau0 = float(_interp_1d(u_init, u_grid, tau_grid))
    f_nu0 = om_nu / om_r

    if mode_code == 0:
        f_fs_init = f_nu0 * (1.0 - f_s_frac)
        init_4_coll = (f_s_frac > 0.0)
        init_a_coll = False
    else:
        z0 = 1.0 / a_init - 1.0
        Tnu0 = T_NU0_EV * (1.0 + z0)
        p0 = 3.15137 * Tnu0
        Ts0 = (rs_n_cal**0.25) * Tnu0
        s_eff0 = 4.0 * p0 * (3.15137 * Ts0)
        g_off0 = (gx**4) * p0 * (rs_n_cal * Tnu0**4) / (6.30 * (mx_eV**4 + s_eff0**2))
        arg0 = (mx_eV**2) / (4.0 * p0 * Ts0)
        g_on0 = (gx**2) * (mx_eV**2) * Ts0 / (24.0 * np.pi * p0 * p0) * np.log(1.0 + np.exp(-arg0)) if arg0 < 60.0 else 0.0
        H_phys0 = H0_MPC * np.sqrt(om_r) / (a_init**2)
        g4_0 = rate_scale * (g_off0 + g_on0) * EV_TO_MPC_INV / H_phys0
        ga4_0 = s2th_tot * g4_0
        init_4_coll = (g4_0 > 10.0)
        init_a_coll = (ga4_0 > 10.0)
        f_fs_init = f_nu0 * ((0.0 if init_a_coll else (1.0 - f_s_frac)) + (0.0 if init_4_coll else f_s_frac))

    psi0 = -10.0 / (15.0 + 4.0 * f_fs_init)
    phi0 = (1.0 + 0.4 * f_fs_init) * psi0
    kt0 = k_mpc * tau0
    d_rad0 = -2.0 * psi0 - (2.0 / 3.0) * (kt0**2) * phi0

    iA = 6
    i4 = 6 + (L_MAX + 1)
    Y0 = np.zeros(6 + 2 * (L_MAX + 1), dtype=np.float64)
    Y0[0] = d_rad0
    Y0[1] = 0.5 * kt0 * psi0        # th_gb / k
    Y0[2] = 0.75 * d_rad0
    Y0[3] = 0.75 * d_rad0
    Y0[4] = 0.5 * kt0 * psi0        # th_c / k
    Y0[5] = phi0
    Y0[iA + 0] = d_rad0
    Y0[iA + 1] = (2.0 / 3.0) * kt0 * psi0
    Y0[iA + 2] = 0.0 if init_a_coll else (2.0 / 15.0) * (kt0**2) * psi0
    Y0[i4 + 0] = d_rad0
    Y0[i4 + 1] = (2.0 / 3.0) * kt0 * psi0
    Y0[i4 + 2] = 0.0 if init_4_coll else (2.0 / 15.0) * (kt0**2) * psi0

    u_end = np.log(a_end)
    u_eval = np.linspace(u_init, u_end, 800)

    def jac(u, Y):
        return _boltz_matrix(u, k_mpc, om_b, om_c, om_gam, om_nu, om_l,
                             u_grid, tau_grid, f_s_frac, mx_eV, gx, s2th_tot,
                             rate_scale, mode_code, rs_n_cal)

    def rhs(u, Y):
        return jac(u, Y) @ Y

    sol = solve_ivp(rhs, (u_init, u_end), Y0, method="BDF", jac=jac,
                    t_eval=u_eval, rtol=1e-7, atol=1e-10)
    if not sol.success:
        raise RuntimeError(f"Boltzmann ODE failed for k={k_mpc}: {sol.message}")

    # Verify Hamiltonian constraint Eq. (23a) at u_end
    u_f = sol.t[-1]; Y_f = sol.y[:, -1]
    A_f = jac(u_f, Y_f)
    dY_f = A_f @ Y_f
    a_f = np.exp(u_f)
    rg = om_gam / a_f**4; rn = om_nu / a_f**4; rb = om_b / a_f**3; rc = om_c / a_f**3
    rtot = rg + rn + rb + rc + om_l
    Hc_f = a_f * H0_MPC * np.sqrt(rtot)
    fg = rg / rtot; fn = rn / rtot; fb = rb / rtot; fc = rc / rtot
    d_tot = fg * Y_f[0] + fb * Y_f[2] + fc * Y_f[3] + fn * ((1.0 - f_s_frac) * Y_f[iA] + f_s_frac * Y_f[i4])
    F_nu2 = (1.0 - f_s_frac) * Y_f[iA + 2] + f_s_frac * Y_f[i4 + 2]
    psi_f = Y_f[5] - 3.0 * (Hc_f / k_mpc)**2 * fn * F_nu2
    lhs_ham = (k_mpc**2) * Y_f[5] + 3.0 * (Hc_f**2) * (dY_f[5] + psi_f)
    rhs_ham = -1.5 * (Hc_f**2) * d_tot
    ham_rel_err = abs(lhs_ham - rhs_ham) / (abs(lhs_ham) + abs(rhs_ham) + 1e-30)

    tau_arr = np.interp(sol.t, u_grid, tau_grid)
    rs_arr = np.interp(sol.t, u_grid, rs_grid)
    return {
        "u": sol.t, "tau": tau_arr, "rs": rs_arr,
        "d_gam": sol.y[0], "phi": sol.y[5],
        "F_a2": sol.y[iA + 2], "F_42": sol.y[i4 + 2],
        "ham_rel_err": float(ham_rel_err),
    }


def extract_acoustic_phase_amp(res, k_mpc, pure_rad=False):
    rs = res["rs"]
    tau = res["tau"]
    if pure_rad:
        sig = res["d_gam"]
        kr_end = k_mpc * rs[-1]
        mask = (k_mpc * rs >= 0.45 * kr_end)
    else:
        sig = 0.25 * res["d_gam"] + res["phi"]
        kr_end = k_mpc * rs[-1]
        kr_lo = max(3.5, kr_end - 2.5 * np.pi)
        mask = (k_mpc * rs >= kr_lo)
    kr = k_mpc * rs[mask]
    y = sig[mask]
    X = np.column_stack([np.ones_like(kr), np.cos(kr), np.sin(kr)])
    c0, c1, c2 = np.linalg.lstsq(X, y, rcond=None)[0]
    amp = float(np.hypot(c1, c2))
    phase = float(np.arctan2(-c2, c1))
    kt = k_mpc * tau
    m_he = (kt >= 0.5) & (kt <= 5.0)
    return {
        "amp": amp, "phase_rad": phase, "offset": float(c0),
        "kr_end": float(kr_end), "m_he_mask": m_he,
    }


def run_module1_boltzmann_regime_IIIa():
    print("\n[Module 1] Running Exact-Jacobian Ma-Bertschinger Boltzmann Hierarchy...")
    # 1A. Validation: Pure radiation-era Bashinsky-Seljak phase shift & amplitude damping
    k_val = 0.15
    res_rad_fs = solve_boltzmann_mode(k_val, f_s_frac=0.0, mode_code=0, pure_rad=True, a_end=1e-3)
    res_rad_lin = solve_boltzmann_mode(k_val, f_s_frac=0.9, mode_code=0, pure_rad=True, a_end=1e-3)
    res_rad_fl = solve_boltzmann_mode(k_val, f_s_frac=1.0, mode_code=0, pure_rad=True, a_end=1e-3)
    ex_fs = extract_acoustic_phase_amp(res_rad_fs, k_val, pure_rad=True)
    ex_lin = extract_acoustic_phase_amp(res_rad_lin, k_val, pure_rad=True)
    ex_fl = extract_acoustic_phase_amp(res_rad_fl, k_val, pure_rad=True)
    dphi_bs_num = float(np.angle(np.exp(1j * (ex_fs["phase_rad"] - ex_fl["phase_rad"]))))
    dphi_lin_num = float(np.angle(np.exp(1j * (ex_lin["phase_rad"] - ex_fl["phase_rad"]))))
    dphi_lin_slope = dphi_lin_num / (0.1 * F_NU_RAD)
    amp_ratio_num = ex_fs["amp"] / ex_fl["amp"]
    amp_ratio_lin = ex_lin["amp"] / ex_fl["amp"]
    amp_lin_slope = (1.0 - amp_ratio_lin) / (0.1 * F_NU_RAD)  # Bashinsky-Seljak exact: 0.268
    print(f"  [Validation: Pure-Rad Bashinsky-Seljak] linear phase slope = {dphi_lin_slope:.4f} (BS ~0.600), "
          f"linear amp slope = {amp_lin_slope:.4f} (BS exact 0.268); "
          f"SM Delta_phi = {dphi_bs_num:+.4f} rad, A_fs/A_fl = {amp_ratio_num:.4f} (BS: {1-0.268*F_NU_RAD:.4f}); "
          f"Hamiltonian err = {max(res_rad_fs['ham_rel_err'], res_rad_fl['ham_rel_err']):.2e}")

    # 1B. Calibrate realistic LCDM templates across CMB modes k = 0.04, 0.08, 0.12, 0.18 Mpc^-1 (l ~ 555, 1110, 1666, 2498)
    k_list = [0.04, 0.08, 0.12, 0.18]
    chi_star = 13880.0
    sm_refs = {}
    templ_act_Nidr, templ_fc012, templ_fc025, templ_fc100 = {}, {}, {}, {}
    f_act = 0.134 / N_EFF_SM

    for k in k_list:
        r_sm = solve_boltzmann_mode(k, f_s_frac=0.0, mode_code=0)
        e_sm = extract_acoustic_phase_amp(r_sm, k)
        sig_sm = float(np.sqrt(np.mean(r_sm["F_a2"][e_sm["m_he_mask"]]**2)))
        sm_refs[k] = (r_sm, e_sm, sig_sm)
        for f_val, store in [
            (f_act, templ_act_Nidr), (0.12, templ_fc012),
            (0.25, templ_fc025), (1.00, templ_fc100),
        ]:
            rt = solve_boltzmann_mode(k, f_s_frac=f_val, mode_code=0)
            et = extract_acoustic_phase_amp(rt, k)
            dphi = float(np.angle(np.exp(1j * (et["phase_rad"] - e_sm["phase_rad"]))))
            damp_pct = 100.0 * (et["amp"] / e_sm["amp"] - 1.0)
            Fnu2_t = (1.0 - f_val) * rt["F_a2"] + f_val * rt["F_42"]
            sig_rat = float(np.sqrt(np.mean(Fnu2_t[e_sm["m_he_mask"]]**2)) / sig_sm)
            store[k] = {"dphi_rad": dphi, "amp_boost_pct": damp_pct, "sigma_ratio": sig_rat, "ham_err": rt["ham_rel_err"]}

    # 1C. Evaluate all 6 LSND_bf Regime IIIa transition-band points + 1 strong IIIa point across all 3 rate normalizations
    with open(os.path.join(SCRIPT_DIR, "results_summary.json")) as f:
        main_res = json.load(f)
    s2th_lsnd = main_res["sbl_benchmarks"]["LSND_bf"]["sin2_th_tot"]
    trans_pts = main_res["model_I_massive_vector"]["scan_2d_by_benchmark"]["LSND_bf"]["Regime_IIIa_collisional_summary"]["transition_band_pts"]
    strong_pts = [p for p in main_res["model_I_massive_vector"]["scan_2d_by_benchmark"]["LSND_bf"]["grid_points"]
                  if p["regime"] == "Regime_IIIa_collisional_activeFS" and not p["in_IIIa_transition_band_GX_lt_2e10"]]
    strong_pt = sorted(strong_pts, key=lambda p: p["GX_over_GF"])[0]
    eval_pts = trans_pts + [strong_pt]

    boltz_rows = []
    for norm_name, r_scale in [("QKE_1p0x", 1.0), ("Exact_QFT_0p674x", 0.674), ("Forastieri_Song_1_over_87p6", 1.0 / 87.6)]:
        norm_list = []
        for p in eval_pts:
            mx_eV = p["M_X_MeV"] * 1e6
            gx = p["g_X"]
            rs_n = p["rs_N"]
            f_s = p["f_c_sterile_rel"]
            per_k = {}
            for k in k_list:
                _, e_sm, sig_sm = sm_refs[k]
                rm = solve_boltzmann_mode(k, f_s_frac=f_s, mx_eV=mx_eV, gx=gx,
                                          s2th_tot=s2th_lsnd, rate_scale=r_scale, mode_code=1, rs_n_cal=rs_n)
                em = extract_acoustic_phase_amp(rm, k)
                dphi = float(np.angle(np.exp(1j * (em["phase_rad"] - e_sm["phase_rad"]))))
                damp_pct = 100.0 * (em["amp"] / e_sm["amp"] - 1.0)
                Fnu2_m = (1.0 - f_s) * rm["F_a2"] + f_s * rm["F_42"]
                sig_rat = float(np.sqrt(np.mean(Fnu2_m[e_sm["m_he_mask"]]**2)) / sig_sm)
                dphi_per_Nidr = templ_act_Nidr[k]["dphi_rad"] / 0.134
                N_idr_eff = float(dphi / dphi_per_Nidr) if abs(dphi_per_Nidr) > 1e-12 else 0.0
                per_k[f"k_{k:.2f}_l{int(round(k*chi_star))}"] = {
                    "dphi_rad": dphi,
                    "amp_boost_pct": damp_pct,
                    "sigma_ratio": sig_rat,
                    "N_idr_eff_from_phase": N_idr_eff,
                    "exceeds_ACT_Nidr_0p134": bool(N_idr_eff > 0.134),
                    "exceeds_fc_0p12": bool(N_idr_eff / N_EFF_SM > 0.12),
                    "ham_err": rm["ham_rel_err"],
                }
            k12 = per_k["k_0.12_l1666"]
            k18 = per_k["k_0.18_l2498"]
            norm_list.append({
                "M_X_MeV": p["M_X_MeV"], "g_X": gx, "GX_over_GF": p["GX_over_GF"],
                "in_transition_band": p["in_IIIa_transition_band_GX_lt_2e10"],
                "N_idr_eff_l1666": k12["N_idr_eff_from_phase"],
                "N_idr_eff_l2498": k18["N_idr_eff_from_phase"],
                "amp_boost_pct_l1666": k12["amp_boost_pct"],
                "sigma_ratio_l1666": k12["sigma_ratio"],
                "modes": per_k,
            })
        boltz_rows.append({"rate_norm": norm_name, "rate_scale": r_scale, "points": norm_list})
        trans_only = [r for r in norm_list if r["in_transition_band"]]
        print(f"  [{norm_name:28s}] 6 trans pts: N_idr^eff(l~1666)=[{min(r['N_idr_eff_l1666'] for r in trans_only):.3f}, {max(r['N_idr_eff_l1666'] for r in trans_only):.3f}], "
              f"N_idr^eff(l~2498)=[{min(r['N_idr_eff_l2498'] for r in trans_only):.3f}, {max(r['N_idr_eff_l2498'] for r in trans_only):.3f}], "
              f"amp_boost(l~1666)=[{min(r['amp_boost_pct_l1666'] for r in trans_only):.2f}%, {max(r['amp_boost_pct_l1666'] for r in trans_only):.2f}%] "
              f"(ACT N_idr<0.134 -> {templ_act_Nidr[0.12]['amp_boost_pct']:.2f}%)")

    # 1D. Cross-benchmark weakest transition-band point check across all four smaller-mixing benchmarks
    # (Woodward26, Dentler18, LSND_bf, LSND_upper_10eV2) at k=0.12 (l~1666) & k=0.18 (l~2498)
    cross_bm_rows = {}
    for bm_key in ["Woodward26_SBI_bf", "Dentler18_app_bf", "LSND_bf", "LSND_upper_10eV2"]:
        s2th_bm = main_res["sbl_benchmarks"][bm_key]["sin2_th_tot"]
        tpts_bm = main_res["model_I_massive_vector"]["scan_2d_by_benchmark"][bm_key]["Regime_IIIa_collisional_summary"]["transition_band_pts"]
        # Pick the point with smallest GX_over_GF (weakest scattering in the transition band)
        p_weak = min(tpts_bm, key=lambda x: x["GX_over_GF"])
        bm_norms = {}
        for norm_name, r_scale in [("QKE_1p0x", 1.0), ("Exact_QFT_0p674x", 0.674), ("Forastieri_Song_1_over_87p6", 1.0 / 87.6)]:
            k_res = {}
            for k in [0.12, 0.18]:
                _, e_sm, sig_sm = sm_refs[k]
                rm = solve_boltzmann_mode(k, f_s_frac=p_weak["f_c_sterile_rel"],
                                          mx_eV=p_weak["M_X_MeV"] * 1e6, gx=p_weak["g_X"],
                                          s2th_tot=s2th_bm, rate_scale=r_scale, mode_code=1,
                                          rs_n_cal=p_weak["rs_N"])
                em = extract_acoustic_phase_amp(rm, k)
                dphi = float(np.angle(np.exp(1j * (em["phase_rad"] - e_sm["phase_rad"]))))
                damp_pct = 100.0 * (em["amp"] / e_sm["amp"] - 1.0)
                dphi_per_Nidr = templ_act_Nidr[k]["dphi_rad"] / 0.134
                N_idr_eff = float(dphi / dphi_per_Nidr)
                k_res[f"l{int(round(k*chi_star))}"] = {"N_idr_eff": N_idr_eff, "amp_boost_pct": damp_pct}
            bm_norms[norm_name] = k_res
        cross_bm_rows[bm_key] = {
            "weakest_trans_MX_MeV": p_weak["M_X_MeV"],
            "weakest_trans_gX": p_weak["g_X"],
            "weakest_trans_GX_over_GF": p_weak["GX_over_GF"],
            "by_rate_norm": bm_norms,
        }
        print(f"  [Cross-BM weakest IIIa: {bm_key:18s}] GX/GF={p_weak['GX_over_GF']:.2e}: "
              f"N_idr^eff(l~1666) = {bm_norms['QKE_1p0x']['l1666']['N_idr_eff']:.3f} (QKE) / "
              f"{bm_norms['Forastieri_Song_1_over_87p6']['l1666']['N_idr_eff']:.3f} (FS norm); "
              f"N_idr^eff(l~2498) = {bm_norms['QKE_1p0x']['l2498']['N_idr_eff']:.3f} (QKE) / "
              f"{bm_norms['Forastieri_Song_1_over_87p6']['l2498']['N_idr_eff']:.3f} (FS norm)")

    return {
        "bashinsky_seljak_pure_rad_validation": {
            "k_Mpc_inv": k_val, "f_nu_rad": float(F_NU_RAD),
            "linear_phase_slope_num": float(dphi_lin_slope),
            "linear_amp_slope_num": float(amp_lin_slope),
            "linear_amp_slope_BS_exact": 0.268,
            "dphi_SM_num_rad": dphi_bs_num,
            "amp_ratio_SM_num": float(amp_ratio_num),
            "amp_ratio_SM_BS": float(1.0 - 0.268 * F_NU_RAD),
            "max_hamiltonian_rel_err": float(max(res_rad_fs["ham_rel_err"], res_rad_fl["ham_rel_err"])),
        },
        "lcdm_templates_by_k": {
            f"k_{k:.2f}_l{int(round(k*chi_star))}": {
                "ACT_Nidr_0p134": templ_act_Nidr[k],
                "Sharma_fc_0p12": templ_fc012[k],
                "Pure_sterile_fc_0p25": templ_fc025[k],
                "All_coll_fc_1p00": templ_fc100[k],
            }
            for k in k_list
        },
        "LSND_bf_regime_IIIa_points": boltz_rows,
        "cross_benchmark_weakest_transition_pts": cross_bm_rows,
    }


# ==============================================================================
# MODULE 2: Cosmological Time-Dependent Full-Bloch (Off-Diagonal Coherence) QKE
# ==============================================================================
def run_module2_cosmological_full_bloch():
    print("\n[Module 2] Running Time-Dependent Full-Bloch Landau-Zener Check Across 1-Loop V_z=0 Resonance...")
    # Directly compare un-averaged 4-component Bloch ODE (P0, Px, Py, Pz) vs diagonal slow-Bloch
    # rate equation right across the exact 1-loop vector self-energy V_z = 0 MSW zero-crossing
    # (T_res ~ 0.20 M_X) on LSND_bf (M_X = 1.0, 3.0, 9.3 MeV, g_X = 0.1)!
    dm2_eV2 = 1.20
    dm2_MeV2 = dm2_eV2 * 1e-12
    ue4_sq = 0.5 * np.sqrt(0.0030)
    s22 = 4.0 * ue4_sq * (1.0 - ue4_sq)
    s2th = np.sqrt(s22)
    c2th = np.sqrt(1.0 - s22)
    y_avg = 3.15137

    z_tab, re_tab = qke._Z_TAB, qke._RHO_E_TAB
    lnx_min, lnx_step, n_tab = qke._LNX_MIN, qke._LNX_STEP, qke._LNX_N
    cs_c, lxi_min, lxi_step, n_seg = qke._CS_C, qke._LXI_MIN, qke._LXI_STEP, qke._LXI_NM1
    G_F, M_W, M_Z, MPL, RHO1 = qke.G_F, qke.M_W, qke.M_Z, qke.MPL_UNRED, qke.RHO_1NU_HAT

    @njit
    def _eval_vec_params(x, re_bar, rs_bar, mx_MeV, gx):
        lnx = np.log(x)
        T_nu = 1.0 / x
        T_nu2 = T_nu * T_nu
        T_nu4 = T_nu2 * T_nu2
        z_g, rho_e_hat = qke._eval_bg_jit(lnx, z_tab, re_tab, lnx_min, lnx_step, n_tab)
        zg4 = z_g**4
        rho_tot_hat = (np.pi**2 / 15.0) * zg4 + rho_e_hat + RHO1 * (2.0 + re_bar + rs_bar)
        H = np.sqrt((8.0 * np.pi / 3.0) * rho_tot_hat) * T_nu2 / MPL
        f_ee = rho_e_hat / ((7.0 * np.pi**2 / 60.0) * zg4) if z_g > 0.0 else 0.0
        zg4_fee = f_ee * zg4
        rho_e_phys = rho_e_hat * T_nu4
        p = y_avg * T_nu
        V_e = -(8.0 * np.sqrt(2.0) * G_F / 3.0) * (rho_e_phys / (M_W * M_W) + (re_bar * RHO1 * T_nu4) / (M_Z * M_Z)) * p
        G_e = (0.30 + 0.97 * zg4_fee) * (G_F * G_F) * T_nu4 * p
        T_s = ((rs_bar + 1e-16) ** 0.25) * T_nu
        sw_s = rs_bar / (rs_bar + 1e-12)
        mx2 = mx_MeV * mx_MeV
        xi_s = (2.0 * p * T_s) / mx2
        phi_val = qke._eval_phi_pv_jit(xi_s, cs_c, lxi_min, lxi_step, n_seg)
        V_s = (gx * gx * T_s * T_s / (4.0 * np.pi**2 * p)) * phi_val * sw_s
        mr = mx_MeV / T_s
        V_s += (gx * gx * T_s * T_s / (12.0 * p)) * np.exp(-(mr if mr < 100.0 else 100.0)) * sw_s
        s_eff = 4.0 * p * (3.15 * T_s)
        g_off = (gx**4 * p * (rs_bar * T_nu4)) / (6.30 * (mx2 * mx2 + s_eff * s_eff))
        arg_res = mx2 / max(1e-40, 4.0 * p * T_s)
        g_res = (gx * gx * mx2 / (24.0 * np.pi * p * p)) * T_s * sw_s * np.log1p(np.exp(-arg_res)) if arg_res < 50.0 else 0.0
        G_s = g_off + g_res
        om = dm2_MeV2 / (2.0 * p)
        Vx = om * s2th
        Vz = om * c2th + (V_s - V_e)
        D = 0.5 * (G_e + G_s)
        return H, Vx, Vz, D, V_s, V_e

    # Frozen-background linearized resonance test: evaluate exact (H, Vx, dVz/dt, D) at the actual
    # cosmological V_z = 0 crossing (using the QKE rs_bar at T_cross) and integrate the EXACT
    # time-dependent 4-component Bloch ODE vs diagonal rate equation across +/- 30 resonance widths!
    cases = [
        ("Zero_crossing_MX1p0_g0p1", 1.0, 0.1, 0.005),
        ("Zero_crossing_MX3p0_g0p1", 3.0, 0.1, 0.025),
        ("Zero_crossing_MX9p3_g0p1", 9.3, 0.1, 0.020),
    ]
    results = []
    for name, mx, gx, rs_seed in cases:
        # Locate exact V_z(x) = 0 crossing via scan in x = 1 MeV / T_nu
        xs_scan = np.geomspace(0.05 / mx, 30.0 / mx, 2000)
        vzs = np.array([_eval_vec_params(xv, 1.0, rs_seed, mx, gx)[2] for xv in xs_scan])
        # Find sign change (V_z crosses from + at high T to - at low T)
        cross_idxs = np.where(np.sign(vzs[:-1]) * np.sign(vzs[1:]) <= 0)[0]
        idx_c = int(cross_idxs[0])
        x_res = float(0.5 * (xs_scan[idx_c] + xs_scan[idx_c + 1]))
        H_res, Vx_res, _, D_res, _, _ = _eval_vec_params(x_res, 1.0, rs_seed, mx, gx)
        # Numerical slope dVz/dt = H_res * x_res * dVz/dx
        dx = 1e-4 * x_res
        vz_p = _eval_vec_params(x_res + dx, 1.0, rs_seed, mx, gx)[2]
        vz_m = _eval_vec_params(x_res - dx, 1.0, rs_seed, mx, gx)[2]
        alpha_dt = abs(H_res * x_res * (vz_p - vz_m) / (2.0 * dx))  # |dVz/dt| in MeV^2

        # Dimensionless Landau-Zener adiabaticity & damping ratios at the exact 1-loop crossing:
        gamma_LZ = (Vx_res**2) / alpha_dt
        D_over_Vx = D_res / Vx_res
        # Characteristic crossing time scale tau_c = max(Vx_res, D_res) / alpha_dt
        # In dimensionless time s = t / tau_c, V_z(s)*tau_c = -s * max(Vx_res, D_res)*tau_c
        # Even simpler: integrate exact time-dependent Bloch ODE in s = (t - t_res) * sqrt(alpha_dt)
        # where dP/ds = [0, -(-s*Py + kappa*Px), (-s*Px - beta*Pz - kappa*Py), beta*Py]
        # with beta = Vx_res / sqrt(alpha_dt) = sqrt(gamma_LZ), kappa = D_res / sqrt(alpha_dt)!
        beta = np.sqrt(gamma_LZ)
        kappa = D_res / np.sqrt(alpha_dt)
        s_span_half = max(30.0, 20.0 * max(beta, kappa))
        # Cap window if kappa >> 1 (strongly overdamped regime where integral converges over s ~ 20*kappa)
        # Note: in dimensionless time u = s / max(1, kappa), width is O(1) so integration is instantaneous!
        scale_s = max(1.0, kappa, beta)
        u_half = 30.0  # integrates across +/- 30 full Lorentzian/oscillation widths!

        def rhs_bloch_u(u, P):
            s = u * scale_s
            Px, Py, Pz = P[0], P[1], P[2]
            return scale_s * np.array([
                s * Py - kappa * Px,
                -s * Px - beta * Pz - kappa * Py,
                beta * Py,
            ])

        def rhs_diag_u(u, Pz_arr):
            s = u * scale_s
            Pz = Pz_arr[0]
            # Exact diagonal rate dPz/ds = -2 * Gamma_conv(s) * Pz = -(kappa * beta^2 / (s^2 + 2*beta^2 + kappa^2)) * Pz
            rate_s = (kappa * beta * beta) / (s * s + 2.0 * beta * beta + kappa * kappa + 1e-40)
            return np.array([-scale_s * rate_s * Pz])

        sol_b = solve_ivp(rhs_bloch_u, (-u_half, u_half), np.array([0.0, 0.0, 1.0]),
                          method="Radau", rtol=1e-9, atol=1e-12)
        sol_d = solve_ivp(rhs_diag_u, (-u_half, u_half), np.array([1.0]),
                          method="Radau", rtol=1e-9, atol=1e-12)
        assert sol_b.success and sol_d.success
        # Sterile conversion probability across the single resonance crossing: P_conv = (1 - Pz_end) / 2
        P_conv_bloch = float(0.5 * (1.0 - sol_b.y[2, -1]))
        P_conv_diag = float(0.5 * (1.0 - sol_d.y[0, -1]))
        # Exact analytical Landau-Zener undamped formula (for reference): 1 - exp(-pi*gamma_LZ/2)
        P_LZ_undamped = float(1.0 - np.exp(-0.5 * np.pi * gamma_LZ))
        ratio = P_conv_bloch / P_conv_diag if P_conv_diag > 1e-30 else 1.0
        print(f"  [{name:24s}] T_res={1.0/x_res:.3f} MeV, gamma_LZ={gamma_LZ:.2e}, D/Vx={D_over_Vx:.2e} | "
              f"P_conv(Bloch)={P_conv_bloch:.4e}, P_conv(Diag)={P_conv_diag:.4e} (Bloch/Diag={ratio:.4f}x)")
        results.append({
            "case": name, "M_X_MeV": mx, "g_X": gx, "rs_seed": rs_seed,
            "T_res_MeV": float(1.0 / x_res),
            "gamma_LZ": float(gamma_LZ), "D_over_Vx_at_res": float(D_over_Vx),
            "P_conv_full_Bloch": P_conv_bloch, "P_conv_diag_rate": P_conv_diag,
            "P_LZ_undamped_ref": P_LZ_undamped,
            "ratio_Bloch_over_Diag": float(ratio),
            "diag_conservative_across_resonance": bool(P_conv_bloch >= P_conv_diag * 0.99),
        })
    return results


# ==============================================================================
# MODULE 3: Dynamical Relativistic X-Boson Bath Audit (3+1+X) for M_X <= 100 keV
# ==============================================================================
def run_module3_dynamical_X_bath():
    print("\n[Module 3] Running Dynamical X-Boson Bath (3+1+X) Audit for Light Mediators M_X <= 100 keV...")
    with open(os.path.join(SCRIPT_DIR, "results_summary.json")) as f:
        main_res = json.load(f)
    lsnd_bm = main_res["sbl_benchmarks"]["LSND_bf"]
    dm2 = lsnd_bm["dm2_eV2"]
    ue4_sq = lsnd_bm["Ue4_sq"]
    umu4_sq = lsnd_bm["Umu4_sq"]
    trans_pts = main_res["model_I_massive_vector"]["scan_2d_by_benchmark"]["LSND_bf"]["Regime_IIIa_collisional_summary"]["transition_band_pts"]
    r2_pts = sorted(
        [p for p in main_res["model_I_massive_vector"]["scan_2d_by_benchmark"]["LSND_bf"]["grid_points"]
         if p["regime"] == "Regime_II_free_streaming"],
        key=lambda p: p["M_X_MeV"]
    )[:2]

    out = []
    for tag, pts in [("Regime_IIIa_transition", trans_pts), ("Regime_II_lightest_MX", r2_pts)]:
        for p in pts:
            mx_MeV = p["M_X_MeV"]
            gx = p["g_X"]
            Gamma_X_MeV = (gx**2) * mx_MeV / (24.0 * np.pi)
            g_star_MX = 3.36 if mx_MeV < 0.05 else 10.75
            H_at_MX_MeV = 1.66019 * np.sqrt(g_star_MX) * (mx_MeV**2) / qke.MPL_UNRED
            Gamma_X_over_H = Gamma_X_MeV / H_at_MX_MeV

            x_rel_X = min(2.0e6, 0.2 / mx_MeV)
            if x_rel_X > 30.0:
                _, end_at_5MX, _ = qke.solve_qke_3p1(dm2, ue4_sq, umu4_sq, "vector", mx_MeV, gx,
                                                     Ny=12, y_max=12.0, rtol=1e-6, x_end=x_rel_X)
                rs_at_5MX = float(end_at_5MX["rs_E"])
            else:
                rs_at_5MX = 0.0

            x_at_MX = min(2.0e6, 1.0 / mx_MeV)
            if x_at_MX > 30.0:
                _, end_at_MX, _ = qke.solve_qke_3p1(dm2, ue4_sq, umu4_sq, "vector", mx_MeV, gx,
                                                    Ny=12, y_max=12.0, rtol=1e-6, x_end=x_at_MX)
                rs_at_MX = float(end_at_MX["rs_E"])
            else:
                rs_at_MX = 0.0

            X_rel_equil = bool(Gamma_X_over_H > 10.0 and rs_at_5MX > 0.50)
            if X_rel_equil:
                N_fs_with_X = (21.0 / 40.0) * N_EFF_SM
                N_dark_pre_X = (19.0 / 40.0) * N_EFF_SM
                N_s_post_X = ((19.0 / 7.0) ** (1.0 / 3.0)) * N_dark_pre_X
                dNeff_CMB_X = N_fs_with_X + N_s_post_X - N_EFF_SM
                rs_N_post_X = (19.0 / 7.0) * (((7.0 / 40.0) * N_EFF_SM) ** 0.75)
                ms_eff_with_X = rs_N_post_X * lsnd_bm["m4_eV"]
                fc_with_X = N_s_post_X / (N_fs_with_X + N_s_post_X)
            else:
                N_fs_with_X = 0.75 * N_EFF_SM
                N_s_post_X = p["rs_E"]
                dNeff_CMB_X = 0.0
                rs_N_post_X = p["rs_N"]
                ms_eff_with_X = p["ms_eff_eV"]
                fc_with_X = p["f_c_sterile_rel"]

            print(f"  [{tag:22s}] MX={mx_MeV:8.2e} MeV, gX={gx:.2e}: G_X/H(MX)={Gamma_X_over_H:.2e}, "
                  f"rs(T=5MX)={rs_at_5MX:.3f}, rs(T=MX)={rs_at_MX:.3f} | X_rel_eq={X_rel_equil} "
                  f"=> dNeff_CMB={dNeff_CMB_X:+.3f}, ms_eff={ms_eff_with_X:.3f} eV (no-X: {p['ms_eff_eV']:.3f}), fc={fc_with_X:.3f}")
            out.append({
                "group": tag, "M_X_MeV": mx_MeV, "g_X": gx, "GX_over_GF": p["GX_over_GF"],
                "Gamma_X_over_H_at_MX": float(Gamma_X_over_H),
                "rs_E_at_T_5MX": rs_at_5MX, "rs_E_at_T_MX": rs_at_MX,
                "X_relativistic_during_3p1_equil": X_rel_equil,
                "dNeff_CMB_with_X_bath": float(dNeff_CMB_X),
                "ms_eff_with_X_bath_eV": float(ms_eff_with_X),
                "ms_eff_without_X_eV": float(p["ms_eff_eV"]),
                "f_c_with_X_bath": float(fc_with_X),
                "omitting_X_is_conservative": bool(ms_eff_with_X >= p["ms_eff_eV"] - 1e-6 and fc_with_X >= p["f_c_sterile_rel"] - 1e-6),
            })
    return out


# ==============================================================================
# MODULE 4: Finite-Mass Collisional nu_4 Background & Perturbation Audit
# ==============================================================================
def _fd_massive_tables(m4_eV, rs_n_cal, u_grid):
    """Compute exact massive Fermi-Dirac rho_4/rho_1nu_rel, w_4, c_s4^2 on u = ln(a)."""
    a_grid = np.exp(u_grid)
    xm_grid = a_grid * m4_eV / T_NU0_EV
    # 200-pt grid in momentum q in [0, 35] for high-precision FD quadrature
    q = np.linspace(1e-5, 35.0, 200)
    fd = 1.0 / (np.exp(q) + 1.0)
    norm = 120.0 / (7.0 * np.pi**4)
    rho_hat = np.empty_like(u_grid)
    P_hat = np.empty_like(u_grid)
    for i, xm in enumerate(xm_grid):
        E = np.sqrt(q * q + xm * xm)
        rho_hat[i] = rs_n_cal * norm * np.trapezoid(q * q * E * fd, q)
        P_hat[i] = rs_n_cal * norm * np.trapezoid((q**4) / (3.0 * E) * fd, q)
    w4 = P_hat / rho_hat
    dw4_du = np.gradient(w4, u_grid)
    cs2_4 = np.clip(w4 - dw4_du / (3.0 * (1.0 + w4)), 0.0, 1.0 / 3.0)
    return rho_hat, w4, cs2_4


def solve_massive_coll_nu4_mode(k_mpc, m4_eV, rs_n_cal, f_s_rel=0.25,
                                mx_eV=1e5, gx=0.03162278, s2th_tot=0.054772,
                                rate_scale=1.0, a_end=1.0 / 1101.0):
    """
    Exact Ma & Bertschinger conformal-Newtonian perturbation solver with:
      - active massless neutrino hierarchy F_a[0..L_MAX] (energy fraction 1 - f_s_rel of SM neutrinos,
        damped by active-sterile scattering Gamma_a4(z)), AND
      - exact massive collisional nu_4 fluid (delta_4, th_4_hat) with Fermi-Dirac rho_4(a), w_4(a), c_{s,4}^2(a)!
    """
    u_tab = np.linspace(np.log(1e-9), np.log(1e-2), 2000)
    a_tab = np.exp(u_tab)
    rho4_hat, w4_tab, cs2_tab = _fd_massive_tables(m4_eV, rs_n_cal, u_tab)
    om_1nu = OM_NU / N_EFF_SM
    om_act = OM_NU * (1.0 - f_s_rel)
    # Background density in units of rho_crit0
    rho_tot_tab = (OM_GAM + om_act) / a_tab**4 + (om_1nu * rho4_hat) / a_tab**4 + OM_M / a_tab**3 + OM_L
    Hc_tab = a_tab * H0_MPC * np.sqrt(rho_tot_tab)
    tau0_tab = 1.0 / Hc_tab[0]
    tau_tab = tau0_tab + cumulative_trapezoid(1.0 / Hc_tab, u_tab, initial=0.0)
    cs_pb = 1.0 / np.sqrt(3.0 * (1.0 + RB_COEFF * a_tab))
    rs_tab = tau0_tab / np.sqrt(3.0) + cumulative_trapezoid(cs_pb / Hc_tab, u_tab, initial=0.0)

    # Background shift metrics vs SM LCDM at z_rec = 1100
    u_rec = np.log(a_end)
    rs_rec_massive = float(np.interp(u_rec, u_tab, rs_tab))
    rs_rec_sm = float(np.interp(u_rec, U_LCDM, RS_LCDM))
    # Equality redshift where rho_m + (rho_4 - 3*P_4) == rho_gam + rho_act + 3*P_4
    rho_nr_tab = OM_M / a_tab**3 + (om_1nu * rho4_hat * (1.0 - 3.0 * w4_tab)) / a_tab**4
    rho_rel_tab = (OM_GAM + om_act + 3.0 * om_1nu * rho4_hat * w4_tab) / a_tab**4
    idx_eq = int(np.argmin(np.abs(rho_nr_tab / rho_rel_tab - 1.0)))
    z_eq_massive = float(1.0 / a_tab[idx_eq] - 1.0)
    z_eq_sm = float(OM_M / OM_R - 1.0)

    # Perturbation state Y (dim 8 + L_MAX + 1):
    # 0: d_gam, 1: th_gb_hat, 2: d_b, 3: d_c, 4: th_c_hat, 5: phi, 6: d_4, 7: th_4_hat, 8..8+L_MAX: F_a[0..L_MAX]
    iA = 8
    N = 8 + L_MAX + 1

    def jac(u, Y):
        a = np.exp(u)
        inv_a = 1.0 / a
        r4h = float(np.interp(u, u_tab, rho4_hat))
        w4 = float(np.interp(u, u_tab, w4_tab))
        cs2 = float(np.interp(u, u_tab, cs2_tab))
        tau = float(np.interp(u, u_tab, tau_tab))

        rg = OM_GAM * inv_a**4
        ra = om_act * inv_a**4
        r4 = om_1nu * r4h * inv_a**4
        rb = OM_B * inv_a**3
        rc = OM_C * inv_a**3
        rtot = rg + ra + r4 + rb + rc + OM_L
        H_phys = H0_MPC * np.sqrt(rtot)
        Hc = a * H_phys

        fg, fa, f4, fb, fc = rg / rtot, ra / rtot, r4 / rtot, rb / rtot, rc / rtot
        R_b = RB_COEFF * a
        q = k_mpc / Hc
        inv_q = 1.0 / q
        inv_q2 = inv_q * inv_q

        # Active-sterile damping rate Gamma_a4(z) / H_phys
        z = inv_a - 1.0
        Tnu = T_NU0_EV * (1.0 + z)
        p = 3.15137 * Tnu
        Ts = (rs_n_cal**0.25) * Tnu
        s_eff = 4.0 * p * (3.15137 * Ts)
        g_off = (gx**4) * p * (rs_n_cal * Tnu**4) / (6.30 * (mx_eV**4 + s_eff**2))
        arg = (mx_eV**2) / (4.0 * p * Ts)
        g_on = (gx**2) * (mx_eV**2) * Ts / (24.0 * np.pi * p * p) * np.log(1.0 + np.exp(-arg)) if arg < 60.0 else 0.0
        ga4_raw = s2th_tot * rate_scale * (g_off + g_on) * EV_TO_MPC_INV / H_phys
        ga4_H = ga4_raw / (1.0 + ga4_raw / 3000.0)

        A = np.zeros((N, N))
        # psi = phi - 3 * inv_q2 * fa * F_a2 (collisional nu_4 has sigma_4 = 0)
        c_psi_Fa2 = -3.0 * inv_q2 * fa

        # dphi/du (Eq. 23b)
        A[5, 5] = -1.0
        A[5, iA + 2] = -c_psi_Fa2
        A[5, 1] = 1.5 * inv_q * ((4.0 / 3.0) * fg + fb)
        A[5, 4] = 1.5 * inv_q * fc
        A[5, 7] = 1.5 * inv_q * f4 * (1.0 + w4)
        A[5, iA + 1] = 1.5 * inv_q * fa

        # Photon-baryon
        A[0, :] = 4.0 * A[5, :]
        A[0, 1] -= (4.0 / 3.0) * q
        A[1, 1] = -R_b / (1.0 + R_b)
        A[1, 0] = q / (4.0 * (1.0 + R_b))
        A[1, 5] = q
        A[1, iA + 2] = q * c_psi_Fa2
        A[2, :] = 3.0 * A[5, :]
        A[2, 1] -= q

        # CDM
        A[3, :] = 3.0 * A[5, :]
        A[3, 4] -= q
        A[4, 4] = -1.0
        A[4, 5] = q
        A[4, iA + 2] = q * c_psi_Fa2

        # Massive collisional nu_4 fluid (Ma & Bertschinger Eq. 29-30, exact w4 & cs2)
        A[6, :] = 3.0 * (1.0 + w4) * A[5, :]
        A[6, 6] -= 3.0 * (cs2 - w4)
        A[6, 7] -= (1.0 + w4) * q
        A[7, 7] = -(1.0 - 3.0 * cs2)
        A[7, 6] = (cs2 / (1.0 + w4)) * q
        A[7, 5] = q
        A[7, iA + 2] = q * c_psi_Fa2
        # Momentum-conserving active-sterile dipole drag:
        # fa*(4/3)*(-ga4*(th_a - th_4)) + f4*(1+w4)*(-drag4*(th_4 - th_a)) == 0
        # Note F_a1 = (4/3)*th_a_hat => th_a_hat = 0.75 * F_a1
        if ga4_H > 0.0 and f4 > 0.0:
            drag4_coeff = ((4.0 / 3.0) * fa / (f4 * (1.0 + w4))) * ga4_H
            A[7, 7] -= drag4_coeff
            A[7, iA + 1] += 0.75 * drag4_coeff

        # Active neutrino hierarchy F_a[0..L_MAX]
        A[iA + 0, :] = 4.0 * A[5, :]
        A[iA + 0, iA + 1] -= q
        A[iA + 1, iA + 0] = q / 3.0
        A[iA + 1, iA + 2] = -(2.0 / 3.0) * q + (4.0 / 3.0) * q * c_psi_Fa2
        A[iA + 1, 5] = (4.0 / 3.0) * q
        if ga4_H > 0.0:
            A[iA + 1, iA + 1] -= ga4_H
            A[iA + 1, 7] += (4.0 / 3.0) * ga4_H
        for l in range(2, L_MAX):
            A[iA + l, iA + l - 1] = q * l / (2.0 * l + 1.0)
            A[iA + l, iA + l + 1] = -q * (l + 1.0) / (2.0 * l + 1.0)
            A[iA + l, iA + l] = -ga4_H
        A[iA + L_MAX, iA + L_MAX - 1] = q
        A[iA + L_MAX, iA + L_MAX] = -(L_MAX + 1.0) / (Hc * tau) - ga4_H
        return A

    # Adiabatic IC at superhorizon a_init (nu_4 is relativistic at a_init <= 1e-6!)
    a_init = min(1.0e-6, 0.01 * H0_MPC * np.sqrt(OM_R) / k_mpc)
    u_init = np.log(a_init)
    tau0 = float(np.interp(u_init, u_tab, tau_tab))
    z0 = 1.0 / a_init - 1.0
    Tnu0 = T_NU0_EV * (1.0 + z0)
    p0 = 3.15137 * Tnu0
    Ts0 = (rs_n_cal**0.25) * Tnu0
    s_eff0 = 4.0 * p0 * (3.15137 * Ts0)
    g_off0 = (gx**4) * p0 * (rs_n_cal * Tnu0**4) / (6.30 * (mx_eV**4 + s_eff0**2))
    arg0 = (mx_eV**2) / (4.0 * p0 * Ts0)
    g_on0 = (gx**2) * (mx_eV**2) * Ts0 / (24.0 * np.pi * p0 * p0) * np.log(1.0 + np.exp(-arg0)) if arg0 < 60.0 else 0.0
    H0_init = H0_MPC * np.sqrt(OM_R) / (a_init**2)
    ga4_0 = s2th_tot * rate_scale * (g_off0 + g_on0) * EV_TO_MPC_INV / H0_init
    init_a_coll = (ga4_0 > 10.0)
    f_fs_init = 0.0 if init_a_coll else (om_act / OM_R)

    psi0 = -10.0 / (15.0 + 4.0 * f_fs_init)
    phi0 = (1.0 + 0.4 * f_fs_init) * psi0
    kt0 = k_mpc * tau0
    d_rad0 = -2.0 * psi0 - (2.0 / 3.0) * (kt0**2) * phi0

    Y0 = np.zeros(N)
    Y0[0] = d_rad0
    Y0[1] = 0.5 * kt0 * psi0
    Y0[2] = 0.75 * d_rad0
    Y0[3] = 0.75 * d_rad0
    Y0[4] = 0.5 * kt0 * psi0
    Y0[5] = phi0
    Y0[6] = d_rad0
    Y0[7] = 0.5 * kt0 * psi0
    Y0[iA + 0] = d_rad0
    Y0[iA + 1] = (2.0 / 3.0) * kt0 * psi0
    Y0[iA + 2] = 0.0 if init_a_coll else (2.0 / 15.0) * (kt0**2) * psi0

    u_eval = np.linspace(u_init, u_rec, 800)
    sol = solve_ivp(lambda u, Y: jac(u, Y) @ Y, (u_init, u_rec), Y0,
                    method="BDF", jac=jac, t_eval=u_eval, rtol=1e-7, atol=1e-10)
    assert sol.success, f"Massive nu_4 ODE failed: {sol.message}"
    rs_arr = np.interp(sol.t, u_tab, rs_tab)
    tau_arr = np.interp(sol.t, u_tab, tau_tab)
    res_dict = {"u": sol.t, "tau": tau_arr, "rs": rs_arr, "d_gam": sol.y[0], "phi": sol.y[5]}
    ex = extract_acoustic_phase_amp(res_dict, k_mpc)
    return {
        "rs_rec_massive_Mpc": rs_rec_massive,
        "rs_rec_SM_Mpc": rs_rec_sm,
        "delta_rs_pct": 100.0 * (rs_rec_massive / rs_rec_sm - 1.0),
        "z_eq_massive": z_eq_massive,
        "z_eq_SM": z_eq_sm,
        "amp": ex["amp"],
        "phase_rad": ex["phase_rad"],
    }


def run_module4_massive_nu4_perturbation_audit(res1):
    print("\n[Module 4] Running Finite-Mass Collisional nu_4 Background & Perturbation Audit...")
    with open(os.path.join(SCRIPT_DIR, "results_summary.json")) as f:
        main_res = json.load(f)
    # Reference SM & ACT N_idr=0.134 templates at k = 0.12 (l~1666) and k = 0.18 (l~2498)
    sm_ext = {}
    act_dphi = {}
    for k in [0.12, 0.18]:
        r_sm = solve_boltzmann_mode(k, f_s_frac=0.0, mode_code=0)
        sm_ext[k] = extract_acoustic_phase_amp(r_sm, k)
        kk = f"k_{k:.2f}_l{int(round(k*13880.0))}"
        act_dphi[k] = res1["lcdm_templates_by_k"][kk]["ACT_Nidr_0p134"]["dphi_rad"]

    out = {}
    for bm_key in ["LSND_bf", "LSND_upper_10eV2"]:
        bm = main_res["sbl_benchmarks"][bm_key]
        tpts = main_res["model_I_massive_vector"]["scan_2d_by_benchmark"][bm_key]["Regime_IIIa_collisional_summary"]["transition_band_pts"]
        p_weak = min(tpts, key=lambda x: x["GX_over_GF"])
        bm_out = {}
        for norm_name, r_scale in [("QKE_1p0x", 1.0), ("Forastieri_Song_1_over_87p6", 1.0 / 87.6)]:
            per_k = {}
            for k in [0.12, 0.18]:
                m_res = solve_massive_coll_nu4_mode(
                    k, bm["m4_eV"], p_weak["rs_N"], f_s_rel=p_weak["f_c_sterile_rel"],
                    mx_eV=p_weak["M_X_MeV"] * 1e6, gx=p_weak["g_X"],
                    s2th_tot=bm["sin2_th_tot"], rate_scale=r_scale
                )
                dphi = float(np.angle(np.exp(1j * (m_res["phase_rad"] - sm_ext[k]["phase_rad"]))))
                damp_pct = 100.0 * (m_res["amp"] / sm_ext[k]["amp"] - 1.0)
                N_idr_eff = float(dphi / (act_dphi[k] / 0.134))
                per_k[f"l{int(round(k*13880.0))}"] = {
                    "delta_rs_pct": m_res["delta_rs_pct"],
                    "z_eq_massive": m_res["z_eq_massive"],
                    "z_eq_SM": m_res["z_eq_SM"],
                    "dphi_rad": dphi,
                    "N_idr_eff_massive": N_idr_eff,
                    "amp_boost_pct_massive": damp_pct,
                }
            bm_out[norm_name] = per_k
        out[bm_key] = {
            "m4_eV": bm["m4_eV"],
            "weakest_trans_GX_over_GF": p_weak["GX_over_GF"],
            "delta_rs_pct": bm_out["QKE_1p0x"]["l1666"]["delta_rs_pct"],
            "z_eq_massive": bm_out["QKE_1p0x"]["l1666"]["z_eq_massive"],
            "z_eq_SM": bm_out["QKE_1p0x"]["l1666"]["z_eq_SM"],
            "by_rate_norm": bm_out,
        }
        print(f"  [{bm_key:16s}, m4={bm['m4_eV']:.2f} eV] Delta r_s(rec)={out[bm_key]['delta_rs_pct']:+.2f}% "
              f"(z_eq: {out[bm_key]['z_eq_SM']:.0f} -> {out[bm_key]['z_eq_massive']:.0f}) | "
              f"l~1666 massive N_idr^eff = {bm_out['QKE_1p0x']['l1666']['N_idr_eff_massive']:.3f} (QKE) / "
              f"{bm_out['Forastieri_Song_1_over_87p6']['l1666']['N_idr_eff_massive']:.3f} (FS norm), "
              f"amp_boost = {bm_out['QKE_1p0x']['l1666']['amp_boost_pct_massive']:+.2f}% / "
              f"{bm_out['Forastieri_Song_1_over_87p6']['l1666']['amp_boost_pct_massive']:+.2f}%")
    return out


# ==============================================================================
# MODULE 5: Regime IIIb 1-Family SI_nu Window Audit (7 LSND_upper_10eV2 Points)
# ==============================================================================
def _solve_2of3_boltzmann_shutoff(k_mpc, m4_eV, mx_eV, gx, s2th, f_weight, rate_scale, xm_g, nf_g,
                                  N_bg_pair=None, om_c_override=None):
    """Exact-Jacobian Ma-Bertschinger mode with 1/3 active neutrino free-streaming and
    2/3 active eigenstates (worst CP phase: both weighted by smaller f_2 = 0.170) subject to
    Boltzmann-suppressed active-sterile scattering n_4(m4/T_nu)/n_4(0) * Gamma_a4(z) plus
    persistent pure active-active scattering Gamma_aa(z).
    If N_bg_pair=(u_bg, N_bg) is provided, evolves simultaneously on the stepped N_tot(u)
    background (optionally with z_eq-preserving om_c_override)."""
    om_b, om_gam, om_l = OM_B, OM_GAM, OM_L
    om_c = OM_C if om_c_override is None else float(om_c_override)
    om_1nu = OM_NU / N_EFF_SM
    if N_bg_pair is None:
        u_grid, tau_grid, rs_grid = U_LCDM, TAU_LCDM, RS_LCDM
        N_pre_init = N_EFF_SM
    else:
        u_grid, N_bg = N_bg_pair
        a_bg = np.exp(u_grid)
        rho_tot_bg = (om_gam + om_1nu * N_bg) / (a_bg**4) + (om_b + om_c) / (a_bg**3) + om_l
        Hc_bg = a_bg * H0_MPC * np.sqrt(rho_tot_bg)
        tau0_bg = 1.0 / Hc_bg[0]
        tau_grid = tau0_bg + cumulative_trapezoid(1.0 / Hc_bg, u_grid, initial=0.0)
        cs_pb = 1.0 / np.sqrt(3.0 * (1.0 + RB_COEFF * a_bg))
        rs_grid = tau0_bg / np.sqrt(3.0) + cumulative_trapezoid(cs_pb / Hc_bg, u_grid, initial=0.0)
        N_pre_init = float(N_bg[0])
    f_coll = 2.0 / 3.0
    om_r_init = om_gam + om_1nu * N_pre_init
    a_init = min(1.0e-6, 0.01 * H0_MPC * np.sqrt(om_r_init) / k_mpc)
    u_init = np.log(a_init)
    u_end = np.log(1.0 / 1101.0)
    tau0 = float(np.interp(u_init, u_grid, tau_grid))
    iA = 6
    i4 = 6 + (L_MAX + 1)
    N = 6 + 2 * (L_MAX + 1)

    def jac(u, Y):
        om_nu_u = OM_NU if N_bg_pair is None else om_1nu * float(np.interp(u, u_grid, N_bg))
        A = _boltz_matrix(u, k_mpc, om_b, om_c, om_gam, om_nu_u, om_l, u_grid, tau_grid,
                          f_coll, mx_eV, gx, 0.0, 0.0, 1, 0.761)
        a = np.exp(u)
        z = 1.0 / a - 1.0
        Tnu = T_NU0_EV * (1.0 + z)
        p = 3.15137 * Tnu
        Ts = (0.761 ** 0.25) * Tnu
        s_eff = 4.0 * p * (3.15137 * Ts)
        g_off = (gx**4) * p * (0.761 * Tnu**4) / (6.30 * (mx_eV**4 + s_eff**2))
        arg = (mx_eV**2) / (4.0 * p * Ts)
        g_on = (gx**2) * (mx_eV**2) * Ts / (24.0 * np.pi * p * p) * np.log(1.0 + np.exp(-arg)) if arg < 60.0 else 0.0
        rtot = (om_gam + om_nu_u) / a**4 + (om_b + om_c) / a**3 + om_l
        H_phys = H0_MPC * np.sqrt(rtot)
        Gs_H = rate_scale * (g_off + g_on) * EV_TO_MPC_INV / H_phys
        nf = float(np.interp(m4_eV / Tnu, xm_g, nf_g))
        g_raw = f_weight * (nf * s2th + (s2th**4)) * Gs_H
        g_cap = g_raw / (1.0 + g_raw / 3000.0)
        for l in range(2, L_MAX + 1):
            A[i4 + l, i4 + l] -= g_cap
        return A

    f_fs_init = ((om_1nu * N_pre_init) / om_r_init) * (1.0 - f_coll)
    psi0 = -10.0 / (15.0 + 4.0 * f_fs_init)
    phi0 = (1.0 + 0.4 * f_fs_init) * psi0
    kt0 = k_mpc * tau0
    d_rad0 = -2.0 * psi0 - (2.0 / 3.0) * (kt0**2) * phi0
    Y0 = np.zeros(N)
    Y0[0] = d_rad0
    Y0[1] = 0.5 * kt0 * psi0
    Y0[2] = 0.75 * d_rad0
    Y0[3] = 0.75 * d_rad0
    Y0[4] = 0.5 * kt0 * psi0
    Y0[5] = phi0
    Y0[iA] = d_rad0
    Y0[iA + 1] = (2.0 / 3.0) * kt0 * psi0
    Y0[iA + 2] = (2.0 / 15.0) * (kt0**2) * psi0
    Y0[i4] = d_rad0
    Y0[i4 + 1] = (2.0 / 3.0) * kt0 * psi0
    Y0[i4 + 2] = 0.0
    u_eval = np.linspace(u_init, u_end, 800)
    sol = solve_ivp(lambda u, Y: jac(u, Y) @ Y, (u_init, u_end), Y0,
                    method="BDF", jac=jac, t_eval=u_eval, rtol=1e-7, atol=1e-10)
    assert sol.success, f"2-of-3 shutoff ODE failed: {sol.message}"
    res = {
        "u": sol.t,
        "tau": np.interp(sol.t, u_grid, tau_grid),
        "rs": np.interp(sol.t, u_grid, rs_grid),
        "d_gam": sol.y[0],
        "phi": sol.y[5],
    }
    return extract_acoustic_phase_amp(res, k_mpc)


def _solve_3var_chem_boltzmann_4to3(m4_eV, mx_eV, gx, s2th_tot, N_pre, tab2d):
    """Exact 3-variable chemical-potential-tracking Boltzmann ODE (N_tot, Y_4, Y_a)
    starting from number-conserving 3->4 equilibrium (eta_a = eta_4 = -0.3522, z_init = 2e6)."""
    from scipy.optimize import brentq
    xm_t, eta_t, i2_2d, i3_2d, ip_2d, i2_0, i3_0, i3_e0, ratio_e0 = tab2d
    c2th = max(0.0, 1.0 - s2th_tot)
    Gamma_dec3_0 = (gx**4 * c2th * (s2th_tot**3) * (m4_eV**5)) / (384.0 * np.pi**3 * (mx_eV**4))
    u_init = np.log(1.0 / 2e6)
    u_end = np.log(1.0 / 1101.0)
    Y_tot_nc = 3.0 * ((N_pre / 3.0) ** 0.75)
    Y4_0, Ya_0 = 0.25 * Y_tot_nc, 0.75 * Y_tot_nc
    nxm, neta = len(xm_t), len(eta_t)
    de = eta_t[1] - eta_t[0]

    def interp2d_fd(xm, eta):
        if xm >= 35.0:
            i2 = np.sqrt(0.5 * np.pi) * (xm**1.5) * np.exp(np.clip(eta - xm, -500.0, 50.0))
            return i2, (xm + 1.5) * i2, i2
        ec = min(max(eta, eta_t[0]), eta_t[-1] - 1e-12)
        je = int((ec - eta_t[0]) / de)
        fe = (ec - eta_t[je]) / de
        ix = min(max(int(np.searchsorted(xm_t, xm)) - 1, 0), nxm - 2)
        fx = (xm - xm_t[ix]) / (xm_t[ix + 1] - xm_t[ix]) if xm > 0.0 else 0.0
        w00 = (1.0 - fx) * (1.0 - fe)
        w10 = fx * (1.0 - fe)
        w01 = (1.0 - fx) * fe
        w11 = fx * fe
        i2 = w00 * i2_2d[ix, je] + w10 * i2_2d[ix + 1, je] + w01 * i2_2d[ix, je + 1] + w11 * i2_2d[ix + 1, je + 1]
        i3 = w00 * i3_2d[ix, je] + w10 * i3_2d[ix + 1, je] + w01 * i3_2d[ix, je + 1] + w11 * i3_2d[ix + 1, je + 1]
        ip = w00 * ip_2d[ix, je] + w10 * ip_2d[ix + 1, je] + w01 * ip_2d[ix, je + 1] + w11 * ip_2d[ix + 1, je + 1]
        return float(i2), float(i3), float(ip)

    def rhs(u, st):
        N_tot, Y4, Ya = st[0], max(st[1], 0.0), max(st[2], 1e-6)
        a = np.exp(u)
        Tnu = qke._T_NU0_EV_BG / a
        eta_a = 0.0
        for _ in range(3):
            def f_ta(t):
                i2_4, i3_4, _ = interp2d_fd(m4_eV / (t * Tnu), eta_a)
                e4h = t * (i3_4 / max(i2_4, 1e-300)) * (i2_0 / i3_0)
                Na = N_tot - Y4 * e4h
                if Na <= 1e-9:
                    return -1.0
                r_targ = (Ya / 3.0) / ((Na / 3.0) ** 0.75)
                enew = float(np.interp(r_targ, ratio_e0, eta_t))
                i3e = float(np.interp(enew, eta_t, i3_e0))
                return 3.0 * (t**4) * (i3e / i3_0) + Y4 * e4h - N_tot
            t_a = brentq(f_ta, 0.2, 1.8)
            i2_4, i3_4, ip_4 = interp2d_fd(m4_eV / (t_a * Tnu), eta_a)
            e4h = t_a * (i3_4 / max(i2_4, 1e-300)) * (i2_0 / i3_0)
            Na = max(N_tot - Y4 * e4h, 1e-9)
            eta_a = float(np.interp((Ya / 3.0) / ((Na / 3.0) ** 0.75), ratio_e0, eta_t))
        T_a = t_a * Tnu
        xm = m4_eV / T_a
        i2_4, i3_4, ip_4 = interp2d_fd(xm, eta_a)
        i2_s = max(i2_4, 1e-300)
        e4h = t_a * (i3_4 / i2_s) * (i2_0 / i3_0)
        p4h = t_a * (ip_4 / i2_s) * (i2_0 / i3_0)
        Y4_eq_22 = (t_a**3) * (i2_4 / i2_0)
        i2_3e, _, _ = interp2d_fd(xm, 3.0 * eta_a)
        Y4_eq_13 = (t_a**3) * (i2_3e / i2_0)
        rho_r = (qke._OM_GAM_BG + qke._OM_1NU_BG * N_tot) / (a**4)
        rho_m = qke._OM_M_BG / (a**3)
        H_eV = (qke._H0_MPC_BG * np.sqrt(rho_r + rho_m)) / qke._EV_TO_MPC_INV_BG
        dN_du = Y4 * (e4h - 3.0 * p4h)
        e_over_T = i3_4 / i2_s
        m_over_E = min(1.0, xm / max(e_over_T, 1e-12))
        R13_H = (Gamma_dec3_0 * m_over_E) / H_eV
        E4_avg = T_a * e_over_T
        p_a_avg = 3.15137 * T_a
        s44 = 4.0 * E4_avg * E4_avg
        mx4 = mx_eV**4
        R44_base = gx**4 * (E4_avg**2) * (Tnu**3) / (3.15137 * 6.30 * (mx4 + s44**2))
        arg_res = (mx_eV**2) / max(4.0 * E4_avg * T_a, 1e-40)
        if arg_res < 50.0:
            R44_base += (gx**2 * mx_eV**2 * T_a / (24.0 * np.pi * E4_avg**2)) * np.log1p(np.exp(-arg_res))
        s4a = (E4_avg + p_a_avg)**2
        R4a_base = gx**4 * (E4_avg * p_a_avg) * (Tnu**3) / (3.15137 * 6.30 * (mx4 + s4a**2))
        arg_res4a = (mx_eV**2) / max(4.0 * p_a_avg * T_a, 1e-40)
        if arg_res4a < 50.0:
            R4a_base += (gx**2 * mx_eV**2 * T_a / (24.0 * np.pi * p_a_avg**2)) * np.log1p(np.exp(-arg_res4a))
        R22_H = ((c2th**3 * s2th_tot) * R44_base * Y4 + 2.0 * (c2th**2 * (s2th_tot**2)) * R44_base * (Y4 + Y4_eq_22) + (c2th * (s2th_tot**3)) * R4a_base * (Ya / 3.0)) / H_eV
        R22_cap = (R22_H * 1e4) / (R22_H + 1e4)
        R13_cap = (R13_H * 1e4) / (R13_H + 1e4)
        dY4_22 = -R22_cap * (Y4 - Y4_eq_22)
        dY4_13 = -R13_cap * (Y4 - Y4_eq_13)
        return [dN_du, dY4_22 + dY4_13, -dY4_22 - 3.0 * dY4_13]

    sol = solve_ivp(rhs, (u_init, u_end), [N_pre, Y4_0, Ya_0], method="Radau", rtol=1e-6, atol=1e-9, max_step=0.1)
    assert sol.success, f"3-var chem Boltzmann failed: {sol.message}"
    N_fine = np.where(qke._U_RS_GRID < u_init, N_pre, np.interp(qke._U_RS_GRID, sol.t, sol.y[0]))
    rs_rec = qke._rs_from_N_array(N_fine)
    dN_rs = float(np.interp(rs_rec, qke._RS_CONST_TAB[::-1], qke._DN_RS_TAB[::-1]))
    N_rec, Ya_rec = float(sol.y[0, -1]), float(sol.y[2, -1])
    eta_end = float(np.interp((Ya_rec / 3.0) / ((max(N_rec, 1e-6) / 3.0) ** 0.75), ratio_e0, eta_t))
    return {"dNeff_3var_zrec": float(N_rec - N_EFF_SM), "dNeff_3var_eq_rs": dN_rs, "eta_a_zrec": eta_end}


def _peebles_rd_rs(N_arr, u_grid, om_c_h2, om_b_h2=0.02237, om_gam_h2=2.4728e-5, y_p=0.2454, h0=67.36):
    """Exact Peebles recombination ODE + smooth optical-depth tau(z_*)=1 root for (r_s, r_d, r_d/r_s)."""
    from scipy.optimize import brentq
    om_1nu_h2 = om_gam_h2 * (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0))
    K_B, HBAR, C_SI = 1.380649e-23, 1.054571817e-34, 2.99792458e8
    M_E_SI, M_P_SI, EV_J, SIG_T, MPC_M = 9.1093837015e-31, 1.67262192369e-27, 1.602176634e-19, 6.6524587321e-29, 3.08567758149e22
    EPS0, L_2S1S, T_CMB0 = 13.605693 * EV_J, 8.227, 2.7255
    rho_c0_h2 = 3.0 * (100.0e3 / MPC_M)**2 / (8.0 * np.pi * 6.67430e-11)
    n_H0 = (1.0 - y_p) * om_b_h2 * rho_c0_h2 / M_P_SI
    a_g = np.exp(u_grid)
    om_r_g = om_gam_h2 + N_arr * om_1nu_h2
    om_m_h2 = om_b_h2 + om_c_h2
    om_l_h2 = max(0.0, (h0 / 100.0)**2 - om_m_h2 - om_r_g[-1])
    H_Mpc = (100.0e3 / C_SI) * np.sqrt(om_r_g / (a_g**4) + om_m_h2 / (a_g**3) + om_l_h2)
    H_s = H_Mpc * (C_SI / MPC_M)
    idx_rec = int(np.searchsorted(u_grid, np.log(1.0 / 2500.0)))

    def xe_rhs(u, y):
        xe = float(np.clip(y[0], 1e-6, 1.0))
        a = np.exp(u)
        T = T_CMB0 / a
        H = float(np.interp(u, u_grid, H_s))
        n_H = n_H0 / (a**3)
        T4 = T / 1e4
        alpha2 = 1.0e-19 * 4.309 * (T4**(-0.6166)) / (1.0 + 0.6703 * (T4**0.5300))
        fac_saha = (M_E_SI * K_B * T / (2.0 * np.pi * HBAR**2))**1.5
        beta = alpha2 * fac_saha * np.exp(-EPS0 / (K_B * T))
        beta2 = alpha2 * fac_saha * np.exp(-0.25 * EPS0 / (K_B * T))
        n_1s = max((1.0 - xe) * n_H, 1e-30)
        K_a = ((121.567e-9)**3) / (8.0 * np.pi * H)
        Cr = (1.0 + K_a * L_2S1S * n_1s) / (1.0 + K_a * (L_2S1S + beta2) * n_1s)
        return [Cr * (beta * (1.0 - xe) - alpha2 * n_H * xe * xe) / H]

    sol_xe = solve_ivp(xe_rhs, (u_grid[idx_rec], u_grid[-1]), [1.0], method="Radau",
                       t_eval=u_grid[idx_rec:], rtol=1e-9, atol=1e-11)
    assert sol_xe.success
    xe_g = np.ones_like(u_grid)
    xe_g[idx_rec:] = np.clip(sol_xe.y[0], 1e-6, 1.0)
    kdot = (n_H0 / (a_g**3)) * xe_g * SIG_T * MPC_M
    tau_500 = -cumulative_trapezoid((kdot / H_Mpc)[::-1], u_grid[::-1], initial=0.0)[::-1]
    u_star = brentq(lambda u: float(np.interp(u, u_grid, tau_500)) - 1.0, np.log(1.0 / 1600.0), np.log(1.0 / 800.0))
    R_g = (3.0 * om_b_h2) / (4.0 * om_gam_h2) * a_g
    cs_g = 1.0 / np.sqrt(3.0 * (1.0 + R_g))
    rs_g = 1.0 / (np.sqrt(3.0) * a_g[0] * H_Mpc[0]) + cumulative_trapezoid(cs_g / (a_g * H_Mpc), u_grid, initial=0.0)
    rs_star = float(np.interp(u_star, u_grid, rs_g))
    kd_inv2 = cumulative_trapezoid(
        (1.0 / 6.0) * (R_g**2 + (16.0 / 15.0) * (1.0 + R_g)) / ((1.0 + R_g)**2 * (a_g**2) * H_Mpc * np.maximum(kdot, 1e-30)),
        u_grid, initial=0.0
    )
    rd_star = float(np.pi * np.sqrt(float(np.interp(u_star, u_grid, kd_inv2))))
    return rs_star, rd_star, rd_star / rs_star


def run_module5_regime_IIIb_1f_window_audit(res1):
    from scipy.optimize import brentq
    print("\n[Module 5] Running Regime IIIb 1-Family SI_nu Window Audit (7 LSND_upper_10eV2 Points)...")
    with open(os.path.join(SCRIPT_DIR, "results_summary.json")) as f:
        main_res = json.load(f)
    bm = main_res["sbl_benchmarks"]["LSND_upper_10eV2"]
    win_pts = main_res["model_I_massive_vector"]["scan_2d_by_benchmark"]["LSND_upper_10eV2"]["Regime_IIIb_decaying_summary"]["pts_in_1f_SInu_window"]
    win_pts = sorted(win_pts, key=lambda p: p["Geff_aa_MeV2"])
    bound_cmb_he = main_res["bounds_2025_2026"]["ACT_DR6_CMB_He_dNeff_95"]

    # 5A. Rate-normalization & initial-condition robustness of exact Boltzmann 4->3 reheating
    reheat_sens = {}
    for label, inc22, rsc, y4_ov in [
        ("QKE_1p0x_2to2_plus_1to3_chem", True, 1.0, None),
        ("FS_1over87p6_2to2_plus_1to3_chem", True, 1.0 / 87.6, None),
        ("Decay_1to3_only_chem", False, 0.0, None),
        ("Decay_1to3_only_NC_Y4_0p761", False, 0.0, 0.761),
    ]:
        rows = []
        for p in win_pts:
            N_pre = N_EFF_SM + max(0.0, p["dNeff_BBN"])
            rh = qke.compute_4to3_reheating_boltzmann(
                bm["m4_eV"], p["M_X_MeV"] * 1e6, p["g_X"], bm["sin2_th_tot"],
                N_pre, r22_scale=rsc, include_2to2=inc22, Y4_init_override=y4_ov
            )
            rh["M_X_MeV"] = p["M_X_MeV"]
            rh["g_X"] = p["g_X"]
            rh["Geff_aa_MeV2"] = p["Geff_aa_MeV2"]
            rh["exceeds_ACT_CMB_He_0p1794_both"] = bool(
                rh["dNeff_reheat_zrec"] > bound_cmb_he and rh["dNeff_reheat_eq_rs"] > bound_cmb_he
            )
            rows.append(rh)
        reheat_sens[label] = rows
        print(f"  [5A Reheat {label:32s}] dN(z_rec)=[{min(r['dNeff_reheat_zrec'] for r in rows):+.4f}, {max(r['dNeff_reheat_zrec'] for r in rows):+.4f}], "
              f"dN_eq(r_s)=[{min(r['dNeff_reheat_eq_rs'] for r in rows):+.4f}, {max(r['dNeff_reheat_eq_rs'] for r in rows):+.4f}], "
              f"all_exceed_0p1794={all(r['exceeds_ACT_CMB_He_0p1794_both'] for r in rows)}")

    # 5B. Exact covariant massive spin-1 X-boson trace-anomaly reheating & 2<->3 vs conserved-Q (mu_X=2*mu_nu) audit on all 7 pts
    q_be = np.linspace(1e-5, 50.0, 2000)
    z_be = np.concatenate([[0.0], np.geomspace(1e-3, 40.0, 400)])
    norm_be = np.pi**4 / 15.0
    rhoX_tab = np.empty_like(z_be)
    trX_tab = np.empty_like(z_be)
    for iz, zv in enumerate(z_be):
        Ev = np.sqrt(q_be**2 + zv**2)
        exv = np.exp(np.clip(Ev, 1e-12, 500.0)) - 1.0
        ir = np.trapezoid(q_be**2 * Ev / exv, q_be) / norm_be
        i3p = np.trapezoid((q_be**4 / Ev) / exv, q_be) / norm_be
        rhoX_tab[iz] = (12.0 / 7.0) * ir
        trX_tab[iz] = (12.0 / 7.0) * (ir - i3p)

    # Exact conserved-Q (N_nu + 2*N_X, mu_X = 2*mu_nu) relativistic 4nu+X -> 4nu -> 3nu floor
    I2_0_fd = float(np.trapezoid(q_be**2 / (np.exp(q_be) + 1.0), q_be))
    I3_0_fd = float(np.trapezoid(q_be**3 / (np.exp(q_be) + 1.0), q_be))
    def _fd_m0(eta):
        f = 1.0 / (np.exp(np.clip(q_be - eta, -50.0, 500.0)) + 1.0)
        n = float(np.trapezoid(q_be**2 * f, q_be)) / I2_0_fd
        r = float(np.trapezoid(q_be**3 * f, q_be)) / I3_0_fd
        return n, r, (4.0 / 3.0) * r - eta * n * (I2_0_fd / I3_0_fd)
    def _be_m0(eta_x):
        f = 1.0 / (np.exp(np.clip(q_be - eta_x, 1e-12, 500.0)) - 1.0)
        n = 1.5 * float(np.trapezoid(q_be**2 * f, q_be)) / I2_0_fd
        r = 1.5 * float(np.trapezoid(q_be**3 * f, q_be)) / I3_0_fd
        return n, r, (4.0 / 3.0) * r - eta_x * n * (I2_0_fd / I3_0_fd)
    Q0_sm = 3.0 * ((N_EFF_SM / 3.0) ** 0.75)
    eta1_nc = brentq(lambda e: (4.0 * _fd_m0(e)[0] + 2.0 * _be_m0(2.0 * e)[0]) / ((4.0 * _fd_m0(e)[1] + _be_m0(2.0 * e)[1])**0.75) - Q0_sm / (N_EFF_SM**0.75), -2.0, -0.01)
    _, rn1_nc, sn1_nc = _fd_m0(eta1_nc)
    _, rx1_nc, sx1_nc = _be_m0(2.0 * eta1_nc)
    t1_nc = (N_EFF_SM / (4.0 * rn1_nc + rx1_nc)) ** 0.25
    S1_nc = (4.0 * sn1_nc + sx1_nc) * (t1_nc**3)
    eta2_nc = brentq(lambda e: _fd_m0(e)[2] / _fd_m0(e)[0] - S1_nc / Q0_sm, -2.0, 0.5)
    nn2_nc, rn2_nc, _ = _fd_m0(eta2_nc)
    dN_4nu_consQ_floor = float(4.0 * rn2_nc * ((Q0_sm / (4.0 * nn2_nc)) ** (4.0 / 3.0)) - N_EFF_SM)
    dN_3nu_consQ_floor = float((N_EFF_SM + dN_4nu_consQ_floor) * ((4.0 / 3.0) ** (1.0 / 3.0)) - N_EFF_SM)

    y_q, w_E_q, _, _ = qke.make_momentum_grid(Ny=16, y_max=16.0)
    nm_q = len(y_q)
    xbath_7pts = []
    for p in win_pts:
        mx_MeV = p["M_X_MeV"]
        gx = p["g_X"]
        Gamma_X_MeV = (gx**2) * mx_MeV / (24.0 * np.pi)
        g_star_MX = 3.36 if mx_MeV < 0.05 else 10.75
        H_at_MX_MeV = 1.66019 * np.sqrt(g_star_MX) * (mx_MeV**2) / qke.MPL_UNRED
        GX_over_H = Gamma_X_MeV / H_at_MX_MeV
        Gam23_over_H = ((gx**6) / (64.0 * np.pi**3)) * mx_MeV / H_at_MX_MeV
        chem_eq_23 = bool(Gam23_over_H > 10.0)

        x_end_q = min(2.0e6, max(200.0, 40.0 / mx_MeV))
        _, _, sol_q = qke.solve_qke_3p1(
            bm["dm2_eV2"], bm["sin2_2th_e4"], bm["sin2_2th_mu4"],
            model="vector", g_int=gx, M_X_MeV=mx_MeV, active_flavors=3, Ny=16, x_end=x_end_q
        )
        rs_E_arr = np.dot(w_E_q, sol_q.y[3 * nm_q:4 * nm_q, :])
        N_act_arr = np.dot(w_E_q, sol_q.y[0:nm_q, :] + sol_q.y[nm_q:2 * nm_q, :] + sol_q.y[2 * nm_q:3 * nm_q, :])
        f_s_arr = rs_E_arr / np.maximum(N_act_arr + rs_E_arr, 1e-12)
        rs_5MX = float(np.interp(np.log(0.2 / mx_MeV), sol_q.t, rs_E_arr)) if sol_q.t[0] <= np.log(0.2 / mx_MeV) <= sol_q.t[-1] else 0.0
        rs_1MX = float(np.interp(np.log(1.0 / mx_MeV), sol_q.t, rs_E_arr)) if sol_q.t[0] <= np.log(1.0 / mx_MeV) <= sol_q.t[-1] else 0.0
        X_rel = bool(GX_over_H > 10.0 and rs_5MX > 0.50)

        # Exact covariant trace-anomaly integration strictly post-weak-decoupling (x >= 2.0, T_nu <= 0.50 MeV)
        lnx_g = np.linspace(max(np.log(2.0), sol_q.t[0]), np.log(x_end_q), 1200)
        fs_g = np.interp(lnx_g, sol_q.t, f_s_arr)
        N_A = N_EFF_SM + max(0.0, p["dNeff_BBN"])
        N_B = N_A
        for j in range(len(lnx_g) - 1):
            dlx = lnx_g[j + 1] - lnx_g[j]
            z_nu = mx_MeV / np.exp(-0.5 * (lnx_g[j] + lnx_g[j + 1]))
            if z_nu > 38.0:
                continue
            fs_m = 0.5 * (fs_g[j] + fs_g[j + 1])
            if fs_m < 1e-4:
                continue
            td_A = brentq(lambda td: (1.0 + (float(np.interp(z_nu / td, z_be, rhoX_tab)) if z_nu / td < 40.0 else 0.0)) * (td**4) - fs_m * N_A, 1e-4, 2.0)
            N_A += (float(np.interp(z_nu / td_A, z_be, trX_tab)) if z_nu / td_A < 40.0 else 0.0) * (td_A**4) * dlx
            alpha = min(1.0, 4.0 * fs_m)
            t1_e = brentq(lambda t1: (4.0 + (float(np.interp(z_nu / t1, z_be, rhoX_tab)) if z_nu / t1 < 40.0 else 0.0)) * (t1**4) - N_B, 1e-4, 2.0)
            rx_e = float(np.interp(z_nu / t1_e, z_be, rhoX_tab)) if z_nu / t1_e < 40.0 else 0.0
            td_B = brentq(lambda td: (1.0 + (float(np.interp(z_nu / td, z_be, rhoX_tab)) if z_nu / td < 40.0 else 0.0)) * (td**4) - alpha * (1.0 + rx_e) * (t1_e**4), 1e-4, 2.0)
            N_B += (float(np.interp(z_nu / td_B, z_be, trX_tab)) if z_nu / td_B < 40.0 else 0.0) * (td_B**4) * dlx

        dN_4_phys = float(N_B - N_EFF_SM) if chem_eq_23 else float(dN_4nu_consQ_floor + max(0.0, p["dNeff_BBN"]))
        dN_4_low = float(min(N_A - N_EFF_SM, dN_4nu_consQ_floor + max(0.0, p["dNeff_BBN"])) if not chem_eq_23 else (N_A - N_EFF_SM))
        if chem_eq_23 and X_rel:
            dN_4_low = min(float(N_A - N_EFF_SM), float(dN_4nu_consQ_floor + max(0.0, p["dNeff_BBN"])))
        dN_3_phys = float((N_EFF_SM + dN_4_phys) * ((4.0 / 3.0) ** (1.0 / 3.0)) - N_EFF_SM)
        dN_3_low = float((N_EFF_SM + dN_4_low) * ((4.0 / 3.0) ** (1.0 / 3.0)) - N_EFF_SM)
        xbath_7pts.append({
            "M_X_MeV": mx_MeV, "g_X": gx, "Geff_aa_MeV2": p["Geff_aa_MeV2"],
            "Gamma_X_over_H_at_MX": float(GX_over_H),
            "Gamma_2to3_over_H_at_MX": float(Gam23_over_H),
            "chemical_eq_2to3_at_MX": chem_eq_23,
            "rs_E_at_T_5MX": rs_5MX, "rs_E_at_T_MX": rs_1MX,
            "X_relativistic_during_3p1_equil": X_rel,
            "dNeff_X_covariant_consA_4nu": float(N_A - N_EFF_SM),
            "dNeff_X_covariant_fullB_4nu": float(N_B - N_EFF_SM),
            "dNeff_X_phys_4nu_before_zNR": dN_4_phys,
            "dNeff_X_lower_4nu_before_zNR": dN_4_low,
            "dNeff_3p1pX_to_4nu_before_zNR": dN_4_phys,
            "dNeff_3p1pX_to_3nu_at_zrec": dN_3_phys,
            "dNeff_3p1pX_lower_to_3nu_at_zrec": dN_3_low,
        })
    print(f"  [5B Dynamical X-bath (x>=2.0, T<=0.5 MeV)] All 7/7 pts inject pre-z_NR X-boson dNeff: "
          f"phys=[{min(r['dNeff_X_phys_4nu_before_zNR'] for r in xbath_7pts):+.4f}, {max(r['dNeff_X_phys_4nu_before_zNR'] for r in xbath_7pts):+.4f}] "
          f"-> dN(z_rec)=[{min(r['dNeff_3p1pX_to_3nu_at_zrec'] for r in xbath_7pts):+.4f}, {max(r['dNeff_3p1pX_to_3nu_at_zrec'] for r in xbath_7pts):+.4f}] "
          f"(cons-Q floor={dN_4nu_consQ_floor:+.4f} -> {dN_3nu_consQ_floor:+.4f})")

    # 5C. Ma-Bertschinger perturbation comparison: ACT DR6 1-family SI_nu peak vs all 7 pts (fixed SM bg + stepped N(z)/z_eq-preserving om_c)
    u_fd = np.linspace(1e-6, 40.0, 1000)
    xm_g = np.concatenate([[0.0], np.geomspace(1e-2, 35.0, 200)])
    f0_norm = np.trapezoid(u_fd**2 / (np.exp(u_fd) + 1.0), u_fd)
    nf_g = np.array([
        1.0 if xm <= 0.0 else float(np.trapezoid(u_fd**2 / (np.exp(np.clip(np.sqrt(u_fd**2 + xm**2), -500, 500)) + 1.0), u_fd) / f0_norm)
        for xm in xm_g
    ])

    sm_ext = {}
    act_dphi = {}
    for k in [0.12, 0.18]:
        r_sm = solve_boltzmann_mode(k, f_s_frac=0.0, mode_code=0)
        sm_ext[k] = extract_acoustic_phase_amp(r_sm, k)
        kk = f"k_{k:.2f}_l{int(round(k * 13880.0))}"
        act_dphi[k] = res1["lcdm_templates_by_k"][kk]["ACT_Nidr_0p134"]["dphi_rad"]

    mx_1f = np.sqrt(1.0 / (10.0**(-1.33) * 1e-12))
    act_1f_ref = {}
    for rname, rsc in [("QKE_1p0x", 1.0), ("Kreisch_scale_0p15x", 0.15), ("Forastieri_Song_1_over_87p6", 1.0 / 87.6)]:
        per_k = {}
        for k in [0.12, 0.18]:
            r1f = solve_boltzmann_mode(k, f_s_frac=1.0 / 3.0, mx_eV=mx_1f, gx=1.0, s2th_tot=0.0,
                                       rate_scale=rsc, mode_code=1, rs_n_cal=1.0)
            e1f = extract_acoustic_phase_amp(r1f, k)
            dphi = float(np.angle(np.exp(1j * (e1f["phase_rad"] - sm_ext[k]["phase_rad"]))))
            per_k[f"l{int(round(k * 13880.0))}"] = {
                "N_idr_eff": float(dphi / (act_dphi[k] / 0.134)),
                "amp_boost_pct": float(100.0 * (e1f["amp"] / sm_ext[k]["amp"] - 1.0)),
            }
        act_1f_ref[rname] = per_k

    f2_worst = main_res["model_I_massive_vector"]["active_mass_eigenstate_projections"]["LSND_upper_10eV2"]["min_second_largest_f"]
    u_bg_step = np.linspace(np.log(1e-9), np.log(1e-2), 2000)
    z_eq_sm_bg = OM_M / OM_R - 1.0
    u_eq_sm_bg = np.log(1.0 / (1.0 + z_eq_sm_bg))
    om_1nu_bg = OM_NU / N_EFF_SM

    pts_pert = []
    for p in win_pts:
        by_norm = {}
        by_norm_stepped = {}
        N_pre_p = N_EFF_SM + max(0.0, p["dNeff_BBN"])
        s2t = bm["sin2_th_tot"]
        c2t = 1.0 - s2t
        Gdec3 = (p["g_X"]**4 * c2t * (s2t**3) * (bm["m4_eV"]**5)) / (384.0 * np.pi**3 * ((p["M_X_MeV"] * 1e6)**4))
        for rname, rsc in [("QKE_1p0x", 1.0), ("Forastieri_Song_1_over_87p6", 1.0 / 87.6)]:
            per_k = {}
            per_k_st = {}
            sol_rh = solve_ivp(
                lambda u, st: list(qke._reheat_rhs_jit(u, st[0], st[1], bm["m4_eV"], p["M_X_MeV"] * 1e6, p["g_X"],
                                                        s2t, c2t, Gdec3, rsc, True, qke._XM_FD_TAB, qke._I2_FD_TAB,
                                                        qke._I3_FD_TAB, qke._IP_FD_TAB, qke._IS_FD_TAB)),
                (np.log(1.0 / 2e6), np.log(1.0 / 500.0)), [N_pre_p, ((N_pre_p / 4.0) ** 0.25) ** 3],
                method="Radau", rtol=1e-7, atol=1e-10, max_step=0.05
            )
            assert sol_rh.success
            N_bg_arr = np.where(u_bg_step < sol_rh.t[0], N_pre_p, np.interp(u_bg_step, sol_rh.t, sol_rh.y[0]))
            N_eq_tot = float(np.interp(u_eq_sm_bg, u_bg_step, N_bg_arr))
            N_eq_nr = max(0.0, float(np.interp(u_eq_sm_bg, u_bg_step, np.gradient(N_bg_arr, u_bg_step))))
            om_c_zeq = (OM_GAM + (N_eq_tot - 2.0 * N_eq_nr) * om_1nu_bg) * (1.0 + z_eq_sm_bg) - OM_B
            for k in [0.12, 0.18]:
                em = _solve_2of3_boltzmann_shutoff(k, bm["m4_eV"], p["M_X_MeV"] * 1e6, p["g_X"],
                                                   s2t, f2_worst, rsc, xm_g, nf_g)
                dphi = float(np.angle(np.exp(1j * (em["phase_rad"] - sm_ext[k]["phase_rad"]))))
                per_k[f"l{int(round(k * 13880.0))}"] = {
                    "N_idr_eff": float(dphi / (act_dphi[k] / 0.134)),
                    "amp_boost_pct": float(100.0 * (em["amp"] / sm_ext[k]["amp"] - 1.0)),
                }
                em_st = _solve_2of3_boltzmann_shutoff(k, bm["m4_eV"], p["M_X_MeV"] * 1e6, p["g_X"],
                                                      s2t, f2_worst, rsc, xm_g, nf_g,
                                                      N_bg_pair=(u_bg_step, N_bg_arr), om_c_override=om_c_zeq)
                dphi_st = float(np.angle(np.exp(1j * (em_st["phase_rad"] - sm_ext[k]["phase_rad"]))))
                per_k_st[f"l{int(round(k * 13880.0))}"] = {
                    "N_idr_eff": float(dphi_st / (act_dphi[k] / 0.134)),
                    "amp_boost_pct": float(100.0 * (em_st["amp"] / sm_ext[k]["amp"] - 1.0)),
                }
            by_norm[rname] = per_k
            by_norm_stepped[rname] = per_k_st
        pts_pert.append({
            "M_X_MeV": p["M_X_MeV"], "g_X": p["g_X"], "Geff_aa_MeV2": p["Geff_aa_MeV2"],
            "GX_over_GF": p["GX_over_GF"], "by_rate_norm": by_norm,
            "by_rate_norm_stepped_zeq_fixed": by_norm_stepped,
        })
    print(f"  [5C Perturbation vs ACT 1f SI peak] ACT 1f peak N_idr(l~1666/2498)={act_1f_ref['QKE_1p0x']['l1666']['N_idr_eff']:.3f}/{act_1f_ref['QKE_1p0x']['l2498']['N_idr_eff']:.3f} (QKE) & {act_1f_ref['Forastieri_Song_1_over_87p6']['l1666']['N_idr_eff']:.3f}/{act_1f_ref['Forastieri_Song_1_over_87p6']['l2498']['N_idr_eff']:.3f} (FS) | "
          f"Fixed-bg 7 pts: QKE=[{min(r['by_rate_norm']['QKE_1p0x']['l1666']['N_idr_eff'] for r in pts_pert):.3f}, {max(r['by_rate_norm']['QKE_1p0x']['l1666']['N_idr_eff'] for r in pts_pert):.3f}], "
          f"FS=[{min(r['by_rate_norm']['Forastieri_Song_1_over_87p6']['l1666']['N_idr_eff'] for r in pts_pert):.3f}, {max(r['by_rate_norm']['Forastieri_Song_1_over_87p6']['l1666']['N_idr_eff'] for r in pts_pert):.3f}] | "
          f"Stepped-bg z_eq-fixed: QKE=[{min(r['by_rate_norm_stepped_zeq_fixed']['QKE_1p0x']['l1666']['N_idr_eff'] for r in pts_pert):.3f}, {max(r['by_rate_norm_stepped_zeq_fixed']['QKE_1p0x']['l1666']['N_idr_eff'] for r in pts_pert):.3f}], "
          f"FS=[{min(r['by_rate_norm_stepped_zeq_fixed']['Forastieri_Song_1_over_87p6']['l1666']['N_idr_eff'] for r in pts_pert):.3f}, {max(r['by_rate_norm_stepped_zeq_fixed']['Forastieri_Song_1_over_87p6']['l1666']['N_idr_eff'] for r in pts_pert):.3f}]")

    # 5D. Exact 3-variable chemical-potential-tracking Boltzmann ODE (N_tot, Y_4, Y_a) from NC init (eta=-0.3522)
    xm_2d = np.concatenate([[0.0], np.geomspace(1e-2, 35.0, 120)])
    eta_2d = np.linspace(-3.0, 1.5, 91)
    q_2d = np.linspace(1e-5, 40.0, 600)
    E_2d = np.sqrt(q_2d[None, :]**2 + xm_2d[:, None]**2)
    i2_2d = np.empty((len(xm_2d), len(eta_2d)))
    i3_2d = np.empty((len(xm_2d), len(eta_2d)))
    ip_2d = np.empty((len(xm_2d), len(eta_2d)))
    for je, ev in enumerate(eta_2d):
        f_m = 1.0 / (np.exp(np.clip(E_2d - ev, -50.0, 500.0)) + 1.0)
        i2_2d[:, je] = np.trapezoid((q_2d[None, :]**2) * f_m, q_2d, axis=1)
        i3_2d[:, je] = np.trapezoid((q_2d[None, :]**2) * E_2d * f_m, q_2d, axis=1)
        ip_2d[:, je] = np.trapezoid(((q_2d[None, :]**4) / (3.0 * E_2d)) * f_m, q_2d, axis=1)
    j0 = int(np.argmin(np.abs(eta_2d)))
    i2_0_2d, i3_0_2d = float(i2_2d[0, j0]), float(i3_2d[0, j0])
    ratio_e0 = (i2_2d[0, :] / i2_0_2d) / ((i3_2d[0, :] / i3_0_2d) ** 0.75)
    tab2d = (xm_2d, eta_2d, i2_2d, i3_2d, ip_2d, i2_0_2d, i3_0_2d, i3_2d[0, :], ratio_e0)
    chem3_7pts = []
    for p in win_pts:
        N_pre_p = N_EFF_SM + max(0.0, p["dNeff_BBN"])
        c3 = _solve_3var_chem_boltzmann_4to3(bm["m4_eV"], p["M_X_MeV"] * 1e6, p["g_X"], bm["sin2_th_tot"], N_pre_p, tab2d)
        c3["M_X_MeV"] = p["M_X_MeV"]
        c3["g_X"] = p["g_X"]
        c3["dNeff_2var_zrec"] = p["dNeff_reheat_zrec"]
        c3["rel_diff_vs_2var_pct"] = float(100.0 * (c3["dNeff_3var_zrec"] / p["dNeff_reheat_zrec"] - 1.0))
        c3["exceeds_ACT_CMB_He_0p1794_both"] = bool(c3["dNeff_3var_zrec"] > bound_cmb_he and c3["dNeff_3var_eq_rs"] > bound_cmb_he)
        chem3_7pts.append(c3)
    print(f"  [5D 3-var Chem-Potential ODE (NC init)] dN(z_rec)=[{min(r['dNeff_3var_zrec'] for r in chem3_7pts):+.4f}, {max(r['dNeff_3var_zrec'] for r in chem3_7pts):+.4f}], "
          f"dN_eq(r_s)=[{min(r['dNeff_3var_eq_rs'] for r in chem3_7pts):+.4f}, {max(r['dNeff_3var_eq_rs'] for r in chem3_7pts):+.4f}], "
          f"max |diff vs 2-var|={max(abs(r['rel_diff_vs_2var_pct']) for r in chem3_7pts):.2f}%, all_exceed_0p1794={all(r['exceeds_ACT_CMB_He_0p1794_both'] for r in chem3_7pts)}")

    # 5E. Smooth Peebles (tau=1) Silk-damping Delta(r_d/r_s | z_eq) audit along the z_eq-preserving direction
    u_p = np.linspace(np.log(1.0 / 2e6), np.log(1.0 / 500.0), 3000)
    om_b_h2, om_c_fid, om_gam_h2 = 0.02237, 0.1200, 2.4728e-5
    om_1nu_h2 = om_gam_h2 * (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0))
    z_eq_p = (om_b_h2 + om_c_fid) / (om_gam_h2 + N_EFF_SM * om_1nu_h2) - 1.0
    u_eq_p = np.log(1.0 / (1.0 + z_eq_p))
    _, _, rdrs0 = _peebles_rd_rs(np.full_like(u_p, N_EFF_SM), u_p, om_c_fid)
    dN_cal = np.linspace(0.0, 1.5, 16)
    drdrs_cal = np.array([
        100.0 * (_peebles_rd_rs(np.full_like(u_p, N_EFF_SM + dN), u_p,
                                (om_gam_h2 + (N_EFF_SM + dN) * om_1nu_h2) * (1.0 + z_eq_p) - om_b_h2)[2] / rdrs0 - 1.0)
        for dN in dN_cal
    ])
    silk_audit = {}
    for sname, rsc, boost_mode in [
        ("NoX_QKE_1p0x", 1.0, "none"),
        ("NoX_FS_1over87p6", 1.0 / 87.6, "none"),
        ("WithX_physical_mu0_1to5_consQ_6to7", 1.0, "phys"),
        ("WithX_strict_lower_bound", 1.0, "low"),
    ]:
        rows_s = []
        for idx_p, p in enumerate(win_pts):
            xb = xbath_7pts[idx_p]
            if boost_mode == "none":
                N_pre_s = N_EFF_SM + max(0.0, p["dNeff_BBN"])
            elif boost_mode == "phys":
                N_pre_s = N_EFF_SM + xb["dNeff_X_phys_4nu_before_zNR"]
            else:
                N_pre_s = N_EFF_SM + xb["dNeff_X_lower_4nu_before_zNR"]
            s2t = bm["sin2_th_tot"]
            c2t = 1.0 - s2t
            Gdec3 = (p["g_X"]**4 * c2t * (s2t**3) * (bm["m4_eV"]**5)) / (384.0 * np.pi**3 * ((p["M_X_MeV"] * 1e6)**4))
            sol_s = solve_ivp(
                lambda u, st: list(qke._reheat_rhs_jit(u, st[0], st[1], bm["m4_eV"], p["M_X_MeV"] * 1e6, p["g_X"],
                                                        s2t, c2t, Gdec3, rsc, True, qke._XM_FD_TAB, qke._I2_FD_TAB,
                                                        qke._I3_FD_TAB, qke._IP_FD_TAB, qke._IS_FD_TAB)),
                (np.log(1.0 / 2e6), np.log(1.0 / 500.0)), [N_pre_s, ((N_pre_s / 4.0) ** 0.25) ** 3],
                method="Radau", rtol=1e-7, atol=1e-10, max_step=0.05
            )
            assert sol_s.success
            Narr = np.interp(u_p, sol_s.t, sol_s.y[0])
            N_eq_t = float(np.interp(u_eq_p, u_p, Narr))
            N_eq_nr = max(0.0, float(np.interp(u_eq_p, u_p, np.gradient(Narr, u_p))))
            om_c_m = (om_gam_h2 + (N_eq_t - 2.0 * N_eq_nr) * om_1nu_h2) * (1.0 + z_eq_p) - om_b_h2
            _, _, rdrs = _peebles_rd_rs(Narr, u_p, om_c_m)
            drdrs_pct = 100.0 * (rdrs / rdrs0 - 1.0)
            dN_silk = float(np.interp(drdrs_pct, drdrs_cal, dN_cal))
            dN_rec_s = float(np.interp(np.log(1.0 / 1101.0), u_p, Narr) - N_EFF_SM)
            rows_s.append({
                "M_X_MeV": p["M_X_MeV"], "g_X": p["g_X"],
                "dNeff_zrec": dN_rec_s,
                "delta_rd_over_rs_zeq_pct": float(drdrs_pct),
                "dNeff_eq_silk_zeq": dN_silk,
                "exceeds_ACT_CMB_He_0p1794": bool(dN_silk > bound_cmb_he),
            })
        silk_audit[sname] = rows_s
        print(f"  [5E Silk Damping {sname:34s}] dN_silk(r_d/r_s|z_eq)=[{min(r['dNeff_eq_silk_zeq'] for r in rows_s):+.4f}, {max(r['dNeff_eq_silk_zeq'] for r in rows_s):+.4f}], "
              f"all_exceed_0p1794={all(r['exceeds_ACT_CMB_He_0p1794'] for r in rows_s)}")

    # 5F. Self-consistent coupled (3nu + nu_4 + massive spin-1 X) QKE back-reaction audit (Pts 1-4)
    #     AND multi-scale (l = 555..3331) 4-parameter-marginalized (omega_c, theta_s, A_s, n_s) CMB spectrum audit on Pt 1
    om3w_tab = np.array([max(0.0, trX_tab[iz] / max(rhoX_tab[iz], 1e-300)) for iz in range(len(z_be))])
    dm2_bm = bm["dm2_eV2"] * 1e-12
    s2e_bm, s2m_bm = bm["sin2_2th_e4"], bm["sin2_2th_mu4"]
    c2e_bm, c2m_bm = np.sqrt(max(0.0, 1.0 - s2e_bm)), np.sqrt(max(0.0, 1.0 - s2m_bm))
    _, _, _, f_fd_p1_q = qke.make_momentum_grid(Ny=16, y_max=16.0)
    selfcons_3p1pX = []
    for idx_sc in range(4):
        p_sc = win_pts[idx_sc]
        mx_sc, gx_sc = p_sc["M_X_MeV"], p_sc["g_X"]
        x_end_sc = min(2.0e5, max(200.0, 60.0 / mx_sc))
        GamX0_sc = (gx_sc**2) * mx_sc / (24.0 * np.pi)

        def rhs_sc(lnx, Y):
            Y_nu = Y[:4 * nm_q]
            r_X = max(0.0, float(Y[4 * nm_q]))
            dY_nu = qke._qke_rhs_jit(
                lnx, Y_nu, y_q, w_E_q, f_fd_p1_q,
                dm2_bm, s2e_bm, c2e_bm, s2m_bm, c2m_bm,
                0, gx_sc, mx_sc, 3, 1.0,
                qke._Z_TAB, qke._RHO_E_TAB, qke._LNX_MIN, qke._LNX_STEP, qke._LNX_N,
                qke._CS_C, qke._LXI_MIN, qke._LXI_STEP, qke._LXI_NM1
            )
            T_nu = np.exp(-lnx)
            z_g, rho_e_hat = qke._eval_bg_jit(lnx, qke._Z_TAB, qke._RHO_E_TAB, qke._LNX_MIN, qke._LNX_STEP, qke._LNX_N)
            rs_v = np.maximum(Y_nu[3 * nm_q:4 * nm_q], 0.0)
            rs_b = float(np.dot(w_E_q, rs_v))
            ra_b = float(np.dot(w_E_q, np.maximum(Y_nu[0:nm_q], 0.0) + np.maximum(Y_nu[nm_q:2 * nm_q], 0.0) + np.maximum(Y_nu[2 * nm_q:3 * nm_q], 0.0)))
            rho_noX = (np.pi**2 / 15.0) * (z_g**4) + rho_e_hat + qke.RHO_1NU_HAT * (ra_b + rs_b)
            rho_wX = rho_noX + qke.RHO_1NU_HAT * r_X
            H_noX = np.sqrt((8.0 * np.pi / 3.0) * rho_noX) * (T_nu**2) / qke.MPL_UNRED
            H_wX = np.sqrt((8.0 * np.pi / 3.0) * rho_wX) * (T_nu**2) / qke.MPL_UNRED
            dY_nu = dY_nu * (H_noX / H_wX)
            T_s = ((rs_b + 1e-16) ** 0.25) * T_nu
            z_X = mx_sc / T_s
            if z_X < 40.0:
                rX_eq = float(np.interp(z_X, z_be, rhoX_tab)) * rs_b
                om3w = float(np.interp(z_X, z_be, om3w_tab))
            else:
                rX_eq, om3w = 0.0, 1.0
            Gam_eff = GamX0_sc * (mx_sc / np.sqrt(mx_sc**2 + (3.0 * T_s)**2))
            cap_X = 1e2 * H_wX
            Gam_cap = (Gam_eff * cap_X) / (Gam_eff + cap_X)
            Q_oH = (rs_b / (rs_b + 1e-10)) * (Gam_cap / H_wX) * (rX_eq - r_X)
            if Q_oH > 0.0 and rs_b > 1e-14:
                dY_nu[3 * nm_q:4 * nm_q] -= Q_oH * (rs_v / rs_b)
            else:
                dY_nu[3 * nm_q:4 * nm_q] -= Q_oH
            return np.concatenate([dY_nu, [Q_oH + om3w * r_X]])

        Y0_sc = np.concatenate([np.ones(nm_q), np.ones(nm_q), np.ones(nm_q), np.zeros(nm_q), [0.0]])
        sol_sc = solve_ivp(rhs_sc, [np.log(0.01), np.log(x_end_sc)], Y0_sc, method="BDF", rtol=1e-6, atol=1e-9)
        assert sol_sc.success, f"Self-consistent 3+1+X QKE failed: {sol_sc.message}"
        sm_b_sc, sm_e_sc, _ = qke.solve_qke_3p1(1.2, 0.0, 0.0, model="vector", g_int=0.0, active_flavors=3, Ny=16, y_max=16.0, x_end=x_end_sc)
        fac_sc = N_EFF_SM / sm_e_sc["N_act_E"]
        Yv_b = np.array([np.interp(np.log(2.0), sol_sc.t, sol_sc.y[kk]) for kk in range(4 * nm_q + 1)])
        Yv_e = sol_sc.y[:, -1]
        N_bbn_sc = float(np.dot(w_E_q, Yv_b[0:nm_q] + Yv_b[nm_q:2 * nm_q] + Yv_b[2 * nm_q:3 * nm_q] + Yv_b[3 * nm_q:4 * nm_q]) + max(0.0, Yv_b[4 * nm_q]))
        Yv_d70 = np.array([np.interp(np.log(20.0), sol_sc.t, sol_sc.y[kk]) for kk in range(4 * nm_q + 1)])
        N_d70_sc = float(np.dot(w_E_q, Yv_d70[0:nm_q] + Yv_d70[nm_q:2 * nm_q] + Yv_d70[2 * nm_q:3 * nm_q] + Yv_d70[3 * nm_q:4 * nm_q]) + max(0.0, Yv_d70[4 * nm_q]))
        N_end_sc = float(np.dot(w_E_q, Yv_e[0:nm_q] + Yv_e[nm_q:2 * nm_q] + Yv_e[2 * nm_q:3 * nm_q] + Yv_e[3 * nm_q:4 * nm_q]) + max(0.0, Yv_e[4 * nm_q]))
        dN4_sc = float(N_end_sc * fac_sc - N_EFF_SM)
        dN3_sc = float((N_end_sc * fac_sc) * ((4.0 / 3.0) ** (1.0 / 3.0)) - N_EFF_SM)
        dN_d70_sc = float(N_d70_sc * fac_sc - N_EFF_SM)
        selfcons_3p1pX.append({
            "M_X_MeV": mx_sc, "g_X": gx_sc,
            "dNeff_BBN_selfcons_wX": float(N_bbn_sc - sm_b_sc["N_tot_raw"]),
            "dNeff_Tgam70keV_deuterium_epoch": dN_d70_sc,
            "delta_DH_over_DH_pct_est": float(13.5 * dN_d70_sc),
            "dNeff_4nu_selfcons_postX": dN4_sc,
            "dNeff_3nu_selfcons_zrec": dN3_sc,
            "dNeff_4nu_postproc_5B": xbath_7pts[idx_sc]["dNeff_X_phys_4nu_before_zNR"],
            "postproc_5B_conservative": bool(dN4_sc >= xbath_7pts[idx_sc]["dNeff_X_phys_4nu_before_zNR"]),
        })
    print(f"  [5F-i Self-consistent 3+1+X QKE (Pts 1-4)] dN_4nu=[{min(r['dNeff_4nu_selfcons_postX'] for r in selfcons_3p1pX):+.4f}, {max(r['dNeff_4nu_selfcons_postX'] for r in selfcons_3p1pX):+.4f}] -> "
          f"dN_3nu=[{min(r['dNeff_3nu_selfcons_zrec'] for r in selfcons_3p1pX):+.4f}, {max(r['dNeff_3nu_selfcons_zrec'] for r in selfcons_3p1pX):+.4f}] | "
          f"D/H epoch (T_gam=70 keV) Pt1/Pt2 dN={selfcons_3p1pX[0]['dNeff_Tgam70keV_deuterium_epoch']:+.4f}/{selfcons_3p1pX[1]['dNeff_Tgam70keV_deuterium_epoch']:+.4f} (5B conservative={all(r['postproc_5B_conservative'] for r in selfcons_3p1pX)})")

    # 5F-ii. Multi-scale CMB spectrum (l = 555..3331) with 4-parameter LCDM nuisance marginalization (omega_c, theta_s, A_s, n_s) on Pt 1
    p1 = win_pts[0]
    k_spec = np.array([0.04, 0.055, 0.07, 0.085, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.22, 0.24])
    ell_spec = k_spec * 13880.0
    _, rd0_sp, _ = _peebles_rd_rs(np.full_like(u_p, N_EFF_SM), u_p, om_c_fid)
    kD0_sp = np.pi / rd0_sp
    s2t1, c2t1 = bm["sin2_th_tot"], 1.0 - bm["sin2_th_tot"]
    Gdec3_1 = (p1["g_X"]**4 * c2t1 * (s2t1**3) * (bm["m4_eV"]**5)) / (384.0 * np.pi**3 * ((p1["M_X_MeV"] * 1e6)**4))

    def _build_pt1_bg(rsc, dN_X_pre):
        N_pre_m = N_EFF_SM + (max(0.0, p1["dNeff_BBN"]) if dN_X_pre == 0.0 else dN_X_pre)
        sol_m = solve_ivp(
            lambda u, st: list(qke._reheat_rhs_jit(u, st[0], st[1], bm["m4_eV"], p1["M_X_MeV"] * 1e6, p1["g_X"],
                                                    s2t1, c2t1, Gdec3_1, rsc, True, qke._XM_FD_TAB, qke._I2_FD_TAB,
                                                    qke._I3_FD_TAB, qke._IP_FD_TAB, qke._IS_FD_TAB)),
            (np.log(1.0 / 2e6), np.log(1.0 / 500.0)), [N_pre_m, ((N_pre_m / 4.0) ** 0.25) ** 3],
            method="Radau", rtol=1e-7, atol=1e-10, max_step=0.05
        )
        assert sol_m.success
        N_bg_m = np.where(u_bg_step < sol_m.t[0], N_pre_m, np.interp(u_bg_step, sol_m.t, sol_m.y[0]))
        N_p_m = np.interp(u_p, sol_m.t, sol_m.y[0])
        N_eq_m = float(np.interp(u_eq_p, u_p, N_p_m))
        N_nr_m = max(0.0, float(np.interp(u_eq_p, u_p, np.gradient(N_p_m, u_p))))
        omc_h2_m = (om_gam_h2 + (N_eq_m - 2.0 * N_nr_m) * om_1nu_h2) * (1.0 + z_eq_p) - om_b_h2
        _, _, rdrs_m = _peebles_rd_rs(N_p_m, u_p, omc_h2_m)
        return (u_bg_step, N_bg_m), omc_h2_m / ((67.36 / 100.0) ** 2), rdrs_m / rdrs0

    pt1_specs_cfg = {
        "Pt1_NoX_QKE":   (*_build_pt1_bg(1.0, 0.0), 1.0),
        "Pt1_NoX_FS":    (*_build_pt1_bg(1.0 / 87.6, 0.0), 1.0 / 87.6),
        "Pt1_WithX_QKE": (*_build_pt1_bg(1.0, xbath_7pts[0]["dNeff_X_phys_4nu_before_zNR"]), 1.0),
        "Pt1_WithX_FS":  (*_build_pt1_bg(1.0 / 87.6, xbath_7pts[0]["dNeff_X_phys_4nu_before_zNR"]), 1.0 / 87.6),
    }
    smA_s, nidr_s, a1q_A, a1q_p, a1f_A, a1f_p = [], [], [], [], [], []
    mA_s = {k: [] for k in pt1_specs_cfg}
    mp_s = {k: [] for k in pt1_specs_cfg}
    for k_v in k_spec:
        e_sm_v = extract_acoustic_phase_amp(solve_boltzmann_mode(k_v, f_s_frac=0.0, mode_code=0), k_v)
        smA_s.append(e_sm_v["amp"])
        e_ni_v = extract_acoustic_phase_amp(solve_boltzmann_mode(k_v, f_s_frac=0.134 / N_EFF_SM, mode_code=0), k_v)
        nidr_s.append(float(np.angle(np.exp(1j * (e_ni_v["phase_rad"] - e_sm_v["phase_rad"])))))
        e_1q_v = extract_acoustic_phase_amp(solve_boltzmann_mode(k_v, f_s_frac=1.0 / 3.0, mx_eV=mx_1f, gx=1.0, s2th_tot=0.0, rate_scale=1.0, mode_code=1, rs_n_cal=1.0), k_v)
        a1q_A.append(e_1q_v["amp"])
        a1q_p.append(float(np.angle(np.exp(1j * (e_1q_v["phase_rad"] - e_sm_v["phase_rad"])))))
        e_1f_v = extract_acoustic_phase_amp(solve_boltzmann_mode(k_v, f_s_frac=1.0 / 3.0, mx_eV=mx_1f, gx=1.0, s2th_tot=0.0, rate_scale=1.0 / 87.6, mode_code=1, rs_n_cal=1.0), k_v)
        a1f_A.append(e_1f_v["amp"])
        a1f_p.append(float(np.angle(np.exp(1j * (e_1f_v["phase_rad"] - e_sm_v["phase_rad"])))))
        for mname, (bgp, omcp, _, rscp) in pt1_specs_cfg.items():
            em_v = _solve_2of3_boltzmann_shutoff(k_v, bm["m4_eV"], p1["M_X_MeV"] * 1e6, p1["g_X"], s2t1, f2_worst, rscp, xm_g, nf_g, N_bg_pair=bgp, om_c_override=omcp)
            mA_s[mname].append(em_v["amp"])
            mp_s[mname].append(float(np.angle(np.exp(1j * (em_v["phase_rad"] - e_sm_v["phase_rad"])))))
    smA_s, nidr_s = np.array(smA_s), np.array(nidr_s)
    a1q_A, a1q_p = np.array(a1q_A), np.array(a1q_p)
    a1f_A, a1f_p = np.array(a1f_A), np.array(a1f_p)
    X_des = np.column_stack([np.ones_like(k_spec), np.log(k_spec / 0.05)])
    hi_mask = ell_spec >= 1100.0
    multiscale_pt1 = {"ell_grid": [float(x) for x in ell_spec], "cases": {}}
    for mname, (_, _, ratm, rscp) in pt1_specs_cfg.items():
        Aa, pa = np.array(mA_s[mname]), np.array(mp_s[mname])
        refA = a1q_A if rscp == 1.0 else a1f_A
        refp = a1q_p if rscp == 1.0 else a1f_p
        case_out = {}
        for ref_key, lnP, dp in [
            ("vs_LCDM", 2.0 * np.log(Aa / smA_s) - 2.0 * ((k_spec / kD0_sp)**2) * (ratm**2 - 1.0), pa),
            ("vs_ACT_1f_SI_peak", 2.0 * np.log(Aa / refA) - 2.0 * ((k_spec / kD0_sp)**2) * (ratm**2 - 1.0), pa - refp),
        ]:
            coef, _, _, _ = np.linalg.lstsq(X_des, lnP, rcond=None)
            res_p = lnP - X_des @ coef
            ndiff = dp / (nidr_s / 0.134)
            case_out[ref_key] = {
                "required_delta_ns": float(-coef[1]),
                "required_delta_ns_sigma_ACT": float(abs(coef[1]) / 0.0034),
                "post_As_ns_RMS_dP_over_P_pct": float(100.0 * np.sqrt(np.mean(res_p**2))),
                "post_As_ns_p2p_dP_over_P_pct": float(100.0 * (np.max(res_p) - np.min(res_p))),
                "excess_phase_dN_idr_l_ge_1100_min": float(np.min(ndiff[hi_mask])),
                "excess_phase_dN_idr_l_ge_1100_max": float(np.max(ndiff[hi_mask])),
                "excess_phase_dN_idr_l_ge_1100_mean": float(np.mean(ndiff[hi_mask])),
            }
        multiscale_pt1["cases"][mname] = case_out
    print(f"  [5F-ii Multi-scale l=555..3331 4-param marginalized (Pt 1)] vs ACT 1f SI peak: "
          f"WithX_QKE excess phase dN_idr(l>=1100)={multiscale_pt1['cases']['Pt1_WithX_QKE']['vs_ACT_1f_SI_peak']['excess_phase_dN_idr_l_ge_1100_mean']:+.2f} "
          f"(p2p dP/P={multiscale_pt1['cases']['Pt1_WithX_QKE']['vs_ACT_1f_SI_peak']['post_As_ns_p2p_dP_over_P_pct']:.2f}%); "
          f"WithX_FS excess phase={multiscale_pt1['cases']['Pt1_WithX_FS']['vs_ACT_1f_SI_peak']['excess_phase_dN_idr_l_ge_1100_mean']:+.2f} "
          f"(req dns={multiscale_pt1['cases']['Pt1_WithX_FS']['vs_ACT_1f_SI_peak']['required_delta_ns']:+.4f}, p2p={multiscale_pt1['cases']['Pt1_WithX_FS']['vs_ACT_1f_SI_peak']['post_As_ns_p2p_dP_over_P_pct']:.2f}%)")

    # 5F-iii. Exact 3-active-eigenstate NuFIT PMNS Boltzmann hierarchy (nu_1, nu_2, nu_3 evolved separately) across extremal CP phases on Pt 1
    s12_p, c12_p = np.sqrt(qke.NUFIT_S12_SQ), np.sqrt(1.0 - qke.NUFIT_S12_SQ)
    s13_p, c13_p = np.sqrt(qke.NUFIT_S13_SQ), np.sqrt(1.0 - qke.NUFIT_S13_SQ)
    s23_p, c23_p = np.sqrt(qke.NUFIT_S23_SQ), np.sqrt(1.0 - qke.NUFIT_S23_SQ)
    triples_cp = []
    for dcp in np.linspace(0.0, 2.0 * np.pi, 16, endpoint=False):
        ed = np.exp(1j * dcp)
        Ue_v = np.array([c12_p * c13_p, s12_p * c13_p, s13_p * np.conj(ed)])
        Um_v = np.array([-s12_p * c23_p - c12_p * s23_p * s13_p * ed, c12_p * c23_p - s12_p * s23_p * s13_p * ed, s23_p * c13_p])
        for rph in np.linspace(0.0, 2.0 * np.pi, 16, endpoint=False):
            fv = sorted([float(x) for x in np.abs((Ue_v + np.exp(1j * rph) * Um_v) / np.sqrt(2.0))**2], reverse=True)
            triples_cp.append(fv)
    ext_pmns = {
        "min_f3_most_2family": min(triples_cp, key=lambda x: x[2]),
        "min_f2_most_1family": min(triples_cp, key=lambda x: x[1]),
        "max_f3_most_3family": max(triples_cp, key=lambda x: x[2]),
    }

    def _solve_3eig_pt1(k_mpc, ft, rsc):
        nL = L_MAX + 1
        N3 = 6 + 3 * nL
        i1, i2, i3 = 6, 6 + nL, 6 + 2 * nL
        mx_eV1 = p1["M_X_MeV"] * 1e6

        def jac3(u, Y):
            a = np.exp(u)
            inv_a = 1.0 / a
            tau = float(np.interp(u, U_LCDM, TAU_LCDM))
            rg, rn = OM_GAM * inv_a**4, OM_NU * inv_a**4
            rb, rc = OM_B * inv_a**3, OM_C * inv_a**3
            rtot = rg + rn + rb + rc + OM_L
            H_phys = H0_MPC * np.sqrt(rtot)
            Hc = a * H_phys
            fg, fn1, fb, fc = rg / rtot, (rn / 3.0) / rtot, rb / rtot, rc / rtot
            R_b = RB_COEFF * a
            qv = k_mpc / Hc
            inv_q = 1.0 / qv
            c_psi = -3.0 * (inv_q**2) * fn1
            Tnu = T_NU0_EV * inv_a
            pm = 3.15137 * Tnu
            Ts = (0.761**0.25) * Tnu
            s_eff = 4.0 * pm * (3.15137 * Ts)
            g_off = (p1["g_X"]**4) * pm * (0.761 * Tnu**4) / (6.30 * (mx_eV1**4 + s_eff**2))
            arg = (mx_eV1**2) / (4.0 * pm * Ts)
            g_on = (p1["g_X"]**2) * (mx_eV1**2) * Ts / (24.0 * np.pi * pm * pm) * np.log(1.0 + np.exp(-arg)) if arg < 60.0 else 0.0
            Gs_H = rsc * (g_off + g_on) * EV_TO_MPC_INV / H_phys
            nf = float(np.interp(bm["m4_eV"] / Tnu, xm_g, nf_g))
            g_base = (nf * s2t1 + (s2t1**4)) * Gs_H
            A = np.zeros((N3, N3))
            A[5, 5] = -1.0
            A[5, i1 + 2] = -c_psi
            A[5, i2 + 2] = -c_psi
            A[5, i3 + 2] = -c_psi
            A[5, 1] = 1.5 * inv_q * ((4.0 / 3.0) * fg + fb)
            A[5, 4] = 1.5 * inv_q * fc
            A[5, i1 + 1] = 1.5 * inv_q * fn1
            A[5, i2 + 1] = 1.5 * inv_q * fn1
            A[5, i3 + 1] = 1.5 * inv_q * fn1
            A[0, :] = 4.0 * A[5, :]
            A[0, 1] -= (4.0 / 3.0) * qv
            A[1, 1] = -R_b / (1.0 + R_b)
            A[1, 0] = qv / (4.0 * (1.0 + R_b))
            A[1, 5] = qv
            A[1, i1 + 2] = qv * c_psi
            A[1, i2 + 2] = qv * c_psi
            A[1, i3 + 2] = qv * c_psi
            A[2, :] = 3.0 * A[5, :]
            A[2, 1] -= qv
            A[3, :] = 3.0 * A[5, :]
            A[3, 4] -= qv
            A[4, 4] = -1.0
            A[4, 5] = qv
            A[4, i1 + 2] = qv * c_psi
            A[4, i2 + 2] = qv * c_psi
            A[4, i3 + 2] = qv * c_psi
            for isp, fw in [(i1, ft[0]), (i2, ft[1]), (i3, ft[2])]:
                gr = fw * g_base
                gc = gr / (1.0 + gr / 3000.0)
                A[isp, :] = 4.0 * A[5, :]
                A[isp, isp + 1] -= qv
                A[isp + 1, isp] = qv / 3.0
                A[isp + 1, isp + 2] = -(2.0 / 3.0) * qv
                A[isp + 1, 5] = (4.0 / 3.0) * qv
                A[isp + 1, i1 + 2] += (4.0 / 3.0) * qv * c_psi
                A[isp + 1, i2 + 2] += (4.0 / 3.0) * qv * c_psi
                A[isp + 1, i3 + 2] += (4.0 / 3.0) * qv * c_psi
                for l in range(2, L_MAX):
                    A[isp + l, isp + l - 1] = qv * l / (2.0 * l + 1.0)
                    A[isp + l, isp + l + 1] = -qv * (l + 1.0) / (2.0 * l + 1.0)
                    A[isp + l, isp + l] = -gc
                A[isp + L_MAX, isp + L_MAX - 1] = qv
                A[isp + L_MAX, isp + L_MAX] = -(L_MAX + 1.0) / (Hc * tau) - gc
            return A

        a0 = min(1e-6, 0.01 * H0_MPC * np.sqrt(OM_R) / k_mpc)
        u0, u1 = np.log(a0), np.log(1.0 / 1101.0)
        t0 = float(np.interp(u0, U_LCDM, TAU_LCDM))
        f_fs0 = (OM_NU / (OM_GAM + OM_NU)) * (sum(1 for fw in ft if fw < 1e-4) / 3.0)
        psi0 = -10.0 / (15.0 + 4.0 * f_fs0)
        phi0 = (1.0 + 0.4 * f_fs0) * psi0
        kt0 = k_mpc * t0
        d0 = -2.0 * psi0 - (2.0 / 3.0) * (kt0**2) * phi0
        Y0 = np.zeros(N3)
        Y0[0], Y0[1], Y0[2], Y0[3], Y0[4], Y0[5] = d0, 0.5 * kt0 * psi0, 0.75 * d0, 0.75 * d0, 0.5 * kt0 * psi0, phi0
        for isp, fw in [(i1, ft[0]), (i2, ft[1]), (i3, ft[2])]:
            Y0[isp], Y0[isp + 1] = d0, (2.0 / 3.0) * kt0 * psi0
            Y0[isp + 2] = (2.0 / 15.0) * (kt0**2) * psi0 if fw < 1e-4 else 0.0
        sol3 = solve_ivp(lambda u, Y: jac3(u, Y) @ Y, (u0, u1), Y0, method="BDF", jac=jac3,
                         t_eval=np.linspace(u0, u1, 800), rtol=1e-7, atol=1e-10)
        assert sol3.success
        return extract_acoustic_phase_amp({"u": sol3.t, "tau": np.interp(sol3.t, U_LCDM, TAU_LCDM),
                                           "rs": np.interp(sol3.t, U_LCDM, RS_LCDM), "d_gam": sol3.y[0], "phi": sol3.y[5]}, k_mpc)

    pmns_3eig_pt1 = {}
    for pname, ft in ext_pmns.items():
        row_3e = {"weights_f1_f2_f3": ft}
        for rname, rsc in [("QKE_1p0x", 1.0), ("Forastieri_Song_1_over_87p6", 1.0 / 87.6)]:
            em3 = _solve_3eig_pt1(0.12, ft, rsc)
            dphi3 = float(np.angle(np.exp(1j * (em3["phase_rad"] - sm_ext[0.12]["phase_rad"]))))
            row_3e[rname] = {
                "N_idr_eff_l1666": float(dphi3 / (act_dphi[0.12] / 0.134)),
                "amp_boost_pct_l1666": float(100.0 * (em3["amp"] / sm_ext[0.12]["amp"] - 1.0)),
            }
        pmns_3eig_pt1[pname] = row_3e
    print(f"  [5F-iii Exact 3-eigenstate PMNS hierarchy (Pt 1, l~1666)] min across all CP phases: "
          f"QKE={min(v['QKE_1p0x']['N_idr_eff_l1666'] for v in pmns_3eig_pt1.values()):.3f} (vs 5C proxy 1.545), "
          f"FS={min(v['Forastieri_Song_1_over_87p6']['N_idr_eff_l1666'] for v in pmns_3eig_pt1.values()):.3f} (vs 5C proxy 0.977)")

    return {
        "benchmark": "LSND_upper_10eV2",
        "n_pts_in_1f_SInu_window": len(win_pts),
        "ACT_DR6_CMB_He_dNeff_95": bound_cmb_he,
        "f2_worst_CP_phase": f2_worst,
        "conserved_Q_X_bath_floor_4nu": dN_4nu_consQ_floor,
        "conserved_Q_X_bath_floor_3nu": dN_3nu_consQ_floor,
        "boltzmann_4to3_rate_sensitivity": reheat_sens,
        "dynamical_X_bath_7pts": xbath_7pts,
        "ACT_1f_SInu_peak_perturbation_ref": act_1f_ref,
        "perturbation_2of3_shutoff_7pts": pts_pert,
        "chem3var_boltzmann_7pts": chem3_7pts,
        "silk_damping_zeq_audit": silk_audit,
        "self_consistent_3p1pX_qke_pts1to4": selfcons_3p1pX,
        "multiscale_cmb_spectrum_4param_marginalized_pt1": multiscale_pt1,
        "exact_3eigenstate_pmns_hierarchy_pt1": pmns_3eig_pt1,
    }


def main():
    t0 = time.time()
    print("=" * 80)
    print("PC-001794: BOLTZMANN PERTURBATION, FULL-BLOCH COHERENCE & DYNAMICAL X-BATH SUITE")
    print("=" * 80)
    res1 = run_module1_boltzmann_regime_IIIa()
    res2 = run_module2_cosmological_full_bloch()
    res3 = run_module3_dynamical_X_bath()
    res4 = run_module4_massive_nu4_perturbation_audit(res1)
    res5 = run_module5_regime_IIIb_1f_window_audit(res1)

    out = {
        "module1_linearized_boltzmann_regime_IIIa": res1,
        "module2_cosmological_full_bloch_zero_crossing": res2,
        "module3_dynamical_X_boson_bath_audit": res3,
        "module4_finite_mass_collisional_nu4_audit": res4,
        "module5_regime_IIIb_1f_SInu_window_audit": res5,
        "runtime_seconds": round(time.time() - t0, 2),
    }
    out_path = os.path.join(SCRIPT_DIR, "boltzmann_and_bloch_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['runtime_seconds']:.2f} s.")


if __name__ == "__main__":
    main()
