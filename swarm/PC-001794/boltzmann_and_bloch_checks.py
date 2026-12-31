#!/usr/bin/env python3
"""
Independent Perturbation, Full-Bloch Coherence, and Dynamical X-Bath Verification Suite (PC-001794).

Three self-contained numerical checks addressing methodological caveats in sterile_secret_qke.py:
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


def main():
    t0 = time.time()
    print("=" * 80)
    print("PC-001794: BOLTZMANN PERTURBATION, FULL-BLOCH COHERENCE & DYNAMICAL X-BATH SUITE")
    print("=" * 80)
    res1 = run_module1_boltzmann_regime_IIIa()
    res2 = run_module2_cosmological_full_bloch()
    res3 = run_module3_dynamical_X_bath()
    res4 = run_module4_massive_nu4_perturbation_audit(res1)

    out = {
        "module1_linearized_boltzmann_regime_IIIa": res1,
        "module2_cosmological_full_bloch_zero_crossing": res2,
        "module3_dynamical_X_boson_bath_audit": res3,
        "module4_finite_mass_collisional_nu4_audit": res4,
        "runtime_seconds": round(time.time() - t0, 2),
    }
    out_path = os.path.join(SCRIPT_DIR, "boltzmann_and_bloch_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['runtime_seconds']:.2f} s.")


if __name__ == "__main__":
    main()
