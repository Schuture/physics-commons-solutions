#!/usr/bin/env python3
"""
Self-contained, reproducible numerical & analytical verification suite for PC-005241:
"Mechanism of photoinduced terahertz reflectivity and nonlinear response under
 narrow-band single-phonon pumping in underdoped YBa2Cu3O6+x"

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 reproduce_pc005241.py

Outputs (in the same directory as this script):
  - results_summary.json  (every table, convergence check, fit, and diagnostic quoted in solution.md)
  - fig1_3wave_dispersion_damping.png
  - fig2_reflectivity_comparison.png
  - fig3_shg_diagnostics.png
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import time
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, root
from scipy.linalg import eig, solve, solve_sylvester, expm
from scipy.special import jv
from numba import njit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(__file__).resolve().parent

# Physical constants (units: THz, rad/ps, um, ps, meV; SI for real-space field conversions)
C0 = 299.792458          # um / ps
TWOPI = 2.0 * np.pi
HBAR_THZ_MEV = 4.135667696
KB_MEV_PER_K = 0.08617333262
HBAR_SI = 1.054571817e-34
EPS0_SI = 8.8541878128e-12
E_CHARGE = 1.602176634e-19
E_STAR = 2.0 * E_CHARGE

# Standard underdoped YBa2Cu3O6.5 parameters (2505.03358, 2004.13049, 2110.03704, 1905.08356)
PARAMS = {
    "d1_um": 3.3e-4,      # 3.3 Angstrom intra-bilayer spacing
    "d2_um": 8.4e-4,      # 8.4 Angstrom inter-bilayer spacing
    "eps_inf": 20.25,     # background c-axis permittivity (n_0 = 4.5)
    "f_p1": 14.2,         # THz, upper intra-bilayer Josephson plasma frequency
    "f_p2_SC": 0.9,       # THz, lower inter-bilayer Josephson plasma frequency (T < Tc)
    "f_p2_PG": 0.0,       # THz, local-pairing pseudogap (2505.03358: zero inter-bilayer Josephson coupling)
    "beta1": 3.0e-5,      # in-plane screening parameter beta_1 = d1*D/(4*lambda_ab^2) (2505.03358 App. B)
    "gamma1_PG": 0.5,     # THz, intra-bilayer c-axis damping above Tc
    "gamma2_PG": 1.2,     # THz, equilibrium inter-bilayer c-axis damping above Tc (sigma_n/eps0 ~ 24.3 THz)
    "gamma2_pumped": 2.67,# THz, pumped quasiparticle damping (sigma_n/eps0 = 54 THz, cf. 2110.03704 App. C)
}


# =============================================================================
# PART A: Exact (q_x, q_z) Bilayer Maxwell-Josephson Electrodynamics & 3-Wave
# =============================================================================

def slab_eps(omega, f_p, gamma_f, eps_inf):
    w_p = TWOPI * f_p
    g = TWOPI * gamma_f
    return eps_inf * (1.0 - (w_p**2) / (omega**2) + 1j * g / omega)


def transfer_matrix_exact(omega, qx, f_p1, f_p2, gamma1_f, gamma2_f, eps_inf,
                          d1_um, d2_um, beta1, Gamma_par_f=0.0, eta_Q=0.0):
    """Exact 2x2 TM unit-cell transfer matrix M_cell = S_2 T_1 S_1 T_2 on (E_x, c*B_y)^T."""
    e1 = slab_eps(omega, f_p1, gamma1_f, eps_inf)
    e2 = slab_eps(omega, f_p2, gamma2_f, eps_inf)

    def slab_T(e_a, d_a):
        fac = 1.0 - (C0**2 * qx**2) / (omega**2 * e_a)
        k2 = (omega / C0)**2 * eps_inf * fac
        k = np.sqrt(k2 + 0j)
        kd = k * d_a
        c = np.cos(kd)
        sk = d_a * (1.0 - kd**2 / 6.0 + kd**4 / 120.0) if abs(kd) < 1e-6 else np.sin(kd) / k
        return np.array([[c, 1j * (omega / C0) * fac * sk],
                         [1j * (omega / C0) * eps_inf * sk, c]], dtype=complex)

    T1 = slab_T(e1, d1_um)
    T2 = slab_T(e2, d2_um)
    G = TWOPI * Gamma_par_f
    beta_eff = beta1 * omega / (omega + 1j * G)
    s_base = -2j * beta_eff * C0 / (omega * d1_um)
    S1 = np.array([[1.0, 0.0], [s_base * (1.0 + eta_Q), 1.0]], dtype=complex)
    S2 = np.array([[1.0, 0.0], [s_base * (1.0 - eta_Q), 1.0]], dtype=complex)
    return S2 @ T1 @ S1 @ T2


def dispersion_thinslab_lossless(qx, qz, f_p1, f_p2, eps_inf, d1_um, d2_um, beta1):
    """Closed-form roots of exact thin-slab dispersion (1 + X)(1 + Y) = cos^2(q_z D / 2)."""
    D = d1_um + d2_um
    beta2 = (d2_um / d1_um) * beta1
    Q2 = (C0**2 / eps_inf) * qx**2
    w1_2 = (TWOPI * f_p1)**2
    w2_2 = (TWOPI * f_p2)**2
    S2 = np.sin(0.5 * qz * D)**2
    K = (1.0 + beta1) * (1.0 + beta2) - (1.0 - S2)
    a = K
    b = -K * (w1_2 + w2_2) - Q2 * (beta1 * (1.0 + beta2) + beta2 * (1.0 + beta1))
    c = (K * w1_2 * w2_2
         + Q2 * (beta1 * (1.0 + beta2) * w2_2 + beta2 * (1.0 + beta1) * w1_2)
         + beta1 * beta2 * Q2**2)
    disc = np.maximum(b**2 - 4.0 * a * c, 0.0)
    u_L = (-b - np.sqrt(disc)) / (2.0 * a)
    u_U = (-b + np.sqrt(disc)) / (2.0 * a)
    return np.sqrt(np.maximum(u_L, 0.0)) / TWOPI, np.sqrt(np.maximum(u_U, 0.0)) / TWOPI


def mode_3wave_coupling(qx, qz, f_p1, f_p2, eps_inf, d1_um, d2_um, beta1):
    """Exact canonical dynamical matrix M_0 and linear 3-wave perturbation dM/d(eta) at (qx, qz)."""
    D = d1_um + d2_um
    beta2 = (d2_um / d1_um) * beta1
    Q2 = (C0**2 / eps_inf) * qx**2
    w1_2 = (TWOPI * f_p1)**2
    w2_2 = (TWOPI * f_p2)**2
    phi = 0.5 * qz * D

    W2 = np.diag([w1_2, w2_2]).astype(complex)
    Db_sqrt = np.diag([np.sqrt(beta1), np.sqrt(beta2)]).astype(complex)
    K0 = np.array([[1.0 + beta1, -np.cos(phi)], [-np.cos(phi), 1.0 + beta2]], dtype=complex)
    K0_inv = np.linalg.inv(K0)
    sigma_y = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    dK_deta = np.sin(phi) * sigma_y

    M0 = W2 + Q2 * (Db_sqrt @ K0_inv @ Db_sqrt)
    dM_deta = -Q2 * (Db_sqrt @ K0_inv @ dK_deta @ K0_inv @ Db_sqrt)

    evals, evecs = np.linalg.eigh(M0)
    w_L = np.sqrt(max(evals[0].real, 0.0))
    w_U = np.sqrt(max(evals[1].real, 0.0))
    v_L, v_U = evecs[:, 0], evecs[:, 1]
    M_UL = np.vdot(v_U, dM_deta @ v_L)
    M_LL = np.vdot(v_L, dM_deta @ v_L)
    M_UU = np.vdot(v_U, dM_deta @ v_U)
    g_UL_per_eta = abs(M_UL) / (4.0 * np.sqrt(max(w_U * w_L, 1e-30)))
    g_exact_pi = (1.0 / (4.0 * np.sqrt((1.0 + beta1) * (1.0 + beta2)))) * np.sqrt(
        max((w_U**2 - w1_2) * (w_L**2 - w2_2), 0.0) / max(w_U * w_L, 1e-30)
    )
    return {
        "f_L": float(w_L / TWOPI), "f_U": float(w_U / TWOPI),
        "g_UL_THz_per_eta": float(g_UL_per_eta / TWOPI),
        "g_UL_exact_pi_formula_THz": float(g_exact_pi / TWOPI),
        "abs_M_LL": float(abs(M_LL)), "abs_M_UU": float(abs(M_UU)),
    }


def find_resonant_qx_at_qz(f_ph, qz, f_p1, f_p2, eps_inf, d1_um, d2_um, beta1):
    if f_ph <= f_p1 + f_p2 + 1e-9:
        return None
    def eq(qx):
        fL, fU = dispersion_thinslab_lossless(qx, qz, f_p1, f_p2, eps_inf, d1_um, d2_um, beta1)
        return (fL + fU) - f_ph
    qx_hi = 0.05
    while eq(qx_hi) < 0 and qx_hi < 1e4:
        qx_hi *= 2.0
    if eq(0.0) * eq(qx_hi) > 0:
        return None
    qx_s = brentq(eq, 0.0, qx_hi, xtol=1e-12, rtol=1e-12)
    fL, fU = dispersion_thinslab_lossless(qx_s, qz, f_p1, f_p2, eps_inf, d1_um, d2_um, beta1)
    return float(qx_s), float(fL), float(fU)


def floquet_stability_multiharmonic(qx, qz, f_ph, eta0, gamma_L_f, gamma_U_f,
                                    p, f_p2, N_harm=4, include_4wave_exact=True):
    """Exact multi-harmonic Floquet exponent solver for driven 2-mode bilayer dynamical matrix."""
    D = p["d1_um"] + p["d2_um"]
    beta1 = p["beta1"]
    beta2 = (p["d2_um"] / p["d1_um"]) * beta1
    Q2 = (C0**2 / p["eps_inf"]) * qx**2
    w1_2 = (TWOPI * p["f_p1"])**2
    w2_2 = (TWOPI * f_p2)**2
    phi = 0.5 * qz * D
    w_ph = TWOPI * f_ph

    W2 = np.diag([w1_2, w2_2]).astype(complex)
    Db_sqrt = np.diag([np.sqrt(beta1), np.sqrt(beta2)]).astype(complex)
    sigma_y = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    K0 = np.array([[1.0 + beta1, -np.cos(phi)], [-np.cos(phi), 1.0 + beta2]], dtype=complex)
    K0_inv = np.linalg.inv(K0)

    n_quad = max(64, 8 * N_harm)
    thetas = np.linspace(0.0, TWOPI, n_quad, endpoint=False)
    M_samples = np.zeros((n_quad, 2, 2), dtype=complex)
    M0 = W2 + Q2 * (Db_sqrt @ K0_inv @ Db_sqrt)
    dM = -Q2 * (Db_sqrt @ K0_inv @ (np.sin(phi) * sigma_y) @ K0_inv @ Db_sqrt)
    for idx, th in enumerate(thetas):
        et = eta0 * np.cos(th)
        if include_4wave_exact:
            inv_1me2 = 1.0 / (1.0 - et**2)
            Kt = np.array([
                [beta1 + inv_1me2, inv_1me2 * (-np.cos(phi) - 1j * et * np.sin(phi))],
                [inv_1me2 * (-np.cos(phi) + 1j * et * np.sin(phi)), beta2 + inv_1me2]
            ], dtype=complex)
            M_samples[idx] = W2 + Q2 * (Db_sqrt @ np.linalg.inv(Kt) @ Db_sqrt)
        else:
            M_samples[idx] = M0 + et * dM

    _, V = np.linalg.eigh(M0)
    Gamma_mat = V @ np.diag([2.0 * TWOPI * gamma_L_f, 2.0 * TWOPI * gamma_U_f]) @ V.conj().T

    M_fourier = {
        k: np.mean(M_samples * np.exp(1j * k * thetas)[:, None, None], axis=0)
        for k in range(-2 * N_harm, 2 * N_harm + 1)
    }

    Nh = 2 * N_harm + 1
    F = np.zeros((4 * Nh, 4 * Nh), dtype=complex)
    for i_n, n in enumerate(range(-N_harm, N_harm + 1)):
        r0 = 4 * i_n
        F[r0:r0+4, r0:r0+4] += 1j * n * w_ph * np.eye(4)
        F[r0:r0+2, r0+2:r0+4] += np.eye(2)
        F[r0+2:r0+4, r0+2:r0+4] -= Gamma_mat
        for i_m, m in enumerate(range(-N_harm, N_harm + 1)):
            F[r0+2:r0+4, 4*i_m:4*i_m+2] -= M_fourier[n - m]

    evals = eig(F, right=False)
    mu_max = evals[np.argmax(evals.real)]
    return float(mu_max.real), float(abs(mu_max.imag) / TWOPI)


def floquet_dissipative_drude_stability_at_pi(qx, f_ph, eta0, gamma1_f, gamma2_f, Gamma_par_f, p, f_p2=0.0, N_harm=3):
    """Exact 6-state time-dependent dissipative Drude Floquet stability solver at q_z = pi/D."""
    beta1 = p["beta1"]
    beta2 = (p["d2_um"] / p["d1_um"]) * beta1
    ct2 = C0**2 / p["eps_inf"]
    w1_2 = (TWOPI * p["f_p1"])**2
    w2_2 = (TWOPI * f_p2)**2
    g1 = TWOPI * gamma1_f
    g2 = TWOPI * gamma2_f
    Gp = TWOPI * Gamma_par_f
    w_ph = TWOPI * f_ph

    W2 = np.diag([w1_2, w2_2]).astype(complex)
    Gc = np.diag([g1, g2]).astype(complex)
    Db_sqrt = np.diag([np.sqrt(beta1), np.sqrt(beta2)]).astype(complex)
    Db = np.diag([beta1, beta2]).astype(complex)

    n_quad = max(64, 8 * N_harm)
    thetas = np.linspace(0.0, TWOPI, n_quad, endpoint=False)
    A_samples = np.zeros((n_quad, 6, 6), dtype=complex)
    for idx, th in enumerate(thetas):
        et = eta0 * np.cos(th)
        inv_1me2 = 1.0 / (1.0 - et**2)
        S_et = inv_1me2 * np.array([[1.0, -1j * et], [1j * et, 1.0]], dtype=complex)
        Kt = Db + S_et
        Kt_inv = np.linalg.inv(Kt)
        A = np.zeros((6, 6), dtype=complex)
        A[0:2, 2:4] = np.eye(2)
        A[2:4, 0:2] = -W2
        A[2:4, 2:4] = -Gc
        A[2:4, 4:6] = 1j * qx * ct2 * Db_sqrt
        A[4:6, 2:4] = 1j * qx * (Kt_inv @ Db_sqrt)
        A[4:6, 4:6] = -Gp * (Kt_inv @ S_et)
        A_samples[idx] = A

    A_fourier = {
        k: np.mean(A_samples * np.exp(1j * k * thetas)[:, None, None], axis=0)
        for k in range(-2 * N_harm, 2 * N_harm + 1)
    }

    Nh = 2 * N_harm + 1
    F = np.zeros((6 * Nh, 6 * Nh), dtype=complex)
    for i_n, n in enumerate(range(-N_harm, N_harm + 1)):
        r0 = 6 * i_n
        F[r0:r0+6, r0:r0+6] += 1j * n * w_ph * np.eye(6)
        for i_m, m in enumerate(range(-N_harm, N_harm + 1)):
            F[r0:r0+6, 6*i_m:6*i_m+6] += A_fourier[n - m]

    evals = eig(F, right=False)
    non_gauge = [ev for ev in evals if abs(ev) > 1e-6 and abs(ev - 1j * round(ev.imag / w_ph) * w_ph) > 1e-6]
    mu_max = max(non_gauge, key=lambda z: z.real)
    return float(mu_max.real), float(abs(mu_max.imag) / TWOPI)


def complex_dispersion_exact_damped(qx, qz, f_p1, f_p2, gamma1_f, gamma2_f, Gamma_par_f, p, f_guess):
    D = p["d1_um"] + p["d2_um"]
    target = np.cos(qz * D)
    def fun(xy):
        fc = xy[0] + 1j * xy[1]
        M = transfer_matrix_exact(
            TWOPI * fc, qx, f_p1, f_p2, gamma1_f, gamma2_f,
            p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"], Gamma_par_f=Gamma_par_f
        )
        val = 0.5 * np.trace(M) - target
        return [val.real, val.imag]
    sol = root(fun, [f_guess.real, f_guess.imag], tol=1e-12)
    return sol.x[0] + 1j * sol.x[1], bool(sol.success and np.linalg.norm(sol.fun) < 1e-8)


# =============================================================================
# PART B: Symmetry-Consistent Secondary q_z=pi/D -> q_z=0 Floquet-Fresnel & FDTD
# =============================================================================

def eps_bilayer_eff(omega, f_p1, f_p2, gamma1_f, gamma2_f, eps_inf, d1_frac):
    d2_frac = 1.0 - d1_frac
    w1, w2 = TWOPI * f_p1, TWOPI * f_p2
    g1, g2 = TWOPI * gamma1_f, TWOPI * gamma2_f
    e1 = eps_inf * (1.0 - (w1**2) / (omega**2) + 1j * g1 / omega)
    e2 = eps_inf * (1.0 - (w2**2) / (omega**2) + 1j * g2 / omega)
    return (e1 * e2) / (d1_frac * e2 + d2_frac * e1)


def fresnel_eq_reflectivity(f_arr, f_p1, f_p2, gamma1_f, gamma2_f, eps_inf, d1_frac):
    w = TWOPI * f_arr
    eps = eps_bilayer_eff(w, f_p1, f_p2, gamma1_f, gamma2_f, eps_inf, d1_frac)
    n = np.sqrt(eps + 0j)
    flip = (n.imag < 0) | ((np.abs(n.imag) < 1e-14) & (n.real < 0))
    n = np.where(flip, -n, n)
    r = (1.0 - n) / (1.0 + n)
    sigma_THz = -1j * f_arr * (eps - eps_inf)
    return r, np.abs(r)**2, n, sigma_THz


def invert_reflectivity_to_sigma(f_arr, r_complex, eps_inf):
    n_eff = (1.0 - r_complex) / (1.0 + r_complex)
    sigma_THz = -1j * f_arr * (n_eff**2 - eps_inf)
    return n_eff, sigma_THz.real, sigma_THz.imag


def _solve_floquet_bvp(K2_mat, w_m, m0):
    M = len(w_m)
    k2_vals, V = eig(K2_mat)
    k_vals = np.sqrt(k2_vals + 0j)
    flip = (k_vals.imag < 0) | ((np.abs(k_vals.imag) < 1e-13) & (k_vals.real < 0))
    k_vals = np.where(flip, -k_vals, k_vals)
    B = (1.0 + (C0 * k_vals[None, :]) / w_m[:, None]) * V
    rhs = np.zeros(M, dtype=complex)
    rhs[m0] = 2.0
    t_vec = solve(B, rhs)
    r_vec = V @ t_vec
    r_vec[m0] -= 1.0
    return r_vec[m0], abs(r_vec[m0])**2


def floquet_fresnel_bilayer(f_s, f_drive, channel_type, drive_amp,
                            f_p1, f_p2, gamma1_f, gamma2_f, eps_inf, d1_frac,
                            N_harm=10, dc_shift=0.0):
    """
    Symmetry-consistent multi-harmonic Floquet-Fresnel boundary-value solver on w_m = w_s + m * w_drive.
    All channels below respect sigma_h mirror parity at q_z = 0 (no symmetry-forbidden linear cos(w_ph t) terms):
      - '4wave_bilayer': 2505.03358 two-phonon modulation w_p1^2(t) = w_p1^2*(1 + dc_shift + 2*drive_amp*cos(w_d t))
      - 'S1_slab1_wp1': slab-1 Josephson cos(phi_1^(pi)) or direct Q^2(t) modulation
            w_p1^2(t) = w_p1^2*(1 + dc_shift + 2*drive_amp*cos(w_d t))
      - 'S3a_slab2_jacobi': exact Jacobi-Anger slab-2 Josephson cos(Phi_0 cos(w_L* t))
            w_p2^2(t) = w_p2^2*[J0(Phi_0) + 2*sum_{k>=1} (-1)^k J_{2k}(Phi_0) cos(2k w_L* t)],
            with drive_amp = Phi_0 and f_drive = 2*f_L*
      - 'S3b_slab2_kerr': symmetry-allowed slab-2 Kerr dielectric modulation
            eps_2(t) = eps_2(w) + eps_inf*(dc_shift + 2*drive_amp*cos(w_d t))
      - 'S3c_slab2_mass': phenomenological slab-2 mass-term modulation (2110.03704 App. C)
            L2(t) has w_p2^2 + (2pi)^2*(dc_shift + 2*drive_amp*cos(w_d t)), drive_amp = A2 [THz^2]
    """
    ms = np.arange(-N_harm, N_harm + 1)
    M = len(ms)
    m0 = N_harm
    f_m = f_s + ms * f_drive
    w_m = np.where(np.abs(TWOPI * f_m) < 1e-9, 1e-9, TWOPI * f_m)

    ct2 = C0**2 / eps_inf
    w1_2, w2_2 = (TWOPI * f_p1)**2, (TWOPI * f_p2)**2
    g1, g2 = TWOPI * gamma1_f, TWOPI * gamma2_f
    d2_frac = 1.0 - d1_frac

    if channel_type in ("4wave_bilayer", "S1_slab1_wp1"):
        L1 = np.diag(-w_m**2 - 1j * g1 * w_m + w1_2 * (1.0 + dc_shift)).astype(complex)
        L2 = np.diag(-w_m**2 - 1j * g2 * w_m + w2_2).astype(complex)
        for i in range(M - 1):
            L1[i, i + 1] += drive_amp * w1_2
            L1[i + 1, i] += drive_amp * w1_2
        K2_mat = -(1.0 / ct2) * np.linalg.inv(d1_frac * np.linalg.inv(L1) + d2_frac * np.linalg.inv(L2))
    elif channel_type == "S3a_slab2_jacobi":
        Phi0 = drive_amp
        L1 = np.diag(-w_m**2 - 1j * g1 * w_m + w1_2).astype(complex)
        L2 = np.diag(-w_m**2 - 1j * g2 * w_m + w2_2 * jv(0, Phi0)).astype(complex)
        for k in range(1, min(7, M)):
            coeff = ((-1)**k) * jv(2 * k, Phi0) * w2_2
            for i in range(M - k):
                L2[i, i + k] += coeff
                L2[i + k, i] += coeff
        K2_mat = -(1.0 / ct2) * np.linalg.inv(d1_frac * np.linalg.inv(L1) + d2_frac * np.linalg.inv(L2))
    elif channel_type == "S3b_slab2_kerr":
        E1 = np.diag(slab_eps(w_m, f_p1, gamma1_f, eps_inf)).astype(complex)
        E2 = np.diag(slab_eps(w_m, f_p2, gamma2_f, eps_inf) + dc_shift * eps_inf).astype(complex)
        for i in range(M - 1):
            E2[i, i + 1] += drive_amp * eps_inf
            E2[i + 1, i] += drive_amp * eps_inf
        E_eff = np.linalg.inv(d1_frac * np.linalg.inv(E1) + d2_frac * np.linalg.inv(E2))
        K2_mat = np.diag((w_m**2) / (C0**2)) @ E_eff
    elif channel_type == "S3c_slab2_mass":
        A2_w = (TWOPI**2) * drive_amp
        dc_w = (TWOPI**2) * dc_shift
        L1 = np.diag(-w_m**2 - 1j * g1 * w_m + w1_2).astype(complex)
        L2 = np.diag(-w_m**2 - 1j * g2 * w_m + w2_2 + dc_w).astype(complex)
        for i in range(M - 1):
            L2[i, i + 1] += A2_w
            L2[i + 1, i] += A2_w
        K2_mat = -(1.0 / ct2) * np.linalg.inv(d1_frac * np.linalg.inv(L1) + d2_frac * np.linalg.inv(L2))
    else:
        raise ValueError(channel_type)

    return _solve_floquet_bvp(K2_mat, w_m, m0)


def slab2_mass_floquet_stability(f0, f_d, g2_f, A2_THz2, N_harm=5):
    """Exact multi-harmonic Floquet stability exponent max Re(mu) [ps^-1] of slab-2 mass-term drive."""
    w0_2 = (TWOPI * f0)**2
    wd = TWOPI * f_d
    g2 = TWOPI * g2_f
    A2_w = (TWOPI**2) * A2_THz2
    Nh = 2 * N_harm + 1
    F = np.zeros((2 * Nh, 2 * Nh), dtype=complex)
    for i, n in enumerate(range(-N_harm, N_harm + 1)):
        r = 2 * i
        F[r:r+2, r:r+2] += 1j * n * wd * np.eye(2)
        F[r, r+1] += 1.0
        F[r+1, r] += -w0_2
        F[r+1, r+1] += -g2
        if i + 1 < Nh:
            F[r+1, 2*(i+1)] += -A2_w
        if i - 1 >= 0:
            F[r+1, 2*(i-1)] += -A2_w
    evals = eig(F, right=False)
    return float(np.max(evals.real))


def finite_Q_3plasmon_dw2(f_s, fU_s, fL_s, gL_pi, M_3p_THz2):
    """Effective Kapitza plasma-frequency shift dw_p2^2 [THz^2] from finite-Q* 3-plasmon coupling
    U_pi(Q*) <-> L_0(qz=0) + L_pi(Q*-q) (cf. 2004.13049 Eq. 28, retaining both +-w_U* sidebands)."""
    M_w = (TWOPI**2) * M_3p_THz2
    w_id_m = TWOPI * (f_s - fU_s)
    w_id_p = TWOPI * (f_s + fU_s)
    wL_2 = (TWOPI * fL_s)**2
    g2 = 2.0 * TWOPI * gL_pi
    dw2_m = M_w**2 / (w_id_m**2 + 1j * g2 * w_id_m - wL_2)
    dw2_p = M_w**2 / (w_id_p**2 + 1j * g2 * w_id_p - wL_2)
    return (dw2_m + dw2_p) / (TWOPI**2)


def fdtd_1d_bilayer(f_drive, drive_amp, f_p1, f_p2, gamma1_f, gamma2_f, eps_inf, d1_frac,
                    pulse_sigma_ps=None, dx_um=0.5, dt_ps=0.001, T_total_ps=16.0,
                    L_vac_um=120.0, L_mat_um=320.0, mod_mode="cos_4w"):
    """Independent 1+1D Yee-leapfrog FDTD solver for vacuum | driven bilayer YBCO interface.
    mod_mode:
      - 'cos_4w': slab-1 w_p1^2(t) = w_p1^2*(1 + 2*drive_amp*env*cos(w_d t))
      - 'Q2_single_phonon': slab-1 w_p1^2(t) = w_p1^2*(1 + 2*drive_amp*(env*cos(w_d t))^2)
      - 'slab2_mass': slab-2 w_p2^2(t) = w_p2^2 + (2pi)^2*2*drive_amp*env*cos(w_d t) (drive_amp = A2 [THz^2])
    """
    d2_frac = 1.0 - d1_frac
    w1_2, w2_2 = (TWOPI * f_p1)**2, (TWOPI * f_p2)**2
    g1, g2, w_d = TWOPI * gamma1_f, TWOPI * gamma2_f, TWOPI * f_drive

    n_vac = int(round(L_vac_um / dx_um))
    n_mat = int(round(L_mat_um / dx_um))
    Nx = n_vac + n_mat
    i_iface = n_vac
    i_src = max(10, int(round(20.0 / dx_um)))
    i_det = n_vac - max(4, int(round(10.0 / dx_um)))

    cfl = C0 * dt_ps / dx_um
    assert cfl < 0.95
    nt = int(round(T_total_ps / dt_ps))
    t0_probe, tau_probe = 2.0, 0.08
    t_hit = t0_probe + (i_iface - i_src) * dx_um / C0

    c_mur_L = (cfl - 1.0) / (cfl + 1.0)
    cfl_mat = (C0 / np.sqrt(eps_inf)) * dt_ps / dx_um
    c_mur_R_vac = (cfl - 1.0) / (cfl + 1.0)
    c_mur_R_mat = (cfl_mat - 1.0) / (cfl_mat + 1.0)

    def run(with_mat, amp):
        E1 = np.zeros(Nx); E2 = np.zeros(Nx)
        J1 = np.zeros(Nx); J2 = np.zeros(Nx)
        H = np.zeros(Nx - 1); det = np.zeros(nt)
        a1 = (1.0 - 0.5 * g1 * dt_ps) / (1.0 + 0.5 * g1 * dt_ps)
        b1 = (dt_ps / eps_inf) / (1.0 + 0.5 * g1 * dt_ps)
        a2 = (1.0 - 0.5 * g2 * dt_ps) / (1.0 + 0.5 * g2 * dt_ps)
        b2 = (dt_ps / eps_inf) / (1.0 + 0.5 * g2 * dt_ps)
        sl = slice(i_iface, Nx - 1)
        for n in range(nt):
            t_n = n * dt_ps
            if with_mat:
                E_bar = E1.copy()
                E_bar[i_iface:] = d1_frac * E1[i_iface:] + d2_frac * E2[i_iface:]
            else:
                E_bar = E1
            H += (C0 * dt_ps / dx_um) * (E_bar[1:] - E_bar[:-1])
            if with_mat:
                env = 1.0 if pulse_sigma_ps is None else np.exp(-0.5 * ((t_n - t_hit) / pulse_sigma_ps)**2)
                if mod_mode == "cos_4w":
                    mod = 1.0 + 2.0 * amp * env * np.cos(w_d * (t_n - t_hit))
                    J1[sl] += dt_ps * eps_inf * (w1_2 * mod) * E1[sl]
                    J2[sl] += dt_ps * eps_inf * w2_2 * E2[sl]
                elif mod_mode == "Q2_single_phonon":
                    qv = env * np.cos(w_d * (t_n - t_hit))
                    mod = 1.0 + 2.0 * amp * qv * qv
                    J1[sl] += dt_ps * eps_inf * (w1_2 * mod) * E1[sl]
                    J2[sl] += dt_ps * eps_inf * w2_2 * E2[sl]
                elif mod_mode == "slab2_mass":
                    w2_t = w2_2 + (TWOPI**2) * 2.0 * amp * env * np.cos(w_d * (t_n - t_hit))
                    J1[sl] += dt_ps * eps_inf * w1_2 * E1[sl]
                    J2[sl] += dt_ps * eps_inf * w2_t * E2[sl]
                else:
                    raise ValueError(mod_mode)

            e1_1, e1_0 = E1[1], E1[0]
            e1_Rm1, e1_R = E1[Nx - 2], E1[Nx - 1]
            e2_Rm1, e2_R = E2[Nx - 2], E2[Nx - 1]

            E1[1:i_iface] += (C0 * dt_ps / dx_um) * (H[1:i_iface] - H[0:i_iface-1])
            u = (t_n - t0_probe) / tau_probe
            E1[i_src] += -u * np.exp(-0.5 * u * u)

            if with_mat:
                dH_dx = (H[i_iface:Nx-1] - H[i_iface-1:Nx-2]) / dx_um
                E1[sl] = a1 * E1[sl] + b1 * (C0 * dH_dx - J1[sl])
                E2[sl] = a2 * E2[sl] + b2 * (C0 * dH_dx - J2[sl])
                E1[Nx - 1] = e1_Rm1 + c_mur_R_mat * (E1[Nx - 2] - e1_R)
                E2[Nx - 1] = e2_Rm1 + c_mur_R_mat * (E2[Nx - 2] - e2_R)
            else:
                E1[i_iface:Nx-1] += (C0 * dt_ps / dx_um) * (H[i_iface:Nx-1] - H[i_iface-1:Nx-2])
                E1[Nx - 1] = e1_Rm1 + c_mur_R_vac * (E1[Nx - 2] - e1_R)
            E1[0] = e1_1 + c_mur_L * (E1[1] - e1_0)
            det[n] = E1[i_det]
        return det

    det_vac = run(False, 0.0)
    det_eq = run(True, 0.0)
    det_dr = run(True, drive_amp) if drive_amp != 0.0 else det_eq
    freqs = np.fft.rfftfreq(nt, d=dt_ps)
    F_inc = np.fft.rfft(det_vac)
    F_eq = np.fft.rfft(det_eq - det_vac)
    F_dr = np.fft.rfft(det_dr - det_vac)
    L_det = (i_iface - 0.5 - i_det) * dx_um
    phase = np.exp(+1j * TWOPI * freqs * (2.0 * L_det / C0))
    mask = (freqs >= 0.3) & (freqs <= 5.5) & (np.abs(F_inc) > 1e-3 * np.max(np.abs(F_inc)))
    return freqs[mask], (F_eq[mask] / F_inc[mask]) * phase[mask], (F_dr[mask] / F_inc[mask]) * phase[mask]


# =============================================================================
# PART C: Exact Analytical Bogoliubov-Langevin, Lyapunov ODE, 3D Pair-to-Phonon
#         SHG Estimate at 100 K Drude Damping & Exact Two-Time Covariance
# =============================================================================

def thermal_energy_meV(f_THz, T_K):
    hf = HBAR_THZ_MEV * f_THz
    if T_K <= 1e-6:
        return 0.5 * hf
    x = hf / (KB_MEV_PER_K * T_K)
    return 0.5 * hf if x > 500.0 else hf * (1.0 / np.expm1(x) + 0.5)


def thermal_only_meV(f_THz, T_K):
    hf = HBAR_THZ_MEV * f_THz
    if T_K <= 1e-6:
        return 0.0
    x = hf / (KB_MEV_PER_K * T_K)
    return 0.0 if x > 500.0 else hf / np.expm1(x)


def exact_cw_3wave_analytical(f_L, f_U, g_L, g_U, f_ph, g_3w_THz, T_K):
    EL_eq = thermal_energy_meV(f_L, T_K)
    EU_eq = thermal_energy_meV(f_U, T_K)
    d = f_ph - (f_L + f_U)
    gs = g_L + g_U
    denom = gs**2 + d**2
    C = (g_3w_THz**2) * (gs**2) / (g_L * g_U * denom)
    if C >= 1.0:
        return None
    dEL2 = (g_U / gs) * (C / (1.0 - C)) * (EL_eq + (f_L / f_U) * EU_eq)
    dEU2 = (g_L / gs) * (C / (1.0 - C)) * (EU_eq + (f_U / f_L) * EL_eq)
    amp_ELEU = (g_3w_THz / np.sqrt(denom)) * (np.sqrt(f_U / f_L) * EL_eq + np.sqrt(f_L / f_U) * EU_eq) / (1.0 - C)
    phase_deg = float(np.degrees(0.5 * np.pi + np.arctan2(d, gs)))
    return {"C": float(C), "dEL2": float(dEL2), "dEU2": float(dEU2),
            "amp_ELEU": float(amp_ELEU), "phase_deg": phase_deg}


def compute_3d_shg_phonon_ratio(f_ph, g1_f, g2_f, Gp_f, eta0, p, T_K=100.0, qx_mult=5.0, n_qz=32, n_qx=250):
    """3D momentum-integrated quadrature <E_U(r) E_L(r)> and pair-to-phonon SHG ratios.
    Separates:
      - thermal-only quadrature (UV-convergent over all q_x with no cutoff), and
      - full thermal+ZPF resonant shell (|det| <= 2*(gL+gU), f_L < f_ph).
    """
    D = p["d1_um"] + p["d2_um"]
    d1_f = p["d1_um"] / D
    d2_f = 1.0 - d1_f
    qx_s, fL_s, fU_s = find_resonant_qx_at_qz(f_ph, np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
    gL_ana = 0.5 * (Gp_f + g2_f)
    disc = fL_s**2 - 0.25 * (Gp_f - g2_f)**2
    fL_guess = (np.sqrt(disc) if disc > 0 else 0.5) - 1j * gL_ana
    fL_ex, _ = complex_dispersion_exact_damped(qx_s, np.pi / D, p["f_p1"], 0.0, g1_f, g2_f, Gp_f, p, fL_guess)
    fU_ex, _ = complex_dispersion_exact_damped(qx_s, np.pi / D, p["f_p1"], 0.0, g1_f, g2_f, Gp_f, p, fU_s - 0.5j * g1_f)
    gL = float(-fL_ex.imag)
    gU = float(-fU_ex.imag)
    gs = gL + gU

    qz_grid = np.linspace(0.01 * np.pi / D, np.pi / D, n_qz)
    qx_grid = np.linspace(0.2, qx_mult * qx_s, n_qx)
    dqz = qz_grid[1] - qz_grid[0]
    dqx = qx_grid[1] - qx_grid[0]

    I_quad_th = 0.0
    I_quad_fl = 0.0
    I_dEL2_fl = 0.0
    I_dEU2_fl = 0.0
    for qz_v in qz_grid:
        for qx_v in qx_grid:
            info = mode_3wave_coupling(qx_v, qz_v, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
            fLv, fUv = info["f_L"], info["f_U"]
            if fLv < 0.05:
                continue
            fL_re = np.sqrt(max(fLv**2 - 0.25 * (Gp_f - g2_f)**2, 0.05**2))
            det = f_ph - (fL_re + fUv)
            gv = info["g_UL_THz_per_eta"] * eta0
            denom = gs**2 + det**2
            C = (gv**2) * (gs**2) / (gL * gU * denom)
            if C >= 0.99:
                continue
            w = (qx_v * dqx * dqz) / (2.0 * np.pi**2)
            EL_th = thermal_only_meV(fL_re, T_K)
            EU_th = thermal_only_meV(fUv, T_K)
            I_quad_th += w * (gv * gs / denom) * (np.sqrt(fUv / fL_re) * EL_th + np.sqrt(fL_re / fUv) * EU_th) / (1.0 - C)
            if abs(det) <= 2.0 * gs and fL_re < f_ph:
                EL_fl = thermal_energy_meV(fL_re, T_K)
                EU_fl = thermal_energy_meV(fUv, T_K)
                I_quad_fl += w * (gv * gs / denom) * (np.sqrt(fUv / fL_re) * EL_fl + np.sqrt(fL_re / fUv) * EU_fl) / (1.0 - C)
                I_dEL2_fl += w * (gU / gs) * (C / (1.0 - C)) * (EL_fl + (fL_re / fUv) * EU_fl)
                I_dEU2_fl += w * (gL / gs) * (C / (1.0 - C)) * (EU_fl + (fUv / fL_re) * EL_fl)

    conv = 1e15 * E_CHARGE
    pref = EPS0_SI * p["eps_inf"] * np.sqrt(d1_f * d2_f)
    E1E2_th = I_quad_th * conv / pref
    E1E2_fl = I_quad_fl * conv / pref
    dE2_rms = np.sqrt(I_dEL2_fl * conv / (EPS0_SI * p["eps_inf"] * d2_f))
    dE1_rms = np.sqrt(I_dEU2_fl * conv / (EPS0_SI * p["eps_inf"] * d1_f))

    E_at = 5.0e9    # 50 MV/cm charge-transfer / atomic field (Delta_CT ~ 1.5 eV over 3 A)
    E_pump = 3.0e8  # 3 MV/cm narrow-band pump field (Liu et al. 2020)
    E_J1 = HBAR_SI * (TWOPI * p["f_p1"] * 1e12) / (E_STAR * (p["d1_um"] * 1e-6)) # 0.890 MV/cm
    dz_d = 0.03     # apical-oxygen displacement / Cu-O bond at 3 MV/cm

    return {
        "gL_THz": gL, "gU_THz": gU,
        "E1E2_quad_therm_Vm2": float(E1E2_th),
        "E1E2_quad_full_Vm2": float(E1E2_fl),
        "dE2_rms_MVcm": float(dE2_rms / 1e8),
        "dE1_rms_MVcm": float(dE1_rms / 1e8),
        "dphi1_rms": float(dE1_rms / E_J1),
        "R_micro_full": float((E1E2_fl / (E_at**2)) / dz_d),
        "R_micro_therm": float((E1E2_th / (E_at**2)) / dz_d),
        "R_J1_Eat_full": float((E1E2_fl / (E_J1 * E_at)) / dz_d),
        "R_J1_Epump_full": float((E1E2_fl / (E_J1 * E_pump)) / dz_d),
    }


@njit
def lyapunov_3wave_rk4(f_L, f_U, g_L, g_U, f_ph, c_0, T_K, dt, n_steps, pulse_t0, pulse_sigma):
    wL, wU = TWOPI * f_L, TWOPI * f_U
    gL, gU, wph = TWOPI * g_L, TWOPI * g_U, TWOPI * f_ph
    hfL, hfU = HBAR_THZ_MEV * f_L, HBAR_THZ_MEV * f_U
    xL, xU = hfL / (KB_MEV_PER_K * T_K), hfU / (KB_MEV_PER_K * T_K)
    EL_eq = hfL * (1.0 / np.expm1(xL) + 0.5) if xL < 500.0 else 0.5 * hfL
    EU_eq = hfU * (1.0 / np.expm1(xU) + 0.5) if xU < 500.0 else 0.5 * hfU

    S = np.zeros((4, 4))
    S[0, 0] = EL_eq / (wL * wL); S[1, 1] = EL_eq
    S[2, 2] = EU_eq / (wU * wU); S[3, 3] = EU_eq
    D = np.zeros((4, 4)); D[1, 1] = 4.0 * gL * EL_eq; D[3, 3] = 4.0 * gU * EU_eq
    A = np.zeros((4, 4))
    A[0, 1] = 1.0; A[1, 0] = -wL * wL; A[1, 1] = -2.0 * gL
    A[2, 3] = 1.0; A[3, 2] = -wU * wU; A[3, 3] = -2.0 * gU

    t_out = np.empty(n_steps); EL2_out = np.empty(n_steps)
    EU2_out = np.empty(n_steps); ELEU_out = np.empty(n_steps)

    def rhs(t, Sm):
        env = np.exp(-0.5 * ((t - pulse_t0) / pulse_sigma)**2) if pulse_sigma > 0.0 else 0.5 * (1.0 + np.tanh((t - 0.3) / 0.1))
        ct = c_0 * env * np.cos(wph * (t - pulse_t0))
        A[1, 2] = -ct; A[3, 0] = -ct
        AS = A @ Sm
        return AS + AS.T + D

    for n in range(n_steps):
        t = n * dt
        t_out[n] = t; EL2_out[n] = S[1, 1]; EU2_out[n] = S[3, 3]; ELEU_out[n] = S[1, 3]
        k1 = rhs(t, S)
        k2 = rhs(t + 0.5 * dt, S + 0.5 * dt * k1)
        k3 = rhs(t + 0.5 * dt, S + 0.5 * dt * k2)
        k4 = rhs(t + dt, S + dt * k3)
        S = S + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return t_out, EL2_out, EU2_out, ELEU_out, EL_eq, EU_eq


@njit
def lyapunov_two_time_wick_rk4(f_L, f_U, g_L, g_U, f_ph, c_0, T_K, dt, n_steps, pulse_t0, pulse_sigma, i_ref):
    """Exact noise-free Gaussian Wick two-time covariances Cov[E_L^2(t_ref), E_L^2(t)]
    and Cov[(E_U E_L)(t_ref), (E_U E_L)(t)] for t >= t_ref."""
    wL, wU = TWOPI * f_L, TWOPI * f_U
    gL, gU, wph = TWOPI * g_L, TWOPI * g_U, TWOPI * f_ph
    hfL, hfU = HBAR_THZ_MEV * f_L, HBAR_THZ_MEV * f_U
    xL, xU = hfL / (KB_MEV_PER_K * T_K), hfU / (KB_MEV_PER_K * T_K)
    EL_eq = hfL * (1.0 / np.expm1(xL) + 0.5) if xL < 500.0 else 0.5 * hfL
    EU_eq = hfU * (1.0 / np.expm1(xU) + 0.5) if xU < 500.0 else 0.5 * hfU

    S = np.zeros((4, 4))
    S[0, 0] = EL_eq / (wL * wL); S[1, 1] = EL_eq
    S[2, 2] = EU_eq / (wU * wU); S[3, 3] = EU_eq
    D = np.zeros((4, 4)); D[1, 1] = 4.0 * gL * EL_eq; D[3, 3] = 4.0 * gU * EU_eq
    A = np.zeros((4, 4))
    A[0, 1] = 1.0; A[1, 0] = -wL * wL; A[1, 1] = -2.0 * gL
    A[2, 3] = 1.0; A[3, 2] = -wU * wU; A[3, 3] = -2.0 * gU

    for n in range(i_ref):
        t = n * dt
        ct1 = c_0 * np.exp(-0.5 * ((t - pulse_t0) / pulse_sigma)**2) * np.cos(wph * (t - pulse_t0))
        A[1, 2] = -ct1; A[3, 0] = -ct1
        k1 = A @ S + (A @ S).T + D
        th = t + 0.5 * dt
        ct2 = c_0 * np.exp(-0.5 * ((th - pulse_t0) / pulse_sigma)**2) * np.cos(wph * (th - pulse_t0))
        A[1, 2] = -ct2; A[3, 0] = -ct2
        S2 = S + 0.5 * dt * k1
        k2 = A @ S2 + (A @ S2).T + D
        S3 = S + 0.5 * dt * k2
        k3 = A @ S3 + (A @ S3).T + D
        t4 = t + dt
        ct4 = c_0 * np.exp(-0.5 * ((t4 - pulse_t0) / pulse_sigma)**2) * np.cos(wph * (t4 - pulse_t0))
        A[1, 2] = -ct4; A[3, 0] = -ct4
        S4 = S + dt * k3
        k4 = A @ S4 + (A @ S4).T + D
        S = S + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    M = S.copy()
    n_post = n_steps - i_ref
    dt_out = np.empty(n_post)
    cov_EL2 = np.empty(n_post)
    cov_ELEU = np.empty(n_post)
    for k in range(n_post):
        t = (i_ref + k) * dt
        dt_out[k] = k * dt
        cov_EL2[k] = 2.0 * M[1, 1] * M[1, 1]
        cov_ELEU[k] = M[3, 3] * M[1, 1] + M[3, 1] * M[1, 3]
        ct1 = c_0 * np.exp(-0.5 * ((t - pulse_t0) / pulse_sigma)**2) * np.cos(wph * (t - pulse_t0))
        A[1, 2] = -ct1; A[3, 0] = -ct1
        k1 = A @ M
        th = t + 0.5 * dt
        ct2 = c_0 * np.exp(-0.5 * ((th - pulse_t0) / pulse_sigma)**2) * np.cos(wph * (th - pulse_t0))
        A[1, 2] = -ct2; A[3, 0] = -ct2
        k2 = A @ (M + 0.5 * dt * k1)
        k3 = A @ (M + 0.5 * dt * k2)
        t4 = t + dt
        ct4 = c_0 * np.exp(-0.5 * ((t4 - pulse_t0) / pulse_sigma)**2) * np.cos(wph * (t4 - pulse_t0))
        A[1, 2] = -ct4; A[3, 0] = -ct4
        k4 = A @ (M + dt * k3)
        M = M + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return dt_out, cov_EL2, cov_ELEU


@njit
def lyapunov_4wave_rk4(f_L, g_L, f_d, alpha_eff, T_K, dt, n_steps, pulse_t0, pulse_sigma):
    wL, gL, wd = TWOPI * f_L, TWOPI * g_L, TWOPI * f_d
    hfL = HBAR_THZ_MEV * f_L
    xL = hfL / (KB_MEV_PER_K * T_K)
    EL_eq = hfL * (1.0 / np.expm1(xL) + 0.5) if xL < 500.0 else 0.5 * hfL

    S = np.zeros((2, 2)); S[0, 0] = EL_eq / (wL * wL); S[1, 1] = EL_eq
    D = np.zeros((2, 2)); D[1, 1] = 4.0 * gL * EL_eq
    A = np.zeros((2, 2)); A[0, 1] = 1.0; A[1, 1] = -2.0 * gL
    t_out = np.empty(n_steps); EL2_out = np.empty(n_steps)

    def rhs(t, Sm):
        env = np.exp(-0.5 * ((t - pulse_t0) / pulse_sigma)**2) if pulse_sigma > 0.0 else 0.5 * (1.0 + np.tanh((t - 0.3) / 0.1))
        A[1, 0] = -wL * wL * (1.0 + 2.0 * alpha_eff * env * np.cos(wd * (t - pulse_t0)))
        AS = A @ Sm
        return AS + AS.T + D

    for n in range(n_steps):
        t = n * dt
        t_out[n] = t; EL2_out[n] = S[1, 1]
        k1 = rhs(t, S)
        k2 = rhs(t + 0.5 * dt, S + 0.5 * dt * k1)
        k3 = rhs(t + 0.5 * dt, S + 0.5 * dt * k2)
        k4 = rhs(t + dt, S + dt * k3)
        S = S + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return t_out, EL2_out, EL_eq


@njit
def stochastic_3wave_ensemble(f_L, f_U, g_L, g_U, f_ph, c_0, T_K, dt, n_steps,
                              pulse_t0, pulse_sigma, n_traj, seed, stride=5):
    np.random.seed(seed)
    wL, wU = TWOPI * f_L, TWOPI * f_U
    gL, gU, wph = TWOPI * g_L, TWOPI * g_U, TWOPI * f_ph
    hfL, hfU = HBAR_THZ_MEV * f_L, HBAR_THZ_MEV * f_U
    xL, xU = hfL / (KB_MEV_PER_K * T_K), hfU / (KB_MEV_PER_K * T_K)
    EL_eq = hfL * (1.0 / np.expm1(xL) + 0.5) if xL < 500.0 else 0.5 * hfL
    EU_eq = hfU * (1.0 / np.expm1(xU) + 0.5) if xU < 500.0 else 0.5 * hfU
    sigL = np.sqrt(4.0 * gL * EL_eq * dt)
    sigU = np.sqrt(4.0 * gU * EU_eq * dt)

    n_save = (n_steps + stride - 1) // stride
    sum_EL2 = np.zeros(n_save); sum_EL2_sq = np.zeros(n_save)
    sum_ELEU = np.zeros(n_save); sum_ELEU_sq = np.zeros(n_save)
    i_ref = min(int(round((pulse_t0 + 0.2) / (dt * stride))), n_save - 1)
    sum_cov = np.zeros(n_save)

    c_arr = np.empty(n_steps + 1)
    for n in range(n_steps + 1):
        t = n * dt
        env = np.exp(-0.5 * ((t - pulse_t0) / pulse_sigma)**2) if pulse_sigma > 0.0 else 0.5 * (1.0 + np.tanh((t - 0.3) / 0.1))
        c_arr[n] = c_0 * env * np.cos(wph * (t - pulse_t0))

    traj_EL2 = np.empty(n_save)
    for _ in range(n_traj):
        uL = np.random.normal(0.0, np.sqrt(EL_eq) / wL); vL = np.random.normal(0.0, np.sqrt(EL_eq))
        uU = np.random.normal(0.0, np.sqrt(EU_eq) / wU); vU = np.random.normal(0.0, np.sqrt(EU_eq))
        ks = 0
        for n in range(n_steps):
            if n % stride == 0:
                el2 = vL * vL; eleu = vL * vU
                traj_EL2[ks] = el2
                sum_EL2[ks] += el2; sum_EL2_sq[ks] += el2 * el2
                sum_ELEU[ks] += eleu; sum_ELEU_sq[ks] += eleu * eleu
                ks += 1
            dWL = sigL * np.random.normal(0.0, 1.0); dWU = sigU * np.random.normal(0.0, 1.0)
            c0, c1 = c_arr[n], c_arr[n + 1]
            duL1, dvL1 = vL, -wL * wL * uL - 2.0 * gL * vL - c0 * uU
            duU1, dvU1 = vU, -wU * wU * uU - 2.0 * gU * vU - c0 * uL
            uLp, vLp = uL + dt * duL1, vL + dt * dvL1 + dWL
            uUp, vUp = uU + dt * duU1, vU + dt * dvU1 + dWU
            duL2, dvL2 = vLp, -wL * wL * uLp - 2.0 * gL * vLp - c1 * uUp
            duU2, dvU2 = vUp, -wU * wU * uUp - 2.0 * gU * vUp - c1 * uLp
            uL += 0.5 * dt * (duL1 + duL2); vL += 0.5 * dt * (dvL1 + dvL2) + dWL
            uU += 0.5 * dt * (duU1 + duU2); vU += 0.5 * dt * (dvU1 + dvU2) + dWU
        ref_v = traj_EL2[i_ref]
        for k in range(n_save):
            sum_cov[k] += ref_v * traj_EL2[k]

    m_EL2 = sum_EL2 / n_traj
    se_EL2 = np.sqrt(np.maximum(sum_EL2_sq / n_traj - m_EL2**2, 0.0) / n_traj)
    m_ELEU = sum_ELEU / n_traj
    se_ELEU = np.sqrt(np.maximum(sum_ELEU_sq / n_traj - m_ELEU**2, 0.0) / n_traj)
    cov_EL2 = sum_cov / n_traj - m_EL2[i_ref] * m_EL2
    return m_EL2, se_EL2, m_ELEU, se_ELEU, cov_EL2, i_ref


def spectral_amp(t, y, f_target, t_min, t_max):
    m = (t >= t_min) & (t <= t_max)
    ts, ys = t[m], y[m] - np.mean(y[m])
    w = np.hanning(len(ts))
    return float(abs((2.0 / np.sum(w)) * np.sum(w * ys * np.exp(-1j * TWOPI * f_target * ts))))


def compressibility_dispersion_check(p):
    """Exact 2x2 finite-compressibility (Koyama-Tachiki / van der Marel) bilayer dispersion check.
    With finite 2D layer quantum capacitance C_Q = e^2 N_2D(0) and screening length l_Q = eps_0*eps_inf/C_Q,
    the coupled Maxwell-Josephson equations yield [M_bare] @ C(phi, l_Q) E = w^2 E, where
    C(phi, l_Q) = I_2 + 2*l_Q * [[1/d1, -cos(phi)/sqrt(d1*d2)], [-cos(phi)/sqrt(d1*d2), 1/d2]].
    """
    d1, d2 = p["d1_um"], p["d2_um"]
    D = d1 + d2
    ct = C0 / np.sqrt(p["eps_inf"])
    b1 = p["beta1"]
    b2 = (d2 / d1) * b1
    vL0 = np.sqrt(b2 / (1.0 + b2)) * ct

    def eigfreqs(qx, qz, fp1_b, fp2_b, lQ):
        phi = 0.5 * qz * D
        cp = np.cos(phi)
        K0 = np.array([[b1 + 1.0, -cp], [-cp, b2 + 1.0]])
        sDb = np.diag([np.sqrt(b1), np.sqrt(b2)])
        Mb = np.diag([(TWOPI * fp1_b)**2, (TWOPI * fp2_b)**2]) + (ct * qx)**2 * (sDb @ np.linalg.inv(K0) @ sDb)
        Cm = np.eye(2) + 2.0 * lQ * np.array([[1.0 / d1, -cp / np.sqrt(d1 * d2)], [-cp / np.sqrt(d1 * d2), 1.0 / d2]])
        vals = np.sort(np.real(np.linalg.eigvals(Mb @ Cm)))
        return np.sqrt(np.maximum(vals, 0.0)) / TWOPI

    cases = [
        ("incompressible", 0.0),
        ("vF_1.5e5_ms", 0.5 * d2 * (0.15 / np.sqrt(2.0) / vL0)**2),
        ("vF_2.5e5_ms", 0.5 * d2 * (0.25 / np.sqrt(2.0) / vL0)**2),
        ("lambdaTF_2.0A", (2.0e-4)**2 / (0.5 * D)),
        ("lambdaTF_3.0A", (3.0e-4)**2 / (0.5 * D)),
    ]
    res = {}
    for reg, fp2_obs in [("PG", 0.0), ("SC", 0.9)]:
        rows = []
        fL19_base = None
        for cname, lQ in cases:
            a1, a2 = 2.0 * lQ / d1, 2.0 * lQ / d2
            if fp2_obs == 0.0:
                fp1_b = p["f_p1"] / np.sqrt(1.0 + a1)
                fp2_b = 0.0
            else:
                det_C = 1.0 + 2.0 * lQ * (1.0 / d1 + 1.0 / d2)
                def res_q0(fp1_try):
                    fp2_sq = (p["f_p1"]**2 * fp2_obs**2) / (fp1_try**2 * det_C)
                    return fp1_try**2 * (1.0 + a1) + fp2_sq * (1.0 + a2) - (p["f_p1"]**2 + fp2_obs**2)
                fp1_b = float(brentq(res_q0, 5.0, 15.0))
                fp2_b = float(np.sqrt((p["f_p1"]**2 * fp2_obs**2) / (fp1_b**2 * det_C)))
            qx16 = float(brentq(lambda q: float(np.sum(eigfreqs(q, np.pi / D, fp1_b, fp2_b, lQ))) - 16.4, 0.0, 200.0))
            fL16, fU16 = eigfreqs(qx16, np.pi / D, fp1_b, fp2_b, lQ)
            qx19 = float(brentq(lambda q: float(np.sum(eigfreqs(q, np.pi / D, fp1_b, fp2_b, lQ))) - 19.2, 0.0, 200.0))
            fL19, fU19 = eigfreqs(qx19, np.pi / D, fp1_b, fp2_b, lQ)
            if fL19_base is None:
                fL19_base = float(fL19)
            dM12_19 = np.sqrt((1.0 + a1) * (1.0 + a2)) * np.sqrt(b1 * b2) / ((1.0 + b1) * (1.0 + b2)) * (ct * qx19)**2
            gUL19 = float(dM12_19 / (4.0 * np.sqrt((TWOPI * fU19) * (TWOPI * fL19))) / TWOPI)
            rows.append({
                "case": cname, "2lQ_d1": float(a1), "2lQ_d2": float(a2),
                "vs_over_vL0": float(np.sqrt(a2)), "vs_m_per_s": float(np.sqrt(a2) * vL0 * 1e6),
                "qx_16.4": qx16, "fL_16.4": float(fL16),
                "qx_19.2": qx19, "fL_19.2": float(fL19),
                "fL_19.2_pct_shift": float(100.0 * (fL19 - fL19_base) / fL19_base),
                "gUL_19.2_THz_per_eta": gUL19,
            })
        res[reg] = rows
    return res


@njit
def _nl_restoring(x, use_bessel):
    if use_bessel == 0:
        return np.sin(x)
    s = 0.0
    for j in range(16):
        cu = np.cos((j + 0.5) * np.pi / 16.0)
        s += np.sqrt(2.0) * cu * np.sin(np.sqrt(2.0) * x * cu)
    return s / 16.0


@njit
def simulate_nonlinear_3wave_ensemble(f_ph, eta0, f_p1, f_p2, gL_f, gU_f, qx_s,
                                      eps_inf, d1_um, d2_um, beta1,
                                      phi_seed, n_traj, use_bessel, dt=0.0005, n_steps=18000):
    """Nonlinear coupled q_z=pi/D bilayer Josephson sine-Gordon ODEs above threshold.
    use_bessel=0: uniform-amplitude sin(phi); use_bessel=1: exact standing-wave Galerkin
    spatial projection <sqrt(2)*cos(qx*x)*sin(sqrt(2)*phi*cos(qx*x))>_x = sqrt(2)*J_1(sqrt(2)*phi).
    """
    beta2 = (d2_um / d1_um) * beta1
    Q2 = (C0**2 / eps_inf) * qx_s**2
    w1_2 = (TWOPI * f_p1)**2; w2_2 = (TWOPI * f_p2)**2
    gL, gU = TWOPI * gL_f, TWOPI * gU_f
    wph = TWOPI * f_ph
    r12 = np.sqrt(d1_um / d2_um); r21 = 1.0 / r12
    sb1, sb2 = np.sqrt(beta1), np.sqrt(beta2)

    M11 = np.empty(2 * n_steps + 1); M22 = np.empty(2 * n_steps + 1); M12 = np.empty(2 * n_steps + 1)
    for k in range(2 * n_steps + 1):
        t = 0.5 * k * dt; et = eta0 * np.cos(wph * t); inv1 = 1.0 / (1.0 - et * et)
        a = beta1 + inv1; d_k = beta2 + inv1; b = et * inv1; det = a * d_k - b * b
        M11[k] = Q2 * beta1 * d_k / det
        M22[k] = Q2 * beta2 * a / det
        M12[k] = -Q2 * sb1 * sb2 * b / det

    wL_0 = np.sqrt(w2_2 + M22[0]); wU_0 = np.sqrt(w1_2 + M11[0])
    avg_c2 = np.zeros(n_steps); avg_v12 = np.zeros(n_steps)
    s_c2 = np.zeros(n_steps); s_p1 = np.zeros(n_steps); s_p2 = np.zeros(n_steps)

    np.random.seed(2026)
    for tr in range(n_traj):
        thL = TWOPI * np.random.random(); thU = TWOPI * np.random.random()
        p1 = phi_seed * np.cos(thU); v1 = -phi_seed * wU_0 * np.sin(thU)
        p2 = phi_seed * np.cos(thL); v2 = -phi_seed * wL_0 * np.sin(thL)
        for n in range(n_steps):
            if use_bessel == 0:
                c2 = np.cos(p2)
            else:
                c2 = 0.0
                for j in range(16):
                    c2 += np.cos(np.sqrt(2.0) * p2 * np.cos((j + 0.5) * np.pi / 16.0))
                c2 /= 16.0
            avg_c2[n] += c2; avg_v12[n] += v1 * v2
            if tr == 0:
                s_c2[n] = c2; s_p1[n] = p1; s_p2[n] = p2
            k0 = 2 * n; kh = 2 * n + 1; k1_i = 2 * n + 2
            a1_1 = -2.0 * gU * v1 - w1_2 * _nl_restoring(p1, use_bessel) - M11[k0] * p1 - r12 * M12[k0] * p2
            a2_1 = -2.0 * gL * v2 - w2_2 * _nl_restoring(p2, use_bessel) - M22[k0] * p2 - r21 * M12[k0] * p1

            p1m = p1 + 0.5 * dt * v1; v1m = v1 + 0.5 * dt * a1_1
            p2m = p2 + 0.5 * dt * v2; v2m = v2 + 0.5 * dt * a2_1
            a1_2 = -2.0 * gU * v1m - w1_2 * _nl_restoring(p1m, use_bessel) - M11[kh] * p1m - r12 * M12[kh] * p2m
            a2_2 = -2.0 * gL * v2m - w2_2 * _nl_restoring(p2m, use_bessel) - M22[kh] * p2m - r21 * M12[kh] * p1m

            p1m2 = p1 + 0.5 * dt * v1m; v1m2 = v1 + 0.5 * dt * a1_2
            p2m2 = p2 + 0.5 * dt * v2m; v2m2 = v2 + 0.5 * dt * a2_2
            a1_3 = -2.0 * gU * v1m2 - w1_2 * _nl_restoring(p1m2, use_bessel) - M11[kh] * p1m2 - r12 * M12[kh] * p2m2
            a2_3 = -2.0 * gL * v2m2 - w2_2 * _nl_restoring(p2m2, use_bessel) - M22[kh] * p2m2 - r21 * M12[kh] * p1m2

            p1e = p1 + dt * v1m2; v1e = v1 + dt * a1_3
            p2e = p2 + dt * v2m2; v2e = v2 + dt * a2_3
            a1_4 = -2.0 * gU * v1e - w1_2 * _nl_restoring(p1e, use_bessel) - M11[k1_i] * p1e - r12 * M12[k1_i] * p2e
            a2_4 = -2.0 * gL * v2e - w2_2 * _nl_restoring(p2e, use_bessel) - M22[k1_i] * p2e - r21 * M12[k1_i] * p1e

            p1 += (dt / 6.0) * (v1 + 2.0 * v1m + 2.0 * v1m2 + v1e)
            v1 += (dt / 6.0) * (a1_1 + 2.0 * a1_2 + 2.0 * a1_3 + a1_4)
            p2 += (dt / 6.0) * (v2 + 2.0 * v2m + 2.0 * v2m2 + v2e)
            v2 += (dt / 6.0) * (a2_1 + 2.0 * a2_2 + 2.0 * a2_3 + a2_4)
    return avg_c2 / n_traj, avg_v12 / n_traj, s_c2, s_p1, s_p2


@njit
def lyapunov_3wave_twopump(f_L, f_U, g_L, g_U, f_ph, c_0, T_K, dt, n_steps, tA, tau, pulse_sigma, mode_ab):
    """Exact 4-state RK4 Lyapunov solver for 2D two-pump heterodyne SHG S_NL = S_AB - S_A - S_B."""
    wL, wU = TWOPI * f_L, TWOPI * f_U
    gL, gU, wph = TWOPI * g_L, TWOPI * g_U, TWOPI * f_ph
    hfL, hfU = HBAR_THZ_MEV * f_L, HBAR_THZ_MEV * f_U
    xL, xU = hfL / (KB_MEV_PER_K * T_K), hfU / (KB_MEV_PER_K * T_K)
    EL_eq = hfL * (1.0 / np.expm1(xL) + 0.5) if xL < 500.0 else 0.5 * hfL
    EU_eq = hfU * (1.0 / np.expm1(xU) + 0.5) if xU < 500.0 else 0.5 * hfU

    S = np.zeros((4, 4))
    S[0, 0] = EL_eq / (wL * wL); S[1, 1] = EL_eq
    S[2, 2] = EU_eq / (wU * wU); S[3, 3] = EU_eq
    Dmat = np.zeros((4, 4)); Dmat[1, 1] = 4.0 * gL * EL_eq; Dmat[3, 3] = 4.0 * gU * EU_eq
    A = np.zeros((4, 4))
    A[0, 1] = 1.0; A[1, 0] = -wL * wL; A[1, 1] = -2.0 * gL
    A[2, 3] = 1.0; A[3, 2] = -wU * wU; A[3, 3] = -2.0 * gU

    ELEU_out = np.empty(n_steps)
    tB = tA - tau
    for n in range(n_steps):
        t = n * dt
        ELEU_out[n] = S[1, 3]
        ct1 = 0.0
        if mode_ab == 1 or mode_ab == 3:
            ct1 += c_0 * np.exp(-0.5 * ((t - tA) / pulse_sigma)**2) * np.cos(wph * (t - tA))
        if mode_ab == 2 or mode_ab == 3:
            ct1 += c_0 * np.exp(-0.5 * ((t - tB) / pulse_sigma)**2) * np.cos(wph * (t - tB))
        A[1, 2] = -ct1; A[3, 0] = -ct1
        k1 = A @ S + (A @ S).T + Dmat

        tm = t + 0.5 * dt; ct2 = 0.0
        if mode_ab == 1 or mode_ab == 3:
            ct2 += c_0 * np.exp(-0.5 * ((tm - tA) / pulse_sigma)**2) * np.cos(wph * (tm - tA))
        if mode_ab == 2 or mode_ab == 3:
            ct2 += c_0 * np.exp(-0.5 * ((tm - tB) / pulse_sigma)**2) * np.cos(wph * (tm - tB))
        A[1, 2] = -ct2; A[3, 0] = -ct2
        S2 = S + 0.5 * dt * k1; k2 = A @ S2 + (A @ S2).T + Dmat
        S3 = S + 0.5 * dt * k2; k3 = A @ S3 + (A @ S3).T + Dmat

        te = t + dt; ct4 = 0.0
        if mode_ab == 1 or mode_ab == 3:
            ct4 += c_0 * np.exp(-0.5 * ((te - tA) / pulse_sigma)**2) * np.cos(wph * (te - tA))
        if mode_ab == 2 or mode_ab == 3:
            ct4 += c_0 * np.exp(-0.5 * ((te - tB) / pulse_sigma)**2) * np.cos(wph * (te - tB))
        A[1, 2] = -ct4; A[3, 0] = -ct4
        S4 = S + dt * k3; k4 = A @ S4 + (A @ S4).T + Dmat
        S = S + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return ELEU_out


@njit
def lyapunov_4wave_twopump(f_L, g_L, f_d, alpha0, T_K, dt, n_steps, tA, tau, pulse_sigma, mode_ab):
    """Exact 2-state RK4 Lyapunov solver for 2D two-pump 4-wave SHG S_NL = S_AB - S_A - S_B."""
    wL = TWOPI * f_L; gL = TWOPI * g_L; wd = TWOPI * f_d
    hfL = HBAR_THZ_MEV * f_L; xL = hfL / (KB_MEV_PER_K * T_K)
    EL_eq = hfL * (1.0 / np.expm1(xL) + 0.5) if xL < 500.0 else 0.5 * hfL
    S00 = EL_eq / (wL * wL); S01 = 0.0; S11 = EL_eq
    D11 = 4.0 * gL * EL_eq
    out = np.empty(n_steps); tB = tA - tau
    for n in range(n_steps):
        t = n * dt; out[n] = S11 - EL_eq
        al1 = 0.0
        if mode_ab == 1 or mode_ab == 3:
            al1 += alpha0 * np.exp(-0.5 * ((t - tA) / pulse_sigma)**2) * np.cos(wd * (t - tA))
        if mode_ab == 2 or mode_ab == 3:
            al1 += alpha0 * np.exp(-0.5 * ((t - tB) / pulse_sigma)**2) * np.cos(wd * (t - tB))
        w1 = wL * wL * (1.0 + 2.0 * al1)
        k1_00 = 2.0 * S01; k1_01 = S11 - w1 * S00 - 2.0 * gL * S01; k1_11 = -2.0 * w1 * S01 - 4.0 * gL * S11 + D11

        tm = t + 0.5 * dt; al2 = 0.0
        if mode_ab == 1 or mode_ab == 3:
            al2 += alpha0 * np.exp(-0.5 * ((tm - tA) / pulse_sigma)**2) * np.cos(wd * (tm - tA))
        if mode_ab == 2 or mode_ab == 3:
            al2 += alpha0 * np.exp(-0.5 * ((tm - tB) / pulse_sigma)**2) * np.cos(wd * (tm - tB))
        w2 = wL * wL * (1.0 + 2.0 * al2)
        s00 = S00 + 0.5 * dt * k1_00; s01 = S01 + 0.5 * dt * k1_01; s11 = S11 + 0.5 * dt * k1_11
        k2_00 = 2.0 * s01; k2_01 = s11 - w2 * s00 - 2.0 * gL * s01; k2_11 = -2.0 * w2 * s01 - 4.0 * gL * s11 + D11
        s00 = S00 + 0.5 * dt * k2_00; s01 = S01 + 0.5 * dt * k2_01; s11 = S11 + 0.5 * dt * k2_11
        k3_00 = 2.0 * s01; k3_01 = s11 - w2 * s00 - 2.0 * gL * s01; k3_11 = -2.0 * w2 * s01 - 4.0 * gL * s11 + D11

        te = t + dt; al4 = 0.0
        if mode_ab == 1 or mode_ab == 3:
            al4 += alpha0 * np.exp(-0.5 * ((te - tA) / pulse_sigma)**2) * np.cos(wd * (te - tA))
        if mode_ab == 2 or mode_ab == 3:
            al4 += alpha0 * np.exp(-0.5 * ((te - tB) / pulse_sigma)**2) * np.cos(wd * (te - tB))
        w4 = wL * wL * (1.0 + 2.0 * al4)
        s00 = S00 + dt * k3_00; s01 = S01 + dt * k3_01; s11 = S11 + dt * k3_11
        k4_00 = 2.0 * s01; k4_01 = s11 - w4 * s00 - 2.0 * gL * s01; k4_11 = -2.0 * w4 * s01 - 4.0 * gL * s11 + D11

        S00 += (dt / 6.0) * (k1_00 + 2.0 * k2_00 + 2.0 * k3_00 + k4_00)
        S01 += (dt / 6.0) * (k1_01 + 2.0 * k2_01 + 2.0 * k3_01 + k4_01)
        S11 += (dt / 6.0) * (k1_11 + 2.0 * k2_11 + 2.0 * k3_11 + k4_11)
    return out


def run_1d_bilayer_pde_strang(f_ph, eta0, f_p2, g1_f, g2_f, g_pi_f, qx_star, p,
                              Nx=32, n_wl=4, dt=0.00125, n_steps=8400,
                              t_probe=6.5, sig_probe=0.08, amp_probe=0.0, seed_mode="multimode"):
    """Unconditionally stable Strang-split pseudo-spectral solver for the exact 2-cell
    (q_z=0 and q_z=pi/D) coupled (1+1)D real-space nonlinear bilayer sine-Gordon PDE.
    Integrates the fast-light q_z=0 sector via exact k-space matrix exponentials, avoiding
    any single-mode truncation, Jacobi-Anger expansion, or RWA.
    """
    d1, d2 = p["d1_um"], p["d2_um"]
    ct2 = C0**2 / p["eps_inf"]
    b1 = p["beta1"]; b2 = (d2 / d1) * b1
    Lx = n_wl * (TWOPI / qx_star); dx = Lx / Nx
    qx = TWOPI * np.fft.rfftfreq(Nx, d=dx); Q2 = ct2 * qx**2; n_k = len(qx)
    w1_2 = (TWOPI * p["f_p1"])**2; w2_2 = (TWOPI * f_p2)**2
    g1_0, g2_0 = TWOPI * g1_f, TWOPI * g2_f; wph = TWOPI * f_ph
    r12 = np.sqrt(d1 / d2); r21 = 1.0 / r12; sb1, sb2 = np.sqrt(b1), np.sqrt(b2)
    a00 = b1 + 1.0; d00 = b2 + 1.0; det00 = a00 * d00 - 1.0
    m0_11 = b1 * d00 / det00; m0_22 = b2 * a00 / det00; m0_12 = sb1 * sb2 / det00
    P_half = np.empty((n_k, 4, 4))
    for ik in range(n_k):
        L = np.array([
            [0.0, 1.0, 0.0, 0.0],
            [-Q2[ik] * m0_11, -2.0 * g1_0, -Q2[ik] * r12 * m0_12, 0.0],
            [0.0, 0.0, 0.0, 1.0],
            [-Q2[ik] * r21 * m0_12, 0.0, -Q2[ik] * m0_22, -2.0 * g2_0],
        ])
        P_half[ik] = expm(0.5 * dt * L)
    t_mid = (np.arange(n_steps) + 0.5) * dt
    et_mid = eta0 * np.cos(wph * t_mid); inv1 = 1.0 / (1.0 - et_mid**2)
    ap = b1 + inv1; dp = b2 + inv1; bp = et_mid * inv1; detp = ap * dp - bp * bp
    mp_11 = b1 * dp / detp; mp_22 = b2 * ap / detp; mp_12 = -sb1 * sb2 * bp / detp
    damp_p = np.exp(-g_pi_f * TWOPI * dt)
    rng = np.random.default_rng(2026)
    p1_0 = np.zeros(Nx); v1_0 = np.zeros(Nx); p2_0 = np.zeros(Nx); v2_0 = np.zeros(Nx)
    p1_p = np.zeros(Nx); v1_p = np.zeros(Nx); p2_p = np.zeros(Nx); v2_p = np.zeros(Nx)
    x_grid = np.arange(Nx) * dx
    if seed_mode == "multimode" and eta0 > 0.0:
        for km in range(1, min(2 * n_wl + 1, n_k - 1)):
            q_m = qx[km]
            wL_m = np.sqrt(w2_2 + (b2 / (1.0 + b2)) * ct2 * q_m**2)
            wU_m = np.sqrt(w1_2 + (b1 / (1.0 + b1)) * ct2 * q_m**2)
            th1, th2, ph1, ph2 = rng.uniform(0.0, TWOPI, 4)
            amp = 0.08 / np.sqrt(2.0 * n_wl)
            p1_p += amp * np.cos(q_m * x_grid + ph1) * np.cos(th1)
            v1_p += -amp * wU_m * np.cos(q_m * x_grid + ph1) * np.sin(th1)
            p2_p += amp * np.cos(q_m * x_grid + ph2) * np.cos(th2)
            v2_p += -amp * wL_m * np.cos(q_m * x_grid + ph2) * np.sin(th2)
    elif seed_mode == "single" and eta0 > 0.0:
        p1_p = 0.08 * np.sqrt(2.0) * np.cos(qx_star * x_grid)
        p2_p = 0.08 * np.sqrt(2.0) * np.cos(qx_star * x_grid + 0.3)
    fpr_mid = amp_probe * np.exp(-0.5 * ((t_mid - t_probe) / sig_probe)**2) if amp_probe != 0.0 else np.zeros(n_steps)
    v2_0_mean = np.empty(n_steps); cos2_mean = np.empty(n_steps); p2_rms = np.empty(n_steps)
    P00, P01, P02, P03 = P_half[:, 0, 0], P_half[:, 0, 1], P_half[:, 0, 2], P_half[:, 0, 3]
    P10, P11, P12, P13 = P_half[:, 1, 0], P_half[:, 1, 1], P_half[:, 1, 2], P_half[:, 1, 3]
    P20, P21, P22, P23 = P_half[:, 2, 0], P_half[:, 2, 1], P_half[:, 2, 2], P_half[:, 2, 3]
    P30, P31, P32, P33 = P_half[:, 3, 0], P_half[:, 3, 1], P_half[:, 3, 2], P_half[:, 3, 3]
    for n in range(n_steps):
        v2_0_mean[n] = np.mean(v2_0); cos2_mean[n] = np.mean(np.cos(p2_p)); p2_rms[n] = np.sqrt(np.mean(p2_p**2))
        k1 = np.fft.rfft(p1_0); ku1 = np.fft.rfft(v1_0); k2 = np.fft.rfft(p2_0); ku2 = np.fft.rfft(v2_0)
        p1_0 = np.fft.irfft(P00 * k1 + P01 * ku1 + P02 * k2 + P03 * ku2, n=Nx)
        v1_0 = np.fft.irfft(P10 * k1 + P11 * ku1 + P12 * k2 + P13 * ku2, n=Nx)
        p2_0 = np.fft.irfft(P20 * k1 + P21 * ku1 + P22 * k2 + P23 * ku2, n=Nx)
        v2_0 = np.fft.irfft(P30 * k1 + P31 * ku1 + P32 * k2 + P33 * ku2, n=Nx)
        p1_p += 0.5 * dt * v1_p; p2_p += 0.5 * dt * v2_p
        k1p = np.fft.rfft(p1_p); k2p = np.fft.rfft(p2_p)
        g1p_x = np.fft.irfft(Q2 * (mp_11[n] * k1p + r12 * mp_12[n] * k2p), n=Nx)
        g2p_x = np.fft.irfft(Q2 * (mp_22[n] * k2p + r21 * mp_12[n] * k1p), n=Nx)
        v1_0 += dt * (-w1_2 * np.sin(p1_0) * np.cos(p1_p))
        v2_0 += dt * (-w2_2 * np.sin(p2_0) * np.cos(p2_p) + fpr_mid[n])
        v1_p = damp_p * (damp_p * v1_p + dt * (-w1_2 * np.cos(p1_0) * np.sin(p1_p) - g1p_x))
        v2_p = damp_p * (damp_p * v2_p + dt * (-w2_2 * np.cos(p2_0) * np.sin(p2_p) - g2p_x))
        k1 = np.fft.rfft(p1_0); ku1 = np.fft.rfft(v1_0); k2 = np.fft.rfft(p2_0); ku2 = np.fft.rfft(v2_0)
        p1_0 = np.fft.irfft(P00 * k1 + P01 * ku1 + P02 * k2 + P03 * ku2, n=Nx)
        v1_0 = np.fft.irfft(P10 * k1 + P11 * ku1 + P12 * k2 + P13 * ku2, n=Nx)
        p2_0 = np.fft.irfft(P20 * k1 + P21 * ku1 + P22 * k2 + P23 * ku2, n=Nx)
        v2_0 = np.fft.irfft(P30 * k1 + P31 * ku1 + P32 * k2 + P33 * ku2, n=Nx)
        p1_p += 0.5 * dt * v1_p; p2_p += 0.5 * dt * v2_p
    return np.arange(n_steps) * dt, v2_0_mean, cos2_mean, p2_rms


def main():
    t_start = time.time()
    p = PARAMS
    D = p["d1_um"] + p["d2_um"]
    d1_frac = p["d1_um"] / D
    d2_frac = 1.0 - d1_frac
    g1p, g2p, g2_pump = p["gamma1_PG"], p["gamma2_PG"], p["gamma2_pumped"]
    out = {"params": p}

    # --- A1: Exact transfer matrix vs thin-slab secular equation ---
    tm_tests = []
    for label, qx, qz, fp2 in [
        ("PG_qz0_qx0.1", 0.1, 0.0, 0.0), ("PG_qz0_qx0.5", 0.5, 0.0, 0.0),
        ("SC_qz0_qx0.1", 0.1, 0.0, 0.9), ("PG_qz0.5pi_qx10", 10.0, 0.5*np.pi/D, 0.0),
        ("PG_qzpi_qx20", 20.0, np.pi/D, 0.0), ("SC_qzpi_qx20", 20.0, np.pi/D, 0.9),
        ("PG_qzpi_qx50", 50.0, np.pi/D, 0.0),
    ]:
        fL_th, fU_th = dispersion_thinslab_lossless(qx, qz, p["f_p1"], fp2, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        target = np.cos(qz * D)
        def res_f(f):
            M = transfer_matrix_exact(TWOPI * f, qx, p["f_p1"], fp2, 0.0, 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
            return 0.5 * np.trace(M).real - target
        roots = []
        for f0 in (fL_th, fU_th):
            df = 1e-4 * f0
            lo = max(p["f_p1"] + 1e-6, f0 - df) if f0 > p["f_p1"] else max(1e-5, f0 - df)
            hi = f0 + df
            while res_f(lo) * res_f(hi) > 0 and df < 0.05 * f0:
                df *= 2.0
                lo = max(p["f_p1"] + 1e-6, f0 - df) if f0 > p["f_p1"] else max(1e-5, f0 - df)
                hi = f0 + df
            roots.append(float(brentq(res_f, lo, hi, xtol=1e-12, rtol=1e-12)))
        tm_tests.append({
            "case": label, "fL_thinslab": float(fL_th), "fL_exact": roots[0],
            "rel_err_L": abs(roots[0] - fL_th) / fL_th,
            "fU_thinslab": float(fU_th), "fU_exact": roots[1],
            "rel_err_U": abs(roots[1] - fU_th) / fU_th,
        })
    out["tm_vs_thinslab"] = tm_tests

    # --- A2: Mirror-parity selection rule, 2D contour check, penetration-depth qz=1/delta, & O(eta^2) at qz=0 ---
    parity_check = {}
    for qz_frac in [0.0, 0.25, 0.5, 0.75, 1.0]:
        parity_check[f"{qz_frac:.2f}"] = mode_3wave_coupling(20.0, qz_frac * np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
    out["mirror_parity_check"] = parity_check

    beta1 = p["beta1"]
    beta2 = (p["d2_um"] / p["d1_um"]) * beta1
    qz0_eta2 = {}
    for eta0 in [0.35, 0.80]:
        def M_qz0(lam):
            return (1.0 / (beta1 * beta2 + lam * (beta1 + beta2))) * np.array([
                [beta1 * (beta2 + lam), np.sqrt(beta1 * beta2) * lam],
                [np.sqrt(beta1 * beta2) * lam, beta2 * (beta1 + lam)]
            ])
        rel = float(np.linalg.norm(M_qz0(1.0 / (1.0 - eta0**2)) - M_qz0(1.0)) / np.linalg.norm(M_qz0(1.0)))
        qz0_eta2[f"eta_{eta0:.2f}"] = {
            "rel_Mdyn_shift": rel,
            "analytical_bound": float((beta1 * beta2 / (beta1 + beta2)) * eta0**2),
        }
    out["qz0_eta2_bound"] = qz0_eta2

    # S2b: Exact q_z=0 symmetric in-plane depairing bound (50% reduction in Lambda_s -> beta_1 -> 0.5*beta_1)
    s2b_depair = []
    for fv_d in [0.4, 1.0, 2.0, 5.0]:
        e1_d = p["eps_inf"] * (1.0 - (p["f_p1"] / fv_d)**2 + 1j * g1p / fv_d)
        e2_d = p["eps_inf"] * (1.0 + 1j * g2p / fv_d)
        def n_eff_b(b1_e):
            b2_e = (p["d2_um"] / p["d1_um"]) * b1_e
            A_q = b1_e * b2_e / (e1_d * e2_d)
            B_q = -(b1_e / e1_d + b2_e / e2_d + b1_e * b2_e * (1.0 / e1_d + 1.0 / e2_d))
            C_q = b1_e + b2_e + b1_e * b2_e
            u_q = (-B_q - np.sqrt(B_q * B_q - 4.0 * A_q * C_q)) / (2.0 * A_q)
            n_q = np.sqrt(u_q)
            return -n_q if n_q.imag < 0 else n_q
        n0_d = n_eff_b(beta1); n50_d = n_eff_b(0.5 * beta1)
        R0_d = abs((1.0 - n0_d) / (1.0 + n0_d))**2; R50_d = abs((1.0 - n50_d) / (1.0 + n50_d))**2
        s20_d = (-1j * fv_d * (n0_d**2 - p["eps_inf"])).imag
        s250_d = (-1j * fv_d * (n50_d**2 - p["eps_inf"])).imag
        s2b_depair.append({"f_THz": fv_d, "dR_50pct_depair": float(R50_d - R0_d), "ds2_50pct_depair_THz": float(s250_d - s20_d)})
    out["S2b_inplane_depairing"] = s2b_depair

    qz_delta = 1.0 / 0.7
    contour_check = {}
    for f_ph in [16.4, 19.2]:
        pts = []
        for label_q, qz_val in [("1/delta", qz_delta)] + [(f"{fr:.2f}pi/D", fr * np.pi / D) for fr in [0.02, 0.10, 0.25, 0.50, 0.75, 1.00]]:
            sol = find_resonant_qx_at_qz(f_ph, qz_val, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
            info = mode_3wave_coupling(sol[0], qz_val, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
            pts.append({"qz_label": label_q, "qz_um_inv": float(qz_val), "qx_star": sol[0],
                        "f_L_star": sol[1], "g_UL_THz_per_eta": info["g_UL_THz_per_eta"],
                        "g_exact_pi_formula": info["g_UL_exact_pi_formula_THz"]})
        contour_check[str(f_ph)] = pts
    out["contour_2d_check"] = contour_check

    # --- A3: Pump-frequency scan (3 - 24 THz) & f_p1 sensitivity ---
    pump_scan = {"PG": [], "SC": []}
    for reg, fp2 in [("PG", 0.0), ("SC", 0.9)]:
        for f_ph in [4.2, 10.1, 14.0, 14.5, 15.0, 15.5, 16.4, 17.0, 18.0, 19.2, 20.0, 22.0, 24.0]:
            sol = find_resonant_qx_at_qz(f_ph, np.pi / D, p["f_p1"], fp2, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
            if sol is None:
                pump_scan[reg].append({"f_ph": f_ph, "allowed": False})
            else:
                qx_s, fL_s, fU_s = sol
                info = mode_3wave_coupling(qx_s, np.pi / D, p["f_p1"], fp2, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
                pump_scan[reg].append({
                    "f_ph": f_ph, "allowed": True, "qx_star_um_inv": qx_s, "lambda_x_um": TWOPI / qx_s,
                    "f_L_star": fL_s, "f_U_star": fU_s,
                    "g_UL_THz_per_eta": info["g_UL_THz_per_eta"],
                    "g_UL_exact_pi_formula_THz": info["g_UL_exact_pi_formula_THz"],
                })
    out["pump_scan"] = pump_scan

    fp1_sens = []
    for fp1_t in [13.0, 14.2, 15.0, 16.0, 17.0]:
        row = {"f_p1": fp1_t}
        for f_ph in [16.4, 19.2]:
            sol = find_resonant_qx_at_qz(f_ph, np.pi / D, fp1_t, 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
            row[f"fL_{f_ph}"] = None if sol is None else sol[1]
        fp1_sens.append(row)
    out["f_p1_sensitivity"] = fp1_sens
    out["compressibility_check"] = compressibility_dispersion_check(p)

    # Exact finite-pump-penetration-depth (delta = 0.7 um along x) Bers-Briggs / Bessel absolute threshold:
    # For counter-propagating envelopes with pump eta(x) = eta0 * exp(-x/delta), marginal stability (mu=0)
    # reduces exactly to Bessel order nu = (delta/2)*(gU/vU + gL/vL): J_{nu-1/2}(K_open) = 0 (open BC)
    # and J_{nu-1/2}(K_refl) = J_{nu+1/2}(K_refl) (total internal reflection at x=0), with K = g0*delta/sqrt(vU*vL).
    skin_depth = {}
    delta_sk = 0.7
    ct2_sk = C0**2 / p["eps_inf"]
    for lbl_sk, fph_sk, fp2_sk, gL_sk, gU_sk in [
        ("16.4_SC10K",     16.4, 0.9, 0.10, 0.10),
        ("19.2_SC10K",     19.2, 0.9, 0.10, 0.10),
        ("16.4_100KDrude", 16.4, 0.0, 3.00, 0.268),
        ("19.2_100KDrude", 19.2, 0.0, 3.00, 0.336),
        ("19.2_LocalSC",   19.2, 0.0, 0.75, 0.260),
    ]:
        qx_sk, fL_sk, fU_sk = find_resonant_qx_at_qz(fph_sk, np.pi / D, p["f_p1"], fp2_sk, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        gpe_sk = mode_3wave_coupling(qx_sk, np.pi / D, p["f_p1"], fp2_sk, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])["g_UL_THz_per_eta"]
        vU_sk = (beta1 / (1.0 + beta1)) * ct2_sk * qx_sk / (TWOPI * fU_sk)
        vL_sk = (beta2 / (1.0 + beta2)) * ct2_sk * qx_sk / (TWOPI * fL_sk)
        nu_sk = 0.5 * delta_sk * (TWOPI * gU_sk / vU_sk + TWOPI * gL_sk / vL_sk)
        lo_sk = max(0.5, nu_sk - 0.5); hi_sk = lo_sk + 3.0
        while jv(nu_sk - 0.5, hi_sk) > 0.0:
            lo_sk = hi_sk; hi_sk += 2.0
        K_open = float(brentq(lambda K: jv(nu_sk - 0.5, K), lo_sk, hi_sk))
        K_refl = float(brentq(lambda K: jv(nu_sk - 0.5, K) - jv(nu_sk + 0.5, K), 1e-3, K_open))
        g_conv_unif = float(np.sqrt(gL_sk * gU_sk))
        g_abs_unif = float(0.5 * (gU_sk * np.sqrt(vL_sk / vU_sk) + gL_sk * np.sqrt(vU_sk / vL_sk)))
        g_refl_sk = float(K_refl * np.sqrt(vU_sk * vL_sk) / (TWOPI * delta_sk))
        g_open_sk = float(K_open * np.sqrt(vU_sk * vL_sk) / (TWOPI * delta_sk))
        skin_depth[lbl_sk] = {
            "vU_um_per_ps": float(vU_sk), "vL_um_per_ps": float(vL_sk), "nu_bessel": float(nu_sk),
            "eta_conv_unif": float(g_conv_unif / gpe_sk), "eta_abs_unif": float(g_abs_unif / gpe_sk),
            "eta_abs_refl_0.7um": float(g_refl_sk / gpe_sk), "eta_abs_open_0.7um": float(g_open_sk / gpe_sk),
        }
    out["skin_depth_threshold_check"] = skin_depth

    # --- A4: Exact complex transfer matrix with Drude damping + exact dissipative Drude Floquet stability ---
    drude_table = []
    for f_ph in [16.4, 19.2]:
        qx_s, fL0, fU0 = find_resonant_qx_at_qz(f_ph, np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        g_pe = mode_3wave_coupling(qx_s, np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])["g_UL_THz_per_eta"]
        for g1, g2, Gp in [(0.1, 0.1, 0.0), (0.5, 0.5, 0.0), (0.5, 1.0, 0.5), (0.5, 1.5, 2.0), (0.5, 1.5, 4.5)]:
            gL_ana = 0.5 * (Gp + g2)
            disc = fL0**2 - 0.25 * (Gp - g2)**2
            fL_ana = (np.sqrt(disc) if disc > 0 else 0.5) - 1j * gL_ana
            fL_ex, okL = complex_dispersion_exact_damped(qx_s, np.pi / D, p["f_p1"], 0.0, g1, g2, Gp, p, fL_ana)
            fU_ex, okU = complex_dispersion_exact_damped(qx_s, np.pi / D, p["f_p1"], 0.0, g1, g2, Gp, p, fU0 - 0.5j * g1)
            eta_crit_rwa = np.sqrt(max((-fL_ex.imag) * (-fU_ex.imag), 0.0)) / g_pe
            drude_table.append({
                "f_ph": f_ph, "gamma1": g1, "gamma2": g2, "Gamma_par": Gp,
                "fL_re": float(fL_ex.real), "gammaL": float(-fL_ex.imag),
                "fU_re": float(fU_ex.real), "gammaU": float(-fU_ex.imag),
                "Q_L": float(fL_ex.real / (2.0 * (-fL_ex.imag))),
                "eta_crit_rwa_bound": float(eta_crit_rwa), "ok": okL and okU,
            })
    out["drude_damping"] = drude_table

    drude_floquet_exact = {}
    for f_ph in [16.4, 19.2]:
        qx_s, _, _ = find_resonant_qx_at_qz(f_ph, np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        rows = []
        for et in [0.0, 0.50, 0.80, 0.95]:
            mu_re, mu_f = floquet_dissipative_drude_stability_at_pi(qx_s, f_ph, et, 0.5, 1.5, 4.5, p, f_p2=0.0, N_harm=3)
            rows.append({"eta0": et, "max_Re_mu_ps_inv": mu_re, "freq_THz": mu_f})
        drude_floquet_exact[str(f_ph)] = rows
    out["drude_floquet_exact_100K"] = drude_floquet_exact

    # --- A5: Multi-harmonic Floquet stability convergence (N_harm = 1..6) ---
    fl_stab_conv = {}
    for f_ph, eta0 in [(16.4, 0.30), (19.2, 0.50)]:
        qx_s, _, _ = find_resonant_qx_at_qz(f_ph, np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        g_pe = mode_3wave_coupling(qx_s, np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])["g_UL_THz_per_eta"]
        rwa_mu = float(TWOPI * (eta0 * g_pe - 0.1))
        rows = []
        prev = None
        for Nh in range(1, 7):
            mu_re, _ = floquet_stability_multiharmonic(qx_s, np.pi / D, f_ph, eta0, 0.1, 0.1, p, 0.0, N_harm=Nh, include_4wave_exact=True)
            rows.append({"N_harm": Nh, "max_Re_mu_ps_inv": mu_re, "diff": None if prev is None else abs(mu_re - prev)})
            prev = mu_re
        fl_stab_conv[f"{f_ph}_eta{eta0}"] = {"rwa_ps_inv": rwa_mu, "harmonics": rows}
    out["floquet_stability_conv"] = fl_stab_conv

    # --- B1: Multi-harmonic Floquet-Fresnel convergence (symmetry-consistent channels) ---
    conv_4w = []
    prev = None
    for Nh in [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14]:
        r_s, R_s = floquet_fresnel_bilayer(1.5, 3.0, "4wave_bilayer", 0.35, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=Nh)
        conv_4w.append({"N_harm": Nh, "R": float(R_s), "dr": None if prev is None else float(abs(r_s - prev))})
        prev = r_s
    conv_s3c_mass = []
    prev = None
    for Nh in [1, 2, 3, 4, 6, 8, 10, 12]:
        r_s, R_s = floquet_fresnel_bilayer(1.0, 9.396, "S3c_slab2_mass", 5.0, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=Nh)
        conv_s3c_mass.append({"N_harm": Nh, "R": float(R_s), "dr": None if prev is None else float(abs(r_s - prev))})
        prev = r_s
    conv_s3b_kerr = []
    prev = None
    for Nh in [1, 2, 3, 4, 6, 8, 10, 12]:
        r_s, R_s = floquet_fresnel_bilayer(1.0, 9.396, "S3b_slab2_kerr", 0.35, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=Nh)
        conv_s3b_kerr.append({"N_harm": Nh, "R": float(R_s), "dr": None if prev is None else float(abs(r_s - prev))})
        prev = r_s
    out["floquet_fresnel_conv"] = {
        "4wave_bilayer_3THz": conv_4w,
        "S3c_slab2_mass_9.396THz_A5": conv_s3c_mass,
        "S3b_slab2_kerr_9.396THz_a0.35": conv_s3b_kerr,
    }

    # --- B2: Independent 1+1D Yee FDTD Validation (BOTH 4wave_bilayer AND S3c slab2_mass Kapitza 1/w!) ---
    fdtd_conv_4w = []
    for dx, dt in [(2.0, 0.004), (1.0, 0.002), (0.5, 0.001), (0.25, 0.0005)]:
        f_td, r_eq_td, r_p = fdtd_1d_bilayer(9.396, +0.10, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, None, dx, dt, mod_mode="cos_4w")
        _, _, r_m = fdtd_1d_bilayer(9.396, -0.10, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, None, dx, dt, mod_mode="cos_4w")
        r_diag = 0.5 * (r_p + r_m)
        sel = (f_td >= 0.6) & (f_td <= 5.0)
        f_sub = f_td[sel]
        _, R_eq_ex, _, _ = fresnel_eq_reflectivity(f_sub, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac)
        R_fl = np.array([floquet_fresnel_bilayer(fv, 9.396, "4wave_bilayer", 0.10, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=10)[1] for fv in f_sub])
        R_td = np.abs(r_diag[sel])**2
        R_eq_t = np.abs(r_eq_td[sel])**2
        i_pk = int(np.argmax(np.abs(R_fl - R_eq_ex)))
        fdtd_conv_4w.append({
            "dx_um": dx, "dt_ps": dt,
            "max_R_eq_err": float(np.max(np.abs(R_eq_t - R_eq_ex))),
            "max_R_diag_err": float(np.max(np.abs(R_td - R_fl))),
            "max_dR_err": float(np.max(np.abs((R_td - R_eq_t) - (R_fl - R_eq_ex)))),
            "peak_f_THz": float(f_sub[i_pk]),
            "peak_dR_fdtd": float(R_td[i_pk] - R_eq_t[i_pk]),
            "peak_dR_floquet": float(R_fl[i_pk] - R_eq_ex[i_pk]),
        })
    out["fdtd_phase_avg_conv_4wave"] = fdtd_conv_4w

    fdtd_conv_kapitza = []
    fdtd_kapitza_curve = None
    for dx, dt in [(2.0, 0.004), (1.0, 0.002), (0.5, 0.001), (0.25, 0.0005)]:
        f_td, r_eq_td, r_p = fdtd_1d_bilayer(9.396, +5.0, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, None, dx, dt, mod_mode="slab2_mass")
        _, _, r_m = fdtd_1d_bilayer(9.396, -5.0, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, None, dx, dt, mod_mode="slab2_mass")
        r_diag = 0.5 * (r_p + r_m)
        sel = (f_td >= 0.4) & (f_td <= 3.0)
        f_sub = f_td[sel]
        _, R_eq_ex, _, _ = fresnel_eq_reflectivity(f_sub, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac)
        r_fl = np.array([floquet_fresnel_bilayer(fv, 9.396, "S3c_slab2_mass", 5.0, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=10)[0] for fv in f_sub])
        R_fl = np.abs(r_fl)**2
        R_td = np.abs(r_diag[sel])**2
        R_eq_t = np.abs(r_eq_td[sel])**2
        _, _, s2_td = invert_reflectivity_to_sigma(f_sub, r_diag[sel], p["eps_inf"])
        _, _, s2_fl = invert_reflectivity_to_sigma(f_sub, r_fl, p["eps_inf"])
        i_05 = int(np.argmin(np.abs(f_sub - 0.5)))
        fdtd_conv_kapitza.append({
            "dx_um": dx, "dt_ps": dt,
            "max_dR_err_0.4_3.0": float(np.max(np.abs((R_td - R_eq_t) - (R_fl - R_eq_ex)))),
            "dR_at_0.5_fdtd": float(R_td[i_05] - R_eq_t[i_05]),
            "dR_at_0.5_floquet": float(R_fl[i_05] - R_eq_ex[i_05]),
            "s2_at_0.5_fdtd": float(s2_td[i_05]),
            "s2_at_0.5_floquet": float(s2_fl[i_05]),
        })
        if dx == 0.5:
            fdtd_kapitza_curve = (f_sub, R_td - R_eq_t, s2_td)
    out["fdtd_phase_avg_conv_kapitza"] = fdtd_conv_kapitza

    fdtd_q2_pulse = {}
    for fp_q2 in [16.4, 19.2]:
        f_fp, r_eq_fp, r_dr_fp = fdtd_1d_bilayer(
            fp_q2, 0.35, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac,
            pulse_sigma_ps=0.375, dx_um=0.5, dt_ps=0.001, T_total_ps=16.0, mod_mode="Q2_single_phonon"
        )
        dR_fp = np.abs(r_dr_fp)**2 - np.abs(r_eq_fp)**2
        _, _, s2_eq_fp = invert_reflectivity_to_sigma(f_fp, r_eq_fp, p["eps_inf"])
        _, _, s2_dr_fp = invert_reflectivity_to_sigma(f_fp, r_dr_fp, p["eps_inf"])
        win_fp = (f_fp >= 0.4) & (f_fp <= 2.5)
        fdtd_q2_pulse[str(fp_q2)] = {
            "max_abs_dR_window": float(np.max(np.abs(dR_fp[win_fp]))),
            "f_peak_window": float(f_fp[win_fp][np.argmax(np.abs(dR_fp[win_fp]))]),
            "max_abs_dsigma2_window": float(np.max(np.abs(s2_dr_fp[win_fp] - s2_eq_fp[win_fp]))),
        }
    out["fdtd_q2_single_phonon_pulse"] = fdtd_q2_pulse

    # --- B3: Complete Symmetry-Consistent Secondary Reflectivity Channels (q_z = pi/D -> q_z = 0) ---
    f_grid = np.linspace(0.4, 5.5, 103)
    r_eq_pg, R_eq_pg, _, sig_eq_pg = fresnel_eq_reflectivity(f_grid, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac)
    r_eq_pg_p, R_eq_pg_p, _, sig_eq_pg_p = fresnel_eq_reflectivity(f_grid, p["f_p1"], 0.0, g1p, g2_pump, p["eps_inf"], d1_frac)
    r_eq_sc, R_eq_sc, _, sig_eq_sc = fresnel_eq_reflectivity(f_grid, p["f_p1"], 0.9, 0.1, 0.15, p["eps_inf"], d1_frac)
    r_eq_od, R_eq_od, _, sig_eq_od = fresnel_eq_reflectivity(f_grid, p["f_p1"], 0.9, g1p, g2p, p["eps_inf"], d1_frac)
    low_m = (f_grid >= 0.4) & (f_grid <= 1.0)
    win_m = (f_grid >= 0.4) & (f_grid <= 2.5)

    out["equilibrium_baselines"] = {
        "PG_100K_g2_1.2_fsigma2_0.4_1.0": float(np.mean(f_grid[low_m] * sig_eq_pg.imag[low_m])),
        "PG_100K_g2_2.67_fsigma2_0.4_1.0": float(np.mean(f_grid[low_m] * sig_eq_pg_p.imag[low_m])),
        "SC_10K_fsigma2_0.4_1.0": float(np.mean(f_grid[low_m] * sig_eq_sc.imag[low_m])),
        "OD_wp2_0.9_g2_1.2_fsigma2_0.4_1.0": float(np.mean(f_grid[low_m] * sig_eq_od.imag[low_m])),
    }

    sec_summary = {}
    sec_curves = {}
    sec_configs = [
        # (name, channel_type, f_drive, drive_amp, dc_shift, f_p2, g2_used, R_eq_ref, sig_eq_ref, N_harm)
        ("M4_4wave_bilayer_3THz",      "4wave_bilayer",    3.0,    0.35,  0.0,   0.0, g2p,     R_eq_pg,   sig_eq_pg,   10),
        ("S1_slab1_upper_DC50",        "S1_slab1_wp1",     29.004, 0.0,  -0.50,  0.0, g2p,     R_eq_pg,   sig_eq_pg,    8),
        ("S1_slab1_upper_2fU_16.4",    "S1_slab1_wp1",     28.526, 0.35, -0.20,  0.0, g2p,     R_eq_pg,   sig_eq_pg,    8),
        ("S1_slab1_upper_2fU_19.2",    "S1_slab1_wp1",     29.004, 0.35, -0.20,  0.0, g2p,     R_eq_pg,   sig_eq_pg,    8),
        ("S1_direct_Q2_4.2",           "S1_slab1_wp1",     8.4,    0.175, 0.35,  0.0, g2p,     R_eq_pg,   sig_eq_pg,    8),
        ("S1_direct_Q2_10.1",          "S1_slab1_wp1",     20.2,   0.175, 0.35,  0.0, g2p,     R_eq_pg,   sig_eq_pg,    8),
        ("S1_direct_Q2_16.4",          "S1_slab1_wp1",     32.8,   0.175, 0.35,  0.0, g2p,     R_eq_pg,   sig_eq_pg,    8),
        ("S1_direct_Q2_19.2",          "S1_slab1_wp1",     38.4,   0.175, 0.35,  0.0, g2p,     R_eq_pg,   sig_eq_pg,    8),
        ("S3a_jacobi_16.4_Phi1.0",     "S3a_slab2_jacobi", 4.295,  1.00,  0.0,   0.9, g2p,     R_eq_od,   sig_eq_od,    8),
        ("S3a_jacobi_16.4_Phi3.05",    "S3a_slab2_jacobi", 4.295,  3.05,  0.0,   0.9, g2p,     R_eq_od,   sig_eq_od,    8),
        ("S3a_jacobi_19.2_Phi1.0",     "S3a_slab2_jacobi", 9.415,  1.00,  0.0,   0.9, g2p,     R_eq_od,   sig_eq_od,    8),
        ("S3a_jacobi_19.2_Phi3.05",    "S3a_slab2_jacobi", 9.415,  3.05,  0.0,   0.9, g2p,     R_eq_od,   sig_eq_od,    8),
        ("S3b_kerr_16.4_a0.35",        "S3b_slab2_kerr",   4.274,  0.35,  0.0,   0.0, g2p,     R_eq_pg,   sig_eq_pg,   10),
        ("S3b_kerr_19.2_a0.35",        "S3b_slab2_kerr",   9.396,  0.35,  0.0,   0.0, g2p,     R_eq_pg,   sig_eq_pg,   10),
        ("S3b_kerr_19.2_a0.35_dcPos",  "S3b_slab2_kerr",   9.396,  0.35, +0.70,  0.0, g2p,     R_eq_pg,   sig_eq_pg,   10),
        ("S3c_mass_4w_3.0_A2.0",       "S3c_slab2_mass",   3.0,    2.0,   0.0,   0.0, g2p,     R_eq_pg,   sig_eq_pg,   10),
        ("S3c_mass_fit_3.8_A2.5",      "S3c_slab2_mass",   3.8,    2.5,   0.0,   0.0, g2p,     R_eq_pg,   sig_eq_pg,   10),
        ("S3c_mass_16.4_A2.5_g1.2",    "S3c_slab2_mass",   4.274,  2.5,   0.0,   0.0, g2p,     R_eq_pg,   sig_eq_pg,   10),
        ("S3c_mass_19.2_A5.0_g1.2",    "S3c_slab2_mass",   9.396,  5.0,   0.0,   0.0, g2p,     R_eq_pg,   sig_eq_pg,   10),
        ("S3c_mass_16.4_A3.21_g2.67",  "S3c_slab2_mass",   4.274,  3.21,  0.0,   0.0, g2_pump, R_eq_pg_p, sig_eq_pg_p, 10),
        ("S3c_mass_19.2_A6.22_g2.67",  "S3c_slab2_mass",   9.396,  6.22,  0.0,   0.0, g2_pump, R_eq_pg_p, sig_eq_pg_p, 10),
    ]
    for name, ctype, fd, amp, dcs, fp2, g2u, Req_ref, sigeq_ref, nh in sec_configs:
        r_arr = np.array([floquet_fresnel_bilayer(fv, fd, ctype, amp, p["f_p1"], fp2, g1p, g2u, p["eps_inf"], d1_frac, N_harm=nh, dc_shift=dcs)[0] for fv in f_grid])
        R_arr = np.abs(r_arr)**2
        _, s1, s2 = invert_reflectivity_to_sigma(f_grid, r_arr, p["eps_inf"])
        dR = R_arr - Req_ref
        ds2 = s2 - sigeq_ref.imag
        pos_l = low_m & (ds2 > 1e-6)
        slope_ds2 = float(np.polyfit(np.log(f_grid[pos_l]), np.log(ds2[pos_l]), 1)[0]) if np.sum(pos_l) >= 3 else None
        sec_curves[name] = (R_arr, dR, s1, s2, ds2)
        i_04 = int(np.argmin(np.abs(f_grid - 0.4)))
        i_10 = int(np.argmin(np.abs(f_grid - 1.0)))
        i_20 = int(np.argmin(np.abs(f_grid - 2.0)))
        i_215 = int(np.argmin(np.abs(f_grid - 2.15)))
        i_47 = int(np.argmin(np.abs(f_grid - 4.70)))
        sec_summary[name] = {
            "N_harm": nh, "f_drive": fd, "amp": amp, "dc_shift": dcs, "f_p2": fp2, "gamma2": g2u,
            "f_peak_global": float(f_grid[np.argmax(np.abs(dR))]),
            "max_abs_dR_global": float(np.max(np.abs(dR))),
            "f_peak_window": float(f_grid[win_m][np.argmax(np.abs(dR[win_m]))]),
            "max_abs_dR_window": float(np.max(np.abs(dR[win_m]))),
            "dR_at_2.15": float(dR[i_215]),
            "ds1_at_2.15": float(s1[i_215] - sigeq_ref.real[i_215]),
            "dR_at_4.70": float(dR[i_47]),
            "s1_at_0.4_1.0_2.0": [float(s1[i_04]), float(s1[i_10]), float(s1[i_20])],
            "s2_at_0.4_1.0_2.0": [float(s2[i_04]), float(s2[i_10]), float(s2[i_20])],
            "ds2_at_0.4_1.0_2.0": [float(ds2[i_04]), float(ds2[i_10]), float(ds2[i_20])],
            "ds2_loglog_slope_0.4_1.0": slope_ds2,
            "low_f_fsigma2_delta": float(np.mean(f_grid[low_m] * ds2[low_m])),
        }
    out["secondary_reflectivity"] = sec_summary

    # Exact Jacobi-Anger analytical bound & slab-2 mass-term stability thresholds + Kapitza formula check
    s3c_stab = {}
    for fd_lbl, fd in [("3.0", 3.0), ("4.274", 4.274), ("9.396", 9.396)]:
        for g2_t in [1.2, 2.67]:
            A_rwa = g2_t * (fd / 2.0)
            lo, hi = 0.5 * A_rwa, 1.5 * A_rwa
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                if slab2_mass_floquet_stability(fd / 2.0, fd, g2_t, mid) < 0:
                    lo = mid
                else:
                    hi = mid
            A_crit = 0.5 * (lo + hi)
            A_req_10K = float(np.sqrt(0.81 * (fd**2 + g2_t**2) / 2.0))
            mu_req = slab2_mass_floquet_stability(fd / 2.0, fd, g2_t, A_req_10K)
            s3c_stab[f"fd_{fd_lbl}_g2_{g2_t}"] = {
                "A2_crit_exact_THz2": float(A_crit), "A2_crit_RWA_THz2": float(A_rwa),
                "A2_req_fp2_0.9_THz2": A_req_10K, "max_Re_mu_at_req_ps_inv": float(mu_req),
                "stable_at_req": bool(mu_req < 0.0),
            }
    out["S3c_mass_stability"] = s3c_stab

    # S4: Finite-Q* 3-plasmon off-resonant Kapitza shift (2004.13049 Eq. 28 applied to L_0)
    # Include BOTH U_pi-driven (L_0 <-> L_pi, positive) and L_pi-driven (L_0 <-> U_pi, strictly negative)
    s4_res = {}
    for f_ph in [16.4, 19.2]:
        _, fL_s, fU_s = find_resonant_qx_at_qz(f_ph, np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        dw2_U = finite_Q_3plasmon_dw2(1.0, fU_s, fL_s, 3.0, 1.0)
        dw2_L = finite_Q_3plasmon_dw2(1.0, fL_s, fU_s, 0.3, 1.0)
        M_req = float(np.sqrt(0.81 / dw2_U.real))
        s4_res[str(f_ph)] = {
            "f_res_THz": float(fU_s - fL_s),
            "U_driven_dw_p2_sq_per_M1_real": float(dw2_U.real),
            "U_driven_dw_p2_sq_per_M1_imag": float(dw2_U.imag),
            "U_driven_M_3p_required_for_0.9THz": M_req,
            "L_driven_dw_p2_sq_per_M1_real": float(dw2_L.real),
        }
    out["S4_finiteQ_3plasmon"] = s4_res

    # Dense Jacobi-Anger analytical bound verification across Phi_0 in [0.01, 50]
    phis_d = np.linspace(0.01, 50.0, 50000)
    out["S3a_jacobi_analytical_bound"] = {
        "max_abs_A2_THz2": float(np.max(np.abs(jv(2, phis_d))) * (0.9**2)),
        "max_net_ratio_16.4": float(np.max(jv(0, phis_d) + (2.0 * 0.81 / (4.295**2 + g2p**2)) * (jv(2, phis_d)**2))),
        "max_net_ratio_19.2": float(np.max(jv(0, phis_d) + (2.0 * 0.81 / (9.415**2 + g2p**2)) * (jv(2, phis_d)**2))),
    }

    # Exact nonlinearly saturated coupled q_z=pi/D Josephson dynamics & U(1) relative-phase invariance
    nl_sat = {}
    f_low_nl = np.linspace(0.4, 1.0, 13)
    _, _, _, sig_od_nl = fresnel_eq_reflectivity(f_low_nl, p["f_p1"], 0.9, g1p, g2p, p["eps_inf"], d1_frac)
    qx16_sc_nl, fL16_sc_nl, _ = find_resonant_qx_at_qz(16.4, np.pi / D, p["f_p1"], 0.9, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
    qx19_sc_nl, fL19_sc_nl, _ = find_resonant_qx_at_qz(19.2, np.pi / D, p["f_p1"], 0.9, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
    for lbl_nl, fph_nl, et_nl, g_nl, qxs_nl, fLs_nl, ub_nl in [
        ("SC_19.2_sin",    19.2, 0.50, 0.10, qx19_sc_nl, fL19_sc_nl, 0),
        ("SC_19.2_Bessel", 19.2, 0.50, 0.10, qx19_sc_nl, fL19_sc_nl, 1),
        ("SC_16.4_sin",    16.4, 0.95, 0.05, qx16_sc_nl, fL16_sc_nl, 0),
        ("SC_16.4_Bessel", 16.4, 0.95, 0.05, qx16_sc_nl, fL16_sc_nl, 1),
    ]:
        ac2, av12, sc2, sp1, sp2 = simulate_nonlinear_3wave_ensemble(
            fph_nl, et_nl, p["f_p1"], 0.9, g_nl, g_nl, qxs_nl,
            p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"], 0.05, 256, ub_nl, dt=0.0005, n_steps=18000
        )
        ts_nl = np.arange(18000) * 0.0005
        sat_m = ts_nl >= 5.0
        dc_s = float(np.mean(sc2[sat_m])); dc_e = float(np.mean(ac2[sat_m]))
        ac_s = spectral_amp(ts_nl, sc2, 2.0 * fLs_nl, 5.0, 8.8)
        ac_e = spectral_amp(ts_nl, ac2, 2.0 * fLs_nl, 5.0, 8.8)
        amp_v12_e = spectral_amp(ts_nl, av12, fph_nl, 5.0, 8.8)
        A2_s = 0.5 * ac_s * 0.81; dcs_nl = (dc_s - 1.0) * 0.81
        r_sat = np.array([floquet_fresnel_bilayer(fv, 2.0 * fLs_nl, "S3c_slab2_mass", A2_s, p["f_p1"], 0.9, g1p, g2p, p["eps_inf"], d1_frac, N_harm=8, dc_shift=dcs_nl)[0] for fv in f_low_nl])
        _, _, s2_sat = invert_reflectivity_to_sigma(f_low_nl, r_sat, p["eps_inf"])
        nl_sat[lbl_nl] = {
            "max_abs_phi1": float(np.max(np.abs(sp1[sat_m]))),
            "max_abs_phi2": float(np.max(np.abs(sp2[sat_m]))),
            "single_cos2_DC": dc_s, "ensemble_cos2_DC": dc_e,
            "single_A2_THz2": float(A2_s),
            "ensemble_A2_THz2": float(0.5 * ac_e * 0.81),
            "U1_AC_cancel_factor": float(ac_s / max(ac_e, 1e-12)),
            "ensemble_v1v2_fph": amp_v12_e,
            "single_shot_fsigma2_delta": float(np.mean(f_low_nl * (s2_sat - sig_od_nl.imag))),
        }
    out["nonlinear_saturation_check"] = nl_sat

    # Exact (1+1)D real-space coupled multi-mode bilayer sine-Gordon PDE check (q_z=0 & q_z=pi/D simultaneously)
    pde_res = {}
    qx19_pg_p, _, _ = find_resonant_qx_at_qz(19.2, np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
    dt_pde = 0.00125; n_pde = 8400; t_pr_pde = 6.5
    _, v2_eq_pg, _, _ = run_1d_bilayer_pde_strang(19.2, 0.0, 0.0, 0.5, 0.6, 0.10, qx19_pg_p, p, dt=dt_pde, n_steps=n_pde, t_probe=t_pr_pde, amp_probe=1e-3, seed_mode="none")
    _, v2_eq_sc, _, _ = run_1d_bilayer_pde_strang(19.2, 0.0, 0.9, 0.5, 0.6, 0.10, qx19_sc_nl, p, dt=dt_pde, n_steps=n_pde, t_probe=t_pr_pde, amp_probe=1e-3, seed_mode="none")
    for lbl_p, fp2_p, qxs_p, sm_p, v2_eq_ref in [
        ("PG_19.2_multimode", 0.0, qx19_pg_p,  "multimode", v2_eq_pg),
        ("SC_19.2_multimode", 0.9, qx19_sc_nl, "multimode", v2_eq_sc),
        ("SC_19.2_single_q",  0.9, qx19_sc_nl, "single",    v2_eq_sc),
    ]:
        ts_p, v2_nop, c2_m, p2_rm = run_1d_bilayer_pde_strang(19.2, 0.50, fp2_p, 0.5, 0.6, 0.10, qxs_p, p, dt=dt_pde, n_steps=n_pde, t_probe=t_pr_pde, amp_probe=0.0, seed_mode=sm_p)
        _, v2_pr, _, _ = run_1d_bilayer_pde_strang(19.2, 0.50, fp2_p, 0.5, 0.6, 0.10, qxs_p, p, dt=dt_pde, n_steps=n_pde, t_probe=t_pr_pde, amp_probe=1e-3, seed_mode=sm_p)
        dv2_p = v2_pr - v2_nop
        fpr_p = 1e-3 * np.exp(-0.5 * ((ts_p - t_pr_pde) / 0.08)**2)
        m_p = ts_p >= 6.0
        F_dv = np.fft.rfft(dv2_p[m_p]); F_eq = np.fft.rfft(v2_eq_ref[m_p]); F_in = np.fft.rfft(fpr_p[m_p])
        fq_p = np.fft.rfftfreq(int(np.sum(m_p)), d=dt_pde); w_p = TWOPI * fq_p
        chi_dr = (+1j * w_p) * (F_in / np.where(np.abs(F_dv) > 1e-20, F_dv, 1e-20))
        chi_eq = (+1j * w_p) * (F_in / np.where(np.abs(F_eq) > 1e-20, F_eq, 1e-20))
        fp2_eq_chk = np.real(chi_eq + w_p**2) / (TWOPI**2)
        fp2_dr_arr = np.real(chi_dr + w_p**2) / (TWOPI**2)
        dfp2_arr = np.real(chi_dr - chi_eq) / (TWOPI**2)
        pr_w = (ts_p >= 6.3) & (ts_p <= 7.5)
        f_pts_p = [0.6, 1.0, 1.6, 2.0]
        pde_res[lbl_p] = {
            "rms_phi2_pi": float(np.mean(p2_rm[pr_w])),
            "mean_cos_phi2_pi": float(np.mean(c2_m[pr_w])),
            "equil_fp2_sq_check": [float(fp2_eq_chk[np.argmin(np.abs(fq_p - fv))]) for fv in f_pts_p],
            "dressed_fp2_eff_sq": [float(fp2_dr_arr[np.argmin(np.abs(fq_p - fv))]) for fv in f_pts_p],
            "delta_fp2_eff_sq": [float(dfp2_arr[np.argmin(np.abs(fq_p - fv))]) for fv in f_pts_p],
        }
    out["pde_1d_multimode_check"] = pde_res

    # Sub-threshold scaling of secondary S3c mass-term Kapitza and S3b Kerr vs drive amplitude
    A_sc = np.array([0.2, 0.5, 1.0, 2.0])
    ds2_kap = []
    for A2v in A_sc:
        rv, _ = floquet_fresnel_bilayer(0.6, 9.396, "S3c_slab2_mass", A2v, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=10)
        _, _, s2v = invert_reflectivity_to_sigma(np.array([0.6]), np.array([rv]), p["eps_inf"])
        _, _, _, seqv = fresnel_eq_reflectivity(np.array([0.6]), p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac)
        ds2_kap.append(abs(s2v[0] - seqv.imag[0]))
    a_kerr_sc = np.array([0.02, 0.05, 0.10, 0.15])
    ds2_kerr = []
    for ak in a_kerr_sc:
        rv, _ = floquet_fresnel_bilayer(0.6, 9.396, "S3b_slab2_kerr", ak, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=10)
        _, _, s2v = invert_reflectivity_to_sigma(np.array([0.6]), np.array([rv]), p["eps_inf"])
        _, _, _, seqv = fresnel_eq_reflectivity(np.array([0.6]), p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac)
        ds2_kerr.append(abs(s2v[0] - seqv.imag[0]))
    out["secondary_scaling"] = {
        "S3c_kapitza_slope_vs_A2": float(np.polyfit(np.log(A_sc), np.log(ds2_kap), 1)[0]),
        "S3c_kapitza_slope_vs_Ep_if_A2_prop_EL2": float(2.0 * np.polyfit(np.log(A_sc), np.log(ds2_kap), 1)[0]),
        "S3b_kerr_slope_vs_alpha": float(np.polyfit(np.log(a_kerr_sc), np.log(ds2_kerr), 1)[0]),
        "S3b_kerr_slope_vs_Ep_if_alpha_prop_EL2": float(2.0 * np.polyfit(np.log(a_kerr_sc), np.log(ds2_kerr), 1)[0]),
    }

    # --- C1: Exact PG & SC resonant parameters and CW Bogoliubov-Langevin verification ---
    def get_mode_params(f_ph, fp2):
        qx_s, fL_s, fU_s = find_resonant_qx_at_qz(f_ph, np.pi / D, p["f_p1"], fp2, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        g_pe = mode_3wave_coupling(qx_s, np.pi / D, p["f_p1"], fp2, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])["g_UL_THz_per_eta"]
        return fL_s, fU_s, g_pe

    fL_16_pg, fU_16_pg, gpe_16_pg = get_mode_params(16.4, 0.0)
    fL_19_pg, fU_19_pg, gpe_19_pg = get_mode_params(19.2, 0.0)
    fL_16_sc, fU_16_sc, gpe_16_sc = get_mode_params(16.4, 0.9)
    fL_19_sc, fU_19_sc, gpe_19_sc = get_mode_params(19.2, 0.9)

    cw_check = []
    c0_cw = 4.0 * np.sqrt((TWOPI * fL_19_pg) * (TWOPI * fU_19_pg)) * (TWOPI * gpe_19_pg * 0.30)
    for det in [-0.5, -0.25, 0.0, 0.25, 0.5]:
        f_ph = fL_19_pg + fU_19_pg + det
        ana = exact_cw_3wave_analytical(fL_19_pg, fU_19_pg, 0.25, 0.25, f_ph, gpe_19_pg * 0.30, 100.0)
        t, EL2, _, ELEU, EL_eq, _ = lyapunov_3wave_rk4(fL_19_pg, fU_19_pg, 0.25, 0.25, f_ph, c0_cw, 100.0, 0.001, 10000, 0.0, -1.0)
        ss = t >= 6.0
        dEL2_n = float(np.mean(EL2[ss]) - EL_eq)
        amp_n = spectral_amp(t, ELEU, f_ph, 6.0, 9.8)
        amp_2fL_cw = spectral_amp(t, EL2, 2.0 * fL_19_pg, 6.0, 9.8)
        ts = t[ss]
        cc = 2.0 * np.mean(ELEU[ss] * np.cos(TWOPI * f_ph * ts))
        ss_p = 2.0 * np.mean(ELEU[ss] * np.sin(TWOPI * f_ph * ts))
        ph_deg = float(np.degrees(np.arctan2(ss_p, cc)) % 360.0)
        cw_check.append({
            "det_THz": det, "C": ana["C"],
            "dEL2_num": dEL2_n, "dEL2_ana": ana["dEL2"], "rel_err_dEL2": abs(dEL2_n - ana["dEL2"]) / ana["dEL2"],
            "amp_num": amp_n, "amp_ana": ana["amp_ELEU"], "rel_err_amp": abs(amp_n - ana["amp_ELEU"]) / ana["amp_ELEU"],
            "amp_EL2_2fL_cw": amp_2fL_cw,
            "phase_deg_num": ph_deg, "phase_deg_ana": ana["phase_deg"],
        })
    out["shg_cw_analytical_check"] = cw_check

    # --- C2: Lyapunov dt convergence & Stochastic MC convergence ---
    c0_p = 4.0 * np.sqrt((TWOPI * fL_19_pg) * (TWOPI * fU_19_pg)) * (TWOPI * gpe_19_pg * 0.35)
    dt_conv = []
    prev_pk = None
    for dt in [0.004, 0.002, 0.001, 0.0005]:
        t, EL2, _, ELEU, EL_eq, _ = lyapunov_3wave_rk4(fL_19_pg, fU_19_pg, 0.25, 0.25, 19.2, c0_p, 100.0, dt, int(round(4.0 / dt)), 1.5, 0.45)
        pk = float(np.max(EL2 - EL_eq))
        dt_conv.append({"dt_ps": dt, "peak_dEL2": pk, "amp_ELEU_19.2": spectral_amp(t, ELEU, 19.2, 0.7, 2.5),
                        "amp_EL2_2fL": spectral_amp(t, EL2, 2.0 * fL_19_pg, 0.7, 2.5),
                        "diff": None if prev_pk is None else abs(pk - prev_pk)})
        prev_pk = pk
    out["shg_dt_conv"] = dt_conv

    t_ly, EL2_ly, EU2_ly, ELEU_ly, EL_eq_19, _ = lyapunov_3wave_rk4(fL_19_pg, fU_19_pg, 0.25, 0.25, 19.2, c0_p, 100.0, 0.001, 4000, 1.5, 0.45)
    t_sub = t_ly[::5]
    mc_conv = []
    best_mc = None
    for n_tr in [2000, 8000, 32000]:
        m_EL2, se_EL2, m_ELEU, se_ELEU, cov_EL2, i_ref = stochastic_3wave_ensemble(
            fL_19_pg, fU_19_pg, 0.25, 0.25, 19.2, c0_p, 100.0, 0.001, 4000, 1.5, 0.45, n_tr, 12345 + n_tr, stride=5
        )
        rel_rmse = float(np.sqrt(np.mean((m_EL2 - EL2_ly[::5])**2)) / np.mean(EL2_ly[::5]))
        z_EL2 = float(np.sqrt(np.mean(((m_EL2 - EL2_ly[::5]) / np.maximum(se_EL2, 1e-12))**2)))
        z_ELEU = float(np.sqrt(np.mean(((m_ELEU - ELEU_ly[::5]) / np.maximum(se_ELEU, 1e-12))**2)))
        mc_conv.append({
            "N_traj": n_tr, "rel_rmse_EL2": rel_rmse, "rms_z_EL2": z_EL2, "rms_z_ELEU": z_ELEU,
            "amp_ELEU_mc": spectral_amp(t_sub, m_ELEU, 19.2, 0.7, 2.5),
            "amp_ELEU_lyap": spectral_amp(t_sub, ELEU_ly[::5], 19.2, 0.7, 2.5),
            "amp_EL2_2fL_mc": spectral_amp(t_sub, m_EL2, 2.0 * fL_19_pg, 0.7, 2.5),
        })
        if n_tr == 32000:
            best_mc = (m_EL2, se_EL2, m_ELEU, se_ELEU, cov_EL2, i_ref)
    out["shg_mc_conv"] = mc_conv

    # --- C3: Side-by-side SHG at 100 K Drude damping vs Local-SC vs Low-damping vs SC 10 K ---
    shg_diag = {}
    f_bare_16_100 = float(np.sqrt(fL_16_pg**2 + 4.5 * 1.5)) # exact Drude pole Re=1.522, Im=-3.00
    f_bare_19_100 = float(np.sqrt(fL_19_pg**2 + 4.5 * 1.5)) # exact Drude pole Re=4.451, Im=-3.00
    t_ly_19_100, EL2_19_100, ELEU_19_100, EL_eq_19_100 = None, None, None, None
    for name, f_bare, fLc_re, fUc, gpec, fphc, TK, gLc, gUc, etac in [
        ("PG_16.4_lowdamp_0.25",   fL_16_pg,      np.sqrt(fL_16_pg**2 - 0.25**2), fU_16_pg, gpe_16_pg, 16.4, 100.0, 0.25, 0.25,  0.50),
        ("PG_16.4_localSC_0.75",   fL_16_pg,      np.sqrt(fL_16_pg**2 - 0.75**2), fU_16_pg, gpe_16_pg, 16.4, 100.0, 0.75, 0.252, 0.50),
        ("PG_16.4_100KDrude_3.00", f_bare_16_100, 1.522,                          fU_16_pg, gpe_16_pg, 16.4, 100.0, 3.00, 0.268, 0.50),
        ("PG_19.2_lowdamp_0.25",   fL_19_pg,      np.sqrt(fL_19_pg**2 - 0.25**2), fU_19_pg, gpe_19_pg, 19.2, 100.0, 0.25, 0.25,  0.35),
        ("PG_19.2_localSC_0.75",   fL_19_pg,      np.sqrt(fL_19_pg**2 - 0.75**2), fU_19_pg, gpe_19_pg, 19.2, 100.0, 0.75, 0.260, 0.35),
        ("PG_19.2_100KDrude_3.00", f_bare_19_100, 4.451,                          fU_19_pg, gpe_19_pg, 19.2, 100.0, 3.00, 0.336, 0.35),
        ("SC_16.4_10K_0.10",       fL_16_sc,      np.sqrt(fL_16_sc**2 - 0.10**2), fU_16_sc, gpe_16_sc, 16.4,  10.0, 0.10, 0.10,  0.50),
        ("SC_19.2_10K_0.10",       fL_19_sc,      np.sqrt(fL_19_sc**2 - 0.10**2), fU_19_sc, gpe_19_sc, 19.2,  10.0, 0.10, 0.10,  0.20),
    ]:
        c0c = 4.0 * np.sqrt((TWOPI * f_bare) * (TWOPI * fUc)) * (TWOPI * gpec * etac)
        t, EL2, EU2, ELEU, EL_eq, EU_eq = lyapunov_3wave_rk4(f_bare, fUc, gLc, gUc, fphc, c0c, TK, 0.001, 4000, 1.5, 0.45)
        if name == "PG_19.2_100KDrude_3.00":
            t_ly_19_100, EL2_19_100, ELEU_19_100, EL_eq_19_100 = t, EL2, ELEU, EL_eq
        pk_dc = float(np.max(EL2 - EL_eq))
        a_2fL = spectral_amp(t, EL2, 2.0 * fLc_re, 0.7, 2.5)
        a_2fph = spectral_amp(t, EL2, 2.0 * fphc, 0.7, 2.5)
        a_fph = spectral_amp(t, ELEU, fphc, 0.7, 2.5)
        C_res = float((gpec * etac)**2 / (gLc * gUc))
        cw_ana = exact_cw_3wave_analytical(fL_16_pg if fphc == 16.4 else fL_19_pg, fUc, gLc, gUc, fphc, gpec * etac, TK)
        shg_diag[name] = {
            "f_L_re": float(fLc_re), "f_U": float(fUc), "f_ph": fphc, "T_K": TK,
            "gamma_L": gLc, "gamma_U": gUc, "eta0": etac,
            "C_res": C_res, "g_over_gcrit": float(np.sqrt(C_res)),
            "cw_dEL2_meV": None if cw_ana is None else cw_ana["dEL2"],
            "cw_A_cross_meV": None if cw_ana is None else cw_ana["amp_ELEU"],
            "peak_dEL2_DC": pk_dc, "amp_EL2_2fL": a_2fL, "ratio_2fL_to_DC": a_2fL / max(pk_dc, 1e-12),
            "amp_EL2_2fph_nonRWA": a_2fph, "ratio_2fph_to_DC": a_2fph / max(pk_dc, 1e-12),
            "amp_ELEU_fph": a_fph, "ratio_fph_to_DC": a_fph / max(pk_dc, 1e-12),
        }
    t4, EL2_4p, EL_eq4 = lyapunov_4wave_rk4(1.5, 0.25, 3.0, +0.15, 100.0, 0.001, 4000, 1.5, 0.45)
    _, EL2_4m, _ = lyapunov_4wave_rk4(1.5, 0.25, 3.0, -0.15, 100.0, 0.001, 4000, 1.5, 0.45)
    dc_4 = float(np.max(0.5 * (EL2_4p + EL2_4m) - EL_eq4))
    bt_4 = spectral_amp(t4, 0.5 * (EL2_4p - EL2_4m), 3.0, 0.7, 2.5)
    shg_diag["4W_3.0THz_PG"] = {
        "f_L": 1.5, "Omega_d": 3.0, "T_K": 100.0, "g_over_gcrit": 0.45,
        "peak_dEL2_DC": dc_4, "amp_EL2_Omega_d": bt_4, "ratio_beat_to_DC": bt_4 / dc_4,
    }
    out["shg_diag"] = shg_diag

    # --- C3b: Exact 5-state time-dependent dissipative Drude Lyapunov cross-check at 100 K ---
    # Verifies that the exact dissipative Drude sheet dynamics (including resistive reduction of g_UL)
    # suppresses the 100 K pair response even more strongly than the 4-state effective oscillator model.
    drude_5state_shg = {}
    ct2_dr = C0**2 / p["eps_inf"]
    w1_2_dr = (TWOPI * p["f_p1"])**2
    Db_dr = np.diag([beta1, beta2]).astype(complex)
    Db_s_dr = np.diag([np.sqrt(beta1), np.sqrt(beta2)]).astype(complex)
    kT_100 = KB_MEV_PER_K * 100.0
    for f_ph, et in [(16.4, 0.50), (19.2, 0.35)]:
        qx_d, _, _ = find_resonant_qx_at_qz(f_ph, np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        wph_d = TWOPI * f_ph
        for tag, g1d, g2d, Gpd in [("lowdamp", 0.5, 0.5, 0.0), ("100KDrude", 0.5, 1.5, 4.5)]:
            g1w, g2w, Gpw = TWOPI * g1d, TWOPI * g2d, TWOPI * Gpd
            def get_AD(t):
                ev = et * np.exp(-0.5 * ((t - 1.5) / 0.45)**2) * np.cos(wph_d * (t - 1.5))
                inv1 = 1.0 / (1.0 - ev * ev)
                Set = inv1 * np.array([[1.0, -1j * ev], [1j * ev, 1.0]], dtype=complex)
                Kt_i = np.linalg.inv(Db_dr + Set)
                A = np.zeros((5, 5), dtype=complex)
                A[0, 1] = 1.0; A[1, 0] = -w1_2_dr; A[1, 1] = -g1w; A[2, 2] = -g2w
                A[1:3, 3:5] = 1j * qx_d * ct2_dr * Db_s_dr
                A[3:5, 1:3] = 1j * qx_d * (Kt_i @ Db_s_dr)
                A[3:5, 3:5] = -Gpw * (Kt_i @ Set)
                Dm = np.zeros((5, 5), dtype=complex)
                Dm[1, 1] = 2.0 * g1w * kT_100; Dm[2, 2] = 2.0 * g2w * kT_100
                Dm[3:5, 3:5] = (2.0 * Gpw * kT_100 / ct2_dr) * (Kt_i @ Set @ Kt_i)
                return A, Dm
            S5 = np.diag([kT_100 / w1_2_dr, kT_100, kT_100, kT_100 / (ct2_dr * (1.0 + beta1)), kT_100 / (ct2_dr * (1.0 + beta2))]).astype(complex)
            A0_5, D0_5 = get_AD(-100.0)
            db_err = float(np.linalg.norm(A0_5 @ S5 + S5 @ A0_5.conj().T + D0_5))
            dt5 = 0.001; n5 = 3200
            ts5 = np.arange(n5) * dt5
            e2s = np.empty(n5); e12im = np.empty(n5)
            for n in range(n5):
                t = n * dt5; e2s[n] = S5[2, 2].real; e12im[n] = S5[1, 2].imag
                A1, D1 = get_AD(t); k1 = A1 @ S5 + S5 @ A1.conj().T + D1
                A2, D2 = get_AD(t + 0.5 * dt5); S2 = S5 + 0.5 * dt5 * k1; k2 = A2 @ S2 + S2 @ A2.conj().T + D2
                S3 = S5 + 0.5 * dt5 * k2; k3 = A2 @ S3 + S3 @ A2.conj().T + D2
                A4, D4 = get_AD(t + dt5); S4 = S5 + dt5 * k3; k4 = A4 @ S4 + S4 @ A4.conj().T + D4
                S5 = S5 + (dt5 / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            drude_5state_shg[f"{f_ph}_{tag}"] = {
                "detailed_balance_err": db_err,
                "peak_dE2_sq_meV": float(np.max(e2s - kT_100)),
                "amp_e1e2_fph_meV": spectral_amp(ts5, e12im, f_ph, 0.7, 2.5),
            }
    out["shg_5state_drude_crosscheck"] = drude_5state_shg

    # --- C4: UV-Convergent 3D Pair-to-Phonon SHG Ratio at 100 K Drude vs Local-SC vs Low Damping ---
    uv_conv_3d = []
    for qm in [2.0, 3.0, 5.0, 8.0]:
        r3 = compute_3d_shg_phonon_ratio(19.2, 0.5, 1.5, 4.5, 0.35, p, T_K=100.0, qx_mult=qm, n_qz=24, n_qx=int(50*qm))
        uv_conv_3d.append({"qx_mult": qm, "E1E2_quad_therm_Vm2": r3["E1E2_quad_therm_Vm2"],
                           "E1E2_quad_full_Vm2": r3["E1E2_quad_full_Vm2"], "dE2_rms_MVcm": r3["dE2_rms_MVcm"]})
    out["shg_3d_uv_conv"] = uv_conv_3d

    shg_3d_ratios = {}
    for f_ph in [16.4, 19.2]:
        for lbl, g1, g2, Gp, et in [
            ("100K_Drude_eta0.35", 0.5, 1.5, 4.5, 0.35),
            ("100K_Drude_eta0.80", 0.5, 1.5, 4.5, 0.80),
            ("LocalSC_Gp0.5_eta0.35", 0.5, 1.0, 0.5, 0.35),
            ("LowDamp_Gp0.0_eta0.35", 0.5, 0.5, 0.0, 0.35),
        ]:
            shg_3d_ratios[f"{f_ph}_{lbl}"] = compute_3d_shg_phonon_ratio(f_ph, g1, g2, Gp, et, p, T_K=100.0, qx_mult=5.0, n_qz=32, n_qx=250)
    out["shg_3d_phonon_ratio"] = shg_3d_ratios

    # --- C4a: Exact non-RWA 5-state dissipative Drude Sylvester 3D momentum integral (Bose-weighted) ---
    # Cross-checks Table 8 without RWA or effective-oscillator approximations at 100 K Drude damping.
    nonrwa_3d = {}
    conv_pref_3d = (1.602176634e-22) / (EPS0_SI * p["eps_inf"] * np.sqrt(d1_frac * (1.0 - d1_frac))) * 1e18
    E_J1_3d = HBAR_THZ_MEV * p["f_p1"] * 1e-3 / (2.0 * p["d1_um"] * 1e-6)
    def build_5st_arb(qx_v, qz_v, eta_v):
        phi_v = 0.5 * qz_v * D
        cp_v, sp_v = np.cos(phi_v), np.sin(phi_v)
        g1w_v, g2w_v, Gpw_v = TWOPI * 0.5, TWOPI * 1.5, TWOPI * 4.5
        inv1_v = 1.0 / (1.0 - eta_v * eta_v)
        Se_v = inv1_v * np.array([[1.0, -cp_v - 1j * eta_v * sp_v], [-cp_v + 1j * eta_v * sp_v, 1.0]], dtype=complex)
        Ki_v = np.linalg.inv(Db_dr + Se_v)
        Av = np.zeros((5, 5), dtype=complex)
        Av[0, 1] = 1.0; Av[1, 0] = -w1_2_dr; Av[1, 1] = -g1w_v; Av[2, 2] = -g2w_v
        Av[1:3, 3:5] = 1j * qx_v * ct2_dr * Db_s_dr
        Av[3:5, 1:3] = 1j * qx_v * (Ki_v @ Db_s_dr)
        Av[3:5, 3:5] = -Gpw_v * (Ki_v @ Se_v)
        Dv = np.zeros((5, 5), dtype=complex)
        Dv[1, 1] = 2.0 * g1w_v * kT_100; Dv[2, 2] = 2.0 * g2w_v * kT_100
        Dv[3:5, 3:5] = (2.0 * Gpw_v * kT_100 / ct2_dr) * (Ki_v @ Se_v @ Ki_v)
        S0v = np.zeros((5, 5), dtype=complex)
        S0v[0, 0] = kT_100 / w1_2_dr; S0v[1, 1] = kT_100; S0v[2, 2] = kT_100
        S0v[3:5, 3:5] = (kT_100 / ct2_dr) * Ki_v
        return Av, Dv, S0v
    for f_ph_nr in [16.4, 19.2]:
        qx_nr, _, _ = find_resonant_qx_at_qz(f_ph_nr, np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        qxs_nr = np.linspace(0.5, 8.0 * qx_nr, 240); dqx_nr = qxs_nr[1] - qxs_nr[0]
        qzs_nr = np.linspace(0.02 * np.pi / D, np.pi / D, 16); dqz_nr = qzs_nr[1] - qzs_nr[0]
        tot_nr = 0.0 + 0.0j
        for qz_v in qzs_nr:
            sphi_v = np.sin(0.5 * qz_v * D)
            for qx_v in qxs_nr:
                fL_qv, _ = dispersion_thinslab_lossless(qx_v, qz_v, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
                xL_v = HBAR_THZ_MEV * fL_qv / kT_100
                bose_v = (xL_v / np.expm1(xL_v)) if xL_v < 500.0 else 0.0
                A0_v, _, S0_v = build_5st_arb(qx_v, qz_v, 0.0)
                Ap_v, Dp_v, _ = build_5st_arb(qx_v, qz_v, +1e-6)
                Am_v, Dm_v, _ = build_5st_arb(qx_v, qz_v, -1e-6)
                A1_v = (Ap_v - Am_v) / 2e-6; D1_v = (Dp_v - Dm_v) / 2e-6
                RHS_v = -(A1_v @ S0_v + S0_v @ A1_v.conj().T + D1_v)
                Sp_v = solve_sylvester(A0_v + 1j * TWOPI * f_ph_nr * np.eye(5), A0_v.conj().T, RHS_v)
                c_im_v = sphi_v * 0.5 * 0.35 * (Sp_v[1, 2] - Sp_v[2, 1]) / 1j
                tot_nr += bose_v * c_im_v * (qx_v * dqx_nr * dqz_nr / (2.0 * np.pi**2))
        e12_abs_nr = float(conv_pref_3d * abs(tot_nr))
        nonrwa_3d[f"{f_ph_nr}_100K_Drude_eta0.35"] = {
            "E1E2_inphase_Vm2": float(conv_pref_3d * tot_nr.real),
            "E1E2_quad_Vm2": float(conv_pref_3d * tot_nr.imag),
            "E1E2_abs_Vm2": e12_abs_nr,
            "R_micro_nonRWA": float((e12_abs_nr / (5.0e9**2)) / 0.03),
            "R_J1_Epump_nonRWA": float((e12_abs_nr / (E_J1_3d * 3.0e8)) / 0.03),
        }
    out["shg_3d_nonrwa_5state_sylvester"] = nonrwa_3d

    # --- C4b: Quantitative 2D Two-Pump Nonlinear Heterodyne SHG S_NL(t, tau) (Taherian et al. protocol) ---
    shg_2d = {}
    dt2d = 0.002; n2d = 2200; tA_2d = 2.5; sig_2d = 0.20
    taus_2d = np.linspace(0.0, 1.50, 151)
    ts_2d = np.arange(n2d) * dt2d
    mt_2d = (ts_2d >= 2.0) & (ts_2d <= 3.8)
    mp_2d = taus_2d >= 0.85  # post-overlap (>4.25 sigma separation)
    wt_2d = np.hanning(int(np.sum(mt_2d)))[None, :]
    wtau_f = np.hanning(len(taus_2d))[:, None]
    wtau_p = np.hanning(int(np.sum(mp_2d)))[:, None]
    ft_2d = np.fft.fftfreq(1024, d=dt2d)
    ftau_f = np.fft.fftfreq(512, d=taus_2d[1] - taus_2d[0])
    ftau_p = np.fft.fftfreq(256, d=taus_2d[1] - taus_2d[0])
    mt_ph2d = (ft_2d >= 17.0) & (ft_2d <= 21.5)
    mt_low2d = (ft_2d >= 2.0) & (ft_2d <= 11.0)
    it_19_2d = int(np.argmin(np.abs(ft_2d - 19.2)))
    idx_mid_2d = np.where((ftau_f >= 2.5) & (ftau_f <= 11.0))[0]
    for lbl2, fb2, fU2, gL2, gU2, gpe2, et2, TK2 in [
        ("19.2_100KDrude_eta0.35", f_bare_19_100, fU_19_pg, 3.00, 0.336, gpe_19_pg, 0.35, 100.0),
        ("19.2_lowdamp_eta0.35",   fL_19_pg,      fU_19_pg, 0.25, 0.25,  gpe_19_pg, 0.35, 100.0),
        ("19.2_SC10K_eta0.20",     fL_19_sc,      fU_19_sc, 0.10, 0.10,  gpe_19_sc, 0.20,  10.0),
    ]:
        c0_2 = 4.0 * np.sqrt((TWOPI * fb2) * (TWOPI * fU2)) * (TWOPI * gpe2 * et2)
        sA_2 = lyapunov_3wave_twopump(fb2, fU2, gL2, gU2, 19.2, c0_2, TK2, dt2d, n2d, tA_2d, 0.0, sig_2d, 1)
        ampA_2 = spectral_amp(ts_2d, sA_2, 19.2, 2.0, 3.8)
        INL_2 = np.zeros((len(taus_2d), int(np.sum(mt_2d))))
        for it2, tv2 in enumerate(taus_2d):
            sB_2 = lyapunov_3wave_twopump(fb2, fU2, gL2, gU2, 19.2, c0_2, TK2, dt2d, n2d, tA_2d, tv2, sig_2d, 2)
            sAB_2 = lyapunov_3wave_twopump(fb2, fU2, gL2, gU2, 19.2, c0_2, TK2, dt2d, n2d, tA_2d, tv2, sig_2d, 3)
            INL_2[it2] = (sAB_2 - sA_2 - sB_2)[mt_2d]
        a_t0 = spectral_amp(ts_2d[mt_2d], INL_2[0], 19.2, 2.0, 3.8)
        a_post = spectral_amp(ts_2d[mt_2d], INL_2[85], 19.2, 2.0, 3.8)
        F2f = np.abs(np.fft.fft2(INL_2 * wt_2d * wtau_f, s=(512, 1024)))
        F2p = np.abs(np.fft.fft2(INL_2[mp_2d] * wt_2d * wtau_p, s=(256, 1024)))
        pk_full = float(np.max(F2f[np.ix_(np.abs(ftau_f) <= 2.0, mt_ph2d)]))
        pk_low_ft = float(np.max(F2f[np.ix_(np.abs(ftau_f) <= 45.0, mt_low2d)]))
        p0_post = float(np.max(F2p[np.ix_(np.abs(ftau_p) <= 2.0, mt_ph2d)]))
        pp1_post = float(np.max(F2p[np.ix_((ftau_p >= 17.0) & (ftau_p <= 21.5), mt_ph2d)]))
        pm1_post = float(np.max(F2p[np.ix_((ftau_p <= -17.0) & (ftau_p >= -21.5), mt_ph2d)]))
        sl_mid = F2f[:, it_19_2d]
        has_mid_pk = bool(any(sl_mid[i] > sl_mid[i - 1] and sl_mid[i] > sl_mid[i + 1] and sl_mid[i] > 0.01 * pk_full for i in idx_mid_2d))
        shg_2d[lbl2] = {
            "SNL_tau0_over_SA": float(a_t0 / ampA_2),
            "SNL_post0.85ps_over_SA": float(a_post / ampA_2),
            "post_coh_p1_over_pop0": float(pp1_post / max(p0_post, 1e-30)),
            "post_coh_m1_over_pop0": float(pm1_post / max(p0_post, 1e-30)),
            "low_ft_2_11THz_over_peak": float(pk_low_ft / pk_full),
            "has_mid_ftau_2.5_11THz_peak": has_mid_pk,
        }
    out["shg_2d_twopump"] = shg_2d

    # --- C4c: Side-by-side 4-Wave (3.0 THz) 2D Two-Pump SHG Comparison ---
    sig_4w2d = 0.35; mt_4w2d = (ts_2d >= 1.8) & (ts_2d <= 4.0)
    sA_4w2d = lyapunov_4wave_twopump(1.5, 0.25, 3.0, 0.15, 100.0, dt2d, n2d, tA_2d, 0.0, sig_4w2d, 1)
    ampA_4w2d = spectral_amp(ts_2d, sA_4w2d, 3.0, 1.8, 4.0)
    INL_4w = np.zeros((len(taus_2d), int(np.sum(mt_4w2d))))
    for it4, tv4 in enumerate(taus_2d):
        sB_4 = lyapunov_4wave_twopump(1.5, 0.25, 3.0, 0.15, 100.0, dt2d, n2d, tA_2d, tv4, sig_4w2d, 2)
        sAB_4 = lyapunov_4wave_twopump(1.5, 0.25, 3.0, 0.15, 100.0, dt2d, n2d, tA_2d, tv4, sig_4w2d, 3)
        INL_4w[it4] = (sAB_4 - sA_4w2d - sB_4)[mt_4w2d]
    F2_4w = np.abs(np.fft.fft2(INL_4w * np.hanning(INL_4w.shape[1])[None, :] * wtau_f, s=(512, 1024)))
    pk_max_4w = float(np.max(F2_4w))
    out["shg_2d_4wave_comparison"] = {
        "SNL_tau0_3THz_over_SA": float(spectral_amp(ts_2d[mt_4w2d], INL_4w[0], 3.0, 1.8, 4.0) / ampA_4w2d),
        "peak_ft3_ftau0_norm": float(np.max(F2_4w[np.ix_(np.abs(ftau_f) <= 1.5, (ft_2d >= 2.0) & (ft_2d <= 4.0))]) / pk_max_4w),
        "peak_ft3_ftau3_norm": float(np.max(F2_4w[np.ix_((ftau_f >= 2.0) & (ftau_f <= 4.0), (ft_2d >= 2.0) & (ft_2d <= 4.0))]) / pk_max_4w),
        "peak_ft0_ftau3_norm": float(np.max(F2_4w[np.ix_((ftau_f >= 2.0) & (ftau_f <= 4.0), np.abs(ft_2d) <= 1.5)]) / pk_max_4w),
    }

    # --- C4d: Above-Threshold Nonlinearly Saturated Physical Pair Fields & R_SHG^sat (SC 10 K) ---
    HBAR_OVER_2E_VPS = 6.582119569e-16 * 1e12 / 2.0
    pref_E1_s = HBAR_OVER_2E_VPS / (p["d1_um"] * 1e-6)
    pref_E2_s = HBAR_OVER_2E_VPS / (p["d2_um"] * 1e-6)
    sat_shg = {}
    for lbl_s, vs in nl_sat.items():
        E1E2_sat = float(pref_E1_s * pref_E2_s * vs["ensemble_v1v2_fph"])
        fph_sk = "19.2" if "19.2" in lbl_s else "16.4"
        e_100_rwa = shg_3d_ratios[f"{fph_sk}_100K_Drude_eta0.35"]["E1E2_quad_full_Vm2"]
        e_100_nrwa = nonrwa_3d[f"{fph_sk}_100K_Drude_eta0.35"]["E1E2_abs_Vm2"]
        R_mic_s = float((E1E2_sat / (5.0e9**2)) / 0.03)
        R_J1Eat_s = float((E1E2_sat / (E_J1_3d * 5.0e9)) / 0.03)
        R_J1Ep_s = float((E1E2_sat / (E_J1_3d * 3.0e8)) / 0.03)
        sat_shg[lbl_s] = {
            "E1E2_sat_Vm2": E1E2_sat,
            "enhancement_vs_100K_RWA": float(E1E2_sat / e_100_rwa),
            "enhancement_vs_100K_nonRWA": float(E1E2_sat / e_100_nrwa),
            "R_micro_sat": R_mic_s,
            "R_J1_Eat_sat": R_J1Eat_s,
            "phase_lag_J1_Eat_deg": float(np.degrees(np.arctan(R_J1Eat_s))),
            "R_J1_Epump_sat": R_J1Ep_s,
        }
    out["shg_saturated_above_threshold"] = sat_shg

    # --- C5: Exact Wick Two-Time Covariances (A_g Cov[E_L^2] AND Heterodyne SHG Cov[E_U E_L]) ---
    cov_wick = {}
    cov_spectra_plot = {}
    i_ref_wick = 1700  # t_ref = 1.7 ps
    for label, f_bare, fLc_re, fUc, gpec, fphc, TK, gLc, gUc, etac in [
        ("16.4_SC10K",     fL_16_sc,      np.sqrt(fL_16_sc**2 - 0.10**2), fU_16_sc, gpe_16_sc, 16.4,  10.0, 0.10, 0.10,  0.25),
        ("16.4_lowdamp",   fL_16_pg,      np.sqrt(fL_16_pg**2 - 0.25**2), fU_16_pg, gpe_16_pg, 16.4, 100.0, 0.25, 0.25,  0.50),
        ("16.4_localSC",   fL_16_pg,      np.sqrt(fL_16_pg**2 - 0.75**2), fU_16_pg, gpe_16_pg, 16.4, 100.0, 0.75, 0.252, 0.50),
        ("16.4_100KDrude", f_bare_16_100, 1.522,                          fU_16_pg, gpe_16_pg, 16.4, 100.0, 3.00, 0.268, 0.50),
        ("19.2_SC10K",     fL_19_sc,      np.sqrt(fL_19_sc**2 - 0.10**2), fU_19_sc, gpe_19_sc, 19.2,  10.0, 0.10, 0.10,  0.20),
        ("19.2_lowdamp",   fL_19_pg,      np.sqrt(fL_19_pg**2 - 0.25**2), fU_19_pg, gpe_19_pg, 19.2, 100.0, 0.25, 0.25,  0.35),
        ("19.2_localSC",   fL_19_pg,      np.sqrt(fL_19_pg**2 - 0.75**2), fU_19_pg, gpe_19_pg, 19.2, 100.0, 0.75, 0.260, 0.35),
        ("19.2_100KDrude", f_bare_19_100, 4.451,                          fU_19_pg, gpe_19_pg, 19.2, 100.0, 3.00, 0.336, 0.35),
    ]:
        c0c = 4.0 * np.sqrt((TWOPI * f_bare) * (TWOPI * fUc)) * (TWOPI * gpec * etac)
        dts, covL, covUL = lyapunov_two_time_wick_rk4(f_bare, fUc, gLc, gUc, fphc, c0c, TK, 0.001, 4000, 1.5, 0.45, i_ref_wick)
        m = (dts >= 0.02) & (dts <= 1.8)
        n_pad = 16384
        freqs_zp = np.fft.rfftfreq(n_pad, d=0.001)
        w_h = np.hanning(np.sum(m))
        specL = np.abs(np.fft.rfft((covL[m] - np.mean(covL[m])) * w_h, n=n_pad))
        specUL = np.abs(np.fft.rfft((covUL[m] - np.mean(covUL[m])) * w_h, n=n_pad))
        m_2fL = freqs_zp >= 1.5
        m_diff = (freqs_zp >= 6.0) & (freqs_zp <= 15.0)
        m_sum = (freqs_zp >= 15.0) & (freqs_zp <= 22.0)
        tau_L_fs = 1000.0 / (4.0 * np.pi * gLc)
        tau_UL_fs = 1000.0 / (2.0 * np.pi * (gLc + gUc))
        cov_wick[label] = {
            "expected_2fL": float(2.0 * fLc_re),
            "Ag_peak_THz": float(freqs_zp[m_2fL][np.argmax(specL[m_2fL])]),
            "Ag_peak_to_DC": float(np.max(specL[m_2fL]) / max(specL[0], 1e-12)),
            "Ag_tau_1e_fs": float(tau_L_fs),
            "Ag_cycles_in_tau": float(2.0 * fLc_re * tau_L_fs / 1000.0),
            "expected_fU_minus_fL": float(fUc - fLc_re),
            "Het_diff_peak_THz": float(freqs_zp[m_diff][np.argmax(specUL[m_diff])]),
            "Het_diff_amp": float(np.max(specUL[m_diff])),
            "Het_sum_peak_THz": float(freqs_zp[m_sum][np.argmax(specUL[m_sum])]),
            "Het_sum_amp": float(np.max(specUL[m_sum])),
            "Het_tau_1e_fs": float(tau_UL_fs),
        }
        cov_spectra_plot[label] = (freqs_zp, specL, specUL)
    out["shg_cov_two_time_wick"] = cov_wick

    # --- C5b: Full 3D (q_x, q_z)-Integrated Two-Time Covariance & Active Mode Participation Number N_eff ---
    # Verifies directly that f_U* - f_L* and 2*f_L* single-shot covariance beats survive 3D BZ integration
    # (due to beta_1/beta_2 = d_1/d_2 keeping f_U* - f_L* flat to <0.9% along q_z) and quantifies N_eff
    # for standard (w_0 = 20 um) and tight-focus (w_0 = 2 um) optical SHG probe volumes (delta_pr = 0.10 um).
    cov_3d_neff = {}
    taus_3d = np.linspace(0.0, 4.0, 801)
    n_pad_3d = 16384
    freqs_3d = np.fft.rfftfreq(n_pad_3d, d=0.005)
    V_pr_20 = np.pi * (20.0**2) * 0.10
    V_pr_2 = np.pi * (2.0**2) * 0.10
    for lbl_3c, fph_3c, fp2_3c, et_3c, gL_3c, gU_3c, TK_3c, Tp_3c in [
        ("19.2_100KDrude_sub", 19.2, 0.0, 0.35, 3.00, 0.336, 100.0, None),
        ("16.4_SC10K_sub",     16.4, 0.9, 0.80, 0.10, 0.10,   10.0, None),
        ("19.2_SC10K_sub",     19.2, 0.9, 0.22, 0.10, 0.10,   10.0, None),
        ("19.2_SC10K_lasing",  19.2, 0.9, 0.50, 0.10, 0.10,   10.0, 1.5),
        ("16.4_SC10K_lasing",  16.4, 0.9, 0.95, 0.05, 0.05,   10.0, 3.0),
    ]:
        qx_3s, fL_3s, fU_3s = find_resonant_qx_at_qz(fph_3c, np.pi / D, p["f_p1"], fp2_3c, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        qzs_3c = np.linspace(0.02 * np.pi / D, np.pi / D, 40); dqz_3c = qzs_3c[1] - qzs_3c[0]
        qx_lo3 = max(0.5, 0.7 * qx_3s) if Tp_3c is not None else max(0.2, qx_3s - 20.0 * max(gL_3c + gU_3c, 0.25) / 0.1)
        qx_hi3 = 1.3 * qx_3s if Tp_3c is not None else min(4.0 * qx_3s, qx_3s + 20.0 * max(gL_3c + gU_3c, 0.25) / 0.1)
        qxs_3c = np.linspace(qx_lo3, qx_hi3, 160); dqx_3c = qxs_3c[1] - qxs_3c[0]
        cUL_3 = np.zeros_like(taus_3d); cL2_3 = np.zeros_like(taus_3d)
        sI_3 = 0.0; sI2_3 = 0.0
        for qz_3 in qzs_3c:
            for qx_3 in qxs_3c:
                inf3 = mode_3wave_coupling(qx_3, qz_3, p["f_p1"], fp2_3c, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
                fL3, fU3, gpe3 = inf3["f_L"], inf3["f_U"], inf3["g_UL_THz_per_eta"]
                gv3 = gpe3 * et_3c; det3 = fph_3c - (fL3 + fU3)
                hfL3, hfU3 = HBAR_THZ_MEV * fL3, HBAR_THZ_MEV * fU3
                xL3, xU3 = hfL3 / (KB_MEV_PER_K * TK_3c), hfU3 / (KB_MEV_PER_K * TK_3c)
                EL0_3 = hfL3 * (1.0 / np.expm1(xL3) + 0.5) if xL3 < 500.0 else 0.5 * hfL3
                EU0_3 = hfU3 * (1.0 / np.expm1(xU3) + 0.5) if xU3 < 500.0 else 0.5 * hfU3
                if Tp_3c is None:
                    Cq3 = (gv3**2) / (gL_3c * gU_3c * (1.0 + (det3 / (gL_3c + gU_3c))**2))
                    if Cq3 >= 0.999:
                        continue
                    dEL3 = (gU_3c / (gL_3c + gU_3c)) * (Cq3 / (1.0 - Cq3)) * (EL0_3 + (fL3 / fU3) * EU0_3)
                    dEU3 = (gL_3c / (gL_3c + gU_3c)) * (Cq3 / (1.0 - Cq3)) * (EU0_3 + (fU3 / fL3) * EL0_3)
                    ELs3, EUs3 = EL0_3 + dEL3, EU0_3 + dEU3
                    Acr3 = (gv3 / np.sqrt((gL_3c + gU_3c)**2 + det3**2)) * (np.sqrt(fU3 / fL3) * EL0_3 + np.sqrt(fL3 / fU3) * EU0_3) / (1.0 - Cq3)
                    wUL3 = (ELs3 * EUs3 - EL0_3 * EU0_3) + 0.5 * Acr3**2
                    wL23 = ELs3**2 - EL0_3**2
                else:
                    disc3 = (TWOPI * gv3)**2 - (np.pi * det3)**2
                    if disc3 <= 0.0:
                        continue
                    mu3 = np.sqrt(disc3) - np.pi * (gL_3c + gU_3c)
                    if mu3 <= 0.0:
                        continue
                    gn3 = np.exp(2.0 * mu3 * Tp_3c)
                    wUL3 = EL0_3 * EU0_3 * gn3 * gn3
                    wL23 = (EL0_3 * gn3)**2
                wt3 = qx_3 * dqx_3c * dqz_3c / (4.0 * np.pi**2)
                sI_3 += wUL3 * wt3; sI2_3 += (wUL3**2) * wt3
                cUL_3 += (wUL3 * wt3) * np.exp(-TWOPI * (gL_3c + gU_3c) * taus_3d) * 0.5 * (np.cos(TWOPI * (fU3 - fL3) * taus_3d) + np.cos(TWOPI * (fU3 + fL3) * taus_3d))
                cL2_3 += (wL23 * wt3) * np.exp(-TWOPI * (2.0 * gL_3c) * taus_3d) * 0.5 * np.cos(TWOPI * (2.0 * fL3) * taus_3d)
        cUL_3[0] *= 0.5; cL2_3[0] *= 0.5
        spUL3 = np.maximum(np.real(np.fft.rfft(cUL_3, n=n_pad_3d)), 0.0)
        spL23 = np.maximum(np.real(np.fft.rfft(cL2_3, n=n_pad_3d)), 0.0)
        md3 = (freqs_3d >= 6.0) & (freqs_3d <= 14.5)
        m23 = (freqs_3d >= 1.5) & (freqs_3d <= 12.0)
        fd3 = float(freqs_3d[md3][np.argmax(spUL3[md3])])
        ahd3 = freqs_3d[md3][spUL3[md3] >= 0.5 * np.max(spUL3[md3])]
        fwd3 = float(ahd3[-1] - ahd3[0]) if len(ahd3) > 1 else 0.0
        f23 = float(freqs_3d[m23][np.argmax(spL23[m23])])
        ah23 = freqs_3d[m23][spL23[m23] >= 0.5 * np.max(spL23[m23])]
        fw23 = float(ah23[-1] - ah23[0]) if len(ah23) > 1 else 0.0
        Ne20 = float(V_pr_20 * (sI_3**2) / max(sI2_3, 1e-300))
        Ne2 = float(V_pr_2 * (sI_3**2) / max(sI2_3, 1e-300))
        cov_3d_neff[lbl_3c] = {
            "N_eff_w20um": Ne20, "inv_sqrt_Neff_w20um": float(1.0 / np.sqrt(Ne20)),
            "N_eff_w2um": Ne2, "inv_sqrt_Neff_w2um": float(1.0 / np.sqrt(Ne2)),
            "Het_3D_peak_THz": fd3, "Het_3D_FWHM_THz": fwd3, "Het_hom_FWHM_THz": float(2.0 * (gL_3c + gU_3c)),
            "Ag_3D_peak_THz": f23, "Ag_3D_FWHM_THz": fw23, "Ag_hom_FWHM_THz": float(4.0 * gL_3c),
        }
    out["shg_3d_cov_neff"] = cov_3d_neff

    # Keep stochastic MC two-time check at low damping (16.4 & 19.2 THz)
    cov_peaks_mc = {}
    for label, fLc, fUc, gpec, fphc, etac in [
        ("PG_16.4THz_lowdamp", fL_16_pg, fU_16_pg, gpe_16_pg, 16.4, 0.50),
        ("PG_19.2THz_lowdamp", fL_19_pg, fU_19_pg, gpe_19_pg, 19.2, 0.35),
    ]:
        c0c = 4.0 * np.sqrt((TWOPI * fLc) * (TWOPI * fUc)) * (TWOPI * gpec * etac)
        _, _, _, _, cov_c, iref_c = stochastic_3wave_ensemble(fLc, fUc, 0.25, 0.25, fphc, c0c, 100.0, 0.001, 4000, 1.5, 0.45, 24000, 777, stride=5)
        tref = t_sub[iref_c]
        m_c = (t_sub >= tref + 0.05) & (t_sub <= tref + 1.8)
        yc = cov_c[m_c] - np.mean(cov_c[m_c])
        n_pad = 16384
        freqs_zp = np.fft.rfftfreq(n_pad, d=0.005)
        spec_zp = np.abs(np.fft.rfft(yc * np.hanning(len(yc)), n=n_pad))
        hi = freqs_zp >= 2.0
        f_pk = float(freqs_zp[hi][np.argmax(spec_zp[hi])])
        f_damped_2fL = float(2.0 * np.sqrt(fLc**2 - 0.25**2))
        cov_peaks_mc[label] = {
            "expected_2fL_damped": f_damped_2fL, "observed_peak_zp": f_pk,
            "amp_at_2fL": spectral_amp(t_sub, cov_c, f_damped_2fL, tref + 0.05, tref + 1.8),
        }
    out["shg_cov_two_time_mc"] = cov_peaks_mc

    # --- C6: Sub-threshold SHG pump-field scaling (3w vs 4w) ---
    etas_sc = np.array([0.02, 0.04, 0.08, 0.12])
    dc3, bt3 = [], []
    for et in etas_sc:
        c0e = 4.0 * np.sqrt((TWOPI * fL_19_pg) * (TWOPI * fU_19_pg)) * (TWOPI * gpe_19_pg * et)
        t, EL2, _, ELEU, EL_eq, _ = lyapunov_3wave_rk4(fL_19_pg, fU_19_pg, 0.25, 0.25, 19.2, c0e, 100.0, 0.001, 4000, 1.5, 0.45)
        dc3.append(float(np.max(EL2 - EL_eq)))
        bt3.append(spectral_amp(t, ELEU, 19.2, 0.7, 2.5))
    al_sc = np.array([0.01, 0.02, 0.04, 0.06])
    dc4, bt4 = [], []
    for al in al_sc:
        t, E_p, E_eq = lyapunov_4wave_rk4(1.5, 0.25, 3.0, +al, 100.0, 0.001, 4000, 1.5, 0.45)
        _, E_m, _ = lyapunov_4wave_rk4(1.5, 0.25, 3.0, -al, 100.0, 0.001, 4000, 1.5, 0.45)
        dc4.append(float(np.max(0.5 * (E_p + E_m) - E_eq)))
        bt4.append(spectral_amp(t, 0.5 * (E_p - E_m), 3.0, 0.7, 2.5))
    out["shg_scaling"] = {
        "3w_DC_vs_Ep": float(np.polyfit(np.log(etas_sc), np.log(dc3), 1)[0]),
        "3w_cross_beat_vs_Ep": float(np.polyfit(np.log(etas_sc), np.log(bt3), 1)[0]),
        "4w_DC_vs_Ep": float(2.0 * np.polyfit(np.log(al_sc), np.log(dc4), 1)[0]),
        "4w_beat_vs_Ep": float(2.0 * np.polyfit(np.log(al_sc), np.log(bt4), 1)[0]),
    }

    # --- Save JSON ---
    with open(OUT_DIR / "results_summary.json", "w") as f:
        json.dump(out, f, indent=2)

    # =========================================================================
    # FIGURES
    # =========================================================================

    # --- Fig 1: Three-wave dispersion, cutoff, and 100 K Drude damping ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=160)
    f_phs = np.linspace(14.3, 24.0, 80)
    fL_pg_a, g_pg_a, fL_sc_a, g_sc_a = [], [], [], []
    for fp in f_phs:
        s1 = find_resonant_qx_at_qz(fp, np.pi/D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        fL_pg_a.append(s1[1]); g_pg_a.append(mode_3wave_coupling(s1[0], np.pi/D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])["g_UL_THz_per_eta"])
        s2 = find_resonant_qx_at_qz(fp, np.pi/D, p["f_p1"], 0.9, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        fL_sc_a.append(s2[1] if s2 else np.nan); g_sc_a.append(mode_3wave_coupling(s2[0], np.pi/D, p["f_p1"], 0.9, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])["g_UL_THz_per_eta"] if s2 else np.nan)
    ax1.axvspan(3.0, 14.2, color="#f2dede", alpha=0.5, label=r"3-wave forbidden ($f_{\mathrm{ph}} < f_{p1}$)")
    ax1.axhspan(0.4, 2.5, color="#d9edf7", alpha=0.5, label="Liu et al. THz probe window")
    ax1.plot(f_phs, fL_pg_a, "b-", lw=2.2, label=r"PG ($\omega_{p2}=0$)")
    ax1.plot(f_phs, fL_sc_a, "r--", lw=1.8, label=r"SC ($\omega_{p2}=0.9$ THz)")
    for fp_m, col in [(4.2, "gray"), (10.1, "gray"), (16.4, "green"), (19.2, "purple")]:
        ax1.axvline(fp_m, color=col, ls=":", lw=1.3)
    ax1.set_xlim(3, 24); ax1.set_ylim(0, 9.2)
    ax1.set_xlabel(r"Single-phonon pump frequency $f_{\mathrm{ph}}$ (THz)")
    ax1.set_ylabel(r"Matched lower-JPP frequency $f_L^*(f_{\mathrm{ph}})$ (THz)")
    ax1.set_title("A. Three-Wave Kinematic Cutoff & Matched Frequency")
    ax1.legend(fontsize=8, loc="upper left")

    ax2.plot(f_phs, g_pg_a, "b-", lw=2.2, label=r"$g_{UL}/\eta_0$ (PG, $\omega_{p2}=0$)")
    ax2.plot(f_phs, g_sc_a, "r--", lw=1.8, label=r"$g_{UL}/\eta_0$ (SC, $\omega_{p2}=0.9$ THz)")
    ax2.axhline(0.25, color="k", ls="--", lw=1.1, label=r"Threshold $\sqrt{\gamma_L\gamma_U}=0.25$ THz ($\eta_0=1$)")
    ax2.axhline(0.90, color="orange", ls="-.", lw=1.2, label=r"100 K Drude $\sqrt{\gamma_L\gamma_U}\approx 0.90$ THz ($\Gamma_\parallel=4.5$ THz)")
    ax2.axvline(16.4, color="green", ls=":", lw=1.3); ax2.axvline(19.2, color="purple", ls=":", lw=1.3)
    ax2.set_xlim(14, 24); ax2.set_ylim(0, 1.15)
    ax2.set_xlabel(r"Pump frequency $f_{\mathrm{ph}}$ (THz)")
    ax2.set_ylabel(r"3-wave coupling $g_{UL}/\eta_0$ (THz)")
    ax2.set_title("B. Gain Rate vs Pseudogap Drude Threshold")
    ax2.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig1_3wave_dispersion_damping.png")
    plt.close(fig)

    # --- Fig 2: Symmetry-Consistent Secondary q_z=pi/D -> q_z=0 Reflectivity & sigma_2 ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.4), dpi=160)
    ax1.axvspan(0.4, 2.5, color="#d9edf7", alpha=0.45, label="THz probe window")
    ax1.plot(f_grid, sec_curves["S1_slab1_upper_DC50"][1], "k:", lw=1.6, label=r"S1: Slab-1 $\omega_{p1}^2$ ($-50\%$ DC, $\omega_{p2}=0$)")
    ax1.plot(f_grid, sec_curves["S3b_kerr_19.2_a0.35"][1], "c--", lw=1.6, label=r"S3b: Slab-2 Kerr ($9.40$ THz, $\alpha=0.35$)")
    ax1.plot(f_grid, sec_curves["S3c_mass_16.4_A2.5_g1.2"][1], "g-", lw=1.9, label=r"S3c: Mass-term $2f_L^*(16.4)=4.27$ THz ($A_2=2.5$)")
    ax1.plot(f_grid, sec_curves["S3c_mass_19.2_A5.0_g1.2"][1], "m-", lw=2.0, label=r"S3c: Mass-term $2f_L^*(19.2)=9.40$ THz ($A_2=5.0$)")
    if fdtd_kapitza_curve is not None:
        f_k, dR_k, _ = fdtd_kapitza_curve
        ax1.plot(f_k[::4], dR_k[::4], "ko", ms=3.0, mfc="none", lw=0.9, label=r"1+1D Yee FDTD validation ($9.40$ THz, $A_2=5.0$)")
    ax1.axhline(0, color="gray", lw=0.7)
    ax1.set_xlim(0.4, 5.2); ax1.set_ylim(-0.22, 0.22)
    ax1.set_xlabel("Probe frequency $f$ (THz)")
    ax1.set_ylabel(r"$\Delta R(f) = R_{\mathrm{driven}} - R_{\mathrm{eq}}$")
    ax1.set_title(r"A. Symmetry-Allowed Secondary $q_z=\pi/D \to q_z=0$ $\Delta R(f)$")
    ax1.legend(fontsize=7.2, loc="lower left")

    ax2.plot(f_grid, sig_eq_sc.imag, "k--", lw=1.8, label=r"Equil. SC ($10$ K, $\omega_{p2}=0.9$ THz)")
    ax2.plot(f_grid, sig_eq_pg.imag, "gray", lw=1.4, label=r"Equil. PG ($100$ K, $\omega_{p2}=0$)")
    ax2.plot(f_grid, sec_curves["S1_slab1_upper_DC50"][3], "k:", lw=1.5, label=r"S1: Slab-1 $\omega_{p1}^2$ ($-50\%$ DC)")
    ax2.plot(f_grid, sec_curves["S3a_jacobi_19.2_Phi1.0"][3] - sig_eq_od.imag + sig_eq_pg.imag, "r-.", lw=1.6, label=r"S3a: $\sigma_{2,\mathrm{PG}}+\Delta\sigma_2^{\mathrm{Jacobi}}$ ($\Phi_0=1$, net $<0$)")
    ax2.plot(f_grid, sec_curves["S3b_kerr_19.2_a0.35"][3], "c--", lw=1.7, label=r"S3b: Slab-2 Kerr ($\Delta\sigma_2 \propto +f$, not $1/f$)")
    ax2.plot(f_grid, sec_curves["S3c_mass_16.4_A2.5_g1.2"][3], "g-", lw=1.8, label=r"S3c: Mass-term $4.27$ THz ($2.15$ THz dip)")
    ax2.plot(f_grid, sec_curves["S3c_mass_19.2_A6.22_g2.67"][3], "m-", lw=2.0, label=r"S3c: Mass-term $9.40$ THz ($A_2=6.22, \gamma_2=2.67$)")
    ax2.set_xlim(0.4, 2.8); ax2.set_ylim(-28, 72)
    ax2.set_xlabel("Probe frequency $f$ (THz)")
    ax2.set_ylabel(r"$\sigma_{2,\mathrm{eff}}/\epsilon_0$ (THz)")
    ax2.set_title(r"B. Effective $\sigma_2(f)$: Microscopic Failure vs Kapitza $1/\omega$")
    ax2.legend(fontsize=6.9, loc="upper right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig2_reflectivity_comparison.png")
    plt.close(fig)

    # --- Fig 3: 4-Panel SHG & Covariance Diagnostics (Low Damping vs 100 K Drude) ---
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 8.0), dpi=160)
    ax1, ax2, ax3, ax4 = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]
    m_EL2, se_EL2, m_ELEU, se_ELEU, _, _ = best_mc

    ax1.plot(t_ly, EL2_ly - EL_eq_19, "b-", lw=2.0, label=r"3w (19.2 THz, $\gamma=0.25$): $\Delta\langle E_L^2\rangle$ (no $2f_L^*$)")
    ax1.fill_between(t_sub, m_EL2 - EL_eq_19 - 2*se_EL2, m_EL2 - EL_eq_19 + 2*se_EL2, color="b", alpha=0.22, label=r"3w MC ($N=32000$, $\pm 2\sigma$)")
    ax1.plot(t_ly_19_100, (EL2_19_100 - EL_eq_19_100) * 10.0, "c--", lw=1.9, label=r"3w 100 K Drude ($\gamma_L=3.0$ THz) $\times 10$")
    ax1.plot(t4, EL2_4p - EL_eq4, "r-", lw=1.3, alpha=0.8, label=r"4w (3.0 THz): coherent 3 THz beat")
    ax1.set_xlim(0.4, 3.2); ax1.set_xlabel(r"Delay $\tau$ (ps)"); ax1.set_ylabel(r"Excess $\Delta\langle E_L^2(\tau)\rangle$ (meV)")
    ax1.set_title(r"A. Even-Parity $\Delta\langle E_L^2(\tau)\rangle$: Low Damp vs 100 K Drude")
    ax1.legend(fontsize=7.3, loc="upper right")

    zm = (t_ly >= 1.2) & (t_ly <= 1.8)
    zms = (t_sub >= 1.2) & (t_sub <= 1.8)
    ax2.plot(t_ly[zm], ELEU_ly[zm], "m-", lw=1.8, label=r"3w $\langle E_U E_L\rangle$ ($\gamma=0.25$ THz)")
    ax2.errorbar(t_sub[zms][::2], m_ELEU[zms][::2], yerr=2*se_ELEU[zms][::2], fmt="ko", ms=2.2, lw=0.7, label=r"MC ($N=32000$, $\pm 2\sigma$)")
    ax2.plot(t_ly_19_100[zm], ELEU_19_100[zm], "c-", lw=1.8, label=r"100 K Drude ($\gamma_L=3.0$ THz, $6\times$ smaller)")
    ax2.text(1.22, -10.5, r"3D pair/phonon ratio at 100 K Drude: $\mathcal{R}_{\mathrm{SHG}} \sim 2\times 10^{-6}\text{–}2\times 10^{-3}$", fontsize=7.6, bbox=dict(boxstyle="round,pad=0.25", fc="#fff8dc", ec="orange", alpha=0.9))
    ax2.set_xlim(1.2, 1.8); ax2.set_ylim(-12.5, 12.5)
    ax2.set_xlabel(r"Delay $\tau$ (ps)"); ax2.set_ylabel(r"$\langle E_U(\tau) E_L(\tau)\rangle$ (meV)")
    ax2.set_title(r"B. Cross-Branch Pair $\langle E_U E_L\rangle$ at $f_{\mathrm{ph}}=19.2$ THz")
    ax2.legend(fontsize=7.5, loc="upper right")

    # Panel C: A_g two-time covariance Cov[E_L^2(t_ref), E_L^2(t)] spectrum (2f_L* beat)
    for lbl, name, col, ls in [
        ("16.4_lowdamp",   r"16.4 THz, $\gamma=0.25$ ($2f_L^*=4.24$ THz)", "g-",  "-"),
        ("19.2_lowdamp",   r"19.2 THz, $\gamma=0.25$ ($2f_L^*=9.38$ THz)", "m-",  "-"),
        ("19.2_100KDrude", r"19.2 THz, 100 K Drude (overdamped $\times 10$)", "c--", "--"),
    ]:
        fq, spL, _ = cov_spectra_plot[lbl]
        scale = 10.0 if "100K" in lbl else 1.0
        norm = np.max(cov_spectra_plot["19.2_lowdamp"][1][fq >= 1.5])
        ax3.plot(fq, scale * spL / norm, col, lw=1.8, label=name)
    ax3.set_xlim(1.5, 13.0); ax3.set_ylim(0, 1.15)
    ax3.set_xlabel("Frequency (THz)"); ax3.set_ylabel("Normalized FFT amplitude")
    ax3.set_title(r"C. $A_g$ Single-Shot $\mathrm{Cov}[E_L^2, E_L^2]$: $2f_L^*(f_{\mathrm{ph}})$")
    ax3.legend(fontsize=7.5)

    # Panel D: Heterodyne SHG two-time covariance Cov[(E_U E_L), (E_U E_L)] (f_U* - f_L* beat, phonon-free!)
    for lbl, name, col in [
        ("16.4_SC10K",     f"16.4 THz, SC 10 K ($f_U^*-f_L^*={cov_wick['16.4_SC10K']['Het_diff_peak_THz']:.2f}$ THz)", "g-"),
        ("19.2_SC10K",     f"19.2 THz, SC 10 K ($f_U^*-f_L^*={cov_wick['19.2_SC10K']['Het_diff_peak_THz']:.2f}$ THz)",  "m-"),
        ("19.2_lowdamp",   f"19.2 THz, $\\gamma=0.25$ ({cov_wick['19.2_lowdamp']['Het_diff_peak_THz']:.2f} THz)",        "b--"),
        ("19.2_100KDrude", r"19.2 THz, 100 K Drude ($\times 50$, washed out)", "c:"),
    ]:
        fq, _, spUL = cov_spectra_plot[lbl]
        scale = 50.0 if "100K" in lbl else 1.0
        norm = np.max(cov_spectra_plot["19.2_SC10K"][2][(fq >= 6.0) & (fq <= 15.0)])
        ax4.plot(fq, scale * spUL / norm, col, lw=1.8, label=name)
    ax4.set_xlim(6.0, 21.5); ax4.set_ylim(0, 1.15)
    ax4.set_xlabel("Frequency (THz)"); ax4.set_ylabel("Normalized FFT amplitude")
    ax4.set_title(r"D. Heterodyne SHG $\mathrm{Cov}[E_U E_L, E_U E_L]$: Phonon-Free $f_U^*-f_L^*$")
    ax4.legend(fontsize=7.3, loc="upper left")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig3_shg_diagnostics.png")
    plt.close(fig)

    print(f"Completed revised PC-005241 verification suite in {time.time() - t_start:.1f} s.")
    print(f"  FDTD 4w dx=0.25um max|dR_err| = {fdtd_conv_4w[-1]['max_dR_err']:.2e}")
    print(f"  FDTD Kapitza dx=0.25um max|dR_err| = {fdtd_conv_kapitza[-1]['max_dR_err_0.4_3.0']:.2e}")
    print(f"  S3c 19.2 (g2=2.67, A2=6.22): s2(0.4,1.0,2.0) = {sec_summary['S3c_mass_19.2_A6.22_g2.67']['s2_at_0.4_1.0_2.0']}")
    print(f"  S3a Jacobi 19.2 (Phi0=1.0/3.05): <f*ds2> = {sec_summary['S3a_jacobi_19.2_Phi1.0']['low_f_fsigma2_delta']:+.2f} / {sec_summary['S3a_jacobi_19.2_Phi3.05']['low_f_fsigma2_delta']:+.2f} THz^2")
    print(f"  3D SHG pair/phonon 100K Drude (eta=0.35): 16.4 R_micro={shg_3d_ratios['16.4_100K_Drude_eta0.35']['R_micro_full']:.2e} | 19.2 R_micro={shg_3d_ratios['19.2_100K_Drude_eta0.35']['R_micro_full']:.2e}")


if __name__ == "__main__":
    main()
