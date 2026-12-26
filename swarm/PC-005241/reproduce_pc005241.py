#!/usr/bin/env python3
"""
Self-contained, reproducible numerical & analytical verification suite for PC-005241:
"Mechanism of photoinduced terahertz reflectivity and nonlinear response under
 narrow-band single-phonon pumping in underdoped YBa2Cu3O6+x"

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 submission/PC-005241/reproduce_pc005241.py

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
from scipy.optimize import brentq, root, least_squares
from scipy.linalg import eig, solve
from numba import njit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(__file__).resolve().parent

# Physical constants (units: THz, rad/ps, um, ps, meV)
C0 = 299.792458          # um / ps
TWOPI = 2.0 * np.pi
HBAR_THZ_MEV = 4.135667696
KB_MEV_PER_K = 0.08617333262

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
    "gamma2_PG": 1.2,     # THz, inter-bilayer c-axis damping above Tc (sigma_n/eps0 ~ 24 THz)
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
    # Exact closed-form at qz = pi/D including 1/sqrt((1+beta1)(1+beta2)):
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
    """
    EXACT time-dependent dissipative Drude Floquet stability solver at q_z = pi/D!
    State variables (6 real/complex ODEs):
      Slab 1, 2 electric fields E_1, E_2 (d_t u_a = E_a -> actually slab phase phi_a, E_a, and slab magnetic field b_a):
      Exact Maxwell + time-dependent Drude sheet current:
        (1) Ampere in slab a: d_t E_a + g_a E_a + w_{pa}^2 phi_a = i q_x ct^2 b_a / d_a ...
            In canonically rescaled variables (phi_1/sqrt(d1), E_1/sqrt(d1), phi_2/sqrt(d2), E_2/sqrt(d2), b_1, b_2):
            Let q_a = phi_a / sqrt(d_a), e_a = d_t q_a = E_a * sqrt(d_a), h_a = b_a * sqrt(d_a) * ct / sqrt(beta_a)?
            Even cleaner in the exact 6-state basis (q_1, e_1, q_2, e_2, b_1, b_2) at phi = q_z*D/2 = pi/2:
              At q_z = pi/D:
                j_{x,1} = -(b_1 + i b_2)/mu_0,   j_{x,2} = -(i b_2 - b_1)/mu_0  (since e^{+i pi/2} = +i, e^{-i pi/2} = -i)
              Time-dependent Drude law in layer lambda = 1, 2:
                d_t j_{x,lambda} + G_par * j_{x,lambda} = (2*beta1 / (mu_0 d1)) * (1 +/- eta(t)) * E_{x,lambda}
                ==> E_{x,lambda} = (mu_0 d1 / (2*beta1*(1 +/- eta(t)))) * (d_t + G_par) j_{x,lambda}.
              Faraday across slab 1 (E_{x,2} - E_{x,1} + d1 d_t b_1 = i q_x d1 E_1):
                Note: (1/(1-eta)) (d_t+G) j_2 - (1/(1+eta)) (d_t+G) j_1
                Let J_plus = mu_0 (j_2 - j_1)/2 = b_1,  J_minus = mu_0 (j_2 + j_1)/2 = -i b_2.
                Then:
                  j_2/(1-eta) - j_1/(1+eta) = (2/mu_0) * (1/(1-eta^2)) * [ b_1 - i*eta*b_2 ]
                  i*j_1/(1+eta) - (-i)*j_2/(1-eta) = (2/mu_0) * (1/(1-eta^2)) * [ b_2 + i*eta*b_1 ]  (check: at eta=0, = 2 b_2/mu_0!)
              Wait: verify at G_par = 0!
                (d1/beta1) * (1/(1-eta^2)) * (d_t + G_par) (b_1 - i*eta*b_2) + d1 d_t b_1 = i q_x sqrt(d1) e_1
                Wait: d_t (j_{x,lambda}) acts BEFORE multiplying by 1/(1 +/- eta(t))!
                SO:
                  (1 + beta1 - eta^2 beta1) d_t b_1 - i*eta d_t b_2 + G_par (b_1 - i*eta b_2) = (1 - eta^2) * i q_x (beta1/sqrt(d1)) e_1
                  +i*eta d_t b_1 + (1 + beta2 - eta^2 beta2) d_t b_2 + G_par (b_2 + i*eta b_1) = (1 - eta^2) * i q_x (beta2/sqrt(d2)) e_2
                Divide by (1 - eta^2), define B_1 = sqrt(d1/beta1)*b_1, B_2 = sqrt(d2/beta2)*b_2 (so sqrt(beta1/d1)=sqrt(beta2/d2)!):
                  Let K(t) = D_beta + (1/(1-eta^2)) [[1, -i*eta], [i*eta, 1]]  (EXACT Eq. 5 at phi=pi/2!)
                  Let L_G(t) = (1/(1-eta^2)) [[1, -i*eta], [i*eta, 1]] * G_par!
                Then Faraday's law is EXACTLY:
                  K(t) * d_t B + L_G(t) * B = i q_x D_beta^{1/2} e   ==>  d_t B = K(t)^{-1} [ i q_x D_beta^{1/2} e - L_G(t) B ] !!
                And Ampere's law in slabs 1, 2 is:
                  d_t q = e
                  d_t e = -W^2 q - Gamma_c e + i q_x ct^2 D_beta^{1/2} B !!
      CHECK AT G_par = 0, eta = const:
        d_t B = i q_x K^{-1} D_beta^{1/2} e  ==>  B = i q_x K^{-1} D_beta^{1/2} q
        ==> d_t^2 q = -W^2 q - Gamma_c d_t q - q_x^2 ct^2 D_beta^{1/2} K^{-1} D_beta^{1/2} q  (100% IDENTICAL TO EQ. 4!!)
      CHECK AT eta = 0, G_par > 0, w_{p2} = 0 (slab 2 decouples):
        K_22 = 1 + beta2, L_{G,22} = G_par -> (-i w (1+beta2) + G_par) B_2 = i q_x sqrt(beta2) (-i w q_2)
        (-w^2 - i g2 w) q_2 = i q_x ct^2 sqrt(beta2) B_2
        ==> (1+beta2) w^2 + i (G_par + (1+beta2) g2) w - g2 G_par - beta2 ct^2 q_x^2 = 0 (100% IDENTICAL TO EQ. 7!!)
    This gives the EXACT 6-state time-dependent dissipative Drude Floquet stability matrix!
    """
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

    # State vector z = (q_1, q_2, e_1, e_2, B_1, B_2)^T (6 components): d_t z = A(t) z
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
    # Exclude trivial zero-frequency gauge mode (q_2 = const when w_p2 = 0: |eval| < 1e-9 or purely real near 0)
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
# PART B: Exact Multi-Harmonic Floquet-Fresnel Reflectivity & 1+1D FDTD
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


def floquet_fresnel_bilayer(f_s, f_drive, coupling_type, drive_amp,
                            f_p1, f_p2, gamma1_f, gamma2_f, eps_inf, d1_frac, N_harm=10):
    """
    Exact multi-harmonic Floquet-Fresnel boundary-value solver on w_m = w_s + m * w_drive.
    Coupling types:
      - '4wave_bilayer': exact 2505.03358 modulation w_p1^2(t) = w_p1^2*(1 + 2*drive_amp*cos(w_d t))
      - '4wave_eps2': scalar inter-bilayer modulation eps_eff(w_m) + drive_amp*eps_inf*(delta_{m,n+1}+delta_{m,n-1})
      - '3wave_cross_slab_smooth': smooth microscopic cross-slab coupling D_{1,2} = eps_{1,2} E_{1,2} + 2*drive_amp*eps_inf*cos(w_ph t) E_{2,1}
        (zero frequency discontinuities; naturally suppresses L<->L via E_1/E_2 ~ -w^2/w_p1^2 while strongly coupling L<->U!)
      - '3wave_scalar_broken_sym': unrestricted scalar delta_eps(t) = 2*drive_amp*eps_inf*cos(w_ph t)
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

    if coupling_type == "4wave_bilayer":
        L1 = np.diag(-w_m**2 - 1j * g1 * w_m + w1_2).astype(complex)
        L2 = np.diag(-w_m**2 - 1j * g2 * w_m + w2_2).astype(complex)
        for i in range(M - 1):
            L1[i, i + 1] += drive_amp * w1_2
            L1[i + 1, i] += drive_amp * w1_2
        M_eff = np.linalg.inv(d1_frac * np.linalg.inv(L1) + d2_frac * np.linalg.inv(L2))
        K2_mat = -(1.0 / ct2) * M_eff
    elif coupling_type in ("3wave_scalar_broken_sym", "4wave_eps2"):
        eps_diag = eps_bilayer_eff(w_m, f_p1, f_p2, gamma1_f, gamma2_f, eps_inf, d1_frac)
        E_mat = np.diag(eps_diag).astype(complex)
        for i in range(M - 1):
            E_mat[i, i + 1] += drive_amp * eps_inf
            E_mat[i + 1, i] += drive_amp * eps_inf
        K2_mat = np.diag((w_m**2) / (C0**2)) @ E_mat
    elif coupling_type == "3wave_cross_slab_smooth":
        # Smooth microscopic cross-slab coupling: D = E1*e1 + C*e2 = E2*e2 + C*e1
        # => (E1 - C)*e1 = (E2 - C)*e2 = F
        # => D = (I + C*[(E1-C)^{-1} + (E2-C)^{-1}]) F,  E_bar = (d1*(E1-C)^{-1} + d2*(E2-C)^{-1}) F
        # => E_eff_mat = (I + C*[(E1-C)^{-1} + (E2-C)^{-1}]) @ inv(d1*(E1-C)^{-1} + d2*(E2-C)^{-1})
        E1_mat = np.diag(slab_eps(w_m, f_p1, gamma1_f, eps_inf)).astype(complex)
        E2_mat = np.diag(slab_eps(w_m, f_p2, gamma2_f, eps_inf)).astype(complex)
        C_mat = np.zeros((M, M), dtype=complex)
        for i in range(M - 1):
            C_mat[i, i + 1] = drive_amp * eps_inf
            C_mat[i + 1, i] = drive_amp * eps_inf
        inv1 = np.linalg.inv(E1_mat - C_mat)
        inv2 = np.linalg.inv(E2_mat - C_mat)
        E_eff_mat = (np.eye(M, dtype=complex) + C_mat @ (inv1 + inv2)) @ np.linalg.inv(d1_frac * inv1 + d2_frac * inv2)
        K2_mat = np.diag((w_m**2) / (C0**2)) @ E_eff_mat
    else:
        raise ValueError(coupling_type)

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


def fdtd_1d_bilayer(f_drive, drive_amp, f_p1, f_p2, gamma1_f, gamma2_f, eps_inf, d1_frac,
                    pulse_sigma_ps=None, dx_um=0.5, dt_ps=0.001, T_total_ps=16.0,
                    L_vac_um=120.0, L_mat_um=320.0, mod_mode="cos_4w"):
    """Independent 1+1D Yee-leapfrog FDTD solver for vacuum | driven bilayer YBCO interface."""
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
                else:
                    qv = env * np.cos(w_d * (t_n - t_hit))
                    mod = 1.0 + 2.0 * amp * qv * qv
                J1[sl] += dt_ps * eps_inf * (w1_2 * mod) * E1[sl]
                J2[sl] += dt_ps * eps_inf * w2_2 * E2[sl]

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
# PART C: Exact Analytical Bogoliubov-Langevin, Lyapunov ODE & Stochastic SHG
# =============================================================================

def thermal_energy_meV(f_THz, T_K):
    hf = HBAR_THZ_MEV * f_THz
    if T_K <= 1e-6:
        return 0.5 * hf
    x = hf / (KB_MEV_PER_K * T_K)
    return 0.5 * hf if x > 500.0 else hf * (1.0 / np.expm1(x) + 0.5)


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


def main():
    t_start = time.time()
    p = PARAMS
    D = p["d1_um"] + p["d2_um"]
    d1_frac = p["d1_um"] / D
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

    # --- A2: Mirror-parity selection rule, 2D contour check, & penetration-depth qz=1/delta bound ---
    parity_check = {}
    for qz_frac in [0.0, 0.25, 0.5, 0.75, 1.0]:
        parity_check[f"{qz_frac:.2f}"] = mode_3wave_coupling(20.0, qz_frac * np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
    out["mirror_parity_check"] = parity_check

    # 2D contour along f_U + f_L = f_ph (including qz = 1/delta = 1/0.7 um^-1 and qz = 0.02*pi/D..pi/D)
    qz_delta = 1.0 / 0.7  # um^-1 (pump penetration depth 0.7 um at 19.2 THz)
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

    # --- A3: Pump-frequency scan (3 - 24 THz) & f_p1 sensitivity scan ---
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

    # Exact dissipative Drude Floquet stability check at 100 K (g1=0.5, g2=1.5, Gp=4.5 THz) across eta0 <= 0.95
    drude_floquet_exact = {}
    for f_ph in [16.4, 19.2]:
        qx_s, _, _ = find_resonant_qx_at_qz(f_ph, np.pi / D, p["f_p1"], 0.0, p["eps_inf"], p["d1_um"], p["d2_um"], p["beta1"])
        rows = []
        for et in [0.0, 0.50, 0.80, 0.95]:
            mu_re, mu_f = floquet_dissipative_drude_stability_at_pi(qx_s, f_ph, et, 0.5, 1.5, 4.5, p, f_p2=0.0, N_harm=3)
            rows.append({"eta0": et, "max_Re_mu_ps_inv": mu_re, "freq_THz": mu_f})
        drude_floquet_exact[str(f_ph)] = rows
    out["drude_floquet_exact_100K"] = drude_floquet_exact

    # --- A5: Multi-harmonic Floquet stability convergence (N_harm = 1..6) + RWA comparison ---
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

    # --- B1: Multi-harmonic Floquet-Fresnel convergence (up to N_harm = 14!) ---
    g1p, g2p = p["gamma1_PG"], p["gamma2_PG"]
    conv_4w = []
    prev = None
    for Nh in [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14]:
        r_s, R_s = floquet_fresnel_bilayer(1.5, 3.0, "4wave_bilayer", 0.35, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=Nh)
        conv_4w.append({"N_harm": Nh, "R": float(R_s), "dr": None if prev is None else float(abs(r_s - prev))})
        prev = r_s
    conv_3w_smooth = []
    prev = None
    for Nh in [1, 2, 3, 4, 5, 6]:
        r_s, R_s = floquet_fresnel_bilayer(4.698, 19.2, "3wave_cross_slab_smooth", 0.06, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=Nh)
        conv_3w_smooth.append({"N_harm": Nh, "R": float(R_s), "dr": None if prev is None else float(abs(r_s - prev))})
        prev = r_s
    conv_3w_sc = []
    prev = None
    for Nh in [1, 2, 3, 4, 5, 6]:
        r_s, R_s = floquet_fresnel_bilayer(4.698, 19.2, "3wave_scalar_broken_sym", 0.15, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=Nh)
        conv_3w_sc.append({"N_harm": Nh, "R": float(R_s), "dr": None if prev is None else float(abs(r_s - prev))})
        prev = r_s
    out["floquet_fresnel_conv"] = {
        "4wave_bilayer_3THz": conv_4w,
        "3wave_cross_slab_smooth_19.2THz": conv_3w_smooth,
        "3wave_scalar_19.2THz": conv_3w_sc,
    }

    # --- B2: Phase-averaged CW FDTD vs exact multi-harmonic Floquet-Fresnel + finite-pulse Q^2 FDTD ---
    fdtd_conv = []
    for dx, dt in [(2.0, 0.004), (1.0, 0.002), (0.5, 0.001), (0.25, 0.0005)]:
        f_td, r_eq_td, r_p = fdtd_1d_bilayer(9.396, +0.10, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, None, dx, dt)
        _, _, r_m = fdtd_1d_bilayer(9.396, -0.10, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, None, dx, dt)
        r_diag = 0.5 * (r_p + r_m)
        sel = (f_td >= 0.6) & (f_td <= 5.0)
        f_sub = f_td[sel]
        _, R_eq_ex, _, _ = fresnel_eq_reflectivity(f_sub, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac)
        R_fl = np.array([floquet_fresnel_bilayer(fv, 9.396, "4wave_bilayer", 0.10, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=10)[1] for fv in f_sub])
        R_td = np.abs(r_diag[sel])**2
        R_eq_t = np.abs(r_eq_td[sel])**2
        i_pk = int(np.argmax(np.abs(R_fl - R_eq_ex)))
        fdtd_conv.append({
            "dx_um": dx, "dt_ps": dt,
            "max_R_eq_err": float(np.max(np.abs(R_eq_t - R_eq_ex))),
            "max_R_diag_err": float(np.max(np.abs(R_td - R_fl))),
            "max_dR_err": float(np.max(np.abs((R_td - R_eq_t) - (R_fl - R_eq_ex)))),
            "peak_f_THz": float(f_sub[i_pk]),
            "peak_dR_fdtd": float(R_td[i_pk] - R_eq_t[i_pk]),
            "peak_dR_floquet": float(R_fl[i_pk] - R_eq_ex[i_pk]),
        })
    out["fdtd_phase_avg_conv"] = fdtd_conv

    # Finite-pulse narrow-band Q^2(t) FDTD test (Delta_nu = 1.0 THz -> sigma_t = 0.375 ps)
    fdtd_q2_pulse = {}
    for fp_q2 in [16.4, 19.2]:
        f_fp, r_eq_fp, r_dr_fp = fdtd_1d_bilayer(
            fp_q2, 0.35, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac,
            pulse_sigma_ps=0.375, dx_um=0.5, dt_ps=0.001, T_total_ps=16.0, mod_mode="Q2_single_phonon"
        )
        dR_fp = np.abs(r_dr_fp)**2 - np.abs(r_eq_fp)**2
        _, _, s2_eq_fp = invert_reflectivity_to_sigma(f_fp, r_eq_fp, p["eps_inf"])
        _, _, s2_dr_fp = invert_reflectivity_to_sigma(f_fp, r_dr_fp, p["eps_inf"])
        win = (f_fp >= 0.4) & (f_fp <= 2.5)
        fdtd_q2_pulse[str(fp_q2)] = {
            "max_abs_dR_window": float(np.max(np.abs(dR_fp[win]))),
            "f_peak_window": float(f_fp[win][np.argmax(np.abs(dR_fp[win]))]),
            "max_abs_dsigma2_window": float(np.max(np.abs(s2_dr_fp[win] - s2_eq_fp[win]))),
        }
    out["fdtd_q2_single_phonon_pulse"] = fdtd_q2_pulse

    # --- B3: Converged (N_harm=10) mechanism reflectivity comparison, baselines, Regime-II fits, & pump scaling ---
    f_grid = np.linspace(0.4, 5.5, 103)
    r_eq_pg, R_eq_pg, _, sig_eq_pg = fresnel_eq_reflectivity(f_grid, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac)
    r_eq_sc, R_eq_sc, _, sig_eq_sc = fresnel_eq_reflectivity(f_grid, p["f_p1"], 0.9, 0.1, 0.15, p["eps_inf"], d1_frac)
    low_m = (f_grid >= 0.4) & (f_grid <= 1.0)
    win_m = (f_grid >= 0.4) & (f_grid <= 2.5)
    out["equilibrium_baselines"] = {
        "PG_100K_fsigma2_0.4_1.0": float(np.mean(f_grid[low_m] * sig_eq_pg.imag[low_m])),
        "SC_10K_fsigma2_0.4_1.0": float(np.mean(f_grid[low_m] * sig_eq_sc.imag[low_m])),
    }

    mech_summary = {}
    mech_curves = {}
    for name, ctype, fd, amp, nh in [
        ("M4_4wave_eps2_3THz",       "4wave_eps2",              3.0,   0.15, 10),
        ("M4_4wave_bilayer_3THz",    "4wave_bilayer",           3.0,   0.35, 10),
        ("M1a_3w_cross_4.2THz",      "3wave_cross_slab_smooth", 4.2,   0.06,  6),
        ("M1a_3w_cross_10.1THz",     "3wave_cross_slab_smooth", 10.1,  0.06,  6),
        ("M1a_3w_cross_16.4THz",     "3wave_cross_slab_smooth", 16.4,  0.06,  6),
        ("M1a_3w_cross_19.2THz",     "3wave_cross_slab_smooth", 19.2,  0.06,  6),
        ("M1b_3w_scalar_4.2THz",     "3wave_scalar_broken_sym", 4.2,   0.15,  6),
        ("M1b_3w_scalar_16.4THz",    "3wave_scalar_broken_sym", 16.4,  0.15,  6),
        ("M1b_3w_scalar_19.2THz",    "3wave_scalar_broken_sym", 19.2,  0.15,  6),
        ("M2_cascaded_16.4THz",      "4wave_eps2",              4.274, 0.15, 10),
        ("M2_cascaded_19.2THz",      "4wave_eps2",              9.396, 0.15, 10),
    ]:
        r_arr = np.array([floquet_fresnel_bilayer(fv, fd, ctype, amp, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=nh)[0] for fv in f_grid])
        R_arr = np.abs(r_arr)**2
        _, s1, s2 = invert_reflectivity_to_sigma(f_grid, r_arr, p["eps_inf"])
        dR = R_arr - R_eq_pg
        mech_curves[name] = (R_arr, dR, s2)
        mech_summary[name] = {
            "N_harm": nh,
            "f_peak_global": float(f_grid[np.argmax(np.abs(dR))]),
            "max_abs_dR_global": float(np.max(np.abs(dR))),
            "f_peak_window": float(f_grid[win_m][np.argmax(np.abs(dR[win_m]))]),
            "max_abs_dR_window": float(np.max(np.abs(dR[win_m]))),
            "low_f_fsigma2_delta": float(np.mean(f_grid[low_m] * (s2[low_m] - sig_eq_pg.imag[low_m]))),
        }
    out["mech_reflectivity"] = mech_summary

    # Regime II universal lineshape benchmark (2505.03358 Eq. 14)
    r2_fits = {}
    for label, ctype, fd, amp, nh, f_res_init, f_lo, f_hi in [
        ("M4_4wave_eps2_3THz", "4wave_eps2", 3.0, 0.15, 10, 1.50, 0.6, 2.5),
        ("M1a_3w_cross_16.4THz", "3wave_cross_slab_smooth", 16.4, 0.06, 6, 2.06, 1.0, 3.2),
        ("M1a_3w_cross_19.2THz", "3wave_cross_slab_smooth", 19.2, 0.06, 6, 4.71, 3.2, 5.8),
    ]:
        fs = np.linspace(f_lo, f_hi, 81)
        _, Req, _, _ = fresnel_eq_reflectivity(fs, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac)
        Rdr = np.array([floquet_fresnel_bilayer(fv, fd, ctype, amp, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=nh)[1] for fv in fs])
        dR = Rdr - Req
        sol = least_squares(lambda x: np.real((x[0] + 1j * x[1]) / (fs - x[2] + 1j * abs(x[3]))) - dR, [0.01, 0.01, f_res_init, 0.5])
        C_re, C_im, f0, gam = sol.x
        model = np.real((C_re + 1j * C_im) / (fs - f0 + 1j * abs(gam)))
        r2 = 1.0 - np.sum((dR - model)**2) / np.sum((dR - np.mean(dR))**2)
        r2_fits[label] = {
            "f0_THz": float(f0), "gamma_eff_THz": float(abs(gam)),
            "C_abs": float(np.hypot(C_re, C_im)), "theta_deg": float(np.degrees(np.arctan2(C_im, C_re))),
            "R2": float(r2),
        }
    out["regime_II_fits"] = r2_fits

    # Pump scaling of reflectivity (converged N_harm=10 for 4w, N_harm=6 for smooth 3w)
    amps_sc = np.array([0.005, 0.01, 0.02, 0.04])
    refl_scaling = {}
    for tag, ctype, fd, f_pr, mult, nh in [
        ("3w_cross_16.4", "3wave_cross_slab_smooth", 16.4, 2.137, 1, 6),
        ("3w_cross_19.2", "3wave_cross_slab_smooth", 19.2, 4.698, 1, 6),
        ("4w_eps2_3.0", "4wave_eps2", 3.0, 1.500, 2, 10),
        ("4w_bilayer_3.0", "4wave_bilayer", 3.0, 1.500, 2, 10),
    ]:
        _, Req0, _, seq0 = fresnel_eq_reflectivity(np.array([f_pr]), p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac)
        dRs, ds2s = [], []
        for a in amps_sc:
            rs, Rs = floquet_fresnel_bilayer(f_pr, fd, ctype, a, p["f_p1"], 0.0, g1p, g2p, p["eps_inf"], d1_frac, N_harm=nh)
            _, _, s2d = invert_reflectivity_to_sigma(np.array([f_pr]), np.array([rs]), p["eps_inf"])
            dRs.append(abs(Rs - Req0[0])); ds2s.append(abs(s2d[0] - seq0.imag[0]))
        refl_scaling[tag] = {
            "slope_dR_vs_Ep": float(mult * np.polyfit(np.log(amps_sc), np.log(dRs), 1)[0]),
            "slope_ds2_vs_Ep": float(mult * np.polyfit(np.log(amps_sc), np.log(ds2s), 1)[0]),
        }
    out["reflectivity_scaling"] = refl_scaling

    # --- C1: Dynamically retrieve exact PG & SC resonant parameters for SHG ---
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

    # Two-time covariance peaks at 16.4 and 19.2 THz
    cov_peaks = {}
    for label, fLc, fUc, gpec, fphc, etac in [
        ("PG_16.4THz", fL_16_pg, fU_16_pg, gpe_16_pg, 16.4, 0.50),
        ("PG_19.2THz", fL_19_pg, fU_19_pg, gpe_19_pg, 19.2, 0.35),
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
        cov_peaks[label] = {
            "expected_2fL_damped": f_damped_2fL, "observed_peak_zp": f_pk,
            "amp_at_2fL": spectral_amp(t_sub, cov_c, f_damped_2fL, tref + 0.05, tref + 1.8),
        }
    out["shg_cov_two_time"] = cov_peaks

    # --- C3: Complete SHG diagnostic table & pump-field scaling ---
    shg_diag = {}
    for name, fLc, fUc, gpec, fphc, TK, gLc, gUc, etac in [
        ("PG_16.4THz", fL_16_pg, fU_16_pg, gpe_16_pg, 16.4, 100.0, 0.25, 0.25, 0.50),
        ("PG_19.2THz", fL_19_pg, fU_19_pg, gpe_19_pg, 19.2, 100.0, 0.25, 0.25, 0.35),
        ("SC_16.4THz", fL_16_sc, fU_16_sc, gpe_16_sc, 16.4,  10.0, 0.10, 0.10, 0.50),
        ("SC_19.2THz", fL_19_sc, fU_19_sc, gpe_19_sc, 19.2,  10.0, 0.10, 0.10, 0.20),
    ]:
        c0c = 4.0 * np.sqrt((TWOPI * fLc) * (TWOPI * fUc)) * (TWOPI * gpec * etac)
        t, EL2, EU2, ELEU, EL_eq, EU_eq = lyapunov_3wave_rk4(fLc, fUc, gLc, gUc, fphc, c0c, TK, 0.001, 4000, 1.5, 0.45)
        pk_dc = float(np.max(EL2 - EL_eq))
        a_2fL = spectral_amp(t, EL2, 2.0 * fLc, 0.7, 2.5)
        a_2fph = spectral_amp(t, EL2, 2.0 * fphc, 0.7, 2.5)
        a_fph = spectral_amp(t, ELEU, fphc, 0.7, 2.5)
        shg_diag[name] = {
            "f_L": fLc, "f_U": fUc, "f_ph": fphc, "T_K": TK, "g_over_gcrit": float(gpec * etac / np.sqrt(gLc * gUc)),
            "peak_dEL2_DC": pk_dc, "amp_EL2_2fL": a_2fL, "ratio_2fL_to_DC": a_2fL / pk_dc,
            "amp_EL2_2fph_nonRWA": a_2fph, "ratio_2fph_to_DC": a_2fph / pk_dc,
            "amp_ELEU_fph": a_fph, "ratio_fph_to_DC": a_fph / pk_dc,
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
    json_path = OUT_DIR / "results_summary.json"
    with open(json_path, "w") as f:
        json.dump(out, f, indent=2)

    # --- Figures ---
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
    ax2.axhline(0.90, color="orange", ls="-.", lw=1.2, label=r"100 K Drude $\sqrt{\gamma_L\gamma_U}=0.90$ THz ($\Gamma_\parallel=4.5$ THz)")
    ax2.axvline(16.4, color="green", ls=":", lw=1.3); ax2.axvline(19.2, color="purple", ls=":", lw=1.3)
    ax2.set_xlim(14, 24); ax2.set_ylim(0, 1.15)
    ax2.set_xlabel(r"Pump frequency $f_{\mathrm{ph}}$ (THz)")
    ax2.set_ylabel(r"3-wave coupling $g_{UL}/\eta_0$ (THz)")
    ax2.set_title("B. Gain Rate vs Pseudogap Drude Threshold")
    ax2.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig1_3wave_dispersion_damping.png")
    plt.close(fig)

    # Fig 2: Smooth cross-slab 3-wave vs broken-sym scalar vs 4-wave (converged N_harm=10/6)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=160)
    ax1.axvspan(0.4, 2.5, color="#d9edf7", alpha=0.45, label="THz probe window")
    for name, lbl, ls in [
        ("M4_4wave_eps2_3THz", r"4-wave ($\Omega_d=3.0$ THz)", "k-"),
        ("M1a_3w_cross_16.4THz", r"Smooth cross-slab 3w (16.4 THz)", "g-"),
        ("M1a_3w_cross_19.2THz", r"Smooth cross-slab 3w (19.2 THz)", "m-"),
        ("M1a_3w_cross_4.2THz", r"Smooth cross-slab 3w (4.2 THz)", "c--"),
        ("M1b_3w_scalar_4.2THz", r"Broken-sym scalar (4.2 THz)", "r:"),
    ]:
        ax1.plot(f_grid, mech_curves[name][1], ls, lw=1.8, label=lbl)
    ax1.axhline(0, color="gray", lw=0.7)
    ax1.set_xlabel("Probe frequency $f$ (THz)"); ax1.set_ylabel(r"$\Delta R(f) = R_{\mathrm{driven}} - R_{\mathrm{eq}}$")
    ax1.set_title("A. Multi-Harmonic Floquet-Fresnel $\\Delta R(f)$")
    ax1.legend(fontsize=7.5)

    ax2.plot(f_grid, sig_eq_sc.imag, "k--", lw=1.6, label=r"Equil. SC ($T=10$ K, $\omega_{p2}=0.9$ THz)")
    ax2.plot(f_grid, sig_eq_pg.imag, "gray", lw=1.5, label=r"Equil. PG ($T=100$ K, $\omega_{p2}=0$)")
    ax2.plot(f_grid, mech_curves["M1a_3w_cross_16.4THz"][2], "g-", lw=1.8, label="Smooth cross-slab 3w (16.4 THz)")
    ax2.plot(f_grid, mech_curves["M1a_3w_cross_19.2THz"][2], "m-", lw=1.8, label="Smooth cross-slab 3w (19.2 THz)")
    ax2.set_xlim(0.4, 3.0); ax2.set_ylim(-12, 42)
    ax2.set_xlabel("Probe frequency $f$ (THz)"); ax2.set_ylabel(r"$\sigma_{2,\mathrm{eff}}/\epsilon_0$ (THz)")
    ax2.set_title("B. Inverted Effective Inductive Conductivity")
    ax2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig2_reflectivity_comparison.png")
    plt.close(fig)

    # Fig 3: SHG Time-Domain Diagnostics
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=160)
    m_EL2, se_EL2, m_ELEU, se_ELEU, cov_EL2, i_ref = best_mc
    ax1.plot(t_ly, EL2_ly - EL_eq_19, "b-", lw=2.0, label=r"3w (19.2 THz): $\Delta\langle E_L^2\rangle$ (DC + 2% non-RWA $2f_{\mathrm{ph}}$)")
    ax1.fill_between(t_sub, m_EL2 - EL_eq_19 - 2*se_EL2, m_EL2 - EL_eq_19 + 2*se_EL2, color="b", alpha=0.25, label=r"3w MC ($N=32000$, $\pm 2\sigma$)")
    ax1.plot(t4, EL2_4p - EL_eq4, "r-", lw=1.4, alpha=0.85, label=r"4w (3.0 THz): $\Delta\langle E_L^2\rangle$ (coherent 3 THz beat!)")
    ax1.set_xlim(0.4, 3.2); ax1.set_xlabel("Pump-probe delay $\\tau$ (ps)"); ax1.set_ylabel(r"Excess $\Delta\langle E_L^2(\tau)\rangle$ (meV)")
    ax1.set_title("A. Even-Parity Lower-JPP Pair $\\Delta\\langle E_L^2(\\tau)\\rangle$: 3w vs 4w")
    ax1.legend(fontsize=7.5)

    zm = (t_ly >= 1.2) & (t_ly <= 1.8)
    zms = (t_sub >= 1.2) & (t_sub <= 1.8)
    ax2.plot(t_ly[zm], ELEU_ly[zm], "m-", lw=1.8, label=r"3w $B_{1u}$ pair $\langle E_U E_L\rangle$ (Lyapunov, 19.2 THz)")
    ax2.errorbar(t_sub[zms][::2], m_ELEU[zms][::2], yerr=2*se_ELEU[zms][::2], fmt="ko", ms=2.5, lw=0.8, label=r"MC ($N=32000$, $\pm 2\sigma$)")
    ax2.set_xlabel("Delay $\\tau$ (ps)"); ax2.set_ylabel(r"$\langle E_U(\tau) E_L(\tau)\rangle$ (meV)")
    ax2.set_title("B. Specular Heterodyne SHG Beat $\\langle E_U E_L\\rangle$ at $f_{\\mathrm{ph}}$")
    ax2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig3_shg_diagnostics.png")
    plt.close(fig)

    print(f"Completed full PC-005241 verification suite in {time.time() - t_start:.1f} s.")
    print("Key updated verification outputs:")
    print(f"  Exact Eq.(6) check at 16.4 THz PG: num={gpe_16_pg:.10f} vs exact_formula={contour_check['16.4'][-1]['g_exact_pi_formula']:.10f}")
    print(f"  Penetration-depth qz=1/delta: 16.4 -> {contour_check['16.4'][0]['g_UL_THz_per_eta']:.3e} THz | 19.2 -> {contour_check['19.2'][0]['g_UL_THz_per_eta']:.3e} THz")
    print(f"  Exact 100K dissipative Drude max_Re_mu (eta0=0.95): 16.4 -> {drude_floquet_exact['16.4'][-1]['max_Re_mu_ps_inv']:.4f} ps^-1 | 19.2 -> {drude_floquet_exact['19.2'][-1]['max_Re_mu_ps_inv']:.4f} ps^-1")
    print(f"  Converged N=10 M4_4wave_bilayer_3THz: max|dR|={mech_summary['M4_4wave_bilayer_3THz']['max_abs_dR_global']:.5f}, <f*ds2>={mech_summary['M4_4wave_bilayer_3THz']['low_f_fsigma2_delta']:+.4f}")
    print(f"  Smooth cross-slab 3w: 4.2->{mech_summary['M1a_3w_cross_4.2THz']['max_abs_dR_window']:.5f} | 10.1->{mech_summary['M1a_3w_cross_10.1THz']['max_abs_dR_window']:.5f} (<f*ds2>={mech_summary['M1a_3w_cross_10.1THz']['low_f_fsigma2_delta']:+.4f}) | 16.4->{mech_summary['M1a_3w_cross_16.4THz']['max_abs_dR_global']:.5f}@{mech_summary['M1a_3w_cross_16.4THz']['f_peak_global']:.2f} | 19.2->{mech_summary['M1a_3w_cross_19.2THz']['max_abs_dR_global']:.5f}@{mech_summary['M1a_3w_cross_19.2THz']['f_peak_global']:.2f}")
    print(f"  N=14 4wave_bilayer |dr|={conv_4w[-1]['dr']:.2e}, smooth 3w N=6 |dr|={conv_3w_smooth[-1]['dr']:.2e}")
    print(f"  FDTD Q^2 single-phonon pulse [0.4,2.5]: 16.4->{fdtd_q2_pulse['16.4']['max_abs_dR_window']:.5f} | 19.2->{fdtd_q2_pulse['19.2']['max_abs_dR_window']:.5f}")
    print(f"  Regime II fits: {r2_fits}")
    print(f"  SHG CW 2fL amp at det=0: {cw_check[2]['amp_EL2_2fL_cw']:.2e} meV")


if __name__ == "__main__":
    main()
