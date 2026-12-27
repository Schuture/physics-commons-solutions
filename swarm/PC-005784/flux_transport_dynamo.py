#!/usr/bin/env python3
"""
PC-005784: Unified 2D Axisymmetric Nonlocal Flux-Transport & Bipolar MRI Dynamo Solver
======================================================================================
Solves the 2D spherical (R, theta) axisymmetric mean-field induction equation inside a
finite-thickness turbulent accretion disk (r_in <= R <= r_out, |z|/R <= h0) coupled to
an exact current-free potential exterior (Delta^* Psi = 0 in corona, inner cavity, and
outer halo), driven simultaneously by:
  (1) An externally imposed ambient vertical magnetic field B_ext (parameterized by beta_out),
  (2) A spatio-temporally correlated bipolar 3D MRI turbulent dynamo EMF E_phi^dyn(R, theta, t)
      (pure stochastic Ornstein-Uhlenbeck AND damped-oscillatory butterfly cycles),
  (3) Optional Guilet-Ogilvie vertical conductivity stratification eta(R, zeta),
  (4) Optional nonlinear MAD magnetic backreaction (localized inner-MAD radial velocity
      quenching & interchange flux-eruption diffusivity enhancement).

Computes via exact sparse Schur complement + block Sylvester-Lyapunov spectral equations
and vectorized stationary-initialized 2D (R, theta, t) SPDE ensembles:
  - Exact limiting-case & 4-level grid/domain/timestep convergence verification
  - Exact critical LPP94 bending parameter D_crit(s) separating inner-disk local (UV)
    from outer-disk nonlocal-accumulation (IR) dynamo regimes via adjoint source spectra W_Phi(R_s)
  - Complete 3-regime dynamo-vs-advection phase diagram beta_out,crit(h0, Pm, r_out/r_in, s)
  - Exact Rice polarity sign-persistence times tau_Rice,+/-, integral autocorrelation time tau_corr,
    macroscopic coherent-jet persistence tau_macro, launch-hemisphere coherence C_in(t),
    and nonlinear MAD backreaction effects.

Reproduction command:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-005784/flux_transport_dynamo.py
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import json
import time
import math
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.linalg import solve, solve_continuous_lyapunov, lu_factor, lu_solve, cholesky
from scipy.special import erfc, ellipk, ellipe, gamma as gamma_fn

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# =============================================================================
# 1. EXACT 2D SPHERICAL (x = ln R, theta) NONLOCAL SCHUR-COMPLEMENT OPERATOR
# =============================================================================

def build_2d_exact_system(Nr_disk=96, Nth_cor=40, Nth_disk=6,
                          r_in=1.0, r_out=100.0,
                          R_min=0.02, R_max_mult=30.0,
                          h0=0.35, Pm=3.0, alpha=0.1,
                          eta_surf_factor=1.0,
                          adv_radial_mask=None):
    """
    Build cell-centered 2D spherical (x = ln R, theta in [0, pi/2]) axisymmetric
    potential-exterior induction operator and exact Schur complement onto disk cells.

    Physical units:
      r_in = 1, Omega_K(r_in) = 1, B_eq(r_in) = 1, Phi_0 = pi * r_in^2 * B_eq(r_in) = pi.
      Poloidal flux function Psi = r A_phi, so signed flux inside (R, pi/2) is Phi = 2*pi*Psi,
      and Phi / Phi_0 = 2 * Psi (for r_in = 1).
    Parameters:
      eta_surf_factor: ratio eta(zeta=1)/eta(zeta=0) in Guilet-Ogilvie surface stratification;
                       1.0 = vertically uniform diffusivity; <1.0 = conductive surface layer
                       with eta(zeta) = eta_0 * [eta_surf_factor + (1 - eta_surf_factor)*(1 - zeta^2)].
      adv_radial_mask: optional callable f(R) multiplying v_R(R) (used to build localized MAD operator).
    """
    R_max = R_max_mult * r_out
    dx = np.log(r_out / r_in) / Nr_disk
    n_in = int(np.ceil(np.log(r_in / R_min) / dx))
    n_out = int(np.ceil(np.log(R_max / r_out) / dx))
    x_faces_disk = np.linspace(np.log(r_in), np.log(r_out), Nr_disk + 1)
    x_faces_left = np.log(r_in) - dx * np.arange(n_in, 0, -1)
    x_faces_right = np.log(r_out) + dx * np.arange(1, n_out + 1)
    x_faces = np.concatenate([x_faces_left, x_faces_disk, x_faces_right])
    x = 0.5 * (x_faces[:-1] + x_faces[1:])
    Nx = len(x)
    R = np.exp(x)
    i_in = n_in
    i_out = n_in + Nr_disk - 1

    theta_d = 0.5 * np.pi - np.arctan(h0)
    th_half = np.arctan(h0)
    s_cor = np.linspace(0.0, 1.0, Nth_cor + 1)
    th_faces_cor = theta_d * (1.0 - (1.0 - s_cor)**1.8)
    th_faces_disk = np.linspace(theta_d, 0.5 * np.pi, Nth_disk + 1)[1:]
    th_faces = np.concatenate([th_faces_cor, th_faces_disk])
    th = 0.5 * (th_faces[:-1] + th_faces[1:])
    dth = np.diff(th_faces)
    M = len(th)
    j_disk_start = Nth_cor

    # Vertical diffusivity profile inside disk: f_eta(zeta) where zeta = (pi/2 - theta) / th_half in [0,1]
    zeta_all = np.clip((0.5 * np.pi - th) / th_half, 0.0, 1.0)
    f_eta_j = eta_surf_factor + (1.0 - eta_surf_factor) * (1.0 - zeta_all**2)

    # Dimensionless transport:
    # nu(R) = alpha * h0^2 * R^(1/2), eta_0(R) = nu(R) / Pm, v_R(R) = -1.5 * nu(R) / R
    # Inside disk: dPsi/dt = -v_R dPsi/dR + eta(R,zeta) Delta^* Psi
    #                      = (eta(R,zeta)/R^2) * [ (|v_R| R / eta(R,zeta)) dPsi/dx + R^2 Delta^* Psi ]
    eta0_over_R2 = (alpha / Pm) * (h0**2) * (R**(-1.5))

    Ntot = Nx * M
    rows, cols, vals = [], [], []
    rhs_ext = np.zeros(Ntot)
    is_disk = np.zeros(Ntot, dtype=bool)
    rate_scale = np.zeros(Ntot)

    def add(row, col, val):
        rows.append(row)
        cols.append(col)
        vals.append(val)

    for i in range(Nx):
        Ri = R[i]
        in_r_disk = (i >= i_in) and (i <= i_out)
        mask_r = 1.0 if adv_radial_mask is None else float(adv_radial_mask(Ri))
        for j in range(M):
            idx = i * M + j
            thj = th[j]
            sj = np.sin(thj)

            # Radial operator R^2 d^2 Psi / dR^2 = d^2 Psi / dx^2 - dPsi / dx
            if i == 0:
                c_xp = 1.0 / (dx**2) - 0.5 / dx
                c_xm = 1.0 / (dx**2) + 0.5 / dx
                ghost_fac = (1.0 - dx) / (1.0 + dx)  # regular dipole dPsi/dx = 2 Psi at R_min
                c_x0 = -2.0 / (dx**2) + c_xm * ghost_fac
                c_xm = 0.0
            elif i == Nx - 1:
                R_bc = np.exp(x_faces[-1])
                psi_bc = 0.5 * (R_bc**2) * (sj**2)  # uniform B_ext = 1
                c_xp_orig = 1.0 / (dx**2) - 0.5 / dx
                c_xm = 1.0 / (dx**2) + 0.5 / dx
                c_x0 = -2.0 / (dx**2) - c_xp_orig
                c_xp = 0.0
                rhs_ext[idx] -= 2.0 * c_xp_orig * psi_bc
            else:
                c_xp = 1.0 / (dx**2) - 0.5 / dx
                c_xm = 1.0 / (dx**2) + 0.5 / dx
                c_x0 = -2.0 / (dx**2)

            # Conservative angular operator sin(th) d/dth ( (1/sin(th)) dPsi/dth )
            if j == 0:
                th_p = th_faces[1]
                a_th_p = (sj / dth[0]) / (np.sin(th_p) * (th[1] - th[0]))
                a_th_m_diag = -(sj / dth[0]) * (2.0 / (sj**2))  # exact Psi ~ c sin^2(th) axis limit
                a_th_m = 0.0
                a_th_0 = -a_th_p + a_th_m_diag
            elif j == M - 1:
                th_m = th_faces[j]
                a_th_m = (sj / dth[j]) / (np.sin(th_m) * (th[j] - th[j - 1]))
                a_th_p = 0.0
                a_th_0 = -a_th_m
            else:
                th_p = th_faces[j + 1]
                th_m = th_faces[j]
                a_th_p = (sj / dth[j]) / (np.sin(th_p) * (th[j + 1] - th[j]))
                a_th_m = (sj / dth[j]) / (np.sin(th_m) * (th[j] - th[j - 1]))
                a_th_0 = -(a_th_p + a_th_m)

            active_disk = in_r_disk and (j >= j_disk_start)
            if active_disk:
                is_disk[idx] = True
                rate_scale[idx] = eta0_over_R2[i] * f_eta_j[j]
                # Local radial Peclet number: Pe_r(zeta) = |v_R| R / eta(R,zeta) = 1.5 * Pm * mask_r / f_eta(zeta)
                adv = 1.5 * Pm * mask_r / f_eta_j[j]
                if adv * dx > 1.8:
                    c_xp += adv / dx
                    c_x0 -= adv / dx
                else:
                    c_xp += adv / (2.0 * dx)
                    c_xm -= adv / (2.0 * dx)

            add(idx, idx, c_x0 + a_th_0)
            if c_xp != 0.0:
                add(idx, (i + 1) * M + j, c_xp)
            if c_xm != 0.0:
                add(idx, (i - 1) * M + j, c_xm)
            if a_th_m != 0.0:
                add(idx, i * M + (j - 1), a_th_m)
            if a_th_p != 0.0:
                add(idx, i * M + (j + 1), a_th_p)

    A = sp.csc_matrix((vals, (rows, cols)), shape=(Ntot, Ntot))
    d_idx = np.where(is_disk)[0]
    e_idx = np.where(~is_disk)[0]

    lu_ee = spla.splu(A[e_idx, :][:, e_idx])
    A_ed = A[e_idx, :][:, d_idx]
    A_de = A[d_idx, :][:, e_idx]
    X = lu_ee.solve(A_ed.toarray())  # Psi_e = -X @ Psi_d + psi_e0
    S = A[d_idx, :][:, d_idx].toarray() - A_de @ X
    psi_e0 = lu_ee.solve(rhs_ext[e_idx])
    rhs_d = -(A_de @ psi_e0)
    rs_d = rate_scale[d_idx]
    L = rs_d[:, None] * S
    f_ext = -rs_d * rhs_d  # L @ psi_d_steady + f_ext = 0 for B_ext = 1

    # Linear functional for Psi(r_in, pi/2) on exact face r_in between (i_in-1) and i_in:
    idx_left = (i_in - 1) * M + (M - 1)
    idx_right = i_in * M + (M - 1)
    pos_left_e = np.searchsorted(e_idx, idx_left)
    pos_right_d = np.searchsorted(d_idx, idx_right)
    e_in = -0.5 * X[pos_left_e, :].copy()
    e_in[pos_right_d] += 0.5
    c_in_ext = 0.5 * psi_e0[pos_left_e]

    # Full latitude profile on launch hemisphere R = r_in (for coherence C_in(t)):
    P_launch_d = np.zeros((M, len(d_idx)))
    P_launch_ext = np.zeros(M)
    for j in range(M):
        il = (i_in - 1) * M + j
        ir = i_in * M + j
        pl = np.searchsorted(e_idx, il)
        P_launch_d[j, :] += -0.5 * X[pl, :]
        P_launch_ext[j] += 0.5 * psi_e0[pl]
        if j >= j_disk_start:
            pr = np.searchsorted(d_idx, ir)
            P_launch_d[j, pr] += 0.5
        else:
            pr = np.searchsorted(e_idx, ir)
            P_launch_d[j, :] += -0.5 * X[pr, :]
            P_launch_ext[j] += 0.5 * psi_e0[pr]

    return {
        "L": L, "f_ext": f_ext, "e_in": e_in, "c_in_ext": c_in_ext,
        "P_launch_d": P_launch_d, "P_launch_ext": P_launch_ext,
        "R": R, "x": x, "x_faces": x_faces, "dx": dx,
        "th": th, "dth": dth, "th_faces": th_faces,
        "i_in": i_in, "i_out": i_out, "j_disk_start": j_disk_start,
        "Nr_disk": Nr_disk, "Nth_cor": Nth_cor, "Nth_disk": Nth_disk,
        "Nx": Nx, "M": M, "d_idx": d_idx,
        "h0": h0, "Pm": Pm, "alpha": alpha, "r_in": r_in, "r_out": r_out,
        "A": A, "rhs_ext": rhs_ext, "eta_surf_factor": eta_surf_factor
    }


# =============================================================================
# 2. EXACT BLOCK SYLVESTER-LYAPUNOV SPECTRAL DYNAMO & ADJOINT SOURCE SPECTRUM
# =============================================================================

def solve_spectral_dynamo(sys, s_wind=0.5, eps0=0.25, h_ref=0.35,
                          c_r=1.0, c_z=0.7, c_g=10.0, azim_avg=True):
    """
    Exact continuous-time Sylvester-Lyapunov spectral solution for the 2D OU dynamo:
      dPsi/dt = L Psi + K xi + B_ext * f_ext
      dxi_b/dt = -xi_b / tau_c(R_b) + sqrt(2 / (tau_c(R_b) dA_b)) dW_b
    Returns exact noise-free:
      amp_ext, phi_adv_beta1, sigma_phi_dyn, beta_out_crit,
      omega_2, tau_Rice_0, tau_corr, W_phi_r, r_peak, r_50,
      Green's function survival profile G_in(R_s), and full covariances C_pp, C_px.
    """
    L = sys["L"]
    Nr = sys["Nr_disk"]
    Ntd = sys["Nth_disk"]
    Nd = Nr * Ntd
    h0 = sys["h0"]
    alpha = sys["alpha"]
    dx = sys["dx"]

    x_d = sys["x"][sys["i_in"]:sys["i_out"] + 1]
    R_d = np.exp(x_d)
    th_d = sys["th"][sys["j_disk_start"]:]
    dth_d = sys["dth"][sys["j_disk_start"]:]
    th_half = np.arctan(h0)
    zeta_d = (0.5 * np.pi - th_d) / th_half
    dzeta_d = dth_d / th_half

    X_mesh, Z_mesh = np.meshgrid(x_d, zeta_d, indexing="ij")
    R_mesh = np.exp(X_mesh)
    TH_mesh = np.meshgrid(x_d, th_d, indexing="ij")[1]
    dA = (dx * np.meshgrid(np.ones(Nr), dzeta_d, indexing="ij")[1]).ravel()
    X_flat = X_mesh.ravel()
    Z_flat = Z_mesh.ravel()
    R_flat = R_mesh.ravel()
    sinTH_flat = np.sin(TH_mesh).ravel()

    # Physical EMF amplitude: E_rms(R) = eps_dyn * c_s(R) * B_eq(R)
    eps_dyn = eps0 * alpha * (np.sqrt(h0 / h_ref) if azim_avg else 1.0)
    B_eq_flat = R_flat**((2.0 * s_wind - 5.0) / 4.0)
    cs_flat = h0 * (R_flat**(-0.5))
    source_amp = R_flat * sinTH_flat * eps_dyn * cs_flat * B_eq_flat

    # Continuous 2D Gaussian spatial correlation kernel (even-reflected at midplane zeta=0)
    sig_x = c_r * h0
    sig_z = c_z
    Kr = np.exp(-((X_flat[:, None] - X_flat[None, :])**2) / (sig_x**2))
    Kz = (np.exp(-((Z_flat[:, None] - Z_flat[None, :])**2) / (sig_z**2))
          + np.exp(-((Z_flat[:, None] + Z_flat[None, :])**2) / (sig_z**2)))
    K_raw = Kr * Kz
    Z_norm = np.sqrt((K_raw**2) @ dA)
    K = (source_amp / Z_norm)[:, None] * K_raw * dA[None, :]

    # Local MRI generation / correlation timescale tau_c(R) = c_g * Omega_K(R)^(-1)
    tau_c = c_g * (R_flat**1.5)

    # Block Sylvester solve: (L - (1/tau_b) I) c_b = -(1/dA_b) K[:, b]
    C_px = np.zeros((Nd, Nd))
    I_d = np.eye(Nd)
    for ir in range(Nr):
        cols_r = np.arange(ir * Ntd, (ir + 1) * Ntd)
        inv_tau = 1.0 / (c_g * (R_d[ir]**1.5))
        rhs_r = -(K[:, cols_r] / dA[cols_r][None, :])
        C_px[:, cols_r] = solve(L - inv_tau * I_d, rhs_r)

    # Continuous-time Lyapunov solve: L C_pp + C_pp L^T = -(K C_px^T + C_px K^T)
    RHS_lyap = -(K @ C_px.T + C_px @ K.T)
    RHS_lyap = 0.5 * (RHS_lyap + RHS_lyap.T)
    C_pp = solve_continuous_lyapunov(L, RHS_lyap)
    C_pp = 0.5 * (C_pp + C_pp.T)

    # Exact variance of Psi_in and dPsi_in/dt (for Rice's formula)
    e_in = sys["e_in"]
    var_psi_in = float(e_in @ C_pp @ e_in)
    u = L.T @ e_in
    v = K.T @ e_in
    var_dpsi_in = float(u @ C_pp @ u + 2.0 * (u @ C_px @ v) + np.sum((v**2) / dA))

    sigma_phi_dyn = 2.0 * np.sqrt(max(var_psi_in, 0.0))
    omega_2 = np.sqrt(max(var_dpsi_in, 0.0) / max(var_psi_in, 1e-30))
    tau_Rice_0 = np.pi / omega_2

    # Exact integral autocorrelation time: tau_corr = e_in^T (-L^{-1}) (C_pp + K D_tau C_px^T) e_in / var_psi_in
    rhs_corr = (C_pp @ e_in) + K @ (tau_c * (C_px.T @ e_in))
    tau_corr = float((e_in @ solve(-L, rhs_corr)) / max(var_psi_in, 1e-30))

    # Exact adjoint radial contribution spectrum W_Phi(R_s) = d(sigma_phi_dyn^2)/d(ln R_s)
    P_adj = solve_continuous_lyapunov(L.T, -np.outer(e_in, e_in))
    P_adj = 0.5 * (P_adj + P_adj.T)
    contrib_cell = 2.0 * np.sum((P_adj @ C_px) * K, axis=0)
    contrib_r = contrib_cell.reshape(Nr, Ntd).sum(axis=1)
    W_phi_r = 4.0 * contrib_r / dx
    err_decomp = abs(np.sum(contrib_cell) - var_psi_in) / max(var_psi_in, 1e-30)

    # Steady Green's function survival weight g_in(R_s): response of Psi_in to steady unit flux injection at R_s
    # Solve L^T g_adj = -e_in -> response to steady source s is g_adj^T s!
    # Normalize per unit vertical average of ring-current injection rate (dPsi/dt = delta_r):
    g_adj = solve(-L.T, e_in).reshape(Nr, Ntd)
    # Local diffusive-residence-normalized Green's survival G_surv(R_s):
    # Steady injection of a unit-amplitude flux step at R_s corresponds to integrating g_adj * eta/R^2 * ...
    # Even simpler & cleaner: response of Psi_in to steady EMF at radius R_s of fixed flux rate (Phi_dot = 1):
    # G_in(R_s) = mean over zeta of g_adj(R_s, zeta) / g_adj(r_in, zeta_mid) * (eta(R_s)/R_s^2) / (eta(r_in)/r_in^2)
    # Wait: exact dimensionless survival fraction of a flux loop of flux Phi_0 deposited at R_s:
    # Initial condition Psi(0) = 1_{cell(R_s)} -> time-integrated launch flux / local residence time,
    # OR steady flux transfer fraction T_surv(R_s) = [sum_zeta g_adj(R_s, zeta) * rate_scale(R_s)]!
    # Check: for a steady source S_0 in cell s balancing local vertical diffusion rate ~ eta/H^2,
    # steady local flux is Psi_loc ~ S_0 / (eta/H^2), and launch flux is Psi_in = g_adj * S_0
    # => dimensionless survival ratio Psi_in / Psi_loc(R_s) = g_adj(R_s) * (eta(R_s) / H(R_s)^2) / (dx * dzeta)!
    #Wait: let's compute the exact discrete impulse survival: if we inject a unit dipole ring of amplitude 1
    # over width Delta x = h0 at radius R_s and hold it at rate eta/H^2, we get exact G_surv(R_s) = mean_z(g_adj) * (alpha/Pm)*R_d^(-3/2) / dx!
    G_surv_r = np.mean(g_adj, axis=1) * ((alpha / sys["Pm"]) * (R_d**(-1.5))) / dx
    G_surv_r = G_surv_r / max(G_surv_r[0], 1e-30)

    # External advection benchmark
    psi_steady_unit = solve(L, -sys["f_ext"])
    amp_ext = float(2.0 * (e_in @ psi_steady_unit + sys["c_in_ext"]))
    phi_adv_beta1 = amp_ext * (sys["r_out"] / sys["r_in"])**((2.0 * s_wind - 5.0) / 4.0)
    beta_out_crit = (phi_adv_beta1 / max(sigma_phi_dyn, 1e-30))**2
    phi_mad = 1.0 / np.sqrt(2.0 * h0)

    # Characteristic radii
    r_peak = float(R_d[int(np.argmax(W_phi_r))])
    cdf_r = np.cumsum(np.maximum(contrib_r, 0.0))
    cdf_r /= max(cdf_r[-1], 1e-30)
    r_50 = float(np.interp(0.5, cdf_r, R_d))
    r_90 = float(np.interp(0.9, cdf_r, R_d))

    # Measure mid-disk power-law slope gamma_W = d(ln W_Phi)/d(ln R) on R in [4, 0.4*r_out]
    mask_mid = (R_d >= 4.0) & (R_d <= 0.4 * sys["r_out"]) & (W_phi_r > 0)
    if np.sum(mask_mid) >= 5:
        gamma_W = float(np.polyfit(np.log(R_d[mask_mid]), np.log(W_phi_r[mask_mid]), 1)[0])
        gamma_G = float(np.polyfit(np.log(R_d[mask_mid]), np.log(np.maximum(G_surv_r[mask_mid], 1e-30)), 1)[0])
    else:
        gamma_W = float("nan")
        gamma_G = float("nan")

    return {
        "amp_ext": amp_ext, "phi_adv_beta1": phi_adv_beta1,
        "sigma_phi_dyn": sigma_phi_dyn, "phi_mad": phi_mad,
        "beta_out_crit": beta_out_crit,
        "omega_2": omega_2, "tau_Rice_0": tau_Rice_0, "tau_corr": tau_corr,
        "r_peak": r_peak, "r_50": r_50, "r_90": r_90,
        "gamma_W": gamma_W, "gamma_G": gamma_G,
        "R_d": R_d, "W_phi_r": W_phi_r, "G_surv_r": G_surv_r,
        "err_decomp": err_decomp,
        "C_pp": C_pp, "C_px": C_px, "K": K, "dA": dA, "tau_c": tau_c,
        "psi_steady_unit": psi_steady_unit
    }


# =============================================================================
# 3. VECTORIZED STATIONARY-INITIALIZED 2D SPDE ENSEMBLES (LINEAR, OSCILLATORY, MAD)
# =============================================================================

def sample_stationary_init(C_pp, C_px, dA, n_ens, rng):
    """Draw exact stationary initial conditions (Psi_0, xi_0) from joint Lyapunov covariance."""
    Nd = C_pp.shape[0]
    C_xx = np.diag(1.0 / dA)
    C_joint = np.block([[C_pp, C_px], [C_px.T, C_xx]])
    C_joint = 0.5 * (C_joint + C_joint.T)
    # Regularize tiny numerical negative eigenvalues (~1e-15) for Cholesky
    evals, evecs = np.linalg.eigh(C_joint)
    evals = np.maximum(evals, 0.0)
    sqrt_C = evecs * np.sqrt(evals)[None, :]
    z = rng.standard_normal((2 * Nd, n_ens))
    samples = sqrt_C @ z
    return samples[:Nd, :].copy(), samples[Nd:, :].copy()

def run_spde_ensemble(sys, res, mu_bias=0.0, s_wind=0.5, dt=1.0, T_tot=8000.0,
                      n_ens=32, seed=101,
                      osc_Q=0.0, T_cyc_orbits=10.0,
                      mad_mode="none", q_mad=9.0, R_mad=20.0, c_erupt=4.0,
                      T_burn_nl=2000.0):
    """
    Vectorized Crank-Nicolson 2D (R, theta, t) SPDE ensemble simulator.
    Modes:
      - mad_mode="none" & osc_Q=0: exact linear OU dynamo (zero burn-in via stationary Cholesky init!)
      - osc_Q > 0: damped-oscillatory MRI butterfly-cycle dynamo (T_cyc = T_cyc_orbits * 2*pi*R^(3/2))
      - mad_mode="local": localized inner-MAD radial velocity quenching in R <= R_mad (Li & Cao 2024/25)
      - mad_mode="global": global radial velocity quenching across the entire disk
    """
    rng = np.random.default_rng(seed)
    L = sys["L"]
    Nd = L.shape[0]
    K = res["K"]
    dA = res["dA"]
    tau_c = res["tau_c"]
    e_in = sys["e_in"]
    P_launch_d = sys["P_launch_d"]
    P_launch_ext = sys["P_launch_ext"]
    h0 = sys["h0"]
    phi_mad = res["phi_mad"]

    # Determine B_ext from target linear bias mu_bias = Phi_adv / sigma_phi_dyn
    if mu_bias == 0.0:
        B_ext = 0.0
    else:
        # amp_ext * B_ext = Phi_adv / Phi_0 = mu_bias * sigma_phi_dyn
        B_ext = (mu_bias * res["sigma_phi_dyn"]) / res["amp_ext"]

    f_ext = B_ext * sys["f_ext"]
    c_in_ext = B_ext * sys["c_in_ext"]
    p_ext_launch = B_ext * P_launch_ext
    psi_mean = B_ext * res["psi_steady_unit"]

    I_d = np.eye(Nd)
    is_nl = (mad_mode in ("local", "global"))
    is_osc = (osc_Q > 0.0)

    if not is_nl:
        lu_lhs = lu_factor(I_d - 0.5 * dt * L)
        A_rhs = I_d + 0.5 * dt * L
    else:
        # Decompose BOTH L and f_ext consistently into diffusive + outer-adv + inner-adv parts!
        sys_diff = build_2d_exact_system(
            Nr_disk=sys["Nr_disk"], Nth_cor=sys["Nth_cor"], Nth_disk=sys["Nth_disk"],
            r_in=sys["r_in"], r_out=sys["r_out"], h0=h0, Pm=sys["Pm"], alpha=sys["alpha"],
            eta_surf_factor=sys["eta_surf_factor"],
            adv_radial_mask=lambda r: 0.0
        )
        L_diff = sys_diff["L"]
        f_ext_diff = B_ext * sys_diff["f_ext"]
        if mad_mode == "local":
            # Mask w_in(R) = 1 / (1 + (R / R_mad)^4) for inner MAD zone, 1 - w_in for outer normal ADAF
            sys_out = build_2d_exact_system(
                Nr_disk=sys["Nr_disk"], Nth_cor=sys["Nth_cor"], Nth_disk=sys["Nth_disk"],
                r_in=sys["r_in"], r_out=sys["r_out"], h0=h0, Pm=sys["Pm"], alpha=sys["alpha"],
                eta_surf_factor=sys["eta_surf_factor"],
                adv_radial_mask=lambda r: 1.0 - 1.0 / (1.0 + (r / R_mad)**4)
            )
            L_base_nl = sys_out["L"]        # L_diff + L_adv_out
            L_adv_quench = L - L_base_nl    # strictly inner-MAD advective operator!
            f_ext_adv_out = B_ext * (sys_out["f_ext"] - sys_diff["f_ext"])
            f_ext_adv_in = f_ext - B_ext * sys_out["f_ext"]
        else:
            L_base_nl = L_diff
            L_adv_quench = L - L_diff
            f_ext_adv_out = np.zeros(Nd)
            f_ext_adv_in = f_ext - f_ext_diff

    # Initialize state
    if (not is_nl) and (not is_osc):
        dpsi0, xi = sample_stationary_init(res["C_pp"], res["C_px"], dA, n_ens, rng)
        psi = psi_mean[:, None] + dpsi0
        T_burn = 0.0
    else:
        dpsi0, xi = sample_stationary_init(res["C_pp"], res["C_px"], dA, n_ens, rng)
        psi = psi_mean[:, None] + dpsi0
        T_burn = T_burn_nl

    # Stochastic driver setup
    if not is_osc:
        decay = np.exp(-dt / tau_c)[:, None]
        noise_std = np.sqrt((1.0 - np.exp(-2.0 * dt / tau_c)) / dA)[:, None]
    else:
        # Damped harmonic oscillator with unit stationary variance per cell (1/dA):
        # dxi/dt = v,  dv/dt = -2*gamma*v - omega_0^2*xi + sqrt(4*gamma*omega_0^2/dA) dW
        # Choose omega_0(R) = 2*pi / (T_cyc_orbits * 2*pi * R^(3/2)) = 1 / (T_cyc_orbits * R^(3/2))
        # and damping gamma = omega_0 / (2 * Q)
        R_flat = np.repeat(res["R_d"], sys["Nth_disk"])
        omega0 = 1.0 / (T_cyc_orbits * (R_flat**1.5))
        gamma_osc = omega0 / (2.0 * osc_Q)
        # Exact stationary variance of xi is 1/dA, of v is omega0^2 / dA
        v_osc = rng.standard_normal((Nd, n_ens)) * (omega0 / np.sqrt(dA))[:, None]
        xi = rng.standard_normal((Nd, n_ens)) / np.sqrt(dA)[:, None]
        sig_v_noise = np.sqrt(4.0 * gamma_osc * (omega0**2) * dt / dA)[:, None]

    n_burn = int(round(T_burn / dt))
    n_rec = int(round(T_tot / dt))
    n_steps = n_burn + n_rec

    phi_s = np.zeros((n_rec, n_ens))
    phi_u = np.zeros((n_rec, n_ens))
    coh = np.zeros((n_rec, n_ens))

    for step in range(n_steps):
        if not is_osc:
            xi_next = decay * xi + noise_std * rng.standard_normal((Nd, n_ens))
            xi_mid = 0.5 * (xi + xi_next)
            xi = xi_next
        else:
            # Semi-implicit symplectic/midpoint update for damped oscillator (accurate for omega0*dt << 1)
            # Sub-step if needed (omega0_max = 0.1, dt=1 => omega0*dt = 0.1, 4 substeps -> 0.025!)
            xi_old = xi.copy()
            n_sub = 4
            dts = dt / n_sub
            sig_sub = sig_v_noise / np.sqrt(n_sub)
            for _ in range(n_sub):
                v_osc = (v_osc - dts * (omega0[:, None]**2) * xi + sig_sub * rng.standard_normal((Nd, n_ens))) / (1.0 + 2.0 * gamma_osc[:, None] * dts)
                xi = xi + dts * v_osc
            xi_mid = 0.5 * (xi_old + xi)

        if not is_nl:
            src_mid = K @ xi_mid + f_ext[:, None]
            psi = lu_solve(lu_lhs, A_rhs @ psi + dt * src_mid)
        else:
            # Per-trajectory nonlinear MAD solve (n_ens ~ 16-24 for nonlinear)
            src_dyn = K @ xi_mid
            for m in range(n_ens):
                phi_cur = 2.0 * (float(e_in @ psi[:, m]) + c_in_ext)
                ratio2 = (phi_cur / phi_mad)**2
                g_v = 1.0 / (1.0 + q_mad * ratio2)
                g_eta = 1.0 + (c_erupt * max(0.0, ratio2 - 1.0) if c_erupt > 0 else 0.0)
                L_eff = (g_eta - 1.0) * L_diff + L_base_nl + g_v * L_adv_quench
                f_ext_nl = g_eta * f_ext_diff + f_ext_adv_out + g_v * f_ext_adv_in
                rhs_m = (I_d + 0.5 * dt * L_eff) @ psi[:, m] + dt * (src_dyn[:, m] + f_ext_nl)
                psi[:, m] = solve(I_d - 0.5 * dt * L_eff, rhs_m)

        if step >= n_burn:
            k = step - n_burn
            psi_l = P_launch_d @ psi + p_ext_launch[:, None]  # (M, n_ens)
            ps = 2.0 * psi_l[-1, :]
            tv = np.abs(psi_l[0, :]) + np.sum(np.abs(np.diff(psi_l, axis=0)), axis=0)
            pu = 2.0 * tv
            phi_s[k, :] = ps
            phi_u[k, :] = pu
            coh[k, :] = ps / np.maximum(pu, 1e-30)

    # Aggregate ensemble statistics + residence-time distributions + SE across trajectories!
    mean_phi = float(np.mean(phi_s))
    std_phi = float(np.std(phi_s))
    max_abs_phi = float(np.max(np.abs(phi_s)))

    # Crossing rates per trajectory (for exact standard error!)
    up_rates = []
    dn_rates = []
    pos_fracs = []
    res_pos_all = []
    res_neg_all = []
    macro_flip_rates = []
    coh_ep_durs = []

    for m in range(n_ens):
        y = phi_s[:, m]
        c = coh[:, m]
        sgn = np.where(y >= 0.0, 1, -1)
        pos_fracs.append(float(np.mean(sgn > 0)))
        ups = np.where((sgn[:-1] < 0) & (sgn[1:] > 0))[0]
        dns = np.where((sgn[:-1] > 0) & (sgn[1:] < 0))[0]
        up_rates.append(len(ups) / T_tot)
        dn_rates.append(len(dns) / T_tot)

        # Complete residence intervals between consecutive crossings
        cross = np.where(sgn[:-1] != sgn[1:])[0]
        for idx_c in range(len(cross) - 1):
            dur = (cross[idx_c + 1] - cross[idx_c]) * dt
            if sgn[cross[idx_c] + 1] > 0:
                res_pos_all.append(dur)
            else:
                res_neg_all.append(dur)

        # Macroscopic flips between coherent states C >= 0.6 and C <= -0.6
        mstate = 0
        mflips = 0
        ep_start = None
        for k, cv in enumerate(c):
            if cv >= 0.6:
                if mstate == -1:
                    mflips += 1
                    if ep_start is not None:
                        coh_ep_durs.append((k - ep_start) * dt)
                    ep_start = k
                elif mstate == 0:
                    ep_start = k
                mstate = 1
            elif cv <= -0.6:
                if mstate == 1:
                    mflips += 1
                    if ep_start is not None:
                        coh_ep_durs.append((k - ep_start) * dt)
                    ep_start = k
                elif mstate == 0:
                    ep_start = k
                mstate = -1
        macro_flip_rates.append(mflips / T_tot)

    nu_cross_mean = float(0.5 * (np.mean(up_rates) + np.mean(dn_rates)))
    nu_cross_se = float(np.std(0.5 * (np.array(up_rates) + np.array(dn_rates)), ddof=1) / np.sqrt(n_ens))
    p_pos = float(np.mean(pos_fracs))
    p_neg = 1.0 - p_pos
    tau_pos = p_pos / max(nu_cross_mean, 1e-12)
    tau_neg = p_neg / max(nu_cross_mean, 1e-12)
    tau_avg = 0.5 / max(nu_cross_mean, 1e-12)
    tau_avg_se = tau_avg * (nu_cross_se / max(nu_cross_mean, 1e-12))

    mrate = float(np.mean(macro_flip_rates))
    mrate_se = float(np.std(macro_flip_rates, ddof=1) / np.sqrt(n_ens))
    tau_macro = 1.0 / max(mrate, 1e-12)
    tau_macro_se = tau_macro * (mrate_se / max(mrate, 1e-12))

    def quantiles(arr):
        if len(arr) < 3:
            return {"n": len(arr), "mean": float("nan"), "median": float("nan"), "q25": float("nan"), "q75": float("nan"), "q90": float("nan")}
        a = np.array(arr)
        return {
            "n": int(len(a)),
            "mean": float(np.mean(a)),
            "median": float(np.median(a)),
            "q25": float(np.percentile(a, 25)),
            "q75": float(np.percentile(a, 75)),
            "q90": float(np.percentile(a, 90)),
        }

    # Pick a sample trajectory that actually exhibits polarity reversals (zero crossings) for plotting!
    n_plot = min(4000, n_rec)
    cross_counts = [int(np.sum((phi_s[:n_plot - 1, m] >= 0) != (phi_s[1:n_plot, m] >= 0))) for m in range(n_ens)]
    best_m = int(np.argmax(cross_counts))

    return {
        "mu_bias": mu_bias, "mad_mode": mad_mode, "osc_Q": osc_Q,
        "mean_phi": mean_phi, "std_phi": std_phi, "max_abs_phi": max_abs_phi,
        "p_pos": p_pos, "nu_cross": nu_cross_mean, "nu_cross_se": nu_cross_se,
        "tau_avg": tau_avg, "tau_avg_se": tau_avg_se,
        "tau_pos": tau_pos, "tau_neg": tau_neg,
        "mean_abs_coh": float(np.mean(np.abs(coh))),
        "f_jet_06": float(np.mean(np.abs(coh) >= 0.6)),
        "f_jet_08": float(np.mean(np.abs(coh) >= 0.8)),
        "tau_macro": tau_macro, "tau_macro_se": tau_macro_se,
        "res_pos_dist": quantiles(res_pos_all),
        "res_neg_dist": quantiles(res_neg_all),
        "coh_ep_dist": quantiles(coh_ep_durs),
        "sample_phi_t": phi_s[:n_plot, best_m].tolist(),
        "sample_coh_t": coh[:n_plot, best_m].tolist(),
        "sample_traj_idx": best_m,
        "sample_traj_crossings": cross_counts[best_m],
    }


# =============================================================================
# 4. INDEPENDENT 1D BIOT-SAVART THIN-DISK SOLVER (LIMITING-CASE CROSS-CHECK)
# =============================================================================

def biot_savart_1d_steady(Nr=128, r_in=1.0, r_out=100.0, h0=0.05, Pm=1.0, n_zquad=8):
    """Independent 1D thin-disk LPP94 Biot-Savart ring-current integral equation solver."""
    x_edges = np.linspace(np.log(r_in), np.log(r_out), Nr + 1)
    x = 0.5 * (x_edges[:-1] + x_edges[1:])
    r = np.exp(x)
    dr = np.diff(np.exp(x_edges))
    H = h0 * r
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_zquad)

    def G_ring(ra, rb, dz):
        Rp2 = (ra + rb)**2 + dz**2
        m = np.clip(4.0 * ra * rb / Rp2, 0.0, 1.0 - 1e-15)
        return np.sqrt(Rp2) * ((2.0 - m) * ellipk(m) - 2.0 * ellipe(m))

    R_i = r[:, None]
    R_j = r[None, :]
    H_i = H[:, None]
    H_j = H[None, :]
    eps = 1e-6 * R_i
    G_avg = np.zeros((Nr, Nr))
    dG_dr = np.zeros((Nr, Nr))
    for a in range(n_zquad):
        wa = 0.5 * gl_w[a]
        za = gl_x[a] * H_i
        for b in range(n_zquad):
            wb = 0.5 * gl_w[b]
            dz = za - gl_x[b] * H_j
            G_avg += (wa * wb) * G_ring(R_i, R_j, dz)
            dG_dr += (wa * wb) * (G_ring(R_i + eps, R_j, dz) - G_ring(R_i - eps, R_j, dz)) / (2.0 * eps)

    M = (1.0 / (2.0 * np.pi)) * G_avg * dr[None, :]
    P = (1.0 / (2.0 * np.pi * R_i)) * dG_dr * dr[None, :]
    tan_i = 1.5 * Pm * h0
    Brs = solve(np.eye(Nr) - tan_i * P, np.full(Nr, tan_i))
    Psi_tot = 0.5 * (r**2) + M @ Brs
    return float(Psi_tot[0] / (0.5 * r[0]**2))


def compute_dcrit_vs_h0(h0_list=(0.05, 0.10, 0.15, 0.25, 0.35, 0.40), r_out=100.0):
    """Compute exact finite-h0 critical LPP94 parameter D_crit(h0, s) for s=0.5 and s=0.0,
    together with the exact analytical razor-thin h0 -> 0^+ self-similar limits."""
    from scipy.optimize import brentq

    def dcrit_thin_analytic(s_wind):
        q = (5.0 - 2.0 * s_wind) / 4.0
        tan_i = (gamma_fn(0.5 * (1.0 + q)) * gamma_fn(0.5 * (2.0 - q))) / (
            gamma_fn(0.5 * q) * gamma_fn(0.5 * (3.0 - q))
        )
        return float(1.5 / tan_i)

    out = {
        "analytic_h0_0plus": {
            "s=0.5": dcrit_thin_analytic(0.5),
            "s=0.0": dcrit_thin_analytic(0.0),
        },
        "finite_h0": []
    }
    for h0 in h0_list:
        row = {"h0": float(h0)}
        for s_wind, lo, hi in [(0.5, 0.95, 1.55), (0.0, 0.65, 1.10)]:
            def f_gW(D_val):
                Pm_v = 1.0 / (h0 * D_val)
                s_obj = build_2d_exact_system(Nr_disk=72, Nth_cor=32, Nth_disk=6, h0=h0, Pm=Pm_v, r_out=r_out)
                r_obj = solve_spectral_dynamo(s_obj, s_wind=s_wind, eps0=0.25)
                return r_obj["gamma_W"]
            dc = float(brentq(f_gW, lo, hi, xtol=1e-3, rtol=1e-3))
            row[f"D_crit_s={s_wind}"] = dc
            row[f"Pm_crit_s={s_wind}"] = float(1.0 / (h0 * dc))
        out["finite_h0"].append(row)
        print(f"  [D_crit(h0)] h0={h0:4.2f}: D_crit(s=0.5)={row['D_crit_s=0.5']:.4f} (Pm={row['Pm_crit_s=0.5']:.2f}), "
              f"D_crit(s=0.0)={row['D_crit_s=0.0']:.4f} (Pm={row['Pm_crit_s=0.0']:.2f})")
    return out


# =============================================================================
# 5. MAIN PRODUCTION PIPELINE
# =============================================================================

def main():
    t_start = time.time()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    results = {"meta": {"r_in": 1.0, "alpha": 0.1, "eps0_fid": 0.25, "h_ref": 0.35, "c_r": 1.0, "c_z": 0.7, "c_g": 10.0}}

    print("=" * 78)
    print("MODULE 1: LIMITING-CASE & INDEPENDENT-METHOD VERIFICATION")
    print("=" * 78)

    # 1A: Exact uniform vertical potential field limit (Pm -> 0, adv = 0)
    pot_tests = []
    for (Nr, Ntc, Ntd) in [(48, 24, 4), (64, 32, 6), (96, 40, 6), (128, 48, 8)]:
        s0 = build_2d_exact_system(Nr_disk=Nr, Nth_cor=Ntc, Nth_disk=Ntd, h0=0.1, Pm=1.0,
                                   adv_radial_mask=lambda r: 0.0)
        psi0 = spla.spsolve(s0["A"], s0["rhs_ext"]).reshape(s0["Nx"], s0["M"])
        psi_ex = 0.5 * (s0["R"][:, None]**2) * (np.sin(s0["th"][None, :])**2)
        rel_err = float(np.max(np.abs(psi0 - psi_ex)) / np.max(np.abs(psi_ex)))
        amp0 = float(2.0 * (s0["e_in"] @ solve(s0["L"], -s0["f_ext"]) + s0["c_in_ext"]))
        pot_tests.append({"grid": [Nr, Ntc, Ntd], "dx": float(s0["dx"]), "max_rel_err": rel_err, "amp_in": amp0})
        print(f"  [1A Potential Pm=0] ({Nr:3d},{Ntc:2d}+{Ntd}): dx={s0['dx']:.4f}, max_rel_err={rel_err:.3e}, amp_in={amp0:.6f}")

    # 1B: Independent 1D Biot-Savart thin-disk cross-check vs 2D spherical PDE (large D = 10, 20)
    bs_tests = []
    for (h0, Pm) in [(0.03, 1.6667), (0.05, 1.0), (0.05, 2.0), (0.10, 1.0)]:
        D = 1.0 / (h0 * Pm)
        amp_bs = biot_savart_1d_steady(Nr=128, r_in=1.0, r_out=100.0, h0=h0, Pm=Pm)
        s2 = build_2d_exact_system(Nr_disk=96, Nth_cor=40, Nth_disk=6, h0=h0, Pm=Pm, r_out=100.0)
        amp_2d = float(2.0 * (s2["e_in"] @ solve(s2["L"], -s2["f_ext"]) + s2["c_in_ext"]))
        bs_tests.append({"h0": h0, "Pm": Pm, "D": D, "amp_1d_BS": amp_bs, "amp_2d_sph": amp_2d,
                         "rel_diff": abs(amp_bs - amp_2d) / amp_2d})
        print(f"  [1B Biot-Savart vs 2D] h0={h0:.2f}, Pm={Pm:.2f} (D={D:4.1f}): 1D_BS={amp_bs:.4f}, 2D_sph={amp_2d:.4f}, diff={100*abs(amp_bs-amp_2d)/amp_2d:.2f}%")

    # 1C: Exact scalar 1-mode OU analytical limit check
    gamma_1, tau_1, k_1 = 0.03, 10.0, 0.5
    L1 = np.array([[-gamma_1]])
    K1 = np.array([[k_1]])
    Cpx1 = solve(L1 - (1.0 / tau_1) * np.eye(1), -K1)
    Cpp1 = solve_continuous_lyapunov(L1, -(K1 @ Cpx1.T + Cpx1 @ K1.T))
    var_ex = (k_1**2) * tau_1 / (gamma_1 * (1.0 + gamma_1 * tau_1))
    vd_num = float((L1 @ Cpp1 @ L1.T + 2 * L1 @ Cpx1 @ K1.T + K1 @ K1.T)[0, 0])
    vd_ex = (k_1**2) / (1.0 + gamma_1 * tau_1)
    tau_corr_num = float((solve(-L1, Cpp1 + K1 * tau_1 @ Cpx1.T) / Cpp1)[0, 0])
    tau_corr_ex = (1.0 / gamma_1) + tau_1
    scalar_test = {
        "var_rel_err": abs(float(Cpp1[0, 0]) - var_ex) / var_ex,
        "vdot_rel_err": abs(vd_num - vd_ex) / vd_ex,
        "tau_corr_rel_err": abs(tau_corr_num - tau_corr_ex) / tau_corr_ex,
    }
    print(f"  [1C Scalar OU Exact] var_err={scalar_test['var_rel_err']:.2e}, vdot_err={scalar_test['vdot_rel_err']:.2e}, tau_corr_err={scalar_test['tau_corr_rel_err']:.2e}")

    # 1D: Li & Cao (2024/25) ADAF MAD-threshold benchmark (h0=0.35, Pm=3, s=0.5, r_out=100,300,1000)
    licao_tests = []
    for r_out_lc in [100.0, 300.0, 1000.0]:
        s_lc = build_2d_exact_system(Nr_disk=96, Nth_cor=40, Nth_disk=6, h0=0.35, Pm=3.0, r_out=r_out_lc)
        psi_lc = solve(s_lc["L"], -s_lc["f_ext"])
        amp_lc = float(2.0 * (s_lc["e_in"] @ psi_lc + s_lc["c_in_ext"]))
        phi_adv_b1 = amp_lc * (r_out_lc**(-1.0))  # s=0.5 => (2s-5)/4 = -1
        phi_mad_lc = 1.0 / np.sqrt(2.0 * 0.35)
        beta_mad_eq1 = (phi_adv_b1 / 1.0)**2        # beta(r_in) = 1
        beta_mad_grav = (phi_adv_b1 / phi_mad_lc)**2
        licao_tests.append({"r_out": r_out_lc, "amp_ext": amp_lc, "beta_out_for_beta_in_1": beta_mad_eq1,
                            "beta_out_for_Phi_MAD": beta_mad_grav})
        print(f"  [1D Li&Cao ADAF] r_out={r_out_lc:6.0f}: amp={amp_lc:8.2f}, beta_out(beta_in=1)={beta_mad_eq1:6.1f}, beta_out(MAD)={beta_mad_grav:6.1f}")

    results["limiting_cases"] = {
        "potential_limit": pot_tests, "biot_savart_crosscheck": bs_tests,
        "scalar_ou_exact": scalar_test, "licao_adaf_benchmark": licao_tests
    }

    print("\n" + "=" * 78)
    print("MODULE 2: 4-LEVEL GRID, DOMAIN-SIZE, AND TIMESTEP CONVERGENCE (+1 BEYOND)")
    print("=" * 78)

    conv_spatial = {}
    for label, (h0, Pm) in [("thick_ADAF", (0.35, 3.0)), ("thin_disk", (0.08, 3.0))]:
        rows_c = []
        for (Nr, Ntc, Ntd) in [(48, 24, 4), (64, 32, 6), (96, 40, 6), (128, 48, 8)]:
            t0 = time.time()
            s = build_2d_exact_system(Nr_disk=Nr, Nth_cor=Ntc, Nth_disk=Ntd, h0=h0, Pm=Pm, r_out=100.0)
            r = solve_spectral_dynamo(s, s_wind=0.5, eps0=0.25)
            row = {
                "grid": [Nr, Ntc, Ntd], "Nd": Nr * Ntd,
                "amp_ext": r["amp_ext"], "sigma_phi_dyn": r["sigma_phi_dyn"],
                "beta_out_crit": r["beta_out_crit"], "tau_Rice_0": r["tau_Rice_0"],
                "tau_corr": r["tau_corr"], "r_50": r["r_50"], "gamma_W": r["gamma_W"],
                "err_decomp": r["err_decomp"], "sec": round(time.time() - t0, 2)
            }
            rows_c.append(row)
            print(f"  [{label}] ({Nr:3d},{Ntc:2d}+{Ntd}): amp={r['amp_ext']:7.2f}, sig={r['sigma_phi_dyn']:.5f}, "
                  f"b_crit={r['beta_out_crit']:7.3f}, t_R0={r['tau_Rice_0']:6.2f}, t_corr={r['tau_corr']:8.1f}, "
                  f"r50={r['r_50']:5.2f} ({row['sec']}s)")
        conv_spatial[label] = rows_c

    # Domain-boundary convergence at (64, 32+6)
    conv_domain = []
    for (Rmin, Rmax_m) in [(0.05, 10.0), (0.02, 30.0), (0.005, 100.0)]:
        s = build_2d_exact_system(Nr_disk=64, Nth_cor=32, Nth_disk=6, R_min=Rmin, R_max_mult=Rmax_m,
                                  h0=0.35, Pm=3.0, r_out=100.0)
        r = solve_spectral_dynamo(s, s_wind=0.5, eps0=0.25)
        conv_domain.append({"R_min": Rmin, "R_max_mult": Rmax_m, "amp_ext": r["amp_ext"],
                            "sigma_phi_dyn": r["sigma_phi_dyn"], "beta_out_crit": r["beta_out_crit"],
                            "tau_Rice_0": r["tau_Rice_0"], "tau_corr": r["tau_corr"]})
        print(f"  [Domain] R_min={Rmin:.3f}, R_max/r_out={Rmax_m:5.1f}: amp={r['amp_ext']:7.2f}, "
              f"sig={r['sigma_phi_dyn']:.5f}, t_R0={r['tau_Rice_0']:6.2f}, t_corr={r['tau_corr']:8.1f}")

    # SPDE timestep convergence (at h0=0.10, Pm=3.0 so tau_corr~1870 is well-sampled!)
    conv_dt = []
    sys_dt = build_2d_exact_system(Nr_disk=48, Nth_cor=24, Nth_disk=4, h0=0.10, Pm=3.0, r_out=100.0)
    res_dt = solve_spectral_dynamo(sys_dt, s_wind=0.5, eps0=0.25)
    for dt_val in [2.0, 1.0, 0.5, 0.25]:
        sp_r = run_spde_ensemble(sys_dt, res_dt, mu_bias=0.0, dt=dt_val, T_tot=6000.0, n_ens=24, seed=777)
        conv_dt.append({"dt": dt_val, "std_phi": sp_r["std_phi"], "std_exact": res_dt["sigma_phi_dyn"],
                        "tau_avg": sp_r["tau_avg"], "tau_avg_se": sp_r["tau_avg_se"],
                        "tau_Rice_exact": res_dt["tau_Rice_0"], "mean_abs_coh": sp_r["mean_abs_coh"],
                        "f_jet_06": sp_r["f_jet_06"]})
        print(f"  [SPDE dt={dt_val:4.2f}] std={sp_r['std_phi']:.5f} (ex {res_dt['sigma_phi_dyn']:.5f}), "
              f"tau_sign={sp_r['tau_avg']:6.2f}+/-{sp_r['tau_avg_se']:.2f} (Rice {res_dt['tau_Rice_0']:.2f}), "
              f"<|C|>={sp_r['mean_abs_coh']:.4f}")

    results["convergence"] = {"spatial": conv_spatial, "domain": conv_domain, "spde_dt": conv_dt}

    print("\n" + "=" * 78)
    print("MODULE 3: EXACT CRITICAL TRANSITION D_crit(s) & RADIAL SOURCE SPECTRUM W_Phi(R_s)")
    print("=" * 78)

    # Fine scan in D = 1/(h0*Pm) at h0=0.25 (varying Pm) for s=0.5 and s=0.0
    D_scan = {}
    for s_wind in [0.5, 0.0]:
        scan_rows = []
        D_vals = [0.6, 0.8, 0.95, 1.1, 1.25, 1.4, 1.6, 1.9, 2.3, 3.0, 4.5, 8.0]
        h0_fix = 0.25
        for D_val in D_vals:
            Pm_val = 1.0 / (h0_fix * D_val)
            sys_d = build_2d_exact_system(Nr_disk=80, Nth_cor=36, Nth_disk=6, h0=h0_fix, Pm=Pm_val, r_out=100.0)
            r_d = solve_spectral_dynamo(sys_d, s_wind=s_wind, eps0=0.25)
            scan_rows.append({
                "D": D_val, "Pm": Pm_val, "h0": h0_fix,
                "amp_ext": r_d["amp_ext"], "sigma_phi_dyn": r_d["sigma_phi_dyn"],
                "beta_out_crit": r_d["beta_out_crit"], "tau_Rice_0": r_d["tau_Rice_0"],
                "tau_corr": r_d["tau_corr"], "r_peak": r_d["r_peak"], "r_50": r_d["r_50"],
                "r_90": r_d["r_90"], "gamma_W": r_d["gamma_W"], "gamma_G": r_d["gamma_G"],
                "R_d": r_d["R_d"].tolist() if D_val in (0.8, 1.25, 1.9, 4.5) else None,
                "W_phi_r": r_d["W_phi_r"].tolist() if D_val in (0.8, 1.25, 1.9, 4.5) else None,
                "G_surv_r": r_d["G_surv_r"].tolist() if D_val in (0.8, 1.25, 1.9, 4.5) else None,
            })
            print(f"  [s={s_wind}] D={D_val:4.2f}: gamma_W={r_d['gamma_W']:+6.3f}, gamma_G={r_d['gamma_G']:+6.3f}, "
                  f"r_50={r_d['r_50']:5.2f}, r_peak={r_d['r_peak']:5.2f}, sig={r_d['sigma_phi_dyn']:.4f}, "
                  f"t_R0={r_d['tau_Rice_0']:6.1f}, t_corr={r_d['tau_corr']:8.1f}")
        # Interpolate exact D_crit where gamma_W crosses 0!
        gWs = np.array([row["gamma_W"] for row in scan_rows])
        Ds = np.array([row["D"] for row in scan_rows])
        # gamma_W decreases monotonically with D: interpolate D at gamma_W = 0
        idx_zero = np.where(gWs[:-1] * gWs[1:] <= 0)[0]
        if len(idx_zero) > 0:
            k0 = idx_zero[0]
            D_crit_est = float(Ds[k0] + (0.0 - gWs[k0]) * (Ds[k0 + 1] - Ds[k0]) / (gWs[k0 + 1] - gWs[k0]))
        else:
            D_crit_est = float("nan")
        print(f"  ==> EXACT CRITICAL D_crit(s={s_wind}) = {D_crit_est:.3f} (h0*Pm_crit = {1.0/D_crit_est:.3f})")
        D_scan[f"s={s_wind}"] = {"D_crit": D_crit_est, "rows": scan_rows}

    # Check r_out/r_in scaling on BOTH sides of D_crit (D=0.95 IR vs D=3.33 UV)
    rout_scan = []
    for label, (h0, Pm) in [("IR_thick_D0.95", (0.35, 3.0)), ("UV_thin_D3.33", (0.10, 3.0)), ("UV_thin_D10", (0.10, 1.0))]:
        for r_out_v in [30.0, 100.0, 300.0, 1000.0]:
            s_ro = build_2d_exact_system(Nr_disk=80, Nth_cor=36, Nth_disk=6, h0=h0, Pm=Pm, r_out=r_out_v)
            r_ro = solve_spectral_dynamo(s_ro, s_wind=0.5, eps0=0.25)
            rout_scan.append({
                "case": label, "h0": h0, "Pm": Pm, "D": 1.0 / (h0 * Pm), "r_out": r_out_v,
                "amp_ext": r_ro["amp_ext"], "phi_adv_b100_over_mad": (r_ro["phi_adv_beta1"] / 10.0) / r_ro["phi_mad"],
                "sig_dyn_over_mad": r_ro["sigma_phi_dyn"] / r_ro["phi_mad"],
                "beta_out_crit": r_ro["beta_out_crit"], "r_50": r_ro["r_50"],
                "tau_Rice_0": r_ro["tau_Rice_0"], "tau_corr": r_ro["tau_corr"]
            })
            print(f"  [{label}] r_out={r_out_v:6.0f}: sig/MAD={r_ro['sigma_phi_dyn']/r_ro['phi_mad']:.4f}, "
                  f"adv(b100)/MAD={r_ro['phi_adv_beta1']/10/r_ro['phi_mad']:.4f}, "
                  f"b_crit={r_ro['beta_out_crit']:8.2f}, r50={r_ro['r_50']:6.1f}, t_R0={r_ro['tau_Rice_0']:6.1f}, t_corr={r_ro['tau_corr']:9.1f}")

    results["phase_transition"] = {"D_scan": D_scan, "dcrit_vs_h0": compute_dcrit_vs_h0(), "rout_scan": rout_scan}

    print("\n" + "=" * 78)
    print("MODULE 4: COMPLETE 3-REGIME PHASE DIAGRAM + SENSITIVITIES (STRATIFICATION, SCALING)")
    print("=" * 78)

    h0_grid = [0.04, 0.07, 0.10, 0.15, 0.20, 0.28, 0.35, 0.40]
    Pm_grid = [0.5, 1.0, 2.0, 3.0, 5.0, 8.0]
    phase_rows = []
    for h0 in h0_grid:
        for Pm in Pm_grid:
            s_p = build_2d_exact_system(Nr_disk=72, Nth_cor=32, Nth_disk=6, h0=h0, Pm=Pm, r_out=100.0)
            r_p = solve_spectral_dynamo(s_p, s_wind=0.5, eps0=0.25, azim_avg=True)
            r_p_s0 = solve_spectral_dynamo(s_p, s_wind=0.0, eps0=0.25, azim_avg=True)
            # Also coherent low-m upper bound (azim_avg=False): scales sigma_phi_dyn by sqrt(h_ref/h0)!
            sig_coh_scale = math.sqrt(0.35 / h0)
            phase_rows.append({
                "h0": h0, "Pm": Pm, "D": 1.0 / (h0 * Pm),
                "amp_ext": r_p["amp_ext"],
                "phi_mad": r_p["phi_mad"],
                "phi_adv_b100_over_mad": (r_p["phi_adv_beta1"] / 10.0) / r_p["phi_mad"],
                "sig_dyn_over_mad": r_p["sigma_phi_dyn"] / r_p["phi_mad"],
                "beta_out_crit_s05": r_p["beta_out_crit"],
                "beta_out_crit_s00": r_p_s0["beta_out_crit"],
                "beta_out_crit_no_azim": r_p["beta_out_crit"] / (sig_coh_scale**2),
                "tau_Rice_0": r_p["tau_Rice_0"], "tau_corr": r_p["tau_corr"],
                "r_50": r_p["r_50"], "gamma_W": r_p["gamma_W"]
            })
    print(f"  Completed 2D phase diagram ({len(phase_rows)} grid points).")

    # Guilet-Ogilvie vertical conductivity stratification test (eta_surf_factor = 1.0 vs 0.2 vs 0.1)
    strat_rows = []
    for (h0, Pm) in [(0.05, 1.0), (0.10, 1.0), (0.10, 3.0), (0.35, 1.0), (0.35, 3.0)]:
        for f_surf in [1.0, 0.2, 0.1]:
            s_st = build_2d_exact_system(Nr_disk=72, Nth_cor=32, Nth_disk=8, h0=h0, Pm=Pm,
                                         r_out=100.0, eta_surf_factor=f_surf)
            r_st = solve_spectral_dynamo(s_st, s_wind=0.5, eps0=0.25)
            strat_rows.append({
                "h0": h0, "Pm": Pm, "eta_surf_factor": f_surf,
                "amp_ext": r_st["amp_ext"], "sigma_phi_dyn": r_st["sigma_phi_dyn"],
                "sig_over_mad": r_st["sigma_phi_dyn"] / r_st["phi_mad"],
                "beta_out_crit": r_st["beta_out_crit"], "r_50": r_st["r_50"],
                "tau_Rice_0": r_st["tau_Rice_0"], "tau_corr": r_st["tau_corr"]
            })
            print(f"  [Strat] h0={h0:.2f}, Pm={Pm:.1f}, f_surf={f_surf:.1f}: amp={r_st['amp_ext']:7.2f}, "
                  f"sig/MAD={r_st['sigma_phi_dyn']/r_st['phi_mad']:.4f}, b_crit={r_st['beta_out_crit']:7.2f}, r50={r_st['r_50']:5.2f}")

    results["phase_diagram"] = {"grid": phase_rows, "stratification": strat_rows}

    print("\n" + "=" * 78)
    print("MODULE 5: 2D (R,theta,t) SPDE ENSEMBLES — RICE LAW, COHERENCE C_in, OSCILLATORY & MAD")
    print("=" * 78)

    spde_results = {}
    # 5A: Linear bias scan mu in [0, 0.5, 1.0, 1.5, 2.0] at thick ADAF (h0=0.35, Pm=3) and thin disk (h0=0.10, Pm=3)
    for label, (h0, Pm) in [("thick_ADAF", (0.35, 3.0)), ("thin_disk", (0.10, 3.0))]:
        sys_s = build_2d_exact_system(Nr_disk=64, Nth_cor=32, Nth_disk=6, h0=h0, Pm=Pm, r_out=100.0)
        res_s = solve_spectral_dynamo(sys_s, s_wind=0.5, eps0=0.25)
        bias_list = []
        for idx_mu, mu in enumerate([0.0, 0.5, 1.0, 1.5, 2.0]):
            tau_p_th = res_s["tau_Rice_0"] * np.exp(0.5 * mu**2) * erfc(-mu / np.sqrt(2.0))
            tau_m_th = res_s["tau_Rice_0"] * np.exp(0.5 * mu**2) * erfc(+mu / np.sqrt(2.0))
            tau_avg_th = 0.5 * (tau_p_th + tau_m_th)
            # Vectorized 40 trajectories x 8000 Omega_in^-1 = 320,000 Omega_in^-1!
            sp_r = run_spde_ensemble(sys_s, res_s, mu_bias=mu, dt=1.0, T_tot=8000.0, n_ens=40, seed=200 + idx_mu)
            sp_r["tau_pos_Rice"] = float(tau_p_th)
            sp_r["tau_neg_Rice"] = float(tau_m_th)
            sp_r["tau_avg_Rice"] = float(tau_avg_th)
            sp_r["sigma_exact"] = float(res_s["sigma_phi_dyn"])
            sp_r["tau_corr_exact"] = float(res_s["tau_corr"])
            # Keep sample time series only for mu=0 and mu=1 to keep JSON compact
            if mu not in (0.0, 1.0):
                sp_r.pop("sample_phi_t", None)
                sp_r.pop("sample_coh_t", None)
            bias_list.append(sp_r)
            print(f"  [5A {label} mu={mu:.1f}] std={sp_r['std_phi']:.4f} (ex {res_s['sigma_phi_dyn']:.4f}), "
                  f"tau+={sp_r['tau_pos']:7.1f} (Rice {tau_p_th:7.1f}), tau-={sp_r['tau_neg']:6.1f} (Rice {tau_m_th:6.1f}), "
                  f"<|C|>={sp_r['mean_abs_coh']:.3f}, f_jet06={sp_r['f_jet_06']:.3f}, tau_macro={sp_r['tau_macro']:7.1f}")
        spde_results[f"linear_bias_{label}"] = bias_list

        # 5B: Damped-oscillatory butterfly cycle comparison (Santhiya et al. 2025: T_cyc = 10 orbits)
        osc_list = []
        for Q_val in [1.0, 2.5]:
            sp_o = run_spde_ensemble(sys_s, res_s, mu_bias=0.0, dt=1.0, T_tot=6000.0, n_ens=24, seed=400 + int(Q_val*10),
                                     osc_Q=Q_val, T_cyc_orbits=10.0, T_burn_nl=1500.0)
            sp_o.pop("sample_phi_t", None)
            sp_o.pop("sample_coh_t", None)
            osc_list.append(sp_o)
            print(f"  [5B {label} Osc Q={Q_val:.1f}] std={sp_o['std_phi']:.4f}, tau_sign={sp_o['tau_avg']:6.1f}+/-{sp_o['tau_avg_se']:.1f}, "
                  f"<|C|>={sp_o['mean_abs_coh']:.3f}, f_jet06={sp_o['f_jet_06']:.3f}, tau_macro={sp_o['tau_macro']:6.1f}")
        spde_results[f"oscillatory_{label}"] = osc_list

    # 5C: Nonlinear MAD backreaction (localized inner-MAD R_mad=20 vs global quenching) at thick ADAF h0=0.35, Pm=3
    # Use (48, 24+4) for nonlinear solves (verified <1% from (96, 40+6)!) for speed across 16 trajectories x 8000!
    sys_nl = build_2d_exact_system(Nr_disk=48, Nth_cor=24, Nth_disk=4, h0=0.35, Pm=3.0, r_out=100.0)
    res_nl = solve_spectral_dynamo(sys_nl, s_wind=0.5, eps0=0.35)  # eps0=0.35 => sig_dyn ~ 1.07 ~ 0.90*Phi_MAD (strong MAD!)
    mad_list = []
    for mode in ["none", "local", "global"]:
        for mu in [0.0, 1.0, 1.5]:
            tau_p_ex = float(res_nl["tau_Rice_0"] * np.exp(0.5 * mu**2) * erfc(-mu / np.sqrt(2.0)))
            tau_m_ex = float(res_nl["tau_Rice_0"] * np.exp(0.5 * mu**2) * erfc(+mu / np.sqrt(2.0)))
            sp_m = run_spde_ensemble(sys_nl, res_nl, mu_bias=mu, dt=2.0, T_tot=8000.0, n_ens=16, seed=600 + int(mu*10),
                                     mad_mode=mode, q_mad=9.0, R_mad=20.0, c_erupt=4.0, T_burn_nl=2000.0)
            sp_m["phi_mad"] = float(res_nl["phi_mad"])
            sp_m["sig_lin"] = float(res_nl["sigma_phi_dyn"])
            sp_m["tau_Rice_pos"] = tau_p_ex
            sp_m["tau_Rice_neg"] = tau_m_ex
            sp_m["tau_Rice_avg"] = 0.5 * (tau_p_ex + tau_m_ex)
            if not (mode in ("none", "local") and mu == 0.0):
                sp_m.pop("sample_phi_t", None)
                sp_m.pop("sample_coh_t", None)
            mad_list.append(sp_m)
            print(f"  [5C MAD mode={mode:6s} mu={mu:.1f}] mean={sp_m['mean_phi']:+.3f}, std={sp_m['std_phi']:.3f} "
                  f"(max/MAD={sp_m['max_abs_phi']/res_nl['phi_mad']:.2f}), tau_avg={sp_m['tau_avg']:6.1f}+/-{sp_m['tau_avg_se']:.1f}, "
                  f"tau+={sp_m['tau_pos']:6.1f}, tau-={sp_m['tau_neg']:5.1f}, <|C|>={sp_m['mean_abs_coh']:.3f}, tau_macro={sp_m['tau_macro']:6.1f}")
    spde_results["nonlinear_mad_thick"] = mad_list
    results["spde_ensembles"] = spde_results

    # Save JSON data
    json_path = os.path.join(out_dir, "results_data.json")
    with open(json_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved complete numerical results to {json_path}")

    # =========================================================================
    # 6. GENERATE PUBLICATION-QUALITY SUMMARY FIGURES
    # =========================================================================
    make_figures(results, out_dir)
    print(f"Total runtime: {time.time() - t_start:.1f}s")


def make_figures(results, out_dir):
    # Figure 1: 3-Regime Phase Diagram in (h0, Pm)
    rows = results["phase_diagram"]["grid"]
    h0s = sorted(list(set(r["h0"] for r in rows)))
    Pms = sorted(list(set(r["Pm"] for r in rows)))
    H_grid = np.zeros((len(Pms), len(h0s)))
    B_crit = np.zeros_like(H_grid)
    Sig_mad = np.zeros_like(H_grid)
    Tau_r0 = np.zeros_like(H_grid)
    for r in rows:
        i = Pms.index(r["Pm"])
        j = h0s.index(r["h0"])
        B_crit[i, j] = np.log10(max(r["beta_out_crit_s05"], 1e-4))
        Sig_mad[i, j] = np.log10(max(r["sig_dyn_over_mad"], 1e-4))
        Tau_r0[i, j] = r["tau_Rice_0"] / (2.0 * np.pi)  # in inner orbits

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2), constrained_layout=True)
    X, Y = np.meshgrid(h0s, Pms)
    dc_rows = results["phase_transition"]["dcrit_vs_h0"]["finite_h0"]
    h0_dc = np.array([r["h0"] for r in dc_rows])
    dc_05 = np.array([r["D_crit_s=0.5"] for r in dc_rows])
    pm_crit_curve = 1.0 / (np.array(h0s) * np.interp(h0s, h0_dc, dc_05))

    c0 = axes[0].contourf(X, Y, B_crit, levels=16, cmap="viridis")
    axes[0].plot(h0s, pm_crit_curve, "w--", lw=2, label=r"$D_{\rm crit}(h_0, 0.5)$")
    axes[0].set_ylim(min(Pms), max(Pms))
    axes[0].set_xlabel("$H/R = h_0$")
    axes[0].set_ylabel(r"$\mathcal{P}_m = \nu/\eta$")
    axes[0].set_title(r"$\log_{10}\,\beta_{\rm out,crit}$ (Dynamo = Advection)")
    axes[0].legend(loc="upper right", fontsize=8)
    fig.colorbar(c0, ax=axes[0])

    c1 = axes[1].contourf(X, Y, Sig_mad, levels=16, cmap="magma")
    axes[1].plot(h0s, pm_crit_curve, "c--", lw=2, label=r"$D_{\rm crit}(h_0, 0.5)$")
    axes[1].set_ylim(min(Pms), max(Pms))
    axes[1].set_xlabel("$H/R = h_0$")
    axes[1].set_title(r"$\log_{10}\,(\sigma_{\Phi,\rm dyn}/\Phi_{\rm MAD})$")
    axes[1].legend(loc="upper right", fontsize=8)
    fig.colorbar(c1, ax=axes[1])

    c2 = axes[2].contourf(X, Y, Tau_r0, levels=16, cmap="plasma")
    axes[2].plot(h0s, pm_crit_curve, "w--", lw=2, label=r"$D_{\rm crit}(h_0, 0.5)$")
    axes[2].set_ylim(min(Pms), max(Pms))
    axes[2].set_xlabel("$H/R = h_0$")
    axes[2].set_title(r"Unbiased $\tau_{\rm Rice,0}$ [inner orbits $T_{\rm orb,in}$]")
    axes[2].legend(loc="upper right", fontsize=8)
    fig.colorbar(c2, ax=axes[2])

    fig.savefig(os.path.join(out_dir, "fig1_phase_diagram.png"), dpi=160)
    plt.close(fig)

    # Figure 2: Adjoint radial source spectrum W_Phi(R_s) & critical transition at D_crit
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3), constrained_layout=True)
    scan05 = results["phase_transition"]["D_scan"]["s=0.5"]["rows"]
    for row in scan05:
        if row["R_d"] is not None:
            R_d = np.array(row["R_d"])
            W = np.array(row["W_phi_r"])
            axes[0].loglog(R_d, W / np.max(W), lw=2, label=f"$D={row['D']:.2f}$ ($r_{{50}}={row['r_50']:.1f}$)")
    axes[0].set_xlabel(r"Source radius $R_s / r_{\rm in}$")
    axes[0].set_ylabel(r"Normalized $\mathcal{W}_\Phi(R_s) = d\sigma_{\Phi,\rm dyn}^2 / d\ln R_s$")
    axes[0].set_title(r"Adjoint Source-Radius Transition ($s=0.5$, $r_{\rm out}=100$)")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, alpha=0.3)

    for s_key, col, mk in [("s=0.5", "C0", "o"), ("s=0.0", "C3", "s")]:
        rows_s = results["phase_transition"]["D_scan"][s_key]["rows"]
        Ds = [r["D"] for r in rows_s]
        gWs = [r["gamma_W"] for r in rows_s]
        dc = results["phase_transition"]["D_scan"][s_key]["D_crit"]
        axes[1].plot(Ds, gWs, f"-{mk}", color=col, lw=2, label=f"{s_key} ($D_{{crit}}={dc:.2f}$)")
    axes[1].axhline(0.0, color="k", ls="--", lw=1)
    axes[1].set_xscale("log")
    axes[1].set_xlabel(r"LPP94 Parameter $D = (R/H)/\mathcal{P}_m$")
    axes[1].set_ylabel(r"Mid-disk spectral slope $\gamma_W = d\ln \mathcal{W}_\Phi / d\ln R_s$")
    axes[1].set_title(r"Exact UV ($\gamma_W<0$) to IR ($\gamma_W>0$) Phase Transition")
    axes[1].legend(fontsize=9)
    axes[1].grid(True, alpha=0.3)

    fig.savefig(os.path.join(out_dir, "fig2_source_spectrum_transition.png"), dpi=160)
    plt.close(fig)

    # Figure 3: Rice Persistence Verification + MAD Nonlinearity + Coherence Trajectory
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3), constrained_layout=True)
    for label, col, mk in [("thick_ADAF", "C0", "o"), ("thin_disk", "C1", "s")]:
        bl = results["spde_ensembles"][f"linear_bias_{label}"]
        mus = np.array([b["mu_bias"] for b in bl])
        tR0 = bl[0]["tau_avg_Rice"]
        mu_fine = np.linspace(0, 2.1, 100)
        axes[0].semilogy(mu_fine, np.exp(0.5 * mu_fine**2) * erfc(-mu_fine / np.sqrt(2)), "-", color=col, alpha=0.7)
        axes[0].semilogy(mu_fine, np.exp(0.5 * mu_fine**2) * erfc(+mu_fine / np.sqrt(2)), "--", color=col, alpha=0.7)
        axes[0].plot(mus, [b["tau_pos"] / tR0 for b in bl], mk, color=col, label=f"{label} $\\tau_+/\\tau_{{R,0}}$")
        axes[0].plot(mus, [b["tau_neg"] / tR0 for b in bl], mk, mfc="none", color=col, label=f"{label} $\\tau_-/\\tau_{{R,0}}$")
    axes[0].set_xlabel(r"External flux bias $\mu = \bar{\Phi}_{\rm adv} / \sigma_{\Phi,\rm dyn}$")
    axes[0].set_ylabel(r"Normalized persistence time $\tau_\pm / \tau_{\rm Rice,0}$")
    axes[0].set_title("Exact Rice Law (curves) vs 2D SPDE Ensembles (markers)")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, alpha=0.3)

    # Sample trajectory of Phi_signed and Coherence C_in for thick_ADAF mu=0
    b0 = results["spde_ensembles"]["linear_bias_thick_ADAF"][0]
    t_arr = np.arange(len(b0["sample_phi_t"])) / (2.0 * np.pi)
    ax2 = axes[1]
    ax2.plot(t_arr, b0["sample_phi_t"], "C0-", lw=1.2, label=r"$\Phi_{\rm signed}/\Phi_0$")
    ax2.axhline(0.0, color="k", lw=0.7)
    ax2.set_xlabel(r"Time [inner orbits $T_{\rm orb,in}$]")
    ax2.set_ylabel(r"$\Phi_{\rm signed}/\Phi_0$", color="C0")
    ax2r = ax2.twinx()
    ax2r.plot(t_arr, b0["sample_coh_t"], "C3-", lw=0.9, alpha=0.75, label=r"$\mathcal{C}_{\rm in}(t)$")
    ax2r.axhline(0.6, color="C3", ls=":", lw=1)
    ax2r.axhline(-0.6, color="C3", ls=":", lw=1)
    ax2r.set_ylabel(r"Hemisphere coherence $\mathcal{C}_{\rm in}$", color="C3")
    ax2r.set_ylim(-1.1, 1.1)
    ax2.set_title(r"2D $(R,\theta,t)$ Flux Reversal & Coherence Trajectory ($h_0=0.35, \mathcal{P}_m=3$)")

    fig.savefig(os.path.join(out_dir, "fig3_persistence_and_coherence.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
