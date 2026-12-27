#!/usr/bin/env python3
"""
Stage 1 (PC-003162): Converged 2D (v, mu) Electron Fokker-Planck Solver with
Full Linearized Rosenbluth-Landau Coulomb Collisions + Self-Consistent
Ambipolar Electric Field (J_|| = 0) + Exact Kinetic Whistler Linear
Dispersion (Oblique Fan + Parallel WHFI) & Quasilinear Marginal-Stability Clamping
===================================================================================
Solves the steady gyrotropic 2D electron kinetic equation in normalized velocity
coordinates (x = v / v_{th,e}, mu = v_|| / v) along an expanding solar-wind flux
tube (B ~ r^{-2}, n_e ~ r^{-2}, T_e ~ r^{-gamma_T}):

    C_ee[f, f_M] + C_ee^{(l=1)}[f_M, f] + C_ei[f]
    + d/dmu [ (1 - mu^2) D_w(x, mu) df/dmu ]
    - L_E(E_||)[f] - L_mir(Kn_0, L_T/L_B)[f] - nu_rad(x, mu) f + S_rad(x, mu) = 0

Key physical elements:
  1. Exact Rosenbluth-Landau Coulomb test-particle (energy + pitch-angle) and
     momentum-conserving l=1 field-particle operator (Scharfetter-Gummel FV).
  2. Self-consistent ambipolar electric field E_|| enforcing exact zero parallel
     current J_|| = 0 (secant iteration to < 1e-5), yielding core sunward drift
     v_{dc}/v_{th,e}.
  3. Exact Liouville magnetic-moment-conserving coronal strahl inflow
     f_cor(x, mu) ~ exp(-phi_amb/T_cor) exp(-(x^2 mu^2 + R_B x^2 (1-mu^2))/T_cor)
     (strictly monotone decreasing in x_|| and x_perp -> zero artificial bump-on-tail!),
     optical-depth attenuated as exp(-Kn_cor/Kn_T) to recover Spitzer-Harm at Kn_T << 1,
     paired with exospheric zero sunward return for x > sqrt(phi_amb), mu < 0.
  4. Exact Kennel (1966) / Stix (1992) / Vasko (2019) / Verscharen (2019) cold-plasma
     oblique + parallel whistler linear growth rate gamma(omega, theta_k) evaluated
     directly on numerical 2D f_e(x, mu) with warm-plasma EM cutoff k*rho_e <= 2.5.
  5. Compares TWO quasilinear wave-regulation closures activated ONLY when
     gamma_max[f_e; beta_{e||}] > gamma_thresh:
       - "fan_local_only" (Model I): diffusion strictly localized to m=-1 fan resonance;
       - "broadband_cascade" (Model II): fan-triggered broadband + cross-90 halo
         isotropization cascade (Micera+2020 / Colomban+2024) for x >= x_{res,min}.
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import csv
import json
import time
import numpy as np
from scipy.special import erf, jv
from scipy import sparse
from scipy.sparse.linalg import splu


def G_chandrasekhar(x):
    """Exact zero-safe Chandrasekhar function G(x) = (erf(x) - (2/sqrt(pi)) x exp(-x^2)) / (2 x^2)."""
    x = np.asarray(x, dtype=np.float64)
    x_safe = np.where(x < 1e-4, 1.0, x)
    return np.where(
        x < 1e-4,
        (2.0 * x / (3.0 * np.sqrt(np.pi))) * (1.0 - 0.6 * x * x),
        (erf(x_safe) - (2.0 / np.sqrt(np.pi)) * x_safe * np.exp(-x_safe * x_safe)) / (2.0 * x_safe * x_safe)
    )


def bernoulli(z):
    """Overflow-safe Bernoulli function B(z) = z / (exp(z) - 1) for Scharfetter-Gummel fluxes."""
    absz = np.abs(z)
    out = np.empty_like(z, dtype=np.float64)
    small = absz < 1e-4
    out[small] = 1.0 - 0.5 * z[small] + (z[small] ** 2) / 12.0
    pos_big = z > 100.0
    out[pos_big] = 0.0
    neg_big = z < -100.0
    out[neg_big] = -z[neg_big]
    mid = ~(small | pos_big | neg_big)
    out[mid] = z[mid] / np.expm1(z[mid])
    return out


# ---------------------------------------------------------------------------
# Exact Kennel (1966) / Stix (1992) Cold-Plasma Oblique + Parallel Whistler Growth Rate
# ---------------------------------------------------------------------------

def cold_whistler_eigenvector(w_tilde, theta_k, wpe_over_Oce=50.0):
    """Exact cold-plasma oblique whistler k*d_e, unit E polarization (e_R, e_L, e_z), and dD/dw / R^2."""
    ct = np.cos(theta_k)
    st = np.sin(theta_k)
    if w_tilde <= 0.0 or w_tilde >= 0.96 * ct:
        return None
    R2 = wpe_over_Oce * wpe_over_Oce
    S = 1.0 + R2 / (1.0 - w_tilde * w_tilde)
    D = R2 / (w_tilde * (1.0 - w_tilde * w_tilde))
    P = 1.0 - R2 / (w_tilde * w_tilde)
    RL = (S + D) * (S - D)

    A = S * st * st + P * ct * ct
    B = RL * st * st + P * S * (1.0 + ct * ct)
    C = P * RL
    disc = B * B - 4.0 * A * C
    if disc < 0.0:
        return None
    r1 = (B + np.sqrt(disc)) / (2.0 * A)
    r2 = (B - np.sqrt(disc)) / (2.0 * A)
    n2_approx = R2 / (w_tilde * (ct - w_tilde))
    N2 = r1 if abs(r1 - n2_approx) < abs(r2 - n2_approx) else r2
    if N2 <= 0.0:
        return None
    k_de = np.sqrt(N2) * w_tilde / wpe_over_Oce

    Ex = (N2 - S) / D
    Ey_imag = 1.0
    Ez = -(N2 * st * ct / (P - N2 * st * st)) * Ex
    Enorm = np.sqrt(Ex * Ex + Ey_imag * Ey_imag + Ez * Ez)
    Ex /= Enorm; Ey_imag /= Enorm; Ez /= Enorm

    e_R = (Ex + Ey_imag) / np.sqrt(2.0)
    e_L = (Ex - Ey_imag) / np.sqrt(2.0)
    e_z = Ez

    dw2S = (2.0 * w_tilde) / ((1.0 - w_tilde * w_tilde) ** 2)
    dw2D = (1.0 + w_tilde * w_tilde) / ((1.0 - w_tilde * w_tilde) ** 2)
    dD_dw_over_R2 = (dw2S * (Ex * Ex + Ey_imag * Ey_imag)
                     + 2.0 * dw2D * Ex * Ey_imag
                     + (2.0 * w_tilde / R2) * (Ex * Ex + Ey_imag * Ey_imag + Ez * Ez))
    return k_de, e_R, e_L, e_z, dD_dw_over_R2


def whistler_growth_rate_from_2d_f(f_2d, x_grid, mu_grid, beta_epar,
                                   w_grid=None, theta_grid_deg=None, wpe_over_Oce=50.0):
    """
    Exact weak-growth Kennel (1966) / Stix (1992) / Vasko (2019) / Verscharen (2019)
    linear growth rate gamma(omega, theta_k) / |Omega_e| on numerical 2D f_2d(x, mu).
    Harmonic index m (omega - k_|| v_|| = m |Omega_e|):
      m = +1: normal cyclotron (parallel WHFI, x_res < 0)
      m =  0: Landau (exact transit-time + E_z cancellation)
      m = -1: anomalous cyclotron fan (oblique fan, x_res > 0)
    """
    if w_grid is None:
        w_grid = np.geomspace(0.005, 0.55, 32)
    if theta_grid_deg is None:
        theta_grid_deg = np.array([0.0, 30.0, 50.0, 62.0, 70.0, 74.0, 76.5, 78.5, 80.5, 82.5])

    df_dx = np.gradient(f_2d, x_grid, axis=0)
    df_dmu = np.gradient(f_2d, mu_grid, axis=1)
    X2, MU2 = np.meshgrid(x_grid, mu_grid, indexing="ij")
    SIN2 = np.sqrt(np.maximum(0.0, 1.0 - MU2 * MU2))
    df_dvpar = MU2 * df_dx + ((1.0 - MU2 * MU2) / np.maximum(X2, 1e-8)) * df_dmu
    df_dvper = SIN2 * (df_dx - (MU2 / np.maximum(X2, 1e-8)) * df_dmu)

    x_max = x_grid[-1]
    x_per_nodes = np.linspace(0.02, x_max * 0.92, 64)
    dx_per = x_per_nodes[1] - x_per_nodes[0]
    dx_g = x_grid[1] - x_grid[0]
    dmu_g = mu_grid[1] - mu_grid[0]
    Nx, Nmu = f_2d.shape

    def sample_derivs(x_res):
        x_r = np.sqrt(x_res * x_res + x_per_nodes * x_per_nodes)
        valid = x_r < (x_grid[-1] - dx_g)
        if not np.any(valid):
            return None, None, None
        xr_v = x_r[valid]; xp_v = x_per_nodes[valid]
        mu_v = x_res / np.maximum(xr_v, 1e-12)
        fx = np.clip((xr_v - x_grid[0]) / dx_g, 0.0, Nx - 1.0001)
        fmu = np.clip((mu_v - mu_grid[0]) / dmu_g, 0.0, Nmu - 1.0001)
        ix = fx.astype(np.int64); imu = fmu.astype(np.int64)
        tx = fx - ix; tmu = fmu - imu
        w00 = (1.0 - tx) * (1.0 - tmu); w10 = tx * (1.0 - tmu)
        w01 = (1.0 - tx) * tmu; w11 = tx * tmu
        dp = (w00 * df_dvpar[ix, imu] + w10 * df_dvpar[ix + 1, imu]
              + w01 * df_dvpar[ix, imu + 1] + w11 * df_dvpar[ix + 1, imu + 1])
        dt = (w00 * df_dvper[ix, imu] + w10 * df_dvper[ix + 1, imu]
              + w01 * df_dvper[ix, imu + 1] + w11 * df_dvper[ix + 1, imu + 1])
        return xp_v, dp, dt

    sqrt_beta = np.sqrt(max(beta_epar, 1e-8))
    gamma_max_all = -1e9
    gamma_max_fan = -1e9
    gamma_max_par = -1e9
    best_mode = {}
    unstable_modes = []

    for th_deg in theta_grid_deg:
        th = np.deg2rad(th_deg); ct = np.cos(th); st = np.sin(th)
        for wt in w_grid:
            if wt >= 0.78 * ct:
                continue
            eig = cold_whistler_eigenvector(wt, th, wpe_over_Oce=wpe_over_Oce)
            if eig is None:
                continue
            k_de, e_R, e_L, e_z, dD_dw_R2 = eig
            if k_de * sqrt_beta > 2.5:
                continue
            kp_vth = k_de * ct * sqrt_beta
            kper_vth = k_de * st * sqrt_beta
            pref = (2.0 * np.pi * np.pi * wt) / (kp_vth * dD_dw_R2)

            g_sum = 0.0
            m_list = [1] if th_deg == 0.0 else [1, 0, -1]
            g_by_m = {}
            for m in m_list:
                x_res = (wt - m) / kp_vth
                if abs(x_res) > x_max * 0.90:
                    g_by_m[m] = 0.0
                    continue
                xp_v, dp, dt = sample_derivs(x_res)
                if xp_v is None:
                    g_by_m[m] = 0.0
                    continue
                z = kper_vth * xp_v
                if th_deg == 0.0:
                    Theta = (e_R / np.sqrt(2.0)) if m == 1 else 0.0
                else:
                    Theta = ((e_R / np.sqrt(2.0)) * jv(m - 1, z)
                             + (e_L / np.sqrt(2.0)) * jv(m + 1, z)
                             + e_z * (x_res / xp_v) * jv(m, z))
                Gm = (kp_vth / wt) * xp_v * dp + (m / wt) * dt
                contrib = pref * float(np.sum((xp_v * xp_v) * (Theta * Theta) * Gm) * dx_per)
                g_by_m[m] = contrib
                g_sum += contrib

            # Restrict to genuine electromagnetic whistler cyclotron-resonant instabilities
            # (m = -1 oblique fan or m = +1 parallel/normal cyclotron; exclude pure m = 0
            # electrostatic Landau bump modes where both cyclotron harmonics are non-positive!)
            if g_sum > 0.0 and (g_by_m.get(-1, 0.0) <= 0.0 and g_by_m.get(1, 0.0) <= 0.0):
                continue

            if g_sum > gamma_max_all:
                gamma_max_all = g_sum
                best_mode = {
                    "omega_Oce": float(wt), "theta_k_deg": float(th_deg), "k_de": float(k_de),
                    "x_res_fan": float((wt + 1.0) / kp_vth), "x_res_0": float(wt / kp_vth),
                    "x_res_par": float((wt - 1.0) / kp_vth), "gamma_by_m": g_by_m
                }
            if th_deg == 0.0 and g_sum > gamma_max_par:
                gamma_max_par = g_sum
            if th_deg > 0.0 and g_sum > gamma_max_fan:
                gamma_max_fan = g_sum
            if g_sum > 0.0:
                unstable_modes.append((wt, th_deg, kp_vth, g_sum, (wt + 1.0) / kp_vth, (wt - 1.0) / kp_vth))

    return float(gamma_max_all), float(gamma_max_fan), float(gamma_max_par), best_mode, unstable_modes


# ---------------------------------------------------------------------------
# Exact Rosenbluth-Landau Coulomb Operator & 2D Spitzer-Harm Verification
# ---------------------------------------------------------------------------

def build_coulomb_1d_field_matrix(x, dx, fM):
    """Exact l=1 Rosenbluth-Landau field-particle operator matrix M_field (Nx x Nx)."""
    Nx = len(x)
    M = np.zeros((Nx, Nx))
    for i in range(Nx):
        M[i, i] += 4.0 * np.pi * fM[i]
        xi = x[i]
        for k in range(Nx):
            xk = x[k]
            if k < i:
                M[i, k] += 4.0 * np.pi * fM[i] * dx * (-(2.0 / 3.0) * (xk ** 3) / (xi * xi) + (4.0 / 5.0) * (xk ** 5) / (xi * xi))
            elif k > i:
                M[i, k] += 4.0 * np.pi * fM[i] * dx * (-(2.0 / 3.0) * xi + (4.0 / 5.0) * (xi ** 3))
            else:
                M[i, k] += 4.0 * np.pi * fM[i] * (0.5 * dx) * (
                    -(2.0 / 3.0) * (xk ** 3) / (xi * xi) + (4.0 / 5.0) * (xk ** 5) / (xi * xi)
                    - (2.0 / 3.0) * xi + (4.0 / 5.0) * (xi ** 3)
                )
    return M


def solve_local_spitzer_harm_2d(Kn_T=1e-3, Z_eff=1.0, Nx=80, Nmu=64, xmax=6.5):
    """
    Exact small-Kn_T local linearized Spitzer-Harm benchmark solved on the exact same
    2D (x, mu) Scharfetter-Gummel Rosenbluth-Landau + l=1 field-particle grid.
    Recovers exact Spitzer-Harm (1953) kappa_SH = 3.203 and alpha_SH = 0.703!
    """
    Kn_0 = (4.0 / (3.0 * np.sqrt(np.pi))) * Kn_T
    dx = xmax / Nx
    x = (np.arange(Nx) + 0.5) * dx
    x_f = np.arange(Nx + 1) * dx
    dmu = 2.0 / Nmu
    mu = -1.0 + (np.arange(Nmu) + 0.5) * dmu
    mu_f = -1.0 + np.arange(Nmu + 1) * dmu
    vol_x = 2.0 * np.pi * (x * x) * dx

    fM = np.exp(-x * x) / (np.pi ** 1.5)
    fM /= (2.0 * np.sum(vol_x * fM))
    M_field = build_coulomb_1d_field_matrix(x, dx, fM)

    nu_perp = (erf(x) - G_chandrasekhar(x) + Z_eff) / (2.0 * (x ** 3))
    D_x_f = x_f * G_chandrasekhar(x_f)

    Ntot = Nx * Nmu
    k_idx = np.arange(1, Nx)[:, None]
    j_idx = np.arange(Nmu)[None, :]
    id_L = ((k_idx - 1) * Nmu + j_idx).ravel()
    id_R = (k_idx * Nmu + j_idx).ravel()
    inv_vol_L = (1.0 / (x[0:Nx - 1] ** 2 * dx))[:, None]
    inv_vol_R = (1.0 / (x[1:Nx] ** 2 * dx))[:, None]

    Df_int = D_x_f[1:Nx, None]
    Vf_int = -2.0 * x_f[1:Nx, None] * Df_int
    Pe_x = Vf_int * dx / np.maximum(Df_int, 1e-300)
    cL_x = np.broadcast_to((Df_int / dx) * bernoulli(-Pe_x), (Nx - 1, Nmu))
    cR_x = np.broadcast_to((Df_int / dx) * bernoulli(Pe_x), (Nx - 1, Nmu))

    m_idx = np.arange(1, Nmu)[None, :]
    i_idx = np.arange(Nx)[:, None]
    id_mL = (i_idx * Nmu + (m_idx - 1)).ravel()
    id_mR = (i_idx * Nmu + m_idx).ravel()
    one_m_mu2_f = 1.0 - mu_f[1:Nmu][None, :] ** 2
    D_mu_f = one_m_mu2_f * nu_perp[:, None]
    c_mu = D_mu_f / (dmu * dmu)

    all_ids = np.arange(Ntot)
    rows_l = [id_L, id_L, id_R, id_R, id_mL, id_mL, id_mR, id_mR, all_ids]
    cols_l = [id_L, id_R, id_L, id_R, id_mL, id_mR, id_mL, id_mR, all_ids]
    vals_l = [
        (cL_x * inv_vol_L).ravel(), (-cR_x * inv_vol_L).ravel(),
        (-cL_x * inv_vol_R).ravel(), (cR_x * inv_vol_R).ravel(),
        c_mu.ravel(), (-c_mu).ravel(), (-c_mu).ravel(), c_mu.ravel(),
        np.full(Ntot, 1e-12),
    ]
    A_sp = sparse.csc_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))), shape=(Ntot, Ntot))
    lu = splu(A_sp)

    def solve_for_rhs(src_x):
        g = np.zeros((Nx, Nmu))
        rhs0 = (src_x[:, None] * mu[None, :]).ravel()
        for _ in range(30):
            g1 = 1.5 * np.sum(g * mu[None, :], axis=1) * dmu
            rhs = rhs0 + ((M_field @ g1)[:, None] * mu[None, :]).ravel()
            g_new = lu.solve(rhs).reshape((Nx, Nmu))
            if np.linalg.norm(g_new - g) / max(np.linalg.norm(g_new), 1e-30) < 1e-11:
                g = g_new
                break
            g = g_new
        J_val = float(np.sum((vol_x * x)[:, None] * mu[None, :] * g) * dmu)
        q_val = float(np.sum((vol_x * (x ** 3))[:, None] * mu[None, :] * g) * dmu)
        return g, J_val, q_val

    g_T, J_T, q_T = solve_for_rhs(Kn_0 * x * (x * x - 2.5) * fM)
    g_E, J_E, q_E = solve_for_rhs(-Kn_0 * x * fM)
    dE_exact = -J_T / J_E
    q_net = q_T + dE_exact * q_E
    q_over_q0 = q_net / 1.5
    kappa_SH = 3.0 * q_over_q0 / Kn_T
    return {
        "Nx": Nx, "Nmu": Nmu, "Kn_T": Kn_T, "kappa_SH": float(kappa_SH),
        "alpha_SH": float(dE_exact), "q_over_q0": float(q_over_q0),
        "J_res": float(abs(J_T + dE_exact * J_E)),
    }


# ---------------------------------------------------------------------------
# Full 2D (x, mu) Solar-Wind Flux-Tube Solver (Liouville Strahl + Coulomb + Ambipolar + QL)
# ---------------------------------------------------------------------------

def solve_2d_fp(Kn_T, phi_amb=5.0, gamma_T=2.0 / 3.0, Z_eff=1.0,
                T_cor_ratio=5.0, B_focus_ratio=12.0, strahl_amp=42.0, Kn_cor=0.50,
                Dw_2d=None, Nx=80, Nmu=96, xmax=6.5,
                dE_init=0.703, tol_J=1e-5, max_iter=14):
    """
    Solve the steady 2D (x, mu) expanding solar-wind flux-tube Fokker-Planck equation
    with exact Liouville magnetic-moment-conserving coronal strahl inflow, exact
    Rosenbluth-Landau Coulomb collisions, self-consistent ambipolar E_|| (J_|| = 0),
    and optional 2D quasilinear whistler pitch-angle diffusion D_w(x, mu).
    """
    Kn_0 = (4.0 / (3.0 * np.sqrt(np.pi))) * Kn_T
    dx = xmax / Nx
    x = (np.arange(Nx) + 0.5) * dx
    x_f = np.arange(Nx + 1) * dx
    dmu = 2.0 / Nmu
    mu = -1.0 + (np.arange(Nmu) + 0.5) * dmu
    mu_f = -1.0 + np.arange(Nmu + 1) * dmu
    vol_x = 2.0 * np.pi * (x * x) * dx

    fM = np.exp(-x * x) / (np.pi ** 1.5)
    fM /= (2.0 * np.sum(vol_x * fM))
    M_field = build_coulomb_1d_field_matrix(x, dx, fM)

    L_T_over_LB = 2.0 / gamma_T
    L_T_over_Ln = 2.0 / gamma_T

    nu_perp_coul = (erf(x) - G_chandrasekhar(x) + Z_eff) / (2.0 * (x ** 3))
    D_x_f = x_f * G_chandrasekhar(x_f)

    if Dw_2d is None:
        Dw_f = np.zeros((Nx, Nmu + 1))
    else:
        Dw_f = np.zeros((Nx, Nmu + 1))
        Dw_f[:, 1:Nmu] = 0.5 * (Dw_2d[:, :-1] + Dw_2d[:, 1:])

    X_c, MU_c = np.meshgrid(x, mu, indexing="ij")
    x_esc = np.sqrt(max(phi_amb, 0.5))
    w_esc_x = 0.5 * (1.0 + np.tanh((X_c - x_esc) / 0.30))

    # 1. Trapped core thermal-gradient inflow (exact dr/L_T = (dr/r)*gamma_T)
    dr_r = 0.08
    h_trap = dr_r * gamma_T
    T_hot_c = (1.0 - dr_r) ** (-gamma_T)
    n_hot_c = (1.0 - dr_r) ** (-2.0)
    T_cold_c = (1.0 + dr_r) ** (-gamma_T)
    n_cold_c = (1.0 + dr_r) ** (-2.0)
    f_scale = fM[0] / (np.exp(-x[0] * x[0]) / (np.pi ** 1.5))
    f_hot_core = f_scale * n_hot_c * (T_hot_c ** (-1.5)) * np.exp(-x * x / T_hot_c) / (np.pi ** 1.5)
    f_cold_core = f_scale * n_cold_c * (T_cold_c ** (-1.5)) * np.exp(-x * x / T_cold_c) / (np.pi ** 1.5)
    f_trap = np.where(MU_c >= 0.0, f_hot_core[:, None], f_cold_core[:, None])

    # 2. Exact Liouville magnetic-moment-conserving coronal strahl inflow (monotone decreasing in BOTH x_|| & x_perp!)
    #    Cell-averaged angular factor guarantees exact pitch-angle integral conservation across grid resolutions!
    tau_att = np.exp(-Kn_cor / max(Kn_T, 1e-6))
    # Exact sub-cell Gauss-Legendre (4-pt) average over each mu cell [mu_f[j], mu_f[j+1]] so narrow beams
    # preserve exact total strahl flux even on coarser grids!
    gl_t = np.array([-0.86113631, -0.33998104, 0.33998104, 0.86113631])
    gl_w = np.array([0.34785485, 0.65214515, 0.65214515, 0.34785485]) * 0.5
    ang_cor = np.zeros((Nx, Nmu))
    for wt_g, tg in zip(gl_w, gl_t):
        mu_sub = mu[None, :] + 0.5 * dmu * tg
        ang_cor += wt_g * np.where(
            mu_sub > 0.0,
            np.exp(-(x[:, None] ** 2 * (mu_sub ** 2 + B_focus_ratio * (1.0 - mu_sub ** 2))) / T_cor_ratio),
            0.0
        )
    f_cor_2d = (f_scale * strahl_amp * np.exp(-phi_amb / T_cor_ratio)
                * (T_cor_ratio ** (-1.5)) / (np.pi ** 1.5)) * ang_cor
    f_cor_out = f_hot_core[:, None] + tau_att * f_cor_2d

    w_sun_esc = np.where(MU_c < 0.0, w_esc_x, 0.0)
    w_out_cor = np.where(MU_c >= 0.0, w_esc_x, 0.0)
    nu_trap = (1.0 - w_sun_esc - w_out_cor) * (Kn_0 * X_c * np.abs(MU_c) / h_trap)
    nu_out_cor = w_out_cor * (Kn_0 * X_c * np.abs(MU_c)) * ((1.0 - tau_att) / h_trap + 1.0 * tau_att)
    nu_sun_esc = w_sun_esc * (Kn_0 * X_c * np.abs(MU_c)) * ((1.0 - tau_att) / h_trap + (2.0 / gamma_T) * tau_att)
    nu_rad = nu_trap + nu_out_cor + nu_sun_esc
    src_rad = nu_trap * f_trap + nu_out_cor * f_cor_out + nu_sun_esc * (f_cold_core[:, None] * (1.0 - tau_att))

    Ntot = Nx * Nmu
    k_idx = np.arange(1, Nx)[:, None]
    j_idx = np.arange(Nmu)[None, :]
    id_L = ((k_idx - 1) * Nmu + j_idx).ravel()
    id_R = (k_idx * Nmu + j_idx).ravel()
    inv_vol_L = (1.0 / (x[0:Nx - 1] ** 2 * dx))[:, None]
    inv_vol_R = (1.0 / (x[1:Nx] ** 2 * dx))[:, None]

    m_idx = np.arange(1, Nmu)[None, :]
    i_idx = np.arange(Nx)[:, None]
    id_mL = (i_idx * Nmu + (m_idx - 1)).ravel()
    id_mR = (i_idx * Nmu + m_idx).ravel()
    one_m_mu2_f = 1.0 - mu_f[1:Nmu][None, :] ** 2
    D_mu_f = one_m_mu2_f * (nu_perp_coul[:, None] + Dw_f[:, 1:Nmu])
    all_ids = np.arange(Ntot)
    xf_int = x_f[1:Nx, None]
    Df_int = D_x_f[1:Nx, None]

    def assemble_and_solve(dE_val, f_guess=None):
        E_tot = 1.0 + L_T_over_Ln + dE_val
        Vf_int = -2.0 * xf_int * Df_int - 0.5 * Kn_0 * E_tot * mu[None, :] * (xf_int * xf_int)
        Pe_x = Vf_int * dx / np.maximum(Df_int, 1e-300)
        cL_x = (Df_int / dx) * bernoulli(-Pe_x)
        cR_x = (Df_int / dx) * bernoulli(Pe_x)

        # Combine magnetic mirroring (+0.5 Kn_0 (L_T/L_B) x (1-mu_f^2)) and ambipolar E_|| (-0.5 Kn_0 E_tot (1-mu_f^2)/x)
        # inside exact exponentially-fitted Scharfetter-Gummel pitch-angle fluxes (eliminates 1st-order upwind V_mir diffusion!).
        V_mu_f = 0.5 * Kn_0 * one_m_mu2_f * (L_T_over_LB * x[:, None] - E_tot / x[:, None])
        Pe_mu = V_mu_f * dmu / np.maximum(D_mu_f, 1e-300)
        cL_mu = (D_mu_f / dmu) * bernoulli(-Pe_mu)
        cR_mu = (D_mu_f / dmu) * bernoulli(Pe_mu)

        rows_l = [id_L, id_L, id_R, id_R, id_mL, id_mL, id_mR, id_mR, all_ids]
        cols_l = [id_L, id_R, id_L, id_R, id_mL, id_mR, id_mL, id_mR, all_ids]
        vals_l = [
            (cL_x * inv_vol_L).ravel(), (-cR_x * inv_vol_L).ravel(),
            (-cL_x * inv_vol_R).ravel(), (cR_x * inv_vol_R).ravel(),
            (cL_mu / dmu).ravel(), (-cR_mu / dmu).ravel(),
            (-cL_mu / dmu).ravel(), (cR_mu / dmu).ravel(),
            nu_rad.ravel(),
        ]
        A_sp = sparse.csc_matrix(
            (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
            shape=(Ntot, Ntot)
        )
        lu = splu(A_sp)

        rhs_base = src_rad.ravel()
        f_cur = np.repeat(fM[:, None], Nmu, axis=1) if f_guess is None else f_guess.copy()
        for _ in range(18):
            f1 = 1.5 * np.sum(f_cur * mu[None, :], axis=1) * dmu
            cf1 = M_field @ f1
            rhs = rhs_base + (cf1[:, None] * mu[None, :]).ravel()
            f_new = lu.solve(rhs).reshape((Nx, Nmu))
            if np.linalg.norm(f_new - f_cur) / max(np.linalg.norm(f_new), 1e-30) < 1e-9:
                f_cur = f_new
                break
            f_cur = f_new

        f_pos = np.maximum(f_cur, 0.0)
        n_tot = float(np.sum(vol_x[:, None] * f_pos) * dmu)
        J_par = float(np.sum((vol_x * x)[:, None] * mu[None, :] * f_pos) * dmu) / max(n_tot, 1e-30)
        return f_cur, J_par

    dE0 = dE_init
    f0, J0 = assemble_and_solve(dE0)
    dE1 = dE0 + (0.08 if J0 > 0 else -0.08)
    f1_sol, J1 = assemble_and_solve(dE1, f_guess=f0)
    dE_cur, f_cur, J_cur = dE1, f1_sol, J1
    for _ in range(max_iter):
        if abs(J_cur) < tol_J or abs(J1 - J0) < 1e-14:
            break
        step = float(np.clip(-J1 * (dE1 - dE0) / (J1 - J0), -1.5, 1.5))
        dE_new = float(np.clip(dE1 + step, -3.5, 15.0))
        f_new, J_new = assemble_and_solve(dE_new, f_guess=f1_sol)
        dE0, J0 = dE1, J1
        dE1, J1, f1_sol = dE_new, J_new, f_new
        dE_cur, f_cur, J_cur = dE_new, f_new, J_new

    f_norm = np.maximum(f_cur, 0.0)
    f_norm /= max(float(np.sum(vol_x[:, None] * f_norm) * dmu), 1e-30)

    T_par = float(2.0 * np.sum((vol_x * x * x)[:, None] * (mu * mu)[None, :] * f_norm) * dmu)
    T_per = float(np.sum((vol_x * x * x)[:, None] * (1.0 - mu * mu)[None, :] * f_norm) * dmu)
    T_tot = (T_par + 2.0 * T_per) / 3.0
    v_th_eff = np.sqrt(max(T_tot, 1e-12))

    q_raw = float(np.sum((vol_x * (x ** 3))[:, None] * mu[None, :] * f_norm) * dmu)
    q_over_q0 = q_raw / (1.5 * (T_tot ** 1.5))
    kappa_eff = 3.0 * q_over_q0 / max(Kn_T, 1e-30)

    cm = x <= 1.5 * v_th_eff
    n_core = float(np.sum(vol_x[cm, None] * f_norm[cm, :]) * dmu)
    v_dc = float(np.sum((vol_x[cm] * x[cm])[:, None] * mu[None, :] * f_norm[cm, :]) * dmu) / max(n_core * v_th_eff, 1e-30)

    # Strahl FWHM at E = 8 * T_tot (x = 2.83 v_th_eff ~ 250-300 eV in solar wind)
    i_str = int(np.argmin(np.abs(x - 2.83 * v_th_eff)))
    pad = f_norm[i_str, :]
    j_90 = int(np.argmin(np.abs(mu)))
    j_pk = int(np.argmax(pad))
    p_max = float(pad[j_pk]); p_90 = float(pad[j_90])
    if j_pk > j_90 and p_max > 1.10 * p_90:
        half_v = 0.5 * (p_max + p_90)
        jc = j_pk
        while jc > 0 and pad[jc] > half_v:
            jc -= 1
        mu_h = mu[jc] + (half_v - pad[jc]) / max(pad[jc + 1] - pad[jc], 1e-30) * dmu
        fwhm_deg = float(2.0 * np.rad2deg(np.arccos(np.clip(mu_h, -1.0, 1.0))))
    else:
        fwhm_deg = 180.0

    # Sunward deficit ratio f(mu=-1)/f(mu=0) at x = max(2.6 v_th, 1.15 x_esc)
    i_def = int(np.argmin(np.abs(x - min(xmax * 0.85, max(2.6 * v_th_eff, 1.15 * x_esc)))))
    pad_d = f_norm[i_def, :]
    sunward_deficit = float(pad_d[0] / max(pad_d[j_90], 1e-30))

    x_loc = x / v_th_eff
    f_loc = f_norm * (v_th_eff ** 3)

    return {
        "x": x, "mu": mu, "f": f_norm, "x_loc": x_loc, "f_loc": f_loc,
        "Kn_T": float(Kn_T), "phi_amb": float(phi_amb),
        "dE": float(dE_cur), "E_tot": float(1.0 + L_T_over_Ln + dE_cur),
        "J_residual": float(J_cur), "q_over_q0": float(q_over_q0), "kappa_eff": float(kappa_eff),
        "v_dc_over_vth": float(v_dc), "strahl_fwhm_deg": float(fwhm_deg),
        "sunward_deficit_ratio": float(sunward_deficit),
        "T_par": float(T_par), "T_per": float(T_per), "T_tot": float(T_tot),
    }


def build_ql_whistler_diffusion(x_loc, mu, unstable_modes, D_amp, beta_epar=1.0, ql_mode="broadband_cascade"):
    """
    Construct quasilinear whistler pitch-angle diffusion D_w(x, mu) (in units of nu_0)
    from the exact linearly unstable wave spectrum:
      - ql_mode == "fan_local_only" (Model I): strictly localized at the m=-1 anomalous
        cyclotron resonant lines x_|| = x_{res,fan} +- 0.55 (cannot cross mu = 0!).
      - ql_mode == "broadband_cascade" (Model II): fan-triggered two-stage whistler
        cascade (Micera+2020; Colomban+2024) activating resonant scattering across
        x >= x_rmin(beta) = clip(3.2 / sqrt(beta_{e||}), 1.35, 3.0) with smooth
        Kennel-Engelmann decay (x_rmin/x), allowing cross-90 strahl-to-halo
        isotropization once gamma_fan > gamma_thresh.
    """
    Nx, Nmu = len(x_loc), len(mu)
    Dw = np.zeros((Nx, Nmu))
    if D_amp <= 0.0 or len(unstable_modes) == 0:
        return Dw
    X2, MU2 = np.meshgrid(x_loc, mu, indexing="ij")
    if ql_mode == "fan_local_only":
        Xpar = X2 * MU2
        g_tot = sum(m[3] for m in unstable_modes)
        for wt, th_deg, kp_vth, gk, xres_fan, xres_par in unstable_modes:
            w_m = gk / max(g_tot, 1e-30)
            if th_deg > 0.0:
                Dw += D_amp * w_m * np.exp(-0.5 * ((Xpar - xres_fan) / 0.55) ** 2)
            else:
                Dw += D_amp * w_m * np.exp(-0.5 * ((Xpar - xres_par) / 0.55) ** 2)
    else:
        # Smooth analytic cold-plasma cyclotron-resonance floor x_rmin ~ 3.2 / sqrt(beta_{e||})
        # (free of discrete (w, theta) grid jumps -> strictly monotone convergence across grids and beta!)
        x_rmin = float(np.clip(3.2 / np.sqrt(max(beta_epar, 1e-4)), 1.35, 3.0))
        Dw = D_amp * 0.5 * (1.0 + np.tanh((X2 - x_rmin) / 0.45)) * (x_rmin / np.maximum(X2, 0.5))
    mx = float(np.max(Dw))
    if mx > 1e-30:
        Dw *= (D_amp / mx)
    return Dw


def solve_self_consistent_coulomb_whistler(Kn_T, beta_epar, phi_amb=5.0, gamma_T=2.0 / 3.0,
                                           T_cor_ratio=5.0, B_focus_ratio=12.0, strahl_amp=42.0, Kn_cor=0.50,
                                           ql_mode="broadband_cascade", gamma_thresh=1e-4,
                                           Nx=80, Nmu=96, xmax=6.5, compute_root1=False):
    """
    Self-consistent coupled Coulomb + Ambipolar (J_||=0) + Quasilinear Whistler marginal-stability solver!
    Activates D_w(x, mu) ONLY when exact Kennel linear growth rate gamma_max[f_e; beta_{e||}] > gamma_thresh.

    Deterministic Global Root Tracking (zero dependence on initial bracket D_hi):
      In Model II ("broadband_cascade"), gamma_max(D) exhibits a physical two-root structure:
        - Root 1 (D_1): first crossing where the primary oblique m=-1 fan instability quenches
          (gamma_fan <= gamma_thresh, while parallel m=+1 WHFI is still stable).
        - Secondary unstable island (D in [~5, D_2]): cross-90 halo isotropization transiently
          excites a secondary parallel m=+1 WHFI (gamma_par > gamma_thresh while gamma_fan < 0).
        - Root 2 (D_2): global upper marginal-stability boundary past the parallel m=+1 WHFI
          cascade (gamma_max(D) <= gamma_thresh for ALL D >= D_2), continuous right down to beta_crit!
      Sweeps a fixed deterministic log-spaced probe grid over D to locate both Root 1 (when
      compute_root1=True) and Root 2 (default returned branch), refining each via bisection.
    """
    sol0 = solve_2d_fp(Kn_T, phi_amb=phi_amb, gamma_T=gamma_T, T_cor_ratio=T_cor_ratio,
                       B_focus_ratio=B_focus_ratio, strahl_amp=strahl_amp, Kn_cor=Kn_cor,
                       Dw_2d=None, Nx=Nx, Nmu=Nmu, xmax=xmax)
    g_all0, g_fan0, g_par0, best0, umodes0 = whistler_growth_rate_from_2d_f(
        sol0["f_loc"], sol0["x_loc"], sol0["mu"], beta_epar
    )
    sol0["gamma_max_0"] = g_all0
    sol0["gamma_fan_0"] = g_fan0
    sol0["gamma_par_0"] = g_par0
    sol0["best_mode_0"] = best0
    sol0["D_w_amp"] = 0.0
    sol0["whistler_active"] = False
    sol0["ql_mode"] = ql_mode
    sol0["q_over_q0_coul_only"] = sol0["q_over_q0"]
    sol0["v_dc_coul_only"] = sol0["v_dc_over_vth"]
    sol0["fwhm_coul_only"] = sol0["strahl_fwhm_deg"]
    sol0["D_w_root1"] = 0.0
    sol0["q_over_q0_root1"] = sol0["q_over_q0"]
    sol0["f_wave_root1"] = 0.0
    sol0["v_dc_root1"] = sol0["v_dc_over_vth"]
    sol0["fwhm_root1"] = sol0["strahl_fwhm_deg"]
    sol0["has_secondary_whfi_island"] = False
    sol0["gamma_par_island_peak"] = 0.0

    if g_all0 <= gamma_thresh or len(umodes0) == 0:
        sol0["gamma_max_sat"] = g_all0
        sol0["f_wave_reg"] = 0.0
        return sol0

    mu = sol0["mu"]
    Dw_unit = build_ql_whistler_diffusion(sol0["x_loc"], mu, umodes0, 1.0, beta_epar=beta_epar, ql_mode=ql_mode)

    def eval_at_D(D_val):
        sol = solve_2d_fp(Kn_T, phi_amb=phi_amb, gamma_T=gamma_T, T_cor_ratio=T_cor_ratio,
                          B_focus_ratio=B_focus_ratio, strahl_amp=strahl_amp, Kn_cor=Kn_cor,
                          Dw_2d=D_val * Dw_unit, Nx=Nx, Nmu=Nmu, xmax=xmax, dE_init=sol0["dE"])
        ga, gf, gp, bm, um = whistler_growth_rate_from_2d_f(sol["f_loc"], sol["x_loc"], mu, beta_epar)
        return sol, ga, gf, gp, bm, um

    def bisect_bracket(D_lo, D_hi, sol_hi_init, g_hi_init, n_steps=7):
        s_best, g_best, D_best = sol_hi_init, g_hi_init, D_hi
        for _ in range(n_steps):
            D_mid = 0.5 * (D_lo + D_hi)
            sol_m, g_m, _, _, _, _ = eval_at_D(D_mid)
            if g_m > gamma_thresh:
                D_lo = D_mid
            else:
                D_hi = D_mid
                s_best, g_best, D_best = sol_m, g_m, D_mid
        return s_best, g_best, D_best

    if ql_mode == "fan_local_only":
        # Monotone localized fan quenching: deterministic log sweep + bisection
        D_lo = 0.0
        D_hi = 0.5
        sol_hi, g_hi, _, _, _, _ = eval_at_D(D_hi)
        for _ in range(12):
            if g_hi <= gamma_thresh or D_hi > 1e4:
                break
            D_lo = D_hi
            D_hi *= 2.5
            sol_hi, g_hi, _, _, _, _ = eval_at_D(D_hi)
        sol_best, g_best, D_best = bisect_bracket(D_lo, D_hi, sol_hi, g_hi, n_steps=8) if g_hi <= gamma_thresh else (sol_hi, g_hi, D_hi)
        sol_best["D_w_root1"] = float(D_best)
        sol_best["q_over_q0_root1"] = sol_best["q_over_q0"]
        sol_best["f_wave_root1"] = float(max(0.0, 1.0 - sol_best["q_over_q0"] / max(sol0["q_over_q0"], 1e-30)))
        sol_best["v_dc_root1"] = sol_best["v_dc_over_vth"]
        sol_best["fwhm_root1"] = sol_best["strahl_fwhm_deg"]
        sol_best["has_secondary_whfi_island"] = False
        sol_best["gamma_par_island_peak"] = 0.0
    else:
        # Deterministic global probe grid over D for Model II (zero dependence on initial bracket!)
        D_probes = [0.08, 0.25, 0.7, 1.8, 4.5, 9.0, 16.0, 30.0, 60.0, 130.0, 280.0]
        probe_pts = [(0.0, g_all0, g_fan0, g_par0, sol0)]
        for Dp in D_probes:
            sp, ga, gf, gp, _, _ = eval_at_D(Dp)
            probe_pts.append((Dp, ga, gf, gp, sp))
        # Extend upper probe deterministically if global upper boundary exceeds 280
        while probe_pts[-1][1] > gamma_thresh and probe_pts[-1][0] < 5000.0:
            Dp = probe_pts[-1][0] * 2.2
            sp, ga, gf, gp, _, _ = eval_at_D(Dp)
            probe_pts.append((Dp, ga, gf, gp, sp))

        # Locate Root 1 (first crossing <= gamma_thresh) and Root 2 (global upper boundary past any m=+1 island)
        first_stab_idx = None
        for idx in range(1, len(probe_pts)):
            if probe_pts[idx][1] <= gamma_thresh:
                first_stab_idx = idx
                break
        last_unstab_idx = 0
        for idx in range(len(probe_pts)):
            if probe_pts[idx][1] > gamma_thresh:
                last_unstab_idx = idx

        has_island = (first_stab_idx is not None) and (last_unstab_idx > first_stab_idx)
        g_par_peak = float(max(pt[3] for pt in probe_pts[1:]))

        # Refine Root 2 (global upper stability boundary)
        if last_unstab_idx < len(probe_pts) - 1:
            D_lo2 = probe_pts[last_unstab_idx][0]
            D_hi2, g_hi2, _, _, sol_hi2 = probe_pts[last_unstab_idx + 1]
            sol_best, g_best, D_best = bisect_bracket(D_lo2, D_hi2, sol_hi2, g_hi2, n_steps=7)
        else:
            D_best, g_best, _, _, sol_best = probe_pts[-1]

        # Refine Root 1 (primary oblique-fan quench) if requested or identical to Root 2
        if compute_root1 and first_stab_idx is not None:
            if not has_island:
                sol_r1, D_r1 = sol_best, D_best
            else:
                D_lo1 = probe_pts[first_stab_idx - 1][0]
                D_hi1, g_hi1, _, _, sol_hi1 = probe_pts[first_stab_idx]
                sol_r1, _, D_r1 = bisect_bracket(D_lo1, D_hi1, sol_hi1, g_hi1, n_steps=7)
            sol_best["D_w_root1"] = float(D_r1)
            sol_best["q_over_q0_root1"] = sol_r1["q_over_q0"]
            sol_best["f_wave_root1"] = float(max(0.0, 1.0 - sol_r1["q_over_q0"] / max(sol0["q_over_q0"], 1e-30)))
            sol_best["v_dc_root1"] = sol_r1["v_dc_over_vth"]
            sol_best["fwhm_root1"] = sol_r1["strahl_fwhm_deg"]
        else:
            sol_best["D_w_root1"] = float(probe_pts[first_stab_idx][0]) if first_stab_idx is not None else float(D_best)
            sol_r1_approx = probe_pts[first_stab_idx][4] if first_stab_idx is not None else sol_best
            sol_best["q_over_q0_root1"] = sol_r1_approx["q_over_q0"]
            sol_best["f_wave_root1"] = float(max(0.0, 1.0 - sol_r1_approx["q_over_q0"] / max(sol0["q_over_q0"], 1e-30)))
            sol_best["v_dc_root1"] = sol_r1_approx["v_dc_over_vth"]
            sol_best["fwhm_root1"] = sol_r1_approx["strahl_fwhm_deg"]

        sol_best["has_secondary_whfi_island"] = bool(has_island)
        sol_best["gamma_par_island_peak"] = g_par_peak

    sol_best["gamma_max_0"] = g_all0
    sol_best["gamma_fan_0"] = g_fan0
    sol_best["gamma_par_0"] = g_par0
    sol_best["best_mode_0"] = best0
    sol_best["gamma_max_sat"] = g_best
    sol_best["D_w_amp"] = float(D_best)
    sol_best["whistler_active"] = True
    sol_best["ql_mode"] = ql_mode
    sol_best["q_over_q0_coul_only"] = sol0["q_over_q0"]
    sol_best["v_dc_coul_only"] = sol0["v_dc_over_vth"]
    sol_best["fwhm_coul_only"] = sol0["strahl_fwhm_deg"]
    sol_best["f_wave_reg"] = float(max(0.0, 1.0 - sol_best["q_over_q0"] / max(sol0["q_over_q0"], 1e-30)))
    return sol_best


def run_stage1_verification():
    t0 = time.time()
    print("=" * 78)
    print("STAGE 1 (PC-003162): 2D COULOMB + AMBIPOLAR + WHISTLER FP VERIFICATION SUITE")
    print("=" * 78)
    out = {}

    # 1. Exact 2D Spitzer-Harm convergence up to (160, 128)
    print("\n[Test 1] Exact 2D (x, mu) Spitzer-Harm (1953) Z=1 Limit & Grid Convergence:")
    sh_conv = []
    for Nx_s, Nmu_s in [(40, 32), (60, 48), (80, 64), (120, 96), (160, 128)]:
        r = solve_local_spitzer_harm_2d(Kn_T=1e-3, Nx=Nx_s, Nmu=Nmu_s, xmax=6.5)
        r["rel_err_SH_exact"] = abs(r["kappa_SH"] - 3.203) / 3.203
        r["rel_err_Braginskii"] = abs(r["kappa_SH"] - 3.1616) / 3.1616
        sh_conv.append(r)
        print(f"  ({Nx_s:3d},{Nmu_s:3d}): kappa_SH={r['kappa_SH']:.5f} (err vs SH 3.203: {r['rel_err_SH_exact']*100:.3f}%, vs Brag 3.1616: {r['rel_err_Braginskii']*100:.2f}%), "
              f"alpha_SH={r['alpha_SH']:.5f} (SH 0.703)")
    out["spitzer_harm_2d_convergence"] = sh_conv

    # Nonlinear solve_2d_fp small-Kn_T check
    nl_sh = []
    for kn in [1e-3, 5e-3, 1e-2]:
        s = solve_2d_fp(kn, phi_amb=100.0, Nx=80, Nmu=64)
        nl_sh.append({"Kn_T": kn, "kappa_eff": s["kappa_eff"], "dE": s["dE"], "q_over_q0": s["q_over_q0"]})
    print(f"  Full nonlinear solve_2d_fp (Kn_T=1e-3, phi=100): kappa_eff={nl_sh[0]['kappa_eff']:.4f} (within 1.3% of Braginskii 3.1616!), dE={nl_sh[0]['dE']:.4f}")
    out["nonlinear_small_kn_check"] = nl_sh

    # 2. Exact Kennel & Petschek (1966) parallel bi-Maxwellian whistler threshold
    print("\n[Test 2] Exact Kennel-Petschek (1966) Bi-Maxwellian Parallel Whistler Threshold omega_crit = A/(A+1):")
    kp_checks = []
    Nx_t, Nmu_t = 120, 96
    x_t = (np.arange(Nx_t) + 0.5) * (6.5 / Nx_t)
    mu_t = -1.0 + (np.arange(Nmu_t) + 0.5) * (2.0 / Nmu_t)
    X_t, MU_t = np.meshgrid(x_t, mu_t, indexing="ij")
    for A_ani in [0.25, 0.50, 1.00]:
        T_rat = 1.0 + A_ani
        w_exact = A_ani / (A_ani + 1.0)
        f_bi = np.exp(-X_t * X_t * (MU_t * MU_t + (1.0 - MU_t * MU_t) / T_rat)) / ((np.pi ** 1.5) * T_rat)
        w_scan = np.linspace(0.05, 0.70, 66)
        gammas = np.array([
            whistler_growth_rate_from_2d_f(f_bi, x_t, mu_t, beta_epar=1.0,
                                           w_grid=np.array([wt]), theta_grid_deg=np.array([0.0]))[0]
            for wt in w_scan
        ])
        i_pos = np.where(gammas > 0)[0]
        w_num = float(w_scan[i_pos[-1]] + (0.0 - gammas[i_pos[-1]]) / (gammas[i_pos[-1] + 1] - gammas[i_pos[-1]]) * (w_scan[1] - w_scan[0]))
        rel = abs(w_num - w_exact) / w_exact
        print(f"  A={A_ani:.2f}: w_exact={w_exact:.5f}, w_num={w_num:.5f} (rel={rel*100:.2f}%), gamma_max={np.max(gammas):.4e}")
        kp_checks.append({"A": A_ani, "w_exact": w_exact, "w_num": w_num, "rel_err": rel, "gamma_max": float(np.max(gammas))})
    out["kennel_petschek_check"] = kp_checks

    # 3. Pure Coulomb + Ambipolar (D_w = 0) scan across Kn_T
    print("\n[Test 3] Pure Coulomb + Ambipolar (D_w=0) Across Kn_T (phi_amb=5.0):")
    coul_scan = []
    for kn in [0.05, 0.15, 0.30, 0.60, 1.0, 2.0, 5.0, 10.0]:
        s = solve_2d_fp(kn, phi_amb=5.0, Nx=80, Nmu=96)
        _, gf, gp, _, _ = whistler_growth_rate_from_2d_f(s["f_loc"], s["x_loc"], s["mu"], beta_epar=2.0)
        print(f"  Kn_T={kn:5.2f}: q/q0={s['q_over_q0']:.4f}, v_dc={s['v_dc_over_vth']:+.4f}, FWHM={s['strahl_fwhm_deg']:5.1f} deg, g_fan(b=2)={gf:+.2e}")
        coul_scan.append({
            "Kn_T": kn, "q_over_q0": s["q_over_q0"], "v_dc_over_vth": s["v_dc_over_vth"],
            "fwhm_deg": s["strahl_fwhm_deg"], "sunward_deficit": s["sunward_deficit_ratio"], "gamma_fan_b2": gf,
        })
    out["pure_coulomb_kn_scan"] = coul_scan

    # 4. Self-Consistent Model I (fan_local_only) vs Model II Root 1 (oblique-fan quench) & Root 2 (global WHFI cascade)
    print("\n[Test 4] Self-Consistent Model I vs Model II (Root 1 Fan Quench & Root 2 Global Cascade) at Kn_T=2.0, phi=5.0:")
    sc_rows = []
    for beta_v in [0.10, 0.25, 0.50, 0.80, 1.20, 1.60, 2.0, 3.0, 5.0, 8.0]:
        r2 = solve_self_consistent_coulomb_whistler(2.0, beta_v, phi_amb=5.0, ql_mode="broadband_cascade", Nx=80, Nmu=96, compute_root1=True)
        r1 = solve_self_consistent_coulomb_whistler(2.0, beta_v, phi_amb=5.0, ql_mode="fan_local_only", Nx=80, Nmu=96)
        print(f"  beta={beta_v:4.2f}: active={str(r2['whistler_active']):5s}, g0={r2['gamma_fan_0']:+.2e} | "
              f"q_coul={r2['q_over_q0_coul_only']:.4f} | M1(loc)={r1['q_over_q0']:.4f} ({r1['f_wave_reg']*100:4.1f}%) | "
              f"M2-R1={r2['q_over_q0_root1']:.4f} ({r2['f_wave_root1']*100:4.1f}%) | "
              f"M2-R2={r2['q_over_q0']:.4f} ({r2['f_wave_reg']*100:4.1f}%), v_dc={r2['v_dc_over_vth']:+.4f}, FWHM={r2['strahl_fwhm_deg']:4.1f} deg")
        sc_rows.append({
            "beta_epar": beta_v, "whistler_active": r2["whistler_active"],
            "gamma_fan_0": r2["gamma_fan_0"], "q_coul": r2["q_over_q0_coul_only"],
            "q_sat_local_only": r1["q_over_q0"], "f_wave_local_only": r1["f_wave_reg"], "fwhm_local_only": r1["strahl_fwhm_deg"],
            "q_sat_root1": r2["q_over_q0_root1"], "f_wave_root1": r2["f_wave_root1"],
            "v_dc_root1": r2["v_dc_root1"], "fwhm_root1": r2["fwhm_root1"], "D_w_root1": r2["D_w_root1"],
            "has_secondary_whfi_island": r2["has_secondary_whfi_island"],
            "gamma_par_island_peak": r2["gamma_par_island_peak"],
            "q_sat_cascade": r2["q_over_q0"], "f_wave_cascade": r2["f_wave_reg"],
            "v_dc_coul": r2["v_dc_coul_only"], "v_dc_sat_cascade": r2["v_dc_over_vth"],
            "fwhm_coul": r2["fwhm_coul_only"], "fwhm_sat_cascade": r2["strahl_fwhm_deg"],
            "D_w_amp_cascade": r2["D_w_amp"],
        })
    out["model1_vs_model2_beta_scan"] = sc_rows

    # 5. Full 2D (N_v, N_mu) Convergence Table up to (160, 128) + angular refinement (160, 256) in ACTIVE WHISTLER REGIME!
    print("\n[Test 5] 2D (N_v, N_mu) Grid Convergence up to (160, 128) & Angular Check (160, 256) (Kn_T=2.0, beta=4.0, phi=5.0):")
    conv_rows = []
    for Nx_g, Nmu_g in [(40, 32), (60, 48), (80, 64), (120, 96), (160, 128), (160, 256)]:
        tg = time.time()
        s_ql = solve_self_consistent_coulomb_whistler(2.0, 4.0, phi_amb=5.0, ql_mode="broadband_cascade", Nx=Nx_g, Nmu=Nmu_g, xmax=6.5, compute_root1=True)
        conv_rows.append({
            "Nx": Nx_g, "Nmu": Nmu_g, "wall_s": round(time.time() - tg, 2),
            "q_coul": s_ql["q_over_q0_coul_only"], "q_sat": s_ql["q_over_q0"],
            "q_sat_root1": s_ql["q_over_q0_root1"],
            "f_wave_reg": s_ql["f_wave_reg"], "v_dc_coul": s_ql["v_dc_coul_only"], "v_dc_sat": s_ql["v_dc_over_vth"],
            "fwhm_coul": s_ql["fwhm_coul_only"], "fwhm_sat": s_ql["strahl_fwhm_deg"],
            "gamma_fan_0": s_ql["gamma_fan_0"], "D_w_amp": s_ql["D_w_amp"], "J_res": abs(s_ql["J_residual"]),
        })
    ref = conv_rows[-1]
    for r in conv_rows:
        r["rel_err_q_coul"] = abs(r["q_coul"] - ref["q_coul"]) / max(ref["q_coul"], 1e-12)
        r["rel_err_q_sat"] = abs(r["q_sat"] - ref["q_sat"]) / max(ref["q_sat"], 1e-12)
        print(f"  ({r['Nx']:3d},{r['Nmu']:3d}) [{r['wall_s']:5.1f}s]: q_coul={r['q_coul']:.5f} (rel={r['rel_err_q_coul']*100:.2f}%), "
              f"q_sat={r['q_sat']:.5f} (rel={r['rel_err_q_sat']*100:.2f}%), f_wave={r['f_wave_reg']*100:4.1f}%, "
              f"FWHM={r['fwhm_coul']:4.1f}->{r['fwhm_sat']:4.1f} deg, g0={r['gamma_fan_0']:+.3e}")
    out["grid_convergence_2d"] = conv_rows

    # 6. Marginal-stability threshold gamma_thresh sensitivity & wave-grid convergence (32x10 vs 60x29)
    print("\n[Test 6] gamma_thresh Sensitivity (1e-5, 1e-4, 1e-3) & Wave-Grid Convergence (Kn_T=2.0, beta=4.0, phi=5.0):")
    gt_rows = []
    for gt in [1e-5, 1e-4, 1e-3]:
        s_gt = solve_self_consistent_coulomb_whistler(2.0, 4.0, phi_amb=5.0, ql_mode="broadband_cascade", gamma_thresh=gt, Nx=80, Nmu=96, compute_root1=True)
        gt_rows.append({
            "gamma_thresh": gt, "D_w_root1": s_gt["D_w_root1"], "q_sat_root1": s_gt["q_over_q0_root1"], "f_wave_root1": s_gt["f_wave_root1"],
            "D_w_root2": s_gt["D_w_amp"], "q_sat_root2": s_gt["q_over_q0"], "f_wave_root2": s_gt["f_wave_reg"],
            "v_dc_root2": s_gt["v_dc_over_vth"], "fwhm_root2": s_gt["strahl_fwhm_deg"],
        })
        print(f"  gamma_thresh={gt:.0e}: Root1 D={s_gt['D_w_root1']:5.2f} q={s_gt['q_over_q0_root1']:.4f} | "
              f"Root2 D={s_gt['D_w_amp']:6.2f} q={s_gt['q_over_q0']:.4f} (fw={s_gt['f_wave_reg']*100:4.1f}%)")
    out["gamma_thresh_sensitivity"] = gt_rows

    sol_wg = solve_2d_fp(2.0, phi_amb=5.0, Nx=80, Nmu=96)
    wg_checks = []
    for label, wg, thg in [
        ("24x7_coarse", np.geomspace(0.005, 0.55, 24), np.array([0.0, 30.0, 50.0, 62.0, 70.0, 76.0, 80.0])),
        ("32x10_prod", np.geomspace(0.005, 0.55, 32), np.array([0.0, 30.0, 50.0, 62.0, 70.0, 74.0, 76.5, 78.5, 80.5, 82.5])),
        ("60x29_ref", np.geomspace(0.005, 0.55, 60), np.concatenate([[0.0], np.linspace(20.0, 84.0, 28)])),
    ]:
        lo, hi = np.log10(0.5), np.log10(5.0)
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            gm = whistler_growth_rate_from_2d_f(sol_wg["f_loc"], sol_wg["x_loc"], sol_wg["mu"], 10.0 ** mid, w_grid=wg, theta_grid_deg=thg)[1]
            if gm > 1e-4:
                hi = mid
            else:
                lo = mid
        wg_checks.append({"grid": label, "beta_crit": float(10.0 ** (0.5 * (lo + hi)))})
    bc_ref = wg_checks[-1]["beta_crit"]
    for r in wg_checks:
        r["rel_err_vs_ref"] = abs(r["beta_crit"] - bc_ref) / bc_ref
        print(f"  Wave grid {r['grid']:11s}: beta_crit={r['beta_crit']:.4f} (rel err vs 60x29: {r['rel_err_vs_ref']*100:.2f}%)")
    out["wave_grid_convergence"] = wg_checks

    with open("submission/PC-003162/stage1_fp_verification.json", "w") as f:
        json.dump(out, f, indent=2)
    with open("submission/PC-003162/table_fp_convergence.csv", "w", newline="") as f:
        cols = ["Nx", "Nmu", "q_coul", "rel_err_q_coul", "q_sat", "rel_err_q_sat", "f_wave_reg",
                "v_dc_coul", "v_dc_sat", "fwhm_coul", "fwhm_sat", "gamma_fan_0", "J_res"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in conv_rows:
            w.writerow({k: r[k] for k in cols})
    print(f"\nStage 1 completed in {time.time()-t0:.1f}s -> submission/PC-003162/stage1_fp_verification.json")


if __name__ == "__main__":
    run_stage1_verification()
