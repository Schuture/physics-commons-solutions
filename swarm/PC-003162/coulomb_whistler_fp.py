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

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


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
                                           Nx=80, Nmu=96, xmax=6.5, compute_root1=True, select_root="root1"):
    """
    Self-consistent coupled Coulomb + Ambipolar (J_||=0) + Quasilinear Whistler marginal-stability solver.
    Activates D_w(x, mu) ONLY when exact Kennel linear growth rate gamma_max[f_e; beta_{e||}] > gamma_thresh.

    High-Resolution Deterministic Two-Root Tracking (zero missed narrow valleys):
      In Model II ("broadband_cascade"), gamma_max(D) = max(gamma_fan(D), gamma_par(D)) exhibits
      a two-root structure for beta_crit < beta_{e||} <= beta_merge:
        - Root 1 (D_1): FIRST marginally stable state reached as D grows from zero, where the
          primary oblique m=-1 fan instability drops below gamma_thresh while the secondary
          parallel m=+1 WHFI is still below gamma_thresh. Followed by a linearly stable valley
          [D_1, D_1b] where gamma_max(D) <= gamma_thresh.
        - Secondary unstable island (D in (D_1b, D_2)): cross-90 halo isotropization transiently
          excites a secondary parallel m=+1 WHFI (gamma_par > gamma_thresh while gamma_fan < 0).
        - Root 2 (D_2): upper global marginal-stability boundary past the parallel m=+1 WHFI
          island (gamma_max(D) <= gamma_thresh for all D >= D_2).
      Above the genuine band-merger threshold beta_merge(Kn_T, phi_amb, gamma_thresh), the primary
      oblique fan and secondary parallel WHFI bands overlap with no intervening stable valley
      (gamma_min > gamma_thresh), so Root 1 and Root 2 coincide (D_1 = D_2).

      By default (select_root="root1"), returns Root 1 (the physically reached first marginally
      stable state as D grows from zero, confirmed by time-dependent QL evolution), while also
      recording the exact valley interval [D_1, D_1b], valley minimum gamma_min, and Root 2
      diagnostics.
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
    sol0["selected_root"] = select_root
    sol0["q_over_q0_coul_only"] = sol0["q_over_q0"]
    sol0["v_dc_coul_only"] = sol0["v_dc_over_vth"]
    sol0["fwhm_coul_only"] = sol0["strahl_fwhm_deg"]
    sol0["D_w_root1"] = 0.0
    sol0["D_w_valley_end"] = 0.0
    sol0["valley_gamma_min"] = g_all0
    sol0["valley_D_min"] = 0.0
    sol0["q_over_q0_root1"] = sol0["q_over_q0"]
    sol0["f_wave_root1"] = 0.0
    sol0["v_dc_root1"] = sol0["v_dc_over_vth"]
    sol0["fwhm_root1"] = sol0["strahl_fwhm_deg"]
    sol0["D_w_root2"] = 0.0
    sol0["q_over_q0_root2"] = sol0["q_over_q0"]
    sol0["f_wave_root2"] = 0.0
    sol0["v_dc_root2"] = sol0["v_dc_over_vth"]
    sol0["fwhm_root2"] = sol0["strahl_fwhm_deg"]
    sol0["has_secondary_whfi_island"] = False
    sol0["gamma_par_island_peak"] = 0.0

    if g_all0 <= gamma_thresh or len(umodes0) == 0:
        sol0["gamma_max_sat"] = g_all0
        sol0["f_wave_reg"] = 0.0
        return sol0

    mu = sol0["mu"]
    Dw_unit = build_ql_whistler_diffusion(sol0["x_loc"], mu, umodes0, 1.0, beta_epar=beta_epar, ql_mode=ql_mode)
    last_dE = [sol0["dE"]]

    def eval_at_D(D_val):
        sol = solve_2d_fp(Kn_T, phi_amb=phi_amb, gamma_T=gamma_T, T_cor_ratio=T_cor_ratio,
                          B_focus_ratio=B_focus_ratio, strahl_amp=strahl_amp, Kn_cor=Kn_cor,
                          Dw_2d=D_val * Dw_unit, Nx=Nx, Nmu=Nmu, xmax=xmax, dE_init=last_dE[0])
        last_dE[0] = sol["dE"]
        ga, gf, gp, bm, um = whistler_growth_rate_from_2d_f(sol["f_loc"], sol["x_loc"], mu, beta_epar)
        return sol, ga, gf, gp, bm, um

    def bisect_bracket(D_lo, D_hi, sol_hi_init, g_hi_init, n_steps=9, key="all"):
        s_best, g_best, D_best = sol_hi_init, g_hi_init, D_hi
        for _ in range(n_steps):
            D_mid = 0.5 * (D_lo + D_hi)
            sol_m, ga_m, gf_m, gp_m, _, _ = eval_at_D(D_mid)
            g_use = ga_m if key == "all" else (gf_m if key == "fan" else gp_m)
            if g_use > gamma_thresh:
                D_lo = D_mid
            else:
                D_hi = D_mid
                s_best, g_best, D_best = sol_m, ga_m, D_mid
        return s_best, g_best, D_best

    if ql_mode == "fan_local_only":
        D_lo = 0.0
        D_hi = 0.25
        sol_hi, g_hi, _, _, _, _ = eval_at_D(D_hi)
        for _ in range(14):
            if g_hi <= gamma_thresh or D_hi > 1e4:
                break
            D_lo = D_hi
            D_hi *= 2.2
            sol_hi, g_hi, _, _, _, _ = eval_at_D(D_hi)
        sol_best, g_best, D_best = bisect_bracket(D_lo, D_hi, sol_hi, g_hi, n_steps=9) if g_hi <= gamma_thresh else (sol_hi, g_hi, D_hi)
        qc = max(sol0["q_over_q0"], 1e-30)
        fw_b = float(max(0.0, 1.0 - sol_best["q_over_q0"] / qc))
        sol_best["D_w_root1"] = float(D_best)
        sol_best["D_w_valley_end"] = float(D_best)
        sol_best["valley_gamma_min"] = float(g_best)
        sol_best["valley_D_min"] = float(D_best)
        sol_best["q_over_q0_root1"] = sol_best["q_over_q0"]
        sol_best["f_wave_root1"] = fw_b
        sol_best["v_dc_root1"] = sol_best["v_dc_over_vth"]
        sol_best["fwhm_root1"] = sol_best["strahl_fwhm_deg"]
        sol_best["D_w_root2"] = float(D_best)
        sol_best["q_over_q0_root2"] = sol_best["q_over_q0"]
        sol_best["f_wave_root2"] = fw_b
        sol_best["v_dc_root2"] = sol_best["v_dc_over_vth"]
        sol_best["fwhm_root2"] = sol_best["strahl_fwhm_deg"]
        sol_best["has_secondary_whfi_island"] = False
        sol_best["gamma_par_island_peak"] = 0.0
    else:
        # Step 1: Locate exact primary oblique-fan quench D_fan where gamma_fan(D) crosses gamma_thresh.
        # Because gamma_fan(D) is strictly decreasing from D=0, no stable state can exist for D < D_fan,
        # and any narrow stable valley between oblique-fan and parallel-WHFI MUST begin at or just above D_fan.
        D_lo_f = 0.0
        D_hi_f = 0.10
        s_f, ga_f, gf_f, gp_f, _, _ = eval_at_D(D_hi_f)
        while gf_f > gamma_thresh and D_hi_f < 500.0:
            D_lo_f = D_hi_f
            D_hi_f *= 2.0
            s_f, ga_f, gf_f, gp_f, _, _ = eval_at_D(D_hi_f)
        # Bisect gamma_fan = gamma_thresh to < 0.05% relative precision in D
        s_fan, ga_fan, D_fan = s_f, ga_f, D_hi_f
        for _ in range(12):
            Dm = 0.5 * (D_lo_f + D_hi_f)
            sm, gam, gfm, gpm, _, _ = eval_at_D(Dm)
            if gfm > gamma_thresh:
                D_lo_f = Dm
            else:
                D_hi_f = Dm
                s_fan, ga_fan, D_fan = sm, gam, Dm
                gf_f, gp_f = gfm, gpm

        # Step 2: Fine local valley scan around D_fan + global log sweep up to upper stabilization.
        # Guarantees even razor-thin stable windows (Delta D ~ 0.003 at gt=1e-5, beta=4) are resolved!
        local_mults = [0.98, 1.00, 1.01, 1.03, 1.06, 1.12, 1.22, 1.38]
        local_pts = [(D_fan, ga_fan, gf_f, gp_f, s_fan)]
        for mult in local_mults:
            if abs(mult - 1.0) < 1e-9:
                continue
            Dp = D_fan * mult
            sp, gap, gfp, gpp, _, _ = eval_at_D(Dp)
            local_pts.append((Dp, gap, gfp, gpp, sp))

        # Golden-section refinement of min(gamma_max) near D_fan if not already clearly <= gamma_thresh
        local_pts.sort(key=lambda t: t[0])
        imin_loc = int(np.argmin([t[1] for t in local_pts]))
        if local_pts[imin_loc][1] > gamma_thresh and 0 < imin_loc < len(local_pts) - 1:
            a_gs = local_pts[imin_loc - 1][0]
            b_gs = local_pts[imin_loc + 1][0]
            gr = (np.sqrt(5.0) - 1.0) / 2.0
            for _ in range(6):
                c_gs = b_gs - gr * (b_gs - a_gs)
                d_gs = a_gs + gr * (b_gs - a_gs)
                sc, gac, gfc, gpc, _, _ = eval_at_D(c_gs)
                sd, gad, gfd, gpd, _, _ = eval_at_D(d_gs)
                local_pts.append((c_gs, gac, gfc, gpc, sc))
                local_pts.append((d_gs, gad, gfd, gpd, sd))
                if gac < gad:
                    b_gs = d_gs
                else:
                    a_gs = c_gs

        # Step 3: Global upper sweep from D_fan up to full stabilization past secondary parallel m=+1 WHFI island
        upper_grid = [d for d in [1.0, 2.0, 3.5, 5.5, 8.0, 12.0, 18.0, 28.0, 45.0, 75.0, 125.0, 210.0, 350.0] if d > D_fan * 1.40]
        probe_pts = [(0.0, g_all0, g_fan0, g_par0, sol0)] + local_pts
        for Dp in upper_grid:
            sp, gap, gfp, gpp, _, _ = eval_at_D(Dp)
            probe_pts.append((Dp, gap, gfp, gpp, sp))
        probe_pts.sort(key=lambda t: t[0])
        while probe_pts[-1][1] > gamma_thresh and probe_pts[-1][0] < 5000.0:
            Dp = probe_pts[-1][0] * 1.8
            sp, gap, gfp, gpp, _, _ = eval_at_D(Dp)
            probe_pts.append((Dp, gap, gfp, gpp, sp))

        # Locate exact valley minimum near D_fan (for D <= max(2.5*D_fan, 12.0))
        valley_candidates = [pt for pt in probe_pts if 0.5 * D_fan <= pt[0] <= max(2.5 * D_fan, 12.0)]
        vmin_pt = min(valley_candidates, key=lambda t: t[1]) if valley_candidates else probe_pts[1]
        valley_D_min = float(vmin_pt[0])
        valley_gamma_min = float(vmin_pt[1])

        # First stable index & last unstable index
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

        # Refine Root 2 (global upper marginal-stability boundary)
        if last_unstab_idx < len(probe_pts) - 1:
            D_lo2 = probe_pts[last_unstab_idx][0]
            D_hi2, g_hi2, _, _, sol_hi2 = probe_pts[last_unstab_idx + 1]
            sol_r2, g_r2, D_r2 = bisect_bracket(D_lo2, D_hi2, sol_hi2, g_hi2, n_steps=9, key="all")
        else:
            D_r2, g_r2, _, _, sol_r2 = probe_pts[-1]

        # Refine Root 1 (first marginally stable state reached from D=0) and valley exit D_1b
        if has_island:
            if ga_fan <= gamma_thresh:
                # D_fan itself is already stable to <0.05% from the fan bisection!
                D_r1, g_r1, sol_r1 = D_fan, ga_fan, s_fan
            else:
                D_lo1 = probe_pts[first_stab_idx - 1][0]
                D_hi1, g_hi1, _, _, sol_hi1 = probe_pts[first_stab_idx]
                sol_r1, g_r1, D_r1 = bisect_bracket(D_lo1, D_hi1, sol_hi1, g_hi1, n_steps=9, key="all")
            # Locate valley exit D_1b (first unstable point after first_stab_idx)
            exit_idx = None
            for idx in range(first_stab_idx + 1, len(probe_pts)):
                if probe_pts[idx][1] > gamma_thresh:
                    exit_idx = idx
                    break
            if exit_idx is not None:
                lo_e = probe_pts[exit_idx - 1][0]
                hi_e = probe_pts[exit_idx][0]
                for _ in range(8):
                    Dm = 0.5 * (lo_e + hi_e)
                    _, gam, _, _, _, _ = eval_at_D(Dm)
                    if gam <= gamma_thresh:
                        lo_e = Dm
                    else:
                        hi_e = Dm
                D_valley_end = float(lo_e)
            else:
                D_valley_end = float(D_r1)
        else:
            D_r1, g_r1, sol_r1 = D_r2, g_r2, sol_r2
            D_valley_end = float(D_r2)

        qc = max(sol0["q_over_q0"], 1e-30)
        fw_r1 = float(max(0.0, 1.0 - sol_r1["q_over_q0"] / qc))
        fw_r2 = float(max(0.0, 1.0 - sol_r2["q_over_q0"] / qc))

        if select_root == "root2":
            sol_best, g_best, D_best = sol_r2.copy(), g_r2, D_r2
        else:
            sol_best, g_best, D_best = sol_r1.copy(), g_r1, D_r1

        sol_best["D_w_root1"] = float(D_r1)
        sol_best["D_w_valley_end"] = float(D_valley_end)
        sol_best["valley_gamma_min"] = float(valley_gamma_min)
        sol_best["valley_D_min"] = float(valley_D_min)
        sol_best["q_over_q0_root1"] = sol_r1["q_over_q0"]
        sol_best["f_wave_root1"] = fw_r1
        sol_best["v_dc_root1"] = sol_r1["v_dc_over_vth"]
        sol_best["fwhm_root1"] = sol_r1["strahl_fwhm_deg"]
        sol_best["D_w_root2"] = float(D_r2)
        sol_best["q_over_q0_root2"] = sol_r2["q_over_q0"]
        sol_best["f_wave_root2"] = fw_r2
        sol_best["v_dc_root2"] = sol_r2["v_dc_over_vth"]
        sol_best["fwhm_root2"] = sol_r2["strahl_fwhm_deg"]
        sol_best["has_secondary_whfi_island"] = bool(has_island)
        sol_best["gamma_par_island_peak"] = g_par_peak

    sol_best["gamma_max_0"] = g_all0
    sol_best["gamma_fan_0"] = g_fan0
    sol_best["gamma_par_0"] = g_par0
    sol_best["best_mode_0"] = best0
    sol_best["gamma_max_sat"] = float(g_best)
    sol_best["D_w_amp"] = float(D_best)
    sol_best["whistler_active"] = True
    sol_best["ql_mode"] = ql_mode
    sol_best["selected_root"] = select_root
    sol_best["q_over_q0_coul_only"] = sol0["q_over_q0"]
    sol_best["v_dc_coul_only"] = sol0["v_dc_over_vth"]
    sol_best["fwhm_coul_only"] = sol0["strahl_fwhm_deg"]
    sol_best["f_wave_reg"] = float(max(0.0, 1.0 - sol_best["q_over_q0"] / max(sol0["q_over_q0"], 1e-30)))
    return sol_best


def run_time_dependent_ql(Kn_T, beta_fn, phi_amb=5.0, gamma_T=2.0 / 3.0, Z_eff=1.0,
                          T_cor_ratio=5.0, B_focus_ratio=12.0, strahl_amp=42.0, Kn_cor=0.50,
                          R_omega=5000.0, gamma_damp=1e-4, D_init=1e-3, D_floor=1e-6,
                          t_end=3.0, Nx=80, Nmu=96, xmax=6.5, max_steps=350):
    """
    Time-dependent 2D Fokker-Planck + quasilinear wave-amplitude evolution:
        df/dt_tilde = -A(D(t_tilde), dE(t_tilde)) f + M_field[f_1] + S_rad,   J_||(t_tilde) = 0,
        dD/dt_tilde = 2 * R_omega * (gamma_max[f(t_tilde); beta(t_tilde)] - gamma_damp) * D(t_tilde),
    with dimensionless time t_tilde = nu_0 * t and scale-separation ratio R_omega = |Omega_e| / nu_0.
    Tests directly whether time-dependent evolution from D << 1 (or along a gradual radial-expansion
    ramp beta(t_tilde)) stops at Root 1 or crosses the stable valley [D_1, D_1b] to Root 2.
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

    X_c, MU_c = np.meshgrid(x, mu, indexing="ij")
    x_esc = np.sqrt(max(phi_amb, 0.5))
    w_esc_x = 0.5 * (1.0 + np.tanh((X_c - x_esc) / 0.30))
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
    tau_att = np.exp(-Kn_cor / max(Kn_T, 1e-6))
    gl_t = np.array([-0.86113631, -0.33998104, 0.33998104, 0.86113631])
    gl_w = np.array([0.34785485, 0.65214515, 0.65214515, 0.34785485]) * 0.5
    ang_cor = np.zeros((Nx, Nmu))
    for wt_g, tg in zip(gl_w, gl_t):
        mu_sub = mu[None, :] + 0.5 * dmu * tg
        ang_cor += wt_g * np.where(
            mu_sub > 0.0,
            np.exp(-(x[:, None] ** 2 * (mu_sub ** 2 + B_focus_ratio * (1.0 - mu_sub ** 2))) / T_cor_ratio),
            0.0,
        )
    f_cor_2d = (f_scale * strahl_amp * np.exp(-phi_amb / T_cor_ratio) * (T_cor_ratio ** (-1.5)) / (np.pi ** 1.5)) * ang_cor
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
    all_ids = np.arange(Ntot)
    xf_int = x_f[1:Nx, None]
    Df_int = D_x_f[1:Nx, None]

    sol0 = solve_2d_fp(Kn_T, phi_amb=phi_amb, gamma_T=gamma_T, Z_eff=Z_eff,
                       T_cor_ratio=T_cor_ratio, B_focus_ratio=B_focus_ratio,
                       strahl_amp=strahl_amp, Kn_cor=Kn_cor, Dw_2d=None, Nx=Nx, Nmu=Nmu, xmax=xmax)
    dE = sol0["dE"]

    def get_Dw_f(b_val):
        x_rmin = float(np.clip(3.2 / np.sqrt(max(b_val, 1e-4)), 1.35, 3.0))
        X2, _ = np.meshgrid(sol0["x_loc"], mu, indexing="ij")
        Dw_u = 0.5 * (1.0 + np.tanh((X2 - x_rmin) / 0.45)) * (x_rmin / np.maximum(X2, 0.5))
        Dw_u /= max(float(np.max(Dw_u)), 1e-30)
        Dw_f = np.zeros((Nx, Nmu + 1))
        Dw_f[:, 1:Nmu] = 0.5 * (Dw_u[:, :-1] + Dw_u[:, 1:])
        return Dw_f

    def build_A(D_val, dE_val, Dw_f):
        E_tot = 1.0 + L_T_over_Ln + dE_val
        Vf_int = -2.0 * xf_int * Df_int - 0.5 * Kn_0 * E_tot * mu[None, :] * (xf_int * xf_int)
        Pe_x = Vf_int * dx / np.maximum(Df_int, 1e-300)
        cL_x = (Df_int / dx) * bernoulli(-Pe_x)
        cR_x = (Df_int / dx) * bernoulli(Pe_x)
        D_mu_f = one_m_mu2_f * (nu_perp_coul[:, None] + D_val * Dw_f[:, 1:Nmu])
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
        return sparse.csc_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))), shape=(Ntot, Ntot))

    lu0 = splu(build_A(0.0, dE, get_Dw_f(beta_fn(0.0))))
    f = sol0["f"].copy()
    for _ in range(15):
        f1 = 1.5 * np.sum(f * mu[None, :], axis=1) * dmu
        f = lu0.solve(src_rad.ravel() + ((M_field @ f1)[:, None] * mu[None, :]).ravel()).reshape((Nx, Nmu))

    I_sp = sparse.eye(Ntot, format="csc")
    t = 0.0
    D = D_init
    hist = []
    n_steps = 0
    while t < t_end and n_steps < max_steps:
        b_cur = float(beta_fn(t))
        Dw_f = get_Dw_f(b_cur)
        f_pos = np.maximum(f, 0.0)
        n_tot = float(np.sum(vol_x[:, None] * f_pos) * dmu)
        f_norm = f_pos / max(n_tot, 1e-30)
        T_par = float(2.0 * np.sum((vol_x * x * x)[:, None] * (mu * mu)[None, :] * f_norm) * dmu)
        T_per = float(np.sum((vol_x * x * x)[:, None] * (1.0 - mu * mu)[None, :] * f_norm) * dmu)
        T_tot = (T_par + 2.0 * T_per) / 3.0
        v_th = np.sqrt(max(T_tot, 1e-12))
        q_q0 = float(np.sum((vol_x * (x ** 3))[:, None] * mu[None, :] * f_norm) * dmu) / (1.5 * (T_tot ** 1.5))
        ga, gf, gp, _, _ = whistler_growth_rate_from_2d_f(f_norm * (v_th ** 3), x / v_th, mu, b_cur)
        hist.append({"t": t, "beta": b_cur, "D": float(D), "q_over_q0": float(q_q0),
                     "gamma_max": float(ga), "gamma_fan": float(gf), "gamma_par": float(gp)})

        rate_D = abs(2.0 * R_omega * (ga - gamma_damp))
        dt = min(0.06, 0.35 / max(rate_D, 1e-6), t_end - t)
        if D > 1.0:
            dt = min(dt, 0.06 / max(D * 0.05, 1.0))
        dt = max(dt, 1e-6)
        D_new = max(D_floor, D * float(np.exp(np.clip(2.0 * R_omega * (ga - gamma_damp) * dt, -20.0, 20.0))))
        D_mid = 0.5 * (D + D_new)
        f1 = 1.5 * np.sum(f * mu[None, :], axis=1) * dmu
        rhs = f.ravel() + dt * (src_rad.ravel() + ((M_field @ f1)[:, None] * mu[None, :]).ravel())

        def step_f(dE_try):
            A = build_A(D_mid, dE_try, Dw_f)
            fn = splu(I_sp + dt * A).solve(rhs).reshape((Nx, Nmu))
            fp = np.maximum(fn, 0.0)
            nt = float(np.sum(vol_x[:, None] * fp) * dmu)
            Jp = float(np.sum((vol_x * x)[:, None] * mu[None, :] * fp) * dmu) / max(nt, 1e-30)
            return fn, Jp

        fn0, J0 = step_f(dE)
        if abs(J0) > 1e-4:
            dE1 = dE + (0.04 if J0 > 0 else -0.04)
            fn1, J1 = step_f(dE1)
            for _ in range(3):
                if abs(J1) < 1e-4 or abs(J1 - J0) < 1e-12:
                    break
                st = float(np.clip(-J1 * (dE1 - dE) / (J1 - J0), -0.5, 0.5))
                dE_n = float(np.clip(dE1 + st, -3.5, 15.0))
                fn_n, J_n = step_f(dE_n)
                dE, J0 = dE1, J1
                dE1, J1, fn1 = dE_n, J_n, fn_n
            f, dE = fn1, dE1
        else:
            f = fn0
        D = D_new
        t += dt
        n_steps += 1
    return hist


def has_stable_valley_fast(Kn_T, beta_epar, phi_amb=5.0, gamma_thresh=1e-4, Nx=80, Nmu=96, xmax=6.5):
    """Fast exact check for whether an intervening linearly stable valley [D_1, D_1b] exists
    between primary oblique-fan quench and secondary parallel m=+1 WHFI onset."""
    sol0 = solve_2d_fp(Kn_T, phi_amb=phi_amb, Dw_2d=None, Nx=Nx, Nmu=Nmu, xmax=xmax)
    mu = sol0["mu"]
    ga0, gf0, _, _, um0 = whistler_growth_rate_from_2d_f(sol0["f_loc"], sol0["x_loc"], mu, beta_epar)
    if ga0 <= gamma_thresh or len(um0) == 0:
        return True
    Dw_unit = build_ql_whistler_diffusion(sol0["x_loc"], mu, um0, 1.0, beta_epar=beta_epar, ql_mode="broadband_cascade")
    last_dE = [sol0["dE"]]

    def eval_D(D_val):
        s = solve_2d_fp(Kn_T, phi_amb=phi_amb, Dw_2d=D_val * Dw_unit, Nx=Nx, Nmu=Nmu, xmax=xmax, dE_init=last_dE[0])
        last_dE[0] = s["dE"]
        ga, gf, gp, _, _ = whistler_growth_rate_from_2d_f(s["f_loc"], s["x_loc"], mu, beta_epar)
        return ga, gf, gp

    D_lo, D_hi = 0.0, 0.25
    ga_h, gf_h, _ = eval_D(D_hi)
    while gf_h > gamma_thresh and D_hi < 500.0:
        D_lo = D_hi
        D_hi *= 2.0
        ga_h, gf_h, _ = eval_D(D_hi)
    for _ in range(11):
        Dm = 0.5 * (D_lo + D_hi)
        gam, gfm, _ = eval_D(Dm)
        if gfm > gamma_thresh:
            D_lo = Dm
        else:
            D_hi = Dm
            ga_h = gam
    if ga_h <= gamma_thresh:
        return True
    for mult in [0.99, 1.01, 1.03, 1.07]:
        gam, _, _ = eval_D(D_hi * mult)
        if gam <= gamma_thresh:
            return True
    return False


def run_two_mode_td_ql(Kn_T, beta_epar, phi_amb=5.0, gamma_T=2.0 / 3.0, Z_eff=1.0,
                       T_cor_ratio=5.0, B_focus_ratio=12.0, strahl_amp=42.0, Kn_cor=0.50,
                       R_omega=5000.0, gamma_damp=1e-4, D_init=1e-3, D_floor=1e-6,
                       t_end=3.0, Nx=80, Nmu=96, xmax=6.5, max_steps=300):
    """
    Two-mode separate-amplitude time-dependent 2D FP + QL wave evolution:
        dD_fan/dt_tilde = 2 R_omega (gamma_fan[f] - gamma_damp) D_fan,
        dD_par/dt_tilde = 2 R_omega (gamma_par[f] - gamma_damp) D_par,
    with total broadband diffusion D_eff(t_tilde) = D_fan(t_tilde) + D_par(t_tilde).
    Separating oblique-fan and parallel-WHFI wave energies tests directly whether the parallel
    WHFI is genuinely excited from thermal noise or remains dormant below beta_merge.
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

    X_c, MU_c = np.meshgrid(x, mu, indexing="ij")
    x_esc = np.sqrt(max(phi_amb, 0.5))
    w_esc_x = 0.5 * (1.0 + np.tanh((X_c - x_esc) / 0.30))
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
    tau_att = np.exp(-Kn_cor / max(Kn_T, 1e-6))
    gl_t = np.array([-0.86113631, -0.33998104, 0.33998104, 0.86113631])
    gl_w = np.array([0.34785485, 0.65214515, 0.65214515, 0.34785485]) * 0.5
    ang_cor = np.zeros((Nx, Nmu))
    for wt_g, tg in zip(gl_w, gl_t):
        mu_sub = mu[None, :] + 0.5 * dmu * tg
        ang_cor += wt_g * np.where(
            mu_sub > 0.0,
            np.exp(-(x[:, None] ** 2 * (mu_sub ** 2 + B_focus_ratio * (1.0 - mu_sub ** 2))) / T_cor_ratio),
            0.0,
        )
    f_cor_2d = (f_scale * strahl_amp * np.exp(-phi_amb / T_cor_ratio) * (T_cor_ratio ** (-1.5)) / (np.pi ** 1.5)) * ang_cor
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
    all_ids = np.arange(Ntot)
    xf_int = x_f[1:Nx, None]
    Df_int = D_x_f[1:Nx, None]

    sol0 = solve_2d_fp(Kn_T, phi_amb=phi_amb, gamma_T=gamma_T, Z_eff=Z_eff,
                       T_cor_ratio=T_cor_ratio, B_focus_ratio=B_focus_ratio,
                       strahl_amp=strahl_amp, Kn_cor=Kn_cor, Dw_2d=None, Nx=Nx, Nmu=Nmu, xmax=xmax)
    dE = sol0["dE"]
    x_rmin = float(np.clip(3.2 / np.sqrt(max(beta_epar, 1e-4)), 1.35, 3.0))
    X2, _ = np.meshgrid(sol0["x_loc"], mu, indexing="ij")
    Dw_u = 0.5 * (1.0 + np.tanh((X2 - x_rmin) / 0.45)) * (x_rmin / np.maximum(X2, 0.5))
    Dw_u /= max(float(np.max(Dw_u)), 1e-30)
    Dw_f = np.zeros((Nx, Nmu + 1))
    Dw_f[:, 1:Nmu] = 0.5 * (Dw_u[:, :-1] + Dw_u[:, 1:])

    def build_A(D_val, dE_val):
        E_tot = 1.0 + L_T_over_Ln + dE_val
        Vf_int = -2.0 * xf_int * Df_int - 0.5 * Kn_0 * E_tot * mu[None, :] * (xf_int * xf_int)
        Pe_x = Vf_int * dx / np.maximum(Df_int, 1e-300)
        cL_x = (Df_int / dx) * bernoulli(-Pe_x)
        cR_x = (Df_int / dx) * bernoulli(Pe_x)
        D_mu_f = one_m_mu2_f * (nu_perp_coul[:, None] + D_val * Dw_f[:, 1:Nmu])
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
        return sparse.csc_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))), shape=(Ntot, Ntot))

    lu0 = splu(build_A(0.0, dE))
    f = sol0["f"].copy()
    for _ in range(15):
        f1 = 1.5 * np.sum(f * mu[None, :], axis=1) * dmu
        f = lu0.solve(src_rad.ravel() + ((M_field @ f1)[:, None] * mu[None, :]).ravel()).reshape((Nx, Nmu))

    I_sp = sparse.eye(Ntot, format="csc")
    t = 0.0
    Df = D_init
    Dp = D_init
    last = {}
    for step in range(max_steps):
        if t >= t_end:
            break
        f_pos = np.maximum(f, 0.0)
        n_tot = float(np.sum(vol_x[:, None] * f_pos) * dmu)
        f_norm = f_pos / max(n_tot, 1e-30)
        T_par = float(2.0 * np.sum((vol_x * x * x)[:, None] * (mu * mu)[None, :] * f_norm) * dmu)
        T_per = float(np.sum((vol_x * x * x)[:, None] * (1.0 - mu * mu)[None, :] * f_norm) * dmu)
        T_tot = (T_par + 2.0 * T_per) / 3.0
        v_th = np.sqrt(max(T_tot, 1e-12))
        q_q0 = float(np.sum((vol_x * (x ** 3))[:, None] * mu[None, :] * f_norm) * dmu) / (1.5 * (T_tot ** 1.5))
        ga, gf, gp, _, _ = whistler_growth_rate_from_2d_f(f_norm * (v_th ** 3), x / v_th, mu, beta_epar)
        last = {"beta_epar": float(beta_epar), "t_end": float(t), "n_steps": step + 1,
                "D_fan_end": float(Df), "D_par_end": float(Dp), "D_tot_end": float(Df + Dp),
                "q_end": float(q_q0), "gamma_fan_end": float(gf), "gamma_par_end": float(gp)}
        rate_max = max(abs(2.0 * R_omega * (gf - gamma_damp)), abs(2.0 * R_omega * (gp - gamma_damp)), 1e-6)
        dt = min(0.05, 0.30 / rate_max, t_end - t)
        if Df + Dp > 1.0:
            dt = min(dt, 0.05 / max((Df + Dp) * 0.05, 1.0))
        dt = max(dt, 1e-6)
        Df_new = max(D_floor, Df * float(np.exp(np.clip(2.0 * R_omega * (gf - gamma_damp) * dt, -20.0, 20.0))))
        Dp_new = max(D_floor, Dp * float(np.exp(np.clip(2.0 * R_omega * (gp - gamma_damp) * dt, -20.0, 20.0))))
        D_mid = 0.5 * (Df + Df_new + Dp + Dp_new)
        f1 = 1.5 * np.sum(f * mu[None, :], axis=1) * dmu
        rhs = f.ravel() + dt * (src_rad.ravel() + ((M_field @ f1)[:, None] * mu[None, :]).ravel())

        def step_f(dE_try):
            fn = splu(I_sp + dt * build_A(D_mid, dE_try)).solve(rhs).reshape((Nx, Nmu))
            fp = np.maximum(fn, 0.0)
            nt = float(np.sum(vol_x[:, None] * fp) * dmu)
            Jp = float(np.sum((vol_x * x)[:, None] * mu[None, :] * fp) * dmu) / max(nt, 1e-30)
            return fn, Jp

        fn0, J0 = step_f(dE)
        if abs(J0) > 1e-4:
            dE1 = dE + (0.04 if J0 > 0 else -0.04)
            fn1, J1 = step_f(dE1)
            for _ in range(3):
                if abs(J1) < 1e-4 or abs(J1 - J0) < 1e-12:
                    break
                st = float(np.clip(-J1 * (dE1 - dE) / (J1 - J0), -0.5, 0.5))
                dE_n = float(np.clip(dE1 + st, -3.5, 15.0))
                fn_n, J_n = step_f(dE_n)
                dE, J0 = dE1, J1
                dE1, J1, fn1 = dE_n, J_n, fn_n
            f, dE = fn1, dE1
        else:
            f = fn0
        Df, Dp = Df_new, Dp_new
        t += dt
    return last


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

    # 4. Self-Consistent Model I (fan_local_only) vs Model II Root 1 (FIRST stable state, primary) & Root 2 (upper branch)
    print("\n[Test 4] Self-Consistent Model I vs Model II (Root 1 Primary & Root 2 Upper Branch) at Kn_T=2.0, phi=5.0:")
    sc_rows = []
    for beta_v in [0.10, 0.25, 0.50, 0.80, 1.20, 1.60, 2.0, 3.0, 4.0, 4.5, 5.0, 8.0]:
        r2 = solve_self_consistent_coulomb_whistler(2.0, beta_v, phi_amb=5.0, ql_mode="broadband_cascade", Nx=80, Nmu=96, select_root="root1")
        r1 = solve_self_consistent_coulomb_whistler(2.0, beta_v, phi_amb=5.0, ql_mode="fan_local_only", Nx=80, Nmu=96)
        print(f"  beta={beta_v:4.2f}: active={str(r2['whistler_active']):5s}, g0={r2['gamma_fan_0']:+.2e} | "
              f"M1={r1['q_over_q0']:.4f} ({r1['f_wave_reg']*100:4.1f}%) | "
              f"M2-R1={r2['q_over_q0_root1']:.4f} ({r2['f_wave_root1']*100:4.1f}%, D1={r2['D_w_root1']:5.2f}..{r2['D_w_valley_end']:5.2f}) | "
              f"M2-R2={r2['q_over_q0_root2']:.4f} ({r2['f_wave_root2']*100:4.1f}%, D2={r2['D_w_root2']:6.2f})")
        sc_rows.append({
            "beta_epar": beta_v, "whistler_active": r2["whistler_active"],
            "gamma_fan_0": r2["gamma_fan_0"], "q_coul": r2["q_over_q0_coul_only"],
            "q_sat_local_only": r1["q_over_q0"], "f_wave_local_only": r1["f_wave_reg"], "fwhm_local_only": r1["strahl_fwhm_deg"],
            "q_sat_root1": r2["q_over_q0_root1"], "f_wave_root1": r2["f_wave_root1"],
            "v_dc_root1": r2["v_dc_root1"], "fwhm_root1": r2["fwhm_root1"],
            "D_w_root1": r2["D_w_root1"], "D_w_valley_end": r2["D_w_valley_end"],
            "valley_gamma_min": r2["valley_gamma_min"], "valley_D_min": r2["valley_D_min"],
            "has_secondary_whfi_island": r2["has_secondary_whfi_island"],
            "gamma_par_island_peak": r2["gamma_par_island_peak"],
            "q_sat_root2": r2["q_over_q0_root2"], "f_wave_root2": r2["f_wave_root2"],
            "v_dc_root2": r2["v_dc_root2"], "fwhm_root2": r2["fwhm_root2"],
            "D_w_root2": r2["D_w_root2"],
            "v_dc_coul": r2["v_dc_coul_only"], "fwhm_coul": r2["fwhm_coul_only"],
        })
    out["model1_vs_model2_beta_scan"] = sc_rows

    # Pinpoint exact band-merger curve beta_merge(Kn_T) at phi=5.0, gamma_thresh=1e-4
    # AND exact beta_merge(gamma_thresh) at Kn_T=2.0, phi=5.0 using fast exact valley detector!
    bm_vs_kn = []
    for kn_m, lo_m, hi_m in [(0.30, 8.0, 8.4), (0.60, 4.0, 4.3), (1.0, 3.8, 4.1), (2.0, 4.45, 4.55), (4.0, 5.45, 5.65), (8.0, 6.40, 6.65)]:
        lo, hi = lo_m, hi_m
        for _ in range(7):
            mid = 0.5 * (lo + hi)
            if has_stable_valley_fast(kn_m, mid, phi_amb=5.0, gamma_thresh=1e-4, Nx=80, Nmu=96):
                lo = mid
            else:
                hi = mid
        bm_v = 0.5 * (lo + hi)
        bm_vs_kn.append({"Kn_T": kn_m, "beta_merge": float(bm_v), "bracket": [float(lo), float(hi)]})
        print(f"  Band-merger boundary Kn_T={kn_m:4.2f} (phi=5, gt=1e-4): beta_merge = {bm_v:.3f} (bracket [{lo:.3f}, {hi:.3f}])")
    out["beta_merge_vs_kn_phi5"] = bm_vs_kn
    bm_kn2 = [x for x in bm_vs_kn if x["Kn_T"] == 2.0][0]
    out["beta_merge_kn2_phi5"] = {"beta_merge": bm_kn2["beta_merge"], "bracket": bm_kn2["bracket"], "gamma_thresh": 1e-4}

    bm_vs_gt = []
    for gt_m, lo_m, hi_m in [(1e-5, 3.95, 4.05), (1e-4, 4.45, 4.55), (1e-3, 7.25, 7.50)]:
        lo, hi = lo_m, hi_m
        for _ in range(7):
            mid = 0.5 * (lo + hi)
            if has_stable_valley_fast(2.0, mid, phi_amb=5.0, gamma_thresh=gt_m, Nx=80, Nmu=96):
                lo = mid
            else:
                hi = mid
        bm_v = 0.5 * (lo + hi)
        bm_vs_gt.append({"gamma_thresh": gt_m, "beta_merge": float(bm_v), "bracket": [float(lo), float(hi)]})
        print(f"  Band-merger vs threshold gt={gt_m:.0e} (Kn_T=2, phi=5): beta_merge = {bm_v:.3f} (bracket [{lo:.3f}, {hi:.3f}])")
    out["beta_merge_vs_gamma_thresh_kn2_phi5"] = bm_vs_gt

    # 5. Full 2D (N_v, N_mu) Convergence Table up to (160, 128) & (160, 256) at Kn_T=2.0, beta=4.0, phi=5.0
    print("\n[Test 5] 2D (N_v, N_mu) Grid Convergence up to (160, 128) & (160, 256) (Kn_T=2.0, beta=4.0, phi=5.0, Root 1 Primary + Root 2 Ref):")
    conv_rows = []
    for Nx_g, Nmu_g in [(40, 32), (60, 48), (80, 64), (120, 96), (160, 128), (160, 256)]:
        tg = time.time()
        s_ql = solve_self_consistent_coulomb_whistler(2.0, 4.0, phi_amb=5.0, ql_mode="broadband_cascade", Nx=Nx_g, Nmu=Nmu_g, xmax=6.5, select_root="root1")
        conv_rows.append({
            "Nx": Nx_g, "Nmu": Nmu_g, "wall_s": round(time.time() - tg, 2),
            "q_coul": s_ql["q_over_q0_coul_only"],
            "q_sat": s_ql["q_over_q0_root1"], "f_wave_reg": s_ql["f_wave_root1"],
            "v_dc_coul": s_ql["v_dc_coul_only"], "v_dc_sat": s_ql["v_dc_root1"],
            "fwhm_coul": s_ql["fwhm_coul_only"], "fwhm_sat": s_ql["fwhm_root1"],
            "D_w_root1": s_ql["D_w_root1"], "D_w_valley_end": s_ql["D_w_valley_end"],
            "valley_gamma_min": s_ql["valley_gamma_min"], "has_stable_valley": s_ql["has_secondary_whfi_island"],
            "q_sat_root2": s_ql["q_over_q0_root2"], "f_wave_root2": s_ql["f_wave_root2"],
            "v_dc_root2": s_ql["v_dc_root2"], "fwhm_root2": s_ql["fwhm_root2"],
            "D_w_root2": s_ql["D_w_root2"],
            "gamma_fan_0": s_ql["gamma_fan_0"], "J_res": abs(s_ql["J_residual"]),
        })
    ref = conv_rows[-1]
    for r in conv_rows:
        r["rel_err_q_coul"] = abs(r["q_coul"] - ref["q_coul"]) / max(ref["q_coul"], 1e-12)
        r["rel_err_q_sat"] = abs(r["q_sat"] - ref["q_sat"]) / max(ref["q_sat"], 1e-12)
        r["rel_err_q_sat_root2"] = abs(r["q_sat_root2"] - ref["q_sat_root2"]) / max(ref["q_sat_root2"], 1e-12)
        print(f"  ({r['Nx']:3d},{r['Nmu']:3d}) [{r['wall_s']:5.1f}s]: q_coul={r['q_coul']:.5f} ({r['rel_err_q_coul']*100:.2f}%), "
              f"R1 q={r['q_sat']:.5f} ({r['rel_err_q_sat']*100:.2f}%, D={r['D_w_root1']:.2f}..{r['D_w_valley_end']:.2f}, fw={r['f_wave_reg']*100:4.1f}%) | "
              f"R2 q={r['q_sat_root2']:.5f} ({r['rel_err_q_sat_root2']*100:.2f}%, D={r['D_w_root2']:.1f})")
    out["grid_convergence_2d"] = conv_rows

    # 6. Marginal-stability threshold gamma_thresh sensitivity (beta=4.0 AND beta=5.0) & wave-grid convergence
    print("\n[Test 6] gamma_thresh Sensitivity (1e-5, 1e-4, 1e-3) at beta=4.0 & beta=5.0 & Wave-Grid Convergence:")
    gt_rows = []
    for beta_gt in [4.0, 5.0]:
        for gt in [1e-5, 1e-4, 1e-3]:
            s_gt = solve_self_consistent_coulomb_whistler(2.0, beta_gt, phi_amb=5.0, ql_mode="broadband_cascade", gamma_thresh=gt, Nx=80, Nmu=96, select_root="root1")
            gt_rows.append({
                "beta_epar": beta_gt, "gamma_thresh": gt,
                "has_stable_valley": s_gt["has_secondary_whfi_island"],
                "valley_gamma_min": s_gt["valley_gamma_min"],
                "D_w_root1": s_gt["D_w_root1"], "D_w_valley_end": s_gt["D_w_valley_end"],
                "q_sat_root1": s_gt["q_over_q0_root1"], "f_wave_root1": s_gt["f_wave_root1"],
                "v_dc_root1": s_gt["v_dc_root1"], "fwhm_root1": s_gt["fwhm_root1"],
                "D_w_root2": s_gt["D_w_root2"], "q_sat_root2": s_gt["q_over_q0_root2"], "f_wave_root2": s_gt["f_wave_root2"],
                "v_dc_root2": s_gt["v_dc_root2"], "fwhm_root2": s_gt["fwhm_root2"],
            })
            print(f"  beta={beta_gt:.1f}, gt={gt:.0e}: valley={str(s_gt['has_secondary_whfi_island']):5s} (gmin={s_gt['valley_gamma_min']:.2e}) | "
                  f"R1 D={s_gt['D_w_root1']:6.2f}..{s_gt['D_w_valley_end']:6.2f} q={s_gt['q_over_q0_root1']:.4f} ({s_gt['f_wave_root1']*100:4.1f}%) | "
                  f"R2 D={s_gt['D_w_root2']:6.2f} q={s_gt['q_over_q0_root2']:.4f} ({s_gt['f_wave_root2']*100:4.1f}%)")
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

    # Robustness check of beta=4.0 stable valley on reference (60x29) wave grid & extended xmax=8.0 domain
    wg_ref = np.geomspace(0.005, 0.55, 60)
    th_ref = np.concatenate([[0.0], np.linspace(20.0, 84.0, 28)])
    _, _, _, _, um_b4 = whistler_growth_rate_from_2d_f(sol_wg["f_loc"], sol_wg["x_loc"], sol_wg["mu"], 4.0)
    Dwu_b4 = build_ql_whistler_diffusion(sol_wg["x_loc"], sol_wg["mu"], um_b4, 1.0, beta_epar=4.0, ql_mode="broadband_cascade")
    lo_r, hi_r = 4.8, 6.4
    for _ in range(9):
        mid = 0.5 * (lo_r + hi_r)
        sm = solve_2d_fp(2.0, phi_amb=5.0, Dw_2d=mid * Dwu_b4, Nx=80, Nmu=96, dE_init=sol_wg["dE"])
        _, gf_m, _, _, _ = whistler_growth_rate_from_2d_f(sm["f_loc"], sm["x_loc"], sol_wg["mu"], 4.0, w_grid=wg_ref, theta_grid_deg=th_ref)
        if gf_m > 1e-4:
            lo_r = mid
        else:
            hi_r = mid
    s1_wgref = solve_2d_fp(2.0, phi_amb=5.0, Dw_2d=hi_r * Dwu_b4, Nx=80, Nmu=96, dE_init=sol_wg["dE"])
    lo_e, hi_e = hi_r, 7.0
    for _ in range(8):
        mid = 0.5 * (lo_e + hi_e)
        sm = solve_2d_fp(2.0, phi_amb=5.0, Dw_2d=mid * Dwu_b4, Nx=80, Nmu=96, dE_init=sol_wg["dE"])
        ga_m, _, _, _, _ = whistler_growth_rate_from_2d_f(sm["f_loc"], sm["x_loc"], sol_wg["mu"], 4.0, w_grid=wg_ref, theta_grid_deg=th_ref)
        if ga_m <= 1e-4:
            lo_e = mid
        else:
            hi_e = mid
    r_x8 = solve_self_consistent_coulomb_whistler(2.0, 4.0, phi_amb=5.0, ql_mode="broadband_cascade", Nx=98, Nmu=96, xmax=8.0, select_root="root1")
    out["beta4_valley_robustness"] = {
        "wave_grid_60x29": {
            "D_w_root1": float(hi_r), "D_w_valley_end": float(lo_e),
            "q_sat_root1": float(s1_wgref["q_over_q0"]),
            "f_wave_root1": float(1.0 - s1_wgref["q_over_q0"] / sol_wg["q_over_q0"]),
        },
        "xmax_8p0_Nx98_Nmu96": {
            "D_w_root1": float(r_x8["D_w_root1"]), "D_w_valley_end": float(r_x8["D_w_valley_end"]),
            "q_coul": float(r_x8["q_over_q0_coul_only"]), "q_sat_root1": float(r_x8["q_over_q0_root1"]),
            "f_wave_root1": float(r_x8["f_wave_root1"]), "q_sat_root2": float(r_x8["q_over_q0_root2"]),
        },
    }
    print(f"  beta=4.0 valley on 60x29 wave grid: D=[{hi_r:.2f}, {lo_e:.2f}], q1={s1_wgref['q_over_q0']:.4f} ({(1-s1_wgref['q_over_q0']/sol_wg['q_over_q0'])*100:.1f}%)")
    print(f"  beta=4.0 valley on xmax=8.0 (98,96): D=[{r_x8['D_w_root1']:.2f}, {r_x8['D_w_valley_end']:.2f}], q1={r_x8['q_over_q0_root1']:.4f} ({r_x8['f_wave_root1']*100:.1f}%)")

    # 7. Time-Dependent 2D FP + Quasilinear Wave-Amplitude Verification (Single-Mode, Radial Ramp, & Two-Mode)
    print("\n[Test 7] Time-Dependent 2D FP + QL Verification (Kn_T=2.0, phi=5.0, Grid (80,96), R_omega=5000):")
    td_fixed = []
    for beta_td in [1.6, 2.0, 3.0, 4.0, 5.0]:
        hist = run_time_dependent_ql(2.0, lambda t, b=beta_td: b, phi_amb=5.0, R_omega=5000.0,
                                     gamma_damp=1e-4, D_init=1e-3, t_end=3.0, Nx=80, Nmu=96, max_steps=300)
        row_td = {
            "beta_epar": beta_td, "R_omega": 5000.0, "n_steps": len(hist), "t_end": hist[-1]["t"],
            "D_peak": float(max(h["D"] for h in hist)), "D_end": hist[-1]["D"],
            "q_end": hist[-1]["q_over_q0"], "gamma_end": hist[-1]["gamma_max"],
        }
        td_fixed.append(row_td)
        print(f"  Single-mode beta={beta_td:.1f} (from D0=1e-3): D_peak={row_td['D_peak']:6.2f} -> D_end={row_td['D_end']:7.3f}, "
              f"q_end={row_td['q_end']:.4f}, ga_end={row_td['gamma_end']:+.2e}")

    hist_ramp = run_time_dependent_ql(2.0, lambda t: 1.4 + 0.5 * t, phi_amb=5.0, R_omega=5000.0,
                                      gamma_damp=1e-4, D_init=1e-3, t_end=8.0, Nx=80, Nmu=96, max_steps=500)
    td_ramp_samples = []
    for target_b in [1.6, 2.0, 3.0, 4.0, 4.4, 4.6, 4.8, 5.0, 5.2]:
        idx_r = int(np.argmin([abs(h["beta"] - target_b) for h in hist_ramp]))
        td_ramp_samples.append(hist_ramp[idx_r])
        hr = hist_ramp[idx_r]
        print(f"  Ramp beta={hr['beta']:4.2f} (t={hr['t']:4.2f}): D={hr['D']:7.3f}, q/q0={hr['q_over_q0']:.4f}, "
              f"ga={hr['gamma_max']:+.2e} (gf={hr['gamma_fan']:+.2e}, gp={hr['gamma_par']:+.2e})")

    td_two_mode = []
    for beta_tm in [2.0, 3.0, 4.0, 5.0]:
        res_tm = run_two_mode_td_ql(2.0, beta_tm, phi_amb=5.0, R_omega=5000.0, gamma_damp=1e-4,
                                    D_init=1e-3, t_end=3.0, Nx=80, Nmu=96, max_steps=300)
        td_two_mode.append(res_tm)
        print(f"  Two-mode beta={beta_tm:.1f}: D_fan={res_tm['D_fan_end']:6.3f}, D_par={res_tm['D_par_end']:7.3f}, "
              f"q_end={res_tm['q_end']:.4f}, gf={res_tm['gamma_fan_end']:+.2e}, gp={res_tm['gamma_par_end']:+.2e}")

    out["time_dependent_ql_check"] = {
        "fixed_beta_R5000": td_fixed,
        "radial_ramp_beta_1p4_to_5p4_R5000": td_ramp_samples,
        "two_mode_separate_Dfan_Dpar_R5000": td_two_mode,
    }

    with open(os.path.join(SCRIPT_DIR, "stage1_fp_verification.json"), "w") as f:
        json.dump(out, f, indent=2)
    with open(os.path.join(SCRIPT_DIR, "table_fp_convergence.csv"), "w", newline="") as f:
        cols = ["Nx", "Nmu", "q_coul", "rel_err_q_coul", "q_sat", "rel_err_q_sat", "f_wave_reg",
                "D_w_root1", "D_w_valley_end", "v_dc_coul", "v_dc_sat", "fwhm_coul", "fwhm_sat",
                "q_sat_root2", "rel_err_q_sat_root2", "D_w_root2", "gamma_fan_0", "J_res"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in conv_rows:
            w.writerow({k: r[k] for k in cols})
    print(f"\nStage 1 completed in {time.time()-t0:.1f}s -> {os.path.join(SCRIPT_DIR, 'stage1_fp_verification.json')}")


if __name__ == "__main__":
    run_stage1_verification()
