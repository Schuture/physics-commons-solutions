#!/usr/bin/env python3
"""
Microscopic Electro-Optic Distributed-Trap Generation-Recombination Model
for Spontaneous Birefringence Noise in Crystalline GaAs/AlGaAs Mirror Coatings
(Problem PC-009245).

Reproduces all analytical derivations, exact 4x4/2x2 Bragg-stack electro-optic
couplings, convergence tables, stochastic continuous-time Markov (telegraph)
Monte Carlo verification, generalized KWW scaling-theorem checks, 2D HG_mn
spatial mode averages (split-domain Gauss-Legendre), finite correlation-length
bounds, and cross-dataset quantitative comparisons against Kedar et al. (2023),
Yu et al. (2023), Tanioka et al. (2023), Zhang et al. (2024), Wu et al. (2026),
and Ma et al. (2026a, 2026b).

Reproduction command:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 gaas_biref_model.py
"""

import json
import os
import time
import numpy as np
from scipy import integrate, special
from scipy.optimize import brentq
from scipy.signal import welch

# Physical constants (SI, CODATA 2018)
C0 = 2.99792458e8
EPS0 = 8.8541878128e-12
E_CHARGE = 1.602176634e-19
HBAR = 1.054571817e-34
KB = 1.380649e-23


# =============================================================================
# PART 1: EXACT (100)-ZINCBLENDE -43m ELECTRO-OPTIC & 4x4/2x2 BRAGG STACK
# =============================================================================

def zincblende_permittivity_tensor(n0, r41, E_vec, clamped=True, p44=-0.072, d14=-2.69e-12):
    """
    Exact 3x3 permittivity tensor in crystallographic [010](x), [001](y), [100](z)
    basis for zincblende (-43m) crystal under electric field E_vec = (Ex, Ey, Ez).
    Impermeability: B = (1/n0^2) I + delta B, with
      delta B_yz = r_eff * Ex,  delta B_zx = r_eff * Ey,  delta B_xy = r_eff * Ez
    where r_eff = r41 (clamped) or r41 + p44 * d14 (unclamped, secondary piezo-elasto-optic).
    By exact block-matrix inversion, the Schur complement for k || z (Dz = 0) equals
    (B_{perp,perp})^{-1} IDENTICALLY, cancelling Ex and Ey to ALL orders in the linear
    Pockels tensor:
      eps_t^{[011],[01-1]} = diag(n0^2 / (1 + n0^2 r_eff Ez), n0^2 / (1 - n0^2 r_eff Ez)).
    """
    r_eff = r41 if clamped else (r41 + p44 * d14)
    Ex, Ey, Ez = E_vec
    B = np.array([
        [1.0 / n0**2, r_eff * Ez, r_eff * Ey],
        [r_eff * Ez, 1.0 / n0**2, r_eff * Ex],
        [r_eff * Ey, r_eff * Ex, 1.0 / n0**2],
    ], dtype=np.float64)
    eps = np.linalg.inv(B)
    eps_t = eps[:2, :2] - np.outer(eps[:2, 2], eps[2, :2]) / eps[2, 2]
    U45 = np.array([[1.0, 1.0], [1.0, -1.0]]) / np.sqrt(2.0)
    eps_t_45 = U45.T @ eps_t @ U45
    return eps, eps_t, eps_t_45


def transfer_matrix_2x2(n_inc, n_layers, d_layers, n_sub, lam):
    """Exact 2x2 Abeles characteristic matrix for normal incidence."""
    k0 = 2.0 * np.pi / lam
    M = np.eye(2, dtype=np.complex128)
    for n, d in zip(n_layers, d_layers):
        delta = k0 * n * d
        cd, sd = np.cos(delta), np.sin(delta)
        Mj = np.array([[cd, -1j * sd / n], [-1j * n * sd, cd]], dtype=np.complex128)
        M = M @ Mj
    A = M[0, 0] + M[0, 1] * n_sub
    B = M[1, 0] + M[1, 1] * n_sub
    r = (n_inc * A - B) / (n_inc * A + B)
    t = 2.0 * n_inc / (n_inc * A + B)
    return r, t, M


def transfer_matrix_4x4_anisotropic(n_inc, eps_t_layers, d_layers, n_sub, lam):
    """
    Exact 4x4 normal-incidence transfer matrix for arbitrary symmetric 2x2
    transverse permittivity tensors eps_t in each layer.
    Returns 2x2 complex reflection Jones matrix R_J.
    """
    k0 = 2.0 * np.pi / lam
    M_tot = np.eye(4, dtype=np.complex128)
    for eps_t, d in zip(eps_t_layers, d_layers):
        eigvals, V = np.linalg.eigh(eps_t)
        ns = np.sqrt(eigvals)
        C = V @ np.diag(np.cos(k0 * ns * d)) @ V.T
        S_inv_n = V @ np.diag(np.sin(k0 * ns * d) / ns) @ V.T
        S_n = V @ np.diag(ns * np.sin(k0 * ns * d)) @ V.T
        Mj = np.zeros((4, 4), dtype=np.complex128)
        Mj[:2, :2] = C
        Mj[:2, 2:] = -1j * S_inv_n
        Mj[2:, :2] = -1j * S_n
        Mj[2:, 2:] = C
        M_tot = M_tot @ Mj
    A = M_tot[:2, :2] + n_sub * M_tot[:2, 2:]
    B = M_tot[2:, :2] + n_sub * M_tot[2:, 2:]
    P_inc = 0.5 * (A + B / n_inc)
    P_ref = 0.5 * (A - B / n_inc)
    return P_ref @ np.linalg.inv(P_inc)


def solve_multilayer_ez_fourier(k_perp, d_layers, eps_layers, eps_vac, eps_sub, z1, z2):
    """
    Exact 2D Fourier-space Poisson BVP solver for a piecewise-constant layered dielectric
    stack (vacuum eps_vac for z < 0, semi-infinite substrate eps_sub for z > L_tot) with
    point sheet charges +1 at z1 and -1 at z2 (normalized by e / eps0).
    Returns exact layer-averaged E_z(k_perp) in each layer.
    """
    N = len(d_layers)
    z_edges = np.concatenate([[0.0], np.cumsum(d_layers)])
    pts = sorted(set(list(z_edges) + [z1, z2]))
    M = len(pts) - 1
    slab_eps, slab_dz = [], []
    for m in range(M):
        zm = 0.5 * (pts[m] + pts[m + 1])
        idx = min(max(int(np.searchsorted(z_edges, zm, side="right") - 1), 0), N - 1)
        slab_eps.append(eps_layers[idx])
        slab_dz.append(pts[m + 1] - pts[m])

    A = np.zeros((M + 1, M + 1), dtype=np.float64)
    rhs = np.zeros(M + 1, dtype=np.float64)
    k = float(k_perp)
    A[0, 0] += eps_vac * k
    A[M, M] += eps_sub * k
    for m in range(M):
        h, em = slab_dz[m], slab_eps[m]
        kh = k * h
        if kh < 1e-5:
            c_diag = (em / h) * (1.0 + kh * kh / 3.0)
            c_off = (em / h) * (1.0 - kh * kh / 6.0)
        else:
            c_diag = em * k / np.tanh(kh)
            c_off = em * k / np.sinh(kh)
        A[m, m] += c_diag
        A[m, m + 1] -= c_off
        A[m + 1, m] -= c_off
        A[m + 1, m + 1] += c_diag
    rhs[pts.index(z1)] = +1.0
    rhs[pts.index(z2)] = -1.0
    phi = np.linalg.solve(A, rhs)
    ez_layer = np.zeros(N)
    for idx in range(N):
        ez_layer[idx] = -(phi[pts.index(z_edges[idx + 1])] - phi[pts.index(z_edges[idx])]) / d_layers[idx]
    return ez_layer


def analyze_bragg_stack(name, n_inc, n_layers, d_layers, n_sub, lam, r41_layers, eps_dc_layers, Nz=401):
    """Exact electromagnetic and electro-optic analysis of a multilayer Bragg stack."""
    r0, t0, _ = transfer_matrix_2x2(n_inc, n_layers, d_layers, n_sub, lam)
    k0 = 2.0 * np.pi / lam
    N = len(n_layers)

    # 1) Central finite-difference d(phi_r)/dn_k
    dn = 1e-7
    dphi_dn_fd = np.zeros(N)
    for k in range(N):
        np_a = n_layers.copy(); np_a[k] += dn
        nm_a = n_layers.copy(); nm_a[k] -= dn
        rp, _, _ = transfer_matrix_2x2(n_inc, np_a, d_layers, n_sub, lam)
        rm, _, _ = transfer_matrix_2x2(n_inc, nm_a, d_layers, n_sub, lam)
        dphi_dn_fd[k] = np.imag(((rp - rm) / (2.0 * dn)) / r0)

    # 2) Exact standing-wave perturbation integral & optical intensity moments
    E_cur = 1.0 + r0
    H_cur = n_inc * (1.0 - r0)
    dphi_dn_sw = np.zeros(N)
    I_avg = np.zeros(N)   # <|E(z)/E_inc|^2>
    I2_avg = np.zeros(N)  # <|E(z)/E_inc|^4>
    for k in range(N):
        n = n_layers[k]
        d = d_layers[k]
        zs = np.linspace(0.0, d, Nz)
        deltas = k0 * n * zs
        Ez = np.cos(deltas) * E_cur + 1j * (np.sin(deltas) / n) * H_cur
        Hz = 1j * n * np.sin(deltas) * E_cur + np.cos(deltas) * H_cur
        I_avg[k] = np.trapezoid(np.abs(Ez)**2, zs) / d
        I2_avg[k] = np.trapezoid(np.abs(Ez)**4, zs) / d
        int_E2 = np.trapezoid(Ez**2, zs)
        dphi_dn_sw[k] = np.imag((1j * k0 * n / n_inc * int_E2) / r0)
        E_cur, H_cur = Ez[-1], Hz[-1]

    # 3) Exact analytical infinite quarter-wave stack theorem:
    # dphi_r / dn_k = (pi * n_inc / nH^2) * (nL / nH)^(2 * floor(k/2))
    nH, nL = n_layers[0], n_layers[1]
    dphi_dn_qw_closed = np.array([(np.pi * n_inc / nH**2) * (nL / nH)**(2 * (k // 2)) for k in range(N)])

    # 4) Exact 4x4 anisotropic verification for uniform Ez and transverse Ex (all-orders check!)
    E_test = 1.0e5  # V/m
    eps_Ez_p = [zincblende_permittivity_tensor(n_layers[k], r41_layers[k], (0.0, 0.0, E_test))[2] for k in range(N)]
    eps_Ez_m = [zincblende_permittivity_tensor(n_layers[k], r41_layers[k], (0.0, 0.0, -E_test))[2] for k in range(N)]
    R_p = transfer_matrix_4x4_anisotropic(n_inc, eps_Ez_p, d_layers, n_sub, lam)
    R_m = transfer_matrix_4x4_anisotropic(n_inc, eps_Ez_m, d_layers, n_sub, lam)
    offdiag_4x4 = max(abs(R_p[0, 1]), abs(R_p[1, 0]))
    dphi_slow_4x4 = np.imag((R_p[0, 0] - R_m[0, 0]) / (2.0 * E_test * r0))
    dphi_fast_4x4 = np.imag((R_p[1, 1] - R_m[1, 1]) / (2.0 * E_test * r0))
    antisym_err = abs(dphi_slow_4x4 + dphi_fast_4x4) / abs(dphi_slow_4x4)

    # Transverse field Ex check: by exact block inversion Schur(B^-1) = (B_perp,perp)^-1,
    # Ex cancels IDENTICALLY to ALL orders (residual is pure float64 rounding ~1e-15).
    eps_Ex_p = [zincblende_permittivity_tensor(n_layers[k], r41_layers[k], (E_test, 0.0, 0.0))[2] for k in range(N)]
    eps_Ex_m = [zincblende_permittivity_tensor(n_layers[k], r41_layers[k], (-E_test, 0.0, 0.0))[2] for k in range(N)]
    Rx_p = transfer_matrix_4x4_anisotropic(n_inc, eps_Ex_p, d_layers, n_sub, lam)
    Rx_m = transfer_matrix_4x4_anisotropic(n_inc, eps_Ex_m, d_layers, n_sub, lam)
    dphi_Ex_all_orders_resid = float(max(abs(Rx_p[0, 0] - r0), abs(Rx_p[1, 1] - r0), abs(Rx_p[0, 1]), abs(Rx_m[0, 0] - r0)))
    # Also verify directly at huge field Ex = 1e8 V/m that Schur(inv(B)) == inv(B_perp) to machine precision
    _, eps_t_huge, _ = zincblende_permittivity_tensor(nH, r41_layers[0], (1.0e8, 2.0e8, 0.0))
    schur_Ex_exact_resid = float(np.max(np.abs(eps_t_huge - np.diag([nH**2, nH**2]))))

    # 5) Electro-optic layer weights (magnitude, single polarization)
    dn_dE = 0.5 * (n_layers**3) * np.abs(r41_layers)
    dphi_dE_k = dphi_dn_fd * dn_dE
    dd_dE_k = dphi_dE_k * lam / (4.0 * np.pi)

    # Group delay penetration depth L_tau = (1/2) d(phi_r)/dk0
    eps_k = 1e-6
    rp_k, _, _ = transfer_matrix_2x2(n_inc, n_layers, d_layers, n_sub, lam / (1.0 + eps_k))
    rm_k, _, _ = transfer_matrix_2x2(n_inc, n_layers, d_layers, n_sub, lam / (1.0 - eps_k))
    L_tau = np.imag((rp_k - rm_k) / (2.0 * eps_k * k0 * r0)) / 2.0

    l_biref_eff = np.sum(dphi_dn_fd) * lam / (4.0 * np.pi)
    l_biref_closed = lam * n_inc / (2.0 * (nH**2 - nL**2))

    C_EO_phi = np.sum(dphi_dE_k)
    C_EO_d = np.sum(dd_dE_k)
    C_EO_phi_closed = (np.pi * n_inc / (2.0 * (nH**2 - nL**2))) * (
        nH**3 * abs(r41_layers[0]) + nL**3 * abs(r41_layers[1])
    )

    # Exact Gauss's law sheet-charge dipole weights E_z,k = sigma / (eps0 * eps_dc,k)
    dd_dsigma_k = dd_dE_k / (EPS0 * eps_dc_layers)
    dd_dsigma_uniform = np.sum(dd_dsigma_k)

    # Standing-wave 2PA & 1PA effective depths in GaAs layers (even indices k = 0, 2, 4, ...):
    # Inside medium of index n_k, effective local intensity is I_eff(z) = (n_k / n_inc) * I_inc * |E(z)/E_inc|^2,
    # so 1PA rate carries factor (n_k / n_inc) and 2PA rate beta_TPA * I_eff^2 carries factor (n_k / n_inc)^2!
    sw_tpa_field4_depth = float(np.sum(d_layers[0::2] * I2_avg[0::2]))
    sw_tpa_depth_eff = float(np.sum((n_layers[0::2] / n_inc)**2 * d_layers[0::2] * I2_avg[0::2]))
    sw_1pa_depth_eff = float(np.sum((n_layers[0::2] / n_inc) * d_layers[0::2] * I_avg[0::2]))

    return {
        "name": name,
        "lam_nm": lam * 1e9,
        "N_layers": N,
        "R": float(np.abs(r0)**2),
        "T_ppm": float((n_sub / n_inc) * np.abs(t0)**2 * 1e6),
        "rel_err_sw_vs_fd": float(np.max(np.abs(dphi_dn_sw - dphi_dn_fd)) / np.max(np.abs(dphi_dn_fd))),
        "rel_err_qw_closed_vs_fd_layer0": float(abs(dphi_dn_qw_closed[0] - dphi_dn_fd[0]) / dphi_dn_fd[0]),
        "offdiag_4x4_Ez": float(offdiag_4x4),
        "antisym_err_4x4": float(antisym_err),
        "dphi_Ex_all_orders_resid": dphi_Ex_all_orders_resid,
        "schur_Ex_exact_resid_1e8Vm": schur_Ex_exact_resid,
        "L_tau_nm": float(L_tau * 1e9),
        "l_biref_eff_nm": float(l_biref_eff * 1e9),
        "l_biref_closed_nm": float(l_biref_closed * 1e9),
        "C_EO_phi_rad_per_Vm": float(C_EO_phi),
        "C_EO_phi_4x4_rad_per_Vm": float(abs(dphi_slow_4x4)),
        "C_EO_phi_closed_rad_per_Vm": float(C_EO_phi_closed),
        "C_EO_d_m_per_Vm": float(C_EO_d),
        "GaAs_fraction_of_CEO": float(np.sum(dphi_dE_k[0::2]) / C_EO_phi),
        "AlGaAs_fraction_of_CEO": float(np.sum(dphi_dE_k[1::2]) / C_EO_phi),
        "dd_dsigma_uniform_m3_per_C": float(dd_dsigma_uniform),
        "dd_dsigma_layer0_GaAs_frac": float(dd_dsigma_k[0] / dd_dsigma_uniform),
        "dd_dsigma_layer1_AlGaAs_frac": float(dd_dsigma_k[1] / dd_dsigma_uniform),
        "dd_dsigma_bilayer0_frac": float((dd_dsigma_k[0] + dd_dsigma_k[1]) / dd_dsigma_uniform),
        "dd_dsigma_top3_bilayers_frac": float(np.sum(dd_dsigma_k[:6]) / dd_dsigma_uniform),
        "sw_tpa_field4_depth_nm": float(sw_tpa_field4_depth * 1e9),
        "sw_tpa_depth_eff_nm": float(sw_tpa_depth_eff * 1e9),
        "sw_1pa_depth_eff_nm": float(sw_1pa_depth_eff * 1e9),
        "first_8_dphi_dn": [float(x) for x in dphi_dn_fd[:8]],
        "first_8_dd_dE": [float(x) for x in dd_dE_k[:8]],
        "first_8_I_avg": [float(x) for x in I_avg[:8]],
        "first_8_I2_avg": [float(x) for x in I2_avg[:8]],
    }


# =============================================================================
# PART 2: EXACT KWW (beta=1/2) & GENERAL DISTRIBUTED-TRAP SRH-GR THEORY
# =============================================================================

def J_kww_half_exact(omega, Gamma_star):
    """
    Exact closed-form cosine transform of KWW (beta=1/2) relaxation:
      J(omega, Gamma*) = int_0^inf exp(-sqrt(Gamma* * t)) cos(omega * t) dt
                       = int_0^inf P_LS(Gamma; Gamma*) * Gamma / (Gamma^2 + omega^2) dGamma
    """
    omega = np.asarray(omega, dtype=np.float64)
    Gamma_star = np.asarray(Gamma_star, dtype=np.float64)
    a = np.sqrt(Gamma_star / omega)
    c = np.exp(-1j * np.pi / 4.0)
    z = a / (2.0 * c)
    wz = special.wofz(1j * z)
    F = (np.sqrt(np.pi) / (2.0 * c)) * wz
    return np.real(1j * (1.0 - a * F)) / omega


def J_kww_half_quad(omega, Gamma_star, N_pts=128):
    """Direct mapped Gauss-Legendre quadrature over Levy-Smirnov rate density."""
    x, w = np.polynomial.legendre.leggauss(N_pts)
    L = 10.0
    t = 0.5 * L * (x + 1.0)
    wt = 0.5 * L * w
    G = Gamma_star / (4.0 * t * t)
    integrand = (2.0 / np.sqrt(np.pi)) * np.exp(-t * t) * G / (G * G + omega * omega)
    return float(np.sum(wt * integrand))


def J_kww_general(omega, Gamma_star, beta):
    """
    Exact Cauchy-rotated non-oscillatory integral for ALL beta in (0, 1] and omega > 0:
      J_beta(omega, G*) = (1/omega) * int_0^inf exp(-y - (G* y / omega)^beta cos(pi beta/2))
                                      * sin((G* y / omega)^beta sin(pi beta/2)) dy.
    """
    r = Gamma_star / omega
    cb = np.cos(0.5 * np.pi * beta)
    sb = np.sin(0.5 * np.pi * beta)
    def integrand(y):
        ryb = (r * y)**beta
        return np.exp(-y - ryb * cb) * np.sin(ryb * sb)
    val, _ = integrate.quad(integrand, 0.0, np.inf, epsabs=1e-14, epsrel=1e-12, limit=300)
    return val / omega


def mc_verify_kww_ensemble(Gamma_star=0.05, N_traps=20000, dt=0.1, n_seg=4096, n_blocks=16, seed=42):
    """
    Independent continuous-time Markov (exact discrete transition kernel) Monte Carlo
    verification of N_traps independent two-state traps drawn from P_LS(Gamma; Gamma*).
    """
    rng = np.random.default_rng(seed)
    Z = rng.standard_normal(N_traps)
    Gammas = Gamma_star / (2.0 * Z * Z)

    # 1) Step transient from n_j(0) = 1
    t_tr = np.array([0.5, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0])
    n_state = np.ones(N_traps, dtype=np.int8)
    t_prev = 0.0
    phi_mc, phi_exact = [], []
    for t_cur in t_tr:
        p_flip = 0.5 * (1.0 - np.exp(-Gammas * (t_cur - t_prev)))
        n_state = np.where(rng.random(N_traps) < p_flip, 1 - n_state, n_state)
        phi_mc.append(float(2.0 * np.mean(n_state) - 1.0))
        phi_exact.append(float(np.exp(-np.sqrt(Gamma_star * t_cur))))
        t_prev = t_cur

    # 2) Stationary time series
    p_flip_dt = 0.5 * (1.0 - np.exp(-Gammas * dt))
    n_total = n_seg * n_blocks
    N_ts = np.zeros(n_total, dtype=np.float64)
    chunk = 5000
    for i0 in range(0, N_traps, chunk):
        i1 = min(N_traps, i0 + chunk)
        p_sub = p_flip_dt[i0:i1]
        st = rng.integers(0, 2, size=(i1 - i0), dtype=np.int8)
        for k in range(n_total):
            N_ts[k] += np.sum(st)
            st ^= (rng.random(i1 - i0) < p_sub).astype(np.int8)

    freqs, Pxx = welch(N_ts - np.mean(N_ts), fs=1.0 / dt, nperseg=n_seg, noverlap=n_seg // 2, window="hann")
    f_eval = np.array([0.005, 0.01, 0.02, 0.05, 0.1, 0.2])
    psd_comp = []
    for fe in f_eval:
        mask = (freqs >= fe * 0.75) & (freqs <= fe * 1.25)
        f_band = float(np.mean(freqs[mask]))
        p_mc = float(np.mean(Pxx[mask]))
        p_an = float(4.0 * 0.25 * N_traps * J_kww_half_exact(2.0 * np.pi * f_band, Gamma_star))
        fs = 1.0 / dt
        p_an_alias = p_an + sum(
            float(4.0 * 0.25 * N_traps * (
                J_kww_half_exact(2.0 * np.pi * (m * fs - f_band), Gamma_star) +
                J_kww_half_exact(2.0 * np.pi * (m * fs + f_band), Gamma_star)
            )) for m in range(1, 6)
        )
        psd_comp.append({
            "f_Hz": f_band,
            "S_mc": p_mc,
            "S_analytic": p_an,
            "S_analytic_aliased": p_an_alias,
            "ratio_mc_over_an": p_mc / p_an,
            "ratio_mc_over_aliased": p_mc / p_an_alias,
            "n_bins_avg": int(np.sum(mask)),
        })
    return {
        "Gamma_star": Gamma_star,
        "N_traps": N_traps,
        "dt_s": dt,
        "n_segments_welch": 2 * n_blocks - 1,
        "transient_t_s": [float(x) for x in t_tr],
        "transient_phi_mc": phi_mc,
        "transient_phi_exact": phi_exact,
        "transient_max_abs_err": float(np.max(np.abs(np.array(phi_mc) - np.array(phi_exact)))),
        "psd_comparison": psd_comp,
    }


# =============================================================================
# PART 3: EXACT 2D HG_mn SPATIAL INTEGRATION (SPLIT-DOMAIN), CORRELATION & CONV
# =============================================================================

def hg_intensity_norm_uv(m, n, U, V):
    """Normalized f_mn(u,v) = (pi w0^2 / 2) I_mn(r) with int int f_mn du dv = pi."""
    Hm = special.eval_hermite(m, U)
    Hn = special.eval_hermite(n, V)
    pref = 1.0 / ((2.0**m) * special.factorial(m) * (2.0**n) * special.factorial(n))
    return pref * (Hm**2) * (Hn**2) * np.exp(-(U**2 + V**2))


def hg_mode_ratios_2d(
    N_gl_half=80,
    L_u=6.0,
    kappas=(0.0, 0.25, 0.5, 1.0, 2.0, 3.0, 56.0 / 18.0, 59.0 / 18.0, 5.0, 145.0 / 18.0, 10.0, 1e6),
):
    """
    Exact split-domain 2D Gauss-Legendre quadrature on [0, L_u]^2 (by even symmetry in u, v,
    multiplying by 4). Splitting at u=0, v=0 avoids any fractional-power singularity |v|^(2p)
    straddling zero, achieving machine precision (~1e-14) even at beta_I = 0.5!
    Equivalent full-domain resolution is (2*N_gl_half) x (2*N_gl_half).
    """
    x, w = np.polynomial.legendre.leggauss(N_gl_half)
    ug = 0.5 * L_u * (x + 1.0)
    wg = 0.5 * L_u * w
    U, V = np.meshgrid(ug, ug, indexing="ij")
    W2 = 4.0 * np.outer(wg, wg)

    modes = [(0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2)]
    F = {mn: hg_intensity_norm_uv(mn[0], mn[1], U, V) for mn in modes}
    norm_err = max(abs(np.sum(W2 * F[mn]) - np.pi) / np.pi for mn in modes)

    kappa_rows = []
    for kap in kappas:
        S00 = np.sum(W2 * (F[(0, 0)]**2) * np.sqrt(1.0 + kap * F[(0, 0)]))
        row = {"P_c_over_P_sat": float(kap)}
        for mn in modes[1:]:
            Smn = np.sum(W2 * (F[mn]**2) * np.sqrt(1.0 + kap * F[mn]))
            row[f"S_{mn[0]}{mn[1]}_over_S_00"] = float(Smn / S00)
        fboth = F[(0, 0)] + F[(0, 1)]
        S00_s = np.sum(W2 * (F[(0, 0)]**2) * np.sqrt(1.0 + kap * fboth))
        S01_s = np.sum(W2 * (F[(0, 1)]**2) * np.sqrt(1.0 + kap * fboth))
        Cov_s = np.sum(W2 * (F[(0, 0)] * F[(0, 1)]) * np.sqrt(1.0 + kap * fboth))
        row["Corr_00_01_dual"] = float(Cov_s / np.sqrt(S00_s * S01_s))
        kappa_rows.append(row)

    beta_rows = []
    for bI in [0.0, 0.25, 0.5, 0.75, 1.0]:
        p = 2.0 + bI
        S00_b = np.sum(W2 * (F[(0, 0)]**p))
        S01_b = np.sum(W2 * (F[(0, 1)]**p))
        S11_b = np.sum(W2 * (F[(1, 1)]**p))
        S02_b = np.sum(W2 * (F[(0, 2)]**p))
        exact_01 = float((2.0**p) * (p**(-p)) * special.gamma(p + 0.5) / special.gamma(0.5))
        beta_rows.append({
            "beta_I": bI,
            "S01_S00_num": float(S01_b / S00_b),
            "S01_S00_exact": exact_01,
            "rel_err_01": float(abs(S01_b / S00_b - exact_01) / exact_01),
            "S11_S00_num": float(S11_b / S00_b),
            "S11_S00_exact": exact_01**2,
            "S02_S00_num": float(S02_b / S00_b),
        })

    return {"norm_err": float(norm_err), "kappa_sweep": kappa_rows, "beta_sweep": beta_rows}


def finite_correlation_length_effect(xi_vals=(0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0, 2.0)):
    """Exact Fourier-space analysis of finite spatial correlation length xi = ell_c / w0."""
    N_fft = 256
    L_box = 12.0
    du = L_box / N_fft
    u1 = (np.arange(N_fft) - N_fft // 2) * du
    U, V = np.meshgrid(u1, u1, indexing="ij")
    f00 = hg_intensity_norm_uv(0, 0, U, V)
    f01 = hg_intensity_norm_uv(0, 1, U, V)
    ku = 2.0 * np.pi * np.fft.fftfreq(N_fft, d=du)
    KU, KV = np.meshgrid(ku, ku, indexing="ij")
    K2 = KU**2 + KV**2

    F00_b0, F01_b0 = np.fft.fft2(f00), np.fft.fft2(f01)
    F00_b05, F01_b05 = np.fft.fft2(f00**1.25), np.fft.fft2(f01**1.25)
    F00_k1 = np.fft.fft2(f00 * (1.0 + f00)**0.25)
    F01_k1 = np.fft.fft2(f01 * (1.0 + f01)**0.25)
    fboth = f00 + f01
    F00_dual_k1 = np.fft.fft2(f00 * (1.0 + fboth)**0.25)
    F01_dual_k1 = np.fft.fft2(f01 * (1.0 + fboth)**0.25)
    F00_dual_inf = np.fft.fft2(f00 * (fboth**0.25))
    F01_dual_inf = np.fft.fft2(f01 * (fboth**0.25))

    rows = []
    for xi in xi_vals:
        kern = np.exp(-K2 * (xi**2))
        denom = 1.0 + 2.0 * xi**2
        r01_an = 1.0 - 1.0 / denom + 0.75 / (denom**2)
        corr_an = (1.0 - 0.5 / denom) / np.sqrt(r01_an)
        r01_b0 = float(np.sum(np.abs(F01_b0)**2 * kern) / np.sum(np.abs(F00_b0)**2 * kern))
        r01_b05 = float(np.sum(np.abs(F01_b05)**2 * kern) / np.sum(np.abs(F00_b05)**2 * kern))
        r01_k1 = float(np.sum(np.abs(F01_k1)**2 * kern) / np.sum(np.abs(F00_k1)**2 * kern))
        cov_d = float(np.real(np.sum(F00_dual_k1 * np.conj(F01_dual_k1) * kern)))
        s00_d = float(np.sum(np.abs(F00_dual_k1)**2 * kern))
        s01_d = float(np.sum(np.abs(F01_dual_k1)**2 * kern))
        cov_inf = float(np.real(np.sum(F00_dual_inf * np.conj(F01_dual_inf) * kern)))
        s00_inf = float(np.sum(np.abs(F00_dual_inf)**2 * kern))
        s01_inf = float(np.sum(np.abs(F01_dual_inf)**2 * kern))
        rows.append({
            "xi_ell_over_w0": float(xi),
            "S01_S00_b0_analytic": float(r01_an),
            "S01_S00_b0_fft": r01_b0,
            "S01_S00_k1_fft": r01_k1,
            "S01_S00_b05_fft": r01_b05,
            "Corr_b0_analytic": float(corr_an),
            "Corr_k1_dual_fft": float(cov_d / np.sqrt(s00_d * s01_d)),
            "Corr_inf_dual_fft": float(cov_inf / np.sqrt(s00_inf * s01_inf)),
        })

    # Exact 1-sigma upper bounds on xi = ell_c / w0 from Yu et al. Fig. 12 (Corr <= 0.59 + 0.18 = 0.77)
    def corr_b0_fn(xi_v):
        dm = 1.0 + 2.0 * xi_v**2
        r01 = 1.0 - 1.0 / dm + 0.75 / (dm**2)
        return (1.0 - 0.5 / dm) / np.sqrt(r01)

    def corr_fft_fn(F0, F1, xi_v):
        kn = np.exp(-K2 * (xi_v**2))
        cv = float(np.real(np.sum(F0 * np.conj(F1) * kn)))
        return cv / np.sqrt(float(np.sum(np.abs(F0)**2 * kn)) * float(np.sum(np.abs(F1)**2 * kn)))

    xi_yu_b0 = float(brentq(lambda x: corr_b0_fn(x) - 0.77, 0.0, 2.0))
    xi_yu_k1 = float(brentq(lambda x: corr_fft_fn(F00_dual_k1, F01_dual_k1, x) - 0.77, 0.0, 2.0))
    xi_yu_inf = float(brentq(lambda x: corr_fft_fn(F00_dual_inf, F01_dual_inf, x) - 0.77, 0.0, 2.0))

    # Grid convergence check on FFT correlation-length bounds (N_fft = 128, 256, 512)
    fft_conv = []
    for Nf_c in (128, 256, 512):
        du_c = L_box / Nf_c
        u1_c = (np.arange(Nf_c) - Nf_c // 2) * du_c
        Uc, Vc = np.meshgrid(u1_c, u1_c, indexing="ij")
        f00_c = hg_intensity_norm_uv(0, 0, Uc, Vc)
        f01_c = hg_intensity_norm_uv(0, 1, Uc, Vc)
        fb_c = f00_c + f01_c
        ku_c = 2.0 * np.pi * np.fft.fftfreq(Nf_c, d=du_c)
        KUc, KVc = np.meshgrid(ku_c, ku_c, indexing="ij")
        K2_c = KUc**2 + KVc**2
        F0c_k1, F1c_k1 = np.fft.fft2(f00_c * (1.0 + fb_c)**0.25), np.fft.fft2(f01_c * (1.0 + fb_c)**0.25)
        F0c_inf, F1c_inf = np.fft.fft2(f00_c * (fb_c**0.25)), np.fft.fft2(f01_c * (fb_c**0.25))
        def _corr_c(F0, F1, xi_v):
            kn = np.exp(-K2_c * (xi_v**2))
            return float(np.real(np.sum(F0 * np.conj(F1) * kn))) / np.sqrt(
                float(np.sum(np.abs(F0)**2 * kn)) * float(np.sum(np.abs(F1)**2 * kn))
            )
        fft_conv.append({
            "N_fft": Nf_c,
            "xi_max_dual_k1": float(brentq(lambda x: _corr_c(F0c_k1, F1c_k1, x) - 0.77, 0.0, 2.0)),
            "xi_max_dual_inf": float(brentq(lambda x: _corr_c(F0c_inf, F1c_inf, x) - 0.77, 0.0, 2.0)),
        })

    bounds = {
        "yu_corr_1sigma_upper": 0.77,
        "xi_max_b0_analytic": xi_yu_b0,
        "ell_c_max_Si5_um_b0": xi_yu_b0 * 482.0,
        "xi_max_dual_k1": xi_yu_k1,
        "ell_c_max_Si5_um_k1": xi_yu_k1 * 482.0,
        "xi_max_dual_inf": xi_yu_inf,
        "ell_c_max_Si5_um_inf": xi_yu_inf * 482.0,
        "fft_grid_convergence": fft_conv,
    }
    return rows, bounds


# =============================================================================
# PART 4: MDEV QUADRATURE & ROOM-TEMPERATURE 297 K / CRYOGENIC UNIFICATION
# =============================================================================

def build_mdev_quad(N_sub=48):
    subintervals = [1e-6, 1e-4, 1e-2, 0.1, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0]
    u_pts, u_wts = [], []
    ng, wg = np.polynomial.legendre.leggauss(N_sub)
    for a_i, b_i in zip(subintervals[:-1], subintervals[1:]):
        u_pts.append(0.5 * (b_i - a_i) * ng + 0.5 * (b_i + a_i))
        u_wts.append(0.5 * (b_i - a_i) * wg)
    U = np.concatenate(u_pts)
    WU = np.concatenate(u_wts)
    KERN = 2.0 * (np.sin(U)**6) / (np.pi * U**4)
    return U, WU, KERN


def S_srh_kww_mirror(omega_arr, I_peak, w0, k_cap, k_opt, e_th, R_dark_cap=0.0, N_s=64):
    """
    2D Gaussian-averaged mirror PSD under SRH-KWW kinetics:
      R_fill(s)  = R_dark_cap + k_cap * I_peak * s
      R_empty(s) = e_th + k_opt * I_peak * s
      Gamma(s)   = R_fill(s) + R_empty(s)
      v_t(s)     = R_fill(s) * R_empty(s) / Gamma(s)^2
    Note: under pure 1542 nm illumination (no LED), ambipolar (c_n n_ss vs c_p p_ss) and
    unipolar (c_n n_ss vs sigma_opt I / hbar omega) share this identical functional form.
    """
    nodes, weights = np.polynomial.legendre.leggauss(N_s)
    s = 0.5 * (nodes + 1.0)
    ws = 0.5 * weights
    om = np.asarray(omega_arr)[:, None]
    I_s = I_peak * s[None, :]
    R_fill = R_dark_cap + k_cap * I_s
    R_empty = e_th + k_opt * I_s
    G = R_fill + R_empty
    v_t = (R_fill * R_empty) / (G * G)
    J = J_kww_half_exact(om, G)
    return (2.0 / (np.pi * w0**2)) * np.sum(ws[None, :] * s[None, :] * v_t * J, axis=1)


def run_all():
    t0 = time.time()
    out = {}

    # -------------------------------------------------------------------------
    # 1. EXACT BRAGG STACK ELECTRO-OPTIC COUPLING
    # -------------------------------------------------------------------------
    r41_GaAs = -1.33e-12
    r41_AlGaAs = -(1.33 - 0.45 * 0.92) * 1e-12  # -0.916 pm/V (Adachi / Tanioka)

    n_A = np.array([3.3383] + [2.9065, 3.3383] * 45)
    d_A = np.array([115.477e-9] + [132.634e-9, 115.477e-9] * 45)
    r41_A = np.array([r41_GaAs] + [r41_AlGaAs, r41_GaAs] * 45)
    eps_dc_A_cryo = np.array([12.4] + [10.0, 12.4] * 45)
    stack_A = analyze_bragg_stack("Si5/Si6 (1542nm, 45.5 pairs, Si sub)", 1.0, n_A, d_A, 3.48, 1542e-9, r41_A, eps_dc_A_cryo)

    n_B = np.array([3.48] + [2.98, 3.48] * 35)
    d_B = np.array([76.43e-9] + [89.35e-9, 76.43e-9] * 35)
    r41_B = np.array([r41_GaAs] + [r41_AlGaAs, r41_GaAs] * 35)
    eps_dc_B_rt = np.array([12.9] + [10.3, 12.9] * 35)
    stack_B = analyze_bragg_stack("Tanioka 2023 (1064nm, 35.5 pairs, FS sub)", 1.0, n_B, d_B, 1.45, 1064e-9, r41_B, eps_dc_B_rt)

    n_C = np.array([3.3383] + [2.9065, 3.3383] * 38)
    d_C = np.array([115.6e-9] + [133.2e-9, 115.6e-9] * 38)
    r41_C = np.array([r41_GaAs] + [r41_AlGaAs, r41_GaAs] * 38)
    eps_dc_C_rt = np.array([12.9] + [10.3, 12.9] * 38)
    stack_C = analyze_bragg_stack("Ma 2026 (1542nm, 38.5 pairs, FS sub)", 1.0, n_C, d_C, 1.45, 1542e-9, r41_C, eps_dc_C_rt)

    p44_GaAs, d14_GaAs = -0.072, -2.69e-12
    piezo_corr_frac = (p44_GaAs * d14_GaAs) / r41_GaAs

    conv_Nz = []
    for Nz in [51, 101, 201, 401, 801]:
        s_tmp = analyze_bragg_stack("conv", 1.0, n_A, d_A, 3.48, 1542e-9, r41_A, eps_dc_A_cryo, Nz=Nz)
        conv_Nz.append({
            "Nz": Nz,
            "rel_err_sw_vs_fd": s_tmp["rel_err_sw_vs_fd"],
            "sw_tpa_depth_eff_nm": s_tmp["sw_tpa_depth_eff_nm"],
        })

    # Exact 3D multilayer electrostatic Green's function verification of Gauss-law point-dipole coupling
    def check_stack_electrostatics(n_lay, d_lay, n_sub_opt, lam_v, r41_lay, eps_lay, eps_sub_dc, w0_ref):
        r0_e, _, _ = transfer_matrix_2x2(1.0, n_lay, d_lay, n_sub_opt, lam_v)
        dd_dE_all = np.zeros(len(n_lay))
        for ki in range(len(n_lay)):
            np_a = n_lay.copy(); np_a[ki] += 1e-7
            nm_a = n_lay.copy(); nm_a[ki] -= 1e-7
            rp_e, _, _ = transfer_matrix_2x2(1.0, np_a, d_lay, n_sub_opt, lam_v)
            rm_e, _, _ = transfer_matrix_2x2(1.0, nm_a, d_lay, n_sub_opt, lam_v)
            dd_dE_all[ki] = np.imag(((rp_e - rm_e) / 2e-7) / r0_e) * 0.5 * (n_lay[ki]**3) * abs(r41_lay[ki]) * lam_v / (4.0 * np.pi)
        z_ed = np.concatenate([[0.0], np.cumsum(d_lay)])
        rows_e = []
        for lbl_e, i1, i2 in [("top_bilayer", 0, 2), ("top_3_bilayers", 0, 6), ("full_stack", 0, len(n_lay))]:
            q_g = float(np.sum(dd_dE_all[i1:i2] / eps_lay[i1:i2]))
            row_e = {"dipole": lbl_e, "dz_um": float((z_ed[i2] - z_ed[i1]) * 1e6)}
            for mult_k, tag_k in [(1e-4, "k_to_0"), (1.0, "kw0_1"), (2.0, "kw0_2"), (10.0, "kw0_10")]:
                ez_k = solve_multilayer_ez_fourier(mult_k / w0_ref, d_lay, eps_lay, 1.0, eps_sub_dc, z_ed[i1], z_ed[i2])
                row_e[f"q_exact_over_q_gauss_{tag_k}"] = float(np.sum(dd_dE_all * ez_k) / q_g)
            rows_e.append(row_e)
        return rows_e

    multilayer_elec_check = {
        "stack_A_on_Si_w0_294um": check_stack_electrostatics(n_A, d_A, 3.48, 1542e-9, r41_A, eps_dc_A_cryo, 11.7, 294e-6),
        "stack_C_on_SiO2_w1_496um": check_stack_electrostatics(n_C, d_C, 1.45, 1542e-9, r41_C, eps_dc_C_rt, 3.9, 496e-6),
    }

    out["part1_bragg_eo"] = {
        "stack_A_Si5_Si6": stack_A,
        "stack_B_Tanioka": stack_B,
        "stack_C_Ma2026": stack_C,
        "secondary_piezo_frac_unclamped": float(piezo_corr_frac),
        "convergence_Nz": conv_Nz,
        "multilayer_electrostatic_green_check": multilayer_elec_check,
    }

    # -------------------------------------------------------------------------
    # 2. KWW (beta=1/2), GENERALIZED KWW SCALING THEOREM & MONTE CARLO
    # -------------------------------------------------------------------------
    conv_kww = []
    om_test = 10.0
    v_ref = float(J_kww_half_exact(om_test, 1.0))
    for Np in [32, 64, 128, 256, 512]:
        vq = J_kww_half_quad(om_test, 1.0, N_pts=Np)
        conv_kww.append({"N_pts": Np, "J_quad": vq, "J_exact": v_ref, "rel_err": abs(vq - v_ref) / v_ref})

    # Find exact stationary point omega/Gamma* where alpha_eff == 1 for beta in {0.3, 0.5, 0.7, 1.0}
    gen_kww_checks = []
    r_cross_half = None
    for beta_k in [0.3, 0.5, 0.7, 1.0]:
        def alpha_minus_1_fn(r_val):
            Jp = J_kww_general(r_val * (1.0 + 1e-5), 1.0, beta_k)
            Jm = J_kww_general(r_val * (1.0 - 1e-5), 1.0, beta_k)
            return -(np.log(Jp) - np.log(Jm)) / (2.0e-5) - 1.0
        r_cross = brentq(alpha_minus_1_fn, 0.05, 5.0)
        if abs(beta_k - 0.5) < 1e-12:
            r_cross_half = r_cross
        J10 = J_kww_general(10.0, 1.0, beta_k)
        J10_hi_asy = special.gamma(1.0 + beta_k) * np.sin(0.5 * np.pi * beta_k) * (10.0**(-(1.0 + beta_k)))
        J0_lo_asy = special.gamma(1.0 + 1.0 / beta_k)
        a10 = alpha_minus_1_fn(10.0) + 1.0
        b10 = (np.log(J_kww_general(10.0, 1.0 + 1e-5, beta_k)) - np.log(J_kww_general(10.0, 1.0 - 1e-5, beta_k))) / (2.0e-5)
        gen_kww_checks.append({
            "beta_kww": beta_k,
            "stationary_omega_over_Gamma_star": float(r_cross),
            "J_at_stationary": float(J_kww_general(r_cross, 1.0, beta_k)),
            "J_at_10": float(J10),
            "J_hi_asy_at_10": float(J10_hi_asy),
            "J_lo_limit_exact": float(J0_lo_asy),
            "alpha_eff_at_10": float(a10),
            "beta_I_at_10": float(b10),
            "identity_err_at_10": float(abs(b10 - (a10 - 1.0))),
        })

    # Exact scaling law verification using the EXACT brentq stationary root r_cross_half!
    scaling_table = []
    eps_d = 1e-5
    for r in [1e-3, 1e-2, 0.1, 0.3, float(r_cross_half), 1.0, 3.0, 10.0, 100.0, 1e3, 1e4]:
        J0 = float(J_kww_half_exact(r, 1.0))
        Jp = float(J_kww_half_exact(r * (1.0 + eps_d), 1.0))
        Jm = float(J_kww_half_exact(r * (1.0 - eps_d), 1.0))
        alpha_eff = -(np.log(Jp) - np.log(Jm)) / (2.0 * eps_d)
        Gp = float(J_kww_half_exact(r, 1.0 * (1.0 + eps_d)))
        Gm = float(J_kww_half_exact(r, 1.0 * (1.0 - eps_d)))
        beta_I = (np.log(Gp) - np.log(Gm)) / (2.0 * eps_d)
        scaling_table.append({
            "omega_over_Gamma_star": r,
            "J_exact": J0,
            "alpha_eff": float(alpha_eff),
            "beta_I_exact": float(beta_I),
            "alpha_minus_1": float(alpha_eff - 1.0),
            "identity_err": float(abs(beta_I - (alpha_eff - 1.0))),
        })

    # Verify Gaussian-beam-averaged scaling law scope: exact when Gamma_dark=0, modified when Gamma_dark>0
    nodes_s, weights_s = np.polynomial.legendre.leggauss(64)
    s_gl, ws_gl = 0.5 * (nodes_s + 1.0), 0.5 * weights_s
    def S_cav_gauss(om_val, Pc_rel, Gd_rel):
        return float(np.sum(ws_gl * s_gl * J_kww_half_exact(om_val, Gd_rel + Pc_rel * s_gl)))
    gauss_scaling_scope = []
    for Gd_rel in [0.0, 0.1, 1.0]:
        om_s = 1.0
        Pc_s = 1.0
        S0 = S_cav_gauss(om_s, Pc_s, Gd_rel)
        a_cav = -(np.log(S_cav_gauss(om_s * (1 + eps_d), Pc_s, Gd_rel)) -
                  np.log(S_cav_gauss(om_s * (1 - eps_d), Pc_s, Gd_rel))) / (2 * eps_d)
        b_cav = (np.log(S_cav_gauss(om_s, Pc_s * (1 + eps_d), Gd_rel)) -
                 np.log(S_cav_gauss(om_s, Pc_s * (1 - eps_d), Gd_rel))) / (2 * eps_d)
        gamma_avg_at_peak = Pc_s / (Gd_rel + Pc_s)
        gauss_scaling_scope.append({
            "Gamma_dark_over_cIpeak": Gd_rel,
            "alpha_cav": float(a_cav),
            "beta_cav": float(b_cav),
            "naive_gamma_peak_times_alpha_minus_1": float(gamma_avg_at_peak * (a_cav - 1.0)),
            "abs_diff": float(abs(b_cav - gamma_avg_at_peak * (a_cav - 1.0))),
        })

    mc_res = mc_verify_kww_ensemble(Gamma_star=0.05, N_traps=20000, dt=0.1, n_seg=4096, n_blocks=16, seed=42)
    mc_conv = []
    for Nt in [2000, 10000, 40000]:
        rng_c = np.random.default_rng(123)
        Zc = rng_c.standard_normal(Nt)
        Gc = 0.05 / (2.0 * Zc * Zc)
        t_chk = np.array([2.0, 10.0, 50.0])
        errs = [abs(float(np.mean(np.exp(-Gc * tc))) - float(np.exp(-np.sqrt(0.05 * tc)))) for tc in t_chk]
        mc_conv.append({"N_traps": Nt, "max_abs_err_ensemble_mean": float(max(errs))})

    out["part2_kww_master_eq"] = {
        "convergence_quad": conv_kww,
        "scaling_law_table": scaling_table,
        "generalized_kww_checks": gen_kww_checks,
        "gaussian_beam_scaling_scope": gauss_scaling_scope,
        "monte_carlo_verification": mc_res,
        "mc_trap_count_convergence": mc_conv,
    }

    # -------------------------------------------------------------------------
    # 3. EXACT 2D HG_mn SPATIAL INTEGRATION (SPLIT-DOMAIN), CORRELATION & CONV
    # -------------------------------------------------------------------------
    conv_2d = []
    for N_half, Lu in [(10, 6.0), (20, 6.0), (40, 6.0), (80, 6.0), (160, 8.0)]:
        r_tmp = hg_mode_ratios_2d(N_gl_half=N_half, L_u=Lu, kappas=(1.0, 1e6))
        conv_2d.append({
            "N_gl_full_equiv": 2 * N_half, "N_gl_half": N_half, "L_u": Lu,
            "norm_err": r_tmp["norm_err"],
            "S01_S00_k1": r_tmp["kappa_sweep"][0]["S_01_over_S_00"],
            "S01_S00_inf": r_tmp["kappa_sweep"][1]["S_01_over_S_00"],
            "Corr_00_01_k1": r_tmp["kappa_sweep"][0]["Corr_00_01_dual"],
            "rel_err_01_b05": r_tmp["beta_sweep"][2]["rel_err_01"],
        })
    hg_prod = hg_mode_ratios_2d(N_gl_half=80, L_u=6.0)
    corr_len_table, corr_len_bounds = finite_correlation_length_effect()

    # Dedicated summary at Si6's reported single-polarization powers (P_sat = 18 mW)
    si6_hg_rows = []
    P_sat_mW_ref = 18.0
    for Pc_mW, kap_target in [
        (0.0, 0.0),
        (18.0, 1.0),
        (56.0, 56.0 / P_sat_mW_ref),
        (59.0, 59.0 / P_sat_mW_ref),
        (145.0, 145.0 / P_sat_mW_ref),
        (float("inf"), 1e6),
    ]:
        match = min(hg_prod["kappa_sweep"], key=lambda r: abs(r["P_c_over_P_sat"] - kap_target))
        si6_hg_rows.append({
            "P_c_mW": "inf" if np.isinf(Pc_mW) else Pc_mW,
            "P_c_over_P_sat": "inf" if np.isinf(Pc_mW) else float(kap_target),
            "S_01_over_S_00": match["S_01_over_S_00"],
            "S_11_over_S_00": match["S_11_over_S_00"],
            "S_02_over_S_00": match["S_02_over_S_00"],
            "Corr_00_01_dual": match["Corr_00_01_dual"],
        })

    out["part3_spatial_hg"] = {
        "convergence_2d_quad": conv_2d,
        "hg_production_160_split": hg_prod,
        "si6_hg_mode_predictions_Psat18mW": si6_hg_rows,
        "finite_correlation_length": corr_len_table,
        "finite_correlation_length_bounds": corr_len_bounds,
    }

    # -------------------------------------------------------------------------
    # 4. CROSS-DATASET QUANTITATIVE AUDIT & FALSIFIABLE PREDICTIONS
    # -------------------------------------------------------------------------
    pref_high = np.sqrt(2.0) / (5.0 * np.pi**2.5)
    cryo_points = [
        ("Si6 4K 145mW @ 0.1Hz (Kedar Fig.5a)", 4.7, 0.06, 294e-6, 0.145, 0.1, (0.06**2) * 3.5e-31),
        ("Si6 4K 145mW @ 0.01Hz (Kedar Fig.5a)", 4.7, 0.06, 294e-6, 0.145, 0.01, (0.06**2) * 1.0e-29),
        ("Si6 4K 59mW @ 0.1Hz (Kedar Fig.5a)", 4.7, 0.06, 294e-6, 0.059, 0.1, (0.06**2) * 2.0e-31),
        ("Si5 124K 1600mW @ 0.1Hz (Kedar Fig.5b /4)", 124.0, 0.212, 482e-6, 1.60, 0.1, (0.212**2) * 1.0e-31 / 4.0),
        ("Si5 124K 287mW @ 0.1Hz (Kedar Fig.5b /4)", 124.0, 0.212, 482e-6, 0.287, 0.1, (0.212**2) * 4.5e-32 / 4.0),
        ("Si5 124K 71mW @ 0.1Hz (Kedar Fig.5b /4)", 124.0, 0.212, 482e-6, 0.071, 0.1, (0.212**2) * 2.5e-32 / 4.0),
        # Yu Fig. 5b: pure birefringent purple (fast-slow)/4 at 0.1 Hz (~2.5e-33 / 4 = 6.25e-34);
        # note orange single-pol trace (~8.0e-34) includes ~3.5e-34 red global-noise floor!
        ("Si5 124K 2.0W @ 0.1Hz (Yu Fig.5b purple /4)", 124.0, 0.212, 482e-6, 2.0, 0.1, 6.25e-34),
    ]
    cryo_audit = []
    u_w2_list, u_w3_list = [], []
    u_w2_si6, u_w2_si5_kedar = [], []
    u_w3_si6, u_w3_si5_kedar = [], []
    w0_arr, Sd_arr, Pc_arr, f_arr = [], [], [], []
    for lbl, TK, Lm, w0, Pc, fHz, Sd in cryo_points:
        uw2 = (w0**2) * Sd * (fHz**1.5) / np.sqrt(Pc)
        uw3 = (w0**3) * Sd * (fHz**1.5) / np.sqrt(Pc)
        u_w2_list.append(uw2)
        u_w3_list.append(uw3)
        w0_arr.append(w0); Sd_arr.append(Sd); Pc_arr.append(Pc); f_arr.append(fHz)
        if "Si6" in lbl:
            u_w2_si6.append(uw2)
            u_w3_si6.append(uw3)
        elif "Kedar Fig.5b" in lbl:
            u_w2_si5_kedar.append(uw2)
            u_w3_si5_kedar.append(uw3)
        cryo_audit.append({
            "dataset": lbl, "T_K": TK, "w0_um": w0 * 1e6, "P_c_W": Pc, "f_Hz": fHz,
            "S_d_m2_Hz": Sd, "w0_2_Sd_f15_sqrtPc": uw2, "w0_3_Sd_f15_sqrtPc": uw3,
        })

    def summarize_scaling(arr):
        a = np.asarray(arr, dtype=np.float64)
        mean_v = float(np.mean(a))
        std_pop = float(np.std(a, ddof=0))
        std_smp = float(np.std(a, ddof=1))
        return {
            "mean": mean_v,
            "std_sample_ddof1": std_smp,
            "cv_sample_pct": float(100.0 * std_smp / mean_v),
            "std_pop_ddof0": std_pop,
            "cv_pop_pct": float(100.0 * std_pop / mean_v),
        }

    def fit_w0_exponent(idxs):
        x = np.log(np.asarray(w0_arr)[idxs])
        y = np.log(np.asarray(Sd_arr)[idxs] * (np.asarray(f_arr)[idxs]**1.5) / np.sqrt(np.asarray(Pc_arr)[idxs]))
        slope, intercept = np.polyfit(x, y, 1)
        yhat = slope * x + intercept
        se = float(np.sqrt(np.sum((y - yhat)**2) / (len(x) - 2) / np.sum((x - np.mean(x))**2)))
        return {"n_fit": float(-slope), "n_se": se}

    P_sat_Si6 = 0.018

    def si6_dark_boost(kap):
        I_kap = (2.0 / (15.0 * kap**2)) * ((1.0 + kap)**1.5 * (3.0 * kap - 2.0) + 2.0)
        return float(I_kap / (0.4 * np.sqrt(kap)))

    boosts_si6 = np.array([si6_dark_boost(Pc / P_sat_Si6) if "Si6" in lbl else 1.0 for lbl, *_rest in cryo_points
                           for Pc in [_rest[3]]])
    u_w2_darkcorr = np.asarray(u_w2_list) / boosts_si6
    u_w3_darkcorr = np.asarray(u_w3_list) / boosts_si6

    # Physically consistent saturation intensity I_sat = 2*P_sat(Si6)/(pi*w_Si6^2) applied to BOTH Si6 (18.0 mW) and Si5 (48.4 mW)
    I_sat_consistent = 2.0 * P_sat_Si6 / (np.pi * (294e-6)**2)
    P_sat_both_arr = 0.5 * np.pi * (np.asarray(w0_arr)**2) * I_sat_consistent
    boosts_both = np.array([si6_dark_boost(Pc_i / Ps_i) for Pc_i, Ps_i in zip(Pc_arr, P_sat_both_arr)])
    u_w2_Isat_both = np.asarray(u_w2_list) / boosts_both
    u_w3_Isat_both = np.asarray(u_w3_list) / boosts_both

    # Check subtracting Kedar Optica 2023 measured Si6 global residual noise S_res,y(f) = 3.37e-33 / f
    S_res_y_Si6_coeff = 3.37e-33
    L_Si6 = 0.06
    Sd_arr_np = np.asarray(Sd_arr)
    f_arr_np = np.asarray(f_arr)
    Sd_res_sub = np.array([
        Sd - (L_Si6**2) * (S_res_y_Si6_coeff / fHz) if "Si6" in lbl else Sd
        for (lbl, _TK, _Lm, _w0, _Pc, fHz, Sd) in cryo_points
    ])
    u_w2_ressub = (np.asarray(w0_arr)**2) * Sd_res_sub * (f_arr_np**1.5) / np.sqrt(np.asarray(Pc_arr))
    u_w3_ressub = (np.asarray(w0_arr)**3) * Sd_res_sub * (f_arr_np**1.5) / np.sqrt(np.asarray(Pc_arr))
    u_w2_Isat_ressub = u_w2_ressub / boosts_both
    u_w3_Isat_ressub = u_w3_ressub / boosts_both

    # Quantify effect of unsubtracted Si6 global residual noise at 0.1 Hz on single-pol HG01/HG00 ratio
    si6_hg_res_caveat = []
    for Pc_mW, Sy_tot_01, row_idx in [(18.0, 1.4e-31, 1), (59.0, 2.0e-31, 3), (145.0, 3.5e-31, 4)]:
        f_res = (S_res_y_Si6_coeff / 0.1) / Sy_tot_01
        r_pure = si6_hg_rows[row_idx]["S_01_over_S_00"]
        si6_hg_res_caveat.append({
            "P_c_mW": Pc_mW,
            "f_res_at_0p1Hz": float(f_res),
            "S01_S00_pure_biref": float(r_pure),
            "S01_S00_with_unsubtracted_Sres": float((1.0 - f_res) * r_pure + f_res),
            "S01_S00_vinet_with_unsubtracted_Sres": float((1.0 - f_res) * 0.75 + f_res),
        })

    spot_scaling_comparison = {
        "kedar_6_pts": {
            "w0_2": {**summarize_scaling(u_w2_list[:6]), "Si5_over_Si6_ratio": float(np.mean(u_w2_si5_kedar) / np.mean(u_w2_si6))},
            "w0_3": {**summarize_scaling(u_w3_list[:6]), "Si5_over_Si6_ratio": float(np.mean(u_w3_si5_kedar) / np.mean(u_w3_si6))},
            "power_law_fit": fit_w0_exponent(slice(0, 6)),
        },
        "all_7_pts": {
            "w0_2": summarize_scaling(u_w2_list),
            "w0_3": summarize_scaling(u_w3_list),
            "power_law_fit": fit_w0_exponent(slice(0, 7)),
        },
        "kedar_6_pts_after_consistent_Isat_correction": {
            "I_sat_W_m2": float(I_sat_consistent),
            "P_sat_Si5_mW": float(0.5 * np.pi * (482e-6)**2 * I_sat_consistent * 1e3),
            "w0_2": {**summarize_scaling(u_w2_Isat_both[:6]), "Si5_over_Si6_ratio": float(np.mean(u_w2_Isat_both[3:6]) / np.mean(u_w2_Isat_both[:3]))},
            "w0_3": {**summarize_scaling(u_w3_Isat_both[:6]), "Si5_over_Si6_ratio": float(np.mean(u_w3_Isat_both[3:6]) / np.mean(u_w3_Isat_both[:3]))},
        },
        "all_7_pts_after_consistent_Isat_correction": {
            "w0_2": summarize_scaling(u_w2_Isat_both),
            "w0_3": summarize_scaling(u_w3_Isat_both),
        },
        "kedar_6_pts_after_consistent_Isat_and_Si6_Sres_subtraction": {
            "w0_2": {**summarize_scaling(u_w2_Isat_ressub[:6]), "Si5_over_Si6_ratio": float(np.mean(u_w2_Isat_ressub[3:6]) / np.mean(u_w2_Isat_ressub[:3]))},
            "w0_3": {**summarize_scaling(u_w3_Isat_ressub[:6]), "Si5_over_Si6_ratio": float(np.mean(u_w3_Isat_ressub[3:6]) / np.mean(u_w3_Isat_ressub[:3]))},
        },
        "kedar_6_pts_after_Si6_Psat18mW_dark_correction": {
            "w0_2": {**summarize_scaling(u_w2_darkcorr[:6]), "Si5_over_Si6_ratio": float(np.mean(u_w2_darkcorr[3:6]) / np.mean(u_w2_darkcorr[:3]))},
            "w0_3": {**summarize_scaling(u_w3_darkcorr[:6]), "Si5_over_Si6_ratio": float(np.mean(u_w3_darkcorr[3:6]) / np.mean(u_w3_darkcorr[:3]))},
        },
        "kedar_6_pts_after_Si6_Sres_subtraction": {
            "w0_2": {**summarize_scaling(u_w2_ressub[:6]), "Si5_over_Si6_ratio": float(np.mean(u_w2_ressub[3:6]) / np.mean(u_w2_ressub[:3]))},
            "w0_3": {**summarize_scaling(u_w3_ressub[:6]), "Si5_over_Si6_ratio": float(np.mean(u_w3_ressub[3:6]) / np.mean(u_w3_ressub[:3]))},
        },
        "all_7_pts_after_Si6_Sres_subtraction": {
            "w0_2": summarize_scaling(u_w2_ressub),
            "w0_3": summarize_scaling(u_w3_ressub),
        },
    }

    U_cryo_mean = float(np.mean(u_w3_list))
    U_cryo_std = float(np.std(u_w3_list, ddof=0))
    U_cryo_std_sample = float(np.std(u_w3_list, ddof=1))
    si5_over_si6_kedar_ratio = float(np.mean(u_w3_si5_kedar) / np.mean(u_w3_si6))

    # Si6 power-saturation curve with P_sat = 18 mW
    si6_sat_curve = []
    I_ref_145 = float(np.sum(ws_gl * s_gl * np.sqrt(1.0 + (0.145 / P_sat_Si6) * s_gl)))
    for Pc_mW in [2.0, 5.0, 10.0, 18.0, 59.0, 145.0]:
        kap = (Pc_mW * 1e-3) / P_sat_Si6
        val = float(np.sum(ws_gl * s_gl * np.sqrt(1.0 + kap * s_gl)))
        val_an = (2.0 / (15.0 * kap**2)) * ((1.0 + kap)**1.5 * (3.0 * kap - 2.0) + 2.0)
        si6_sat_curve.append({
            "P_c_mW": Pc_mW,
            "S_rel_to_145mW": val / I_ref_145,
            "S_y_pred_0p1Hz": 3.5e-31 * (val / I_ref_145),
            "quad_vs_analytic_err": abs(val - val_an) / val_an,
        })

    q_factor_uniform = stack_A["dd_dsigma_uniform_m3_per_C"] * E_CHARGE
    c_cryo_est = (1.0 / 300.0) / (2.0 * 0.54 / (np.pi * (482e-6)**2))
    v0_ref = 0.09
    K_amp_cryo_v009 = U_cryo_mean / (pref_high * v0_ref * np.sqrt(c_cryo_est))
    K_amp_cryo_v025 = U_cryo_mean / (pref_high * 0.25 * np.sqrt(c_cryo_est))
    n_trap_uniform_v009_cm2 = (K_amp_cryo_v009 / (4.0 * q_factor_uniform**2)) * 1e-4
    n_trap_uniform_v025_cm2 = (K_amp_cryo_v025 / (4.0 * q_factor_uniform**2)) * 1e-4
    eta_bilayer0 = stack_A["dd_dsigma_bilayer0_frac"]
    n_trap_bilayer0_v025_cm2 = n_trap_uniform_v025_cm2 / (eta_bilayer0**2)
    n_trap_bilayer0_v009_cm2 = n_trap_uniform_v009_cm2 / (eta_bilayer0**2)
    # Deterministic shift in Yu 2023 Fig. 2: delta_d = 10 fm total cavity = 5 fm per mirror
    sigma_photo_cm2 = (5.0e-15 / q_factor_uniform) * 1e-4

    # 2PA vs 1PA LED generation rate check (Ma 2026) INCLUDING exact n_H^2 medium-intensity factor!
    hw_1542 = HBAR * 2.0 * np.pi * C0 / 1542e-9
    hw_890 = HBAR * 2.0 * np.pi * C0 / 890e-9
    hw_535 = HBAR * 2.0 * np.pi * C0 / 535e-9
    beta_tpa_GaAs = 1.2e-10  # m/W (12 cm/GW at 1542 nm)
    w1_ma, w2_ma, T_ma = 496e-6, 687e-6, 15e-6
    Pc_Ma_P0 = 1e-6 / T_ma
    I_peak_plane_P0 = 2.0 * Pc_Ma_P0 / (np.pi * w1_ma**2)
    I_peak_concave_P0 = 2.0 * Pc_Ma_P0 / (np.pi * w2_ma**2)
    d_tpa_eff_C = stack_C["sw_tpa_depth_eff_nm"] * 1e-9  # includes n_H^2 = 11.144!
    G_tpa_peak_plane = (beta_tpa_GaAs * I_peak_plane_P0**2 / (2.0 * hw_1542)) * d_tpa_eff_C
    # Gaussian mode-averaged (int_0^1 s^2 ds = 1/3) two-mirror average of 2PA rate:
    G_tpa_mode_avg_2mir = (1.0 / 3.0) * 0.5 * (
        (beta_tpa_GaAs * I_peak_plane_P0**2 / (2.0 * hw_1542)) +
        (beta_tpa_GaAs * I_peak_concave_P0**2 / (2.0 * hw_1542))
    ) * d_tpa_eff_C
    G_led890_top3 = (2.9e-6 / hw_890) * (0.28 * 3.0 / 39.0)
    G_led535_rear = 3.4e-6 / hw_535

    # Quantitative bimolecular vs linear SRH recombination regime audit (Sec. 3.1)
    d_tpa_A = stack_A["sw_tpa_depth_eff_nm"] * 1e-9
    l_eff_2pa = 300e-9  # optical 2PA concentration thickness (~top 3 GaAs layers)
    bimolecular_regime_audit = []
    for lbl_b, TK_b, Pc_b, w0_b, dtpa_b, B_cm3 in [
        ("Ma 297K P0=1 uW (plane)", 297.0, 1e-6 / T_ma, w1_ma, d_tpa_eff_C, 2.0e-10),
        ("Ma 297K P=52 uW (plane)", 297.0, 52e-6 / T_ma, w1_ma, d_tpa_eff_C, 2.0e-10),
        ("Si6 4.7K Pc=18 mW", 4.7, 0.018, 294e-6, d_tpa_A, 1.0e-8),
        ("Si6 4.7K Pc=145 mW", 4.7, 0.145, 294e-6, d_tpa_A, 1.0e-8),
        ("Si5 124K Pc=0.287 W", 124.0, 0.287, 482e-6, d_tpa_A, 1.0e-9),
        ("Si5 124K Pc=2.0 W", 124.0, 2.00, 482e-6, d_tpa_A, 1.0e-9),
    ]:
        I_pk_b = 2.0 * Pc_b / (np.pi * w0_b**2)
        G_ar_b = (beta_tpa_GaAs * I_pk_b**2 / (2.0 * hw_1542)) * dtpa_b
        G_vol_cm3 = (G_ar_b / l_eff_2pa) * 1e-6
        bimolecular_regime_audit.append({
            "case": lbl_b, "T_K": TK_b, "I_peak_W_m2": float(I_pk_b),
            "G_vol_cm3_s": float(G_vol_cm3), "B_rad_cm3_s": B_cm3,
            "n_bim_cm3": float(np.sqrt(G_vol_cm3 / B_cm3)),
            "tau_bim_s": float(1.0 / np.sqrt(B_cm3 * G_vol_cm3)),
        })

    # Ma 2026 297 K transient & MDEV convergence + comparison
    def ma_transient_half(t, P_trans, c_rate):
        Pc = P_trans / T_ma
        I1 = 2.0 * Pc / (np.pi * w1_ma**2)
        I2 = 2.0 * Pc / (np.pi * w2_ma**2)
        tr1 = np.sum(ws_gl * np.exp(-np.sqrt(c_rate * I1 * s_gl * t)))
        tr2 = np.sum(ws_gl * np.exp(-np.sqrt(c_rate * I2 * s_gl * t)))
        return 0.5 * (tr1 + tr2)

    # Convention 1 (matching Ma 2602.04724 Sec. II: P_trans = P_trans(L1) + P_trans(L2) total):
    c_rate_297 = brentq(lambda c: ma_transient_half(1.3, 10e-6, c) - 0.5, 1e-9, 1e-4)
    t_half_49uW = brentq(lambda t: ma_transient_half(t, 49e-6, c_rate_297) - 0.5, 1e-3, 10.0)

    ffm_exact_closed = (27.0 / 8.0) * np.log(3.0) - 4.0 * np.log(2.0)
    conv_mdev = []
    for Nsub in [16, 32, 48, 64, 96]:
        Ug, WUg, Kg = build_mdev_quad(Nsub)
        wfm = float(np.sum(WUg * Kg))
        ffm = float(np.sum(WUg * Kg * np.pi / Ug))
        om1 = 2.0 * Ug / 1.0
        I1_52 = 2.0 * (52e-6 / T_ma) / (np.pi * w1_ma**2)
        I2_52 = 2.0 * (52e-6 / T_ma) / (np.pi * w2_ma**2)
        S52 = S_srh_kww_mirror(om1, I1_52, w1_ma, 0.1 * c_rate_297, 0.9 * c_rate_297, 1.5) + \
              S_srh_kww_mirror(om1, I2_52, w2_ma, 0.1 * c_rate_297, 0.9 * c_rate_297, 1.5)
        md1 = float(np.sqrt(np.sum(WUg * Kg * S52)))
        conv_mdev.append({
            "N_sub": Nsub,
            "wfm_err": abs(wfm - 0.25),
            "ffm_err": abs(ffm - ffm_exact_closed),
            "mdev_unit_1s": md1,
        })

    Ug, WUg, Kg = build_mdev_quad(48)
    taus = [0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0]
    I1_52 = 2.0 * (52e-6 / T_ma) / (np.pi * w1_ma**2)
    I2_52 = 2.0 * (52e-6 / T_ma) / (np.pi * w2_ma**2)
    om_1s = 2.0 * Ug / 1.0
    S_u1 = S_srh_kww_mirror(om_1s, I1_52, w1_ma, 0.1 * c_rate_297, 0.9 * c_rate_297, 1.5) + \
           S_srh_kww_mirror(om_1s, I2_52, w2_ma, 0.1 * c_rate_297, 0.9 * c_rate_297, 1.5)
    mdev_u1 = float(np.sqrt(np.sum(WUg * Kg * S_u1)))
    K_amp_297 = (0.48 * 4.38e-17 / mdev_u1)**2

    mdev_297_srh = []
    for tau in taus:
        om = 2.0 * Ug / tau
        vals = []
        for Pt in [52e-6, 27e-6, 13e-6]:
            Pc = Pt / T_ma
            I1 = 2.0 * Pc / (np.pi * w1_ma**2)
            I2 = 2.0 * Pc / (np.pi * w2_ma**2)
            St = S_srh_kww_mirror(om, I1, w1_ma, 0.1 * c_rate_297, 0.9 * c_rate_297, 1.5) + \
                 S_srh_kww_mirror(om, I2, w2_ma, 0.1 * c_rate_297, 0.9 * c_rate_297, 1.5)
            vals.append(float(np.sqrt(K_amp_297 * np.sum(WUg * Kg * St) / tau) / 0.48))
        mdev_297_srh.append({
            "tau_s": tau,
            "mdev_52uW": vals[0], "mdev_27uW": vals[1], "mdev_13uW": vals[2],
            "ratio_13_over_52": vals[2] / vals[0],
            "drop_pct_13_vs_52": (1.0 - vals[2] / vals[0]) * 100.0,
        })

    hw_1064 = HBAR * 2.0 * np.pi * C0 / 1064e-9
    a0_wu = 1.96e-22
    c_wu_1064 = a0_wu / hw_1064

    # Exact algebraic bridge to Wu et al. (2512.00594v3) Eq. (14) & Eq. (11) on Stack B (1064 nm):
    # Wu writes delta_phi_biref = 2 * eta * C_EO_ext * delta_sigma / eps0 (vacuum eps0),
    # while our exact Gauss-law layer sum gives dphi/dsigma = (4*pi/lam) * dd_dsigma_uniform.
    # Thus eta_Wu = eta_geom * (dphi_dsigma_uniform * EPS0) / C_EO_ext.
    C_EO_ext_1064 = 1.3e-10
    dphi_dsigma_B = (4.0 * np.pi / 1064e-9) * stack_B["dd_dsigma_uniform_m3_per_C"]
    eps_r_eff_B = stack_B["C_EO_phi_rad_per_Vm"] / (dphi_dsigma_B * EPS0)
    eta_wu_int_lo = stack_B["dd_dsigma_bilayer0_frac"] * (dphi_dsigma_B * EPS0) / C_EO_ext_1064
    eta_wu_int_hi = 1.0 * (dphi_dsigma_B * EPS0) / C_EO_ext_1064
    tanioka_ext_factor = C_EO_ext_1064 / stack_B["C_EO_phi_rad_per_Vm"]
    wu_eta_bridge = {
        "C_EO_ext_1064_rad_per_Vm": C_EO_ext_1064,
        "C_EO_int_1064_rad_per_Vm": stack_B["C_EO_phi_rad_per_Vm"],
        "tanioka_ext_over_int_ratio": float(tanioka_ext_factor),
        "eps_r_eff_1064": float(eps_r_eff_B),
        "eta_Wu_internal_range": [float(eta_wu_int_lo), float(eta_wu_int_hi)],
        "eta_Wu_ext_scaled_range": [float(eta_wu_int_lo * tanioka_ext_factor), float(eta_wu_int_hi * tanioka_ext_factor)],
        "wu_eq11_empirical_bound": [6.58e-4, 1.0],
    }

    # 297 K e_th sensitivity sweep (quantifying why e_th <= 0.1 s^-1 fails to flatten tau=10-50 s)
    mdev_297_eth_sweep = []
    for e_th_v in [0.0, 0.1, 0.5, 1.5, 3.0]:
        row_e = {"e_th_s_inv": float(e_th_v)}
        for tau_v in [1.0, 10.0, 20.0, 50.0]:
            om_v = 2.0 * Ug / tau_v
            mv = []
            for Pt in [52e-6, 13e-6]:
                Pc_v = Pt / T_ma
                I1_v = 2.0 * Pc_v / (np.pi * w1_ma**2)
                I2_v = 2.0 * Pc_v / (np.pi * w2_ma**2)
                St_v = S_srh_kww_mirror(om_v, I1_v, w1_ma, 0.1 * c_rate_297, 0.9 * c_rate_297, e_th_v) + \
                       S_srh_kww_mirror(om_v, I2_v, w2_ma, 0.1 * c_rate_297, 0.9 * c_rate_297, e_th_v)
                mv.append(float(np.sqrt(np.sum(WUg * Kg * St_v) / tau_v)))
            row_e[f"drop_pct_tau_{int(tau_v)}s"] = float((1.0 - mv[1] / mv[0]) * 100.0)
        mdev_297_eth_sweep.append(row_e)

    nabp_comp = {}
    for label_t, TK, w0 in [("Si6_4.7K", 4.7, 294e-6), ("Si6_16.7K", 16.7, 294e-6), ("Si5_124K", 124.0, 482e-6)]:
        S_psi_293 = (1.2e-11 * 0.0014)**2
        nabp_comp[label_t] = float(2.0 * (1542e-9 / (4.0 * np.pi))**2 * S_psi_293 * (TK / 293.0) * (1500e-6 / w0)**2)

    # Exact finite-frequency full-Faddeeva 2D HG01/HG00 check across 0.01-1.0 Hz on Si6
    x_ff, w_ff = np.polynomial.legendre.leggauss(60)
    ug_ff, wg_ff = 0.5 * 6.0 * (x_ff + 1.0), 0.5 * 6.0 * w_ff
    U_ff, V_ff = np.meshgrid(ug_ff, ug_ff, indexing="ij")
    W2_ff = 4.0 * np.outer(wg_ff, wg_ff)
    F00_ff = hg_intensity_norm_uv(0, 0, U_ff, V_ff)
    F01_ff = hg_intensity_norm_uv(0, 1, U_ff, V_ff)
    I_sat_Si6 = 2.0 * P_sat_Si6 / (np.pi * (294e-6)**2)
    G_dark_Si6_ff = c_cryo_est * I_sat_Si6
    si6_hg_finite_freq_check = []
    for Pc_mW in [18.0, 59.0, 145.0]:
        kap_ff = (Pc_mW * 1e-3) / P_sat_Si6
        G00_ff = G_dark_Si6_ff * (1.0 + kap_ff * F00_ff)
        G01_ff = G_dark_Si6_ff * (1.0 + kap_ff * F01_ff)
        r_asy = float(np.sum(W2_ff * F01_ff**2 * np.sqrt(1.0 + kap_ff * F01_ff)) /
                      np.sum(W2_ff * F00_ff**2 * np.sqrt(1.0 + kap_ff * F00_ff)))
        row_ff = {"P_c_mW": Pc_mW, "P_c_over_P_sat": float(kap_ff), "S01_S00_high_freq_asy": r_asy}
        for fHz_ff in [0.01, 0.1, 1.0]:
            om_ff = 2.0 * np.pi * fHz_ff
            s00_ff = float(np.sum(W2_ff * F00_ff**2 * J_kww_half_exact(om_ff, G00_ff)))
            s01_ff = float(np.sum(W2_ff * F01_ff**2 * J_kww_half_exact(om_ff, G01_ff)))
            row_ff[f"S01_S00_{str(fHz_ff).replace('.', 'p')}Hz"] = s01_ff / s00_ff
        si6_hg_finite_freq_check.append(row_ff)

    # Sensitivity check: Ma et al. (2602.04724 Eq. 6) two-component relaxation (A=0.579, beta=0.51, tau1/tau2=2.92/1.65)
    A_ma, r_ge_gs, beta_ma_fit = 0.579, 2.92 / 1.65, 0.510
    def ma_tr_2comp(t, P_trans, c_s):
        Pc = P_trans / T_ma
        I1 = 2.0 * Pc / (np.pi * w1_ma**2)
        I2 = 2.0 * Pc / (np.pi * w2_ma**2)
        tr1 = np.sum(ws_gl * (A_ma * np.exp(-(c_s * I1 * s_gl * t)**beta_ma_fit) + (1.0 - A_ma) * np.exp(-r_ge_gs * c_s * I1 * s_gl * t)))
        tr2 = np.sum(ws_gl * (A_ma * np.exp(-(c_s * I2 * s_gl * t)**beta_ma_fit) + (1.0 - A_ma) * np.exp(-r_ge_gs * c_s * I2 * s_gl * t)))
        return 0.5 * (tr1 + tr2)
    c_s_2comp = brentq(lambda c: ma_tr_2comp(1.3, 10e-6, c) - 0.5, 1e-9, 1e-4)
    t49_2comp = brentq(lambda t: ma_tr_2comp(t, 49e-6, c_s_2comp) - 0.5, 1e-3, 10.0)
    def S_2comp_mirror(omega_arr, I_peak, w0, k_cap, k_opt, e_th, N_s=48):
        nd, wt = np.polynomial.legendre.leggauss(N_s)
        s = 0.5 * (nd + 1.0); ws = 0.5 * wt
        om = np.asarray(omega_arr)[:, None]
        I_s = I_peak * s[None, :]
        R_fill = k_cap * I_s; R_empty = e_th + k_opt * I_s
        Gs = R_fill + R_empty; Ge = r_ge_gs * Gs
        v_t = (R_fill * R_empty) / (Gs * Gs)
        J = A_ma * J_kww_half_exact(om, Gs) + (1.0 - A_ma) * (Ge / (Ge**2 + om**2))
        return (2.0 / (np.pi * w0**2)) * np.sum(ws[None, :] * s[None, :] * v_t * J, axis=1)
    ma_2comp_drops = {}
    for tau_v in [1.0, 10.0, 20.0, 50.0]:
        om_v = 2.0 * Ug / tau_v
        mv = []
        for Pt in [52e-6, 13e-6]:
            Pc_v = Pt / T_ma
            I1_v = 2.0 * Pc_v / (np.pi * w1_ma**2)
            I2_v = 2.0 * Pc_v / (np.pi * w2_ma**2)
            St_v = S_2comp_mirror(om_v, I1_v, w1_ma, 0.1 * c_s_2comp, 0.9 * c_s_2comp, 1.5) + \
                   S_2comp_mirror(om_v, I2_v, w2_ma, 0.1 * c_s_2comp, 0.9 * c_s_2comp, 1.5)
            mv.append(float(np.sqrt(np.sum(WUg * Kg * St_v) / tau_v)))
        ma_2comp_drops[f"drop_pct_tau_{int(tau_v)}s"] = float((1.0 - mv[1] / mv[0]) * 100.0)
    ma_eq6_two_component_check = {
        "c_s_2comp_m2_per_Ws": float(c_s_2comp),
        "t_half_49uW_s": float(t49_2comp),
        "mdev_drops_eth_1p5": ma_2comp_drops,
    }

    # Prediction #1: Exact 2D Gaussian-averaged LED crossover for cryogenic Si6 (16 K, P_c = 0.15 W, f = 0.1 Hz)
    # Comparing:
    #  (a) Ambipolar SRH (c_n n_ss vs c_p p_ss, constant v_t) with P_sat = 18 mW (Gamma_dark = c_cryo * I_sat)
    #  (b) Ambipolar SRH with Gamma_dark = 0
    #  (c) Unipolar SRH (R_fill = c_n n_ss ~ sqrt(I_peak^2 s^2 + I_LED_eq^2), R_empty = k_opt I_peak s fixed at 1542 nm)
    I_peak_Si6 = 2.0 * 0.15 / (np.pi * (294e-6)**2)
    G_peak_Si6 = c_cryo_est * I_peak_Si6
    G_dark_Si6 = G_peak_Si6 * (P_sat_Si6 / 0.15)  # P_sat = 18 mW
    om_probe = 2.0 * np.pi * 0.1

    def S_led_2d_ambipolar(M_led, Gd):
        # M_led = I_LED_eq / I_peak_Si6 (dimensionless uniform LED equivalent intensity)
        G_s = Gd + G_peak_Si6 * np.sqrt(s_gl**2 + M_led**2)
        return float(np.sum(ws_gl * s_gl * J_kww_half_exact(om_probe, G_s)))

    def S_led_2d_unipolar(M_led, Gd, f_cap0=0.5):
        # At M_led=0, R_fill = f_cap0 * (Gd + G_peak*s), R_empty = (1-f_cap0)*(Gd + G_peak*s)
        # Under uniform LED, R_fill grows with sqrt(s^2 + M_led^2) while 1542nm detrapping R_empty stays fixed!
        R_fill = f_cap0 * (Gd + G_peak_Si6 * np.sqrt(s_gl**2 + M_led**2))
        R_empty = (1.0 - f_cap0) * (Gd + G_peak_Si6 * s_gl)
        G_s = R_fill + R_empty
        v_s = (R_fill * R_empty) / (G_s**2)
        return float(np.sum(ws_gl * s_gl * v_s * J_kww_half_exact(om_probe, G_s)))

    S_amb_dark_base = S_led_2d_ambipolar(0.0, G_dark_Si6)
    S_amb_zero_base = S_led_2d_ambipolar(0.0, 0.0)
    S_uni_base_05 = S_led_2d_unipolar(0.0, G_dark_Si6, f_cap0=0.5)
    S_uni_base_01 = S_led_2d_unipolar(0.0, G_dark_Si6, f_cap0=0.1)
    led_crossover_2d = []
    for M_led in [0.0, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0, 30000.0]:
        G_eff = G_dark_Si6 + G_peak_Si6 * np.sqrt(1.0 + M_led**2)
        led_crossover_2d.append({
            "M_led_Ieq_over_Ipeak": M_led,
            "f_star_peak_Hz": float(G_eff / (2.0 * np.pi)),
            "ambipolar_Psat18mW_ratio": S_led_2d_ambipolar(M_led, G_dark_Si6) / S_amb_dark_base,
            "ambipolar_Gdark0_ratio": S_led_2d_ambipolar(M_led, 0.0) / S_amb_zero_base,
            "unipolar_Psat18mW_fcap05_ratio": S_led_2d_unipolar(M_led, G_dark_Si6, f_cap0=0.5) / S_uni_base_05,
            "unipolar_Psat18mW_fcap01_ratio": S_led_2d_unipolar(M_led, G_dark_Si6, f_cap0=0.1) / S_uni_base_01,
        })

    out["part4_quantitative_audit"] = {
        "pref_high_exact": float(pref_high),
        "ffm_mdev_exact_closed": float(ffm_exact_closed),
        "cryo_datasets": cryo_audit,
        "spot_scaling_comparison": spot_scaling_comparison,
        "si6_hg_residual_noise_caveat": si6_hg_res_caveat,
        "si6_hg_finite_freq_check": si6_hg_finite_freq_check,
        "wu_eta_bridge_1064nm": wu_eta_bridge,
        "U_cryo_mean_w03": U_cryo_mean,
        "U_cryo_std_w03": U_cryo_std,
        "U_cryo_std_sample_w03": U_cryo_std_sample,
        "Si5_over_Si6_Kedar_w03_ratio": si5_over_si6_kedar_ratio,
        "si6_saturation_curve": si6_sat_curve,
        "c_cryo_est_m2_per_Ws": float(c_cryo_est),
        "c_297_Ma_m2_per_Ws": float(c_rate_297),
        "c_297_over_c_cryo_total_Ptrans": float(c_rate_297 / c_cryo_est),
        "c_297_over_c_cryo_per_pol_Ptrans": float(0.5 * c_rate_297 / c_cryo_est),
        "Ma_predicted_t_half_49uW_s": float(t_half_49uW),
        "K_amp_cryo_v009_m4": float(K_amp_cryo_v009),
        "K_amp_cryo_v025_m4": float(K_amp_cryo_v025),
        "K_amp_297_m4": float(K_amp_297),
        "ratio_Kamp_297_over_cryo_v009": float(K_amp_297 / K_amp_cryo_v009),
        "n_trap_uniform_v009_cm2": float(n_trap_uniform_v009_cm2),
        "n_trap_uniform_v025_cm2": float(n_trap_uniform_v025_cm2),
        "n_trap_bilayer0_v025_cm2": float(n_trap_bilayer0_v025_cm2),
        "n_trap_bilayer0_v009_cm2": float(n_trap_bilayer0_v009_cm2),
        "sigma_photo_Yu_per_mirror_cm2": float(sigma_photo_cm2),
        "G_tpa_peak_plane_Ma_P0_m2s": float(G_tpa_peak_plane),
        "G_tpa_mode_avg_2mir_Ma_P0_m2s": float(G_tpa_mode_avg_2mir),
        "G_led890_top3_m2s": float(G_led890_top3),
        "G_tpa_mode_avg_over_led890_ratio": float(G_tpa_mode_avg_2mir / G_led890_top3),
        "G_led535_rear_m2s": float(G_led535_rear),
        "bimolecular_regime_audit": bimolecular_regime_audit,
        "c_wu_1064_m2_per_Ws": float(c_wu_1064),
        "a0_wu_cm2": float(a0_wu * 1e4),
        "conv_mdev": conv_mdev,
        "mdev_297_srh": mdev_297_srh,
        "mdev_297_eth_sensitivity": mdev_297_eth_sweep,
        "ma_eq6_two_component_check": ma_eq6_two_component_check,
        "nabp_p63_comparison_S_d_1Hz_m2_Hz": nabp_comp,
        "led_crossover_2d_0p1Hz": led_crossover_2d,
    }

    out["runtime_sec"] = float(time.time() - t0)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)

    print(f"Completed in {out['runtime_sec']:.2f} s -> {out_path}")
    print(f"[Part 1] Ex all-orders resid (4x4): {stack_A['dphi_Ex_all_orders_resid']:.2e}, Schur(1e8 V/m): {stack_A['schur_Ex_exact_resid_1e8Vm']:.2e}")
    print(f"[Part 1] Stack C d_tpa_eff (with nH^2): {stack_C['sw_tpa_depth_eff_nm']:.3f} nm; "
          f"G_tpa_peak={G_tpa_peak_plane:.3e}, G_tpa_mode_avg_2mir={G_tpa_mode_avg_2mir:.3e} vs G_led890={G_led890_top3:.3e} (ratio={G_tpa_mode_avg_2mir/G_led890_top3:.2f})")
    st_row = scaling_table[4]
    print(f"[Part 2] Exact stationary root r={st_row['omega_over_Gamma_star']:.6f}, J={st_row['J_exact']:.6f}, alpha_eff={st_row['alpha_eff']:.6f}, beta_I={st_row['beta_I_exact']:.2e}")
    print(f"[Part 3] Split-domain 2D HG (160^2) beta_I=0.5 rel_err: {conv_2d[3]['rel_err_01_b05']:.2e}; "
          f"S01/S00 @ 18/59/145/inf mW (Psat=18mW): "
          f"{si6_hg_rows[1]['S_01_over_S_00']:.4f}/{si6_hg_rows[3]['S_01_over_S_00']:.4f}/"
          f"{si6_hg_rows[4]['S_01_over_S_00']:.4f}/{si6_hg_rows[5]['S_01_over_S_00']:.4f}")
    print(f"[Part 3] Yu Fig.12 1-sigma ell_c bound (Si5): {corr_len_bounds['ell_c_max_Si5_um_inf']:.1f}-{corr_len_bounds['ell_c_max_Si5_um_b0']:.1f} um "
          f"(xi <= {corr_len_bounds['xi_max_dual_inf']:.3f}-{corr_len_bounds['xi_max_b0_analytic']:.3f})")
    k6 = spot_scaling_comparison["kedar_6_pts"]
    a7 = spot_scaling_comparison["all_7_pts"]
    print(f"[Part 4] Table 4 Kedar 6 CV(ddof=1): w0^2={k6['w0_2']['cv_sample_pct']:.1f}% vs w0^3={k6['w0_3']['cv_sample_pct']:.1f}%; "
          f"All 7 CV(ddof=1): w0^2={a7['w0_2']['cv_sample_pct']:.1f}% vs w0^3={a7['w0_3']['cv_sample_pct']:.1f}%; "
          f"U_w03 = ({U_cryo_mean:.2e} +- {U_cryo_std_sample:.2e} [sample])")
    print(f"[Part 4] Wu Eq.11 bridge (1064nm): eta_Wu={wu_eta_bridge['eta_Wu_internal_range'][0]:.3e}-{wu_eta_bridge['eta_Wu_internal_range'][1]:.3e} "
          f"(ext-scaled: {wu_eta_bridge['eta_Wu_ext_scaled_range'][0]:.3e}-{wu_eta_bridge['eta_Wu_ext_scaled_range'][1]:.3e}; Wu bound: 6.58e-4 < eta < 1)")
    pk_dark = max(led_crossover_2d, key=lambda x: x["ambipolar_Psat18mW_ratio"])
    pk_zero = max(led_crossover_2d, key=lambda x: x["ambipolar_Gdark0_ratio"])
    print(f"[Part 4] 2D LED crossover @0.1Hz: ambipolar(Psat=18mW) peak={pk_dark['ambipolar_Psat18mW_ratio']:.2f}x at M={pk_dark['M_led_Ieq_over_Ipeak']}, "
          f"ambipolar(Gd=0) peak={pk_zero['ambipolar_Gdark0_ratio']:.2f}x at M={pk_zero['M_led_Ieq_over_Ipeak']}, "
          f"unipolar(fcap0=0.5)@M=300: {led_crossover_2d[6]['unipolar_Psat18mW_fcap05_ratio']:.4f}x, "
          f"unipolar(fcap0=0.1)@M=10/300/3e4: {led_crossover_2d[3]['unipolar_Psat18mW_fcap01_ratio']:.2f}x/"
          f"{led_crossover_2d[6]['unipolar_Psat18mW_fcap01_ratio']:.2f}x/{led_crossover_2d[10]['unipolar_Psat18mW_fcap01_ratio']:.4f}x")
    print(f"[Part 4] K_amp(297/cryo)={K_amp_297/K_amp_cryo_v009:.2f}, Gauss scope Gd=1: b_cav={gauss_scaling_scope[2]['beta_cav']:.4f} vs naive={gauss_scaling_scope[2]['naive_gamma_peak_times_alpha_minus_1']:.4f}")


if __name__ == "__main__":
    run_all()
