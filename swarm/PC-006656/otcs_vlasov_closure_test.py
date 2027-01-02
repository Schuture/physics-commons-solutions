"""
Independent Finite-Bz Linearized Vlasov Orbit-Integral Tests, Closure-Sensitivity
Analysis (f_cons in [0, 1]) with L3/L4 Grid-Sensitivity Bounds, and Benchmark
Discrepancy Diagnostics for PC-006656.

Addresses Reviews Rounds 1 & 2:
  Part A: Method-of-Characteristics finite-Bz orbit integral of the anisotropic
          resonant shielding term W_res_ia^orb(bz, kx, gamma) in B0 = (b_weak1(z), 0, bz),
          using exact analytic Gaussian v_x-integration at bz=0 (eliminating finite-n_vx
          Nyquist aliasing of cos(kx*vx*T_max)) and resolved n_vx >= 21 at finite bz.
  Part B: Backward-Liouville static perturbed-Vlasov test W_free^VL(bz, kx) with
          explicit decomposition into all-sample vs exited-share vs exited-conditional
          background (W_iH + W_e) and anisotropic contributions (both-exited zero-filled,
          mixed-exit, both-unexited, and conditional exited-only), plus time-limit
          magnetic-moment diagnostics for unexited trajectories.
  Part C: Exact closure-sensitivity sweep f_cons in [0, 1] and marginal thresholds
          f_cons,crit for 2D Scan A (§5.3) and late-growth-phase magnetotail (§7.3)
          evaluated on both the scan grid and §4.2 L3_production settings, plus
          L4_beyond spot checks to bound discretization sensitivity.
  Part D: Quantitative diagnostic check of Benchmark 4 (Pritchett+1991 tau sensitivity).

Run command (2 CPU cores):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
    python3 otcs_vlasov_closure_test.py
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["NUMBA_NUM_THREADS"] = "2"

import sys
import json
import math
import time
import numpy as np
import numba as nb
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from otcs_2d_core import (
    b_weak1_scalar, assemble_2d_matrices, eval_from_matrices,
    kappa_eff_at_Cd_peak, compute_local_aniso_slice, hermite_even_eval
)
from otcs_finite_bz_orbits import measure_chaotic_scattering_fcons, finite_bz_ion_dissipation
from otcs_diagnostics import reconstruct_2d_eigenmode
from otcs_magnetotail_test import empirical_magnetotail_profile


GRIDS_2D = {
    "scan": dict(Nx=14, Nz=10, n_fl_a=96,  n_fl_q=48, n_xi_z=96,  n_zeta_eq=7,  n_v=14, Nt_orb=100),
    "L3":   dict(Nx=18, Nz=12, n_fl_a=128, n_fl_q=64, n_xi_z=144, n_zeta_eq=15, n_v=18, Nt_orb=140),
    "L4":   dict(Nx=24, Nz=16, n_fl_a=160, n_fl_q=80, n_xi_z=180, n_zeta_eq=19, n_v=20, Nt_orb=170),
}


@nb.njit(cache=True)
def _a1_and_da1(z, k_prof):
    arg = min(abs(k_prof * z), 40.0)
    c = math.cosh(arg)
    a1 = 1.0 / c
    da1 = -k_prof * math.tanh(k_prof * z) * a1
    return a1, da1


@nb.njit(parallel=True, cache=True)
def direct_W_res_ia_bz0_exact_vx(delta1, delta2, tau, kx, gamma, k_prof,
                                 n_z=21, n_vy=13, n_vz=11, T_max=200.0, dt=0.10):
    """
    Resolved zero-field (bz=0) reference for Test A W_res_ia^orb(0, kx, gamma).
    At bz=0, v_x is constant and independent of (z, v_y, v_z), so the Maxwellian
    v_x-integral is evaluated analytically:
      int dv_x f(v_x) Re[(gamma + i*kx*v_x) exp((gamma + i*kx*v_x)*t)]
        = exp(gamma*t - (kx*t)^2 / (4*(1-delta1))) * (gamma - kx^2*t / (2*(1-delta1))),
    eliminating all finite-n_vx Nyquist aliasing of cos(kx*v_x*T_max).
    """
    z_max = 3.2 / delta2
    z_grid = np.linspace(0.0, z_max, n_z)
    dz = z_grid[1] - z_grid[0]
    a_hat = np.zeros(n_z, dtype=np.float64)
    for i in range(1, n_z):
        za = z_grid[i - 1]; zb = z_grid[i]; zm = 0.5 * (za + zb)
        a_hat[i] = a_hat[i - 1] + (dz / 6.0) * (
            b_weak1_scalar(za, delta1, delta2, tau)
            + 4.0 * b_weak1_scalar(zm, delta1, delta2, tau)
            + b_weak1_scalar(zb, delta1, delta2, tau)
        )

    vy_g = np.linspace(-3.2, 3.2, n_vy)
    vz_g = np.linspace(-3.2, 3.2, n_vz)
    dvy = vy_g[1] - vy_g[0]; dvz = vz_g[1] - vz_g[0]
    beta = 1.0 - delta1
    delta2s = delta2 * beta

    Iz_tab = np.zeros((n_z, n_vy, n_vz), dtype=np.float64)
    Tp_tab = np.zeros((n_z, n_vy, n_vz), dtype=np.float64)
    for iz in nb.prange(n_z):
        ac = a_hat[iz]
        for ivy in range(n_vy):
            wy = vy_g[ivy]
            for ivz in range(n_vz):
                wz = vz_g[ivz]
                vp2 = wy * wy + wz * wz
                acc_I = 0.0; acc_T = 0.0
                for j in range(n_z):
                    diff = wy + a_hat[j] - ac
                    r = vp2 - diff * diff
                    if r > 1e-10:
                        wj = 0.5 * dz if (j == 0 or j == n_z - 1) else dz
                        sr = math.sqrt(r)
                        acc_I += wj * sr
                        acc_T += wj / max(sr, 0.05)
                Iz_tab[iz, ivy, ivz] = acc_I * (2.0 / math.pi)
                Tp_tab[iz, ivy, ivz] = min(160.0, max(2.0 * math.pi, 4.0 * acc_T))

    neq_i = np.empty(n_z, dtype=np.float64)
    for iz in range(n_z):
        ty = 0.0
        for ivy in range(n_vy):
            wy = vy_g[ivy]
            for ivz in range(n_vz):
                wz = vz_g[ivz]
                ty += math.exp(-delta1 * Iz_tab[iz, ivy, ivz] - beta * ((wy - delta2)**2 + wz*wz))
        ty = ty * dvy * dvz / math.pi
        ph = math.log(max(ty, 1e-30)) / (1.0 / tau + beta)
        neq_i[iz] = math.exp(delta2*delta2*beta*delta1) * \
                    math.exp(-2.0 * delta2s * a_hat[iz] - beta * ph)

    n_steps = int(T_max / dt)
    W_per_z = np.zeros(n_z, dtype=np.float64)
    for iz in nb.prange(n_z):
        z0 = z_grid[iz]
        a1_0, _ = _a1_and_da1(z0, k_prof)
        ni = neq_i[iz]
        acc = 0.0
        for ivy in range(n_vy):
            wy0 = vy_g[ivy]
            for ivz in range(n_vz):
                wz0 = vz_g[ivz]
                Fi = math.exp(-delta1 * Iz_tab[iz, ivy, ivz] - beta * ((wy0 - delta2)**2 + wz0*wz0))
                if Fi < 1e-9:
                    continue
                Tp = Tp_tab[iz, ivy, ivz]
                z = z0; vy = wy0; vz = wz0
                h = -dt
                int_re = 0.5 * dt * (gamma * wy0 * a1_0)
                for step in range(1, n_steps + 1):
                    bx1 = b_weak1_scalar(z, delta1, delta2, tau)
                    k1z = vz; k1vy = vz * bx1; k1vz = -vy * bx1
                    z2 = z + 0.5*h*k1z; vy2 = vy + 0.5*h*k1vy; vz2 = vz + 0.5*h*k1vz
                    bx2 = b_weak1_scalar(z2, delta1, delta2, tau)
                    k2z = vz2; k2vy = vz2 * bx2; k2vz = -vy2 * bx2
                    z3 = z + 0.5*h*k2z; vy3 = vy + 0.5*h*k2vy; vz3 = vz + 0.5*h*k2vz
                    bx3 = b_weak1_scalar(z3, delta1, delta2, tau)
                    k3z = vz3; k3vy = vz3 * bx3; k3vz = -vy3 * bx3
                    z4 = z + h*k3z; vy4 = vy + h*k3vy; vz4 = vz + h*k3vz
                    bx4 = b_weak1_scalar(z4, delta1, delta2, tau)
                    k4z = vz4; k4vy = vz4 * bx4; k4vz = -vy4 * bx4
                    c6 = h / 6.0
                    z += c6*(k1z + 2.0*k2z + 2.0*k3z + k4z)
                    vy += c6*(k1vy + 2.0*k2vy + 2.0*k3vy + k4vy)
                    vz += c6*(k1vz + 2.0*k2vz + 2.0*k3vz + k4vz)
                    t = -step * dt
                    arg_g = (kx * t) ** 2 / (4.0 * beta)
                    if arg_g > 35.0:
                        break
                    a1_t, _ = _a1_and_da1(z, k_prof)
                    wt_s = 0.5 * dt if step == n_steps else dt
                    fac = math.exp(gamma * t - arg_g) * (gamma - (kx * kx * t) / (2.0 * beta))
                    int_re += wt_s * fac * vy * a1_t
                acc += Fi * Tp * wy0 * int_re * dvy * dvz
        pref = delta1 / (2.0 * math.pi * math.pi * (1.0 + tau))
        W_per_z[iz] = pref * ni * a1_0 * acc

    W_tot = 0.0
    for iz in range(n_z):
        wz = 0.5 * dz if (iz == 0 or iz == n_z - 1) else dz
        W_tot += 2.0 * wz * W_per_z[iz]
    return W_tot


@nb.njit(parallel=True, cache=True)
def direct_W_res_ia_finite_bz(delta1, delta2, tau, bz, kx, gamma, k_prof,
                              n_z=21, n_vx=21, n_vy=13, n_vz=11,
                              T_max=80.0, dt=0.10):
    """
    Part A: Direct Method-of-Characteristics orbit integral of the anisotropic
    resonant shielding term W_res_ia^orb(bz, kx, gamma) along exact 3V-2D Lorentz
    orbits in B0 = (b_weak1(z), 0, bz).
    For bz == 0, delegates to direct_W_res_ia_bz0_exact_vx (exact analytic v_x
    integration, eliminating Nyquist aliasing of cos(kx*vx*T_max)).
    """
    if abs(bz) < 1e-12:
        return direct_W_res_ia_bz0_exact_vx(delta1, delta2, tau, kx, gamma, k_prof,
                                            n_z=n_z, n_vy=n_vy, n_vz=n_vz, T_max=T_max, dt=dt)

    z_max = 3.2 / delta2
    z_grid = np.linspace(0.0, z_max, n_z)
    dz = z_grid[1] - z_grid[0]
    a_hat = np.zeros(n_z, dtype=np.float64)
    for i in range(1, n_z):
        za = z_grid[i - 1]; zb = z_grid[i]; zm = 0.5 * (za + zb)
        a_hat[i] = a_hat[i - 1] + (dz / 6.0) * (
            b_weak1_scalar(za, delta1, delta2, tau)
            + 4.0 * b_weak1_scalar(zm, delta1, delta2, tau)
            + b_weak1_scalar(zb, delta1, delta2, tau)
        )

    vx_g = np.linspace(-3.2, 3.2, n_vx)
    vy_g = np.linspace(-3.2, 3.2, n_vy)
    vz_g = np.linspace(-3.2, 3.2, n_vz)
    dvx = vx_g[1] - vx_g[0]; dvy = vy_g[1] - vy_g[0]; dvz = vz_g[1] - vz_g[0]
    delta2s = delta2 * (1.0 - delta1)
    norm_vx = math.sqrt((1.0 - delta1) / math.pi)

    Iz_tab = np.zeros((n_z, n_vy, n_vz), dtype=np.float64)
    Tp_tab = np.zeros((n_z, n_vy, n_vz), dtype=np.float64)
    for iz in nb.prange(n_z):
        ac = a_hat[iz]
        for ivy in range(n_vy):
            wy = vy_g[ivy]
            for ivz in range(n_vz):
                wz = vz_g[ivz]
                vp2 = wy * wy + wz * wz
                acc_I = 0.0; acc_T = 0.0
                for j in range(n_z):
                    diff = wy + a_hat[j] - ac
                    r = vp2 - diff * diff
                    if r > 1e-10:
                        wj = 0.5 * dz if (j == 0 or j == n_z - 1) else dz
                        sr = math.sqrt(r)
                        acc_I += wj * sr
                        acc_T += wj / max(sr, 0.05)
                Iz_tab[iz, ivy, ivz] = acc_I * (2.0 / math.pi)
                Tp_tab[iz, ivy, ivz] = min(160.0, max(2.0 * math.pi, 4.0 * acc_T))

    neq_i = np.empty(n_z, dtype=np.float64)
    for iz in range(n_z):
        ty = 0.0
        for ivy in range(n_vy):
            wy = vy_g[ivy]
            for ivz in range(n_vz):
                wz = vz_g[ivz]
                ty += math.exp(-delta1 * Iz_tab[iz, ivy, ivz] - (1.0 - delta1) * ((wy - delta2)**2 + wz*wz))
        ty = ty * dvy * dvz / math.pi
        ph = math.log(max(ty, 1e-30)) / (1.0 / tau + 1.0 - delta1)
        neq_i[iz] = math.exp(delta2*delta2*(1.0 - delta1)*delta1) * \
                    math.exp(-2.0 * delta2s * a_hat[iz] - (1.0 - delta1) * ph)

    n_steps = int(T_max / dt)
    W_per_z = np.zeros(n_z, dtype=np.float64)

    for iz in nb.prange(n_z):
        z0 = z_grid[iz]
        a1_0, _ = _a1_and_da1(z0, k_prof)
        ni = neq_i[iz]
        acc = 0.0
        for ivx in range(n_vx):
            wx0 = vx_g[ivx]
            f_vx = norm_vx * math.exp(-(1.0 - delta1) * wx0 * wx0)
            for ivy in range(n_vy):
                wy0 = vy_g[ivy]
                for ivz in range(n_vz):
                    wz0 = vz_g[ivz]
                    Fi = math.exp(-delta1 * Iz_tab[iz, ivy, ivz] - (1.0 - delta1) * ((wy0 - delta2)**2 + wz0*wz0))
                    if Fi * f_vx < 1e-8:
                        continue
                    Tp = Tp_tab[iz, ivy, ivz]
                    x = 0.0; z = z0; vx = wx0; vy = wy0; vz = wz0
                    h = -dt
                    int_re = 0.5 * dt * (gamma * wy0 * a1_0)
                    for step in range(1, n_steps + 1):
                        bx1 = b_weak1_scalar(z, delta1, delta2, tau)
                        k1x = vx; k1z = vz
                        k1vx = vy * bz; k1vy = vz * bx1 - vx * bz; k1vz = -vy * bx1

                        z2 = z + 0.5*h*k1z; vx2 = vx + 0.5*h*k1vx; vy2 = vy + 0.5*h*k1vy; vz2 = vz + 0.5*h*k1vz
                        bx2 = b_weak1_scalar(z2, delta1, delta2, tau)
                        k2x = vx2; k2z = vz2
                        k2vx = vy2 * bz; k2vy = vz2 * bx2 - vx2 * bz; k2vz = -vy2 * bx2

                        z3 = z + 0.5*h*k2z; vx3 = vx + 0.5*h*k2vx; vy3 = vy + 0.5*h*k2vy; vz3 = vz + 0.5*h*k2vz
                        bx3 = b_weak1_scalar(z3, delta1, delta2, tau)
                        k3x = vx3; k3z = vz3
                        k3vx = vy3 * bz; k3vy = vz3 * bx3 - vx3 * bz; k3vz = -vy3 * bx3

                        z4 = z + h*k3z; vx4 = vx + h*k3vx; vy4 = vy + h*k3vy; vz4 = vz + h*k3vz
                        bx4 = b_weak1_scalar(z4, delta1, delta2, tau)
                        k4x = vx4; k4z = vz4
                        k4vx = vy4 * bz; k4vy = vz4 * bx4 - vx4 * bz; k4vz = -vy4 * bx4

                        c6 = h / 6.0
                        x += c6*(k1x + 2.0*k2x + 2.0*k3x + k4x)
                        z += c6*(k1z + 2.0*k2z + 2.0*k3z + k4z)
                        vx += c6*(k1vx + 2.0*k2vx + 2.0*k3vx + k4vx)
                        vy += c6*(k1vy + 2.0*k2vy + 2.0*k3vy + k4vy)
                        vz += c6*(k1vz + 2.0*k2vz + 2.0*k3vz + k4vz)
                        t = -step * dt

                        a1_t, _ = _a1_and_da1(z, k_prof)
                        if a1_t < 1e-6 and abs(z) > 10.0 / delta2:
                            break
                        wt_s = 0.5 * dt if step == n_steps else dt
                        eg = math.exp(gamma * t)
                        ck = math.cos(kx * x); sk = math.sin(kx * x)
                        fac = eg * (gamma * ck - kx * vx * sk)
                        int_re += wt_s * fac * vy * a1_t
                    acc += f_vx * Fi * Tp * wy0 * int_re * dvx * dvy * dvz
        pref = delta1 / (2.0 * math.pi * math.pi * (1.0 + tau))
        W_per_z[iz] = pref * ni * a1_0 * acc

    W_tot = 0.0
    for iz in range(n_z):
        wz = 0.5 * dz if (iz == 0 or iz == n_z - 1) else dz
        W_tot += 2.0 * wz * W_per_z[iz]
    return W_tot


@nb.njit(parallel=True, cache=True)
def backward_liouville_static_vlasov(delta1, delta2, tau, bz, kx, k_prof, eps=0.05,
                                     n_z=15, n_samples_per_z=2000, dt=0.07,
                                     z_lobe_fac=2.8, T_cap=280.0, seed=42):
    """
    Part B: Importance-sampled Backward-Liouville static perturbed-Vlasov test
    for coupled adiabatic + resonant anisotropic free energy W_free^VL(bz, kx)
    in B = B0(z) + eps*B1(x, z), with full population & time-limit decomposition:
      - Background W_iH + W_e: all-sample, exited partial share, consistent
        exited-only conditional sub-ensemble, and exact 1D I_z reference.
      - Anisotropic term W_an: all-sample = both-exited (zero-filled share)
        + mixed-exit (ex1 != ex2) + both-unexited (ex1=ex2=0), plus conditional
        exited-only W_an (normalized by N_ex12 with both ni_ex and ni_all).
      - Unexited time-limit magnetic-moment diagnostics (<I0>_ex vs <I0>_unex
        vs exact 1D <I_1D>_unex, <Be>_unex, and fraction with I0 > 5).
    """
    z_max = 2.4 / delta2
    z_lobe = z_lobe_fac / delta2
    z_grid = np.linspace(0.0, z_max, n_z)
    dz = z_grid[1] - z_grid[0]
    a_hat = np.zeros(n_z, dtype=np.float64)
    for i in range(1, n_z):
        za = z_grid[i - 1]; zb = z_grid[i]; zm = 0.5 * (za + zb)
        a_hat[i] = a_hat[i - 1] + (dz / 6.0) * (
            b_weak1_scalar(za, delta1, delta2, tau)
            + 4.0 * b_weak1_scalar(zm, delta1, delta2, tau)
            + b_weak1_scalar(zb, delta1, delta2, tau)
        )
    # 1D a_hat lookup for unexited <I_1D> diagnostic and exact-1D background check
    nz_fine = 100
    zf = np.linspace(0.0, 4.0 / delta2, nz_fine)
    dzf = zf[1] - zf[0]
    af = np.zeros(nz_fine, dtype=np.float64)
    for i in range(1, nz_fine):
        za = zf[i - 1]; zb = zf[i]; zm = 0.5 * (za + zb)
        af[i] = af[i - 1] + (dzf / 6.0) * (
            b_weak1_scalar(za, delta1, delta2, tau)
            + 4.0 * b_weak1_scalar(zm, delta1, delta2, tau)
            + b_weak1_scalar(zb, delta1, delta2, tau)
        )

    delta2s = delta2 * (1.0 - delta1)
    sigma_v = 1.0 / math.sqrt(2.0 * (1.0 - delta1))
    Z_base = 1.0 / (1.0 - delta1)
    max_steps = int(T_cap / dt)

    W_iH_all_z = np.zeros(n_z)
    W_e_all_z = np.zeros(n_z)
    W_iH_ex_share_z = np.zeros(n_z)
    W_iH_ex_cond_z = np.zeros(n_z)
    W_e_ex_cond_z = np.zeros(n_z)
    W_iH_1d_z = np.zeros(n_z)
    W_e_1d_z = np.zeros(n_z)

    W_an_all_z = np.zeros(n_z)
    W_an_ex_zf_z = np.zeros(n_z)
    W_an_ex_cond_z = np.zeros(n_z)
    W_an_ex_cond_niall_z = np.zeros(n_z)
    W_an_mixed_z = np.zeros(n_z)
    W_an_unex_z = np.zeros(n_z)

    var_an_all_z = np.zeros(n_z)
    var_an_ex_zf_z = np.zeros(n_z)
    var_an_ex_cond_z = np.zeros(n_z)
    var_an_ex_cond_niall_z = np.zeros(n_z)
    var_an_mixed_z = np.zeros(n_z)
    var_an_unex_z = np.zeros(n_z)

    f_unex0_z = np.zeros(n_z)
    f_ex12_z = np.zeros(n_z)
    f_mixed_z = np.zeros(n_z)
    mean_I0_ex_z = np.zeros(n_z)
    mean_I0_unex_z = np.zeros(n_z)
    mean_I1d_unex_z = np.zeros(n_z)
    mean_Be_unex_z = np.zeros(n_z)
    frac_I0_gt5_unex_z = np.zeros(n_z)

    rng_u = np.empty((n_z, n_samples_per_z, 4), dtype=np.float64)
    for iz in range(n_z):
        st = np.uint64(seed + 1000003 * (iz + 1))
        for j in range(n_samples_per_z):
            for c in range(4):
                st ^= st << np.uint64(13)
                st ^= st >> np.uint64(7)
                st ^= st << np.uint64(17)
                rng_u[iz, j, c] = (float(st % np.uint64(1000000000)) + 0.5) / 1000000000.0

    for iz in nb.prange(n_z):
        z0 = z_grid[iz]
        a1_0, _ = _a1_and_da1(z0, k_prof)
        ty_all = 0.0; sy_all = 0.0
        ty_ex_sum = 0.0; sy_ex_sum = 0.0; n_ex0 = 0
        ty_1d = 0.0; sy_1d = 0.0
        n_ex12 = 0; n_mixed = 0
        sum_I0_ex = 0.0; sum_I0_unex = 0.0; sum_I1d_unex = 0.0; sum_Be_unex = 0.0
        n_I0_gt5_unex = 0

        an_all = np.zeros(n_samples_per_z)
        an_ex_zf = np.zeros(n_samples_per_z)
        an_mixed = np.zeros(n_samples_per_z)
        an_unex = np.zeros(n_samples_per_z)

        for j in range(n_samples_per_z):
            u1 = max(1e-12, rng_u[iz, j, 0]); u2 = rng_u[iz, j, 1]
            u3 = max(1e-12, rng_u[iz, j, 2]); u4 = rng_u[iz, j, 3]
            r1 = math.sqrt(-2.0 * math.log(u1))
            r2 = math.sqrt(-2.0 * math.log(u3))
            vx0 = sigma_v * r1 * math.cos(2.0 * math.pi * u2)
            vy0 = delta2 + sigma_v * r1 * math.sin(2.0 * math.pi * u2)
            vz0 = sigma_v * r2 * math.cos(2.0 * math.pi * u4)
            th = math.pi * ((j + 0.5) / n_samples_per_z)
            cth = math.cos(th)

            # Fast 1D exact I_z for exact-1D background and unexited comparison
            vp2_0 = vy0*vy0 + vz0*vz0
            acc_I1d = 0.0
            ac0 = a_hat[iz]
            for jf in range(nz_fine):
                diff = vy0 + af[jf] - ac0
                rad = vp2_0 - diff * diff
                if rad > 1e-12:
                    wf = 0.5 * dzf if (jf == 0 or jf == nz_fine - 1) else dzf
                    acc_I1d += wf * math.sqrt(rad)
            I1d = acc_I1d * (2.0 / math.pi)
            w1d = math.exp(-delta1 * I1d)
            ty_1d += Z_base * w1d
            sy_1d += Z_base * vy0 * w1d

            B_lobe = math.sqrt(1.0 + bz * bz)
            vals_I = np.empty(3)
            ex_f = np.empty(3, dtype=np.int32)
            Be_f = np.empty(3)
            eps_list = np.array([0.0, +eps, -eps])
            for ie in range(3):
                ep = eps_list[ie]
                x = 0.0; z = z0; vx = vx0; vy = vy0; vz = vz0
                h = -dt; exited = 0
                for step in range(max_steps):
                    if abs(z) >= z_lobe:
                        exited = 1; break
                    bx1 = b_weak1_scalar(z, delta1, delta2, tau); bz1 = bz
                    if ep != 0.0:
                        a1, da1 = _a1_and_da1(z, k_prof); ph1 = kx*x + th
                        bx1 += ep * da1 * math.cos(ph1); bz1 += ep * kx * a1 * math.sin(ph1)
                    k1x=vx; k1z=vz; k1vx=vy*bz1; k1vy=vz*bx1-vx*bz1; k1vz=-vy*bx1
                    x2=x+0.5*h*k1x; z2=z+0.5*h*k1z; vx2=vx+0.5*h*k1vx; vy2=vy+0.5*h*k1vy; vz2=vz+0.5*h*k1vz
                    bx2 = b_weak1_scalar(z2, delta1, delta2, tau); bz2 = bz
                    if ep != 0.0:
                        a2, da2 = _a1_and_da1(z2, k_prof); ph2 = kx*x2 + th
                        bx2 += ep * da2 * math.cos(ph2); bz2 += ep * kx * a2 * math.sin(ph2)
                    k2x=vx2; k2z=vz2; k2vx=vy2*bz2; k2vy=vz2*bx2-vx2*bz2; k2vz=-vy2*bx2
                    x3=x+0.5*h*k2x; z3=z+0.5*h*k2z; vx3=vx+0.5*h*k2vx; vy3=vy+0.5*h*k2vy; vz3=vz+0.5*h*k2vz
                    bx3 = b_weak1_scalar(z3, delta1, delta2, tau); bz3 = bz
                    if ep != 0.0:
                        a3, da3 = _a1_and_da1(z3, k_prof); ph3 = kx*x3 + th
                        bx3 += ep * da3 * math.cos(ph3); bz3 += ep * kx * a3 * math.sin(ph3)
                    k3x=vx3; k3z=vz3; k3vx=vy3*bz3; k3vy=vz3*bx3-vx3*bz3; k3vz=-vy3*bx3
                    x4=x+h*k3x; z4=z+h*k3z; vx4=vx+h*k3vx; vy4=vy+h*k3vy; vz4=vz+h*k3vz
                    bx4 = b_weak1_scalar(z4, delta1, delta2, tau); bz4 = bz
                    if ep != 0.0:
                        a4, da4 = _a1_and_da1(z4, k_prof); ph4 = kx*x4 + th
                        bx4 += ep * da4 * math.cos(ph4); bz4 += ep * kx * a4 * math.sin(ph4)
                    k4x=vx4; k4z=vz4; k4vx=vy4*bz4; k4vy=vz4*bx4-vx4*bz4; k4vz=-vy4*bx4
                    c6 = h / 6.0
                    x += c6*(k1x+2*k2x+2*k3x+k4x); z += c6*(k1z+2*k2z+2*k3z+k4z)
                    vx += c6*(k1vx+2*k2vx+2*k3vx+k4vx); vy += c6*(k1vy+2*k2vy+2*k3vy+k4vy); vz += c6*(k1vz+2*k2vz+2*k3vz+k4vz)
                bxe = b_weak1_scalar(z, delta1, delta2, tau); bze = bz
                if ep != 0.0:
                    ae, dae = _a1_and_da1(z, k_prof); phe = kx*x + th
                    bxe += ep * dae * math.cos(phe); bze += ep * kx * ae * math.sin(phe)
                Be = math.sqrt(bxe*bxe + bze*bze)
                v2 = vx*vx + vy*vy + vz*vz
                vp = (vx*bxe + vz*bze) / max(Be, 1e-12)
                vals_I[ie] = max(0.0, v2 - vp*vp) * (B_lobe / max(Be, 1e-12))
                ex_f[ie] = exited
                Be_f[ie] = Be

            w0 = math.exp(-delta1 * vals_I[0])
            ty_all += Z_base * w0
            sy_all += Z_base * vy0 * w0
            if ex_f[0] == 1:
                ty_ex_sum += Z_base * w0
                sy_ex_sum += Z_base * vy0 * w0
                n_ex0 += 1
                sum_I0_ex += vals_I[0]
            else:
                sum_I0_unex += vals_I[0]
                sum_I1d_unex += I1d
                sum_Be_unex += Be_f[0]
                if vals_I[0] > 5.0:
                    n_I0_gt5_unex += 1

            if delta1 > 1e-12:
                df = (math.exp(-delta1 * vals_I[1]) - math.exp(-delta1 * vals_I[2])) / (2.0 * eps)
                contrib = 2.0 * Z_base * vy0 * cth * df
                an_all[j] = contrib
                if ex_f[1] == 1 and ex_f[2] == 1:
                    an_ex_zf[j] = contrib
                    n_ex12 += 1
                elif ex_f[1] == 0 and ex_f[2] == 0:
                    an_unex[j] = contrib
                else:
                    an_mixed[j] = contrib
                    n_mixed += 1

        N = float(n_samples_per_z)
        ty_all /= N; sy_all /= N
        ty_1d /= N; sy_1d /= N
        ty_ex_cond = ty_ex_sum / max(1, n_ex0)
        sy_ex_cond = sy_ex_sum / max(1, n_ex0)
        sy_ex_share = sy_ex_sum / N

        ph_all = math.log(max(ty_all, 1e-30)) / (1.0 / tau + 1.0 - delta1)
        ni_all = math.exp(delta2*delta2*(1.0 - delta1)*delta1) * math.exp(-2.0*delta2s*a_hat[iz] - (1.0 - delta1)*ph_all)
        ne_all = math.exp(-2.0*delta2s*a_hat[iz] + ph_all / tau)

        ph_ex = math.log(max(ty_ex_cond, 1e-30)) / (1.0 / tau + 1.0 - delta1)
        ni_ex = math.exp(delta2*delta2*(1.0 - delta1)*delta1) * math.exp(-2.0*delta2s*a_hat[iz] - (1.0 - delta1)*ph_ex)
        ne_ex = math.exp(-2.0*delta2s*a_hat[iz] + ph_ex / tau)

        ph_1d = math.log(max(ty_1d, 1e-30)) / (1.0 / tau + 1.0 - delta1)
        ni_1d = math.exp(delta2*delta2*(1.0 - delta1)*delta1) * math.exp(-2.0*delta2s*a_hat[iz] - (1.0 - delta1)*ph_1d)
        ne_1d = math.exp(-2.0*delta2s*a_hat[iz] + ph_1d / tau)

        W_iH_all_z[iz] = -(2.0 * delta2s / (1.0 + tau)) * ni_all * sy_all * a1_0 * a1_0
        W_e_all_z[iz] = -(2.0 * delta2s * delta2s * (tau / (1.0 + tau))) * ne_all * a1_0 * a1_0
        W_iH_ex_share_z[iz] = -(2.0 * delta2s / (1.0 + tau)) * ni_all * sy_ex_share * a1_0 * a1_0
        W_iH_ex_cond_z[iz] = -(2.0 * delta2s / (1.0 + tau)) * ni_ex * sy_ex_cond * a1_0 * a1_0
        W_e_ex_cond_z[iz] = -(2.0 * delta2s * delta2s * (tau / (1.0 + tau))) * ne_ex * a1_0 * a1_0
        W_iH_1d_z[iz] = -(2.0 * delta2s / (1.0 + tau)) * ni_1d * sy_1d * a1_0 * a1_0
        W_e_1d_z[iz] = -(2.0 * delta2s * delta2s * (tau / (1.0 + tau))) * ne_1d * a1_0 * a1_0

        fac_all = (ni_all / (1.0 + tau)) * a1_0
        fac_ex = (ni_ex / (1.0 + tau)) * a1_0

        W_an_all_z[iz] = fac_all * np.mean(an_all)
        W_an_ex_zf_z[iz] = fac_all * np.mean(an_ex_zf)
        W_an_mixed_z[iz] = fac_all * np.mean(an_mixed)
        W_an_unex_z[iz] = fac_all * np.mean(an_unex)

        var_an_all_z[iz] = (fac_all * fac_all) * np.var(an_all) / N
        var_an_ex_zf_z[iz] = (fac_all * fac_all) * np.var(an_ex_zf) / N
        var_an_mixed_z[iz] = (fac_all * fac_all) * np.var(an_mixed) / N
        var_an_unex_z[iz] = (fac_all * fac_all) * np.var(an_unex) / N

        if n_ex12 > 1:
            sum_ex = np.sum(an_ex_zf)
            m_ex_cond = sum_ex / n_ex12
            sum_sq = np.sum(an_ex_zf * an_ex_zf)
            var_ex_cond = max(0.0, (sum_sq - n_ex12 * m_ex_cond * m_ex_cond) / (n_ex12 * (n_ex12 - 1)))
            W_an_ex_cond_z[iz] = fac_ex * m_ex_cond
            W_an_ex_cond_niall_z[iz] = fac_all * m_ex_cond
            var_an_ex_cond_z[iz] = (fac_ex * fac_ex) * var_ex_cond
            var_an_ex_cond_niall_z[iz] = (fac_all * fac_all) * var_ex_cond

        f_unex0_z[iz] = float(n_samples_per_z - n_ex0) / N
        f_ex12_z[iz] = float(n_ex12) / N
        f_mixed_z[iz] = float(n_mixed) / N
        mean_I0_ex_z[iz] = sum_I0_ex / max(1, n_ex0)
        mean_I0_unex_z[iz] = sum_I0_unex / max(1, n_samples_per_z - n_ex0)
        mean_I1d_unex_z[iz] = sum_I1d_unex / max(1, n_samples_per_z - n_ex0)
        mean_Be_unex_z[iz] = sum_Be_unex / max(1, n_samples_per_z - n_ex0)
        frac_I0_gt5_unex_z[iz] = float(n_I0_gt5_unex) / max(1, n_samples_per_z - n_ex0)

    def integ(arr):
        s = 0.0
        for iz in range(n_z):
            wz = 0.5 * dz if (iz == 0 or iz == n_z - 1) else dz
            s += 2.0 * wz * arr[iz]
        return s

    def integ_se(var_arr):
        s = 0.0
        for iz in range(n_z):
            wz = 0.5 * dz if (iz == 0 or iz == n_z - 1) else dz
            s += (2.0 * wz) ** 2 * var_arr[iz]
        return math.sqrt(s)

    return (
        integ(W_iH_all_z), integ(W_e_all_z),
        integ(W_iH_ex_share_z),
        integ(W_iH_ex_cond_z), integ(W_e_ex_cond_z),
        integ(W_iH_1d_z), integ(W_e_1d_z),
        integ(W_an_all_z), integ_se(var_an_all_z),
        integ(W_an_ex_zf_z), integ_se(var_an_ex_zf_z),
        integ(W_an_ex_cond_z), integ_se(var_an_ex_cond_z),
        integ(W_an_ex_cond_niall_z), integ_se(var_an_ex_cond_niall_z),
        integ(W_an_mixed_z), integ_se(var_an_mixed_z),
        integ(W_an_unex_z), integ_se(var_an_unex_z),
        float(np.mean(f_unex0_z)), float(np.mean(f_ex12_z)), float(np.mean(f_mixed_z)),
        float(np.mean(mean_I0_ex_z)), float(np.mean(mean_I0_unex_z)),
        float(np.mean(mean_I1d_unex_z)), float(np.mean(mean_Be_unex_z)),
        float(np.mean(frac_I0_gt5_unex_z))
    )


def _invert_gamma_kin(neg_lam, kx_eff, L_eff_rho, kappa_i, tau, D_fit):
    if neg_lam <= 0.0:
        return 0.0
    scale_a0 = (1.1 / (1.0 + tau)) * (D_fit["kx_ref"] / max(kx_eff, 1e-4)) * math.sqrt(D_fit["Leff_ref"] / max(L_eff_rho, 0.3))
    a0 = D_fit["a0_ref"] * scale_a0
    gsat = D_fit["gsat_ref"] * (kx_eff / D_fit["kx_ref"])
    bz_fac = 1.0 / (1.0 + (kappa_i / D_fit["kD"]) ** D_fit["qD"])
    def eq(g):
        return a0 * bz_fac * (g / (1.0 + g / gsat)) + (g * g) / (1.0 + tau) - neg_lam
    try:
        return float(brentq(eq, 0.0, 2.0, xtol=1e-7))
    except Exception:
        return float(math.sqrt(max(0.0, neg_lam * (1.0 + tau))))


def _find_fcons_crit(mats):
    lam0 = eval_from_matrices(mats, f_cons=0.0)["lam_min"]
    lam1 = eval_from_matrices(mats, f_cons=1.0)["lam_min"]
    if lam0 >= 0.0:
        return 0.0
    if lam1 <= 0.0:
        return 1.0
    return float(brentq(lambda fc: eval_from_matrices(mats, f_cons=fc)["lam_min"], 0.0, 1.0, xtol=1e-4))


def _format_partB_row(bz, kap, eps, T_cap, kx, delta1, fc_sc, W_M1_free, W_dJdA_0, bl_res):
    (WiH_all, We_all, WiH_ex_sh, WiH_ex_c, We_ex_c, WiH_1d, We_1d,
     Wan_all, se_all, Wan_ex_zf, se_ex_zf, Wan_ex_c, se_ex_c,
     Wan_ex_c_niall, se_ex_c_niall, Wan_mix, se_mix, Wan_unex, se_unex,
     f_un0, f_ex12, f_mix, I0_ex, I0_un, I1d_un, Be_un, f_gt5) = bl_res
    W_m2 = fc_sc * W_M1_free + (1.0 - fc_sc) * W_dJdA_0
    bg_all = WiH_all + We_all
    bg_1d = WiH_1d + We_1d
    bg_ex_c = WiH_ex_c + We_ex_c
    W_tot_all = bg_all + Wan_all
    W_tot_ex_zf = bg_all + Wan_ex_zf
    W_tot_ex_sh = WiH_ex_sh + We_all + Wan_ex_zf
    W_tot_ex_c = bg_ex_c + Wan_ex_c
    W_tot_ex_rescaled = bg_all + Wan_ex_c_niall
    return {
        "delta1": delta1, "bz": bz, "kappa_i": float(kap), "kx": kx, "eps": eps, "T_cap": T_cap,
        "W_iH_plus_e": float(bg_all), "W_iH_all": float(WiH_all), "W_e_all": float(We_all),
        "W_iH_plus_e_1d": float(bg_1d),
        "W_iH_ex_share": float(WiH_ex_sh),
        "W_iH_plus_e_ex_cond": float(bg_ex_c),
        "W_an_all": float(Wan_all), "se_all": float(se_all),
        "W_an_exited": float(Wan_ex_zf), "se_exited": float(se_ex_zf),
        "W_an_mixed": float(Wan_mix), "se_mixed": float(se_mix),
        "W_an_unexited": float(Wan_unex), "se_unexited": float(se_unex),
        "W_an_ex_cond": float(Wan_ex_c), "se_ex_cond": float(se_ex_c),
        "W_an_ex_cond_niall": float(Wan_ex_c_niall), "se_ex_cond_niall": float(se_ex_c_niall),
        "W_free_all": float(W_tot_all),
        "W_free_exited": float(W_tot_ex_zf),
        "W_free_ex_share": float(W_tot_ex_sh),
        "W_free_ex_cond": float(W_tot_ex_c),
        "W_free_ex_rescaled_an": float(W_tot_ex_rescaled),
        "W_free_M1": float(W_M1_free), "W_free_M2": float(W_m2), "W_free_dJdA": float(W_dJdA_0),
        "W_an_M1_ref": float(W_M1_free - bg_1d),
        "W_an_M2_ref": float(W_m2 - bg_1d),
        "W_an_dJdA_ref": float(W_dJdA_0 - bg_1d),
        "f_cons_M2": float(fc_sc),
        "f_unexited": float(f_un0), "f_both_exited": float(f_ex12),
        "f_mixed_exit": float(f_mix), "f_both_unexited": float(max(0.0, 1.0 - f_ex12 - f_mix)),
        "mean_I0_exited": float(I0_ex), "mean_I0_unexited": float(I0_un),
        "mean_I1d_unexited": float(I1d_un), "mean_Be_unexited": float(Be_un),
        "frac_I0_gt5_unexited": float(f_gt5),
    }


def _eval_scanA_grid(grid_name, delta2, tau, f_cons_fn, cases):
    L0 = 1.0 / delta2
    L_box_A = 24.0 * L0; zh_A = 13.0 * L0; ell_A = 3.5 * L0; bz0_A = 0.05
    fc_grid_A = [0.0, 0.25, 0.50, 0.75, 1.0]
    g = GRIDS_2D[grid_name]
    rows = []
    for d1, ah in cases:
        mats = assemble_2d_matrices(delta1=d1, delta2=delta2, tau=tau, bz0=bz0_A, alpha_h=ah,
                                    L_zeta=L_box_A, zeta_h=zh_A, ell_h=ell_A, **g)
        kap_eff, Leff_loc, _ = kappa_eff_at_Cd_peak(mats)
        fc_m2 = f_cons_fn(kap_eff)
        fc_crit = _find_fcons_crit(mats)
        lams = {f"{fc_v:.2f}": float(eval_from_matrices(mats, f_cons=fc_v)["lam_min"]) for fc_v in fc_grid_A}
        r_m2 = eval_from_matrices(mats, f_cons=fc_m2)
        rows.append({
            "delta1": d1, "alpha": ah, "kappa_eff": float(kap_eff),
            "f_cons_M2": float(fc_m2), "f_cons_crit": float(fc_crit),
            "lam_M2": float(r_m2["lam_min"]), "lam_by_fcons": lams,
        })
        print(f"  [{grid_name}] ScanA d1={d1:.2f} alpha={ah:.1f}: fc_M2={fc_m2:.3f}, fc_crit={fc_crit:.4f} | lam(M2)={r_m2['lam_min']:+.5f}, lam(1)={lams['1.00']:+.5f}", flush=True)
    return rows


def _eval_tail_grid(grid_name, f_cons_fn, D_fit, cases):
    fc_grid_T = [0.0, 0.25, 0.40, 0.65, 0.75, 0.85, 1.0]
    g = GRIDS_2D[grid_name]
    rows = []
    for d1, X_RE in cases:
        pr = empirical_magnetotail_profile(X_RE, model="A", growth_phase=True)
        pr_m = empirical_magnetotail_profile(X_RE + 0.5, model="A", growth_phase=True)
        pr_p = empirical_magnetotail_profile(X_RE - 0.5, model="A", growth_phase=True)
        beta_dip = math.log(pr_m["Bz_nT"] / pr_p["Bz_nT"]) * pr["rho_i0_RE"]
        L_H_RE = 0.13 * (abs(X_RE) / 20.0) ** 0.5
        d2_loc = min(0.38, pr["rho_i0_RE"] / L_H_RE)
        L0_loc = 1.0 / d2_loc
        bz0 = pr["bz_ratio"]; tau_x = pr["tau"]
        L_box_RE = min(10.0, max(5.0, abs(X_RE) - 7.0))
        L_box = min(L_box_RE / pr["rho_i0_RE"], 24.0 * L0_loc)
        ell_h = min(2.0 / pr["rho_i0_RE"], 0.22 * L_box); zh = 0.52 * L_box
        mt = assemble_2d_matrices(delta1=d1, delta2=d2_loc, tau=tau_x, bz0=bz0, alpha_h=2.5,
                                  L_zeta=L_box, zeta_h=zh, ell_h=ell_h, beta_dip=beta_dip, **g)
        kp_r, Le_r, _ = kappa_eff_at_Cd_peak(mt)
        fc_m2 = f_cons_fn(kp_r)
        fc_crit = _find_fcons_crit(mt)
        sweep = {}
        for fc_v in fc_grid_T + [fc_m2]:
            ev = eval_from_matrices(mt, f_cons=fc_v)
            eg = reconstruct_2d_eigenmode(ev, g["Nx"], g["Nz"])
            gv = _invert_gamma_kin(-ev["lam_min"], eg["kx_eff"], Le_r, kp_r, tau_x, D_fit)
            tv = 1.0 / (gv * pr["Omega_i0"]) if gv > 1e-7 else None
            if fc_v == fc_m2:
                sweep["M2"] = {"f_cons": float(fc_m2), "lam": float(ev["lam_min"]), "gamma": float(gv), "tau_s": tv}
            else:
                sweep[f"{fc_v:.2f}"] = {"f_cons": float(fc_v), "lam": float(ev["lam_min"]), "gamma": float(gv), "tau_s": tv}
        rows.append({
            "X_RE": X_RE, "delta1": d1, "kappa_eff": float(kp_r),
            "f_cons_M2": float(fc_m2), "f_cons_crit": float(fc_crit),
            "sweep": sweep,
        })
        tms = f"{sweep['M2']['tau_s']:.0f}s" if sweep['M2']['tau_s'] else "inf"
        t75 = f"{sweep['0.75']['tau_s']:.0f}s" if sweep['0.75']['tau_s'] else "inf"
        print(f"  [{grid_name}] X={X_RE:5.1f} d1={d1:.2f}: fc_M2={fc_m2:.3f}, fc_crit={fc_crit:.4f} | tau(M2)={tms}, tau(0.75)={t75}", flush=True)
    return rows


def run_all_tests(parts=("A", "B", "C", "D")):
    t0 = time.time()
    with open(os.path.join(HERE, "results_pc006656.json")) as f:
        res_main = json.load(f)
    calib = res_main["part4_finite_bz_orbits"]
    k_sc = np.array(calib["k_sc"]); f_sc = np.array(calib["f_sc"])
    D_fit = calib["D_fit"]
    f_cons_fn = lambda kap: float(np.interp(kap, k_sc, f_sc))

    out_path = os.path.join(HERE, "results_vlasov_closure_test.json")
    out = {}
    if os.path.isfile(out_path) and set(parts) != {"A", "B", "C", "D"}:
        with open(out_path) as f:
            out = json.load(f)

    delta1 = 0.15; delta2 = 0.20; tau = 0.10; k_prof = 0.20; kx = 0.08
    jy0_15 = b_weak1_scalar(1e-3, delta1, delta2, tau) / 1e-3

    # Reference 1D (bz=0) on exact trial mode a1(z) = sech(0.2*z)
    gl_x, gl_w = np.polynomial.legendre.leggauss(32)
    xi = np.linspace(-25.0, 25.0, 120); dxi = xi[1] - xi[0]
    w_xi = np.full(len(xi), dxi); w_xi[0] *= 0.5; w_xi[-1] *= 0.5
    wy0 = np.linspace(-4.0, 4.0, 20); wz0 = np.linspace(-4.0, 4.0, 20)
    Nz = 12; alpha_z = delta2
    Psi = np.array([hermite_even_eval(Nz, alpha_z, x) for x in xi]).T
    a1_vec = 1.0 / np.cosh(k_prof * xi)
    c_trial = Psi @ (w_xi * a1_vec)

    def ref_1d(d1_val):
        _, _, _, K_adi_0, W_res_0 = compute_local_aniso_slice(xi, wy0, wz0, d1_val, delta2, tau, 1.0, alpha_z, Nz, gl_x, gl_w, Nt=160)
        W_adi_0 = -float(np.sum(w_xi * K_adi_0 * a1_vec**2))
        W_res_0_val = float(c_trial @ (W_res_0 @ c_trial))
        W_m1 = W_adi_0 + W_res_0_val
        bx_l = np.array([b_weak1_scalar(x, d1_val, delta2, tau) for x in xi])
        jy_l = np.gradient(bx_l, xi); djy_l = np.gradient(jy_l, xi)
        mask = np.abs(bx_l) > 5e-3
        dJdA_l = np.interp(xi, xi[mask], -djy_l[mask] / bx_l[mask])
        W_dj = -float(np.sum(w_xi * dJdA_l * a1_vec**2))
        jy0 = b_weak1_scalar(1e-3, d1_val, delta2, tau) / 1e-3
        return W_adi_0, W_res_0_val, W_m1, W_dj, jy0

    W_adi_0, W_res_0_val, W_M1_free, W_dJdA_0, _ = ref_1d(delta1)
    W_B_0 = float(np.sum(w_xi * ((np.gradient(a1_vec, xi))**2 + kx**2 * a1_vec**2)))
    out["reference_1d_trial"] = {
        "delta1": delta1, "delta2": delta2, "tau": tau, "kx": kx, "k_prof": k_prof,
        "W_B": W_B_0, "W_adi_1d": W_adi_0, "W_res_ia_1d": W_res_0_val,
        "W_M1_free": W_M1_free, "W_dJdA_free": W_dJdA_0,
    }
    print(f"Reference 1D (d1={delta1}, d2={delta2}, kx={kx}): W_M1_free={W_M1_free:+.5f}, W_dJdA={W_dJdA_0:+.5f}, W_res_1d={W_res_0_val:+.5f}", flush=True)

    # PART A: Resolved Method-of-Characteristics W_res_ia^orb(bz, kx, gamma)
    if "A" in parts:
        print("\n=== PART A: RESOLVED METHOD-OF-CHARACTERISTICS W_res_ia^orb(bz, kx, gamma) ===", flush=True)
        partA_rows = []
        for gamma in [0.005, 0.015]:
            w0 = direct_W_res_ia_bz0_exact_vx(delta1, delta2, tau, kx, gamma, k_prof,
                                              n_z=21, n_vy=13, n_vz=11, T_max=200.0, dt=0.10)
            for bz in [0.0, 0.02, 0.04, 0.06, 0.08, 0.12, 0.16, 0.25]:
                kap = bz / math.sqrt(jy0_15)
                if abs(bz) < 1e-12:
                    w_val = w0
                else:
                    w_val = direct_W_res_ia_finite_bz(delta1, delta2, tau, bz, kx, gamma, k_prof,
                                                      n_z=21, n_vx=21, n_vy=13, n_vz=11, T_max=80.0, dt=0.10)
                fc_sc = f_cons_fn(kap)
                partA_rows.append({
                    "gamma": gamma, "bz": bz, "kappa_i": float(kap), "kx": kx,
                    "W_res_orb": float(w_val), "ratio_to_bz0": float(w_val / w0),
                    "f_cons_model2": float(fc_sc),
                })
                print(f"  g={gamma:.3f} bz={bz:.3f} (kap={kap:.3f}): W_res_orb={w_val:+.5f} (ratio={w_val/w0:+.4f}) vs f_cons_M2={fc_sc:.4f}", flush=True)

        # Resolved kx sensitivity at bz=0.08, gamma=0.005 (exact-vx bz=0 reference + n_vx=31 at T=80 & n_vx=21 at T=160)
        partA_kx = []
        for kx_t in [0.04, 0.08, 0.12]:
            w0_T80 = direct_W_res_ia_bz0_exact_vx(delta1, delta2, tau, kx_t, 0.005, k_prof, n_z=21, n_vy=13, n_vz=11, T_max=80.0, dt=0.10)
            w0_T200 = direct_W_res_ia_bz0_exact_vx(delta1, delta2, tau, kx_t, 0.005, k_prof, n_z=21, n_vy=13, n_vz=11, T_max=200.0, dt=0.10)
            wb_31_80 = direct_W_res_ia_finite_bz(delta1, delta2, tau, 0.08, kx_t, 0.005, k_prof, n_z=21, n_vx=31, n_vy=13, n_vz=11, T_max=80.0, dt=0.10)
            wb_21_160 = direct_W_res_ia_finite_bz(delta1, delta2, tau, 0.08, kx_t, 0.005, k_prof, n_z=21, n_vx=21, n_vy=13, n_vz=11, T_max=160.0, dt=0.10)
            partA_kx.append({
                "kx": kx_t,
                "W_res_bz0_exact_T80": float(w0_T80),
                "W_res_bz0_exact_T200": float(w0_T200),
                "W_res_bz008_nvx31_T80": float(wb_31_80),
                "ratio_nvx31_T80": float(wb_31_80 / w0_T80),
                "W_res_bz008_nvx21_T160": float(wb_21_160),
                "ratio_nvx21_T160": float(wb_21_160 / w0_T200),
            })
            print(f"  kx={kx_t:.2f}: W(0,T80)={w0_T80:+.5f}, W(0,T200)={w0_T200:+.5f} | W(0.08,n31,T80)={wb_31_80:+.5f} (r={wb_31_80/w0_T80:+.4f}) | W(0.08,n21,T160)={wb_21_160:+.5f} (r={wb_21_160/w0_T200:+.4f})", flush=True)

        w_coarse = direct_W_res_ia_finite_bz(delta1, delta2, tau, 0.08, 0.08, 0.005, k_prof, n_z=15, n_vx=15, n_vy=11, n_vz=9, T_max=60.0, dt=0.12)
        w_prod = [r["W_res_orb"] for r in partA_rows if r["gamma"] == 0.005 and abs(r["bz"] - 0.08) < 1e-6][0]
        w_fine = [r["W_res_bz008_nvx31_T80"] for r in partA_kx if abs(r["kx"] - 0.08) < 1e-6][0]
        out["partA_moc_W_res"] = {
            "bz0_method": "exact_analytic_Gaussian_vx_integral",
            "finite_bz_grid": {"n_z": 21, "n_vx": 21, "n_vy": 13, "n_vz": 11, "T_max": 80.0, "dt": 0.10},
            "rows": partA_rows, "kx_sensitivity": partA_kx,
            "resolution_check_bz008_g0005": {"coarse_nz15_nvx15_T60": float(w_coarse), "production_nz21_nvx21_T80": float(w_prod), "fine_nvx31_T80": float(w_fine)},
        }

    # PART B: Backward-Liouville Static Perturbed-Vlasov Test with Full Population Decomposition
    if "B" in parts:
        print("\n=== PART B: BACKWARD-LIOUVILLE STATIC PERTURBED-VLASOV TEST (FULL DECOMPOSITION) ===", flush=True)
        bl0 = backward_liouville_static_vlasov(
            0.0, delta2, tau, 0.15, kx, k_prof, eps=0.05, n_z=15, n_samples_per_z=1500, dt=0.07, T_cap=280.0, seed=101
        )
        print(f"  Null check (d1=0, bz=0.15): W_iH+e={bl0[0]+bl0[1]:+.5f} (exact Harris -0.5333), W_an={bl0[7]:+.5f}", flush=True)
        partB_rows = []
        for bz in [0.06, 0.10, 0.15, 0.25]:
            kap = bz / math.sqrt(jy0_15)
            fc_sc = f_cons_fn(kap)
            eps_list = [0.03, 0.06] if abs(bz - 0.15) < 1e-6 else [0.05]
            for eps in eps_list:
                bl = backward_liouville_static_vlasov(
                    delta1, delta2, tau, bz, kx, k_prof, eps=eps, n_z=15, n_samples_per_z=2000, dt=0.07, T_cap=280.0, seed=42
                )
                row = _format_partB_row(bz, kap, eps, 280.0, kx, delta1, fc_sc, W_M1_free, W_dJdA_0, bl)
                partB_rows.append(row)
                print(f"  bz={bz:.2f} eps={eps:.2f}: bg_all={row['W_iH_plus_e']:+.4f} (1D={row['W_iH_plus_e_1d']:+.4f}), "
                      f"an(ex_zf={row['W_an_exited']:+.4f}+/-{row['se_exited']:.4f}, mix={row['W_an_mixed']:+.4f}, unex={row['W_an_unexited']:+.4f}, ex_c={row['W_an_ex_cond_niall']:+.4f}), "
                      f"W_free(ex_zf={row['W_free_exited']:+.4f}, ex_c={row['W_free_ex_cond']:+.4f}, all={row['W_free_all']:+.4f})", flush=True)

        # Extra checks: T_cap=560, d1=0.10, kx=0.04
        extra_checks = []
        ref_cache = {0.15: (W_M1_free, W_dJdA_0, jy0_15)}
        for label, d1_v, bz_v, kx_v, eps_v, tcap_v in [
            ("T_cap_560_d1_0.15_kx_0.08", 0.15, 0.15, 0.08, 0.06, 560.0),
            ("d1_0.10_bz_0.15_kx_0.08",   0.10, 0.15, 0.08, 0.05, 280.0),
            ("d1_0.15_bz_0.15_kx_0.04",   0.15, 0.15, 0.04, 0.05, 280.0),
        ]:
            if d1_v not in ref_cache:
                _, _, wm1, wdj, jyv = ref_1d(d1_v)
                ref_cache[d1_v] = (wm1, wdj, jyv)
            wm1, wdj, jyv = ref_cache[d1_v]
            kap = bz_v / math.sqrt(jyv)
            fc_m2 = f_cons_fn(kap)
            bl = backward_liouville_static_vlasov(
                d1_v, delta2, tau, bz_v, kx_v, k_prof, eps=eps_v, n_z=15, n_samples_per_z=2000, dt=0.07, T_cap=tcap_v, seed=42
            )
            row = _format_partB_row(bz_v, kap, eps_v, tcap_v, kx_v, d1_v, fc_m2, wm1, wdj, bl)
            row["label"] = label
            extra_checks.append(row)
            print(f"  [{label}] bg_all={row['W_iH_plus_e']:+.4f}, an(ex_zf={row['W_an_exited']:+.4f}+/-{row['se_exited']:.4f}, mix={row['W_an_mixed']:+.4f}+/-{row['se_mixed']:.4f}, unex={row['W_an_unexited']:+.4f}), W_free(ex_zf={row['W_free_exited']:+.4f}, ex_c={row['W_free_ex_cond']:+.4f}, all={row['W_free_all']:+.4f})", flush=True)

        out["partB_backward_liouville"] = {
            "null_check_d1_0": {"W_iH_plus_e": float(bl0[0] + bl0[1]), "W_an": float(bl0[7]), "exact_harris": -8.0/3.0*delta2},
            "rows": partB_rows,
            "extra_checks": extra_checks,
        }

    # PART C: Closure-Sensitivity Sweep across scan, L3, and L4 spot checks
    if "C" in parts:
        print("\n=== PART C: CLOSURE-SENSITIVITY SWEEP (scan, L3, AND L4 SPOT CHECKS) ===", flush=True)
        scanA_cases = [(0.05, 0.0), (0.10, 0.0), (0.10, 2.0), (0.10, 3.0), (0.15, 3.0), (0.20, 3.0), (0.30, 3.0)]
        scanA_L4_cases = [(0.10, 3.0), (0.30, 3.0)]
        tail_cases = [(d1, X_RE) for d1 in [0.10, 0.15] for X_RE in [-15.0, -20.0, -25.0, -30.0]]
        tail_L4_cases = [(0.10, -15.0), (0.10, -30.0), (0.15, -15.0), (0.15, -30.0)]

        scanA_scan = _eval_scanA_grid("scan", delta2, tau, f_cons_fn, scanA_cases)
        scanA_L3 = _eval_scanA_grid("L3", delta2, tau, f_cons_fn, scanA_cases)
        scanA_L4 = _eval_scanA_grid("L4", delta2, tau, f_cons_fn, scanA_L4_cases)
        tail_scan = _eval_tail_grid("scan", f_cons_fn, D_fit, tail_cases)
        tail_L3 = _eval_tail_grid("L3", f_cons_fn, D_fit, tail_cases)
        tail_L4 = _eval_tail_grid("L4", f_cons_fn, D_fit, tail_L4_cases)

        out["partC_closure_sensitivity"] = {
            "grids": GRIDS_2D,
            "scanA": scanA_scan,
            "scanA_L3": scanA_L3,
            "scanA_L4_spot": scanA_L4,
            "part7B_thin_tail": tail_scan,
            "part7B_thin_tail_L3": tail_L3,
            "part7B_thin_tail_L4_spot": tail_L4,
        }

    # PART D: Benchmark 4 (Pritchett+1991) trial-profile & tau diagnostic
    if "D" in parts:
        print("\n=== PART D: BENCHMARK 4 (PRITCHETT+1991) TRIAL-PROFILE & TAU DIAGNOSTIC ===", flush=True)
        g_p = np.array([0.05, 0.10, 0.125, 0.15, 0.18, 0.22, 0.28])
        z_g = np.linspace(-10.0, 10.0, 400)
        b4_rows = []
        for tau_p in [0.1, 0.2, 1.0]:
            D_p = finite_bz_ion_dissipation(0.0, 1.0, tau_p, 0.0, 0.5, g_p, n_z=25, n_vx=9, n_vy=11, n_vz=9, T_max=30.0, dt=0.05)
            a1 = 1.0 / np.cosh(0.7 * z_g)
            da1 = np.gradient(a1, z_g)
            W_free_p = float(np.trapezoid(da1**2 + 0.5**2 * a1**2 - 2.0 / np.cosh(z_g)**2 * a1**2, z_g) / np.trapezoid(a1**2, z_g))
            g_root = float(np.interp(-W_free_p, D_p, g_p))
            b4_rows.append({"tau": tau_p, "k_prof": 0.7, "W_free": W_free_p, "gamma_ion_tearing": g_root})
            print(f"  Pritchett+1991 (d2=1, kxL=0.5, tau={tau_p:.1f}): W_free={W_free_p:+.4f}, gamma/Omega_i0={g_root:.4f}", flush=True)
        out["partD_benchmark4_diagnostic"] = b4_rows

    out["elapsed_s"] = time.time() - t0
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSAVED {out_path} in {out['elapsed_s']:.1f}s", flush=True)


if __name__ == "__main__":
    parts_arg = ("A", "B", "C", "D")
    for a in sys.argv[1:]:
        if a.startswith("--parts="):
            parts_arg = tuple(p.strip().upper() for p in a.split("=", 1)[1].split(",") if p.strip())
    run_all_tests(parts=parts_arg)
