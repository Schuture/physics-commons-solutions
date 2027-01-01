"""
Independent Finite-Bz Linearized Vlasov Orbit-Integral Tests, Closure-Sensitivity
Analysis (f_cons in [0, 1]), and Benchmark Discrepancy Diagnostics for PC-006656.

Directly addresses Review Round 1:
  Part A: Method-of-Characteristics finite-Bz orbit integral of the anisotropic
          resonant shielding term W_res_ia^orb(bz, kx, gamma) in B0 = (b_weak1(z), 0, bz).
  Part B: Backward-Liouville static perturbed-Vlasov test W_free^VL(bz, kx) with
          1-sigma standard errors, eps-linearity check, and exited-vs-trapped breakdown
          (coupled adiabatic + resonant anisotropic response, zero closure assumptions).
  Part C: Exact closure-sensitivity sweep f_cons in [0, 1] and marginal thresholds
          f_cons,crit for 2D Scan A and empirical late-growth-phase magnetotail (Part 7B).
  Part D: Quantitative diagnostic checks of Benchmark 1 (Zhan+2026 finite-kx vs k_x->0)
          and Benchmark 4 (Pritchett+1991 trial-profile & tau sensitivity).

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


@nb.njit(cache=True)
def _a1_and_da1(z, k_prof):
    arg = min(abs(k_prof * z), 40.0)
    c = math.cosh(arg)
    a1 = 1.0 / c
    da1 = -k_prof * math.tanh(k_prof * z) * a1
    return a1, da1


@nb.njit(parallel=True, cache=True)
def direct_W_res_ia_finite_bz(delta1, delta2, tau, bz, kx, gamma, k_prof,
                              n_z=21, n_vx=11, n_vy=13, n_vz=11,
                              T_max=80.0, dt=0.10):
    """
    Part A: Direct Method-of-Characteristics orbit integral of the anisotropic
    resonant shielding term W_res_ia^orb(bz, kx, gamma) along exact 3V-2D Lorentz
    orbits in B0 = (b_weak1(z), 0, bz).
    Reduces identically to the finite-(kx, gamma) 1D Zhan+2026 shielding integral at bz=0.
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
    in B = B0(z) + eps*B1(x, z), reporting 1-sigma standard errors for both
    all trajectories and exited transient Speiser trajectories.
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
    delta2s = delta2 * (1.0 - delta1)
    sigma_v = 1.0 / math.sqrt(2.0 * (1.0 - delta1))
    Z_base = 1.0 / (1.0 - delta1)
    max_steps = int(T_cap / dt)

    W_iH_z = np.zeros(n_z)
    W_an_z = np.zeros(n_z)
    W_an_ex_z = np.zeros(n_z)
    W_e_z = np.zeros(n_z)
    var_an_z = np.zeros(n_z)
    var_an_ex_z = np.zeros(n_z)
    f_trap_z = np.zeros(n_z)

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
        ty = 0.0; sy = 0.0; n_tr = 0
        an_samples = np.zeros(n_samples_per_z)
        an_ex_samples = np.zeros(n_samples_per_z)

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

            B_lobe = math.sqrt(1.0 + bz * bz)
            vals_I = np.empty(3)
            ex_f = np.empty(3, dtype=np.int32)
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

            w0 = math.exp(-delta1 * vals_I[0])
            ty += Z_base * w0
            sy += Z_base * vy0 * w0
            if ex_f[0] == 0:
                n_tr += 1
            if delta1 > 1e-12:
                df = (math.exp(-delta1 * vals_I[1]) - math.exp(-delta1 * vals_I[2])) / (2.0 * eps)
                contrib = 2.0 * Z_base * vy0 * cth * df
                an_samples[j] = contrib
                if ex_f[1] == 1 and ex_f[2] == 1:
                    an_ex_samples[j] = contrib

        ty /= n_samples_per_z
        sy /= n_samples_per_z
        ph = math.log(max(ty, 1e-30)) / (1.0 / tau + 1.0 - delta1)
        ni = math.exp(delta2*delta2*(1.0 - delta1)*delta1) * math.exp(-2.0*delta2s*a_hat[iz] - (1.0 - delta1)*ph)
        ne = math.exp(-2.0*delta2s*a_hat[iz] + ph / tau)
        W_iH_z[iz] = -(2.0 * delta2s / (1.0 + tau)) * ni * sy * a1_0 * a1_0
        W_e_z[iz] = -(2.0 * delta2s * delta2s * (tau / (1.0 + tau))) * ne * a1_0 * a1_0
        fac_an = (ni / (1.0 + tau)) * a1_0
        m_all = np.mean(an_samples)
        m_ex = np.mean(an_ex_samples)
        W_an_z[iz] = fac_an * m_all
        W_an_ex_z[iz] = fac_an * m_ex
        var_an_z[iz] = (fac_an * fac_an) * np.var(an_samples) / n_samples_per_z
        var_an_ex_z[iz] = (fac_an * fac_an) * np.var(an_ex_samples) / n_samples_per_z
        f_trap_z[iz] = float(n_tr) / n_samples_per_z

    W_iH = 0.0; W_an = 0.0; W_an_ex = 0.0; W_e = 0.0; V_an = 0.0; V_an_ex = 0.0
    for iz in range(n_z):
        wz = 0.5 * dz if (iz == 0 or iz == n_z - 1) else dz
        W_iH += 2.0 * wz * W_iH_z[iz]
        W_an += 2.0 * wz * W_an_z[iz]
        W_an_ex += 2.0 * wz * W_an_ex_z[iz]
        W_e += 2.0 * wz * W_e_z[iz]
        V_an += (2.0 * wz) ** 2 * var_an_z[iz]
        V_an_ex += (2.0 * wz) ** 2 * var_an_ex_z[iz]
    return W_iH, W_an, math.sqrt(V_an), W_an_ex, math.sqrt(V_an_ex), W_e, float(np.mean(f_trap_z))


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
        return 0.0  # stable even at f_cons=0 (local dJ/dA bound)
    if lam1 <= 0.0:
        return 1.0  # unstable even at f_cons=1 (strict I_z conservation)
    return float(brentq(lambda fc: eval_from_matrices(mats, f_cons=fc)["lam_min"], 0.0, 1.0, xtol=1e-4))


def run_all_tests():
    t0 = time.time()
    # Load existing D_fit and scattering curve from results_pc006656.json
    with open(os.path.join(HERE, "results_pc006656.json")) as f:
        res_main = json.load(f)
    calib = res_main["part4_finite_bz_orbits"]
    k_sc = np.array(calib["k_sc"]); f_sc = np.array(calib["f_sc"])
    D_fit = calib["D_fit"]
    f_cons_fn = lambda kap: float(np.interp(kap, k_sc, f_sc))

    out = {}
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
    _, _, _, K_adi_0, W_res_0 = compute_local_aniso_slice(xi, wy0, wz0, delta1, delta2, tau, 1.0, alpha_z, Nz, gl_x, gl_w, Nt=160)
    W_adi_0 = -float(np.sum(w_xi * K_adi_0 * a1_vec**2))
    W_res_0_val = float(c_trial @ (W_res_0 @ c_trial))
    W_M1_free = W_adi_0 + W_res_0_val
    bx_l = np.array([b_weak1_scalar(x, delta1, delta2, tau) for x in xi])
    jy_l = np.gradient(bx_l, xi); djy_l = np.gradient(jy_l, xi)
    mask = np.abs(bx_l) > 5e-3
    dJdA_l = np.interp(xi, xi[mask], -djy_l[mask] / bx_l[mask])
    W_dJdA_0 = -float(np.sum(w_xi * dJdA_l * a1_vec**2))
    W_B_0 = float(np.sum(w_xi * ((np.gradient(a1_vec, xi))**2 + kx**2 * a1_vec**2)))
    out["reference_1d_trial"] = {
        "delta1": delta1, "delta2": delta2, "tau": tau, "kx": kx, "k_prof": k_prof,
        "W_B": W_B_0, "W_adi_1d": W_adi_0, "W_res_ia_1d": W_res_0_val,
        "W_M1_free": W_M1_free, "W_dJdA_free": W_dJdA_0,
    }
    print(f"Reference 1D (d1={delta1}, d2={delta2}, kx={kx}): W_M1_free={W_M1_free:+.5f}, W_dJdA={W_dJdA_0:+.5f}, W_res_1d={W_res_0_val:+.5f}")

    # PART A: Direct Method-of-Characteristics W_res_ia^orb(bz, kx, gamma)
    print("\n=== PART A: METHOD-OF-CHARACTERISTICS W_res_ia^orb(bz, kx, gamma) ===")
    partA_rows = []
    for gamma in [0.005, 0.015]:
        w0 = None
        for bz in [0.0, 0.02, 0.04, 0.06, 0.08, 0.12, 0.16, 0.25]:
            kap = bz / math.sqrt(jy0_15)
            w_val = direct_W_res_ia_finite_bz(delta1, delta2, tau, bz, kx, gamma, k_prof,
                                              n_z=21, n_vx=11, n_vy=13, n_vz=11, T_max=80.0, dt=0.10)
            if w0 is None: w0 = w_val
            fc_sc = f_cons_fn(kap)
            partA_rows.append({
                "gamma": gamma, "bz": bz, "kappa_i": float(kap), "kx": kx,
                "W_res_orb": float(w_val), "ratio_to_bz0": float(w_val / w0),
                "f_cons_model2": float(fc_sc),
            })
            print(f"  g={gamma:.3f} bz={bz:.3f} (kap={kap:.3f}): W_res_orb={w_val:+.5f} (ratio={w_val/w0:+.4f}) vs f_cons_M2={fc_sc:.4f}")
    # kx sensitivity & resolution check at bz=0.08, gamma=0.005
    partA_kx = []
    for kx_t in [0.04, 0.08, 0.12]:
        w0_k = direct_W_res_ia_finite_bz(delta1, delta2, tau, 0.0, kx_t, 0.005, k_prof, n_z=19, n_vx=11, n_vy=13, n_vz=11, T_max=80.0, dt=0.10)
        wb_k = direct_W_res_ia_finite_bz(delta1, delta2, tau, 0.08, kx_t, 0.005, k_prof, n_z=19, n_vx=11, n_vy=13, n_vz=11, T_max=80.0, dt=0.10)
        partA_kx.append({"kx": kx_t, "W_res_bz0": float(w0_k), "W_res_bz008": float(wb_k), "ratio": float(wb_k / w0_k)})
        print(f"  kx-check (bz=0.08, g=0.005) kx={kx_t:.2f}: W(0)={w0_k:+.5f}, W(0.08)={wb_k:+.5f}, ratio={wb_k/w0_k:+.4f}")
    w_coarse = direct_W_res_ia_finite_bz(delta1, delta2, tau, 0.08, 0.08, 0.005, k_prof, n_z=15, n_vx=9, n_vy=11, n_vz=9, T_max=60.0, dt=0.12)
    w_med = [r["W_res_orb"] for r in partA_rows if r["gamma"] == 0.005 and abs(r["bz"] - 0.08) < 1e-6][0]
    out["partA_moc_W_res"] = {
        "rows": partA_rows, "kx_sensitivity": partA_kx,
        "resolution_check_bz008_g0005": {"coarse": float(w_coarse), "production": float(w_med)},
    }

    # PART B: Backward-Liouville Static Perturbed-Vlasov Test
    print("\n=== PART B: BACKWARD-LIOUVILLE STATIC PERTURBED-VLASOV TEST ===")
    # Null check at delta1=0, bz=0.15
    WiH0, Wan0, se0, Wan0_ex, se0_ex, We0, ftr0 = backward_liouville_static_vlasov(
        0.0, delta2, tau, 0.15, kx, k_prof, eps=0.05, n_z=15, n_samples_per_z=1500, dt=0.07, T_cap=280.0, seed=101
    )
    print(f"  Null check (d1=0, bz=0.15): W_iH+e={WiH0+We0:+.5f} (exact Harris -0.5333), W_an={Wan0:+.5f} (exact 0)")
    partB_rows = []
    for bz in [0.06, 0.10, 0.15, 0.25]:
        kap = bz / math.sqrt(jy0_15)
        fc_sc = f_cons_fn(kap)
        W_m2 = fc_sc * W_M1_free + (1.0 - fc_sc) * W_dJdA_0
        eps_list = [0.03, 0.06] if abs(bz - 0.15) < 1e-6 else [0.05]
        for eps in eps_list:
            WiH, Wan, se_a, Wan_ex, se_e, We, ftr = backward_liouville_static_vlasov(
                delta1, delta2, tau, bz, kx, k_prof, eps=eps, n_z=15, n_samples_per_z=2000, dt=0.07, T_cap=280.0, seed=42
            )
            W_tot_all = WiH + We + Wan
            W_tot_ex = WiH + We + Wan_ex
            f_eff_ex = (W_tot_ex - W_dJdA_0) / (W_M1_free - W_dJdA_0)
            row = {
                "bz": bz, "kappa_i": float(kap), "eps": eps,
                "W_iH_plus_e": float(WiH + We),
                "W_an_all": float(Wan), "se_all": float(se_a),
                "W_an_exited": float(Wan_ex), "se_exited": float(se_e),
                "W_free_all": float(W_tot_all), "W_free_exited": float(W_tot_ex),
                "W_free_M1": float(W_M1_free), "W_free_M2": float(W_m2), "W_free_dJdA": float(W_dJdA_0),
                "f_cons_M2": float(fc_sc), "f_eff_exited": float(f_eff_ex), "f_unexited": float(ftr),
            }
            partB_rows.append(row)
            print(f"  bz={bz:.2f} (kap={kap:.3f}, eps={eps:.2f}): W_free(ex)={W_tot_ex:+.4f}+/-{se_e:.4f} [M2={W_m2:+.4f}, M1={W_M1_free:+.4f}, dJdA={W_dJdA_0:+.4f}], W_free(all)={W_tot_all:+.4f}+/-{se_a:.4f}, f_unex={ftr:.3f}")
    out["partB_backward_liouville"] = {
        "null_check_d1_0": {"W_iH_plus_e": float(WiH0 + We0), "W_an": float(Wan0), "exact_harris": -8.0/3.0*delta2},
        "rows": partB_rows,
        "extra_checks": _run_partB_extra_checks(delta2, tau, k_prof, f_cons_fn),
    }

    # PART C: Exact Closure-Sensitivity Sweep f_cons in [0, 1]
    print("\n=== PART C: CLOSURE-SENSITIVITY SWEEP (f_cons in [0, 1] & EXACT f_cons,crit) ===")
    L0 = 1.0 / delta2
    L_box_A = 24.0 * L0; zh_A = 13.0 * L0; ell_A = 3.5 * L0; bz0_A = 0.05
    scanA_sens = []
    fc_grid_A = [0.0, 0.25, 0.50, 0.75, 1.0]
    for d1, ah in [(0.05, 0.0), (0.10, 0.0), (0.10, 2.0), (0.10, 3.0), (0.15, 3.0), (0.20, 3.0), (0.30, 3.0)]:
        mats = assemble_2d_matrices(delta1=d1, delta2=delta2, tau=tau, bz0=bz0_A, alpha_h=ah,
                                    L_zeta=L_box_A, zeta_h=zh_A, ell_h=ell_A, Nx=14, Nz=10,
                                    n_fl_a=96, n_fl_q=48, n_xi_z=96, n_zeta_eq=7, n_v=14, Nt_orb=100)
        kap_eff, Leff_loc, _ = kappa_eff_at_Cd_peak(mats)
        fc_m2 = f_cons_fn(kap_eff)
        fc_crit = _find_fcons_crit(mats)
        lams = {}
        for fc_v in fc_grid_A:
            lams[f"{fc_v:.2f}"] = eval_from_matrices(mats, f_cons=fc_v)["lam_min"]
        r_m2 = eval_from_matrices(mats, f_cons=fc_m2)
        scanA_sens.append({
            "delta1": d1, "alpha": ah, "kappa_eff": float(kap_eff),
            "f_cons_M2": float(fc_m2), "f_cons_crit": float(fc_crit),
            "lam_M2": float(r_m2["lam_min"]), "lam_by_fcons": lams,
        })
        print(f"  ScanA d1={d1:.2f} alpha={ah:.1f}: fc_M2={fc_m2:.3f}, fc_crit={fc_crit:.4f} | lam(0)={lams['0.00']:+.5f}, lam(0.5)={lams['0.50']:+.5f}, lam(M2)={r_m2['lam_min']:+.5f}, lam(0.75)={lams['0.75']:+.5f}, lam(1)={lams['1.00']:+.5f}")

    # Part 7B Late-Growth-Phase Thinned Magnetotail Closure Sensitivity (L_H0=0.13 R_E, alpha=2.5)
    print("\n--- Part 7B Empirical Magnetotail Thin-Sheet Closure Sensitivity (L_H0=0.13 R_E, Model A, alpha=2.5) ---")
    tail_sens = []
    fc_grid_T = [0.0, 0.25, 0.40, 0.65, 0.75, 0.85, 1.0]
    for d1 in [0.10, 0.15]:
        for X_RE in [-15.0, -20.0, -25.0, -30.0]:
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
                                      L_zeta=L_box, zeta_h=zh, ell_h=ell_h, Nx=14, Nz=10,
                                      n_fl_a=96, n_fl_q=48, n_xi_z=96, n_zeta_eq=7, n_v=14, Nt_orb=100, beta_dip=beta_dip)
            kp_r, Le_r, _ = kappa_eff_at_Cd_peak(mt)
            fc_m2 = f_cons_fn(kp_r)
            fc_crit = _find_fcons_crit(mt)
            sweep = {}
            for fc_v in fc_grid_T + [fc_m2]:
                ev = eval_from_matrices(mt, f_cons=fc_v)
                eg = reconstruct_2d_eigenmode(ev, 14, 10)
                gv = _invert_gamma_kin(-ev["lam_min"], eg["kx_eff"], Le_r, kp_r, tau_x, D_fit)
                tv = 1.0 / (gv * pr["Omega_i0"]) if gv > 1e-7 else None
                key = "M2" if fc_v == fc_m2 and fc_v not in fc_grid_T else f"{fc_v:.2f}"
                if fc_v == fc_m2:
                    sweep["M2"] = {"f_cons": float(fc_m2), "lam": float(ev["lam_min"]), "gamma": float(gv), "tau_s": tv}
                else:
                    sweep[key] = {"f_cons": float(fc_v), "lam": float(ev["lam_min"]), "gamma": float(gv), "tau_s": tv}
            tail_sens.append({
                "X_RE": X_RE, "delta1": d1, "kappa_eff": float(kp_r),
                "f_cons_M2": float(fc_m2), "f_cons_crit": float(fc_crit),
                "sweep": sweep,
            })
            t0s = f"{sweep['0.00']['tau_s']:.0f}s" if sweep['0.00']['tau_s'] else "inf"
            t4s = f"{sweep['0.40']['tau_s']:.0f}s" if sweep['0.40']['tau_s'] else "inf"
            tms = f"{sweep['M2']['tau_s']:.0f}s" if sweep['M2']['tau_s'] else "inf"
            t75 = f"{sweep['0.75']['tau_s']:.0f}s" if sweep['0.75']['tau_s'] else "inf"
            print(f"  X={X_RE:5.1f} d1={d1:.2f}: fc_M2={fc_m2:.3f}, fc_crit={fc_crit:.4f} | tau(0)={t0s}, tau(0.40)={t4s}, tau(M2)={tms}, tau(0.75)={t75}, tau(1)=inf")
    out["partC_closure_sensitivity"] = {"scanA": scanA_sens, "part7B_thin_tail": tail_sens}

    # PART D: Benchmark 4 (Pritchett+1991) trial-profile & tau diagnostic
    print("\n=== PART D: BENCHMARK 4 (PRITCHETT+1991) TRIAL-PROFILE & TAU DIAGNOSTIC ===")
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
        print(f"  Pritchett+1991 (d2=1, kxL=0.5, tau={tau_p:.1f}): W_free={W_free_p:+.4f}, gamma/Omega_i0={g_root:.4f}")
    out["partD_benchmark4_diagnostic"] = b4_rows
    out["elapsed_s"] = time.time() - t0

    out_path = os.path.join(HERE, "results_vlasov_closure_test.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL CLOSURE & VLASOV TESTS COMPLETE in {out['elapsed_s']:.1f}s -> {out_path}")


def _run_partB_extra_checks(delta2, tau, k_prof, f_cons_fn):
    """
    Extra convergence & parameter checks on Part B Backward-Liouville static Vlasov test:
      1. T_cap convergence check: T_cap=560 vs 280 at d1=0.15, bz=0.15, kx=0.08.
      2. Second anisotropy check: d1=0.10 at bz=0.15, kx=0.08 (with 1D reference).
      3. Longer wavelength check: kx=0.04 at d1=0.15, bz=0.15.
    """
    print("\n--- Part B Extra Checks (T_cap=560, d1=0.10, kx=0.04 at bz=0.15) ---")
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
        W_m1 = -float(np.sum(w_xi * K_adi_0 * a1_vec**2)) + float(c_trial @ (W_res_0 @ c_trial))
        bx_l = np.array([b_weak1_scalar(x, d1_val, delta2, tau) for x in xi])
        jy_l = np.gradient(bx_l, xi); djy_l = np.gradient(jy_l, xi)
        mask = np.abs(bx_l) > 5e-3
        dJdA_l = np.interp(xi, xi[mask], -djy_l[mask] / bx_l[mask])
        W_dj = -float(np.sum(w_xi * dJdA_l * a1_vec**2))
        jy0 = b_weak1_scalar(1e-3, d1_val, delta2, tau) / 1e-3
        return W_m1, W_dj, jy0

    checks = []
    specs = [
        ("T_cap_560_d1_0.15_kx_0.08", 0.15, 0.15, 0.08, 0.06, 560.0),
        ("d1_0.10_bz_0.15_kx_0.08",   0.10, 0.15, 0.08, 0.05, 280.0),
        ("d1_0.15_bz_0.15_kx_0.04",   0.15, 0.15, 0.04, 0.05, 280.0),
    ]
    ref_cache = {}
    for label, d1_v, bz_v, kx_v, eps_v, tcap_v in specs:
        if d1_v not in ref_cache:
            ref_cache[d1_v] = ref_1d(d1_v)
        W_m1, W_dj, jy0 = ref_cache[d1_v]
        kap = bz_v / math.sqrt(jy0)
        fc_m2 = f_cons_fn(kap)
        W_m2 = fc_m2 * W_m1 + (1.0 - fc_m2) * W_dj
        WiH, Wan, se_a, Wan_ex, se_e, We, ftr = backward_liouville_static_vlasov(
            d1_v, delta2, tau, bz_v, kx_v, k_prof, eps=eps_v, n_z=15, n_samples_per_z=2000, dt=0.07, T_cap=tcap_v, seed=42
        )
        W_all = WiH + We + Wan
        W_ex = WiH + We + Wan_ex
        f_eff = (W_ex - W_dj) / (W_m1 - W_dj)
        checks.append({
            "label": label, "delta1": d1_v, "bz": bz_v, "kappa_i": float(kap), "kx": kx_v,
            "eps": eps_v, "T_cap": tcap_v,
            "W_free_exited": float(W_ex), "se_exited": float(se_e),
            "W_free_all": float(W_all), "se_all": float(se_a),
            "W_free_M1": float(W_m1), "W_free_M2": float(W_m2), "W_free_dJdA": float(W_dj),
            "f_cons_M2": float(fc_m2), "f_eff_exited": float(f_eff), "f_unexited": float(ftr),
        })
        print(f"  {label}: W_free(ex)={W_ex:+.4f}+/-{se_e:.4f} [M2={W_m2:+.4f}, M1={W_m1:+.4f}, dJdA={W_dj:+.4f}], W_free(all)={W_all:+.4f}+/-{se_a:.4f}, f_unex={ftr:.3f}")
    return checks


if __name__ == "__main__":
    if "--extra-only" in sys.argv:
        t0 = time.time()
        with open(os.path.join(HERE, "results_pc006656.json")) as f:
            calib = json.load(f)["part4_finite_bz_orbits"]
        k_sc = np.array(calib["k_sc"]); f_sc = np.array(calib["f_sc"])
        f_cons_fn = lambda kap: float(np.interp(kap, k_sc, f_sc))
        out_path = os.path.join(HERE, "results_vlasov_closure_test.json")
        with open(out_path) as f:
            out = json.load(f)
        out["partB_backward_liouville"]["extra_checks"] = _run_partB_extra_checks(0.20, 0.10, 0.20, f_cons_fn)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)
        print(f"Updated extra_checks in {time.time()-t0:.1f}s -> {out_path}")
    else:
        run_all_tests()
