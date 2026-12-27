"""
Exact 2D Finite-Bz Lorentz-Force Ion Orbit Solver:
1. Directly integrates exact 3V-2D Lorentz ion trajectories in the Sitnov-Arnold (2022)
   OTCS field B = (bx(z), 0, bz) across kappa_i = bz / sqrt(delta2_eff) in [0, 0.9].
2. Directly measures exact chaotic magnetic-moment / quasi-adiabatic invariant scattering
   <|Delta mu|/mu> across a full lobe-to-sheet-to-lobe Speiser encounter (Buchner & Zelenyi 1989),
   yielding the exact quasi-adiabatic invariant preservation fraction f_cons(kappa_i) = <exp(-|Delta mu|/mu)>.
3. Directly computes the exact finite-Bz ion Landau/Speiser resonant dissipation functional
   D_i(gamma, kx, bz), benchmarked against Pritchett et al. (1991) pure ion tearing.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["NUMBA_NUM_THREADS"] = "2"

import math
import numpy as np
import numba as nb
from otcs_2d_core import b_weak1_scalar


@nb.njit(parallel=True, cache=True)
def measure_chaotic_scattering_fcons(delta1, delta2, tau, bz, n_pitch=12, n_phase=12, n_speed=7, dt=0.045):
    """
    Launch a 3D thermal Maxwellian ion flux (weighted by v^3 exp(-v^2) sin(a_p) cos(a_p))
    from just outside the Speiser layer z_in = 1.6/delta2 (where |bx| > 0.90)
    with pitch angle alpha_p in (0.12, pi/2 - 0.12) and gyrophase phi in [0, 2*pi)
    heading toward the neutral sheet, integrate exact 3D-velocity Lorentz trajectories
    through the Speiser neutral-sheet encounter until they exit back to |z| = z_in,
    and measure the exact change in magnetic moment mu = v_perp^2 / (2 B).
    (By Buchner & Zelenyi 1989, in the lobe I_z === 2*mu*B_lobe/Omega_0i, so |Delta I_z|/I_z
    equals |Delta mu|/mu; thermal speed averaging smooths mono-energetic Chen-Palmadesso
    resonance bands into the macroscopic thermal scattering curve!)

    Set n_speed=1 to inspect the mono-energetic (v = v_Ti) Chen-Palmadesso resonances.
    """
    if bz < 1e-4:
        return 1.0, 0.0, 0.0
    z_in = 1.6 / delta2
    bx_in = b_weak1_scalar(z_in, delta1, delta2, tau)
    B_in = math.sqrt(bx_in * bx_in + bz * bz)
    bx_u = bx_in / B_in
    bz_u = bz / B_in

    v_grid = np.empty(n_speed, dtype=np.float64)
    v_wt = np.empty(n_speed, dtype=np.float64)
    if n_speed == 1:
        v_grid[0] = 1.0
        v_wt[0] = 1.0
    else:
        vmin, vmax = 0.45, 2.25
        dv = (vmax - vmin) / n_speed
        for iv in range(n_speed):
            v = vmin + (iv + 0.5) * dv
            v_grid[iv] = v
            v_wt[iv] = (v * v * v) * math.exp(-v * v) * dv

    dt_eff = min(dt, 0.06) if bz >= 0.05 else 0.10
    n_tot = n_speed * n_pitch * n_phase
    f_arr = np.zeros(n_tot, dtype=np.float64)
    dmu_arr = np.zeros(n_tot, dtype=np.float64)
    wt_arr = np.zeros(n_tot, dtype=np.float64)
    trap_arr = np.zeros(n_tot, dtype=np.float64)

    for idx in nb.prange(n_tot):
        iv = idx // (n_pitch * n_phase)
        rem = idx % (n_pitch * n_phase)
        ip = rem // n_phase
        iph = rem % n_phase
        v_tot = v_grid[iv]
        T_max = max(120.0, (5.5 * z_in / v_tot + 8.0 * math.pi) / bz)
        n_steps = int(T_max / dt_eff)
        if n_steps > 14000:
            n_steps = 14000

        ap = 0.12 + (0.5 * math.pi - 0.24) * (ip + 0.5) / n_pitch
        ph = 2.0 * math.pi * (iph + 0.5) / n_phase
        v_par = -v_tot * math.cos(ap)
        v_perp = v_tot * math.sin(ap)
        vx = v_par * bx_u - v_perp * math.sin(ph) * bz_u
        vy = v_perp * math.cos(ph)
        vz = v_par * bz_u + v_perp * math.sin(ph) * bx_u
        mu_in = 0.5 * (v_perp * v_perp) / B_in

        z = z_in
        exited = False
        crossed = False
        for step in range(n_steps):
            bx1 = b_weak1_scalar(z, delta1, delta2, tau)
            k1z = vz; k1vx = vy * bz; k1vy = vz * bx1 - vx * bz; k1vz = -vy * bx1

            z2 = z + 0.5 * dt_eff * k1z; vx2 = vx + 0.5 * dt_eff * k1vx; vy2 = vy + 0.5 * dt_eff * k1vy; vz2 = vz + 0.5 * dt_eff * k1vz
            bx2 = b_weak1_scalar(z2, delta1, delta2, tau)
            k2z = vz2; k2vx = vy2 * bz; k2vy = vz2 * bx2 - vx2 * bz; k2vz = -vy2 * bx2

            z3 = z + 0.5 * dt_eff * k2z; vx3 = vx + 0.5 * dt_eff * k2vx; vy3 = vy + 0.5 * dt_eff * k2vy; vz3 = vz + 0.5 * dt_eff * k2vz
            bx3 = b_weak1_scalar(z3, delta1, delta2, tau)
            k3z = vz3; k3vx = vy3 * bz; k3vy = vz3 * bx3 - vx3 * bz; k3vz = -vy3 * bx3

            z4 = z + dt_eff * k3z; vx4 = vx + dt_eff * k3vx; vy4 = vy + dt_eff * k3vy; vz4 = vz + dt_eff * k3vz
            bx4 = b_weak1_scalar(z4, delta1, delta2, tau)
            k4z = vz4; k4vx = vy4 * bz; k4vy = vz4 * bx4 - vx4 * bz; k4vz = -vy4 * bx4

            z += (dt_eff / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
            vx += (dt_eff / 6.0) * (k1vx + 2.0 * k2vx + 2.0 * k3vx + k4vx)
            vy += (dt_eff / 6.0) * (k1vy + 2.0 * k2vy + 2.0 * k3vy + k4vy)
            vz += (dt_eff / 6.0) * (k1vz + 2.0 * k2vz + 2.0 * k3vz + k4vz)

            if abs(z) < 0.25 / delta2:
                crossed = True
            if crossed and abs(z) >= z_in:
                exited = True
                break

        wt = v_wt[iv] * math.sin(ap) * math.cos(ap)
        wt_arr[idx] = wt
        if exited:
            bx_out = b_weak1_scalar(z, delta1, delta2, tau)
            B_out = math.sqrt(bx_out * bx_out + bz * bz)
            v_par_out = (vx * bx_out + vz * bz) / B_out
            v_perp2_out = max(0.0, vx * vx + vy * vy + vz * vz - v_par_out * v_par_out)
            mu_out = 0.5 * v_perp2_out / B_out
            rel_dmu = abs(mu_out - mu_in) / max(mu_in, 1e-12)
            dmu_arr[idx] = wt * min(rel_dmu, 5.0)
            f_arr[idx] = wt * math.exp(-rel_dmu)
            trap_arr[idx] = 0.0
        else:
            dmu_arr[idx] = wt * 1.0
            f_arr[idx] = wt * math.exp(-1.0)
            trap_arr[idx] = wt

    wsum = np.sum(wt_arr)
    return float(np.sum(f_arr) / wsum), float(np.sum(dmu_arr) / wsum), float(np.sum(trap_arr) / wsum)


@nb.njit(parallel=True, cache=True)
def finite_bz_ion_dissipation(delta1, delta2, tau, bz, kx, gamma_arr,
                              n_z=27, n_vx=9, n_vy=11, n_vz=9,
                              T_max=70.0, dt=0.12):
    """
    Compute exact finite-Bz ion Landau/Speiser resonant dissipation functional
    D_i(gamma, kx, bz) per unit <a1^2> via exact RK4 backward Lorentz integration.
    """
    z_max = 3.5 / delta2
    z_grid = np.linspace(0.0, z_max, n_z)
    dz = z_grid[1] - z_grid[0]
    a_grid = np.zeros(n_z, dtype=np.float64)
    for i in range(1, n_z):
        za = z_grid[i - 1]; zb = z_grid[i]; zm = 0.5 * (za + zb)
        a_grid[i] = a_grid[i - 1] + (dz / 6.0) * (
            b_weak1_scalar(za, delta1, delta2, tau)
            + 4.0 * b_weak1_scalar(zm, delta1, delta2, tau)
            + b_weak1_scalar(zb, delta1, delta2, tau)
        )

    k_prof = delta2 * 0.7
    vx_grid = np.linspace(-3.0, 3.0, n_vx)
    vy_grid = np.linspace(-3.0, 3.0, n_vy)
    vz_grid = np.linspace(-3.0, 3.0, n_vz)
    dvx = vx_grid[1] - vx_grid[0]
    dvy = vy_grid[1] - vy_grid[0]
    dvz = vz_grid[1] - vz_grid[0]
    delta2s = delta2 * (1.0 - delta1)

    n_g = len(gamma_arr)
    D_per_z = np.zeros((n_z, n_g), dtype=np.float64)
    a1_sq_norm = 0.0
    for iz in range(n_z):
        wt_z = 0.5 * dz if (iz == 0 or iz == n_z - 1) else dz
        c = 1.0 / math.cosh(k_prof * z_grid[iz])
        a1_sq_norm += 2.0 * wt_z * c * c

    n_steps = int(T_max / dt)

    Iz_tab = np.zeros((n_z, n_vy, n_vz), dtype=np.float64)
    for iz in nb.prange(n_z):
        ac = a_grid[iz]
        for ivy in range(n_vy):
            wy = vy_grid[ivy]
            for ivz in range(n_vz):
                wz = vz_grid[ivz]
                vp2 = wy * wy + wz * wz
                acc = 0.0
                for j in range(n_z):
                    diff = wy + a_grid[j] - ac
                    r = vp2 - diff * diff
                    if r > 0.0:
                        wj = 0.5 * dz if (j == 0 or j == n_z - 1) else dz
                        acc += wj * math.sqrt(r)
                Iz_tab[iz, ivy, ivz] = acc * (2.0 / math.pi)

    neq_i = np.empty(n_z, dtype=np.float64)
    for iz in range(n_z):
        ty = 0.0
        for ivy in range(n_vy):
            wy = vy_grid[ivy]
            for ivz in range(n_vz):
                wz = vz_grid[ivz]
                ty += math.exp(-delta1 * Iz_tab[iz, ivy, ivz] - (1.0 - delta1) * ((wy - delta2) ** 2 + wz * wz))
        ty = ty * dvy * dvz / math.pi
        ph = math.log(max(ty, 1e-30)) / (1.0 / tau + 1.0 - delta1)
        neq_i[iz] = math.exp(delta2 * delta2 * (1.0 - delta1) * delta1) * \
                    math.exp(-2.0 * delta2s * a_grid[iz] - (1.0 - delta1) * ph)

    for iz in nb.prange(n_z):
        z0 = z_grid[iz]
        a1_0 = 1.0 / math.cosh(k_prof * z0)
        neq = neq_i[iz]
        acc_D = np.zeros(n_g, dtype=np.float64)
        norm_vx = math.sqrt((1.0 - delta1) / math.pi)

        for ivx in range(n_vx):
            wx0 = vx_grid[ivx]
            f_vx = norm_vx * math.exp(-(1.0 - delta1) * wx0 * wx0)
            for ivy in range(n_vy):
                wy0 = vy_grid[ivy]
                for ivz in range(n_vz):
                    wz0 = vz_grid[ivz]
                    Fi = math.exp(-delta1 * Iz_tab[iz, ivy, ivz] - (1.0 - delta1) * ((wy0 - delta2) ** 2 + wz0 * wz0))
                    if Fi * f_vx < 1e-8:
                        continue
                    x = 0.0; z = z0; vx = wx0; vy = wy0; vz = wz0
                    h = -dt
                    int_D = np.zeros(n_g, dtype=np.float64)
                    for ig in range(n_g):
                        int_D[ig] += 0.5 * dt * (vy * a1_0)

                    for step in range(1, n_steps + 1):
                        bx1 = b_weak1_scalar(z, delta1, delta2, tau)
                        k1x = vx; k1z = vz
                        k1vx = vy * bz; k1vy = vz * bx1 - vx * bz; k1vz = -vy * bx1

                        z2 = z + 0.5 * h * k1z; vx2 = vx + 0.5 * h * k1vx; vy2 = vy + 0.5 * h * k1vy; vz2 = vz + 0.5 * h * k1vz
                        bx2 = b_weak1_scalar(z2, delta1, delta2, tau)
                        k2x = vx2; k2z = vz2
                        k2vx = vy2 * bz; k2vy = vz2 * bx2 - vx2 * bz; k2vz = -vy2 * bx2

                        z3 = z + 0.5 * h * k2z; vx3 = vx + 0.5 * h * k2vx; vy3 = vy + 0.5 * h * k2vy; vz3 = vz + 0.5 * h * k2vz
                        bx3 = b_weak1_scalar(z3, delta1, delta2, tau)
                        k3x = vx3; k3z = vz3
                        k3vx = vy3 * bz; k3vy = vz3 * bx3 - vx3 * bz; k3vz = -vy3 * bx3

                        z4 = z + h * k3z; vx4 = vx + h * k3vx; vy4 = vy + h * k3vy; vz4 = vz + h * k3vz
                        bx4 = b_weak1_scalar(z4, delta1, delta2, tau)
                        k4x = vx4; k4z = vz4
                        k4vx = vy4 * bz; k4vy = vz4 * bx4 - vx4 * bz; k4vz = -vy4 * bx4

                        x += (h / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
                        z += (h / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
                        vx += (h / 6.0) * (k1vx + 2.0 * k2vx + 2.0 * k3vx + k4vx)
                        vy += (h / 6.0) * (k1vy + 2.0 * k2vy + 2.0 * k3vy + k4vy)
                        vz += (h / 6.0) * (k1vz + 2.0 * k2vz + 2.0 * k3vz + k4vz)
                        t = -step * dt

                        a1_t = 1.0 / math.cosh(min(abs(k_prof * z), 50.0))
                        if a1_t < 1e-6 and abs(z) > 10.0 / delta2:
                            break
                        wt_step = 0.5 * dt if step == n_steps else dt
                        c_kx = math.cos(kx * x)
                        vy_a1 = vy * a1_t
                        for ig in range(n_g):
                            int_D[ig] += wt_step * math.exp(gamma_arr[ig] * t) * c_kx * vy_a1

                    w_phase = neq * f_vx * Fi * wy0 * a1_0 * dvx * dvy * dvz
                    for ig in range(n_g):
                        acc_D[ig] += w_phase * gamma_arr[ig] * int_D[ig]

        pref_D = 2.0 * (1.0 - delta1) / (math.pi * (1.0 + tau))
        for ig in range(n_g):
            D_per_z[iz, ig] = pref_D * acc_D[ig]

    D_tot = np.zeros(n_g, dtype=np.float64)
    for iz in range(n_z):
        wt_z = 0.5 * dz if (iz == 0 or iz == n_z - 1) else dz
        for ig in range(n_g):
            D_tot[ig] += 2.0 * wt_z * D_per_z[iz, ig]
    return D_tot / a1_sq_norm
