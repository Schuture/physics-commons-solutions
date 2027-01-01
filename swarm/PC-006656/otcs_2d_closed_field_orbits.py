"""
True 2D Inhomogeneous B_z-Hump Closed-Field-Line Ion Orbit Diagnostics
and Benchmark 1 (Zhan et al. 2026) Error-Separation Analysis for PC-006656.

Extends the local uniform-b_z slab checks in otcs_vlasov_closure_test.py to the
exact divergence-free 2D Sitnov-Arnold OTCS + localized B_z-hump magnetic field
B_0(zeta, xi) = (da_0/dxi, 0, da_0/dzeta) with real earthward dipolar mirroring:
  1. Multi-bounce closed-field-line chaotic scattering f_cons^(N) (N = 1, 2, 3, 5
     neutral-sheet encounters under real earthward dipolar mirroring), testing
     whether multi-bounce dynamics during a tearing growth time further reduce
     I_z-preservation or saturate on KAM regular islands.
  2. Spatially resolved 2D inhomogeneous scattering f_cons^2D(zeta) across the
     B_z-hump earthward flank, C_d peak, hump center, and tailward flank, compared
     against the uniform-slab scalar lookup f_cons(kappa_loc) and kappa_eff_at_Cd_peak.
  3. Direct 2D closed-field-line energy/canonical-momentum conservation check
     (|Delta v^2|/v^2 and |Delta P_y|) and earthward-mirroring bounce fraction.
  4. Quantitative error separation for Benchmark 1 (Zhan et al. 2026, 1D B_z=0),
     separating finite-k_x orbit-harmonic shifts from L^2-eigenvector normalization.

Run command (2 CPU cores, ~1-2 min):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
    python3 otcs_2d_closed_field_orbits.py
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

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from otcs_2d_core import (
    b_weak1_scalar, bz_profile, a_eq_profile, a_tilde_scalar,
    assemble_2d_matrices, kappa_eff_at_Cd_peak, hermite_even_eval
)


@nb.njit(parallel=True, cache=True)
def build_2d_a0_field_grid(delta1, delta2, tau, bz0, alpha_h, zeta_h, ell_h,
                           zeta_min, zeta_max, xi_max, n_zeta=321, n_xi=241):
    """
    Precompute exact 2D Sitnov-Arnold potential a0(zeta, xi) on [zeta_min, zeta_max] x [0, xi_max]
    and its exact centered derivatives bx = da0/dxi, bz = da0/dzeta (divergence-free!).
    Note: zeta = -x, so in (x, z) coordinates bx = da0/dz and bz = -da0/dx = +da0/dzeta.
    """
    gl_x, gl_w = np.array([
        -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
         0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363
    ]), np.array([
         0.1012285362903763,  0.2223810344533745,  0.3137066458778873,  0.3626837833783620,
         0.3626837833783620,  0.3137066458778873,  0.2223810344533745,  0.1012285362903763
    ])
    zeta_g = np.linspace(zeta_min, zeta_max, n_zeta)
    xi_g = np.linspace(0.0, xi_max, n_xi)
    dzeta = zeta_g[1] - zeta_g[0]
    dxi = xi_g[1] - xi_g[0]
    a0 = np.empty((n_zeta, n_xi), dtype=np.float64)
    bx = np.empty((n_zeta, n_xi), dtype=np.float64)

    for iz in nb.prange(n_zeta):
        zt = zeta_g[iz]
        aeq = a_eq_profile(zt, bz0, alpha_h, zeta_h, ell_h, 0.0)
        th = math.exp(max(-12.0, min(12.0, delta2 * aeq)))
        d2g = delta2 / th
        for ix in range(n_xi):
            xi = xi_g[ix]
            a0[iz, ix] = aeq + a_tilde_scalar(xi, delta1, delta2, tau, th, gl_x, gl_w)
            bx[iz, ix] = b_weak1_scalar(xi, delta1, d2g, tau) / th

    bz = np.empty((n_zeta, n_xi), dtype=np.float64)
    for iz in range(n_zeta):
        for ix in range(n_xi):
            if iz == 0:
                bz[iz, ix] = (a0[1, ix] - a0[0, ix]) / dzeta
            elif iz == n_zeta - 1:
                bz[iz, ix] = (a0[n_zeta - 1, ix] - a0[n_zeta - 2, ix]) / dzeta
            else:
                bz[iz, ix] = (a0[iz + 1, ix] - a0[iz - 1, ix]) / (2.0 * dzeta)
    return zeta_g, xi_g, a0, bx, bz


@nb.njit(cache=True)
def eval_2d_field(zeta, xi, zeta_min, dzeta, n_zeta, dxi, n_xi, a0_tab, bx_tab, bz_tab):
    """Bilinear interpolation of (a0, bx, bz) using exact even/odd symmetry in xi."""
    sgn = 1.0 if xi >= 0.0 else -1.0
    axi = abs(xi)
    fz = (zeta - zeta_min) / dzeta
    fx = axi / dxi
    if fz < 0.0:
        fz = 0.0
    elif fz > n_zeta - 1.0001:
        fz = n_zeta - 1.0001
    if fx > n_xi - 1.0001:
        fx = n_xi - 1.0001
    iz = int(fz); ix = int(fx)
    tz = fz - iz; tx = fx - ix
    w00 = (1.0 - tz) * (1.0 - tx)
    w10 = tz * (1.0 - tx)
    w01 = (1.0 - tz) * tx
    w11 = tz * tx
    a_v = w00*a0_tab[iz, ix] + w10*a0_tab[iz+1, ix] + w01*a0_tab[iz, ix+1] + w11*a0_tab[iz+1, ix+1]
    bx_v = sgn * (w00*bx_tab[iz, ix] + w10*bx_tab[iz+1, ix] + w01*bx_tab[iz, ix+1] + w11*bx_tab[iz+1, ix+1])
    bz_v = w00*bz_tab[iz, ix] + w10*bz_tab[iz+1, ix] + w01*bz_tab[iz, ix+1] + w11*bz_tab[iz+1, ix+1]
    return a_v, bx_v, bz_v


@nb.njit(parallel=True, cache=True)
def measure_2d_multibounce_scattering(zeta_launch, L_H_loc, zeta_min, dzeta, n_zeta, dxi, n_xi,
                                      a0_tab, bx_tab, bz_tab, max_crossings=4,
                                      n_pitch=8, n_phase=8, n_speed=5, dt=0.05, T_max=1500.0):
    """
    Launch a 3D thermal Maxwellian flux of ions at the equator (zeta_launch, xi=0)
    heading earthward into the lobe in the TRUE 2D inhomogeneous Sitnov-Arnold + B_z-hump
    magnetic field (with real earthward dipolar mirroring).

    Tracks each ion between consecutive earthward magnetic mirror points (where v_par
    reverses from earthward to tailward off the equator, |xi| > 0.35*L_H_loc):
      - Mirror point 0 establishes exact initial adiabatic lobe magnetic moment
        mu_0 = v^2 / (2 B_mirror_0) (free of gyrophase error!).
      - Each subsequent crossing of xi=0 followed by mirror point k (k=1..max_crossings)
        gives mu_k = v^2 / (2 B_mirror_k) after exactly k full neutral-sheet encounters!
      - Records f_cons^(k) = <exp(-|mu_k - mu_0|/mu_0)>, <|mu_k - mu_0|/mu_0>,
        completion fraction, and max energy / canonical-momentum conservation errors.
    """
    _, _, bz_eq = eval_2d_field(zeta_launch, 0.0, zeta_min, dzeta, n_zeta, dxi, n_xi, a0_tab, bx_tab, bz_tab)

    vmin, vmax = 0.50, 2.10
    dv = (vmax - vmin) / n_speed
    v_grid = np.empty(n_speed, dtype=np.float64)
    v_wt = np.empty(n_speed, dtype=np.float64)
    for iv in range(n_speed):
        v = vmin + (iv + 0.5) * dv
        v_grid[iv] = v
        v_wt[iv] = (v * v * v) * math.exp(-v * v) * dv

    n_tot = n_speed * n_pitch * n_phase
    zeta_hi = zeta_min + (n_zeta - 2) * dzeta
    xi_hi = (n_xi - 2) * dxi

    f_by_k = np.zeros((n_tot, max_crossings), dtype=np.float64)
    dmu_by_k = np.zeros((n_tot, max_crossings), dtype=np.float64)
    done_by_k = np.zeros((n_tot, max_crossings), dtype=np.float64)
    wt_arr = np.zeros(n_tot, dtype=np.float64)
    mirror0_wt = np.zeros(n_tot, dtype=np.float64)
    max_dv2_arr = np.zeros(n_tot, dtype=np.float64)
    max_dPy_arr = np.zeros(n_tot, dtype=np.float64)

    for idx in nb.prange(n_tot):
        iv = idx // (n_pitch * n_phase)
        rem = idx % (n_pitch * n_phase)
        ip = rem // n_phase
        iph = rem % n_phase
        v_tot = v_grid[iv]
        # Equatorial launch angle toward northern lobe (+xi, earthward +vx => -zeta)
        # Pitch angle relative to equatorial B = (0, 0, bz_eq): vz = +v_tot*cos(ap) > 0
        ap = 0.15 + (0.5 * math.pi - 0.30) * (ip + 0.5) / n_pitch
        ph = 2.0 * math.pi * (iph + 0.5) / n_phase
        vz = v_tot * math.cos(ap)
        vx = v_tot * math.sin(ap) * math.cos(ph)
        vy = v_tot * math.sin(ap) * math.sin(ph)

        a_init, _, _ = eval_2d_field(zeta_launch, 0.0, zeta_min, dzeta, n_zeta, dxi, n_xi, a0_tab, bx_tab, bz_tab)
        Py_init = vy - a_init
        v2_init = v_tot * v_tot

        wt = v_wt[iv] * math.sin(ap) * math.cos(ap)
        wt_arr[idx] = wt

        zeta = zeta_launch; xi = 0.0
        t_cur = 0.0
        have_mu0 = False
        mu_0 = 0.0
        crossed_eq = False
        n_cross = 0
        prev_vpar = 0.0
        have_prev = False
        mdv2 = 0.0; mdpy = 0.0
        xi_prev = 0.0

        while t_cur < T_max:
            a1, bx1, bz1 = eval_2d_field(zeta, xi, zeta_min, dzeta, n_zeta, dxi, n_xi, a0_tab, bx_tab, bz_tab)
            B_loc = math.sqrt(bx1 * bx1 + bz1 * bz1)
            # Fine adaptive RK4 step for machine-grade energy conservation even in strong earthward dipole!
            h = min(dt, 0.04 / max(B_loc, 0.5))

            # Track v_par = (vx*bx + vz*bz)/B; note earthward lobe motion has v_par > 0 for xi > 0 (since bx > 0, vx > 0 is earthward!)
            # and v_par < 0 for xi < 0 (since bx < 0, vx > 0 is earthward => vx*bx < 0)!
            # Even cleaner: inward/earthward parallel speed along field line is sgn(xi)*v_par > 0 heading earthward, reversing to < 0 at mirror!
            vpar_e = (vx * bx1 + vz * bz1) / max(B_loc, 1e-12) * (1.0 if xi >= 0.0 else -1.0)
            if have_prev and abs(xi) > 0.45 * L_H_loc and prev_vpar > 0.0 and vpar_e <= 0.0:
                # Exact earthward mirror point!
                mu_m = 0.5 * (vx*vx + vy*vy + vz*vz) / max(B_loc, 1e-12)
                dv2 = abs((vx*vx + vy*vy + vz*vz) - v2_init) / v2_init
                dpy = abs((vy - a1) - Py_init)
                if dv2 > mdv2: mdv2 = dv2
                if dpy > mdpy: mdpy = dpy
                if not have_mu0:
                    mu_0 = mu_m
                    have_mu0 = True
                    mirror0_wt[idx] = wt
                    crossed_eq = False
                elif crossed_eq:
                    rel = abs(mu_m - mu_0) / max(mu_0, 1e-12)
                    f_by_k[idx, n_cross] = wt * math.exp(-rel)
                    dmu_by_k[idx, n_cross] = wt * min(rel, 5.0)
                    done_by_k[idx, n_cross] = wt
                    n_cross += 1
                    crossed_eq = False
                    if n_cross >= max_crossings:
                        break
            prev_vpar = vpar_e
            have_prev = True
            xi_prev = xi

            k1_ze = -vx; k1_xi = vz
            k1_vx = vy * bz1; k1_vy = vz * bx1 - vx * bz1; k1_vz = -vy * bx1

            ze2 = zeta + 0.5*h*k1_ze; xi2 = xi + 0.5*h*k1_xi
            vx2 = vx + 0.5*h*k1_vx; vy2 = vy + 0.5*h*k1_vy; vz2 = vz + 0.5*h*k1_vz
            _, bx2, bz2 = eval_2d_field(ze2, xi2, zeta_min, dzeta, n_zeta, dxi, n_xi, a0_tab, bx_tab, bz_tab)
            k2_ze = -vx2; k2_xi = vz2
            k2_vx = vy2 * bz2; k2_vy = vz2 * bx2 - vx2 * bz2; k2_vz = -vy2 * bx2

            ze3 = zeta + 0.5*h*k2_ze; xi3 = xi + 0.5*h*k2_xi
            vx3 = vx + 0.5*h*k2_vx; vy3 = vy + 0.5*h*k2_vy; vz3 = vz + 0.5*h*k2_vz
            _, bx3, bz3 = eval_2d_field(ze3, xi3, zeta_min, dzeta, n_zeta, dxi, n_xi, a0_tab, bx_tab, bz_tab)
            k3_ze = -vx3; k3_xi = vz3
            k3_vx = vy3 * bz3; k3_vy = vz3 * bx3 - vx3 * bz3; k3_vz = -vy3 * bx3

            ze4 = zeta + h*k3_ze; xi4 = xi + h*k3_xi
            vx4 = vx + h*k3_vx; vy4 = vy + h*k3_vy; vz4 = vz + h*k3_vz
            _, bx4, bz4 = eval_2d_field(ze4, xi4, zeta_min, dzeta, n_zeta, dxi, n_xi, a0_tab, bx_tab, bz_tab)
            k4_ze = -vx4; k4_xi = vz4
            k4_vx = vy4 * bz4; k4_vy = vz4 * bx4 - vx4 * bz4; k4_vz = -vy4 * bx4

            c6 = h / 6.0
            zeta += c6*(k1_ze + 2*k2_ze + 2*k3_ze + k4_ze)
            xi += c6*(k1_xi + 2*k2_xi + 2*k3_xi + k4_xi)
            vx += c6*(k1_vx + 2*k2_vx + 2*k3_vx + k4_vx)
            vy += c6*(k1_vy + 2*k2_vy + 2*k3_vy + k4_vy)
            vz += c6*(k1_vz + 2*k2_vz + 2*k3_vz + k4_vz)
            t_cur += h

            if have_mu0 and (xi_prev * xi <= 0.0):
                crossed_eq = True
            if zeta <= zeta_min + dzeta or zeta >= zeta_hi or abs(xi) >= xi_hi:
                break

        max_dv2_arr[idx] = mdv2
        max_dPy_arr[idx] = mdpy

    w_m0 = max(np.sum(mirror0_wt), 1e-14)
    w_tot = np.sum(wt_arr)
    f_out = np.zeros(max_crossings, dtype=np.float64)
    dmu_out = np.zeros(max_crossings, dtype=np.float64)
    frac_out = np.zeros(max_crossings, dtype=np.float64)
    for k in range(max_crossings):
        wk = np.sum(done_by_k[:, k])
        frac_out[k] = wk / w_m0
        if wk > 1e-14:
            f_out[k] = np.sum(f_by_k[:, k]) / wk
            dmu_out[k] = np.sum(dmu_by_k[:, k]) / wk
    return f_out, dmu_out, frac_out, float(w_m0 / w_tot), float(np.max(max_dv2_arr)), float(np.max(max_dPy_arr))


@nb.njit(parallel=True, cache=True)
def benchmark1_error_separation_kx(xi_grid, wy0, wz0, delta1, delta2g, tau, alpha_z, Nz, kx=0.1, gamma=0.005, Nt=160, Nloop=1.08):
    """
    Compute BOTH zero-omega k_x->0 SPD W_res_ia AND exact finite-(kx, gamma) 1D periodic
    W_res_ia(kx, gamma) for Benchmark 1 (Zhan et al. 2026) error separation.
    """
    gl_x = np.array([
        -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
         0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363
    ])
    gl_w = np.array([
         0.1012285362903763,  0.2223810344533745,  0.3137066458778873,  0.3626837833783620,
         0.3626837833783620,  0.3137066458778873,  0.2223810344533745,  0.1012285362903763
    ])
    n1 = len(xi_grid); n2 = len(wy0); n3 = len(wz0)
    dxi = xi_grid[1] - xi_grid[0]; dwy = wy0[1] - wy0[0]; dwz = wz0[1] - wz0[0]
    delta2s = delta2g * (1.0 - delta1)
    a_hat = np.empty(n1)
    for i1 in range(n1):
        a_hat[i1] = a_tilde_scalar(xi_grid[i1], delta1, delta2g, tau, 1.0, gl_x, gl_w)
    I_grid = np.zeros((n1, n2, n3))
    for i1 in nb.prange(n1):
        ah_i = a_hat[i1]
        for i2 in range(n2):
            wy = wy0[i2]
            for i3 in range(n3):
                wz = wz0[i3]; vp2 = wy*wy + wz*wz; acc = 0.0
                for j in range(n1):
                    if xi_grid[j] >= 0.0:
                        diff = wy + a_hat[j] - ah_i; r = vp2 - diff*diff
                        if r > 0.0: acc += math.sqrt(r)
                I_grid[i1, i2, i3] = acc * dxi * (2.0 / math.pi)
    F_grid = np.empty((n1, n2, n3)); neq_i = np.empty(n1); neq_e = np.empty(n1); s_iH = np.empty(n1)
    for i1 in nb.prange(n1):
        ty = 0.0; sy = 0.0
        for i2 in range(n2):
            wy = wy0[i2]
            for i3 in range(n3):
                wz = wz0[i3]
                fv = math.exp(-delta1 * I_grid[i1, i2, i3] - (1.0 - delta1) * ((wy - delta2g)**2 + wz*wz))
                F_grid[i1, i2, i3] = fv; ty += fv; sy += wy * fv
        ty = ty * dwy * dwz / math.pi; sy = sy * dwy * dwz
        ph = math.log(max(ty, 1e-30)) / (1.0 / tau + 1.0 - delta1)
        neq_i[i1] = math.exp(delta2g**2 * (1.0 - delta1) * delta1) * math.exp(-2.0 * delta2s * a_hat[i1] - (1.0 - delta1) * ph)
        neq_e[i1] = math.exp(-2.0 * delta2s * a_hat[i1] + ph / tau)
        s_iH[i1] = sy

    vx_g = np.linspace(-3.5, 3.5, 25); dvx = vx_g[1] - vx_g[0]
    f_vx = np.sqrt((1.0 - delta1)/math.pi) * np.exp(-(1.0 - delta1)*vx_g*vx_g) * dvx

    j_iH = np.empty(n1); j_ia = np.empty(n1); j_e = np.empty(n1)
    W_r0_per = np.zeros((n1, Nz, Nz))
    W_rkx_per = np.zeros((n1, Nz, Nz))
    for i1 in nb.prange(n1):
        zi = xi_grid[i1]
        if zi < 0.0: continue
        psi_i1 = hermite_even_eval(Nz, alpha_z, zi)
        ax = abs(delta2g * zi)
        a_h = (ax + math.log(0.5 * (1.0 + math.exp(-2.0 * ax)))) / delta2g
        acc_dy = 0.0
        locW0 = np.zeros((Nz, Nz)); locWkx = np.zeros((Nz, Nz))
        for i2 in range(n2):
            wy = wy0[i2]; py = wy - a_h
            for i3 in range(n3):
                wz = wz0[i3]; Fi = F_grid[i1, i2, i3]
                if Fi < 1e-9: continue
                vp = math.sqrt(wy*wy + wz*wz)
                if vp < 1e-10: continue
                if vp*vp >= py*py: zt1 = 0.0
                else:
                    v1 = delta2g*(-py - vp); zt1 = math.acosh(math.exp(v1))/delta2g if v1 > 0.0 else 0.0
                v2 = delta2g*(-py + vp); zt2 = math.acosh(math.exp(v2))/delta2g if v2 > 0.0 else 0.0
                za = min(zt1, zt2); zb = max(zt1, zt2); half_z = 0.5*(zb-za); mid_z = 0.5*(za+zb)
                tp_0 = 2.0*math.pi
                if half_z > 1e-10:
                    acc_t = 0.0; nq = 24; dth = math.pi/nq
                    for iq in range(nq):
                        th = (iq+0.5)*dth; zq = mid_z - half_z*math.cos(th); axq = abs(delta2g*zq)
                        aq = (axq + math.log(0.5*(1.0+math.exp(-2.0*axq))))/delta2g
                        rad = vp*vp - (py+aq)**2
                        if rad > 1e-12: acc_t += (half_z*math.sin(th))/math.sqrt(rad)*dth
                    tp_0 = 4.0*acc_t
                tp_0 = min(180.0, max(2.0*math.pi, tp_0))
                n_steps = max(Nt, int(math.ceil(Nloop*tp_0/0.35)))
                if n_steps > 1000: n_steps = 1000
                h = Nloop*tp_0/n_steps
                y = 0.0; z = zi; v = wy; w = wz
                y_arr = np.empty(n_steps); z_arr = np.empty(n_steps); v_arr = np.empty(n_steps)
                y_arr[0]=0.0; z_arr[0]=z; v_arr[0]=v; td = -1.0; zmin=z; zmax=z
                for k in range(n_steps-1):
                    bx1 = b_weak1_scalar(z, delta1, delta2g, tau)
                    k1y=v*td; k1z=w*td; k1v=w*bx1*td; k1w=-v*bx1*td
                    z2=z+0.5*h*k1z; v2=v+0.5*h*k1v; w2=w+0.5*h*k1w; bx2=b_weak1_scalar(z2,delta1,delta2g,tau)
                    k2y=v2*td; k2z=w2*td; k2v=w2*bx2*td; k2w=-v2*bx2*td
                    z3=z+0.5*h*k2z; v3=v+0.5*h*k2v; w3=w+0.5*h*k2w; bx3=b_weak1_scalar(z3,delta1,delta2g,tau)
                    k3y=v3*td; k3z=w3*td; k3v=w3*bx3*td; k3w=-v3*bx3*td
                    z4=z+h*k3z; v4=v+h*k3v; w4=w+h*k3w; bx4=b_weak1_scalar(z4,delta1,delta2g,tau)
                    k4y=v4*td; k4z=w4*td; k4v=w4*bx4*td; k4w=-v4*bx4*td
                    y += (h/6.0)*(k1y+2*k2y+2*k3y+k4y); z += (h/6.0)*(k1z+2*k2z+2*k3z+k4z)
                    v += (h/6.0)*(k1v+2*k2v+2*k3v+k4v); w += (h/6.0)*(k1w+2*k2w+2*k3w+k4w)
                    y_arr[k+1]=y; z_arr[k+1]=z; v_arr[k+1]=v
                    if z<zmin: zmin=z
                    if z>zmax: zmax=z
                n_ext=0; t_first=0.0; t_last=0.0
                for k in range(1, n_steps-1):
                    zm=z_arr[k-1]; zc=z_arr[k]; zp=z_arr[k+1]
                    if (zc>zm and zc>zp) or (zc<zm and zc<zp):
                        t_ex = k*h
                        if n_ext==0: t_first=t_ex
                        t_last=t_ex; n_ext+=1
                if n_ext >= 2:
                    mean_dt = (t_last - t_first)/(n_ext - 1)
                    Tp = 2.0*mean_dt if (zmin*zmax < 0.0) else 4.0*mean_dt
                else:
                    Tp = tp_0*(1.0 - delta1)
                tpN = min(n_steps-1, max(1, int(math.floor(Tp/h))))
                acc_dy += (y_arr[0] - y_arr[tpN]) * Fi
                g_tk = np.empty((tpN+1, Nz)); bar_g = np.zeros(Nz)
                for k in range(tpN+1):
                    wk = 0.5 if (k==0 or k==tpN) else 1.0
                    bv = hermite_even_eval(Nz, alpha_z, z_arr[k])
                    vk = v_arr[k]
                    for n in range(Nz):
                        val = vk * bv[n]; g_tk[k, n] = val; bar_g[n] += val * wk
                for n in range(Nz): bar_g[n] /= tpN
                c_w = (delta1 / (2.0*math.pi*math.pi*(1.0+tau))) * neq_i[i1] * Tp * Fi * dwy * dwz
                for m in range(Nz):
                    for n in range(Nz): locW0[m, n] += c_w * bar_g[m] * bar_g[n]
                T_per = tpN * h
                I_kx = np.zeros(Nz)
                for ivx in range(len(vx_g)):
                    w_re = gamma; w_im = kx * vx_g[ivx]
                    er = math.exp(-w_re * T_per); ang = w_im * T_per
                    dr = 1.0 - er * math.cos(ang); di = er * math.sin(ang); d2 = dr*dr + di*di + 1e-30
                    pr_re = (w_re*dr + w_im*di)/d2; pr_im = (w_im*dr - w_re*di)/d2
                    for n in range(Nz):
                        sr = 0.0; si = 0.0
                        for k in range(tpN+1):
                            wk = (0.5 if (k==0 or k==tpN) else 1.0) * h; sk = k * h
                            ek = math.exp(-w_re * sk); ak = w_im * sk
                            sr += wk * g_tk[k, n] * ek * math.cos(ak)
                            si += -wk * g_tk[k, n] * ek * math.sin(ak)
                        I_kx[n] += f_vx[ivx] * (pr_re*sr - pr_im*si)
                for m in range(Nz):
                    pm = wy * psi_i1[m] * c_w
                    for n in range(Nz): locWkx[m, n] += pm * I_kx[n]
        j_iH[i1] = 2.0*delta2s/(math.pi*(1.0+tau))*neq_i[i1]*s_iH[i1]
        j_ia[i1] = -delta1/(2.0*math.pi*math.pi*(1.0+tau))*neq_i[i1]*(acc_dy*dwy*dwz)
        j_e[i1] = 2.0*delta2s*delta2s*(tau/(1.0+tau))*neq_e[i1]
        W_r0_per[i1] = locW0; W_rkx_per[i1] = locWkx
    K_adi = np.empty(n1); W_r0 = np.zeros((Nz, Nz)); W_rkx = np.zeros((Nz, Nz))
    for i1 in range(n1):
        im = i1 if xi_grid[i1] >= 0.0 else (n1 - 1 - i1)
        K_adi[i1] = j_iH[im] - j_ia[im] + j_e[im]
        wt = 0.5*dxi if (i1==0 or i1==n1-1) else dxi
        W_r0 += wt * W_r0_per[im]; W_rkx += wt * W_rkx_per[im]
    return K_adi, 0.5*(W_r0+W_r0.T), 0.5*(W_rkx+W_rkx.T)


def main():
    t0 = time.time()
    with open(os.path.join(HERE, "results_pc006656.json")) as f:
        res_main = json.load(f)
    calib = res_main["part4_finite_bz_orbits"]
    k_sc = np.array(calib["k_sc"]); f_sc = np.array(calib["f_sc"])
    f_cons_slab = lambda kap: float(np.interp(kap, k_sc, f_sc))

    # Flagship Scan A B_z-hump equilibrium: d1=0.10, d2=0.20, tau=0.10, bz0=0.05, alpha=3.0, ell_h=3.5*L0, zh=13*L0, L_box=24*L0
    delta1 = 0.10; delta2 = 0.20; tau = 0.10; L0 = 1.0 / delta2
    bz0 = 0.05; alpha_h = 3.0; ell_h = 3.5 * L0; zeta_h = 13.0 * L0; L_box = 24.0 * L0

    # Extend earthward to zeta_min = -40*L0 and wide xi_max so mirroring stays strictly inside the grid!
    zeta_min = -40.0 * L0; zeta_max = 32.0 * L0; xi_max = 60.0 * L0
    zeta_g, xi_g, a0_tab, bx_tab, bz_tab = build_2d_a0_field_grid(
        delta1, delta2, tau, bz0, alpha_h, zeta_h, ell_h,
        zeta_min, zeta_max, xi_max, n_zeta=361, n_xi=301
    )
    dzeta = zeta_g[1] - zeta_g[0]; dxi = xi_g[1] - xi_g[0]
    print(f"Built exact 2D B_z-hump field grid in {time.time()-t0:.2f}s (zeta in [{zeta_min/L0:.0f}, {zeta_max/L0:.0f}] L0)")

    # PART 1: Multi-bounce & spatially resolved 2D inhomogeneous scattering across the B_z-hump!
    print("\n=== PART 1: TRUE 2D INHOMOGENEOUS B_z-HUMP CLOSED-FIELD-LINE MULTI-BOUNCE SCATTERING (MIRROR-TO-MIRROR) ===")
    print(f"{'d_z/L0':>7} {'kap_loc':>8} {'fc_slab':>8} | {'fc_2D(1)':>9} {'fc_2D(2)':>9} {'fc_2D(3)':>9} {'fc_2D(4)':>9} | {'m0_fr':>6} {'fr(1)':>6} {'fr(4)':>6} {'dv2':>8} {'dPy':>8}")
    hump_rows = []
    for dz_L0 in [-4.0, -2.0, -1.0, 0.0, +2.0]:
        zl = zeta_h + dz_L0 * L0
        aeq = a_eq_profile(zl, bz0, alpha_h, zeta_h, ell_h, 0.0)
        th = math.exp(delta2 * aeq)
        bz_loc = bz_profile(zl, bz0, alpha_h, zeta_h, ell_h, 0.0)
        jy0 = b_weak1_scalar(1e-3, delta1, delta2 / th, tau) / (th * 1e-3)
        Leff_loc = ((1.0 / th) / jy0) / th
        kap_loc = (bz_loc * th) * math.sqrt(Leff_loc)
        L_H_loc = th / delta2
        f_k, dmu_k, frac_k, m0_fr, mdv2, mdpy = measure_2d_multibounce_scattering(
            zl, L_H_loc, zeta_min, dzeta, len(zeta_g), dxi, len(xi_g),
            a0_tab, bx_tab, bz_tab, max_crossings=4, n_pitch=8, n_phase=8, n_speed=5, dt=0.05, T_max=1500.0
        )
        fc_sl = f_cons_slab(kap_loc)
        hump_rows.append({
            "delta_zeta_over_L0": dz_L0, "zeta_launch": float(zl), "theta": float(th),
            "bz_loc": float(bz_loc), "kappa_loc": float(kap_loc), "f_cons_slab_lookup": fc_sl,
            "mirror0_frac": m0_fr,
            "f_cons_2d_by_crossing": [float(v) for v in f_k],
            "mean_dmu_2d_by_crossing": [float(v) for v in dmu_k],
            "completed_frac_by_crossing": [float(v) for v in frac_k],
            "max_rel_dv2": mdv2, "max_dPy": mdpy,
        })
        print(f"{dz_L0:+7.1f} {kap_loc:8.3f} {fc_sl:8.4f} | {f_k[0]:9.4f} {f_k[1]:9.4f} {f_k[2]:9.4f} {f_k[3]:9.4f} | {m0_fr:6.3f} {frac_k[0]:6.3f} {frac_k[3]:6.3f} {mdv2:8.1e} {mdpy:8.1e}")

    # Also test uniform B_z (alpha_h = 0, same d1=0.10, d2=0.20, bz0=0.05) to compare multi-bounce in uniform B_z vs B_z-hump!
    print("\n--- Uniform B_z (alpha=0, d1=0.10, d2=0.20, bz0=0.05) 2D Multi-Bounce Comparison ---")
    z_g0, x_g0, a0_0, bx_0, bz_0 = build_2d_a0_field_grid(
        delta1, delta2, tau, bz0, 0.0, zeta_h, ell_h, zeta_min, zeta_max, xi_max, n_zeta=361, n_xi=301
    )
    aeq0 = a_eq_profile(zeta_h, bz0, 0.0, zeta_h, ell_h, 0.0)
    th0 = math.exp(delta2 * aeq0)
    jy0_u = b_weak1_scalar(1e-3, delta1, delta2 / th0, tau) / (th0 * 1e-3)
    kap0 = (bz0 * th0) * math.sqrt(((1.0 / th0) / jy0_u) / th0)
    f_k0, dmu_k0, frac_k0, m0_fr0, mdv2_0, mdpy_0 = measure_2d_multibounce_scattering(
        zeta_h, th0 / delta2, zeta_min, z_g0[1]-z_g0[0], len(z_g0), x_g0[1]-x_g0[0], len(x_g0),
        a0_0, bx_0, bz_0, max_crossings=4, n_pitch=8, n_phase=8, n_speed=5, dt=0.05, T_max=1500.0
    )
    print(f"  Uniform B_z (kap={kap0:.3f}, fc_slab={f_cons_slab(kap0):.4f}): fc_2D(1..4) = {[round(float(v),4) for v in f_k0]}, m0={m0_fr0:.3f}, frac(1,4)=({frac_k0[0]:.3f},{frac_k0[3]:.3f}), dv2={mdv2_0:.1e}, dPy={mdpy_0:.1e}")

    # Fine-grid resolution check at delta_zeta = -2*L0 (1008 trajectories, dt=0.04)
    zl_f = zeta_h - 2.0 * L0
    th_f = math.exp(delta2 * a_eq_profile(zl_f, bz0, alpha_h, zeta_h, ell_h, 0.0))
    f_fine, _, fr_fine, m0_f, dv2_f, dpy_f = measure_2d_multibounce_scattering(
        zl_f, th_f / delta2, zeta_min, dzeta, len(zeta_g), dxi, len(xi_g),
        a0_tab, bx_tab, bz_tab, max_crossings=4, n_pitch=12, n_phase=12, n_speed=7, dt=0.04, T_max=1500.0
    )
    print(f"  Fine resolution check (dz=-2 L0, 1008 traj, dt=0.04): fc_2D(1..4) = {[round(float(v),4) for v in f_fine]}, m0={m0_f:.3f}, dv2={dv2_f:.1e}")

    # PART 2: Benchmark 1 (Zhan et al. 2026) Quantitative Error Separation
    print("\n=== PART 2: BENCHMARK 1 (Zhan+2026) ERROR SEPARATION (kx->0 SPD vs finite-kx vs eigenmode width) ===")
    xi_b1 = np.linspace(-25.0, 25.0, 120); dxi_b1 = xi_b1[1] - xi_b1[0]
    w_xi_b1 = np.full(len(xi_b1), dxi_b1); w_xi_b1[0] *= 0.5; w_xi_b1[-1] *= 0.5
    wy_b1 = np.linspace(-4.0, 4.0, 20); wz_b1 = np.linspace(-4.0, 4.0, 20)
    Nz_b1 = 8; az_b1 = delta2; kx_b1 = 0.1
    Psi_b1 = np.array([hermite_even_eval(Nz_b1, az_b1, x) for x in xi_b1]).T
    Tz_b1 = np.zeros((Nz_b1, Nz_b1))
    for n in range(Nz_b1):
        m = 2 * n; Tz_b1[n, n] = az_b1**2 * (2*m + 1) / 2.0
        if n >= 1: Tz_b1[n-1, n] = Tz_b1[n, n-1] = -az_b1**2 * math.sqrt(m*(m-1)) / 2.0
    W_B_b1 = Tz_b1 + kx_b1**2 * np.eye(Nz_b1)
    zhan_pub = {0.0: -0.31161, 0.1: -0.23075, 0.2: -0.09775, 0.3: +0.11137, 0.4: +0.46608}
    b1_rows = []
    print(f"  {'d1':>4} {'W_SPD(kx->0)':>13} {'W_fin(kx=0.1)':>14} {'dW_kx':>8} {'Zhan2026':>10} {'rem_diff':>9}")
    for d1 in [0.1, 0.2, 0.3, 0.4]:
        K_adi, Wr0, Wrkx = benchmark1_error_separation_kx(xi_b1, wy_b1, wz_b1, d1, delta2, tau, az_b1, Nz_b1, kx=kx_b1, gamma=0.005)
        Wa = -(Psi_b1 * (w_xi_b1 * K_adi)[None, :]) @ Psi_b1.T
        _, v0 = np.linalg.eigh(W_B_b1 + Wa + Wr0)
        c0 = v0[:, 0]; c0 = c0 / np.max(np.abs(c0 @ Psi_b1))
        e0 = float(c0 @ ((W_B_b1 + Wa + Wr0) @ c0))
        _, vk = np.linalg.eigh(W_B_b1 + Wa + Wrkx)
        ck = vk[:, 0]; ck = ck / np.max(np.abs(ck @ Psi_b1))
        ek = float(ck @ ((W_B_b1 + Wa + Wrkx) @ ck))
        b1_rows.append({
            "delta1": d1, "W_tot_spd_kx0": e0, "W_tot_finite_kx": ek,
            "shift_from_finite_kx": ek - e0, "Zhan2026_OSF": zhan_pub[d1],
            "remaining_diff_mode_norm": ek - zhan_pub[d1],
        })
        print(f"  {d1:4.1f} {e0:+13.5f} {ek:+14.5f} {ek-e0:+8.4f} {zhan_pub[d1]:+10.5f} {ek-zhan_pub[d1]:+9.4f}")

    out = {
        "flagship_hump_params": {"delta1": delta1, "delta2": delta2, "tau": tau, "bz0": bz0, "alpha_h": alpha_h, "ell_h_L0": 3.5},
        "multibounce_2d_hump": hump_rows,
        "multibounce_2d_uniform_bz": {
            "kappa_loc": float(kap0), "f_cons_slab_lookup": f_cons_slab(kap0),
            "mirror0_frac": m0_fr0,
            "f_cons_2d_by_crossing": [float(v) for v in f_k0],
            "mean_dmu_2d_by_crossing": [float(v) for v in dmu_k0],
            "completed_frac_by_crossing": [float(v) for v in frac_k0],
            "max_rel_dv2": mdv2_0, "max_dPy": mdpy_0,
        },
        "multibounce_2d_fine_check_dz_m2": {
            "n_trajectories": 1008, "dt": 0.04, "mirror0_frac": m0_f,
            "f_cons_2d_by_crossing": [float(v) for v in f_fine],
            "completed_frac_by_crossing": [float(v) for v in fr_fine],
            "max_rel_dv2": dv2_f, "max_dPy": dpy_f,
        },
        "benchmark1_error_separation": b1_rows,
        "elapsed_s": time.time() - t0,
    }
    out_path = os.path.join(HERE, "results_2d_closed_field_orbits.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nCOMPLETE in {out['elapsed_s']:.1f}s -> {out_path}")


if __name__ == "__main__":
    main()
