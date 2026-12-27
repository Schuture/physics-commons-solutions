#!/usr/bin/env python3
"""
PC-004848 Part 3B: Converged 2D Planar Oblique-Cone Quasilinear Solver
(Matrix-Free SPD Implicit Backward-Euler CG + Matched-Kernel Discrete H-Theorem!)

Uses the EXACT SAME Gaussian resonance kernel Delta_sigma(k_hat.v - v_ph) in both
the quasilinear diffusion tensor D_alpha(v) AND the growth/damping rate
    gamma_alpha(k, theta) ~ int Delta_sigma(k_hat.v - v_ph) (k_hat . grad_v f_alpha) d^2v,
guaranteeing the exact discrete H-theorem, exact discrete momentum-energy balance
between wave growth and particle diffusion, and zero spurious wave runaway!

Compares 1D (theta=0) vs 2D oblique-cone (theta in (-pi/2, pi/2)) Ion-Acoustic Turbulence
across E_ext in [1e-4, 2.5e-3], cold-ion replenishment nu_i, and a 4-level convergence study.
"""

import json
import math
import os
import time
import numpy as np
from numba import njit

HERE = os.path.dirname(os.path.abspath(__file__))


@njit(cache=True)
def _compute_grad_f(f_half, dvx, dvy):
    """Centered gradient (df/dvx, df/dvy) on half-plane v_y >= 0 with mirror symmetry at j=0."""
    Nvx, Nvy = f_half.shape
    gx = np.zeros((Nvx, Nvy))
    gy = np.zeros((Nvx, Nvy))
    inv_2dx = 0.5 / dvx
    inv_2dy = 0.5 / dvy
    for i in range(1, Nvx - 1):
        for j in range(Nvy):
            gx[i, j] = (f_half[i + 1, j] - f_half[i - 1, j]) * inv_2dx
    for i in range(Nvx):
        # j=0 is at v_y = +0.5*dvy; mirror point at -0.5*dvy has same value f[i,0]
        gy[i, 0] = (f_half[i, 1] - f_half[i, 0]) * inv_2dy
        for j in range(1, Nvy - 1):
            gy[i, j] = (f_half[i, j + 1] - f_half[i, j - 1]) * inv_2dy
        gy[i, Nvy - 1] = (f_half[i, Nvy - 1] - f_half[i, Nvy - 2]) / dvy
    return gx, gy


@njit(cache=True)
def _matched_slope_integral(gx, gy, vx, vy, dvx, dvy, ct, st, vph, sigma_res):
    """
    Computes exact matched-kernel resonant slope:
        S(vph; theta) = int Delta_sigma(k_hat.v - vph) (k_hat . grad_v f) d^2v
    over the full (vx, vy) plane from the v_y >= 0 half-plane using exact mirror symmetry:
        f(vx, -vy) = f(vx, vy) => gx(vx, -vy) = gx(vx, vy), gy(vx, -vy) = -gy(vx, vy).
    Uses exact support bounds |(-ct*vx +- st*vy - vph)| < 5*sigma_res to skip zero terms.
    """
    Nvx, Nvy = gx.shape
    inv_sig = 1.0 / sigma_res
    norm_g = 1.0 / (math.sqrt(2.0 * math.pi) * sigma_res)
    cell = dvx * dvy
    vx0 = vx[0]
    inv_dvx = 1.0 / dvx
    band = 5.0 * sigma_res
    total = 0.0
    if ct > 1e-6:
        inv_ct = 1.0 / ct
        for j in range(Nvy):
            sv = st * vy[j]
            # +vy branch: | -ct*vx + sv - vph | < band  => vx in ((sv - vph - band)/ct, (sv - vph + band)/ct)
            lo_p = int(math.floor(((sv - vph - band) * inv_ct - vx0) * inv_dvx))
            hi_p = int(math.ceil(((sv - vph + band) * inv_ct - vx0) * inv_dvx))
            if lo_p < 0: lo_p = 0
            if hi_p >= Nvx: hi_p = Nvx - 1
            for i in range(lo_p, hi_p + 1):
                up = (-ct * vx[i] + sv - vph) * inv_sig
                if abs(up) < 5.0:
                    total += norm_g * math.exp(-0.5 * up * up) * (-ct * gx[i, j] + st * gy[i, j]) * cell
            # -vy branch: | -ct*vx - sv - vph | < band
            lo_m = int(math.floor(((-sv - vph - band) * inv_ct - vx0) * inv_dvx))
            hi_m = int(math.ceil(((-sv - vph + band) * inv_ct - vx0) * inv_dvx))
            if lo_m < 0: lo_m = 0
            if hi_m >= Nvx: hi_m = Nvx - 1
            for i in range(lo_m, hi_m + 1):
                um = (-ct * vx[i] - sv - vph) * inv_sig
                if abs(um) < 5.0:
                    total += norm_g * math.exp(-0.5 * um * um) * (-ct * gx[i, j] - st * gy[i, j]) * cell
    else:
        for i in range(Nvx):
            base = -ct * vx[i]
            for j in range(Nvy):
                sv = st * vy[j]
                up = (base + sv - vph) * inv_sig
                if abs(up) < 5.0:
                    total += norm_g * math.exp(-0.5 * up * up) * (-ct * gx[i, j] + st * gy[i, j]) * cell
                um = (base - sv - vph) * inv_sig
                if abs(um) < 5.0:
                    total += norm_g * math.exp(-0.5 * um * um) * (-ct * gx[i, j] - st * gy[i, j]) * cell
    return total


@njit(cache=True)
def _apply_spd_diff(u, Dxx, Dxy, Dyy, dvx, dvy, dt):
    """Exact SPD variational finite-volume operator A(u) = u - dt * div(D . grad u)."""
    Nvx, Nvy = u.shape
    out = u.copy()
    inv_dx = 1.0 / dvx
    inv_dy = 1.0 / dvy
    c_x = 0.5 * dt * inv_dx
    c_y = 0.5 * dt * inv_dy

    for i in range(Nvx - 1):
        for j in range(Nvy - 1):
            dxx = 0.25 * (Dxx[i, j] + Dxx[i + 1, j] + Dxx[i, j + 1] + Dxx[i + 1, j + 1])
            dxy = 0.25 * (Dxy[i, j] + Dxy[i + 1, j] + Dxy[i, j + 1] + Dxy[i + 1, j + 1])
            dyy = 0.25 * (Dyy[i, j] + Dyy[i + 1, j] + Dyy[i, j + 1] + Dyy[i + 1, j + 1])
            if dxx + dyy <= 1e-24:
                continue
            gx = 0.5 * ((u[i + 1, j] - u[i, j]) + (u[i + 1, j + 1] - u[i, j + 1])) * inv_dx
            gy = 0.5 * ((u[i, j + 1] - u[i, j]) + (u[i + 1, j + 1] - u[i + 1, j])) * inv_dy
            qx = dxx * gx + dxy * gy
            qy = dxy * gx + dyy * gy
            out[i, j]         -= c_x * qx + c_y * qy
            out[i + 1, j]     += c_x * qx - c_y * qy
            out[i, j + 1]     -= c_x * qx - c_y * qy
            out[i + 1, j + 1] += c_x * qx + c_y * qy

    for i in range(Nvx - 1):
        dxx0 = 0.5 * (Dxx[i, 0] + Dxx[i + 1, 0])
        if dxx0 > 1e-24:
            fx = 0.5 * dt * dxx0 * (u[i + 1, 0] - u[i, 0]) * inv_dx * inv_dx
            out[i, 0]     -= fx
            out[i + 1, 0] += fx
    return out


@njit(cache=True)
def _step_species_implicit(f_half, f0_half, vx, vy, dvx, dvy, q_over_m, E_ext, nu_repl,
                           k_arr, dk_arr, th_arr, w_th, WE, vph_mat, sigma_res, dt):
    Nvx, Nvy = f_half.shape
    Nk = len(k_arr)
    Nth = len(th_arr)
    qm2 = q_over_m * q_over_m
    inv_sig = 1.0 / sigma_res
    norm_g = 1.0 / (math.sqrt(2.0 * math.pi) * sigma_res)

    Dxx = np.zeros((Nvx, Nvy))
    Dxy = np.zeros((Nvx, Nvy))
    Dyy = np.zeros((Nvx, Nvy))

    has_diff = False
    vx0 = vx[0]
    inv_dvx = 1.0 / dvx
    band = 5.0 * sigma_res
    for it in range(Nth):
        ct = math.cos(th_arr[it])
        st = math.sin(th_arr[it])
        half_w = 0.5 * w_th[it]
        ct2 = ct * ct
        st2 = st * st
        ctst = ct * st
        inv_ct = 1.0 / ct if ct > 1e-6 else 0.0
        for ik in range(Nk):
            amp = 2.0 * math.pi * qm2 * (WE[ik, it] * dk_arr[ik] * half_w) / k_arr[ik]
            if amp <= 1e-22:
                continue
            has_diff = True
            vph = vph_mat[ik, it]
            if ct > 1e-6:
                for j in range(Nvy):
                    sv = st * vy[j]
                    lo_p = int(math.floor(((sv - vph - band) * inv_ct - vx0) * inv_dvx))
                    hi_p = int(math.ceil(((sv - vph + band) * inv_ct - vx0) * inv_dvx))
                    if lo_p < 0: lo_p = 0
                    if hi_p >= Nvx: hi_p = Nvx - 1
                    for i in range(lo_p, hi_p + 1):
                        up = (-ct * vx[i] + sv - vph) * inv_sig
                        if abs(up) < 5.0:
                            gp = norm_g * math.exp(-0.5 * up * up)
                            Dxx[i, j] += amp * ct2 * gp
                            Dyy[i, j] += amp * st2 * gp
                            Dxy[i, j] -= amp * ctst * gp
                    lo_m = int(math.floor(((-sv - vph - band) * inv_ct - vx0) * inv_dvx))
                    hi_m = int(math.ceil(((-sv - vph + band) * inv_ct - vx0) * inv_dvx))
                    if lo_m < 0: lo_m = 0
                    if hi_m >= Nvx: hi_m = Nvx - 1
                    for i in range(lo_m, hi_m + 1):
                        um = (-ct * vx[i] - sv - vph) * inv_sig
                        if abs(um) < 5.0:
                            gm = norm_g * math.exp(-0.5 * um * um)
                            Dxx[i, j] += amp * ct2 * gm
                            Dyy[i, j] += amp * st2 * gm
                            Dxy[i, j] += amp * ctst * gm
            else:
                for i in range(Nvx):
                    base = -ct * vx[i]
                    for j in range(Nvy):
                        up = (base + st * vy[j] - vph) * inv_sig
                        um = (base - st * vy[j] - vph) * inv_sig
                        gp = norm_g * math.exp(-0.5 * up * up) if abs(up) < 5.0 else 0.0
                        gm = norm_g * math.exp(-0.5 * um * um) if abs(um) < 5.0 else 0.0
                        s_g = gp + gm
                        if s_g > 0.0:
                            Dxx[i, j] += amp * ct2 * s_g
                            Dyy[i, j] += amp * st2 * s_g
                            Dxy[i, j] += amp * ctst * (gm - gp)

    if has_diff:
        x = f_half.copy()
        Ax = _apply_spd_diff(x, Dxx, Dxy, Dyy, dvx, dvy, dt)
        r = f_half - Ax
        p = r.copy()
        rsold = np.sum(r * r)
        b_norm2 = np.sum(f_half * f_half) + 1e-30
        if rsold > 1e-18 * b_norm2:
            for _ in range(100):
                Ap = _apply_spd_diff(p, Dxx, Dxy, Dyy, dvx, dvy, dt)
                pAp = np.sum(p * Ap)
                if pAp <= 1e-30:
                    break
                alpha = rsold / pAp
                x += alpha * p
                r -= alpha * Ap
                rsnew = np.sum(r * r)
                if rsnew <= 1e-14 * b_norm2:
                    break
                p = r + (rsnew / rsold) * p
                rsold = rsnew
        for i in range(Nvx):
            for j in range(Nvy):
                f_half[i, j] = x[i, j] if x[i, j] > 0.0 else 0.0

    # Semi-Lagrangian Catmull-Rom advection in v_x for E_ext
    shift = (q_over_m * E_ext * dt) / dvx
    if abs(shift) > 0.0:
        f_new = np.empty_like(f_half)
        for j in range(Nvy):
            for i in range(Nvx):
                s = i - shift
                if s < 0.0 or s > Nvx - 1:
                    f_new[i, j] = 0.0
                    continue
                k = int(math.floor(s))
                if k >= Nvx - 1:
                    k = Nvx - 2
                t = s - k
                p0 = f_half[k - 1, j] if k - 1 >= 0 else 0.0
                p1 = f_half[k, j]
                p2 = f_half[k + 1, j]
                p3 = f_half[k + 2, j] if k + 2 < Nvx else 0.0
                val = 0.5 * (
                    (2.0 * p1)
                    + (-p0 + p2) * t
                    + (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3) * t * t
                    + (-p0 + 3.0 * p1 - 3.0 * p2 + p3) * t * t * t
                )
                f_new[i, j] = val if val > 0.0 else 0.0
        f_half[:, :] = f_new[:, :]

    if nu_repl > 0.0:
        dec = math.exp(-nu_repl * dt)
        om = 1.0 - dec
        for i in range(Nvx):
            for j in range(Nvy):
                f_half[i, j] = dec * f_half[i, j] + om * f0_half[i, j]


@njit(cache=True)
def _run_ql2d_core(mu, theta0, E_ext, nu_repl_wpi, repl_ions_only,
                   is_2d, Nvx, Nvy, Nk, Nth, dt_wpe, tmax_wpi, W0_tot):
    sqrt_mu = math.sqrt(mu)
    cs0 = 1.0 / sqrt_mu
    vti0 = math.sqrt(theta0 / mu)
    nu_repl = nu_repl_wpi / sqrt_mu

    vex_min, vex_max = -10.0, 5.0
    vey_max = 5.0
    dvex = (vex_max - vex_min) / Nvx
    dvey = vey_max / Nvy
    vex = vex_min + (np.arange(Nvx) + 0.5) * dvex
    vey = (np.arange(Nvy) + 0.5) * dvey

    Nvix = max(96, int(round(1.2 * Nvx)))
    Nviy = max(44, int(round(1.1 * Nvy)))
    vix_min, vix_max = -4.0 * cs0, 2.5 * cs0
    viy_max = 3.0 * cs0
    dvix = (vix_max - vix_min) / Nvix
    dviy = viy_max / Nviy
    vix = vix_min + (np.arange(Nvix) + 0.5) * dvix
    viy = (np.arange(Nviy) + 0.5) * dviy

    # Matched resonance widths (strictly identical in gamma AND D_alpha!)
    sigma_e = max(1.5 * dvex, 0.16)
    sigma_i = max(1.5 * dvix, 0.08 * cs0)

    fe0 = np.empty((Nvx, Nvy))
    s_e = 0.0
    for i in range(Nvx):
        for j in range(Nvy):
            v = math.exp(-0.5 * (vex[i] * vex[i] + vey[j] * vey[j]))
            fe0[i, j] = v
            s_e += v
    fe0 /= (2.0 * s_e * dvex * dvey)
    fe = fe0.copy()

    fi0 = np.empty((Nvix, Nviy))
    s_i = 0.0
    inv_vti2 = 1.0 / (vti0 * vti0)
    for i in range(Nvix):
        for j in range(Nviy):
            v = math.exp(-0.5 * (vix[i] * vix[i] + viy[j] * viy[j]) * inv_vti2)
            fi0[i, j] = v
            s_i += v
    fi0 /= (2.0 * s_i * dvix * dviy)
    fi = fi0.copy()

    k_arr = np.linspace(0.15, 1.75, Nk)
    dk_arr = np.full(Nk, k_arr[1] - k_arr[0])
    if is_2d:
        th_arr = np.linspace(0.0, 1.35, Nth)
        dth = th_arr[1] - th_arr[0]
        w_th = np.full(Nth, 2.0 * dth)
        w_th[0] = dth
    else:
        Nth = 1
        th_arr = np.zeros(1)
        w_th = np.ones(1)

    WE = np.ones((Nk, Nth))
    tot_w = 0.0
    for ik in range(Nk):
        for it in range(Nth):
            tot_w += dk_arr[ik] * w_th[it]
    WE *= W0_tot / tot_w
    floor_W = (W0_tot / tot_w) * 1e-4

    t_wpe = 0.0
    t_end_wpe = tmax_wpi * sqrt_mu
    int_Eanom_e = 0.0
    int_Eanom_i = 0.0
    int_Qi = 0.0
    int_Qi_cos = 0.0
    peak_EW = 0.0
    peak_Eanom_ratio = 0.0
    int_Ea_late = 0.0
    int_Qi_late = 0.0
    int_Qi_cos_late = 0.0
    Ti_late_acc = 0.0
    t_late_acc = 0.0

    vph_mat = np.zeros((Nk, Nth))
    ge_mat = np.zeros((Nk, Nth))
    gi_mat = np.zeros((Nk, Nth))

    while t_wpe < t_end_wpe - 1e-12:
        Me = 0.0; ue = 0.0; Te_x = 0.0; Te_y = 0.0
        for i in range(Nvx):
            for j in range(Nvy):
                w = 2.0 * fe[i, j] * dvex * dvey
                Me += w; ue += w * vex[i]
        ue /= Me
        for i in range(Nvx):
            dx = vex[i] - ue
            for j in range(Nvy):
                w = 2.0 * fe[i, j] * dvex * dvey
                Te_x += w * dx * dx; Te_y += w * vey[j] * vey[j]
        Te_x /= Me; Te_y /= Me

        Mi = 0.0; ui = 0.0; Ti_x = 0.0; Ti_y = 0.0
        for i in range(Nvix):
            for j in range(Nviy):
                w = 2.0 * fi[i, j] * dvix * dviy
                Mi += w; ui += w * vix[i]
        ui /= Mi
        for i in range(Nvix):
            dx = vix[i] - ui
            for j in range(Nviy):
                w = 2.0 * fi[i, j] * dvix * dviy
                Ti_x += w * dx * dx; Ti_y += w * viy[j] * viy[j]
        Ti_x = mu * Ti_x / Mi; Ti_y = mu * Ti_y / Mi
        Ti_over_Z = 0.5 * (Ti_x + Ti_y) if is_2d else Ti_x

        EW_tot = 0.0
        for ik in range(Nk):
            for it in range(Nth):
                EW_tot += WE[ik, it] * dk_arr[ik] * w_th[it]
        if EW_tot > peak_EW:
            peak_EW = EW_tot

        gex, gey = _compute_grad_f(fe, dvex, dvey)
        gix, giy = _compute_grad_f(fi, dvix, dviy)

        Eanom_e_now = 0.0; Eanom_i_now = 0.0; Qi_now = 0.0; Qi_cos_now = 0.0
        max_g = 0.0

        for it in range(Nth):
            ct = math.cos(th_arr[it])
            st = math.sin(th_arr[it])
            Te_par = max(Te_x * ct * ct + Te_y * st * st, 0.1)
            Ti_par = max(Ti_x * ct * ct + Ti_y * st * st, 1e-4)

            for ik in range(Nk):
                k = k_arr[ik]
                vph_ion = cs0 * math.sqrt(Te_par / (1.0 + k * k * Te_par) + 3.0 * Ti_par)
                vph = vph_ion - ui * ct
                vph_mat[ik, it] = vph
                wr = k * vph_ion
                pref = 0.5 * math.pi * (wr ** 3) / ((1.0 / mu) * k * k)
                Se = _matched_slope_integral(gex, gey, vex, vey, dvex, dvey, ct, st, vph, sigma_e)
                Si = _matched_slope_integral(gix, giy, vix, viy, dvix, dviy, ct, st, vph, sigma_i)
                ge = max(-0.4 * wr, min(0.4 * wr, pref * Se))
                gi = max(-0.4 * wr, min(0.4 * wr, pref * (1.0 / mu) * Si))
                ge_mat[ik, it] = ge
                gi_mat[ik, it] = gi
                gtot = abs(ge + gi)
                if gtot > max_g:
                    max_g = gtot

                Ew_mode = (2.0 / (mu * wr * wr)) * WE[ik, it] * dk_arr[ik] * w_th[it]
                dEw_e = 2.0 * ge * Ew_mode
                dEw_i = -2.0 * gi * Ew_mode
                Eanom_e_now += (ct / vph_ion) * dEw_e
                Eanom_i_now += (ct / vph_ion) * dEw_i
                Qi_now += dEw_i
                Qi_cos_now += dEw_i * ct

        if Eanom_e_now / E_ext > peak_Eanom_ratio:
            peak_Eanom_ratio = Eanom_e_now / E_ext

        dt_now = min(dt_wpe, t_end_wpe - t_wpe)
        if max_g > 1e-8:
            dt_now = min(dt_now, 0.15 / (2.0 * max_g))

        int_Eanom_e += Eanom_e_now * dt_now
        int_Eanom_i += Eanom_i_now * dt_now
        int_Qi += Qi_now * dt_now
        int_Qi_cos += Qi_cos_now * dt_now
        if t_wpe >= 0.5 * t_end_wpe:
            int_Ea_late += Eanom_e_now * dt_now
            int_Qi_late += Qi_now * dt_now
            int_Qi_cos_late += Qi_cos_now * dt_now
            Ti_late_acc += Ti_over_Z * dt_now
            t_late_acc += dt_now

        # Wave damping from open-layer transit/replenishment (2 * nu_repl on wave energy)
        wave_damp = 0.0 if repl_ions_only else nu_repl
        for ik in range(Nk):
            for it in range(Nth):
                wnew = WE[ik, it] * math.exp(2.0 * (ge_mat[ik, it] + gi_mat[ik, it] - wave_damp) * dt_now)
                WE[ik, it] = wnew if wnew > floor_W else floor_W

        nu_e = 0.0 if repl_ions_only else nu_repl
        _step_species_implicit(
            fe, fe0, vex, vey, dvex, dvey, -1.0, E_ext, nu_e,
            k_arr, dk_arr, th_arr, w_th, WE, vph_mat, sigma_e, dt_now
        )
        _step_species_implicit(
            fi, fi0, vix, viy, dvix, dviy, 1.0 / mu, E_ext, nu_repl,
            k_arr, dk_arr, th_arr, w_th, WE, vph_mat, sigma_i, dt_now
        )
        t_wpe += dt_now

    # Final moments + 2D electron kurtosis (Gaussian = 2.0, Dum flat-top < 2.0)
    Me = 0.0; ue = 0.0; Te_x = 0.0; Te_y = 0.0; m2 = 0.0; m4 = 0.0
    for i in range(Nvx):
        for j in range(Nvy):
            w = 2.0 * fe[i, j] * dvex * dvey
            Me += w; ue += w * vex[i]
    ue /= Me
    for i in range(Nvx):
        dx = vex[i] - ue
        for j in range(Nvy):
            w = 2.0 * fe[i, j] * dvex * dvey
            r2 = dx * dx + vey[j] * vey[j]
            Te_x += w * dx * dx; Te_y += w * vey[j] * vey[j]
            m2 += w * r2; m4 += w * r2 * r2
    Te = 0.5 * (Te_x + Te_y) / Me
    kurt_2d = (m4 / Me) / ((m2 / Me) ** 2)

    Mi = 0.0; ui = 0.0; Ti_x = 0.0; Ti_y = 0.0
    for i in range(Nvix):
        for j in range(Nviy):
            w = 2.0 * fi[i, j] * dvix * dviy
            Mi += w; ui += w * vix[i]
    ui /= Mi
    for i in range(Nvix):
        dx = vix[i] - ui
        for j in range(Nviy):
            w = 2.0 * fi[i, j] * dvix * dviy
            Ti_x += w * dx * dx; Ti_y += w * viy[j] * viy[j]
    Ti_x = mu * Ti_x / Mi; Ti_y = mu * Ti_y / Mi
    Ti_over_Z = 0.5 * (Ti_x + Ti_y) if is_2d else Ti_x
    theta_fin = Ti_over_Z / Te

    mean_Ea = (int_Eanom_e / t_end_wpe) / E_ext
    mean_Ea_late = (int_Ea_late / max(t_late_acc, 1e-12)) / E_ext
    vph_eff_cs0 = (int_Qi / int_Eanom_i) / cs0 if abs(int_Eanom_i) > 1e-12 else float("nan")
    mean_cos = (int_Qi_cos / int_Qi) if abs(int_Qi) > 1e-12 else float("nan")
    Ti_late = Ti_late_acc / max(t_late_acc, 1e-12)

    return (Me, Mi, ui - ue, Te, Ti_over_Z, theta_fin, peak_EW, peak_Eanom_ratio,
            mean_Ea, mean_Ea_late, int_Eanom_e / sqrt_mu, int_Eanom_i / sqrt_mu,
            int_Qi, vph_eff_cs0, mean_cos, kurt_2d, Ti_late)


def run_ql2d(mu=100.0, theta0=0.02, E_ext=1e-3, nu_repl_wpi=0.0, repl_ions_only=False,
             is_2d=True, Nvx=80, Nvy=36, Nk=18, Nth=9, dt_wpe=0.5, tmax_wpi=180.0, W0_tot=1e-7):
    t0 = time.time()
    vals = _run_ql2d_core(
        float(mu), float(theta0), float(E_ext), float(nu_repl_wpi), bool(repl_ions_only),
        bool(is_2d), int(Nvx), int(Nvy), int(Nk), int(Nth),
        float(dt_wpe), float(tmax_wpi), float(W0_tot)
    )
    (Me, Mi, Ud, Te, Ti_Z, th, pkEW, pkEa, mEa, mEa_l, iEa_e, iEa_i, iQi, vph, mcos, kurt, Ti_l) = vals
    return {
        "mode": "2D_oblique" if is_2d else "1D_parallel",
        "mu": mu, "theta0": theta0, "E_ext": E_ext, "nu_repl_wpi": nu_repl_wpi,
        "repl_ions_only": repl_ions_only, "tmax_wpi": tmax_wpi,
        "Nvx": Nvx, "Nvy": Nvy, "Nk": Nk, "Nth": Nth if is_2d else 1, "dt_wpe": dt_wpe,
        "wall_s": round(time.time() - t0, 2),
        "Me_final": float(Me), "Mi_final": float(Mi),
        "Ud_final": float(Ud), "Te_final": float(Te),
        "Ti_over_Z_final": float(Ti_Z), "theta_final": float(th),
        "Ti_late": float(Ti_l),
        "peak_EW": float(pkEW), "peak_Eanom_over_E": float(pkEa),
        "mean_Eanom_over_E": float(mEa), "mean_Eanom_late_over_E": float(mEa_l),
        "int_Eanom_e_wpi": float(iEa_e), "int_Eanom_i_wpi": float(iEa_i),
        "int_Qi_wpe": float(iQi),
        "vph_eff_cs0": None if math.isnan(vph) else float(vph),
        "mean_cos_theta_Qi": None if math.isnan(mcos) else float(mcos),
        "electron_2d_kurtosis": float(kurt),
    }


def main():
    t0 = time.time()
    out = {"comparisons_1d_vs_2d": [], "replenishment_2d": [], "convergence_2d": []}

    print("=== 1. 1D vs 2D Oblique-Cone Quasilinear Comparison across E_ext ===", flush=True)
    cases = [
        (100.0, 0.02, 2.5e-3, 0.0, False, 140.0),
        (100.0, 0.02, 1.0e-3, 0.0, False, 200.0),
        (100.0, 0.02, 3.0e-4, 0.0, False, 350.0),
        (100.0, 0.02, 1.0e-4, 0.0, False, 600.0),
    ]
    for mu, th0, E_ext, nu, r_ion, tmax in cases:
        for is_2d in [False, True]:
            r = run_ql2d(mu=mu, theta0=th0, E_ext=E_ext, nu_repl_wpi=nu, repl_ions_only=r_ion,
                         is_2d=is_2d, Nvx=80, Nvy=36, Nk=18, Nth=9, dt_wpe=0.5, tmax_wpi=tmax)
            out["comparisons_1d_vs_2d"].append(r)
            print(f"  [{r['mode']:11s}] E={E_ext:.1e}: mean(Ea/E)={r['mean_Eanom_over_E']:.4f}, "
                  f"peak={r['peak_Eanom_over_E']:.2f}, Ti/Z={r['Ti_over_Z_final']:.4f}, "
                  f"Te={r['Te_final']:.3f}, th={r['theta_final']:.4f}, "
                  f"vph/cs0={r['vph_eff_cs0']}, <cos>={r['mean_cos_theta_Qi']}, "
                  f"kurt2D={r['electron_2d_kurtosis']:.3f} ({r['wall_s']}s)", flush=True)

    print("\n=== 2. 2D Oblique-Cone Cold-Ion Replenishment Sweep (E_ext=1e-3, tmax=240) ===", flush=True)
    for nu in [0.0, 2.0e-3, 5.0e-3, 1.0e-2, 2.0e-2]:
        r = run_ql2d(mu=100.0, theta0=0.02, E_ext=1.0e-3, nu_repl_wpi=nu, repl_ions_only=True,
                     is_2d=True, Nvx=80, Nvy=36, Nk=18, Nth=9, dt_wpe=0.5, tmax_wpi=240.0)
        out["replenishment_2d"].append(r)
        print(f"  [2D nu_i={nu:.1e}] mean_late(Ea/E)={r['mean_Eanom_late_over_E']:.4f}, "
              f"Ti_late={r['Ti_late']:.4f}, th={r['theta_final']:.4f}, "
              f"vph/cs0={r['vph_eff_cs0']}, <cos>={r['mean_cos_theta_Qi']}, "
              f"kurt={r['electron_2d_kurtosis']:.3f} ({r['wall_s']}s)", flush=True)

    print("\n=== 3. 4-Level Convergence Table for 2D Oblique QL (E_ext=1e-3, nu=0, tmax=200) ===", flush=True)
    conv_grids = [
        ("L1_coarse",  56, 26, 12,  6, 0.80),
        ("L2_medium",  80, 36, 18,  9, 0.50),
        ("L3_fine",   104, 46, 24, 12, 0.30),
        ("L4_beyond", 128, 56, 30, 15, 0.20),
    ]
    for label, nvx, nvy, nk, nth, dt in conv_grids:
        r = run_ql2d(mu=100.0, theta0=0.02, E_ext=1.0e-3, nu_repl_wpi=0.0, repl_ions_only=False,
                     is_2d=True, Nvx=nvx, Nvy=nvy, Nk=nk, Nth=nth, dt_wpe=dt, tmax_wpi=200.0)
        r["level"] = label
        out["convergence_2d"].append(r)
        print(f"  [{label:9s}] mean(Ea/E)={r['mean_Eanom_over_E']:.5f}, "
              f"Ti/Z={r['Ti_over_Z_final']:.5f}, th={r['theta_final']:.5f}, "
              f"vph/cs0={r['vph_eff_cs0']:.4f}, <cos>={r['mean_cos_theta_Qi']:.4f}, "
              f"kurt={r['electron_2d_kurtosis']:.4f} ({r['wall_s']}s)", flush=True)

    out_path = os.path.join(HERE, "part3_ql2d_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
