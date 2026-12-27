#!/usr/bin/env python3
"""2D Cartesian asymmetric Greenland Ice Sheet (GrIS) SIA + dEBM-simple cross-check.

Validates whether 2D geometry (2:1 N-S elongation, 60-82N latitude insolation gradient,
warmer SW margin, elevated East Greenland mountain rim, low central basin) preserves
the qualitative and quantitative overshoot (P, D) boundary behavior of the 1D axisymmetric
multi-physics ensemble.
"""
import math
import time
import json
import numpy as np
from numba import njit
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gris_pde import (
    RHO_I, RHO_W, RHO_FW, RHO_M, G, L_M, SEC_YR, A_OCEAN,
    calov_greve, precompute_insol
)


def build_2d_greenland(nx=33, ny=57):
    """Build idealized asymmetric Greenland domain: x in [-640, 640] km, y in [-1120, 1120] km."""
    x = np.linspace(-6.4e5, 6.4e5, nx)
    y = np.linspace(-11.2e5, 11.2e5, ny)
    dx = x[1] - x[0]
    dy = y[1] - y[0]
    X, Y = np.meshgrid(x, y, indexing='ij')
    Xk = X / 1e3
    Yk = Y / 1e3
    # Elongated Greenland-like land mask (area ~1.71e6 km^2, wider in north, tapering south)
    width = 560.0 + 110.0 * (Yk / 1000.0) - 90.0 * (Yk / 1000.0) ** 2
    width = np.clip(width, 220.0, 600.0)
    r_ell = np.sqrt((Xk / width) ** 2 + (Yk / 1040.0) ** 2)
    land = r_ell <= 1.0
    # Unloaded bedrock: East rim (x > 250 km) higher (~1000 m), SW lower (~300 m), depressed interior (~450 m)
    east_rim = 650.0 * np.exp(-((Xk - 0.72 * width) / 140.0) ** 2) * (r_ell < 1.08)
    west_rim = 300.0 * np.exp(-((Xk + 0.72 * width) / 140.0) ** 2) * (r_ell < 1.08) * (0.5 + 0.5 * np.tanh((Yk + 200.0) / 300.0))
    basin = 450.0 - 100.0 * np.exp(-((Xk / 250.0) ** 2 + (Yk / 550.0) ** 2))
    shelf = -900.0 * 0.5 * (1.0 + np.tanh((r_ell - 1.02) / 0.06))
    b_eq0 = basin + east_rim + west_rim + shelf
    # Latitude 60N to 82N
    lat_2d = 71.0 + 11.0 * (Yk / 1120.0)
    # Sea-level summer temperature: warmest in SW (+8.0 C), coldest in N (+1.5 C)
    T_sl0 = 4.6 - 2.9 * (Yk / 1040.0) - 0.9 * (Xk / 500.0) + 1.2 * (r_ell ** 1.5)
    # Seasonal half-amplitude
    A_seas = 13.5 + 2.0 * (Yk / 1120.0)
    # Precip at sea-level reference: wetter SE (+0.85 m/yr), drier N/interior (+0.36 m/yr)
    P0 = 0.42 + 0.35 * np.exp(-((Xk - 220.0) / 320.0) ** 2 - ((Yk + 500.0) / 500.0) ** 2) \
             + 0.16 * np.exp(-((Xk + 320.0) / 280.0) ** 2 - ((Yk + 200.0) / 550.0) ** 2)
    return x, y, dx, dy, land, b_eq0, lat_2d, T_sl0, A_seas, P0, r_ell


@njit
def compute_smb_2d(H, b, dt_jja, d_ann, T_sl0, T_cal, A_seas, P0,
                   ratio_w_s, lapse, gamma_p, albedo_ice, albedo_snow,
                   itm_c1, itm_c2, sigma_d, q_arr, quot_arr, cos_arr, lat_factor):
    nx, ny = H.shape
    smb = np.zeros((nx, ny))
    n_sub = len(q_arr)
    dt_sub = SEC_YR / n_sub
    inv_lm = 1.0 / (RHO_FW * L_M)
    amp_anom = 0.5 * (ratio_w_s - 1.0) * dt_jja
    for i in range(nx):
        for j in range(ny):
            s = b[i, j] + H[i, j]
            if s < 0.0:
                s = 0.0
            T_jja = T_sl0[i, j] + T_cal - lapse * (s * 1e-3) + dt_jja
            T_ann = T_jja - A_seas[i, j] + 0.5 * (ratio_w_s - 1.0) * dt_jja
            p_ann = P0[i, j] * math.exp(gamma_p * (d_ann - lapse * (s * 1e-3)))
            p_sub = p_ann / n_sub
            snow = 0.0
            acc_tot = 0.0
            runoff = 0.0
            tau_a = 0.57 + 3.7e-5 * s
            if tau_a > 0.75:
                tau_a = 0.75
            for k in range(n_sub):
                Tk = T_ann + (A_seas[i, j] - amp_anom) * cos_arr[k]
                if Tk <= 0.0:
                    fs = 1.0
                elif Tk >= 2.0:
                    fs = 0.0
                else:
                    fs = 0.5 * (2.0 - Tk)
                ak = p_sub * fs
                acc_tot += ak
                if cos_arr[k] < 0.0:
                    snow += ak
            for k in range(n_sub):
                Tk = T_ann + (A_seas[i, j] - amp_anom) * cos_arr[k]
                if Tk <= 0.0:
                    fs = 1.0
                elif Tk >= 2.0:
                    fs = 0.0
                else:
                    fs = 0.5 * (2.0 - Tk)
                if cos_arr[k] >= 0.0:
                    snow += p_sub * fs
                melt_k = 0.0
                if Tk >= -6.5 and quot_arr[k] > 1e-9:
                    Teff = calov_greve(sigma_d, Tk)
                    if Teff < 1e-4:
                        Teff = 0.0
                    alb = albedo_snow if snow > 0.05 else albedo_ice
                    if H[i, j] < 1e-3:
                        alb = 0.20
                    q_loc = q_arr[k] * lat_factor[i, j]
                    for _it in range(2):
                        m_w = quot_arr[k] * dt_sub * inv_lm * (tau_a * (1.0 - alb) * q_loc + itm_c2 + itm_c1 * Teff)
                        if m_w < 0.0:
                            m_w = 0.0
                        melt_k = m_w * (RHO_FW / RHO_I)
                        if H[i, j] >= 1e-3:
                            alb_n = albedo_snow - 790.0 * (m_w * RHO_FW / dt_sub)
                            if snow <= 0.02 and melt_k > snow:
                                alb_n = albedo_ice
                            if alb_n < albedo_ice:
                                alb_n = albedo_ice
                            if alb_n > albedo_snow:
                                alb_n = albedo_snow
                            alb = alb_n
                if Tk <= -4.5:
                    rf = 1.0
                elif Tk >= 4.85:
                    rf = 0.0
                else:
                    rf = (4.85 - Tk) / 9.35
                if melt_k > snow:
                    snow = 0.0
                else:
                    snow -= melt_k
                runoff += melt_k * (1.0 - rf)
            val = acc_tot - runoff
            if val < -15.0:
                val = -15.0
            elif val > 3.0:
                val = 3.0
            smb[i, j] = val
    return smb


@njit
def run_2d(H0, b0, b_eq0, land, dx, dy, dt_yr, gmt_series,
           T_sl0, T_cal, A_seas, P0, lat_factor,
           a_jja, ratio_w_s, lapse, gamma_p, gamma_sia, tau_gia_yr,
           albedo_ice, albedo_snow, itm_c1, itm_c2, sigma_d,
           q_arr, quot_arr, cos_arr):
    """Explicit CFL-substepped 2D SIA (Mahaffy staggered grid) + ELRA GIA."""
    nx, ny = H0.shape
    H = H0.copy()
    b = b0.copy()
    n_steps = len(gmt_series)
    decay_gia = math.exp(-dt_yr / tau_gia_yr)
    inv_dx = 1.0 / dx
    inv_dy = 1.0 / dy
    area_cell = dx * dy
    for n in range(n_steps):
        dgmt = gmt_series[n] - 0.5
        dt_jja = a_jja * dgmt
        d_ann = 0.5 * (1.0 + ratio_w_s) * a_jja * dgmt
        smb = compute_smb_2d(
            H, b, dt_jja, d_ann, T_sl0, T_cal, A_seas, P0,
            ratio_w_s, lapse, gamma_p, albedo_ice, albedo_snow,
            itm_c1, itm_c2, sigma_d, q_arr, quot_arr, cos_arr, lat_factor
        )
        # Adaptive sub-stepping for explicit 2D SIA stability
        t_rem = dt_yr * SEC_YR
        while t_rem > 0.0:
            s = b + H
            d_max = 1e-6
            # Compute staggered diffusivities Dx (nx-1, ny) and Dy (nx, ny-1)
            Dx = np.zeros((nx - 1, ny))
            Dy = np.zeros((nx, ny - 1))
            for i in range(nx - 1):
                for j in range(ny):
                    hm = 0.5 * (H[i, j] + H[i + 1, j])
                    if hm > 1.0:
                        dsx = (s[i + 1, j] - s[i, j]) * inv_dx
                        # Cross slope at x-staggered interface
                        if 0 < j < ny - 1:
                            dsy = 0.25 * (s[i, j + 1] - s[i, j - 1] + s[i + 1, j + 1] - s[i + 1, j - 1]) * inv_dy
                        else:
                            dsy = 0.0
                        g2 = dsx * dsx + dsy * dsy
                        if g2 < 1e-14:
                            g2 = 1e-14
                        dval = gamma_sia * (hm ** 5) * g2
                        if dval > 200.0:
                            dval = 200.0
                        Dx[i, j] = dval
                        if dval > d_max:
                            d_max = dval
            for i in range(nx):
                for j in range(ny - 1):
                    hm = 0.5 * (H[i, j] + H[i, j + 1])
                    if hm > 1.0:
                        dsy = (s[i, j + 1] - s[i, j]) * inv_dy
                        if 0 < i < nx - 1:
                            dsx = 0.25 * (s[i + 1, j] - s[i - 1, j] + s[i + 1, j + 1] - s[i - 1, j + 1]) * inv_dx
                        else:
                            dsx = 0.0
                        g2 = dsx * dsx + dsy * dsy
                        if g2 < 1e-14:
                            g2 = 1e-14
                        dval = gamma_sia * (hm ** 5) * g2
                        if dval > 200.0:
                            dval = 200.0
                        Dy[i, j] = dval
                        if dval > d_max:
                            d_max = dval
            dt_cfl = 0.20 * min(dx * dx, dy * dy) / d_max
            dt_sub = t_rem if t_rem < dt_cfl else dt_cfl
            # Cap min substep for safety (0.05 yr)
            if dt_sub < 0.05 * SEC_YR and t_rem > 0.05 * SEC_YR:
                dt_sub = 0.05 * SEC_YR
            dt_sub_yr = dt_sub / SEC_YR
            H_new = H.copy()
            for i in range(1, nx - 1):
                for j in range(1, ny - 1):
                    if not land[i, j]:
                        H_new[i, j] = 0.0
                        continue
                    fx_p = Dx[i, j] * (s[i + 1, j] - s[i, j]) * inv_dx
                    fx_m = Dx[i - 1, j] * (s[i, j] - s[i - 1, j]) * inv_dx
                    fy_p = Dy[i, j] * (s[i, j + 1] - s[i, j]) * inv_dy
                    fy_m = Dy[i, j - 1] * (s[i, j] - s[i, j - 1]) * inv_dy
                    divq = (fx_p - fx_m) * inv_dx + (fy_p - fy_m) * inv_dy
                    hn = H[i, j] + dt_sub * divq + dt_sub_yr * smb[i, j]
                    if hn < 0.0:
                        hn = 0.0
                    elif b[i, j] < 0.0 and hn < -(RHO_W / RHO_I) * b[i, j]:
                        hn = 0.0
                    H_new[i, j] = hn
            H = H_new
            t_rem -= dt_sub
        # ELRA GIA update
        for i in range(nx):
            for j in range(ny):
                b_eq = b_eq0[i, j] - (RHO_I / RHO_M) * H[i, j]
                b[i, j] = b_eq + (b[i, j] - b_eq) * decay_gia
    vol = 0.0
    for i in range(nx):
        for j in range(ny):
            vol += H[i, j] * area_cell
    return vol * (RHO_I / RHO_W) / A_OCEAN, H, b


def parabolic_overshoot(P, D, T_stab, T_target=1.5, dt_yr=20.0, t_end=30000.0):
    t_ramp = 50.0
    t_cool = max(50.0, 50.0 * (T_target - T_stab))
    n_tot = int(round((t_ramp + D + t_cool + t_end) / dt_yr))
    t = np.arange(n_tot) * dt_yr
    gmt = np.full(n_tot, T_stab)
    # Ramp 0.5 -> 1.5
    m1 = t < t_ramp
    gmt[m1] = 0.5 + (T_target - 0.5) * (t[m1] / t_ramp)
    # Parabolic overshoot above 1.5 for duration D
    m2 = (t >= t_ramp) & (t < t_ramp + D)
    u = (t[m2] - t_ramp) / max(D, 1e-6)
    gmt[m2] = T_target + 4.0 * (P - T_target) * u * (1.0 - u)
    # Linear return 1.5 -> T_stab
    m3 = (t >= t_ramp + D) & (t < t_ramp + D + t_cool)
    gmt[m3] = T_target + (T_stab - T_target) * ((t[m3] - t_ramp - D) / t_cool)
    return gmt


def main():
    t0 = time.time()
    x, y, dx, dy, land, b_eq0, lat_2d, T_sl0, A_seas, P0, r_ell = build_2d_greenland(nx=25, ny=45)
    # Mild latitude insolation scaling relative to 71N (mean JJA TOA factor)
    lat_factor = np.clip(1.0 - 0.008 * (lat_2d - 71.0), 0.85, 1.15)
    q_arr, quot_arr, cos_arr = precompute_insol(71.0, 12)
    gamma_sia = 2.0 * 3.0 * 2.4e-24 * ((RHO_I * G) ** 3) / 5.0
    a_jja = 1.19; ratio_w_s = 1.61; lapse = 6.0; gamma_p = 0.036
    T_cal = 1.80
    H_init = np.where(land, 2600.0 * np.sqrt(np.maximum(0.0, 1.0 - r_ell ** 2)), 0.0)
    b_init = b_eq0 - (RHO_I / RHO_M) * H_init
    # Spin up 20 kyr
    v0, H_eq, b_eq = run_2d(
        H_init, b_init, b_eq0, land, dx, dy, 20.0, np.full(1000, 0.5),
        T_sl0, T_cal, A_seas, P0, lat_factor,
        a_jja, ratio_w_s, lapse, gamma_p, gamma_sia, 3000.0,
        0.47, 0.82, 20.0, -50.0, 5.0, q_arr, quot_arr, cos_arr
    )
    print(f"2D GrIS (25x45, dx={dx/1e3:.0f}km): V0={v0:.2f} m SLE, Hmax={H_eq.max():.0f} m ({time.time()-t0:.1f}s)")
    # Equilibrium curve (30 kyr)
    eq_curve = {}
    for dj in [0.0, 0.5, 1.0, 1.4, 1.8, 2.2, 2.6, 3.0]:
        vf, Hf, _ = run_2d(
            H_eq, b_eq, b_eq0, land, dx, dy, 20.0, np.full(1500, 0.5 + dj / a_jja),
            T_sl0, T_cal, A_seas, P0, lat_factor,
            a_jja, ratio_w_s, lapse, gamma_p, gamma_sia, 3000.0,
            0.47, 0.82, 20.0, -50.0, 5.0, q_arr, quot_arr, cos_arr
        )
        # Check S vs N asymmetric retreat!
        s_vol = Hf[:, :22].sum() / max(H_eq[:, :22].sum(), 1e-6)
        n_vol = Hf[:, 22:].sum() / max(H_eq[:, 22:].sum(), 1e-6)
        eq_curve[f'{dj:.1f}'] = {'V_sle': round(float(vf), 2), 'S_frac': round(float(s_vol), 2), 'N_frac': round(float(n_vol), 2)}
        print(f"  dT_JJA={dj:.1f} C -> V={vf:.2f} m SLE (South={s_vol:.2f}, North={n_vol:.2f})")

    # Representative overshoot (P, D, T_stab) matrix
    ov_res = []
    for T_stab in [0.5, 1.0, 1.5]:
        for P in [2.5, 3.5, 4.5, 6.0]:
            for D in [200.0, 500.0, 1000.0, 2000.0, 4000.0]:
                gmt = parabolic_overshoot(P, D, T_stab, dt_yr=20.0, t_end=30000.0)
                vf, Hf, _ = run_2d(
                    H_eq, b_eq, b_eq0, land, dx, dy, 20.0, gmt,
                    T_sl0, T_cal, A_seas, P0, lat_factor,
                    a_jja, ratio_w_s, lapse, gamma_p, gamma_sia, 3000.0,
                    0.47, 0.82, 20.0, -50.0, 5.0, q_arr, quot_arr, cos_arr
                )
                ov_res.append({'T_stab': T_stab, 'P': P, 'D': D, 'V_final': round(float(vf), 3),
                               'tipped_025': bool(vf < 0.25 * v0), 'tipped_080': bool(vf < 0.80 * v0)})
    print(f"Finished 2D overshoot checks ({len(ov_res)} runs) in {time.time()-t0:.1f}s")
    out = {'grid': [25, 45], 'dx_km': dx / 1e3, 'dy_km': dy / 1e3, 'T_cal': T_cal, 'V0_sle': float(v0),
           'Hmax_m': float(H_eq.max()), 'eq_curve': eq_curve, 'overshoots': ov_res}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'gris_2d_check.json')
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)

if __name__ == '__main__':
    main()
