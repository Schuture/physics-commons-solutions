#!/usr/bin/env python3
"""Suite 1: Full 2D variable-viscosity thermochemical Stokes plume-swell simulations.

Computes steady-state and transient buoyancy decay times tau = B / Q_B directly from
matched (plume - reference) 2D Stokes convection runs across:
  - asthenospheric viscosity eta_a (conductive -> SSC transition)
  - plate velocity U (Poiseuille -> Couette transition)
  - seafloor age / lid thickness h_L (on-ridge, young ocean, old ocean, continental/cratonic)
  - ridge proximity x_r (on-ridge vs near-ridge vs intraplate)
  - compositional melt-depletion buoyancy fraction f_c (kappa_C = 0)
  - rheology (isoviscous, Newtonian T+z dependent, composite diffusion+dislocation creep)
  - growing plume flux & shut-off decay (tau_off vs tau_ss)
  - numerical convergence (grid, dt, domain Lx and H, plus one finer level beyond relied on)
"""
import argparse
import csv
import json
import os
import time
import numpy as np
import scipy.sparse.linalg as spla
from scipy.special import erf

from stokes2d import (
    MYR, YR,
    build_stokes_matrix, solve_stokes, compute_normal_stress_top,
    advect_tvd_2d, build_diffusion_lu, diffuse_implicit, interp_eta_corners,
)

# Physical constants (matching Hoggard et al. 2020)
RHO_A = 3200.0     # kg/m^3
RHO_W = 1000.0     # kg/m^3
ALPHA = 3.0e-5     # K^-1
G = 9.81           # m/s^2
KAPPA = 1.0e-6     # m^2/s
TM = 1350.0        # K (potential temperature excess over surface T=0)


def bg_temp(z, age_myr=80.0, cont_hL_km=None):
    """Initial/inflow background geotherm T_bg(z)."""
    if cont_hL_km is not None:
        hL = cont_hL_km * 1e3
        return TM * np.minimum(1.0, z / hL)
    if age_myr <= 0.0:
        return np.full_like(z, TM, dtype=float)
    return TM * erf(z / (2.0 * np.sqrt(KAPPA * age_myr * MYR)))


def compute_viscosity(T, z_grid, u, w, dx, dz, eta_a, b_T=12.0, b_z=2.0,
                      eta_min_fac=0.05, eta_max_fac=1e3, eta_floor=2e18,
                      isoviscous=False, composite_disl=False, edot_ref=1e-14, n_disl=3.5):
    """Compute cell-center viscosity eta_n(T, z, edot_II)."""
    if isoviscous:
        return np.full_like(T, eta_a, dtype=float)
    arg = np.clip(-b_T * (T - TM) / TM + b_z * (z_grid / 400e3), -30.0, 30.0)
    eta_diff = eta_a * np.exp(arg)
    if composite_disl and u is not None and w is not None:
        # Second invariant of strain rate tensor at cell centers
        exx = (u[1:, :] - u[:-1, :]) / dx
        ezz = (w[:, 1:] - w[:, :-1]) / dz
        # Corner shear strain rate averaged to centers
        du_dz = np.zeros((u.shape[0], u.shape[1] + 1))
        du_dz[:, 1:-1] = (u[:, 1:] - u[:, :-1]) / dz
        dw_dx = np.zeros((w.shape[0] + 1, w.shape[1]))
        dw_dx[1:-1, :] = (w[1:, :] - w[:-1, :]) / dx
        exz_c = 0.5 * (du_dz + dw_dx)
        exz = 0.25 * (exz_c[:-1, :-1] + exz_c[1:, :-1] + exz_c[:-1, 1:] + exz_c[1:, 1:])
        edot_ii = np.sqrt(0.5 * (exx**2 + ezz**2) + exz**2) + 1e-22
        eta_disl = eta_diff * (edot_ii / edot_ref)**((1.0 - n_disl) / n_disl)
        eta_eff = 1.0 / (1.0 / eta_diff + 1.0 / eta_disl)
    else:
        eta_eff = eta_diff
    lo = max(eta_min_fac * eta_a, eta_floor) if eta_a >= eta_floor else eta_min_fac * eta_a
    return np.clip(eta_eff, lo, eta_max_fac * eta_a)


def run_case(cfg, save_field_path=None, verbose=False):
    """Run one matched (plume - no-plume reference) 2D Stokes convection experiment."""
    t_wall0 = time.time()
    name = cfg["name"]
    mode = cfg.get("mode", "intraplate")  # 'intraplate' or 'ridge'
    Lx = cfg.get("Lx_km", 4500.0) * 1e3
    H = cfg.get("H_km", 400.0) * 1e3
    nx = cfg.get("nx", 144)
    nz = cfg.get("nz", 48)
    dx, dz = Lx / nx, H / nz

    xc = (np.arange(nx) + 0.5) * dx
    xf = np.arange(nx + 1) * dx
    zc = (np.arange(nz) + 0.5) * dz
    Xc, Zc = np.meshgrid(xc, zc, indexing="ij")

    eta_a = cfg.get("eta_a", 3e19)
    b_T = cfg.get("b_T", 12.0)
    b_z = cfg.get("b_z", 2.0)
    eta_max_fac = cfg.get("eta_max_fac", 1e3)
    eta_min_fac = cfg.get("eta_min_fac", 0.05)
    isoviscous = cfg.get("isoviscous", False)
    composite_disl = cfg.get("composite_disl", False)
    edot_ref = cfg.get("edot_ref", 1e-14)

    U_cmyr = cfg.get("U_cmyr", 4.0)
    U = U_cmyr * 1e-2 / YR
    age_myr = cfg.get("age_myr", 80.0)
    cont_hL_km = cfg.get("cont_hL_km", None)

    dT_p = cfg.get("dT_p", 180.0)
    w0_cmyr = cfg.get("w0_cmyr", 2.0)
    w0 = w0_cmyr * 1e-2 / YR
    sigma_p = cfg.get("sigma_p_km", 55.0) * 1e3
    xp = cfg.get("xp_km", 1000.0) * 1e3
    xr = cfg.get("xr_km", Lx / 2.0 / 1e3) * 1e3  # ridge x for mode='ridge'
    wr = cfg.get("wr_km", 80.0) * 1e3
    fc = cfg.get("fc", 0.0)  # compositional buoyancy fraction of total conduit flux
    t_end = cfg.get("t_end_myr", 120.0) * MYR
    dt_max = cfg.get("dt_max_myr", 0.5) * MYR
    cfl = cfg.get("cfl", 0.42)
    n_sub = cfg.get("n_sub", 4)
    dT_trig = cfg.get("dT_trig", 10.0)
    ref_every = cfg.get("ref_every", 10)
    growth_mode = cfg.get("growth_mode", "const")  # 'const', 'grow_2p5x', 'shutoff'
    shutoff_myr = cfg.get("shutoff_myr", 80.0)
    z_sw = cfg.get("z_sw_km", 250.0) * 1e3
    rho_i = cfg.get("rho_i", RHO_W)
    h_thr = cfg.get("h_thr_m", 100.0)
    init_pert_off = cfg.get("init_pert_off", False)

    # Conduit profile: keep total density deficit drho_tot = RHO_A * ALPHA * dT_p constant across fc!
    dT_eff = dT_p * (1.0 - fc)
    # beta_c * C_p = ALPHA * dT_p * fc (define C_p = 1.0)
    beta_c = ALPHA * dT_p * fc
    prof = np.exp(-0.5 * ((xc - xp) / sigma_p)**2)
    prof_mask = np.where(np.abs(xc - xp) <= 3.5 * sigma_p, prof, 0.0)
    # Smooth conduit injection profile (upward => w < 0) with ZERO-NET-FLUX uniform return
    # across z=H outside the conduit (eliminates artificial horizontal pipe-pressure artifact!)
    w_bot_raw = -w0 * prof_mask
    amb_mask = ~ (prof_mask > 0.0)
    if mode == "ridge":
        w_return = 0.0  # ridge naturally splits laterally with open_both
    else:
        w_return = -float(np.sum(w_bot_raw)) / max(int(np.sum(amb_mask)), 1)
    w_bot_p = w_bot_raw + np.where(amb_mask, w_return, 0.0)
    w_bot_r = np.zeros(nx)

    # Initial & boundary temperature profiles
    if mode == "ridge":
        bc_mode = "open_both"
        u_top = U * np.tanh((xf - xr) / wr)
        u_left = None
        # Analytical spreading-ridge plate cooling initial geotherm
        age_x = np.maximum(np.abs(Xc - xr) / max(U, 1e-12) / MYR, 0.5)
        T_init = np.minimum(TM, TM * erf(Zc / (2.0 * np.sqrt(KAPPA * age_x * MYR))))
        T_left = T_init[0, :].copy()
        T_right = T_init[-1, :].copy()
        bc_left, bc_right = "neumann", "neumann"
    else:
        bc_mode = "open_right" if U > 0 else "open_both"
        u_top = np.full(nx + 1, U)
        T1d = bg_temp(zc, age_myr=age_myr, cont_hL_km=cont_hL_km)
        # Couette background inflow at x=0 (smooth decay to 0 at bottom z=H)
        u_left = U * (1.0 - zc / H)
        T_init = np.broadcast_to(T1d[None, :], (nx, nz)).copy()
        T_left = T1d.copy()
        T_right = T1d.copy()
        bc_left = "dirichlet" if bc_mode == "open_right" else "neumann"
        bc_right = "neumann"

    T_top = np.zeros(nx)
    T_bot_r = np.full(nx, TM)
    C_zero_x = np.zeros(nx)
    C_zero_z = np.zeros(nz)

    # Initial states for plume (p) and reference (r)
    Tp = T_init.copy()
    Tr = T_init.copy()
    Cp = np.zeros((nx, nz))
    # Initialize velocities as None (first Picard pass uses diffusion creep only)
    up, wp, pp = None, None, None
    ur, wr_, pr = None, None, None

    # Track cumulative fluxes and diagnostics
    t = 0.0
    dt = min(dt_max, 0.25 * MYR)
    lu_d = build_diffusion_lu(nx, nz, dx, dz, KAPPA, dt, bc_left=bc_left, bc_right=bc_right)

    # Reference run can stop updating Stokes if strictly 1D stationary? No, keep identical steps for exact cancellation!
    hist = []
    cum_QB = 0.0
    cum_loss_surf = 0.0
    cum_loss_bot = 0.0
    cum_loss_lat = 0.0
    step = 0
    is_picard_conv = 1
    B_off_int = 0.0
    B_at_shutoff = None
    last_diag = -1.0

    # Keep track of Stokes subcycling & reference updates
    lu_iso_r = None
    stokes_cnt = 0
    sub_cnt = 999
    Tp_stokes = Tp.copy()
    last_ffac = -1.0
    n_stokes_solves = 0
    while t < t_end - 1e-6 * MYR:
        # Time-dependent plume flux factor
        t_myr = t / MYR
        if growth_mode == "const":
            flux_fac = 1.0
        elif growth_mode == "grow_2p5x":
            # Smooth exponential 2.5x growth over 70 Myr, normalized to 1.0 at t=70 Myr (t_end=70 or 100)
            gam = np.log(2.5) / 70.0
            flux_fac = np.exp(gam * (t_myr - 70.0))
        elif growth_mode == "shutoff":
            flux_fac = 1.0 if t_myr < shutoff_myr else 0.0
        else:
            raise ValueError(f"Unknown growth_mode={growth_mode}")

        w_bot_now = w_bot_p * flux_fac
        T_bot_p = TM + dT_eff * (prof_mask if flux_fac > 0 else 0.0)
        C_bot_p = prof_mask if flux_fac > 0 else np.zeros(nx)

        # Solve Stokes for plume when subcycle limit reached, T drifted, or flux_fac changed
        need_stokes = (
            up is None
            or sub_cnt >= n_sub
            or abs(flux_fac - last_ffac) > 1e-4
            or float(np.max(np.abs(Tp - Tp_stokes))) > dT_trig
        )
        if need_stokes:
            n_pic = 3 if (composite_disl and not isoviscous) else 1
            for pic in range(n_pic):
                eta_np = compute_viscosity(
                    Tp, Zc, up, wp, dx, dz, eta_a, b_T=b_T, b_z=b_z,
                    eta_min_fac=eta_min_fac, eta_max_fac=eta_max_fac,
                    isoviscous=isoviscous, composite_disl=composite_disl, edot_ref=edot_ref
                )
                eta_sp = interp_eta_corners(eta_np)
                buoy_wp = np.zeros((nx, nz + 1))
                buoy_wp[:, 1:-1] = RHO_A * G * (
                    ALPHA * 0.5 * ((Tp[:, :-1] - Tr[:, :-1]) + (Tp[:, 1:] - Tr[:, 1:]))
                    + beta_c * 0.5 * (Cp[:, :-1] + Cp[:, 1:])
                )
                up_new, wp_new, pp = solve_stokes(
                    nx, nz, dx, dz, eta_np, eta_sp, buoy_wp, bc_mode=bc_mode,
                    u_top=u_top, u_left=u_left, w_bot=w_bot_now
                )
                if pic > 0 and up is not None:
                    rel = np.linalg.norm(up_new - up) / max(np.linalg.norm(up_new), 1e-18)
                    up, wp = up_new, wp_new
                    if rel < 2e-3:
                        break
                else:
                    up, wp = up_new, wp_new

            # Solve Stokes for reference (no plume) periodically (evolves very slowly!)
            if ur is None or (not isoviscous and stokes_cnt % ref_every == 0):
                eta_nr = compute_viscosity(
                    Tr, Zc, ur, wr_, dx, dz, eta_a, b_T=b_T, b_z=b_z,
                    eta_min_fac=eta_min_fac, eta_max_fac=eta_max_fac,
                    isoviscous=isoviscous, composite_disl=composite_disl, edot_ref=edot_ref
                )
                eta_sr = interp_eta_corners(eta_nr)
                buoy_wr = np.zeros((nx, nz + 1))
                ur, wr_, pr = solve_stokes(
                    nx, nz, dx, dz, eta_nr, eta_sr, buoy_wr, bc_mode=bc_mode,
                    u_top=u_top, u_left=u_left, w_bot=w_bot_r
                )
            Tp_stokes = Tp.copy()
            last_ffac = flux_fac
            sub_cnt = 0
            stokes_cnt += 1
            n_stokes_solves += 1
        sub_cnt += 1

        # Adaptive CFL timestep (capped at dt_max and end time)
        vmax_x = max(float(np.max(np.abs(up))), float(np.max(np.abs(ur))), 1e-12)
        vmax_z = max(float(np.max(np.abs(wp))), float(np.max(np.abs(wr_))), 1e-12)
        dt_cfl = cfl / (vmax_x / dx + vmax_z / dz)
        dt_new = min(dt_max, dt_cfl, t_end - t)
        if dt_new <= 0:
            break
        if abs(dt_new - dt) / max(dt, 1e-30) > 0.02 or dt_new < dt:
            dt = dt_new
            lu_d = build_diffusion_lu(nx, nz, dx, dz, KAPPA, dt, bc_left=bc_left, bc_right=bc_right)

        # Advect + diffuse T_p, T_r, and advect C_p (kappa_C = 0)
        Tp, ap = advect_tvd_2d(Tp, up, wp, dx, dz, dt, T_top, T_bot_p, T_left, T_right,
                               neumann_left=(bc_left == "neumann"), neumann_right=True)
        Tp, cp = diffuse_implicit(Tp, lu_d, nx, nz, dx, dz, KAPPA, dt, T_top, T_bot_p,
                                  phi_left=T_left, phi_right=T_right, bc_left=bc_left, bc_right=bc_right)

        Tr, ar = advect_tvd_2d(Tr, ur, wr_, dx, dz, dt, T_top, T_bot_r, T_left, T_right,
                               neumann_left=(bc_left == "neumann"), neumann_right=True)
        Tr, cr = diffuse_implicit(Tr, lu_d, nx, nz, dx, dz, KAPPA, dt, T_top, T_bot_r,
                                  phi_left=T_left, phi_right=T_right, bc_left=bc_left, bc_right=bc_right)

        if fc > 0.0:
            Cp, ac = advect_tvd_2d(Cp, up, wp, dx, dz, dt, C_zero_x, C_bot_p, C_zero_z, C_zero_z,
                                   neumann_left=(bc_left == "neumann"), neumann_right=True)
            Cp = np.maximum(Cp, 0.0)
        else:
            ac = (0.0, 0.0, 0.0, 0.0)

        # Exact EXCESS buoyancy budget relative to ambient mantle temperature TM (kg / (m s))
        # Using (T - TM) cancels background enthalpy w_bot * TM and u_out * TM exactly by div(u)=0!
        fac_T = RHO_A * ALPHA
        fac_C = RHO_A * beta_c
        conduit_cells = prof_mask > 0.0
        # Net mass fluxes INTO domain on each face (m^2/s)
        m_in_bot = float(-np.sum(wp[:, -1]) * dx)
        m_in_left_p = float(np.sum(up[0, :]) * dz)
        m_in_right_p = float(-np.sum(up[-1, :]) * dz)
        m_in_left_r = float(np.sum(ur[0, :]) * dz)
        m_in_right_r = float(-np.sum(ur[-1, :]) * dz)
        # Advective excess thermal influx at bottom conduit (relative to TM)
        # Split bottom advective flux into conduit (prof_mask > 0) vs ambient return (prof_mask == 0)
        fz_bot_p = wp[:, -1] * np.where(wp[:, -1] <= 0.0, T_bot_p, Tp[:, -1])
        fz_bot_exc_p = fz_bot_p - wp[:, -1] * TM
        QB_adv_T = float(-fac_T * np.sum(fz_bot_exc_p[conduit_cells]) * dx)
        loss_bot_adv = float(fac_T * np.sum(fz_bot_exc_p[~conduit_cells]) * dx)
        QB_adv_C = float(fac_C * ac[1])
        QB_adv_in = float(QB_adv_T + QB_adv_C)
        # Conductive flux split: conduit cells -> QB_cond_in; ambient bottom -> loss_bot_amb
        cond_bot_p = KAPPA * (T_bot_p - Tp[:, -1]) / (0.5 * dz) * dx
        cond_bot_r = KAPPA * (T_bot_r - Tr[:, -1]) / (0.5 * dz) * dx
        QB_cond_in = float(fac_T * np.sum(cond_bot_p[conduit_cells] - cond_bot_r[conduit_cells]))
        loss_bot_amb = float(-fac_T * np.sum(cond_bot_p[~conduit_cells] - cond_bot_r[~conduit_cells]) + loss_bot_adv)
        loss_surf = float(-fac_T * ((ap[0] - ar[0]) + (cp[0] - cr[0])))
        loss_lat_T = -fac_T * (
            ((ap[2] - TM * m_in_left_p) - (ar[2] - TM * m_in_left_r))
            + ((ap[3] - TM * m_in_right_p) - (ar[3] - TM * m_in_right_r))
            + (cp[2] - cr[2]) + (cp[3] - cr[3])
        )
        loss_lat = float(loss_lat_T - fac_C * (ac[2] + ac[3]))

        if growth_mode == "shutoff":
            pass
        # Also include compositional bottom return outflow if any
        if fc > 0.0:
            fc_bot_out = float(fac_C * np.sum(wp[~conduit_cells, -1] * np.where(wp[~conduit_cells, -1] > 0, Cp[~conduit_cells, -1], 0.0)) * dx)
            QB_adv_C = float(fac_C * ac[1] + fc_bot_out)
            QB_adv_in = float(QB_adv_T + QB_adv_C)
            loss_bot_amb += fc_bot_out

        cum_QB += (QB_adv_in + QB_cond_in) * dt
        cum_loss_surf += loss_surf * dt
        cum_loss_bot += loss_bot_amb * dt
        cum_loss_lat += loss_lat * dt

        t += dt
        step += 1

        # Shut-off integral tracking
        theta = Tp - Tr
        rho_ex = RHO_A * (ALPHA * theta + beta_c * Cp)
        B_tot = float(np.sum(rho_ex) * dx * dz)
        if growth_mode == "shutoff" and t / MYR >= shutoff_myr:
            if B_at_shutoff is None:
                B_at_shutoff = B_tot
            B_off_int += B_tot * dt

        # Diagnostics every ~2 Myr
        if t / MYR - last_diag >= 2.0 or t >= t_end - 1e-6 * MYR:
            last_diag = t / MYR
            B_T = float(np.sum(RHO_A * ALPHA * theta) * dx * dz)
            B_C = float(np.sum(RHO_A * beta_c * Cp) * dx * dz)
            sw_mask = zc <= z_sw
            B_sw = float(np.sum(rho_ex[:, sw_mask]) * dx * dz)
            # Dynamic topography from top normal stress (relative to reference)
            szz_p = compute_normal_stress_top(nx, dz, eta_np, wp, pp)
            szz_r = compute_normal_stress_top(nx, dz, eta_nr, wr_, pr)
            dszz = szz_p - szz_r
            # Remove far-field pressure shift if open_both
            h_dyn = -dszz / ((RHO_A - rho_i) * G)
            B_dyn = float(np.sum(-dszz / G) * dx)
            # Isostatic swell height profile and >100m thresholded buoyancy
            h_iso = np.sum(rho_ex, axis=1) * dz / (RHO_A - rho_i)
            B_thr = float(np.sum(np.where(h_iso > h_thr, h_iso, 0.0)) * (RHO_A - rho_i) * dx)

            # Effective plume-layer thickness d_eff and average horizontal speed ratio beta = u_eff/U
            pos_th = np.maximum(theta, 0.0)
            # Exclude conduit column itself (|x-xp| < 2*sigma_p)
            far_m = np.abs(xc - xp) > 2.5 * sigma_p
            if np.sum(pos_th[far_m, :]) > 1e-6:
                wt = pos_th[far_m, :]
                z_mean = float(np.sum(wt * zc[None, :]) / np.sum(wt))
                z_std = float(np.sqrt(np.sum(wt * (Zc[far_m, :] - z_mean)**2) / np.sum(wt)))
                d_eff_km = 2.0 * np.sqrt(3.0) * z_std / 1e3  # uniform-layer equivalent thickness
                uc_p = 0.5 * (up[:-1, :] + up[1:, :])
                u_plume_avg = float(np.sum(wt * uc_p[far_m, :]) / np.sum(wt))
                # Excess downstream speed relative to plate
                beta_u = u_plume_avg / U if U > 0 else np.nan
            else:
                z_mean = 0.0
                d_eff_km = 0.0
                u_plume_avg = 0.0
                beta_u = np.nan

            # Instantaneous buoyancy influx & loss rates
            QB_now = QB_adv_in + QB_cond_in
            loss_tot = loss_surf + loss_bot_amb + loss_lat
            tau_ss = (B_tot / QB_now / MYR) if QB_now > 1e-12 else np.nan
            tau_T_ss = (B_T / max(QB_adv_T + QB_cond_in, 1e-12) / MYR) if (1.0 - fc) > 1e-6 else np.nan
            tau_sw = (B_sw / QB_now / MYR) if QB_now > 1e-12 else np.nan
            tau_dyn = (B_dyn / QB_now / MYR) if QB_now > 1e-12 else np.nan
            tau_thr = (B_thr / QB_now / MYR) if QB_now > 1e-12 else np.nan
            tau_loss = (B_tot / loss_tot / MYR) if loss_tot > 1e-12 else np.nan
            f_surf = loss_surf / loss_tot if loss_tot > 1e-12 else np.nan
            f_bot = loss_bot_amb / loss_tot if loss_tot > 1e-12 else np.nan
            f_lat = loss_lat / loss_tot if loss_tot > 1e-12 else np.nan

            # Detect SSC intensity: rms vertical velocity of (wp - wr_) outside conduit
            dwc = 0.5 * ((wp[:, :-1] - wr_[:, :-1]) + (wp[:, 1:] - wr_[:, 1:]))
            w_ssc_cmyr = float(np.sqrt(np.mean(dwc[far_m, :]**2)) * YR * 100.0) if np.any(far_m) else 0.0
            # Cumulative budget residual
            cons_err = abs(cum_QB - (cum_loss_surf + cum_loss_bot + cum_loss_lat + B_tot)) / max(cum_QB, 1e-12)
            # Peak swell height
            h_max_m = float(np.max(h_iso))
            h_dyn_max_m = float(np.max(h_dyn))
            # Check upstream stagnation distance (where u_plume reverses against U)
            hist.append({
                "t_myr": round(t / MYR, 3),
                "QB_kg_ms": QB_now,
                "B_tot": B_tot,
                "B_T": B_T,
                "B_C": B_C,
                "B_sw": B_sw,
                "B_dyn": B_dyn,
                "B_thr": B_thr,
                "tau_ss": tau_ss,
                "tau_T_ss": tau_T_ss,
                "tau_sw": tau_sw,
                "tau_dyn": tau_dyn,
                "tau_thr": tau_thr,
                "tau_loss": tau_loss,
                "f_surf": f_surf,
                "f_bot": f_bot,
                "f_lat": f_lat,
                "d_eff_km": d_eff_km,
                "z_mean_km": z_mean / 1e3,
                "u_plume_cmyr": u_plume_avg * YR * 100.0,
                "beta_u": beta_u,
                "w_ssc_cmyr": w_ssc_cmyr,
                "h_max_m": h_max_m,
                "h_dyn_max_m": h_dyn_max_m,
                "cons_err": cons_err,
            })

    # Time-average over final 20% (handles unsteady SSC oscillations cleanly!)
    t_win = 0.8 * (t_end / MYR)
    tail = [r for r in hist if r["t_myr"] >= t_win] or hist[-1:]
    def avg(k):
        vals = [r[k] for r in tail if r[k] is not None and np.isfinite(r[k])]
        return float(np.mean(vals)) if vals else float("nan")
    def std(k):
        vals = [r[k] for r in tail if r[k] is not None and np.isfinite(r[k])]
        return float(np.std(vals)) if len(vals) > 1 else 0.0

    # Effective dimensionless numbers
    QB_avg = avg("QB_kg_ms")
    Pi_2d = (QB_avg * G) / (eta_a * max(U, 1e-12)**2) if U > 0 else float("inf")
    d_m = avg("d_eff_km") * 1e3
    Ra_d = (RHO_A * G * ALPHA * dT_p * d_m**3) / (KAPPA * eta_a) if d_m > 0 else 0.0

    summary = {
        "name": name,
        "mode": mode,
        "Lx_km": Lx / 1e3,
        "H_km": H / 1e3,
        "nx": nx,
        "nz": nz,
        "dx_km": dx / 1e3,
        "dz_km": dz / 1e3,
        "dt_max_myr": dt_max / MYR,
        "steps": step,
        "wall_s": round(time.time() - t_wall0, 2),
        "eta_a": eta_a,
        "U_cmyr": U_cmyr,
        "age_myr": age_myr,
        "cont_hL_km": cont_hL_km if cont_hL_km is not None else "",
        "xp_km": xp / 1e3,
        "xr_km": xr / 1e3,
        "fc": fc,
        "dT_p": dT_p,
        "w0_cmyr": w0_cmyr,
        "isoviscous": isoviscous,
        "composite_disl": composite_disl,
        "growth_mode": growth_mode,
        "t_end_myr": t_end / MYR,
        "QB_avg": QB_avg,
        "tau_ss": avg("tau_ss"),
        "tau_ss_std": std("tau_ss"),
        "tau_ss_end": hist[-1]["tau_ss"],
        "tau_T_ss": avg("tau_T_ss"),
        "tau_sw": avg("tau_sw"),
        "tau_dyn": avg("tau_dyn"),
        "tau_thr": avg("tau_thr"),
        "tau_loss": avg("tau_loss"),
        "tau_off": (B_off_int / B_at_shutoff / MYR) if (B_at_shutoff and B_at_shutoff > 0) else float("nan"),
        "f_surf": avg("f_surf"),
        "f_bot": avg("f_bot"),
        "f_lat": avg("f_lat"),
        "d_eff_km": avg("d_eff_km"),
        "z_mean_km": avg("z_mean_km"),
        "u_plume_cmyr": avg("u_plume_cmyr"),
        "beta_u": avg("beta_u"),
        "w_ssc_cmyr": avg("w_ssc_cmyr"),
        "h_max_m": avg("h_max_m"),
        "h_dyn_max_m": avg("h_dyn_max_m"),
        "cons_err": hist[-1]["cons_err"],
        "n_stokes": n_stokes_solves,
        "Pi_2d": Pi_2d,
        "Ra_d": Ra_d,
    }
    if save_field_path is not None:
        np.savez_compressed(
            save_field_path,
            xc=xc, zc=zc, theta=Tp - Tr, Cp=Cp,
            up=up, wp=wp, ur=ur, wr=wr_,
            h_iso=np.sum(RHO_A * (ALPHA * (Tp - Tr) + beta_c * Cp), axis=1) * dz / (RHO_A - rho_i),
            h_dyn=-(compute_normal_stress_top(nx, dz, eta_np, wp, pp)
                    - compute_normal_stress_top(nx, dz, eta_nr, wr_, pr)) / ((RHO_A - rho_i) * G),
        )
    if verbose:
        print(f"[{name}] steps={step:4d} wall={summary['wall_s']:5.1f}s "
              f"tau_ss={summary['tau_ss']:6.2f}±{summary['tau_ss_std']:4.2f} "
              f"tau_sw={summary['tau_sw']:5.1f} tau_dyn={summary['tau_dyn']:5.1f} "
              f"tau_thr={summary['tau_thr']:5.1f} tau_loss={summary['tau_loss']:5.1f} "
              f"f(s/b/l)={summary['f_surf']:.2f}/{summary['f_bot']:.2f}/{summary['f_lat']:.2f} "
              f"d={summary['d_eff_km']:5.1f}km beta={summary['beta_u']:4.2f} "
              f"w_ssc={summary['w_ssc_cmyr']:4.2f} Ra_d={summary['Ra_d']:.0f} "
              f"cons={summary['cons_err']:.2e}")
    return summary, hist


def get_suite_configs():
    base = dict(
        mode="intraplate", Lx_km=4500.0, H_km=400.0, nx=96, nz=32,
        eta_a=3e19, b_T=12.0, b_z=2.0, U_cmyr=4.0, age_myr=80.0,
        dT_p=180.0, w0_cmyr=2.0, sigma_p_km=55.0, xp_km=1000.0,
        fc=0.0, t_end_myr=120.0, dt_max_myr=0.6,
    )
    cfgs = []

    def add(name, **kw):
        c = dict(base)
        c["name"] = name
        c.update(kw)
        cfgs.append(c)

    # 1. Viscosity sweep (conductive/Couette -> SSC -> vigorous SSC)
    for tag, eta in [("eta_1e21", 1e21), ("eta_3e20", 3e20), ("eta_1e20", 1e20),
                     ("eta_3e19", 3e19), ("eta_1e19", 1e19), ("eta_3e18", 3e18)]:
        Lx = 4500.0 if eta >= 3e19 else 6000.0
        add(tag, eta_a=eta, Lx_km=Lx, nx=int(round(Lx / 46.875)),
            t_end_myr=160.0 if eta >= 1e20 else 120.0)

    # 2. Plate velocity sweep (at eta_a=3e19 AND eta_a=1e19 for Poiseuille vs Couette)
    for u in [0.0, 1.0, 2.0, 8.0, 12.0]:
        Lx = 4500.0 if u <= 4.0 else (6500.0 if u <= 8.0 else 8000.0)
        nx = int(round(Lx / 46.875))
        add(f"U_{u:g}_eta3e19", U_cmyr=u, eta_a=3e19, Lx_km=Lx, nx=nx,
            xp_km=1800.0 if u == 0 else 1000.0, t_end_myr=120.0)
    for u in [1.0, 8.0]:
        Lx = 5000.0 if u == 1.0 else 7500.0
        add(f"U_{u:g}_eta1e19", U_cmyr=u, eta_a=1e19, Lx_km=Lx, nx=int(round(Lx / 46.875)), t_end_myr=110.0)

    # 3. Seafloor age / lid thickness (oceanic young -> old -> continental/cratonic)
    for tag, age, cont in [
        ("age_5Myr", 5.0, None),
        ("age_15Myr", 15.0, None),
        ("age_40Myr", 40.0, None),
        ("age_120Myr", 120.0, None),
        ("cont_150km", 0.0, 150.0),
        ("craton_220km", 0.0, 220.0),
    ]:
        add(tag, age_myr=age, cont_hL_km=cont, eta_a=3e19,
            rho_i=0.0 if cont is not None else RHO_W, t_end_myr=180.0 if cont else 120.0)
    # Also craton at lower eta_a = 1e19 (tests SSC underneath thick craton!)
    add("craton_220km_eta1e19", age_myr=0.0, cont_hL_km=220.0, eta_a=1e19, rho_i=0.0, t_end_myr=140.0)

    # 4. On-ridge and near-ridge spreading (symmetric vs=2*U, ridge at x=2250 km)
    add("ridge_on_vs1p6_eta3e19", mode="ridge", U_cmyr=0.8, xr_km=2250.0, xp_km=2250.0, eta_a=3e19, t_end_myr=120.0)
    add("ridge_on_vs1p6_eta1e19", mode="ridge", U_cmyr=0.8, xr_km=2250.0, xp_km=2250.0, eta_a=1e19, t_end_myr=110.0)
    add("ridge_on_vs6_eta3e19", mode="ridge", U_cmyr=3.0, xr_km=2250.0, xp_km=2250.0, eta_a=3e19, t_end_myr=120.0)
    add("ridge_on_vs15_eta3e19", mode="ridge", U_cmyr=7.5, eta_a=3e19,
        Lx_km=6000.0, nx=128, xr_km=3000.0, xp_km=3000.0, t_end_myr=100.0)
    add("ridge_off200_vs4_eta3e19", mode="ridge", U_cmyr=2.0, xr_km=2250.0, xp_km=2450.0, eta_a=3e19, t_end_myr=120.0)
    add("ridge_off500_vs4_eta3e19", mode="ridge", U_cmyr=2.0, xr_km=2250.0, xp_km=2750.0, eta_a=3e19, t_end_myr=120.0)

    # 5. Compositional (melt-depletion) buoyancy fraction fc (kappa_C = 0)
    for fc in [0.25, 0.5, 0.75, 1.0]:
        add(f"comp_fc{int(fc*100):03d}", fc=fc, eta_a=3e19, U_cmyr=4.0, Lx_km=6000.0, nx=128, t_end_myr=120.0)

    # 6. Rheology: isoviscous vs Newtonian Arrhenius vs composite diffusion+dislocation creep
    add("rheo_isovisc_3e19", isoviscous=True, eta_a=3e19, t_end_myr=120.0)
    add("rheo_composite_3e19", composite_disl=True, eta_a=3e19, t_end_myr=120.0)
    add("rheo_composite_1e20", composite_disl=True, eta_a=1e20, t_end_myr=120.0)
    add("rheo_bz0_3e19", b_z=0.0, eta_a=3e19, t_end_myr=120.0)

    # 7. Hawaii-like fast plate (U=8.6 cm/yr, age=90 Myr) & growing flux bias
    add("hawaii_2d_eta3e19", U_cmyr=8.6, age_myr=90.0, eta_a=3e19, Lx_km=7500.0, nx=160, t_end_myr=100.0)
    add("hawaii_2d_eta1e19_comp", U_cmyr=8.6, age_myr=90.0, eta_a=1e19, composite_disl=True, Lx_km=7500.0, nx=160, t_end_myr=100.0)
    add("grow_2p5x_70Myr", growth_mode="grow_2p5x", eta_a=3e19, t_end_myr=70.0)
    add("shutoff_test_3e19", growth_mode="shutoff", shutoff_myr=80.0, eta_a=3e19, t_end_myr=260.0)

    return cfgs


def get_convergence_configs():
    base = dict(
        mode="intraplate", Lx_km=4500.0, H_km=400.0,
        eta_a=3e19, b_T=12.0, b_z=2.0, U_cmyr=4.0, age_myr=80.0,
        dT_p=180.0, w0_cmyr=2.0, sigma_p_km=55.0, xp_km=1000.0,
        fc=0.0, t_end_myr=120.0, dt_max_myr=0.6,
    )
    return [
        dict(base, name="conv_72x24", nx=72, nz=24, dt_max_myr=1.0),
        dict(base, name="conv_96x32_prod", nx=96, nz=32, dt_max_myr=0.6),
        dict(base, name="conv_96x32_nsub1", nx=96, nz=32, dt_max_myr=0.6, n_sub=1, ref_every=1, dT_trig=0.0),
        dict(base, name="conv_128x44", nx=128, nz=44, dt_max_myr=0.4),
        dict(base, name="conv_168x56_fine", nx=168, nz=56, dt_max_myr=0.25),
        dict(base, name="conv_dt_half", nx=96, nz=32, dt_max_myr=0.3, cfl=0.21),
        dict(base, name="conv_Lx6500", nx=138, nz=32, Lx_km=6500.0, dt_max_myr=0.6),
        dict(base, name="conv_H550", nx=96, nz=44, H_km=550.0, dt_max_myr=0.6),
        # Also convergence on a vigorous-SSC case (eta_a=1e19)!
        dict(base, name="conv_ssc_96x32", eta_a=1e19, nx=128, nz=32, Lx_km=6000.0, dt_max_myr=0.4),
        dict(base, name="conv_ssc_168x48_fine", eta_a=1e19, nx=168, nz=48, Lx_km=6000.0, dt_max_myr=0.25),
    ]


def save_csv(rows, path):
    if not rows:
        return
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["pilot", "conv", "suite", "all"], default="pilot")
    ap.add_argument("--outdir", default="submission/PC-012972/data")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(os.path.join(args.outdir, "fields"), exist_ok=True)

    if args.mode == "pilot":
        cfgs = [
            dict(name="pilot_eta1e20", mode="intraplate", Lx_km=4500.0, H_km=400.0, nx=96, nz=32,
                 eta_a=1e20, U_cmyr=4.0, age_myr=80.0, t_end_myr=180.0, dt_max_myr=0.6,
                 w0_cmyr=2.0, sigma_p_km=55.0),
            dict(name="pilot_eta1e19", mode="intraplate", Lx_km=6000.0, H_km=400.0, nx=128, nz=32,
                 eta_a=1e19, U_cmyr=4.0, age_myr=80.0, t_end_myr=140.0, dt_max_myr=0.6,
                 w0_cmyr=2.0, sigma_p_km=55.0),
        ]
        for c in cfgs:
            fp = os.path.join(args.outdir, "fields", f"{c['name']}.npz")
            run_case(c, save_field_path=fp, verbose=True)

    if args.mode in ("conv", "all"):
        rows = []
        for c in get_convergence_configs():
            s, _ = run_case(c, verbose=True)
            rows.append(s)
        save_csv(rows, os.path.join(args.outdir, "stokes2d_convergence.csv"))

    if args.mode in ("suite", "all"):
        rows = []
        save_fields = {"eta_1e20", "eta_1e19", "age_15Myr", "craton_220km", "ridge_on_vs1p6_eta3e19", "comp_fc050"}
        for c in get_suite_configs():
            fp = os.path.join(args.outdir, "fields", f"{c['name']}.npz") if c["name"] in save_fields else None
            s, hist = run_case(c, save_field_path=fp, verbose=True)
            rows.append(s)
            if c["name"] in ("shutoff_test_3e19", "grow_2p5x_70Myr", "eta_1e19", "eta_1e20"):
                save_csv(hist, os.path.join(args.outdir, f"hist_{c['name']}.csv"))
            save_csv(rows, os.path.join(args.outdir, "stokes2d_suite.csv"))


if __name__ == "__main__":
    main()
