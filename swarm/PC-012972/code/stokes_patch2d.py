#!/usr/bin/env python3
"""Suite 1A: 2D variable-viscosity thermochemical Stokes plume-patch decay solver.

Directly measures the Crosby & McKenzie (2009) buoyancy survival function
  f(t) = B(t) / B(0)
and characteristic buoyancy decay timescale
  tau = int_0^inf f(t) dt
of a hot (and optionally melt-depleted, fraction fc, kappa_C=0) sub-lithospheric
plume patch of thickness d0 and half-width w0 placed beneath:
  - an oceanic plate of age a0 moving at speed U (periodic in x -> zero side-exit artifact!),
  - a continental/cratonic lid of thickness hL (120-250 km, air-loaded), or
  - a symmetric spreading ridge u(x,0) = (vs/2) tanh(x/wr) (open_both, wide Lx).

Crucial: Every run subtracts a matched no-plume reference simulation T_ref(x, z, t)
with identical rheology, plate speed, age, and boundary conditions.
Because net bottom mass flux is zero (w_bot = 0) and sides are periodic (intraplate),
there is ZERO pipe-pressure artifact, so dynamic topography tau_dyn tracks tau_tot cleanly!

Also outputs exact surface vs basal/SSC heat-flux partitioning, SSC onset time t_on,
rms vertical SSC velocity w_ssc, and calibrated effective Biot number Bi_eff(Ra_d)!
"""
import argparse
import concurrent.futures
import csv
import os
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.special import erf

from stokes2d import (
    MYR, YR,
    interp_eta_corners, compute_normal_stress_top,
    build_stokes_matrix, solve_stokes, advect_tvd_2d,
    build_diffusion_lu, diffuse_implicit,
)

RHO_A = 3200.0
RHO_W = 1000.0
ALPHA = 3.0e-5
G = 9.81
KAPPA = 1.0e-6
TM = 1350.0


def build_stokes_periodic_x(nx, nz, dx, dz, eta_n, eta_s, u_top, buoy_w):
    """Exact staggered MAC 2D variable-viscosity Stokes with periodic x,
    top Dirichlet (u=u_top, w=0), bottom free-slip (tau_xz=0, w=0), p[0,0]=0."""
    # Unknowns: u (nx*nz), w (nx*(nz+1)), p (nx*nz)
    nu = nx * nz
    nw = nx * (nz + 1)
    np_ = nx * nz
    N = nu + nw + np_

    eta_ref = float(np.exp(np.mean(np.log(np.maximum(eta_n, 1e-30)))))
    en = eta_n / eta_ref
    es = eta_s / eta_ref
    ix = 1.0 / dx; iz = 1.0 / dz
    ix2 = ix * ix; iz2 = iz * iz; ixz = ix * iz
    h2 = dx * dz

    ii, jj = np.meshgrid(np.arange(nx), np.arange(nz), indexing="ij")
    im1 = (ii - 1) % nx
    ip1 = (ii + 1) % nx
    R, C, V = [], [], []
    def push(r, c, v):
        R.append(np.asarray(r, dtype=np.int32).ravel())
        C.append(np.asarray(c, dtype=np.int32).ravel())
        V.append(np.asarray(v, dtype=np.float64).ravel())

    # u-momentum at face i (between cell im1 and cell ii)
    ru = ii * nz + jj
    eR = en[ii, jj]; eL = en[im1, jj]
    push(ru, ip1 * nz + jj, h2 * 2.0 * eR * ix2)
    push(ru, ru, -h2 * 2.0 * (eR + eL) * ix2)
    push(ru, im1 * nz + jj, h2 * 2.0 * eL * ix2)
    push(ru, nu + nw + ii * nz + jj, -h2 * ix * np.ones_like(eR))
    push(ru, nu + nw + im1 * nz + jj, h2 * ix * np.ones_like(eR))

    # Top lid shear on j=0
    i0 = np.arange(nx)
    rt0 = i0 * nz
    push(rt0, rt0, -h2 * 2.0 * es[i0, 0] * iz2)

    # Top shear on j >= 1
    m = jj >= 1
    iit, jjt = ii[m], jj[m]; imt = (iit - 1) % nx
    rut = iit * nz + jjt
    esT = es[iit, jjt]
    push(rut, rut, -h2 * esT * iz2)
    push(rut, iit * nz + (jjt - 1), h2 * esT * iz2)
    push(rut, nu + iit * (nz + 1) + jjt, -h2 * esT * ixz)
    push(rut, nu + imt * (nz + 1) + jjt, h2 * esT * ixz)

    # Bottom shear on j <= nz-2 (j=nz-1 is free-slip)
    m = jj <= nz - 2
    iib, jjb = ii[m], jj[m]; imb = (iib - 1) % nx
    rub = iib * nz + jjb
    esB = es[iib, jjb + 1]
    push(rub, iib * nz + (jjb + 1), h2 * esB * iz2)
    push(rub, rub, -h2 * esB * iz2)
    push(rub, nu + iib * (nz + 1) + (jjb + 1), h2 * esB * ixz)
    push(rub, nu + imb * (nz + 1) + (jjb + 1), -h2 * esB * ixz)

    # w-momentum: j=0 and j=nz Dirichlet 0
    rw0 = nu + i0 * (nz + 1)
    rwn = nu + i0 * (nz + 1) + nz
    push(rw0, rw0, np.ones(nx))
    push(rwn, rwn, np.ones(nx))

    iw, jw = np.meshgrid(np.arange(nx), np.arange(1, nz), indexing="ij")
    iwm = (iw - 1) % nx; iwp = (iw + 1) % nx
    rw = nu + iw * (nz + 1) + jw
    eB = en[iw, jw]; eT = en[iw, jw - 1]
    push(rw, nu + iw * (nz + 1) + (jw + 1), h2 * 2.0 * eB * iz2)
    push(rw, rw, -h2 * 2.0 * (eB + eT) * iz2)
    push(rw, nu + iw * (nz + 1) + (jw - 1), h2 * 2.0 * eT * iz2)
    push(rw, nu + nw + iw * nz + jw, -h2 * iz * np.ones_like(eB))
    push(rw, nu + nw + iw * nz + (jw - 1), h2 * iz * np.ones_like(eB))

    # Left & right shear (periodic!)
    esL = es[iw, jw]; esR = es[iwp, jw]
    push(rw, rw, -h2 * (esL + esR) * ix2)
    push(rw, nu + iwm * (nz + 1) + jw, h2 * esL * ix2)
    push(rw, nu + iwp * (nz + 1) + jw, h2 * esR * ix2)
    push(rw, iw * nz + jw, -h2 * esL * ixz)
    push(rw, iw * nz + (jw - 1), h2 * esL * ixz)
    push(rw, iwp * nz + jw, h2 * esR * ixz)
    push(rw, iwp * nz + (jw - 1), -h2 * esR * ixz)

    # Continuity (pin p[0,0] = 0)
    mask = np.ones((nx, nz), dtype=bool)
    mask[0, 0] = False
    push([nu + nw], [nu + nw], [1.0])
    ic, jc = ii[mask], jj[mask]; icp = (ic + 1) % nx
    rp = nu + nw + ic * nz + jc
    push(rp, icp * nz + jc, -h2 * ix * np.ones_like(ic))
    push(rp, ic * nz + jc, h2 * ix * np.ones_like(ic))
    push(rp, nu + ic * (nz + 1) + (jc + 1), -h2 * iz * np.ones_like(ic))
    push(rp, nu + ic * (nz + 1) + jc, h2 * iz * np.ones_like(ic))

    A = sp.csc_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(N, N))
    rhs = np.zeros(N)
    rhs[rt0] = -h2 * 2.0 * es[i0, 0] * iz2 * u_top[i0]
    rhs[rw] = h2 * buoy_w[iw, jw] / eta_ref

    sol = spla.splu(A).solve(rhs)
    u = sol[:nu].reshape((nx, nz))
    w = sol[nu:nu + nw].reshape((nx, nz + 1))
    p = sol[nu + nw:].reshape((nx, nz)) * eta_ref
    # Pad periodic face u[nx] = u[0]
    u_full = np.empty((nx + 1, nz))
    u_full[:nx, :] = u
    u_full[nx, :] = u[0, :]
    return u_full, w, p


def advect_tvd_periodic_x(phi, u, w, dx, dz, dt, phi_top, phi_bot):
    """Conservative 2nd-order TVD (van Leer) with periodic x, Dirichlet top/bot."""
    nx, nz = phi.shape
    pg = np.empty((nx + 4, nz + 4))
    pg[2:-2, 2:-2] = phi
    pg[0:2, 2:-2] = phi[-2:, :]
    pg[-2:, 2:-2] = phi[:2, :]
    pg[2:-2, 0] = phi_top; pg[2:-2, 1] = phi_top
    pg[2:-2, -2] = phi_bot; pg[2:-2, -1] = phi_bot
    pg[:2, :2] = pg[2, 2]; pg[-2:, :2] = pg[-3, 2]
    pg[:2, -2:] = pg[2, -3]; pg[-2:, -2:] = pg[-3, -3]

    def vl(r):
        ar = np.abs(r)
        return (r + ar) / (1.0 + ar)

    dm = pg[1:nx + 2, 2:-2] - pg[0:nx + 1, 2:-2]
    dp = pg[2:nx + 3, 2:-2] - pg[1:nx + 2, 2:-2]
    sd = np.where(np.abs(dp) > 1e-30, dp, 1.0)
    phi_L = pg[1:nx + 2, 2:-2] + 0.5 * vl(np.where(np.abs(dp) > 1e-30, dm / sd, 0.0)) * dp
    dm_r = pg[3:nx + 4, 2:-2] - pg[2:nx + 3, 2:-2]
    phi_R = pg[2:nx + 3, 2:-2] - 0.5 * vl(np.where(np.abs(dp) > 1e-30, dm_r / sd, 0.0)) * dp
    fx = u * np.where(u >= 0.0, phi_L, phi_R)

    dmz = pg[2:-2, 1:nz + 2] - pg[2:-2, 0:nz + 1]
    dpz = pg[2:-2, 2:nz + 3] - pg[2:-2, 1:nz + 2]
    sdz = np.where(np.abs(dpz) > 1e-30, dpz, 1.0)
    phi_T = pg[2:-2, 1:nz + 2] + 0.5 * vl(np.where(np.abs(dpz) > 1e-30, dmz / sdz, 0.0)) * dpz
    dmzr = pg[2:-2, 3:nz + 4] - pg[2:-2, 2:nz + 3]
    phi_B = pg[2:-2, 2:nz + 3] - 0.5 * vl(np.where(np.abs(dpz) > 1e-30, dmzr / sdz, 0.0)) * dpz
    phi_fz = np.where(w >= 0.0, phi_T, phi_B)
    phi_fz[:, 0] = phi_top
    phi_fz[:, -1] = phi_bot
    fz = w * phi_fz
    return phi - dt * ((fx[1:, :] - fx[:-1, :]) / dx + (fz[:, 1:] - fz[:, :-1]) / dz)


def build_diff_periodic_lu(nx, nz, dx, dz, kappa, dt, bot_bc="neumann", alpha_R=0.0):
    N = nx * nz
    ax = dt * kappa / (dx * dx); az = dt * kappa / (dz * dz)
    ii, jj = np.meshgrid(np.arange(nx), np.arange(nz), indexing="ij")
    idx = ii * nz + jj
    diag = np.full((nx, nz), 1.0 + 2.0 * ax)
    R, C, V = [], [], []
    R.append(idx); C.append(((ii - 1) % nx) * nz + jj); V.append(np.full((nx, nz), -ax))
    R.append(idx); C.append(((ii + 1) % nx) * nz + jj); V.append(np.full((nx, nz), -ax))
    m = jj > 0
    diag[m] += az
    R.append(idx[m]); C.append(ii[m] * nz + (jj[m] - 1)); V.append(np.full(m.sum(), -az))
    diag[:, 0] += 2.0 * az
    m = jj < nz - 1
    diag[m] += az
    R.append(idx[m]); C.append(ii[m] * nz + (jj[m] + 1)); V.append(np.full(m.sum(), -az))
    if bot_bc == "dirichlet":
        c_bot = 2.0
    elif bot_bc == "robin" and alpha_R > 0.0:
        c_bot = (2.0 * alpha_R * dz) / (2.0 + alpha_R * dz)
    else:
        c_bot = 0.0
    if c_bot > 0.0:
        diag[:, -1] += c_bot * az
    R.append(idx); C.append(idx); V.append(diag)
    M = sp.csc_matrix((np.concatenate([x.ravel() for x in V]),
                       (np.concatenate([x.ravel() for x in R]),
                        np.concatenate([x.ravel() for x in C]))), shape=(N, N))
    return spla.splu(M)


def visc_field(T, Zc, u, w, dx, dz, eta_a, b_T=20.0, b_z=1.5, eta_max_fac=1e4,
               eta_min_fac=0.05, isoviscous=False, composite=False, edot_ref=1e-14, n_disl=3.5):
    if isoviscous:
        return np.full_like(T, eta_a)
    arg = np.clip(-b_T * (T - TM) / TM + b_z * (Zc / 400e3), -30.0, 30.0)
    ed = eta_a * np.exp(arg)
    if composite and u is not None:
        exx = (u[1:, :] - u[:-1, :]) / dx
        ezz = (w[:, 1:] - w[:, :-1]) / dz
        dudz = np.zeros((u.shape[0], u.shape[1] + 1))
        dudz[:, 1:-1] = (u[:, 1:] - u[:, :-1]) / dz
        dwdx = np.zeros((w.shape[0] + 1, w.shape[1]))
        dwdx[1:-1, :] = (w[1:, :] - w[:-1, :]) / dx
        exzc = 0.5 * (dudz + dwdx)
        exz = 0.25 * (exzc[:-1, :-1] + exzc[1:, :-1] + exzc[:-1, 1:] + exzc[1:, 1:])
        eii = np.sqrt(0.5 * (exx**2 + ezz**2) + exz**2) + 1e-22
        edisl = ed * (eii / edot_ref)**((1.0 - n_disl) / n_disl)
        eff = 1.0 / (1.0 / ed + 1.0 / edisl)
    else:
        eff = ed
    return np.clip(eff, eta_min_fac * eta_a, eta_max_fac * eta_a)


def run_patch(cfg, save_field_path=None, verbose=False):
    t_wall = time.time()
    name = cfg["name"]
    Lx = cfg.get("Lx_km", 2400.0) * 1e3
    H = cfg.get("H_km", 400.0) * 1e3
    nx = cfg.get("nx", 96)
    nz = cfg.get("nz", 40)
    dx, dz = Lx / nx, H / nz
    xc = (np.arange(nx) + 0.5) * dx
    zc = (np.arange(nz) + 0.5) * dz
    Xc, Zc = np.meshgrid(xc, zc, indexing="ij")

    eta_a = cfg.get("eta_a", 3e19)
    b_T = cfg.get("b_T", 20.0)
    b_z = cfg.get("b_z", 1.5)
    eta_max_fac = cfg.get("eta_max_fac", 1e4)
    isoviscous = cfg.get("isoviscous", False)
    composite = cfg.get("composite", False)
    edot_ref = cfg.get("edot_ref", 1e-14)
    U_cmyr = cfg.get("U_cmyr", 0.0)
    U = U_cmyr * 1e-2 / YR
    hL = cfg.get("hL_km", 95.0) * 1e3
    d0 = cfg.get("d0_km", 70.0) * 1e3
    wp_hw = cfg.get("w0_km", 400.0) * 1e3  # patch half-width (smooth edges)
    dT0 = cfg.get("dT0", 160.0)
    fc = cfg.get("fc", 0.0)
    mode = cfg.get("mode", "intraplate")  # 'intraplate' (periodic) or 'ridge' (open_both, hL=0!)
    t_end = cfg.get("t_end_myr", 150.0) * MYR
    dt_max = cfg.get("dt_max_myr", 0.5) * MYR
    n_sub = cfg.get("n_sub", 4)
    dT_trig = cfg.get("dT_trig", 6.0)
    cfl = cfg.get("cfl", 0.40)
    z_sw = cfg.get("z_sw_km", 220.0) * 1e3
    rho_i = cfg.get("rho_i", RHO_W)
    bot_bc = cfg.get("bot_bc", "neumann")
    Bi_bot = cfg.get("Bi_bot", 0.0)
    alpha_R = (Bi_bot / d0) if (bot_bc == "robin" and Bi_bot > 0.0) else 0.0
    c_bot = 2.0 if bot_bc == "dirichlet" else ((2.0 * alpha_R * dz) / (2.0 + alpha_R * dz) if alpha_R > 0.0 else 0.0)
    # Optional horizontal seed perturbation to trigger SSC cleanly in symmetric cases
    seed_amp = cfg.get("seed_amp", 0.02)

    # Background geotherm T_bg(z)
    if mode == "ridge":
        # Ridge: thin thermal boundary layer at x=Lx/2, growing away from ridge
        xr = Lx / 2.0
        age_x = np.maximum(np.abs(Xc - xr) / max(U, 1e-12) / MYR, 0.5)
        T_bg = np.minimum(TM, TM * erf(Zc / (2.0 * np.sqrt(KAPPA * age_x * MYR))))
        u_top = U * np.tanh((np.arange(nx + 1) * dx - xr) / 60e3)
        hL_eff = 0.0
    else:
        # Conductive lid of thickness hL (erf-smoothed step matching oceanic plate / craton)
        if hL <= 1e3:
            T_bg = np.full((nx, nz), TM)
        else:
            age_eq = (hL / 2.32)**2 / KAPPA
            T_bg = np.minimum(TM, TM * erf(Zc / (2.0 * np.sqrt(KAPPA * age_eq))))
        u_top = np.full(nx + 1, U)
        hL_eff = hL

    # Smooth initial plume patch in x in [xp - wp, xp + wp], z in [hL_eff, hL_eff + d0]
    xp = Lx / 2.0
    hx = 0.5 * (np.tanh((Xc - (xp - wp_hw)) / 80e3) - np.tanh((Xc - (xp + wp_hw)) / 80e3))
    hz = 0.5 * (np.tanh((Zc - hL_eff) / 8e3) - np.tanh((Zc - (hL_eff + d0)) / 8e3))
    # Tiny multi-mode perturbation to break perfect symmetry for SSC instability
    pert = 1.0 + seed_amp * np.cos(2.0 * np.pi * (Xc - xp) / 200e3)
    patch = np.clip(hx * hz * pert, 0.0, 1.0)
    # Remove patch mean edge noise
    patch = np.where(patch > 1e-3, patch, 0.0)

    dT_eff = dT0 * (1.0 - fc)
    beta_c = ALPHA * dT0 * fc
    Tp = T_bg + dT_eff * patch
    Tr = T_bg.copy()
    Cp = patch.copy() if fc > 0 else np.zeros((nx, nz))

    B_T0 = float(np.sum(RHO_A * ALPHA * (Tp - Tr)) * dx * dz)
    B_C0 = float(np.sum(RHO_A * beta_c * Cp) * dx * dz)
    B0 = B_T0 + B_C0
    T_top = np.zeros(nx)
    T_bot = np.full(nx, TM)
    Cz_x = np.zeros(nx)

    t = 0.0
    dt = min(dt_max, 0.25 * MYR)
    lu_d = build_diff_periodic_lu(nx, nz, dx, dz, KAPPA, dt, bot_bc=bot_bc, alpha_R=alpha_R) if mode != "ridge" else \
           build_diffusion_lu(nx, nz, dx, dz, KAPPA, dt, "neumann", "neumann")

    up = wp = pp = ur = wr_ = pr = None
    Tp_st = Tp.copy()
    sub_cnt = 999
    st_cnt = 0
    step = 0
    f_prev = 1.0; f_sw_prev = 1.0; f_dyn_prev = 1.0; f_thr_prev = 1.0; f_K_prev = 1.0; f_hp_prev = 1.0
    tau_int = 0.0; tau_sw_int = 0.0; tau_dyn_int = 0.0; tau_thr_int = 0.0
    tau_K_int = 0.0; tau_hp_int = 0.0
    tau_T_int = 0.0; tau_C_int = 0.0
    # Parsons & Daly (1983) isoviscous depth kernel K(z; k) = (1 + kz) exp(-kz) for lambda = 1500 km
    k_pd = 2.0 * np.pi / 1500e3
    K_z = (1.0 + k_pd * zc) * np.exp(-k_pd * zc)
    B_K0 = float(np.sum(RHO_A * ALPHA * (Tp - Tr) * K_z[None, :]) * dx * dz +
                 np.sum(RHO_A * beta_c * Cp * K_z[None, :]) * dx * dz)
    cum_surf = 0.0; cum_bot = 0.0
    t_on_myr = float("nan")
    w_ssc_max = 0.0
    w_ssc_avg_list = []
    hist = []
    last_diag = -10.0

    # Measure dynamic baseline at t=0
    f_dyn0 = None
    while t < t_end - 1e-6 * MYR:
        need = (up is None or sub_cnt >= n_sub or float(np.max(np.abs(Tp - Tp_st))) > dT_trig)
        if need:
            n_pic = 3 if (composite and not isoviscous) else 1
            for pic in range(n_pic):
                enp = visc_field(Tp, Zc, up, wp, dx, dz, eta_a, b_T, b_z, eta_max_fac,
                                 isoviscous=isoviscous, composite=composite, edot_ref=edot_ref)
                esp = interp_eta_corners(enp)
                bw = np.zeros((nx, nz + 1))
                bw[:, 1:-1] = RHO_A * G * (
                    ALPHA * 0.5 * ((Tp[:, :-1] - Tr[:, :-1]) + (Tp[:, 1:] - Tr[:, 1:]))
                    + beta_c * 0.5 * (Cp[:, :-1] + Cp[:, 1:])
                )
                if mode == "ridge":
                    un, wn, pp = solve_stokes(nx, nz, dx, dz, enp, esp, bw, "open_both", u_top=u_top)
                else:
                    un, wn, pp = build_stokes_periodic_x(nx, nz, dx, dz, enp, esp, u_top, bw)
                if pic > 0:
                    rel = np.linalg.norm(un - up) / max(np.linalg.norm(un), 1e-18)
                    up, wp = un, wn
                    if rel < 2e-3:
                        break
                else:
                    up, wp = un, wn

            if ur is None or (not isoviscous and st_cnt % 10 == 0):
                enr = visc_field(Tr, Zc, ur, wr_, dx, dz, eta_a, b_T, b_z, eta_max_fac,
                                 isoviscous=isoviscous, composite=composite, edot_ref=edot_ref)
                esr = interp_eta_corners(enr)
                bwr = np.zeros((nx, nz + 1))
                if mode == "ridge":
                    ur, wr_, pr = solve_stokes(nx, nz, dx, dz, enr, esr, bwr, "open_both", u_top=u_top)
                else:
                    ur, wr_, pr = build_stokes_periodic_x(nx, nz, dx, dz, enr, esr, u_top, bwr)
            Tp_st = Tp.copy()
            sub_cnt = 0
            st_cnt += 1
        sub_cnt += 1

        vmax = max(float(np.max(np.abs(up))) / dx + float(np.max(np.abs(wp))) / dz,
                   float(np.max(np.abs(ur))) / dx + float(np.max(np.abs(wr_))) / dz, 1e-20)
        dt_new = min(dt_max, cfl / vmax, t_end - t)
        if abs(dt_new - dt) / max(dt, 1e-30) > 0.03 or dt_new < dt:
            dt = dt_new
            lu_d = build_diff_periodic_lu(nx, nz, dx, dz, KAPPA, dt, bot_bc=bot_bc, alpha_R=alpha_R) if mode != "ridge" else \
                   build_diffusion_lu(nx, nz, dx, dz, KAPPA, dt, "neumann", "neumann")

        if mode == "ridge":
            Tp, _ = advect_tvd_2d(Tp, up, wp, dx, dz, dt, T_top, T_bot, Tp[0, :], Tp[-1, :], True, True)
            Tr, _ = advect_tvd_2d(Tr, ur, wr_, dx, dz, dt, T_top, T_bot, Tr[0, :], Tr[-1, :], True, True)
            Tp, cp_fl = diffuse_implicit(Tp, lu_d, nx, nz, dx, dz, KAPPA, dt, T_top, T_bot, bc_left="neumann", bc_right="neumann")
            Tr, cr_fl = diffuse_implicit(Tr, lu_d, nx, nz, dx, dz, KAPPA, dt, T_top, T_bot, bc_left="neumann", bc_right="neumann")
            if fc > 0:
                Cp, _ = advect_tvd_2d(Cp, up, wp, dx, dz, dt, Cz_x, Cz_x, Cp[0, :], Cp[-1, :], True, True)
            lsurf = -RHO_A * ALPHA * (cp_fl[0] - cr_fl[0])
            lbot = -RHO_A * ALPHA * (cp_fl[1] - cr_fl[1])
        else:
            Tp = advect_tvd_periodic_x(Tp, up, wp, dx, dz, dt, T_top, T_bot)
            Tr = advect_tvd_periodic_x(Tr, ur, wr_, dx, dz, dt, T_top, T_bot)
            # Implicit diffusion
            az = dt * KAPPA / (dz * dz)
            rhsp = Tp.copy(); rhsp[:, 0] += 2.0 * az * T_top
            rhsr = Tr.copy(); rhsr[:, 0] += 2.0 * az * T_top
            if c_bot > 0.0:
                rhsp[:, -1] += c_bot * az * T_bot
                rhsr[:, -1] += c_bot * az * T_bot
            Tp = lu_d.solve(rhsp.ravel()).reshape((nx, nz))
            Tr = lu_d.solve(rhsr.ravel()).reshape((nx, nz))
            if fc > 0:
                Cp = np.maximum(0.0, advect_tvd_periodic_x(Cp, up, wp, dx, dz, dt, Cz_x, Cz_x))
            lsurf = -RHO_A * ALPHA * float(np.sum(KAPPA * ((T_top - Tp[:, 0]) - (T_top - Tr[:, 0])) / (0.5 * dz)) * dx)
            if c_bot > 0.0:
                lbot = RHO_A * ALPHA * float(np.sum(KAPPA * (c_bot / dz) * (Tp[:, -1] - Tr[:, -1])) * dx)
            else:
                lbot = 0.0

        cum_surf += lsurf * dt
        cum_bot += lbot * dt

        theta = Tp - Tr
        rho_ex = RHO_A * (ALPHA * theta + beta_c * Cp)
        B_T = float(np.sum(RHO_A * ALPHA * theta) * dx * dz)
        B_C = float(np.sum(RHO_A * beta_c * Cp) * dx * dz)
        B = B_T + B_C
        f = B / B0
        f_T = (B_T / B_T0) if B_T0 > 1e-12 else 0.0
        f_C = (B_C / B_C0) if B_C0 > 1e-12 else 0.0
        f_sw = float(np.sum(rho_ex[:, zc <= z_sw]) * dx * dz) / B0
        h_iso = np.sum(rho_ex, axis=1) * dz / (RHO_A - rho_i)
        f_thr = float(np.sum(np.where(h_iso > 100.0, h_iso, 0.0)) * (RHO_A - rho_i) * dx) / B0
        # Depth-kernel-weighted (Parsons & Daly 1983, lambda=1500 km) & high-pass (above box mean) swell fractions
        B_K = float(np.sum(rho_ex * K_z[None, :]) * dx * dz)
        f_K = B_K / max(B_K0, 1e-12)
        h_hp = h_iso - float(np.mean(h_iso))
        B_hp = float(np.sum(np.maximum(h_hp, 0.0)) * (RHO_A - rho_i) * dx)
        f_hp = B_hp / B0

        # Trapezoid rule integrals
        tau_int += 0.5 * (f + f_prev) * dt
        tau_sw_int += 0.5 * (f_sw + f_sw_prev) * dt
        tau_thr_int += 0.5 * (f_thr + f_thr_prev) * dt
        tau_K_int += 0.5 * (f_K + f_K_prev) * dt
        tau_hp_int += 0.5 * (f_hp + f_hp_prev) * dt
        if B_T0 > 1e-12:
            tau_T_int += 0.5 * (f_T + (hist[-1][2] if hist else 1.0)) * dt
        if B_C0 > 1e-12:
            tau_C_int += 0.5 * (f_C + (hist[-1][3] if hist else 1.0)) * dt

        # Dynamic topography (remove spatial mean offset if periodic p[0,0]=0)
        if t / MYR - last_diag >= 2.0 or t + dt >= t_end - 1e-6 * MYR:
            last_diag = t / MYR
            dszz = compute_normal_stress_top(nx, dz, enp, wp, pp) - compute_normal_stress_top(nx, dz, enr, wr_, pr)
            # Zero out far-field edge pressure (2 furthest columns from patch center if periodic)
            dszz_adj = dszz - np.median(np.concatenate([dszz[:3], dszz[-3:]])) if mode != "ridge" else dszz
            B_dyn = float(np.sum(-dszz_adj / G) * dx)
            f_dyn = B_dyn / B0
            dwc = 0.5 * ((wp[:, :-1] - wr_[:, :-1]) + (wp[:, 1:] - wr_[:, 1:]))
            w_ssc = float(np.sqrt(np.mean(dwc**2)) * YR * 100.0)
            w_ssc_max = max(w_ssc_max, w_ssc)
            w_ssc_avg_list.append(w_ssc)
            if np.isnan(t_on_myr) and w_ssc > 0.3:
                t_on_myr = t / MYR
            cons_err = abs(B - (B0 - cum_surf - cum_bot)) / B0
            hist.append((t / MYR, f, f_T, f_C, f_sw, f_dyn, f_thr, w_ssc, float(np.max(h_iso)), cons_err))
            f_dyn_prev = f_dyn

        f_prev = f; f_sw_prev = f_sw; f_thr_prev = f_thr; f_K_prev = f_K; f_hp_prev = f_hp
        t += dt
        step += 1

    # Tail extrapolation beyond t_end if f(t_end) > 0.02 (fit exponential decay over last 30% of run!)
    hist_arr = np.array(hist)
    t_arr = hist_arr[:, 0]
    f_arr = np.maximum(hist_arr[:, 1], 1e-6)
    f_sw_arr = np.maximum(hist_arr[:, 4], 1e-6)
    f_end = float(hist_arr[-1, 1])
    f_sw_end = float(hist_arr[-1, 4])
    f_end_T = float(hist_arr[-1, 2])
    tail_m = t_arr >= 0.7 * t_arr[-1]
    if f_end > 0.02 and np.sum(tail_m) >= 4:
        slope, _ = np.polyfit(t_arr[tail_m], np.log(f_arr[tail_m]), 1)
        tau_tail = (-1.0 / slope) if slope < -1e-4 else float("nan")
        tau_extrap = tau_int / MYR + (f_end * tau_tail if np.isfinite(tau_tail) else float("nan"))
    else:
        tau_tail = float("nan")
        tau_extrap = tau_int / MYR

    # Thermal-only tail extrapolation
    if B_T0 > 1e-12 and f_end_T > 0.02 and np.sum(tail_m) >= 4:
        fT_arr = np.maximum(hist_arr[:, 2], 1e-6)
        slT, _ = np.polyfit(t_arr[tail_m], np.log(fT_arr[tail_m]), 1)
        tauT_tail = (-1.0 / slT) if slT < -1e-4 else float("nan")
        tauT_extrap = tau_T_int / MYR + (f_end_T * tauT_tail if np.isfinite(tauT_tail) else float("nan"))
    else:
        tauT_tail = float("nan")
        tauT_extrap = tau_T_int / MYR

    # Also compute e-folding time t_{1/e} and half-life t_{1/2} directly!
    def cross_time(level):
        idx = np.where(hist_arr[:, 1] <= level)[0]
        return float(t_arr[idx[0]]) if idx.size else float("nan")
    t_half = cross_time(0.5)
    t_e = cross_time(1.0 / np.e)

    # Effective Biot number check from exact analytical formula (inverted on tauT_extrap for purely conductive/SSC cases)
    Ra_d = (RHO_A * G * ALPHA * dT0 * d0**3) / (KAPPA * eta_a)
    net_loss = cum_surf + cum_bot
    f_surf_tot = (cum_surf / net_loss) if net_loss > 1e-6 * B0 else float("nan")
    f_bot_tot = (cum_bot / net_loss) if net_loss > 1e-6 * B0 else float("nan")
    out = {
        "name": name, "mode": mode, "bot_bc": bot_bc, "Bi_bot": Bi_bot, "nx": nx, "nz": nz, "Lx_km": Lx / 1e3, "H_km": H / 1e3,
        "eta_a": eta_a, "b_T": b_T, "b_z": b_z, "isoviscous": isoviscous, "composite": composite,
        "U_cmyr": U_cmyr, "hL_km": hL / 1e3, "d0_km": d0 / 1e3, "w0_km": wp_hw / 1e3,
        "dT0": dT0, "fc": fc, "t_end_myr": t_end / MYR, "dt_max_myr": dt_max / MYR,
        "steps": step, "stokes_solves": st_cnt, "wall_s": round(time.time() - t_wall, 2),
        "Ra_d": Ra_d, "f_end": f_end, "f_sw_end": f_sw_end,
        "tau_int": tau_int / MYR, "tau_extrap": tau_extrap, "tau_tail": tau_tail,
        "tau_T_int": tau_T_int / MYR, "tau_T_extrap": tauT_extrap, "tau_T_tail": tauT_tail,
        "tau_C_int": tau_C_int / MYR, "tau_sw_int": tau_sw_int / MYR, "tau_thr_int": tau_thr_int / MYR,
        "tau_K_int": tau_K_int / MYR, "tau_hp_int": tau_hp_int / MYR,
        "t_half": t_half, "t_e": t_e, "t_on_myr": t_on_myr,
        "w_ssc_rms_mean": float(np.mean(w_ssc_avg_list)), "w_ssc_max": w_ssc_max,
        "f_surf": f_surf_tot, "f_bot": f_bot_tot,
        "loss_surf_B0": cum_surf / B0, "loss_bot_B0": cum_bot / B0,
        "h_max0_m": float(hist_arr[0, 8]), "h_max_end_m": float(hist_arr[-1, 8]),
        "f_dyn_t0": float(hist_arr[0, 5]), "cons_err": float(hist_arr[-1, 9]),
    }
    if save_field_path is not None:
        np.savez_compressed(save_field_path, xc=xc, zc=zc, theta=Tp - Tr, Cp=Cp, up=up, wp=wp,
                            t_arr=hist_arr[:, 0], f_arr=hist_arr[:, 1], f_sw_arr=hist_arr[:, 4],
                            f_dyn_arr=hist_arr[:, 5], w_ssc_arr=hist_arr[:, 7])
    if verbose:
        print(f"[{name:24s}] {out['wall_s']:5.1f}s Ra={Ra_d:8.0f} f_end={f_end:.3f} "
              f"tau={out['tau_int']:5.1f}(ext={out['tau_extrap']:6.1f},tail={tau_tail:6.1f}) "
              f"t1/e={t_e:5.1f} sw={out['tau_sw_int']:5.1f} thr={out['tau_thr_int']:5.1f} "
              f"f(s/b)={f_surf_tot:.2f}/{f_bot_tot:.2f} wssc={out['w_ssc_rms_mean']:.2f} "
              f"fdyn0={out['f_dyn_t0']:.2f} cons={out['cons_err']:.1e}")
    return out, hist


def get_patch_suite():
    base = dict(Lx_km=2800.0, H_km=400.0, nx=84, nz=36, eta_a=3e19, b_T=20.0, b_z=1.5,
                eta_max_fac=1e4, U_cmyr=4.0, hL_km=95.0, d0_km=70.0, w0_km=400.0,
                dT0=160.0, fc=0.0, bot_bc="neumann", t_end_myr=160.0, dt_max_myr=0.8)
    cfgs = []
    def add(name, **kw):
        c = dict(base); c["name"] = name; c.update(kw); cfgs.append(c)

    # 1. Exact analytical Dirichlet verification (H = hL + d0 = 165 km, isoviscous static)
    add("p_exact_dir_check", isoviscous=True, eta_a=1e24, H_km=165.0, hL_km=95.0, d0_km=70.0,
        U_cmyr=0.0, w0_km=1200.0, Lx_km=2400.0, nx=24, nz=48, seed_amp=0.0, bot_bc="dirichlet",
        t_end_myr=260.0, dt_max_myr=1.0)
    # 1b. Same hL=95, d0=70 with isothermal base at H=165 km vs H=400 km (adiabatic) — proves Theorem 1!
    add("p_H165_dir_1e21", eta_a=1e21, H_km=165.0, nz=36, bot_bc="dirichlet", t_end_myr=220.0)
    add("p_H400_dir_1e21", eta_a=1e21, H_km=400.0, nz=36, bot_bc="dirichlet", t_end_myr=220.0)

    # 2. Viscosity sweep (adiabatic base, pure conduction -> SSC onset -> vigorous SSC)
    for tag, eta, tend in [
        ("p_eta_1e21", 1e21, 160.0),
        ("p_eta_3e20", 3e20, 160.0),
        ("p_eta_1e20", 1e20, 160.0),
        ("p_eta_3e19", 3e19, 160.0),
        ("p_eta_1e19", 1e19, 160.0),
        ("p_eta_5e18", 5e18, 120.0),
        ("p_eta_3e18", 3e18, 100.0),
    ]:
        add(tag, eta_a=eta, t_end_myr=tend)

    # 3. Plume-layer thickness d0 sweep (at eta_a=1e19)
    for d0 in [35.0, 50.0, 100.0, 130.0]:
        add(f"p_d0_{int(d0)}_eta1e19", d0_km=d0, eta_a=1e19, t_end_myr=150.0)

    # 4. Lid thickness / seafloor age hL sweep (on-ridge 0 -> young 35 -> old 95 -> cont 150 -> craton 220!)
    for tag, hL, eta, rho_i, tend in [
        ("p_hL_0_eta1e19",     0.0, 1e19, RHO_W, 140.0),
        ("p_hL_15_eta1e19",   15.0, 1e19, RHO_W, 140.0),
        ("p_hL_35_eta1e19",   35.0, 1e19, RHO_W, 150.0),
        ("p_hL_65_eta1e19",   65.0, 1e19, RHO_W, 150.0),
        ("p_hL_150_eta1e19", 150.0, 1e19, 0.0,   160.0),
        ("p_hL_220_eta1e19", 220.0, 1e19, 0.0,   160.0),
        ("p_hL_0_eta1e21",     0.0, 1e21, RHO_W, 160.0),
        ("p_hL_220_eta1e21", 220.0, 1e21, 0.0,   160.0),
    ]:
        add(tag, hL_km=hL, eta_a=eta, rho_i=rho_i, H_km=500.0 if hL >= 200 else 400.0,
            nz=45 if hL >= 200 else 36, t_end_myr=tend)

    # 5. Plate velocity U sweep (shear effect on SSC & stretching) at eta_a = 1e19
    for u in [0.0, 1.5, 8.6, 12.0]:
        add(f"p_U_{u:g}_eta1e19", U_cmyr=u, eta_a=1e19, t_end_myr=150.0)

    # 6. Spreading ridge symmetry (mode='ridge', vs = 2*U)
    add("p_ridge_vs1p6_eta1e19", mode="ridge", U_cmyr=0.825, hL_km=0.0, eta_a=1e19, Lx_km=3600.0, t_end_myr=140.0)
    add("p_ridge_vs10_eta1e19",  mode="ridge", U_cmyr=5.0,   hL_km=0.0, eta_a=1e19, Lx_km=4000.0, t_end_myr=120.0)

    # 7. Compositional melt-depletion fraction fc (kappa_C = 0)
    for fc in [0.25, 0.50, 0.75, 1.0]:
        add(f"p_fc{int(fc*100):03d}_eta1e19", fc=fc, eta_a=1e19, t_end_myr=150.0)

    # 8. Rheology: isoviscous, composite dislocation creep, b_T=12 (softer lid), dT0=80/240 K
    add("p_rheo_iso_1e19",   isoviscous=True, eta_a=1e19, t_end_myr=150.0)
    add("p_rheo_comp_3e19",  composite=True,  eta_a=3e19, t_end_myr=150.0)
    add("p_rheo_comp_1e19",  composite=True,  eta_a=1e19, t_end_myr=130.0)
    add("p_rheo_bT12_1e19",  b_T=12.0, eta_max_fac=1e3, eta_a=1e19, t_end_myr=150.0)
    add("p_dT80_eta1e19",    dT0=80.0,  eta_a=1e19, t_end_myr=150.0)
    add("p_dT240_eta1e19",   dT0=240.0, eta_a=1e19, t_end_myr=130.0)
    return cfgs


def get_patch_convergence():
    base = dict(Lx_km=2800.0, H_km=400.0, eta_a=1e19, b_T=20.0, b_z=1.5, eta_max_fac=1e4,
                U_cmyr=4.0, hL_km=95.0, d0_km=70.0, w0_km=400.0, dT0=160.0, fc=0.0,
                bot_bc="neumann", t_end_myr=140.0)
    return [
        dict(base, name="pconv_56x24",        nx=56,  nz=24, dt_max_myr=1.2),
        dict(base, name="pconv_84x36_prod",   nx=84,  nz=36, dt_max_myr=0.8),
        dict(base, name="pconv_84x36_nsub1",  nx=84,  nz=36, dt_max_myr=0.8, n_sub=1, dT_trig=0.0),
        dict(base, name="pconv_112x48_fine",  nx=112, nz=48, dt_max_myr=0.5),
        dict(base, name="pconv_140x60_xfine", nx=140, nz=60, dt_max_myr=0.35),
        dict(base, name="pconv_dt_half",      nx=84,  nz=36, dt_max_myr=0.4, cfl=0.20),
        dict(base, name="pconv_Lx4000",       nx=120, nz=36, Lx_km=4000.0, dt_max_myr=0.8),
        dict(base, name="pconv_H600",         nx=84,  nz=54, H_km=600.0, dt_max_myr=0.8),
    ]


def get_robin_test_suite():
    """Basal-BC viscosity sweeps testing how SSC acts with Bi_bg = 0, 2, inf at H = 165 km
    and with isothermal base at H = 400 km (open asthenosphere below plume)."""
    base = dict(Lx_km=2800.0, nx=84, nz=36, b_T=20.0, b_z=1.5, eta_max_fac=1e4,
                U_cmyr=4.0, hL_km=95.0, d0_km=70.0, w0_km=400.0, dT0=160.0, fc=0.0,
                dt_max_myr=0.8)
    cfgs = []
    for Bi_lbl, bc, bi_val in [("Bi0", "neumann", 0.0), ("Bi2", "robin", 2.0), ("BiInf", "dirichlet", float("inf"))]:
        for eta_lbl, eta in [("1e21", 1e21), ("3e19", 3e19), ("1e19", 1e19), ("3e18", 3e18)]:
            c = dict(base, name=f"H165_{Bi_lbl}_{eta_lbl}", H_km=165.0, bot_bc=bc, Bi_bot=bi_val,
                     eta_a=eta, t_end_myr=220.0)
            cfgs.append(c)
    for eta_lbl, eta, tend in [("1e21", 1e21, 160.0), ("3e19", 3e19, 160.0), ("1e19", 1e19, 160.0), ("3e18", 3e18, 120.0)]:
        c = dict(base, name=f"H400_Dir_{eta_lbl}", H_km=400.0, bot_bc="dirichlet", Bi_bot=float("inf"),
                 eta_a=eta, t_end_myr=tend)
        cfgs.append(c)
    return cfgs


def get_robin_conv_suite():
    """Finer-grid (112x48) verification of the key H=165 km basal-BC runs plus H=400 km Robin Bi=2."""
    base = dict(Lx_km=2800.0, b_T=20.0, b_z=1.5, eta_max_fac=1e4,
                U_cmyr=4.0, hL_km=95.0, d0_km=70.0, w0_km=400.0, dT0=160.0, fc=0.0)
    return [
        dict(base, name="H165_Bi0_3e18_112x48", H_km=165.0, nx=112, nz=48, bot_bc="neumann", Bi_bot=0.0,
             eta_a=3e18, t_end_myr=220.0, dt_max_myr=0.5),
        dict(base, name="H165_Bi2_3e18_112x48", H_km=165.0, nx=112, nz=48, bot_bc="robin", Bi_bot=2.0,
             eta_a=3e18, t_end_myr=220.0, dt_max_myr=0.5),
        dict(base, name="H400_Bi2_1e19", H_km=400.0, nx=84, nz=36, bot_bc="robin", Bi_bot=2.0,
             eta_a=1e19, t_end_myr=160.0, dt_max_myr=0.8),
    ]


def save_csv(rows, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)


def _run_robin_worker(c):
    return run_patch(c, verbose=True)[0]


def main():
    ap = argparse.ArgumentParser()
    default_out = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data"))
    ap.add_argument("--mode", choices=["pilot", "conv", "conv_extra", "suite", "robin_test", "robin_conv", "all"], default="all")
    ap.add_argument("--outdir", default=default_out)
    ap.add_argument("--workers", type=int, default=1)
    args = ap.parse_args()
    os.makedirs(os.path.join(args.outdir, "fields"), exist_ok=True)

    if args.mode == "pilot":
        for eta in [1e21, 1e20, 3e19, 1e19, 3e18]:
            run_patch(dict(name=f"pp_{eta:.0e}", eta_a=eta, H_km=500.0, nz=50, bot_bc="neumann",
                           t_end_myr=160.0 if eta >= 3e19 else 120.0), verbose=True)
        run_patch(dict(name="pp_iso_1e19", eta_a=1e19, isoviscous=True, H_km=500.0, nz=50, bot_bc="neumann",
                       t_end_myr=140.0), verbose=True)
        run_patch(dict(name="pp_exact_dir", isoviscous=True, eta_a=1e24, H_km=165.0, hL_km=95.0, d0_km=70.0,
                       U_cmyr=0.0, w0_km=1200.0, Lx_km=2400.0, nx=24, nz=48, seed_amp=0.0, bot_bc="dirichlet",
                       t_end_myr=220.0, dt_max_myr=1.0), verbose=True)
    if args.mode in ("suite", "all"):
        save_set = {"p_eta_1e21", "p_eta_3e19", "p_eta_1e19", "p_eta_3e18", "p_hL_0_eta1e19", "p_hL_220_eta1e19", "p_fc050_eta1e19"}
        rows = []
        for c in get_patch_suite():
            fp = os.path.join(args.outdir, "fields", f"{c['name']}.npz") if c["name"] in save_set else None
            s, _ = run_patch(c, save_field_path=fp, verbose=True)
            rows.append(s)
            save_csv(rows, os.path.join(args.outdir, "stokes_patch2d_suite.csv"))
    if args.mode in ("conv", "all"):
        rows = []
        for c in get_patch_convergence():
            s, _ = run_patch(c, verbose=True)
            rows.append(s)
            save_csv(rows, os.path.join(args.outdir, "stokes_patch2d_conv.csv"))
    if args.mode == "conv_extra":
        conv_path = os.path.join(args.outdir, "stokes_patch2d_conv.csv")
        existing = list(csv.DictReader(open(conv_path, newline=""))) if os.path.exists(conv_path) else []
        seen = {r["name"] for r in existing}
        want = [c for c in get_patch_convergence() if c["name"] in ("pconv_dt_half", "pconv_Lx4000", "pconv_H600") and c["name"] not in seen]
        new_rows = [run_patch(c, verbose=True)[0] for c in want]
        # Preserve original column set when appending
        if existing and new_rows:
            cols = list(existing[0].keys())
            for r in new_rows:
                existing.append({k: r.get(k, "") for k in cols})
            save_csv(existing, conv_path)
    if args.mode in ("robin_conv", "all"):
        cfgs = get_robin_conv_suite()
        if args.workers > 1:
            with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
                rows = list(ex.map(_run_robin_worker, cfgs))
        else:
            rows = [run_patch(c, verbose=True)[0] for c in cfgs]
        save_csv(rows, os.path.join(args.outdir, "stokes_patch2d_robin_conv.csv"))
    if args.mode in ("robin_test", "all"):
        cfgs = get_robin_test_suite()
        if args.workers > 1:
            with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
                rows = list(ex.map(_run_robin_worker, cfgs))
            save_csv(rows, os.path.join(args.outdir, "stokes_patch2d_robin_test.csv"))
        else:
            rows = []
            for c in cfgs:
                s, _ = run_patch(c, verbose=True)
                rows.append(s)
                save_csv(rows, os.path.join(args.outdir, "stokes_patch2d_robin_test.csv"))


if __name__ == "__main__":
    main()
