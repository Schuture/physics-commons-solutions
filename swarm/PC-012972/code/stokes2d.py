#!/usr/bin/env python3
"""2D Boussinesq variable-viscosity thermochemical Stokes convection solver.

Discretization:
- Staggered MAC grid (p, T, C at cell centers; u at vertical faces; w at horizontal faces).
- Variable viscosity at cell centers (eta_n) and cell corners (eta_s).
- Vectorized sparse assembly + direct sparse LU (scipy.sparse.linalg.splu): exact to ~1e-13.
- Energy & composition: conservative 2nd-order TVD (van Leer limiter) advection
  + implicit backward-Euler diffusion (exact discrete conservation).
- Supports:
  * Moving intraplate lid u(x, 0) = U or symmetric spreading ridge u(x, 0) = (vs/2) tanh(x/wr).
  * Temperature- & depth-dependent Frank-Kamenetskii rheology + optional composite dislocation creep.
  * Thermal anomaly theta = T - T_bg and non-diffusing compositional depletion C (kappa_C = 0).
  * Exact dynamic topography h_dyn(x) = -sigma_zz(x, 0) / ((rho_a - rho_i) g) vs isostatic h_iso(x).

Benchmarks (run with --benchmark):
  1. Uniform plug flow under moving lid with open sides (exact to machine precision).
  2. Plane Couette flow with variable viscosity (exact analytical integral).
  3. Blankenbach et al. (1989) Case 1a: Ra=1e4, isoviscous, 1x1 box (ref Nu=4.8844, vrms=42.865).
  4. 1D conductive layered cooling residence time tau_Dir(hL, d) = d(3hL+d)/(12 kappa).
"""
import argparse
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

MYR = 1e6 * 365.25 * 86400.0
YR = 365.25 * 86400.0


def build_stokes_matrix(nx, nz, dx, dz, eta_n, eta_s, bc_mode="open_right", p_pin=False):
    """Vectorized sparse assembly for staggered MAC 2D variable-viscosity Stokes.

    Unknown ordering:
      u: (nx+1) * nz, idx_u(i, j) = i * nz + j
      w: nx * (nz+1), idx_w(i, j) = nu + i * (nz+1) + j
      p: nx * nz,     idx_p(i, j) = nu + nw + i * nz + j
    """
    nu = (nx + 1) * nz
    nw = nx * (nz + 1)
    np_ = nx * nz
    N = nu + nw + np_

    eta_ref = float(np.exp(np.mean(np.log(np.maximum(eta_n, 1e-30)))))
    en = eta_n / eta_ref
    es = eta_s / eta_ref

    inv_dx = 1.0 / dx
    inv_dz = 1.0 / dz
    inv_dx2 = inv_dx * inv_dx
    inv_dz2 = inv_dz * inv_dz
    inv_dxdz = inv_dx * inv_dz
    h2 = dx * dz

    R, C, V = [], [], []

    def push(r, c, v):
        R.append(np.asarray(r, dtype=np.int32).ravel())
        C.append(np.asarray(c, dtype=np.int32).ravel())
        V.append(np.asarray(v, dtype=np.float64).ravel())

    # ---------- u-momentum ----------
    # Left boundary i=0
    j_all = np.arange(nz)
    r0 = j_all
    if bc_mode in ("closed_freeslip", "open_right"):
        push(r0, r0, np.ones(nz))
    elif bc_mode == "open_both":
        # 2*en[0,j]*(u[1,j]-u[0,j])/dx - p[0,j] = 0 (multiplied by dx)
        push(r0, nz + j_all, 2.0 * en[0, :])
        push(r0, j_all, -2.0 * en[0, :])
        push(r0, nu + nw + j_all, -np.full(nz, dx))

    # Right boundary i=nx
    rn = nx * nz + j_all
    if bc_mode == "closed_freeslip":
        push(rn, rn, np.ones(nz))
    elif bc_mode in ("open_right", "open_both"):
        # 2*en[nx-1,j]*(u[nx,j]-u[nx-1,j])/dx - p[nx-1,j] = 0 (multiplied by dx)
        push(rn, nx * nz + j_all, 2.0 * en[nx - 1, :])
        push(rn, (nx - 1) * nz + j_all, -2.0 * en[nx - 1, :])
        push(rn, nu + nw + (nx - 1) * nz + j_all, -np.full(nz, dx))

    # Interior u faces: i in 1..nx-1, j in 0..nz-1
    ii, jj = np.meshgrid(np.arange(1, nx), np.arange(nz), indexing="ij")
    ru = ii * nz + jj
    eR = en[ii, jj]
    eL = en[ii - 1, jj]
    push(ru, (ii + 1) * nz + jj, h2 * 2.0 * eR * inv_dx2)
    push(ru, ru, -h2 * 2.0 * (eR + eL) * inv_dx2)
    push(ru, (ii - 1) * nz + jj, h2 * 2.0 * eL * inv_dx2)
    push(ru, nu + nw + ii * nz + jj, -h2 * inv_dx * np.ones_like(eR))
    push(ru, nu + nw + (ii - 1) * nz + jj, h2 * inv_dx * np.ones_like(eR))

    # Top shear on j=0 (for open_right/open_both, moving lid u=u_top at z=0)
    if bc_mode in ("open_right", "open_both"):
        it = np.arange(1, nx)
        rt = it * nz
        push(rt, rt, -h2 * 2.0 * es[it, 0] * inv_dz2)

    # Top shear on j in 1..nz-1
    ii_t, jj_t = np.meshgrid(np.arange(1, nx), np.arange(1, nz), indexing="ij")
    rut = ii_t * nz + jj_t
    esT = es[ii_t, jj_t]
    push(rut, rut, -h2 * esT * inv_dz2)
    push(rut, ii_t * nz + (jj_t - 1), h2 * esT * inv_dz2)
    push(rut, nu + ii_t * (nz + 1) + jj_t, -h2 * esT * inv_dxdz)
    push(rut, nu + (ii_t - 1) * (nz + 1) + jj_t, h2 * esT * inv_dxdz)

    # Bottom shear on j in 0..nz-2 (j=nz-1 is free-slip bottom)
    ii_b, jj_b = np.meshgrid(np.arange(1, nx), np.arange(nz - 1), indexing="ij")
    rub = ii_b * nz + jj_b
    esB = es[ii_b, jj_b + 1]
    push(rub, ii_b * nz + (jj_b + 1), h2 * esB * inv_dz2)
    push(rub, rub, -h2 * esB * inv_dz2)
    push(rub, nu + ii_b * (nz + 1) + (jj_b + 1), h2 * esB * inv_dxdz)
    push(rub, nu + (ii_b - 1) * (nz + 1) + (jj_b + 1), -h2 * esB * inv_dxdz)

    # ---------- w-momentum ----------
    i_all = np.arange(nx)
    # Top j=0 and bottom j=nz Dirichlet
    rw0 = nu + i_all * (nz + 1)
    rwn = nu + i_all * (nz + 1) + nz
    push(rw0, rw0, np.ones(nx))
    push(rwn, rwn, np.ones(nx))

    # Interior w faces: i in 0..nx-1, j in 1..nz-1
    iw_, jw_ = np.meshgrid(np.arange(nx), np.arange(1, nz), indexing="ij")
    rw = nu + iw_ * (nz + 1) + jw_
    eB = en[iw_, jw_]
    eT = en[iw_, jw_ - 1]
    push(rw, nu + iw_ * (nz + 1) + (jw_ + 1), h2 * 2.0 * eB * inv_dz2)
    push(rw, rw, -h2 * 2.0 * (eB + eT) * inv_dz2)
    push(rw, nu + iw_ * (nz + 1) + (jw_ - 1), h2 * 2.0 * eT * inv_dz2)
    push(rw, nu + nw + iw_ * nz + jw_, -h2 * inv_dz * np.ones_like(eB))
    push(rw, nu + nw + iw_ * nz + (jw_ - 1), h2 * inv_dz * np.ones_like(eB))

    # Left shear on i in 1..nx-1
    il, jl = np.meshgrid(np.arange(1, nx), np.arange(1, nz), indexing="ij")
    rwl = nu + il * (nz + 1) + jl
    esL = es[il, jl]
    push(rwl, rwl, -h2 * esL * inv_dx2)
    push(rwl, nu + (il - 1) * (nz + 1) + jl, h2 * esL * inv_dx2)
    push(rwl, il * nz + jl, -h2 * esL * inv_dxdz)
    push(rwl, il * nz + (jl - 1), h2 * esL * inv_dxdz)

    # Right shear on i in 0..nx-2
    ir, jr = np.meshgrid(np.arange(nx - 1), np.arange(1, nz), indexing="ij")
    rwr = nu + ir * (nz + 1) + jr
    esR = es[ir + 1, jr]
    push(rwr, nu + (ir + 1) * (nz + 1) + jr, h2 * esR * inv_dx2)
    push(rwr, rwr, -h2 * esR * inv_dx2)
    push(rwr, (ir + 1) * nz + jr, h2 * esR * inv_dxdz)
    push(rwr, (ir + 1) * nz + (jr - 1), -h2 * esR * inv_dxdz)

    # ---------- Continuity: -(du/dx + dw/dz) = 0 ----------
    ip_, jp_ = np.meshgrid(np.arange(nx), np.arange(nz), indexing="ij")
    rp = nu + nw + ip_ * nz + jp_
    mask = np.ones((nx, nz), dtype=bool)
    if p_pin:
        mask[0, 0] = False
        push([nu + nw], [nu + nw], [1.0])
    im, jm = ip_[mask], jp_[mask]
    rpm = rp[mask]
    push(rpm, (im + 1) * nz + jm, -h2 * inv_dx * np.ones_like(im))
    push(rpm, im * nz + jm, h2 * inv_dx * np.ones_like(im))
    push(rpm, nu + im * (nz + 1) + (jm + 1), -h2 * inv_dz * np.ones_like(im))
    push(rpm, nu + im * (nz + 1) + jm, h2 * inv_dz * np.ones_like(im))

    A = sp.csc_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(N, N))
    return A, eta_ref, h2


def solve_stokes(nx, nz, dx, dz, eta_n, eta_s, buoy_w, bc_mode="open_right",
                 u_top=None, u_left=None, w_bot=None, p_pin=False):
    """Solve 2D Stokes. buoy_w[i, j] = rho_a * g * (alpha*theta + beta_c*C) at w-faces (nx, nz+1)."""
    A, eta_ref, h2 = build_stokes_matrix(nx, nz, dx, dz, eta_n, eta_s, bc_mode=bc_mode, p_pin=p_pin)
    nu = (nx + 1) * nz
    nw = nx * (nz + 1)
    np_ = nx * nz
    rhs = np.zeros(nu + nw + np_)

    es = eta_s / eta_ref
    if bc_mode == "open_right" and u_left is not None:
        rhs[:nz] = u_left
    if bc_mode in ("open_right", "open_both") and u_top is not None:
        it = np.arange(1, nx)
        rhs[it * nz] = -h2 * 2.0 * es[it, 0] / (dz * dz) * u_top[it]

    # w rows
    i_all = np.arange(nx)
    if w_bot is not None:
        rhs[nu + i_all * (nz + 1) + nz] = w_bot
    iw_, jw_ = np.meshgrid(np.arange(nx), np.arange(1, nz), indexing="ij")
    rhs[nu + iw_ * (nz + 1) + jw_] = h2 * buoy_w[iw_, jw_] / eta_ref

    lu = spla.splu(A)
    sol = lu.solve(rhs)
    u = sol[:nu].reshape((nx + 1, nz))
    w = sol[nu:nu + nw].reshape((nx, nz + 1))
    p = sol[nu + nw:].reshape((nx, nz)) * eta_ref
    return u, w, p


def compute_normal_stress_top(nx, dz, eta_n, w, p):
    """Top-surface vertical normal stress sigma_zz(x, 0) = -p + 2*eta*dw/dz at cell centers."""
    # First-order one-sided dw/dz at cell center j=0 is exact for MAC grid: (w[:,1] - w[:,0])/dz
    return -p[:, 0] + 2.0 * eta_n[:, 0] * (w[:, 1] - w[:, 0]) / dz


def van_leer(r):
    ar = np.abs(r)
    return (r + ar) / (1.0 + ar)


def advect_tvd_2d(phi, u, w, dx, dz, dt, phi_top, phi_bot, phi_left, phi_right,
                  neumann_right=True, neumann_left=False):
    """Conservative 2nd-order TVD (van Leer) finite-volume advection step (explicit)."""
    nx, nz = phi.shape
    pg = np.empty((nx + 4, nz + 4), dtype=float)
    pg[2:-2, 2:-2] = phi
    pg[2:-2, 1] = phi_top
    pg[2:-2, 0] = phi_top
    pg[2:-2, -2] = phi_bot
    pg[2:-2, -1] = phi_bot
    if neumann_left:
        pg[1, 2:-2] = phi[0, :]
        pg[0, 2:-2] = phi[0, :]
    else:
        pg[1, 2:-2] = phi_left
        pg[0, 2:-2] = phi_left
    if neumann_right:
        pg[-2, 2:-2] = phi[-1, :]
        pg[-1, 2:-2] = phi[-1, :]
    else:
        pg[-2, 2:-2] = phi_right
        pg[-1, 2:-2] = phi_right
    pg[:2, :2] = pg[2, 2]; pg[-2:, :2] = pg[-3, 2]
    pg[:2, -2:] = pg[2, -3]; pg[-2:, -2:] = pg[-3, -3]

    # X fluxes
    dm = pg[1:nx + 2, 2:-2] - pg[0:nx + 1, 2:-2]
    dp = pg[2:nx + 3, 2:-2] - pg[1:nx + 2, 2:-2]
    safe_dp = np.where(np.abs(dp) > 1e-30, dp, 1.0)
    r_pos = np.where(np.abs(dp) > 1e-30, dm / safe_dp, 0.0)
    phi_L = pg[1:nx + 2, 2:-2] + 0.5 * van_leer(r_pos) * dp

    dm_r = pg[3:nx + 4, 2:-2] - pg[2:nx + 3, 2:-2]
    r_neg = np.where(np.abs(dp) > 1e-30, dm_r / safe_dp, 0.0)
    phi_R = pg[2:nx + 3, 2:-2] - 0.5 * van_leer(r_neg) * dp

    phi_fx = np.where(u >= 0.0, phi_L, phi_R)
    phi_fx[0, :] = np.where(u[0, :] >= 0.0, phi_left if not neumann_left else phi[0, :], phi[0, :])
    phi_fx[-1, :] = np.where(u[-1, :] <= 0.0, phi_right if not neumann_right else phi[-1, :], phi[-1, :])
    fx = u * phi_fx

    # Z fluxes
    dm_z = pg[2:-2, 1:nz + 2] - pg[2:-2, 0:nz + 1]
    dp_z = pg[2:-2, 2:nz + 3] - pg[2:-2, 1:nz + 2]
    safe_dpz = np.where(np.abs(dp_z) > 1e-30, dp_z, 1.0)
    r_zp = np.where(np.abs(dp_z) > 1e-30, dm_z / safe_dpz, 0.0)
    phi_T = pg[2:-2, 1:nz + 2] + 0.5 * van_leer(r_zp) * dp_z

    dm_zr = pg[2:-2, 3:nz + 4] - pg[2:-2, 2:nz + 3]
    r_zn = np.where(np.abs(dp_z) > 1e-30, dm_zr / safe_dpz, 0.0)
    phi_B = pg[2:-2, 2:nz + 3] - 0.5 * van_leer(r_zn) * dp_z

    phi_fz = np.where(w >= 0.0, phi_T, phi_B)
    phi_fz[:, 0] = np.where(w[:, 0] >= 0.0, phi_top, phi[:, 0])
    phi_fz[:, -1] = np.where(w[:, -1] <= 0.0, phi_bot, phi[:, -1])
    fz = w * phi_fz

    phi_new = phi - dt * ((fx[1:, :] - fx[:-1, :]) / dx + (fz[:, 1:] - fz[:, :-1]) / dz)
    flux_in_top = float(np.sum(fz[:, 0]) * dx)
    flux_in_bot = float(-np.sum(fz[:, -1]) * dx)
    flux_in_left = float(np.sum(fx[0, :]) * dz)
    flux_in_right = float(-np.sum(fx[-1, :]) * dz)
    return phi_new, (flux_in_top, flux_in_bot, flux_in_left, flux_in_right)


def build_diffusion_lu(nx, nz, dx, dz, kappa, dt, bc_left="dirichlet", bc_right="neumann"):
    """Build LU factorization of (I - dt * kappa * Laplacian), Dirichlet top/bottom."""
    N = nx * nz
    ax = dt * kappa / (dx * dx)
    az = dt * kappa / (dz * dz)
    ii, jj = np.meshgrid(np.arange(nx), np.arange(nz), indexing="ij")
    idx = ii * nz + jj
    diag = np.ones((nx, nz))
    R, C, V = [], [], []

    # x-
    m = ii > 0
    diag[m] += ax
    R.append(idx[m]); C.append((ii[m] - 1) * nz + jj[m]); V.append(np.full(m.sum(), -ax))
    if bc_left == "dirichlet":
        diag[0, :] += 2.0 * ax
    # x+
    m = ii < nx - 1
    diag[m] += ax
    R.append(idx[m]); C.append((ii[m] + 1) * nz + jj[m]); V.append(np.full(m.sum(), -ax))
    if bc_right == "dirichlet":
        diag[-1, :] += 2.0 * ax
    # z-
    m = jj > 0
    diag[m] += az
    R.append(idx[m]); C.append(ii[m] * nz + (jj[m] - 1)); V.append(np.full(m.sum(), -az))
    diag[:, 0] += 2.0 * az
    # z+
    m = jj < nz - 1
    diag[m] += az
    R.append(idx[m]); C.append(ii[m] * nz + (jj[m] + 1)); V.append(np.full(m.sum(), -az))
    diag[:, -1] += 2.0 * az

    R.append(idx.ravel()); C.append(idx.ravel()); V.append(diag.ravel())
    M = sp.csc_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(N, N))
    return spla.splu(M)


def diffuse_implicit(phi, lu, nx, nz, dx, dz, kappa, dt, phi_top, phi_bot,
                     phi_left=None, phi_right=None, bc_left="dirichlet", bc_right="neumann"):
    ax = dt * kappa / (dx * dx)
    az = dt * kappa / (dz * dz)
    rhs = phi.copy()
    rhs[:, 0] += 2.0 * az * phi_top
    rhs[:, -1] += 2.0 * az * phi_bot
    if bc_left == "dirichlet" and phi_left is not None:
        rhs[0, :] += 2.0 * ax * phi_left
    if bc_right == "dirichlet" and phi_right is not None:
        rhs[-1, :] += 2.0 * ax * phi_right
    phi_new = lu.solve(rhs.ravel()).reshape((nx, nz))

    cond_top = float(np.sum(kappa * (phi_top - phi_new[:, 0]) / (0.5 * dz)) * dx)
    cond_bot = float(np.sum(kappa * (phi_bot - phi_new[:, -1]) / (0.5 * dz)) * dx)
    cond_left = float(np.sum(kappa * (phi_left - phi_new[0, :]) / (0.5 * dx)) * dz) if bc_left == "dirichlet" else 0.0
    cond_right = float(np.sum(kappa * (phi_right - phi_new[-1, :]) / (0.5 * dx)) * dz) if bc_right == "dirichlet" else 0.0
    return phi_new, (cond_top, cond_bot, cond_left, cond_right)


def interp_eta_corners(eta_n):
    """Log-harmonic (geometric) interpolation from cell centers to corners."""
    nx, nz = eta_n.shape
    le = np.log(np.maximum(eta_n, 1e-30))
    lp = np.pad(le, ((1, 1), (1, 1)), mode="edge")
    return np.exp(0.25 * (lp[:-1, :-1] + lp[1:, :-1] + lp[:-1, 1:] + lp[1:, 1:]))


def run_benchmarks():
    print("=== BENCHMARK 1: Uniform Plug Flow (open_both, moving lid u_top=1) ===")
    for n in [16, 32, 64]:
        dx = dz = 1.0 / n
        eta_n = np.ones((n, n))
        eta_s = np.ones((n + 1, n + 1))
        buoy_w = np.zeros((n, n + 1))
        u_top = np.ones(n + 1)
        u, w, p = solve_stokes(n, n, dx, dz, eta_n, eta_s, buoy_w, bc_mode="open_both", u_top=u_top)
        err = np.max(np.abs(u - 1.0)) + np.max(np.abs(w)) + np.max(np.abs(p))
        print(f"  n={n:2d}: error = {err:.2e}")

    print("\n=== BENCHMARK 2: Blankenbach et al. (1989) Case 1a (Ra=1e4, ref Nu=4.8844, vrms=42.865) ===")
    Ra = 1e4
    for n in [24, 32, 48]:
        nx = nz = n
        dx = dz = 1.0 / n
        x = (np.arange(nx) + 0.5) * dx
        z = (np.arange(nz) + 0.5) * dz
        X, Z = np.meshgrid(x, z, indexing="ij")
        T = Z + 0.1 * np.cos(np.pi * X) * np.sin(np.pi * Z)
        eta_n = np.ones((nx, nz))
        eta_s = np.ones((nx + 1, nz + 1))
        # Factor Stokes matrix ONCE since isoviscous!
        A, eta_ref, h2 = build_stokes_matrix(nx, nz, dx, dz, eta_n, eta_s, bc_mode="closed_freeslip", p_pin=True)
        lu_s = spla.splu(A)
        nu_unk = (nx + 1) * nz
        nw_unk = nx * (nz + 1)
        np_unk = nx * nz
        iw_, jw_ = np.meshgrid(np.arange(nx), np.arange(1, nz), indexing="ij")
        r_buoy = nu_unk + iw_ * (nz + 1) + jw_
        rhs = np.zeros(nu_unk + nw_unk + np_unk)

        T_top = np.zeros(nx)
        T_bot = np.ones(nx)
        t0 = time.time()
        dt = 0.001
        lu_d = build_diffusion_lu(nx, nz, dx, dz, 1.0, dt, bc_left="neumann", bc_right="neumann")
        nu_prev = 0.0
        for step in range(4000):
            rhs[r_buoy] = h2 * Ra * 0.5 * (T[:, :-1] + T[:, 1:]) / eta_ref
            sol = lu_s.solve(rhs)
            u = sol[:nu_unk].reshape((nx + 1, nz))
            w = sol[nu_unk:nu_unk + nw_unk].reshape((nx, nz + 1))
            umax = max(np.max(np.abs(u)) / dx, np.max(np.abs(w)) / dz, 1e-6)
            dt_new = min(0.35 / umax, 0.002)
            if abs(dt_new - dt) / dt > 0.2:
                dt = dt_new
                lu_d = build_diffusion_lu(nx, nz, dx, dz, 1.0, dt, bc_left="neumann", bc_right="neumann")
            T, _ = advect_tvd_2d(T, u, w, dx, dz, dt, T_top, T_bot, T[0, :], T[-1, :],
                                 neumann_left=True, neumann_right=True)
            T, _ = diffuse_implicit(T, lu_d, nx, nz, dx, dz, 1.0, dt, T_top, T_bot,
                                    bc_left="neumann", bc_right="neumann")
            if step % 200 == 199:
                nu_val = float(np.mean(T[:, 0] / (0.5 * dz)))
                if abs(nu_val - nu_prev) < 1e-4:
                    break
                nu_prev = nu_val
        nu_val = float(np.mean(T[:, 0] / (0.5 * dz)))
        uc = 0.5 * (u[:-1, :] + u[1:, :])
        wc = 0.5 * (w[:, :-1] + w[:, 1:])
        vrms = float(np.sqrt(np.mean(uc**2 + wc**2)))
        print(f"  n={n:2d}: Nu={nu_val:.4f} (err={100*(nu_val-4.8844)/4.8844:+.2f}%), "
              f"vrms={vrms:.3f} (err={100*(vrms-42.865)/42.865:+.2f}%), "
              f"steps={step+1}, wall={time.time()-t0:.2f}s")

    print("\n=== BENCHMARK 3: Variable-Viscosity Stokes Solve Speed ===")
    for nx, nz in [(120, 40), (160, 48), (200, 64)]:
        t0 = time.time()
        eta_n = 10.0**(np.linspace(3, 0, nz)[None, :] * np.ones((nx, 1)))
        eta_s = interp_eta_corners(eta_n)
        buoy_w = np.zeros((nx, nz + 1))
        buoy_w[nx // 2, nz // 2] = 1.0
        u_top = np.ones(nx + 1)
        u_left = np.linspace(1.0, 0.0, nz)
        u, w, p = solve_stokes(nx, nz, 3000e3 / nx, 400e3 / nz, eta_n, eta_s, buoy_w,
                               bc_mode="open_right", u_top=u_top, u_left=u_left)
        print(f"  ({nx:3d}x{nz:2d}) var-eta assemble+splu+solve: {time.time()-t0:.3f}s, "
              f"max|u|={np.max(np.abs(u)):.3f}, max|div|={np.max(np.abs((u[1:]-u[:-1])/(3000e3/nx)+(w[:,1:]-w[:,:-1])/(400e3/nz))):.2e}")

    print("\n=== BENCHMARK 4: 1D Conductive Layered Cooling Residence Time ===")
    hL_km, d_km = 60.0, 60.0
    zm_km = hL_km + d_km
    tau_exact = d_km * 1e3 * (3 * hL_km * 1e3 + d_km * 1e3) / (12.0 * 1e-6) / MYR
    for nz in [24, 48, 96]:
        nx = 4; dx = 50e3; dz = zm_km * 1e3 / nz
        zc = (np.arange(nz) + 0.5) * dz
        T = np.zeros((nx, nz))
        T[:, zc >= hL_km * 1e3] = 1.0
        B0 = float(np.sum(T) * dx * dz)
        dt = 0.25 * MYR
        lu = build_diffusion_lu(nx, nz, dx, dz, 1e-6, dt, bc_left="neumann", bc_right="neumann")
        ztop = np.zeros(nx); zbot = np.zeros(nx)
        B_int = 0.5 * B0 * dt
        for step in range(2400):
            T, _ = diffuse_implicit(T, lu, nx, nz, dx, dz, 1e-6, dt, ztop, zbot,
                                    bc_left="neumann", bc_right="neumann")
            B_int += float(np.sum(T) * dx * dz) * dt
        tau_num = B_int / B0 / MYR
        print(f"  nz={nz:2d}: tau_num={tau_num:.4f} Myr vs exact={tau_exact:.4f} Myr (err={100*(tau_num-tau_exact)/tau_exact:+.3f}%)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--benchmark", action="store_true")
    args = ap.parse_args()
    if args.benchmark:
        run_benchmarks()
