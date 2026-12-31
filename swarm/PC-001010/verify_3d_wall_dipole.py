#!/usr/bin/env python3
"""
Independent 3D & Stochastic Verification Suite for Wall-Rest-Frame Void Magnetization
(PC-001010).

Complements void_mag_transport.py with seven independent verification checks:
  1. Full 3D Cartesian vector-potential IMEX/ADI PDE (diffusive gauge Phi = -(eta/a^2) div A,
     div(B) = 0 identically) on the symmetry quadrant y>=0, z>=0 for the dominant
     WALL-PARALLEL DIPOLE orientation (m || e_y, on-axis B_yy) in the FULL 3D nonlinear
     spherical HSW velocity field across comp (0.95), bucket (1.15), and small_comp (0.80)
     at BOTH eta=4.3 (Markovian scale, plus 3-grid convergence up to 147x61x61, Nt=220)
     and eta=0.33 (non-Markovian void diffusivity scale);
  2. Direct 3D finite-difference PDE residual and div(B)=0 verification of the exact
     3D anisotropic Kraichnan-Mehler linear-shear dipole kernel (Eq. 13);
  3. Direct 100,000-particle 3D RK2 stochastic Lagrangian Monte Carlo verification
     (linear shear vs full nonlinear 3D spherical HSW for both Gaussian OU turbulence
     — std and 99.9th-percentile tail — and 3D bounded-speed telegraph) plus O(N^2)
     double-quadrature verification of wall-rest-frame sigma_{x,wall};
  4. Direct exact CFL=1 Lagrangian-coordinate wall-rest-frame hyperbolic Cattaneo-telegraph
     PDE verifying machine-zero field outside chi_max_wall and order-unity wake inside;
  5. Radial scan of HSW density contrast delta(r) and tidal convergence rate
     kappa = -dv_pec/dr across the void wall/ridge r/R_v in [0.9, 1.3];
  6. B_min sensitivity scan across [1e-18, 1e-16] G;
  7. Additional geometry & closure robustness checks: anisotropic cosmic-web wall geometry
     (sheet/filament vs spherical wall), wall-galaxy ridge offset (r_gal/R_v in [0.9, 1.1])
     and accretion-shocked wall flow (x_sh = 0.5-1.0 Mpc), triaxial/ellipsoidal void shell
     volume (1:0.8:0.6 and 1:0.75:0.5), and heavy-tailed non-Gaussian frozen-eddy velocity
     PDFs (3D exponential kurtosis 4.5 and exponential-speed kurtosis 10.8).

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
      python3 verify_3d_wall_dipole.py
"""
import json
import os
import time
import numpy as np
import void_mag_transport as vmt


def _thomas_axis0(a, b, c, d):
    """Vectorized tridiagonal solve along axis 0 for 1D arrays a, b, c and 3D rhs d."""
    N = len(b)
    cp = np.empty(N - 1)
    dp = np.empty_like(d)
    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]
    for i in range(1, N - 1):
        denom = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / denom
        dp[i] = (d[i] - a[i] * dp[i - 1]) / denom
    denom = b[N - 1] - a[N - 1] * cp[N - 2]
    dp[N - 1] = (d[N - 1] - a[N - 1] * dp[N - 2]) / denom
    x = np.empty_like(d)
    x[N - 1] = dp[N - 1]
    for i in range(N - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def solve_3d_parallel_dipole(eta_bar=4.3, R_v=22.0, delta_c=-0.85, rs_over_R=0.95,
                             mode="nonlinear", zi=2.0, Lx=5.5, Lp=4.5,
                             Nx=111, Np=46, Nt=160, eps_src=0.14):
    """
    Full 3D Cartesian vector-potential IMEX/ADI solver in the diffusive gauge
    (Phi = -(eta/a^2) div A => exact curl equals full 3D induction equation, div B = 0)
    on the symmetry quadrant y >= 0, z >= 0 for a wall-parallel dipole m = m e_y.
    Uses 3D Douglas-Gunn ADI for implicit diffusion + 2nd-order Adams-Bashforth advection.
    """
    x = np.linspace(-Lx, Lx, Nx)
    dx = x[1] - x[0]
    y = np.linspace(0.0, Lp, Np)
    dy = y[1] - y[0]
    dz = dy
    z = y.copy()

    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    m = vmt.BG_FID * vmt.RG_FID ** 3 / np.sqrt(2.0)
    My = m * (2.0 * np.pi * eps_src ** 2) ** (-1.5) * np.exp(-0.5 * (X ** 2 + Y ** 2 + Z ** 2) / (eps_src ** 2))
    Sx_s = (4.0 * np.pi) * (Z / (eps_src ** 2)) * My
    Sz_s = (4.0 * np.pi) * (-X / (eps_src ** 2)) * My

    if mode == "zero":
        vx0 = vy0 = vz0 = None
    elif mode == "linear":
        kin = vmt.hsw_wall_shear_rates(R_v=R_v, delta_c=delta_c, rs_over_R=rs_over_R)
        kw, kp = kin["kappa_wall_0_kms_per_Mpc"], kin["kappa_perp_0_kms_per_Mpc"]
        vx0 = -kw * X * vmt.MPC_PER_KMS_GYR
        vy0 = +kp * Y * vmt.MPC_PER_KMS_GYR
        vz0 = +kp * Z * vmt.MPC_PER_KMS_GYR
    elif mode == "nonlinear":
        r_void = np.sqrt((R_v - X) ** 2 + Y ** 2 + Z ** 2)
        v_void = vmt.hsw_vpec_kms(r_void, R_v=R_v, z=0.0, delta_c=delta_c, rs_over_R=rs_over_R)
        v_wall = float(vmt.hsw_vpec_kms(R_v, R_v=R_v, z=0.0, delta_c=delta_c, rs_over_R=rs_over_R))
        vx0 = (v_wall - v_void * ((R_v - X) / r_void)) * vmt.MPC_PER_KMS_GYR
        vy0 = (v_void * (Y / r_void)) * vmt.MPC_PER_KMS_GYR
        vz0 = (v_void * (Z / r_void)) * vmt.MPC_PER_KMS_GYR
    else:
        raise ValueError(mode)

    Ax = np.zeros((Nx, Np, Np))
    Ay = np.zeros((Nx, Np, Np))
    Az = np.zeros((Nx, Np, Np))

    def enforce_bc(Ax, Ay, Az):
        for A in (Ax, Ay, Az):
            A[0] = 0.0
            A[-1] = 0.0
            A[:, -1, :] = 0.0
            A[:, :, -1] = 0.0
        Ax[:, :, 0] = 0.0
        Ay[:, 0, :] = 0.0
        Ay[:, :, 0] = 0.0

    def lap_x(A):
        o = np.zeros_like(A)
        o[1:-1] = (A[2:] - 2.0 * A[1:-1] + A[:-2]) / (dx ** 2)
        return o

    def lap_y(A, ev):
        o = np.zeros_like(A)
        o[:, 1:-1, :] = (A[:, 2:, :] - 2.0 * A[:, 1:-1, :] + A[:, :-2, :]) / (dy ** 2)
        if ev:
            o[:, 0, :] = 2.0 * (A[:, 1, :] - A[:, 0, :]) / (dy ** 2)
        return o

    def lap_z(A, ev):
        o = np.zeros_like(A)
        o[:, :, 1:-1] = (A[:, :, 2:] - 2.0 * A[:, :, 1:-1] + A[:, :, :-2]) / (dz ** 2)
        if ev:
            o[:, :, 0] = 2.0 * (A[:, :, 1] - A[:, :, 0]) / (dz ** 2)
        return o

    def df_x(A):
        o = np.zeros_like(A)
        o[1:-1] = (A[2:] - A[:-2]) / (2.0 * dx)
        return o

    def df_y(A, ev):
        o = np.zeros_like(A)
        o[:, 1:-1, :] = (A[:, 2:, :] - A[:, :-2, :]) / (2.0 * dy)
        if not ev:
            o[:, 0, :] = A[:, 1, :] / dy
        return o

    def df_z(A, ev):
        o = np.zeros_like(A)
        o[:, :, 1:-1] = (A[:, :, 2:] - A[:, :, :-2]) / (2.0 * dz)
        if not ev:
            o[:, :, 0] = A[:, :, 1] / dz
        return o

    def s_x(r, lam):
        n = Nx - 2
        a = np.full(n, -lam / (dx ** 2))
        b = np.full(n, 1.0 + 2.0 * lam / (dx ** 2))
        c = a.copy()
        o = np.zeros_like(r)
        o[1:-1] = _thomas_axis0(a, b, c, r[1:-1])
        return o

    def s_y(r, lam, ev):
        o = np.zeros_like(r)
        if ev:
            n = Np - 1
            a = np.full(n, -lam / (dy ** 2))
            a[0] = 0.0
            b = np.full(n, 1.0 + 2.0 * lam / (dy ** 2))
            c = np.full(n, -lam / (dy ** 2))
            c[0] = -2.0 * lam / (dy ** 2)
            o[:, :-1, :] = np.swapaxes(_thomas_axis0(a, b, c, np.swapaxes(r[:, :-1, :], 0, 1)), 0, 1)
        else:
            n = Np - 2
            a = np.full(n, -lam / (dy ** 2))
            b = np.full(n, 1.0 + 2.0 * lam / (dy ** 2))
            c = a.copy()
            o[:, 1:-1, :] = np.swapaxes(_thomas_axis0(a, b, c, np.swapaxes(r[:, 1:-1, :], 0, 1)), 0, 1)
        return o

    def s_z(r, lam, ev):
        o = np.zeros_like(r)
        if ev:
            n = Np - 1
            a = np.full(n, -lam / (dz ** 2))
            a[0] = 0.0
            b = np.full(n, 1.0 + 2.0 * lam / (dz ** 2))
            c = np.full(n, -lam / (dz ** 2))
            c[0] = -2.0 * lam / (dz ** 2)
            o[:, :, :-1] = np.swapaxes(_thomas_axis0(a, b, c, np.swapaxes(r[:, :, :-1], 0, 2)), 0, 2)
        else:
            n = Np - 2
            a = np.full(n, -lam / (dz ** 2))
            b = np.full(n, 1.0 + 2.0 * lam / (dz ** 2))
            c = a.copy()
            o[:, :, 1:-1] = np.swapaxes(_thomas_axis0(a, b, c, np.swapaxes(r[:, :, 1:-1], 0, 2)), 0, 2)
        return o

    def dg_step(A, ey, ez, adv_dt, src_dt, lam):
        LxA = lap_x(A)
        LyA = lap_y(A, ey)
        LzA = lap_z(A, ez)
        A1 = s_x(A + lam * (LxA + 2.0 * LyA + 2.0 * LzA) + adv_dt + src_dt, lam)
        A2 = s_y(A1 - lam * LyA, lam, ey)
        return s_z(A2 - lam * LzA, lam, ez)

    t_tot = float(np.interp(zi, vmt._Z_TAB, vmt._TLB_TAB))
    t_grid = t_tot * (np.linspace(0.0, 1.0, Nt + 1) ** 2)
    z_grid = np.interp(t_tot - t_grid, vmt._TLB_TAB, vmt._Z_TAB)
    eta_u = eta_bar * vmt.MPC_PER_KMS_GYR

    Ex_p = Ey_p = Ez_p = None
    dt_p = 1.0
    for n in range(Nt):
        dt = t_grid[n + 1] - t_grid[n]
        zm = 0.5 * (z_grid[n] + z_grid[n + 1])
        am = 1.0 / (1.0 + zm)
        gm = am * vmt.E_z(zm) * vmt.f_growth(zm) * vmt.D_growth(zm) / vmt.f_growth(0.0)
        D = eta_u / (am ** 2)
        lam = 0.5 * dt * D
        fv = gm / am
        if mode == "zero":
            ax = ay = az = 0.0
        else:
            Bx = df_y(Az, True) - df_z(Ay, False)
            By = df_z(Ax, False) - df_x(Az)
            Bz = df_x(Ay) - df_y(Ax, True)
            Ex = fv * (vy0 * Bz - vz0 * By)
            Ey = fv * (vz0 * Bx - vx0 * Bz)
            Ez = fv * (vx0 * By - vy0 * Bx)
            if Ex_p is None:
                ax, ay, az = dt * Ex, dt * Ey, dt * Ez
            else:
                r_dt = dt / dt_p
                ax = dt * ((1.0 + 0.5 * r_dt) * Ex - 0.5 * r_dt * Ex_p)
                ay = dt * ((1.0 + 0.5 * r_dt) * Ey - 0.5 * r_dt * Ey_p)
                az = dt * ((1.0 + 0.5 * r_dt) * Ez - 0.5 * r_dt * Ez_p)
            Ex_p, Ey_p, Ez_p, dt_p = Ex, Ey, Ez, dt

        Ax = dg_step(Ax, True, False, ax, dt * D * Sx_s, lam)
        Ay = dg_step(Ay, False, False, ay, 0.0, lam)
        Az = dg_step(Az, True, True, az, dt * D * Sz_s, lam)
        enforce_bc(Ax, Ay, Az)

    By_ax = df_z(Ax, False)[:, 0, 0] - df_x(Az)[:, 0, 0]
    pos = x >= 0.0
    return x[pos], np.abs(By_ax[pos])


def exact_3d_Byy(x_arr, eta_bar, kw, kp, eps_src=0.14, zi=2.0, Nz=2000):
    """Exact analytic 3D Kraichnan-Mehler on-axis Byy with Gaussian source eps_src."""
    zs = zi * (np.linspace(0.0, 1.0, Nz + 1) ** 2)
    dz = np.diff(zs)
    a = 1.0 / (1.0 + zs)
    Hz = vmt.H_gyr(zs)
    gz = a * vmt.E_z(zs) * vmt.f_growth(zs) * vmt.D_growth(zs) / vmt.f_growth(0.0)
    Lx = np.zeros(Nz + 1)
    Lp = np.zeros(Nz + 1)
    Lx[1:] = np.cumsum(0.5 * (kw * gz[:-1] / Hz[:-1] + kw * gz[1:] / Hz[1:]) * dz * vmt.MPC_PER_KMS_GYR)
    Lp[1:] = np.cumsum(0.5 * (kp * gz[:-1] / Hz[:-1] + kp * gz[1:] / Hz[1:]) * dz * vmt.MPC_PER_KMS_GYR)
    Sx, Sp = np.exp(-Lx), np.exp(+Lp)
    dsb = eta_bar * (1.0 + zs) / Hz * vmt.MPC_PER_KMS_GYR
    sx = np.zeros(Nz + 1)
    sp = np.zeros(Nz + 1)
    sx[1:] = np.cumsum(0.5 * (dsb[:-1] * Sx[:-1] ** 2 + dsb[1:] * Sx[1:] ** 2) * dz)
    sp[1:] = np.cumsum(0.5 * (dsb[:-1] * Sp[:-1] ** 2 + dsb[1:] * Sp[1:] ** 2) * dz)
    Sxm, Spm = 0.5 * (Sx[:-1] + Sx[1:]), 0.5 * (Sp[:-1] + Sp[1:])
    sxm = 0.5 * (sx[:-1] + sx[1:]) + 0.5 * (eps_src ** 2) * (Sxm ** 2)
    spm = 0.5 * (sp[:-1] + sp[1:]) + 0.5 * (eps_src ** 2) * (Spm ** 2)
    ds0 = 0.5 * (dsb[:-1] + dsb[1:]) * dz
    m = vmt.BG_FID * vmt.RG_FID ** 3 / np.sqrt(2.0)
    I = ((4.0 * np.pi * sxm[None, :]) ** (-0.5)
         * (4.0 * np.pi * spm[None, :]) ** (-1.0)
         * np.exp(-0.25 * (x_arr[:, None] ** 2) / sxm[None, :]))
    By = np.sum(4.0 * np.pi * m * Spm[None, :]
                * ((Sxm[None, :] ** 2) * (0.5 / sxm[None, :] - 0.25 * (x_arr[:, None] ** 2) / (sxm[None, :] ** 2))
                   + (Spm[None, :] ** 2) * (0.5 / spm[None, :])) * I * ds0[None, :], axis=1)
    return np.abs(By)


def check_3d_kernel_pde_residual():
    """Verify exact 3D Kraichnan-Mehler linear-shear dipole kernel satisfies div(B)=0 and induction PDE."""
    Ax, Ap, eta = -0.3, +0.15, 0.25

    def B_imp(x, y, z, t, mvec):
        Sx, Sp = np.exp(Ax * t), np.exp(Ap * t)
        sx = eta * (np.exp(2.0 * Ax * t) - 1.0) / (2.0 * Ax)
        sp = eta * (np.exp(2.0 * Ap * t) - 1.0) / (2.0 * Ap)
        I = (4.0 * np.pi * sx) ** (-0.5) * (4.0 * np.pi * sp) ** (-1.0) * np.exp(-x ** 2 / (4.0 * sx) - (y ** 2 + z ** 2) / (4.0 * sp))
        Ax_o = (0.5 / sx - x ** 2 / (4.0 * sx ** 2)) * I
        Ay_o = (0.5 / sp - y ** 2 / (4.0 * sp ** 2)) * I
        Az_o = (0.5 / sp - z ** 2 / (4.0 * sp ** 2)) * I
        Axy_o = (-x * y / (4.0 * sx * sp)) * I
        Axz_o = (-x * z / (4.0 * sx * sp)) * I
        Ayz_o = (-y * z / (4.0 * sp ** 2)) * I
        Kxx, Kyy, Kzz = Sx ** 2 * Ax_o, Sp ** 2 * Ay_o, Sp ** 2 * Az_o
        Kxy, Kxz, Kyz = Sx * Sp * Axy_o, Sx * Sp * Axz_o, Sp ** 2 * Ayz_o
        trK = Kxx + Kyy + Kzz
        mx, my, mz = mvec
        return np.array([
            4.0 * np.pi * Sx * ((trK - Kxx) * mx - Kxy * my - Kxz * mz),
            4.0 * np.pi * Sp * (-Kxy * mx + (trK - Kyy) * my - Kyz * mz),
            4.0 * np.pi * Sp * (-Kxz * mx - Kyz * my + (trK - Kzz) * mz),
        ])

    x0, y0, z0, t0 = 0.7, 0.4, -0.3, 0.8
    mvec = (0.6, -0.5, 0.7)
    h, dt = 1e-4, 1e-5
    B0 = B_imp(x0, y0, z0, t0, mvec)
    dB_dt = (B_imp(x0, y0, z0, t0 + dt, mvec) - B_imp(x0, y0, z0, t0 - dt, mvec)) / (2.0 * dt)
    dBx = (B_imp(x0 + h, y0, z0, t0, mvec)[0] - B_imp(x0 - h, y0, z0, t0, mvec)[0]) / (2.0 * h)
    dBy = (B_imp(x0, y0 + h, z0, t0, mvec)[1] - B_imp(x0, y0 - h, z0, t0, mvec)[1]) / (2.0 * h)
    dBz = (B_imp(x0, y0, z0 + h, t0, mvec)[2] - B_imp(x0, y0, z0 - h, t0, mvec)[2]) / (2.0 * h)
    div_rel = abs(dBx + dBy + dBz) / (abs(dBx) + abs(dBy) + abs(dBz))
    lapB = (B_imp(x0 + h, y0, z0, t0, mvec) + B_imp(x0 - h, y0, z0, t0, mvec)
            + B_imp(x0, y0 + h, z0, t0, mvec) + B_imp(x0, y0 - h, z0, t0, mvec)
            + B_imp(x0, y0, z0 + h, t0, mvec) + B_imp(x0, y0, z0 - h, t0, mvec) - 6.0 * B0) / (h ** 2)

    def vxB(x, y, z):
        return np.cross(np.array([Ax * x, Ap * y, Ap * z]), B_imp(x, y, z, t0, mvec))

    dEx = (vxB(x0 + h, y0, z0) - vxB(x0 - h, y0, z0)) / (2.0 * h)
    dEy = (vxB(x0, y0 + h, z0) - vxB(x0, y0 - h, z0)) / (2.0 * h)
    dEz = (vxB(x0, y0, z0 + h) - vxB(x0, y0, z0 - h)) / (2.0 * h)
    curl_vxB = np.array([dEy[2] - dEz[1], dEz[0] - dEx[2], dEx[1] - dEy[0]])
    pde_rel = float(np.linalg.norm(dB_dt - (curl_vxB + eta * lapB)) / np.linalg.norm(dB_dt))
    return {"divB_rel": float(div_rel), "pde_residual_rel": pde_rel}


def check_ou_sde_and_2d_quadrature():
    """Verify wall-rest-frame non-Markovian sigma_{x,wall} via 100,000-particle 3D RK2 MC and O(N^2) quadrature."""
    zs_Y = np.array([0.01, 2.10, 5.23, 9.39])
    u_Y = np.array([20.7, 9.31, 3.64, 1.82])
    lam_Y = np.array([13.1, 3.49, 1.45, 0.761])
    pu = np.polyfit(np.log(1.0 + zs_Y), np.log(u_Y), 1)
    pl = np.polyfit(np.log(1.0 + zs_Y), np.log(lam_Y), 1)
    u_Y_fn = lambda z: float(np.exp(pu[1]) * (1.0 + z) ** pu[0])
    lam_Y_fn = lambda z: float(np.exp(pl[1]) * (1.0 + z) ** pl[0])

    kw_c = vmt.hsw_wall_shear_rates(22.0, -0.85, 0.95)["kappa_wall_0_kms_per_Mpc"]
    results = {}
    rng = np.random.default_rng(42)
    N_part = 100000
    N_steps = 400
    t_tot = float(np.interp(2.0, vmt._Z_TAB, vmt._TLB_TAB))
    dt = t_tot / N_steps
    ts = np.linspace(0.0, t_tot, N_steps + 1)
    zs_t = np.interp(t_tot - ts, vmt._TLB_TAB, vmt._Z_TAB)

    for label, ufn, lfn in [("Ghosh26_comp095", lambda z: 10.0, lambda z: 1.0),
                            ("Yamashita26_zi2_comp095", u_Y_fn, lam_Y_fn)]:
        # 1. Analytic O(Nz) recurrence from void_mag_transport
        sig_an = vmt.wall_xmag_nonmarkovian_tk_restframe(ufn, lfn, kw_c, 0.0, zi=2.0, Nz=2000)["sigma_x_wall"]

        # 2. Direct O(N^2) double quadrature
        N = 400
        zs = np.linspace(0.0, 2.0, N + 1)
        dz = 2.0 / N
        Hz = vmt.H_gyr(zs)
        a = 1.0 / (1.0 + zs)
        u_arr = np.array([ufn(z) for z in zs])
        l_arr = np.array([lfn(z) for z in zs])
        tc_arr = l_arr / (u_arr * vmt.MPC_PER_KMS_GYR)
        dphi = 1.0 / ((1.0 + zs) * Hz * tc_arr)
        phi = np.zeros(N + 1)
        phi[1:] = np.cumsum(0.5 * (dphi[:-1] + dphi[1:]) * dz)
        gz = a * vmt.E_z(zs) * vmt.f_growth(zs) * vmt.D_growth(zs) / vmt.f_growth(0.0)
        Lx = np.zeros(N + 1)
        Lx[1:] = np.cumsum(0.5 * (kw_c * gz[:-1] / Hz[:-1] + kw_c * gz[1:] / Hz[1:]) * dz * vmt.MPC_PER_KMS_GYR)
        KS = (u_arr / (np.sqrt(3.0) * Hz)) * vmt.MPC_PER_KMS_GYR * np.exp(-Lx)
        w = np.full(N + 1, dz)
        w[0] *= 0.5
        w[-1] *= 0.5
        C = np.exp(-np.abs(phi[:, None] - phi[None, :]))
        sig_2d = float(np.sqrt(np.sum((KS * w)[:, None] * (KS * w)[None, :] * C)))

        # 3. Direct 3D RK2 stochastic Lagrangian Monte Carlo comparing linear vs FULL NONLINEAR 3D spherical HSW
        #    for BOTH 3D Gaussian OU turbulence (std & 99.9th percentile tail) AND 3D bounded-speed telegraph!
        R_v = 22.0
        kin_c = vmt.hsw_wall_shear_rates(R_v, -0.85, 0.95)
        kp_c = kin_c["kappa_perp_0_kms_per_Mpc"]
        v_wall0 = kin_c["v_wall_0_kms"]
        r_tab = np.linspace(0.01, 45.0, 4501)
        v_tab = vmt.hsw_vpec_kms(r_tab, R_v=R_v, z=0.0, delta_c=-0.85, rs_over_R=0.95)

        def run_3d_mc(bounded):
            pos_lin = np.zeros((N_part, 3))
            pos_nl = np.zeros((N_part, 3))
            if not bounded:
                xi = rng.normal(0.0, 1.0, size=(N_part, 3))
            else:
                vec = rng.normal(0.0, 1.0, size=(N_part, 3))
                xi = vec / np.linalg.norm(vec, axis=1, keepdims=True) * np.sqrt(3.0)
            for k in range(N_steps):
                zm = 0.5 * (zs_t[k] + zs_t[k + 1])
                am = 1.0 / (1.0 + zm)
                gm = am * vmt.E_z(zm) * vmt.f_growth(zm) * vmt.D_growth(zm) / vmt.f_growth(0.0)
                fv = (gm / am) * vmt.MPC_PER_KMS_GYR
                tau_m = lfn(zm) / (ufn(zm) * vmt.MPC_PER_KMS_GYR)
                if not bounded:
                    e_dt = np.exp(-dt / tau_m)
                    xi_next = xi * e_dt + rng.normal(0.0, np.sqrt(1.0 - e_dt ** 2), size=(N_part, 3))
                else:
                    p_flip = 1.0 - np.exp(-dt / tau_m)
                    flip = rng.random(N_part) < p_flip
                    n_f = int(np.sum(flip))
                    xi_next = xi.copy()
                    if n_f > 0:
                        nv = rng.normal(0.0, 1.0, size=(n_f, 3))
                        xi_next[flip] = nv / np.linalg.norm(nv, axis=1, keepdims=True) * np.sqrt(3.0)
                v_turb = (ufn(zm) / (np.sqrt(3.0) * am)) * vmt.MPC_PER_KMS_GYR * 0.5 * (xi + xi_next)

                # 2nd-order midpoint (RK2) for linearized 3D shear
                pl_m = pos_lin + 0.5 * dt * (np.column_stack((-fv * kw_c * pos_lin[:, 0], fv * kp_c * pos_lin[:, 1], fv * kp_c * pos_lin[:, 2])) + v_turb)
                pos_lin += dt * (np.column_stack((-fv * kw_c * pl_m[:, 0], fv * kp_c * pl_m[:, 1], fv * kp_c * pl_m[:, 2])) + v_turb)

                # 2nd-order midpoint (RK2) for full nonlinear 3D spherical HSW
                def _vnl(p):
                    dx_c = R_v - p[:, 0]
                    r_v = np.sqrt(dx_c ** 2 + p[:, 1] ** 2 + p[:, 2] ** 2)
                    vv = np.interp(r_v, r_tab, v_tab)
                    return np.column_stack((fv * (v_wall0 - vv * (dx_c / r_v)),
                                            fv * (vv * (p[:, 1] / r_v)),
                                            fv * (vv * (p[:, 2] / r_v))))

                pnl_m = pos_nl + 0.5 * dt * (_vnl(pos_nl) + v_turb)
                pos_nl += dt * (_vnl(pnl_m) + v_turb)
                xi = xi_next
            return pos_lin[:, 0], pos_nl[:, 0]

        xl, xnl = run_3d_mc(bounded=False)
        bl, bnl = run_3d_mc(bounded=True)
        sig_mc = float(np.std(xl))
        sig_mc_nl = float(np.std(xnl))
        mc_se = sig_mc / np.sqrt(2.0 * N_part)
        results[label] = {
            "N_particles": N_part,
            "sigma_analytic_Mpc": sig_an,
            "sigma_2D_quad_Mpc": sig_2d,
            "rel_diff_2D_quad": abs(sig_2d - sig_an) / sig_an,
            "sigma_MC_100k_lin_Mpc": sig_mc,
            "sigma_MC_100k_nonlin3D_Mpc": sig_mc_nl,
            "nonlin3D_over_lin_std": sig_mc_nl / sig_mc,
            "nonlin3D_over_lin_q99p9": float(np.quantile(xnl, 0.999) / np.quantile(xl, 0.999)),
            "MC_1sigma_err_Mpc": mc_se,
            "MC_zscore": abs(sig_mc - sig_an) / mc_se,
            "rel_diff_MC": abs(sig_mc - sig_an) / sig_an,
            "bounded3D_max_lin_Mpc": float(np.max(bl)),
            "bounded3D_max_nonlin3D_Mpc": float(np.max(bnl)),
            "bounded3D_nonlin3D_over_lin_max": float(np.max(bnl) / np.max(bl)),
        }
    return results


def check_wall_restframe_telegraph_pde():
    """
    Exact CFL=1 Lagrangian-coordinate wall-rest-frame hyperbolic Cattaneo-telegraph PDE:
    In xi = x * S_x(0, z) and d(chi_wall) = S_x(0, z) * u(z)/(sqrt(3)*a) dt, the
    advective wall-shear telegraph system transforms to unit wave speed +-1, with exact
    light-cone cutoff at xi = x = chi_max_wall (machine zero outside, O(1) wake inside).
    """
    zs_Y = np.array([0.01, 2.10, 5.23, 9.39])
    u_Y = np.array([20.7, 9.31, 3.64, 1.82])
    lam_Y = np.array([13.1, 3.49, 1.45, 0.761])
    pu = np.polyfit(np.log(1.0 + zs_Y), np.log(u_Y), 1)
    pl = np.polyfit(np.log(1.0 + zs_Y), np.log(lam_Y), 1)
    u_Y_fn = lambda z: float(np.exp(pu[1]) * (1.0 + z) ** pu[0])
    lam_Y_fn = lambda z: float(np.exp(pl[1]) * (1.0 + z) ** pl[0])

    kw_c = vmt.hsw_wall_shear_rates(22.0, -0.85, 0.95)["kappa_wall_0_kms_per_Mpc"]
    kw_b = vmt.hsw_wall_shear_rates(22.0, -0.85, 1.15)["kappa_wall_0_kms_per_Mpc"]

    def solve_one(u_fn, lam_fn, kw0, zi=2.0, Xmax=0.30, dxi=0.0005):
        Nz = 4000
        zs = np.linspace(0.0, zi, Nz + 1)
        dz = zi / Nz
        Hz = vmt.H_gyr(zs)
        a = 1.0 / (1.0 + zs)
        g_z = a * vmt.E_z(zs) * vmt.f_growth(zs) * vmt.D_growth(zs) / vmt.f_growth(0.0)
        dLx = kw0 * g_z / Hz * vmt.MPC_PER_KMS_GYR
        Lx = np.zeros(Nz + 1)
        Lx[1:] = np.cumsum(0.5 * (dLx[:-1] + dLx[1:]) * dz)
        Sx = np.exp(-Lx)
        u = np.array([u_fn(z) for z in zs])
        lam = np.array([lam_fn(z) for z in zs])
        Kdz = (u / (np.sqrt(3.0) * Hz)) * vmt.MPC_PER_KMS_GYR * Sx
        chi_w = np.zeros(Nz + 1)
        chi_w[1:] = np.cumsum(0.5 * (Kdz[::-1][:-1] + Kdz[::-1][1:]) * dz)
        chi_tot = float(chi_w[-1])
        c_xi = (u[::-1] * (1.0 + zs[::-1]) / np.sqrt(3.0)) * vmt.MPC_PER_KMS_GYR * Sx[::-1]
        tau_c = lam[::-1] / (u[::-1] * vmt.MPC_PER_KMS_GYR)
        gam_tot = 1.0 / (c_xi * tau_c) + np.gradient(np.log(c_xi), chi_w, edge_order=2)

        Nchi = max(20, int(np.round(chi_tot / dxi)))
        dchi = chi_tot / Nchi
        xi = np.arange(0.0, Xmax + 0.5 * dchi, dchi)
        Nx = len(xi)
        Sx_rev = Sx[::-1]
        f_prev = np.zeros(Nx)
        f_curr = np.zeros(Nx)
        chi_ramp = 0.007
        for n in range(Nchi):
            ch_m = (n + 0.5) * dchi
            gm = 0.5 * float(np.interp(ch_m, chi_w, gam_tot)) * dchi
            ch_n = n * dchi
            bc_n = (1.0 / float(np.interp(ch_n, chi_w, Sx_rev))) * (1.0 - np.exp(-(ch_n / chi_ramp) ** 2) if ch_n < 10.0 * chi_ramp else 1.0)
            f_curr[0] = bc_n
            f_curr[-1] = 0.0
            lap = f_curr[2:] - 2.0 * f_curr[1:-1] + f_curr[:-2]
            f_next = np.zeros(Nx)
            f_next[1:-1] = (2.0 * f_curr[1:-1] - (1.0 - gm) * f_prev[1:-1] + lap) / (1.0 + gm)
            ch_np1 = (n + 1) * dchi
            f_next[0] = (1.0 / float(np.interp(ch_np1, chi_w, Sx_rev))) * (1.0 - np.exp(-(ch_np1 / chi_ramp) ** 2) if ch_np1 < 10.0 * chi_ramp else 1.0)
            f_prev, f_curr = f_curr, f_next
        x_front = float(xi[np.where(np.abs(f_curr) > 1e-12)[0][-1]])
        return {
            "chi_max_wall_Mpc": chi_tot,
            "pde_front_Mpc": x_front,
            "norm_amp_at_0p9_chi": float(np.interp(0.9 * chi_tot, xi, f_curr)),
            "norm_amp_at_chi_plus_5kpc": float(np.interp(chi_tot + 0.005, xi, np.abs(f_curr))),
        }

    out = {}
    for label, ufn, lfn in [("Ghosh26_zi2", lambda z: 10.0, lambda z: 1.0),
                            ("Yamashita26_zi2", u_Y_fn, lam_Y_fn)]:
        out[label] = {
            "no_shear": solve_one(ufn, lfn, 0.0),
            "comp_095": solve_one(ufn, lfn, kw_c),
            "bucket_115": solve_one(ufn, lfn, kw_b),
        }
    return out



def check_hsw_ridge_shear():
    """Scan HSW density delta(r) and tidal convergence rate kappa = -dv_pec/dr across r/R_v in [0.9, 1.3]."""
    out = {}
    for name, rs_R in [("small_comp_080", 0.80), ("comp_095", 0.95), ("bucket_115", 1.15)]:
        alpha = -2.0 * (rs_R - 2.0)
        beta = 17.5 * rs_R - 6.5 if rs_R < 0.91 else -9.8 * rs_R + 18.4
        rows = []
        for x in [0.90, 1.00, 1.10, 1.20, 1.30]:
            r = x * 22.0
            eps = 1e-3
            del_r = -0.85 * (1.0 - (x / rs_R) ** alpha) / (1.0 + x ** beta)
            v_r = float(vmt.hsw_vpec_kms(r, 22.0, 0.0, -0.85, rs_R))
            dv_dr = float((vmt.hsw_vpec_kms(r + eps, 22.0, 0.0, -0.85, rs_R)
                           - vmt.hsw_vpec_kms(r - eps, 22.0, 0.0, -0.85, rs_R)) / (2.0 * eps))
            rows.append({"r_over_Rv": x, "delta": float(del_r), "v_pec_kms": v_r, "kappa_kms_per_Mpc": -dv_dr})
        out[name] = rows
    return out



def check_bmin_sensitivity():
    """Verify logarithmic insensitivity of combined filling and velocity floor across B_min in [1e-18, 1e-16] G."""
    zs_Y = np.array([0.01, 2.10, 5.23, 9.39])
    u_Y = np.array([20.7, 9.31, 3.64, 1.82])
    lam_Y = np.array([13.1, 3.49, 1.45, 0.761])
    pu = np.polyfit(np.log(1.0 + zs_Y), np.log(u_Y), 1)
    pl = np.polyfit(np.log(1.0 + zs_Y), np.log(lam_Y), 1)
    u_Y_fn = lambda z: float(np.exp(pu[1]) * (1.0 + z) ** pu[0])
    lam_Y_fn = lambda z: float(np.exp(pl[1]) * (1.0 + z) ** pl[0])

    kin_c = vmt.hsw_wall_shear_rates(22.0, -0.85, 0.95)
    kw_c, kp_c = kin_c["kappa_wall_0_kms_per_Mpc"], kin_c["kappa_perp_0_kms_per_Mpc"]
    R_sdss, fV_sdss = vmt.sdss_void_fV_grid()

    out = {}
    for Bmin in [1e-18, 1e-17, 3e-17, 1e-16]:
        eta_r = vmt.solve_eta_req(vmt.FREQ_FID, vmt.NG_FID, vmt.FS_FID, "sdss", vmt.ZI_FID, Bmin=Bmin)
        r_star_r = np.sqrt(2.0 * vmt.q_H(vmt.ZI_FID) * eta_r * vmt.MPC_PER_KMS_GYR * vmt.T_HUBBLE)
        u_cs = float(np.sqrt(3.0) * r_star_r / (vmt.tau_com_gyr(vmt.ZI_FID) * vmt.MPC_PER_KMS_GYR))
        row = {"eta_req_zero_flow": eta_r, "u_min_CS_Gauss_kms": u_cs}
        for label, ufn, lfn, zi_s in [
            ("Ghosh26_CosmicWeb", lambda z: 10.0, lambda z: 1.0, 2.0),
            ("Yamashita26_TNG50_zi2", u_Y_fn, lam_Y_fn, 2.0),
            ("Yamashita26_TNG50_zi10", u_Y_fn, lam_Y_fn, 10.0),
        ]:
            tk = vmt.taylor_kraichnan_transport(ufn, lfn, zi=zi_s, Nz=1000, kolmogorov=False)
            wc = vmt.wall_xmag_nonmarkovian_tk_restframe(ufn, lfn, kw_c, kp_c, Bmin=Bmin, zi=zi_s, Nz=1000)
            xw = wc["x_wall_TK"]
            fin = vmt.moorman_luminosity_fin(tk["sigma_x_TK"], gamma_R=0.30, gamma_B=0.0, Bmin=Bmin)["f_in"]
            fsh = float(np.trapezoid((1.0 - (1.0 - xw / R_sdss) ** 3) * fV_sdss, R_sdss))
            ftot_tk = vmt.FS_FID + (1.0 - vmt.FS_FID) * (1.0 - (1.0 - fsh) * (1.0 - fin))
            xw_c = vmt.RG_FID + wc["chi_max_wall"]
            fin_c = vmt.moorman_luminosity_fin(tk["sigma_x_TK"], gamma_R=0.30, gamma_B=0.0, Bmin=Bmin, causal_cap=tk["chi_max_causal"])["f_in"]
            fsh_c = float(np.trapezoid((1.0 - (1.0 - xw_c / R_sdss) ** 3) * fV_sdss, R_sdss))
            ftot_c = vmt.FS_FID + (1.0 - vmt.FS_FID) * (1.0 - (1.0 - fsh_c) * (1.0 - fin_c))
            row[label] = {"x_wall_TK": xw, "f_tot_TK_comp": ftot_tk, "f_tot_Causal_comp": ftot_c}
        out[f"Bmin_{Bmin:.0e}"] = row
    return out


def check_geometry_shock_and_nongaussian():
    """
    Test sensitivity to:
      (a) Anisotropic cosmic-web wall geometry (sheet, filament vs spherical void wall);
      (b) Wall-galaxy placement on HSW ridge (r_gal/R_v in [0.9, 1.1]) and wall accretion
          shocks (v_rel = 0 for x < x_sh = 0.5, 1.0 Mpc);
      (c) Triaxial/ellipsoidal void shell volume fraction (exact inner parallel body);
      (d) Heavy-tailed non-Gaussian intermittent frozen-eddy velocity PDFs via the exact
          general-PDF sustained-dipole identity (verified to machine precision against Seller & Sigl).
    """
    res = {}

    # (a) General diagonal 3D Kraichnan-Mehler shear (sheet & filament vs spherical wall)
    def wall_3d_diag(eta_bar, kx, ky, kz, zi=2.0, Nz=1000):
        zs = zi * (np.linspace(0.0, 1.0, Nz + 1) ** 2)
        dz = np.diff(zs)
        a = 1.0 / (1.0 + zs)
        Hz = vmt.H_gyr(zs)
        gz = a * vmt.E_z(zs) * vmt.f_growth(zs) * vmt.D_growth(zs) / vmt.f_growth(0.0)
        dsb = eta_bar * (1.0 + zs) / Hz * vmt.MPC_PER_KMS_GYR

        def S_and_s(kv):
            L = np.zeros(Nz + 1)
            L[1:] = np.cumsum(0.5 * (kv * gz[:-1] / Hz[:-1] + kv * gz[1:] / Hz[1:]) * dz * vmt.MPC_PER_KMS_GYR)
            S = np.exp(L)
            s = np.zeros(Nz + 1)
            s[1:] = np.cumsum(0.5 * (dsb[:-1] * S[:-1] ** 2 + dsb[1:] * S[1:] ** 2) * dz)
            return 0.5 * (S[:-1] + S[1:]), 0.5 * (s[:-1] + s[1:])

        Sx, sx = S_and_s(kx)
        Sy, sy = S_and_s(ky)
        Sz, sz = S_and_s(kz)
        ds0 = 0.5 * (dsb[:-1] + dsb[1:]) * dz
        xs = np.geomspace(vmt.RG_FID, 10.0, 260)
        m = vmt.BG_FID * vmt.RG_FID ** 3 / np.sqrt(2.0)
        I = ((4.0 * np.pi * sx[None, :]) ** (-0.5)
             * (4.0 * np.pi * sy[None, :]) ** (-0.5)
             * (4.0 * np.pi * sz[None, :]) ** (-0.5)
             * np.exp(-0.25 * (xs[:, None] ** 2) / sx[None, :]))
        wI = (4.0 * np.pi * m) * I * ds0[None, :]
        Ax = 0.5 / sx[None, :] - 0.25 * (xs[:, None] ** 2) / (sx[None, :] ** 2)
        Ay = 0.5 / sy[None, :]
        Az = 0.5 / sz[None, :]
        Bxx = np.sum(Sx[None, :] * (Sy[None, :] ** 2 * Ay + Sz[None, :] ** 2 * Az) * wI, axis=1)
        Byy = np.sum(Sy[None, :] * (Sx[None, :] ** 2 * Ax + Sz[None, :] ** 2 * Az) * wI, axis=1)
        Bzz = np.sum(Sz[None, :] * (Sx[None, :] ** 2 * Ax + Sy[None, :] ** 2 * Ay) * wI, axis=1)
        return vmt.rmag_from_profile(xs, np.sqrt((1.0 / 3.0) * (Bxx ** 2 + Byy ** 2 + Bzz ** 2)))

    kin_c = vmt.hsw_wall_shear_rates(22.0, -0.85, 0.95)
    kw, kp = kin_c["kappa_wall_0_kms_per_Mpc"], kin_c["kappa_perp_0_kms_per_Mpc"]
    x_no = wall_3d_diag(4.3, 0.0, 0.0, 0.0)
    res["anisotropic_wall_geometry_eta4p3"] = {}
    for lbl, (kx, ky, kz) in [
        ("spherical_wall", (-kw, +kp, +kp)),
        ("sheet_1d", (-kw, 0.0, 0.0)),
        ("filament_comp", (-kw, -kw, +kp)),
        ("filament_incomp", (-kw, -kw, +2.0 * kw)),
    ]:
        xv = wall_3d_diag(4.3, kx, ky, kz)
        res["anisotropic_wall_geometry_eta4p3"][lbl] = {"x_wall_Mpc": xv, "ratio": xv / x_no}

    # (b) Wall-galaxy ridge offset & accretion-shocked wall (1D HSW SG-PDE, eta=4.3)
    def solve_1d_wall_var(eta_bar, rs_over_R=0.95, r_gal_over_Rv=1.0, x_shock=0.0, Nr=600, Nt=800):
        R_v = 22.0
        r_gal = r_gal_over_Rv * R_v
        s = np.linspace(0.0, 1.0, Nr)
        x_from_wall = r_gal * np.sinh(5.0 * s) / np.sinh(5.0)
        r = r_gal - x_from_wall[::-1]
        r[0] = 0.0
        r[-1] = r_gal
        h_face = np.diff(r)
        r_mid = 0.5 * (r[:-1] + r[1:])
        dr_cell = np.diff(r_mid)
        ri = r[1:-1]
        h_m, h_p = h_face[:-1], h_face[1:]
        t_tot = float(np.interp(2.0, vmt._Z_TAB, vmt._TLB_TAB))
        t_grid = t_tot * (np.linspace(0.0, 1.0, Nt + 1) ** 2)
        z_grid = np.interp(t_tot - t_grid, vmt._TLB_TAB, vmt._Z_TAB)
        r_star = np.sqrt(2.0 * vmt.q_H(2.0) * eta_bar * vmt.MPC_PER_KMS_GYR * vmt.T_HUBBLE)
        B_bc = np.sqrt(2.0 / (3.0 * np.pi)) * vmt.BG_FID * (vmt.RG_FID / r_star) ** 3
        eta_u = eta_bar * vmt.MPC_PER_KMS_GYR
        Del_mid = vmt.hsw_Delta(r_mid / R_v, -0.85, rs_over_R) if rs_over_R is not None else np.zeros_like(r_mid)
        Del_gal = float(vmt.hsw_Delta(r_gal / R_v, -0.85, rs_over_R)) if rs_over_R is not None else 0.0
        x_mid = r_gal - r_mid
        chi = np.zeros(Nr)
        chi[-1] = r_gal * B_bc
        for n in range(Nt):
            dt = t_grid[n + 1] - t_grid[n]
            zm = 0.5 * (z_grid[n] + z_grid[n + 1])
            am = 1.0 / (1.0 + zm)
            theta = 1.0 if n < 6 else 0.5
            D_diff = eta_u / (am ** 2)
            v_fac = -(1.0 / 3.0) * vmt.H_gyr(zm) * vmt.f_growth(zm) * vmt.D_growth(zm)
            u_face = v_fac * (Del_mid * r_mid - Del_gal * r_gal)
            if x_shock > 0.0:
                u_face = np.where(x_mid < x_shock, 0.0, u_face)
            P_face = u_face * h_face / D_diff
            Bp = vmt._bernoulli(P_face)
            Bn = vmt._bernoulli(-P_face)
            c_p = (D_diff / (dr_cell * h_p)) * Bp[1:]
            c_m = (D_diff / (dr_cell * h_m)) * Bn[:-1]
            c_0 = -(D_diff / dr_cell) * (Bn[1:] / h_p + Bp[:-1] / h_m) - 2.0 * D_diff / (ri ** 2)
            rhs = ((1.0 + (1.0 - theta) * dt * c_0) * chi[1:-1]
                   + (1.0 - theta) * dt * c_m * chi[:-2]
                   + (1.0 - theta) * dt * c_p * chi[2:])
            rhs[-1] += theta * dt * c_p[-1] * (r_gal * B_bc)
            ab = np.zeros((3, Nr - 2))
            ab[0, 1:] = -theta * dt * c_p[:-1]
            ab[1, :] = 1.0 - theta * dt * c_0
            ab[2, :-1] = -theta * dt * c_m[1:]
            chi[1:-1] = vmt.solve_banded((1, 1), ab, rhs)
            chi[0] = 0.0
            chi[-1] = r_gal * B_bc
        B = np.zeros(Nr)
        B[1:] = chi[1:] / r[1:]
        return vmt.rmag_from_profile(r_gal - r[::-1], B[::-1])

    x_ref = solve_1d_wall_var(4.3, rs_over_R=None)
    res["ridge_and_accretion_shock_eta4p3"] = {}
    for lbl, rs, rg, xs in [
        ("comp_r1p0_noshock", 0.95, 1.0, 0.0),
        ("comp_r1p1_ridge", 0.95, 1.1, 0.0),
        ("comp_r0p9_inner", 0.95, 0.9, 0.0),
        ("comp_shock_0p5Mpc", 0.95, 1.0, 0.5),
        ("comp_shock_1p0Mpc", 0.95, 1.0, 1.0),
        ("bucket_r1p1_ridge", 1.15, 1.1, 0.0),
    ]:
        xv = solve_1d_wall_var(4.3, rs_over_R=rs, r_gal_over_Rv=rg, x_shock=xs)
        res["ridge_and_accretion_shock_eta4p3"][lbl] = {"x_wall_Mpc": xv, "ratio": xv / x_ref}

    # (c) Triaxial / ellipsoidal void shell filling fraction (deterministic 200k-pt exact distance)
    def ellipsoid_shell_frac(x_wall, R_eff, ratios):
        r0 = np.array(ratios, dtype=float)
        axes = R_eff * r0 / (np.prod(r0) ** (1.0 / 3.0))
        c = axes[2]
        if x_wall >= c:
            return 1.0
        rng = np.random.default_rng(123)
        N = 200000
        v = rng.normal(size=(N, 3))
        v /= np.linalg.norm(v, axis=1, keepdims=True)
        rad = rng.random(N) ** (1.0 / 3.0)
        pts = np.abs(v * rad[:, None]) * axes[None, :]
        a2 = axes ** 2
        lo = np.full(N, -c * c * (1.0 - 1e-10))
        hi = np.zeros(N)
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            val = (a2[0] * pts[:, 0] ** 2 / (a2[0] + mid) ** 2
                   + a2[1] * pts[:, 1] ** 2 / (a2[1] + mid) ** 2
                   + a2[2] * pts[:, 2] ** 2 / (a2[2] + mid) ** 2)
            lo = np.where(val > 1.0, mid, lo)
            hi = np.where(val > 1.0, hi, mid)
        t_sol = 0.5 * (lo + hi)
        q = (a2[None, :] * pts) / (a2[None, :] + t_sol[:, None])
        return float(np.mean(np.linalg.norm(q - pts, axis=1) <= x_wall))

    res["triaxial_void_shell_Reff23p5"] = {}
    for xw in [0.521, 0.732, 0.877, 2.231]:
        fsph = 1.0 - (1.0 - xw / 23.5) ** 3
        fsph_mc = ellipsoid_shell_frac(xw, 23.5, (1.0, 1.0, 1.0))
        fe1 = ellipsoid_shell_frac(xw, 23.5, (1.0, 0.8, 0.6))
        fe2 = ellipsoid_shell_frac(xw, 23.5, (1.0, 0.75, 0.5))
        res["triaxial_void_shell_Reff23p5"][f"x_{xw}"] = {
            "f_sphere_exact": fsph, "f_sphere_mc_check": fsph_mc,
            "f_ellip_1_0p8_0p6": fe1, "ratio_1_0p8_0p6": fe1 / fsph,
            "f_ellip_1_0p75_0p5": fe2, "ratio_1_0p75_0p5": fe2 / fsph,
        }

    # (d) Exact general-PDF sustained-dipole identity & heavy-tailed non-Gaussian velocity PDFs
    ds_chk = 0.5 * (0.522 ** 2)
    r_chk = np.geomspace(0.01, 4.0, 200)
    u_chk = r_chk / np.sqrt(ds_chk)
    P_G = (4.0 * np.pi * ds_chk) ** (-1.5) * np.exp(-0.25 * u_chk ** 2)
    om_G = 1.0 - vmt.erf(0.5 * u_chk) + (u_chk / np.sqrt(np.pi)) * np.exp(-0.25 * u_chk ** 2)
    m = vmt.BG_FID * vmt.RG_FID ** 3 / np.sqrt(2.0)
    B_id = (m / r_chk ** 3) * np.sqrt((1.0 / 3.0) * (2.0 * om_G) ** 2 + (2.0 / 3.0) * (om_G + 4.0 * np.pi * r_chk ** 3 * P_G) ** 2)
    B_ss = vmt.Brms_exact_dipole(r_chk, ds_chk)

    def Brms_3d_exp(r_arr, sigma_x):
        re = 0.5 * sigma_x
        x = r_arr / re
        ex = np.exp(-x)
        om = (1.0 + x + 0.5 * x ** 2) * ex
        p4 = 0.5 * (x ** 3) * ex
        return (m / r_arr ** 3) * np.sqrt((1.0 / 3.0) * (2.0 * om) ** 2 + (2.0 / 3.0) * (om + p4) ** 2)

    def Brms_speed_exp(r_arr, sigma_x):
        r0 = np.sqrt(1.5) * sigma_x
        x = r_arr / r0
        ex = np.exp(-x)
        return (m / r_arr ** 3) * np.sqrt((1.0 / 3.0) * (2.0 * ex) ** 2 + (2.0 / 3.0) * ((1.0 + x) * ex) ** 2)

    zs_Y = np.array([0.01, 2.10, 5.23, 9.39])
    u_Y = np.array([20.7, 9.31, 3.64, 1.82])
    lam_Y = np.array([13.1, 3.49, 1.45, 0.761])
    pu = np.polyfit(np.log(1.0 + zs_Y), np.log(u_Y), 1)
    pl = np.polyfit(np.log(1.0 + zs_Y), np.log(lam_Y), 1)
    u_Y_fn = lambda z: float(np.exp(pu[1]) * (1.0 + z) ** pu[0])
    lam_Y_fn = lambda z: float(np.exp(pl[1]) * (1.0 + z) ** pl[0])

    r_scan = np.geomspace(vmt.RG_FID, 15.0, 2000)
    ng_out = {"general_pdf_identity_max_rel_err_vs_SellerSigl": float(np.max(np.abs(B_id - B_ss) / B_ss))}
    for label, ufn, lfn, zi_s in [
        ("Ghosh26_zi2", lambda z: 10.0, lambda z: 1.0, 2.0),
        ("Yamashita26_zi2", u_Y_fn, lam_Y_fn, 2.0),
        ("Yamashita26_zi10", u_Y_fn, lam_Y_fn, 10.0),
    ]:
        tk = vmt.taylor_kraichnan_transport(ufn, lfn, zi=zi_s, Nz=1000)
        sx = tk["sigma_x_TK"]
        rm_g = tk["r_mag_TK"]
        rm_e3 = vmt.rmag_from_profile(r_scan, Brms_3d_exp(r_scan, sx))
        rm_se = vmt.rmag_from_profile(r_scan, Brms_speed_exp(r_scan, sx))
        ng_out[label] = {
            "sigma_x_Mpc": sx,
            "r_mag_Gauss_Mpc": rm_g, "f_tot_Gauss": vmt.void_filling_factor(rm_g, rm_g)["f_tot"],
            "r_mag_3DExp_k4p5_Mpc": rm_e3, "f_tot_3DExp_k4p5": vmt.void_filling_factor(rm_e3, rm_e3)["f_tot"],
            "r_mag_SpeedExp_k10p8_Mpc": rm_se, "f_tot_SpeedExp_k10p8": vmt.void_filling_factor(rm_se, rm_se)["f_tot"],
        }
    res["nongaussian_intermittent_pdfs"] = ng_out
    return res


def main():
    t0 = time.time()
    out = {}

    # 1. Exact 3D Kraichnan-Mehler PDE residual & div(B)=0
    out["kernel_3d_pde_residual"] = check_3d_kernel_pde_residual()
    print("[1. 3D Kernel PDE Residual]:", out["kernel_3d_pde_residual"])

    # 2. Full 3D Cartesian vector-potential IMEX/ADI PDE for wall-parallel dipole (Byy, eta=4.3)
    x0, B0 = solve_3d_parallel_dipole(4.3, mode="zero", Nx=111, Np=46, Nt=160, eps_src=0.14)
    r0 = vmt.rmag_from_profile(x0, B0)
    r0_ex = vmt.rmag_from_profile(x0, exact_3d_Byy(x0, 4.3, 0.0, 0.0, eps_src=0.14))
    p3d = {"r_zero_3D_Mpc": r0, "r_zero_exact_Mpc": r0_ex}
    for pname, rs_R in [("comp_095", 0.95), ("bucket_115", 1.15), ("small_comp_080", 0.80)]:
        kin = vmt.hsw_wall_shear_rates(22.0, -0.85, rs_R)
        xl, Bl = solve_3d_parallel_dipole(4.3, rs_over_R=rs_R, mode="linear", Nx=111, Np=46, Nt=160, eps_src=0.14)
        xn, Bn = solve_3d_parallel_dipole(4.3, rs_over_R=rs_R, mode="nonlinear", Nx=111, Np=46, Nt=160, eps_src=0.14)
        rl, rn = vmt.rmag_from_profile(xl, Bl), vmt.rmag_from_profile(xn, Bn)
        rex = vmt.rmag_from_profile(xl, exact_3d_Byy(xl, 4.3, kin["kappa_wall_0_kms_per_Mpc"], kin["kappa_perp_0_kms_per_Mpc"], eps_src=0.14))
        p3d[pname] = {
            "r_exact_lin_Mpc": rex, "ratio_exact_lin": rex / r0_ex,
            "r_3D_lin_Mpc": rl, "ratio_3D_lin": rl / r0,
            "r_3D_nonlin_Mpc": rn, "ratio_3D_nonlin": rn / r0,
            "nonlin_over_lin": rn / rl,
        }
        print(f"  [2. Full 3D Byy {pname:14s}]: ex-lin={rex/r0_ex:.4f}x, 3D-lin={rl/r0:.4f}x, 3D-NONLIN={rn/r0:.4f}x (nl/lin={rn/rl:.5f})")
    out["full_3d_parallel_dipole_Byy_eta4p3"] = p3d

    # 2b. Full 3D Cartesian IMEX/ADI PDE for wall-parallel dipole (Byy) at non-Markovian eta=0.33
    x0_s, B0_s = solve_3d_parallel_dipole(0.33, mode="zero", Lx=2.0, Lp=1.6, Nx=111, Np=46, Nt=160, eps_src=0.065)
    r0_s = vmt.rmag_from_profile(x0_s, B0_s)
    r0_s_ex = vmt.rmag_from_profile(x0_s, exact_3d_Byy(x0_s, 0.33, 0.0, 0.0, eps_src=0.065))
    p3d_s = {"r_zero_3D_Mpc": r0_s, "r_zero_exact_Mpc": r0_s_ex}
    for pname, rs_R in [("comp_095", 0.95), ("bucket_115", 1.15), ("small_comp_080", 0.80)]:
        kin = vmt.hsw_wall_shear_rates(22.0, -0.85, rs_R)
        xl, Bl = solve_3d_parallel_dipole(0.33, rs_over_R=rs_R, mode="linear", Lx=2.0, Lp=1.6, Nx=111, Np=46, Nt=160, eps_src=0.065)
        xn, Bn = solve_3d_parallel_dipole(0.33, rs_over_R=rs_R, mode="nonlinear", Lx=2.0, Lp=1.6, Nx=111, Np=46, Nt=160, eps_src=0.065)
        rl, rn = vmt.rmag_from_profile(xl, Bl), vmt.rmag_from_profile(xn, Bn)
        rex = vmt.rmag_from_profile(xl, exact_3d_Byy(xl, 0.33, kin["kappa_wall_0_kms_per_Mpc"], kin["kappa_perp_0_kms_per_Mpc"], eps_src=0.065))
        p3d_s[pname] = {
            "r_exact_lin_Mpc": rex, "ratio_exact_lin": rex / r0_s_ex,
            "r_3D_lin_Mpc": rl, "ratio_3D_lin": rl / r0_s,
            "r_3D_nonlin_Mpc": rn, "ratio_3D_nonlin": rn / r0_s,
            "nonlin_over_lin": rn / rl,
        }
        print(f"  [2b. Full 3D Byy eta=0.33 {pname:14s}]: ex-lin={rex/r0_s_ex:.4f}x, 3D-lin={rl/r0_s:.4f}x, 3D-NONLIN={rn/r0_s:.4f}x (nl/lin={rn/rl:.5f})")
    out["full_3d_parallel_dipole_Byy_eta0p33"] = p3d_s

    # 3. 3-grid convergence of full 3D PDE (comp_095, eps_src=0.16)
    xs_ref = np.linspace(0.0, 5.5, 2001)
    kin_c = vmt.hsw_wall_shear_rates(22.0, -0.85, 0.95)
    r0_ref = vmt.rmag_from_profile(xs_ref, exact_3d_Byy(xs_ref, 4.3, 0.0, 0.0, eps_src=0.16))
    rc_ref = vmt.rmag_from_profile(xs_ref, exact_3d_Byy(xs_ref, 4.3, kin_c["kappa_wall_0_kms_per_Mpc"], kin_c["kappa_perp_0_kms_per_Mpc"], eps_src=0.16))
    conv3d = {"exact_r0_Mpc": r0_ref, "exact_ratio_lin": rc_ref / r0_ref, "grids": []}
    for Nx_c, Np_c, Nt_c in [(89, 37, 120), (111, 46, 160), (147, 61, 220)]:
        x_z, B_z = solve_3d_parallel_dipole(4.3, mode="zero", Nx=Nx_c, Np=Np_c, Nt=Nt_c, eps_src=0.16)
        x_l, B_l = solve_3d_parallel_dipole(4.3, rs_over_R=0.95, mode="linear", Nx=Nx_c, Np=Np_c, Nt=Nt_c, eps_src=0.16)
        x_n, B_n = solve_3d_parallel_dipole(4.3, rs_over_R=0.95, mode="nonlinear", Nx=Nx_c, Np=Np_c, Nt=Nt_c, eps_src=0.16)
        rz, rl, rn = vmt.rmag_from_profile(x_z, B_z), vmt.rmag_from_profile(x_l, B_l), vmt.rmag_from_profile(x_n, B_n)
        row = {
            "grid": f"{Nx_c}x{Np_c}x{Np_c}", "Nt": Nt_c, "dx_Mpc": 11.0 / (Nx_c - 1),
            "r0_Mpc": rz, "r0_rel_err": abs(rz - r0_ref) / r0_ref,
            "ratio_lin": rl / rz, "ratio_nonlin": rn / rz, "nonlin_over_lin": rn / rl,
        }
        conv3d["grids"].append(row)
        print(f"  [3. 3D Conv {row['grid']:10s}]: r0_err={row['r0_rel_err']:.3e}, lin={row['ratio_lin']:.5f}x, nonlin={row['ratio_nonlin']:.5f}x, nl/lin={row['nonlin_over_lin']:.5f}")
    out["full_3d_Byy_convergence"] = conv3d

    # 4. Stochastic 3D RK2 OU-SDE & bounded-telegraph MC + O(N^2) quadrature
    out["ou_sde_mc_and_2d_quad"] = check_ou_sde_and_2d_quadrature()
    print("[4. 3D RK2 MC & 2D Quad]:", json.dumps(out["ou_sde_mc_and_2d_quad"], indent=2))

    # 4b. Direct exact CFL=1 Lagrangian wall-rest-frame Cattaneo-telegraph PDE
    out["wall_restframe_telegraph_pde"] = check_wall_restframe_telegraph_pde()
    print("[4b. Wall-Rest-Frame Telegraph PDE]:", json.dumps(out["wall_restframe_telegraph_pde"], indent=2))

    # 5. HSW density & shear scan across ridge + B_min sensitivity + geometry/shock/non-Gaussian checks
    out["hsw_ridge_shear_scan"] = check_hsw_ridge_shear()
    out["bmin_sensitivity"] = check_bmin_sensitivity()
    out["geometry_shock_and_nongaussian"] = check_geometry_shock_and_nongaussian()
    out["runtime_s"] = time.time() - t0

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_3d_wall_dipole.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['runtime_s']:.2f}s. Saved {out_path}")


if __name__ == "__main__":
    main()
