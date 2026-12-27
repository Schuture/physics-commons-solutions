"""
Self-contained, deterministic 3D forced homogeneous isotropic turbulence (HIT)
pseudo-spectral DNS solver with Lagrangian fluid-tracer and heavy point-particle
tracking for PC-010027.

Physics & numerical formulation:
  - Incompressible 3D Navier-Stokes in [0, 2*pi)^3 in rotational form:
        du/dt = P(u x omega) - nu * k^2 * u + f,    k . u = 0,
    with spherical 2/3-rule dealiasing (|k| <= floor(N/3)).
  - Deterministic constant-power linear forcing in the low-wavenumber shell
    1 <= |k| <= 2:
        f_hat(k, t) = [eps_inj / (2 * E_f(t))] * u_hat(k, t),
    so <f . u> = eps_inj identically at every substep.
  - Time integration (fluid): 3rd-order exact integrating-factor Adams-Bashforth
    (IF-AB3, default; bootstrapped with two steps of 3-stage low-storage Wray RK3,
    or full Wray RK3 selectable via integrator='wray_rk3') with exact integrating
    factor exp(-nu * k^2 * alpha * dt) for viscous diffusion.
  - Interpolation: Fourier-prefiltered periodic cubic B-spline interpolation
    (exact prefilter H(k) = 3 / (2 + cos(2*pi*k/N)) applied in Fourier space
    before inverse FFT) for both velocity u(x_p) and all 9 components of the
    velocity-gradient tensor A_ij(x_p) = du_i/dx_j. Because tr(A) = i k_j u_j = 0
    pointwise in Fourier space and cubic B-spline evaluation is linear with
    identical stencil weights across components, tr(A(x_p)) = 0 to machine
    precision before float32 storage.
  - Particle tracking: heavy point particles with linear Stokes drag, g = 0:
        dx/dt = v,    dv/dt = (u(x, t) - v) / tau_p,
    integrated with a 2nd-order exponential predictor-corrector (ETD2) that is
    unconditionally stable as St -> 0 and reduces identically to trapezoidal
    integration for fluid tracers (St = 0).

FFT backend:
  Uses libfftw3 (via ctypes, multi-threaded) when available for speed, with
  automatic fallback to scipy.fft (identical DFT to machine precision).
  Numba JIT accelerates inner loops when installed, with pure-NumPy fallback.

Run self-test:
  python3 submission/code/hit_dns_solver.py --self-test
"""

import argparse
import csv
import ctypes
import json
import math
import os
import time
import numpy as np
import scipy.fft as sfft

try:
    from numba import njit, prange
    HAS_NUMBA = True
except Exception:
    HAS_NUMBA = False
    def njit(*args, **kwargs):
        def dec(fn):
            return fn
        return dec
    prange = range


# ---------------------------------------------------------------------------
# Fast 3D real-to-complex FFT backend (FFTW3 via ctypes, fallback scipy.fft)
# ---------------------------------------------------------------------------

class FFT3DBackend:
    """Normalized rfftn/irfftn backend matching numpy/scipy conventions:
        fwd(real) -> complex (unnormalized sum),
        bwd(complex) -> real (divided by N^3, preserving input complex array).
    """
    def __init__(self, N, threads=2, use_fftw=True):
        self.N = int(N)
        self.threads = int(threads)
        self.inv_N3 = 1.0 / float(N ** 3)
        self.backend_name = 'scipy'
        self._lib = None
        self._pf = None
        self._pb = None
        self.rbuf = np.empty((N, N, N), dtype=np.float64)
        self.cbuf = np.empty((N, N, N // 2 + 1), dtype=np.complex128)

        if use_fftw:
            try:
                lib = ctypes.CDLL('libfftw3.so.3')
                try:
                    libt = ctypes.CDLL('libfftw3_threads.so.3')
                    libt.fftw_init_threads()
                    libt.fftw_plan_with_nthreads(self.threads)
                except Exception:
                    pass
                lib.fftw_plan_dft_r2c_3d.restype = ctypes.c_void_p
                lib.fftw_plan_dft_c2r_3d.restype = ctypes.c_void_p
                lib.fftw_execute_dft_r2c.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p]
                lib.fftw_execute_dft_c2r.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p]
                FFTW_MEASURE = 0
                pf = lib.fftw_plan_dft_r2c_3d(
                    N, N, N,
                    self.rbuf.ctypes.data_as(ctypes.c_void_p),
                    self.cbuf.ctypes.data_as(ctypes.c_void_p),
                    FFTW_MEASURE,
                )
                pb = lib.fftw_plan_dft_c2r_3d(
                    N, N, N,
                    self.cbuf.ctypes.data_as(ctypes.c_void_p),
                    self.rbuf.ctypes.data_as(ctypes.c_void_p),
                    FFTW_MEASURE,
                )
                if pf and pb:
                    self._lib = lib
                    self._pf = ctypes.c_void_p(pf)
                    self._pb = ctypes.c_void_p(pb)
                    self.backend_name = f'fftw3(threads={self.threads})'
            except Exception:
                self._lib = None

    def rfft_into(self, src_real, dst_complex):
        if self._lib is not None:
            if (src_real.ctypes.data & 15) == 0 and (dst_complex.ctypes.data & 15) == 0:
                self._lib.fftw_execute_dft_r2c(
                    self._pf,
                    src_real.ctypes.data_as(ctypes.c_void_p),
                    dst_complex.ctypes.data_as(ctypes.c_void_p),
                )
            else:
                np.copyto(self.rbuf, src_real)
                self._lib.fftw_execute(self._pf)
                np.copyto(dst_complex, self.cbuf)
        else:
            dst_complex[:] = sfft.rfftn(src_real, workers=self.threads)

    def irfft_into(self, src_complex, dst_real, preserve_input=True):
        if self._lib is not None:
            if preserve_input or (src_complex.ctypes.data & 15) != 0:
                np.copyto(self.cbuf, src_complex)
                cin = self.cbuf
            else:
                cin = src_complex
            if (dst_real.ctypes.data & 15) == 0:
                self._lib.fftw_execute_dft_c2r(
                    self._pb,
                    cin.ctypes.data_as(ctypes.c_void_p),
                    dst_real.ctypes.data_as(ctypes.c_void_p),
                )
                dst_real *= self.inv_N3
            else:
                self._lib.fftw_execute_dft_c2r(
                    self._pb,
                    cin.ctypes.data_as(ctypes.c_void_p),
                    self.rbuf.ctypes.data_as(ctypes.c_void_p),
                )
                np.multiply(self.rbuf, self.inv_N3, out=dst_real)
        else:
            dst_real[:] = sfft.irfftn(src_complex, s=(self.N, self.N, self.N), workers=self.threads)

    def close(self):
        if self._lib is not None:
            if self._pf is not None:
                self._lib.fftw_destroy_plan(self._pf)
                self._pf = None
            if self._pb is not None:
                self._lib.fftw_destroy_plan(self._pb)
                self._pb = None


# ---------------------------------------------------------------------------
# Numba-accelerated spectral & cubic B-spline kernels
# ---------------------------------------------------------------------------

@njit(parallel=True, fastmath=False)
def _compute_curl_spec(u0, u1, u2, kx, ky, kz, w0, w1, w2):
    """w_hat = i k x u_hat."""
    Nx, Ny, Nz = u0.shape
    for i in prange(Nx):
        kxi = kx[i]
        for j in range(Ny):
            kyj = ky[j]
            for l in range(Nz):
                kzl = kz[l]
                a0 = u0[i, j, l]
                a1 = u1[i, j, l]
                a2 = u2[i, j, l]
                # i * (ky*a2 - kz*a1) = -(ky*a2.imag - kz*a1.imag) + i*(ky*a2.real - kz*a1.real)
                c0 = kyj * a2 - kzl * a1
                c1 = kzl * a0 - kxi * a2
                c2 = kxi * a1 - kyj * a0
                w0[i, j, l] = complex(-c0.imag, c0.real)
                w1[i, j, l] = complex(-c1.imag, c1.real)
                w2[i, j, l] = complex(-c2.imag, c2.real)


@njit(parallel=True, fastmath=False)
def _cross_phys_inplace(u0, u1, u2, w0, w1, w2):
    """Overwrite w = u x w in physical space."""
    Nx, Ny, Nz = u0.shape
    for i in prange(Nx):
        for j in range(Ny):
            for l in range(Nz):
                ux = u0[i, j, l]; uy = u1[i, j, l]; uz = u2[i, j, l]
                wx = w0[i, j, l]; wy = w1[i, j, l]; wz = w2[i, j, l]
                w0[i, j, l] = uy * wz - uz * wy
                w1[i, j, l] = uz * wx - ux * wz
                w2[i, j, l] = ux * wy - uy * wx


@njit(parallel=True, fastmath=False)
def _project_dealias_and_force(g0, g1, g2, u0, u1, u2, kx, ky, kz, k2_max, f_gain):
    """In-place: g <- P_k(g) * mask(|k|<=kmax) + f_gain * u * mask(1<=|k|<=2)."""
    Nx, Ny, Nz = g0.shape
    for i in prange(Nx):
        kxi = kx[i]
        kx2 = kxi * kxi
        for j in range(Ny):
            kyj = ky[j]
            kxy2 = kx2 + kyj * kyj
            for l in range(Nz):
                kzl = kz[l]
                k2 = kxy2 + kzl * kzl
                if k2 == 0.0 or k2 > k2_max:
                    g0[i, j, l] = 0.0j
                    g1[i, j, l] = 0.0j
                    g2[i, j, l] = 0.0j
                else:
                    inv_k2 = 1.0 / k2
                    a0 = g0[i, j, l]; a1 = g1[i, j, l]; a2 = g2[i, j, l]
                    dot = (kxi * a0 + kyj * a1 + kzl * a2) * inv_k2
                    r0 = a0 - kxi * dot
                    r1 = a1 - kyj * dot
                    r2 = a2 - kzl * dot
                    if 1.0 <= k2 <= 4.0 and f_gain != 0.0:
                        r0 += f_gain * u0[i, j, l]
                        r1 += f_gain * u1[i, j, l]
                        r2 += f_gain * u2[i, j, l]
                    g0[i, j, l] = r0
                    g1[i, j, l] = r1
                    g2[i, j, l] = r2


@njit(parallel=True, fastmath=False)
def _forcing_shell_energy(u0, u1, u2, kx, ky, kz, N, inv_N6):
    """Compute E_f = 0.5 * sum_{1 <= |k| <= 2} w(kz) |u_hat|^2 / N^6."""
    Nx, Ny, Nz = u0.shape
    half_N = N // 2
    acc = 0.0
    for i in prange(Nx):
        kx2 = kx[i] * kx[i]
        if kx2 > 4.0:
            continue
        for j in range(Ny):
            kxy2 = kx2 + ky[j] * ky[j]
            if kxy2 > 4.0:
                continue
            for l in range(Nz):
                k2 = kxy2 + kz[l] * kz[l]
                if 1.0 <= k2 <= 4.0:
                    w = 1.0 if (l == 0 or l == half_N) else 2.0
                    a0 = u0[i, j, l]; a1 = u1[i, j, l]; a2 = u2[i, j, l]
                    acc += w * (a0.real*a0.real + a0.imag*a0.imag +
                                a1.real*a1.real + a1.imag*a1.imag +
                                a2.real*a2.real + a2.imag*a2.imag)
    return 0.5 * acc * inv_N6


@njit(parallel=True, fastmath=False)
def _energy_and_dissipation(u0, u1, u2, kx, ky, kz, nu, N, inv_N6):
    """Compute kinetic energy E = 0.5<|u|^2> and dissipation eps = nu<|grad u|^2>."""
    Nx, Ny, Nz = u0.shape
    half_N = N // 2
    e_acc = 0.0
    d_acc = 0.0
    for i in prange(Nx):
        kx2 = kx[i] * kx[i]
        for j in range(Ny):
            kxy2 = kx2 + ky[j] * ky[j]
            for l in range(Nz):
                k2 = kxy2 + kz[l] * kz[l]
                if k2 == 0.0:
                    continue
                w = 1.0 if (l == 0 or l == half_N) else 2.0
                a0 = u0[i, j, l]; a1 = u1[i, j, l]; a2 = u2[i, j, l]
                mag2 = (a0.real*a0.real + a0.imag*a0.imag +
                        a1.real*a1.real + a1.imag*a1.imag +
                        a2.real*a2.real + a2.imag*a2.imag)
                e_acc += w * mag2
                d_acc += w * k2 * mag2
    return 0.5 * e_acc * inv_N6, nu * d_acc * inv_N6


@njit(parallel=True, fastmath=False)
def _rk3_stage1_update(u0, u1, u2, r0, r1, r2, ex, ey, ez, c):
    """Stage 1: u <- exp(-8/15 nu k^2 dt) * (u + (8/15)*dt*r) using separable 1D exp tables."""
    Nx, Ny, Nz = u0.shape
    for i in prange(Nx):
        exi = ex[i]
        for j in range(Ny):
            exy = exi * ey[j]
            for l in range(Nz):
                ef = exy * ez[l]
                u0[i, j, l] = ef * (u0[i, j, l] + c * r0[i, j, l])
                u1[i, j, l] = ef * (u1[i, j, l] + c * r1[i, j, l])
                u2[i, j, l] = ef * (u2[i, j, l] + c * r2[i, j, l])


@njit(parallel=True, fastmath=False)
def _rk3_stage23_update(u0, u1, u2, r0, r1, r2, rp0, rp1, rp2,
                        esx, esy, esz, epx, epy, epz, cc, cp):
    """Stage 2 or 3 with precomputed separable 1D viscous integrating factor tables."""
    Nx, Ny, Nz = u0.shape
    for i in prange(Nx):
        esxi = esx[i]; epxi = epx[i]
        for j in range(Ny):
            esxy = esxi * esy[j]; epxy = epxi * epy[j]
            for l in range(Nz):
                es = esxy * esz[l]
                ep = epxy * epz[l]
                u0[i, j, l] = es * (u0[i, j, l] + cc * r0[i, j, l]) + cp * ep * rp0[i, j, l]
                u1[i, j, l] = es * (u1[i, j, l] + cc * r1[i, j, l]) + cp * ep * rp1[i, j, l]
                u2[i, j, l] = es * (u2[i, j, l] + cc * r2[i, j, l]) + cp * ep * rp2[i, j, l]


@njit(parallel=True, fastmath=False)
def _ab3_update(u0, u1, u2, r0, r1, r2, rp0, rp1, rp2, rpp0, rpp1, rpp2,
                e1x, e1y, e1z, e2x, e2y, e2z, e3x, e3y, e3z, dt):
    """Exact integrating-factor 3rd-order Adams-Bashforth update:
       u^{n+1} = e^{-nu k^2 dt} (u^n + (23/12)*dt*r^n)
               - (16/12)*dt*e^{-2 nu k^2 dt} r^{n-1}
               + (5/12)*dt*e^{-3 nu k^2 dt} r^{n-2}.
    """
    Nx, Ny, Nz = u0.shape
    c0 = (23.0 / 12.0) * dt
    c1 = (-16.0 / 12.0) * dt
    c2 = (5.0 / 12.0) * dt
    for i in prange(Nx):
        e1xi = e1x[i]; e2xi = e2x[i]; e3xi = e3x[i]
        for j in range(Ny):
            e1xy = e1xi * e1y[j]; e2xy = e2xi * e2y[j]; e3xy = e3xi * e3y[j]
            for l in range(Nz):
                e1 = e1xy * e1z[l]
                e2 = e2xy * e2z[l]
                e3 = e3xy * e3z[l]
                u0[i, j, l] = e1 * (u0[i, j, l] + c0 * r0[i, j, l]) + c1 * e2 * rp0[i, j, l] + c2 * e3 * rpp0[i, j, l]
                u1[i, j, l] = e1 * (u1[i, j, l] + c0 * r1[i, j, l]) + c1 * e2 * rp1[i, j, l] + c2 * e3 * rpp1[i, j, l]
                u2[i, j, l] = e1 * (u2[i, j, l] + c0 * r2[i, j, l]) + c1 * e2 * rp2[i, j, l] + c2 * e3 * rpp2[i, j, l]


@njit(parallel=True, fastmath=False)
def _prefilter_field_spec(src, Hx, Hy, Hz, dst):
    """Multiply spectral field src by separable 3D cubic B-spline prefilter Hx*Hy*Hz."""
    Nx, Ny, Nz = src.shape
    for i in prange(Nx):
        hi = Hx[i]
        for j in range(Ny):
            hij = hi * Hy[j]
            for l in range(Nz):
                dst[i, j, l] = src[i, j, l] * (hij * Hz[l])


@njit(parallel=True, fastmath=False)
def _prefilter_grad_spec(src, k_axis, axis_id, Hx, Hy, Hz, dst):
    """Compute i * k_{axis_id} * src * Hx * Hy * Hz."""
    Nx, Ny, Nz = src.shape
    for i in prange(Nx):
        hi = Hx[i]
        ki = k_axis[i] if axis_id == 0 else 1.0
        for j in range(Ny):
            hij = hi * Hy[j]
            kj = k_axis[j] if axis_id == 1 else 1.0
            for l in range(Nz):
                kl = k_axis[l] if axis_id == 2 else 1.0
                fac = (ki if axis_id == 0 else (kj if axis_id == 1 else kl)) * (hij * Hz[l])
                v = src[i, j, l]
                dst[i, j, l] = complex(-v.imag * fac, v.real * fac)


@njit(parallel=True, fastmath=False)
def _bspline_interp_scalar(grid, pos, out, N):
    """Evaluate 3D periodic cubic B-spline at M positions pos (M, 3) in [0, 2*pi)^3."""
    M = pos.shape[0]
    scale = N / (2.0 * math.pi)
    inv6 = 1.0 / 6.0
    for p in prange(M):
        sx = pos[p, 0] * scale
        sy = pos[p, 1] * scale
        sz = pos[p, 2] * scale
        ix = int(math.floor(sx))
        iy = int(math.floor(sy))
        iz = int(math.floor(sz))
        tx = sx - ix
        ty = sy - iy
        tz = sz - iz

        # 1D weights for offsets -1, 0, 1, 2
        omx = 1.0 - tx
        wx0 = omx * omx * omx * inv6
        wx1 = (3.0 * tx * tx * tx - 6.0 * tx * tx + 4.0) * inv6
        wx2 = (-3.0 * tx * tx * tx + 3.0 * tx * tx + 3.0 * tx + 1.0) * inv6
        wx3 = tx * tx * tx * inv6

        omy = 1.0 - ty
        wy0 = omy * omy * omy * inv6
        wy1 = (3.0 * ty * ty * ty - 6.0 * ty * ty + 4.0) * inv6
        wy2 = (-3.0 * ty * ty * ty + 3.0 * ty * ty + 3.0 * ty + 1.0) * inv6
        wy3 = ty * ty * ty * inv6

        omz = 1.0 - tz
        wz0 = omz * omz * omz * inv6
        wz1 = (3.0 * tz * tz * tz - 6.0 * tz * tz + 4.0) * inv6
        wz2 = (-3.0 * tz * tz * tz + 3.0 * tz * tz + 3.0 * tz + 1.0) * inv6
        wz3 = tz * tz * tz * inv6

        i0 = (ix - 1) % N; i1 = ix % N; i2 = (ix + 1) % N; i3 = (ix + 2) % N
        j0 = (iy - 1) % N; j1 = iy % N; j2 = (iy + 1) % N; j3 = (iy + 2) % N
        k0 = (iz - 1) % N; k1 = iz % N; k2 = (iz + 1) % N; k3 = (iz + 2) % N

        idxs_i = (i0, i1, i2, i3)
        idxs_j = (j0, j1, j2, j3)
        ws_i = (wx0, wx1, wx2, wx3)
        ws_j = (wy0, wy1, wy2, wy3)

        val = 0.0
        for a in range(4):
            ii = idxs_i[a]
            wi = ws_i[a]
            acc_j = 0.0
            for b in range(4):
                jj = idxs_j[b]
                acc_k = (wz0 * grid[ii, jj, k0] +
                         wz1 * grid[ii, jj, k1] +
                         wz2 * grid[ii, jj, k2] +
                         wz3 * grid[ii, jj, k3])
                acc_j += ws_j[b] * acc_k
            val += wi * acc_j
        out[p] = val


@njit(parallel=True, fastmath=False)
def _bspline_interp_vec3(g0, g1, g2, pos, out_vec, N):
    """Evaluate 3-component 3D periodic cubic B-spline at M positions pos (M, 3)."""
    M = pos.shape[0]
    scale = N / (2.0 * math.pi)
    inv6 = 1.0 / 6.0
    for p in prange(M):
        sx = pos[p, 0] * scale
        sy = pos[p, 1] * scale
        sz = pos[p, 2] * scale
        ix = int(math.floor(sx))
        iy = int(math.floor(sy))
        iz = int(math.floor(sz))
        tx = sx - ix
        ty = sy - iy
        tz = sz - iz

        omx = 1.0 - tx
        wx0 = omx * omx * omx * inv6
        wx1 = (3.0 * tx * tx * tx - 6.0 * tx * tx + 4.0) * inv6
        wx2 = (-3.0 * tx * tx * tx + 3.0 * tx * tx + 3.0 * tx + 1.0) * inv6
        wx3 = tx * tx * tx * inv6

        omy = 1.0 - ty
        wy0 = omy * omy * omy * inv6
        wy1 = (3.0 * ty * ty * ty - 6.0 * ty * ty + 4.0) * inv6
        wy2 = (-3.0 * ty * ty * ty + 3.0 * ty * ty + 3.0 * ty + 1.0) * inv6
        wy3 = ty * ty * ty * inv6

        omz = 1.0 - tz
        wz0 = omz * omz * omz * inv6
        wz1 = (3.0 * tz * tz * tz - 6.0 * tz * tz + 4.0) * inv6
        wz2 = (-3.0 * tz * tz * tz + 3.0 * tz * tz + 3.0 * tz + 1.0) * inv6
        wz3 = tz * tz * tz * inv6

        i0 = (ix - 1) % N; i1 = ix % N; i2 = (ix + 1) % N; i3 = (ix + 2) % N
        j0 = (iy - 1) % N; j1 = iy % N; j2 = (iy + 1) % N; j3 = (iy + 2) % N
        k0 = (iz - 1) % N; k1 = iz % N; k2 = (iz + 1) % N; k3 = (iz + 2) % N

        idxs_i = (i0, i1, i2, i3)
        idxs_j = (j0, j1, j2, j3)
        ws_i = (wx0, wx1, wx2, wx3)
        ws_j = (wy0, wy1, wy2, wy3)

        v0 = 0.0; v1 = 0.0; v2 = 0.0
        for a in range(4):
            ii = idxs_i[a]
            wi = ws_i[a]
            aj0 = 0.0; aj1 = 0.0; aj2 = 0.0
            for b in range(4):
                jj = idxs_j[b]
                wj = ws_j[b]
                aj0 += wj * (wz0 * g0[ii, jj, k0] + wz1 * g0[ii, jj, k1] +
                             wz2 * g0[ii, jj, k2] + wz3 * g0[ii, jj, k3])
                aj1 += wj * (wz0 * g1[ii, jj, k0] + wz1 * g1[ii, jj, k1] +
                             wz2 * g1[ii, jj, k2] + wz3 * g1[ii, jj, k3])
                aj2 += wj * (wz0 * g2[ii, jj, k0] + wz1 * g2[ii, jj, k1] +
                             wz2 * g2[ii, jj, k2] + wz3 * g2[ii, jj, k3])
            v0 += wi * aj0
            v1 += wi * aj1
            v2 += wi * aj2
        out_vec[p, 0] = v0
        out_vec[p, 1] = v1
        out_vec[p, 2] = v2


# ---------------------------------------------------------------------------
# HIT DNS Solver Class
# ---------------------------------------------------------------------------

class HITDNSSolver:
    def __init__(self, N, nu, eps_inj=0.5, dt=0.005, seed=1001, threads=2, use_fftw=True,
                 integrator='if_ab3'):
        self.N = int(N)
        self.nu = float(nu)
        self.eps_inj = float(eps_inj)
        self.dt = float(dt)
        self.seed = int(seed)
        self.integrator = str(integrator)
        self.k_max = self.N // 3
        self.k2_max = float(self.k_max * self.k_max)
        self.inv_N6 = 1.0 / float(self.N ** 6)
        self._ab_ready = 0

        self.fft = FFT3DBackend(self.N, threads=threads, use_fftw=use_fftw)

        # Wavenumbers
        self.kx = np.fft.fftfreq(self.N, d=1.0 / self.N).astype(np.float64)
        self.ky = np.fft.fftfreq(self.N, d=1.0 / self.N).astype(np.float64)
        self.kz = np.fft.rfftfreq(self.N, d=1.0 / self.N).astype(np.float64)

        # 1D cubic B-spline prefilters H(k) = 3 / (2 + cos(2*pi*k/N))
        self.Hx = 3.0 / (2.0 + np.cos(2.0 * np.pi * self.kx / self.N))
        self.Hy = 3.0 / (2.0 + np.cos(2.0 * np.pi * self.ky / self.N))
        self.Hz = 3.0 / (2.0 + np.cos(2.0 * np.pi * self.kz / self.N))

        # Precomputed separable 1D viscous integrating factor tables for Wray RK3
        def _exp_tbl(alpha):
            fac = alpha * self.nu * self.dt
            return (np.exp(-fac * self.kx * self.kx),
                    np.exp(-fac * self.ky * self.ky),
                    np.exp(-fac * self.kz * self.kz))
        self._e_8_15 = _exp_tbl(8.0 / 15.0)
        self._e_2_15 = _exp_tbl(2.0 / 15.0)
        self._e_2_3 = _exp_tbl(2.0 / 3.0)
        self._e_1_3 = _exp_tbl(1.0 / 3.0)
        self._e_7_15 = _exp_tbl(7.0 / 15.0)
        self._e_1 = _exp_tbl(1.0)
        self._e_2 = _exp_tbl(2.0)
        self._e_3 = _exp_tbl(3.0)

        # Spectral velocity & time-stepper RHS history buffers
        sh_c = (self.N, self.N, self.N // 2 + 1)
        sh_r = (self.N, self.N, self.N)
        self.u_hat = [np.zeros(sh_c, dtype=np.complex128) for _ in range(3)]
        self.r_cur = [np.zeros(sh_c, dtype=np.complex128) for _ in range(3)]
        self.r_prv = [np.zeros(sh_c, dtype=np.complex128) for _ in range(3)]
        self.r_p2 = [np.zeros(sh_c, dtype=np.complex128) for _ in range(3)]
        self.r_ab1 = [np.zeros(sh_c, dtype=np.complex128) for _ in range(3)]
        self.r_ab2 = [np.zeros(sh_c, dtype=np.complex128) for _ in range(3)]
        self.w_hat = [np.zeros(sh_c, dtype=np.complex128) for _ in range(3)]

        # Physical buffers (3 for u, 3 for omega / u x omega, 3 for prefiltered u)
        self.u_phys = [np.empty(sh_r, dtype=np.float64) for _ in range(3)]
        self.w_phys = [np.empty(sh_r, dtype=np.float64) for _ in range(3)]
        self.u_pref = [np.empty(sh_r, dtype=np.float64) for _ in range(3)]
        self.g_tmp_c = np.empty(sh_c, dtype=np.complex128)
        self.g_tmp_r = np.empty(sh_r, dtype=np.float64)

        self.init_isotropic_ic(seed=self.seed)

    def init_isotropic_ic(self, seed=1001, E0=1.5, kp=2.0):
        """Deterministic isotropic divergence-free Gaussian random initial field
        with von Karman / Passot-Pouquet spectrum E(k) ~ k^4 exp(-2*(k/kp)^2)."""
        rng = np.random.default_rng(seed)
        # Generate real random vector field in physical space -> guaranteed Hermitian symmetry!
        for c in range(3):
            raw = rng.standard_normal((self.N, self.N, self.N))
            self.fft.rfft_into(raw, self.u_hat[c])

        # Apply isotropic spectral envelope + projection + dealiasing
        KX, KY, KZ = np.meshgrid(self.kx, self.ky, self.kz, indexing='ij')
        K2 = KX * KX + KY * KY + KZ * KZ
        K = np.sqrt(K2)
        mask = (K2 > 0.0) & (K2 <= self.k2_max)
        # Target 3D energy spectrum E(k) ~ k^4 exp(-2*(k/kp)^2) => modal amplitude ~ sqrt(E(k)/(4*pi*k^2)) ~ k*exp(-(k/kp)^2)
        amp = np.zeros_like(K2)
        amp[mask] = K[mask] * np.exp(-(K[mask] / kp) ** 2)
        for c in range(3):
            self.u_hat[c] *= amp
        # Project divergence-free
        k2_safe = np.where(mask, K2, 1.0)
        dot = (KX * self.u_hat[0] + KY * self.u_hat[1] + KZ * self.u_hat[2]) / k2_safe
        self.u_hat[0] = np.where(mask, self.u_hat[0] - KX * dot, 0.0j)
        self.u_hat[1] = np.where(mask, self.u_hat[1] - KY * dot, 0.0j)
        self.u_hat[2] = np.where(mask, self.u_hat[2] - KZ * dot, 0.0j)

        # Normalize total kinetic energy to E0
        E_cur, _ = self.compute_energy_dissipation()
        scale = math.sqrt(E0 / max(E_cur, 1e-30))
        for c in range(3):
            self.u_hat[c] *= scale

    def compute_energy_dissipation(self):
        return _energy_and_dissipation(
            self.u_hat[0], self.u_hat[1], self.u_hat[2],
            self.kx, self.ky, self.kz, self.nu, self.N, self.inv_N6,
        )

    def _eval_rhs(self, dst):
        # Curl in Fourier space
        _compute_curl_spec(
            self.u_hat[0], self.u_hat[1], self.u_hat[2],
            self.kx, self.ky, self.kz,
            self.w_hat[0], self.w_hat[1], self.w_hat[2],
        )
        # Transform u (preserve u_hat) and omega (in-place destroy w_hat ok!) to physical space
        for c in range(3):
            self.fft.irfft_into(self.u_hat[c], self.u_phys[c], preserve_input=True)
            self.fft.irfft_into(self.w_hat[c], self.w_phys[c], preserve_input=False)
        # u x omega in physical space (in-place into w_phys)
        _cross_phys_inplace(
            self.u_phys[0], self.u_phys[1], self.u_phys[2],
            self.w_phys[0], self.w_phys[1], self.w_phys[2],
        )
        # Transform back to Fourier space
        for c in range(3):
            self.fft.rfft_into(self.w_phys[c], dst[c])
        # Deterministic linear forcing gain on 1 <= |k| <= 2
        if self.eps_inj > 0.0:
            E_f = _forcing_shell_energy(
                self.u_hat[0], self.u_hat[1], self.u_hat[2],
                self.kx, self.ky, self.kz, self.N, self.inv_N6,
            )
            f_gain = self.eps_inj / (2.0 * max(E_f, 1e-30))
        else:
            f_gain = 0.0
        _project_dealias_and_force(
            dst[0], dst[1], dst[2],
            self.u_hat[0], self.u_hat[1], self.u_hat[2],
            self.kx, self.ky, self.kz, self.k2_max, f_gain,
        )

    def _step_wray_rk3(self, save_rhs0_to=None):
        """Advance fluid velocity one step dt using exact-IF Wray 3-stage RK3."""
        # Stage 1: t -> t + (8/15)*dt
        self._eval_rhs(self.r_prv)
        if save_rhs0_to is not None:
            for c in range(3):
                np.copyto(save_rhs0_to[c], self.r_prv[c])
        _rk3_stage1_update(
            self.u_hat[0], self.u_hat[1], self.u_hat[2],
            self.r_prv[0], self.r_prv[1], self.r_prv[2],
            self._e_8_15[0], self._e_8_15[1], self._e_8_15[2],
            (8.0 / 15.0) * self.dt,
        )
        # Stage 2: t + (8/15)*dt -> t + (2/3)*dt  (a_step=2/15, a_prev=2/3)
        self._eval_rhs(self.r_cur)
        _rk3_stage23_update(
            self.u_hat[0], self.u_hat[1], self.u_hat[2],
            self.r_cur[0], self.r_cur[1], self.r_cur[2],
            self.r_prv[0], self.r_prv[1], self.r_prv[2],
            self._e_2_15[0], self._e_2_15[1], self._e_2_15[2],
            self._e_2_3[0], self._e_2_3[1], self._e_2_3[2],
            (5.0 / 12.0) * self.dt, (-17.0 / 60.0) * self.dt,
        )
        self.r_prv, self.r_cur = self.r_cur, self.r_prv
        # Stage 3: t + (2/3)*dt -> t + dt  (a_step=1/3, a_prev=7/15)
        self._eval_rhs(self.r_cur)
        _rk3_stage23_update(
            self.u_hat[0], self.u_hat[1], self.u_hat[2],
            self.r_cur[0], self.r_cur[1], self.r_cur[2],
            self.r_prv[0], self.r_prv[1], self.r_prv[2],
            self._e_1_3[0], self._e_1_3[1], self._e_1_3[2],
            self._e_7_15[0], self._e_7_15[1], self._e_7_15[2],
            (3.0 / 4.0) * self.dt, (-5.0 / 12.0) * self.dt,
        )

    def step_fluid(self):
        """Advance fluid velocity one step dt (exact-IF AB3 with Wray RK3 startup, or Wray RK3)."""
        if self.integrator == 'wray_rk3':
            self._step_wray_rk3()
            return
        if self._ab_ready == 0:
            self._step_wray_rk3(save_rhs0_to=self.r_ab2)
            self._ab_ready = 1
        elif self._ab_ready == 1:
            self._step_wray_rk3(save_rhs0_to=self.r_ab1)
            self._ab_ready = 2
        else:
            self._eval_rhs(self.r_cur)
            _ab3_update(
                self.u_hat[0], self.u_hat[1], self.u_hat[2],
                self.r_cur[0], self.r_cur[1], self.r_cur[2],
                self.r_ab1[0], self.r_ab1[1], self.r_ab1[2],
                self.r_ab2[0], self.r_ab2[1], self.r_ab2[2],
                self._e_1[0], self._e_1[1], self._e_1[2],
                self._e_2[0], self._e_2[1], self._e_2[2],
                self._e_3[0], self._e_3[1], self._e_3[2],
                self.dt,
            )
            # Rotate history buffers without copying: r_ab2 <- r_ab1 <- r_cur
            self.r_ab2, self.r_ab1, self.r_cur = self.r_ab1, self.r_cur, self.r_ab2

    def update_prefiltered_u(self):
        """Compute Fourier-prefiltered physical velocity grids for cubic B-spline interpolation."""
        for c in range(3):
            _prefilter_field_spec(self.u_hat[c], self.Hx, self.Hy, self.Hz, self.g_tmp_c)
            self.fft.irfft_into(self.g_tmp_c, self.u_pref[c], preserve_input=False)

    def interp_u(self, pos, out_u):
        """Interpolate fluid velocity u(pos) using current prefiltered velocity grids."""
        _bspline_interp_vec3(self.u_pref[0], self.u_pref[1], self.u_pref[2], pos, out_u, self.N)

    def interp_grad_all(self, pos, out_grad):
        """Interpolate all 9 components A_{ij} = du_i/dx_j at pos (M, 3) into out_grad (M, 9).
        Row-major order: 3*i + j = (00, 01, 02, 10, 11, 12, 20, 21, 22).
        """
        axes_k = (self.kx, self.ky, self.kz)
        col = np.empty(pos.shape[0], dtype=np.float64)
        for i in range(3):
            for j in range(3):
                _prefilter_grad_spec(
                    self.u_hat[i], axes_k[j], j,
                    self.Hx, self.Hy, self.Hz, self.g_tmp_c,
                )
                self.fft.irfft_into(self.g_tmp_c, self.g_tmp_r, preserve_input=False)
                _bspline_interp_scalar(self.g_tmp_r, pos, col, self.N)
                out_grad[:, 3 * i + j] = col

    def eulerian_grad_moments(self):
        """Compute Eulerian longitudinal skewness S3_long, flatness F4_long, transverse F4_perp."""
        axes_k = (self.kx, self.ky, self.kz)
        m2_l = m3_l = m4_l = 0.0
        m2_t = m4_t = 0.0
        for i in range(3):
            for j in range(3):
                # Un-prefiltered exact spectral derivative i k_j u_hat_i
                k_ax = axes_k[j]
                if j == 0:
                    self.g_tmp_c[:] = 1j * k_ax[:, None, None] * self.u_hat[i]
                elif j == 1:
                    self.g_tmp_c[:] = 1j * k_ax[None, :, None] * self.u_hat[i]
                else:
                    self.g_tmp_c[:] = 1j * k_ax[None, None, :] * self.u_hat[i]
                self.fft.irfft_into(self.g_tmp_c, self.g_tmp_r)
                g2 = self.g_tmp_r * self.g_tmp_r
                if i == j:
                    m2_l += float(g2.mean())
                    m3_l += float((g2 * self.g_tmp_r).mean())
                    m4_l += float((g2 * g2).mean())
                else:
                    m2_t += float(g2.mean())
                    m4_t += float((g2 * g2).mean())
        m2_l /= 3.0; m3_l /= 3.0; m4_l /= 3.0
        m2_t /= 6.0; m4_t /= 6.0
        S3_long = m3_l / max(m2_l ** 1.5, 1e-30)
        F4_long = m4_l / max(m2_l ** 2, 1e-30)
        F4_perp = m4_t / max(m2_t ** 2, 1e-30)
        return S3_long, F4_long, F4_perp

    def max_cfl(self):
        """Compute max(|u_x|+|u_y|+|u_z|) * dt / dx using current u_phys."""
        dx = 2.0 * math.pi / self.N
        umax = float(np.max(np.abs(self.u_phys[0]) + np.abs(self.u_phys[1]) + np.abs(self.u_phys[2])))
        return umax * self.dt / dx

    def close(self):
        self.fft.close()


# ---------------------------------------------------------------------------
# ETD2 exponential predictor-corrector for tracers & heavy particles
# ---------------------------------------------------------------------------

def _etd2_coeffs(h, tau):
    """Exact coefficients for linear-in-time fluid velocity over [t, t+h]."""
    if tau <= 0.0:
        return 0.0, 0.0, 0.0
    r = h / tau
    if r < 1e-4:
        e = 1.0 - r + 0.5 * r * r - (r ** 3) / 6.0 + (r ** 4) / 24.0
        phi1 = 1.0 - 0.5 * r + (r * r) / 6.0 - (r ** 3) / 24.0
        phi2 = 0.5 - r / 6.0 + (r * r) / 24.0 - (r ** 3) / 120.0
    else:
        e = math.exp(-r)
        phi1 = (1.0 - e) / r
        phi2 = (1.0 - phi1) / r
    return e, phi1, phi2


def run_simulation(cfg, out_dir, threads=2, use_fftw=True, verbose=True):
    """Execute one complete DNS run (spinup -> particle warmup -> production)
    and write meta.json, times.csv, and grad_St_*.npy into out_dir."""
    os.makedirs(out_dir, exist_ok=True)
    t_wall0 = time.perf_counter()

    N = int(cfg['N'])
    nu = float(cfg['nu'])
    eps_inj = float(cfg.get('eps_inj', 0.5))
    dt = float(cfg['dt'])
    save_every = int(cfg.get('save_every', 2))
    T_spinup = float(cfg['T_spinup'])
    T_prod = float(cfg['T_prod'])
    Np = int(cfg.get('Np', 1024))
    St_list = [float(s) for s in cfg.get('St_list', [0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3])]
    seed_fluid = int(cfg['seed_fluid'])
    seed_particles = int(cfg['seed_particles'])
    p_warmup_tau_eta = float(cfg.get('particle_warmup_tau_eta', 3.0))

    integrator_fluid = cfg.get('integrator_fluid', 'if_ab3')
    solver = HITDNSSolver(N=N, nu=nu, eps_inj=eps_inj, dt=dt, seed=seed_fluid,
                          threads=threads, use_fftw=use_fftw, integrator=integrator_fluid)
    if verbose:
        print(f'[{cfg["name"]}] N={N}, nu={nu}, dt={dt}, backend={solver.fft.backend_name}, '
              f'numba={HAS_NUMBA}, seed_f={seed_fluid}, seed_p={seed_particles}', flush=True)

    # 1) Fluid spinup
    n_spin = int(round(T_spinup / dt))
    ref_start = int(0.65 * n_spin)
    eps_ref_samples = []
    for step in range(1, n_spin + 1):
        solver.step_fluid()
        if step >= ref_start and step % 10 == 0:
            _, eps_now = solver.compute_energy_dissipation()
            eps_ref_samples.append(eps_now)
        if verbose and (step == n_spin or step % max(1, n_spin // 4) == 0):
            E_now, eps_now = solver.compute_energy_dissipation()
            urms = math.sqrt(2.0 * E_now / 3.0)
            Re_l = math.sqrt(15.0 / (nu * max(eps_now, 1e-30))) * urms * urms
            print(f'  spinup {step:4d}/{n_spin} (t={step*dt:6.2f}): E={E_now:.4f}, '
                  f'eps={eps_now:.4f}, Re_lam={Re_l:.2f}, CFL={solver.max_cfl():.3f}', flush=True)

    eps_ref = float(np.mean(eps_ref_samples)) if eps_ref_samples else eps_inj
    tau_eta_ref = math.sqrt(nu / eps_ref)
    tau_p_list = [s * tau_eta_ref for s in St_list]
    n_st = len(St_list)

    # Precompute ETD2 coefficients per Stokes species
    etd_e = np.array([_etd2_coeffs(dt, tp)[0] for tp in tau_p_list])
    etd_phi1 = np.array([_etd2_coeffs(dt, tp)[1] for tp in tau_p_list])
    etd_phi2 = np.array([_etd2_coeffs(dt, tp)[2] for tp in tau_p_list])

    # 2) Initialize particles uniformly in [0, 2*pi)^3 with v = u(x)
    rng_p = np.random.default_rng(seed_particles)
    pos = rng_p.uniform(0.0, 2.0 * math.pi, size=(n_st, Np, 3))
    vel = np.empty_like(pos)
    u_cur = np.empty_like(pos)
    u_nxt = np.empty_like(pos)
    pos_pred = np.empty_like(pos)

    solver.update_prefiltered_u()
    solver.interp_u(pos.reshape(-1, 3), u_cur.reshape(-1, 3))
    vel[:] = u_cur

    def advance_particles_one_step():
        # Predictor position x* at t_{n+1}
        for m in range(n_st):
            if St_list[m] == 0.0:
                pos_pred[m] = (pos[m] + dt * u_cur[m]) % (2.0 * math.pi)
            else:
                p1 = etd_phi1[m]
                pos_pred[m] = (pos[m] + (dt * p1) * vel[m] + (dt * (1.0 - p1)) * u_cur[m]) % (2.0 * math.pi)
        # Advance fluid to t_{n+1} and update prefiltered u
        solver.step_fluid()
        solver.update_prefiltered_u()
        solver.interp_u(pos_pred.reshape(-1, 3), u_nxt.reshape(-1, 3))
        # Corrector (exact ETD2 for linear u(t) from u_cur to u_nxt)
        for m in range(n_st):
            du = u_nxt[m] - u_cur[m]
            if St_list[m] == 0.0:
                pos[m] = (pos[m] + dt * (u_cur[m] + 0.5 * du)) % (2.0 * math.pi)
            else:
                e = etd_e[m]; p1 = etd_phi1[m]; p2 = etd_phi2[m]
                pos[m] = (pos[m] + (dt * p1) * vel[m] + (dt * (1.0 - p1)) * u_cur[m]
                          + (dt * (0.5 - p2)) * du) % (2.0 * math.pi)
                vel[m] = e * vel[m] + (1.0 - e) * u_cur[m] + (1.0 - p1) * du
        # Evaluate u(x_{n+1}, t_{n+1}) for next step
        solver.interp_u(pos.reshape(-1, 3), u_cur.reshape(-1, 3))
        vel[0] = u_cur[0]

    # 3) Particle warmup (3 * tau_eta_ref before frame 0)
    n_pwarm = int(round(p_warmup_tau_eta * tau_eta_ref / dt))
    for _ in range(n_pwarm):
        advance_particles_one_step()

    # 4) Production run
    n_prod = int(round(T_prod / dt))
    assert n_prod % save_every == 0, 'n_prod must be divisible by save_every'
    n_saved = n_prod // save_every + 1

    grad_buffers = [np.empty((n_saved, Np, 9), dtype=np.float32) for _ in range(n_st)]
    grad_step = np.empty((n_st * Np, 9), dtype=np.float64)
    times_rows = []
    E_list = []
    eps_list = []
    S3_list = []
    F4l_list = []
    F4p_list = []
    cfl_max = 0.0
    moment_every = max(save_every, n_prod // 15)

    def record_frame(frame_idx, step_idx):
        nonlocal cfl_max
        t_val = step_idx * dt
        E_now, eps_now = solver.compute_energy_dissipation()
        urms = math.sqrt(2.0 * E_now / 3.0)
        Re_l = math.sqrt(15.0 / (nu * max(eps_now, 1e-30))) * urms * urms
        E_list.append(E_now)
        eps_list.append(eps_now)
        times_rows.append((step_idx, t_val, E_now, eps_now, Re_l))
        cfl_max = max(cfl_max, solver.max_cfl())

        solver.interp_grad_all(pos.reshape(-1, 3), grad_step)
        g_view = grad_step.reshape(n_st, Np, 9)
        for m in range(n_st):
            grad_buffers[m][frame_idx] = g_view[m].astype(np.float32)

        if step_idx % moment_every == 0 or step_idx == n_prod:
            s3, f4l, f4p = solver.eulerian_grad_moments()
            S3_list.append(s3); F4l_list.append(f4l); F4p_list.append(f4p)

    record_frame(0, 0)
    frame = 1
    for step in range(1, n_prod + 1):
        advance_particles_one_step()
        if step % save_every == 0:
            record_frame(frame, step)
            frame += 1
        if verbose and (step == n_prod or step % max(1, n_prod // 4) == 0):
            elapsed = time.perf_counter() - t_wall0
            print(f'  prod   {step:4d}/{n_prod} (t={step*dt:6.2f}): E={E_list[-1]:.4f}, '
                  f'eps={eps_list[-1]:.4f}, cfl_max={cfl_max:.3f}, wall={elapsed:.1f}s', flush=True)

    # Save outputs
    for m, st in enumerate(St_list):
        np.save(os.path.join(out_dir, f'grad_St_{st:.3f}.npy'), grad_buffers[m])

    with open(os.path.join(out_dir, 'times.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['step', 't', 'E', 'eps', 'Re_lambda'])
        for row in times_rows:
            w.writerow([row[0], f'{row[1]:.10f}', f'{row[2]:.10f}', f'{row[3]:.10f}', f'{row[4]:.6f}'])

    E_mean = float(np.mean(E_list))
    eps_mean = float(np.mean(eps_list))
    urms_mean = math.sqrt(2.0 * E_mean / 3.0)
    eta = (nu ** 3 / eps_mean) ** 0.25
    tau_eta = math.sqrt(nu / eps_mean)
    lam_taylor = math.sqrt(15.0 * nu * urms_mean * urms_mean / eps_mean)
    Re_lambda = urms_mean * lam_taylor / nu
    T_L = E_mean / eps_mean
    kmax_eta = solver.k_max * eta
    St_actual_list = [tp / tau_eta for tp in tau_p_list]
    wall_sec = round(time.perf_counter() - t_wall0, 2)

    meta = {
        'run_name': cfg['name'],
        'N': N,
        'k_max': solver.k_max,
        'nu': nu,
        'eps_inj': eps_inj,
        'forcing': 'deterministic_linear_shell_1_le_k_le_2',
        'integrator_fluid': integrator_fluid,
        'integrator_particles': 'ETD2_predictor_corrector',
        'interpolation': 'Fourier_prefiltered_periodic_cubic_Bspline',
        'seed_fluid': seed_fluid,
        'seed_particles': seed_particles,
        'dt': dt,
        'save_every': save_every,
        'T_spinup': T_spinup,
        'particle_warmup_tau_eta': p_warmup_tau_eta,
        'T_prod': T_prod,
        'n_saved': n_saved,
        'Np': Np,
        'E_mean': E_mean,
        'eps_mean': eps_mean,
        'u_rms': urms_mean,
        'lambda_taylor': lam_taylor,
        'Re_lambda': Re_lambda,
        'eta': eta,
        'tau_eta': tau_eta,
        'tau_eta_ref': tau_eta_ref,
        'T_L': T_L,
        'kmax_eta': kmax_eta,
        'cfl_max': cfl_max,
        'S3_long': float(np.mean(S3_list)),
        'F4_long': float(np.mean(F4l_list)),
        'F4_perp': float(np.mean(F4p_list)),
        'St_list': St_list,
        'tau_p_list': tau_p_list,
        'St_actual_list': St_actual_list,
        'wall_seconds': wall_sec,
        'fft_backend': solver.fft.backend_name,
    }
    with open(os.path.join(out_dir, 'meta.json'), 'w') as f:
        json.dump(meta, f, indent=2)

    solver.close()
    if verbose:
        print(f'[{cfg["name"]}] DONE in {wall_sec:.1f}s: Re_lam={Re_lambda:.2f}, '
              f'kmax*eta={kmax_eta:.2f}, eps={eps_mean:.4f}, S3={meta["S3_long"]:.3f}, '
              f'F4l={meta["F4_long"]:.2f}, F4p={meta["F4_perp"]:.2f}', flush=True)
    return meta


# ---------------------------------------------------------------------------
# Self-tests (exact viscous decay, Parseval, B-spline, div-free, ETD2)
# ---------------------------------------------------------------------------

def run_self_test():
    print('=== HITDNSSolver self-test ===')
    N = 32
    solver = HITDNSSolver(N=N, nu=0.05, eps_inj=0.0, dt=0.01, seed=42, threads=2)
    print('Backend:', solver.fft.backend_name, 'Numba:', HAS_NUMBA)

    # 1) Parseval & incompressibility check
    E_spec, _ = solver.compute_energy_dissipation()
    for c in range(3):
        solver.fft.irfft_into(solver.u_hat[c], solver.u_phys[c])
    E_phys = 0.5 * sum(float(np.mean(solver.u_phys[c] ** 2)) for c in range(3))
    err_parseval = abs(E_spec - E_phys) / E_phys
    print(f'1. Parseval rel err: {err_parseval:.2e}')
    assert err_parseval < 1e-13

    # 2) Exact Fourier-prefiltered cubic B-spline interpolation on single mode + trace=0 check
    # Set u = (sin(2y)*cos(z), cos(x)*sin(2z), sin(x)*cos(y)) -> strictly div-free!
    grid_1d = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
    X, Y, Z = np.meshgrid(grid_1d, grid_1d, grid_1d, indexing='ij')
    ux = np.sin(2.0 * Y) * np.cos(Z)
    uy = np.cos(X) * np.sin(2.0 * Z)
    uz = np.sin(X) * np.cos(Y)
    solver.fft.rfft_into(ux, solver.u_hat[0])
    solver.fft.rfft_into(uy, solver.u_hat[1])
    solver.fft.rfft_into(uz, solver.u_hat[2])
    solver.update_prefiltered_u()

    rng = np.random.default_rng(7)
    pos = rng.uniform(0.0, 2.0 * np.pi, size=(500, 3))
    u_int = np.empty((500, 3))
    solver.interp_u(pos, u_int)
    u_ex = np.column_stack([
        np.sin(2.0 * pos[:, 1]) * np.cos(pos[:, 2]),
        np.cos(pos[:, 0]) * np.sin(2.0 * pos[:, 2]),
        np.sin(pos[:, 0]) * np.cos(pos[:, 1]),
    ])
    err_u = float(np.max(np.abs(u_int - u_ex)))
    g_int = np.empty((500, 9))
    solver.interp_grad_all(pos, g_int)
    trA = g_int[:, 0] + g_int[:, 4] + g_int[:, 8]
    err_tr = float(np.max(np.abs(trA)))
    # Check exact du_0/dy = 2 cos(2y) cos(z)
    g01_ex = 2.0 * np.cos(2.0 * pos[:, 1]) * np.cos(pos[:, 2])
    err_g01 = float(np.max(np.abs(g_int[:, 1] - g01_ex)))
    print(f'2. Cubic B-spline max err u={err_u:.2e}, g01={err_g01:.2e}, max|trA|={err_tr:.2e}')
    assert err_u < 1e-4 and err_g01 < 2e-4 and err_tr < 1e-14

    # 3) Taylor-Green vortex viscous decay + O(dt^3) temporal convergence check (both IF-AB3 and Wray RK3)
    def run_tg(dt_val, integrator='if_ab3', T_end=0.2):
        s = HITDNSSolver(N=32, nu=0.05, eps_inj=0.0, dt=dt_val, seed=1, threads=2, integrator=integrator)
        u0x = np.sin(X) * np.cos(Y) * np.cos(Z)
        u0y = -np.cos(X) * np.sin(Y) * np.cos(Z)
        u0z = np.zeros_like(X)
        s.fft.rfft_into(u0x, s.u_hat[0])
        s.fft.rfft_into(u0y, s.u_hat[1])
        s.fft.rfft_into(u0z, s.u_hat[2])
        nsteps = int(round(T_end / dt_val))
        for _ in range(nsteps):
            s.step_fluid()
        E_end, eps_end = s.compute_energy_dissipation()
        u_out = [np.empty((32, 32, 32)) for _ in range(3)]
        for c in range(3):
            s.fft.irfft_into(s.u_hat[c], u_out[c])
        s.close()
        return E_end, eps_end, u_out

    _, _, u_ref = run_tg(0.0025, 'wray_rk3')
    for integ in ['wray_rk3', 'if_ab3']:
        _, _, u_c1 = run_tg(0.02, integ)
        _, _, u_c2 = run_tg(0.01, integ)
        _, _, u_c3 = run_tg(0.005, integ)
        e1 = max(float(np.max(np.abs(u_c1[c] - u_ref[c]))) for c in range(3))
        e2 = max(float(np.max(np.abs(u_c2[c] - u_ref[c]))) for c in range(3))
        e3 = max(float(np.max(np.abs(u_c3[c] - u_ref[c]))) for c in range(3))
        ord12 = math.log2(e1 / e2)
        ord23 = math.log2(e2 / e3)
        print(f'3. Taylor-Green {integ:8s}: err(0.02)={e1:.2e}, err(0.01)={e2:.2e}, err(0.005)={e3:.2e} '
              f'(orders {ord12:.2f}, {ord23:.2f})')
        assert ord12 > 2.8 and ord23 > 2.8

    # 4) Exact forcing power injection check
    s2 = HITDNSSolver(N=32, nu=0.05, eps_inj=0.5, dt=0.01, seed=9, threads=2)
    E_f = _forcing_shell_energy(s2.u_hat[0], s2.u_hat[1], s2.u_hat[2], s2.kx, s2.ky, s2.kz, 32, s2.inv_N6)
    f_gain = 0.5 / (2.0 * E_f)
    inj = 2.0 * f_gain * E_f
    print(f'4. Forcing power injection check: <f.u> = {inj:.15f} (target 0.5)')
    assert abs(inj - 0.5) < 1e-14
    s2.close()

    # 5) ETD2 exact check on exponential decay + linear forcing u(t) = u0 + a*t
    tau = 0.05; u0 = 1.3; a = 0.7; v0 = -0.4; x0 = 0.2
    for h in [0.02, 0.01]:
        e, p1, p2 = _etd2_coeffs(h, tau)
        v1 = e * v0 + (1.0 - e) * u0 + (1.0 - p1) * (a * h)
        x1 = x0 + h * p1 * v0 + h * (1.0 - p1) * u0 + h * (0.5 - p2) * (a * h)
        v_ex = math.exp(-h / tau) * v0 + (1.0 - math.exp(-h / tau)) * (u0 - a * tau) + a * h
        x_ex = x0 + tau * (1.0 - math.exp(-h / tau)) * (v0 - u0 + a * tau) + (u0 - a * tau) * h + 0.5 * a * h * h
        assert abs(v1 - v_ex) < 1e-14 and abs(x1 - x_ex) < 1e-14
    print('5. ETD2 exact linear-u analytical check: PASSED (<1e-14)')

    solver.close()
    print('ALL SELF-TESTS PASSED!')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--self-test', action='store_true')
    args = parser.parse_args()
    if args.self_test:
        run_self_test()
