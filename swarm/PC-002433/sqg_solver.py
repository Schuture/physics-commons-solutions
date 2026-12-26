#!/usr/bin/env python3
"""Dealiased pseudo-spectral 2D SQG solver on [0, 2*pi)^2.

Uses libfftw3 (float64) or libfftw3f (float32) via ctypes when available,
with automatic fallback to scipy.fft (pocketfft).

PDE:
    d_t theta + u . grad(theta) = -nu_m (-Delta)^m theta - alpha * L_alpha theta + F

Velocity-scalar relation:
    psi_hat = theta_hat / |k|
    sign_conv='minus': u = -grad^perp psi = ( d_y psi, -d_x psi), u_hat = -i (k^perp / |k|) theta_hat
                       (Valade et al. 2025, JFM 1021 A17 Eq. 2.1)
    sign_conv='plus' : u = +grad^perp psi = (-d_y psi,  d_x psi), u_hat = +i (k^perp / |k|) theta_hat
                       (Valadao et al. 2024, PRF 9, 094601 Eq. 2)
with k^perp = (-k_y, k_x). Both satisfy div(u)=0 and |u_hat|^2 = |theta_hat|^2.

Forcing protocols:
    'W'  : Isotropic Gaussian white-in-time (Valade et al. 2025 Eq. 2.3):
           F_hat_k ~ exp(-|k|^2 / (2 k_f^2)) eta_hat_k, normalized to exact injection I_inj.
    'N'  : Narrow-shell isotropic Gaussian white-in-time on [k_f - dk_f, k_f + dk_f].
    'C'  : Deterministic constant-power shell feedback forcing on [k_f - dk_f, k_f + dk_f]:
           F_hat_k = (I_inj / (2 E_shell)) * theta_hat_k.
    'K'  : Deterministic steady Kolmogorov forcing F(x,y) = f0 * sqrt(2) * cos(k_f * y).
    'D'  : Deterministic steady cellular forcing F(x,y) = f0 * (cos(k_f * x) + cos(k_f * y)).
    'NG' : Mirror-symmetry-breaking finite-correlation-time non-Gaussian OU forcing:
           F = f0 * [g + 0.7 * (g^2 - <g^2>)], with isotropic shell OU field g of correlation time tau_f.

Large-scale damping operators L_alpha:
    'band' : theta_hat_k * 1_{|k| <= k_damp}  (Valade et al. 2025)
    'ekman': theta_hat_k                      (uniform Ekman drag, gamma = 0)
    'hypo' : |k|^{-2} theta_hat_k             (hypodiffusion -alpha Delta^{-1} theta, gamma = 1)
    'hypo2': |k|^{-4} theta_hat_k             (hyper-hypodiffusion, gamma = 2)
"""

import ctypes
import math
import numpy as np
import scipy.fft as sfft


class _FFTW2D:
    """Fast 2D real FFT wrapper over libfftw3 / libfftw3f via ctypes."""

    def __init__(self, N, dtype, workers=1):
        self.N = N
        self.rdtype = np.dtype(dtype)
        is_f32 = self.rdtype == np.float32
        self.cdtype = np.dtype(np.complex64 if is_f32 else np.complex128)
        self.use_fftw = False
        self.workers = workers
        self.inv_N2 = self.rdtype.type(1.0 / (N * N))
        if workers == 1:
            libname = "libfftw3f.so.3" if is_f32 else "libfftw3.so.3"
            pfx = "fftwf_" if is_f32 else "fftw_"
            try:
                lib = ctypes.CDLL(libname)
                plan_r2c = getattr(lib, pfx + "plan_dft_r2c_2d")
                plan_c2r = getattr(lib, pfx + "plan_dft_c2r_2d")
                plan_r2c.restype = ctypes.c_void_p
                plan_c2r.restype = ctypes.c_void_p
                self._exec_r2c = getattr(lib, pfx + "execute_dft_r2c")
                self._exec_c2r = getattr(lib, pfx + "execute_dft_c2r")
                self._destroy = getattr(lib, pfx + "destroy_plan")
                tmp_r = np.empty((N, N), dtype=self.rdtype)
                tmp_c = np.empty((N, N // 2 + 1), dtype=self.cdtype)
                # FFTW_MEASURE = 0 (fast for N<=1024 and optimal speed); note MEASURE clobbers tmp buffers
                self._pf = plan_r2c(
                    ctypes.c_int(N), ctypes.c_int(N),
                    tmp_r.ctypes.data_as(ctypes.c_void_p),
                    tmp_c.ctypes.data_as(ctypes.c_void_p),
                    ctypes.c_uint(0),
                )
                self._pb = plan_c2r(
                    ctypes.c_int(N), ctypes.c_int(N),
                    tmp_c.ctypes.data_as(ctypes.c_void_p),
                    tmp_r.ctypes.data_as(ctypes.c_void_p),
                    ctypes.c_uint(0),
                )
                if self._pf and self._pb:
                    self._lib = lib
                    self._c_buf = np.empty((N, N // 2 + 1), dtype=self.cdtype)
                    self._r_buf = np.empty((N, N), dtype=self.rdtype)
                    self.use_fftw = True
            except OSError:
                self.use_fftw = False

    def __del__(self):
        if getattr(self, "use_fftw", False):
            try:
                self._destroy(ctypes.c_void_p(self._pf))
                self._destroy(ctypes.c_void_p(self._pb))
            except Exception:
                pass

    def rfft2(self, arr, out=None):
        if not self.use_fftw:
            res = sfft.rfft2(arr, workers=self.workers).astype(self.cdtype, copy=False)
            if out is not None:
                np.copyto(out, res)
                return out
            return res
        a = np.ascontiguousarray(arr, dtype=self.rdtype)
        if out is None:
            out = np.empty((self.N, self.N // 2 + 1), dtype=self.cdtype)
        self._exec_r2c(
            ctypes.c_void_p(self._pf),
            a.ctypes.data_as(ctypes.c_void_p),
            out.ctypes.data_as(ctypes.c_void_p),
        )
        return out

    def irfft2(self, carr, out=None, preserve_input=True):
        """Inverse unnormalized c2r * (1/N^2) matching numpy/scipy irfft2.
        Note: FFTW c2r destroys its input buffer! By default copies into internal _c_buf."""
        if not self.use_fftw:
            res = sfft.irfft2(carr, s=(self.N, self.N), workers=self.workers).astype(self.rdtype, copy=False)
            if out is not None:
                np.copyto(out, res)
                return out
            return res
        if preserve_input:
            np.copyto(self._c_buf, carr)
            src = self._c_buf
        else:
            src = np.ascontiguousarray(carr, dtype=self.cdtype)
        if out is None:
            out = np.empty((self.N, self.N), dtype=self.rdtype)
        self._exec_c2r(
            ctypes.c_void_p(self._pb),
            src.ctypes.data_as(ctypes.c_void_p),
            out.ctypes.data_as(ctypes.c_void_p),
        )
        out *= self.inv_N2
        return out


class SQGConfig:
    def __init__(
        self,
        N=256,
        L=2.0 * math.pi,
        nu=1e-3,
        m_visc=1,
        alpha=0.1,
        damp_type="band",
        k_damp=3.0,
        forcing="W",
        I_inj=1.0,
        k_f=3.0,
        dk_f=0.5,
        tau_f=1.0,
        f0=1.0,
        sign_conv="minus",
        dt=1e-2,
        cfl_max=0.65,
        adaptive_dt=True,
        seed=42,
        workers=1,
        dtype="float64",
    ):
        self.N = int(N)
        self.L = float(L)
        self.nu = float(nu)
        self.m_visc = int(m_visc)
        self.alpha = float(alpha)
        self.damp_type = str(damp_type)
        self.k_damp = float(k_damp)
        self.forcing = str(forcing)
        self.I_inj = float(I_inj)
        self.k_f = float(k_f)
        self.dk_f = float(dk_f)
        self.tau_f = float(tau_f)
        self.f0 = float(f0)
        self.sign_conv = str(sign_conv)
        self.dt = float(dt)
        self.cfl_max = float(cfl_max)
        self.adaptive_dt = bool(adaptive_dt)
        self.seed = int(seed)
        self.workers = int(workers)
        self.dtype = str(dtype)

    def to_dict(self):
        return dict(self.__dict__)


class SQGSolver:
    def __init__(self, cfg: SQGConfig):
        self.cfg = cfg
        N = cfg.N
        self.N = N
        self.rdtype = np.float64 if cfg.dtype == "float64" else np.float32
        self.cdtype = np.complex128 if cfg.dtype == "float64" else np.complex64
        self.workers = cfg.workers
        self.fft = _FFTW2D(N, self.rdtype, workers=cfg.workers)

        # Wavenumbers
        dk0 = 2.0 * math.pi / cfg.L
        self.dk0 = dk0
        k1 = dk0 * np.fft.fftfreq(N, d=1.0 / N)
        kr = dk0 * np.fft.rfftfreq(N, d=1.0 / N)
        kx, ky = np.meshgrid(kr, k1)
        k2_64 = kx * kx + ky * ky
        k_64 = np.sqrt(k2_64)
        self.kx = kx.astype(self.rdtype)
        self.ky = ky.astype(self.rdtype)
        self.k2 = k2_64.astype(self.rdtype)
        self.k = k_64.astype(self.rdtype)
        inv_k_64 = np.zeros_like(k_64)
        nz = k_64 > 0
        inv_k_64[nz] = 1.0 / k_64[nz]
        self.inv_k = inv_k_64.astype(self.rdtype)
        self.inv_k_64 = inv_k_64
        self.k_64 = k_64
        self.k2_64 = k2_64

        # Square 2/3 dealiasing rule (Orszag 1971)
        mx = np.abs(kx / dk0)
        my = np.abs(ky / dk0)
        self.k_max = (N // 3) * dk0
        dealias_b = (mx < N / 3.0) & (my < N / 3.0)
        dealias_b[0, 0] = False
        self.dealias = dealias_b.astype(self.rdtype)

        # Exact Hermitian reality weights for rfft2 Parseval sums
        rw = np.full(k_64.shape, 2.0, dtype=np.float64)
        rw[:, 0] = 1.0
        if N % 2 == 0:
            rw[:, -1] = 1.0
        self.rfft_weight_64 = rw
        self.rfft_weight = rw.astype(self.rdtype)

        # Sign convention for u from psi = |k|^{-1} theta
        s = 1.0 if cfg.sign_conv == "minus" else -1.0
        self.ux_mult = (s * 1j * ky * inv_k_64).astype(self.cdtype)
        self.uy_mult = (-s * 1j * kx * inv_k_64).astype(self.cdtype)
        self.ikx = (1j * kx).astype(self.cdtype)
        self.iky = (1j * ky).astype(self.cdtype)

        # Linear operator in float64 to avoid underflow/overflow at hyperviscous k_max
        visc_64 = cfg.nu * (k2_64 ** cfg.m_visc)
        damp_64 = np.zeros_like(k_64)
        if cfg.damp_type == "band":
            damp_64[(k_64 > 0) & (k_64 <= cfg.k_damp + 1e-12)] = cfg.alpha
        elif cfg.damp_type == "ekman":
            damp_64[nz] = cfg.alpha
        elif cfg.damp_type == "hypo":
            damp_64[nz] = cfg.alpha / k2_64[nz]
        elif cfg.damp_type == "hypo2":
            damp_64[nz] = cfg.alpha / (k2_64[nz] ** 2)
        elif cfg.damp_type == "none":
            pass
        else:
            raise ValueError(f"Unknown damp_type: {cfg.damp_type}")
        self.visc_op_64 = visc_64
        self.damp_op_64 = damp_64
        self.lin_op_64 = visc_64 + damp_64

        # Preallocated work buffers for zero-alloc RK4 stages
        cshape = k_64.shape
        rshape = (N, N)
        self._ux_h = np.empty(cshape, dtype=self.cdtype)
        self._uy_h = np.empty(cshape, dtype=self.cdtype)
        self._th_c = np.empty(cshape, dtype=self.cdtype)
        self._fx_h = np.empty(cshape, dtype=self.cdtype)
        self._fy_h = np.empty(cshape, dtype=self.cdtype)
        self._ux_r = np.empty(rshape, dtype=self.rdtype)
        self._uy_r = np.empty(rshape, dtype=self.rdtype)
        self._th_r = np.empty(rshape, dtype=self.rdtype)
        self._prod_x = np.empty(rshape, dtype=self.rdtype)
        self._prod_y = np.empty(rshape, dtype=self.rdtype)
        self._E_half = np.empty(cshape, dtype=self.rdtype)
        self._E_full = np.empty(cshape, dtype=self.rdtype)
        self._last_dt_exp = -1.0

        # Setup forcing
        self.rng = np.random.default_rng(cfg.seed)
        self._setup_forcing()

        # State
        self.theta_hat = np.zeros(cshape, dtype=self.cdtype)
        self.g_ou_hat = np.zeros(cshape, dtype=self.cdtype)
        self.last_F_hat = np.zeros(cshape, dtype=self.cdtype)
        self.t = 0.0
        self.step_count = 0
        self._last_umax = 0.0

        # Shell binning for isotropic spectra & fluxes
        k_int_max = int(N // 2)
        self.k_bins = np.clip(np.floor(k_64 / dk0 + 0.5).astype(np.int32), 0, k_int_max)
        self.n_shells = k_int_max + 1

    def _setup_forcing(self):
        cfg = self.cfg
        k = self.k_64
        nz = (k > 0) & (self.dealias > 0)
        self.force_amp_64 = np.zeros_like(k)
        self.force_mask = np.zeros(k.shape, dtype=bool)
        self.exact_I = float("nan")
        self.exact_eta = float("nan")
        self.exact_chi = float("nan")
        self.exact_kI = float("nan")
        self.exact_k2F = float("nan")

        if cfg.forcing == "W":
            prof = np.zeros_like(k)
            prof[nz] = np.exp(-0.5 * (k[nz] / cfg.k_f) ** 2)
            prof[k > 5.0 * cfg.k_f] = 0.0
            norm = float(np.sum(self.rfft_weight_64 * prof**2))
            self.force_amp_64 = prof * math.sqrt(2.0 * cfg.I_inj / norm)
            self.force_mask = self.force_amp_64 > 0
            w_p2 = self.rfft_weight_64 * (self.force_amp_64**2)
            self.exact_I = 0.5 * float(np.sum(w_p2))
            self.exact_eta = 0.5 * float(np.sum(w_p2 * self.inv_k_64))
            self.exact_chi = 0.5 * float(np.sum(w_p2 * k))
            self.exact_kI = self.exact_I / self.exact_eta
            self.exact_k2F = float(np.sum(w_p2 * self.k2_64) / np.sum(w_p2))
        elif cfg.forcing == "N":
            mask = nz & (k >= cfg.k_f - cfg.dk_f) & (k <= cfg.k_f + cfg.dk_f)
            prof = mask.astype(np.float64)
            norm = float(np.sum(self.rfft_weight_64 * prof**2))
            self.force_amp_64 = prof * math.sqrt(2.0 * cfg.I_inj / norm)
            self.force_mask = mask
            w_p2 = self.rfft_weight_64 * (self.force_amp_64**2)
            self.exact_I = 0.5 * float(np.sum(w_p2))
            self.exact_eta = 0.5 * float(np.sum(w_p2 * self.inv_k_64))
            self.exact_chi = 0.5 * float(np.sum(w_p2 * k))
            self.exact_kI = self.exact_I / self.exact_eta
            self.exact_k2F = float(np.sum(w_p2 * self.k2_64) / np.sum(w_p2))
        elif cfg.forcing == "C":
            self.force_mask = nz & (k >= cfg.k_f - cfg.dk_f) & (k <= cfg.k_f + cfg.dk_f)
            self.exact_I = cfg.I_inj
            self.exact_kI = cfg.k_f
            self.exact_eta = cfg.I_inj / cfg.k_f
            self.exact_chi = cfg.I_inj * cfg.k_f
            self.exact_k2F = cfg.k_f**2
        elif cfg.forcing in ("K", "D"):
            x = np.linspace(0.0, cfg.L, cfg.N, endpoint=False)
            X, Y = np.meshgrid(x, x)
            kf = int(round(cfg.k_f))
            if cfg.forcing == "K":
                F_phys = cfg.f0 * math.sqrt(2.0) * np.cos(kf * Y)
            else:
                F_phys = cfg.f0 * (np.cos(kf * X) + np.cos(kf * Y))
            self.F_det_hat = (self.fft.rfft2(F_phys.astype(self.rdtype)) * self.dealias).astype(self.cdtype)
            self.exact_kI = float(kf)
            self.exact_k2F = float(kf**2)
        elif cfg.forcing == "NG":
            mask = nz & (k >= cfg.k_f - cfg.dk_f) & (k <= cfg.k_f + cfg.dk_f)
            prof = mask.astype(np.float64)
            norm = float(np.sum(self.rfft_weight_64 * prof**2))
            self.force_amp_64 = prof * math.sqrt(1.0 / norm)
            self.force_mask = mask
            self.exact_kI = cfg.k_f
            self.exact_k2F = cfg.k_f**2
        else:
            raise ValueError(f"Unknown forcing: {cfg.forcing}")

        self.force_amp = self.force_amp_64.astype(self.rdtype)
        # Only store active indices for sparse white-noise drawing!
        self._f_idx = np.nonzero(self.force_mask)
        self._f_amp_vals = (self.force_amp_64[self._f_idx] * (cfg.N * cfg.N)).astype(np.float64)
        self.ky_pos_idx = np.arange(1, cfg.N // 2)
        self.ky_neg_idx = cfg.N - self.ky_pos_idx

    def _draw_white_rfft(self, amp_field=None):
        """Draw Hermitian-consistent complex Gaussian field with E[|c_k|^2] = amp_k^2 * N^4."""
        N = self.N
        inv_s2 = 1.0 / math.sqrt(2.0)
        if amp_field is None:
            # Fast sparse draw on force_mask (all nonzero modes are small |k| << N/2!)
            out = np.zeros(self.k.shape, dtype=self.cdtype)
            n_act = self._f_amp_vals.size
            z = (self.rng.standard_normal(n_act) + 1j * self.rng.standard_normal(n_act)) * (inv_s2 * self._f_amp_vals)
            out[self._f_idx] = z.astype(self.cdtype)
            # Enforce Hermitian conjugate symmetry on kx=0 column (and kx=N/2 if active)
            for col in (0, N // 2) if (N % 2 == 0) else (0,):
                if np.any(self.force_mask[:, col]):
                    out[self.ky_neg_idx, col] = np.conj(out[self.ky_pos_idx, col])
                    if self.force_mask[0, col]:
                        out[0, col] = self.rng.standard_normal() * self.force_amp_64[0, col] * (N * N)
                    if N % 2 == 0 and self.force_mask[N // 2, col]:
                        out[N // 2, col] = self.rng.standard_normal() * self.force_amp_64[N // 2, col] * (N * N)
            out[0, 0] = 0.0
            return out
        else:
            z = (self.rng.standard_normal(self.k.shape) + 1j * self.rng.standard_normal(self.k.shape)) * inv_s2
            for col in (0, N // 2) if (N % 2 == 0) else (0,):
                z[self.ky_neg_idx, col] = np.conj(z[self.ky_pos_idx, col])
                z[0, col] = self.rng.standard_normal()
                if N % 2 == 0:
                    z[N // 2, col] = self.rng.standard_normal()
            z[0, 0] = 0.0
            return (z * (N * N * amp_field)).astype(self.cdtype)

    def _nonlinear(self, th_hat, track_umax=False):
        """Compute -div(u * theta) in Fourier space with 2/3 dealiasing (5 FFTs, preallocated buffers)."""
        np.multiply(th_hat, self.dealias, out=self._th_c)
        np.multiply(self.ux_mult, self._th_c, out=self._ux_h)
        np.multiply(self.uy_mult, self._th_c, out=self._uy_h)
        self.fft.irfft2(self._ux_h, out=self._ux_r, preserve_input=False)
        self.fft.irfft2(self._uy_h, out=self._uy_r, preserve_input=False)
        self.fft.irfft2(self._th_c, out=self._th_r, preserve_input=False)
        if track_umax:
            self._last_umax = float(np.max(np.abs(self._ux_r)) + np.max(np.abs(self._uy_r)))
        np.multiply(self._ux_r, self._th_r, out=self._prod_x)
        np.multiply(self._uy_r, self._th_r, out=self._prod_y)
        self.fft.rfft2(self._prod_x, out=self._fx_h)
        self.fft.rfft2(self._prod_y, out=self._fy_h)
        rhs = -(self.ikx * self._fx_h + self.iky * self._fy_h)
        rhs *= self.dealias
        return rhs

    def _det_forcing_hat(self, th_hat):
        cfg = self.cfg
        if cfg.forcing == "C":
            th_s = th_hat[self.force_mask].astype(np.complex128)
            w_s = self.rfft_weight_64[self.force_mask]
            inv_N4 = 1.0 / (float(self.N) ** 4)
            E_s = 0.5 * inv_N4 * float(np.sum(w_s * (th_s.real**2 + th_s.imag**2)))
            F_hat = np.zeros_like(th_hat)
            if E_s > 1e-24:
                F_hat[self.force_mask] = ((0.5 * cfg.I_inj / E_s) * th_s).astype(self.cdtype)
            else:
                F_hat = self._draw_white_rfft(self.force_mask.astype(np.float64) * 1e-2)
            return F_hat
        elif cfg.forcing in ("K", "D"):
            return self.F_det_hat
        elif cfg.forcing == "NG":
            g = self.fft.irfft2(self.g_ou_hat, preserve_input=True)
            g2 = g * g
            F_phys = cfg.f0 * (g + 0.7 * (g2 - np.mean(g2, dtype=np.float64)))
            return (self.fft.rfft2(F_phys.astype(self.rdtype)) * self.dealias).astype(self.cdtype)
        return None

    def _rhs_det(self, th_hat, track_umax=False):
        nl = self._nonlinear(th_hat, track_umax=track_umax)
        F_det = self._det_forcing_hat(th_hat)
        if F_det is not None:
            nl += F_det
        return nl

    def compute_cfl_dt(self, refresh=False):
        if refresh or self._last_umax <= 0.0:
            th_d = self.theta_hat * self.dealias
            ux = self.fft.irfft2(self.ux_mult * th_d, preserve_input=False)
            uy = self.fft.irfft2(self.uy_mult * th_d, preserve_input=False)
            self._last_umax = float(np.max(np.abs(ux)) + np.max(np.abs(uy)))
        dx = self.cfg.L / self.N
        if self._last_umax < 1e-10:
            return self.cfg.dt
        return min(self.cfg.dt, self.cfg.cfl_max * dx / self._last_umax)

    def _update_exp(self, dt):
        if abs(dt - self._last_dt_exp) > 1e-14 * max(dt, 1.0):
            eh = np.exp(-0.5 * dt * self.lin_op_64)
            np.copyto(self._E_half, eh.astype(self.rdtype))
            np.copyto(self._E_full, (eh * eh).astype(self.rdtype))
            self._last_dt_exp = dt

    def step(self, dt=None):
        """Advance one step using IF-RK4 + exact additive white/OU increment."""
        if dt is None:
            dt = self.cfg.dt
        cfg = self.cfg
        th = self.theta_hat
        self._update_exp(dt)
        E_half = self._E_half
        E_full = self._E_full
        dt_r = self.rdtype(dt)

        if cfg.forcing == "NG":
            self.last_F_hat = self._det_forcing_hat(th)
        elif cfg.forcing in ("K", "D"):
            self.last_F_hat = self.F_det_hat

        k1 = self._rhs_det(th, track_umax=True)
        th1 = E_half * (th + self.rdtype(0.5 * dt) * k1)
        k2 = self._rhs_det(th1)
        th2 = E_half * th + self.rdtype(0.5 * dt) * k2
        k3 = self._rhs_det(th2)
        th3 = E_full * th + dt_r * E_half * k3
        k4 = self._rhs_det(th3)

        th_new = E_full * th + self.rdtype(dt / 6.0) * (E_full * k1 + self.rdtype(2.0) * E_half * (k2 + k3) + k4)

        if cfg.forcing in ("W", "N"):
            dW = self.rdtype(math.sqrt(dt)) * self._draw_white_rfft()
            th_new += dW
            self.last_F_hat = dW * self.rdtype(1.0 / dt)
        elif cfg.forcing == "NG":
            decay = math.exp(-dt / cfg.tau_f)
            sigma = math.sqrt(max(0.0, 1.0 - decay * decay))
            self.g_ou_hat = (
                self.rdtype(decay) * self.g_ou_hat + self.rdtype(sigma) * self._draw_white_rfft()
            )
        elif cfg.forcing == "C":
            self.last_F_hat = self._det_forcing_hat(th_new)

        th_new *= self.dealias
        self.theta_hat = th_new
        self.t += float(dt)
        self.step_count += 1
        return float(dt)

    def _p2_64(self):
        th64 = self.theta_hat.astype(np.complex128)
        inv_N4 = 1.0 / (float(self.N) ** 4)
        return self.rfft_weight_64 * (th64.real**2 + th64.imag**2) * inv_N4

    def diagnostics(self):
        p2 = self._p2_64()
        E = 0.5 * float(np.sum(p2))
        H = 0.5 * float(np.sum(p2 * self.inv_k_64))
        eps_nu = float(np.sum(p2 * self.visc_op_64))
        eps_alpha = float(np.sum(p2 * self.damp_op_64))
        gamma_nu = float(np.sum(p2 * self.visc_op_64 * self.inv_k_64))
        gamma_alpha = float(np.sum(p2 * self.damp_op_64 * self.inv_k_64))
        k_nu = eps_nu / gamma_nu if gamma_nu > 0 else float("nan")
        k_alpha = eps_alpha / gamma_alpha if gamma_alpha > 0 else float("nan")
        k_eta = (eps_nu / (self.cfg.nu ** 3)) ** 0.25 if (self.cfg.m_visc == 1 and eps_nu > 0) else float("nan")
        if self.cfg.forcing in ("W", "N", "C"):
            I_cur = self.exact_I
            eta_cur = self.exact_eta
        else:
            inv_N4 = 1.0 / (float(self.N) ** 4)
            th64 = self.theta_hat.astype(np.complex128)
            fh64 = self.last_F_hat.astype(np.complex128)
            cross = self.rfft_weight_64 * (th64.real * fh64.real + th64.imag * fh64.imag) * inv_N4
            I_cur = float(np.sum(cross))
            eta_cur = float(np.sum(cross * self.inv_k_64))
        th = self.fft.irfft2(self.theta_hat, preserve_input=True).astype(np.float64)
        th2 = float(np.mean(th * th))
        th3 = float(np.mean(th**3))
        th4 = float(np.mean(th**4))
        return {
            "t": self.t,
            "E": E,
            "H": H,
            "eps_nu": eps_nu,
            "eps_alpha": eps_alpha,
            "gamma_nu": gamma_nu,
            "gamma_alpha": gamma_alpha,
            "I_inj": I_cur,
            "eta_inj": eta_cur,
            "k_nu": k_nu,
            "k_alpha": k_alpha,
            "k_eta": k_eta,
            "phi_nu": eps_nu / (eps_nu + eps_alpha) if (eps_nu + eps_alpha) > 0 else float("nan"),
            "th_var": th2,
            "th_skew": th3 / (th2**1.5) if th2 > 0 else 0.0,
            "th_flat": th4 / (th2**2) if th2 > 0 else 0.0,
        }

    def spectrum_and_flux(self):
        p2 = 0.5 * self._p2_64()
        E_k = np.bincount(self.k_bins.ravel(), weights=p2.ravel(), minlength=self.n_shells)
        nl = self._nonlinear(self.theta_hat).astype(np.complex128)
        th64 = self.theta_hat.astype(np.complex128)
        inv_N4 = 1.0 / (float(self.N) ** 4)
        t_mode = self.rfft_weight_64 * (th64.real * nl.real + th64.imag * nl.imag) * inv_N4
        T_k = np.bincount(self.k_bins.ravel(), weights=t_mode.ravel(), minlength=self.n_shells)
        Pi_k = np.cumsum(T_k[::-1])[::-1]
        D_nu = np.bincount(self.k_bins.ravel(), weights=(2.0 * p2 * self.visc_op_64).ravel(), minlength=self.n_shells)
        D_al = np.bincount(self.k_bins.ravel(), weights=(2.0 * p2 * self.damp_op_64).ravel(), minlength=self.n_shells)
        H_k = np.bincount(self.k_bins.ravel(), weights=(p2 * self.inv_k_64).ravel(), minlength=self.n_shells)
        th_mode = self.rfft_weight_64 * self.inv_k_64 * (th64.real * nl.real + th64.imag * nl.imag) * inv_N4
        TH_k = np.bincount(self.k_bins.ravel(), weights=th_mode.ravel(), minlength=self.n_shells)
        PiH_k = np.cumsum(TH_k[::-1])[::-1]
        k_arr = np.arange(self.n_shells) * self.dk0
        return k_arr, E_k, T_k, Pi_k, D_nu, D_al, H_k, PiH_k

    def get_physical_fields(self):
        """Return float64 real-space (theta, ux, uy, psi) arrays via scipy.fft for exact diagnostics."""
        th_d = (self.theta_hat * self.dealias).astype(np.complex128)
        s = 1.0 if self.cfg.sign_conv == "minus" else -1.0
        kx = self.kx.astype(np.float64)
        ky = self.ky.astype(np.float64)
        ux_m = s * 1j * ky * self.inv_k_64
        uy_m = -s * 1j * kx * self.inv_k_64
        th = sfft.irfft2(th_d, s=(self.N, self.N), workers=self.workers)
        ux = sfft.irfft2(ux_m * th_d, s=(self.N, self.N), workers=self.workers)
        uy = sfft.irfft2(uy_m * th_d, s=(self.N, self.N), workers=self.workers)
        psi = sfft.irfft2(self.inv_k_64 * th_d, s=(self.N, self.N), workers=self.workers)
        return th, ux, uy, psi

    def get_dissipation_field(self):
        th_d = (self.theta_hat * self.dealias).astype(np.complex128)
        if self.cfg.m_visc == 1:
            gx = sfft.irfft2(1j * self.kx.astype(np.float64) * th_d, s=(self.N, self.N), workers=self.workers)
            gy = sfft.irfft2(1j * self.ky.astype(np.float64) * th_d, s=(self.N, self.N), workers=self.workers)
            return self.cfg.nu * (gx * gx + gy * gy)
        else:
            lam_m = sfft.irfft2((self.k_64 ** self.cfg.m_visc) * th_d, s=(self.N, self.N), workers=self.workers)
            return self.cfg.nu * (lam_m * lam_m)

    def init_random(self, k_init=3.0, E_init=1.0):
        k = self.k_64
        nz = (k > 0) & (self.dealias > 0)
        prof = np.zeros_like(k)
        prof[nz] = np.exp(-0.5 * ((k[nz] - k_init) / 1.5) ** 2)
        norm = float(np.sum(self.rfft_weight_64 * prof**2))
        amp = prof * math.sqrt(2.0 * E_init / norm)
        self.theta_hat = (self._draw_white_rfft(amp) * self.dealias).astype(self.cdtype)
        if self.cfg.forcing == "NG":
            self.g_ou_hat = (self._draw_white_rfft() * self.dealias).astype(self.cdtype)
            self.last_F_hat = self._det_forcing_hat(self.theta_hat)
        self.t = 0.0
        self.step_count = 0
        self._last_umax = 0.0

    def save_state(self, path):
        np.savez(
            path,
            N=np.int32(self.N),
            t=np.float64(self.t),
            theta_hat=self.theta_hat.astype(np.complex64 if self.rdtype == np.float32 else np.complex128),
            g_ou_hat=self.g_ou_hat.astype(np.complex64 if self.rdtype == np.float32 else np.complex128),
        )

    def load_state_upsampled(self, path):
        """Load theta_hat (and g_ou_hat) from a possibly lower-resolution saved state via Fourier zero-padding."""
        d = np.load(path)
        N_old = int(d["N"])
        N_new = self.N
        scale = float((N_new * N_new) / (N_old * N_old))

        def _embed(src):
            dst = np.zeros((N_new, N_new // 2 + 1), dtype=self.cdtype)
            m_pos = min(N_old // 2, N_new // 2)
            m_kx = min(N_old // 2 + 1, N_new // 2 + 1)
            dst[:m_pos, :m_kx] = (src[:m_pos, :m_kx] * scale).astype(self.cdtype)
            if N_old > 1 and N_new > 1:
                m_neg = min(N_old // 2 - 1, N_new // 2 - 1)
                dst[N_new - m_neg:, :m_kx] = (src[N_old - m_neg:, :m_kx] * scale).astype(self.cdtype)
            return dst * self.dealias

        self.theta_hat = _embed(d["theta_hat"])
        if self.cfg.forcing == "NG" and "g_ou_hat" in d:
            g_loaded = _embed(d["g_ou_hat"])
            if np.any(g_loaded != 0):
                self.g_ou_hat = g_loaded
            else:
                self.g_ou_hat = (self._draw_white_rfft() * self.dealias).astype(self.cdtype)
            self.last_F_hat = self._det_forcing_hat(self.theta_hat)
        self.t = 0.0
        self.step_count = 0
        self._last_umax = 0.0


def run_validation():
    print("=== SQG Solver Unit Tests (FFTW3 backend) ===")
    for dt_name in ["float64", "float32"]:
        cfg = SQGConfig(N=128, nu=0.0, alpha=0.0, forcing="K", f0=0.0, dt=5e-3, sign_conv="minus", seed=1, dtype=dt_name)
        s = SQGSolver(cfg)
        s.init_random(k_init=4.0, E_init=2.0)
        d0 = s.diagnostics()
        for _ in range(200):
            s.step(5e-3)
        d1 = s.diagnostics()
        print(f"[{dt_name} fftw={s.fft.use_fftw}] dE/E={(d1['E']-d0['E'])/d0['E']:+.3e}, dH/H={(d1['H']-d0['H'])/d0['H']:+.3e}")
        tol = 1e-6 if dt_name == "float64" else 2e-4
        assert abs(d1["E"] - d0["E"]) / d0["E"] < tol
        assert abs(d1["H"] - d0["H"]) / d0["H"] < tol

    # Parseval, divergence-free, reflection minus<->plus
    cfg = SQGConfig(N=128, nu=0.0, alpha=0.0, forcing="K", f0=0.0, dt=5e-3, sign_conv="minus", seed=1, dtype="float64")
    s = SQGSolver(cfg); s.init_random(k_init=4.0, E_init=2.0)
    th_m, ux_m, uy_m, _ = s.get_physical_fields()
    E_th = 0.5 * float(np.mean(th_m**2)); E_u = 0.5 * float(np.mean(ux_m**2 + uy_m**2))
    assert abs(E_th - E_u) / E_th < 1e-12
    div = sfft.irfft2(1j * s.kx * sfft.rfft2(ux_m) + 1j * s.ky * sfft.rfft2(uy_m), s=(128, 128))
    assert np.max(np.abs(div)) < 1e-12
    cfg_p = SQGConfig(N=128, nu=0.0, alpha=0.0, forcing="K", f0=0.0, dt=5e-3, sign_conv="plus", seed=1, dtype="float64")
    sp = SQGSolver(cfg_p)
    idx_y = np.concatenate(([0], np.arange(127, 0, -1)))
    sp.theta_hat = sfft.rfft2(th_m[idx_y, :])
    _, ux_r, uy_r, _ = sp.get_physical_fields()
    assert np.max(np.abs(ux_r - ux_m[idx_y, :])) < 1e-12
    assert np.max(np.abs(uy_r + uy_m[idx_y, :])) < 1e-12
    # Upsampling test
    import tempfile, os
    with tempfile.NamedTemporaryFile(suffix=".npz", delete=False) as tf:
        p = tf.name
    try:
        s.save_state(p)
        cfg2 = SQGConfig(N=256, nu=0.0, alpha=0.0, forcing="K", f0=0.0, seed=1, dtype="float64")
        s2 = SQGSolver(cfg2); s2.load_state_upsampled(p)
        d_s = s.diagnostics(); d_s2 = s2.diagnostics()
        print(f"[Upsample 128->256] dE/E={(d_s2['E']-d_s['E'])/d_s['E']:+.3e}, dH/H={(d_s2['H']-d_s['H'])/d_s['H']:+.3e}")
        assert abs(d_s2["E"] - d_s["E"]) / d_s["E"] < 1e-12
    finally:
        os.remove(p)

    # White forcing MC check
    for ftype in ["W", "N"]:
        cf = SQGConfig(N=128, nu=1e-2, m_visc=1, alpha=0.5, damp_type="band", forcing=ftype, I_inj=2.0, k_f=3.0, dt=1e-3, seed=7)
        sf = SQGSolver(cf)
        dEs = []
        for _ in range(400):
            sf.theta_hat[:] = 0.0
            sf.step(1e-3)
            dEs.append(sf.diagnostics()["E"] / 1e-3)
        print(f"[Forcing {ftype}] exact_I={sf.exact_I:.4f}, MC={np.mean(dEs):.4f}+/-{np.std(dEs)/math.sqrt(len(dEs)):.4f}")
    print("ALL UNIT TESTS PASSED!")


if __name__ == "__main__":
    run_validation()
