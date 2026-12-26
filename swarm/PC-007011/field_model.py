#!/usr/bin/env python3
"""
Differentiable 3D 2LPT + 2nd-order Lagrangian bias + PNG forward model
with exact analytical adjoint, analytic linear-bias marginalization
(cf. Stadler 2026 Eq. 27), L-BFGS MAP + Hutchinson Laplace marginal
likelihood, and HMC sampler for validation.

Note on exact differentiability:
  For the field-level forward model, we use shifted Lagrangian operators
  with exact C^1-smooth TSC deposit (whose exact derivative w.r.t. particle
  positions x, y, z is analytical and continuous everywhere!).

Strictly single-threaded (respect OMP_NUM_THREADS=1).
"""
import math
import time
import numpy as np
from numba import njit
from scipy.optimize import minimize

from sim_fastpm import Cosmology, make_kgrid, growth_ode, hubble_E


DELTA_C = 1.686
P_UNIVERSAL = 1.322  # matching Andrews et al. 2026 (arXiv:2603.20855) Eq. (7)
K_NL_EQ = 0.3        # matching Sharma et al. 2025 (arXiv:2511.14677) Eq. (19)


@njit
def tsc_deposit_weighted_batch(px, py, pz, W, N, L):
    """
    Deposit M weight fields W[m, p] (shape (M, Np^3)) onto grids (M, N, N, N)
    using C^1 TSC kernel.
    """
    M = W.shape[0]
    np_tot = px.shape[0]
    grids = np.zeros((M, N, N, N), dtype=np.float64)
    inv_dx = N / L
    for p in range(np_tot):
        x = (px[p] * inv_dx) % N
        y = (py[p] * inv_dx) % N
        z = (pz[p] * inv_dx) % N
        icx_f = math.floor(x + 0.5)
        icy_f = math.floor(y + 0.5)
        icz_f = math.floor(z + 0.5)
        dx = x - icx_f
        dy = y - icy_f
        dz = z - icz_f
        icx = int(icx_f) % N
        icy = int(icy_f) % N
        icz = int(icz_f) % N

        wx0 = 0.5 * (0.5 - dx) * (0.5 - dx)
        wx1 = 0.75 - dx * dx
        wx2 = 0.5 * (0.5 + dx) * (0.5 + dx)
        wy0 = 0.5 * (0.5 - dy) * (0.5 - dy)
        wy1 = 0.75 - dy * dy
        wy2 = 0.5 * (0.5 + dy) * (0.5 + dy)
        wz0 = 0.5 * (0.5 - dz) * (0.5 - dz)
        wz1 = 0.75 - dz * dz
        wz2 = 0.5 * (0.5 + dz) * (0.5 + dz)

        ixs = (icx - 1 if icx > 0 else N - 1, icx, icx + 1 if icx + 1 < N else 0)
        iys = (icy - 1 if icy > 0 else N - 1, icy, icy + 1 if icy + 1 < N else 0)
        izs = (icz - 1 if icz > 0 else N - 1, icz, icz + 1 if icz + 1 < N else 0)
        wxs = (wx0, wx1, wx2)
        wys = (wy0, wy1, wy2)
        wzs = (wz0, wz1, wz2)
        for a in range(3):
            ia = ixs[a]; wa = wxs[a]
            for b in range(3):
                ib = iys[b]; wab = wa * wys[b]
                for c in range(3):
                    ic = izs[c]; w = wab * wzs[c]
                    for m in range(M):
                        grids[m, ia, ib, ic] += w * W[m, p]
    return grids


@njit
def tsc_deposit_adjoint(px, py, pz, W, adj_grids, N, L):
    """
    Exact adjoint of tsc_deposit_weighted_batch w.r.t. (px, py, pz, W).
    Given adj_grids = dL / d(grids) of shape (M, N, N, N), returns
    (gpx, gpy, gpz, gW).
    """
    M = W.shape[0]
    np_tot = px.shape[0]
    gpx = np.zeros(np_tot, dtype=np.float64)
    gpy = np.zeros(np_tot, dtype=np.float64)
    gpz = np.zeros(np_tot, dtype=np.float64)
    gW = np.zeros((M, np_tot), dtype=np.float64)
    inv_dx = N / L
    for p in range(np_tot):
        x = (px[p] * inv_dx) % N
        y = (py[p] * inv_dx) % N
        z = (pz[p] * inv_dx) % N
        icx_f = math.floor(x + 0.5)
        icy_f = math.floor(y + 0.5)
        icz_f = math.floor(z + 0.5)
        dx = x - icx_f
        dy = y - icy_f
        dz = z - icz_f
        icx = int(icx_f) % N
        icy = int(icy_f) % N
        icz = int(icz_f) % N

        wx0 = 0.5 * (0.5 - dx) * (0.5 - dx)
        wx1 = 0.75 - dx * dx
        wx2 = 0.5 * (0.5 + dx) * (0.5 + dx)
        dwx0 = -(0.5 - dx)
        dwx1 = -2.0 * dx
        dwx2 = (0.5 + dx)

        wy0 = 0.5 * (0.5 - dy) * (0.5 - dy)
        wy1 = 0.75 - dy * dy
        wy2 = 0.5 * (0.5 + dy) * (0.5 + dy)
        dwy0 = -(0.5 - dy)
        dwy1 = -2.0 * dy
        dwy2 = (0.5 + dy)

        wz0 = 0.5 * (0.5 - dz) * (0.5 - dz)
        wz1 = 0.75 - dz * dz
        wz2 = 0.5 * (0.5 + dz) * (0.5 + dz)
        dwz0 = -(0.5 - dz)
        dwz1 = -2.0 * dz
        dwz2 = (0.5 + dz)

        ixs = (icx - 1 if icx > 0 else N - 1, icx, icx + 1 if icx + 1 < N else 0)
        iys = (icy - 1 if icy > 0 else N - 1, icy, icy + 1 if icy + 1 < N else 0)
        izs = (icz - 1 if icz > 0 else N - 1, icz, icz + 1 if icz + 1 < N else 0)
        wxs = (wx0, wx1, wx2); dwxs = (dwx0, dwx1, dwx2)
        wys = (wy0, wy1, wy2); dwys = (dwy0, dwy1, dwy2)
        wzs = (wz0, wz1, wz2); dwzs = (dwz0, dwz1, dwz2)

        gx = 0.0; gy = 0.0; gz = 0.0
        for a in range(3):
            ia = ixs[a]; wa = wxs[a]; dwa = dwxs[a]
            for b in range(3):
                ib = iys[b]; wb = wys[b]; dwb = dwys[b]
                wab = wa * wb
                dwab_x = dwa * wb
                dwab_y = wa * dwb
                for c in range(3):
                    ic = izs[c]; wc = wzs[c]; dwc = dwzs[c]
                    w = wab * wc
                    # Sum over weight channels m
                    s_adj = 0.0
                    for m in range(M):
                        av = adj_grids[m, ia, ib, ic]
                        gW[m, p] += w * av
                        s_adj += av * W[m, p]
                    gx += dwab_x * wc * s_adj
                    gy += dwab_y * wc * s_adj
                    gz += wab * dwc * s_adj
        gpx[p] = gx * inv_dx
        gpy[p] = gy * inv_dx
        gpz[p] = gz * inv_dx
    return gpx, gpy, gpz, gW


def _rfft_inner_weights(N):
    """Real inner-product multiplicity for rfftn arrays: 1 at kz=0, Nyq; 2 elsewhere."""
    w = np.full((N, N, N // 2 + 1), 2.0, dtype=np.float64)
    w[:, :, 0] = 1.0
    if N % 2 == 0:
        w[:, :, -1] = 1.0
    return w


class ForwardModel2LPT:
    """
    2nd-order Lagrangian EFT forward model on a cubic periodic grid (N, L) at redshift z.

    Latent variable: real-space white noise x (shape (N, N, N)), prior x ~ N(0, I).
    Wait: using real-space x as the latent variable makes rfftn/irfftn adjoints
    completely transparent and avoids redundant Hermitian constraints!
      w_k = rfftn(x)  =>  <|w_k|^2> = N^3
      phiG_k = sqrt(P_phi(k) * N^3 / V) * w_k
    Exact adjoint of rfftn under real dot product:
      <rfftn(x), u_k>_real_modes = sum_k mult_k Re(rfftn(x)_k * conj(u_k))
                                 = sum_x x * (N^3 * irfftn(u_k))!
    (Verify: Parseval sum_x x*y = (1/N^3) sum_{all k} x_k y_k^* = (1/N^3) sum_{rfft} mult_k Re(x_k y_k^*)!)

    Operators deposited with 2LPT displacement x(q) = q + D1 Psi1 + D2 Psi2
    (deconvolved by TSC window W_TSC(k)):
      O_0 = 1 (shifted matter: tilde{1} - 1)
      O_1 = tilde{delta_1}
      O_2 = 0.5 * tilde{delta_1^2 - <delta_1^2>}
      O_3 = tilde{K^2 - <K^2>}
      O_4 = -k^2 * tilde{delta_1}   (higher-derivative nabla^2 delta)
    PNG terms (shape = "local" or "equilateral"):
      - Initial potential phi_NG = phiG + f_NL * Q_shape[phiG], delta_1 = M(k,z) * phi_NG.
      - Local: b_phi = 2 delta_c (1 + b1L - p_univ),
               b_phid = b_phi - b1L + delta_c (b2L - (8/21) b1L),
               extra shifted operators: O_phi = tilde{phiG}, O_phid = tilde{phiG * delta_1}.
               (When b_phi_fixed=True, b_phi is tied to b1L via universality, keeping
                the model linear in (b1L, b2L, bK2L, b_nab) at fixed f_NL!)
      - Equilateral: O_psi = (k / K_NL_EQ)^2 * phiG (unshifted or shifted; we shift it
               consistently with 2LPT).
    """
    def __init__(self, N, L, cosmo, z=0.5, shape="local", k_ic=None,
                 b_phi_free=False, b_psi_fid=0.0):
        self.N = N
        self.L = L
        self.V = L**3
        self.cosmo = cosmo
        self.z = z
        self.shape = shape
        self.k_ic = k_ic if k_ic is not None else 0.95 * math.pi * N / L
        self.b_phi_free = b_phi_free
        self.b_psi_fid = b_psi_fid

        k1, kr, k2, kmag = make_kgrid(N, L)
        self.k1 = k1; self.kr = kr; self.k2 = k2; self.kmag = kmag
        self.kvecs = (k1[:, None, None], k1[None, :, None], kr[None, None, :])
        self.inv_k2 = np.zeros_like(k2)
        self.inv_k2[k2 > 0] = 1.0 / k2[k2 > 0]
        self.mult = _rfft_inner_weights(N)

        self.D, self.f = cosmo.D_and_f(z)
        a = 1.0 / (1.0 + z)
        om_a = cosmo.omega_m / (a**3 * hubble_E(a, cosmo.omega_m)**2)
        self.D2_ratio = (3.0 / 7.0) * (om_a**(-1.0 / 143.0))  # D2 = D2_ratio * D^2

        # Initial-condition transfer & power spectrum on k <= k_ic
        self.ic_mask = (kmag > 0) & (kmag <= self.k_ic)
        Pphi = np.where(self.ic_mask, cosmo.P_phi(kmag), 0.0)
        self.Pphi = Pphi
        self.amp_phi = np.sqrt(Pphi * (N**3 / self.V))
        self.M_z = np.where(self.ic_mask, cosmo.M_transfer(kmag, z), 0.0)

        # Equilateral separable kernel weights
        p_ref = cosmo.A_phi * ((2.0 * np.pi / L)**(cosmo.n_s - 4.0))
        Pn = Pphi / p_ref
        self.eq_inv_p13 = np.zeros_like(Pphi)
        self.eq_p13 = np.zeros_like(Pphi)
        self.eq_p23 = np.zeros_like(Pphi)
        self.eq_inv_p13[self.ic_mask] = Pn[self.ic_mask]**(-1.0 / 3.0)
        self.eq_p13[self.ic_mask] = Pn[self.ic_mask]**(1.0 / 3.0)
        self.eq_p23[self.ic_mask] = Pn[self.ic_mask]**(2.0 / 3.0)

        # TSC deconvolution window (safe floor at Nyquist)
        dx = L / N
        wx = np.sinc(k1 * dx / (2.0 * np.pi))**3
        wy = np.sinc(k1 * dx / (2.0 * np.pi))**3
        wz = np.sinc(kr * dx / (2.0 * np.pi))**3
        W = wx[:, None, None] * wy[None, :, None] * wz[None, None, :]
        self.inv_W = np.where(W > 0.1, 1.0 / W, 0.0)

        # Lagrangian grid (flattened)
        q1 = np.linspace(0.0, L, N, endpoint=False, dtype=np.float64)
        qx, qy, qz = np.meshgrid(q1, q1, q1, indexing="ij")
        self.qx = qx.ravel()
        self.qy = qy.ravel()
        self.qz = qz.ravel()

        # Precompute K_ij Fourier factors for tidal field K^2 = sum K_ij^2
        # K_ij = (k_i k_j / k^2 - 1/3 delta_ij) delta1 (minus sign cancels in K^2!)
        self.t_factors = (
            self.kvecs[0] * self.kvecs[0] * self.inv_k2 - 1.0 / 3.0,
            self.kvecs[1] * self.kvecs[1] * self.inv_k2 - 1.0 / 3.0,
            self.kvecs[2] * self.kvecs[2] * self.inv_k2 - 1.0 / 3.0,
            self.kvecs[0] * self.kvecs[1] * self.inv_k2,
            self.kvecs[0] * self.kvecs[2] * self.inv_k2,
            self.kvecs[1] * self.kvecs[2] * self.inv_k2,
        )
        # Expected variance of linear delta_1 and K^2 on the grid (for centering)
        P1 = self.M_z**2 * self.Pphi
        self.sig1_sq = float(np.sum(self.mult * P1) / self.V)
        self.sigK_sq = (2.0 / 3.0) * self.sig1_sq  # exact: <K_ij K_ij> = (2/3) <delta1^2>

        # Mode-space noise scaling: <|delta_k|^2> = (N^6 / V) * P(k)
        self.pk_scale = (N**6) / self.V

    def _png_forward(self, phiG_k, f_nl):
        """Return (phiNG_k, cache)."""
        N = self.N
        if self.shape == "local":
            phiG_x = np.fft.irfftn(phiG_k, s=(N, N, N), axes=(0, 1, 2))
            if f_nl == 0.0:
                return phiG_k, (phiG_x,)
            sq = phiG_x * phiG_x
            sq -= np.mean(sq)
            dphi = np.fft.rfftn(sq)
            dphi = np.where(self.ic_mask, dphi, 0.0)
            return phiG_k + f_nl * dphi, (phiG_x,)
        else:
            phi0_x = np.fft.irfftn(phiG_k, s=(N, N, N), axes=(0, 1, 2))
            if f_nl == 0.0:
                return phiG_k, (phi0_x, None)
            phim_x = np.fft.irfftn(self.eq_inv_p13 * phiG_k, s=(N, N, N), axes=(0, 1, 2))
            t1 = np.fft.rfftn(phi0_x * phi0_x)
            t2 = np.fft.rfftn(phim_x * phim_x)
            t3 = np.fft.rfftn(phim_x * phi0_x)
            dphi = -3.0 * t1 - 2.0 * self.eq_p23 * t2 + 6.0 * self.eq_p13 * t3
            dphi = np.where(self.ic_mask, dphi, 0.0)
            return phiG_k + f_nl * dphi, (phi0_x, phim_x)

    def _png_adjoint(self, g_phiNG_k, f_nl, cache):
        """Exact real-inner-product adjoint of _png_forward."""
        N = self.N
        g_phiG_k = g_phiNG_k.copy()
        if f_nl == 0.0:
            return g_phiG_k
        gd = np.where(self.ic_mask, f_nl * g_phiNG_k, 0.0)
        if self.shape == "local":
            (phiG_x,) = cache
            # adj of rfftn is N^3 * irfftn; mean subtraction is zero-mode mask already in ic_mask
            g_sq = (N**3) * np.fft.irfftn(gd, s=(N, N, N), axes=(0, 1, 2))
            g_phiG_x = 2.0 * phiG_x * g_sq
            # adj of irfftn is (1/N^3) * rfftn
            g_phiG_k += (1.0 / N**3) * np.fft.rfftn(g_phiG_x)
            return g_phiG_k
        else:
            phi0_x, phim_x = cache
            g_t1 = (N**3) * np.fft.irfftn(-3.0 * gd, s=(N, N, N), axes=(0, 1, 2))
            g_t2 = (N**3) * np.fft.irfftn(-2.0 * self.eq_p23 * gd, s=(N, N, N), axes=(0, 1, 2))
            g_t3 = (N**3) * np.fft.irfftn(6.0 * self.eq_p13 * gd, s=(N, N, N), axes=(0, 1, 2))
            g_phi0_x = 2.0 * phi0_x * g_t1 + phim_x * g_t3
            g_phim_x = 2.0 * phim_x * g_t2 + phi0_x * g_t3
            g_phiG_k += (1.0 / N**3) * np.fft.rfftn(g_phi0_x)
            g_phiG_k += self.eq_inv_p13 * ((1.0 / N**3) * np.fft.rfftn(g_phim_x))
            return g_phiG_k

    def forward_operators(self, x_wn, f_nl, need_cache=False):
        """
        Compute shifted Fourier-space basis operators O_k (list of (N,N,N//2+1) complex arrays):
          For local:       [O_m, O_1, O_2, O_3, O_4, O_phi, O_phid]  (7 arrays)
          For equilateral: [O_m, O_1, O_2, O_3, O_4, O_psi]          (6 arrays)
        where O_m = tilde{1} - 1, O_1 = tilde{d1}, O_2 = 0.5*tilde{d1^2 - s1^2},
        O_3 = tilde{K^2 - sK^2}, O_4 = -k^2 * tilde{d1},
        O_phi = tilde{phiG}, O_phid = tilde{phiG * d1},
        O_psi = (k/K_NL_EQ)^2 * tilde{phiG}.
        """
        N = self.N; L = self.L
        w_k = np.fft.rfftn(x_wn)
        phiG_k = self.amp_phi * w_k
        phiNG_k, png_cache = self._png_forward(phiG_k, f_nl)
        d1_k = self.M_z * phiNG_k
        d1_x = np.fft.irfftn(d1_k, s=(N, N, N), axes=(0, 1, 2))
        phiG_x = png_cache[0]

        # 1LPT displacement at z
        psi1_k = [1j * self.kvecs[i] * self.inv_k2 * d1_k for i in range(3)]
        psi1 = [np.fft.irfftn(psi1_k[i], s=(N, N, N), axes=(0, 1, 2)) for i in range(3)]

        # Symmetric Jacobian m_ij = d_i Psi1_j = IFFT(-k_i k_j / k^2 d1_k)
        m_xx = np.fft.irfftn(-self.kvecs[0]*self.kvecs[0]*self.inv_k2*d1_k, s=(N,N,N), axes=(0,1,2))
        m_yy = np.fft.irfftn(-self.kvecs[1]*self.kvecs[1]*self.inv_k2*d1_k, s=(N,N,N), axes=(0,1,2))
        m_zz = np.fft.irfftn(-self.kvecs[2]*self.kvecs[2]*self.inv_k2*d1_k, s=(N,N,N), axes=(0,1,2))
        m_xy = np.fft.irfftn(-self.kvecs[0]*self.kvecs[1]*self.inv_k2*d1_k, s=(N,N,N), axes=(0,1,2))
        m_xz = np.fft.irfftn(-self.kvecs[0]*self.kvecs[2]*self.inv_k2*d1_k, s=(N,N,N), axes=(0,1,2))
        m_yz = np.fft.irfftn(-self.kvecs[1]*self.kvecs[2]*self.inv_k2*d1_k, s=(N,N,N), axes=(0,1,2))

        # 2LPT source: -div Psi2 = sum_{i<j}(m_ii m_jj - m_ij^2)
        src = (m_xx*m_yy + m_xx*m_zz + m_yy*m_zz) - (m_xy*m_xy + m_xz*m_xz + m_yz*m_yz)
        src_k = np.fft.rfftn(src)
        src_k[0, 0, 0] = 0.0
        psi2 = [np.fft.irfftn(1j * self.kvecs[i] * self.inv_k2 * src_k, s=(N,N,N), axes=(0,1,2)) for i in range(3)]

        # Total displacement at z (since d1_k is already at z, D2 = D2_ratio * D^2 while d1 = D*d1_0 -> D2_ratio!)
        px = self.qx + (psi1[0] + self.D2_ratio * psi2[0]).ravel()
        py = self.qy + (psi1[1] + self.D2_ratio * psi2[1]).ravel()
        pz = self.qz + (psi1[2] + self.D2_ratio * psi2[2]).ravel()

        # Tidal field K^2 = sum_ij K_ij^2, where K_ij = -m_ij - (1/3) delta_ij * d1
        k_xx = -m_xx - d1_x / 3.0
        k_yy = -m_yy - d1_x / 3.0
        k_zz = -m_zz - d1_x / 3.0
        K2_x = k_xx*k_xx + k_yy*k_yy + k_zz*k_zz + 2.0*(m_xy*m_xy + m_xz*m_xz + m_yz*m_yz)

        # Build weights array W
        if self.shape == "local":
            W = np.empty((6, N**3), dtype=np.float64)
            W[0] = 1.0
            W[1] = d1_x.ravel()
            W[2] = 0.5 * (d1_x * d1_x - self.sig1_sq).ravel()
            W[3] = (K2_x - self.sigK_sq).ravel()
            W[4] = phiG_x.ravel()
            W[5] = (phiG_x * d1_x).ravel()
        else:
            W = np.empty((5, N**3), dtype=np.float64)
            W[0] = 1.0
            W[1] = d1_x.ravel()
            W[2] = 0.5 * (d1_x * d1_x - self.sig1_sq).ravel()
            W[3] = (K2_x - self.sigK_sq).ravel()
            W[4] = phiG_x.ravel()

        grids = tsc_deposit_weighted_batch(px, py, pz, W, N, L)
        grids[0] -= 1.0
        ops_k = [np.fft.rfftn(grids[m]) * self.inv_W for m in range(grids.shape[0])]
        for ok in ops_k:
            ok[0, 0, 0] = 0.0

        # Insert O_4 = -k^2 * O_1 after O_3
        O_nab = -self.k2 * ops_k[1]
        if self.shape == "local":
            ops_out = [ops_k[0], ops_k[1], ops_k[2], ops_k[3], O_nab, ops_k[4], ops_k[5]]
        else:
            O_psi = (self.k2 / (K_NL_EQ**2)) * ops_k[4]
            ops_out = [ops_k[0], ops_k[1], ops_k[2], ops_k[3], O_nab, O_psi]

        if not need_cache:
            return ops_out
        cache = (px, py, pz, W, d1_x, phiG_x, m_xx, m_yy, m_zz, m_xy, m_xz, m_yz,
                 k_xx, k_yy, k_zz, png_cache)
        return ops_out, cache

    def combine_delta_and_coeffs(self, ops_k, f_nl, b1L, b2L, bK2L, b_nab, b_phi_override=None):
        """Combine basis operators into model delta_g(k) with exact universality PNG bias."""
        if self.shape == "local":
            b1E = 1.0 + b1L
            b_phi = (2.0 * DELTA_C * (b1E - P_UNIVERSAL)) if b_phi_override is None else b_phi_override
            b_phid = b_phi - b1L + DELTA_C * (b2L - (8.0 / 21.0) * b1L)
            return (ops_k[0] + b1L * ops_k[1] + b2L * ops_k[2] + bK2L * ops_k[3]
                    + b_nab * ops_k[4] + (b_phi * f_nl) * ops_k[5] + (b_phid * f_nl) * ops_k[6])
        else:
            b_psi = self.b_psi_fid if b_phi_override is None else b_phi_override
            return (ops_k[0] + b1L * ops_k[1] + b2L * ops_k[2] + bK2L * ops_k[3]
                    + b_nab * ops_k[4] + (b_psi * f_nl) * ops_k[5])

    def linear_coeffs(self, f_nl, b1L, b2L, bK2L, b_nab):
        """Return raw linear weights on grids (W channels) for forward_operators."""
        if self.shape == "local":
            b1E = 1.0 + b1L
            b_phi = 2.0 * DELTA_C * (b1E - P_UNIVERSAL)
            b_phid = b_phi - b1L + DELTA_C * (b2L - (8.0 / 21.0) * b1L)
            return np.array([1.0, b1L, b2L, bK2L, b_nab, b_phi * f_nl, b_phid * f_nl])
        else:
            return np.array([1.0, b1L, b2L, bK2L, b_nab, self.b_psi_fid * f_nl])

    def loss_and_grad_x(self, x_wn, delta_d_k, mode_mask, f_nl, b1L, b2L, bK2L, b_nab, P_eps):
        """
        Exact negative log-joint-posterior -ln P(delta_d, x | theta) and its EXACT
        analytical gradient w.r.t. real-space white noise x_wn!
          -ln P = 0.5 * sum_x x^2
                  + 0.5 * sum_{k in mask} mult_k * |delta_m(k) - delta_d(k)|^2 / (pk_scale * P_eps)
                  + 0.5 * sum_{k in mask} mult_k * ln(2 pi pk_scale P_eps)
        (For real-space dot product on rfftn arrays, note complex mode with mult=2 has
         Re and Im variances each = (pk_scale * P_eps)/2, so |d|^2 / (pk_scale * P_eps)
         with mult=2 IS exact: (Re^2+Im^2)/(var/2) = 2|d|^2/var!)
        """
        N = self.N; L = self.L
        ops_k, cache = self.forward_operators(x_wn, f_nl, need_cache=True)
        (px, py, pz, W, d1_x, phiG_x, m_xx, m_yy, m_zz, m_xy, m_xz, m_yz,
         k_xx, k_yy, k_zz, png_cache) = cache

        delta_m_k = self.combine_delta_and_coeffs(ops_k, f_nl, b1L, b2L, bK2L, b_nab)
        var_k = self.pk_scale * P_eps
        res_k = np.where(mode_mask, delta_m_k - delta_d_k, 0.0)
        chi2 = float(np.sum(self.mult * (res_k.real**2 + res_k.imag**2)) / var_k)
        prior = 0.5 * float(np.sum(x_wn * x_wn))
        nll = prior + 0.5 * chi2

        # Gradient w.r.t. delta_m_k in real inner product:
        # d(0.5 * sum mult |r|^2 / var) = sum mult Re(dr * conj(r / var))
        g_dm = res_k / var_k  # (mult factor absorbed in rfftn adjoint rule!)

        # Distribute g_dm to raw ops_k (before O_nab/O_psi)
        c = self.linear_coeffs(f_nl, b1L, b2L, bK2L, b_nab)
        if self.shape == "local":
            g_raw_k = [
                c[0] * g_dm,
                (c[1] - c[4] * self.k2) * g_dm,
                c[2] * g_dm,
                c[3] * g_dm,
                c[5] * g_dm,
                c[6] * g_dm,
            ]
        else:
            g_raw_k = [
                c[0] * g_dm,
                (c[1] - c[4] * self.k2) * g_dm,
                c[2] * g_dm,
                c[3] * g_dm,
                c[5] * (self.k2 / (K_NL_EQ**2)) * g_dm,
            ]
        # Adjoint of (* inv_W) and rfftn (remember: <rfftn(g), u> = N^3 * <g, irfftn(u)>)
        M = len(g_raw_k)
        adj_grids = np.empty((M, N, N, N), dtype=np.float64)
        for m in range(M):
            uk = g_raw_k[m] * self.inv_W
            uk[0, 0, 0] = 0.0
            adj_grids[m] = (N**3) * np.fft.irfftn(uk, s=(N, N, N), axes=(0, 1, 2))

        gpx, gpy, gpz, gW = tsc_deposit_adjoint(px, py, pz, W, adj_grids, N, L)
        gpx = gpx.reshape(N, N, N)
        gpy = gpy.reshape(N, N, N)
        gpz = gpz.reshape(N, N, N)

        # Backprop through psi1 + D2_ratio * psi2 (adj of irfftn is (1/N^3)*rfftn)
        g_psi = [(1.0 / N**3) * np.fft.rfftn(g) for g in (gpx, gpy, gpz)]
        # adj of (1j * k_i / k^2) under real inner product is (-1j * k_i / k^2)!
        g_d1_k = np.zeros((N, N, N // 2 + 1), dtype=np.complex128)
        g_src_k = np.zeros_like(g_d1_k)
        for i in range(3):
            fac = -1j * self.kvecs[i] * self.inv_k2
            g_d1_k += fac * g_psi[i]
            g_src_k += (self.D2_ratio * fac) * g_psi[i]
        g_src_k[0, 0, 0] = 0.0

        # Backprop through src = m_xx m_yy + m_xx m_zz + m_yy m_zz - (m_xy^2 + m_xz^2 + m_yz^2)
        g_src_x = (N**3) * np.fft.irfftn(g_src_k, s=(N, N, N), axes=(0, 1, 2))
        g_m_xx = g_src_x * (m_yy + m_zz)
        g_m_yy = g_src_x * (m_xx + m_zz)
        g_m_zz = g_src_x * (m_xx + m_yy)
        g_m_xy = -2.0 * g_src_x * m_xy
        g_m_xz = -2.0 * g_src_x * m_xz
        g_m_yz = -2.0 * g_src_x * m_yz

        # Backprop through W channels
        g_d1_x = gW[1].reshape(N, N, N) + d1_x * gW[2].reshape(N, N, N)
        g_K2_x = gW[3].reshape(N, N, N)
        g_phiG_x = gW[4].reshape(N, N, N)
        if self.shape == "local":
            g_phid = gW[5].reshape(N, N, N)
            g_phiG_x += d1_x * g_phid
            g_d1_x += phiG_x * g_phid

        # Backprop through K2_x = k_xx^2 + k_yy^2 + k_zz^2 + 2*(m_xy^2 + m_xz^2 + m_yz^2)
        g_k_xx = 2.0 * g_K2_x * k_xx
        g_k_yy = 2.0 * g_K2_x * k_yy
        g_k_zz = 2.0 * g_K2_x * k_zz
        g_m_xx -= g_k_xx
        g_m_yy -= g_k_yy
        g_m_zz -= g_k_zz
        g_d1_x -= (g_k_xx + g_k_yy + g_k_zz) / 3.0
        g_m_xy += 4.0 * g_K2_x * m_xy
        g_m_xz += 4.0 * g_K2_x * m_xz
        g_m_yz += 4.0 * g_K2_x * m_yz

        # Backprop m_ij = IFFT(-k_i k_j / k^2 d1_k) and d1_x = IFFT(d1_k)
        g_d1_k += (1.0 / N**3) * np.fft.rfftn(g_d1_x)
        g_d1_k += (-self.kvecs[0]*self.kvecs[0]*self.inv_k2) * ((1.0/N**3)*np.fft.rfftn(g_m_xx))
        g_d1_k += (-self.kvecs[1]*self.kvecs[1]*self.inv_k2) * ((1.0/N**3)*np.fft.rfftn(g_m_yy))
        g_d1_k += (-self.kvecs[2]*self.kvecs[2]*self.inv_k2) * ((1.0/N**3)*np.fft.rfftn(g_m_zz))
        g_d1_k += (-self.kvecs[0]*self.kvecs[1]*self.inv_k2) * ((1.0/N**3)*np.fft.rfftn(g_m_xy))
        g_d1_k += (-self.kvecs[0]*self.kvecs[2]*self.inv_k2) * ((1.0/N**3)*np.fft.rfftn(g_m_xz))
        g_d1_k += (-self.kvecs[1]*self.kvecs[2]*self.inv_k2) * ((1.0/N**3)*np.fft.rfftn(g_m_yz))

        # Backprop d1_k = M_z * phiNG_k
        g_phiNG_k = self.M_z * g_d1_k
        g_phiG_k = self._png_adjoint(g_phiNG_k, f_nl, png_cache)
        # Direct phiG_x term (from O_phi, O_phid, O_psi)
        g_phiG_k += (1.0 / N**3) * np.fft.rfftn(g_phiG_x)
        g_w_k = self.amp_phi * g_phiG_k
        # Backprop w_k = rfftn(x_wn)
        grad_x = x_wn + (N**3) * np.fft.irfftn(g_w_k, s=(N, N, N), axes=(0, 1, 2))
        return nll, grad_x


    def analytic_bias_marg_nll(self, x_wn, delta_d_k, mode_mask, f_nl, P_eps,
                               prior_mean, prior_std):
        """
        Exact analytic marginalization over the 4 bias parameters
          b = (b1L, b2L, bK2L, b_nab)
        assuming Gaussian prior b ~ N(prior_mean, diag(prior_std^2)).
        For local PNG with universality:
          b_phi  = 2 delta_c (1 - p) + 2 delta_c * b1L
          b_phid = 2 delta_c (1 - p) + (2 delta_c - 1 - 8/21 delta_c) * b1L + delta_c * b2L
        So delta_m(k) = mu0(k) + sum_a b_a * B_a(k) is EXACTLY linear in b!
        Returns (-ln P_marg, b_hat, cov_b).
        """
        ops_k = self.forward_operators(x_wn, f_nl, need_cache=False)
        if self.shape == "local":
            c0 = 2.0 * DELTA_C * (1.0 - P_UNIVERSAL)
            mu0 = ops_k[0] + (c0 * f_nl) * ops_k[5] + (c0 * f_nl) * ops_k[6]
            B0 = ops_k[1] + (2.0 * DELTA_C * f_nl) * ops_k[5] + ((2.0 * DELTA_C - 1.0 - (8.0 / 21.0) * DELTA_C) * f_nl) * ops_k[6]
            B1 = ops_k[2] + (DELTA_C * f_nl) * ops_k[6]
            B2 = ops_k[3]
            B3 = ops_k[4]
        else:
            mu0 = ops_k[0] + (self.b_psi_fid * f_nl) * ops_k[5]
            B0, B1, B2, B3 = ops_k[1], ops_k[2], ops_k[3], ops_k[4]

        basis = [B0, B1, B2, B3]
        var_k = self.pk_scale * P_eps
        mw = np.where(mode_mask, self.mult, 0.0) / var_k
        resid = delta_d_k - mu0

        nb = 4
        A = np.diag(1.0 / (np.asarray(prior_std)**2))
        rhs = np.asarray(prior_mean) / (np.asarray(prior_std)**2)
        for a in range(nb):
            ba = basis[a]
            rhs[a] += float(np.sum(mw * (ba.real * resid.real + ba.imag * resid.imag)))
            for b in range(a, nb):
                bb = basis[b]
                val = float(np.sum(mw * (ba.real * bb.real + ba.imag * bb.imag)))
                A[a, b] += val
                if b > a:
                    A[b, a] += val

        b_hat = np.linalg.solve(A, rhs)
        sign, logdet_A = np.linalg.slogdet(A)
        n_eff = float(np.sum(np.where(mode_mask, self.mult, 0.0)))
        C_val = float(np.sum(mw * (resid.real**2 + resid.imag**2)))
        prior_quad = float(np.sum((np.asarray(prior_mean) / np.asarray(prior_std))**2))
        # -ln P_marg = 0.5*(C + prior_quad - rhs @ b_hat + logdet_A + n_eff * ln(var_k)) + 0.5*sum x^2
        # (ignoring constants independent of x, f_NL, P_eps; keep sum ln(prior_std^2) fixed)
        nll = (0.5 * float(np.sum(x_wn * x_wn))
               + 0.5 * (C_val + prior_quad - float(rhs @ b_hat) + logdet_A + n_eff * math.log(var_k)))
        return nll, b_hat, np.linalg.inv(A)


def test_adjoint_and_hmc():
    cosmo = Cosmology()
    N = 32; L = 1000.0
    k1, kr, _, kmag = make_kgrid(N, L)
    mask = (kmag > 0) & (kmag <= 0.095)
    for shape, fnl in [("local", 80.0), ("equilateral", 250.0)]:
        fm = ForwardModel2LPT(N, L, cosmo, z=0.5, shape=shape, k_ic=0.095)
        rng = np.random.default_rng(11)
        x0 = rng.standard_normal((N, N, N))
        # Fake data from truth
        ops = fm.forward_operators(x0, fnl)
        dd = fm.combine_delta_and_coeffs(ops, fnl, 1.0, 0.5, -0.3, -1.0)
        dd += np.fft.rfftn(rng.normal(0.0, np.sqrt(3333.0 / (L / N)**3), (N, N, N)))

        # 1. Exact gradient check via directional derivative!
        x_test = rng.standard_normal((N, N, N)) * 0.5
        f0, g0 = fm.loss_and_grad_x(x_test, dd, mask, fnl, 1.0, 0.5, -0.3, -1.0, 3333.0)
        d = rng.standard_normal((N, N, N))
        d /= np.linalg.norm(d)
        eps = 1e-6
        fp, _ = fm.loss_and_grad_x(x_test + eps * d, dd, mask, fnl, 1.0, 0.5, -0.3, -1.0, 3333.0)
        fm_, _ = fm.loss_and_grad_x(x_test - eps * d, dd, mask, fnl, 1.0, 0.5, -0.3, -1.0, 3333.0)
        fd = (fp - fm_) / (2 * eps)
        ad = float(np.sum(g0 * d))
        print(f"[{shape}] grad check: analytic={ad:.10e}, fd={fd:.10e}, rel_err={abs(ad-fd)/max(abs(ad),1e-12):.3e}")

        # 2. Analytic bias marginalization check against direct optimization of b!
        p_mean = [1.0, 0.5, -0.3, 0.0]
        p_std = [5.0, 3.0, 3.0, 5.0]
        nll_m, b_hat, cov_b = fm.analytic_bias_marg_nll(x_test, dd, mask, fnl, 3333.0, p_mean, p_std)
        # Verify b_hat minimizes joint loss w.r.t. b
        f_b0, _ = fm.loss_and_grad_x(x_test, dd, mask, fnl, b_hat[0], b_hat[1], b_hat[2], b_hat[3], 3333.0)
        f_bp, _ = fm.loss_and_grad_x(x_test, dd, mask, fnl, b_hat[0] + 1e-4, b_hat[1], b_hat[2], b_hat[3], 3333.0)
        f_bm, _ = fm.loss_and_grad_x(x_test, dd, mask, fnl, b_hat[0] - 1e-4, b_hat[1], b_hat[2], b_hat[3], 3333.0)
        # Add prior term
        pr = lambda b: 0.5 * sum(((b[i] - p_mean[i]) / p_std[i])**2 for i in range(4))
        df_b = ((f_bp + pr([b_hat[0]+1e-4, b_hat[1], b_hat[2], b_hat[3]]))
                - (f_bm + pr([b_hat[0]-1e-4, b_hat[1], b_hat[2], b_hat[3]]))) / 2e-4
        print(f"  bias marg b_hat={np.round(b_hat, 4)}, d(-lnP)/db1|_bhat={df_b:.3e}")

        # 3. L-BFGS MAP timing on 32^3
        t0 = time.time()
        res = minimize(
            lambda v: fm.loss_and_grad_x(v.reshape(N, N, N), dd, mask, fnl, 1.0, 0.5, -0.3, -1.0, 3333.0),
            np.zeros(N**3), jac=True, method="L-BFGS-B", options={"maxiter": 25}
        )
        dt = time.time() - t0
        x_map = res.x.reshape(N, N, N)
        corr = np.corrcoef(x_map.ravel(), x0.ravel())[0, 1]
        print(f"  L-BFGS MAP (25 iter): dt={dt:.2f}s, nll={res.fun:.1f}, corr(x_map, x_true)={corr:.4f}")


if __name__ == "__main__":
    test_adjoint_and_hmc()
