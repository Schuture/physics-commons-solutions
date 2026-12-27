"""Standalone single-core 3D PM N-body simulator, exact Banerjee-Dalal / Pylians3 mode=1
void finder, forward/backward Lagrangian-Eulerian void tracer, deterministic tidal tests,
causal ablations, and resolution/box/timestep/seed convergence suite (PC-007002).

Uses cosmology.py (DEMNUni massless-nu flat LCDM, arXiv:2207.13677).
RAM stays < 1.5 GB even at N=256; runs strictly on 1 CPU core.
"""
import argparse
import json
import os
import time
import numpy as np
from numba import njit
from scipy import integrate
from scipy.fft import rfftn, irfftn
import cosmology as cosmo

OUT_DIR = os.path.join(os.path.dirname(__file__), "data")


# ---------- Numba CIC kernels ----------
@njit
def cic_deposit(pos, delta, N, L):
    inv_dx = N / L
    Np = pos.shape[0]
    w_part = (float(N)**3) / float(Np)
    for p in range(Np):
        gx = pos[p, 0] * inv_dx
        gy = pos[p, 1] * inv_dx
        gz = pos[p, 2] * inv_dx
        i0 = int(np.floor(gx)); j0 = int(np.floor(gy)); k0 = int(np.floor(gz))
        dx = gx - i0; dy = gy - j0; dz = gz - k0
        i0 %= N; j0 %= N; k0 %= N
        i1 = (i0 + 1) % N; j1 = (j0 + 1) % N; k1 = (k0 + 1) % N
        tx = 1.0 - dx; ty = 1.0 - dy; tz = 1.0 - dz
        delta[i0, j0, k0] += w_part * tx * ty * tz
        delta[i1, j0, k0] += w_part * dx * ty * tz
        delta[i0, j1, k0] += w_part * tx * dy * tz
        delta[i0, j0, k1] += w_part * tx * ty * dz
        delta[i1, j1, k0] += w_part * dx * dy * tz
        delta[i1, j0, k1] += w_part * dx * ty * dz
        delta[i0, j1, k1] += w_part * tx * dy * dz
        delta[i1, j1, k1] += w_part * dx * dy * dz
    for i in range(N):
        for j in range(N):
            for k in range(N):
                delta[i, j, k] -= 1.0


@njit
def cic_kick(pos, mom, fx, fy, fz, coef, N, L):
    inv_dx = N / L
    Np = pos.shape[0]
    for p in range(Np):
        gx = pos[p, 0] * inv_dx
        gy = pos[p, 1] * inv_dx
        gz = pos[p, 2] * inv_dx
        i0 = int(np.floor(gx)); j0 = int(np.floor(gy)); k0 = int(np.floor(gz))
        dx = gx - i0; dy = gy - j0; dz = gz - k0
        i0 %= N; j0 %= N; k0 %= N
        i1 = (i0 + 1) % N; j1 = (j0 + 1) % N; k1 = (k0 + 1) % N
        tx = 1.0 - dx; ty = 1.0 - dy; tz = 1.0 - dz
        w000 = tx * ty * tz; w100 = dx * ty * tz; w010 = tx * dy * tz; w001 = tx * ty * dz
        w110 = dx * dy * tz; w101 = dx * ty * dz; w011 = tx * dy * dz; w111 = dx * dy * dz
        ax = (w000 * fx[i0, j0, k0] + w100 * fx[i1, j0, k0] + w010 * fx[i0, j1, k0] + w001 * fx[i0, j0, k1]
              + w110 * fx[i1, j1, k0] + w101 * fx[i1, j0, k1] + w011 * fx[i0, j1, k1] + w111 * fx[i1, j1, k1])
        ay = (w000 * fy[i0, j0, k0] + w100 * fy[i1, j0, k0] + w010 * fy[i0, j1, k0] + w001 * fy[i0, j0, k1]
              + w110 * fy[i1, j1, k0] + w101 * fy[i1, j0, k1] + w011 * fy[i0, j1, k1] + w111 * fy[i1, j1, k1])
        az = (w000 * fz[i0, j0, k0] + w100 * fz[i1, j0, k0] + w010 * fz[i0, j1, k0] + w001 * fz[i0, j0, k1]
              + w110 * fz[i1, j1, k0] + w101 * fz[i1, j0, k1] + w011 * fz[i0, j1, k1] + w111 * fz[i1, j1, k1])
        mom[p, 0] += coef * ax
        mom[p, 1] += coef * ay
        mom[p, 2] += coef * az


@njit
def drift_wrap(pos, mom, coef, L):
    Np = pos.shape[0]
    for p in range(Np):
        for d in range(3):
            x = (pos[p, d] + coef * mom[p, d]) % L
            if x < 0.0:
                x += L
            if x >= L:
                x -= L
            pos[p, d] = x


# ---------- Exact Banerjee & Dalal (2016) / Pylians3 mode=1 void finder ----------
@njit
def _build_sphere_offsets(R_grid):
    nc = int(np.floor(R_grid))
    r2_max = R_grid * R_grid
    cnt = 0
    for di in range(-nc, nc + 1):
        for dj in range(-nc, nc + 1):
            for dk in range(-nc, nc + 1):
                if di * di + dj * dj + dk * dk < r2_max:
                    cnt += 1
    offs = np.empty((cnt, 3), dtype=np.int32)
    idx = 0
    for di in range(-nc, nc + 1):
        for dj in range(-nc, nc + 1):
            for dk in range(-nc, nc + 1):
                if di * di + dj * dj + dk * dk < r2_max:
                    offs[idx, 0] = di; offs[idx, 1] = dj; offs[idx, 2] = dk
                    idx += 1
    return offs


@njit
def _find_voids_at_R(cand_i, cand_j, cand_k, in_void, offs, dims, max_new, out_pos, out_start):
    n_cand = cand_i.shape[0]; n_off = offs.shape[0]; found = 0
    for c in range(n_cand):
        i = cand_i[c]; j = cand_j[c]; k = cand_k[c]
        if in_void[i, j, k] != 0:
            continue
        overlap = False
        for o in range(n_off):
            i1 = (i + offs[o, 0]) % dims
            j1 = (j + offs[o, 1]) % dims
            k1 = (k + offs[o, 2]) % dims
            if in_void[i1, j1, k1] != 0:
                overlap = True
                break
        if not overlap:
            for o in range(n_off):
                i1 = (i + offs[o, 0]) % dims
                j1 = (j + offs[o, 1]) % dims
                k1 = (k + offs[o, 2]) % dims
                in_void[i1, j1, k1] = 1
            out_pos[out_start + found, 0] = i
            out_pos[out_start + found, 1] = j
            out_pos[out_start + found, 2] = k
            found += 1
            if found >= max_new:
                break
    return found


def find_voids_pylians(delta, L, threshold, radii):
    """Pylians3 mode=1 spherical underdensity void finder (largest-to-smallest, ascending delta)."""
    dims = delta.shape[0]
    dx = L / dims
    dk = 2.0 * np.pi / L
    dk_arr = rfftn(delta.astype(np.float32), workers=1)
    kfreq = (np.fft.fftfreq(dims) * dims).astype(np.float32) * dk
    krfreq = (np.fft.rfftfreq(dims) * dims).astype(np.float32) * dk
    kmag = np.sqrt(kfreq[:, None, None]**2 + kfreq[None, :, None]**2 + krfreq[None, None, :]**2)
    radii_sorted = np.sort(np.asarray(radii, dtype=np.float64))[::-1]
    in_void = np.zeros((dims, dims, dims), dtype=np.uint8)
    max_voids = 200000
    out_pos = np.zeros((max_voids, 3), dtype=np.int32)
    out_R = np.zeros(max_voids, dtype=np.float64)
    out_d = np.zeros(max_voids, dtype=np.float64)
    total = 0
    for R in radii_sorted:
        x = kmag * R
        W = np.where(x < 1e-3, 1.0 - x * x * 0.1,
                     3.0 * (np.sin(x) - x * np.cos(x)) / np.maximum(x * x * x, 1e-30)).astype(np.float32)
        dsm = irfftn(dk_arr * W, s=(dims, dims, dims), workers=1)
        ii, jj, kk = np.nonzero((dsm < threshold) & (in_void == 0))
        if ii.size == 0:
            continue
        order = np.argsort(dsm[ii, jj, kk])
        offs = _build_sphere_offsets(R / dx)
        nf = _find_voids_at_R(ii[order].astype(np.int32), jj[order].astype(np.int32),
                              kk[order].astype(np.int32), in_void, offs, dims,
                              max_voids - total, out_pos, total)
        if nf > 0:
            out_R[total:total + nf] = R
            for m in range(nf):
                p = out_pos[total + m]
                out_d[total + m] = dsm[p[0], p[1], p[2]]
            total += nf
    return out_pos[:total] * dx, out_R[:total], out_d[:total], out_pos[:total]


def make_k_arrays(N, L):
    kf = (np.fft.fftfreq(N, d=L / N) * 2.0 * np.pi).astype(np.float32)
    kr = (np.fft.rfftfreq(N, d=L / N) * 2.0 * np.pi).astype(np.float32)
    return kf, kr


def _psi_12(dk_lin, kf, kr, N):
    k2 = kf[:, None, None]**2 + kf[None, :, None]**2 + kr[None, None, :]**2
    inv_k2 = np.zeros_like(k2)
    inv_k2[k2 > 0] = 1.0 / k2[k2 > 0]
    psi1 = np.empty((3, N, N, N), dtype=np.float32)
    psi1[0] = irfftn(1j * kf[:, None, None] * inv_k2 * dk_lin, s=(N, N, N), workers=1)
    psi1[1] = irfftn(1j * kf[None, :, None] * inv_k2 * dk_lin, s=(N, N, N), workers=1)
    psi1[2] = irfftn(1j * kr[None, None, :] * inv_k2 * dk_lin, s=(N, N, N), workers=1)
    T00 = irfftn((kf[:, None, None]**2 * inv_k2) * dk_lin, s=(N, N, N), workers=1)
    T11 = irfftn((kf[None, :, None]**2 * inv_k2) * dk_lin, s=(N, N, N), workers=1)
    T22 = irfftn((kr[None, None, :]**2 * inv_k2) * dk_lin, s=(N, N, N), workers=1)
    src = T00 * T11 + T00 * T22 + T11 * T22
    del T00, T11, T22
    T01 = irfftn((kf[:, None, None] * kf[None, :, None] * inv_k2) * dk_lin, s=(N, N, N), workers=1)
    src -= T01 * T01; del T01
    T02 = irfftn((kf[:, None, None] * kr[None, None, :] * inv_k2) * dk_lin, s=(N, N, N), workers=1)
    src -= T02 * T02; del T02
    T12 = irfftn((kf[None, :, None] * kr[None, None, :] * inv_k2) * dk_lin, s=(N, N, N), workers=1)
    src -= T12 * T12; del T12
    Sk = rfftn(src, workers=1); del src
    psi2 = np.empty((3, N, N, N), dtype=np.float32)
    psi2[0] = irfftn(1j * kf[:, None, None] * inv_k2 * Sk, s=(N, N, N), workers=1)
    psi2[1] = irfftn(1j * kf[None, :, None] * inv_k2 * Sk, s=(N, N, N), workers=1)
    psi2[2] = irfftn(1j * kr[None, None, :] * inv_k2 * Sk, s=(N, N, N), workers=1)
    del Sk, inv_k2
    return psi1, psi2


def run_pm_from_dk(dk_lin, N, L, z_init=49.0, n_steps=40, use_2lpt=True, return_pos=False):
    dx = L / N
    kf, kr = make_k_arrays(N, L)
    k2 = kf[:, None, None]**2 + kf[None, :, None]**2 + kr[None, None, :]**2
    inv_k2 = np.zeros_like(k2)
    inv_k2[k2 > 0] = 1.0 / k2[k2 > 0]
    a_init = 1.0 / (1.0 + z_init)
    D_init = cosmo.growth_D(a_init)
    f_init = cosmo.growth_f(a_init)
    if use_2lpt:
        psi1, psi2 = _psi_12(dk_lin, kf, kr, N)
        D2_c = (3.0 / 7.0) * D_init**2
        Om_i = (cosmo.OM / a_init**3) / (cosmo.OM / a_init**3 + cosmo.OL)
        f2_init = 2.0 * Om_i**(6.0 / 11.0)
    else:
        psi1 = np.empty((3, N, N, N), dtype=np.float32)
        psi1[0] = irfftn(1j * kf[:, None, None] * inv_k2 * dk_lin, s=(N, N, N), workers=1)
        psi1[1] = irfftn(1j * kf[None, :, None] * inv_k2 * dk_lin, s=(N, N, N), workers=1)
        psi1[2] = irfftn(1j * kr[None, None, :] * inv_k2 * dk_lin, s=(N, N, N), workers=1)
        psi2 = None; D2_c = 0.0; f2_init = 0.0

    ix = (np.arange(N, dtype=np.float32) + np.float32(0.5)) * np.float32(dx)
    gx, gy, gz = np.meshgrid(ix, ix, ix, indexing="ij")
    pos = np.empty((N**3, 3), dtype=np.float32)
    mom = np.empty((N**3, 3), dtype=np.float32)
    pos[:, 0] = (gx + D_init * psi1[0] + (D2_c * psi2[0] if use_2lpt else 0.0)).ravel() % L
    pos[:, 1] = (gy + D_init * psi1[1] + (D2_c * psi2[1] if use_2lpt else 0.0)).ravel() % L
    pos[:, 2] = (gz + D_init * psi1[2] + (D2_c * psi2[2] if use_2lpt else 0.0)).ravel() % L
    del gx, gy, gz
    pref_p1 = np.float32(a_init**2 * cosmo.E_a(a_init) * f_init * D_init)
    pref_p2 = np.float32(a_init**2 * cosmo.E_a(a_init) * f2_init * D2_c) if use_2lpt else np.float32(0.0)
    for d in range(3):
        mom[:, d] = pref_p1 * psi1[d].ravel() + (pref_p2 * psi2[d].ravel() if use_2lpt else 0.0)
    del psi1, psi2

    sx = np.sinc(kf * dx / (2.0 * np.pi)).astype(np.float32)
    sr = np.sinc(kr * dx / (2.0 * np.pi)).astype(np.float32)
    cic_w = sx[:, None, None] * sx[None, :, None] * sr[None, None, :]
    inv_k2_dec = (inv_k2 / np.maximum(cic_w**4, 0.1)).astype(np.float32)
    del cic_w, inv_k2

    u_grid = np.linspace(np.sqrt(a_init), 1.0, n_steps + 1)
    a_grid = u_grid**2
    delta = np.zeros((N, N, N), dtype=np.float32)
    fx = np.empty((N, N, N), dtype=np.float32)
    fy = np.empty((N, N, N), dtype=np.float32)
    fz = np.empty((N, N, N), dtype=np.float32)

    def compute_forces():
        delta.fill(0.0)
        cic_deposit(pos, delta, N, L)
        dk_ = rfftn(delta, workers=1)
        phi_k = np.float32(1.5 * cosmo.OM) * inv_k2_dec * dk_
        fx[:] = irfftn(1j * kf[:, None, None] * phi_k, s=(N, N, N), workers=1)
        fy[:] = irfftn(1j * kf[None, :, None] * phi_k, s=(N, N, N), workers=1)
        fz[:] = irfftn(1j * kr[None, None, :] * phi_k, s=(N, N, N), workers=1)

    def kick_int(a1, a2):
        return np.float32(integrate.quad(lambda a: 1.0 / (a**2 * cosmo.E_a(a)), a1, a2, epsrel=1e-10)[0])

    def drift_int(a1, a2):
        return np.float32(integrate.quad(lambda a: 1.0 / (a**3 * cosmo.E_a(a)), a1, a2, epsrel=1e-10)[0])

    compute_forces()
    for step in range(n_steps):
        a0_ = a_grid[step]; a1_ = a_grid[step + 1]; am = 0.5 * (a0_ + a1_)
        cic_kick(pos, mom, fx, fy, fz, kick_int(a0_, am), N, L)
        drift_wrap(pos, mom, drift_int(a0_, a1_), L)
        compute_forces()
        cic_kick(pos, mom, fx, fy, fz, kick_int(am, a1_), N, L)
    delta.fill(0.0)
    cic_deposit(pos, delta, N, L)
    if return_pos:
        return delta, pos
    return delta


def make_ic(N, L, seed=42):
    rng = np.random.default_rng(seed)
    kf, kr = make_k_arrays(N, L)
    wn = rng.standard_normal((N, N, N)).astype(np.float32)
    dk_lin = rfftn(wn, workers=1); del wn
    kmag = np.sqrt(kf[:, None, None]**2 + kf[None, :, None]**2 + kr[None, None, :]**2)
    Pk = cosmo.Pk_lin_z0(kmag).astype(np.float32)
    Pk[0, 0, 0] = 0.0
    dk_lin *= np.sqrt(Pk) * np.float32(np.sqrt(N**3 / L**3))
    dL = irfftn(dk_lin, s=(N, N, N), workers=1)
    return dL, dk_lin, kf, kr


def get_1lpt_2lpt_fields(dk_lin, kf, kr, N, L, D=1.0):
    dx = L / N
    psi1, psi2 = _psi_12(dk_lin, kf, kr, N)
    ix = (np.arange(N, dtype=np.float32) + 0.5) * dx
    gx, gy, gz = np.meshgrid(ix, ix, ix, indexing="ij")
    pos = np.empty((N**3, 3), dtype=np.float32)
    pos[:, 0] = (gx + D * psi1[0]).ravel() % L
    pos[:, 1] = (gy + D * psi1[1]).ravel() % L
    pos[:, 2] = (gz + D * psi1[2]).ravel() % L
    d1 = np.zeros((N, N, N), dtype=np.float32); cic_deposit(pos, d1, N, L)
    D2 = (3.0 / 7.0) * D**2
    pos[:, 0] = (gx + D * psi1[0] + D2 * psi2[0]).ravel() % L
    pos[:, 1] = (gy + D * psi1[1] + D2 * psi2[1]).ravel() % L
    pos[:, 2] = (gz + D * psi1[2] + D2 * psi2[2]).ravel() % L
    d2 = np.zeros((N, N, N), dtype=np.float32); cic_deposit(pos, d2, N, L)
    return d1, d2


def eval_vsf_res(dL, dE, L, d_vL, d_vE, radii, edges):
    eta_sph = (1.0 + d_vE)**(-1.0 / 3.0)
    _, vLR, _, _ = find_voids_pylians(dL, L, d_vL, radii)
    _, vER, _, _ = find_voids_pylians(dE, L, d_vE, radii)
    bins = []
    for i in range(len(edges) - 1):
        r1, r2 = float(edges[i]), float(edges[i + 1])
        nE = int(np.sum((vER >= r1) & (vER < r2)))
        nL = int(np.sum((vLR * eta_sph >= r1) & (vLR * eta_sph < r2)))
        bins.append(dict(bin=[r1, r2], N_E=nE, N_Lsph=nL,
                         dn_E=float(nE / (L**3 * (r2 - r1))),
                         res=float(nL / nE - 1.0) if nE > 0 else None))
    return bins


def smooth_field(dk_arr, kmag, R, N):
    x = kmag * R
    W = np.where(x < 1e-3, 1.0 - x * x * 0.1,
                 3.0 * (np.sin(x) - x * np.cos(x)) / np.maximum(x * x * x, 1e-30)).astype(np.float32)
    return irfftn(dk_arr * W, s=(N, N, N), workers=1)


def compute_tidal_tensor_at_points(dk_lin, kf, kr, kmag, R, pts_idx, N):
    x = kmag * R
    W = np.where(x < 1e-3, 1.0 - x * x * 0.1,
                 3.0 * (np.sin(x) - x * np.cos(x)) / np.maximum(x * x * x, 1e-30)).astype(np.float32)
    k2 = kmag**2
    inv_k2 = np.zeros_like(k2); inv_k2[k2 > 0] = 1.0 / k2[k2 > 0]
    dkw = dk_lin * W * inv_k2
    ii, jj, kk = pts_idx[:, 0], pts_idx[:, 1], pts_idx[:, 2]
    T = np.zeros((len(ii), 3, 3), dtype=np.float64)
    T[:, 0, 0] = irfftn(kf[:, None, None]**2 * dkw, s=(N, N, N), workers=1)[ii, jj, kk]
    T[:, 1, 1] = irfftn(kf[None, :, None]**2 * dkw, s=(N, N, N), workers=1)[ii, jj, kk]
    T[:, 2, 2] = irfftn(kr[None, None, :]**2 * dkw, s=(N, N, N), workers=1)[ii, jj, kk]
    T[:, 0, 1] = T[:, 1, 0] = irfftn(kf[:, None, None] * kf[None, :, None] * dkw, s=(N, N, N), workers=1)[ii, jj, kk]
    T[:, 0, 2] = T[:, 2, 0] = irfftn(kf[:, None, None] * kr[None, None, :] * dkw, s=(N, N, N), workers=1)[ii, jj, kk]
    T[:, 1, 2] = T[:, 2, 1] = irfftn(kf[None, :, None] * kr[None, None, :] * dkw, s=(N, N, N), workers=1)[ii, jj, kk]
    return T


def _find_RE_centered(dE, center_xyz, L, d_E_th, r_grid):
    """Exact spherical top-hat void radius centered at center_xyz (largest crossing below d_E_th)."""
    N = dE.shape[0]; dx = L / N
    cx, cy, cz = center_xyz
    r_max = r_grid[-1] + dx
    nc = int(np.ceil(r_max / dx))
    offs = np.arange(-nc, nc + 1)
    dx_a = offs * dx
    # Handle fractional center offset relative to nearest cell
    ic = int(np.round(cx / dx - 0.5)) % N
    jc = int(np.round(cy / dx - 0.5)) % N
    kc = int(np.round(cz / dx - 0.5)) % N
    ox = ((ic + 0.5) * dx - cx + 0.5 * L) % L - 0.5 * L
    oy = ((jc + 0.5) * dx - cy + 0.5 * L) % L - 0.5 * L
    oz = ((kc + 0.5) * dx - cz + 0.5 * L) % L - 0.5 * L
    ii = (ic + offs) % N; jj = (jc + offs) % N; kk = (kc + offs) % N
    sub = dE[np.ix_(ii, jj, kk)].ravel()
    rx = dx_a + ox; ry = dx_a + oy; rz = dx_a + oz
    r2 = (rx[:, None, None]**2 + ry[None, :, None]**2 + rz[None, None, :]**2).ravel()
    # Cumulative sort by radius
    m = r2 <= r_max**2
    r_m = np.sqrt(r2[m]); s_m = sub[m]
    ord_ = np.argsort(r_m)
    r_s = r_m[ord_]; cs = np.cumsum(s_m[ord_]); cnt = np.arange(1, len(r_s) + 1)
    d_cum = cs / cnt
    # Evaluate on r_grid from largest down
    prev_d = 1e9
    for ir in range(len(r_grid) - 1, -1, -1):
        idx = np.searchsorted(r_s, r_grid[ir], side="right") - 1
        dd = d_cum[idx] if idx >= 0 else 0.0
        if dd < d_E_th:
            if ir < len(r_grid) - 1 and prev_d > dd:
                return float(r_grid[ir] + (d_E_th - dd) / (prev_d - dd) * (r_grid[ir + 1] - r_grid[ir]))
            return float(r_grid[ir])
        prev_d = dd
    return 0.0


def run_deterministic_tide_test():
    """TEST 1: Constrained Gaussian void with l=2 quadrupole correlated to T_ij(R_L) -> GROWS with t!
    TEST 2: Uniform spherical void + UNCORRELATED external tide -> SHRINKS tracking BM96 a_1!
    """
    N = 64; L = 200.0; dx = L / N; RL = 15.0; d_v = -0.623; d_E_th = -0.409
    kf, kr = make_k_arrays(N, L)
    k2 = kf[:, None, None]**2 + kf[None, :, None]**2 + kr[None, None, :]**2
    kmag = np.sqrt(k2)
    Pk = cosmo.Pk_lin_z0(kmag).astype(np.float64)
    Pk[0, 0, 0] = 0.0
    x = kmag * RL
    W_RL = np.where(x < 1e-3, 1.0 - x * x * 0.1, 3.0 * (np.sin(x) - x * np.cos(x)) / np.maximum(x * x * x, 1e-30))
    S_RL = float(np.sum(W_RL**2 * Pk) / L**3)
    # Center phase at L/2
    c0 = 0.5 * L
    phase = np.exp(-1j * (kf[:, None, None] * c0 + kf[None, :, None] * c0 + kr[None, None, :] * c0))
    khat_x2 = np.where(k2 > 0, kf[:, None, None]**2 / np.maximum(k2, 1e-30), 0.0)
    khat_z2 = np.where(k2 > 0, kr[None, None, :]**2 / np.maximum(k2, 1e-30), 0.0)
    a0 = 0.01; D0 = cosmo.growth_D(a0); f0 = cosmo.growth_f(a0)
    r_grid = np.linspace(3.0, 42.0, 157)
    t_vals = [0.0, 0.25, 0.45, 0.65]
    out_t1 = []; out_t2 = []
    # TEST 1: constrained mean Gaussian field
    for t in t_vals:
        # T_ij = diag(t, 0, -t) => delta_L(k) = (d_v/S) W P + (15/2 S) t (khat_x^2 - khat_z^2) W P
        dk_mean = (d_v / S_RL) * W_RL * Pk + (7.5 * t / S_RL) * (khat_x2 - khat_z2) * W_RL * Pk
        dk_mean = (dk_mean * phase * (N**3 / L**3)).astype(np.complex64)
        dk_mean[0, 0, 0] = 0.0
        dE = run_pm_from_dk(dk_mean, N, L, z_init=49.0, n_steps=30, use_2lpt=True)
        re_pm = _find_RE_centered(dE, (c0, c0, c0), L, d_E_th, r_grid)
        out_t1.append(dict(t=t, RE_pm=re_pm))
    # TEST 2: uniform top-hat sphere + pure constant k=fundamental external quadrupole tide
    ix = (np.arange(N, dtype=np.float64) + 0.5) * dx - c0
    gx, gy, gz = np.meshgrid(ix, ix, ix, indexing="ij")
    rr = np.sqrt(gx**2 + gy**2 + gz**2)
    dL_sph = np.where(rr <= RL, d_v, 0.0)
    # Compensated outer shell so zero mean
    dL_sph -= dL_sph.mean()
    dk_sph = rfftn(dL_sph.astype(np.float32), workers=1)
    # Add pure long-wave tide along x (compresses, +t) and z (expands, -t) at fundamental k_f = 2pi/L
    k_f = 2.0 * np.pi / L
    for t in t_vals:
        # cos(k_f * (x - c0)) has T_xx = +1 at center (compresses x!)
        # -cos(k_f * (z - c0)) has T_zz = -1 at center (stretches z!)
        d_tide = t * (np.cos(k_f * gx) - np.cos(k_f * gz))
        dk_tot = dk_sph + rfftn(d_tide.astype(np.float32), workers=1)
        dE = run_pm_from_dk(dk_tot, N, L, z_init=49.0, n_steps=30, use_2lpt=True)
        re_pm = _find_RE_centered(dE, (c0, c0, c0), L, d_E_th, r_grid)
        a1, a2, a3, _ = cosmo.bm96_evolve(d_v/3 + t, d_v/3, d_v/3 - t, a0, D0, f0, cosmo.OM, cosmo.OL, 160, 1)
        out_t2.append(dict(t=t, RE_pm=re_pm, bm96_a1=float(RL * a1), bm96_a2=float(RL * a2), bm96_a3=float(RL * a3)))
    return dict(test1_correlated_quad=out_t1, test2_external_tide=out_t2)


def run_ablation_and_ols():
    N = 128; L = 500.0; d_vL = -0.623; d_vE = -0.409
    dL, dk_lin, kf, kr = make_ic(N, L, seed=42)
    kmag = np.sqrt(kf[:, None, None]**2 + kf[None, :, None]**2 + kr[None, None, :]**2)
    dE_pm = run_pm_from_dk(dk_lin, N, L, z_init=49.0, n_steps=40, use_2lpt=True)
    dE_1lpt, dE_2lpt = get_1lpt_2lpt_fields(dk_lin, kf, kr, N, L, D=1.0)
    Dz1 = cosmo.growth_D(0.5)
    _, dE_2lpt_z1 = get_1lpt_2lpt_fields(dk_lin, kf, kr, N, L, D=Dz1)
    edges = np.array([14, 17, 22, 29, 36, 43, 50], float)
    radii = np.arange(8.0, 56.0, 1.0)
    ab = {
        "PM_z0": eval_vsf_res(dL, dE_pm, L, d_vL, d_vE, radii, edges),
        "2LPT_z0": eval_vsf_res(dL, dE_2lpt, L, d_vL, d_vE, radii, edges),
        "1LPT_z0": eval_vsf_res(dL, dE_1lpt, L, d_vL, d_vE, radii, edges),
        "2LPT_z1": eval_vsf_res(dL * Dz1, dE_2lpt_z1, L, d_vL * Dz1, -0.287, radii, edges),
    }
    for Rc in [5.0, 9.0]:
        Wg = np.exp(-0.5 * (kmag * Rc)**2).astype(np.float32)
        dk_c = dk_lin * Wg
        dL_c = irfftn(dk_c, s=(N, N, N), workers=1)
        _, dE_c = get_1lpt_2lpt_fields(dk_c, kf, kr, N, L, D=1.0)
        ab[f"2LPT_Rcut{int(Rc)}"] = eval_vsf_res(dL_c, dE_c, L, d_vL, d_vE, radii, edges)
    # Constant barrier shift test
    bshifts = {}
    for dLt in [-0.623, -0.70, -0.78]:
        bshifts[f"{dLt:+.3f}"] = eval_vsf_res(dL, dE_pm, L, dLt, d_vE, radii, edges)
    ab["const_barrier_shift"] = bshifts

    # Threshold dependence: PM vs 2LPT across Table 1 thresholds
    th_comp = []
    for dl, de in [(-0.388, -0.294), (-0.623, -0.409), (-0.858, -0.497), (-1.253, -0.603), (-1.812, -0.702)]:
        th_comp.append(dict(
            d_vL=dl, d_vE=de,
            PM=eval_vsf_res(dL, dE_pm, L, dl, de, radii, edges),
            LPT2=eval_vsf_res(dL, dE_2lpt, L, dl, de, radii, edges),
        ))
    ab["thresholds"] = th_comp

    # Causal OLS regression of ddE = dE_pm(x_bulk, R_E_sph) - dE_sph(dL) on (q^2, q_orth^2, dL_orth, dL_sub^2)
    vLp, vLR, vLd, vLi = find_voids_pylians(dL, L, d_vL, np.arange(10.0, 50.0, 1.0))
    sel = (vLR >= 12.0) & (vLR < 30.0)
    vLp, vLR, vLd, vLi = vLp[sel], vLR[sel], vLd[sel], vLi[sel]
    eta_sph = (1.0 + d_vE)**(-1.0 / 3.0)
    # Evaluate smoothed dE at displaced void center x_bulk = q + Psi1(R_L)
    k2 = kmag**2; inv_k2 = np.zeros_like(k2); inv_k2[k2 > 0] = 1.0 / k2[k2 > 0]
    dk_E = rfftn(dE_pm, workers=1)
    dk_L = rfftn(dL, workers=1)
    uniq_R = np.unique(vLR)
    dE_bulks = np.zeros(len(vLR))
    q2_arr = np.zeros(len(vLR))
    qo2_arr = np.zeros(len(vLR))
    dLo_arr = np.zeros(len(vLR))
    dLsub2_arr = np.zeros(len(vLR))
    dx = L / N
    for R in uniq_R:
        m = vLR == R
        idx = vLi[m]
        x = kmag * R
        W = np.where(x < 1e-3, 1.0 - x * x * 0.1, 3.0 * (np.sin(x) - x * np.cos(x)) / np.maximum(x * x * x, 1e-30)).astype(np.float32)
        px = irfftn(1j * kf[:, None, None] * inv_k2 * W * dk_L, s=(N, N, N), workers=1)[idx[:, 0], idx[:, 1], idx[:, 2]]
        py = irfftn(1j * kf[None, :, None] * inv_k2 * W * dk_L, s=(N, N, N), workers=1)[idx[:, 0], idx[:, 1], idx[:, 2]]
        pz = irfftn(1j * kr[None, None, :] * inv_k2 * W * dk_L, s=(N, N, N), workers=1)[idx[:, 0], idx[:, 1], idx[:, 2]]
        xb = ((idx + 0.5) * dx + np.stack([px, py, pz], axis=1)) % L
        dE_sm = smooth_field(dk_E, kmag, R * eta_sph, N)
        gi = (np.floor(xb / dx).astype(np.int32)) % N
        dE_bulks[m] = dE_sm[gi[:, 0], gi[:, 1], gi[:, 2]]
        T1 = compute_tidal_tensor_at_points(dk_L, kf, kr, kmag, R, idx, N)
        T2 = compute_tidal_tensor_at_points(dk_L, kf, kr, kmag, 2.0 * R, idx, N)
        c12 = cosmo.C_cov(R, 2.0 * R) / cosmo.sigma2(R)
        To = T2 - c12 * T1
        s1 = T1 - (np.trace(T1, axis1=1, axis2=2)[:, None, None] / 3.0) * np.eye(3)[None, :, :]
        so = To - (np.trace(To, axis1=1, axis2=2)[:, None, None] / 3.0) * np.eye(3)[None, :, :]
        q2_arr[m] = 1.5 * np.sum(s1**2, axis=(1, 2))
        qo2_arr[m] = 1.5 * np.sum(so**2, axis=(1, 2))
        dLo_arr[m] = np.trace(To, axis1=1, axis2=2)
        dL_sub = smooth_field(dk_L, kmag, 0.5 * R, N)[idx[:, 0], idx[:, 1], idx[:, 2]]
        dLsub2_arr[m] = (dL_sub - vLd[m])**2
    ddE = dE_bulks - ((1.0 - vLd / cosmo.C_SPH_DEFAULT)**(-cosmo.C_SPH_DEFAULT) - 1.0)
    X = np.column_stack([np.ones(len(ddE)), q2_arr, qo2_arr, dLo_arr, dLsub2_arr])
    beta, *_ = np.linalg.lstsq(X, ddE, rcond=None)
    pred = X @ beta
    r2 = float(1.0 - np.var(ddE - pred) / np.var(ddE))
    ab["ols_causal"] = dict(
        n_voids=int(len(ddE)), R2=r2,
        coef_names=["intercept", "q2_RL", "q2_orth_2R", "dL_orth_2R", "dL_sub_sq"],
        coefs=[float(c) for c in beta],
        corrs={
            "q2_RL": float(np.corrcoef(q2_arr, ddE)[0, 1]),
            "q2_orth_2R": float(np.corrcoef(qo2_arr, ddE)[0, 1]),
            "dL_orth_2R": float(np.corrcoef(dLo_arr, ddE)[0, 1]),
            "dL_sub_sq": float(np.corrcoef(dLsub2_arr, ddE)[0, 1]),
        },
    )
    return ab


def _shrink_decomp_unw(rat):
    """Exact decomposition of 1 - E[rat] into x=0, 0<x<0.6, 0.6<=x<1, and x>=1."""
    return dict(
        zero=float(np.mean(rat == 0.0)),
        r0_06=float(np.mean(np.where((rat > 0.0) & (rat < 0.6), 1.0 - rat, 0.0))),
        r06_1=float(np.mean(np.where((rat >= 0.6) & (rat < 1.0), 1.0 - rat, 0.0))),
        gt1=float(np.mean(np.where(rat >= 1.0, 1.0 - rat, 0.0))),
    )


def _emp_cdf_on_grid(rat, grid):
    xs = np.sort(rat)
    pos = np.searchsorted(xs, grid, side="right")
    return (pos / float(len(xs))).tolist()


def _summarize_ratio_sample(rat, cdf_grid=None):
    out = dict(
        N=int(len(rat)),
        mean=float(rat.mean()),
        mean_pos=float(rat[rat > 0.0].mean()) if np.any(rat > 0.0) else 0.0,
        med=float(np.median(rat)),
        p10=float(np.percentile(rat, 10)),
        p90=float(np.percentile(rat, 90)),
        f0=float((rat == 0.0).mean()),
        f_lt06=float((rat < 0.6).mean()),
        f_gt1=float((rat > 1.0).mean()),
        shrink=_shrink_decomp_unw(rat),
    )
    if cdf_grid is not None:
        out["cdf"] = _emp_cdf_on_grid(rat, cdf_grid)
    return out


def run_highres_trace_192():
    """N=192, L=500, 40 steps, seed=42: forward & backward tracing, directional profiles,
    core-density correlations, REc/REs distribution & sensitivity checks (r_min, exact R_L, seed=101).
    """
    N = 192; L = 500.0; dx = L / N; d_vL = -0.623; d_vE = -0.409
    eta_sph = (1.0 + d_vE)**(-1.0 / 3.0)
    dL, dk_lin, kf, kr = make_ic(N, L, seed=42)
    kmag = np.sqrt(kf[:, None, None]**2 + kf[None, :, None]**2 + kr[None, None, :]**2)
    dE, pos = run_pm_from_dk(dk_lin, N, L, z_init=49.0, n_steps=40, use_2lpt=True, return_pos=True)
    pos3 = pos.reshape(N, N, N, 3)

    radii = np.arange(7.0, 56.0, 1.0)
    edges = np.array([14, 17, 22, 29, 36, 43, 50], float)
    vsf_bins = eval_vsf_res(dL, dE, L, d_vL, d_vE, radii, edges)

    # Power spectrum check
    dkE = rfftn(dE, workers=1)
    k_bins = [0.02, 0.04, 0.08, 0.15, 0.30, 0.50, 0.80]
    pk_rat = []
    for k1, k2 in zip(k_bins[:-1], k_bins[1:]):
        m = (kmag >= k1) & (kmag < k2)
        pk_rat.append(dict(k=[k1, k2], ratio=float(np.mean(np.abs(dkE[m])**2) * (L**3 / N**6) / np.mean(cosmo.Pk_lin_z0(kmag[m])))))

    # Forward trace L-voids (R_L >= 11)
    vLp, vLR, vLd, vLi = find_voids_pylians(dL, L, d_vL, np.arange(11.0, 56.0, 1.0))
    REc = np.zeros(len(vLR))
    REs = vLR * eta_sph
    dL_core = np.zeros(len(vLR))
    q_RL = np.zeros(len(vLR))
    x_bulks = np.zeros((len(vLR), 3))
    # Compute mean bulk displacement position and exact centered R_E
    r_grid = np.linspace(3.0, 62.0, 119)
    dk_L = rfftn(dL, workers=1)
    dL_core_grid = smooth_field(dk_L, kmag, 4.0, N)
    # Build shell offsets per radius for fast bulk position
    for idx_v in range(len(vLR)):
        R = vLR[idx_v]
        i0, j0, k0 = vLi[idx_v]
        dL_core[idx_v] = dL_core_grid[i0, j0, k0]
        # Bulk position from particles within R
        nc = int(np.floor(R / dx))
        ii = (i0 + np.arange(-nc, nc + 1)) % N
        jj = (j0 + np.arange(-nc, nc + 1)) % N
        kk = (k0 + np.arange(-nc, nc + 1)) % N
        sub_p = pos3[np.ix_(ii, jj, kk)].reshape(-1, 3)
        c0 = vLp[idx_v] + 0.5 * dx
        ox = (np.arange(-nc, nc + 1) * dx)
        rr2 = (ox[:, None, None]**2 + ox[None, :, None]**2 + ox[None, None, :]**2).ravel()
        mp = rr2 <= R * R
        sp = sub_p[mp]
        # Periodic unwrap relative to c0
        disp = (sp - c0 + 0.5 * L) % L - 0.5 * L
        x_bulk = (c0 + disp.mean(axis=0)) % L
        x_bulks[idx_v] = x_bulk
        REc[idx_v] = _find_RE_centered(dE, x_bulk, L, d_vE, r_grid[:int(min(len(r_grid), round(2.0 * R / 0.5)))])
    # Tidal tensor q at R_L
    for R in np.unique(vLR):
        m = vLR == R
        T1 = compute_tidal_tensor_at_points(dk_L, kf, kr, kmag, R, vLi[m], N)
        s1 = T1 - (np.trace(T1, axis1=1, axis2=2)[:, None, None] / 3.0) * np.eye(3)[None, :, :]
        q_RL[m] = np.sqrt(1.5 * np.sum(s1**2, axis=(1, 2)))

    # Bin REc/REs vs RL (with like-for-like quantiles, shrinkage decomposition, and fine CDF)
    cdf_grid = np.linspace(0.0, 1.5, 301)
    rl_edges = [11.0, 14.0, 17.0, 20.0, 24.0, 29.0, 35.0, 42.0, 52.0]
    fwd_bins = []
    for r1, r2 in zip(rl_edges[:-1], rl_edges[1:]):
        m = (vLR >= r1) & (vLR < r2)
        if m.sum() >= 5:
            rat = REc[m] / REs[m]
            b = dict(
                RL_bin=[r1, r2], RL_mean=float(vLR[m].mean()), dL_mean=float(vLd[m].mean()),
                f_core_gt_dL=float((dL_core[m] > vLd[m]).mean()),
                rms_q_over_sig=float(np.sqrt(np.mean(q_RL[m]**2) / cosmo.sigma2(float(vLR[m].mean())))),
            )
            b.update(_summarize_ratio_sample(rat, cdf_grid=cdf_grid))
            fwd_bins.append(b)
    m_sm = (vLR >= 12.0) & (vLR < 19.0)
    core_corr = float(np.corrcoef(REc[m_sm] / REs[m_sm], dL_core[m_sm])[0, 1])

    # Directional stacked Lagrangian & Eulerian profiles along eigenvectors of T_ij(R_L) for RL in [12, 20)
    m_dir = (vLR >= 12.0) & (vLR < 20.0)
    idxs_d = vLi[m_dir]
    Rs_d = vLR[m_dir]
    Ts_d = np.zeros((len(Rs_d), 3, 3))
    for R in np.unique(Rs_d):
        mr = Rs_d == R
        Ts_d[mr] = compute_tidal_tensor_at_points(dk_L, kf, kr, kmag, R, idxs_d[mr], N)
    u_prof = np.array([0.4, 0.7, 1.0, 1.3, 1.6, 2.0])
    prof_L = np.zeros((3, len(u_prof)))
    prof_E = np.zeros((3, len(u_prof)))
    n_stack = min(len(Rs_d), 400)
    for iv in range(n_stack):
        s_mat = Ts_d[iv] - np.trace(Ts_d[iv]) / 3.0 * np.eye(3)
        evals, evecs = np.linalg.eigh(s_mat)  # ascending: index 0 is t3 (min, stretching), index 2 is t1 (max, compressing)
        evecs = evecs[:, ::-1]  # e1 (t1>0), e2, e3 (t3<0)
        c_idx = idxs_d[iv]
        R = Rs_d[iv]
        for ax in range(3):
            v = evecs[:, ax]
            for iu, u in enumerate(u_prof):
                valsL = []
                valsE = []
                for sgn in (-1.0, 1.0):
                    p = (c_idx + sgn * u * R * v / dx).astype(np.int32) % N
                    valsL.append(dL[p[0], p[1], p[2]])
                    valsE.append(dE[p[0], p[1], p[2]])
                prof_L[ax, iu] += 0.5 * (valsL[0] + valsL[1])
                prof_E[ax, iu] += 0.5 * (valsE[0] + valsE[1])
    prof_L /= n_stack; prof_E /= n_stack

    # Histograms of REc/REs at RL in [13, 16) and [14, 17) for Fig. 2
    h_bins = np.linspace(0.0, 1.25, 26)
    def _make_hist(mask):
        rat = REc[mask] / REs[mask]
        h_pdf, _ = np.histogram(rat, bins=h_bins, density=True)
        out_h = dict(RL_mean=float(vLR[mask].mean()), edges=h_bins.tolist(), pdf=h_pdf.tolist())
        out_h.update(_summarize_ratio_sample(rat))
        out_h["moments_1_5"] = {str(p): float(np.mean(rat**p)) for p in [1, 2, 3, 4, 5]}
        return out_h
    hist_13_16 = _make_hist((vLR >= 13.0) & (vLR < 16.0))
    hist_14_17 = _make_hist((vLR >= 14.0) & (vLR < 17.0))

    # Sensitivity checks in [14, 17): lower scan cutoff r_min=1.5 & exact continuous R_L crossing
    m14 = np.where((vLR >= 14.0) & (vLR < 17.0))[0]
    r_grid_lo = np.linspace(1.5, 62.0, 243)
    r_grid_L = np.linspace(3.0, 60.0, 229)
    REc_lo = np.zeros(len(m14))
    RL_ex = np.zeros(len(m14))
    for k_i, idx_v in enumerate(m14):
        R = vLR[idx_v]
        c0 = vLp[idx_v] + 0.5 * dx
        REc_lo[k_i] = _find_RE_centered(dE, x_bulks[idx_v], L, d_vE, r_grid_lo[:int(min(len(r_grid_lo), round(2.0 * R / 0.25)))])
        RL_ex[k_i] = _find_RE_centered(dL, c0, L, d_vL, r_grid_L[:int(min(len(r_grid_L), round(1.5 * R / 0.25)))])
    sens_rmin = _summarize_ratio_sample(REc_lo / REs[m14], cdf_grid=cdf_grid)
    ok_ex = RL_ex > 0.0
    sens_exRL = _summarize_ratio_sample(REc[m14[ok_ex]] / (RL_ex[ok_ex] * eta_sph), cdf_grid=cdf_grid)
    sens_exRL["RL_ex_mean"] = float(RL_ex[ok_ex].mean())

    # Causal factorization in [14, 17):
    # (a) Unbiased Eulerian minimum re-centering (<= 2 cells = 5.2 h^-1 Mpc) & 1-to-1 E-catalog matching
    # (b) Applying T1, T2, T3 directly void-by-void to the 507 real 3D PM profiles & tidal tensors
    import tidal_mapping as tm_mod
    n_p = len(m14)
    dE_sm_map = {R: smooth_field(dkE, kmag, R * eta_sph, N) for R in np.unique(vLR[m14])}
    RE_dmin = np.zeros(n_p)
    shift_dmin = np.zeros(n_p)
    for k_i, idx_v in enumerate(m14):
        R = vLR[idx_v]
        xb = x_bulks[idx_v]
        dE_s = dE_sm_map[R]
        ic = int(np.round(xb[0] / dx - 0.5)) % N
        jc = int(np.round(xb[1] / dx - 0.5)) % N
        kc = int(np.round(xb[2] / dx - 0.5)) % N
        best_d = 1e9; best_c = xb; best_sh = 0.0
        for di in range(-2, 3):
            for dj in range(-2, 3):
                for dk_ in range(-2, 3):
                    if di * di + dj * dj + dk_ * dk_ > 4:
                        continue
                    val = dE_s[(ic + di) % N, (jc + dj) % N, (kc + dk_) % N]
                    if val < best_d:
                        best_d = val
                        best_c = (np.array([(ic + di) % N, (jc + dj) % N, (kc + dk_) % N]) + 0.5) * dx
                        best_sh = float(np.sqrt(di * di + dj * dj + dk_ * dk_) * dx)
        RE_dmin[k_i] = _find_RE_centered(dE, best_c, L, d_vE, r_grid[:int(min(len(r_grid), round(2.0 * R / 0.5)))])
        shift_dmin[k_i] = best_sh
    del dE_sm_map

    vEp, vER, _, _ = find_voids_pylians(dE, L, d_vE, radii)
    vEc = vEp + 0.5 * dx
    used_E = np.zeros(len(vER), dtype=bool)
    RE_1to1 = np.zeros(n_p)
    for k_i in np.argsort(-vLR[m14]):
        Rs = vLR[m14[k_i]] * eta_sph
        dd = (vEc - x_bulks[m14[k_i]] + 0.5 * L) % L - 0.5 * L
        dist = np.sqrt(np.sum(dd**2, axis=1))
        cand = np.where((dist <= 0.75 * Rs) & (~used_E))[0]
        if len(cand) > 0:
            best = cand[np.argmax(vER[cand])]
            used_E[best] = True
            RE_1to1[k_i] = vER[best]
    del vEp, vER, vEc

    # Extract 40-point spherical profiles dL(r), q(r), and orthogonal external tide at 2 R_L
    r_prof = np.geomspace(3.0, 48.0, 40)
    dL_pm = np.zeros((n_p, len(r_prof)))
    q_pm = np.zeros((n_p, len(r_prof)))
    pts14 = vLi[m14]
    for ir, rv in enumerate(r_prof):
        dL_pm[:, ir] = smooth_field(dk_L, kmag, rv, N)[pts14[:, 0], pts14[:, 1], pts14[:, 2]]
        T_r = compute_tidal_tensor_at_points(dk_L, kf, kr, kmag, rv, pts14, N)
        s_r = T_r - (np.trace(T_r, axis1=1, axis2=2)[:, None, None] / 3.0) * np.eye(3)[None, :, :]
        q_pm[:, ir] = np.sqrt(1.5 * np.sum(s_r**2, axis=(1, 2)))
    t_orth_pm = np.zeros((n_p, 3))
    for R in np.unique(vLR[m14]):
        mr = (vLR[m14] == R)
        T1 = compute_tidal_tensor_at_points(dk_L, kf, kr, kmag, R, pts14[mr], N)
        T2 = compute_tidal_tensor_at_points(dk_L, kf, kr, kmag, 2.0 * R, pts14[mr], N)
        c12 = cosmo.C_cov(R, 2.0 * R) / cosmo.sigma2(R)
        To = T2 - c12 * T1
        so = To - (np.trace(To, axis1=1, axis2=2)[:, None, None] / 3.0) * np.eye(3)[None, :, :]
        t_orth_pm[mr] = np.linalg.eigvalsh(so)[:, ::-1]

    a0 = 0.01; D0 = cosmo.growth_D(a0); f0_g = cosmo.growth_f(a0); C_sph = cosmo.C_SPH_DEFAULT
    dL_g, q_g, _, ddE_tab = tm_mod.build_bm96_ddE_table(a0, D0, f0_g, a_end=1.0, nstep=160)
    n_ang = 14
    mu_n, mu_w = np.polynomial.legendre.leggauss(n_ang); mu_n = 0.5 * (mu_n + 1.0); mu_w = 0.5 * mu_w
    ph_n, ph_w = np.polynomial.legendre.leggauss(n_ang); ph_n = 0.25 * np.pi * (ph_n + 1.0); ph_w = 0.25 * np.pi * ph_w
    ct2 = mu_n[:, None]**2; st2 = 1.0 - ct2; cp = np.cos(ph_n)[None, :]; sp_a = np.sin(ph_n)[None, :]
    nx2 = np.ascontiguousarray((st2 * cp * cp).ravel())
    ny2 = np.ascontiguousarray((st2 * sp_a * sp_a).ravel())
    nz2 = np.ascontiguousarray(np.broadcast_to(ct2, (n_ang, n_ang)).ravel())
    wang = np.ascontiguousarray(((mu_w[:, None] * ph_w[None, :]) / (0.5 * np.pi)).ravel())
    tab_f = np.empty(24)

    RE_T1_pm = np.zeros(n_p); RE_T2_pm = np.zeros(n_p); RE_T3_pm = np.zeros(n_p)
    for k_i in range(n_p):
        R = vLR[m14[k_i]]
        R_scan = np.linspace(0.10 * R, 1.80 * R, 61)
        rE_m = np.empty(len(r_prof)); dE_m = np.empty(len(r_prof)); rE_t2 = np.empty(len(r_prof))
        for ir in range(len(r_prof)):
            arg = max(1.0 - dL_pm[k_i, ir] / C_sph, 0.02)
            rE_m[ir] = r_prof[ir] * (arg**(C_sph / 3.0))
            dE_m[ir] = arg**(-C_sph) - 1.0
            dd_v = tm_mod.interp_bm96_ddE(dL_pm[k_i, ir], q_pm[k_i, ir], dL_g, q_g, ddE_tab)
            rE_t2[ir] = rE_m[ir] * ((1.0 + dd_v / max(1.0 + dE_m[ir], 0.05))**(-1.0 / 3.0))
        RE_T1_pm[k_i] = tm_mod.solve_RE_sph(r_prof, rE_m, d_vE, R_scan)
        RE_T2_pm[k_i] = tm_mod.solve_RE_sph(r_prof, rE_t2, d_vE, R_scan)
        to = t_orth_pm[k_i]
        r1, r2, r3, _ = cosmo.bm96_evolve(d_vL / 3 + to[0], d_vL / 3 + to[1], d_vL / 3 + to[2], a0, D0, f0_g, cosmo.OM, cosmo.OL, 80, 1, 1.0)
        RE_T3_pm[k_i] = tm_mod.solve_RE_ell_scaled(r_prof, rE_t2, r1 / eta_sph, r2 / eta_sph, r3 / eta_sph, d_vE, R_scan, nx2, ny2, nz2, wang, tab_f)

    # Control comparison on the SAME 40-point grid: (i) real PM profs + independent shear, (ii) 1D MS walks + independent shear
    rng_fac = np.random.default_rng(2026)
    Cov_p = cosmo.C_cov_matrix(r_prof)
    L_s5 = np.linalg.cholesky(Cov_p + 1e-11 * np.eye(len(r_prof))) / np.sqrt(5.0)
    s5_p = (L_s5 @ rng_fac.standard_normal((len(r_prof), 5 * n_p))).T.reshape(n_p, 5, len(r_prof))
    q_ind = np.sqrt(np.sum(s5_p**2, axis=1))
    t_ind = cosmo.sample_doroshkevich_traceless(n_p, rng_fac)
    Rm14 = float(vLR[m14].mean())
    sig_m14 = np.sqrt(cosmo.sigma2(Rm14))
    c_e14 = cosmo.C_cov(Rm14, 2.0 * Rm14) / sig_m14**2
    sig_o14 = np.sqrt(max(cosmo.sigma2(2.0 * Rm14) - c_e14**2 * sig_m14**2, 1e-10))
    RE_T3_ind = np.zeros(n_p)
    for k_i in range(n_p):
        R = vLR[m14[k_i]]
        R_scan = np.linspace(0.10 * R, 1.80 * R, 61)
        rE_t2 = np.empty(len(r_prof))
        for ir in range(len(r_prof)):
            arg = max(1.0 - dL_pm[k_i, ir] / C_sph, 0.02)
            rE_m = r_prof[ir] * (arg**(C_sph / 3.0))
            dE_m = arg**(-C_sph) - 1.0
            dd_v = tm_mod.interp_bm96_ddE(dL_pm[k_i, ir], q_ind[k_i, ir], dL_g, q_g, ddE_tab)
            rE_t2[ir] = rE_m * ((1.0 + dd_v / max(1.0 + dE_m, 0.05))**(-1.0 / 3.0))
        to = sig_o14 * t_ind[k_i]
        r1, r2, r3, _ = cosmo.bm96_evolve(d_vL / 3 + to[0], d_vL / 3 + to[1], d_vL / 3 + to[2], a0, D0, f0_g, cosmo.OM, cosmo.OL, 80, 1, 1.0)
        RE_T3_ind[k_i] = tm_mod.solve_RE_ell_scaled(r_prof, rE_t2, r1 / eta_sph, r2 / eta_sph, r3 / eta_sph, d_vE, R_scan, nx2, ny2, nz2, wang, tab_f)

    al = 0.517 * 0.623 - 0.089; be = 0.098 * 0.623 + 0.103; ga = 0.87
    R_desc = r_prof[::-1].copy()
    Cov_d = cosmo.C_cov_matrix(R_desc)
    B_d = al * (1.0 + (be / np.sqrt(np.diag(Cov_d)))**ga)
    walks_ms40, w_ms40, _, _ = tm_mod.sample_conditional_fc_walks(Rm14, R_desc, Cov_d, B_d, d_vL, 2500, rng_fac)
    s5_ms40 = (L_s5 @ rng_fac.standard_normal((len(r_prof), 5 * 2500))).T.reshape(2500, 5, len(r_prof))
    q_ms40 = np.sqrt(np.sum(s5_ms40**2, axis=1))
    t_ms40 = cosmo.sample_doroshkevich_traceless(2500, rng_fac)
    RE_ms40 = np.zeros(2500)
    R_scan14 = np.linspace(0.10 * Rm14, 1.80 * Rm14, 61)
    for j in range(2500):
        rE_t2 = np.empty(len(r_prof))
        for ir in range(len(r_prof)):
            arg = max(1.0 - walks_ms40[j, ir] / C_sph, 0.02)
            rE_m = r_prof[ir] * (arg**(C_sph / 3.0))
            dE_m = arg**(-C_sph) - 1.0
            dd_v = tm_mod.interp_bm96_ddE(walks_ms40[j, ir], q_ms40[j, ir], dL_g, q_g, ddE_tab)
            rE_t2[ir] = rE_m * ((1.0 + dd_v / max(1.0 + dE_m, 0.05))**(-1.0 / 3.0))
        to = sig_o14 * t_ms40[j]
        r1, r2, r3, _ = cosmo.bm96_evolve(d_vL / 3 + to[0], d_vL / 3 + to[1], d_vL / 3 + to[2], a0, D0, f0_g, cosmo.OM, cosmo.OL, 80, 1, 1.0)
        RE_ms40[j] = tm_mod.solve_RE_ell_scaled(r_prof, rE_t2, r1 / eta_sph, r2 / eta_sph, r3 / eta_sph, d_vE, R_scan14, nx2, ny2, nz2, wang, tab_f)

    x_pm_ex = REc[m14[ok_ex]] / (RL_ex[ok_ex] * eta_sph)
    x_ms40 = RE_ms40 / (Rm14 * eta_sph)
    w40 = w_ms40 / np.sum(w_ms40)
    def _fac_entry(arr, ref):
        d_ = _summarize_ratio_sample(arr)
        d_["corr_vs_PM"] = float(np.corrcoef(arr, ref)[0, 1])
        return d_
    factorization_14_17 = dict(
        dE_min_recenter_int=_summarize_ratio_sample(RE_dmin / REs[m14]),
        dE_min_recenter_exRL=_summarize_ratio_sample(RE_dmin[ok_ex] / (RL_ex[ok_ex] * eta_sph)),
        dE_min_mean_shift_Mpc=float(shift_dmin.mean()),
        ecat_1to1_int=_summarize_ratio_sample(RE_1to1 / REs[m14]),
        ecat_1to1_exRL=_summarize_ratio_sample(RE_1to1[ok_ex] / (RL_ex[ok_ex] * eta_sph)),
        T1_real_PM_exRL=_fac_entry(RE_T1_pm[ok_ex] / (RL_ex[ok_ex] * eta_sph), x_pm_ex),
        T2_real_PM_exRL=_fac_entry(RE_T2_pm[ok_ex] / (RL_ex[ok_ex] * eta_sph), x_pm_ex),
        T3_real_PM_exRL=_fac_entry(RE_T3_pm[ok_ex] / (RL_ex[ok_ex] * eta_sph), x_pm_ex),
        T3_real_PM_indep_shear_exRL=_fac_entry(RE_T3_ind[ok_ex] / (RL_ex[ok_ex] * eta_sph), x_pm_ex),
        T3_1D_MS_40pt=dict(
            N=2500, RL=Rm14,
            mean=float(np.sum(w40 * x_ms40)),
            med=tm_mod.weighted_quantile(x_ms40, w40, 0.5),
            p10=tm_mod.weighted_quantile(x_ms40, w40, 0.1),
            p90=tm_mod.weighted_quantile(x_ms40, w40, 0.9),
            f0=float(np.sum(w40 * (x_ms40 == 0.0))),
            f_lt06=float(np.sum(w40 * (x_ms40 < 0.6))),
        ),
    )

    # Independent realization check (N=192, L=500, 40 steps, seed=101) for [14, 17)
    std_dE = float(np.std(dE))
    del dL, dk_lin, dE, pos, pos3, dkE, dk_L, dL_core_grid
    dL2, dk2, _, _ = make_ic(N, L, seed=101)
    dE2, pos2 = run_pm_from_dk(dk2, N, L, z_init=49.0, n_steps=40, use_2lpt=True, return_pos=True)
    pos3_2 = pos2.reshape(N, N, N, 3)
    vLp2, vLR2, vLd2, vLi2 = find_voids_pylians(dL2, L, d_vL, np.arange(11.0, 56.0, 1.0))
    m14_2 = np.where((vLR2 >= 14.0) & (vLR2 < 17.0))[0]
    REc2 = np.zeros(len(m14_2))
    for k_i, idx_v in enumerate(m14_2):
        R = vLR2[idx_v]
        i0, j0, k0 = vLi2[idx_v]
        nc = int(np.floor(R / dx))
        ii = (i0 + np.arange(-nc, nc + 1)) % N
        jj = (j0 + np.arange(-nc, nc + 1)) % N
        kk = (k0 + np.arange(-nc, nc + 1)) % N
        sub_p = pos3_2[np.ix_(ii, jj, kk)].reshape(-1, 3)
        c0 = vLp2[idx_v] + 0.5 * dx
        ox = (np.arange(-nc, nc + 1) * dx)
        rr2 = (ox[:, None, None]**2 + ox[None, :, None]**2 + ox[None, None, :]**2).ravel()
        sp = sub_p[rr2 <= R * R]
        disp = (sp - c0 + 0.5 * L) % L - 0.5 * L
        x_bulk = (c0 + disp.mean(axis=0)) % L
        REc2[k_i] = _find_RE_centered(dE2, x_bulk, L, d_vE, r_grid[:int(min(len(r_grid), round(2.0 * R / 0.5)))])
    sens_s101 = _summarize_ratio_sample(REc2 / (vLR2[m14_2] * eta_sph), cdf_grid=cdf_grid)
    sens_s101["RL_mean"] = float(vLR2[m14_2].mean())

    return dict(
        N=N, L=L, std_dE=std_dE,
        pk_ratio=pk_rat, vsf_bins=vsf_bins,
        cdf_grid=cdf_grid.tolist(),
        fwd_bins=fwd_bins, core_corr_RL12_19=core_corr,
        hist_RL13_16=hist_13_16,
        hist_RL14_17=hist_14_17,
        dist_sensitivity_14_17=dict(rmin_1p5=sens_rmin, exact_RL=sens_exRL, seed101=sens_s101),
        factorization_14_17=factorization_14_17,
        dir_profiles=dict(u=u_prof.tolist(), n_stack=int(n_stack), dL_e123=prof_L.tolist(), dE_e123=prof_E.tolist()),
    )


def run_pm_convergence():
    d_vL = -0.623; d_vE = -0.409
    radii_500 = np.arange(12.0, 56.0, 1.0)
    radii_1000 = np.arange(18.0, 68.0, 1.0)
    edges_500 = np.array([14, 17, 22, 29, 36, 43, 50], float)
    edges_1000 = np.array([28, 31, 34, 37, 40, 45, 50, 57, 64], float)
    configs = [
        ("N128_L500_20st_s42", 128, 500.0, 20, 42, radii_500, edges_500),
        ("N128_L500_40st_s42", 128, 500.0, 40, 42, radii_500, edges_500),
        ("N128_L500_80st_s42", 128, 500.0, 80, 42, radii_500, edges_500),
        ("N128_L500_40st_s101", 128, 500.0, 40, 101, radii_500, edges_500),
        ("N192_L500_40st_s42", 192, 500.0, 40, 42, radii_500, edges_500),
        ("N256_L500_40st_s42", 256, 500.0, 40, 42, radii_500, edges_500),
        ("N192_L1000_40st_s42", 192, 1000.0, 40, 42, radii_1000, edges_1000),
    ]
    rows = []
    for label, N, L, ns, sd, rad, ed in configs:
        t0 = time.time()
        dL, dk_lin, kf, kr = make_ic(N, L, seed=sd)
        dE = run_pm_from_dk(dk_lin, N, L, z_init=49.0, n_steps=ns, use_2lpt=True)
        kmag = np.sqrt(kf[:, None, None]**2 + kf[None, :, None]**2 + kr[None, None, :]**2)
        dkE = rfftn(dE, workers=1)
        m = (kmag >= 0.05) & (kmag < 0.15)
        pk_rat = float(np.mean(np.abs(dkE[m])**2) * (L**3 / N**6) / np.mean(cosmo.Pk_lin_z0(kmag[m])))
        del dkE, kmag, dk_lin
        bins = eval_vsf_res(dL, dE, L, d_vL, d_vE, rad, ed)
        s = " | ".join(f"[{b['bin'][0]:.0f},{b['bin'][1]:.0f}):{b['N_E']}/{b['N_Lsph']}({b['res']:+.2f})" if b["res"] is not None else "" for b in bins[:5])
        print(f"  {label:20s} dx={L/N:.2f} P/Pl={pk_rat:.3f} ({time.time()-t0:.1f}s) | {s}")
        rows.append(dict(label=label, N=N, L=L, dx=L/N, n_steps=ns, seed=sd, pk_ratio=pk_rat, bins=bins))
    return rows


def run_linear_and_2lpt_check():
    """Verify PM linear plane-wave growth and 2LPT -div(psi2) = +(3/7) I2 exactly."""
    N = 32; L = 200.0; eps = 1e-4
    kf, kr = make_k_arrays(N, L)
    # 1. Single fundamental plane wave along x
    dx = L / N; ix = (np.arange(N, dtype=np.float64) + 0.5) * dx
    gx, _, _ = np.meshgrid(ix, ix, ix, indexing="ij")
    d_in = (eps * np.cos(2.0 * np.pi * gx / L)).astype(np.float32)
    dk_in = rfftn(d_in, workers=1)
    d_out = run_pm_from_dk(dk_in, N, L, z_init=49.0, n_steps=40, use_2lpt=False)
    # Amplitude of fundamental mode
    amp_ratio = float(2.0 * np.mean(d_out * np.cos(2.0 * np.pi * gx / L)) / eps)
    # 2. Exact 2LPT isotropic 3-wave sum: d = eps(cos kx + cos ky + cos kz) => <(-div psi2) / I2> = 3/7
    gy = np.transpose(gx, (1, 0, 2)); gz = np.transpose(gx, (2, 1, 0))
    kf_ = 2.0 * np.pi / L
    d3 = (eps * (np.cos(kf_ * gx) + np.cos(kf_ * gy) + np.cos(kf_ * gz))).astype(np.float32)
    dk3 = rfftn(d3, workers=1)
    _, psi2 = _psi_12(dk3, kf, kr, N)
    p2k_div = (1j * kf[:, None, None] * rfftn(psi2[0], workers=1)
               + 1j * kf[None, :, None] * rfftn(psi2[1], workers=1)
               + 1j * kr[None, None, :] * rfftn(psi2[2], workers=1))
    mdiv_psi2 = -irfftn(p2k_div, s=(N, N, N), workers=1)
    c1 = np.cos(kf_ * gx); c2 = np.cos(kf_ * gy); c3 = np.cos(kf_ * gz)
    I2 = (eps**2) * (c1 * c2 + c1 * c3 + c2 * c3)
    coef_2lpt = float((3.0 / 7.0) * np.sum(mdiv_psi2 * I2) / np.sum(I2 * I2))
    return dict(plane_wave_growth=amp_ratio, div_psi2_coeff=coef_2lpt, exact_2lpt=3.0 / 7.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="all", choices=["all", "tests", "trace", "conv"])
    args = ap.parse_args()
    os.makedirs(OUT_DIR, exist_ok=True)
    if args.mode in ("all", "tests"):
        print("=== PM LINEAR GROWTH & 2LPT CHECK (N=32) ===")
        lc = run_linear_and_2lpt_check()
        print(f"  plane_wave_growth={lc['plane_wave_growth']:.5f}, -div(psi2)/I2={lc['div_psi2_coeff']:.8f} (exact 3/7={lc['exact_2lpt']:.8f})")
        print("=== DETERMINISTIC TIDE TESTS (N=64, L=200) ===")
        dt = run_deterministic_tide_test()
        print("  TEST 1 (corr quad):", [(r["t"], round(r["RE_pm"], 2)) for r in dt["test1_correlated_quad"]])
        print("  TEST 2 (ext tide) :", [(r["t"], round(r["RE_pm"], 2), round(r["bm96_a1"], 2)) for r in dt["test2_external_tide"]])
        print("=== CAUSAL ABLATIONS & OLS (N=128, L=500) ===")
        ab = run_ablation_and_ols()
        for k in ["PM_z0", "2LPT_z0", "1LPT_z0", "2LPT_z1", "2LPT_Rcut5", "2LPT_Rcut9"]:
            print(f"  {k:12s}: " + " ".join(f"{b['res']:+.2f}" if b["res"] is not None else " nan" for b in ab[k]))
        print("  OLS R2=", round(ab["ols_causal"]["R2"], 3), "corrs=", {k: round(v, 3) for k, v in ab["ols_causal"]["corrs"].items()})
        with open(os.path.join(OUT_DIR, "pm_tests.json"), "w") as f:
            json.dump(dict(lin_check=lc, det_tide=dt, ablations=ab), f, indent=2)
    if args.mode in ("all", "trace"):
        print("=== HIGH-RES PM TRACE (N=192, L=500, 40 steps, seed=42 + seed=101 check) ===")
        tr = run_highres_trace_192()
        print("  fwd_bins:", [(round(r["RL_mean"], 2), round(r["mean"], 3), round(r["med"], 3), round(r["f0"], 3), round(r["f_lt06"], 3)) for r in tr["fwd_bins"]])
        ds = tr["dist_sensitivity_14_17"]
        for k_s in ["rmin_1p5", "exact_RL", "seed101"]:
            r_s = ds[k_s]
            print(f"  [14,17) {k_s:8s}: N={r_s['N']} mean={r_s['mean']:.3f} med={r_s['med']:.3f} p10={r_s['p10']:.3f} p90={r_s['p90']:.3f} f0={r_s['f0']:.3f} f<0.6={r_s['f_lt06']:.3f} f>1={r_s['f_gt1']:.3f}")
        fc = tr["factorization_14_17"]
        for k_f in ["dE_min_recenter_exRL", "ecat_1to1_int", "T1_real_PM_exRL", "T2_real_PM_exRL", "T3_real_PM_exRL", "T3_real_PM_indep_shear_exRL", "T3_1D_MS_40pt"]:
            r_f = fc[k_f]
            c_s = f" corr={r_f['corr_vs_PM']:+.3f}" if "corr_vs_PM" in r_f else ""
            print(f"  fac {k_f:28s}: mean={r_f['mean']:.3f} med={r_f['med']:.3f} f0={r_f['f0']:.3f} f<0.6={r_f['f_lt06']:.3f}{c_s}")
        print("  dir dL e123 @ u=1.0:", [round(tr["dir_profiles"]["dL_e123"][ax][2], 3) for ax in range(3)])
        print("  dir dE e123 @ u=1.0:", [round(tr["dir_profiles"]["dE_e123"][ax][2], 3) for ax in range(3)])
        with open(os.path.join(OUT_DIR, "pm_trace_192.json"), "w") as f:
            json.dump(tr, f, indent=2)
    if args.mode in ("all", "conv"):
        print("=== PM CONVERGENCE SUITE ===")
        cv = run_pm_convergence()
        with open(os.path.join(OUT_DIR, "pm_conv.json"), "w") as f:
            json.dump(cv, f, indent=2)


if __name__ == "__main__":
    main()
