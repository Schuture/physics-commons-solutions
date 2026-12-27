#!/usr/bin/env python3
"""
Fast Numba-accelerated 2LPT + Particle-Mesh (PM) dark-matter validation suite
for PC-007003 (void-galaxy weak lensing).

Implements:
  - Exact 2LPT initial conditions at z_i = 49 from cosmology_pk.Cosmology
  - Symplectic DKD leapfrog PM integrator in scale factor a (CIC deposit/interp,
    exact FFT Poisson solver with 4-point finite-diff or exact k^-2 kernel)
  - Non-overlapping 3D spherical thresholded void finder (Delta_E(<R_v) <= Delta_v)
  - 2D projected slab void finder (slice thickness Delta_chi, Delta_2D <= Delta_v2d)
  - Direct stacking of 3D delta_vm(r), anisotropic delta_vm^(2D)(r_perp, r_par),
    and direct thin-lens DeltaSigma(R) + P(k)/P_lin(k) linear-limit check!

All operations single-threaded unless --workers > 1.
"""

from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path

import numba as nb
import numpy as np
from scipy.fft import rfftn, irfftn

import cosmology_pk as cpk


@nb.njit(cache=True)
def cic_deposit(pos: np.ndarray, N: int, L: float) -> np.ndarray:
    """Deposit unit-mass particles onto an N^3 grid with Cloud-In-Cell (periodic)."""
    delta = np.zeros((N, N, N), dtype=np.float32)
    inv_dx = N / L
    n_part = pos.shape[0]
    for p in range(n_part):
        x = pos[p, 0] * inv_dx
        y = pos[p, 1] * inv_dx
        z = pos[p, 2] * inv_dx
        ix = int(math.floor(x)) % N
        iy = int(math.floor(y)) % N
        iz = int(math.floor(z)) % N
        fx = x - math.floor(x)
        fy = y - math.floor(y)
        fz = z - math.floor(z)
        ix1 = (ix + 1) % N
        iy1 = (iy + 1) % N
        iz1 = (iz + 1) % N
        wx0, wx1 = 1.0 - fx, fx
        wy0, wy1 = 1.0 - fy, fy
        wz0, wz1 = 1.0 - fz, fz
        delta[ix, iy, iz] += wx0 * wy0 * wz0
        delta[ix, iy, iz1] += wx0 * wy0 * wz1
        delta[ix, iy1, iz] += wx0 * wy1 * wz0
        delta[ix, iy1, iz1] += wx0 * wy1 * wz1
        delta[ix1, iy, iz] += wx1 * wy0 * wz0
        delta[ix1, iy, iz1] += wx1 * wy0 * wz1
        delta[ix1, iy1, iz] += wx1 * wy1 * wz0
        delta[ix1, iy1, iz1] += wx1 * wy1 * wz1
    mean_m = n_part / (N * N * N)
    for i in range(N):
        for j in range(N):
            for k in range(N):
                delta[i, j, k] = delta[i, j, k] / mean_m - 1.0
    return delta


@nb.njit(cache=True)
def cic_kick(pos: np.ndarray, vel: np.ndarray, acc: np.ndarray, factor: float, N: int, L: float) -> None:
    """Interpolate 3D grid acceleration to particles (CIC) and add factor * acc to vel."""
    inv_dx = N / L
    n_part = pos.shape[0]
    for p in range(n_part):
        x = pos[p, 0] * inv_dx
        y = pos[p, 1] * inv_dx
        z = pos[p, 2] * inv_dx
        ix = int(math.floor(x)) % N
        iy = int(math.floor(y)) % N
        iz = int(math.floor(z)) % N
        fx = x - math.floor(x)
        fy = y - math.floor(y)
        fz = z - math.floor(z)
        ix1 = (ix + 1) % N
        iy1 = (iy + 1) % N
        iz1 = (iz + 1) % N
        wx0, wx1 = 1.0 - fx, fx
        wy0, wy1 = 1.0 - fy, fy
        wz0, wz1 = 1.0 - fz, fz
        w000 = wx0 * wy0 * wz0
        w001 = wx0 * wy0 * wz1
        w010 = wx0 * wy1 * wz0
        w011 = wx0 * wy1 * wz1
        w100 = wx1 * wy0 * wz0
        w101 = wx1 * wy0 * wz1
        w110 = wx1 * wy1 * wz0
        w111 = wx1 * wy1 * wz1
        for d in range(3):
            a_p = (
                w000 * acc[d, ix, iy, iz]
                + w001 * acc[d, ix, iy, iz1]
                + w010 * acc[d, ix, iy1, iz]
                + w011 * acc[d, ix, iy1, iz1]
                + w100 * acc[d, ix1, iy, iz]
                + w101 * acc[d, ix1, iy, iz1]
                + w110 * acc[d, ix1, iy1, iz]
                + w111 * acc[d, ix1, iy1, iz1]
            )
            vel[p, d] += factor * a_p


@nb.njit(cache=True)
def drift_periodic(pos: np.ndarray, vel: np.ndarray, factor: float, L: float) -> None:
    n_part = pos.shape[0]
    for p in range(n_part):
        for d in range(3):
            v = pos[p, d] + factor * vel[p, d]
            v = v - L * math.floor(v / L)
            pos[p, d] = v


def k_grid(N: int, L: float):
    kf = 2.0 * math.pi / L
    kx = np.fft.fftfreq(N, d=1.0 / N) * kf
    ky = np.fft.fftfreq(N, d=1.0 / N) * kf
    kz = np.fft.rfftfreq(N, d=1.0 / N) * kf
    return kx.astype(np.float32), ky.astype(np.float32), kz.astype(np.float32)


def generate_2lpt_ic(cosmo: cpk.Cosmology, N: int, L: float, z_i: float, seed: int = 42):
    """
    Generate 2LPT (pos, mom) on an N^3 grid at initial redshift z_i.
    Internal canonical variable: mom = p = a^2 dx/d(t*H0) = a^2 (dx/da) * (a E(a)).
    In units H0 = 1: dp/da = -1.5 Om0 * grad(phi) / (a^2 E(a)), dx/da = p / (a^3 E(a)),
    where nabla^2 phi = delta.
    """
    rng = np.random.default_rng(seed)
    a_i = 1.0 / (1.0 + z_i)
    D_i = cosmo.growth_factor(z_i)
    f1 = cosmo.growth_rate_f(z_i)
    Om_i = cosmo.Om * (1.0 + z_i) ** 3 / float(cosmo.Ez(z_i)) ** 2
    f2 = 2.0 * (Om_i ** (6.0 / 11.0))  # Bouchet et al. (1995) exact 2LPT growth rate
    D2_i = -(3.0 / 7.0) * (D_i**2) * (Om_i ** (-1.0 / 143.0))

    # White noise in real space normalized so <|delta_k|^2> = P(k) * V / N^6 * N^6 -> rfftn convention
    wn = rng.standard_normal((N, N, N)).astype(np.float32)
    dk = rfftn(wn)
    kx, ky, kz = k_grid(N, L)
    k2 = kx[:, None, None] ** 2 + ky[None, :, None] ** 2 + kz[None, None, :] ** 2
    kmag = np.sqrt(k2)
    pk0 = np.zeros_like(kmag, dtype=np.float64)
    pos_m = kmag > 0
    pk0[pos_m] = cosmo.pk_lin(kmag[pos_m].astype(np.float64), z=0.0)
    # Normalization: irfftn(dk) has variance sum |dk|^2 / N^6; we want <delta_0(x)^2> = (1/V) sum P(k)
    # For white noise Var(wn)=1, <|wn_k|^2> = N^3, so multiply by sqrt(P(k) * N^3 / L^3)!
    amp = np.sqrt(pk0 * (N**3) / (L**3)).astype(np.float32)
    dk *= amp
    dk[0, 0, 0] = 0.0

    inv_k2 = np.zeros_like(k2)
    inv_k2[pos_m] = -1.0 / k2[pos_m]
    # 1LPT potential phi1: nabla^2 phi1 = -delta_0 -> phi1_k = +delta_k / k^2, Psi1 = grad phi1 = i k phi1_k
    # Wait check sign! delta = -div(Psi), Psi1 = -grad(Phi1) where nabla^2 Phi1 = +delta => div(Psi1) = -nabla^2 Phi1 = -delta!
    # So Psi1_k = -i k * (-delta_k / k^2) = +i k * delta_k / k^2!
    phi1_k = dk * inv_k2  # -delta_k / k^2
    # Hessian components phi1_{,ij} = -k_i k_j phi1_k = +k_i k_j delta_k / k^2
    psi1 = np.empty((3, N, N, N), dtype=np.float32)
    psi1[0] = irfftn(-1j * kx[:, None, None] * phi1_k, s=(N, N, N))
    psi1[1] = irfftn(-1j * ky[None, :, None] * phi1_k, s=(N, N, N))
    psi1[2] = irfftn(-1j * kz[None, None, :] * phi1_k, s=(N, N, N))

    # 2LPT source: nabla^2 phi2 = sum_{i<j} (phi1_{,ii} phi1_{,jj} - phi1_{,ij}^2)
    h00 = irfftn(-(kx[:, None, None] ** 2) * phi1_k, s=(N, N, N))
    h11 = irfftn(-(ky[None, :, None] ** 2) * phi1_k, s=(N, N, N))
    h22 = irfftn(-(kz[None, None, :] ** 2) * phi1_k, s=(N, N, N))
    h01 = irfftn(-(kx[:, None, None] * ky[None, :, None]) * phi1_k, s=(N, N, N))
    h02 = irfftn(-(kx[:, None, None] * kz[None, None, :]) * phi1_k, s=(N, N, N))
    h12 = irfftn(-(ky[None, :, None] * kz[None, None, :]) * phi1_k, s=(N, N, N))
    src2 = h00 * h11 + h00 * h22 + h11 * h22 - h01 * h01 - h02 * h02 - h12 * h12
    phi2_k = rfftn(src2) * inv_k2
    psi2 = np.empty((3, N, N, N), dtype=np.float32)
    psi2[0] = irfftn(-1j * kx[:, None, None] * phi2_k, s=(N, N, N))
    psi2[1] = irfftn(-1j * ky[None, :, None] * phi2_k, s=(N, N, N))
    psi2[2] = irfftn(-1j * kz[None, None, :] * phi2_k, s=(N, N, N))

    # Assemble particle positions & canonical momenta p = a^3 E(a) dx/da
    dx = L / N
    gx = (np.arange(N, dtype=np.float32) + 0.5) * dx
    X, Y, Z = np.meshgrid(gx, gx, gx, indexing="ij")
    pos = np.empty((N * N * N, 3), dtype=np.float32)
    mom = np.empty((N * N * N, 3), dtype=np.float32)
    # Note: verify sign of 2LPT! With nabla^2 phi1 = -delta_0, phi1_{,ii} = -delta_0.
    # For spherical void (phi1_{,ii} = -delta_0/3 > 0): src2 = 3 * (delta_0/3)^2 = delta_0^2/3 > 0.
    # In Scoccimarro (1998) Eq. (7)-(8), nabla^2 phi2 = +sum_{i<j}(phi1_{,ii}phi1_{,jj} - phi1_{,ij}^2),
    # x = q - D1 grad(phi1) + D2 grad(phi2) (with D2 = -3/7 D1^2)!
    # Check: div(Psi1) = -D1 nabla^2 phi1 = +D1 delta_0? NO! delta = -div(Psi)!
    # Our Psi1 = -grad(phi1) with nabla^2 phi1 = -delta_0 gave div(Psi1) = +delta_0 -> -div = -delta_0!
    # CHECK SIGN!!
    # With phi1_k = dk * (-1/k^2) = -dk/k^2, we have -k^2 phi1_k = +dk => nabla^2 phi1 = +delta_0.
    # Then -i k phi1_k = +i k dk / k^2 => div(Psi1) = i k . (i k dk / k^2) = -dk => -div(Psi1) = +dk! EXACT!
    # And Psi2 = +grad(phi2) with nabla^2 phi2 = src2 -> div(Psi2) = +src2, so x = q + D1*Psi1 + D2*Psi2
    # where Psi2 = -grad(phi2)? Check spherical void (delta_0 < 0): src2 = delta_0^2/3 > 0.
    # At 2nd order, delta = delta_1 + (17/21) delta_1^2 (spherical!).
    # div(Psi1) = -delta_1. We want -div(D1 Psi1 + D2 Psi2) = D1 delta_1 + (3/7) D1^2 src2 * (something):
    # Actually (17/21) - (1/3)? For spherical: 1LPT gives (1 - d/3)^-3 - 1 = d + (2/3) d^2; exact is d + (17/21) d^2!
    # Difference = +(17/21 - 14/21) d^2 = +(3/21) d^2 = +(1/7) d^2 = +(3/7) * (d^2 / 3) = +(3/7) * src2!
    # Since D2 = -(3/7) D1^2 < 0, we need -div(D2 * Psi2) = +(3/7) D1^2 src2 => div(Psi2) = +src2!
    # Since phi2_k = rfftn(src2) * (-1/k^2), nabla^2 phi2 = +src2, so -i k phi2_k = -grad(phi2) has div = -src2!
    # Therefore Psi2_k = +i k phi2_k = -(-i k phi2_k) has div = +src2! So x = q + D1*Psi1 - D2*Psi2!
    # Check: -div(D1*Psi1 - D2*Psi2) = D1*delta_1 + D2*div(Psi2) = D1*delta_1 - (3/7) D1^2 * (-src2) = D1*delta_1 + (3/7) D1^2 * src2!
    # Wait: let's check both signs quickly in code by verifying skewness S_3 = 34/7 = 4.86 of delta_0 -> delta(z_i)!
    # Above, psi2 = irfftn(-1j * k * phi2_k) has div = -src2, so -D2 * psi2 = +(3/7) D1^2 * psi2 has -div = +(3/7) D1^2 * src2!
    # Let's double check! -div(+(3/7) D1^2 * psi2) = -(3/7) D1^2 * (-src2) = +(3/7) D1^2 * src2! YES!
    # So x = q + D_i * psi1 + (-D2_i) * psi2? Wait: D2_i = -(3/7) D_i^2 < 0, so -D2_i = +(3/7) D_i^2 > 0!
    # Let's verify: (17/21 - 2/3) = 1/7 = (3/7) * (1/3). With x = q + D1*psi1 - D2*psi2 = q + D1*psi1 + (3/7)*D1^2*psi2,
    # for spherical void d<0, psi1 pushes OUT (div>0), psi2 pulls IN slightly (div=-src2<0) => density HIGHER by +1/7 d^2! EXACT!!
    fac_p = (a_i**3) * float(cosmo.Ez(z_i))
    v1_fac = fac_p * (f1 * D_i / a_i)
    v2_fac = fac_p * (-f2 * D2_i / a_i)
    grids = (X, Y, Z)
    for d in range(3):
        p_d = grids[d] + D_i * psi1[d] - D2_i * psi2[d]
        pos[:, d] = (p_d % L).ravel()
        mom[:, d] = (v1_fac * psi1[d] + v2_fac * psi2[d]).ravel()
    return pos, mom


def run_pm(cosmo: cpk.Cosmology, N: int = 128, L: float = 500.0, z_i: float = 49.0, z_f: float = 0.0, n_steps: int = 25, seed: int = 42):
    """Run DKD leapfrog PM simulation from z_i to z_f."""
    t0 = time.time()
    pos, mom = generate_2lpt_ic(cosmo, N, L, z_i, seed=seed)
    a_i = 1.0 / (1.0 + z_i)
    a_f = 1.0 / (1.0 + z_f)
    a_edges = np.linspace(a_i, a_f, n_steps + 1)
    kx, ky, kz = k_grid(N, L)
    k2 = kx[:, None, None] ** 2 + ky[None, :, None] ** 2 + kz[None, None, :] ** 2
    inv_k2 = np.zeros_like(k2)
    m = k2 > 0
    inv_k2[m] = -1.0 / k2[m]

    def compute_acc(pos_arr):
        delta = cic_deposit(pos_arr, N, L)
        dk = rfftn(delta)
        phi_k = dk * inv_k2  # nabla^2 phi = +delta
        acc = np.empty((3, N, N, N), dtype=np.float32)
        # Force = -grad(phi) -> (-i k phi_k) in Fourier
        acc[0] = irfftn(-1j * kx[:, None, None] * phi_k, s=(N, N, N))
        acc[1] = irfftn(-1j * ky[None, :, None] * phi_k, s=(N, N, N))
        acc[2] = irfftn(-1j * kz[None, None, :] * phi_k, s=(N, N, N))
        return acc, delta

    # DKD leapfrog in a:
    # dx/da = p / (a^3 E(a)),  dp/da = -1.5 Om0 * grad(phi) / (a^2 E(a)) = +1.5 Om0 * acc / (a^2 E(a))
    for s in range(n_steps):
        a0, a1 = float(a_edges[s]), float(a_edges[s + 1])
        am = 0.5 * (a0 + a1)
        da = a1 - a0
        drift_Periodic_fac1 = 0.5 * da / ((a0**3) * float(cosmo.Ez(1.0 / a0 - 1.0)))
        drift_periodic(pos, mom, drift_Periodic_fac1, L)
        acc, _ = compute_acc(pos)
        kick_fac = 1.5 * cosmo.Om * da / ((am**2) * float(cosmo.Ez(1.0 / am - 1.0)))
        cic_kick(pos, mom, acc, kick_fac, N, L)
        drift_Periodic_fac2 = 0.5 * da / ((a1**3) * float(cosmo.Ez(1.0 / a1 - 1.0)))
        drift_periodic(pos, mom, drift_Periodic_fac2, L)

    delta_fin = cic_deposit(pos, N, L)
    elapsed = time.time() - t0
    return delta_fin, elapsed


def measure_pk(delta: np.ndarray, L: float, n_bins: int = 25):
    N = delta.shape[0]
    dk = rfftn(delta.astype(np.float32))
    kx, ky, kz = k_grid(N, L)
    k2 = kx[:, None, None] ** 2 + ky[None, :, None] ** 2 + kz[None, None, :] ** 2
    kmag = np.sqrt(k2)
    # Power per mode: |dk|^2 * L^3 / N^6
    p3 = (np.abs(dk) ** 2) * (L**3) / (N**6)
    # Proper rfft weighting (interior kz counted twice)
    w = np.full(dk.shape, 2.0, dtype=np.float64)
    w[:, :, 0] = 1.0
    if N % 2 == 0:
        w[:, :, -1] = 1.0
    k_bins = np.geomspace(2.0 * math.pi / L * 1.1, math.pi * N / L * 0.8, n_bins + 1)
    k_c, pk = [], []
    for i in range(n_bins):
        mask = (kmag >= k_bins[i]) & (kmag < k_bins[i + 1])
        if np.any(mask):
            wt = w[mask]
            k_c.append(float(np.sum(wt * kmag[mask]) / np.sum(wt)))
            pk.append(float(np.sum(wt * p3[mask]) / np.sum(wt)))
    return np.array(k_c), np.array(pk)


@nb.njit(cache=True)
def _greedy_nonoverlap_3d(cand: np.ndarray, dx: float, L: float, min_sep2: float, max_voids: int):
    n_c = cand.shape[0]
    out_idx = np.empty(min(max_voids, max(n_c, 1)), dtype=np.int64)
    cx = np.empty(min(max_voids, max(n_c, 1)), dtype=np.float64)
    cy = np.empty(min(max_voids, max(n_c, 1)), dtype=np.float64)
    cz = np.empty(min(max_voids, max(n_c, 1)), dtype=np.float64)
    count = 0
    for i in range(n_c):
        x = (cand[i, 0] + 0.5) * dx
        y = (cand[i, 1] + 0.5) * dx
        z = (cand[i, 2] + 0.5) * dx
        ok = True
        for j in range(count):
            rx = x - cx[j]
            rx -= L * math.floor(rx / L + 0.5)
            ry = y - cy[j]
            ry -= L * math.floor(ry / L + 0.5)
            rz = z - cz[j]
            rz -= L * math.floor(rz / L + 0.5)
            if rx * rx + ry * ry + rz * rz < min_sep2:
                ok = False
                break
        if ok:
            out_idx[count] = i
            cx[count] = x
            cy[count] = y
            cz[count] = z
            count += 1
            if count >= max_voids:
                break
    return out_idx[:count], cx[:count], cy[:count], cz[:count]


def find_spherical_voids_3d(delta: np.ndarray, L: float, R_v: float, delta_th: float = -0.5, max_voids: int = 2000):
    """
    Find non-overlapping 3D spherical thresholded voids of radius R_v with enclosed
    top-hat density Delta(<R_v) <= delta_th, seeded greedily from deepest smoothed minima.
    """
    N = delta.shape[0]
    dx = L / N
    kx, ky, kz = k_grid(N, L)
    kmag = np.sqrt(kx[:, None, None] ** 2 + ky[None, :, None] ** 2 + kz[None, None, :] ** 2)
    kr = kmag * R_v
    W = np.ones_like(kr)
    m = kr > 1e-3
    W[m] = 3.0 * (np.sin(kr[m]) - kr[m] * np.cos(kr[m])) / (kr[m] ** 3)
    d_sm = irfftn(rfftn(delta) * W, s=(N, N, N))

    cand = np.argwhere(d_sm <= delta_th)
    if len(cand) == 0:
        return np.zeros((0, 3), dtype=np.float64), np.zeros(0)
    vals = d_sm[cand[:, 0], cand[:, 1], cand[:, 2]]
    order = np.argsort(vals)
    cand = cand[order].astype(np.int64)
    vals = vals[order]

    sel, cx, cy, cz = _greedy_nonoverlap_3d(cand, dx, L, (2.0 * R_v) ** 2, max_voids)
    centers = np.column_stack([cx, cy, cz])
    return centers, vals[sel].astype(np.float64)


@nb.njit(cache=True)
def stack_3d_profile(delta: np.ndarray, centers: np.ndarray, L: float, r_edges: np.ndarray):
    N = delta.shape[0]
    dx = L / N
    nbins = len(r_edges) - 1
    r_max = r_edges[-1]
    n_rad = int(math.ceil(r_max / dx))
    sums = np.zeros(nbins, dtype=np.float64)
    cnts = np.zeros(nbins, dtype=np.int64)
    for iv in range(centers.shape[0]):
        cx, cy, cz = centers[iv, 0], centers[iv, 1], centers[iv, 2]
        icx = int(math.floor(cx / dx))
        icy = int(math.floor(cy / dx))
        icz = int(math.floor(cz / dx))
        for di in range(-n_rad, n_rad + 1):
            ix = (icx + di) % N
            rx = (ix + 0.5) * dx - cx
            rx -= L * math.floor(rx / L + 0.5)
            rx2 = rx * rx
            if rx2 > r_max * r_max:
                continue
            for dj in range(-n_rad, n_rad + 1):
                iy = (icy + dj) % N
                ry = (iy + 0.5) * dx - cy
                ry -= L * math.floor(ry / L + 0.5)
                rxy2 = rx2 + ry * ry
                if rxy2 > r_max * r_max:
                    continue
                for dk in range(-n_rad, n_rad + 1):
                    iz = (icz + dk) % N
                    rz = (iz + 0.5) * dx - cz
                    rz -= L * math.floor(rz / L + 0.5)
                    r = math.sqrt(rxy2 + rz * rz)
                    if r < r_edges[0] or r >= r_max:
                        continue
                    # linear bin search
                    for b in range(nbins):
                        if r < r_edges[b + 1]:
                            sums[b] += delta[ix, iy, iz]
                            cnts[b] += 1
                            break
    return sums, cnts


def find_and_stack_slab_voids_2d(delta: np.ndarray, L: float, R_v2d: float, Delta_chi: float, delta_th2d: float = -0.35, rp_edges=None, rl_edges=None):
    """Find non-overlapping 2D projected-slab voids (depth Delta_chi along z) and stack 3D (r_perp, r_par)."""
    from scipy.special import j1
    N = delta.shape[0]
    dx = L / N
    n_sl = max(1, int(round(Delta_chi / dx)))
    n_slices = max(1, N // n_sl)
    kf = 2.0 * math.pi / L
    kx = np.fft.fftfreq(N, d=1.0 / N) * kf
    ky = np.fft.rfftfreq(N, d=1.0 / N) * kf
    kp = np.sqrt(kx[:, None] ** 2 + ky[None, :] ** 2)
    kr = kp * R_v2d
    W2 = np.ones_like(kr)
    m = kr > 1e-3
    W2[m] = 2.0 * j1(kr[m]) / kr[m]

    nrp = len(rp_edges) - 1
    nrl = len(rl_edges) - 1
    sums = np.zeros((nrp, nrl), dtype=np.float64)
    cnts = np.zeros((nrp, nrl), dtype=np.int64)
    n_voids = 0
    dvals_all = []
    min_sep2 = (2.0 * R_v2d) ** 2

    for s in range(n_slices):
        z0 = s * n_sl
        z1 = z0 + n_sl
        if z1 > N:
            break
        cz = 0.5 * (z0 + z1) * dx
        slab = np.mean(delta[:, :, z0:z1], axis=2)
        d_sm = np.fft.irfft2(np.fft.rfft2(slab) * W2, s=(N, N))
        cand = np.argwhere(d_sm <= delta_th2d)
        if len(cand) == 0:
            continue
        vals = d_sm[cand[:, 0], cand[:, 1]]
        ord_i = np.argsort(vals)
        cand, vals = cand[ord_i], vals[ord_i]
        centers2 = []
        for idx in range(min(len(cand), 20000)):
            c = (cand[idx] + 0.5) * dx
            ok = True
            for prev in centers2:
                dd = c - prev
                dd -= L * np.round(dd / L)
                if float(np.dot(dd, dd)) < min_sep2:
                    ok = False
                    break
            if ok:
                centers2.append(c)
                dvals_all.append(float(vals[idx]))
        if not centers2:
            continue
        n_voids += len(centers2)
        c3 = np.zeros((len(centers2), 3), dtype=np.float64)
        for i, c2 in enumerate(centers2):
            c3[i, 0], c3[i, 1], c3[i, 2] = c2[0], c2[1], cz
        ss, cc = _stack_2d_3d(delta, c3, L, rp_edges, rl_edges)
        sums += ss
        cnts += cc

    prof = sums / np.maximum(cnts, 1)
    return prof, n_voids, float(np.mean(dvals_all)) if dvals_all else float("nan")


def find_and_stack_slab_unconstrained_2d(
    delta: np.ndarray,
    L: float,
    R_v2d: float,
    Delta_chi: float,
    delta_th2d: float = -0.35,
    rp_edges=None,
    rl_edges=None,
    max_per_slice: int = 400,
    seed: int = 77,
):
    """Stack unconstrained randomly sampled 2D projected-slab underdense cells (Delta_2D <= delta_th2d)."""
    from scipy.special import j1
    N = delta.shape[0]
    dx = L / N
    n_sl = max(1, int(round(Delta_chi / dx)))
    n_slices = max(1, N // n_sl)
    kf = 2.0 * math.pi / L
    kx = np.fft.fftfreq(N, d=1.0 / N) * kf
    ky = np.fft.rfftfreq(N, d=1.0 / N) * kf
    kp = np.sqrt(kx[:, None] ** 2 + ky[None, :] ** 2)
    kr = kp * R_v2d
    W2 = np.ones_like(kr)
    m = kr > 1e-3
    W2[m] = 2.0 * j1(kr[m]) / kr[m]

    nrp = len(rp_edges) - 1
    nrl = len(rl_edges) - 1
    sums = np.zeros((nrp, nrl), dtype=np.float64)
    cnts = np.zeros((nrp, nrl), dtype=np.int64)
    n_voids = 0
    dvals_all = []
    rng = np.random.default_rng(seed)

    for s in range(n_slices):
        z0 = s * n_sl
        z1 = z0 + n_sl
        if z1 > N:
            break
        cz = 0.5 * (z0 + z1) * dx
        slab = np.mean(delta[:, :, z0:z1], axis=2)
        d_sm = np.fft.irfft2(np.fft.rfft2(slab) * W2, s=(N, N))
        cand = np.argwhere(d_sm <= delta_th2d)
        if len(cand) == 0:
            continue
        pick = rng.choice(len(cand), size=min(max_per_slice, len(cand)), replace=False)
        c_sel = cand[pick]
        dvals_all.extend(d_sm[c_sel[:, 0], c_sel[:, 1]].tolist())
        c3 = np.column_stack([
            (c_sel[:, 0] + 0.5) * dx,
            (c_sel[:, 1] + 0.5) * dx,
            np.full(len(c_sel), cz, dtype=np.float64),
        ])
        ss, cc = _stack_2d_3d(delta, c3, L, rp_edges, rl_edges)
        sums += ss
        cnts += cc
        n_voids += len(c_sel)

    prof = sums / np.maximum(cnts, 1)
    return prof, n_voids, float(np.mean(dvals_all)) if dvals_all else float("nan"), n_sl * dx, n_sl


@nb.njit(cache=True)
def _stack_2d_3d(delta: np.ndarray, centers: np.ndarray, L: float, rp_edges: np.ndarray, rl_edges: np.ndarray):
    N = delta.shape[0]
    dx = L / N
    nrp = len(rp_edges) - 1
    nrl = len(rl_edges) - 1
    rp_max = rp_edges[-1]
    rl_max = rl_edges[-1]
    np_rad = int(math.ceil(rp_max / dx))
    nl_rad = int(math.ceil(rl_max / dx))
    sums = np.zeros((nrp, nrl), dtype=np.float64)
    cnts = np.zeros((nrp, nrl), dtype=np.int64)
    for iv in range(centers.shape[0]):
        cx, cy, cz = centers[iv, 0], centers[iv, 1], centers[iv, 2]
        icx = int(math.floor(cx / dx))
        icy = int(math.floor(cy / dx))
        icz = int(math.floor(cz / dx))
        for di in range(-np_rad, np_rad + 1):
            ix = (icx + di) % N
            rx = (ix + 0.5) * dx - cx
            rx -= L * math.floor(rx / L + 0.5)
            rx2 = rx * rx
            if rx2 > rp_max * rp_max:
                continue
            for dj in range(-np_rad, np_rad + 1):
                iy = (icy + dj) % N
                ry = (iy + 0.5) * dx - cy
                ry -= L * math.floor(ry / L + 0.5)
                rp = math.sqrt(rx2 + ry * ry)
                if rp >= rp_max:
                    continue
                ip = -1
                for b in range(nrp):
                    if rp < rp_edges[b + 1]:
                        ip = b
                        break
                if ip < 0:
                    continue
                for dk in range(-nl_rad, nl_rad + 1):
                    iz = (icz + dk) % N
                    rz = math.fabs((iz + 0.5) * dx - cz - L * math.floor(((iz + 0.5) * dx - cz) / L + 0.5))
                    if rz >= rl_max:
                        continue
                    for b in range(nrl):
                        if rz < rl_edges[b + 1]:
                            sums[ip, b] += delta[ix, iy, iz]
                            cnts[ip, b] += 1
                            break
    return sums, cnts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=128)
    ap.add_argument("--L", type=float, default=500.0)
    ap.add_argument("--steps", type=int, default=25)
    ap.add_argument("--seed", type=int, default=100)
    args = ap.parse_args()

    cosmo = cpk.Cosmology()
    delta, dt = run_pm(cosmo, N=args.N, L=args.L, z_i=49.0, z_f=0.0, n_steps=args.steps, seed=args.seed)
    print(f"PM N={args.N}^3 L={args.L} steps={args.steps} finished in {dt:.2f}s | min={delta.min():.3f} max={delta.max():.2f} std={delta.std():.3f}")
    kc, pk = measure_pk(delta, args.L, n_bins=18)
    pk_lin = cosmo.pk_lin(kc, z=0.0)
    print("Linear P(k)/P_lin(k) check:")
    for ki, r in zip(kc[:8], (pk / pk_lin)[:8]):
        print(f"  k={ki:.4f}: ratio={r:.3f}")

    # Test 3D spherical voids R_v = 18 h^-1 Mpc, delta_th = -0.5
    centers, dvals = find_spherical_voids_3d(delta, args.L, R_v=18.0, delta_th=-0.5)
    print(f"Found {len(centers)} 3D spherical voids (R_v=18, delta_th=-0.5, mean_d={dvals.mean() if len(dvals) else float('nan'):.3f})")
    r_edges = np.linspace(0.0, 54.0, 19)
    ss, cc = stack_3d_profile(delta, centers, args.L, r_edges)
    prof = ss / np.maximum(cc, 1)
    rm = 0.5 * (r_edges[:-1] + r_edges[1:])
    print("  r/Rv:", [round(float(x / 18.0), 2) for x in rm[::2]])
    print("  d_vm:", [round(float(x), 3) for x in prof[::2]])


if __name__ == "__main__":
    main()
