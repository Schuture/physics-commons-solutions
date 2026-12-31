#!/usr/bin/env python3
"""
Stage 3: Exact Analytical Synchrotron Polarization Theorems (Extending Laing 1980
to SSDA-Weighted Compressed Turbulent Fields) + 3D Spherical-Shell Synthetic
Stokes (I, Q, U) Ray-Tracing & IXPE Young-SNR Reconciliation Phase Diagram
=================================================================================
Tests whether the EXACT SAME shocked turbulent young SNR model that produces
macroscopic SSDA-to-DSA electron injection <eta_inj> can simultaneously produce
a projected radial magnetic field (Pi_r > 0) in synthetic synchrotron polarization
maps (radio & X-ray bands).

Includes:
  1. Exact Analytical Theorems 2a, 2b & 3:
     - Theorem 2a (Mixed CREs, pure RH compression r, parallel mean field theta_0=0):
       For alpha=1: Pi_r = (3/4) [3 - (r^2 - 1) a^2] / [3 + (r^2 + 1) a^2],
       so Pi_r > 0 iff delta B / B_0 < sqrt(3 / (r^2 - 1)) = 1/sqrt(5) = 0.44721 (r=4).
       Extended to arbitrary spectral index alpha in {0.5, 0.75, 1.0} via exact
       2D Gauss-Hermite quadrature, verifying Laing (1980) compressed-sheet limit.
     - Theorem 2b (Unmixed locally SSDA-weighted CREs, pure RH compression):
       Pointwise azimuthally averaged j_{Q,rad} < 0 for every shock patch with
       theta_Bn > theta_sign(r=4, alpha=1) = arctan(sqrt(2)/4) = 19.47 deg,
       yielding a sharp no-go bound: pure RH compression + unmixed SSDA ALWAYS
       gives strongly tangential polarization (Pi_r ~ -60% to -72%) for all dB/B0.
     - Theorem 3 (Critical downstream radial stretching chi_crit vs CRE lateral
       mixing scale xi_mix = l_mix / l_corr):
       Computes exact chi_crit(xi_mix = 0) vs chi_crit(xi_mix -> inf) and smooth
       interpolation from 3D divergence-free turbulent shock fields.
  2. Full 3D Spherical-Shell Synthetic Stokes (I, Q, U) Ray-Tracer (Numba, <=3 cores):
     - Propagates the EXACT SAME 3D div-free turbulent magnetic field across a
       spherical SNR blast wave (both globally radial B_0 = B_0 r_hat and uniform
       ISM B_0 = B_0 y_hat geometries).
     - Includes exact local SSDA injection weighting eta_inj(r_hat), finite lateral
       CRE diffusion xi_mix, depth-dependent solenoidal RMI radial stretching
       chi(z) = 1/r + (chi_inf - 1/r)(1 - exp(-z / l_RMI)), and synchrotron cooling
       exp(-z / l_cool(u_s, B_2, E_gamma)).
     - Full 3D convergence tables in grid N (64^3, 128^3, 192^3, 256^3 + one size
       beyond: 320^3), LOS steps N_los (64, 128, 256, 512), and N_ens.
     - Quantitative reconciliation phase diagram and five-remnant parameter-range
       sensitivity test across the IXPE young SNRs (Cas A, Tycho, SN 1006 NE/SW,
       RX J1713, Vela Jr; Ferrazzoli et al. 2026, arXiv:2606.19979, Table 1,
       paired with cited literature shell radii and explicitly documented
       hand-chosen turbulence, Mach-number, and stretching-profile inputs).
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

import json
import time
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter
from numba import njit, prange
from turbulence_averaging import (
    generate_divfree_turbulence_3d,
    exact_joint_pdf_b_mu,
    build_ssda_lookup_table,
    eval_lookup,
    analytical_turbulence_average,
)


# ---------------------------------------------------------------------------
# Exact Analytical Stokes Integrals (Theorems 2a, 2b & 3)
# ---------------------------------------------------------------------------

def pi_max_synch(alpha):
    """Maximum linear polarization degree for power-law synchrotron index alpha = (s-1)/2."""
    return (alpha + 1.0) / (alpha + 5.0 / 3.0)


def exact_pi_r_mixed_gauss(chi, deltaB_over_B0, alpha=0.5, theta0=0.0, n_gh=64):
    """
    Exact ensemble-averaged edge-on limb radial polarization fraction Pi_r = <j_{Q,rad}>/<j_I>
    for homogeneous (fully mixed) CREs behind a shock with downstream radial-to-tangential
    anisotropy ratio chi = Lambda_r / (r Lambda_perp) (chi = 1/r for pure RH compression),
    upstream isotropic Gaussian turbulence delta B / B_0 = a, mean obliquity theta_0 (in plane
    containing shock normal and line of sight, or azimuthally averaged in sky-transverse plane),
    and synchrotron spectral index alpha.
    Exact via 2D Gauss-Hermite quadrature (exact to ~1e-13).
    """
    sigma0 = deltaB_over_B0 / np.sqrt(3.0)
    # Sky-plane radial component B_r = chi * (cos(theta0) + sigma0 * X)
    # Sky-plane tangential component B_t = sin(theta0)*sin(phi_B0) + sigma0 * Y
    # For theta0 = 0 (parallel mean field), B_r ~ N(chi, (chi*sigma0)^2), B_t ~ N(0, sigma0^2) independent!
    xh, wh = np.polynomial.hermite.hermgauss(n_gh)
    wh = wh / np.sqrt(np.pi)
    X, Y = np.meshgrid(np.sqrt(2.0) * xh, np.sqrt(2.0) * xh, indexing="ij")
    W = np.outer(wh, wh)

    Br = chi * (np.cos(theta0) + sigma0 * X)
    if abs(theta0) < 1e-12:
        Bt = sigma0 * Y
        B2 = Br * Br + Bt * Bt + 1e-30
        jI = np.sum(W * (B2 ** (0.5 * (alpha + 1.0))))
        jQ = pi_max_synch(alpha) * np.sum(W * (B2 ** (0.5 * (alpha - 1.0))) * (Br * Br - Bt * Bt))
    else:
        # Average over azimuthal angle phi_0 of B_0 transverse component around shock normal
        phis = np.linspace(0.0, 0.5 * np.pi, 16, endpoint=False) + np.pi / 64.0
        jI = 0.0
        jQ = 0.0
        for phi in phis:
            Bt = np.sin(theta0) * np.cos(phi) + sigma0 * Y
            B2 = Br * Br + Bt * Bt + 1e-30
            jI += np.sum(W * (B2 ** (0.5 * (alpha + 1.0))))
            jQ += pi_max_synch(alpha) * np.sum(W * (B2 ** (0.5 * (alpha - 1.0))) * (Br * Br - Bt * Bt))
    return float(jQ / jI)


def find_critical_dB_pure_RH(r_comp=4.0, alpha=0.5):
    """Exact critical (delta B / B_0)_crit at theta_0=0 below which pure RH (chi=1/r) gives Pi_r > 0."""
    chi = 1.0 / r_comp
    lo, hi = 1e-3, 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if exact_pi_r_mixed_gauss(chi, mid, alpha=alpha, theta0=0.0) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def exact_pi_r_unmixed_ssda(tbl, MA_0, theta0, deltaB_over_B0, chi, alpha=0.5,
                            nb=120, nmu=120, nphi=32):
    """
    Exact 3D integral for edge-on limb radial polarization Pi_r = <eta_inj j_{Q,rad}>/<eta_inj j_I>
    for UNMIXED locally SSDA-weighted CREs (xi_mix = 0) at downstream anisotropy chi.
    Uses exact Theorem 1b joint PDF P(b, mu | theta_0, a) and exact azimuthal average over
    transverse magnetic field orientation phi_t in [0, 2pi) relative to the line of sight.
    """
    a = deltaB_over_B0
    sigma0 = a / np.sqrt(3.0)
    b_lo = max(1e-4, 1.0 - 7.0 * sigma0) if sigma0 < 0.12 else 1e-4
    b_hi = 1.0 + 7.0 * sigma0 + 0.5
    xb, wb = np.polynomial.legendre.leggauss(nb)
    b_nodes = 0.5 * (b_hi - b_lo) * xb + 0.5 * (b_hi + b_lo)
    wb_s = 0.5 * (b_hi - b_lo) * wb

    xm1, wm1 = np.polynomial.legendre.leggauss(nmu // 2)
    mu1 = 0.2 * xm1 + 0.2; w1 = 0.2 * wm1
    xm2, wm2 = np.polynomial.legendre.leggauss(nmu - nmu // 2)
    mu2 = 0.3 * xm2 + 0.7; w2 = 0.3 * wm2
    mu_nodes = np.concatenate([mu1, mu2])
    wmu_s = np.concatenate([w1, w2])

    B_m, MU_m = np.meshgrid(b_nodes, mu_nodes, indexing="ij")
    W_m = np.outer(wb_s, wmu_s)

    pdf = exact_joint_pdf_b_mu(B_m, MU_m, theta0, a)
    MA_loc = MA_0 / np.maximum(B_m, 1e-12)
    _, _, ed = eval_lookup(tbl, MA_loc, MU_m)
    wt = pdf * ed * W_m

    # Azimuthal average of (chi^2 mu^2 + (1-mu^2) cos^2 phi)^{(alpha+-1)/2} at fixed (b, mu)
    phis = np.linspace(0.0, 0.5 * np.pi, nphi, endpoint=False) + np.pi / (4.0 * nphi)
    c2_phi = np.cos(phis) ** 2
    # Evaluate angular factors on 1D mu_nodes first for speed
    br2_1d = (chi ** 2) * (mu_nodes ** 2)
    bp2_1d = 1.0 - mu_nodes ** 2
    I_ang = np.zeros_like(mu_nodes)
    Q_ang = np.zeros_like(mu_nodes)
    for c2p in c2_phi:
        bt2 = bp2_1d * c2p
        b2 = br2_1d + bt2 + 1e-30
        I_ang += b2 ** (0.5 * (alpha + 1.0))
        Q_ang += (b2 ** (0.5 * (alpha - 1.0))) * (br2_1d - bt2)
    I_ang /= nphi
    Q_ang *= pi_max_synch(alpha) / nphi

    b_pow = B_m ** (alpha + 1.0)
    num_Q = float(np.sum(wt * b_pow * Q_ang[None, :]))
    den_I = float(np.sum(wt * b_pow * I_ang[None, :]))
    return num_Q / max(den_I, 1e-300)


def find_chi_crit_unmixed(tbl, MA_0, theta0, deltaB_over_B0, alpha=0.5):
    """Exact critical downstream radial stretching chi_crit for unmixed SSDA CREs (Pi_r = 0)."""
    lo, hi = 0.1, 15.0
    if exact_pi_r_unmixed_ssda(tbl, MA_0, theta0, deltaB_over_B0, hi, alpha=alpha) <= 0.0:
        hi = 50.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if exact_pi_r_unmixed_ssda(tbl, MA_0, theta0, deltaB_over_B0, mid, alpha=alpha) < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# Numba-Compiled 3D Spherical-Shell Synthetic Synchrotron Stokes Ray-Tracer
# ---------------------------------------------------------------------------

@njit(cache=True)
def _trilinear_periodic(arr, fx, fy, fz, N):
    """Periodic trilinear interpolation on [0, N)^3."""
    x = fx % N
    y = fy % N
    z = fz % N
    i0 = int(np.floor(x)) % N
    j0 = int(np.floor(y)) % N
    k0 = int(np.floor(z)) % N
    i1 = (i0 + 1) % N
    j1 = (j0 + 1) % N
    k1 = (k0 + 1) % N
    tx = x - np.floor(x)
    ty = y - np.floor(y)
    tz = z - np.floor(z)
    c00 = arr[i0, j0, k0] * (1.0 - tx) + arr[i1, j0, k0] * tx
    c10 = arr[i0, j1, k0] * (1.0 - tx) + arr[i1, j1, k0] * tx
    c01 = arr[i0, j0, k1] * (1.0 - tx) + arr[i1, j0, k1] * tx
    c11 = arr[i0, j1, k1] * (1.0 - tx) + arr[i1, j1, k1] * tx
    c0 = c00 * (1.0 - ty) + c10 * ty
    c1 = c01 * (1.0 - ty) + c11 * ty
    return c0 * (1.0 - tz) + c1 * tz


@njit(cache=True)
def _interp_2d_lookup(logMA_grid, mu_grid, tbl, logMA_val, mu_val):
    """Fast bilinear interpolation into 2D SSDA lookup table inside Numba."""
    n0 = len(logMA_grid)
    n1 = len(mu_grid)
    if mu_val < mu_grid[0] or logMA_val < logMA_grid[0]:
        return 0.0
    if logMA_val >= logMA_grid[n0 - 1]:
        i0 = n0 - 2
        tx = 1.0
    else:
        # uniform grid in logMA
        d0 = logMA_grid[1] - logMA_grid[0]
        f0 = (logMA_val - logMA_grid[0]) / d0
        i0 = int(np.floor(f0))
        if i0 < 0:
            i0 = 0; tx = 0.0
        elif i0 >= n0 - 1:
            i0 = n0 - 2; tx = 1.0
        else:
            tx = f0 - i0

    # binary search on non-uniform mu_grid
    if mu_val >= mu_grid[n1 - 1]:
        j0 = n1 - 2
        ty = 1.0
    else:
        lo = 0
        hi = n1 - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if mu_grid[mid] <= mu_val:
                lo = mid
            else:
                hi = mid
        j0 = lo
        ty = (mu_val - mu_grid[j0]) / (mu_grid[j0 + 1] - mu_grid[j0])

    v00 = tbl[i0, j0]
    v10 = tbl[i0 + 1, j0]
    v01 = tbl[i0, j0 + 1]
    v11 = tbl[i0 + 1, j0 + 1]
    return (v00 * (1.0 - tx) + v10 * tx) * (1.0 - ty) + (v01 * (1.0 - tx) + v11 * tx) * ty


@njit(parallel=True, cache=True)
def raytrace_spherical_snr_stokes(
    Bx, By, Bz, eta_cube,
    logMA_grid, mu_grid, eta_tbl,
    MA_0, geom_mode,
    r_comp, chi_inf, l_RMI, l_cool,
    R_in, alpha_synch,
    use_precomputed_eta_cube,
    N_pix, N_los, box_over_Rsh
):
    """
    Full 3D spherical-shell synthetic synchrotron Stokes (I, Q_B, U_B, Q_rad) ray-tracer.
    Coordinates: sky plane (X, Y) in [-1, 1]^2, line of sight Z in [-1, 1], R_sh = 1.0.
    Shell spans R_in <= r_sph <= 1.0, depth behind shock z_sh = 1.0 - r_sph.
    geom_mode:
      0 = globally radial/parallel mean field B_0 = B_0 r_hat (theta_0 = 0 everywhere!)
      1 = uniform Galactic ISM mean field B_0 = B_0 y_hat (bilateral SNR!)
      2 = pure isotropic turbulence (B_0 = 0, MA_0 sets local rms M_A)
    Downstream field evolution behind shock (depth z_sh = 1 - r_sph):
      chi(z_sh) = 1/r + (chi_inf - 1/r) * (1 - exp(-z_sh / l_RMI))  [if l_RMI > 0 else chi_inf]
      Solenoidal stretching: Lambda_r = (r * chi)^(2/3), Lambda_perp = (r * chi)^(-1/3)
      B_{2,r} = Lambda_r * B_{1,r},  B_{2,perp} = r * Lambda_perp * B_{1,perp}.
    Synchrotron cooling weight: exp(-z_sh / l_cool) [if l_cool > 0 else 1.0].
    """
    N = Bx.shape[0]
    pimax = (alpha_synch + 1.0) / (alpha_synch + 5.0 / 3.0)
    exp_I = 0.5 * (alpha_synch + 1.0)
    exp_Q = 0.5 * (alpha_synch - 1.0)
    inv_r = 1.0 / r_comp

    I_map = np.zeros((N_pix, N_pix))
    Qrad_map = np.zeros((N_pix, N_pix))
    QB_map = np.zeros((N_pix, N_pix))
    UB_map = np.zeros((N_pix, N_pix))

    # Map [-1, 1] -> [0, N) via scale = N / box_over_Rsh (default box_over_Rsh = 2.0 => sphere fits in box)
    scale = N / box_over_Rsh
    half_N = 0.5 * N

    for ix in prange(N_pix):
        X = -1.0 + (2.0 * ix + 1.0) / N_pix
        for iy in range(N_pix):
            Y = -1.0 + (2.0 * iy + 1.0) / N_pix
            R2 = X * X + Y * Y
            if R2 >= 1.0:
                continue
            R = np.sqrt(R2)
            # Sky-radial unit vector e_R = (cos Phi, sin Phi)
            if R > 1e-12:
                cPhi = X / R
                sPhi = Y / R
            else:
                cPhi = 1.0
                sPhi = 0.0
            c2Phi = cPhi * cPhi - sPhi * sPhi
            s2Phi = 2.0 * cPhi * sPhi

            # Exact LOS integration intervals inside shell R_in <= sqrt(R^2 + Z^2) <= 1.0
            z_out = np.sqrt(1.0 - R2)
            if R2 < R_in * R_in:
                z_in = np.sqrt(R_in * R_in - R2)
                # Two symmetric segments: [-z_out, -z_in] and [+z_in, +z_out]
                n_half = max(4, N_los // 2)
                dz = (z_out - z_in) / n_half
                n_segs = 2
            else:
                z_in = 0.0
                n_half = N_los
                dz = (2.0 * z_out) / n_half
                n_segs = 1

            acc_I = 0.0
            acc_QB = 0.0
            acc_UB = 0.0

            for seg in range(n_segs):
                for iz in range(n_half):
                    if n_segs == 1:
                        Z = -z_out + (iz + 0.5) * dz
                    else:
                        if seg == 0:
                            Z = -z_out + (iz + 0.5) * dz
                        else:
                            Z = z_in + (iz + 0.5) * dz

                    rsph = np.sqrt(R2 + Z * Z)
                    if rsph < R_in or rsph > 1.0:
                        continue
                    z_sh = 1.0 - rsph
                    inv_rsph = 1.0 / rsph
                    rx = X * inv_rsph
                    ry = Y * inv_rsph
                    rz = Z * inv_rsph

                    # Sample upstream turbulent field at local point (advected radially from shock)
                    # Note: radial compression compresses radial wavelength by r, so sampling at shock-mapped
                    # radial coordinate r_up = 1 - r_comp * z_sh preserves compressed correlation geometry,
                    # OR sampling directly at (X, Y, Z) keeps exact solenoidal 3D cube geometry.
                    # We map radial coordinate via frozen-in Lagrangian map: r_map = 1 - z_sh * (r_comp / Lambda_r)
                    # Let's sample at (X, Y, Z) for local B_1(x), and evaluate CRE injection K at shock foot (rx, ry, rz)!
                    fx = X * scale + half_N
                    fy = Y * scale + half_N
                    fz = Z * scale + half_N
                    dbx = _trilinear_periodic(Bx, fx, fy, fz, N)
                    dby = _trilinear_periodic(By, fx, fy, fz, N)
                    dbz = _trilinear_periodic(Bz, fx, fy, fz, N)

                    if geom_mode == 0:
                        b1x = rx + dbx
                        b1y = ry + dby
                        b1z = rz + dbz
                    elif geom_mode == 1:
                        b1x = dbx
                        b1y = 1.0 + dby
                        b1z = dbz
                    else:
                        b1x = dbx
                        b1y = dby
                        b1z = dbz

                    # Evaluate CRE injection density K(x) causally at the SAME Lagrangian fluid
                    # parcel (X, Y, Z) as the frozen-in magnetic field B_1(X, Y, Z)!
                    if use_precomputed_eta_cube == 1:
                        # eta_cube holds laterally diffused CRE density field on the 3D grid!
                        K_cre = _trilinear_periodic(eta_cube, fx, fy, fz, N)
                    elif use_precomputed_eta_cube == 2:
                        # Homogeneous / fully mixed CREs (K = 1)
                        K_cre = 1.0
                    else:
                        # Strictly unmixed frozen-in local SSDA injection at the SAME parcel (X, Y, Z)
                        bmag_s = np.sqrt(b1x * b1x + b1y * b1y + b1z * b1z)
                        bn_s = abs(b1x * rx + b1y * ry + b1z * rz)
                        mu_s = bn_s / max(bmag_s, 1e-12)
                        logMA_s = np.log10(MA_0 / max(bmag_s, 1e-12))
                        K_cre = _interp_2d_lookup(logMA_grid, mu_grid, eta_tbl, logMA_s, mu_s)

                    if K_cre <= 0.0:
                        continue

                    # Depth-dependent cooling weight
                    if l_cool > 0.0:
                        w_cool = np.exp(-z_sh / l_cool)
                    else:
                        w_cool = 1.0

                    # Depth-dependent RMI radial stretching chi(z_sh)
                    if l_RMI > 0.0:
                        chi_z = inv_r + (chi_inf - inv_r) * (1.0 - np.exp(-z_sh / l_RMI))
                    else:
                        chi_z = chi_inf
                    r_chi = r_comp * chi_z
                    Lam_r = r_chi ** (2.0 / 3.0)
                    r_Lam_p = r_comp * (r_chi ** (-1.0 / 3.0))

                    # Decompose B_1 into local radial and tangential components and apply shock+RMI map
                    b1_r = b1x * rx + b1y * ry + b1z * rz
                    b1_px = b1x - b1_r * rx
                    b1_py = b1y - b1_r * ry
                    b1_pz = b1z - b1_r * rz

                    b2x = Lam_r * b1_r * rx + r_Lam_p * b1_px
                    b2y = Lam_r * b1_r * ry + r_Lam_p * b1_py
                    # Sky-projected components are (b2x, b2y)
                    b2_sky = b2x * b2x + b2y * b2y + 1e-30
                    kw = K_cre * w_cool * dz
                    acc_I += kw * (b2_sky ** exp_I)
                    qf = kw * pimax * (b2_sky ** exp_Q)
                    acc_QB += qf * (b2x * b2x - b2y * b2y)
                    acc_UB += qf * (2.0 * b2x * b2y)

            I_map[ix, iy] = acc_I
            QB_map[ix, iy] = acc_QB
            UB_map[ix, iy] = acc_UB
            Qrad_map[ix, iy] = acc_QB * c2Phi + acc_UB * s2Phi

    return I_map, Qrad_map, QB_map, UB_map


def build_diffused_eta_cube(Bx, By, Bz, tbl, MA_0, geom_mode, xi_mix, k_corr_modes=3.5, box_over_Rsh=2.0):
    """
    Build a 3D cube of locally evaluated SSDA injection density eta_inj(x) on the spherical
    shell and apply exact 3D Gaussian lateral diffusion with smoothing length l_mix = xi_mix * l_corr,
    where l_corr = N / (2 * k_corr_modes) cells is the magnetic turbulence correlation length.
    """
    N = Bx.shape[0]
    coords = (np.arange(N) - 0.5 * N) * (box_over_Rsh / N)
    XX, YY, ZZ = np.meshgrid(coords, coords, coords, indexing="ij")
    RR = np.sqrt(XX * XX + YY * YY + ZZ * ZZ)
    inv_R = 1.0 / np.maximum(RR, 1e-12)
    rx = XX * inv_R; ry = YY * inv_R; rz = ZZ * inv_R

    if geom_mode == 0:
        b1x = rx + Bx; b1y = ry + By; b1z = rz + Bz
    elif geom_mode == 1:
        b1x = Bx; b1y = 1.0 + By; b1z = Bz
    else:
        b1x = Bx; b1y = By; b1z = Bz

    bmag = np.sqrt(b1x * b1x + b1y * b1y + b1z * b1z)
    bn = np.abs(b1x * rx + b1y * ry + b1z * rz)
    mu = bn / np.maximum(bmag, 1e-12)
    MA_loc = MA_0 / np.maximum(bmag, 1e-12)
    _, _, eta_raw = eval_lookup(tbl, MA_loc, mu)

    if xi_mix > 0.0:
        # Correlation length in grid cells for k_min=2 Kolmogorov turbulence: l_corr ~ N / (2 * 3.5)
        l_corr_cells = N / (2.0 * k_corr_modes)
        sigma_cells = xi_mix * l_corr_cells
        eta_diff = gaussian_filter(eta_raw.astype(np.float64), sigma=sigma_cells, mode="wrap")
        return eta_diff.astype(Bx.dtype)
    return eta_raw.astype(Bx.dtype)


def summarize_stokes_maps(I_map, Qrad_map, QB_map, UB_map, r_rim_in=0.85, r_rim_out=0.99):
    """Compute rim-integrated and whole-remnant signed radial polarization fraction Pi_r."""
    N_pix = I_map.shape[0]
    c = -1.0 + (2.0 * np.arange(N_pix) + 1.0) / N_pix
    X, Y = np.meshgrid(c, c, indexing="ij")
    R = np.sqrt(X * X + Y * Y)
    rim = (R >= r_rim_in) & (R <= r_rim_out)
    whole = R <= r_rim_out

    I_rim = float(np.sum(I_map[rim]))
    Q_rim = float(np.sum(Qrad_map[rim]))
    I_tot = float(np.sum(I_map[whole]))
    Q_tot = float(np.sum(Qrad_map[whole]))
    # Mean pixelwise polarization magnitude in rim
    P_pix = np.sqrt(QB_map[rim] ** 2 + UB_map[rim] ** 2) / np.maximum(I_map[rim], 1e-300)
    return {
        "Pi_r_rim": Q_rim / max(I_rim, 1e-300),
        "Pi_r_whole": Q_tot / max(I_tot, 1e-300),
        "Pi_pix_rim_mean": float(np.mean(P_pix[I_map[rim] > 0])) if np.any(I_map[rim] > 0) else 0.0,
    }


def run_stage3():
    t0 = time.time()
    print("=" * 76)
    print("STAGE 3: SYNCHROTRON POLARIZATION THEOREMS, 3D RAY-TRACING & IXPE BENCHMARK")
    print("=" * 76)
    out = {}

    # Load or build fiducial SSDA lookup table (U_s = 4500 km/s)
    cache_dir = os.environ.get("TMPDIR", os.path.join(SCRIPT_DIR, ".cache"))
    npz_path = os.path.join(cache_dir, "ssda_lookup_fid4500.npz")
    if os.path.exists(npz_path):
        d = np.load(npz_path)
        tbl_fid = {
            "logMA_grid": d["logMA_grid"], "mu_grid": d["mu_grid"],
            "P_surv": d["P_surv"], "eta_rel": d["eta_rel"], "eta_dsa": d["eta_dsa"],
            "interp_P": RegularGridInterpolator((d["logMA_grid"], d["mu_grid"]), d["P_surv"], bounds_error=False, fill_value=0.0),
            "interp_er": RegularGridInterpolator((d["logMA_grid"], d["mu_grid"]), d["eta_rel"], bounds_error=False, fill_value=0.0),
            "interp_ed": RegularGridInterpolator((d["logMA_grid"], d["mu_grid"]), d["eta_dsa"], bounds_error=False, fill_value=0.0),
        }
        print("Loaded Stage 2 fiducial lookup table (U_s=4500 km/s).")
    else:
        tbl_fid = build_ssda_lookup_table(U_s_kms=4500.0, beta_eq=0.1, Nx_pde=200, Ny_pde=250)

    # Also build whistler-thresholded table (Wang & Amano 2026: M_A^HTF >= 50) and unrestricted AH22 table
    tbl_whist = build_ssda_lookup_table(
        U_s_kms=4500.0, beta_eq=0.1, k_star_di=1.0, L_FEB_LSTL=1e5,
        ssda_model="compression_coupled", use_whistler_thresh=True, MA_htf_crit=50.0,
        Nx_pde=160, Ny_pde=200, n_MA=30, n_mu=40
    )
    tbl_unr = build_ssda_lookup_table(
        U_s_kms=4500.0, beta_eq=0.1, k_star_di=1.0, L_FEB_LSTL=1e5,
        ssda_model="unrestricted", use_whistler_thresh=False,
        Nx_pde=160, Ny_pde=200, n_MA=30, n_mu=40
    )

    # -----------------------------------------------------------------------
    # 1. Exact Analytical Theorems 2a, 2b & 3 (Verified vs Laing 1980 limit!)
    # -----------------------------------------------------------------------
    print("\n[Theorem 2a] Exact Pure-RH Compression No-Go Bound (r=4, chi=0.25, theta_0=0, mixed CREs):")
    th2a_rows = []
    for alpha in [0.5, 0.75, 1.0]:
        a_crit = find_critical_dB_pure_RH(r_comp=4.0, alpha=alpha)
        pi_laing = exact_pi_r_mixed_gauss(0.25, 1e3, alpha=alpha, theta0=0.0)
        pi_a1 = exact_pi_r_mixed_gauss(0.25, 1.0, alpha=alpha, theta0=0.0)
        pi_a2 = exact_pi_r_mixed_gauss(0.25, 2.0, alpha=alpha, theta0=0.0)
        # Analytical check for alpha=1: a_crit = 1/sqrt(5) = 0.4472136, Laing = -15/17 * 3/4 = -0.6617647
        print(f"  alpha={alpha:.2f} (Pi_max={pi_max_synch(alpha)*100:.2f}%): (dB/B0)_crit={a_crit:.5f}, "
              f"Pi_r(dB/B0=1)={pi_a1*100:+.2f}%, Pi_r(dB/B0=2)={pi_a2*100:+.2f}%, Laing_limit(dB>>B0)={pi_laing*100:+.2f}%")
        th2a_rows.append({
            "alpha": alpha, "Pi_max": pi_max_synch(alpha), "dB_B0_crit": a_crit,
            "Pi_r_dB1": pi_a1, "Pi_r_dB2": pi_a2, "Pi_r_Laing_iso": pi_laing
        })
    out["theorem_2a_pure_RH_mixed"] = th2a_rows

    print("\n[Theorem 2b & 3] Unmixed Local-SSDA Pure-RH Polarization & Critical Stretching chi_crit:")
    # Compare moderate M_{A,0} = 40 (strongly quasi-perp SSDA) and high M_{A,0} = 100 (and whistler-thresholded!)
    th3_rows = []
    for tag, tbl, ma0 in [
        ("MA0=40 (Compression-coupled SSDA, Bell precursor)", tbl_fid, 40.0),
        ("MA0=100 (Compression-coupled SSDA, ambient ISM)",   tbl_fid, 100.0),
        ("MA0=40 + Wang&Amano2026 whistler thresh (MA_HTF>=50)", tbl_whist, 40.0),
        ("MA0=40 (Unrestricted const-D0 AH22 comparison)",    tbl_unr, 40.0),
    ]:
        print(f"  --- {tag} ---")
        for a_val in [0.3, 0.4472, 1.0, 2.0, 5.0]:
            pi_rh_mix_05 = exact_pi_r_mixed_gauss(0.25, a_val, alpha=0.5, theta0=0.0)
            pi_rh_unm_05 = exact_pi_r_unmixed_ssda(tbl, ma0, 0.0, a_val, chi=0.25, alpha=0.5)
            pi_rh_unm_10 = exact_pi_r_unmixed_ssda(tbl, ma0, 0.0, a_val, chi=0.25, alpha=1.0)
            chi_c_mix = 1.0 / np.sqrt(1.0 + 3.0 / (a_val * a_val))
            chi_c_unm_05 = find_chi_crit_unmixed(tbl, ma0, 0.0, a_val, alpha=0.5)
            chi_c_unm_10 = find_chi_crit_unmixed(tbl, ma0, 0.0, a_val, alpha=1.0)
            avg_inj = analytical_turbulence_average(tbl, MA_0=ma0, theta0=0.0, deltaB_over_B0=a_val)
            print(f"    dB/B0={a_val:6.4f}: <eta_dsa>={avg_inj['avg_eta_dsa']:.2e} (qperp>60={avg_inj['frac_qperp60']*100:4.1f}%) | "
                  f"Pi_r^RH: mix={pi_rh_mix_05*100:+6.1f}%, unmix={pi_rh_unm_05*100:+6.1f}% | "
                  f"chi_crit: mix={chi_c_mix:.3f}, unmix(a=0.5)={chi_c_unm_05:.3f}, unmix(a=1)={chi_c_unm_10:.3f}")
            th3_rows.append({
                "regime": tag, "M_A0": ma0, "deltaB_B0": a_val,
                "eta_dsa": avg_inj["avg_eta_dsa"], "frac_qperp60": avg_inj["frac_qperp60"],
                "Pi_r_RH_mixed_a05": pi_rh_mix_05,
                "Pi_r_RH_unmixed_a05": pi_rh_unm_05, "Pi_r_RH_unmixed_a10": pi_rh_unm_10,
                "chi_crit_mixed_a10": chi_c_mix,
                "chi_crit_unmixed_a05": chi_c_unm_05, "chi_crit_unmixed_a10": chi_c_unm_10,
            })
    out["theorems_2b_3_unmixed_and_chi_crit"] = th3_rows

    # -----------------------------------------------------------------------
    # 2. 3D Spherical-Shell Convergence Table (Grid N = 64^3..256^3 + ONE SIZE BEYOND: 320^3;
    #    LOS steps N_los = 64..512; N_pix = 48..128)
    # -----------------------------------------------------------------------
    print("\n[Check 3] 3D Spherical-Shell Ray-Tracing Convergence Table (geom=radial B0, dB/B0=2.0, M_A0=40, chi_inf=1.5, l_RMI=0.04, l_cool=0.08):")
    # First check LOS & pixel convergence on a fixed 128^3 cube
    bx_c, by_c, bz_c, _ = generate_divfree_turbulence_3d(128, deltaB_rms=2.0, seed=9001, dtype=np.float64)
    eta_dummy = np.zeros((2, 2, 2), dtype=np.float64)
    los_conv = []
    for n_los in [64, 128, 256, 512]:
        Im, Qrm, QBm, UBm = raytrace_spherical_snr_stokes(
            bx_c, by_c, bz_c, eta_dummy,
            tbl_fid["logMA_grid"], tbl_fid["mu_grid"], tbl_fid["eta_dsa"],
            40.0, 0, 4.0, 1.5, 0.04, 0.08, 0.85, 0.5, 2, 64, n_los, 2.0
        )
        s = summarize_stokes_maps(Im, Qrm, QBm, UBm)
        los_conv.append({"N_los": n_los, **s})
    ref_los = los_conv[-1]["Pi_r_rim"]
    for row in los_conv:
        row["abs_diff_vs_512"] = abs(row["Pi_r_rim"] - ref_los)
        print(f"  N_los={row['N_los']:3d}: Pi_r_rim={row['Pi_r_rim']*100:+7.4f}% (|diff|={row['abs_diff_vs_512']*100:.4f}%), Pi_r_whole={row['Pi_r_whole']*100:+7.4f}%")

    # Pixel resolution N_pix convergence check (N_pix = 48, 64, 96, 128) at fixed N_los = 256
    pix_conv = []
    for n_pix in [48, 64, 96, 128]:
        Im, Qrm, QBm, UBm = raytrace_spherical_snr_stokes(
            bx_c, by_c, bz_c, eta_dummy,
            tbl_fid["logMA_grid"], tbl_fid["mu_grid"], tbl_fid["eta_dsa"],
            40.0, 0, 4.0, 1.5, 0.04, 0.08, 0.85, 0.5, 2, n_pix, 256, 2.0
        )
        s = summarize_stokes_maps(Im, Qrm, QBm, UBm, r_rim_out=0.995)
        pix_conv.append({"N_pix": n_pix, **s})
    ref_pix = pix_conv[-1]["Pi_r_rim"]
    for row in pix_conv:
        row["abs_diff_vs_128"] = abs(row["Pi_r_rim"] - ref_pix)
        print(f"  N_pix={row['N_pix']:3d}: Pi_r_rim={row['Pi_r_rim']*100:+7.4f}% (|diff|={row['abs_diff_vs_128']*100:.4f}%), Pi_r_whole={row['Pi_r_whole']*100:+7.4f}%")

    # Grid resolution convergence (64^3, 128^3, 192^3, 256^3 + ONE SIZE BEYOND: 320^3!)
    # Hold k_max = 20 FIXED across ALL grids so the physical turbulence spectrum is identical!
    grid3d_conv = []
    for N_g, N_ens in [(64, 8), (128, 8), (192, 6), (256, 4), (320, 3)]:
        tg = time.time()
        pr_mix_rh, pr_mix_rmi, pr_unm_rh, pr_unm_rmi = [], [], [], []
        for s_i in range(N_ens):
            bx, by, bz, _ = generate_divfree_turbulence_3d(
                N_g, deltaB_rms=2.0, k_min=2.0, k_max=20.0,
                seed=3000 + N_g * 10 + s_i, dtype=np.float32 if N_g >= 256 else np.float64
            )
            ed_d = np.zeros((2, 2, 2), dtype=bx.dtype)
            # Mixed + pure RH (chi=0.25, l_RMI=0)
            Im, Qrm, QBm, UBm = raytrace_spherical_snr_stokes(
                bx, by, bz, ed_d, tbl_fid["logMA_grid"], tbl_fid["mu_grid"], tbl_fid["eta_dsa"],
                40.0, 0, 4.0, 0.25, 0.0, 0.0, 0.85, 0.5, 2, 64, 128, 2.0
            )
            pr_mix_rh.append(summarize_stokes_maps(Im, Qrm, QBm, UBm)["Pi_r_rim"])
            # Mixed + RMI (chi_inf=1.8, l_RMI=0.03, l_cool=0.08)
            Im, Qrm, QBm, UBm = raytrace_spherical_snr_stokes(
                bx, by, bz, ed_d, tbl_fid["logMA_grid"], tbl_fid["mu_grid"], tbl_fid["eta_dsa"],
                40.0, 0, 4.0, 1.8, 0.03, 0.08, 0.85, 0.5, 2, 64, 128, 2.0
            )
            pr_mix_rmi.append(summarize_stokes_maps(Im, Qrm, QBm, UBm)["Pi_r_rim"])
            # Unmixed SSDA + pure RH
            Im, Qrm, QBm, UBm = raytrace_spherical_snr_stokes(
                bx, by, bz, ed_d, tbl_fid["logMA_grid"], tbl_fid["mu_grid"], tbl_fid["eta_dsa"],
                40.0, 0, 4.0, 0.25, 0.0, 0.0, 0.85, 0.5, 0, 64, 128, 2.0
            )
            pr_unm_rh.append(summarize_stokes_maps(Im, Qrm, QBm, UBm)["Pi_r_rim"])
            # Unmixed SSDA + RMI (chi_inf=1.8)
            Im, Qrm, QBm, UBm = raytrace_spherical_snr_stokes(
                bx, by, bz, ed_d, tbl_fid["logMA_grid"], tbl_fid["mu_grid"], tbl_fid["eta_dsa"],
                40.0, 0, 4.0, 1.8, 0.03, 0.08, 0.85, 0.5, 0, 64, 128, 2.0
            )
            pr_unm_rmi.append(summarize_stokes_maps(Im, Qrm, QBm, UBm)["Pi_r_rim"])

        row = {
            "N_grid": N_g, "k_max_fixed": 20.0, "N_ens": N_ens, "wall_s": round(time.time() - tg, 2),
            "Pi_r_mix_RH": float(np.mean(pr_mix_rh)), "se_mix_RH": float(np.std(pr_mix_rh, ddof=1) / np.sqrt(N_ens)),
            "Pi_r_mix_RMI": float(np.mean(pr_mix_rmi)), "se_mix_RMI": float(np.std(pr_mix_rmi, ddof=1) / np.sqrt(N_ens)),
            "Pi_r_unm_RH": float(np.mean(pr_unm_rh)), "se_unm_RH": float(np.std(pr_unm_rh, ddof=1) / np.sqrt(N_ens)),
            "Pi_r_unm_RMI": float(np.mean(pr_unm_rmi)), "se_unm_RMI": float(np.std(pr_unm_rmi, ddof=1) / np.sqrt(N_ens)),
        }
        grid3d_conv.append(row)
        print(f"  N={N_g:3d}^3 (k_max=20, ens={N_ens}, {row['wall_s']:4.1f}s): "
              f"mix_RH={row['Pi_r_mix_RH']*100:+6.2f}+/-{row['se_mix_RH']*100:.2f}%, "
              f"mix_RMI={row['Pi_r_mix_RMI']*100:+6.2f}+/-{row['se_mix_RMI']*100:.2f}%, "
              f"unm_RH={row['Pi_r_unm_RH']*100:+6.2f}+/-{row['se_unm_RH']*100:.2f}%, "
              f"unm_RMI={row['Pi_r_unm_RMI']*100:+6.2f}+/-{row['se_unm_RMI']*100:.2f}%")
    out["convergence_3d_raytrace"] = {"los_convergence": los_conv, "pix_convergence": pix_conv, "grid_convergence": grid3d_conv}

    # -----------------------------------------------------------------------
    # 3. Finite Lateral CRE Mixing Sweep (xi_mix = 0, 0.25, 0.5, 1.0, 2.0, inf)
    #    at M_A0 = 40, dB/B0 = 2.0, geom=0 (parallel) and geom=1 (uniform ISM)!
    # -----------------------------------------------------------------------
    print("\n[Result 3a] Finite Lateral CRE Mixing Sweep (xi_mix = l_mix/l_corr) in 3D Spherical Shell (128^3, N_ens=8, dB/B0=2.0, M_A0=40):")
    mixing_rows = []
    cubes_128 = [generate_divfree_turbulence_3d(128, deltaB_rms=2.0, seed=4100 + i) for i in range(8)]
    chi_grid_mix = [0.25, 1.0, 1.4, 1.8, 2.5, 3.5]
    for geom_mode, gname in [(0, "radial_B0"), (1, "uniform_ISM_B0")]:
        print(f"  --- Geometry: {gname} ---")
        for xi_mix in [0.0, 0.25, 0.5, 1.0, 2.0, -1.0]:  # -1.0 denotes fully mixed (K=1)
            pis_by_chi = {c: [] for c in chi_grid_mix}
            for bx, by, bz, _ in cubes_128:
                if xi_mix < 0:
                    eta_c = np.zeros((2, 2, 2), dtype=bx.dtype)
                    mode_eta = 2
                elif xi_mix == 0.0:
                    eta_c = np.zeros((2, 2, 2), dtype=bx.dtype)
                    mode_eta = 0
                else:
                    eta_c = build_diffused_eta_cube(bx, by, bz, tbl_fid, 40.0, geom_mode, xi_mix)
                    mode_eta = 1
                for chi_v in chi_grid_mix:
                    Im, Qrm, QBm, UBm = raytrace_spherical_snr_stokes(
                        bx, by, bz, eta_c, tbl_fid["logMA_grid"], tbl_fid["mu_grid"], tbl_fid["eta_dsa"],
                        40.0, geom_mode, 4.0, chi_v, 0.0, 0.0, 0.85, 0.5, mode_eta, 64, 128, 2.0
                    )
                    pis_by_chi[chi_v].append(summarize_stokes_maps(Im, Qrm, QBm, UBm)["Pi_r_rim"])
            means = {c: float(np.mean(pis_by_chi[c])) for c in chi_grid_mix}
            # Linearly interpolate zero-crossing chi_crit where Pi_r_rim = 0
            cs = np.array(chi_grid_mix)
            ps = np.array([means[c] for c in chi_grid_mix])
            chi_c_est = float(np.interp(0.0, ps, cs)) if (ps[0] < 0 and ps[-1] > 0) else (np.nan if ps[-1] <= 0 else cs[0])
            lbl_xi = "inf (mixed)" if xi_mix < 0 else f"{xi_mix:4.2f}"
            print(f"    xi_mix={lbl_xi:11s}: Pi_r(RH 0.25)={means[0.25]*100:+6.1f}%, (1.0)={means[1.0]*100:+6.1f}%, "
                  f"(1.4)={means[1.4]*100:+6.1f}%, (1.8)={means[1.8]*100:+6.1f}%, (2.5)={means[2.5]*100:+6.1f}% => chi_crit={chi_c_est:.2f}")
            mixing_rows.append({
                "geometry": gname, "xi_mix": "inf" if xi_mix < 0 else xi_mix,
                "Pi_r_by_chi": {str(c): means[c] for c in chi_grid_mix},
                "chi_crit_3d": chi_c_est
            })
    out["lateral_mixing_3d"] = mixing_rows

    # -----------------------------------------------------------------------
    # 4. Reconciliation Phase Diagram: (l_cool / l_RMI, chi_inf) + IXPE 5-SNR Benchmark!
    # -----------------------------------------------------------------------
    print("\n[Result 3b] Reconciliation Phase Diagram (l_cool/l_RMI vs chi_inf, 3D Spherical Shell, 128^3, N_ens=8, xi_mix=1.0, uniform ISM B0, dB/B0=2.0):")
    # Precompute diffused eta cubes at xi_mix=1.0 (DSA electrons diffused >= 1 l_corr)
    eta_cubes_1 = [build_diffused_eta_cube(bx, by, bz, tbl_fid, 40.0, 1, 1.0) for bx, by, bz, _ in cubes_128]
    phase_rows = []
    l_RMI_base = 0.04  # 4% of R_sh (e.g., ~0.08 pc for R_sh = 2 pc)
    for lcool_ratio in [0.25, 0.5, 1.0, 1.5, 2.5, 5.0, 100.0]:  # 100.0 = radio (uncooled)
        l_cool = lcool_ratio * l_RMI_base
        alpha_b = 0.5 if lcool_ratio > 20.0 else 0.75  # radio alpha=0.5, X-ray alpha~0.75-1.0
        row_p = {"l_cool_over_l_RMI": lcool_ratio, "alpha": alpha_b, "Pi_r_rim": {}}
        line = f"  l_cool/l_RMI={lcool_ratio:5.2f} (a={alpha_b:.2f}):"
        for chi_inf in [0.25, 1.2, 1.5, 1.8, 2.2, 2.8]:
            vals = []
            for (bx, by, bz, _), ec in zip(cubes_128, eta_cubes_1):
                Im, Qrm, QBm, UBm = raytrace_spherical_snr_stokes(
                    bx, by, bz, ec, tbl_fid["logMA_grid"], tbl_fid["mu_grid"], tbl_fid["eta_dsa"],
                    40.0, 1, 4.0, chi_inf, l_RMI_base, l_cool if lcool_ratio < 50 else 0.0,
                    0.85, alpha_b, 1, 64, 128, 2.0
                )
                vals.append(summarize_stokes_maps(Im, Qrm, QBm, UBm)["Pi_r_rim"])
            m = float(np.mean(vals))
            row_p["Pi_r_rim"][str(chi_inf)] = m
            line += f" chi={chi_inf:.1f}:{m*100:+5.1f}%"
        print(line)
        phase_rows.append(row_p)
    out["reconciliation_phase_diagram"] = phase_rows

    # -----------------------------------------------------------------------
    # 5. Five-Remnant Parameter-Range Sensitivity Test Against IXPE Young SNRs
    #    (Ferrazzoli et al. 2026, arXiv:2606.19979, Table 1 + Cited Literature R_sh)
    # -----------------------------------------------------------------------
    print("\n[Result 3c] Five-Remnant Parameter-Range Sensitivity Test (arXiv:2606.19979 Table 1 ranges + cited R_sh):")
    # Exact CGS / Parizot et al. (2006) advection-diffusion 4 keV synchrotron cooling length:
    #   E_gamma = 0.29 * (3/2) * (hbar * e * B_2 * sqrt(2/3) / (m_e c)) * gamma^2 = 4.0 keV
    #   t_syn = 6 pi m_e c / (sigma_T * B_2^2 * gamma),  l_adv = (u_s / 4) * t_syn,
    #   D_B = eta_B * c * (gamma m_e c^2) / (3 e B_2),   l_diff = sqrt(D_B * t_syn),
    #   l_cool = 0.5 * (l_adv + sqrt(l_adv^2 + 4 * l_diff^2)).
    # Input provenance:
    #   - From arXiv:2606.19979 Table 1: v_shock, n_0, Bohm factor eta, downstream field B_low,
    #     IXPE Rim PD and magnetic-field orientation (note Table 1 lists ranges, NOT single values,
    #     and does NOT list R_sh, deltaB/B0, or M_A0).
    #   - From cited primary observational papers: forward-shock radius R_sh (recorded per SNR below).
    #   - Hand-chosen illustrative model inputs (chosen by us): deltaB/B0, M_A0, and the added
    #     parametric downstream stretching profile (chi_inf = 2.10, l_RMI = 0.20 pc).
    e_esu = 4.80320425e-10
    me_cgs = 9.1093837015e-28
    c_cgs = 2.99792458e10
    hbar_cgs = 1.054571817e-27
    eV_erg = 1.602176634e-12
    sigma_T = 6.6524587321e-25
    pc_cm = 3.085677581491367e18
    E_gamma_keV = 4.0

    def parizot_lcool_pc(us_kms, B2_uG, E_keV=E_gamma_keV, eta_B=1.0):
        B_G = B2_uG * 1e-6
        E_erg = E_keV * 1e3 * eV_erg
        gamma_e = np.sqrt(E_erg / (0.29 * 1.5 * hbar_cgs * e_esu * B_G * np.sqrt(2.0 / 3.0) / (me_cgs * c_cgs)))
        t_syn_s = 6.0 * np.pi * me_cgs * c_cgs / (sigma_T * (B_G ** 2) * gamma_e)
        l_adv_pc = (us_kms * 1e5 / 4.0) * t_syn_s / pc_cm
        D_B = eta_B * (c_cgs * (gamma_e * me_cgs * c_cgs ** 2) / (3.0 * e_esu * B_G))
        l_diff_pc = np.sqrt(D_B * t_syn_s) / pc_cm
        l_cool = 0.5 * (l_adv_pc + np.sqrt(l_adv_pc ** 2 + 4.0 * l_diff_pc ** 2))
        return float(l_adv_pc), float(l_diff_pc), float(l_cool)

    def _compute_shell_eta(tbl_snr, ma0_e, dB_a):
        th0_nodes = np.linspace(0.05, 0.5 * np.pi - 0.05, 9)
        w_th = np.sin(th0_nodes); w_th /= np.sum(w_th)
        eta_s = 0.0; eta_r = 0.0; f60 = 0.0
        for th0, wt in zip(th0_nodes, w_th):
            r_a = analytical_turbulence_average(tbl_snr, MA_0=ma0_e, theta0=th0, deltaB_over_B0=dB_a, nb=100, nmu=100)
            eta_s += wt * r_a["avg_eta_dsa"]
            eta_r += wt * r_a["avg_eta_rel"]
            f60 += wt * r_a["avg_eta_dsa"] * r_a["frac_qperp60"]
        return float(eta_s), float(eta_r), float(f60 / max(eta_s, 1e-300))

    def _eval_band_pi(cubes_ecs, tbl_snr, ma0_e, chi_i, rsh, l_RMI_pc_v, l_cool_pc_v, alpha_b=0.75, R_in=0.85, N_los=320):
        l_RMI_sh = l_RMI_pc_v / rsh
        l_cool_sh = l_cool_pc_v / rsh if l_cool_pc_v > 0.0 else 0.0
        vals = []
        for (bx, by, bz), ec in cubes_ecs:
            Im, Qrm, QBm, UBm = raytrace_spherical_snr_stokes(
                bx, by, bz, ec, tbl_snr["logMA_grid"], tbl_snr["mu_grid"], tbl_snr["eta_dsa"],
                ma0_e, 1, 4.0, chi_i, l_RMI_sh, l_cool_sh, R_in, alpha_b, 1, 64, N_los, 2.0
            )
            vals.append(summarize_stokes_maps(Im, Qrm, QBm, UBm, r_rim_in=R_in, r_rim_out=0.995)["Pi_r_rim"])
        return float(np.mean(vals)), float(np.std(vals, ddof=1) / np.sqrt(len(vals)))

    ixpe_snrs = [
        {
            "snr": "Cas A",
            "u_fid": 5800.0, "u_range": (5800.0, 5800.0),
            "B_fid": 35.0,   "B_range": (25.0, 40.0),
            "eta_range": (1.0, 6.0), "n0_str": "0.99 +/- 0.3",
            "R_sh_pc": 2.5,
            "R_sh_source": "d = 3.4 kpc (Reed et al. 1995, ApJ 440, 706; Vink et al. 2022, arXiv:2206.06713), forward-shock angular radius 153 +/- 12 arcsec (~2.55', Gotthelf et al. 2001, ApJL 552, L39, astro-ph/0104161; cf. ~150'' in DeLaney & Rudnick 2003, astro-ph/0303399) -> 2.52 pc",
            "dB_B0": 4.0, "MA0_eff": 80.0, "chi_inf": 2.10,
            "obs_Pi": "4.5 +/- 1.0", "obs_orient": "Radial",
        },
        {
            "snr": "Tycho",
            "u_fid": 4600.0, "u_range": (4600.0, 4600.0),
            "B_fid": 35.0,   "B_range": (30.0, 40.0),
            "eta_range": (1.5, 2.5), "n0_str": "0.1-0.2",
            "R_sh_pc": 3.0,
            "R_sh_source": "theta_sh = 251'' (4.18', Warren et al. 2005, astro-ph/0507478) at d = 2.5-3.0 kpc (Tian & Leahy 2011, arXiv:1012.5673; cf. 2.8 kpc in Parizot et al. 2006) -> 3.04 pc at 2.5 kpc",
            "dB_B0": 2.5, "MA0_eff": 65.0, "chi_inf": 2.10,
            "obs_Pi": "12 +/- 2", "obs_orient": "Radial",
        },
        {
            "snr": "SN 1006 (NE)",
            "u_fid": 5000.0, "u_range": (5000.0, 5000.0),
            "B_fid": 22.0,   "B_range": (18.0, 26.0),
            "eta_range": (6.0, 18.0), "n0_str": "0.05-0.08",
            "R_sh_pc": 9.5,
            "R_sh_source": "d = 2.18 +/- 0.08 kpc (Winkler et al. 2003, astro-ph/0208415; Zhou et al. 2023, arXiv:2309.01879), diameter ~0.5 deg (theta_sh ~ 15') -> 9.51 pc",
            "dB_B0": 1.8, "MA0_eff": 70.0, "chi_inf": 2.10,
            "obs_Pi": "22.4 +/- 3.5", "obs_orient": "Radial",
        },
        {
            "snr": "SN 1006 (SW)",
            "u_fid": 5000.0, "u_range": (5000.0, 5000.0),
            "B_fid": 22.0,   "B_range": (15.0, 30.0),
            "eta_range": (9.0, 20.0), "n0_str": "0.05-0.16",
            "R_sh_pc": 9.5,
            "R_sh_source": "Same shell radius as SN 1006 (NE): d = 2.18 +/- 0.08 kpc, theta_sh ~ 15' (Winkler et al. 2003; Zhou et al. 2023; Zhou et al. 2025)",
            "dB_B0": 1.8, "MA0_eff": 70.0, "chi_inf": 2.10,
            "obs_Pi": "21.6 +/- 4.5", "obs_orient": "Radial",
        },
        {
            "snr": "RX J1713 (W)",
            "u_fid": 2200.0, "u_range": (1400.0, 2900.0),
            "B_fid": 60.0,   "B_range": (30.0, 100.0),
            "eta_range": (1.4, 8.6), "n0_str": "0.01-0.2",
            "R_sh_pc": 9.0,
            "R_sh_source": "d ~ 1.0 kpc (Fukui et al. 2003, PASJ 55, L61; Tsuji & Uchiyama 2016, arXiv:1609.07886; Ferrazzoli et al. 2024, arXiv:2405.07577), size 65'x55' / ~1 deg (Green 2019, arXiv:1907.02638) -> 8.7-9.5 pc",
            "dB_B0": 2.0, "MA0_eff": 35.0, "chi_inf": 2.10,
            "obs_Pi": "13.0 +/- 3.5", "obs_orient": "Tangential",
        },
        {
            "snr": "Vela Jr (NW)",
            "u_fid": 3000.0, "u_range": (3000.0, 3000.0),
            "B_fid": 55.0,   "B_range": (30.0, 80.0),
            "eta_range": (1.0, 1.0), "n0_str": "<= 0.01",
            "R_sh_pc": 12.0,
            "R_sh_source": "d ~ 0.75 kpc (Katsuda et al. 2008, ApJL 678, L35; Allen et al. 2015, arXiv:1410.7435: 0.5-1.0 kpc; Prokhorov et al. 2024, arXiv:2410.20582), diameter ~2 deg (theta_sh ~ 0.9-1.0 deg) -> 11.8-13.1 pc",
            "dB_B0": 2.0, "MA0_eff": 40.0, "chi_inf": 2.10,
            "obs_Pi": "16.4 +/- 5.2", "obs_orient": "Tangential",
        },
    ]

    l_RMI_pc = 0.20  # Hand-chosen shared parametric stretching length scale
    ixpe_rows = []
    # Cache lookup tables and 6-cube ensembles keyed by (u_s, dB_B0, MA0_eff) so SN 1006 NE/SW share work
    tbl_cache = {}
    cubes_cache = {}

    def get_tbl(us_v):
        if us_v not in tbl_cache:
            tbl_cache[us_v] = build_ssda_lookup_table(
                U_s_kms=us_v, beta_eq=0.10, ssda_model="compression_coupled",
                Nx_pde=160, Ny_pde=200, n_MA=28, n_mu=36
            )
        return tbl_cache[us_v]

    def get_cubes(us_v, dB_a, ma0_e):
        key = (us_v, dB_a, ma0_e)
        if key not in cubes_cache:
            tbl_s = get_tbl(us_v)
            ces = []
            for s_i in range(6):
                bx, by, bz, _ = generate_divfree_turbulence_3d(128, deltaB_rms=dB_a, seed=8200 + s_i)
                ec = build_diffused_eta_cube(bx, by, bz, tbl_s, ma0_e, 1, xi_mix=1.0)
                ces.append(((bx, by, bz), ec))
            cubes_cache[key] = ces
        return cubes_cache[key]

    for cfg in ixpe_snrs:
        name = cfg["snr"]
        us = cfg["u_fid"]; u_lo, u_hi = cfg["u_range"]
        b2 = cfg["B_fid"]; B_lo, B_hi = cfg["B_range"]
        e_lo, e_hi = cfg["eta_range"]
        rsh = cfg["R_sh_pc"]; dB_a = cfg["dB_B0"]; ma0_e = cfg["MA0_eff"]; chi_i = cfg["chi_inf"]

        tbl_snr = get_tbl(us)
        eta_shell, eta_rel_shell, f60_shell = _compute_shell_eta(tbl_snr, ma0_e, dB_a)
        cubes_fid = get_cubes(us, dB_a, ma0_e)

        # If u_s spans a range (RX J1713), also compute exact SSDA injection and cubes at u_lo and u_hi
        if u_lo != u_hi:
            tbl_lo = get_tbl(u_lo); cubes_lo = get_cubes(u_lo, dB_a, ma0_e)
            tbl_hi = get_tbl(u_hi); cubes_hi = get_cubes(u_hi, dB_a, ma0_e)
            eta_lo_v, eta_rel_lo_v, f60_lo_v = _compute_shell_eta(tbl_lo, ma0_e, dB_a)
            eta_hi_v, eta_rel_hi_v, f60_hi_v = _compute_shell_eta(tbl_hi, ma0_e, dB_a)
            eta_dsa_range = [min(eta_lo_v, eta_hi_v), max(eta_lo_v, eta_hi_v)]
            eta_rel_range = [min(eta_rel_lo_v, eta_rel_hi_v), max(eta_rel_lo_v, eta_rel_hi_v)]
        else:
            tbl_lo, cubes_lo = tbl_snr, cubes_fid
            tbl_hi, cubes_hi = tbl_snr, cubes_fid
            eta_dsa_range = [eta_shell, eta_shell]
            eta_rel_range = [eta_rel_shell, eta_rel_shell]

        # (A) Original single-point Bohm limit (eta_B = 1.0, fiducial u_s and B_2)
        l_adv_1, l_diff_1, l_cool_1 = parizot_lcool_pc(us, b2, E_keV=E_gamma_keV, eta_B=1.0)
        pi_x_1, se_x_1 = _eval_band_pi(cubes_fid, tbl_snr, ma0_e, chi_i, rsh, l_RMI_pc, l_cool_1, alpha_b=0.75)

        # (B) Full arXiv:2606.19979 Table 1 range: min-l_cool corner, midpoint (geom mean eta), max-l_cool corner
        _, _, l_cool_min = parizot_lcool_pc(u_lo, B_hi, E_keV=E_gamma_keV, eta_B=e_lo)
        u_mid = 0.5 * (u_lo + u_hi); B_mid = 0.5 * (B_lo + B_hi); e_mid = float(np.sqrt(e_lo * e_hi))
        _, _, l_cool_mid = parizot_lcool_pc(u_mid, B_mid, E_keV=E_gamma_keV, eta_B=e_mid)
        _, _, l_cool_max = parizot_lcool_pc(u_hi, B_lo, E_keV=E_gamma_keV, eta_B=e_hi)

        pi_x_min, se_x_min = _eval_band_pi(cubes_lo, tbl_lo, ma0_e, chi_i, rsh, l_RMI_pc, l_cool_min, alpha_b=0.75)
        pi_x_mid, se_x_mid = _eval_band_pi(cubes_fid, tbl_snr, ma0_e, chi_i, rsh, l_RMI_pc, l_cool_mid, alpha_b=0.75)
        pi_x_max, se_x_max = _eval_band_pi(cubes_hi, tbl_hi, ma0_e, chi_i, rsh, l_RMI_pc, l_cool_max, alpha_b=0.75)

        # (C) Radio (alpha = 0.50, uncooled)
        pi_rad, se_rad = _eval_band_pi(cubes_fid, tbl_snr, ma0_e, chi_i, rsh, l_RMI_pc, 0.0, alpha_b=0.50)

        if pi_x_min > 0.0 and pi_x_max > 0.0:
            sign_span = "Radial"
        elif pi_x_min < 0.0 and pi_x_max < 0.0:
            sign_span = "Tangential"
        else:
            sign_span = "Flips (T to R)"

        cons_zero_1 = bool(abs(pi_x_1) < 2.0 * se_x_1)
        print(f"  {name:14s} (M_A0={ma0_e:4.0f}, dB/B0={dB_a:.1f}, R_sh={rsh:4.1f} pc): "
              f"<eta_dsa>={eta_shell:.2e} (qperp>60={f60_shell*100:4.1f}%) | "
              f"eta=1: Pi_r={pi_x_1*100:+6.2f}+/-{se_x_1*100:.2f}% | "
              f"T1 range l_cool=[{l_cool_min:.3f},{l_cool_max:.3f}] pc -> "
              f"Pi_r=[{pi_x_min*100:+6.2f}%, mid {pi_x_mid*100:+6.2f}%, {pi_x_max*100:+6.2f}%] ({sign_span}) | "
              f"IXPE {cfg['obs_Pi']} ({cfg['obs_orient']})")

        ixpe_rows.append({
            "snr": name,
            "u_s_kms": us, "u_s_range_kms": [u_lo, u_hi],
            "B2_uG": b2, "B_low_range_uG": [B_lo, B_hi],
            "eta_B_range": [e_lo, e_hi], "n0_range_cm3": cfg["n0_str"],
            "R_sh_pc": rsh, "R_sh_source": cfg["R_sh_source"],
            "deltaB_B0": dB_a, "MA0_eff": ma0_e,
            "chosen_inputs_note": "deltaB_B0, MA0_eff, chi_inf, and l_RMI_pc are hand-chosen illustrative model inputs (not from arXiv:2606.19979 Table 1).",
            "chi_inf": chi_i, "E_gamma_keV": E_gamma_keV, "l_RMI_pc": l_RMI_pc,
            "eta_dsa_shell": eta_shell, "eta_dsa_range": eta_dsa_range,
            "eta_rel_5mc_shell": eta_rel_shell, "eta_rel_5mc_range": eta_rel_range,
            "frac_qperp60": f60_shell,
            "l_adv_eta1_pc": l_adv_1, "l_diff_eta1_pc": l_diff_1, "l_cool_eta1_pc": l_cool_1,
            "l_RMI_over_Rsh": l_RMI_pc / rsh, "l_cool_over_l_RMI_eta1": l_cool_1 / l_RMI_pc,
            "model_Xray_Pi_r_eta1": pi_x_1, "model_Xray_se_eta1": se_x_1,
            "consistent_with_zero_eta1": cons_zero_1,
            "l_cool_T1_min_pc": l_cool_min, "l_cool_T1_mid_pc": l_cool_mid, "l_cool_T1_max_pc": l_cool_max,
            "l_cool_over_l_RMI_T1_range": [l_cool_min / l_RMI_pc, l_cool_max / l_RMI_pc],
            "model_Xray_Pi_r_T1_min": pi_x_min, "model_Xray_se_T1_min": se_x_min,
            "model_Xray_Pi_r_T1_mid": pi_x_mid, "model_Xray_se_T1_mid": se_x_mid,
            "model_Xray_Pi_r_T1_max": pi_x_max, "model_Xray_se_T1_max": se_x_max,
            "model_Xray_sign_span": sign_span,
            "model_Radio_Pi_r": pi_rad, "model_Radio_se": se_rad,
            "IXPE_obs_PD_pct": cfg["obs_Pi"], "IXPE_obs_orient": cfg["obs_orient"],
        })
    out["ixpe_snr_benchmark"] = ixpe_rows

    # -----------------------------------------------------------------------
    # 5b. Dedicated Sensitivity Checks: 1D Table 1 Flips, Shared l_RMI Scan,
    #     and Uniform Hand-Chosen (deltaB/B0 = 2.0, M_A0 = 40) Comparison
    # -----------------------------------------------------------------------
    print("\n[Result 3d] 1D Single-Parameter Sensitivity Flips & Shared l_RMI Scan:")
    single_flips = []
    # RX J1713 1D Bohm-factor & B_low checks at u_s = 2200 km/s
    cubes_rxj = get_cubes(2200.0, 2.0, 35.0)
    tbl_rxj = get_tbl(2200.0)
    for label, B_v, eta_v in [
        ("RX J1713 (W): B=60 uG, eta=1.0 (orig)", 60.0, 1.0),
        ("RX J1713 (W): B=60 uG, eta=1.4 (T1 lo)", 60.0, 1.4),
        ("RX J1713 (W): B=60 uG, eta=8.6 (T1 hi)", 60.0, 8.6),
        ("RX J1713 (W): B=30 uG, eta=1.0 (T1 B lo)", 30.0, 1.0),
        ("RX J1713 (W): B=100 uG, eta=1.0 (T1 B hi)", 100.0, 1.0),
    ]:
        _, _, lc_v = parizot_lcool_pc(2200.0, B_v, E_keV=E_gamma_keV, eta_B=eta_v)
        px, sx = _eval_band_pi(cubes_rxj, tbl_rxj, 35.0, 2.10, 9.0, l_RMI_pc, lc_v, alpha_b=0.75)
        print(f"  {label:44s}: l_cool={lc_v:.3f} pc -> Pi_r={px*100:+6.2f}+/-{sx*100:.2f}%")
        single_flips.append({
            "case": label, "snr": "RX J1713 (W)", "u_s_kms": 2200.0, "B2_uG": B_v,
            "eta_B": eta_v, "l_cool_pc": lc_v, "model_Xray_Pi_r": px, "model_Xray_se": sx,
            "orient": "Radial" if px > 0 else "Tangential"
        })

    # Vela Jr 1D B_low checks at u_s = 3000 km/s, eta = 1.0
    cubes_vela = get_cubes(3000.0, 2.0, 40.0)
    tbl_vela = get_tbl(3000.0)
    for label, B_v in [
        ("Vela Jr (NW): B=30 uG, eta=1.0 (T1 B lo)", 30.0),
        ("Vela Jr (NW): B=55 uG, eta=1.0 (orig)", 55.0),
        ("Vela Jr (NW): B=80 uG, eta=1.0 (T1 B hi)", 80.0),
    ]:
        _, _, lc_v = parizot_lcool_pc(3000.0, B_v, E_keV=E_gamma_keV, eta_B=1.0)
        px, sx = _eval_band_pi(cubes_vela, tbl_vela, 40.0, 2.10, 12.0, l_RMI_pc, lc_v, alpha_b=0.75)
        print(f"  {label:44s}: l_cool={lc_v:.3f} pc -> Pi_r={px*100:+6.2f}+/-{sx*100:.2f}%")
        single_flips.append({
            "case": label, "snr": "Vela Jr (NW)", "u_s_kms": 3000.0, "B2_uG": B_v,
            "eta_B": 1.0, "l_cool_pc": lc_v, "model_Xray_Pi_r": px, "model_Xray_se": sx,
            "orient": "Radial" if px > 0 else "Tangential"
        })

    # Shared l_RMI scan across {0.15, 0.20, 0.30, 0.40} pc for the 5 remnants (using NE for SN 1006)
    l_rmi_scan = []
    scan_cfgs = [c for c in ixpe_snrs if c["snr"] != "SN 1006 (SW)"]
    for lrmi_v in [0.15, 0.20, 0.30, 0.40]:
        entry_l = {"l_RMI_pc": lrmi_v, "chi_inf": 2.10, "remnants": []}
        print(f"  Shared l_RMI = {lrmi_v:.2f} pc:")
        for cfg in scan_cfgs:
            us = cfg["u_fid"]; u_lo, u_hi = cfg["u_range"]
            B_lo, B_hi = cfg["B_range"]; e_lo, e_hi = cfg["eta_range"]
            rsh = cfg["R_sh_pc"]; dB_a = cfg["dB_B0"]; ma0_e = cfg["MA0_eff"]
            tbl_fid_c = get_tbl(us); cubes_fid_c = get_cubes(us, dB_a, ma0_e)
            tbl_lo_c = get_tbl(u_lo); cubes_lo_c = get_cubes(u_lo, dB_a, ma0_e)
            tbl_hi_c = get_tbl(u_hi); cubes_hi_c = get_cubes(u_hi, dB_a, ma0_e)
            _, _, lc_min = parizot_lcool_pc(u_lo, B_hi, E_keV=E_gamma_keV, eta_B=e_lo)
            _, _, lc_mid = parizot_lcool_pc(0.5 * (u_lo + u_hi), 0.5 * (B_lo + B_hi), E_keV=E_gamma_keV, eta_B=float(np.sqrt(e_lo * e_hi)))
            _, _, lc_max = parizot_lcool_pc(u_hi, B_lo, E_keV=E_gamma_keV, eta_B=e_hi)
            p_min, _ = _eval_band_pi(cubes_lo_c, tbl_lo_c, ma0_e, 2.10, rsh, lrmi_v, lc_min, alpha_b=0.75)
            p_mid, s_mid = _eval_band_pi(cubes_fid_c, tbl_fid_c, ma0_e, 2.10, rsh, lrmi_v, lc_mid, alpha_b=0.75)
            p_max, _ = _eval_band_pi(cubes_hi_c, tbl_hi_c, ma0_e, 2.10, rsh, lrmi_v, lc_max, alpha_b=0.75)
            print(f"    {cfg['snr']:14s} ({cfg['obs_orient']:10s}): [{p_min*100:+6.1f}%, mid {p_mid*100:+6.1f}+/-{s_mid*100:.1f}%, {p_max*100:+6.1f}%]")
            entry_l["remnants"].append({
                "snr": cfg["snr"], "obs_orient": cfg["obs_orient"],
                "Pi_r_T1_min": p_min, "Pi_r_T1_mid": p_mid, "se_T1_mid": s_mid, "Pi_r_T1_max": p_max
            })
        l_rmi_scan.append(entry_l)

    # Sensitivity to hand-chosen (deltaB/B0, M_A0): test a single uniform (deltaB/B0 = 2.0, M_A0 = 40) across all 5 SNRs
    uniform_check = []
    print("  Uniform hand-chosen (deltaB/B0 = 2.0, M_A0 = 40) sensitivity check (l_RMI = 0.20 pc, chi_inf = 2.10):")
    for cfg in scan_cfgs:
        us = cfg["u_fid"]; u_lo, u_hi = cfg["u_range"]
        B_lo, B_hi = cfg["B_range"]; e_lo, e_hi = cfg["eta_range"]
        rsh = cfg["R_sh_pc"]
        tbl_u = get_tbl(us)
        eta_u, eta_rel_u, f60_u = _compute_shell_eta(tbl_u, 40.0, 2.0)
        cubes_u = get_cubes(us, 2.0, 40.0)
        _, _, lc_min = parizot_lcool_pc(u_lo, B_hi, E_keV=E_gamma_keV, eta_B=e_lo)
        _, _, lc_mid = parizot_lcool_pc(0.5 * (u_lo + u_hi), 0.5 * (B_lo + B_hi), E_keV=E_gamma_keV, eta_B=float(np.sqrt(e_lo * e_hi)))
        _, _, lc_max = parizot_lcool_pc(u_hi, B_lo, E_keV=E_gamma_keV, eta_B=e_hi)
        p_min, _ = _eval_band_pi(cubes_u, tbl_u, 40.0, 2.10, rsh, l_RMI_pc, lc_min, alpha_b=0.75)
        p_mid, s_mid = _eval_band_pi(cubes_u, tbl_u, 40.0, 2.10, rsh, l_RMI_pc, lc_mid, alpha_b=0.75)
        p_max, _ = _eval_band_pi(cubes_u, tbl_u, 40.0, 2.10, rsh, l_RMI_pc, lc_max, alpha_b=0.75)
        print(f"    {cfg['snr']:14s}: <eta_dsa>={eta_u:.2e} | T1 Pi_r=[{p_min*100:+6.1f}%, mid {p_mid*100:+6.1f}+/-{s_mid*100:.1f}%, {p_max*100:+6.1f}%]")
        uniform_check.append({
            "snr": cfg["snr"], "deltaB_B0": 2.0, "MA0_eff": 40.0,
            "eta_dsa_shell": eta_u, "eta_rel_5mc_shell": eta_rel_u, "frac_qperp60": f60_u,
            "Pi_r_T1_min": p_min, "Pi_r_T1_mid": p_mid, "se_T1_mid": s_mid, "Pi_r_T1_max": p_max,
        })

    # Shell inner-radius / emitting-thickness sensitivity check (R_in = 0.70, 0.85, 0.93 at chi_inf=2.10, l_RMI=0.20 pc)
    r_in_check = []
    print("  Shell-thickness R_in sensitivity check (chi_inf = 2.10, l_RMI = 0.20 pc):")
    for r_in_v in [0.70, 0.85, 0.93]:
        entry_r = {"R_in": r_in_v, "remnants": []}
        print(f"    R_in = {r_in_v:.2f}:")
        for cfg in scan_cfgs:
            us = cfg["u_fid"]; u_lo, u_hi = cfg["u_range"]
            B_lo, B_hi = cfg["B_range"]; e_lo, e_hi = cfg["eta_range"]
            rsh = cfg["R_sh_pc"]; dB_a = cfg["dB_B0"]; ma0_e = cfg["MA0_eff"]
            tbl_fid_c = get_tbl(us); cubes_fid_c = get_cubes(us, dB_a, ma0_e)
            tbl_lo_c = get_tbl(u_lo); cubes_lo_c = get_cubes(u_lo, dB_a, ma0_e)
            tbl_hi_c = get_tbl(u_hi); cubes_hi_c = get_cubes(u_hi, dB_a, ma0_e)
            _, _, lc_min = parizot_lcool_pc(u_lo, B_hi, E_keV=E_gamma_keV, eta_B=e_lo)
            _, _, lc_mid = parizot_lcool_pc(0.5 * (u_lo + u_hi), 0.5 * (B_lo + B_hi), E_keV=E_gamma_keV, eta_B=float(np.sqrt(e_lo * e_hi)))
            _, _, lc_max = parizot_lcool_pc(u_hi, B_lo, E_keV=E_gamma_keV, eta_B=e_hi)
            p_min, _ = _eval_band_pi(cubes_lo_c, tbl_lo_c, ma0_e, 2.10, rsh, l_RMI_pc, lc_min, alpha_b=0.75, R_in=r_in_v)
            p_mid, s_mid = _eval_band_pi(cubes_fid_c, tbl_fid_c, ma0_e, 2.10, rsh, l_RMI_pc, lc_mid, alpha_b=0.75, R_in=r_in_v)
            p_max, _ = _eval_band_pi(cubes_hi_c, tbl_hi_c, ma0_e, 2.10, rsh, l_RMI_pc, lc_max, alpha_b=0.75, R_in=r_in_v)
            print(f"      {cfg['snr']:14s}: [{p_min*100:+6.1f}%, mid {p_mid*100:+6.1f}+/-{s_mid*100:.1f}%, {p_max*100:+6.1f}%]")
            entry_r["remnants"].append({
                "snr": cfg["snr"], "obs_orient": cfg["obs_orient"],
                "Pi_r_T1_min": p_min, "Pi_r_T1_mid": p_mid, "se_T1_mid": s_mid, "Pi_r_T1_max": p_max
            })
        r_in_check.append(entry_r)

    # IXPE band-center photon energy check (Cas A/Tycho 3-6 keV -> 4.5 keV; SN 1006/Vela Jr 2-4 keV -> 3.0 keV; RX J1713 2-5 keV -> 3.5 keV)
    band_E_map = {"Cas A": 4.5, "Tycho": 4.5, "SN 1006 (NE)": 3.0, "RX J1713 (W)": 3.5, "Vela Jr (NW)": 3.0}
    band_E_check = []
    print("  IXPE band-center photon energy check (Table 1 midpoint, vs 4.0 keV):")
    for cfg in scan_cfgs:
        us = cfg["u_fid"]; u_lo, u_hi = cfg["u_range"]
        B_lo, B_hi = cfg["B_range"]; e_lo, e_hi = cfg["eta_range"]
        rsh = cfg["R_sh_pc"]; dB_a = cfg["dB_B0"]; ma0_e = cfg["MA0_eff"]
        E_band = band_E_map[cfg["snr"]]
        tbl_fid_c = get_tbl(us); cubes_fid_c = get_cubes(us, dB_a, ma0_e)
        _, _, lc4 = parizot_lcool_pc(0.5 * (u_lo + u_hi), 0.5 * (B_lo + B_hi), E_keV=4.0, eta_B=float(np.sqrt(e_lo * e_hi)))
        _, _, lcE = parizot_lcool_pc(0.5 * (u_lo + u_hi), 0.5 * (B_lo + B_hi), E_keV=E_band, eta_B=float(np.sqrt(e_lo * e_hi)))
        p4, _ = _eval_band_pi(cubes_fid_c, tbl_fid_c, ma0_e, 2.10, rsh, l_RMI_pc, lc4, alpha_b=0.75)
        pE, _ = _eval_band_pi(cubes_fid_c, tbl_fid_c, ma0_e, 2.10, rsh, l_RMI_pc, lcE, alpha_b=0.75)
        print(f"    {cfg['snr']:14s}: E=4.0 keV -> {p4*100:+6.2f}% | E={E_band:.1f} keV -> {pE*100:+6.2f}% (diff={(pE-p4)*100:+.2f}%)")
        band_E_check.append({
            "snr": cfg["snr"], "E_band_keV": E_band, "l_cool_4keV_pc": lc4, "l_cool_Eband_pc": lcE,
            "Pi_r_4keV": p4, "Pi_r_Eband": pE, "diff_Pi_r": pE - p4
        })

    # 2D (chi_inf, l_RMI) global feasibility check at fiducial R_in = 0.85 (4x4 = 16 pairs)
    grid2d_rows = []
    any_box_ok = False
    any_mid_sign_ok = False
    print("  2D (chi_inf, l_RMI) global feasibility check at R_in = 0.85:")
    for chi_v in [1.5, 2.1, 2.8, 3.5]:
        for lrmi_v in [0.10, 0.15, 0.20, 0.30]:
            box_ok = True
            mid_sign_ok = True
            rem_res = {}
            for cfg in scan_cfgs:
                us = cfg["u_fid"]; u_lo, u_hi = cfg["u_range"]
                B_lo, B_hi = cfg["B_range"]; e_lo, e_hi = cfg["eta_range"]
                rsh = cfg["R_sh_pc"]; dB_a = cfg["dB_B0"]; ma0_e = cfg["MA0_eff"]
                tbl_fid_c = get_tbl(us); cubes_fid_c = get_cubes(us, dB_a, ma0_e)
                _, _, lc_mid = parizot_lcool_pc(0.5 * (u_lo + u_hi), 0.5 * (B_lo + B_hi), E_keV=E_gamma_keV, eta_B=float(np.sqrt(e_lo * e_hi)))
                pm, _ = _eval_band_pi(cubes_fid_c, tbl_fid_c, ma0_e, chi_v, rsh, lrmi_v, lc_mid, alpha_b=0.75, N_los=200)
                if cfg["obs_orient"] == "Radial":
                    _, _, lc_w = parizot_lcool_pc(u_lo, B_hi, E_keV=E_gamma_keV, eta_B=e_lo)
                    pw, _ = _eval_band_pi(get_cubes(u_lo, dB_a, ma0_e), get_tbl(u_lo), ma0_e, chi_v, rsh, lrmi_v, lc_w, alpha_b=0.75, N_los=200)
                    if pw <= 0.0: box_ok = False
                    if pm <= 0.0: mid_sign_ok = False
                else:
                    _, _, lc_w = parizot_lcool_pc(u_hi, B_lo, E_keV=E_gamma_keV, eta_B=e_hi)
                    pw, _ = _eval_band_pi(get_cubes(u_hi, dB_a, ma0_e), get_tbl(u_hi), ma0_e, chi_v, rsh, lrmi_v, lc_w, alpha_b=0.75, N_los=200)
                    if pw >= 0.0: box_ok = False
                    if pm >= 0.0: mid_sign_ok = False
                rem_res[cfg["snr"]] = {"Pi_r_mid": pm, "Pi_r_worst_T1": pw}
            if box_ok: any_box_ok = True
            if mid_sign_ok: any_mid_sign_ok = True
            grid2d_rows.append({"chi_inf": chi_v, "l_RMI_pc": lrmi_v, "box_ok": box_ok, "mid_sign_ok": mid_sign_ok, "remnants": rem_res})
    print(f"    2D grid (16 pairs, R_in=0.85): any_box_ok={any_box_ok}, any_mid_sign_ok={any_mid_sign_ok}")

    # Physical M_A comparison implied by Table 1's (v_shock, n_0, B_low) vs hand-chosen MA0_eff
    va_coeff = 2.1812  # km/s for B = 1 uG, n_p = 1 cm^-3
    n0_mid_map = {"Cas A": 0.99, "Tycho": 0.15, "SN 1006 (NE)": 0.065, "RX J1713 (W)": 0.05, "Vela Jr (NW)": 0.01}
    ma_implied = []
    for cfg in scan_cfgs:
        n0_m = n0_mid_map[cfg["snr"]]
        B_m = 0.5 * (cfg["B_range"][0] + cfg["B_range"][1])
        B1_rms = B_m / np.sqrt(11.0)
        ma_ism3 = cfg["u_fid"] / (va_coeff * 3.0 / np.sqrt(n0_m))
        ma_amp_rms = cfg["u_fid"] / (va_coeff * B1_rms / np.sqrt(n0_m))
        ma_implied.append({
            "snr": cfg["snr"], "n0_mid_cm3": n0_m, "B_low_mid_uG": B_m,
            "chosen_MA0_eff": cfg["MA0_eff"], "ISM_3uG_MA0": float(ma_ism3),
            "precursor_B1_rms_uG": float(B1_rms), "precursor_MA_rms": float(ma_amp_rms)
        })

    out["ixpe_table1_sensitivity_checks"] = {
        "single_param_flips": single_flips,
        "shared_l_RMI_scan": l_rmi_scan,
        "uniform_dB2_MA40_check": uniform_check,
        "shell_thickness_R_in_check": r_in_check,
        "ixpe_band_energy_check": band_E_check,
        "global_2d_feasibility_R_in_0p85": {
            "any_box_ok": any_box_ok, "any_mid_sign_ok": any_mid_sign_ok, "grid": grid2d_rows
        },
        "table1_implied_MA_comparison": ma_implied,
    }

    out_path = os.path.join(SCRIPT_DIR, "stage3_synchrotron_reconciliation.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nStage 3 completed in {time.time()-t0:.1f}s -> {out_path}")


if __name__ == "__main__":
    run_stage3()
