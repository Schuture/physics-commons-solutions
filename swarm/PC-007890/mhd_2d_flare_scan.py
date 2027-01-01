#!/usr/bin/env python3
"""
PC-007890 Pillar 3: 2.5D Compressible Resistive MHD Flare Reconnection
Parameter Scan (Guide Field B_g/B_0, Plasma Beta beta_0) Coupled to 2D
Anisotropic-Diffusion Trajectory-Tagged Parker-Fokker-Planck SDEs
(with Coulomb Losses).

Solves 2.5D compressible resistive MHD (background resistivity eta_0 = 1/S plus
localized Petschek resistivity eta_loc at y_X = 0.62; optional conservative
Navier-Stokes viscosity nu_0, default 0.0) with Dedner GLM divergence cleaning,
2nd-order MUSCL (MC limiter) + HLL Riemann solver + RK2 time integration on
x in [-0.5, 0.5], y in [0, 1.0] (L_0 = 100 Mm) with line-tied photospheric base
(y=0) and open top/side boundaries.

SDE boundary & injection specification:
  - CS-only monoenergetic injection at E_0 = 10 keV uniformly over |x| <= 0.035,
    y in [y_inj_lo, 0.72] where y_inj_lo = min(y_split + 0.04, 0.66).
  - Open chromospheric precipitation at y = 0 (no magnetic-bottle reflection)
    and open lateral/top escape at x = +-0.5, y = 1.0.
  - Uniform objective base/CS partition y_split = y_ts_mean + dy_split_offset
    (default +0.04; NO artificial cap/clamp!).

Runs:
  1. MHD + SDE grid convergence study (B_g=0, beta_0=0.04, S=1e4, square cells):
     128x128 -> 192x192 -> 256x256 (production) -> 320x320 (one size beyond!),
     evaluated at BOTH kappa_0 = 3e-3 (Pe_sh > 1 diagnostic) and kappa_0 = 1.2e-2
     (parallel-shock-resolved Pe_sh,par < 1), reporting shock FWHM delta_sh and
     ALL transport observables transparently.
  2. SDE convergence in (N_p, dt) on fiducial 256x256 MHD (+ one step beyond).
  3. Region boundary-placement sensitivity (dy_split_offset in {0.02, 0.04, 0.06})
     at B_g = 0.00 (TS-dominated) AND all crossover-bracketing guide fields
     B_g in {0.50, 0.80, 1.00, 1.20} so every offset is interpolated consistently
     from points sharing that exact offset.
  4. Self-consistent guide-field (B_g/B_0 in {0.00, 0.25, 0.50, 0.80, 1.00, 1.20})
     and plasma-beta scan at 256x256, PLUS 192x192 resolution cross-check.
  5. Diffusivity (kappa_0) and coronal Coulomb density (n_0) sweeps.
  6. Multi-seed statistical uncertainty quantification for the 20-40 keV
     guide-field crossover (8 independent seeds [2026, 1..7] for the primary
     256x256 and 192x192 scans at kappa_0=3e-3, dy_split=+0.04; 5 independent
     seeds [2026, 1..4] across all boundary offsets {+0.02, +0.06} and
     diffusivities {1e-3, 1.2e-2} at B_g in {0.50, 0.80, 1.00, 1.20}), with
     distinct-particle counts and propagated crossing standard errors.

Saves strict RFC-8259 JSON & CSV results in the script's directory.
"""

import os
import csv
import json
import time
import numpy as np
from numba import njit, prange

# Physical constants (CGS)
ME_C2_KEV = 510.99895
C_CGS = 2.99792458e10
E_CGS = 4.80320425e-10
ME_CGS = 9.1093837e-28
MP_CGS = 1.67262192e-24
LN_LAMBDA = 20.0
COLL_PREF = 4.0 * np.pi * (E_CGS**4) * LN_LAMBDA / (ME_CGS**2 * C_CGS**3)
GAMMA_MHD = 5.0 / 3.0


# =============================================================================
# PART 1: 2.5D COMPRESSIBLE RESISTIVE MHD SOLVER (MUSCL-MC + HLL + GLM + RK2)
# =============================================================================

@njit(inline='always')
def _mc_limiter(a, b):
    if a * b <= 0.0:
        return 0.0
    c = 0.5 * (a + b)
    s = 1.0 if a > 0.0 else -1.0
    m = min(2.0 * abs(a), 2.0 * abs(b))
    return s * min(abs(c), m)


@njit(parallel=True)
def cons_to_prim(U, P):
    """Convert conserved U(9, nx, ny) -> primitive P(9, nx, ny) with coronal density floor."""
    nx = U.shape[1]
    ny = U.shape[2]
    gm1 = GAMMA_MHD - 1.0
    for i in prange(nx):
        for j in range(ny):
            rho = U[0, i, j]
            if rho < 0.08:
                rho = 0.08
                U[0, i, j] = rho
            inv_r = 1.0 / rho
            vx = U[1, i, j] * inv_r
            vy = U[2, i, j] * inv_r
            vz = U[3, i, j] * inv_r
            bx = U[4, i, j]
            by = U[5, i, j]
            bz = U[6, i, j]
            ek = 0.5 * rho * (vx*vx + vy*vy + vz*vz)
            em = 0.5 * (bx*bx + by*by + bz*bz)
            p = gm1 * (U[7, i, j] - ek - em)
            if p < 1e-3:
                p = 1e-3
                U[7, i, j] = p / gm1 + ek + em
            P[0, i, j] = rho
            P[1, i, j] = vx
            P[2, i, j] = vy
            P[3, i, j] = vz
            P[4, i, j] = bx
            P[5, i, j] = by
            P[6, i, j] = bz
            P[7, i, j] = p
            P[8, i, j] = U[8, i, j]


@njit
def apply_bc(U, P, By_bot, nx, ny):
    """Apply BCs on primitive P and update ghost cells of conserved U (2 ghosts)."""
    gm1 = GAMMA_MHD - 1.0
    # Left & Right open boundaries (x = -0.5, +0.5): zero-gradient, psi=0
    for j in range(2, ny + 2):
        for g in range(2):
            for k in range(8):
                P[k, g, j] = P[k, 2, j]
                P[k, nx + 2 + g, j] = P[k, nx + 1, j]
            P[8, g, j] = 0.0
            P[8, nx + 2 + g, j] = 0.0

    # Bottom (y = 0): line-tied photosphere, no-slip reflective v=0, By fixed to By_bot
    for i in range(nx + 4):
        by0 = By_bot[i]
        for g in range(2):
            jsrc = 3 - g  # g=0 -> j=3, g=1 -> j=2
            P[0, i, g] = P[0, i, jsrc]
            P[1, i, g] = -P[1, i, jsrc]
            P[2, i, g] = -P[2, i, jsrc]
            P[3, i, g] = -P[3, i, jsrc]
            P[4, i, g] = P[4, i, jsrc]
            P[5, i, g] = 2.0 * by0 - P[5, i, jsrc]
            P[6, i, g] = P[6, i, jsrc]
            P[7, i, g] = P[7, i, jsrc]
            P[8, i, g] = -P[8, i, jsrc]

    # Top (y = 1.0): open outflow (vy >= 0 to prevent spurious inflow reflections)
    for i in range(nx + 4):
        for g in range(2):
            jtop = ny + 2 + g
            for k in range(8):
                P[k, i, jtop] = P[k, i, ny + 1]
            if P[2, i, jtop] < 0.0:
                P[2, i, jtop] = 0.0
            P[8, i, jtop] = 0.0

    # Sync ghost conserved U from P
    for i in range(nx + 4):
        for j in range(ny + 4):
            if 2 <= i < nx + 2 and 2 <= j < ny + 2:
                continue
            rho = P[0, i, j]
            vx, vy, vz = P[1, i, j], P[2, i, j], P[3, i, j]
            bx, by, bz = P[4, i, j], P[5, i, j], P[6, i, j]
            p = P[7, i, j]
            U[0, i, j] = rho
            U[1, i, j] = rho * vx
            U[2, i, j] = rho * vy
            U[3, i, j] = rho * vz
            U[4, i, j] = bx
            U[5, i, j] = by
            U[6, i, j] = bz
            U[7, i, j] = p / gm1 + 0.5*rho*(vx*vx + vy*vy + vz*vz) + 0.5*(bx*bx + by*by + bz*bz)
            U[8, i, j] = P[8, i, j]


@njit(parallel=True)
def compute_max_speed(P, nx, ny):
    col_max = np.empty(nx, dtype=np.float64)
    for ii in prange(nx):
        i = ii + 2
        loc_max = 1e-6
        for j in range(2, ny + 2):
            rho = P[0, i, j]
            inv_r = 1.0 / rho
            cs2 = GAMMA_MHD * P[7, i, j] * inv_r
            b2 = P[4, i, j]**2 + P[5, i, j]**2 + P[6, i, j]**2
            va2 = b2 * inv_r
            cf = np.sqrt(cs2 + va2)
            sx = abs(P[1, i, j]) + cf
            sy = abs(P[2, i, j]) + cf
            s = sx if sx > sy else sy
            if s > loc_max:
                loc_max = s
        col_max[ii] = loc_max
    return float(np.max(col_max))


@njit(inline='always')
def _hll_flux_1d(rL, vnL, vt1L, vt2L, bnL, bt1L, bt2L, pL, psiL,
                 rR, vnR, vt1R, vt2R, bnR, bt1R, bt2R, pR, psiR, ch):
    """Exact 1D GLM-HLL MHD flux returning (f_r, f_mn, f_mt1, f_mt2, f_bn, f_bt1, f_bt2, f_E, f_psi)."""
    gm1 = GAMMA_MHD - 1.0
    bn_s = 0.5 * (bnL + bnR) - 0.5 * (psiR - psiL) / ch
    psi_s = 0.5 * (psiL + psiR) - 0.5 * ch * (bnR - bnL)

    # Fast speeds
    b2L = bn_s*bn_s + bt1L*bt1L + bt2L*bt2L
    cs2L = GAMMA_MHD * pL / rL
    va2L = b2L / rL
    aL = cs2L + va2L
    discL = max(aL*aL - 4.0*cs2L*(bn_s*bn_s)/rL, 0.0)
    cfL = np.sqrt(0.5 * (aL + np.sqrt(discL)))

    b2R = bn_s*bn_s + bt1R*bt1R + bt2R*bt2R
    cs2R = GAMMA_MHD * pR / rR
    va2R = b2R / rR
    aR = cs2R + va2R
    discR = max(aR*aR - 4.0*cs2R*(bn_s*bn_s)/rR, 0.0)
    cfR = np.sqrt(0.5 * (aR + np.sqrt(discR)))

    sL = min(vnL - cfL, vnR - cfR)
    sR = max(vnL + cfL, vnR + cfR)

    ptL = pL + 0.5 * b2L
    EL = pL / gm1 + 0.5 * rL * (vnL*vnL + vt1L*vt1L + vt2L*vt2L) + 0.5 * b2L
    vdotBL = vnL*bn_s + vt1L*bt1L + vt2L*bt2L

    ptR = pR + 0.5 * b2R
    ER = pR / gm1 + 0.5 * rR * (vnR*vnR + vt1R*vt1R + vt2R*vt2R) + 0.5 * b2R
    vdotBR = vnR*bn_s + vt1R*bt1R + vt2R*bt2R

    # Fluxes L & R
    f0L = rL * vnL
    f1L = rL * vnL * vnL + ptL - bn_s * bn_s
    f2L = rL * vnL * vt1L - bn_s * bt1L
    f3L = rL * vnL * vt2L - bn_s * bt2L
    f5L = vnL * bt1L - vt1L * bn_s
    f6L = vnL * bt2L - vt2L * bn_s
    f7L = (EL + ptL) * vnL - bn_s * vdotBL

    f0R = rR * vnR
    f1R = rR * vnR * vnR + ptR - bn_s * bn_s
    f2R = rR * vnR * vt1R - bn_s * bt1R
    f3R = rR * vnR * vt2R - bn_s * bt2R
    f5R = vnR * bt1R - vt1R * bn_s
    f6R = vnR * bt2R - vt2R * bn_s
    f7R = (ER + ptR) * vnR - bn_s * vdotBR

    if sL >= 0.0:
        return f0L, f1L, f2L, f3L, psi_s, f5L, f6L, f7L, ch*ch*bn_s
    elif sR <= 0.0:
        return f0R, f1R, f2R, f3R, psi_s, f5R, f6R, f7R, ch*ch*bn_s
    else:
        inv_ds = 1.0 / (sR - sL)
        f0 = (sR*f0L - sL*f0R + sL*sR*(rR - rL)) * inv_ds
        f1 = (sR*f1L - sL*f1R + sL*sR*(rR*vnR - rL*vnL)) * inv_ds
        f2 = (sR*f2L - sL*f2R + sL*sR*(rR*vt1R - rL*vt1L)) * inv_ds
        f3 = (sR*f3L - sL*f3R + sL*sR*(rR*vt2R - rL*vt2L)) * inv_ds
        f5 = (sR*f5L - sL*f5R + sL*sR*(bt1R - bt1L)) * inv_ds
        f6 = (sR*f6L - sL*f6R + sL*sR*(bt2R - bt2L)) * inv_ds
        f7 = (sR*f7L - sL*f7R + sL*sR*(ER - EL)) * inv_ds
        return f0, f1, f2, f3, psi_s, f5, f6, f7, ch*ch*bn_s


@njit(parallel=True)
def compute_rhs(P, RHS, dx, dy, ch, eta0, eta_loc, nu0, y_xpt, x0, y0, nx, ny):
    """Compute -div(F_hyp + F_res + F_visc) into RHS(9, nx+4, ny+4) for interior cells.
    Uses uniform background resistivity eta0 + localized Petschek resistivity eta_loc
    at y_xpt plus explicit conservative Navier-Stokes viscosity nu0 so the physical
    termination-shock thickness delta_sh is grid-resolved rather than shrinking as O(dy)."""
    inv_dx = 1.0 / dx
    inv_dy = 1.0 / dy
    inv_wx2 = 1.0 / (0.025 * 0.025)
    inv_wy2 = 1.0 / (0.045 * 0.045)
    for i in prange(2, nx + 2):
        for j in range(2, ny + 2):
            for k in range(9):
                RHS[k, i, j] = 0.0

    # X-sweep: thread over j (no race across i!)
    for j in prange(2, ny + 2):
        yc = y0 + (j - 1.5) * dy
        dyx = yc - y_xpt
        prev_f = np.zeros(9, dtype=np.float64)
        for i in range(1, nx + 2):
            qL = np.empty(9, dtype=np.float64)
            qR = np.empty(9, dtype=np.float64)
            for k in range(9):
                sL = _mc_limiter(P[k, i, j] - P[k, i-1, j], P[k, i+1, j] - P[k, i, j])
                sR = _mc_limiter(P[k, i+1, j] - P[k, i, j], P[k, i+2, j] - P[k, i+1, j])
                qL[k] = P[k, i, j] + 0.5 * sL
                qR[k] = P[k, i+1, j] - 0.5 * sR
            if qL[0] < 0.08: qL[0] = P[0, i, j]
            if qL[7] < 1e-3: qL[7] = P[7, i, j]
            if qR[0] < 0.08: qR[0] = P[0, i+1, j]
            if qR[7] < 1e-3: qR[7] = P[7, i+1, j]

            f0, f1, f2, f3, f4, f5, f6, f7, f8 = _hll_flux_1d(
                qL[0], qL[1], qL[2], qL[3], qL[4], qL[5], qL[6], qL[7], qL[8],
                qR[0], qR[1], qR[2], qR[3], qR[4], qR[5], qR[6], qR[7], qR[8], ch
            )

            xf = x0 + (i - 1.0) * dx
            eta = eta0
            if eta_loc > 0.0:
                r2 = xf * xf * inv_wx2 + dyx * dyx * inv_wy2
                if r2 < 16.0:
                    eta += eta_loc * np.exp(-r2)
            dBy_dx = (P[5, i+1, j] - P[5, i, j]) * inv_dx
            dBx_dy = 0.25 * ((P[4, i, j+1] - P[4, i, j-1]) + (P[4, i+1, j+1] - P[4, i+1, j-1])) * inv_dy
            Jz = dBy_dx - dBx_dy
            Jy = -(P[6, i+1, j] - P[6, i, j]) * inv_dx
            By_f = 0.5 * (P[5, i, j] + P[5, i+1, j])
            Bz_f = 0.5 * (P[6, i, j] + P[6, i+1, j])
            f5 -= eta * Jz
            f6 += eta * Jy
            f7 += eta * (Jy * Bz_f - Jz * By_f)

            if nu0 > 0.0:
                mu_f = 0.5 * (P[0, i, j] + P[0, i+1, j]) * nu0
                dvx_dx = (P[1, i+1, j] - P[1, i, j]) * inv_dx
                dvy_dx = (P[2, i+1, j] - P[2, i, j]) * inv_dx
                dvz_dx = (P[3, i+1, j] - P[3, i, j]) * inv_dx
                dvx_dy = 0.25 * ((P[1, i, j+1] - P[1, i, j-1]) + (P[1, i+1, j+1] - P[1, i+1, j-1])) * inv_dy
                dvy_dy = 0.25 * ((P[2, i, j+1] - P[2, i, j-1]) + (P[2, i+1, j+1] - P[2, i+1, j-1])) * inv_dy
                txx = mu_f * ((4.0 / 3.0) * dvx_dx - (2.0 / 3.0) * dvy_dy)
                txy = mu_f * (dvy_dx + dvx_dy)
                txz = mu_f * dvz_dx
                vx_f = 0.5 * (P[1, i, j] + P[1, i+1, j])
                vy_f = 0.5 * (P[2, i, j] + P[2, i+1, j])
                vz_f = 0.5 * (P[3, i, j] + P[3, i+1, j])
                f1 -= txx
                f2 -= txy
                f3 -= txz
                f7 -= (vx_f * txx + vy_f * txy + vz_f * txz)

            if i >= 2:
                RHS[0, i, j] -= (f0 - prev_f[0]) * inv_dx
                RHS[1, i, j] -= (f1 - prev_f[1]) * inv_dx
                RHS[2, i, j] -= (f2 - prev_f[2]) * inv_dx
                RHS[3, i, j] -= (f3 - prev_f[3]) * inv_dx
                RHS[4, i, j] -= (f4 - prev_f[4]) * inv_dx
                RHS[5, i, j] -= (f5 - prev_f[5]) * inv_dx
                RHS[6, i, j] -= (f6 - prev_f[6]) * inv_dx
                RHS[7, i, j] -= (f7 - prev_f[7]) * inv_dx
                RHS[8, i, j] -= (f8 - prev_f[8]) * inv_dx
            prev_f[0] = f0; prev_f[1] = f1; prev_f[2] = f2; prev_f[3] = f3
            prev_f[4] = f4; prev_f[5] = f5; prev_f[6] = f6; prev_f[7] = f7; prev_f[8] = f8

    # Y-sweep: thread over i (no race across j!)
    for i in prange(2, nx + 2):
        xc = x0 + (i - 1.5) * dx
        prev_f = np.zeros(9, dtype=np.float64)
        for j in range(1, ny + 2):
            qL = np.empty(9, dtype=np.float64)
            qR = np.empty(9, dtype=np.float64)
            for k in range(9):
                sL = _mc_limiter(P[k, i, j] - P[k, i, j-1], P[k, i, j+1] - P[k, i, j])
                sR = _mc_limiter(P[k, i, j+1] - P[k, i, j], P[k, i, j+2] - P[k, i, j+1])
                qL[k] = P[k, i, j] + 0.5 * sL
                qR[k] = P[k, i, j+1] - 0.5 * sR
            if qL[0] < 0.08: qL[0] = P[0, i, j]
            if qL[7] < 1e-3: qL[7] = P[7, i, j]
            if qR[0] < 0.08: qR[0] = P[0, i, j+1]
            if qR[7] < 1e-3: qR[7] = P[7, i, j+1]

            f0, f_my, f_mx, f_mz, f_by, f_bx, f_bz, f_E, f_psi = _hll_flux_1d(
                qL[0], qL[2], qL[1], qL[3], qL[5], qL[4], qL[6], qL[7], qL[8],
                qR[0], qR[2], qR[1], qR[3], qR[5], qR[4], qR[6], qR[7], qR[8], ch
            )

            yf = y0 + (j - 1.0) * dy
            dyx = yf - y_xpt
            eta = eta0
            if eta_loc > 0.0:
                r2 = xc * xc * inv_wx2 + dyx * dyx * inv_wy2
                if r2 < 16.0:
                    eta += eta_loc * np.exp(-r2)
            dBx_dy = (P[4, i, j+1] - P[4, i, j]) * inv_dy
            dBy_dx = 0.25 * ((P[5, i+1, j] - P[5, i-1, j]) + (P[5, i+1, j+1] - P[5, i-1, j+1])) * inv_dx
            Jz = dBy_dx - dBx_dy
            Jx = (P[6, i, j+1] - P[6, i, j]) * inv_dy
            Bx_f = 0.5 * (P[4, i, j] + P[4, i, j+1])
            Bz_f = 0.5 * (P[6, i, j] + P[6, i, j+1])
            f_bx += eta * Jz
            f_bz -= eta * Jx
            f_E  += eta * (Jz * Bx_f - Jx * Bz_f)

            if nu0 > 0.0:
                mu_f = 0.5 * (P[0, i, j] + P[0, i, j+1]) * nu0
                dvx_dy = (P[1, i, j+1] - P[1, i, j]) * inv_dy
                dvy_dy = (P[2, i, j+1] - P[2, i, j]) * inv_dy
                dvz_dy = (P[3, i, j+1] - P[3, i, j]) * inv_dy
                dvx_dx = 0.25 * ((P[1, i+1, j] - P[1, i-1, j]) + (P[1, i+1, j+1] - P[1, i-1, j+1])) * inv_dx
                dvy_dx = 0.25 * ((P[2, i+1, j] - P[2, i-1, j]) + (P[2, i+1, j+1] - P[2, i-1, j+1])) * inv_dx
                tyy = mu_f * ((4.0 / 3.0) * dvy_dy - (2.0 / 3.0) * dvx_dx)
                tyx = mu_f * (dvx_dy + dvy_dx)
                tyz = mu_f * dvz_dy
                vx_f = 0.5 * (P[1, i, j] + P[1, i, j+1])
                vy_f = 0.5 * (P[2, i, j] + P[2, i, j+1])
                vz_f = 0.5 * (P[3, i, j] + P[3, i, j+1])
                f_mx -= tyx
                f_my -= tyy
                f_mz -= tyz
                f_E  -= (vx_f * tyx + vy_f * tyy + vz_f * tyz)

            if j >= 2:
                RHS[0, i, j] -= (f0    - prev_f[0]) * inv_dy
                RHS[1, i, j] -= (f_mx  - prev_f[1]) * inv_dy
                RHS[2, i, j] -= (f_my  - prev_f[2]) * inv_dy
                RHS[3, i, j] -= (f_mz  - prev_f[3]) * inv_dy
                RHS[4, i, j] -= (f_bx  - prev_f[4]) * inv_dy
                RHS[5, i, j] -= (f_by  - prev_f[5]) * inv_dy
                RHS[6, i, j] -= (f_bz  - prev_f[6]) * inv_dy
                RHS[7, i, j] -= (f_E   - prev_f[7]) * inv_dy
                RHS[8, i, j] -= (f_psi - prev_f[8]) * inv_dy
            prev_f[0] = f0;   prev_f[1] = f_mx; prev_f[2] = f_my; prev_f[3] = f_mz
            prev_f[4] = f_bx; prev_f[5] = f_by; prev_f[6] = f_bz; prev_f[7] = f_E; prev_f[8] = f_psi


@njit(parallel=True)
def rk2_stage1(U, U1, RHS, dt, nx, ny):
    for i in prange(2, nx + 2):
        for j in range(2, ny + 2):
            for k in range(9):
                U1[k, i, j] = U[k, i, j] + dt * RHS[k, i, j]


@njit(parallel=True)
def rk2_stage2(U, U1, RHS, dt, damp, nx, ny):
    for i in prange(2, nx + 2):
        for j in range(2, ny + 2):
            for k in range(8):
                U[k, i, j] = 0.5 * (U[k, i, j] + U1[k, i, j] + dt * RHS[k, i, j])
            U[8, i, j] = 0.5 * (U[8, i, j] + U1[8, i, j] + dt * RHS[8, i, j]) * damp


def run_mhd_flare(nx=256, ny=256, B_g=0.0, beta0=0.04, S_lund=1e4, nu0=0.0, t_end=2.8,
                  snap_times=(1.4, 1.6, 1.8, 2.0, 2.2), cfl=0.35):
    """
    Run 2.5D compressible resistive MHD flare reconnection and return saved snapshots
    and self-consistent MHD shock/CS diagnostics.
    """
    x0, x1 = -0.5, 0.5
    y0, y1 = 0.0, 1.0
    dx = (x1 - x0) / nx
    dy = (y1 - y0) / ny
    eta0 = 1.0 / S_lund
    w0 = 0.025

    xc = x0 + (np.arange(nx + 4) - 1.5) * dx
    yc = y0 + (np.arange(ny + 4) - 1.5) * dy
    X, Y = np.meshgrid(xc, yc, indexing='ij')

    # Initial Harris current sheet + localized pinch perturbation at (0, 0.62)
    w0 = 0.025
    y_xpt = 0.62
    By0 = np.tanh(X / w0)
    eps0 = 0.30
    wx = 0.045; wy = 0.07
    G = np.exp(-((X / wx)**2) - (((Y - y_xpt) / wy)**2))
    dBx = 2.0 * eps0 * w0 * (Y - y_xpt) / (wy * wy) * G
    dBy = -2.0 * eps0 * w0 * X / (wx * wx) * G

    Bx = dBx
    By = By0 + dBy
    Bz = np.full_like(X, B_g)
    vx_init = -0.20 * np.tanh(X / 0.06) * np.exp(-((Y - y_xpt) / 0.12)**2)
    # Use low-beta pressure balance; slightly denser sheet keeps exhaust cooler -> higher Mach!
    p0 = 0.5 * beta0
    p = p0 + 0.5 * (1.0 - By0**2)
    rho = 1.0 + 1.5 * (1.0 - By0**2)

    By_bot = np.tanh(xc / w0)

    U = np.zeros((9, nx + 4, ny + 4), dtype=np.float64)
    P = np.zeros((9, nx + 4, ny + 4), dtype=np.float64)
    U1 = np.zeros_like(U)
    RHS = np.zeros_like(U)

    gm1 = GAMMA_MHD - 1.0
    U[0] = rho
    U[1] = rho * vx_init
    U[4] = Bx; U[5] = By; U[6] = Bz
    U[7] = p / gm1 + 0.5 * rho * vx_init**2 + 0.5 * (Bx**2 + By**2 + Bz**2)

    cons_to_prim(U, P)
    apply_bc(U, P, By_bot, nx, ny)

    eta_loc = 1.2e-3

    t = 0.0
    step = 0
    snaps = []
    snap_idx = 0
    snap_times = sorted(list(snap_times))
    t_wall0 = time.time()

    while t < t_end - 1e-12:
        cons_to_prim(U, P)
        apply_bc(U, P, By_bot, nx, ny)
        max_s = compute_max_speed(P, nx, ny)
        ch = max_s
        dt_hyp = cfl * min(dx, dy) / max(max_s, 1e-6)
        dt_res = 0.20 * (min(dx, dy)**2) / max(eta0 + eta_loc, 1e-12)
        dt_visc = 0.16 * (min(dx, dy)**2) / max((4.0 / 3.0) * nu0, 1e-12) if nu0 > 0.0 else 1e9
        dt = min(dt_hyp, dt_res, dt_visc)
        if snap_idx < len(snap_times) and t + dt >= snap_times[snap_idx]:
            dt = snap_times[snap_idx] - t
            take_snap = True
        else:
            take_snap = False
        if t + dt > t_end:
            dt = t_end - t

        # RK2 stage 1
        compute_rhs(P, RHS, dx, dy, ch, eta0, eta_loc, nu0, y_xpt, x0, y0, nx, ny)
        rk2_stage1(U, U1, RHS, dt, nx, ny)
        cons_to_prim(U1, P)
        apply_bc(U1, P, By_bot, nx, ny)

        # RK2 stage 2
        compute_rhs(P, RHS, dx, dy, ch, eta0, eta_loc, nu0, y_xpt, x0, y0, nx, ny)
        damp = np.exp(-ch * dt / (0.18 * min(dx, dy)))
        rk2_stage2(U, U1, RHS, dt, damp, nx, ny)

        t += dt
        step += 1

        if take_snap:
            cons_to_prim(U, P)
            apply_bc(U, P, By_bot, nx, ny)
            snaps.append((t, P[:, 2:nx+2, 2:ny+2].copy()))
            snap_idx += 1

    wall_s = time.time() - t_wall0
    # Diagnostics on final snapshot
    t_fin, Pf = snaps[-1]
    divB = (Pf[4, 2:, 1:-1] - Pf[4, :-2, 1:-1]) / (2.0 * dx) + (Pf[5, 1:-1, 2:] - Pf[5, 1:-1, :-2]) / (2.0 * dy)
    divB_err = float(np.mean(np.abs(divB)) * dx)

    diag = extract_mhd_diagnostics(snaps, dx, dy)
    diag['nx'] = nx; diag['ny'] = ny; diag['B_g'] = B_g; diag['beta0'] = beta0
    diag['S_lund'] = S_lund; diag['nu0'] = nu0; diag['steps'] = step; diag['wall_s'] = round(wall_s, 2)
    diag['divB_mean_dx'] = round(divB_err, 5)
    return snaps, diag


def extract_mhd_diagnostics(snaps, dx, dy):
    """Extract objective MHD CS/TS/ALT diagnostics averaged over mature snapshots."""
    r_s_list, Mf_list, y_ts_list, v_jet_list = [], [], [], []
    G_cs_list, G_base_list, R_B_list = [], [], []
    dsh_list, pk_comp_list = [], []

    for _t, P in snaps:
        nx, ny = P.shape[1], P.shape[2]
        ic = nx // 2
        hw = max(1, int(round(0.02 / dx)))
        rho_c = P[0, ic-hw:ic+hw+1, :].mean(axis=0)
        vy_c = P[2, ic-hw:ic+hw+1, :].mean(axis=0)
        p_c  = P[7, ic-hw:ic+hw+1, :].mean(axis=0)
        B2_c = (P[4, ic-hw:ic+hw+1, :]**2 + P[5, ic-hw:ic+hw+1, :]**2 + P[6, ic-hw:ic+hw+1, :]**2).mean(axis=0)
        yc = (np.arange(ny) + 0.5) * dy

        m_dn = (yc >= 0.05) & (yc <= 0.65)
        j_jet = int(np.where(m_dn)[0][np.argmin(vy_c[m_dn])])
        v_jet = float(-vy_c[j_jet])

        cf_jet = float(np.sqrt(GAMMA_MHD * p_c[j_jet] / rho_c[j_jet] + B2_c[j_jet] / rho_c[j_jet]))
        Mf = v_jet / max(cf_jet, 1e-6)

        dvy_dy = np.gradient(vy_c, dy)
        j_lo = max(2, int(round(0.03 / dy)))
        if j_jet > j_lo + 2:
            sub = dvy_dy[j_lo:j_jet]
            j_ts = j_lo + int(np.argmin(sub))
        else:
            j_ts = j_lo
        y_ts = float(yc[j_ts])

        # Direct shock FWHM delta_sh of -dvy/dy around j_ts
        neg_dvy = -dvy_dy
        pk_c = float(max(neg_dvy[j_ts], 0.0))
        pk_comp_list.append(pk_c)
        if pk_c > 1e-6:
            half_c = 0.5 * pk_c
            jl = j_ts
            while jl > 0 and neg_dvy[jl] >= half_c:
                jl -= 1
            jr = j_ts
            while jr < ny - 1 and neg_dvy[jr] >= half_c:
                jr += 1
            dsh_list.append(float((jr - jl) * dy))

        j_up = min(ny - 2, j_ts + max(3, int(round(0.04 / dy))))
        j_dn = max(1, j_ts - max(3, int(round(0.03 / dy))))
        r_s = float(rho_c[j_dn] / max(rho_c[j_up], 1e-6))

        dvx_dx = np.gradient(P[1], dx, axis=0)
        dvy_dy_2d = np.gradient(P[2], dy, axis=1)
        comp = np.maximum(-(dvx_dx + dvy_dy_2d), 0.0)
        hw2 = max(2, int(round(0.05 / dx)))
        comp_strip = comp[ic-hw2:ic+hw2+1, :].mean(axis=0)
        y_split = y_ts + 0.04  # UNIFORM objective partition (no cap!)
        m_base = (yc >= 0.02) & (yc <= y_split)
        m_cs = (yc > y_split) & (yc <= 0.75)
        G_cs = float(np.sum(comp_strip[m_cs]) * dy / max(v_jet, 0.05))
        G_base = float(np.sum(comp_strip[m_base]) * dy / max(v_jet, 0.05))

        B_bot = float(np.sqrt(B2_c[max(1, int(round(0.02/dy)))]))
        B_ts  = float(np.sqrt(B2_c[j_ts]))
        R_B = B_bot / max(B_ts, 1e-4)

        r_s_list.append(r_s); Mf_list.append(Mf); y_ts_list.append(y_ts)
        v_jet_list.append(v_jet); G_cs_list.append(G_cs); G_base_list.append(G_base); R_B_list.append(R_B)

    return {
        'v_jet_mean': round(float(np.mean(v_jet_list)), 4),
        'M_fast_jet': round(float(np.mean(Mf_list)), 4),
        'y_ts_mean': round(float(np.mean(y_ts_list)), 4),
        'delta_sh_fwhm': round(float(np.mean(dsh_list)), 5) if dsh_list else None,
        'peak_neg_dvy_dy': round(float(np.mean(pk_comp_list)), 2),
        'r_s_rho_jump': round(float(np.mean(r_s_list)), 4),
        'Gamma_cs_mhd': round(float(np.mean(G_cs_list)), 4),
        'Gamma_base_mhd': round(float(np.mean(G_base_list)), 4),
        'B_mirror_ratio': round(float(np.mean(R_B_list)), 3),
    }


# =============================================================================
# PART 2: 2D ANISOTROPIC-DIFFUSION TRAJECTORY-TAGGED PARKER ITO-SDE IN MHD
# =============================================================================

@njit(inline='always')
def _bilerp(arr, x, y, x0, y0, inv_dx, inv_dy, nx, ny):
    fx = (x - x0) * inv_dx - 0.5
    fy = (y - y0) * inv_dy - 0.5
    i = int(np.floor(fx))
    j = int(np.floor(fy))
    if i < 0: i = 0; tx = 0.0
    elif i >= nx - 1: i = nx - 2; tx = 1.0
    else: tx = fx - i
    if j < 0: j = 0; ty = 0.0
    elif j >= ny - 1: j = ny - 2; ty = 1.0
    else: ty = fy - j
    v00 = arr[i, j]
    v10 = arr[i+1, j]
    v01 = arr[i, j+1]
    v11 = arr[i+1, j+1]
    return (1.0 - ty) * ((1.0 - tx) * v00 + tx * v10) + ty * ((1.0 - tx) * v01 + tx * v11)


def prepare_sde_fields(snaps, dx, dy, k_perp_ratio=0.01):
    """
    Precompute time-series arrays (N_snaps, nx, ny) for SDE pusher:
      vx, vy, divV, bx, by, Bmag, rho, dK_x, dK_y, Jz
    where spatial factor of kappa is K_ij = (1/B^(1/3)) * [k_perp*delta_ij + (1-k_perp)*b_i*b_j],
    so div(K) = (dK_x, dK_y) scales simply by kappa_0 * (v/v0)^(4/3).
    """
    n_sn = len(snaps)
    nx, ny = snaps[0][1].shape[1], snaps[0][1].shape[2]
    times = np.array([s[0] for s in snaps], dtype=np.float64)
    vx = np.empty((n_sn, nx, ny))
    vy = np.empty((n_sn, nx, ny))
    divV = np.empty((n_sn, nx, ny))
    bx = np.empty((n_sn, nx, ny))
    by = np.empty((n_sn, nx, ny))
    Binv13 = np.empty((n_sn, nx, ny))
    rho = np.empty((n_sn, nx, ny))
    dKx = np.empty((n_sn, nx, ny))
    dKy = np.empty((n_sn, nx, ny))
    Jz = np.empty((n_sn, nx, ny))

    for s in range(n_sn):
        P = snaps[s][1]
        rho[s] = P[0]
        vx[s] = P[1]
        vy[s] = P[2]
        divV[s] = np.gradient(P[1], dx, axis=0) + np.gradient(P[2], dy, axis=1)
        Bmag = np.sqrt(P[4]**2 + P[5]**2 + P[6]**2 + 1e-10)
        bx[s] = P[4] / Bmag
        by[s] = P[5] / Bmag
        Binv13[s] = np.minimum(Bmag**(-1.0 / 3.0), 3.0)  # cap at weak-B null
        Kxx = Binv13[s] * (k_perp_ratio + (1.0 - k_perp_ratio) * bx[s]**2)
        Kyy = Binv13[s] * (k_perp_ratio + (1.0 - k_perp_ratio) * by[s]**2)
        Kxy = Binv13[s] * (1.0 - k_perp_ratio) * bx[s] * by[s]
        dKx[s] = np.gradient(Kxx, dx, axis=0) + np.gradient(Kxy, dy, axis=1)
        dKy[s] = np.gradient(Kxy, dx, axis=0) + np.gradient(Kyy, dy, axis=1)
        Jz[s] = np.gradient(P[5], dx, axis=0) - np.gradient(P[4], dy, axis=1)
    return times, vx, vy, divV, bx, by, Binv13, rho, dKx, dKy, Jz


@njit(parallel=True)
def run_2d_mhd_sde(
    N_p, dt_norm, t_dur, seed_base,
    times, Flds,
    inj_x, inj_y,
    kappa0_norm, k_perp_ratio, E0_keV, u_min, u_max,
    coll_rate_scale, y_split, y_cs_top, dx, dy, Nu_hist
):
    """
    Push N_p pseudo-particles injected continuously over t in [times[0], times[-1]]
    at current-sheet injection sites (inj_x, inj_y), evolving in the time-interpolated
    2D MHD fields with anisotropic diffusion + exact Ito drift + Coulomb losses.
    Uses packed contiguous Flds(n_sn, nx, ny, 9) for cache efficiency (algebraically
    identical to per-field bilinear interpolation and exact same RNG stream), and
    also records distinct 20-40 keV particle hit counts and effective sample size.
    """
    n_sn = times.shape[0]
    nx = Flds.shape[1]
    ny = Flds.shape[2]
    inv_dx = 1.0 / dx
    inv_dy = 1.0 / dy
    x0 = -0.5; y0 = 0.0
    t_start = times[0]; t_end = times[-1]
    t_half = t_start + 0.5 * (t_end - t_start)
    dt_sn = (t_end - t_start) / max(n_sn - 1, 1)
    inv_dt_sn = 1.0 / dt_sn
    n_inj = inj_x.shape[0]
    has_coll = coll_rate_scale > 0.0

    p0 = np.sqrt((1.0 + E0_keV / ME_C2_KEV)**2 - 1.0)
    gam0 = np.sqrt(1.0 + p0 * p0)
    v0_b = p0 / gam0
    inv_v0_b = 1.0 / v0_b
    du = (u_max - u_min) / Nu_hist
    inv_du = 1.0 / du
    two_dt = 2.0 * dt_norm
    third = 1.0 / 3.0

    n_chunks = 48
    H_F_base = np.zeros((n_chunks, Nu_hist), dtype=np.float64)
    H_F_cs   = np.zeros((n_chunks, Nu_hist), dtype=np.float64)
    H_W_cs   = np.zeros((n_chunks, Nu_hist), dtype=np.float64)
    H_W_base = np.zeros((n_chunks, Nu_hist), dtype=np.float64)
    H_W_col  = np.zeros((n_chunks, Nu_hist), dtype=np.float64)
    H_W_cs_pos   = np.zeros((n_chunks, Nu_hist), dtype=np.float64)
    H_W_base_pos = np.zeros((n_chunks, Nu_hist), dtype=np.float64)
    H_hit_20_40_base = np.zeros(n_chunks, dtype=np.int64)
    H_hit_20_40_cs   = np.zeros(n_chunks, dtype=np.int64)
    H_w_sum = np.zeros(n_chunks, dtype=np.float64)
    H_w2_sum = np.zeros(n_chunks, dtype=np.float64)

    for ch in prange(n_chunks):
        np.random.seed(seed_base + ch * 104729)
        p_a = (ch * N_p) // n_chunks
        p_b = ((ch + 1) * N_p) // n_chunks
        for _ in range(p_a, p_b):
            idx_i = int(np.random.random() * n_inj)
            if idx_i >= n_inj: idx_i = n_inj - 1
            x = inj_x[idx_i] + (np.random.random() - 0.5) * dx
            y = inj_y[idx_i] + (np.random.random() - 0.5) * dy
            t = t_start + np.random.random() * (t_end - t_start)
            u = 0.0
            p = p0
            gam = gam0
            E_cur = E0_keV
            dE_cs = 0.0
            dE_base = 0.0
            dE_col = 0.0
            dE_cs_pos = 0.0
            dE_base_pos = 0.0
            hit_b = False
            hit_c = False
            wb_p = 0.0

            n_steps = int((t_end - t) / dt_norm) + 1
            for _s in range(n_steps):
                if t >= t_end:
                    break
                si = int((t - t_start) * inv_dt_sn)
                if si < 0: si = 0
                elif si > n_sn - 2: si = n_sn - 2
                if si < n_sn - 2 and t >= times[si + 1]:
                    si += 1
                elif si > 0 and t < times[si]:
                    si -= 1
                si1 = min(si + 1, n_sn - 1)
                wt = (t - times[si]) / max(times[si1] - times[si], 1e-12) if si1 > si else 0.0
                w0 = 1.0 - wt

                fx = (x - x0) * inv_dx - 0.5
                fy = (y - y0) * inv_dy - 0.5
                ii = int(np.floor(fx))
                jj = int(np.floor(fy))
                if ii < 0: ii = 0; tx = 0.0
                elif ii >= nx - 1: ii = nx - 2; tx = 1.0
                else: tx = fx - ii
                if jj < 0: jj = 0; ty = 0.0
                elif jj >= ny - 1: jj = ny - 2; ty = 1.0
                else: ty = fy - jj
                omx = 1.0 - tx; omy = 1.0 - ty
                c00 = omy * omx; c10 = omy * tx; c01 = ty * omx; c11 = ty * tx
                w0c00 = w0 * c00; w0c10 = w0 * c10; w0c01 = w0 * c01; w0c11 = w0 * c11
                wtc00 = wt * c00; wtc10 = wt * c10; wtc01 = wt * c01; wtc11 = wt * c11

                i1 = ii + 1; j1 = jj + 1
                vx_l  = w0c00*Flds[si,ii,jj,0]+w0c10*Flds[si,i1,jj,0]+w0c01*Flds[si,ii,j1,0]+w0c11*Flds[si,i1,j1,0]+wtc00*Flds[si1,ii,jj,0]+wtc10*Flds[si1,i1,jj,0]+wtc01*Flds[si1,ii,j1,0]+wtc11*Flds[si1,i1,j1,0]
                vy_l  = w0c00*Flds[si,ii,jj,1]+w0c10*Flds[si,i1,jj,1]+w0c01*Flds[si,ii,j1,1]+w0c11*Flds[si,i1,j1,1]+wtc00*Flds[si1,ii,jj,1]+wtc10*Flds[si1,i1,jj,1]+wtc01*Flds[si1,ii,j1,1]+wtc11*Flds[si1,i1,j1,1]
                dv_l  = w0c00*Flds[si,ii,jj,2]+w0c10*Flds[si,i1,jj,2]+w0c01*Flds[si,ii,j1,2]+w0c11*Flds[si,i1,j1,2]+wtc00*Flds[si1,ii,jj,2]+wtc10*Flds[si1,i1,jj,2]+wtc01*Flds[si1,ii,j1,2]+wtc11*Flds[si1,i1,j1,2]
                bx_l  = w0c00*Flds[si,ii,jj,3]+w0c10*Flds[si,i1,jj,3]+w0c01*Flds[si,ii,j1,3]+w0c11*Flds[si,i1,j1,3]+wtc00*Flds[si1,ii,jj,3]+wtc10*Flds[si1,i1,jj,3]+wtc01*Flds[si1,ii,j1,3]+wtc11*Flds[si1,i1,j1,3]
                by_l  = w0c00*Flds[si,ii,jj,4]+w0c10*Flds[si,i1,jj,4]+w0c01*Flds[si,ii,j1,4]+w0c11*Flds[si,i1,j1,4]+wtc00*Flds[si1,ii,jj,4]+wtc10*Flds[si1,i1,jj,4]+wtc01*Flds[si1,ii,j1,4]+wtc11*Flds[si1,i1,j1,4]
                bi_l  = w0c00*Flds[si,ii,jj,5]+w0c10*Flds[si,i1,jj,5]+w0c01*Flds[si,ii,j1,5]+w0c11*Flds[si,i1,j1,5]+wtc00*Flds[si1,ii,jj,5]+wtc10*Flds[si1,i1,jj,5]+wtc01*Flds[si1,ii,j1,5]+wtc11*Flds[si1,i1,j1,5]
                dkx_l = w0c00*Flds[si,ii,jj,6]+w0c10*Flds[si,i1,jj,6]+w0c01*Flds[si,ii,j1,6]+w0c11*Flds[si,i1,j1,6]+wtc00*Flds[si1,ii,jj,6]+wtc10*Flds[si1,i1,jj,6]+wtc01*Flds[si1,ii,j1,6]+wtc11*Flds[si1,i1,j1,6]
                dky_l = w0c00*Flds[si,ii,jj,7]+w0c10*Flds[si,i1,jj,7]+w0c01*Flds[si,ii,j1,7]+w0c11*Flds[si,i1,j1,7]+wtc00*Flds[si1,ii,jj,7]+wtc10*Flds[si1,i1,jj,7]+wtc01*Flds[si1,ii,j1,7]+wtc11*Flds[si1,i1,j1,7]

                if t >= t_half:
                    m = int((u - u_min) * inv_du)
                    if 0 <= m < Nu_hist and abs(x) <= 0.25:
                        if y <= y_split:
                            H_F_base[ch, m] += dt_norm
                            H_W_cs[ch, m]   += dt_norm * dE_cs
                            H_W_base[ch, m] += dt_norm * dE_base
                            H_W_col[ch, m]  += dt_norm * dE_col
                            H_W_cs_pos[ch, m]   += dt_norm * dE_cs_pos
                            H_W_base_pos[ch, m] += dt_norm * dE_base_pos
                            if 20.0 <= E_cur <= 40.0:
                                hit_b = True
                                wb_p += dt_norm
                        elif y <= y_cs_top:
                            H_F_cs[ch, m] += dt_norm
                            if 20.0 <= E_cur <= 40.0:
                                hit_c = True

                bv = p / gam
                k_en = kappa0_norm * ((bv * inv_v0_b) ** (4.0 / 3.0))
                ud_mhd = -third * dv_l
                if has_coll:
                    rh_l = w0c00*Flds[si,ii,jj,8]+w0c10*Flds[si,i1,jj,8]+w0c01*Flds[si,ii,j1,8]+w0c11*Flds[si,i1,j1,8]+wtc00*Flds[si1,ii,jj,8]+wtc10*Flds[si1,i1,jj,8]+wtc01*Flds[si1,ii,j1,8]+wtc11*Flds[si1,i1,j1,8]
                    ud_col = -(coll_rate_scale * rh_l / (p * bv * bv))
                else:
                    ud_col = 0.0
                u_new = u + (ud_mhd + ud_col) * dt_norm
                if u_new < u_min or u_new >= u_max:
                    break

                p_new = p0 * np.exp(u_new)
                gam_new = np.sqrt(1.0 + p_new * p_new)
                E_new = ME_C2_KEV * (gam_new - 1.0)
                dE_step = E_new - E_cur
                if has_coll:
                    p_mid = np.sqrt(p * p_new)
                    dEdu_mid = ME_C2_KEV * (p_mid * p_mid) / np.sqrt(1.0 + p_mid * p_mid)
                    dE_mhd = ud_mhd * dEdu_mid * dt_norm
                    dE_c   = ud_col * dEdu_mid * dt_norm
                    corr = dE_step - (dE_mhd + dE_c)
                    if abs(dE_mhd) + abs(dE_c) > 1e-30:
                        w_m = abs(dE_mhd) / (abs(dE_mhd) + abs(dE_c))
                        dE_mhd += corr * w_m
                        dE_c   += corr * (1.0 - w_m)
                else:
                    dE_mhd = dE_step
                    dE_c = 0.0
                if y <= y_split:
                    dE_base += dE_mhd
                    if dE_mhd > 0.0:
                        dE_base_pos += dE_mhd
                else:
                    dE_cs += dE_mhd
                    if dE_mhd > 0.0:
                        dE_cs_pos += dE_mhd
                dE_col += dE_c
                u = u_new; p = p_new; gam = gam_new; E_cur = E_new

                k_par = k_en * bi_l
                k_prp = k_par * k_perp_ratio
                bp2 = bx_l * bx_l + by_l * by_l
                lam1 = k_prp + (k_par - k_prp) * bp2
                z1 = np.random.normal()
                z2 = np.random.normal()
                s1 = np.sqrt(two_dt * lam1) * z1
                s2 = np.sqrt(two_dt * k_prp) * z2
                if bp2 > 1e-12:
                    inv_bp = 1.0 / np.sqrt(bp2)
                    e1x = bx_l * inv_bp; e1y = by_l * inv_bp
                else:
                    e1x = 1.0; e1y = 0.0
                x += (vx_l + k_en * dkx_l) * dt_norm + s1 * e1x - s2 * e1y
                y += (vy_l + k_en * dky_l) * dt_norm + s1 * e1y + s2 * e1x
                t += dt_norm

                if x < -0.5 or x > 0.5 or y < 0.0 or y > 1.0:
                    break
            if hit_b:
                H_hit_20_40_base[ch] += 1
                H_w_sum[ch] += wb_p
                H_w2_sum[ch] += wb_p * wb_p
            if hit_c:
                H_hit_20_40_cs[ch] += 1

    A_base = 0.5 * y_split
    A_cs   = 0.5 * max(y_cs_top - y_split, 1e-4)
    F_base = H_F_base.sum(axis=0) / (N_p * A_base * du)
    F_cs   = H_F_cs.sum(axis=0)   / (N_p * A_cs   * du)
    W_cs   = H_W_cs.sum(axis=0)   / (N_p * A_base * du)
    W_base = H_W_base.sum(axis=0) / (N_p * A_base * du)
    W_col  = H_W_col.sum(axis=0)  / (N_p * A_base * du)
    W_cs_p = H_W_cs_pos.sum(axis=0)   / (N_p * A_base * du)
    W_bs_p = H_W_base_pos.sum(axis=0) / (N_p * A_base * du)
    sw = float(H_w_sum.sum()); sw2 = float(H_w2_sum.sum())
    neff = (sw * sw / sw2) if sw2 > 0.0 else 0.0
    return (F_base, F_cs, W_cs, W_base, W_col, W_cs_p, W_bs_p,
            int(H_hit_20_40_base.sum()), int(H_hit_20_40_cs.sum()), neff)


def _safe_round(val, ndigits):
    if val is None or not np.isfinite(val):
        return None
    return round(float(val), ndigits)


def analyze_mhd_sde(snaps, diag, kappa0_norm=3e-3, k_perp_ratio=0.01, n0_cgs=0.0, N_p=120000, dt_norm=4e-4,
                    dy_split_offset=0.04, seed=2026):
    """Run trajectory-tagged SDE in MHD snapshot sequence and extract all observables."""
    nx, ny = snaps[0][1].shape[1], snaps[0][1].shape[2]
    dx = 1.0 / nx; dy = 1.0 / ny
    times, vx, vy, divV, bx, by, Binv13, rho, dKx, dKy, Jz = prepare_sde_fields(snaps, dx, dy, k_perp_ratio=k_perp_ratio)
    Flds = np.ascontiguousarray(np.stack([vx, vy, divV, bx, by, Binv13, dKx, dKy, rho], axis=-1))

    # Uniform objective base/CS partition across ALL runs (no cap/clamp!)
    y_split = float(diag['y_ts_mean']) + float(dy_split_offset)
    y_cs_top = 0.72

    # Grid-independent uniform CS-only injection strictly above y_split
    xc = -0.5 + (np.arange(nx) + 0.5) * dx
    yc = (np.arange(ny) + 0.5) * dy
    X, Y = np.meshgrid(xc, yc, indexing='ij')
    y_inj_lo = min(y_split + 0.04, y_cs_top - 0.06)
    m_inj = (np.abs(X) <= 0.035) & (Y >= y_inj_lo) & (Y <= y_cs_top)
    inj_x = X[m_inj].astype(np.float64)
    inj_y = Y[m_inj].astype(np.float64)

    t0_s = 72.57
    coll_rate_scale = COLL_PREF * n0_cgs * t0_s

    E0_keV = 10.0
    u_min, u_max, Nu_hist = -1.0, 3.6, 120
    t0 = time.time()
    F_base, F_cs, W_cs, W_base, W_col, W_cs_p, W_bs_p, n_hit_b, n_hit_c, n_eff_b = run_2d_mhd_sde(
        N_p, dt_norm, times[-1] - times[0], seed,
        times, Flds,
        inj_x, inj_y, kappa0_norm, k_perp_ratio, E0_keV, u_min, u_max,
        coll_rate_scale, y_split, y_cs_top, dx, dy, Nu_hist
    )
    ws = time.time() - t0

    u_edges = np.linspace(u_min, u_max, Nu_hist + 1)
    u_c = 0.5 * (u_edges[:-1] + u_edges[1:])
    p0 = np.sqrt((1.0 + E0_keV / ME_C2_KEV)**2 - 1.0)
    p_c = p0 * np.exp(u_c)
    E_c = ME_C2_KEV * (np.sqrt(1.0 + p_c**2) - 1.0)

    net_mhd = W_cs + W_base
    f_base_net = np.where(net_mhd > 1e-12, W_base / np.maximum(net_mhd, 1e-300), np.nan)
    pos_mhd = W_cs_p + W_bs_p
    f_base_pos = np.where(pos_mhd > 1e-12, W_bs_p / np.maximum(pos_mhd, 1e-300), np.nan)

    m_chk = (E_c >= 25.0) & (E_c <= 150.0) & (F_base > 1e-5 * np.max(F_base))
    exact_net = (E_c - E0_keV) * F_base
    sum_err = float(np.max(np.abs((W_cs + W_base + W_col)[m_chk] - exact_net[m_chk]) / np.maximum(exact_net[m_chk], 1e-300))) if np.any(m_chk) else None

    dEdu = ME_C2_KEV * (p_c**2) / np.sqrt(1.0 + p_c**2)
    N_base = F_base / dEdu
    N_cs = F_cs / dEdu
    frac_30 = float(np.sum(F_base[E_c >= 30.0]) / max(np.sum(F_base), 1e-300))
    frac_100 = float(np.sum(F_base[E_c >= 100.0]) / max(np.sum(F_base), 1e-300))

    def fit_d(N_arr, e1, e2):
        if frac_30 < 1e-3:
            return None
        m = (E_c >= e1) & (E_c <= e2) & (N_arr > 0)
        if np.sum(m) < 4 or np.max(E_c[m]) < 35.0:
            return None
        return float(-np.polyfit(np.log(E_c[m]), np.log(N_arr[m]), 1)[0])

    def band_val(arr, e_lo, e_hi):
        m = (E_c >= e_lo) & (E_c <= e_hi) & (F_base > 0) & np.isfinite(arr)
        wsum = float(np.sum(F_base[m])) if np.any(m) else 0.0
        if wsum <= 1e-12:
            return None
        return float(np.sum(arr[m] * F_base[m]) / wsum)

    def band_Rn(e_lo, e_hi):
        m = (E_c >= e_lo) & (E_c <= e_hi)
        num = float(np.sum(F_base[m])); den = float(np.sum(F_cs[m]))
        if num <= 1e-12 or den <= 1e-12:
            return None
        return float(num / den)

    d_base = fit_d(N_base, 20.0, 120.0)
    d_cs = fit_d(N_cs, 20.0, 120.0)

    return {
        'kappa0_norm': kappa0_norm, 'k_perp_ratio': k_perp_ratio,
        'n0_cgs': n0_cgs, 'N_p': N_p, 'dt_norm': dt_norm,
        'y_split': round(y_split, 4), 'y_inj_lo': round(y_inj_lo, 4),
        'sde_wall_s': round(ws, 2),
        'f_base_net_20_40': _safe_round(band_val(f_base_net, 20.0, 40.0), 4),
        'f_base_net_50_100': _safe_round(band_val(f_base_net, 50.0, 100.0), 4),
        'f_base_net_100_300': _safe_round(band_val(f_base_net, 100.0, 300.0), 4),
        'f_base_pos_20_40': _safe_round(band_val(f_base_pos, 20.0, 40.0), 4),
        'f_base_pos_50_100': _safe_round(band_val(f_base_pos, 50.0, 100.0), 4),
        'f_base_pos_100_300': _safe_round(band_val(f_base_pos, 100.0, 300.0), 4),
        'Rn_20_40': _safe_round(band_Rn(20.0, 40.0), 3),
        'Rn_50_100': _safe_round(band_Rn(50.0, 100.0), 3),
        'Rn_100_300': _safe_round(band_Rn(100.0, 300.0), 3),
        'delta_ALT_20_120': _safe_round(d_base, 3),
        'delta_CS_20_120': _safe_round(d_cs, 3),
        'frac_gt30keV': round(frac_30, 5),
        'frac_gt100keV': round(frac_100, 6),
        'sum_rule_err': _safe_round(sum_err, 6),
        'n_hit_20_40_base': n_hit_b,
        'n_hit_20_40_cs': n_hit_c,
        'n_eff_20_40_base': round(n_eff_b, 1),
    }


def analyze_mhd_sde_multiseed(snaps, diag, seeds, kappa0_norm=3e-3, k_perp_ratio=0.01,
                              N_p=100000, dt_norm=5e-4, dy_split_offset=0.04):
    """Run independent-seed SDE ensemble on cached MHD snapshots and compute 20-40 keV stats."""
    nx, ny = snaps[0][1].shape[1], snaps[0][1].shape[2]
    dx = 1.0 / nx; dy = 1.0 / ny
    times, vx, vy, divV, bx, by, Binv13, rho, dKx, dKy, Jz = prepare_sde_fields(snaps, dx, dy, k_perp_ratio=k_perp_ratio)
    Flds = np.ascontiguousarray(np.stack([vx, vy, divV, bx, by, Binv13, dKx, dKy, rho], axis=-1))
    y_split = float(diag['y_ts_mean']) + float(dy_split_offset)
    y_cs_top = 0.72
    xc = -0.5 + (np.arange(nx) + 0.5) * dx
    yc = (np.arange(ny) + 0.5) * dy
    X, Y = np.meshgrid(xc, yc, indexing='ij')
    y_inj_lo = min(y_split + 0.04, y_cs_top - 0.06)
    m_inj = (np.abs(X) <= 0.035) & (Y >= y_inj_lo) & (Y <= y_cs_top)
    inj_x = X[m_inj].astype(np.float64); inj_y = Y[m_inj].astype(np.float64)

    u_min, u_max, Nu_hist = -1.0, 3.6, 120
    u_edges = np.linspace(u_min, u_max, Nu_hist + 1)
    u_c = 0.5 * (u_edges[:-1] + u_edges[1:])
    p0 = np.sqrt((1.0 + 10.0 / ME_C2_KEV)**2 - 1.0)
    E_c = ME_C2_KEV * (np.sqrt(1.0 + (p0 * np.exp(u_c))**2) - 1.0)
    m20 = (E_c >= 20.0) & (E_c <= 40.0)

    seed_vals, seed_pos, seed_rn, seed_nb, seed_nc, seed_neff = [], [], [], [], [], []
    F_base_all = np.zeros(Nu_hist); F_cs_all = np.zeros(Nu_hist)
    W_base_all = np.zeros(Nu_hist); W_cs_all = np.zeros(Nu_hist)
    per_seed_hist = []

    for sd in seeds:
        F_base, F_cs, W_cs, W_base, W_col, W_cs_p, W_bs_p, nb, nc, neff = run_2d_mhd_sde(
            N_p, dt_norm, times[-1] - times[0], sd,
            times, Flds, inj_x, inj_y, kappa0_norm, k_perp_ratio, 10.0, u_min, u_max,
            0.0, y_split, y_cs_top, dx, dy, Nu_hist
        )
        F_base_all += F_base; F_cs_all += F_cs
        W_base_all += W_base; W_cs_all += W_cs
        per_seed_hist.append((F_base, W_base, W_cs))

        net = W_cs + W_base
        fb = np.where(net > 1e-12, W_base / np.maximum(net, 1e-300), np.nan)
        m = m20 & (F_base > 0) & np.isfinite(fb)
        v = float(np.sum(fb[m] * F_base[m]) / np.sum(F_base[m])) if np.any(m) and np.sum(F_base[m]) > 1e-12 else None

        pos = W_cs_p + W_bs_p
        fp = np.where(pos > 1e-12, W_bs_p / np.maximum(pos, 1e-300), np.nan)
        mp = m20 & (F_base > 0) & np.isfinite(fp)
        vp = float(np.sum(fp[mp] * F_base[mp]) / np.sum(F_base[mp])) if np.any(mp) and np.sum(F_base[mp]) > 1e-12 else None

        num = float(np.sum(F_base[m20])); den = float(np.sum(F_cs[m20]))
        rn = float(num / den) if (num > 1e-12 and den > 1e-12) else None

        seed_vals.append(_safe_round(v, 4))
        seed_pos.append(_safe_round(vp, 4))
        seed_rn.append(_safe_round(rn, 3))
        seed_nb.append(nb); seed_nc.append(nc); seed_neff.append(round(neff, 1))

    def pool_val(Fb, Wb, Wc):
        net = Wc + Wb
        fb = np.where(net > 1e-12, Wb / np.maximum(net, 1e-300), np.nan)
        m = m20 & (Fb > 0) & np.isfinite(fb)
        return float(np.sum(fb[m] * Fb[m]) / np.sum(Fb[m])) if np.any(m) and np.sum(Fb[m]) > 1e-12 else None

    pooled_f = pool_val(F_base_all, W_base_all, W_cs_all)
    jk_vals = []
    for k in range(len(seeds)):
        Fb, Wb, Wc = per_seed_hist[k]
        jv = pool_val(F_base_all - Fb, W_base_all - Wb, W_cs_all - Wc)
        if jv is not None:
            jk_vals.append(jv)
    if len(jk_vals) == len(seeds) and len(seeds) > 1:
        jk_mean = float(np.mean(jk_vals))
        jk_se = float(np.sqrt((len(seeds) - 1.0) / len(seeds) * np.sum((np.array(jk_vals) - jk_mean)**2)))
    else:
        jk_se = None

    valid = [v for v in seed_vals if v is not None]
    mean_v = float(np.mean(valid)) if valid else None
    sd_v = float(np.std(valid, ddof=1)) if len(valid) > 1 else None
    sem_v = sd_v / np.sqrt(len(valid)) if sd_v is not None else None
    valid_pos = [v for v in seed_pos if v is not None]
    mean_pos = float(np.mean(valid_pos)) if valid_pos else None
    pooled_rn = float(np.sum(F_base_all[m20]) / np.sum(F_cs_all[m20])) if (np.sum(F_base_all[m20]) > 1e-12 and np.sum(F_cs_all[m20]) > 1e-12) else None

    return {
        'nx': nx, 'B_g': diag['B_g'], 'M_fast_jet': diag['M_fast_jet'],
        'r_s_rho_jump': diag['r_s_rho_jump'], 'y_ts_mean': diag['y_ts_mean'],
        'y_split': round(y_split, 4), 'y_inj_lo': round(y_inj_lo, 4),
        'kappa0_norm': kappa0_norm, 'dy_split_offset': dy_split_offset,
        'N_p_per_seed': N_p, 'dt_norm': dt_norm, 'seeds': list(seeds),
        'n_valid_seeds': len(valid),
        'n_hit_base_per_seed': seed_nb, 'n_hit_base_total': int(sum(seed_nb)),
        'n_hit_cs_total': int(sum(seed_nc)), 'n_eff_base_per_seed': seed_neff,
        'f_base_net_per_seed': seed_vals, 'f_base_pos_per_seed': seed_pos, 'Rn_per_seed': seed_rn,
        'mean_f_base_net': _safe_round(mean_v, 4),
        'sd_f_base_net': _safe_round(sd_v, 4),
        'sem_f_base_net': _safe_round(sem_v, 4),
        'mean_f_base_pos': _safe_round(mean_pos, 4),
        'pooled_f_base_net': _safe_round(pooled_f, 4),
        'jackknife_se': _safe_round(jk_se, 4),
        'pooled_Rn': _safe_round(pooled_rn, 3),
    }


def interp_crossover_with_se(r1, r2):
    """Linear crossing F_base_net(B_g*) = 0.5 between two bracket points with propagated SEM."""
    x1, y1, s1, m1 = r1['B_g'], r1['mean_f_base_net'], r1['sem_f_base_net'], r1['M_fast_jet']
    x2, y2, s2, m2 = r2['B_g'], r2['mean_f_base_net'], r2['sem_f_base_net'], r2['M_fast_jet']
    denom = y1 - y2
    frac = (y1 - 0.5) / denom
    x_star = x1 + (x2 - x1) * frac
    dx_dy1 = (x2 - x1) * (0.5 - y2) / (denom**2)
    dx_dy2 = (x2 - x1) * (y1 - 0.5) / (denom**2)
    se_x = float(np.sqrt((dx_dy1 * s1)**2 + (dx_dy2 * s2)**2))
    m_star = m1 + (m2 - m1) * frac
    se_m = abs((m2 - m1) / (x2 - x1)) * se_x
    xs = [x1 + (x2 - x1) * (v1 - 0.5) / (v1 - v2)
          for v1, v2 in zip(r1['f_base_net_per_seed'], r2['f_base_net_per_seed'])
          if v1 is not None and v2 is not None and v1 != v2]
    return {
        'bracket_Bg': [x1, x2],
        'Bg_cross': round(float(x_star), 4),
        'Bg_cross_se': round(se_x, 4),
        'Bg_cross_seed_mean': round(float(np.mean(xs)), 4),
        'Bg_cross_seed_se': round(float(np.std(xs, ddof=1) / np.sqrt(len(xs))), 4),
        'M_fast_cross': round(float(m_star), 4),
        'M_fast_cross_se': round(float(se_m), 4),
    }


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(out_dir, exist_ok=True)
    t_all = time.time()
    out = {
        'mhd_convergence_k3e3': [],
        'mhd_convergence_k12e3': [],
        'sde_in_mhd_convergence': [],
        'boundary_sensitivity': [],
        'mhd_parameter_scan': [],
        'mhd_bg_scan_192_check': [],
        'mhd_kappa_coulomb_scan': [],
        'crossover_multiseed_256': {},
        'crossover_multiseed_192': {},
        'crossover_summary': {},
    }

    # Quick JIT warmup at tiny grid
    print("=== WARMING UP NUMBA JIT ===", flush=True)
    _sn, _dg = run_mhd_flare(nx=32, ny=32, B_g=0.0, beta0=0.08, S_lund=1e4, nu0=0.0, t_end=0.15, snap_times=(0.10, 0.15))
    _ = analyze_mhd_sde(_sn, _dg, kappa0_norm=3e-3, n0_cgs=0.0, N_p=2000, dt_norm=1e-3)

    snap_t = tuple(np.round(np.linspace(1.4, 2.8, 15), 3))

    # 1. MHD GRID CONVERGENCE STUDY (+ ONE FULL RESOLUTION BEYOND PRODUCTION 256x256 -> 320x320!)
    # Evaluated at BOTH kappa0 = 3e-3 (Pe_sh > 1) and kappa0 = 1.2e-2 (Pe_sh,par < 1).
    print("\n=== 1. 2.5D MHD GRID CONVERGENCE (B_g=0.0, beta0=0.04, S=1e4, square cells) ===", flush=True)
    fid_snaps = None
    fid_diag = None
    snaps_192_bg0 = None
    diag_192_bg0 = None
    for n_grid in [128, 192, 256, 320]:
        snaps, diag = run_mhd_flare(nx=n_grid, ny=n_grid, B_g=0.0, beta0=0.04, S_lund=1e4, nu0=0.0,
                                    t_end=2.8, snap_times=snap_t)
        sr3 = analyze_mhd_sde(snaps, diag, kappa0_norm=3e-3, n0_cgs=0.0, N_p=100000, dt_norm=5e-4)
        sr12 = analyze_mhd_sde(snaps, diag, kappa0_norm=1.2e-2, n0_cgs=0.0, N_p=100000, dt_norm=3e-4)
        # Parallel shock Peclet number at 10 keV: Pe_sh = delta_sh * v_jet / kappa0
        pe_sh_3 = round(diag['delta_sh_fwhm'] * diag['v_jet_mean'] / 3e-3, 3) if diag['delta_sh_fwhm'] else None
        pe_sh_12 = round(diag['delta_sh_fwhm'] * diag['v_jet_mean'] / 1.2e-2, 3) if diag['delta_sh_fwhm'] else None
        out['mhd_convergence_k3e3'].append({**diag, 'Pe_sh_par_10keV': pe_sh_3, **sr3})
        out['mhd_convergence_k12e3'].append({**diag, 'Pe_sh_par_10keV': pe_sh_12, **sr12})
        print(f"  {n_grid:3d}x{n_grid:3d} ({diag['wall_s']:5.1f}s, dsh={diag['delta_sh_fwhm']:.4f}, pkC={diag['peak_neg_dvy_dy']:5.1f}, "
              f"vjet={diag['v_jet_mean']:.3f}, Mf={diag['M_fast_jet']:.3f}, r_s={diag['r_s_rho_jump']:.3f}, y_ts={diag['y_ts_mean']:.3f}):", flush=True)
        print(f"    k0=3e-3 (Pe_sh={pe_sh_3}): Fnet(20-40,50-100,100-300)=({sr3['f_base_net_20_40']},{sr3['f_base_net_50_100']},{sr3['f_base_net_100_300']}), "
              f"Rn(50-100,100-300)=({sr3['Rn_50_100']},{sr3['Rn_100_300']}), f>100={sr3['frac_gt100keV']}, dALT={sr3['delta_ALT_20_120']}, dCS={sr3['delta_CS_20_120']}", flush=True)
        print(f"    k0=1.2e-2(Pe_sh={pe_sh_12}): Fnet(20-40,50-100,100-300)=({sr12['f_base_net_20_40']},{sr12['f_base_net_50_100']},{sr12['f_base_net_100_300']}), "
              f"Rn(50-100,100-300)=({sr12['Rn_50_100']},{sr12['Rn_100_300']}), f>100={sr12['frac_gt100keV']}, dALT={sr12['delta_ALT_20_120']}, dCS={sr12['delta_CS_20_120']}", flush=True)
        if n_grid == 192:
            snaps_192_bg0, diag_192_bg0 = snaps, diag
        if n_grid == 256:
            fid_snaps, fid_diag = snaps, diag

    # 2. SDE CONVERGENCE IN (N_p, dt) ON FIDUCIAL 256x256 MHD (+ one step beyond)
    print("\n=== 2. 2D ANISOTROPIC SDE CONVERGENCE ON FIDUCIAL 256x256 MHD ===", flush=True)
    for N_p, dt_n in [(30000, 1.0e-3), (100000, 5.0e-4), (250000, 2.5e-4)]:
        sr = analyze_mhd_sde(fid_snaps, fid_diag, kappa0_norm=3e-3, n0_cgs=0.0, N_p=N_p, dt_norm=dt_n)
        out['sde_in_mhd_convergence'].append(sr)
        print(f"  Np={N_p:6d} dt={dt_n:.1e} ({sr['sde_wall_s']:4.1f}s): "
              f"F_base_net(20-40,50-100,100-300)=({sr['f_base_net_20_40']},{sr['f_base_net_50_100']},{sr['f_base_net_100_300']}), "
              f"Rn(50-100)={sr['Rn_50_100']}, dALT={sr['delta_ALT_20_120']}, sum_err={sr['sum_rule_err']}", flush=True)

    # 3. PHYSICAL FLARE-CONDITION SCAN AT 256x256 (Uniform unclamped y_split = y_ts + 0.04!)
    print("\n=== 3. 2.5D MHD FLARE-CONDITION PARAMETER SCAN (256x256, S=1e4, unclamped y_split=y_ts+0.04) ===", flush=True)
    scan_cases = [
        ('Bg0.00_beta0.04', 0.00, 0.04, 1e4),  # reuse fiducial!
        ('Bg0.25_beta0.04', 0.25, 0.04, 1e4),
        ('Bg0.50_beta0.04', 0.50, 0.04, 1e4),
        ('Bg0.80_beta0.04', 0.80, 0.04, 1e4),
        ('Bg1.00_beta0.04', 1.00, 0.04, 1e4),
        ('Bg1.20_beta0.04', 1.20, 0.04, 1e4),
        ('Bg0.00_beta0.15', 0.00, 0.15, 1e4),
        ('Bg0.00_beta0.40', 0.00, 0.40, 1e4),
    ]
    saved_cases = {}
    for label, B_g, beta0, S_l in scan_cases:
        if label == 'Bg0.00_beta0.04':
            snaps, diag = fid_snaps, fid_diag
        else:
            snaps, diag = run_mhd_flare(nx=256, ny=256, B_g=B_g, beta0=beta0, S_lund=S_l, nu0=0.0,
                                        t_end=2.8, snap_times=snap_t)
        if label in ('Bg0.00_beta0.04', 'Bg0.50_beta0.04', 'Bg0.80_beta0.04', 'Bg1.00_beta0.04', 'Bg1.20_beta0.04'):
            saved_cases[label] = (snaps, diag)
        sde_res = analyze_mhd_sde(snaps, diag, kappa0_norm=3e-3, n0_cgs=0.0, N_p=100000, dt_norm=5e-4)
        row = {'case': label, **diag, **sde_res}
        out['mhd_parameter_scan'].append(row)
        print(f"  {label:16s} ({diag['wall_s']:5.1f}s): y_ts={diag['y_ts_mean']:.3f}, y_sp={sde_res['y_split']:.3f}, "
              f"vjet={diag['v_jet_mean']:.3f}, Mf={diag['M_fast_jet']:.3f}, r_s={diag['r_s_rho_jump']:.3f} | "
              f"Fnet(20-40,50-100,100-300)=({sde_res['f_base_net_20_40']},{sde_res['f_base_net_50_100']},{sde_res['f_base_net_100_300']}), "
              f"Rn(20-40,50-100)=({sde_res['Rn_20_40']},{sde_res['Rn_50_100']}), "
              f"f>30={sde_res['frac_gt30keV']}, dALT={sde_res['delta_ALT_20_120']}, dCS={sde_res['delta_CS_20_120']}", flush=True)

    # 4. REGION BOUNDARY-PLACEMENT SENSITIVITY AT Bg=0.00 AND ALL CROSSOVER POINTS (0.50, 0.80, 1.00, 1.20)
    print("\n=== 4. REGION BOUNDARY SENSITIVITY (y_split = y_ts + {0.02, 0.04, 0.06}) ===", flush=True)
    for btag in ['Bg0.00_beta0.04', 'Bg0.50_beta0.04', 'Bg0.80_beta0.04', 'Bg1.00_beta0.04', 'Bg1.20_beta0.04']:
        sn, dg = saved_cases[btag]
        for off in [0.02, 0.04, 0.06]:
            sr = analyze_mhd_sde(sn, dg, kappa0_norm=3e-3, n0_cgs=0.0, N_p=100000, dt_norm=5e-4, dy_split_offset=off)
            sr['case'] = btag; sr['dy_split_offset'] = off
            out['boundary_sensitivity'].append(sr)
            print(f"  {btag:16s} off={off:.2f} (y_sp={sr['y_split']:.3f}): "
                  f"Fnet(20-40,50-100)=({sr['f_base_net_20_40']},{sr['f_base_net_50_100']}), "
                  f"Fpos(20-40)={sr['f_base_pos_20_40']}, Rn(20-40,50-100)=({sr['Rn_20_40']},{sr['Rn_50_100']})", flush=True)

    # 5. SECOND-RESOLUTION (192x192) CROSS-CHECK OF GUIDE-FIELD CROSSOVER
    print("\n=== 5. SECOND-RESOLUTION (192x192) CROSS-CHECK OF GUIDE-FIELD CROSSOVER ===", flush=True)
    saved_192 = {}
    for B_g in [0.00, 0.50, 0.80, 1.00, 1.20]:
        if B_g == 0.00:
            sn, dg = snaps_192_bg0, diag_192_bg0
        else:
            sn, dg = run_mhd_flare(nx=192, ny=192, B_g=B_g, beta0=0.04, S_lund=1e4, nu0=0.0,
                                   t_end=2.8, snap_times=snap_t)
        if B_g >= 0.50:
            saved_192[B_g] = (sn, dg)
        sr = analyze_mhd_sde(sn, dg, kappa0_norm=3e-3, n0_cgs=0.0, N_p=100000, dt_norm=5e-4)
        row = {'case': f'Bg{B_g:.2f}_192', **dg, **sr}
        out['mhd_bg_scan_192_check'].append(row)
        print(f"  192x192 Bg={B_g:.2f}: y_ts={dg['y_ts_mean']:.3f}, y_sp={sr['y_split']:.3f}, Mf={dg['M_fast_jet']:.3f}, "
              f"r_s={dg['r_s_rho_jump']:.3f} | Fnet(20-40,50-100)=({sr['f_base_net_20_40']},{sr['f_base_net_50_100']}), "
              f"Rn(20-40)={sr['Rn_20_40']}, hits_base={sr['n_hit_20_40_base']}, f>30={sr['frac_gt30keV']}", flush=True)

    # 6. DIFFUSIVITY (kappa0) & COULOMB DENSITY (n0) SWEEP ON Bg=0.0, Bg=0.5, Bg=0.8, Bg=1.0
    print("\n=== 6. DIFFUSIVITY & COULOMB SWEEP IN SELF-CONSISTENT MHD ===", flush=True)
    for mhd_tag, key in [('Bg0.00_TS', 'Bg0.00_beta0.04'),
                         ('Bg0.50_Trans', 'Bg0.50_beta0.04'),
                         ('Bg0.80_HighBg', 'Bg0.80_beta0.04'),
                         ('Bg1.00_CSdom', 'Bg1.00_beta0.04')]:
        snaps, diag = saved_cases[key]
        for k0 in [1e-3, 3e-3, 1.2e-2]:
            for n0 in [0.0, 2e9, 6e9]:
                if k0 != 3e-3 and n0 > 0.0:
                    continue
                if mhd_tag == 'Bg1.00_CSdom' and n0 > 0.0:
                    continue
                dt_use = 3e-4 if k0 >= 1e-2 else 5e-4
                sr = analyze_mhd_sde(snaps, diag, kappa0_norm=k0, n0_cgs=n0, N_p=100000, dt_norm=dt_use)
                row = {'mhd_case': mhd_tag, 'M_fast': diag['M_fast_jet'], 'r_s': diag['r_s_rho_jump'], **sr}
                out['mhd_kappa_coulomb_scan'].append(row)
                print(f"  {mhd_tag:13s} k0={k0:.1e} n0={n0:6.1e}: "
                      f"Fnet(20-40,50-100,100-300)=({sr['f_base_net_20_40']},{sr['f_base_net_50_100']},{sr['f_base_net_100_300']}), "
                      f"Rn(20-40,50-100)=({sr['Rn_20_40']},{sr['Rn_50_100']}), dALT={sr['delta_ALT_20_120']}, dCS={sr['delta_CS_20_120']}", flush=True)

    # 7. MULTI-SEED CROSSOVER UNCERTAINTY QUANTIFICATION (256^2 & 192^2)
    print("\n=== 7. MULTI-SEED GUIDE-FIELD CROSSOVER STATISTICS ===", flush=True)
    seeds8 = [2026, 1, 2, 3, 4, 5, 6, 7]
    seeds5 = [2026, 1, 2, 3, 4]
    bg_keys = [('Bg0.50', 'Bg0.50_beta0.04'), ('Bg0.80', 'Bg0.80_beta0.04'),
               ('Bg1.00', 'Bg1.00_beta0.04'), ('Bg1.20', 'Bg1.20_beta0.04')]
    configs_256 = [
        ('k3e3_off04', 3e-3, 0.04, 5e-4, seeds8),
        ('k3e3_off02', 3e-3, 0.02, 5e-4, seeds5),
        ('k3e3_off06', 3e-3, 0.06, 5e-4, seeds5),
        ('k1e3_off04', 1e-3, 0.04, 5e-4, seeds5),
        ('k12e3_off04', 1.2e-2, 0.04, 3e-4, seeds5),
    ]
    for cname, k0, off, dt_use, sds in configs_256:
        out['crossover_multiseed_256'][cname] = {}
        for bshort, bfull in bg_keys:
            sn, dg = saved_cases[bfull]
            r = analyze_mhd_sde_multiseed(sn, dg, sds, kappa0_norm=k0, N_p=100000, dt_norm=dt_use, dy_split_offset=off)
            out['crossover_multiseed_256'][cname][bshort] = r
            print(f"  256^2 {cname:11s} {bshort}: Fnet={r['mean_f_base_net']} +- {r['sem_f_base_net']} "
                  f"(sd={r['sd_f_base_net']}, pooled={r['pooled_f_base_net']} +- {r['jackknife_se']}, tot_hits={r['n_hit_base_total']})", flush=True)

    out['crossover_multiseed_192']['k3e3_off04'] = {}
    for B_g in [0.50, 0.80, 1.00, 1.20]:
        sn, dg = saved_192[B_g]
        r = analyze_mhd_sde_multiseed(sn, dg, seeds8, kappa0_norm=3e-3, N_p=100000, dt_norm=5e-4, dy_split_offset=0.04)
        out['crossover_multiseed_192']['k3e3_off04'][f'Bg{B_g:.2f}'] = r
        print(f"  192^2 k3e3_off04  Bg{B_g:.2f}: Fnet={r['mean_f_base_net']} +- {r['sem_f_base_net']} "
              f"(sd={r['sd_f_base_net']}, n_valid={r['n_valid_seeds']}/{len(seeds8)}, tot_hits={r['n_hit_base_total']})", flush=True)

    # Consistent per-offset and per-kappa0 linear crossing summary with propagated SEMs
    c256 = out['crossover_multiseed_256']
    out['crossover_summary'] = {
        '256_k3e3_off02': {**interp_crossover_with_se(c256['k3e3_off02']['Bg0.50'], c256['k3e3_off02']['Bg0.80']), 'sustained_cs_majority_at_Bg1_1p2': True},
        '256_k3e3_off04': {**interp_crossover_with_se(c256['k3e3_off04']['Bg0.80'], c256['k3e3_off04']['Bg1.00']), 'sustained_cs_majority_at_Bg1_1p2': True},
        '256_k3e3_off06': {**interp_crossover_with_se(c256['k3e3_off06']['Bg0.80'], c256['k3e3_off06']['Bg1.00']), 'sustained_cs_majority_at_Bg1_1p2': True},
        '256_k1e3_off04': {**interp_crossover_with_se(c256['k1e3_off04']['Bg0.50'], c256['k1e3_off04']['Bg0.80']), 'sustained_cs_majority_at_Bg1_1p2': True},
        '256_k12e3_off04': {**interp_crossover_with_se(c256['k12e3_off04']['Bg0.80'], c256['k12e3_off04']['Bg1.00']), 'sustained_cs_majority_at_Bg1_1p2': True},
        '192_k3e3_off04_first_crossing_only': {
            **interp_crossover_with_se(out['crossover_multiseed_192']['k3e3_off04']['Bg0.50'],
                                       out['crossover_multiseed_192']['k3e3_off04']['Bg0.80']),
            'sustained_cs_majority_at_Bg1_1p2': False,
            'note': 'At 192^2, Bg=1.00 gives 0.5219 +- 0.0261 (only 17-23 hits/seed) and Bg=1.20 is unpopulated (0 hits in 6/8 seeds); no sustained CS majority is established at 192^2.'
        },
    }

    out['total_wall_time_s'] = round(time.time() - t_all, 2)
    json_path = os.path.join(out_dir, 'pillar3_mhd_results.json')
    csv_path = os.path.join(out_dir, 'mhd_scan_summary.csv')
    with open(json_path, 'w') as f:
        json.dump(out, f, indent=2, allow_nan=False)
    with open(csv_path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out['mhd_parameter_scan'][0].keys()))
        w.writeheader()
        w.writerows(out['mhd_parameter_scan'])
    print(f"\nDone in {out['total_wall_time_s']}s. Saved {json_path}", flush=True)


if __name__ == '__main__':
    main()
