#!/usr/bin/env python3
"""
Virtual spacecraft EDR signature & ROC benchmark on 2D3V PIC snapshots (PC-004845).
Compares:
  - Nongyrotropy / agyrotropy: sqrt(Q) (Swisdak 2016), D_ng (Aunai 2013), A_phi_e (Scudder & Daughton 2008)
  - Electron-frame energy conversion: D_e = J . (E + u_e x B), |E'_e|, D_{e,par}
  - Electron jet signatures: reversing u_{eL}, peak |u_{eL}|, |u_e - ExB/B^2|
  - Magnetic Flux Transport (MFT, Li et al. 2021; Qi et al. 2022):
      * U_psi = (E_M / B_p^2) * (B_N Lhat - B_L Nhat) - u_{i,p}
      * Bidirectional jets: min(max|U_{psi,L}|, max|U_{psi,N}|) / vA0
      * |div U_psi| / f_ce (exact grid, 4-sc/3-pt tetrahedron at d_sc, and 1-sc proxy)
      * Joint MFT + D_e, full-3D ExB/B^2 comparison
Tests sensitivity to: Bg/B0, hard negative controls, LMN tilt angle, measurement noise,
smoothing width, ground-truth EDR threshold, crossing angle, and d_sc separation.
"""
import argparse, json, math, os, struct
import numpy as np
from scipy.ndimage import gaussian_filter, label
from sklearn.metrics import roc_auc_score, roc_curve


def unit_test_agyrotropy():
    """Verify exact formulas against Swisdak (2016) Eqs. (7), (8), (10), (11)."""
    # Eq (7): P = [[1, 0.5, 0], [0.5, 1, 0], [0, 0, 1]], B along x=(1,0,0)
    P = np.array([[1.0, 0.5, 0.0], [0.5, 1.0, 0.0], [0.0, 0.0, 1.0]])
    b = np.array([1.0, 0.0, 0.0])
    sqQ, Dng, Aphi = agyrotropy_pointwise(
        P[0,0], P[1,1], P[2,2], P[0,1], P[0,2], P[1,2], b[0], b[1], b[2]
    )
    assert abs(sqQ - math.sqrt(3)/6) < 1e-12, f"sqQ mismatch: {sqQ}"
    assert abs(Dng - math.sqrt(2)/3) < 1e-12, f"Dng mismatch: {Dng}"
    assert abs(Aphi - 0.0) < 1e-12, f"Aphi mismatch: {Aphi}"

    # Eq (10): P = [[x, sqrt(x), sqrt(x)], [sqrt(x), 1, 1], [sqrt(x), 1, 1]]
    for x in [0.0, 0.5, 2.0, 5.0]:
        sx = math.sqrt(x)
        sqQ, Dng, Aphi = agyrotropy_pointwise(x, 1.0, 1.0, sx, sx, 1.0, 1.0, 0.0, 0.0)
        assert abs(sqQ - 1.0) < 1e-12, f"Eq10 sqQ mismatch x={x}: {sqQ}"
        assert abs(Aphi - 2.0) < 1e-12, f"Eq10 Aphi mismatch x={x}: {Aphi}"
        exp_Dng = math.sqrt(8*(2*x+1))/(x+2)
        assert abs(Dng - exp_Dng) < 1e-12, f"Eq10 Dng mismatch x={x}: {Dng} vs {exp_Dng}"

    # Rotation invariance check
    ang = 0.73
    R = np.array([[math.cos(ang), -math.sin(ang), 0],
                  [math.sin(ang),  math.cos(ang), 0],
                  [0, 0, 1]])
    Pr = R @ P @ R.T
    br = R @ b
    sqQ2, Dng2, Aphi2 = agyrotropy_pointwise(
        Pr[0,0], Pr[1,1], Pr[2,2], Pr[0,1], Pr[0,2], Pr[1,2], br[0], br[1], br[2]
    )
    assert abs(sqQ2 - math.sqrt(3)/6) < 1e-12
    assert abs(Dng2 - math.sqrt(2)/3) < 1e-12
    assert abs(Aphi2 - 0.0) < 1e-12
    print("[unit_test] Agyrotropy formulas (Swisdak 2016 Eqs. 7,8,10,11 + rotation invariance) PASS")


def agyrotropy_pointwise(Pxx, Pyy, Pzz, Pxy, Pxz, Pyz, bx, by, bz):
    """Scalar/array vectorized computation of sqrt(Q), D_ng, A_phi_e."""
    b2 = bx*bx + by*by + bz*bz
    bm = np.sqrt(np.maximum(b2, 1e-30))
    bx, by, bz = bx/bm, by/bm, bz/bm

    I1 = Pxx + Pyy + Pzz
    I2 = Pxx*Pyy + Pxx*Pzz + Pyy*Pzz - (Pxy*Pxy + Pxz*Pxz + Pyz*Pyz)
    Ppar = (bx*bx*Pxx + by*by*Pyy + bz*bz*Pzz
            + 2.0*(bx*by*Pxy + bx*bz*Pxz + by*bz*Pyz))
    Pperp = 0.5 * (I1 - Ppar)

    denom_Q = np.maximum((I1 - Ppar) * (I1 + 3.0 * Ppar), 1e-30)
    Q = 1.0 - 4.0 * I2 / denom_Q
    Q = np.clip(Q, 0.0, 1.0)
    sqQ = np.sqrt(Q)

    # Aunai et al. (2013) D_ng = sqrt(8 * (P12^2+P13^2+P23^2)) / (Ppar + 2*Pperp)
    # Using Swisdak (2016) Eq. (12) exact identity: P12^2+P13^2+P23^2 = Q*(Pperp^2 + 2*Pperp*Ppar)
    off2 = Q * np.maximum(Pperp*Pperp + 2.0*Pperp*Ppar, 0.0)
    Dng = np.sqrt(8.0 * off2) / np.maximum(I1, 1e-30)

    # Scudder & Daughton (2008) A_phi_e = 2*|l1-l2|/(l1+l2) on perpendicular 2x2 sub-block
    # Build orthonormal (e1, e2) perpendicular to b: pick ref axis not parallel to b
    use_z = (np.abs(bx) > 0.9)
    rx = np.where(use_z, 0.0, 1.0)
    ry = np.zeros_like(rx)
    rz = np.where(use_z, 1.0, 0.0)
    # e1 = normalize(r - (r.b) b)
    rb = rx*bx + ry*by + rz*bz
    e1x, e1y, e1z = rx - rb*bx, ry - rb*by, rz - rb*bz
    e1m = np.sqrt(np.maximum(e1x*e1x + e1y*e1y + e1z*e1z, 1e-30))
    e1x, e1y, e1z = e1x/e1m, e1y/e1m, e1z/e1m
    # e2 = b x e1
    e2x = by*e1z - bz*e1y
    e2y = bz*e1x - bx*e1z
    e2z = bx*e1y - by*e1x

    def quad(ax, ay, az, cx, cy, cz):
        return (ax*(Pxx*cx + Pxy*cy + Pxz*cz)
                + ay*(Pxy*cx + Pyy*cy + Pyz*cz)
                + az*(Pxz*cx + Pyz*cy + Pzz*cz))

    P11 = quad(e1x, e1y, e1z, e1x, e1y, e1z)
    P22 = quad(e2x, e2y, e2z, e2x, e2y, e2z)
    P12 = quad(e1x, e1y, e1z, e2x, e2y, e2z)
    diff = np.sqrt(np.maximum((P11 - P22)**2 + 4.0*P12*P12, 0.0))
    Aphi = 2.0 * diff / np.maximum(P11 + P22, 1e-30)
    Aphi = np.clip(Aphi, 0.0, 2.0)
    return sqQ, Dng, Aphi


def read_snapshot(path):
    with open(path, 'rb') as f:
        hdr_i = struct.unpack('<4i', f.read(16))
        hdr_d = struct.unpack('<12d', f.read(96))
        nx, nz1, ppc, narr = hdr_i
        dx, dz, Lx, Lz, t_wpe, t_ci, B0, vA0, d_i, mi, wpe_wce, bg_ratio = hdr_d
        raw = np.fromfile(f, dtype=np.float32, count=narr * nx * nz1)
    arrs = raw.reshape(narr, nx, nz1).astype(np.float64)
    names = ['Ex','Ey','Ez','Bx','By','Bz',
             'ne','uex','uey','uez','Pexx','Peyy','Pezz','Pexy','Pexz','Peyz',
             'ni','uix','uiy','uiz']
    d = {k: arrs[i] for i, k in enumerate(names)}
    d['meta'] = dict(nx=nx, nz1=nz1, ppc=ppc, dx=dx, dz=dz, Lx=Lx, Lz=Lz,
                     t_wpe=t_wpe, t_ci=t_ci, B0=B0, vA0=vA0, d_i=d_i,
                     mi=mi, wpe_wce=wpe_wce, bg_ratio=bg_ratio)
    return d


def smooth_field(F, sigma_de, dx, dz):
    if sigma_de <= 0:
        return F.copy()
    sx, sz = sigma_de / dx, sigma_de / dz
    # Periodic in x, nearest in z
    return gaussian_filter(F, sigma=(sx, sz), mode=('wrap', 'nearest'))


def bilinear_sample(F, x, z, dx, dz, Lx, Lz):
    """Vectorized bilinear interpolation on (nx, nz1) grid, periodic x, clamped z."""
    nx, nz1 = F.shape
    nz = nz1 - 1
    sx = np.mod(x, Lx) / dx
    sz = np.clip(z, 0.0, Lz) / dz
    i0 = np.floor(sx).astype(np.int64) % nx
    i1 = (i0 + 1) % nx
    ax = sx - np.floor(sx)
    j0 = np.clip(np.floor(sz).astype(np.int64), 0, nz - 1)
    j1 = j0 + 1
    az = sz - j0
    return ((1-ax)*(1-az)*F[i0, j0] + ax*(1-az)*F[i1, j0]
            + (1-ax)*az*F[i0, j1] + ax*az*F[i1, j1])


def prepare_fields(snap, sigma_de=0.5, noise_frac=0.0, rng=None, eps_B_frac=0.0,
                   noise_order="after"):
    """
    Smooth and optionally add synthetic independent per-cell Gaussian noise to
    snapshot fields, then compute derived EDR diagnostics.

    noise_order:
      - 'after' (default): smooth clean fields by Gaussian width sigma_de first,
        then add independent per-cell Gaussian noise (unfiltered cell-scale noise).
      - 'before': add independent per-cell Gaussian noise to raw snapshot grids
        first, then apply 2D Gaussian smoothing of width sigma_de.
    """
    if noise_order not in ("after", "before"):
        raise ValueError(f"Unknown noise_order: {noise_order}")
    m = snap['meta']
    dx, dz = m['dx'], m['dz']
    p_ref = float(np.median(snap['Pexx'] + snap['Peyy'] + snap['Pezz']) / 3.0)
    f = {}
    for k in ['Ex','Ey','Ez','Bx','By','Bz',
              'ne','uex','uey','uez','Pexx','Peyy','Pezz','Pexy','Pexz','Peyz',
              'ni','uix','uiy','uiz']:
        def _add_noise(a):
            if noise_frac <= 0.0 or rng is None:
                return a
            # Independent per-cell Gaussian noise scaled to characteristic plasma amplitudes
            if k in ('Ex','Ey','Ez'):
                amp = noise_frac * 0.2 * m['B0'] * m['vA0']
                return a + rng.normal(0.0, amp, a.shape)
            elif k in ('Bx','By','Bz'):
                amp = noise_frac * 0.02 * m['B0']
                return a + rng.normal(0.0, amp, a.shape)
            elif k in ('uex','uey','uez'):
                amp = noise_frac * 0.5 * m['vA0']
                return a + rng.normal(0.0, amp, a.shape)
            elif k in ('uix','uiy','uiz'):
                amp = noise_frac * 0.1 * m['vA0']
                return a + rng.normal(0.0, amp, a.shape)
            elif k.startswith('Pe'):
                return a + rng.normal(0.0, noise_frac * 0.05 * p_ref, a.shape)
            return a

        if noise_order == "before":
            arr = smooth_field(_add_noise(snap[k].copy()), sigma_de, dx, dz)
        else:
            arr = _add_noise(smooth_field(snap[k], sigma_de, dx, dz))
        f[k] = arr

    # Derived fields in exact simulation frame (x=L, y=M, z=N)
    Ex, Ey, Ez = f['Ex'], f['Ey'], f['Ez']
    Bx, By, Bz = f['Bx'], f['By'], f['Bz']
    uex, uey, uez = f['uex'], f['uey'], f['uez']
    uix, uiy, uiz = f['uix'], f['uiy'], f['uiz']
    ne, ni = f['ne'], f['ni']

    # Current density from particle moments (e=1)
    Jx = ni*uix - ne*uex
    Jy = ni*uiy - ne*uey
    Jz = ni*uiz - ne*uez

    # Electron-frame electric field E'_e = E + u_e x B
    Epx = Ex + (uey*Bz - uez*By)
    Epy = Ey + (uez*Bx - uex*Bz)
    Epz = Ez + (uex*By - uey*Bx)
    Ep_mag = np.sqrt(Epx*Epx + Epy*Epy + Epz*Epz)

    # Energy conversion D_e = J . E'_e
    De = Jx*Epx + Jy*Epy + Jz*Epz
    Bmag = np.sqrt(np.maximum(Bx*Bx + By*By + Bz*Bz, 1e-30))
    bx, by, bz = Bx/Bmag, By/Bmag, Bz/Bmag
    Jpar = Jx*bx + Jy*by + Jz*bz
    Epar = Epx*bx + Epy*by + Epz*bz
    De_par = Jpar * Epar

    # ExB drift
    invB2 = 1.0 / np.maximum(Bx*Bx + By*By + Bz*Bz, 1e-30)
    vEx = (Ey*Bz - Ez*By) * invB2
    vEy = (Ez*Bx - Ex*Bz) * invB2
    vEz = (Ex*By - Ey*Bx) * invB2
    uediff = np.sqrt((uex-vEx)**2 + (uey-vEy)**2 + (uez-vEz)**2)

    # Agyrotropy / nongyrotropy
    sqQ, Dng, Aphi = agyrotropy_pointwise(
        f['Pexx'], f['Peyy'], f['Pezz'], f['Pexy'], f['Pexz'], f['Peyz'], Bx, By, Bz
    )

    # Exact-frame MFT: U_psi = (E_y / B_p^2) * (B_z xhat - B_x zhat) - u_{i,p}
    # Plus Galilean-invariant ion-frame MFT: E_ion = E + u_i x B
    Bp2 = Bx*Bx + Bz*Bz
    eps2 = (eps_B_frac * m['B0'])**2
    floor2 = max(eps2, (1e-3 * m['B0'])**2)
    Ey_ion = Ey + (uiz*Bx - uix*Bz)
    Upx = (Ey * Bz) / (Bp2 + floor2) - uix
    Upz = (-Ey * Bx) / (Bp2 + floor2) - uiz
    Upx_ion = (Ey_ion * Bz) / (Bp2 + floor2)
    Upz_ion = (-Ey_ion * Bx) / (Bp2 + floor2)
    # Raw divergence on grid (periodic x, centered z)
    dUpx_dx = (np.roll(Upx, -1, axis=0) - np.roll(Upx, 1, axis=0)) / (2.0 * dx)
    dUpz_dz = np.gradient(Upz, dz, axis=1)
    div_Upsi = dUpx_dx + dUpz_dz
    dUpxi_dx = (np.roll(Upx_ion, -1, axis=0) - np.roll(Upx_ion, 1, axis=0)) / (2.0 * dx)
    dUpzi_dz = np.gradient(Upz_ion, dz, axis=1)
    div_Upsi_ion = dUpxi_dx + dUpzi_dz
    fce_loc = Bmag / (2.0 * math.pi)
    fce_up = math.sqrt(1.0 + m['bg_ratio']**2) * m['B0'] / (2.0 * math.pi)

    f.update(dict(
        Jx=Jx, Jy=Jy, Jz=Jz, Epx=Epx, Epy=Epy, Epz=Epz, Ep_mag=Ep_mag,
        De=De, De_par=De_par, Bmag=Bmag, uediff=uediff,
        vEx=vEx, vEy=vEy, vEz=vEz,
        sqQ=sqQ, Dng=Dng, Aphi=Aphi,
        Upx=Upx, Upz=Upz, Upx_ion=Upx_ion, Upz_ion=Upz_ion,
        div_Upsi=div_Upsi, div_Upsi_ion=div_Upsi_ion, fce_loc=fce_loc, fce_up=fce_up,
    ))
    return f


def find_xpoint_from_flux(snap, mode="recon"):
    """
    Locate the primary topological X-point saddle (xX, zX) purely from the
    UNPERTURBED magnetic field (Bx, Bz) via the in-plane flux function psi
    (d psi / dx = Bz, d psi / dz = -Bx). Uses zero E', zero P_e, zero MFT.
    """
    if mode != "recon":
        return None, 0.0
    m = snap['meta']
    dx, dz, Lx, Lz = m['dx'], m['dz'], m['Lx'], m['Lz']
    nx, nz1 = snap['Bz'].shape
    z = np.arange(nz1) * dz
    zc = 0.5 * Lz
    jm = int(np.argmin(np.abs(z - zc)))

    # Integrate midplane Bz along x to obtain flux function psi_mid(x).
    # Average over the 3 midplane rows (jm-1..jm+1) of unperturbed Bz to stay
    # completely immune to single-cell PIC shot noise without smoothing E' or J.
    j_lo, j_hi = max(0, jm - 1), min(nz1 - 1, jm + 1)
    Bz_mid = np.mean(snap['Bz'][:, j_lo:j_hi + 1], axis=1)
    # Periodic trapezoidal integral along x: psi[i] = int_0^{x_i} Bz dx
    psi_mid = np.zeros(nx, dtype=np.float64)
    psi_mid[1:] = np.cumsum(0.5 * (Bz_mid[:-1] + Bz_mid[1:]) * dx)
    # Remove any tiny linear drift from non-zero mean Bz
    mean_bz = float(np.mean(Bz_mid))
    psi_mid -= mean_bz * (np.arange(nx) * dx)

    # Main X-point (where Bz crosses 0 upward: d^2 psi / dx^2 > 0) is the global
    # minimum of psi_mid(x) in the central search band x in [0.2 Lx, 0.8 Lx].
    x = np.arange(nx) * dx
    in_band = (x >= 0.2 * Lx) & (x <= 0.8 * Lx)
    band_idx = np.where(in_band)[0]
    ix = int(band_idx[np.argmin(psi_mid[band_idx])])
    # Sub-cell parabolic refinement of the minimum of psi_mid
    im = (ix - 1) % nx
    ip = (ix + 1) % nx
    denom = (psi_mid[im] - 2.0 * psi_mid[ix] + psi_mid[ip])
    if denom > 1e-30:
        delta_i = np.clip(0.5 * (psi_mid[im] - psi_mid[ip]) / denom, -0.5, 0.5)
    else:
        delta_i = 0.0
    xX = float((ix + delta_i) * dx) % Lx

    # Refine zX along the neutral sheet at x = xX by maximizing psi_z(z) = -int Bx dz
    # within |z - Lz/2| <= 1.5 d_i.
    Bx_col = np.mean(snap['Bx'][[im, ix, ip], :], axis=0)
    psi_z = np.zeros(nz1, dtype=np.float64)
    psi_z[1:] = -np.cumsum(0.5 * (Bx_col[:-1] + Bx_col[1:]) * dz)
    z_band = np.where(np.abs(z - zc) <= 1.5 * m['d_i'])[0]
    iz = int(z_band[np.argmax(psi_z[z_band])])
    if 0 < iz < nz1 - 1:
        dz_den = (psi_z[iz - 1] - 2.0 * psi_z[iz] + psi_z[iz + 1])
        if dz_den < -1e-30:
            delta_j = np.clip(0.5 * (psi_z[iz - 1] - psi_z[iz + 1]) / dz_den, -0.5, 0.5)
        else:
            delta_j = 0.0
    else:
        delta_j = 0.0
    zX = float((iz + delta_j) * dz)

    # Diagnostic reconnection electric field E_R at (xX, zX) from unperturbed Ey
    # averaged over a 1 d_e x 1 d_e patch around (xX, zX) (for metadata only, NOT used in mask).
    Ey_ref = smooth_field(snap['Ey'], 0.5, dx, dz)
    E_R = float(bilinear_sample(Ey_ref, np.array([xX]), np.array([zX]), dx, dz, Lx, Lz)[0]) / (m['B0'] * m['vA0'])
    return (xX, zX), E_R


def build_edr_mask(snap, mask_type="geom_box", half_L_de=4.0, half_N_de=1.5,
                   e_thresh_frac=0.2, ref_sigma_de=0.5, mode="recon"):
    """
    Construct a fixed ground-truth EDR mask ONCE per snapshot from the UNPERTURBED
    snapshot fields. Kept strictly invariant across smoothing, noise, tilt, d_sc,
    and regularization sweeps.

    Supported mask_type values:
      - 'geom_box' (default, zero E'): purely magnetic-topological electron-scale box
          |x - xX| <= half_L_de, |z - zX| <= half_N_de centered on the unperturbed
          magnetic flux saddle (xX, zX). Uses no E', no J, no P_e, and no MFT.
      - 'j_e_sheet' (zero E'): contiguous out-of-plane electron current layer
          containing (xX, zX) where unperturbed (ref_sigma_de) |n_e u_{e,M}| exceeds
          background + e_thresh_frac * (peak - background), within 2 d_i x 1 d_i.
      - 'fixed_EpM' (legacy comparison): contiguous region containing (xX, zX) where
          unperturbed (ref_sigma_de, noise=0) |E'_{e,M}| >= e_thresh_frac * max|E'_{e,M}|.
    """
    m = snap['meta']
    nx, nz1 = snap['Ey'].shape
    if mode != "recon":
        return None, np.zeros((nx, nz1), dtype=bool), 0.0

    xX, E_R = find_xpoint_from_flux(snap, mode=mode)
    xX0, zX0 = xX
    dx, dz, Lx, Lz = m['dx'], m['dz'], m['Lx'], m['Lz']
    x = np.arange(nx) * dx
    z = np.arange(nz1) * dz
    # Periodic x-distance to xX0
    dx_p = np.abs(((x - xX0 + 0.5 * Lx) % Lx) - 0.5 * Lx)
    dz_p = np.abs(z - zX0)

    if mask_type == "geom_box":
        mask = (dx_p[:, None] <= half_L_de) & (dz_p[None, :] <= half_N_de)
        return xX, mask, E_R

    if mask_type == "geom_ellipse":
        mask = ((dx_p[:, None] / half_L_de)**2 + (dz_p[None, :] / half_N_de)**2) <= 1.0
        return xX, mask, E_R

    # Unperturbed clean reference fields (sigma=ref_sigma_de, noise=0) for field-based masks
    f_ref = prepare_fields(snap, sigma_de=ref_sigma_de, noise_frac=0.0, rng=None, eps_B_frac=0.0)
    ix = int(round(xX0 / dx)) % nx
    iz = int(np.clip(round(zX0 / dz), 0, nz1 - 1))
    dist2 = dx_p[:, None]**2 + dz_p[None, :]**2

    if mask_type == "j_e_sheet":
        JeM = np.abs(f_ref['ne'] * f_ref['uey'])
        # Upstream baseline away from neutral sheet
        bg = float(np.median(JeM[:, (dz_p >= 2.0 * m['d_i'])]))
        local_win = (dx_p[:, None] <= 2.0 * m['d_i']) & (dz_p[None, :] <= 1.0 * m['d_i'])
        peak = float(np.max(np.where(local_win, JeM, 0.0)))
        thr = bg + e_thresh_frac * max(peak - bg, 0.0)
        above = (JeM >= thr) & local_win
        lbl, _ = label(above)
        seed_lbl = lbl[ix, iz]
        if seed_lbl == 0:
            near = dist2 <= (1.5 * m['d_i'])**2
            sub_lbl = np.where(near & above, lbl, 0)
            if np.any(sub_lbl > 0):
                vals = np.unique(sub_lbl[sub_lbl > 0])
                best = min(vals, key=lambda v: np.min(dist2[lbl == v]))
                mask = (lbl == best)
            else:
                mask = (dx_p[:, None] <= half_L_de) & (dz_p[None, :] <= half_N_de)
        else:
            mask = (lbl == seed_lbl)
        return xX, mask, E_R

    if mask_type == "fixed_EpM":
        zc = 0.5 * Lz
        band = np.abs(z - zc) <= 1.5 * m['d_i']
        x_ok = (x >= 0.25 * Lx) & (x <= 0.75 * Lx)
        EpM = np.abs(f_ref['Epy'])
        peak_EpM = float(np.max(np.where(x_ok[:, None] & band[None, :], EpM, 0.0)))
        if peak_EpM < 0.01 * m['B0'] * m['vA0']:
            return xX, np.zeros_like(EpM, dtype=bool), E_R
        above = (EpM >= e_thresh_frac * peak_EpM) & (np.abs(z - zc)[None, :] <= 2.5 * m['d_i'])
        lbl, _ = label(above)
        seed_lbl = lbl[ix, iz]
        if seed_lbl == 0:
            near = dist2 <= (1.5 * m['d_i'])**2
            sub_lbl = np.where(near & above, lbl, 0)
            if np.any(sub_lbl > 0):
                vals = np.unique(sub_lbl[sub_lbl > 0])
                best = min(vals, key=lambda v: np.min(dist2[lbl == v]))
                mask = (lbl == best)
            else:
                mask = dist2 <= (1.0 * m['d_e'])**2
        else:
            mask = (lbl == seed_lbl)
        return xX, mask, E_R

    raise ValueError(f"Unknown mask_type: {mask_type}")


def find_xpoint_and_edr(snap_or_f, m=None, e_thresh_frac=0.2, mode="recon"):
    """Backward-compatible wrapper around build_edr_mask (unperturbed geom_box)."""
    if 'meta' in snap_or_f:
        return build_edr_mask(snap_or_f, mask_type="geom_box", mode=mode)
    raise TypeError("find_xpoint_and_edr now requires the raw unperturbed snapshot dict (containing 'meta') to prevent mask leakage across smoothing/noise.")


def rotation_matrix_LMN(tilt_deg_LN, tilt_deg_LM, tilt_deg_MN):
    """Build 3x3 rotation matrix from simulation (L,M,N) to perturbed (L',M',N')."""
    a, b, c = map(math.radians, (tilt_deg_LN, tilt_deg_LM, tilt_deg_MN))
    Ry = np.array([[math.cos(a), 0, math.sin(a)], [0, 1, 0], [-math.sin(a), 0, math.cos(a)]])
    Rx = np.array([[1, 0, 0], [0, math.cos(c), -math.sin(c)], [0, math.sin(c), math.cos(c)]])
    Rm = np.array([[math.cos(b), -math.sin(b), 0], [math.sin(b), math.cos(b), 0], [0, 0, 1]])
    return Rx @ Rm @ Ry


def compute_crossing_scores(f, m, xs, zs, tx, tz, xX_mask,
                            tilt_R=None, d_sc_de=4.0, eps_B_frac=0.0):
    """
    Evaluate all EDR diagnostics along a virtual spacecraft trajectory (xs, zs)
    with unit tangent (tx, tz) in the simulation L-N plane.
    """
    dx, dz, Lx, Lz = m['dx'], m['dz'], m['Lx'], m['Lz']
    B0, vA0 = m['B0'], m['vA0']
    d_e = 1.0
    J0 = B0 / d_e
    E0 = 0.1 * B0 * vA0
    norm_De = E0 * J0

    def samp(key):
        return bilinear_sample(f[key], xs, zs, dx, dz, Lx, Lz)

    Ex, Ey, Ez = samp('Ex'), samp('Ey'), samp('Ez')
    Bx, By, Bz = samp('Bx'), samp('By'), samp('Bz')
    uex, uey, uez = samp('uex'), samp('uey'), samp('uez')
    uix, uiy, uiz = samp('uix'), samp('uiy'), samp('uiz')
    De = samp('De') / norm_De
    De_par = samp('De_par') / norm_De
    Ep_mag = samp('Ep_mag') / (B0 * vA0)
    uediff = samp('uediff') / vA0
    sqQ = samp('sqQ')
    Dng = samp('Dng')
    Aphi = samp('Aphi')
    fce_loc = samp('fce_loc')
    vEx, vEy, vEz = samp('vEx'), samp('vEy'), samp('vEz')

    # Apply LMN tilt if provided (simulates MVA / knotted-EDR coordinate error!)
    if tilt_R is not None:
        BL, BM, BN = tilt_R @ np.vstack([Bx, By, Bz])
        EL, EM, EN = tilt_R @ np.vstack([Ex, Ey, Ez])
        ueL, ueM, ueN = tilt_R @ np.vstack([uex, uey, uez])
        uiL, uiM, uiN = tilt_R @ np.vstack([uix, uiy, uiz])
        vEL, vEM, vEN = tilt_R @ np.vstack([vEx, vEy, vEz])
    else:
        BL, BM, BN = Bx, By, Bz
        EL, EM, EN = Ex, Ey, Ez
        ueL, ueM, ueN = uex, uey, uez
        uiL, uiM, uiN = uix, uiy, uiz
        vEL, vEM, vEN = vEx, vEy, vEz

    # Electron outflow jet metrics (subtract mean background drift in L at trajectory ends)
    ueL_rel = ueL - 0.5 * (np.median(ueL[:5]) + np.median(ueL[-5:]))
    # Signed reversal metric: positive iff jet goes both positive and negative
    ueL_rev = max(0.0, min(float(np.max(ueL_rel)), float(-np.min(ueL_rel)))) / vA0
    ueL_rev_raw = max(0.0, min(float(np.max(ueL)), float(-np.min(ueL)))) / vA0
    ueL_peak = float(np.max(np.abs(ueL_rel))) / vA0
    ue_mag_max = float(np.max(np.sqrt(ueL**2 + ueM**2 + ueN**2))) / vA0

    # MFT velocity along trajectory in (L', M', N') frame (raw Qi2022 and Galilean-invariant ion-frame)
    Bp2 = BL*BL + BN*BN
    floor2 = max((eps_B_frac * B0)**2, (1e-3 * B0)**2)
    UL = (EM * BN) / (Bp2 + floor2) - uiL
    UN = (-EM * BL) / (Bp2 + floor2) - uiN
    EM_ion = EM + (uiN * BL - uiL * BN)
    UL_ion = (EM_ion * BN) / (Bp2 + floor2)
    UN_ion = (-EM_ion * BL) / (Bp2 + floor2)

    mft_bidir = min(float(np.max(np.abs(UL))), float(np.max(np.abs(UN)))) / vA0
    mft_ion_bidir = min(float(np.max(np.abs(UL_ion))), float(np.max(np.abs(UN_ion)))) / vA0
    mft_bidir_clip = min(float(np.max(np.abs(np.clip(UL, -20*vA0, 20*vA0)))),
                         float(np.max(np.abs(np.clip(UN, -20*vA0, 20*vA0))))) / vA0
    mft_L_rev = max(0.0, min(float(np.max(UL)), float(-np.min(UL)))) / vA0
    mft_N_rev = max(0.0, min(float(np.max(UN)), float(-np.min(UN)))) / vA0
    mft_sign_bidir = min(mft_L_rev, mft_N_rev)
    mft_ion_sign_bidir = min(max(0.0, min(float(np.max(UL_ion)), float(-np.min(UL_ion)))),
                             max(0.0, min(float(np.max(UN_ion)), float(-np.min(UN_ion))))) / vA0
    exb3d_bidir = min(float(np.max(np.abs(vEL - uiL))), float(np.max(np.abs(vEN - uiN)))) / vA0

    # MFT divergence estimators:
    div_exact = float(np.max(np.abs(samp('div_Upsi')) / np.maximum(fce_loc, 1e-30)))
    div_ion_exact = float(np.max(np.abs(samp('div_Upsi_ion')) / np.maximum(fce_loc, 1e-30)))

    R_tri = d_sc_de / math.sqrt(3.0)
    angs = (0.0, 2.0*math.pi/3.0, 4.0*math.pi/3.0)
    div_tri = np.zeros_like(xs)
    div_tri_ion = np.zeros_like(xs)
    for ang in angs:
        ox = R_tri * math.cos(ang)
        oz = R_tri * math.sin(ang)
        px, pz = xs + ox, zs + oz
        bxs = bilinear_sample(f['Bx'], px, pz, dx, dz, Lx, Lz)
        bys = bilinear_sample(f['By'], px, pz, dx, dz, Lx, Lz)
        bzs = bilinear_sample(f['Bz'], px, pz, dx, dz, Lx, Lz)
        exs = bilinear_sample(f['Ex'], px, pz, dx, dz, Lx, Lz)
        eys = bilinear_sample(f['Ey'], px, pz, dx, dz, Lx, Lz)
        ezs = bilinear_sample(f['Ez'], px, pz, dx, dz, Lx, Lz)
        uixs = bilinear_sample(f['uix'], px, pz, dx, dz, Lx, Lz)
        uizs = bilinear_sample(f['uiz'], px, pz, dx, dz, Lx, Lz)
        if tilt_R is not None:
            uiys = bilinear_sample(f['uiy'], px, pz, dx, dz, Lx, Lz)
            bL, bM, bN = tilt_R @ np.vstack([bxs, bys, bzs])
            eL, eM, eN = tilt_R @ np.vstack([exs, eys, ezs])
            uL_i, uM_i, uN_i = tilt_R @ np.vstack([uixs, uiys, uizs])
        else:
            bL, bM, bN = bxs, bys, bzs
            eL, eM, eN = exs, eys, ezs
            uL_i, uN_i = uixs, uizs
        bp2 = bL*bL + bN*bN + floor2
        uL = (eM * bN) / bp2 - uL_i
        uN = (-eM * bL) / bp2 - uN_i
        em_i = eM + (uN_i * bL - uL_i * bN)
        uLi = (em_i * bN) / bp2
        uNi = (-em_i * bL) / bp2
        kx = (2.0 / (3.0 * R_tri)) * math.cos(ang)
        kz = (2.0 / (3.0 * R_tri)) * math.sin(ang)
        div_tri += kx * uL + kz * uN
        div_tri_ion += kx * uLi + kz * uNi
    mft_div_sc = float(np.max(np.abs(div_tri) / np.maximum(fce_loc, 1e-30)))
    mft_div_ion_sc = float(np.max(np.abs(div_tri_ion) / np.maximum(fce_loc, 1e-30)))

    # Quadrupole sign-aligned MFT score: signed projection of div_Upsi_ion onto (BL^2 - BN^2)/Bp^2
    # Near a genuine X-line (E_M > 0), div(U_psi) ~ E_M(bL+bN)(BL^2 - BN^2)/Bp^4 has POSITIVE product with (BL^2 - BN^2)!
    quad_w = (BL*BL - BN*BN) / (Bp2 + floor2)
    mft_quad_sc = float(np.max((div_tri_ion / np.maximum(fce_loc, 1e-30)) * quad_w))

    ds = float(np.hypot(xs[1]-xs[0], zs[1]-zs[0])) if len(xs) > 1 else 0.25
    Ut = UL * tx + UN * tz
    mft_div_1sc = float(np.max(np.abs(np.gradient(Ut, ds)) / np.maximum(fce_loc, 1e-30)))

    De_pos_max = float(np.max(De))
    De_abs_max = float(np.max(np.abs(De)))
    mft_and_De = min(mft_bidir / 0.5, max(De_pos_max, 0.0) / 0.1)
    mft_div_and_De = min(mft_div_ion_sc / 0.05, max(De_pos_max, 0.0) / 0.1)
    mft_sign_and_De = min(mft_ion_sign_bidir / 0.5, max(De_pos_max, 0.0) / 0.1)

    return dict(
        sqQ=float(np.max(sqQ)),
        Dng=float(np.max(Dng)),
        Aphi=float(np.max(Aphi)),
        De_pos=De_pos_max,
        De_abs=De_abs_max,
        De_par=float(np.max(np.abs(De_par))),
        Ep_mag=float(np.max(Ep_mag)),
        uediff=float(np.max(uediff)),
        ueL_rev=ueL_rev,
        ueL_rev_raw=ueL_rev_raw,
        ueL_peak=ueL_peak,
        mft_bidir=mft_bidir,
        mft_ion_bidir=mft_ion_bidir,
        mft_bidir_clip=mft_bidir_clip,
        mft_sign_bidir=mft_sign_bidir,
        mft_ion_sign_bidir=mft_ion_sign_bidir,
        exb3d_bidir=exb3d_bidir,
        mft_div_exact=div_exact,
        mft_div_ion_exact=div_ion_exact,
        mft_div_sc=mft_div_sc,
        mft_div_ion_sc=mft_div_ion_sc,
        mft_quad_sc=mft_quad_sc,
        mft_div_1sc=mft_div_1sc,
        mft_and_De=mft_and_De,
        mft_div_and_De=mft_div_and_De,
        mft_sign_and_De=mft_sign_and_De,
    )


def sample_crossings(f, m, edr_mask, xX, mode, n_pos=250, n_neg=250,
                     crossing_type="oblique", seed=123,
                     tilt_sigma_deg=0.0, d_sc_de=4.0, eps_B_frac=0.0,
                     neg_sub="all", ds_de=0.25, traj_len_di=10.0):
    """
    Generate virtual spacecraft crossings with ground-truth labels:
      1 = passes through active EDR mask (recon runs only)
      0 = misses EDR mask (exhaust/separatrix/background in recon runs,
          or any current-sheet crossing in non-reconnecting control runs)
    """
    rng = np.random.default_rng(seed)
    tilt_rng = np.random.default_rng(seed + 99991)
    dx, dz, Lx, Lz, d_i = m['dx'], m['dz'], m['Lx'], m['Lz'], m['d_i']
    zc = 0.5 * Lz
    L_traj = min(traj_len_di * d_i, 0.9 * Lz)
    ns = max(16, int(round(L_traj / ds_de)))
    s_grid = np.linspace(-0.5 * L_traj, 0.5 * L_traj, ns)

    def make_angle():
        if crossing_type == "normal":
            return math.radians(rng.uniform(75.0, 105.0))
        elif crossing_type == "horizontal":
            return math.radians(rng.uniform(-15.0, 15.0))
        else:  # oblique / general (magnetopause-like)
            a = rng.uniform(25.0, 155.0)
            return math.radians(a)

    def make_tilt():
        if tilt_sigma_deg <= 0.0:
            return None
        return rotation_matrix_LMN(
            tilt_rng.normal(0.0, tilt_sigma_deg),
            tilt_rng.normal(0.0, tilt_sigma_deg),
            tilt_rng.normal(0.0, tilt_sigma_deg),
        )

    rows = []
    if mode == "recon" and xX is not None:
        xX0, zX0 = xX
        # Positives: crossings targeted through or near EDR mask
        got_pos = 0
        tries = 0
        while got_pos < n_pos and tries < n_pos * 20:
            tries += 1
            ang = make_angle()
            tx, tz = math.cos(ang), math.sin(ang)
            # Sample anchor inside bounding box of EDR mask
            ixs, izs = np.where(edr_mask)
            k = rng.integers(0, len(ixs))
            ax = ixs[k] * dx + rng.uniform(-0.2, 0.2) * d_i
            az = izs[k] * dz + rng.uniform(-0.2, 0.2) * d_i
            xs = ax + s_grid * tx
            zs = az + s_grid * tz
            if np.min(zs) < 0.5*d_i or np.max(zs) > Lz - 0.5*d_i:
                # Clip to interior
                ok = (zs >= 0.3*d_i) & (zs <= Lz - 0.3*d_i)
                if np.sum(ok) < 16:
                    continue
                xs, zs = xs[ok], zs[ok]
            # Check ground truth: hits edr_mask
            hit = np.any(bilinear_sample(edr_mask.astype(float), xs, zs, dx, dz, Lx, Lz) > 0.5)
            if not hit:
                continue
            sc = compute_crossing_scores(f, m, xs, zs, tx, tz, edr_mask,
                                         tilt_R=make_tilt(), d_sc_de=d_sc_de, eps_B_frac=eps_B_frac)
            sc['label'] = 1
            sc['src'] = 'edr'
            rows.append(sc)
            got_pos += 1

        # Negatives: exhaust / separatrix / off-EDR current-sheet crossings (|x - xX| >= 2.5 d_i)
        got_neg = 0
        tries = 0
        while got_neg < n_neg and tries < n_neg * 20:
            tries += 1
            ang = make_angle()
            tx, tz = math.cos(ang), math.sin(ang)
            # Choose anchor across current sheet well away from X-point (avoid O-point? No, include exhaust & O-point!)
            offset = rng.choice([-1.0, 1.0]) * rng.uniform(3.0 * d_i, 0.45 * Lx)
            ax = (xX0 + offset) % Lx
            az = zc + rng.uniform(-1.0, 1.0) * d_i
            xs = ax + s_grid * tx
            zs = az + s_grid * tz
            ok = (zs >= 0.3*d_i) & (zs <= Lz - 0.3*d_i)
            if np.sum(ok) < 16:
                continue
            xs, zs = xs[ok], zs[ok]
            hit = np.any(bilinear_sample(edr_mask.astype(float), xs, zs, dx, dz, Lx, Lz) > 0.5)
            if hit:
                continue
            sc = compute_crossing_scores(f, m, xs, zs, tx, tz, edr_mask,
                                         tilt_R=make_tilt(), d_sc_de=d_sc_de, eps_B_frac=eps_B_frac)
            sc['label'] = 0
            sc['src'] = 'exhaust'
            rows.append(sc)
            got_neg += 1
    else:
        # Non-reconnecting control sheet: all crossings through zc are hard negatives (label=0)
        got_neg = 0
        tries = 0
        while got_neg < n_neg and tries < n_neg * 10:
            tries += 1
            ang = make_angle()
            tx, tz = math.cos(ang), math.sin(ang)
            ax = rng.uniform(0.0, Lx)
            az = zc + rng.uniform(-1.0, 1.0) * d_i
            xs = ax + s_grid * tx
            zs = az + s_grid * tz
            ok = (zs >= 0.3*d_i) & (zs <= Lz - 0.3*d_i)
            if np.sum(ok) < 16:
                continue
            xs, zs = xs[ok], zs[ok]
            sc = compute_crossing_scores(f, m, xs, zs, tx, tz, None,
                                         tilt_R=make_tilt(), d_sc_de=d_sc_de, eps_B_frac=eps_B_frac)
            sc['label'] = 0
            sc['src'] = mode
            rows.append(sc)
            got_neg += 1
    return rows


def fast_auc(y, s):
    """Exact AUROC via average ranks (Mann-Whitney U), ~50x faster than sklearn for bootstraps."""
    n1 = int(np.sum(y == 1))
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return 0.5
    order = np.argsort(s, kind='mergesort')
    s_sorted = s[order]
    # Handle ties with average ranks (1-indexed)
    n = len(s)
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i + 1
        while j < n and s_sorted[j] == s_sorted[i]:
            j += 1
        avg_r = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_r
        i = j
    sum_pos = float(np.sum(ranks[y == 1]))
    return (sum_pos - 0.5 * n1 * (n1 + 1)) / (n1 * n0)


def fast_auc_boot_matrix(s_pos, s_neg, pi_mat, ni_mat):
    """Vectorized exact bootstrap AUROC for B resamples using rank-sum (no ties approximation: exact midrank via searchsorted)."""
    # Exact AUROC(pos, neg) = mean_{p,q}(I(p>q) + 0.5*I(p==q)).
    # For sorted neg array q_sorted of length n0:
    #   count(p > q) = searchsorted(q_sorted, p, side='left')
    #   count(p >= q) = searchsorted(q_sorted, p, side='right')
    # Exact and O((n0 + n1) log n0) per resample -> >100x faster than sklearn!
    B = pi_mat.shape[0]
    n1 = pi_mat.shape[1]
    n0 = ni_mat.shape[1]
    out = np.empty(B, dtype=np.float64)
    inv_denom = 1.0 / (n1 * n0)
    for b in range(B):
        p = s_pos[pi_mat[b]]
        q = np.sort(s_neg[ni_mat[b]])
        lt = np.searchsorted(q, p, side='left')
        le = np.searchsorted(q, p, side='right')
        out[b] = 0.5 * float(np.sum(lt + le)) * inv_denom
    return out


def roc_summary(rows, metrics, n_boot=300, seed=0):
    y = np.array([r['label'] for r in rows])
    rng = np.random.default_rng(seed)
    res = {}
    pos_idx = np.where(y == 1)[0]
    neg_idx = np.where(y == 0)[0]
    n1, n0 = len(pos_idx), len(neg_idx)
    if n1 < 5 or n0 < 5:
        return res
    pi_mat = rng.integers(0, n1, size=(n_boot, n1))
    ni_mat = rng.integers(0, n0, size=(n_boot, n0))
    for met in metrics:
        s = np.array([r[met] for r in rows], dtype=np.float64)
        if np.all(~np.isfinite(s)):
            continue
        s_pos = s[pos_idx]
        s_neg = s[neg_idx]
        q_sorted = np.sort(s_neg)
        auc = 0.5 * float(np.sum(np.searchsorted(q_sorted, s_pos, 'left')
                                 + np.searchsorted(q_sorted, s_pos, 'right'))) / (n1 * n0)
        fpr, tpr, thr = roc_curve(y, s)
        def tpr_at(target_fpr):
            ok = fpr <= target_fpr
            return float(np.max(tpr[ok])) if np.any(ok) else 0.0
        aucs = fast_auc_boot_matrix(s_pos, s_neg, pi_mat, ni_mat)
        lo, hi = float(np.percentile(aucs, 2.5)), float(np.percentile(aucs, 97.5))
        entry = dict(auroc=auc, ci95=[lo, hi],
                     tpr_at_fpr01=tpr_at(0.01), tpr_at_fpr05=tpr_at(0.05), tpr_at_fpr10=tpr_at(0.10),
                     pos_med=float(np.median(s_pos)), neg_med=float(np.median(s_neg)))
        # Published Qi et al. (2022) operating points
        if met in ('mft_bidir', 'mft_ion_bidir', 'mft_bidir_clip', 'mft_sign_bidir', 'mft_ion_sign_bidir', 'exb3d_bidir'):
            entry['pub_thr'] = 0.5
            entry['pub_tpr'] = float(np.mean(s_pos >= 0.5))
            entry['pub_fpr'] = float(np.mean(s_neg >= 0.5))
        elif met in ('mft_div_exact', 'mft_div_ion_exact', 'mft_div_sc', 'mft_div_ion_sc', 'mft_div_1sc'):
            entry['pub_thr'] = 0.05
            entry['pub_tpr'] = float(np.mean(s_pos >= 0.05))
            entry['pub_fpr'] = float(np.mean(s_neg >= 0.05))
        elif met in ('mft_and_De', 'mft_div_and_De', 'mft_sign_and_De'):
            entry['pub_thr'] = 1.0
            entry['pub_tpr'] = float(np.mean(s_pos >= 1.0))
            entry['pub_fpr'] = float(np.mean(s_neg >= 1.0))
        res[met] = entry
    return res


def unit_test_noise_order():
    """Verify prepare_fields noise_order ('after' vs 'before') RMS behavior and zero-noise identity."""
    nx, nz1 = 64, 65
    snap = {k: np.zeros((nx, nz1), dtype=np.float64) for k in [
        'Ex','Ey','Ez','Bx','By','Bz',
        'ne','uex','uey','uez','Pexx','Peyy','Pezz','Pexy','Pexz','Peyz',
        'ni','uix','uiy','uiz'
    ]}
    snap['Bx'][:] = 1.0
    snap['ne'][:] = 1.0
    snap['ni'][:] = 1.0
    snap['Pexx'][:] = snap['Peyy'][:] = snap['Pezz'][:] = 0.2
    snap['meta'] = dict(nx=nx, nz1=nz1, ppc=64, dx=0.5, dz=0.5, Lx=32.0, Lz=32.0,
                        t_wpe=0.0, t_ci=0.0, B0=1.0, vA0=0.2, d_i=5.0,
                        mi=25.0, wpe_wce=1.5, bg_ratio=4.0)
    f0_a = prepare_fields(snap, sigma_de=1.0, noise_frac=0.0, rng=np.random.default_rng(1), noise_order='after')
    f0_b = prepare_fields(snap, sigma_de=1.0, noise_frac=0.0, rng=np.random.default_rng(1), noise_order='before')
    assert np.max(np.abs(f0_a['Ey'] - f0_b['Ey'])) == 0.0
    f_a = prepare_fields(snap, sigma_de=1.0, noise_frac=1.0, rng=np.random.default_rng(42), noise_order='after')
    f_b = prepare_fields(snap, sigma_de=1.0, noise_frac=1.0, rng=np.random.default_rng(42), noise_order='before')
    amp = 0.2 * 1.0 * 0.2
    rms_a = float(np.std(f_a['Ey']))
    rms_b = float(np.std(f_b['Ey'][:, 8:-8]))  # interior away from nearest-z boundary
    assert abs(rms_a / amp - 1.0) < 0.05, f"Unfiltered RMS mismatch: {rms_a/amp}"
    assert abs(rms_b / amp - 0.1411) < 0.03, f"Pre-filtered 1.0 d_e RMS mismatch: {rms_b/amp}"
    print(f"[unit_test] prepare_fields noise_order ('after'={rms_a/amp:.3f}x, 'before'={rms_b/amp:.3f}x at sigma=1 d_e) PASS")


if __name__ == '__main__':
    unit_test_agyrotropy()
    unit_test_noise_order()
