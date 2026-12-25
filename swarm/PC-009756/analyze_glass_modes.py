#!/usr/bin/env python3
"""
Exact sparse Hessian, soft vibrational modes, cubic fold thresholds, non-affine
shear modulus, local structural/elastic/stress heterogeneity, and anomalous
elasticity screening coefficient kappa_e for 2D Ozawa-Berthier-Biroli-Tarjus glass.
"""
import glob, os, struct, sys
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter

R_RATIO = 0.449
EPS_NA = 0.2
XC = 1.25
XC2 = 1.5625
C0 = -28.0 * XC**-12
C1 =  48.0 * XC**-14
C2 = -21.0 * XC**-16
D_MIN = 0.5 * (1.0 + R_RATIO)
D_MAX = D_MIN / R_RATIO

def read_cfg_bin(path):
    with open(path, 'rb') as f:
        N = struct.unpack('<i', f.read(4))[0]
        L, gamma, _ = struct.unpack('<ddd', f.read(24))
        x = np.fromfile(f, dtype=np.float64, count=N)
        y = np.fromfile(f, dtype=np.float64, count=N)
        d = np.fromfile(f, dtype=np.float64, count=N)
    return N, L, gamma, x, y, d

def read_disp_bin(path):
    with open(path, 'rb') as f:
        N = struct.unpack('<i', f.read(4))[0]
        gamma, dsig = struct.unpack('<dd', f.read(16))
        x = np.fromfile(f, dtype=np.float64, count=N)
        y = np.fromfile(f, dtype=np.float64, count=N)
        ux = np.fromfile(f, dtype=np.float64, count=N)
        uy = np.fromfile(f, dtype=np.float64, count=N)
    return N, gamma, dsig, x, y, ux, uy

def build_pairs_and_hessian(N, L, gamma, x, y, d):
    gw = gamma - np.floor(gamma + 0.5)
    assert abs(gw) < 1e-9, "Expected gamma ~ 0 for unloaded Hessian"
    pts = np.column_stack([np.mod(x, L), np.mod(y, L)])
    tree = cKDTree(pts, boxsize=[L, L])
    rcut_max = XC * D_MAX
    pairs = tree.query_pairs(r=rcut_max, output_type='ndarray')
    ii = pairs[:, 0]
    jj = pairs[:, 1]
    dx = pts[ii, 0] - pts[jj, 0]
    dy = pts[ii, 1] - pts[jj, 1]
    dx -= L * np.round(dx / L)
    dy -= L * np.round(dy / L)
    r2 = dx * dx + dy * dy
    dij = 0.5 * (d[ii] + d[jj]) * (1.0 - EPS_NA * np.abs(d[ii] - d[jj]))
    inv_d2 = 1.0 / (dij * dij)
    u = r2 * inv_d2
    mask = u < XC2
    ii, jj, dx, dy, r2, inv_d2, u = ii[mask], jj[mask], dx[mask], dy[mask], r2[mask], inv_d2[mask], u[mask]

    inv_u = 1.0 / u
    inv_u6 = inv_u**6
    v = inv_u6 + C0 + C1 * u + C2 * u * u
    dv = -6.0 * inv_u6 * inv_u + C1 + 2.0 * C2 * u
    d2v = 42.0 * inv_u6 * inv_u**2 + 2.0 * C2
    d3v = -336.0 * inv_u6 * inv_u**3

    A = 2.0 * inv_d2 * dv             # v'(r)/r
    B = 4.0 * inv_d2 * inv_d2 * d2v   # (v''(r) - v'(r)/r) / r^2
    C = 8.0 * inv_d2**3 * d3v

    hxx = A + B * dx * dx
    hxy = B * dx * dy
    hyy = A + B * dy * dy

    # Build sparse Hessian (2N x 2N)
    rows = np.concatenate([
        2*ii, 2*ii, 2*ii+1, 2*ii+1,
        2*jj, 2*jj, 2*jj+1, 2*jj+1,
        2*ii, 2*ii, 2*ii+1, 2*ii+1,
        2*jj, 2*jj, 2*jj+1, 2*jj+1,
    ])
    cols = np.concatenate([
        2*ii, 2*ii+1, 2*ii, 2*ii+1,
        2*jj, 2*jj+1, 2*jj, 2*jj+1,
        2*jj, 2*jj+1, 2*jj, 2*jj+1,
        2*ii, 2*ii+1, 2*ii, 2*ii+1,
    ])
    vals = np.concatenate([
        hxx, hxy, hxy, hyy,
        hxx, hxy, hxy, hyy,
        -hxx, -hxy, -hxy, -hyy,
        -hxx, -hxy, -hxy, -hyy,
    ])
    H = sp.coo_matrix((vals, (rows, cols)), shape=(2*N, 2*N)).tocsc()

    # Xi = d^2 U / (dgamma dr_i) | aff
    xi_x = (A + B * dx * dx) * dy
    xi_y = (B * dx * dy) * dy
    Xi = np.zeros(2 * N)
    np.add.at(Xi, 2*ii, xi_x)
    np.add.at(Xi, 2*ii+1, xi_y)
    np.add.at(Xi, 2*jj, -xi_x)
    np.add.at(Xi, 2*jj+1, -xi_y)

    # Born shear modulus & per-particle fields
    V = L * L
    gb_pair = (4.0 * inv_d2 * inv_d2 * d2v) * (dx * dy)**2 + A * dy * dy
    GB = np.sum(gb_pair) / V

    e_p = np.zeros(N); sig_p = np.zeros(N); p_p = np.zeros(N); gb_p = np.zeros(N); z_p = np.zeros(N)
    psi6_r = np.zeros(N); psi6_i = np.zeros(N)
    asym_x = np.zeros(N); asym_y = np.zeros(N)
    ang = np.arctan2(dy, dx)
    c6, s6 = np.cos(6*ang), np.sin(6*ang)
    r = np.sqrt(r2)
    np.add.at(e_p, ii, 0.5*v); np.add.at(e_p, jj, 0.5*v)
    np.add.at(sig_p, ii, 0.5*A*dx*dy); np.add.at(sig_p, jj, 0.5*A*dx*dy)
    np.add.at(p_p, ii, -0.25*A*r2); np.add.at(p_p, jj, -0.25*A*r2)
    np.add.at(gb_p, ii, 0.5*gb_pair); np.add.at(gb_p, jj, 0.5*gb_pair)
    np.add.at(z_p, ii, 1.0); np.add.at(z_p, jj, 1.0)
    np.add.at(psi6_r, ii, c6); np.add.at(psi6_r, jj, c6)
    np.add.at(psi6_i, ii, s6); np.add.at(psi6_i, jj, s6)
    np.add.at(asym_x, ii, dx / r); np.add.at(asym_x, jj, -dx / r)
    np.add.at(asym_y, ii, dy / r); np.add.at(asym_y, jj, -dy / r)
    psi6 = np.sqrt(psi6_r**2 + psi6_i**2) / np.maximum(z_p, 1.0)
    asym = np.sqrt(asym_x**2 + asym_y**2) / np.maximum(z_p, 1.0)

    # Also compute energy gradient to verify IS quality
    g = np.zeros(2*N)
    np.add.at(g, 2*ii, A*dx); np.add.at(g, 2*ii+1, A*dy)
    np.add.at(g, 2*jj, -A*dx); np.add.at(g, 2*jj+1, -A*dy)
    fmax = np.max(np.sqrt(g[0::2]**2 + g[1::2]**2))

    pair_data = (ii, jj, dx, dy, A, B, C, inv_d2, d2v, d3v)
    fields = dict(e_p=e_p, sig_p=sig_p, p_p=p_p, gb_p=gb_p, z_p=z_p, psi6=psi6, asym=asym, fmax=fmax, GB=GB)
    return H, Xi, pair_data, fields

def solve_nonaffine_and_modes(N, H, Xi, pair_data, k_modes=12):
    # Project out two global translational zero modes by tiny ridge / shift
    # Add tiny rank-2 shift lambda_shift * (tx tx^T + ty ty^T) so H is strictly SPD without altering nontrivial modes!
    dim = 2 * N
    H_reg = H.copy()
    # Add tiny diagonal regularization 1e-10 for SuperLU stability
    H_reg = H_reg + sp.eye(dim, format='csc') * 1e-10
    # Compute G_NA using projected CG or sparse solve with zero-mean Xi (sum Xi = 0 identically by Newton 3rd law!)
    Xi_proj = Xi.copy()
    Xi_proj[0::2] -= np.mean(Xi_proj[0::2])
    Xi_proj[1::2] -= np.mean(Xi_proj[1::2])
    lu = spla.splu(H_reg)
    v_na = -lu.solve(Xi_proj)
    v_na[0::2] -= np.mean(v_na[0::2])
    v_na[1::2] -= np.mean(v_na[1::2])
    G_na_drop = float(np.dot(Xi_proj, -v_na) / N)  # V = N since rho = 1

    # Shift-invert eigsh near sigma = 1e-6 to get lowest nontrivial modes (skip 2 zero modes!)
    k_req = k_modes + 3
    evals, evecs = spla.eigsh(H, k=k_req, sigma=-1e-4, which='LM', tol=1e-9, maxiter=5000)
    idx = np.argsort(evals)
    evals, evecs = evals[idx], evecs[:, idx]
    # Filter out the 2 translational zero modes (|eval| < 1e-5)
    keep = np.where(evals > 1e-5)[0][:k_modes]
    evals = evals[keep]
    evecs = evecs[:, keep]

    ii, jj, dx, dy, A, B, C, inv_d2, d2v, d3v = pair_data
    # Precompute pair non-affine relative displacements for exact dlambda/dgamma
    vnx = v_na[2*ii] - v_na[2*jj]
    vny = v_na[2*ii+1] - v_na[2*jj+1]
    v_par = dx * vnx + dy * vny

    modes = []
    for m in range(len(evals)):
        e = evecs[:, m]
        # Normalize & remove drift
        e = e.copy()
        e[0::2] -= np.mean(e[0::2])
        e[1::2] -= np.mean(e[1::2])
        e /= np.linalg.norm(e)
        lam = float(e @ (H @ e))
        e2_i = e[0::2]**2 + e[1::2]**2
        pr = float((np.sum(e2_i)**2) / (N * np.sum(e2_i**2)))
        xi_m = float(np.dot(Xi_proj, e))

        # Exact cubic coefficient kappa3 = d^3 U / dt^3
        ex = e[2*ii] - e[2*jj]
        ey = e[2*ii+1] - e[2*jj+1]
        e_par = dx * ex + dy * ey
        e2 = ex * ex + ey * ey
        kappa3 = float(np.sum(C * e_par**3 + 3.0 * B * e_par * e2))
        # Exact barrier height for fold potential U(t) = 0.5 lam t^2 + (1/6) kappa3 t^3
        dU_b = (2.0 * lam**3) / (3.0 * kappa3**2) if abs(kappa3) > 1e-12 else 1e9
        # Fold strain from U(t,g) = 0.5 lam t^2 + (1/6) kappa3 t^3 + xi_m t g
        prod = kappa3 * xi_m
        gam_fold = (lam**2) / (2.0 * prod) if prod > 1e-12 else np.inf
        # Exact d(lam)/d(gamma) = e^T (d_aff H / dgam) e + d^3 U[e, e, v_na]
        # d_aff (dx, dy) = (dy, 0), so d_aff (r^2) = 2 dx dy
        # d_aff A = B dx dy, d_aff B = C dx dy
        # d_aff (e_par) = dy * ex
        # d_aff (A e2 + B e_par^2) = (B dx dy) e2 + (C dx dy) e_par^2 + 2 B e_par (dy * ex)
        # Non-affine part: C v_par e_par^2 + B v_par e2 + 2 B e_par (ex*vnx + ey*vny)
        ev_dot = ex * vnx + ey * vny
        dlam_aff = np.sum(B * dx * dy * e2 + C * dx * dy * e_par**2 + 2.0 * B * e_par * dy * ex)
        dlam_na  = np.sum(C * v_par * e_par**2 + B * v_par * e2 + 2.0 * B * e_par * ev_dot)
        dlam_dg = float(dlam_aff + dlam_na)
        gam_lin = -lam / dlam_dg if dlam_dg < -1e-12 else np.inf
        # Also exact fold strain using dlam_dg directly: if lam(g) ~ lam + dlam_dg * g + ...
        modes.append((lam, pr, xi_m, kappa3, dU_b, gam_fold, dlam_dg, gam_lin))

    return G_na_drop, modes

def coarse_grain_stats(L, x, y, field, ngrid=12, sigma_d=2.0):
    grid = np.zeros((ngrid, ngrid))
    cnt = np.zeros((ngrid, ngrid))
    h = L / ngrid
    ix = np.clip((np.mod(x, L) / h).astype(int), 0, ngrid - 1)
    iy = np.clip((np.mod(y, L) / h).astype(int), 0, ngrid - 1)
    np.add.at(grid, (iy, ix), field)
    np.add.at(cnt, (iy, ix), 1.0)
    # Periodic Gaussian smoothing
    sig_px = sigma_d / h
    num = gaussian_filter(grid, sigma=sig_px, mode='wrap')
    den = gaussian_filter(cnt, sigma=sig_px, mode='wrap')
    cg = num / np.maximum(den, 1e-12)
    row_m = cg.mean(axis=1)
    col_m = cg.mean(axis=0)
    strip_max = max(row_m.max(), col_m.max())
    strip_min = min(row_m.min(), col_m.min())
    return float(cg.mean()), float(cg.std()), float(cg.max()), float(cg.min()), float(strip_max), float(strip_min)

def compute_screening_kappa(L, x, y, ux, uy, grid_step=1.0):
    """Fu, Jin, Kumar, Procaccia (arXiv:2606.08540) Eqs. (1)-(3) & (13)."""
    ng = max(16, int(round(L / grid_step)))
    h = L / ng
    sig_px = 1.0 / h  # Gaussian variance = 1 particle diameter
    gx_num = np.zeros((ng, ng)); gy_num = np.zeros((ng, ng)); den = np.zeros((ng, ng))
    ix = np.clip((np.mod(x, L) / h).astype(int), 0, ng - 1)
    iy = np.clip((np.mod(y, L) / h).astype(int), 0, ng - 1)
    np.add.at(gx_num, (iy, ix), ux)
    np.add.at(gy_num, (iy, ix), uy)
    np.add.at(den, (iy, ix), 1.0)
    w = gaussian_filter(den, sigma=sig_px, mode='wrap')
    dx_f = gaussian_filter(gx_num, sigma=sig_px, mode='wrap') / np.maximum(w, 1e-12)
    dy_f = gaussian_filter(gy_num, sigma=sig_px, mode='wrap') / np.maximum(w, 1e-12)
    # Periodic central finite differences
    def d_dx(f): return (np.roll(f, -1, axis=1) - np.roll(f, 1, axis=1)) / (2*h)
    def d_dy(f): return (np.roll(f, -1, axis=0) - np.roll(f, 1, axis=0)) / (2*h)
    uxx = d_dx(dx_f); uyy = d_dy(dy_f)
    uxy = 0.5 * (d_dy(dx_f) + d_dx(dy_f))
    m = 0.5 * (uxx + uyy)
    Qxx = uxx - m; Qyy = uyy - m; Qxy = uxy
    Px = d_dx(Qxx) + d_dy(Qxy)
    Py = d_dx(Qxy) + d_dy(Qyy)
    d2 = dx_f**2 + dy_f**2
    # Global regression kappa_e^2 = -sum(d.P) / sum(d.d) and high-displacement core estimate
    kap2_all = float(-np.sum(dx_f * Px + dy_f * Py) / np.maximum(np.sum(d2), 1e-30))
    thr = 0.25 * np.max(d2)
    cm = d2 >= thr
    kap2_core = float(-np.sum(dx_f[cm] * Px[cm] + dy_f[cm] * Py[cm]) / np.maximum(np.sum(d2[cm]), 1e-30))
    # Also pointwise median on top 10% Q
    Qmag = np.sqrt(Qxx**2 + Qxy**2)
    qm = Qmag >= np.quantile(Qmag, 0.90)
    kap2_q90 = float(-np.sum(dx_f[qm] * Px[qm] + dy_f[qm] * Py[qm]) / np.maximum(np.sum(d2[qm]), 1e-30))
    return kap2_all, kap2_core, kap2_q90

def verify_derivatives(cfg_path):
    N, L, gamma, x, y, d = read_cfg_bin(cfg_path)
    H, Xi, pair_data, fields = build_pairs_and_hessian(N, L, gamma, x, y, d)
    G_na, modes = solve_nonaffine_and_modes(N, H, Xi, pair_data, k_modes=6)
    G0 = fields['GB'] - G_na
    print(f"Verify {cfg_path}: N={N} fmax={fields['fmax']:.3e} GB={fields['GB']:.6f} G0={G0:.6f}")
    print(f"  mode0: lam={modes[0][0]:.6f} pr={modes[0][1]:.4f} xi={modes[0][2]:.4f} k3={modes[0][3]:.4f} dU={modes[0][4]:.4e} dlam_dg={modes[0][6]:.4f} g_fold={modes[0][5]:.4f} g_lin={modes[0][7]:.4f}")
    # Check kappa3 and dlam/dg by finite differences of exact H on mode 0!
    evals, evecs = spla.eigsh(H, k=5, sigma=-1e-4, which='LM', tol=1e-9)
    idx = np.argsort(evals); keep = np.where(evals[idx] > 1e-5)[0][0]
    e = evecs[:, idx[keep]].copy()
    e[0::2] -= np.mean(e[0::2]); e[1::2] -= np.mean(e[1::2]); e /= np.linalg.norm(e)
    eps = 1e-5
    Hp, _, _, _ = build_pairs_and_hessian(N, L, gamma, x + eps*e[0::2], y + eps*e[1::2], d)
    Hm, _, _, _ = build_pairs_and_hessian(N, L, gamma, x - eps*e[0::2], y - eps*e[1::2], d)
    k3_fd = float((e @ (Hp @ e) - e @ (Hm @ e)) / (2*eps))
    print(f"  FD kappa3 check: analytic={modes[0][3]:.8f} fd={k3_fd:.8f} rel_err={abs(modes[0][3]-k3_fd)/max(abs(k3_fd),1e-12):.3e}")
    # Check Xi by FD in x + eps_g * y
    eps_g = 1e-6
    def grad_at_g(eg):
        pts = np.column_stack([np.mod(x + eg*y, L), np.mod(y, L)])
        # Note: use minimum image with Lees-Edwards shift eg*L!
        dx = pts[:,0][:,None] - pts[:,0][None,:]
        dy = pts[:,1][:,None] - pts[:,1][None,:]
        sy = np.floor(dy/L + 0.5); dy -= sy*L; dx -= sy*eg*L; dx -= np.floor(dx/L + 0.5)*L
        r2 = dx*dx + dy*dy
        dij = 0.5*(d[:,None]+d[None,:])*(1 - EPS_NA*np.abs(d[:,None]-d[None,:]))
        u = r2 / (dij*dij)
        m = (u < XC2) & (u > 0)
        dv = np.where(m, -6*np.where(m,u,1.0)**-7 + C1 + 2*C2*u, 0.0)
        A = 2.0 * dv / (dij*dij)
        gx = np.sum(A * dx, axis=1)
        gy = np.sum(A * dy, axis=1)
        return np.ravel(np.column_stack([gx, gy]))
    if N <= 1024:
        xi_fd = (grad_at_g(eps_g) - grad_at_g(-eps_g)) / (2*eps_g)
        print(f"  FD Xi check: max_err={np.max(np.abs(Xi - xi_fd)):.3e}")

def process_prefix(prefix):
    cfgs = sorted(glob.glob(f"{prefix}_cfg_*.bin"))
    if not cfgs:
        print(f"No configs for {prefix}")
        return
    rows = []
    for cpath in cfgs:
        base = os.path.basename(cpath)
        k = int(base.split("_cfg_")[1].split(".bin")[0])
        N, L, gamma, x, y, d = read_cfg_bin(cpath)
        H, Xi, pair_data, fields = build_pairs_and_hessian(N, L, gamma, x, y, d)
        G_na, modes = solve_nonaffine_and_modes(N, H, Xi, pair_data, k_modes=12)
        G0_h = fields['GB'] - G_na

        row = dict(sample=k, G0_hess=G0_h, GB_hess=fields['GB'], fmax_hess=fields['fmax'],
                   d_mean=float(d.mean()), d_std=float(d.std()),
                   phi_eff=float(np.sum(0.25 * np.pi * d * d) / (L * L)))
        # Soft-mode descriptors
        lams = [m[0] for m in modes]
        prs = [m[1] for m in modes]
        dUs = [m[4] for m in modes]
        gfs = [m[5] for m in modes if np.isfinite(m[5]) and m[5] > 0]
        gls = [m[7] for m in modes if np.isfinite(m[7]) and m[7] > 0]
        # Quasilocalized modes (PR < 0.25)
        qlm = [m for m in modes if m[1] < 0.25]
        row['lam_1'] = lams[0]; row['lam_2'] = lams[1]; row['lam_3'] = lams[2]
        row['pr_1'] = prs[0]; row['pr_min'] = min(prs)
        row['n_qlm'] = len(qlm)
        row['qlm_lam_min'] = min([m[0] for m in qlm]) if qlm else lams[0]
        row['qlm_dU_min'] = min([m[4] for m in qlm]) if qlm else min(dUs)
        row['dU_min'] = min(dUs)
        row['gam_fold_min'] = min(gfs) if gfs else np.nan
        row['gam_lin_min'] = min(gls) if gls else np.nan
        row['gam_fold_qlm_min'] = min([m[5] for m in qlm if np.isfinite(m[5]) and m[5] > 0], default=np.nan)
        row['xi_1'] = abs(modes[0][2]); row['k3_1'] = abs(modes[0][3])
        row['dlam_dg_1'] = modes[0][6]
        row['dlam_dg_min'] = min(m[6] for m in modes)
        # Localized energy/stress/modulus/structural fields
        row['z_mean'] = float(fields['z_p'].mean())
        row['z_std'] = float(fields['z_p'].std())
        row['psi6_mean'] = float(fields['psi6'].mean())
        row['psi6_std'] = float(fields['psi6'].std())
        row['asym_mean'] = float(fields['asym'].mean())
        row['asym_std'] = float(fields['asym'].std())
        for name, arr in [('e', fields['e_p']), ('sig', fields['sig_p']), ('p', fields['p_p']),
                          ('gb', fields['gb_p']), ('psi6', fields['psi6']), ('z', fields['z_p'])]:
            _, sd, mx, mn, smx, smn = coarse_grain_stats(L, x, y, arr, ngrid=max(8, int(round(L/3.0))), sigma_d=2.0)
            row[f'cg_{name}_std'] = sd
            row[f'cg_{name}_max'] = mx
            row[f'cg_{name}_min'] = mn
            row[f'cg_{name}_strip_max'] = smx
            row[f'cg_{name}_strip_min'] = smn
        # Screening parameters at catastrophic drop and first microplastic event
        dpath = f"{prefix}_drop_{k:04d}.bin"
        if os.path.exists(dpath):
            _, gd, ds, xd, yd, uxd, uyd = read_disp_bin(dpath)
            k_all, k_core, k_q90 = compute_screening_kappa(L, xd, yd, uxd, uyd)
            row['kap2_drop_all'] = k_all; row['kap2_drop_core'] = k_core; row['kap2_drop_q90'] = k_q90
        fpath = f"{prefix}_first_{k:04d}.bin"
        if os.path.exists(fpath):
            _, gf, dsf, xf, yf, uxf, uyf = read_disp_bin(fpath)
            k_all, k_core, k_q90 = compute_screening_kappa(L, xf, yf, uxf, uyf)
            row['kap2_first_all'] = k_all; row['kap2_first_core'] = k_core; row['kap2_first_q90'] = k_q90
        rows.append(row)
        if (k + 1) % 20 == 0 or k == 0 or k == len(cfgs) - 1:
            print(f"  modes [{k+1}/{len(cfgs)}] G0={G0_h:.3f} lam1={lams[0]:.4f} pr1={prs[0]:.3f} gfold={row['gam_fold_min']:.4f} kap2_d={row.get('kap2_drop_core', np.nan):.3f}", flush=True)
    out = f"{prefix}_modes.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"Wrote {out} ({len(rows)} rows)")

if __name__ == '__main__':
    if sys.argv[1] == 'verify':
        verify_derivatives(sys.argv[2])
    else:
        process_prefix(sys.argv[1])
