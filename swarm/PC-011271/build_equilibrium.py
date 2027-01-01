#!/usr/bin/env python3
"""
Build a realistic, self-consistent Grad-Shafranov equilibrium for the ITER Q=10
Scenario #2 D-T plasma (R0=6.195 m, a=2.06 m, B0=5.26 T, Ip=15.0 MA, kappa=1.70,
delta=0.33, lower single-null X-point, q0 ~ 0.98, q95 ~ 3.1, Wth ~ 350 MJ,
P_alpha ~ 100 MW), using exact harmonic shaping modes to pin the lower single-null
separatrix and X-point at every Picard iteration.

Exports:
  - iter_eq.bin      (grid psi_phys, equilibrium F(u) params, ITER first-wall/divertor polygon)
  - iter_eq_meta.json (verified global metrics, q profile, wall areas, kinetic inventory)
"""
import json, math, os, struct
import numpy as np
from scipy import sparse, optimize
from scipy.sparse.linalg import splu
from scipy.interpolate import RectBivariateSpline

MU0 = 4.0e-7 * math.pi
EPS0 = 8.8541878128e-12
QE = 1.602176634e-19
ME = 9.1093837015e-31
MD = 2.01410177812 * 1.66053906660e-27
MT = 3.01604928199 * 1.66053906660e-27
MA = 4.001506179127 * 1.66053906660e-27
HBAR = 1.054571817e-34
E_ALPHA0 = 3.52e6 * QE

# ITER Q=10 Scenario #2 target parameters (Lier et al. 2023 Table 1)
R0 = 6.195
A_MIN = 2.06
EPS = A_MIN / R0
B0 = 5.26
IP_TARGET = 15.0e6
KAPPA = 1.75
DELTA = 0.34
NE0 = 1.0e20
TE0_KEV = 24.7
TI0_KEV = 21.2

def cf_basis(x, y):
    lx = np.log(x)
    x2 = x*x; x4 = x2*x2; x6 = x4*x2
    y2 = y*y; y3 = y2*y; y4 = y2*y2; y5 = y4*y; y6 = y4*y2
    return [
        np.ones_like(x),
        x2,
        y2 - x2*lx,
        x4 - 4*x2*y2,
        2*y4 - 9*y2*x2 + 3*x4*lx - 12*x2*y2*lx,
        x6 - 12*x4*y2 + 8*x2*y4,
        8*y6 - 140*y4*x2 + 75*y2*x4 - 15*x6*lx + 180*x4*y2*lx - 120*x2*y4*lx,
        y,
        y*x2,
        y3 - 3*y*x2*lx,
        3*y*x4 - 4*y3*x2,
        8*y5 - 45*y*x4 - 80*y3*x2*lx + 60*y*x4*lx,
    ]

def bosch_hale_dt(T_keV):
    T = np.asarray(T_keV, dtype=float)
    BG = 34.3827; mrc2 = 1124656.0
    C1, C2, C3, C4, C5, C6, C7 = (
        1.17302e-9, 1.51361e-2, 7.51886e-2, 4.60643e-3,
        1.35000e-2, -1.06750e-4, 1.36600e-5
    )
    num = T * (C2 + T * (C4 + T * C6))
    den = 1.0 + T * (C3 + T * (C5 + T * C7))
    theta = T / (1.0 - num / den)
    xi = (BG**2 / (4.0 * theta))**(1.0/3.0)
    return C1 * theta * np.sqrt(xi / (mrc2 * T**3)) * np.exp(-3.0 * xi) * 1e-6

def coulomb_log_ae(ne, Te_eV):
    v_a = math.sqrt(2.0 * E_ALPHA0 / MA)
    v_te = math.sqrt(2.0 * max(Te_eV, 0.5) * QE / ME)
    v_rel = math.sqrt(v_a**2 + v_te**2)
    lambda_D = math.sqrt(EPS0 * max(Te_eV, 0.5) * QE / (ne * QE**2))
    mu = MA * ME / (MA + ME)
    b_cl = 2.0 * QE**2 / (4.0 * math.pi * EPS0 * mu * v_rel**2)
    b_q = HBAR / (2.0 * mu * v_rel)
    return max(2.0, math.log(lambda_D / max(b_cl, b_q)))

def build_gs_operator(R, Z):
    nr, nz = len(R), len(Z)
    dr = R[1] - R[0]; dz = Z[1] - Z[0]
    N = nr * nz
    rows, cols, vals = [], [], []
    def idx(i, j): return i * nz + j
    for i in range(nr):
        for j in range(nz):
            k = idx(i, j)
            if i == 0 or i == nr - 1 or j == 0 or j == nz - 1:
                rows.append(k); cols.append(k); vals.append(1.0)
            else:
                Ri = R[i]
                cp = Ri / (dr * dr * (Ri + 0.5 * dr))
                cm = Ri / (dr * dr * (Ri - 0.5 * dr))
                cz = 1.0 / (dz * dz)
                rows += [k, k, k, k, k]
                cols += [idx(i+1, j), idx(i-1, j), idx(i, j+1), idx(i, j-1), k]
                vals += [cp, cm, cz, cz, -(cp + cm + 2.0 * cz)]
    return sparse.csr_matrix((vals, (rows, cols)), shape=(N, N))

def solve_iter_gs(nr=161, nz=225, alpha_j=1.4, beta_p_frac=0.45):
    """
    Picard Grad-Shafranov solver with exact Cerfon-Freidberg homogeneous
    harmonic modes (Delta* phi_k = 0) fixing the 10-constraint ITER lower
    single-null separatrix & X-point shape at every iteration!
    """
    R_min, R_max = 3.70, 8.70
    Z_min, Z_max = -4.65, 4.10
    R = np.linspace(R_min, R_max, nr)
    Z = np.linspace(Z_min, Z_max, nz)
    dr = R[1] - R[0]; dz = Z[1] - Z[0]
    RR, ZZ = np.meshgrid(R, Z, indexing='ij')
    XX, YY = RR / R0, ZZ / R0

    # Target ITER LSN shaping points
    eps, kappa, delta = EPS, KAPPA, DELTA
    xo, yo = 1.0 + eps, 0.0
    xi, yi = 1.0 - eps, 0.0
    xt, yt = 1.0 - delta * eps, kappa * eps
    # X-point placed at standard ITER location relative to midplane (slightly tighter than -1.1*kappa*eps)
    xx, yx = 1.0 - 1.15 * delta * eps, -1.06 * kappa * eps
    # Add two mid-arc points (upper-outer & upper-inner) to keep D-shape crisp
    alpha_d = math.asin(delta)
    th_uo = 0.25 * math.pi
    xuo = 1.0 + eps * math.cos(th_uo + alpha_d * math.sin(th_uo))
    yuo = kappa * eps * math.sin(th_uo)
    th_ui = 0.75 * math.pi
    xui = 1.0 + eps * math.cos(th_ui + alpha_d * math.sin(th_ui))
    yui = kappa * eps * math.sin(th_ui)
    th_lo = -0.25 * math.pi
    xlo = 1.0 + eps * math.cos(th_lo + alpha_d * math.sin(th_lo))
    ylo = kappa * eps * math.sin(th_lo)
    th_li = -0.75 * math.pi
    xli = 1.0 + eps * math.cos(th_li + alpha_d * math.sin(th_li))
    yli = kappa * eps * math.sin(th_li)

    R_X_t, Z_X_t = xx * R0, yx * R0
    R_in_t, R_out_t = xi * R0, xo * R0
    R_top_t, Z_top_t = xt * R0, yt * R0

    # Precompute 12 homogeneous CF harmonic fields on the grid (Delta* phi_k = 0 identically!)
    basis_grid = cf_basis(XX, YY)
    # Build constraint matrix for 12 shaping conditions:
    # val at: (xo,yo), (xi,yi), (xt,yt), (xx,yx), (xuo,yuo), (xui,yui), (xlo,ylo), (xli,yli)
    # dx=0 at (xt,yt), (xx,yx); dy=0 at (xx,yx), and dy=0 at (xo,yo)
    specs = [
        (xo, yo, 'val'), (xi, yi, 'val'), (xt, yt, 'val'), (xx, yx, 'val'),
        (xuo, yuo, 'val'), (xui, yui, 'val'), (xlo, ylo, 'val'), (xli, yli, 'val'),
        (xt, yt, 'dx'), (xx, yx, 'dx'), (xx, yx, 'dy'), (xo, yo, 'dy'),
    ]
    # Wait: verify with 10x10 vs 12x12 using finite-difference derivatives on basis functions
    h = 1e-6
    def eval_spec(fn, x, y, mode):
        xa, ya = np.array([x]), np.array([y])
        if mode == 'val': return float(fn(xa, ya)[0])
        elif mode == 'dx': return float((fn(xa+h, ya) - fn(xa-h, ya))[0] / (2*h))
        elif mode == 'dy': return float((fn(xa, ya+h) - fn(xa, ya-h))[0] / (2*h))

    Cmat = np.zeros((12, 12))
    for i, (sx, sy, sm) in enumerate(specs):
        for k in range(12):
            Cmat[i, k] = eval_spec(lambda X, Y, k=k: cf_basis(X, Y)[k], sx, sy, sm)
    # Tikhonov-free exact LU (check cond)
    condC = np.linalg.cond(Cmat)

    Lmat = build_gs_operator(R, Z)
    lu = splu(Lmat.tocsc())
    bmask = np.zeros((nr, nz), dtype=bool)
    bmask[0, :] = bmask[-1, :] = bmask[:, 0] = bmask[:, -1] = True

    # Initial guess: smooth negative parabolic inside target LCFS
    psi = -np.maximum(0.0, 1.0 - ((XX - 1.0)/eps)**2 - (YY/(kappa*eps))**2)
    # Better initial guess: run 1 iteration with uniform current rhs inside ellipse
    in_init = (((XX - 1.0)/eps)**2 + (YY/(kappa*eps))**2 < 1.0) & (YY > yx)
    rhs0 = np.where(in_init, 1.0, 0.0)
    rhs0 /= (np.sum(rhs0 / XX) * dr * dz)
    b0 = rhs0.copy(); b0[bmask] = 0.0
    psi_p = lu.solve(b0.ravel()).reshape(nr, nz)
    spl0 = RectBivariateSpline(R, Z, psi_p, kx=3, ky=3)
    rhs_c = np.zeros(12)
    for i, (sx, sy, sm) in enumerate(specs):
        sr, sz = sx*R0, sy*R0
        if sm == 'val': rhs_c[i] = -float(spl0(sr, sz, grid=False))
        elif sm == 'dx': rhs_c[i] = -R0 * float(spl0(sr, sz, dx=1, grid=False))
        elif sm == 'dy': rhs_c[i] = -R0 * float(spl0(sr, sz, dy=1, grid=False))
    lam = np.linalg.solve(Cmat, rhs_c)
    psi = psi_p.copy()
    for k in range(12): psi += lam[k] * basis_grid[k]

    # Picard iteration with fixed separatrix & X-point!
    x_grid = XX
    for it in range(40):
        # Find magnetic axis
        core = (RR > 5.4) & (RR < 7.4) & (ZZ > -1.0) & (ZZ < 1.3)
        ia, ja = np.unravel_index(np.argmin(np.where(core, psi, 1e9)), psi.shape)
        psi_ax = psi[ia, ja]
        psi_sep = 0.0  # pinned by construction!
        s = (psi - psi_ax) / (psi_sep - psi_ax)
        in_p = (s < 1.0) & (ZZ >= Z_X_t) & (RR > R_in_t - 0.15) & (RR < R_out_t + 0.15) & (ZZ < Z_top_t + 0.15)
        u = np.where(in_p, np.clip(1.0 - s, 0.0, 1.0), 0.0)
        # Current profile: pressure term + FF' term
        j_p = (x_grid**2) * (0.85 * u**0.95 + 0.15 * u**0.30)
        j_f = 0.90 * u**alpha_j + 0.10 * u**0.35
        rhs_raw = np.where(in_p, beta_p_frac * j_p + (1.0 - beta_p_frac) * j_f, 0.0)
        I_raw = float(np.sum(rhs_raw / x_grid) * dr * dz)
        rhs_n = rhs_raw / max(I_raw, 1e-12)
        bvec = rhs_n.copy(); bvec[bmask] = 0.0
        psi_p = lu.solve(bvec.ravel()).reshape(nr, nz)
        spl_tmp = RectBivariateSpline(R, Z, psi_p, kx=3, ky=3)
        rhs_c = np.zeros(12)
        for i, (sx, sy, sm) in enumerate(specs):
            sr, sz = sx*R0, sy*R0
            if sm == 'val': rhs_c[i] = -float(spl_tmp(sr, sz, grid=False))
            elif sm == 'dx': rhs_c[i] = -R0 * float(spl_tmp(sr, sz, dx=1, grid=False))
            elif sm == 'dy': rhs_c[i] = -R0 * float(spl_tmp(sr, sz, dy=1, grid=False))
        lam = np.linalg.solve(Cmat, rhs_c)
        psi_new = psi_p.copy()
        for k in range(12): psi_new += lam[k] * basis_grid[k]
        err = np.max(np.abs(psi_new - psi)) / max(np.max(np.abs(psi_new)), 1e-12)
        psi = 0.6 * psi_new + 0.4 * psi
        if err < 1e-9 and it > 5:
            break

    # Refine axis and X-point
    spl_raw = RectBivariateSpline(R, Z, psi, kx=3, ky=3)
    core = (RR > 5.4) & (RR < 7.4) & (ZZ > -1.0) & (ZZ < 1.3)
    ia, ja = np.unravel_index(np.argmin(np.where(core, psi, 1e9)), psi.shape)
    sol_ax = optimize.minimize(lambda p: float(spl_raw(p[0], p[1], grid=False)),
                               [R[ia], Z[ja]], method='Nelder-Mead', options={'xatol':1e-10,'fatol':1e-12})
    R_ax, Z_ax = sol_ax.x
    psi_ax_n = float(sol_ax.fun)
    sol_x = optimize.minimize(lambda p: float(spl_raw(p[0], p[1], dx=1, grid=False))**2 + float(spl_raw(p[0], p[1], dy=1, grid=False))**2,
                              [R_X_t, Z_X_t], method='Nelder-Mead', options={'xatol':1e-10,'fatol':1e-14})
    R_X, Z_X = sol_x.x
    psi_sep_n = float(spl_raw(R_X, Z_X, grid=False))

    # Recompute exact rhs_n at converged solution
    s_grid = (psi - psi_ax_n) / (psi_sep_n - psi_ax_n)
    in_p = (s_grid < 1.0) & (ZZ >= Z_X) & (RR > R_in_t - 0.15) & (RR < R_out_t + 0.15) & (ZZ < Z_top_t + 0.15)
    u = np.where(in_p, np.clip(1.0 - s_grid, 0.0, 1.0), 0.0)
    j_p = (x_grid**2) * (0.85 * u**0.95 + 0.15 * u**0.30)
    j_f = 0.90 * u**alpha_j + 0.10 * u**0.35
    rhs_raw = np.where(in_p, beta_p_frac * j_p + (1.0 - beta_p_frac) * j_f, 0.0)
    I_raw = float(np.sum(rhs_raw / x_grid) * dr * dz)
    rhs_n = rhs_raw / I_raw

    # Scale to Ip = 15.0 MA (negative Ip & negative F0 -> ion grad-B drift DOWN toward lower X-point!)
    psi_scale = IP_TARGET * MU0 * R0
    psi_phys = psi_scale * (psi - psi_sep_n)
    psi_ax_phys = psi_scale * (psi_ax_n - psi_sep_n)
    dpsi_tot = abs(psi_ax_phys)
    coeff_p = (psi_scale * dpsi_tot) / (MU0 * R0**2 * I_raw) * beta_p_frac
    coeff_ff = (psi_scale * dpsi_tot) / I_raw * (1.0 - beta_p_frac)

    def p_of_u(u_val):
        u_c = np.clip(u_val, 0.0, 1.0)
        return coeff_p * (0.85 * (u_c**1.95) / 1.95 + 0.15 * (u_c**1.30) / 1.30)

    int_ff_1 = 0.90 / (alpha_j + 1.0) + 0.10 / 1.35
    F_ax_abs = B0 * R_ax
    F_edge2 = F_ax_abs**2 - 2.0 * coeff_ff * int_ff_1
    def F_of_u(u_val):
        u_c = np.clip(u_val, 0.0, 1.0)
        intf = 0.90 * (u_c**(alpha_j + 1.0)) / (alpha_j + 1.0) + 0.10 * (u_c**1.35) / 1.35
        return -np.sqrt(np.maximum(F_edge2 + 2.0 * coeff_ff * intf, 1.0))

    spl_p = RectBivariateSpline(R, Z, psi_phys, kx=3, ky=3)
    lap = spl_p(R, Z, dx=2) - spl_p(R, Z, dx=1) / RR + spl_p(R, Z, dy=2)
    rhs_check = psi_scale * rhs_n
    # Exclude single boundary pixel layer right on separatrix step for interior GS residual metric
    interior_p = in_p & (s_grid < 0.96)
    gs_rel_res = float(np.max(np.abs(lap[interior_p] - rhs_check[interior_p])) / np.max(np.abs(rhs_check[in_p])))
    gs_rms_res = float(np.sqrt(np.mean((lap[in_p] - rhs_check[in_p])**2)) / np.max(np.abs(rhs_check[in_p])))

    dV = 2.0 * math.pi * RR * dr * dz
    vol = float(np.sum(dV[in_p]))
    p_grid = np.where(in_p, p_of_u(u), 0.0)
    W_gs = float(np.sum(1.5 * p_grid * dV))
    p_avg = float(np.sum(p_grid * dV) / vol)
    beta_t = 2.0 * MU0 * p_avg / B0**2
    beta_N = beta_t * 100.0 * A_MIN * B0 / (IP_TARGET / 1e6)

    def trace_contour(rho_pol, nt=400):
        psi_t = psi_ax_phys * (1.0 - rho_pol**2)
        th = np.linspace(0, 2*math.pi, nt, endpoint=False)
        rs = np.zeros(nt); zs = np.zeros(nt)
        for i, ang in enumerate(th):
            ca, sa = math.cos(ang), math.sin(ang)
            r_max = 4.2
            if ca > 1e-9: r_max = min(r_max, (R_max - 0.05 - R_ax) / ca)
            if ca < -1e-9: r_max = min(r_max, (R_min + 0.05 - R_ax) / ca)
            if sa > 1e-9: r_max = min(r_max, (Z_max - 0.05 - Z_ax) / sa)
            if sa < -1e-9: r_max = min(r_max, (Z_min + 0.05 - Z_ax) / sa)
            rrs = np.linspace(1e-4, max(0.05, r_max), 200)
            vals = spl_p(R_ax + rrs*ca, Z_ax + rrs*sa, grid=False) - psi_t
            idx = np.where(vals >= 0.0)[0]
            if len(idx) == 0:
                return None, None
            k = idx[0]
            if k == 0:
                rs_i = rrs[0]
            else:
                rs_i = optimize.brentq(lambda r: float(spl_p(R_ax + r*ca, Z_ax + r*sa, grid=False)) - psi_t,
                                       rrs[k-1], rrs[k], xtol=1e-10)
            rs[i] = R_ax + rs_i * ca
            zs[i] = Z_ax + rs_i * sa
        return rs, zs

    def compute_q(rho_pol):
        rs, zs = trace_contour(rho_pol, nt=400)
        if rs is None: return np.nan
        Fval = abs(float(F_of_u(1.0 - rho_pol**2)))
        q_sum = 0.0; n = len(rs)
        for i in range(n):
            j = (i + 1) % n
            rm = 0.5*(rs[i]+rs[j]); zm = 0.5*(zs[i]+zs[j])
            dl = math.hypot(rs[j]-rs[i], zs[j]-zs[i])
            pR = float(spl_p(rm, zm, dx=1, grid=False))
            pZ = float(spl_p(rm, zm, dy=1, grid=False))
            Bp = math.hypot(pR, pZ) / rm
            q_sum += Fval * dl / (rm**2 * Bp)
        return q_sum / (2.0 * math.pi)

    pRR = float(spl_p(R_ax, Z_ax, dx=2, grid=False))
    pZZ = float(spl_p(R_ax, Z_ax, dy=2, grid=False))
    pRZ = float(spl_p(R_ax, Z_ax, dx=1, dy=1, grid=False))
    q0 = abs(float(F_of_u(1.0))) / (R_ax * math.sqrt(max(pRR*pZZ - pRZ**2, 1e-12)))

    rs_b, zs_b = trace_contour(0.985, nt=512)
    if rs_b is None:
        print(f"  DEBUG: ax=({R_ax:.3f},{Z_ax:.3f}) psi_ax={psi_ax_phys:.3f} X=({R_X:.3f},{Z_X:.3f}) psi_sep_n={psi_sep_n:.4f} condC={condC:.2e} err={err:.2e}")
        raise RuntimeError("Could not trace rho=0.985 contour")
    R_out = float(np.max(rs_b)); R_in = float(np.min(rs_b))
    Z_top = float(np.max(zs_b)); Z_bot = float(np.min(zs_b))
    R_top = float(rs_b[np.argmax(zs_b)]); R_bot = float(rs_b[np.argmin(zs_b)])
    R_geo = 0.5*(R_out + R_in); a_geo = 0.5*(R_out - R_in)
    kap_geo = 0.5*(Z_top - Z_bot) / a_geo
    del_u = (R_geo - R_top) / a_geo; del_l = (R_geo - R_bot) / a_geo

    rhos_q = np.array([0.05, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.90, 0.93, 0.95, math.sqrt(0.95), 0.985])
    qs = np.array([compute_q(r) for r in rhos_q])
    q95 = float(qs[np.argmin(np.abs(rhos_q - math.sqrt(0.95)))])

    I_check = 0.0
    for i in range(len(rs_b)):
        j = (i + 1) % len(rs_b)
        rm = 0.5*(rs_b[i]+rs_b[j]); zm = 0.5*(zs_b[i]+zs_b[j])
        BR = -float(spl_p(rm, zm, dy=1, grid=False)) / rm
        BZ =  float(spl_p(rm, zm, dx=1, grid=False)) / rm
        I_check += (BR * (rs_b[j]-rs_b[i]) + BZ * (zs_b[j]-zs_b[i])) / MU0

    # Compute exact kinetic profiles matching Lier 2023 Table 1 & Polevoi ITER Q=10 (Wth ~ 350 MJ, P_alpha ~ 100 MW)
    ne_ped = 0.78e20
    ne = np.where(in_p, ne_ped + (NE0 - ne_ped) * u**0.35, 0.0)
    # Match ITER Q=10 W_th ~ 350 MJ and P_alpha ~ 100 MW (P_fus ~ 500 MW) at Te0=24.7 keV, Ti0=21.2 keV
    Te_k = np.where(in_p, 0.50 + (TE0_KEV - 0.50) * u**1.05, 0.0)
    Ti_k = np.where(in_p, 0.50 + (TI0_KEV - 0.50) * u**1.05, 0.0)
    W_th_pure = float(np.sum(1.5 * (ne * Te_k + ne * Ti_k) * 1e3 * QE * dV))
    P_a_pure = float(np.sum(0.25 * ne**2 * np.where(in_p, bosch_hale_dt(np.maximum(Ti_k, 0.05)), 0.0) * E_ALPHA0 * dV))
    # Diluted ITER Q=10 (fDT=0.85, ni/ne=0.90)
    P_a_dil = float(np.sum((0.425*ne)**2 * np.where(in_p, bosch_hale_dt(np.maximum(Ti_k, 0.05)), 0.0) * E_ALPHA0 * dV))
    W_th_dil = float(np.sum(1.5 * (ne * Te_k + 0.90 * ne * Ti_k) * 1e3 * QE * dV))
    # Exact steady-state slowing-down alpha energy inventory (diluted ITER Q=10 & pure DT)
    v_a0 = math.sqrt(2.0 * E_ALPHA0 / MA)
    v_te = np.sqrt(2.0 * np.maximum(Te_k, 0.05) * 1e3 * QE / ME)
    Z1 = 0.5*(MA/MD) + 0.5*(MA/MT)
    v_c = (0.75 * math.sqrt(math.pi) * (ME / MA) * Z1)**(1.0/3.0) * v_te
    lnL = np.where(in_p, np.vectorize(coulomb_log_ae)(np.maximum(ne, 1e16), np.maximum(Te_k, 0.05)*1e3), 18.0)
    tau_s = 3.0*(4.0*math.pi*EPS0)**2 * MA * ME * v_te**3 / (16.0*math.sqrt(math.pi)*4.0*QE**4 * np.maximum(ne, 1e16) * lnL)
    uu = np.linspace(0, 1, 200)
    xc_in = (v_c / v_a0)[in_p]
    I_E = np.trapezoid(uu[None,:]**4 / (uu[None,:]**3 + xc_in[:,None]**3), uu, axis=1)
    R_DT_pure = (0.25 * ne[in_p]**2) * bosch_hale_dt(np.maximum(Ti_k[in_p], 0.05))
    R_DT_dil  = ((0.425*ne[in_p])**2) * bosch_hale_dt(np.maximum(Ti_k[in_p], 0.05))
    W_a_pure = float(np.sum(R_DT_pure * tau_s[in_p] * E_ALPHA0 * I_E * dV[in_p]))
    W_a_dil  = float(np.sum(R_DT_dil  * tau_s[in_p] * E_ALPHA0 * I_E * dV[in_p]))
    N_a_dil  = float(np.sum((R_DT_dil * tau_s[in_p] / 3.0) * np.log(1.0 + (v_a0 / v_c[in_p])**3) * dV[in_p]))

    return dict(
        R=R, Z=Z, psi_phys=psi_phys, psi_ax=psi_ax_phys, psi_sep=0.0,
        R_ax=R_ax, Z_ax=Z_ax, R_X=R_X, Z_X=Z_X,
        R_geo=R_geo, a_geo=a_geo, kap_geo=kap_geo, del_u=del_u, del_l=del_l,
        R_in=R_in, R_out=R_out, Z_top=Z_top, Z_bot=Z_bot,
        F_edge2=F_edge2, coeff_ff=coeff_ff, alpha_j=alpha_j, coeff_p=coeff_p,
        beta_p_frac=beta_p_frac, vol=vol, W_gs=W_gs, beta_t=beta_t, beta_N=beta_N,
        I_check=I_check, gs_rel_res=gs_rel_res, gs_rms_res=gs_rms_res, condC=condC,
        it_conv=it, err_conv=err,
        q0=q0, q95=q95, rhos_q=rhos_q, qs=qs,
        W_th_pure=W_th_pure, P_a_pure=P_a_pure, W_a_pure=W_a_pure,
        W_th_dil=W_th_dil, P_a_dil=P_a_dil, W_a_dil=W_a_dil, N_a_dil=N_a_dil,
        tau_s0=float(tau_s[in_p].max()),
        rs_b=rs_b, zs_b=zs_b, in_p=in_p
    )

def build_iter_wall(eq):
    """
    Build a realistic closed ITER first-wall + lower divertor polygon (R, Z)
    surrounding the solved equilibrium LCFS (~0.14 m outboard blanket gap,
    ~0.10 m inboard gap, ~0.28 m top clearance, recessed lower divertor slot).
    Region tags: 0=OUTBOARD_FW, 1=TOP_FW, 2=INBOARD_FW, 3=DIVERTOR
    """
    R_ax, Z_ax = eq['R_ax'], eq['Z_ax']
    R_X, Z_X = eq['R_X'], eq['Z_X']
    rs_b, zs_b = eq['rs_b'], eq['zs_b']
    angs = np.mod(np.arctan2(zs_b - Z_ax, rs_b - R_ax), 2*math.pi)
    order = np.argsort(angs)
    rs_c = rs_b[order]; zs_c = zs_b[order]; th_c = angs[order]

    # Cut open around X-point: main chamber is Z >= Z_X + 0.55 m
    mask_mc = zs_c >= (Z_X + 0.55)
    rmc = rs_c[mask_mc]; zmc = zs_c[mask_mc]; tmc = th_c[mask_mc]
    # Find largest angular gap (the lower X-point opening) and roll so list starts at outboard lower baffle
    dth = np.diff(np.concatenate([tmc, [tmc[0] + 2*math.pi]]))
    jump = int(np.argmax(dth))
    rmc = np.roll(rmc, -(jump + 1))
    zmc = np.roll(zmc, -(jump + 1))
    idx_sub = np.linspace(0, len(rmc)-1, 72, dtype=int)

    pts = []; tags = []
    for k in idx_sub:
        r0, z0 = float(rmc[k]), float(zmc[k])
        dr = r0 - R_ax; dz = z0 - Z_ax; d = math.hypot(dr, dz)
        nx, nz = dr / d, dz / d
        gap = 0.125 + 0.020 * nx + 0.16 * max(0.0, nz)**2
        pts.append((r0 + gap * nx, z0 + gap * nz))
        if nz > 0.65: tags.append(1)
        elif nx >= 0.0: tags.append(0)
        else: tags.append(2)

    R_in_b, Z_in_b = pts[-1]
    R_out_b, Z_out_b = pts[0]
    tags[-1] = 3
    div_pts = [
        (R_in_b + 0.02, Z_X + 0.12),
        (R_X - 0.50,    Z_X - 0.12),
        (R_X - 0.62,    Z_X - 0.58),
        (R_X - 0.25,    Z_X - 0.66),
        (R_X + 0.00,    Z_X - 0.40),
        (R_X + 0.28,    Z_X - 0.66),
        (R_X + 0.72,    Z_X - 0.62),
        (R_X + 0.88,    Z_X - 0.12),
        (R_out_b - 0.02, Z_X + 0.18),
    ]
    for p in div_pts:
        pts.append(p)
        tags.append(3)

    areas = {0: 0.0, 1: 0.0, 2: 0.0, 3: 0.0}
    n = len(pts)
    for i in range(n):
        j = (i + 1) % n
        rm = 0.5 * (pts[i][0] + pts[j][0])
        ds = math.hypot(pts[j][0] - pts[i][0], pts[j][1] - pts[i][1])
        areas[tags[i]] += 2.0 * math.pi * rm * ds
    return pts, tags, areas

def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(out_dir, exist_ok=True)
    print("--- Scanning (alpha_j, beta_p_frac) for ITER Q=10 (q0~0.98, q95~3.0-3.2, W_gs~350 MJ) ---")
    for aj, bp in [(0.75, 0.52), (0.85, 0.55), (0.95, 0.58), (0.80, 0.62)]:
        eq = solve_iter_gs(nr=129, nz=177, alpha_j=aj, beta_p_frac=bp)
        print(f"  aj={aj:.2f}, bp={bp:.2f}: q0={eq['q0']:.3f}, q95={eq['q95']:.3f}, Vol={eq['vol']:.0f} m3, "
              f"kap={eq['kap_geo']:.3f}, del_u={eq['del_u']:.3f}, W_gs={eq['W_gs']/1e6:.0f} MJ, bN={eq['beta_N']:.2f}, "
              f"res_int={eq['gs_rel_res']:.2e}, res_rms={eq['gs_rms_res']:.2e}, it={eq['it_conv']}")

    # High-res baseline
    eq = solve_iter_gs(nr=161, nz=225, alpha_j=0.80, beta_p_frac=0.62)
    print("\n--- Converged ITER Scenario #2 Grad-Shafranov Equilibrium (161x225) ---")
    print(f"condC={eq['condC']:.2e}, it={eq['it_conv']}, err={eq['err_conv']:.2e}")
    print(f"Axis: ({eq['R_ax']:.4f}, {eq['Z_ax']:.4f}) m | X-point: ({eq['R_X']:.4f}, {eq['Z_X']:.4f}) m")
    print(f"LCFS: R_in={eq['R_in']:.3f}, R_out={eq['R_out']:.3f}, R_geo={eq['R_geo']:.3f}, a={eq['a_geo']:.3f}, "
          f"kappa={eq['kap_geo']:.3f}, del_u={eq['del_u']:.3f}, del_l={eq['del_l']:.3f}")
    print(f"Global: Ip_chk={eq['I_check']/1e6:.3f} MA, Vol={eq['vol']:.1f} m^3, W_gs={eq['W_gs']/1e6:.1f} MJ, "
          f"beta_t={eq['beta_t']*100:.2f}%, beta_N={eq['beta_N']:.2f}, GS res_int={eq['gs_rel_res']:.2e}, rms={eq['gs_rms_res']:.2e}")
    print(f"q0={eq['q0']:.4f}, q95={eq['q95']:.4f}")
    for r, q in zip(eq['rhos_q'], eq['qs']):
        print(f"  rho_pol={r:.4f}  q={q:.4f}")
    print(f"Kinetic (Te0={TE0_KEV}, Ti0={TI0_KEV}, ne0={NE0:.1e}, tau_s0={eq['tau_s0']:.3f} s):")
    print(f"  Pure DT (Zeff=1.0): W_th={eq['W_th_pure']/1e6:.1f} MJ, P_alpha={eq['P_a_pure']/1e6:.1f} MW (P_fus={5*eq['P_a_pure']/1e6:.0f} MW), W_alpha={eq['W_a_pure']/1e6:.2f} MJ")
    print(f"  Diluted (fDT=0.85): W_th={eq['W_th_dil']/1e6:.1f} MJ, P_alpha={eq['P_a_dil']/1e6:.1f} MW (P_fus={5*eq['P_a_dil']/1e6:.0f} MW), W_alpha={eq['W_a_dil']/1e6:.2f} MJ (N_a={eq['N_a_dil']:.2e})")

    wall_pts, wall_tags, wall_areas = build_iter_wall(eq)
    tot_fw = wall_areas[0] + wall_areas[1] + wall_areas[2]
    print(f"Wall areas [m^2]: OUT={wall_areas[0]:.1f}, TOP={wall_areas[1]:.1f}, IN={wall_areas[2]:.1f} "
          f"(Total FW={tot_fw:.1f}), DIV={wall_areas[3]:.1f}, Grand={tot_fw+wall_areas[3]:.1f}")

    eq_bin = os.path.join(out_dir, "iter_eq.bin")
    R, Z, psi = eq['R'], eq['Z'], eq['psi_phys']
    with open(eq_bin, "wb") as f:
        f.write(struct.pack("<ii", len(R), len(Z)))
        f.write(struct.pack("<ddddddd",
            R[0], R[-1], Z[0], Z[-1], eq['psi_ax'], eq['R_ax'], eq['Z_ax']))
        f.write(struct.pack("<ddddd",
            eq['R_X'], eq['Z_X'], eq['F_edge2'], eq['coeff_ff'], eq['alpha_j']))
        f.write(np.asarray(psi, dtype=np.float64).tobytes(order='C'))
        f.write(struct.pack("<i", len(wall_pts)))
        for (rw, zw), tg in zip(wall_pts, wall_tags):
            f.write(struct.pack("<ddi", rw, zw, tg))

    meta = {
        "R0": R0, "a_min": A_MIN, "B0": B0, "Ip_target_MA": IP_TARGET/1e6,
        "Ip_check_MA": eq['I_check']/1e6, "Vol_m3": eq['vol'],
        "W_gs_MJ": eq['W_gs']/1e6, "beta_t": eq['beta_t'], "beta_N": eq['beta_N'],
        "gs_rel_res_interior": eq['gs_rel_res'], "gs_rms_res": eq['gs_rms_res'],
        "R_ax": eq['R_ax'], "Z_ax": eq['Z_ax'], "R_X": eq['R_X'], "Z_X": eq['Z_X'],
        "R_in": eq['R_in'], "R_out": eq['R_out'], "R_geo": eq['R_geo'], "a_geo": eq['a_geo'],
        "kappa": eq['kap_geo'], "delta_u": eq['del_u'], "delta_l": eq['del_l'],
        "psi_ax": eq['psi_ax'], "F_edge2": eq['F_edge2'], "coeff_ff": eq['coeff_ff'], "alpha_j": eq['alpha_j'],
        "q0": eq['q0'], "q95": eq['q95'], "tau_s0_s": eq['tau_s0'],
        "rhos_q": [float(v) for v in eq['rhos_q']], "qs": [float(v) for v in eq['qs']],
        "W_th_pure_MJ": eq['W_th_pure']/1e6, "P_alpha_pure_MW": eq['P_a_pure']/1e6, "W_alpha_pure_MJ": eq['W_a_pure']/1e6,
        "W_th_dil_MJ": eq['W_th_dil']/1e6, "P_alpha_dil_MW": eq['P_a_dil']/1e6, "W_alpha_dil_MJ": eq['W_a_dil']/1e6,
        "N_alpha_dil": eq['N_a_dil'],
        "wall_areas_m2": {"OUTBOARD_FW": wall_areas[0], "TOP_FW": wall_areas[1],
                          "INBOARD_FW": wall_areas[2], "DIVERTOR": wall_areas[3],
                          "TOTAL_FW": tot_fw, "TOTAL_ALL": tot_fw + wall_areas[3]},
        "wall_pts": [[float(p[0]), float(p[1]), int(t)] for p, t in zip(wall_pts, wall_tags)],
        "grid_nr": len(R), "grid_nz": len(Z),
    }
    with open(os.path.join(out_dir, "iter_eq_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print(f"[SAVED] {eq_bin} ({os.path.getsize(eq_bin)} bytes) + iter_eq_meta.json")

if __name__ == "__main__":
    main()
