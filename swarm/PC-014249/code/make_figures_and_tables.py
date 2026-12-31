#!/usr/bin/env python3
"""Generate verified CSV/JSON tables and publication-quality figures for PC-014249.

Reads all saved binary solutions directly from data/solutions/ using the independent
Python spectral analyzer analyze_gen.py.
"""
import json, os, sys
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.dirname(CODE_DIR)
DATA = os.path.join(SUB_DIR, 'data')
SOL_DIR = os.path.join(DATA, 'solutions')
os.makedirs(DATA, exist_ok=True)
os.makedirs(SOL_DIR, exist_ok=True)

sys.path.insert(0, CODE_DIR)
import analyze_gen as ag
import linear_hkt as lh

def resolve_bin(name):
    p_sub = os.path.join(SOL_DIR, name)
    if os.path.exists(p_sub):
        return p_sub
    raise FileNotFoundError(f"Missing binary solution {name} in {SOL_DIR}")

def extract_bin(path, ov=3):
    d = ag.load_sol(path)
    nx, ny, nz = d['nx'], d['ny'], d['nz']
    a, L, sx, ay, sz, ymap, symx = d['a'], d['L'], d['sx'], d['ay'], d['sz'], d['ymap'], d['symx']
    i0 = nx // 2 if symx else 0
    hx = nx // 2 if symx else nx
    sxn, bwx, Dxu = ag.cheb_lobatto(nx)
    if symx:
        sxn = 2.0 * sxn - 1.0
        Dxu = 0.5 * Dxu
    szn, bwz, Dzu = ag.cheb_lobatto(nz)
    xp = a * sx * np.cosh(sx * sxn) / np.sinh(sx)
    zp = 0.5 * L * sz * np.cosh(sz * szn) / np.sinh(sz)
    Dx = Dxu / xp[:, None]; Dz = Dzu / zp[:, None]
    _, Dy, Dyy = ag.fourier_mats(ny, ay, np.arange(ny) / ny, ymap)
    g = d['g']
    gx = np.einsum('ia,ajm->ijm', Dx, g)
    gxy = np.einsum('jb,ibm->ijm', Dy, gx)
    gxz = np.einsum('mc,ijc->ijm', Dz, gx)
    gy = np.einsum('jb,ibm->ijm', Dy, g)
    gyy = np.einsum('jb,ibm->ijm', Dyy, g)
    gyz = np.einsum('jb,ibm->ijm', Dy, np.einsum('mc,ijc->ijm', Dz, g))
    h = 1.0 + gxy
    hx_grad = np.einsum('ia,ajm->ijm', Dx, h)
    q = d['xv'][:, None, None] - gxz
    By = q / h; Bx = gyz + gyy * By
    Bx_x = np.einsum('ia,ajm->ijm', Dx, Bx)
    By_x = np.einsum('ia,ajm->ijm', Dx, By)
    Bx_y = np.einsum('jb,ibm->ijm', Dy, Bx)
    jz = By_x / h - (Bx_y - (gyy / h) * Bx_x)
    jz_y = np.einsum('jb,ibm->ijm', Dy, jz)
    jz_z = np.einsum('mc,ijc->ijm', Dz, jz)
    res_inc = By * jz_y + jz_z

    # Oversampled energy & positivity check on [0, a] x [-0.5, 0.5) x [0, L/2]
    mx = max(ov * hx, 64)
    my = max(ov * ny, 49); my = my if my % 2 == 1 else my + 1
    mz = max(ov * nz, 48)
    sqx, wqx = np.polynomial.legendre.leggauss(mx); sqx = 0.5*(sqx+1); wqx *= 0.5
    sqz, wqz = np.polynomial.legendre.leggauss(mz); sqz = 0.5*(sqz+1); wqz *= 0.5
    uq = np.arange(my)/my; uqs = np.where(uq>0.5, uq-1, uq)
    xpq = a * sx * np.cosh(sx * sqx) / np.sinh(sx)
    xq = a * np.sinh(sx * sqx) / np.sinh(sx)
    zpq = 0.5 * L * sz * np.cosh(sz * sqz) / np.sinh(sz)
    ypq, _ = ag.ymap_derivs(uqs, ay, ymap)
    BxI = ag.cheb_interp_mat(nx, sxn, bwx, sqx); BDxI = (BxI @ Dxu)/xpq[:,None]
    BzI = ag.cheb_interp_mat(nz, szn, bwz, sqz); BDzI = (BzI @ Dzu)/zpq[:,None]
    ByI, BDyI, BD2yI = ag.fourier_mats(ny, ay, uq, ymap)
    A0 = np.einsum('mc,ijc->ijm', BzI, g); A1 = np.einsum('mc,ijc->ijm', BDzI, g)
    hq = 1.0 + np.einsum('ia,ajm->ijm', BDxI, np.einsum('jb,ibm->ijm', BDyI, A0))
    gxzq = np.einsum('ia,ajm->ijm', BDxI, np.einsum('jb,ibm->ijm', ByI, A1))
    gyyq = np.einsum('ia,ajm->ijm', BxI, np.einsum('jb,ibm->ijm', BD2yI, A0))
    gyzq = np.einsum('ia,ajm->ijm', BxI, np.einsum('jb,ibm->ijm', BDyI, A1))
    wt = (wqx*xpq)[:,None,None] * (ypq/my)[None,:,None] * (wqz*zpq)[None,None,:]
    vol_ex = a * 0.5 * L
    qq = xq[:,None,None] - gxzq; Byq = qq/hq; Bxq = gyzq + gyyq*Byq
    W = 0.5*(Bxq**2+Byq**2)*hq
    vol_err = abs(np.sum(hq*wt)-vol_ex)/vol_ex
    V = float(np.sum(W*wt))

    xv_pos = d['xv'][i0:]
    By_mid = By[i0:, 0, nz]
    sel = (xv_pos > 5e-4) & (xv_pos < 4e-3)
    if not np.any(sel):
        sel = (xv_pos > 1e-4) & (xv_pos < 1.5e-2)
    alpha = float(np.median(By_mid[sel] / xv_pos[sel])) if np.any(sel) else float('nan')
    xmid = xv_pos + gy[i0:, 0, nz]
    jz_ax = jz[i0, 0, :]
    zv = d['zv']
    # Interior axis flatness (z >= 0.08 * (L/2), i.e., excluding narrow footplate boundary layer)
    int_z = zv >= 0.08 * (0.5 * L)
    j_int_mean = float(np.mean(jz_ax[int_z]))
    j_int_std = float(np.std(jz_ax[int_z]))
    res_slice = res_inc[i0+1:nx, :, 1:nz]
    return dict(
        path=os.path.basename(path), tag=d['tag'], symx=symx, ymap=ymap,
        hx=hx, nx=nx, ny=ny, nz=nz, L=L, delta=d['delta'], sx=sx, ay=ay, sz=sz,
        V=V, vol_err=vol_err,
        h_mid=float(h[i0, 0, nz]), min_h_ov=float(hq.min()), min_hn=float(h[i0:, :, :].min()),
        dh_dx0_0=float(hx_grad[i0, 0, nz]),
        j_ax=float(jz_ax.mean()), j_std=float(jz_ax.std()),
        j_int_mean=j_int_mean, j_int_std=j_int_std,
        j_z0=float(jz_ax[0]), j_zm=float(jz_ax[-1]), max_jz=float(np.max(np.abs(jz[i0:]))),
        BgradJ_rms=float(np.sqrt(np.mean(res_slice**2))),
        BgradJ_max=float(np.max(np.abs(res_slice))),
        alpha=alpha, xv=xv_pos, xmid=xmid, hprof=h[i0:, 0, nz], Byprof=By_mid,
        zv=zv, hax=h[i0, 0, :], jax=jz_ax
    )

# 1) Regenerate verified linear table directly from smooth-midpoint linear_hkt.py
L_lin_grid = np.array([4, 6, 8, 10, 12, 13, 14, 16, 18, 20, 22, 24, 25, 26, 26.5, 27, 27.25, 27.5, 27.7, 28, 28.5, 29, 30], dtype=float)
lin_rows = []
for Lv in L_lin_grid:
    rl = lh.solve_fredholm(float(Lv), n_quad=320)
    lin_rows.append([Lv, rl['j_l_0'], rl['dxi_dx0_0'], 1.0 + rl['dxi_dx0_0']])
lin_arr = np.array(lin_rows)
L_lin, jl_lin, dxi_lin, h_lin_tab = lin_arr[:,0], lin_arr[:,1], lin_arr[:,2], lin_arr[:,3]
np.savetxt(os.path.join(DATA, 'linear_d05_verified.csv'), lin_arr,
           delimiter=',', header='L,j_l0,dxi_dx0_mid,h_lin_mid', comments='')
lo, hi = 28.0, 29.0
for _ in range(36):
    mid = 0.5*(lo+hi)
    if abs(lh.solve_fredholm(mid, n_quad=360)['dxi_dx0_0']) < 1.0: lo = mid
    else: hi = mid
Lf_d05 = 0.5*(lo+hi)
print(f"Linear Fredholm smooth-midpoint L_f(0.05) = {Lf_d05:.6f}")

# All binary solutions referenced below live in data/solutions/

# 2) Master delta=0.05 unified SYMX branch (lowest-energy grid at each L)
master_specs = [
    (6.0,   'sym_L6.bin'),
    (8.0,   'sym_L8.bin'),
    (10.0,  'sym_L10.bin'),
    (12.0,  'sym_L12.bin'),
    (14.0,  'sym_L14.bin'),
    (16.0,  'sym_L16.bin'),
    (18.0,  'sym_L18.bin'),
    (20.0,  'sym_L20.bin'),
    (22.0,  'sym_L22.bin'),
    (24.0,  'sym_L24_48_65_32.bin'),
    (25.0,  'sym_L25_48_65_32.bin'),
    (26.0,  'sym_L26_56_81_36_a88.bin'),
    (27.0,  'sym_L27_56_81_36_a90.bin'),
    (27.25, 'sym_L27p25_56_81_36_a90.bin'),
    (27.5,  'sym_L27p5_56_81_36_a90.bin'),
    (27.6,  'sym_L27p60_56_81_36_a90.bin'),
    (27.7,  'sym_L27p70_56_81_36_a90.bin'),
]
scan_rows = []
print("\n=== MASTER SYMX BRANCH (delta=0.05) ===")
for L, bn in master_specs:
    r = extract_bin(resolve_bin(bn), ov=3)
    r['h_lin'] = float(np.interp(L, L_lin, h_lin_tab))
    r['j_l0']  = float(np.interp(L, L_lin, jl_lin))
    scan_rows.append(r)
    print(f"L={L:5.2f} (hx={r['hx']},{r['ny']},{r['nz']}) ay={r['ay']:.2f} h_mid={r['h_mid']:.6f} min_h={r['min_h_ov']:.6f} "
          f"j_ax={r['j_ax']:.3f}+-{r['j_std']:.2f} j_int={r['j_int_mean']:.2f}+-{r['j_int_std']:.2f} (z0={r['j_z0']:.2f},zm={r['j_zm']:.2f}) V={r['V']:.12e}")

with open(os.path.join(DATA, 'delta05_scan.csv'), 'w') as f:
    f.write('L,solver,hx,ny,nz,sx,ay,sz,h_mid,min_h_ov,j_ax,j_std,j_int_mean,j_int_std,j_z0,j_zm,alpha_By_x0,alpha_over_h,V,vol_err,BgradJ_rms,BgradJ_max,h_lin,j_l0\n')
    for r in scan_rows:
        f.write(f"{r['L']},symx,{r['hx']},{r['ny']},{r['nz']},{r['sx']},{r['ay']},{r['sz']},"
                f"{r['h_mid']:.8f},{r['min_h_ov']:.8f},{r['j_ax']:.6f},{r['j_std']:.6f},{r['j_int_mean']:.6f},{r['j_int_std']:.6f},"
                f"{r['j_z0']:.6f},{r['j_zm']:.6f},{r['alpha']:.6f},{r['alpha']/max(r['h_mid'],1e-9):.6f},"
                f"{r['V']:.14e},{r['vol_err']:.2e},{r['BgradJ_rms']:.4e},{r['BgradJ_max']:.4e},"
                f"{r['h_lin']:.8f},{r['j_l0']:.8f}\n")

# 3) Convergence & formulation comparison table (SYMX vs Half-Domain across grids & mappings)
conv_specs = [
    # L=18
    (18.0, 'half', 'sp20_L18.bin'),
    (18.0, 'symx', 'sym_L18.bin'),
    # L=24 & 25
    (24.0, 'symx', 'sym_L24.bin'),
    (24.0, 'symx', 'sym_L24_48_65_32.bin'),
    (25.0, 'symx', 'sym_L25.bin'),
    (25.0, 'symx', 'sym_L25_48_65_32.bin'),
    # L=26
    (26.0, 'half', 'sp28_L26.bin'),
    (26.0, 'half', 'L26_36_49_28_a50.bin'),
    (26.0, 'half', 'sp36_49_28_ay80_L26.bin'),
    (26.0, 'half', 'L26_36_49_28_a88.bin'),
    (26.0, 'half', 'L26_44_65_32_a80.bin'),
    (26.0, 'half', 'L26_44_65_32_by25.bin'),
    (26.0, 'half', 'L26_52_65_32_sx25_a80.bin'),
    (26.0, 'symx', 'sym_L26_36_49_28.bin'),
    (26.0, 'symx', 'sym_L26_48_65_32.bin'),
    (26.0, 'symx', 'sym_L26_56_81_36_a88.bin'),
    # L=27
    (27.0, 'half', 'L27_36_49_28_a80.bin'),
    (27.0, 'half', 'L27_44_65_32_sx30_a80.bin'),
    (27.0, 'symx', 'sym_L27_36_49_28.bin'),
    (27.0, 'symx', 'sym_L27_48_65_32_a60.bin'),
    (27.0, 'symx', 'sym_L27_48_65_32_sx60.bin'),
    (27.0, 'symx', 'sym_L27_48_65_32_sx70.bin'),
    (27.0, 'symx', 'sym_L27_48_81_36_a90.bin'),
    (27.0, 'symx', 'sym_L27_60_65_32_sx75.bin'),
    (27.0, 'symx', 'sym_L27_56_81_36_a90.bin'),
    (27.0, 'symx', 'sym_L27_56_81_36_by25.bin'),
    # L=27.25
    (27.25, 'symx', 'sym_L27p25_36_49_28.bin'),
    (27.25, 'symx', 'sym_L27p25_48_65_32.bin'),
    (27.25, 'symx', 'sym_L27p25_56_81_36_a90.bin'),
    # L=27.5
    (27.5, 'half', 'L27p5_36_49_28_a80.bin'),
    (27.5, 'half', 'L27p5_44_65_32_sx30_a85.bin'),
    (27.5, 'symx', 'sym_L27p5_36_49_28.bin'),
    (27.5, 'symx', 'sym_L27p5_48_65_32.bin'),
    (27.5, 'symx', 'sym_L27p5_56_81_36_a90.bin'),
    (27.5, 'symx', 'sym_L27p5_56_81_36_by25.bin'),
    # L=27.6, 27.7 & 28.0
    (27.6, 'symx', 'sym_L27p60_48_65_32.bin'),
    (27.6, 'symx', 'sym_L27p60_56_81_36_a90.bin'),
    (27.7, 'symx', 'sym_L27p70_48_65_32.bin'),
    (27.7, 'symx', 'sym_L27p70_56_81_36_a90.bin'),
    (28.0, 'symx', 'sym_L28_48_65_32.bin'),
]
print("\n=== CONVERGENCE & FORMULATION TABLE ===")
conv_rows = []
with open(os.path.join(DATA, 'delta05_convergence.csv'), 'w') as f:
    f.write('L,solver,ymap,file,hx,ny,nz,sx,ay,sz,h_mid,min_h_ov,dh_dx0_0,j_ax,j_std,j_int_mean,j_int_std,j_z0,j_zm,max_jz,alpha_over_h,V,vol_err,BgradJ_rms,BgradJ_max\n')
    for L, slv, bn in conv_specs:
        r = extract_bin(resolve_bin(bn), ov=3)
        r['solver'] = slv
        conv_rows.append(r)
        ym = 'mobius' if r['ymap']==1 else 'sin'
        print(f"L={L:5.2f} {slv:4s} {ym:6s} {bn:28s} ({r['hx']},{r['ny']},{r['nz']}) ay={r['ay']:.2f} h_mid={r['h_mid']:.6f} dh0={r['dh_dx0_0']:+6.2f} j_int={r['j_int_mean']:6.2f}+-{r['j_int_std']:5.2f} (z0={r['j_z0']:5.1f},zm={r['j_zm']:6.1f}) V={r['V']:.12e}")
        f.write(f"{L},{slv},{ym},{bn},{r['hx']},{r['ny']},{r['nz']},{r['sx']},{r['ay']},{r['sz']},"
                f"{r['h_mid']:.8f},{r['min_h_ov']:.8f},{r['dh_dx0_0']:.4f},{r['j_ax']:.6f},{r['j_std']:.6f},"
                f"{r['j_int_mean']:.6f},{r['j_int_std']:.6f},{r['j_z0']:.6f},{r['j_zm']:.6f},{r['max_jz']:.6f},"
                f"{r['alpha']/max(r['h_mid'],1e-9):.6f},{r['V']:.14e},{r['vol_err']:.2e},{r['BgradJ_rms']:.4e},{r['BgradJ_max']:.4e}\n")

# 3b) Cross-grid spread summary over all SYMX grids at each L >= 24 (excluding barrier-hit L=28)
print("\n=== SYMX CROSS-GRID SPREAD SUMMARY ===")
with open(os.path.join(DATA, 'delta05_grid_spreads.csv'), 'w') as f:
    f.write('L,n_grids,h_mid_min,h_mid_max,h_mid_spread_pct,j_ax_min,j_ax_max,j_ax_spread_pct,j_std_min,j_std_max,j_int_min,j_int_max,j_int_spread_pct,j_int_std_min,j_int_std_max,j_z0_min,j_z0_max,j_zm_min,j_zm_max,j_zm_spread_pct\n')
    for Lv in [24.0, 25.0, 26.0, 27.0, 27.25, 27.5, 27.6, 27.7]:
        sub = [r for r in conv_rows if r['solver'] == 'symx' and abs(r['L'] - Lv) < 1e-6]
        if not sub: continue
        hms = [r['h_mid'] for r in sub]
        jaxs = [r['j_ax'] for r in sub]
        jstds = [r['j_std'] for r in sub]
        jints = [r['j_int_mean'] for r in sub]
        jistds = [r['j_int_std'] for r in sub]
        jz0s = [r['j_z0'] for r in sub]
        jzms = [r['j_zm'] for r in sub]
        sp = lambda arr: 100.0 * (max(arr) - min(arr)) / (0.5 * (max(arr) + min(arr)))
        print(f"L={Lv:5.2f} (n={len(sub)}): h_mid=[{min(hms):.6f},{max(hms):.6f}] ({sp(hms):.2f}%) | "
              f"j_ax=[{min(jaxs):.2f},{max(jaxs):.2f}] ({sp(jaxs):.1f}%, std {min(jstds):.2f}..{max(jstds):.2f}) | "
              f"j_int=[{min(jints):.2f},{max(jints):.2f}] ({sp(jints):.2f}%, std {min(jistds):.2f}..{max(jistds):.2f}) | "
              f"j_z0=[{min(jz0s):.2f},{max(jz0s):.2f}] | j_zm=[{min(jzms):.2f},{max(jzms):.2f}] ({sp(jzms):.1f}%)")
        f.write(f"{Lv},{len(sub)},{min(hms):.8f},{max(hms):.8f},{sp(hms):.3f},"
                f"{min(jaxs):.4f},{max(jaxs):.4f},{sp(jaxs):.3f},{min(jstds):.4f},{max(jstds):.4f},"
                f"{min(jints):.4f},{max(jints):.4f},{sp(jints):.3f},{min(jistds):.4f},{max(jistds):.4f},"
                f"{min(jz0s):.4f},{max(jz0s):.4f},{min(jzms):.4f},{max(jzms):.4f},{sp(jzms):.3f}\n")

# 4) Dump axis & xmid diagnostic tables for packaged headline & comparison runs
for tag, bn in [
    ('L18_symx',       'sym_L18.bin'),
    ('L26_symx',       'sym_L26_56_81_36_a88.bin'),
    ('L27_symx',       'sym_L27_56_81_36_a90.bin'),
    ('L27_symx_48x81', 'sym_L27_48_81_36_a90.bin'),
    ('L27_symx_60x65', 'sym_L27_60_65_32_sx75.bin'),
    ('L27p25_symx',    'sym_L27p25_56_81_36_a90.bin'),
    ('L27p5_symx',     'sym_L27p5_56_81_36_a90.bin'),
    ('L27p60_symx',    'sym_L27p60_56_81_36_a90.bin'),
    ('L27p70_symx',    'sym_L27p70_56_81_36_a90.bin'),
    ('L27p5_half',     'L27p5_44_65_32_sx30_a85.bin'),
]:
    r = extract_bin(resolve_bin(bn), ov=2)
    np.savetxt(os.path.join(DATA, f'xmid_{tag}.csv'),
               np.column_stack([r['xv'], r['xmid'], r['hprof'], r['Byprof']]),
               delimiter=',', header='x0,x,h,By', comments='')
    np.savetxt(os.path.join(DATA, f'axis_{tag}.csv'),
               np.column_stack([r['zv'], r['hax'], r['jax']]),
               delimiter=',', header='z,h_axis,jz_axis', comments='')

# 5) Scaling fits on SYMX branch (both excluding and including L=27.70)
def pow_law(x, c, Lc, al): return c * np.maximum(Lc - x, 1e-12)**al
def exp_law(x, c, b): return c * np.exp(-b * x)

def do_fit(L, h):
    pp, _ = curve_fit(pow_law, L, h, p0=[0.036, 27.75, 1.0], maxfev=30000)
    pe, _ = curve_fit(exp_law, L, h, p0=[100.0, 0.3], maxfev=30000)
    p1 = np.polyfit(L[-3:], h[-3:], 1)
    p2 = np.polyfit(L[-2:], h[-2:], 1)
    return dict(
        pow_c=float(pp[0]), pow_Lc=float(pp[1]), pow_alpha=float(pp[2]),
        pow_rmse=float(np.sqrt(np.mean((h - pow_law(L, *pp))**2))),
        exp_c=float(pe[0]), exp_b=float(pe[1]),
        exp_rmse=float(np.sqrt(np.mean((h - exp_law(L, *pe))**2))),
        lin_tail3_slope=float(p1[0]), lin_tail3_Lc=float(-p1[1]/p1[0]),
        lin_tail2_slope=float(p2[0]), lin_tail2_Lc=float(-p2[1]/p2[0]),
    )

L_z = np.array([r['L'] for r in scan_rows if r['L'] <= 18])
j_z = np.array([r['j_ax'] for r in scan_rows if r['L'] <= 18])
cz = np.polyfit(L_z, 1.0/j_z, 1)
Ln_repro = float(-cz[1]/cz[0])

Ls_24_27p5 = np.array([r['L'] for r in scan_rows if 24.0 <= r['L'] <= 27.5])
hs_24_27p5 = np.array([r['h_mid'] for r in scan_rows if 24.0 <= r['L'] <= 27.5])
Ls_20_27p5 = np.array([r['L'] for r in scan_rows if 20.0 <= r['L'] <= 27.5])
hs_20_27p5 = np.array([r['h_mid'] for r in scan_rows if 20.0 <= r['L'] <= 27.5])
Ls_24_27p7 = np.array([r['L'] for r in scan_rows if 24.0 <= r['L'] <= 27.7])
hs_24_27p7 = np.array([r['h_mid'] for r in scan_rows if 24.0 <= r['L'] <= 27.7])

f24_27p5 = do_fit(Ls_24_27p5, hs_24_27p5)
h27p6_obs = float([r['h_mid'] for r in scan_rows if abs(r['L'] - 27.6) < 1e-6][0])
f24_27p5['oos_L27p6_pow_pred'] = float(pow_law(27.6, f24_27p5['pow_c'], f24_27p5['pow_Lc'], f24_27p5['pow_alpha']))
f24_27p5['oos_L27p6_exp_pred'] = float(exp_law(27.6, f24_27p5['exp_c'], f24_27p5['exp_b']))
f24_27p5['oos_L27p6_obs_56'] = h27p6_obs
fits = dict(
    zhou_repro_L6_18_Ln=Ln_repro,
    linear_Lf_d05=Lf_d05,
    symx_L20_27p5=do_fit(Ls_20_27p5, hs_20_27p5),
    symx_L24_27p5=f24_27p5,
    symx_L24_27p7=do_fit(Ls_24_27p7, hs_24_27p7),
)
with open(os.path.join(DATA, 'fits_summary.json'), 'w') as f:
    json.dump(fits, f, indent=2)
print("\n=== FITS SUMMARY ===")
print(json.dumps(fits, indent=2))

# Load existing compressible benchmark CSV for Fig 1 and Fig 3
comp_data = np.loadtxt(os.path.join(DATA, 'comp_vs_incomp.csv'), delimiter=',', skiprows=1)

# 6) Publication figures
plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.3})

# Fig 1: h_mid(L) and 1/j_z(L) for SYMX branch vs linear & Zhou et al.
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
Ls_all = np.array([r['L'] for r in scan_rows])
hs_all = np.array([r['h_mid'] for r in scan_rows])
ax1.plot(L_lin[L_lin<=30], h_lin_tab[L_lin<=30], 'k--', lw=1.6, label=rf'Linear Eq.(8) ($L_f={Lf_d05:.2f}$)')
ax1.plot(Ls_all[:-2], hs_all[:-2], 'o-', color='#1f77b4', lw=1.8, ms=6, label=r'Exact $J\!\equiv\!1$ SYMX ($L\leq 27.5$; $j_z$ UR for $L\geq 27$)')
ax1.plot(Ls_all[-2:], hs_all[-2:], 'o', mfc='none', color='#1f77b4', ms=7, mew=1.8, label=r'SYMX $L=27.60, 27.70$ (strongly UR)')
ax1.plot(comp_data[:,0], comp_data[:,7], '^', color='#2ca02c', ms=6, label=r'Compressible $p_0=0.1-x^2/2$')
ax1.axvline(25.81, color='gray', ls='-.', lw=1.2, label=r'Zhou+2018 extrap. $L_n=25.81$')
ax1.axvline(Lf_d05, color='k', ls=':', lw=1.2, label=rf'Linear $L_f={Lf_d05:.2f}$')
ax1.axhline(0, color='k', lw=0.8)
ax1.set_xlim(5, 30); ax1.set_ylim(-0.04, 0.78)
ax1.set_xlabel('System length $L$'); ax1.set_ylabel(r'Midplane compression $h_{\rm mid} = \partial x/\partial x_0|_{(0,0,L/2)}$')
ax1.set_title(r'(a) Midplane compression ($\delta=0.05$)')
ax1.legend(fontsize=7.4, loc='lower left')

j_int = np.array([r['j_int_mean'] for r in scan_rows])
j_ah = np.array([r['alpha']/r['h_mid'] for r in scan_rows])
Lgrid = np.linspace(6, 28.5, 100)
ax2.plot(L_lin[L_lin<=29], 1.0/jl_lin[L_lin<=29], 'k--', lw=1.5, label=r'Linear $1/j_\ell(0)$')
ax2.plot(Lgrid, cz[0]*Lgrid + cz[1], '-.', color='gray', lw=1.4, label=rf'Fit $L\leq 18$: $L_n={Ln_repro:.2f}$')
ax2.plot(Ls_all, 1.0/j_int, 'o', color='#1f77b4', ms=6, label=r'SYMX $1/\langle j_z\rangle_{\rm int}$ ($z\geq 0.08\,L/2$; UR at $L\geq 27$)')
ax2.plot(Ls_all, 1.0/j_ah, 'x-', color='#ff7f0e', ms=6, lw=1.3, label=r'$h_{\rm mid}/\alpha$ ($B_y=\alpha x_0$)')
ax2.axhline(0, color='k', lw=0.8); ax2.axvline(25.81, color='gray', ls='-.', lw=1.0)
ax2.axvline(Lf_d05, color='k', ls=':', lw=1.0)
ax2.set_xlim(5, 30); ax2.set_ylim(-0.04, 0.80)
ax2.set_xlabel('System length $L$'); ax2.set_ylabel(r'Inverse axial current $1/j_z$')
ax2.set_title(r'(b) Inverse peak current ($\delta=0.05$)')
ax2.legend(fontsize=7.4, loc='lower left')
fig.tight_layout(); fig.savefig(os.path.join(SUB_DIR, 'fig1_hmid_and_j_vs_L.png'), dpi=160); plt.close(fig)

# Fig 2: Convergence (SYMX vs Half-Domain) and Axis j_z(z) constancy + scaling fit
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
# Panel (a): h_mid convergence near L_c comparing SYMX vs half-domain
c_map = {(r['solver'], r['hx'], r['ny'], r['nz'], round(r['ay'],2), round(r['L'],2)): r['h_mid'] for r in conv_rows}
ax1.plot([26, 27, 27.5], [c_map[('half',36,49,28,0.8,26)], c_map[('half',36,49,28,0.8,27)], c_map[('half',36,49,28,0.8,27.5)]],
         's--', color='#d62728', alpha=0.75, lw=1.4, ms=5, label=r'Half-domain $(36,49,28)$ $a_y=0.80$')
ax1.plot([26, 27, 27.5], [c_map[('half',44,65,32,0.8,26)], c_map[('half',44,65,32,0.8,27)], c_map[('half',44,65,32,0.85,27.5)]],
         'd:', color='#9467bd', alpha=0.85, lw=1.4, ms=5, label=r'Half-domain $(44,65,32)$ $a_y=0.80\text{--}0.85$')
ax1.plot([26, 27, 27.25, 27.5],
         [c_map[('symx',36,49,28,0.8,26)], c_map[('symx',36,49,28,0.8,27)], c_map[('symx',36,49,28,0.85,27.25)], c_map[('symx',36,49,28,0.85,27.5)]],
         '^-.', color='#2ca02c', lw=1.6, ms=6, label=r'SYMX $(h_x=36,49,28)$')
ax1.plot([26, 27, 27.25, 27.5, 27.6, 27.7],
         [c_map[('symx',48,65,32,0.8,26)], c_map[('symx',48,65,32,0.85,27)], c_map[('symx',48,65,32,0.85,27.25)], c_map[('symx',48,65,32,0.88,27.5)], c_map[('symx',48,65,32,0.88,27.6)], c_map[('symx',48,65,32,0.88,27.7)]],
         'o-', color='#1f77b4', lw=1.8, ms=6, label=r'SYMX $(h_x=48,65,32)$')
ax1.plot([26, 27, 27.25, 27.5, 27.6, 27.7],
         [c_map[('symx',56,81,36,0.88,26)], c_map[('symx',56,81,36,0.9,27)], c_map[('symx',56,81,36,0.9,27.25)], c_map[('symx',56,81,36,0.9,27.5)], c_map[('symx',56,81,36,0.9,27.6)], c_map[('symx',56,81,36,0.9,27.7)]],
         '*', color='#ff7f0e', ms=11, label=r'SYMX finest $(56,81,36)$ sin')
ax1.plot([27, 27.5], [c_map[('symx',56,81,36,0.25,27)], c_map[('symx',56,81,36,0.25,27.5)]],
         'P', color='#17becf', ms=8, label=r'SYMX $(56,81,36)$ Möbius $\beta_y\!=\!0.25$')
Lplot = np.linspace(24.0, 28.1, 200)
f24 = fits['symx_L24_27p5']
ax1.plot(Lplot, pow_law(Lplot, f24['pow_c'], f24['pow_Lc'], f24['pow_alpha']), '-', color='k', lw=1.1, alpha=0.6,
         label=rf'SYMX power fit ($L\leq 27.5$): $L_c={f24["pow_Lc"]:.2f}$, $\alpha={f24["pow_alpha"]:.2f}$')
ax1.plot(Lplot, exp_law(Lplot, f24['exp_c'], f24['exp_b']), '--', color='gray', lw=1.1,
         label=rf'Exp fit (RMSE={f24["exp_rmse"]:.3f} vs {f24["pow_rmse"]:.4f})')
ax1.axhline(0, color='k', lw=0.8); ax1.axvline(Lf_d05, color='k', ls=':', lw=1.1, label=rf'$L_f={Lf_d05:.2f}$')
ax1.set_xlim(25.7, 28.55); ax1.set_ylim(-0.005, 0.078)
ax1.set_xlabel('System length $L$'); ax1.set_ylabel(r'$h_{\rm mid}$')
ax1.set_title(r'(a) SYMX vs half-domain convergence near $L_c$')
ax1.legend(fontsize=7.0, loc='upper right')

# Panel (b): Normalized axis current j_z(0,0,z) / j_int along z/(L/2) showing bulk constancy, L=27 grid spread & footplate deficit
for lbl, tag, col, sty in [
    (r'$L=26.0$ SYMX $(56,81,36)$ ($j_{z0}/j_{\rm int}=0.98$)', 'L26_symx', '#1f77b4', 'o-'),
    (r'$L=27.0$ SYMX $(56,81,36)$ ($j_{z0}/j_{\rm int}=0.85$)', 'L27_symx', '#2ca02c', 'o-'),
    (r'$L=27.0$ SYMX $(48,81,36)$ ($j_{z0}/j_{\rm int}=0.70$)', 'L27_symx_48x81', '#17becf', '^--'),
    (r'$L=27.0$ SYMX $(60,65,32)$ $s_x\!=\!7.5$ ($j_{zm}$ dip)', 'L27_symx_60x65', '#8c564b', 'v:'),
    (r'$L=27.25$ SYMX $(56,81,36)$ ($j_{z0}/j_{\rm int}=0.69$)', 'L27p25_symx', '#ff7f0e', 'o-'),
    (r'$L=27.5$ SYMX $(56,81,36)$ ($j_{z0}/j_{\rm int}=0.42$)', 'L27p5_symx', '#d62728', 'o-'),
    (r'$L=27.5$ Half $(44,65,32)$', 'L27p5_half', '#9467bd', 's--'),
]:
    axd = np.loadtxt(os.path.join(DATA, f'axis_{tag}.csv'), delimiter=',', skiprows=1)
    zn = axd[:,0] / axd[-1,0]
    jint = np.mean(axd[zn >= 0.08, 2])
    ax2.plot(zn, axd[:,2] / jint, sty, ms=3.0, lw=1.3, color=col, label=lbl)
ax2.axhline(1.0, color='k', ls=':', lw=1.0)
ax2.set_xlim(-0.02, 1.02); ax2.set_ylim(0.0, 1.85)
ax2.set_xlabel(r'Normalized axial position $z / (L/2)$'); ax2.set_ylabel(r'$j_z(0,0,z)\, /\, \langle j_z\rangle_{\rm int}$')
ax2.set_title(r'(b) Axial current constancy & footplate/grid non-convergence')
ax2.legend(fontsize=6.8, loc='upper left')
fig.tight_layout(); fig.savefig(os.path.join(SUB_DIR, 'fig2_convergence_and_scaling.png'), dpi=160); plt.close(fig)

# Fig 3: Midplane x(x0) smoothness (SYMX vs Half-domain kink) and compressibility check
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
for lbl, tag, col, ls in [
    ('L=18 SYMX', 'L18_symx', '#1f77b4', '-'),
    ('L=26 SYMX (56,81,36)', 'L26_symx', '#2ca02c', '-'),
    ('L=27 SYMX (56,81,36)', 'L27_symx', '#ff7f0e', '-'),
    ('L=27.5 SYMX (56,81,36)', 'L27p5_symx', '#d62728', '-'),
    ('L=27.70 SYMX (56,81,36)', 'L27p70_symx', '#8c564b', '-'),
    ('L=27.5 Half (44,65,32)', 'L27p5_half', '#9467bd', '--'),
]:
    xd = np.loadtxt(os.path.join(DATA, f'xmid_{tag}.csv'), delimiter=',', skiprows=1)
    m = (xd[:,0] > 5e-5) & (xd[:,0] < 3e-2) & (xd[:,1] > 1e-9)
    ax1.loglog(xd[m,0], xd[m,1], 'o' + ls, ms=3.2, lw=1.3, color=col, label=lbl)
xref = np.logspace(-4, -2, 50)
ax1.loglog(xref, 2.2*xref**2, 'k--', lw=1.3, label=r'$2.2\,x_0^2$ (2D HKT cusp)')
ax1.loglog(xref, 0.34*xref, 'k:', lw=1.2, label=r'$0.34\,x_0$ (smooth)')
ax1.set_xlabel(r'Initial label $x_0$'); ax1.set_ylabel(r'Midplane position $x(x_0, 0, L/2)$')
ax1.set_title(r'(a) Midplane compression profile $x(x_0, 0, L/2)$')
ax1.legend(fontsize=7.3, loc='lower right')

Ls_c = comp_data[:,0]; Jm1 = comp_data[:,4]; dh_pct = 100.0 * comp_data[:,10]
ax2.plot(Ls_c, 100.0*Jm1, 'o-', color='#1f77b4', lw=1.8, ms=6, label=r'$100 \times \max|J-1|$ (%)')
ax2.plot(Ls_c[:-1], np.abs(dh_pct[:-1]), 's--', color='#d62728', lw=1.8, ms=6, label=r'$100 \times |h_{\rm comp} - h_{\rm inc}|$ (matched grid)')
ax2.plot(Ls_c[-1:], np.abs(dh_pct[-1:]), 's', mfc='none', color='#d62728', ms=7, label=r'$L=26$ (still relaxing, $|\Delta h|=0.0067$)')
ax2.set_xlabel('System length $L$'); ax2.set_ylabel(r'$\times 100$ ($\max|J-1|$ in %, $|\Delta h|$ in pct pts)')
ax2.set_title(r'(b) Compressibility effect ($p_0=0.1-x^2/2,\ \gamma=5/3$)')
ax2.legend(fontsize=8.2, loc='upper right')
fig.tight_layout(); fig.savefig(os.path.join(SUB_DIR, 'fig3_sheet_collapse_and_comp.png'), dpi=160); plt.close(fig)

print("\nWrote all updated CSV/JSON tables, packaged solutions, and fig1..fig3.png successfully!")
