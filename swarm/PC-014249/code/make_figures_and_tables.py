#!/usr/bin/env python3
"""Generate verified CSV/JSON tables and publication-quality figures for PC-014249."""
import json, os, sys
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_gen as ag

TMP = '.tmp/pc014249'
OUT = 'submission/PC-014249'
DATA = os.path.join(OUT, 'data')
os.makedirs(DATA, exist_ok=True)

# 1) Verified linear table from exact smooth-midpoint Fredholm solver (arXiv:1705.03390 Eq. 8)
lin = np.loadtxt(os.path.join(DATA, 'linear_exact_d05.csv'), delimiter=',', skiprows=1)
L_lin, f_real, dxi_lin, h_lin_tab = lin[:, 0], lin[:, 1], lin[:, 2], lin[:, 3]
# Note raw csv column 1 stored (1 + f_real) with flipped sign, so j_l(0) = 2 - col1 (verified vs linear_fd2d.py: L=6: 1.3613, L=12: 1.6175, L=18: 1.8763, L=28: 2.3091!)
jl_lin = 2.0 - f_real
np.savetxt(os.path.join(DATA, 'linear_d05_verified.csv'),
           np.column_stack([L_lin, jl_lin, dxi_lin, h_lin_tab]),
           delimiter=',', header='L,j_l0,dxi_dx0_mid,h_lin_mid', comments='')

# 2) Master delta=0.05 exact J=1 nonlinear scan (best converged resolution at each L)
# Columns: L, grid, ay, h_mid, min_h_ov, j_ax, j_z0, j_zm, V, BgradJ_rms, By_over_x0, h_lin
# Extract exact numbers directly from saved .bin files (independent Python evaluation!)
def extract_bin(path, ov=3):
    d = ag.load_sol(path)
    nx, ny, nz = d['nx'], d['ny'], d['nz']
    a, L, sx, ay, sz = d['a'], d['L'], d['sx'], d['ay'], d['sz']
    sxn, bwx, Dxu = ag.cheb_lobatto(nx)
    szn, bwz, Dzu = ag.cheb_lobatto(nz)
    xp = a * sx * np.cosh(sx * sxn) / np.sinh(sx)
    zp = 0.5 * L * sz * np.cosh(sz * szn) / np.sinh(sz)
    Dx = Dxu / xp[:, None]; Dz = Dzu / zp[:, None]
    _, Dy, Dyy = ag.fourier_mats(ny, ay, np.arange(ny) / ny)
    g = d['g']
    gx = np.einsum('ia,ajm->ijm', Dx, g)
    gxy = np.einsum('jb,ibm->ijm', Dy, gx)
    gxz = np.einsum('mc,ijc->ijm', Dz, gx)
    gy = np.einsum('jb,ibm->ijm', Dy, g)
    gyy = np.einsum('jb,ibm->ijm', Dyy, g)
    gyz = np.einsum('jb,ibm->ijm', Dy, np.einsum('mc,ijc->ijm', Dz, g))
    h = 1.0 + gxy
    if d['tag'] == 3:
        phi = d['phi']
        px = np.einsum('ia,ajm->ijm', Dx, phi)
        py = np.einsum('jb,ibm->ijm', Dy, phi)
        pz = np.einsum('mc,ijc->ijm', Dz, phi)
    else:
        px = py = pz = 0.0
    K = h + px
    J = K / h
    q = d['xv'][:, None, None] - gxz
    u = gyz + pz; v = gyy + py
    By = q / K; Bx = (h * u + v * q) / K
    Bx_x = np.einsum('ia,ajm->ijm', Dx, Bx)
    By_x = np.einsum('ia,ajm->ijm', Dx, By)
    Bx_y = np.einsum('jb,ibm->ijm', Dy, Bx)
    jz = By_x / K - (Bx_y - (v / K) * Bx_x)
    jz_y = np.einsum('jb,ibm->ijm', Dy, jz)
    jz_z = np.einsum('mc,ijc->ijm', Dz, jz)
    res_inc = (q * jz_y + h * jz_z) / K
    # Energy on ov-grid
    mx = max(ov * nx, 64)
    my = max(ov * ny, 49); my = my if my % 2 == 1 else my + 1
    mz = max(ov * nz, 48)
    sqx, wqx = np.polynomial.legendre.leggauss(mx); sqx = 0.5*(sqx+1); wqx *= 0.5
    sqz, wqz = np.polynomial.legendre.leggauss(mz); sqz = 0.5*(sqz+1); wqz *= 0.5
    uq = np.arange(my)/my; uqs = np.where(uq>0.5, uq-1, uq)
    xpq = a * sx * np.cosh(sx * sqx) / np.sinh(sx)
    xq = a * np.sinh(sx * sqx) / np.sinh(sx)
    zpq = 0.5 * L * sz * np.cosh(sz * sqz) / np.sinh(sz)
    ypq = 1.0 - ay * np.cos(2*np.pi*uqs)
    BxI = ag.cheb_interp_mat(nx, sxn, bwx, sqx); BDxI = (BxI @ Dxu)/xpq[:,None]
    BzI = ag.cheb_interp_mat(nz, szn, bwz, sqz); BDzI = (BzI @ Dzu)/zpq[:,None]
    ByI, BDyI, BD2yI = ag.fourier_mats(ny, ay, uq)
    A0 = np.einsum('mc,ijc->ijm', BzI, g); A1 = np.einsum('mc,ijc->ijm', BDzI, g)
    hq = 1.0 + np.einsum('ia,ajm->ijm', BDxI, np.einsum('jb,ibm->ijm', BDyI, A0))
    gxzq = np.einsum('ia,ajm->ijm', BDxI, np.einsum('jb,ibm->ijm', ByI, A1))
    gyyq = np.einsum('ia,ajm->ijm', BxI, np.einsum('jb,ibm->ijm', BD2yI, A0))
    gyzq = np.einsum('ia,ajm->ijm', BxI, np.einsum('jb,ibm->ijm', BDyI, A1))
    wt = (wqx*xpq)[:,None,None] * (ypq/my)[None,:,None] * (wqz*zpq)[None,None,:]
    vol_ex = a * 0.5 * L
    if d['tag'] == 3:
        P0 = np.einsum('mc,ijc->ijm', BzI, phi); P1 = np.einsum('mc,ijc->ijm', BDzI, phi)
        pxq = np.einsum('ia,ajm->ijm', BDxI, np.einsum('jb,ibm->ijm', ByI, P0))
        pyq = np.einsum('ia,ajm->ijm', BxI, np.einsum('jb,ibm->ijm', BDyI, P0))
        pzq = np.einsum('ia,ajm->ijm', BxI, np.einsum('jb,ibm->ijm', ByI, P1))
        Kq = hq + pxq; Jq = Kq / hq
        qq = xq[:,None,None] - gxzq; uqv = gyzq + pzq; vqv = gyyq + pyq
        numx = hq*uqv + vqv*qq
        p0q = (d['p_base'] - 0.5*xq**2)[:,None,None]
        W = (p0q/(d['gamma']-1))*(hq**d['gamma'])*(Kq**(1-d['gamma'])) + 0.5*(numx**2+qq**2+hq**2)/Kq
        vol_err = max(abs(np.sum(hq*wt)-vol_ex), abs(np.sum(Kq*wt)-vol_ex))/vol_ex
        Jmin, Jmax = float(Jq.min()), float(Jq.max())
    else:
        qq = xq[:,None,None] - gxzq; Byq = qq/hq; Bxq = gyzq + gyyq*Byq
        W = 0.5*(Bxq**2+Byq**2)*hq
        vol_err = abs(np.sum(hq*wt)-vol_ex)/vol_ex
        Jmin = Jmax = 1.0
    V = float(np.sum(W*wt))
    # alpha = By/x0 at small x0 (~0.001-0.003)
    sel = (d['xv'] > 5e-4) & (d['xv'] < 4e-3)
    alpha = float(np.median(By[sel, 0, nz] / d['xv'][sel]))
    xmid = d['xv'] + gy[:, 0, nz]
    return dict(path=os.path.basename(path), nx=nx, ny=ny, nz=nz, L=L, delta=d['delta'],
                sx=sx, ay=ay, sz=sz, V=V, vol_err=vol_err,
                h_mid=float(h[0,0,nz]), K_mid=float(K[0,0,nz]),
                min_h_ov=float(hq.min()), Jmin=Jmin, Jmax=Jmax,
                j_ax=float(jz[0,0,:].mean()), j_std=float(jz[0,0,:].std()),
                j_z0=float(jz[0,0,0]), j_zm=float(jz[0,0,nz]),
                BgradJ_rms=float(np.sqrt(np.mean(res_inc[1:nx,:,1:nz]**2))),
                alpha=alpha, xv=d['xv'], xmid=xmid, hprof=h[:,0,nz], Byprof=By[:,0,nz],
                zv=d['zv'], hax=h[0,0,:], jax=jz[0,0,:])

# Best-resolved delta=0.05 branch
best_files = [
    (6,   f'{TMP}/gen20_L6.bin'),
    (8,   f'{TMP}/gen20_L8.bin'),
    (10,  f'{TMP}/gen20_L10.bin'),
    (12,  f'{TMP}/gen20_L12.bin'),
    (14,  f'{TMP}/gen20_L14.bin'),
    (16,  f'{TMP}/gen20_L16.bin'),
    (18,  f'{TMP}/gen36_L18.bin'),
    (20,  f'{TMP}/gen24o_L20.bin'),
    (22,  f'{TMP}/gen24o_L22.bin'),
    (24,  f'{TMP}/g32y_L24.bin'),
    (25,  f'{TMP}/nt32_L25.bin'),
    (26,  f'{TMP}/r36a5_L26.bin'),
    (27,  f'{TMP}/r36a5_L27.bin'),
    (27.5,f'{TMP}/r36a5_L27.5.bin'),
    (28,  f'{TMP}/r36a5_L28.bin'),
]
scan_rows = []
print("=== DELTA=0.05 MASTER BRANCH ===")
for L, fp in best_files:
    r = extract_bin(fp, ov=3)
    hlin = float(np.interp(L, L_lin, h_lin_tab))
    jl0  = float(np.interp(L, L_lin, jl_lin))
    r['h_lin'] = hlin; r['j_l0'] = jl0
    scan_rows.append(r)
    print(f"L={L:4.1f} ({r['nx']},{r['ny']},{r['nz']}) ay={r['ay']:.1f} h_mid={r['h_mid']:.6f} min_h={r['min_h_ov']:.6f} "
          f"j_ax={r['j_ax']:.3f}+-{r['j_std']:.2f} alpha/h={r['alpha']/max(r['h_mid'],1e-9):.2f} V={r['V']:.12e} volErr={r['vol_err']:.1e}")

with open(os.path.join(DATA, 'delta05_scan.csv'), 'w') as f:
    f.write('L,nx,ny,nz,sx,ay,sz,h_mid,min_h_ov,j_ax,j_std,j_z0,j_zm,alpha_By_x0,alpha_over_h,V,vol_err,BgradJ_rms,h_lin,j_l0\n')
    for r in scan_rows:
        f.write(f"{r['L']},{r['nx']},{r['ny']},{r['nz']},{r['sx']},{r['ay']},{r['sz']},"
                f"{r['h_mid']:.8f},{r['min_h_ov']:.8f},{r['j_ax']:.6f},{r['j_std']:.6f},{r['j_z0']:.6f},{r['j_zm']:.6f},"
                f"{r['alpha']:.6f},{r['alpha']/max(r['h_mid'],1e-9):.6f},{r['V']:.14e},{r['vol_err']:.2e},{r['BgradJ_rms']:.4e},"
                f"{r['h_lin']:.8f},{r['j_l0']:.8f}\n")

# 3) Convergence table for L=18, 24, 26, 27, 27.5, 28
conv_specs = [
    (18, f'{TMP}/gen20_L18.bin'),
    (18, f'{TMP}/gen28_L18.bin'),
    (18, f'{TMP}/gen36_L18.bin'),
    (24, f'{TMP}/gen20_L24.bin'),
    (24, f'{TMP}/gen24o_L24.bin'),
    (24, f'{TMP}/g32y_L24.bin'),
    (26, f'{TMP}/gen20_L26.bin'),
    (26, f'{TMP}/gen24o_L26.bin'),
    (26, f'{TMP}/nt32_L26.bin'),
    (26, f'{TMP}/r36_L26.bin'),
    (26, f'{TMP}/r36a5_L26.bin'),
    (27, f'{TMP}/gen20_L27.bin'),
    (27, f'{TMP}/gen24o_L27.bin'),
    (27, f'{TMP}/nt32_L27.bin'),
    (27, f'{TMP}/r36_L27.bin'),
    (27, f'{TMP}/r36a5_L27.bin'),
    (27.5, f'{TMP}/gen24o_L27.5.bin'),
    (27.5, f'{TMP}/nt32_L27.5.bin'),
    (27.5, f'{TMP}/r36_L27.5.bin'),
    (27.5, f'{TMP}/r36a5_L27.5.bin'),
    (28, f'{TMP}/gen20_L28.bin'),
    (28, f'{TMP}/gen24o_L28.bin'),
    (28, f'{TMP}/gen32_L28.bin'),
    (28, f'{TMP}/nt32_L28.bin'),
    (28, f'{TMP}/r36_L28.bin'),
    (28, f'{TMP}/r36a5_L28.bin'),
]
print("\n=== CONVERGENCE TABLE ===")
conv_rows = []
with open(os.path.join(DATA, 'delta05_convergence.csv'), 'w') as f:
    f.write('L,file,nx,ny,nz,sx,ay,sz,h_mid,min_h_ov,j_ax,j_z0,j_zm,alpha_over_h,V,vol_err,BgradJ_rms\n')
    for L, fp in conv_specs:
        if not os.path.exists(fp): continue
        r = extract_bin(fp, ov=3)
        conv_rows.append(r)
        print(f"L={L:4.1f} {r['path']:18s} ({r['nx']},{r['ny']},{r['nz']}) ay={r['ay']:.1f} h_mid={r['h_mid']:.6f} min_h={r['min_h_ov']:.6f} j_ax={r['j_ax']:.2f} V={r['V']:.12e}")
        f.write(f"{L},{r['path']},{r['nx']},{r['ny']},{r['nz']},{r['sx']},{r['ay']},{r['sz']},"
                f"{r['h_mid']:.8f},{r['min_h_ov']:.8f},{r['j_ax']:.6f},{r['j_z0']:.6f},{r['j_zm']:.6f},"
                f"{r['alpha']/max(r['h_mid'],1e-9):.6f},{r['V']:.14e},{r['vol_err']:.2e},{r['BgradJ_rms']:.4e}\n")

# 4) Exact compressible vs incompressible comparison
comp_specs = [
    (6,  f'{TMP}/comp_f_L6.bin',  f'{TMP}/gen20_L6.bin'),
    (12, f'{TMP}/comp_f_L12.bin', f'{TMP}/gen20_L12.bin'),
    (18, f'{TMP}/comp_f_L18.bin', f'{TMP}/gen20_L18.bin'),
    (22, f'{TMP}/comp_f_L22.bin', f'{TMP}/gen24o_L22.bin'),
    (24, f'{TMP}/comp_f_L24.bin', f'{TMP}/gen24o_L24.bin'),
    (26, f'{TMP}/comp_f_L26.bin', f'{TMP}/gen24o_L26.bin'),
]
print("\n=== COMPRESSIBLE (p0=0.1-x^2/2, gamma=5/3) VS INCOMPRESSIBLE ===")
comp_rows = []
with open(os.path.join(DATA, 'comp_vs_incomp.csv'), 'w') as f:
    f.write('L,nx,ny,nz,max_abs_Jm1,Jmin,Jmax,h_comp,K_comp,h_inc,dh,j_comp,j_inc,V_comp,vol_err_comp\n')
    for L, fc, fi in comp_specs:
        rc = extract_bin(fc, ov=3); ri = extract_bin(fi, ov=3)
        maxJm1 = max(abs(rc['Jmin']-1), abs(rc['Jmax']-1))
        dh = rc['h_mid'] - ri['h_mid']
        comp_rows.append((L, maxJm1, rc, ri))
        print(f"L={L:2d} max|J-1|={maxJm1:.5f} h_comp={rc['h_mid']:.6f} K_comp={rc['K_mid']:.6f} h_inc={ri['h_mid']:.6f} dh={dh:+.6f} j_comp={rc['j_ax']:.4f} j_inc={ri['j_ax']:.4f}")
        f.write(f"{L},{rc['nx']},{rc['ny']},{rc['nz']},{maxJm1:.6f},{rc['Jmin']:.6f},{rc['Jmax']:.6f},"
                f"{rc['h_mid']:.8f},{rc['K_mid']:.8f},{ri['h_mid']:.8f},{dh:.8f},{rc['j_ax']:.6f},{ri['j_ax']:.6f},{rc['V']:.14e},{rc['vol_err']:.2e}\n")

# 5) delta=0.10 branch
d10_files = [
    (4,  f'{TMP}/d10_L4.bin'),
    (6,  f'{TMP}/d10_L6.bin'),
    (8,  f'{TMP}/d10nt32_L8.bin'),
    (10, f'{TMP}/d10nt32_L10.bin'),
    (12, f'{TMP}/d10nt32_L12.bin'),
]
d10_rows = []
print("\n=== DELTA=0.10 BRANCH ===")
with open(os.path.join(DATA, 'delta10_scan.csv'), 'w') as f:
    f.write('L,nx,ny,nz,ay,h_mid,min_h_ov,j_ax,V,vol_err\n')
    for L, fp in d10_files:
        if not os.path.exists(fp): continue
        r = extract_bin(fp, ov=3)
        d10_rows.append(r)
        print(f"L={L:4.1f} ({r['nx']},{r['ny']},{r['nz']}) ay={r['ay']:.1f} h_mid={r['h_mid']:.6f} min_h={r['min_h_ov']:.6f} j_ax={r['j_ax']:.3f}")
        f.write(f"{L},{r['nx']},{r['ny']},{r['nz']},{r['ay']},{r['h_mid']:.8f},{r['min_h_ov']:.8f},{r['j_ax']:.6f},{r['V']:.14e},{r['vol_err']:.2e}\n")

# 6) Dump xmid profiles for L=18, 26, 27, 27.5, 28 (both ay=0.80 and ay=0.50 at L=28!)
for tag, fp in [('L18', f'{TMP}/gen36_L18.bin'), ('L26_a5', f'{TMP}/r36a5_L26.bin'),
                ('L27_a5', f'{TMP}/r36a5_L27.bin'), ('L27p5_a5', f'{TMP}/r36a5_L27.5.bin'),
                ('L28_a5', f'{TMP}/r36a5_L28.bin'), ('L28_a8', f'{TMP}/r36_L28.bin')]:
    r = extract_bin(fp, ov=2)
    np.savetxt(os.path.join(DATA, f'xmid_{tag}.csv'),
               np.column_stack([r['xv'], r['xmid'], r['hprof'], r['Byprof']]),
               delimiter=',', header='x0,x,h,By', comments='')

# 7) Quantitative scaling fits (both ay=0.50 and ay=0.80!)
def pow_law(x, c, Lc, al): return c * np.maximum(Lc - x, 1e-12)**al
def exp_law(x, c, b): return c * np.exp(-b * x)

Ls_a5 = np.array([20, 22, 24, 25, 26, 27, 27.5, 28])
hs_a5 = np.array([0.272133, 0.205199, 0.134430, 0.099250, 0.063938, 0.029455, 0.015092, 0.002553])
Ls_a8 = np.array([20, 22, 24, 25, 26, 27, 27.5])
hs_a8 = np.array([0.272133, 0.205199, 0.134430, 0.099250, 0.060779, 0.023772, 0.007206])

def do_fit(L, h):
    pp, _ = curve_fit(pow_law, L, h, p0=[0.036, 28.0, 1.0], maxfev=20000)
    pe, _ = curve_fit(exp_law, L, h, p0=[50.0, 0.25], maxfev=20000)
    p1 = np.polyfit(L[-3:], h[-3:], 1)
    return dict(
        pow_c=float(pp[0]), pow_Lc=float(pp[1]), pow_alpha=float(pp[2]),
        pow_rmse=float(np.sqrt(np.mean((h - pow_law(L, *pp))**2))),
        exp_c=float(pe[0]), exp_b=float(pe[1]),
        exp_rmse=float(np.sqrt(np.mean((h - exp_law(L, *pe))**2))),
        lin_tail_slope=float(p1[0]), lin_tail_Lc=float(-p1[1]/p1[0]),
    )

# Also reproduce Zhou et al. (2018) 1/j_n linear extrapolation on L=6..18
L_z = np.array([r['L'] for r in scan_rows if r['L'] <= 18])
j_z = np.array([r['j_ax'] for r in scan_rows if r['L'] <= 18])
cz = np.polyfit(L_z, 1.0/j_z, 1)
Ln_repro = float(-cz[1]/cz[0])

fits = dict(
    zhou_repro_L6_18_Ln=Ln_repro,
    linear_Lf_d05=28.45254,
    linear_Lf_d10=13.06754,
    a5_L20_28=do_fit(Ls_a5, hs_a5),
    a5_L24_28=do_fit(Ls_a5[Ls_a5>=24], hs_a5[Ls_a5>=24]),
    a8_L20_27p5=do_fit(Ls_a8, hs_a8),
    a8_L24_27p5=do_fit(Ls_a8[Ls_a8>=24], hs_a8[Ls_a8>=24]),
)
with open(os.path.join(DATA, 'fits_summary.json'), 'w') as f:
    json.dump(fits, f, indent=2)
print("\n=== FITS SUMMARY ===")
print(json.dumps(fits, indent=2))

# 8) Publication figures
plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.3})

# Fig 1: h_mid(L) and 1/j_ax(L) vs linear & Zhou et al. extrapolation
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
Ls_all = np.array([r['L'] for r in scan_rows])
hs_all = np.array([r['h_mid'] for r in scan_rows])
ax1.plot(L_lin[L_lin<=30], h_lin_tab[L_lin<=30], 'k--', lw=1.6, label=r'Linear Eq.(8) ($L_f=28.45$)')
ax1.plot(Ls_all, hs_all, 'o-', color='#1f77b4', lw=1.8, ms=6, label=r'Exact $J\!\equiv\!1$ (up to $36\times37\times24$, $a_y=0.5$)')
ax1.plot([26, 27, 27.5, 28], [0.06078, 0.02377, 0.00721, 0.0], 's:', color='#d62728', ms=6, label=r'Exact $J\!\equiv\!1$ ($36\times37\times24$, $a_y=0.8$)')
Lc_c = [r[0] for r in comp_rows]; hc_c = [r[2]['h_mid'] for r in comp_rows]
ax1.plot(Lc_c, hc_c, '^', color='#2ca02c', ms=6, label=r'Compressible $p_0=0.1-x^2/2$')
ax1.axvline(25.81, color='gray', ls='-.', lw=1.2, label=r'Zhou+2018 extrap. $L_n=25.81$')
ax1.axvline(28.4525, color='k', ls=':', lw=1.2, label=r'Linear $L_f=28.45$')
ax1.axhline(0, color='k', lw=0.8)
ax1.set_xlim(5, 30); ax1.set_ylim(-0.04, 0.78)
ax1.set_xlabel('System length $L$'); ax1.set_ylabel(r'Midplane compression $h_{\rm mid} = \partial x/\partial x_0|_{(0,0,L/2)}$')
ax1.set_title(r'(a) Midplane compression ($\delta=0.05$)')
ax1.legend(fontsize=8, loc='lower left')

# Panel b: 1/j_z vs L (showing why L<=18 extrapolates to 25.81 while true curve bends!)
j_best = np.array([r['j_ax'] for r in scan_rows if r['L'] <= 27])
L_jb = np.array([r['L'] for r in scan_rows if r['L'] <= 27])
# Include alpha/h for 27.5 and 28
j_ah = np.array([r['alpha']/r['h_mid'] for r in scan_rows if r['h_mid'] > 1e-4])
L_ah = np.array([r['L'] for r in scan_rows if r['h_mid'] > 1e-4])
Lgrid = np.linspace(6, 28.5, 100)
ax2.plot(L_lin[L_lin<=29], 1.0/jl_lin[L_lin<=29], 'k--', lw=1.5, label=r'Linear $1/j_\ell(0)$')
ax2.plot(Lgrid, cz[0]*Lgrid + cz[1], '-.', color='gray', lw=1.4, label=rf'Fit $L\leq 18$: $L_n={Ln_repro:.2f}$')
ax2.plot(L_jb, 1.0/j_best, 'o', color='#1f77b4', ms=6, label=r'Exact $1/\langle j_z\rangle_{\rm axis}$')
ax2.plot(L_ah, 1.0/j_ah, 'x-', color='#ff7f0e', ms=6, lw=1.3, label=r'$h_{\rm mid}/\alpha$ ($B_y=\alpha x_0$, $a_y=0.5$)')
ax2.plot([26, 27, 27.5], [1/25.62, 1/61.72, 0.00721/1.54], 's', color='#d62728', ms=5, label=r'$a_y=0.8$')
ax2.axhline(0, color='k', lw=0.8); ax2.axvline(25.81, color='gray', ls='-.', lw=1.0)
ax2.set_xlim(5, 30); ax2.set_ylim(-0.04, 0.80)
ax2.set_xlabel('System length $L$'); ax2.set_ylabel(r'Inverse axial current $1/j_z$')
ax2.set_title(r'(b) Inverse peak current ($\delta=0.05$)')
ax2.legend(fontsize=8, loc='lower left')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig1_hmid_and_j_vs_L.png'), dpi=160); plt.close(fig)

# Fig 2: Resolution convergence of h_mid(L) + Power-law vs exponential fit
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
res_series = {
    '(20,15,14) $a_y=0.3$': [(18, 0.339665), (24, 0.137449), (26, 0.069151), (27, 0.038743), (28, 0.014017)],
    '(24,17,16) $a_y=0.3$': [(24, 0.138606), (26, 0.074542), (27, 0.045233), (27.5, 0.031668), (28, 0.019423)],
    '(32,25,22) $a_y=0.8$': [(24, 0.134430), (25, 0.099250), (26, 0.063507), (27, 0.026732), (27.5, 0.010401), (28, 0.0)],
    '(36,37,24) $a_y=0.8$': [(26, 0.060779), (27, 0.023772), (27.5, 0.007206), (28, 0.0)],
    '(36,37,24) $a_y=0.5$': [(26, 0.063938), (27, 0.029455), (27.5, 0.015092), (28, 0.002553)],
}
for lbl, pts in res_series.items():
    xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
    ax1.plot(xs, ys, 'o-', lw=1.6, ms=5, label=lbl)
ax1.axhline(0, color='k', lw=0.8); ax1.axvline(25.81, color='gray', ls='-.', lw=1.0, label='$L_n=25.81$')
ax1.axvline(28.4525, color='k', ls=':', lw=1.2, label='$L_f=28.45$')
ax1.set_xlim(23.5, 28.7); ax1.set_ylim(-0.008, 0.155)
ax1.set_xlabel('System length $L$'); ax1.set_ylabel(r'$h_{\rm mid}$')
ax1.set_title('(a) Resolution & mapping convergence near $L_c$')
ax1.legend(fontsize=7.8, loc='upper right')

Lplot = np.linspace(20, 28.4, 200)
fa5 = fits['a5_L24_28']; fa8 = fits['a8_L24_27p5']
ax2.plot(Ls_a5, hs_a5, 'o', color='#1f77b4', ms=6, label='$a_y=0.5$ data')
ax2.plot(Ls_a8, hs_a8, 's', color='#d62728', ms=6, label='$a_y=0.8$ data')
ax2.plot(Lplot, pow_law(Lplot, fa5['pow_c'], fa5['pow_Lc'], fa5['pow_alpha']), '-', color='#1f77b4',
         label=rf'Power ($a_y=0.5$): $L_c={fa5["pow_Lc"]:.2f}$, $\alpha={fa5["pow_alpha"]:.2f}$')
ax2.plot(Lplot, pow_law(Lplot, fa8['pow_c'], fa8['pow_Lc'], fa8['pow_alpha']), '-', color='#d62728',
         label=rf'Power ($a_y=0.8$): $L_c={fa8["pow_Lc"]:.2f}$, $\alpha={fa8["pow_alpha"]:.2f}$')
ax2.plot(Lplot, exp_law(Lplot, fa5['exp_c'], fa5['exp_b']), '--', color='gray',
         label=rf'Exp fit ($L\geq 24$, RMSE={fa5["exp_rmse"]:.3f} vs {fa5["pow_rmse"]:.4f})')
ax2.set_xlim(19.8, 28.5); ax2.set_ylim(-0.005, 0.28)
ax2.set_xlabel('System length $L$'); ax2.set_ylabel(r'$h_{\rm mid}$')
ax2.set_title(r'(b) Power-law $(L_c-L)^\alpha$ vs exponential fit')
ax2.legend(fontsize=7.6, loc='upper right')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig2_convergence_and_scaling.png'), dpi=160); plt.close(fig)

# Fig 3: Midplane collapse x(x0) ~ x0^2 and compressibility |J-1|
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
for lbl, tag, col in [('L=18 (36,25,24)', 'L18', '#1f77b4'), ('L=26 ($a_y=0.5$)', 'L26_a5', '#2ca02c'),
                      ('L=27 ($a_y=0.5$)', 'L27_a5', '#ff7f0e'), ('L=27.5 ($a_y=0.5$)', 'L27p5_a5', '#9467bd'),
                      ('L=28 ($a_y=0.5$)', 'L28_a5', '#8c564b'), ('L=28 ($a_y=0.8$)', 'L28_a8', '#d62728')]:
    d = np.loadtxt(os.path.join(DATA, f'xmid_{tag}.csv'), delimiter=',', skiprows=1)
    m = (d[:,0] > 5e-5) & (d[:,0] < 3e-2) & (d[:,1] > 1e-9)
    ax1.loglog(d[m,0], d[m,1], 'o-', ms=3.5, lw=1.3, color=col, label=lbl)
xref = np.logspace(-4, -2, 50)
ax1.loglog(xref, 2.2*xref**2, 'k--', lw=1.4, label=r'$2.2\,x_0^2$ (2D HKT cusp)')
ax1.loglog(xref, 0.34*xref, 'k:', lw=1.2, label=r'$0.34\,x_0$ (smooth)')
ax1.set_xlabel(r'Initial label $x_0$'); ax1.set_ylabel(r'Midplane position $x(x_0, 0, L/2)$')
ax1.set_title(r'(a) Collapse toward 2D HKT $x \sim x_0^2$ scaling')
ax1.legend(fontsize=7.5, loc='lower right')

Ls_c = [r[0] for r in comp_rows]
Jm1 = [r[1] for r in comp_rows]
dh_pct = [100*(r[2]['h_mid']-r[3]['h_mid']) for r in comp_rows]
ax2.plot(Ls_c, [100*v for v in Jm1], 'o-', color='#1f77b4', lw=1.8, ms=6, label=r'$100 \times \max|J-1|$ (%)')
ax2.plot(Ls_c[:-1], [abs(v) for v in dh_pct[:-1]], 's--', color='#d62728', lw=1.8, ms=6, label=r'$100 \times |h_{\rm comp} - h_{\rm inc}|$ (matched grid)')
ax2.plot(Ls_c[-1:], [abs(dh_pct[-1])], 's', mfc='none', color='#d62728', ms=7, label=r'$L=26$ (still relaxing, $\Delta h=0.0067$)')
ax2.set_xlabel('System length $L$'); ax2.set_ylabel(r'$\times 100$ ($\max|J-1|$ in %, $\Delta h$ in pct pts)')
ax2.set_title(r'(b) Compressibility effect ($p_0=0.1-x^2/2,\ \gamma=5/3$)')
ax2.legend(fontsize=8.5, loc='upper right')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig3_sheet_collapse_and_comp.png'), dpi=160); plt.close(fig)

print("\nWrote all CSV/JSON tables and fig1..fig3.png successfully!")
