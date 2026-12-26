#!/usr/bin/env python3
"""
Generate summary tables and publication figures for PC-003247:
  - figures/fig1_inf_d_anatomy.png: Exact d->inf Brownian HS DMFT vs unprojected & MCT kernels + high-d scaling/step profile
  - figures/fig2_finite_d_anatomy.png: d=3,4,5,6 time-dependent Mori-Zwanzig memory kernels & correlators
  - figures/fig3_dimensional_crossover.png: Dimensional evolution d=3,4,5,6 -> inf of static/dynamic cancellation,
    projected-dynamics suppression, net MCT/exact ratio, and contact-bond pair correlation R_par, R_perp!
"""
import os, json, math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DAT = os.path.join(BASE, "data")
FIG = os.path.join(BASE, "figures")
os.makedirs(FIG, exist_ok=True)

# 1. Figure 1: Exact d -> inf DMFT vs Mori-Zwanzig Anatomy + High-d MCT Scaling
dmft = np.loadtxt(os.path.join(DAT, "dmft_inf_d_anatomy.csv"), delimiter=",", skiprows=1)
scal = np.loadtxt(os.path.join(DAT, "mct_large_d_scaling.csv"), delimiter=",", skiprows=1)
fc200 = np.loadtxt(os.path.join(DAT, "fc_d200_glass.csv"), delimiter=",", skiprows=1)

fig, axes = plt.subplots(2, 2, figsize=(11, 8.5), dpi=150)

# (a) Exact d->inf M_DMFT(t) vs K_mct(k->0, t)[F_exact] at phi_hat = 1.0, 3.0, 4.5, 5.5
ax = axes[0, 0]
colors = {1.0: '#1f77b4', 3.0: '#2ca02c', 4.5: '#ff7f0e', 5.5: '#d62728'}
for ph, col in colors.items():
    m = np.isclose(dmft[:, 0], ph)
    t = dmft[m, 1]
    ax.loglog(t, dmft[m, 2], '-', color=col, lw=2.0, label=rf'Exact DMFT $\hat\varphi={ph:.1f}$')
    ax.loglog(t, dmft[m, 5], '--', color=col, lw=1.6)
ax.loglog([], [], 'k-', lw=2, label='Exact DMFT $M(\\hat t)$')
ax.loglog([], [], 'k--', lw=1.6, label=r'MCT $\hat K_{\mathrm{mct}}(0,\hat t)[F_{\mathrm{ex}}]$')
ax.set_xlabel(r'Scaled time $\hat t = 2 d^2 D_0 t / \sigma^2$')
ax.set_ylabel(r'Memory kernel $\hat K(0, \hat t)$')
ax.set_title(r'(a) Exact $d\to\infty$ DMFT vs. standard MCT ($\hat k \to 0$)')
ax.set_xlim(0.02, 6.0); ax.set_ylim(1e-2, 20)
ax.legend(fontsize=7.5, ncol=2, frameon=False)
ax.grid(True, alpha=0.25)

# (b) Exact d->inf Mori-Zwanzig anatomy at k_hat = 1.0, phi_hat = 4.5 (near arrest)
ax = axes[0, 1]
m = np.isclose(dmft[:, 0], 4.5)
t = dmft[m, 1]
ax.semilogx(t, dmft[m, 8], 'k-', lw=2.2, label=r'Exact $\hat K_{\mathrm{exact}}(\hat k=1,\hat t)$')
ax.semilogx(t, dmft[m, 9], 'C0--', lw=1.8, label=r'Unprojected $\hat K_{\Omega^\dagger}$')
ax.semilogx(t, dmft[m, 10], 'C3-.', lw=1.8, label=r'Standard MCT $\hat K_{\mathrm{mct}}[F_{\mathrm{ex}}]$')
ax.semilogx(t, 0.25 * dmft[m, 9], 'C2:', lw=1.8, label=r'Static-diag. $\hat K_{\mathrm{offdiag}}\approx \frac{1}{4}\hat K_{\Omega^\dagger}$')
ax.set_xlabel(r'Scaled time $\hat t$')
ax.set_ylabel(r'$\hat K(\hat k=1, \hat t)$')
ax.set_title(r'(b) $d\to\infty$ kernel anatomy at $\hat\varphi=4.5, \hat k=1$')
ax.set_xlim(0.05, 6.0); ax.set_ylim(0, 5.5)
ax.legend(fontsize=8, frameon=False)
ax.grid(True, alpha=0.25)

# (c) Ratio K_hat(k_hat, inf) / K_exact(k_hat, inf) vs x = k_hat^2 Delta_inf / 2 at exact arrest phi_d = 4.807
ax = axes[1, 0]
x = np.linspace(0.01, 6.0, 300)
Delta_d = 1.15336
phi_d = 4.80678
mech1 = phi_d * math.sqrt(Delta_d) * math.exp(-Delta_d / 4.0) / (4.0 * math.sqrt(math.pi))
ax.plot(x, np.ones_like(x), 'k-', lw=1.5, label='Exact DMFT (= 1)')
ax.plot(x, 1.0 - np.exp(-x), 'C0--', lw=2.0, label=r'Unprojected $\hat K_{\Omega^\dagger}/\hat K_{\mathrm{ex}} = 1 - e^{-x}$')
ax.plot(x, mech1 * (1.0 - np.exp(-x)) / x, 'C3-.', lw=2.0, label=r'MCT $\hat K_{\mathrm{mct}}[F_{\mathrm{ex}}]/\hat K_{\mathrm{ex}} = \mathcal{R}_1 (1-e^{-x})/x$')
ax.axhline(mech1, color='C3', ls=':', lw=1.2, label=rf'Mech. I ($1/Z$ wall loss): $\mathcal{{R}}_1={mech1:.3f}$')
ax.set_xlabel(r'$x = \hat k^2 \Delta_\infty / 2$')
ax.set_ylabel(r'Plateau kernel ratio $\hat K(\hat k,\infty)/\hat K_{\mathrm{ex}}(\hat k,\infty)$')
ax.set_title(r'(c) Exact $d\to\infty$ plateau decomposition at $\hat\varphi_d=4.807$')
ax.legend(fontsize=8, frameon=False)
ax.grid(True, alpha=0.25)

# (d) High-d scaling 2^d phi_c / d vs d (DMFT vs Gaussian MCT vs full k-dependent MCT) + inset step fc(k) at d=200
ax = axes[1, 1]
ds = scal[:, 0]
ax.loglog(ds, scal[:, 4], 'C3o-', lw=2, ms=5, label=r'Full $k$-MCT $\hat\varphi_{\mathrm{mct}}(d)\sim 0.22\,d$')
ax.loglog(ds, 0.22 * ds, 'C3:', lw=1.4, label=r'$0.22\,d$ (Ikeda-Miyazaki / Schmid-Schilling)')
ax.axhline(8.2655, color='C1', ls='--', lw=1.8, label=r'Gaussian MCT $\hat\varphi_{\mathrm{mct}}^{(G)}=\sqrt{8\pi e}=8.265$')
ax.axhline(4.8068, color='k', ls='-', lw=2.0, label=r'Exact DMFT / replica $\hat\varphi_d=4.807$')
ax.set_xlabel(r'Spatial dimension $d$')
ax.set_ylabel(r'Scaled arrest density $\hat\varphi_c = 2^d \varphi_c / d$')
ax.set_title(r'(d) Two-stage $d\to\infty$ failure: $4.807 \to 8.265 \to 0.22\,d$')
ax.legend(fontsize=7.5, loc='upper left', frameon=False)
ax.grid(True, alpha=0.25)

ins = ax.inset_axes([0.52, 0.14, 0.44, 0.38])
ins.plot(fc200[:, 1], fc200[:, 2], 'C3-', lw=1.8)
ins.axvline(0.15, color='k', ls=':', lw=1.0)
ins.set_xlim(0, 0.30); ins.set_ylim(-0.05, 1.08)
ins.set_xlabel(r'$k\sigma/d^{3/2}$', fontsize=7)
ins.set_ylabel(r'$f_c(k)$', fontsize=7)
ins.set_title(r'$d=200$ step ($\hat k_0\approx 0.15$)', fontsize=7)
ins.tick_params(labelsize=6.5)

plt.tight_layout()
plt.savefig(os.path.join(FIG, "fig1_inf_d_anatomy.png"))
plt.close()

# 2. Figure 2: Finite-d (d=3, 4, 5, 6) Time-Dependent Memory Kernels (Series H, WCA-18, N=512)
fig, axes = plt.subplots(2, 2, figsize=(11, 8.2), dpi=150)
names_H = [("H3_wca18_N512", 3), ("H4_wca18_N512", 4), ("H5_wca18_N512", 5), ("H6_wca18_N512", 6)]
for ax, (nm, d) in zip(axes.flat, names_H):
    an = np.loadtxt(os.path.join(DAT, nm + "_anatomy.csv"), delimiter=",", skiprows=1)
    with open(os.path.join(DAT, nm + "_anatomy.json")) as f: info = json.load(f)
    t = an[1:, 0] # t > 0
    ax.loglog(t, np.maximum(1e-2, an[1:, 9]), 'k-', lw=2.2, label=r'$K_{\mathrm{exact}}$')
    ax.loglog(t, np.maximum(1e-2, an[1:, 10]), 'C0--', lw=1.6, label=r'$K_{\Omega^\dagger}$ (unproj.)')
    ax.loglog(t, np.maximum(1e-2, an[1:, 12]), 'C2:', lw=2.0, label=r'$K_{\mathrm{offdiag}}^{\mathrm{orth}}$')
    ax.loglog(t, np.maximum(1e-2, an[1:, 13]), 'C3-.', lw=1.8, label=r'$K_{\mathrm{mct}}^{(2)}[F_{\mathrm{sim}}]$')
    ax.set_title(rf'$d={d}$ ($\phi_{{\mathrm{{eff}}}}={info["phi_eff"]:.3f}$, $g_{{\max}}={info["g_max"]:.2f}$, $S(k_1)={info["S_k1"]:.2f}$)')
    ax.set_xlabel(r'Time $t$')
    ax.set_ylabel(r'Memory kernel $K(k_1, t)$')
    ax.set_xlim(5e-5, t[-1]); ax.set_ylim(0.5, 8e3)
    ax.legend(fontsize=8, loc='lower left', frameon=False)
    ax.grid(True, alpha=0.25)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "fig2_finite_d_anatomy.png"))
plt.close()

# 3. Figure 3: Dimensional Crossover Synthesis (d = 3, 4, 5, 6 -> infinity)
def load_j(nm):
    p = os.path.join(DAT, nm + "_anatomy.json")
    return json.load(open(p)) if os.path.exists(p) else None

def cage_ratios(nm, tcut=0.0201):
    an = np.loadtxt(os.path.join(DAT, nm + "_anatomy.csv"), delimiter=",", skiprows=1)
    t = an[:, 0]
    m = t <= tcut
    ie = float(np.trapezoid(an[m, 9], t[m]))
    io = float(np.trapezoid(an[m, 10], t[m])) if not np.any(np.isnan(an[m, 10])) else float('nan')
    ir = float(np.trapezoid(an[m, 12], t[m]))
    im = float(np.trapezoid(an[m, 13], t[m]))
    return io / ie, (ir / io if not math.isnan(io) else float('nan')), im / ir, im / ie

H_names = [f"H{d}_wca18_N512" for d in [3, 4, 5, 6]]
HS_names = [f"HS{d}_N512" for d in [3, 4, 5, 6]]
H_list = [load_j(nm) for nm in H_names]
HS_list = [load_j(nm) for nm in HS_names]
H_c = [cage_ratios(nm) for nm in H_names]
HS_c = [cage_ratios(nm) for nm in HS_names]
dims = np.array([3, 4, 5, 6])

fig, axes = plt.subplots(2, 2, figsize=(11, 8.0), dpi=150)

# (a) Static vs dynamic off-diagonal cancellation ratios over high-SNR cage window [0, 0.02] vs d
ax = axes[0, 0]
ax.semilogy(dims, [c[1] for c in H_c], 'C2o-', lw=2, ms=7, label=r'Static diag.: $\int_0^{0.02} K_{\mathrm{offdiag}}^{\mathrm{orth}}/\int_0^{0.02} K_{\Omega^\dagger}$ (WCA-18 H)')
ax.semilogy(dims, [x['K0_orth']/x['K0_Om'] for x in H_list], 'C2d:', lw=1.6, ms=6, label=r'Equal-time static: $K_{\mathrm{offdiag}}^{\mathrm{orth}}(0)/K_{\Omega^\dagger}(0)$')
ax.semilogy(dims, [c[2] for c in H_c], 'C3s-', lw=2, ms=7, label=r'Dynamic diag.: $\int_0^{0.02} K_{\mathrm{mct}}/\int_0^{0.02} K_{\mathrm{offdiag}}^{\mathrm{orth}}$ (WCA-18 H)')
ax.semilogy(dims, [c[2] for c in HS_c], 'C3^--', lw=1.6, ms=6, label=r'Dynamic diag.: $\int_0^{0.02} K_{\mathrm{mct}}/\int_0^{0.02} K_{\mathrm{offdiag}}^{\mathrm{orth}}$ (Exact HS)')
ax.axhline(1.0, color='k', ls=':', lw=1)
ax.axhline(0.25, color='C2', ls=':', lw=1.2, label=r'$d\to\infty$ static limit: $1/4$')
ax.axhline(2.0, color='C3', ls=':', lw=1.2, label=r'$d\to\infty$ dynamic limit: $2.0$')
ax.set_xticks([3, 4, 5, 6]); ax.set_xlabel('Dimension $d$'); ax.set_ylabel('Kernel ratio')
ax.set_title('(a) Static vs. dynamic off-diagonal cancellation fades with $d$')
ax.set_ylim(0.14, 7.0)
ax.legend(fontsize=6.6, frameon=False, loc='lower left'); ax.grid(True, alpha=0.25)

# (b) Net MCT / exact ratio and Projected-dynamics ratio vs d
ax = axes[0, 1]
ax.plot(dims, [c[3] for c in H_c], 'C3o-', lw=2, ms=7, label=r'$\int_0^{0.02} K_{\mathrm{mct}}/\int_0^{0.02} K_{\mathrm{ex}}$ (WCA-18 H)')
ax.plot(dims, [c[3] for c in HS_c], 'C3^--', lw=1.6, ms=6, label=r'$\int_0^{0.02} K_{\mathrm{mct}}/\int_0^{0.02} K_{\mathrm{ex}}$ (Exact HS)')
ax.plot(dims, [c[0] for c in H_c], 'C0s-', lw=2, ms=7, label=r'$\int_0^{0.02} K_{\Omega^\dagger}/\int_0^{0.02} K_{\mathrm{ex}}$ (unproj. WCA-18 H)')
ax.axhline(1.0, color='k', ls=':', lw=1)
ax.axhline(0.488, color='C3', ls=':', lw=1.3, label=r'$d\to\infty$ ($\hat\varphi=4.5, \hat k=1$): $K_{\mathrm{mct}}/K_{\mathrm{ex}}=0.488$')
ax.axhline(0.270, color='C0', ls=':', lw=1.3, label=r'$d\to\infty$ ($\hat\varphi=4.5, \hat k=1$): $K_{\Omega^\dagger}/K_{\mathrm{ex}}=0.270$')
ax.set_xticks([3, 4, 5, 6]); ax.set_xlabel('Dimension $d$'); ax.set_ylabel('Ratio to exact kernel')
ax.set_title(r'(b) Approach from 3D overestimation toward high-$d$ deficit')
ax.set_ylim(0.1, 1.8)
ax.legend(fontsize=7.3, frameon=False); ax.grid(True, alpha=0.25)

# (c) Contact-bond pair factorization ratios R_par and R_perp vs d
ax = axes[1, 0]
ax.plot(dims, [x['R_par_at_1e'] for x in H_list], 'C1o-', lw=2, ms=7, label=r'$R_\parallel(F_s=1/e)$ (WCA-18 H)')
ax.plot(dims, [x['R_par_at_1e'] for x in HS_list], 'C1^--', lw=1.6, ms=6, label=r'$R_\parallel(F_s=1/e)$ (Exact HS)')
ax.plot(dims, [x['R_perp_at_1e'] for x in H_list], 'C0s-', lw=2, ms=7, label=r'$R_\perp(F_s=1/e)$ (WCA-18 H)')
ax.plot(dims, [x['R_perp_at_1e'] for x in HS_list], 'C0v--', lw=1.6, ms=6, label=r'$R_\perp(F_s=1/e)$ (Exact HS)')
ax.axhline(1.0, color='k', ls=':', lw=1, label='Factorized ($R=1$)')
ax.set_xticks([3, 4, 5, 6]); ax.set_xlabel('Dimension $d$'); ax.set_ylabel(r'Pair factorization ratio $R = \mathrm{Re}\,\phi_2 / F_s^2$')
ax.set_title(r'(c) Contact-bond correlation $R_\parallel, R_\perp$ vs. dimension $d$')
ax.legend(fontsize=7.5, frameon=False); ax.grid(True, alpha=0.25)

# (d) Steepness convergence in d=3 (n = 6, 12, 18, 36 -> exact HS) at phi_eff = 0.475
ax = axes[1, 1]
st_names = ["H3_wca6_N512", "H3_wca12_N512", "H3_wca18_N512", "H3_wca36_N512", "HS3_N512"]
st_list = [load_j(nm) for nm in st_names]
inv_n = [1/6, 1/12, 1/18, 1/36, 0.0]
ax.plot(inv_n, [x['g_max'] for x in st_list], 'C0o-', lw=2, ms=7, label=r'Contact peak $g_{\max}$ (CS: $5.28$)')
ax.plot(inv_n, [x['R_par_at_1e'] for x in st_list], 'C1s-', lw=2, ms=7, label=r'Bond $R_\parallel(F_s=1/e)$')
ax.plot(inv_n, [x['ratio_mct_over_ex'] for x in st_list], 'C3^-', lw=2, ms=7, label=r'$\int K_{\mathrm{mct}}/\int K_{\mathrm{ex}}$')
ax.axvline(0.0, color='k', ls=':', lw=1)
ax.set_xlabel(r'Inverse potential steepness $1/n$ ($0 =$ exact HS)')
ax.set_ylabel('Observable value')
ax.set_title(r'(d) Steepness WCA-$n \to$ HS ($d=3, \phi_{\mathrm{eff}}=0.475$)', fontsize=10.5)
ax.legend(fontsize=8, frameon=False); ax.grid(True, alpha=0.25)

plt.tight_layout()
plt.savefig(os.path.join(FIG, "fig3_dimensional_crossover.png"))
plt.close()
print("All 3 figures saved successfully in", FIG)
