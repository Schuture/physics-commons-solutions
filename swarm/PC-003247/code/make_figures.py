#!/usr/bin/env python3
"""
Generate publication figures for PC-003247 (revised):
  - figures/fig1_inf_d_anatomy.png: Exact d->inf Brownian HS DMFT vs unprojected & MCT kernels + high-d scaling/step profile
  - figures/fig2_finite_d_anatomy.png: Seed-averaged high-SNR d=3,4,5,6 time-dependent Mori-Zwanzig memory kernels vs matched t_hat = 2 d^2 t
  - figures/fig3_dimensional_crossover.png: Dimensional evolution d=3,4,5,6 -> inf with independent-seed SEM error bars,
    system-size comparison (N=512 vs N=1024 vs HS), matched t_hat windows, and heuristic vs exact d->inf references.
"""
import os, json, math, glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DAT = os.path.join(BASE, "data")
REP = os.path.join(DAT, "replicates")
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
ax.semilogx(t, 0.25 * dmft[m, 9], 'C2:', lw=1.8, label=r'Contact-layer heur. $\frac{1}{4}\hat K_{\Omega^\dagger}$')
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

# 2. Figure 2: Seed-averaged High-SNR Finite-d (d=3, 4, 5, 6) Time-Dependent Memory Kernels vs matched t_hat = 2 d^2 t
fig, axes = plt.subplots(2, 2, figsize=(11, 8.2), dpi=150)
for ax, d in zip(axes.flat, [3, 4, 5, 6]):
    rep_files = sorted(glob.glob(os.path.join(REP, f"H{d}_wca18_N512_s*_anatomy.csv")))
    if rep_files:
        arrs = [np.loadtxt(fp, delimiter=",", skiprows=1) for fp in rep_files]
        an = np.mean(arrs, axis=0)
        infos = [json.load(open(fp.replace("_anatomy.csv", "_anatomy.json"))) for fp in rep_files]
        phi_eff = np.mean([x["phi_eff"] for x in infos])
        g_max = np.mean([x["g_max"] for x in infos])
        S_k1 = np.mean([x["S_k1"] for x in infos])
    else:
        an = np.loadtxt(os.path.join(DAT, f"H{d}_wca18_N512_anatomy.csv"), delimiter=",", skiprows=1)
        info = json.load(open(os.path.join(DAT, f"H{d}_wca18_N512_anatomy.json")))
        phi_eff, g_max, S_k1 = info["phi_eff"], info["g_max"], info["S_k1"]
    th = 2.0 * d * d * an[1:, 0]
    ax.loglog(th, np.maximum(1e-1, an[1:, 9]), 'k-', lw=2.2, label=r'$K_{\mathrm{exact}}$')
    ax.loglog(th, np.maximum(1e-1, an[1:, 10]), 'C0--', lw=1.8, label=r'$K_{\Omega^\dagger}$ (unproj.)')
    ax.loglog(th, np.maximum(1e-1, an[1:, 12]), 'C2:', lw=2.2, label=r'$K_{\mathrm{offdiag}}^{\mathrm{orth}}$')
    ax.loglog(th, np.maximum(1e-1, an[1:, 13]), 'C3-.', lw=2.0, label=r'$K_{\mathrm{mct}}^{(2)}[F_{\mathrm{sim}}]$')
    ax.axvline(0.36, color='gray', ls=':', lw=0.9, alpha=0.7)
    ax.axvline(1.44, color='gray', ls='--', lw=0.9, alpha=0.7)
    ax.set_title(rf'$d={d}$ (5-seed avg, $\phi_{{\mathrm{{eff}}}}={phi_eff:.3f}$, $g_{{\max}}={g_max:.2f}$, $S(k_1)={S_k1:.2f}$)')
    ax.set_xlabel(r'Scaled time $\hat t = 2 d^2 D_0 t / \sigma^2$')
    ax.set_ylabel(r'Memory kernel $K(k_1, t)$')
    ax.set_xlim(1e-3, 1.6); ax.set_ylim(2.0, 6e3)
    ax.legend(fontsize=8, loc='lower left', frameon=False)
    ax.grid(True, alpha=0.25)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "fig2_finite_d_anatomy.png"))
plt.close()

# 3. Figure 3: Dimensional Crossover Synthesis (d = 3, 4, 5, 6 -> infinity) with Replicate SEM Error Bars
rep_sum = json.load(open(os.path.join(DAT, "replicates_summary.json")))
def get_series(group):
    sub = sorted([r for r in rep_sum if r["group"] == group], key=lambda x: x["d"])
    return sub

S512 = get_series("WCA18_H_N512")
S1024 = get_series("WCA18_H_N1024")
SHS = get_series("HS_N512")
dims = np.array([3, 4, 5, 6])

fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.4), dpi=150)

# (a) Static vs dynamic off-diagonal ratios over matched window t_hat <= 1.44 vs d
ax = axes[0, 0]
ax.set_yscale('log')
ax.errorbar(dims - 0.06, [r['th144_orth_Om_mean'] for r in S512], yerr=[r['th144_orth_Om_sem'] for r in S512],
            fmt='C2o-', lw=1.8, ms=6, capsize=3, label=r'Static $\int K_{\mathrm{orth}}/\int K_{\Omega^\dagger}$ ($N=512$, $\hat t\leq 1.44$)')
ax.errorbar(dims, [r['K0_orth_over_Om_mean'] for r in S512], yerr=[r['K0_orth_over_Om_sem'] for r in S512],
            fmt='C2d:', lw=1.6, ms=6, capsize=3, label=r'Equal-time $K_{\mathrm{orth}}(0)/K_{\Omega^\dagger}(0)$ ($N=512$)')
ax.errorbar(dims + 0.06, [r['K0_orth_over_Om_mean'] for r in S1024], yerr=[r['K0_orth_over_Om_sem'] for r in S1024],
            fmt='C2s--', lw=1.3, ms=5, mfc='white', capsize=3, label=r'Equal-time $K_{\mathrm{orth}}(0)/K_{\Omega^\dagger}(0)$ ($N=1024$)')
ax.errorbar(dims - 0.06, [r['th144_mct_orth_mean'] for r in S512], yerr=[r['th144_mct_orth_sem'] for r in S512],
            fmt='C3o-', lw=1.8, ms=6, capsize=3, label=r'Dynamic $\int K_{\mathrm{mct}}/\int K_{\mathrm{orth}}$ ($N=512$, $\hat t\leq 1.44$)')
ax.errorbar(dims + 0.06, [r['th144_mct_orth_mean'] for r in S1024], yerr=[r['th144_mct_orth_sem'] for r in S1024],
            fmt='C3s--', lw=1.5, ms=5, mfc='white', capsize=3, label=r'Dynamic $\int K_{\mathrm{mct}}/\int K_{\mathrm{orth}}$ ($N=1024$, $\hat t\leq 1.44$)')
ax.errorbar(dims, [r['th144_mct_orth_mean'] for r in SHS], yerr=[r['th144_mct_orth_sem'] for r in SHS],
            fmt='C3^:', lw=1.4, ms=5, capsize=3, label=r'Dynamic $\int K_{\mathrm{mct}}/\int K_{\mathrm{orth}}$ (Exact HS, $\hat t\leq 1.44$)')
ax.axhline(1.0, color='k', ls=':', lw=1)
ax.axhline(0.25, color='C2', ls=':', lw=1.2, label=r'Heur. $d\to\infty$ static ($\sim 0.25$)')
ax.axhline(7.31, color='C3', ls=':', lw=1.2, label=r'Heur. $d\to\infty$ dynamic ($\sim 7.3$, $\hat t\leq 1.44$)')
ax.set_xticks([3, 4, 5, 6]); ax.set_xlabel('Dimension $d$'); ax.set_ylabel('Kernel ratio')
ax.set_title(r'(a) Static vs. dynamic ratios ($\hat t \leq 1.44$, mean $\pm$ SEM)')
ax.set_ylim(0.08, 12.5)
ax.legend(fontsize=5.8, frameon=True, facecolor='white', framealpha=0.88, edgecolor='none', loc='lower center', ncol=2); ax.grid(True, alpha=0.25)

# (b) Net MCT / exact ratio over matched t_hat windows (0.36 and 1.44) across N=512, N=1024, Exact HS + Projected-dynamics ratio
ax = axes[0, 1]
ax.errorbar(dims - 0.08, [r['th036_mct_ex_mean'] for r in S512], yerr=[r['th036_mct_ex_sem'] for r in S512],
            fmt='C3o-', lw=1.8, ms=6, capsize=3, label=r'MCT/exact ($N=512$, $\hat t\leq 0.36$)')
ax.errorbar(dims + 0.08, [r['th036_mct_ex_mean'] for r in S1024], yerr=[r['th036_mct_ex_sem'] for r in S1024],
            fmt='C3s--', lw=1.5, ms=5, mfc='white', capsize=3, label=r'MCT/exact ($N=1024$, $\hat t\leq 0.36$)')
ax.errorbar(dims, [r['th036_mct_ex_mean'] for r in SHS], yerr=[r['th036_mct_ex_sem'] for r in SHS],
            fmt='C1^:', lw=1.6, ms=6, capsize=3, label=r'MCT/exact (Exact HS, $\hat t\leq 0.36$)')
ax.errorbar(dims + 0.14, [r['th144_mct_ex_mean'] for r in S1024], yerr=[r['th144_mct_ex_sem'] for r in S1024],
            fmt='C4D-.', lw=1.3, ms=5, mfc='white', capsize=3, label=r'MCT/exact ($N=1024$, $\hat t\leq 1.44$)')
ax.errorbar(dims - 0.04, [r['th144_Om_ex_mean'] for r in S512], yerr=[r['th144_Om_ex_sem'] for r in S512],
            fmt='C0o-', lw=1.8, ms=6, capsize=3, label=r'Unproj./exact ($N=512$, $\hat t\leq 1.44$)')
ax.axhline(1.0, color='k', ls=':', lw=1)
ax.axhline(0.494, color='C3', ls=':', lw=1.2, label=r'$d\to\infty$ DMFT ($\hat\varphi=4.5, \hat k=1$): MCT/ex $= 0.49$')
ax.axhline(0.272, color='C0', ls=':', lw=1.2, label=r'$d\to\infty$ DMFT ($\hat\varphi=4.5, \hat k=1$): Unproj./ex $= 0.27$')
ax.set_xticks([3, 4, 5, 6]); ax.set_xlabel('Dimension $d$'); ax.set_ylabel('Ratio to exact kernel')
ax.set_title(r'(b) Net MCT/exact and unprojected/exact (matched $\hat t$)')
ax.set_ylim(0.15, 2.45)
ax.legend(fontsize=6.0, frameon=True, facecolor='white', framealpha=0.88, edgecolor='none', loc='upper center', ncol=2); ax.grid(True, alpha=0.25)

# (c) Contact-bond pair factorization ratios R_par and R_perp at matched t_hat = 1.44 vs d
ax = axes[1, 0]
ax.errorbar(dims - 0.05, [r['R_par_th144_mean'] for r in S512], yerr=[r['R_par_th144_sem'] for r in S512],
            fmt='C1o-', lw=2.0, ms=6, capsize=3, label=r'$R_\parallel(\hat t=1.44)$ (WCA-18 $N=512$)')
ax.errorbar(dims + 0.05, [r['R_par_th144_mean'] for r in S1024], yerr=[r['R_par_th144_sem'] for r in S1024],
            fmt='C1s--', lw=1.5, ms=5, mfc='white', capsize=3, label=r'$R_\parallel(\hat t=1.44)$ (WCA-18 $N=1024$)')
ax.errorbar(dims, [r['R_par_th144_mean'] for r in SHS], yerr=[r['R_par_th144_sem'] for r in SHS],
            fmt='C1^:', lw=1.6, ms=6, capsize=3, label=r'$R_\parallel(\hat t=1.44)$ (Exact HS $N=512$)')
ax.errorbar(dims - 0.05, [r['R_perp_th144_mean'] for r in S512], yerr=[r['R_perp_th144_sem'] for r in S512],
            fmt='C0o-', lw=1.8, ms=6, capsize=3, label=r'$R_\perp(\hat t=1.44)$ (WCA-18 $N=512$)')
ax.errorbar(dims + 0.05, [r['R_perp_th144_mean'] for r in SHS], yerr=[r['R_perp_th144_sem'] for r in SHS],
            fmt='C0v--', lw=1.5, ms=5, capsize=3, label=r'$R_\perp(\hat t=1.44)$ (Exact HS $N=512$)')
ax.axhline(1.0, color='k', ls=':', lw=1, label='Factorized ($R=1$)')
ax.set_xticks([3, 4, 5, 6]); ax.set_xlabel('Dimension $d$'); ax.set_ylabel(r'Pair factorization ratio $R = \mathrm{Re}\,\phi_2 / F_s^2$')
ax.set_title(r'(c) Contact-bond correlation at matched $\hat t = 1.44$')
ax.legend(fontsize=7.0, frameon=False); ax.grid(True, alpha=0.25)

# (d) Steepness convergence in d=3 (n = 6, 12, 18, 36 -> exact HS) at phi_eff = 0.475
ax = axes[1, 1]
st_names = ["H3_wca6_N512", "H3_wca12_N512", "H3_wca18_N512", "H3_wca36_N512", "HS3_N512"]
st_list = [json.load(open(os.path.join(DAT, nm + "_anatomy.json"))) for nm in st_names]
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

# 4. Figure 4: Waiting-Time Equilibration Verification Across d = 3..6 (WCA-18 and Exact HS)
eq_path = os.path.join(DAT, "equilibration_check.json")
if os.path.exists(eq_path):
    eq_rows = json.load(open(eq_path))
    def get_eq(mode, stage):
        m = {r["d"]: r for r in eq_rows if r["mode"] == mode and r["stage"] == stage}
        return [m[d] for d in [3, 4, 5, 6] if d in m]
    def get_eq_map(mode, stage):
        return {r["d"]: r for r in eq_rows if r["mode"] == mode and r["stage"] == stage}

    fig, axes = plt.subplots(2, 2, figsize=(11.0, 8.0), dpi=150)

    # (a) WCA-18 Z and U/N: old short-BD vs equilibrated 1x vs 2x+longBD vs pure BD 200k
    ax = axes[0, 0]
    w_old = get_eq("wca", "old_BD")
    w_1x  = get_eq("wca", "eq_1x")
    w_2x  = get_eq("wca", "eq_2x_longBD")
    w_pbd = get_eq_map("wca", "pure_BD_200k")
    ax.plot(dims, [r["Z"] for r in w_old], 'C3x--', lw=1.6, ms=8, label=r'Old short BD ($t_w = 0.05\text{--}0.09$)')
    ax.plot(dims, [r["Z"] for r in w_1x],  'C0o-',  lw=2.0, ms=6, label=r'Equilibrated $1\times$ (BAOAB MD + BD $0.05$)')
    ax.plot(dims, [r["Z"] for r in w_2x],  'C2s:',  lw=1.8, ms=6, mfc='white', label=r'Equilibrated $2\times$ + long BD ($t_{\mathrm{BD}}=0.25$)')
    ax.plot([5, 6], [w_pbd[5]["Z"], w_pbd[6]["Z"]], 'kD', ms=7, mfc='none', mew=1.8, label=r'Pure BD $200\mathrm{k}$ steps ($t_w=1.0$)')
    ax.set_xticks([3, 4, 5, 6]); ax.set_xlabel('Dimension $d$'); ax.set_ylabel(r'Compressibility factor $Z$')
    ax.set_title(r'(a) WCA-18 ($N=512$): $Z$ equilibration vs. waiting time')
    ax.legend(fontsize=7.2, frameon=False, loc='upper left'); ax.grid(True, alpha=0.25)

    # (b) WCA-18 potential energy U/N relative shift from equilibrated 2x+longBD
    ax = axes[0, 1]
    u_ref = np.array([r["U_per_N"] for r in w_2x])
    ax.plot(dims, 100.0 * (np.array([r["U_per_N"] for r in w_old]) - u_ref) / u_ref,
            'C3x--', lw=1.8, ms=8, label=r'Old short BD vs. $2\times$ long-wait')
    ax.plot(dims, 100.0 * (np.array([r["U_per_N"] for r in w_1x]) - u_ref) / u_ref,
            'C0o-', lw=2.0, ms=6, label=r'Equilibrated $1\times$ vs. $2\times$ long-wait')
    ax.plot([5, 6], [100.0*(w_pbd[5]["U_per_N"]-u_ref[2])/u_ref[2], 100.0*(w_pbd[6]["U_per_N"]-u_ref[3])/u_ref[3]],
            'kD', ms=7, mfc='none', mew=1.8, label=r'Pure BD $200\mathrm{k}$ ($t_w=1.0$) vs. $2\times$')
    ax.axhline(0.0, color='k', ls=':', lw=1)
    ax.set_xticks([3, 4, 5, 6]); ax.set_xlabel('Dimension $d$'); ax.set_ylabel(r'Relative shift in $U/N$ (%)')
    ax.set_title(r'(b) WCA-18 ($N=512$): $U/N$ waiting-time drift eliminated')
    ax.legend(fontsize=7.5, frameon=False, loc='upper left'); ax.grid(True, alpha=0.25)

    # (c) Exact HS g_max across d = 3..6: old short-BD vs EDMD+BD 1x vs 2x+longBD vs pure BD 120k
    ax = axes[1, 0]
    h_old = get_eq("hs", "old_BD")
    h_1x  = get_eq("hs", "eq_1x")
    h_2x  = get_eq("hs", "eq_2x_longBD")
    h_pbd = get_eq_map("hs", "pure_BD_120k")
    ax.plot(dims, [r["g_max"] for r in h_old], 'C3x--', lw=1.6, ms=8, label=r'Old short BD ($t_w = 0.08\text{--}0.12$)')
    ax.plot(dims, [r["g_max"] for r in h_1x],  'C0o-',  lw=2.0, ms=6, label=r'Equilibrated $1\times$ (EDMD + BD $0.08$)')
    ax.plot(dims, [r["g_max"] for r in h_2x],  'C2s:',  lw=1.8, ms=6, mfc='white', label=r'Equilibrated $2\times$ + long BD ($t_{\mathrm{BD}}=0.40$)')
    if 6 in h_pbd:
        ax.plot([6], [h_pbd[6]["g_max"]], 'kD', ms=7, mfc='none', mew=1.8, label=r'Pure BD $120\mathrm{k}$ steps ($t_w=1.2$)')
    ax.set_xticks([3, 4, 5, 6]); ax.set_xlabel('Dimension $d$'); ax.set_ylabel(r'Contact peak $g_{\max}$')
    ax.set_title(r'(c) Exact HS ($N=512$): monotonic $g_{\max}(d)$ restored')
    ax.legend(fontsize=7.2, frameon=False, loc='lower left'); ax.grid(True, alpha=0.25)

    # (d) Equal-time static amplification K_orth(0)/K_Om(0) and R_par(t_hat=1.44): waiting-time invariance
    ax = axes[1, 1]
    ax.plot(dims, [r["K0_orth_over_Om"] for r in w_1x], 'C2o-', lw=2.0, ms=6, label=r'$K_{\mathrm{orth}}(0)/K_{\Omega^\dagger}(0)$ (WCA $1\times$)')
    ax.plot(dims, [r["K0_orth_over_Om"] for r in w_2x], 'C2s:', lw=1.6, ms=6, mfc='white', label=r'$K_{\mathrm{orth}}(0)/K_{\Omega^\dagger}(0)$ (WCA $2\times$+longBD)')
    ax.plot([5, 6], [w_pbd[5]["K0_orth_over_Om"], w_pbd[6]["K0_orth_over_Om"]], 'C2D', ms=7, mfc='none', mew=1.6, label=r'$K_{\mathrm{orth}}(0)/K_{\Omega^\dagger}(0)$ (Pure BD $200\mathrm{k}$)')
    ax.plot(dims, [r["R_par_th144"] for r in h_1x], 'C1o-', lw=2.0, ms=6, label=r'$R_\parallel(\hat t=1.44)$ (Exact HS $1\times$)')
    ax.plot(dims, [r["R_par_th144"] for r in h_2x], 'C1s:', lw=1.6, ms=6, mfc='white', label=r'$R_\parallel(\hat t=1.44)$ (Exact HS $2\times$+longBD)')
    ax.set_xticks([3, 4, 5, 6]); ax.set_xlabel('Dimension $d$'); ax.set_ylabel('Ratio')
    ax.set_title(r'(d) Waiting-time invariance of kernel & bond ratios')
    ax.legend(fontsize=6.8, frameon=False, loc='upper right'); ax.grid(True, alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "fig4_equilibration_check.png"))
    plt.close()
    print("All 4 revised figures saved successfully in", FIG)
else:
    print("All 3 revised figures saved successfully in", FIG)
