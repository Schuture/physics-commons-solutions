"""Generate publication-quality summary plots for PC-002025 from results_data.json."""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, 'results_data.json')))
mu_ext = np.array(d['mu_ext_GeV'])
muI_ext = 2.0 * mu_ext

lat = d['nplqcd_summary']
lm = np.array([r['mu_I'] for r in lat])
lP, lPe = np.array([r['P_rat_mean'] for r in lat]), np.array([r['P_rat_std'] for r in lat])
lcs, lcse = np.array([r['cs2_mean'] for r in lat]), np.array([r['cs2_std'] for r in lat])

plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.25})

# --- Figure 1: EOS comparison P/P_SB and c_s^2 vs mu_I^(NPLQCD) ---
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)

ax = axes[0]
ax.fill_between(lm, lP - lPe, lP + lPe, color='0.65', alpha=0.45, label='NPLQCD 2406.09273 (1σ)')
ax.plot(lm, lP, color='0.2', lw=1.6)

m = (muI_ext >= 1.49) & (muI_ext <= 3.25)
m1 = (muI_ext >= 1.0) & (muI_ext <= 3.25)


def plot_band(ax, name, color, ls, label, use_m1=False):
    mk = m1 if use_m1 else m
    p05 = np.array(d['models'][name]['0.5']['P_rat'])[mk]
    p10 = np.array(d['models'][name]['1.0']['P_rat'])[mk]
    p20 = np.array(d['models'][name]['2.0']['P_rat'])[mk]
    ax.fill_between(muI_ext[mk], np.minimum(p05, p20), np.maximum(p05, p20), color=color, alpha=0.14)
    ax.plot(muI_ext[mk], p10, color=color, ls=ls, lw=1.9, label=label)


plot_band(ax, 'pQCD_NNLO', 'tab:gray', '--', 'pQCD NNLO (ungapped)')
plot_band(ax, 'HDL_2D_gapped', 'tab:blue', '-', '2D HDL 6-func CJT (gapped scr.)')
ax.plot(muI_ext[m1], np.array(d['models']['HDL_2D_gapped_run_065']['1.0']['P_rat'])[m1],
        color='tab:cyan', ls=':', lw=2.0, label='2D HDL + running α_s (Q_IR=0.65, X=1)')
plot_band(ax, 'Son_J0_Dstar', 'tab:orange', '-.', r'Son $J=0$ ($1-g/6$, $\Delta_*$ form)')
ax.plot(muI_ext[m1], np.array(d['models']['Son_J0_Dpole']['1.0']['P_rat'])[m1],
        color='tab:red', ls=':', lw=1.6, label=r'Son $J=0$ ($1+g/6$, Eq. 92 / Eq. 143, $X=1$)')
ax.plot(muI_ext[m1], np.array(d['models']['RJB_2610_prescribed']['1.0']['P_rat'])[m1],
        color='tab:purple', ls='--', lw=1.5, label='RJB 2610.25882 (prescribed Δ, X=1)')

ax.axhline(1.0, color='k', lw=0.8, alpha=0.5)
ax.set_xlim(1.0, 3.15)
ax.set_ylim(0.2, 1.85)
ax.set_xlabel(r'$\mu_I^{\rm NPLQCD} = 2\mu$ [GeV]')
ax.set_ylabel(r'$P / P_{\rm SB}$')
ax.set_title('(a) Pressure vs NPLQCD (bands: $X \\in [0.5, 2]$ for $\\mu_I \\geq 1.5$ GeV)')
ax.legend(fontsize=7.6, loc='upper right', frameon=True)

ax = axes[1]
ax.fill_between(lm, lcs - lcse, lcs + lcse, color='0.65', alpha=0.45, label='NPLQCD 2406.09273 (1σ)')
ax.plot(lm, lcs, color='0.2', lw=1.6)
for name, col, ls, lbl in [
    ('pQCD_NNLO', 'tab:gray', '--', 'pQCD NNLO (X=1)'),
    ('HDL_2D_gapped', 'tab:blue', '-', '2D HDL 6-func gapped (X=1)'),
    ('HDL_2D_gapped_run_065', 'tab:cyan', ':', '2D HDL + running α_s (X=1)'),
    ('Son_J0_Dpole', 'tab:red', ':', r'Son $J=0$ ($1+g/6$, Eq. 92, $X=1$)'),
    ('Son_J0_Dstar', 'tab:orange', '-.', r'Son $J=0$ ($1-g/6$, $\Delta_*$ form, $X=1$)'),
    ('RJB_2610_prescribed', 'tab:purple', '--', 'RJB 2610.25882 (X=1)'),
]:
    ax.plot(muI_ext[m1], np.array(d['models'][name]['1.0']['cs2'])[m1], color=col, ls=ls, lw=1.9, label=lbl)
ax.axhline(1.0 / 3.0, color='k', lw=0.8, alpha=0.5, label='Conformal limit 1/3')
ax.set_xlim(1.0, 3.15)
ax.set_ylim(0.22, 0.56)
ax.set_xlabel(r'$\mu_I^{\rm NPLQCD} = 2\mu$ [GeV]')
ax.set_ylabel(r'$c_s^2$')
ax.set_title('(b) Speed of sound squared ($X = 1$)')
ax.legend(fontsize=7.8, loc='upper right', frameon=True)

fig.savefig(os.path.join(HERE, 'fig1_eos_comparison.png'), dpi=160)
plt.close(fig)

# --- Figure 2: (a) Gap vs mu_I, (b) Exact 2PI O(g) pressure prefactor (Delta_* vs Delta_pole) ---
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5), constrained_layout=True)

ax = axes[0]
mg = (muI_ext >= 1.0) & (muI_ext <= 6.2)
mgb = (muI_ext >= 1.49) & (muI_ext <= 6.2)
for name, col, ls, lbl in [
    ('Son_J0_Dpole', 'tab:orange', '-.', 'Son J=0 (Eq. 76, X=1 & band)'),
    ('RG_1S0_Dpole', 'tab:green', '--', 'Fujimoto RG ¹S₀ (2508.19728, X=1)'),
    ('HDL_2D_gapped', 'tab:blue', '-', '2D HDL 6-func gapped (Δ_pole, X=1 & band)'),
    ('HDL_2D_gapped_run_065', 'tab:cyan', ':', '2D HDL + running α_s (Δ_pole, X=1)'),
    ('RJB_2610_prescribed', 'tab:purple', '--', 'RJB matched Δ (Table 1, X=1)'),
]:
    y10 = np.array(d['models'][name]['1.0']['D_pole_GeV']) * 1e3
    ax.plot(muI_ext[mg], y10[mg], color=col, ls=ls, lw=1.9, label=lbl)
    if name in ('Son_J0_Dpole', 'HDL_2D_gapped'):
        y05 = np.array(d['models'][name]['0.5']['D_pole_GeV'])[mgb] * 1e3
        y20 = np.array(d['models'][name]['2.0']['D_pole_GeV'])[mgb] * 1e3
        ax.fill_between(muI_ext[mgb], np.minimum(y05, y20), np.maximum(y05, y20), color=col, alpha=0.14)
ax.set_yscale('log')
ax.set_xlim(1.0, 6.0)
ax.set_ylim(15, 1200)
ax.set_xlabel(r'$\mu_I^{\rm NPLQCD} = 2\mu$ [GeV]')
ax.set_ylabel(r'Gap $\Delta_{\rm pole}$ [MeV]')
ax.set_title(r'(a) Self-consistent gap: $\sim 4$–$6\times$ reduction vs Son $J=0$')
ax.legend(fontsize=7.6, loc='best', frameon=True)

ax = axes[1]
g1 = np.array([r['g'] for r in d['part1_g_scan']])
rD0 = np.array([r['dP_over_bcs_D0'] for r in d['part1_g_scan']])
rDp = np.array([r['dP_over_bcs_Dpole'] for r in d['part1_g_scan']])
gs = np.array([r['g'] for r in d['part1_2pi_sonlog']])
sD0 = np.array([r['dP_over_D02'] for r in d['part1_2pi_sonlog']])
sDp = np.array([r['dP_over_wp2'] for r in d['part1_2pi_sonlog']])
g2d = np.array([r['g'] for r in d['weak_coupling_2d_o4']])
r2d0 = np.array([r['dP_over_bcs_D0_vF'] for r in d['weak_coupling_2d_o4']])

gg = np.linspace(0, 2.5, 100)
ax.plot(gg, 1.0 - gg / 6.0, 'k--', lw=1.3, label=r'$1 - g/6$ (exact 2PI in terms of $\Delta_*$)')
ax.plot(gg, 1.0 + gg / 6.0, 'k:', lw=1.3, label=r'$1 + g/6$ (exact 2PI in terms of $\Delta_{\rm pole}$; 2312/2508)')
ax.plot(g1, rD0, 'o-', color='tab:blue', ms=5, label=r'1D HDL: $\delta P / \delta P_{\rm BCS}(\Delta_*)$')
ax.plot(g1, rDp, 's-', color='tab:red', ms=5, label=r'1D HDL: $\delta P / \delta P_{\rm BCS}(\Delta_{\rm pole})$')
ax.plot(gs, sD0, '^-', color='tab:green', ms=4.5, alpha=0.8, label=r'2PI Son-log: $\delta P / \delta P_{\rm BCS}(\Delta_*)$')
ax.plot(gs, sDp, 'v-', color='tab:purple', ms=4.5, alpha=0.8, label=r'2PI Son-log: $\delta P / \delta P_{\rm BCS}(\Delta_{\rm pole})$')
ax.plot(g2d, r2d0, 'D-', color='tab:orange', ms=5, label=r'2D 6-func $O(4)$: $v_F\,\delta P / \delta P_{\rm BCS}(\Delta_*)$')
ax.set_xlim(0, 2.4)
ax.set_ylim(0.58, 1.44)
ax.set_xlabel(r'Strong coupling $g$')
ax.set_ylabel(r'Normalized condensation pressure')
ax.set_title(r'(b) Exact 2PI $\mathcal{O}(g)$ prefactor: $\Delta_*$ vs $\Delta_{\rm pole}$')
ax.legend(fontsize=6.9, loc='upper left', frameon=True)

fig.savefig(os.path.join(HERE, 'fig2_gap_and_audits.png'), dpi=160)
plt.close(fig)

# --- Figure 3: UV-cutoff independence of 6-function O(4) CJT & sharp-3D GGB Eq. (52) fit ---
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), constrained_layout=True)

ax = axes[0]
cut_rows = {r['label']: r for r in d['cutoff_and_regulator_g2']}
lams_o4 = [6.0, 10.0, 20.0, 30.0, 60.0]
dp_o4 = [cut_rows[f'smooth_o4_Lam{int(L)}_p8']['dP_over_pfree'] for L in lams_o4]
ax.plot(lams_o4, dp_o4, 'o-', color='tab:blue', lw=2.0, ms=6, label=r'6-func $O(4)$ CJT ($p=8$, $|P_{\rm full}-P_{\rm stat}|\sim 3\times 10^{-11}$)')
ax.plot([20.0], [cut_rows['smooth_o4_Lam20_p6']['dP_over_pfree']], 's', color='tab:cyan', ms=7, label=r'6-func $O(4)$ ($p=6$, $\Lambda=20\mu$)')
ax.plot([20.0], [cut_rows['smooth_o4_Lam20_p12']['dP_over_pfree']], '^', color='tab:green', ms=7, label=r'6-func $O(4)$ ($p=12$, $\Lambda=20\mu$)')
ax.plot([10.0, 30.0], [cut_rows['sphere_Lam10']['dP_over_pfree'], cut_rows['sphere_Lam30']['dP_over_pfree']],
        'D--', color='tab:purple', lw=1.4, ms=5.5, label=r'6-func sharp 4D ball ($K \leq \Lambda$)')
ax.plot([10.0, 30.0], [cut_rows['box_k10_w20']['dP_over_pfree'], cut_rows['box_k30_w60']['dP_over_pfree']],
        'v:', color='tab:orange', lw=1.4, ms=5.5, label=r'6-func raw box $(k_{\max}, 2k_{\max})$')
if 'vac_subtracted_boxes_g2' in d:
    vac_rows = {r['label']: r for r in d['vac_subtracted_boxes_g2']}
    ax.plot([10.0, 30.0], [vac_rows['box_k10_w20_vacsub']['dP_over_pfree'], vac_rows['box_k30_w60_vacsub']['dP_over_pfree']],
            '*-.', color='k', lw=1.2, ms=7.5, label=r'6-func vac.-sub. box $(k_{\max}, 2k_{\max})$')
# Contrast with old truncated buggy solver (+0.00614, +0.00236, -0.00751 at k_max=3, 10, 30)
ax.plot([3.0, 10.0, 30.0], [0.006143, 0.002356, -0.007509], 'x--', color='tab:red', lw=1.5, ms=7,
        label=r'Original truncated solver (sign flip at large $\Lambda$)')
ax.axhline(0.0, color='k', lw=0.8, alpha=0.5)
ax.set_xscale('log')
ax.set_xlim(2.5, 75)
ax.set_ylim(-0.015, 0.022)
ax.set_xlabel(r'UV cutoff $\Lambda / \mu$ (at fixed $g = 2.0$)')
ax.set_ylabel(r'$\delta P / P_{\rm SB}$')
ax.set_title(r'(a) UV-cutoff & regulator independence of 2PI CJT $\delta P/P_{\rm SB}$')
ax.legend(fontsize=6.9, loc='lower left', frameon=True)

ax = axes[1]
fits = d['part2_rjb_audit']['ggb_eq54_fits']
cats = [r'$|c_{2,3}|$' + '\n(norm.-inv.)', r'$|c_{2,1}|$' + '\n' + r'($\bar{\Lambda}=1$)', r'$|c_{2,2}|$', r'$|c_{2,0}|$', r'$|c_{1,0}|$']
keys = ['c23', 'c21', 'c22', 'c20', 'c10']
x = np.arange(len(cats))
w = 0.25
v_lit = [abs(fits['sharp3d_literal'][k]) for k in keys]
v_vac = [abs(fits['sharp3d_vacsub_tad'][k]) for k in keys]
v_ggb = [abs(fits['ggb_table1_published'][k]) for k in keys]
ax.bar(x - w, v_lit, width=w, color='tab:blue', label=r'Sharp 3D $|\mathbf{p}|,|\mathbf{q}|<\Lambda$ (literal Eq. 52)')
ax.bar(x,     v_vac, width=w, color='tab:cyan', label=r'Sharp 3D $|\mathbf{p}|,|\mathbf{q}|<\Lambda$ (vac. tadpoles dropped)')
ax.bar(x + w, v_ggb, width=w, color='tab:red', alpha=0.85, label=r'Published arXiv:2403.18010 Table 1')
ax.set_yscale('log')
ax.set_ylim(1e-5, 10.0)
ax.set_xticks(x)
ax.set_xticklabels(cats)
ax.set_ylabel(r'Magnitude of Eq. (54) fit coefficient')
ax.set_title(r'(b) Sharp 3D-cutoff fit of Eq. (52) vs 2403.18010 Table 1')
ax.legend(fontsize=7.5, loc='upper left', frameon=True)

fig.savefig(os.path.join(HERE, 'fig3_cutoff_and_ggb_audit.png'), dpi=160)
plt.close(fig)
print("Saved fig1_eos_comparison.png, fig2_gap_and_audits.png, and fig3_cutoff_and_ggb_audit.png")
