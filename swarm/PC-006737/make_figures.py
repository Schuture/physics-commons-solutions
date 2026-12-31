#!/usr/bin/env python3
"""Generate publication-grade summary figures for PC-006737."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).parent
DATA = json.loads((HERE / 'data' / 'dns_benchmarks.json').read_text())
MODS = json.loads((HERE / 'outputs' / 'model_results.json').read_text())
LP = json.loads((HERE / 'outputs' / 'afriat_bounds.json').read_text())

plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.25, 'figure.dpi': 150})
OUT = HERE / 'outputs'

# --- Figure 1: Out-of-sample Acceleration Exponents & Lagrangian Exponents ---
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

# Panel (a): Acceleration moment exponents zeta_p^a vs p
ax = axes[0]
ps_lp = [1, 2, 3, 4, 5, 6, 8]
ivA = LP['intervals']['pub_em3.05_SF+grad_Dge0_h1']['A']
loA = [ivA[str(p)][0] for p in ps_lp]
hiA = [ivA[str(p)][1] for p in ps_lp]
ax.fill_between(ps_lp, loA, hiA, color='tab:blue', alpha=0.18, label='Afriat LP [min,max] (A, 3.05x err)')

ivO = LP['intervals']['pub_em3.05_SF+grad_Dge0_h1']['omg']
ax.fill_between([2,4,6,8], [ivO[str(p)][0] for p in [2,4,6,8]], [ivO[str(p)][1] for p in [2,4,6,8]],
                color='tab:gray', alpha=0.22, label=r'Afriat LP ($\Omega^{3p/4}\nu^{p/2}$, 3.05x)')

for mname, lbl, col, ls, mk in [
    ('M1_BLN_5p',       'M1: BLN (5p, L-cut)',        'tab:blue',   '-',  'o'),
    ('M4_BSY_Fil_5p',   'M4: BSY+Fil (5p, L-cut)',    'tab:orange', '--', 's'),
    ('M0_SL94_1DFil_0p','M0: SL94+1D-Fil (0p!)',      'tab:green',  '-.', '^'),
]:
    ev = MODS['models'][mname]['eval']
    ax.plot(ps_lp, [ev['acc_A'][str(p)] for p in ps_lp], color=col, ls=ls, marker=mk, ms=4.5, label=lbl)

# Transverse cutoff M4 (Cand B) to show overprediction
ev4 = MODS['models']['M4_BSY_Fil_5p']['eval']
ax.plot([2,4,6,8], [ev4['acc_B'][str(p)] for p in [2,4,6,8]], color='tab:red', ls=':', marker='x', ms=5.5,
        label='M4: T-cut (Cand. B, overpred.)')

# Univariate models from BS2022 Table 1
ax.plot([2,4,6], [0.140, 1.00, 2.30], 'k--', lw=1.2, marker='d', ms=4, label='Univ. SL94 (BS22 T1)')
ax.plot([2,4,6], [0.140, 1.13, 2.95], 'k:',  lw=1.2, marker='v', ms=4, label='Univ. K62 (BS22 T1)')

# DNS Table 1
ax.plot([2,4,6], [0.25, 1.60, 3.95], 'r*', ms=12, zorder=10, label=r'DNS (BS22, $R_\lambda\leq 1300$)')
ax.set_xlabel('Moment order $p$')
ax.set_ylabel(r'Acceleration exponent $\zeta_p^a$ ($\langle|a|^p\rangle/a_K^p \sim R_\lambda^{\zeta_p^a}$)')
ax.set_title('(a) Out-of-sample acceleration exponents')
ax.set_xlim(0.7, 8.3); ax.set_ylim(-0.3, 8.3)
ax.legend(fontsize=7.3, loc='upper left')

# Panel (b): Zoom on p=2..6 discrepancy / BS22 Fig. 3b excess over dissipation & enstrophy
ax = axes[1]
p_ex = [1, 2, 3, 4, 5, 6]
d_eps_dns = DATA['out_of_sample_benchmarks']['acceleration_2202']['fig3b_diff_eps_ge240']
d_omg_dns = DATA['out_of_sample_benchmarks']['acceleration_2202']['fig3b_diff_omg_ge240']
ax.plot([1,2,3,4,5], [d_eps_dns[str(p)] for p in [1,2,3,4,5]], 'ro', ms=6.5, label=r'DNS $\zeta_p^a - \zeta_p^\epsilon$ (BS22 Fig. 3b)')
ax.plot([1,2,3,4,5], [d_omg_dns[str(p)] for p in [1,2,3,4,5]], 'bs', ms=6.0, fillstyle='none', label=r'DNS $\zeta_p^a - \zeta_p^\Omega$ (BS22 Fig. 3b)')
ev1 = MODS['models']['M1_BLN_5p']['eval']
ax.plot(p_ex, [ev1['diff_eps_A'][str(p)] for p in p_ex], 'r-', lw=1.6, label=r'M1 (BLN) $\zeta_p^{a,A}-\zeta_p^\epsilon$')
ax.plot(p_ex, [ev1['diff_omg_A'][str(p)] for p in p_ex], 'b--', lw=1.6, label=r'M1 (BLN) $\zeta_p^{a,A}-\zeta_p^\Omega$')
ax.plot(p_ex, [ev4['diff_eps_A'][str(p)] for p in p_ex], 'tab:orange', ls='-.', lw=1.5, label=r'M4 (BSY+Fil) $\zeta_p^{a,A}-\zeta_p^\epsilon$')
ax.axhline(0.0, color='k', lw=0.8)
ax.set_xlabel('Moment order $p$')
ax.set_ylabel('Excess scaling exponent over proxy')
ax.set_title(r'(b) Excess over $\epsilon^{3p/4}$ and $\Omega^{3p/4}$ proxies')
ax.set_xlim(0.7, 6.3); ax.set_ylim(-0.08, 1.05)
ax.legend(fontsize=7.5, loc='upper left')

# Panel (c): Out-of-sample Lagrangian inertial-range exponents zeta_p^L / zeta_2^L
ax = axes[2]
ps_l = list(range(1, 11))
lag_bs = DATA['out_of_sample_benchmarks']['lagrangian_2307']['current_dns']
lag_sw = DATA['out_of_sample_benchmarks']['lagrangian_2307']['sawford_2015']
lag_mo = DATA['out_of_sample_benchmarks']['lagrangian_2307']['mordant_2004']
lag_xu = DATA['out_of_sample_benchmarks']['lagrangian_2307']['xu_2006']
ax.errorbar(ps_l, [lag_bs[str(p)][0] for p in ps_l], yerr=[lag_bs[str(p)][1] for p in ps_l],
            fmt='ro', ms=4.8, capsize=2.5, zorder=6, label=r'DNS (BS23, $R_\lambda=1300$)')
ps_410 = list(range(4, 11))
ax.errorbar(ps_410, [lag_sw[str(p)][0] for p in ps_410], yerr=[lag_sw[str(p)][1] for p in ps_410],
            fmt='m^', ms=4.5, capsize=2.2, fillstyle='none', zorder=5, label='Sawford+ (2015)')
ax.errorbar([p - 0.12 for p in ps_410], [lag_mo[str(p)][0] for p in ps_410], yerr=[lag_mo[str(p)][1] for p in ps_410],
            fmt='b*', ms=5.0, capsize=2.0, alpha=0.75, zorder=4, label='Mordant+ (2004)')
ax.errorbar([p + 0.12 for p in ps_410], [lag_xu[str(p)][0] for p in ps_410], yerr=[lag_xu[str(p)][1] for p in ps_410],
            fmt='cs', ms=3.8, capsize=2.0, fillstyle='none', alpha=0.75, zorder=3, label='Xu+ (2006)')

# Afriat LP band for Lag_vv joint ratio zeta_p^L / zeta_2^L on unmodified published inputs (3.05x err)
ps_lpl = list(range(1, 11))
ivL = LP['intervals']['pub_em3.05_SF+grad_Dge0_h1']['lag_vv_ratio']
ax.fill_between(ps_lpl, [ivL[str(p)][0] for p in ps_lpl], [ivL[str(p)][1] for p in ps_lpl],
                color='tab:green', alpha=0.16, label='Afriat LP ratio ($vv$, 3.05x err)')

ax.plot(ps_l, [ev1['lag_vv_norm'][str(p)] for p in ps_l], 'tab:blue', ls='-', lw=1.5, label='M1: BLN ($vv$)')
ax.plot(ps_l, [ev4['lag_vv_norm'][str(p)] for p in ps_l], 'tab:orange', ls='--', lw=1.6, label='M4: BSY+Fil ($vv$)')
ax.plot(ps_l, [ev4['lag_vu_norm'][str(p)] for p in ps_l], 'tab:red', ls=':', lw=1.6, label='M4: BSY+Fil ($vu$)')
ax.plot(ps_l, [MODS['models']['M0_SL94_1DFil_0p']['eval']['lag_vv_norm'][str(p)] for p in ps_l],
        'tab:green', ls='-.', lw=1.4, label='M0: SL94+1D-Fil (0p)')
# K41 reference
ax.plot([0, 6], [0, 3], 'k:', lw=0.9, label='K41 ($p/2$)')
ax.set_xlabel('Moment order $p$')
ax.set_ylabel(r'$\zeta_p^L / \zeta_2^L$')
ax.set_title(r'(c) Lagrangian ratios (BS23 Eq. 4 vs $vu$)')
ax.set_xlim(0.5, 10.6); ax.set_ylim(0.3, 2.75)
ax.legend(fontsize=6.5, ncol=2, loc='lower right')

fig.tight_layout()
fig.savefig(OUT / 'fig1_oos_predictions.png', bbox_inches='tight')
plt.close(fig)

# --- Figure 2: Local-Convective Cancellation & D(h1, h2) Contour ---
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4))

# Panel (a): Bivariate D(h1, h2) contour for M1_BLN_5p + optimal saddle points!
ax = axes[0]
h01, h02, s1, s2, rho = MODS['models']['M1_BLN_5p']['params']
h1g = np.linspace(0.0, 0.65, 200)
h2g = np.linspace(0.0, 0.65, 200)
H1, H2 = np.meshgrid(h1g, h2g, indexing='ij')
det = 1.0 - rho**2
D1 = 3.0 - 0.5/det*(((H1-h01)/s1)**2 - 2*rho*((H1-h01)/s1)*((H2-h02)/s2) + ((H2-h02)/s2)**2)
cs = ax.contourf(H1, H2, np.clip(D1, 0.0, 3.0), levels=np.linspace(0.0, 3.0, 13), cmap='viridis')
fig.colorbar(cs, ax=ax, label=r'$D(h_1, h_2)$')
ax.plot([0, 0.65], [0, 0.65], 'w--', lw=1.0, alpha=0.8, label=r'$h_1 = h_2$ (univariate)')
# Overlay optimal saddle points for Acc_A(p=2,4,6,8)
offsets = {2: (0.018, -0.012), 4: (0.020, 0.008), 6: (0.018, 0.018), 8: (-0.018, 0.052)}
for p, mk in [(2, 'o'), (4, 's'), (6, '^'), (8, '*')]:
    idx = np.unravel_index(np.argmax((p*(1-2*H2)-3+D1)/(1+H1)), D1.shape)
    ax.plot(H1[idx], H2[idx], marker=mk, color='red', ms=9 if p==8 else 6.5, mec='white', mew=0.6, clip_on=False, zorder=10)
    dx, dy = offsets[p]
    ax.annotate(f'p={p}', (H1[idx], H2[idx]), xytext=(H1[idx]+dx, H2[idx]+dy),
                color='white', fontsize=8, fontweight='bold',
                arrowprops=dict(arrowstyle='-', color='white', lw=0.7) if p==8 else None)
ax.set_ylim(-0.03, 0.65)
ax.set_xlabel(r'Longitudinal Hölder exponent $h_1$')
ax.set_ylabel(r'Transverse Hölder exponent $h_2$')
ax.set_title(r'(a) M1 (BLN) $D(h_1,h_2)$ & Acc. saddles')
ax.legend(fontsize=8, loc='upper left')

# Panel (b): Local-convective anti-correlation rho_LC(R_lambda)
ax = axes[1]
lc_rows = np.array(MODS['local_convective']['rows'])
rls_lc, rho_dns, rho_pred = lc_rows[:,0], lc_rows[:,5], lc_rows[:,6]
c_fit = MODS['local_convective']['c_at_650']
rl_curve = np.geomspace(100, 5000, 100)
# Using BS22 fit a0 = 0.89 R_l^0.25 / (1 + 40/R_l^1.25) vs M1 prediction (matched at R_l=240)!
a0_bs22 = 0.89 * rl_curve**0.25 / (1.0 + 40.0/rl_curve**1.25)
rho_bs22 = -np.sqrt(np.maximum(0.0, 1.0 - 3.0*a0_bs22/(c_fit*rl_curve)))
a2_m1 = MODS['models']['M1_BLN_5p']['eval']['acc_A']['2']
a0_m1_c = 3.41 * (rl_curve/240.0)**a2_m1
rho_m1 = -np.sqrt(np.maximum(0.0, 1.0 - 3.0*a0_m1_c/(c_fit*rl_curve)))
ax.plot(rl_curve, 1.0 + rho_bs22, 'r--', lw=1.6, label=r'BS22 $a_0(R_\lambda)$ ($R_\lambda^{-0.75}$)')
ax.plot(rl_curve, 1.0 + rho_m1, 'tab:blue', ls='-', lw=1.6, label=fr'M1 $a_0\propto R_\lambda^{{{a2_m1:.2f}}}$ ($R_\lambda^{{-{1-a2_m1:.2f}}}$)')
ax.plot(rls_lc, 1.0 + rho_dns, 'ko', ms=6.5, label=r'DNS (BS23, arXiv:2210.15877)')
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel(r'$R_\lambda$')
ax.set_ylabel(r'$1 + \rho_{LC}(R_\lambda)$')
ax.set_title(r'(b) Local–convective correlation deficit $1+\rho_{LC}$')
ax.legend(fontsize=7.8, loc='lower left')

# Panel (c): Higher-order cancellation deficit zeta_p^a - zeta_p^{a_C}
ax = axes[2]
ps_c = [2, 4, 6, 8]
ax.plot(ps_c, [ev1['cancel_deficit_A'][str(p)] for p in ps_c], 'tab:blue', marker='o', lw=1.6, label='M1: BLN (5p)')
ax.plot(ps_c, [ev4['cancel_deficit_A'][str(p)] for p in ps_c], 'tab:orange', marker='s', ls='--', lw=1.6, label='M4: BSY+Fil (5p)')
ev0 = MODS['models']['M0_SL94_1DFil_0p']['eval']
ax.plot(ps_c, [ev0['cancel_deficit_A'][str(p)] for p in ps_c], 'tab:green', marker='^', ls='-.', lw=1.5, label='M0: SL94+1D-Fil (0p)')
# DNS inferred deficits using xi_{0,p}: p=2: 0.25-1.00=-0.75, p=4: 1.60-2.42=-0.82, p=6: 3.95-4.32=-0.37
ax.plot([2, 4, 6], [-0.75, -0.82, -0.37], 'r*', ms=12, label=r'DNS ($\zeta_p^a - p/2 - \xi_{0,p}$)')
ax.axhline(0.0, color='k', lw=0.9, ls=':')
ax.set_xlabel('Moment order $p$')
ax.set_ylabel(r'$\Delta_p^{\rm cancel} = \zeta_p^a - \zeta_p^{a_C}$')
ax.set_title(r'(c) Cancellation weakens for $p\geq 6$ ($h_2^*\to 0$)')
ax.set_xlim(1.7, 8.3); ax.set_ylim(-1.1, 0.2)
ax.legend(fontsize=7.8, loc='lower right')

fig.tight_layout()
fig.savefig(OUT / 'fig2_spectrum_and_cancellation.png', bbox_inches='tight')
plt.close(fig)
print(f"Saved figures to {OUT}")
