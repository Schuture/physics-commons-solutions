#!/usr/bin/env python3
"""Generate publication-quality figures for PC-003868 (figs/)."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, '..', 'data')
FIGS = os.path.join(BASE, '..', 'figs')
os.makedirs(FIGS, exist_ok=True)

plt.rcParams.update({
    'font.size': 10,
    'axes.titlesize': 11,
    'axes.labelsize': 10,
    'legend.fontsize': 8.5,
    'figure.dpi': 150,
    'savefig.bbox': 'tight',
})


def fig1_structural_bistability():
    d = json.load(open(os.path.join(DATA, 'structural_models.json')))
    models = d['models']
    ng = d['no_gia_ablation']

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4), sharey=True)
    smb_groups = ['dEBM-simple', 'PDD', 'EBM-coupled']
    for ax, smb in zip(axes, smb_groups):
        for m in models:
            if m['smb'] != smb:
                continue
            ls = '-' if m['bed'] == 'RIM' else '--'
            col = '#1f77b4' if (m['dyn'] == 'SIA' and m['gia'] == 'Lingle-Clark') else \
                  '#d62728' if (m['dyn'] == 'SIA+Coulomb' and m['gia'] == 'Lingle-Clark') else \
                  '#2ca02c' if (m['dyn'] == 'SIA' and m['gia'] == 'ELRA') else '#9467bd'
            label = f"{m['bed']} | {m['dyn']} | {m['gia']}"
            ax.plot(m['dT_JJA_grid'], m['V_eq_sle'], linestyle=ls, color=col, lw=1.6, alpha=0.88, label=label)
        if smb == 'dEBM-simple':
            ax.plot([x['dT_JJA'] for x in ng], [x['V_sle'] for x in ng], 'k:', lw=2.2, label='RIM | SIA | No-GIA (ablation)')
        ax.axvspan(1.0, 2.2, color='#1f77b4', alpha=0.07, label='Bochow 2023 PISM-dEBM\n(intermediate 1.0–2.2 °C)')
        ax.axvline(1.4, color='#d62728', ls='-.', lw=1.0, alpha=0.7, label='Bochow 2023 Yelmo (1.4 °C)')
        ax.axvline(1.9, color='#ff7f0e', ls=':', lw=1.3, alpha=0.8, label='Willeit 2026 tip (1.9 °C)')
        ax.set_title(f'SMB physics: {smb}')
        ax.set_xlabel(r'Regional summer warming $\Delta T_{\mathrm{JJA}}$ (°C above 1980–2000)')
        ax.grid(alpha=0.25)
        ax.set_xlim(0.0, 3.6)
        ax.set_ylim(-0.2, 8.6)
    axes[0].set_ylabel('50-kyr Equilibrium GrIS Volume (m SLE)')
    axes[0].legend(loc='upper center', bbox_to_anchor=(1.65, -0.17), fontsize=7.5, frameon=True, ncol=4)
    fig.subplots_adjust(bottom=0.27)
    fig.suptitle('24-Structure Multi-Physics GrIS PDE Ensemble: Equilibrium Stability & Bistability Regimes', y=1.02, fontweight='bold')
    fig.savefig(os.path.join(FIGS, 'fig1_structural_stability.png'))
    plt.close(fig)


def fig2_prob_maps_and_contours():
    m = json.load(open(os.path.join(DATA, 'gris_overshoot_prob.json')))
    P = np.array(m['P_grid_C'])
    D = np.array(m['D_grid_yr'])
    T_stabs = m['T_stabs_C']
    all_levels = [0.05, 0.10, 0.25, 0.50]

    fig, axes = plt.subplots(2, 4, figsize=(16.8, 7.8), sharex=True, sharey=True)
    DD, PP = np.meshgrid(D, P)
    for col_i, Ts in enumerate(T_stabs):
        tk = f'{Ts:.2f}'
        Z025 = np.array(m['surfaces'][tk]['p_tip_025'])
        Z080 = np.array(m['surfaces'][tk]['p_tip_080'])
        Z_fl = np.array(m['fold_lit_surfaces'][tk])
        Z_fr = np.array(m['fold_recal_surfaces'][tk])
        c025_ci = m['contours_Dmax_025_ci'][tk]

        # Plot only risk levels that have resolved finite contours (strictly above D=0 CI)
        res_levels_025 = [lv for lv in all_levels if any(e['status'] == 'resolved' for e in c025_ci[f'{lv:.2f}'])]

        # Top row: Full collapse (V_fin < 0.25 V0) + fold baselines
        ax = axes[0, col_i]
        cf = ax.contourf(PP, DD, Z025, levels=np.linspace(0, 1, 11), cmap='RdYlBu_r', vmin=0, vmax=1, alpha=0.88)
        if res_levels_025:
            cs = ax.contour(PP, DD, Z025, levels=res_levels_025, colors='k', linewidths=1.5)
            ax.clabel(cs, fmt='%g', fontsize=7)
        if Z_fl.min() < 0.10 < Z_fl.max() and 0.10 in res_levels_025:
            ax.contour(PP, DD, Z_fl, levels=[0.10], colors=['lime'], linestyles=['--'], linewidths=1.8)
        if Z_fr.min() < 0.10 < Z_fr.max() and 0.10 in res_levels_025:
            ax.contour(PP, DD, Z_fr, levels=[0.10], colors=['cyan'], linestyles=[':'], linewidths=2.0)
        ax.set_yscale('log')
        b_hi = m['no_overshoot_baseline'][tk]
        no_p25 = b_hi['p_tip_025']
        no_ci25 = b_hi['ci95_025']
        no_p80 = b_hi['p_tip_080']
        ax.set_title(
            rf'Full collapse ($<0.25 V_0$)' + '\n'
            + rf'$T_{{\mathrm{{stab}}}}={Ts:.2f}\,^\circ$C ($D=0$: {no_p25:.3f} [{no_ci25[0]:.3f}–{no_ci25[1]:.3f}])',
            fontsize=8.6
        )
        ax.grid(alpha=0.25, which='both')
        if col_i == 0:
            ax.set_ylabel('Duration above 1.5 °C, $D$ (yr)')

        # Bottom row: Partial/intermediate or full loss (V_fin < 0.80 V0; qualitative/non-converged in dr)
        ax2 = axes[1, col_i]
        ax2.contourf(PP, DD, Z080, levels=np.linspace(0, 1, 11), cmap='RdYlBu_r', vmin=0, vmax=1, alpha=0.88)
        c080_ci = m['contours_Dmax_080_ci'][tk]
        res_levels_080 = [lv for lv in all_levels if any(e['status'] == 'resolved' for e in c080_ci[f'{lv:.2f}'])]
        if res_levels_080:
            cs2 = ax2.contour(PP, DD, Z080, levels=res_levels_080, colors='k', linewidths=1.5)
            ax2.clabel(cs2, fmt='%g', fontsize=7)
        ax2.set_yscale('log')
        ax2.set_title(rf'Persistent loss ($<0.80 V_0$, grid-sensitive)' + '\n' + rf'$T_{{\mathrm{{stab}}}}={Ts:.2f}\,^\circ$C ($D=0$: {no_p80:.3f})', fontsize=8.6)
        ax2.set_xlabel('Peak warming above PI, $P$ (°C)')
        ax2.grid(alpha=0.25, which='both')
        if col_i == 0:
            ax2.set_ylabel('Duration above 1.5 °C, $D$ (yr)')

    handles = [
        Line2D([0], [0], color='k', lw=1.5, label='Resolved PDE contours (only where $D=0$ 95% CI $< r$)'),
        Line2D([0], [0], color='lime', lw=1.8, ls='--', label='Fold law 10% (Ritchie 2026 lit. priors)'),
        Line2D([0], [0], color='cyan', lw=2.0, ls=':', label='Fold law 10% (re-calibrated to PDE priors)'),
    ]
    fig.legend(handles=handles, loc='lower center', ncol=3, bbox_to_anchor=(0.5, -0.02), frameon=True)
    cbar = fig.colorbar(cf, ax=axes.ravel().tolist(), shrink=0.75, pad=0.02)
    cbar.set_label(r'Tipping probability $P_{\mathrm{tip}}(P, D \mid T_{\mathrm{stab}})$')
    fig.suptitle(
        f'Greenland Ice Sheet Probabilistic Safe-Overshoot Boundaries (24 PDE Structures, N={m["N_MC_grid"]}, D=0 N={m["N_MC_D0_highN"]}, CMIP6 AR(1))',
        y=1.01, fontweight='bold'
    )
    fig.savefig(os.path.join(FIGS, 'fig2_prob_overshoot_maps.png'))
    plt.close(fig)


def fig3_contours_comparison_and_emergent():
    m = json.load(open(os.path.join(DATA, 'gris_overshoot_prob.json')))
    em = m['emergent_distributions']

    fig, axes = plt.subplots(1, 3, figsize=(15.8, 4.7))

    # Panel A: Resolved safe-duration contours with 95% stratified bootstrap confidence bands
    ax = axes[0]
    colors_t = {'0.50': '#1f77b4', '1.00': '#2ca02c', '1.25': '#ff7f0e', '1.50': '#d62728'}
    for Ts in m['T_stabs_C']:
        tk = f'{Ts:.2f}'
        col = colors_t[tk]
        # Plot resolved 5% (dotted, 0.50 only), 10% (solid, 0.50 & 1.00), and 25% (dashed, all 4)
        for rk, ls, lw, alpha_fill in [('0.05', ':', 1.8, 0.14), ('0.10', '-', 2.0, 0.18), ('0.25', '--', 1.4, 0.10)]:
            entries = [e for e in m['contours_Dmax_025_ci'][tk][rk] if e['status'] == 'resolved']
            if len(entries) >= 2:
                ps = np.array([e['P'] for e in entries])
                ds = np.array([e['D_max_yr'] for e in entries])
                dlo = np.array([e['ci95_yr'][0] for e in entries])
                dhi = np.array([e['ci95_yr'][1] for e in entries])
                ax.plot(ps, ds, color=col, ls=ls, lw=lw)
                ax.fill_between(ps, dlo, dhi, color=col, alpha=alpha_fill)

    h = [Line2D([0], [0], color=colors_t[f'{t:.2f}'], lw=2.0, label=f'$T_{{stab}}={t:.2f}^\\circ$C') for t in m['T_stabs_C']]
    h += [
        Line2D([0], [0], color='k', lw=1.8, ls=':', label='5% risk (resolved: 0.50 °C only)'),
        Line2D([0], [0], color='k', lw=2.0, ls='-', label='10% risk (resolved: 0.50, 1.00 °C)'),
        Line2D([0], [0], color='k', lw=1.4, ls='--', label='25% risk (resolved: all 4)'),
    ]
    ax.legend(handles=h, fontsize=7.0, loc='upper right')
    ax.set_yscale('log')
    ax.set_ylim(100, 6500)
    ax.set_xlim(1.65, 7.65)
    ax.set_xlabel('Peak warming $P$ (°C)')
    ax.set_ylabel('Resolved safe duration $D_{\\max}$ (yr) with 95% CI')
    ax.set_title('(a) Resolved $D_{\\max}$ contours & 95% bootstrap CIs')
    ax.grid(alpha=0.25, which='both')

    # Panel B: Emergent GMT_crit distributions vs literature
    ax = axes[1]
    tc025 = np.array([x for x in em['tc025_samples'] if x is not None])
    tc080 = np.array([x for x in em['tc080_samples'] if x is not None])
    bins = np.linspace(0.0, 4.5, 19)
    ax.hist(tc025, bins=bins, density=True, alpha=0.65, color='#d62728', edgecolor='k',
            label=f'Emergent $T_{{crit}}$ (<0.25 $V_0$, N={em["n_sampled"]})\nmed={em["GMT_crit_025_pct"]["50"]:.2f} °C')
    ax.hist(tc080, bins=bins, density=True, alpha=0.45, color='#1f77b4', edgecolor='k',
            label=f'Emergent $T_{{crit}}$ (<0.80 $V_0$)\nmed={em["GMT_crit_080_pct"]["50"]:.2f} °C')
    ax.axvspan(0.8, 3.0, color='gray', alpha=0.14, label='Armstrong McKay 2022 [0.8–3.0 °C]')
    ax.axvline(1.5, color='k', ls='--', lw=1.4, label='AM22 central (1.5 °C)')
    ax.axvline(1.6, color='#ff7f0e', ls=':', lw=1.8, label='Willeit 2026 (1.6 °C)')
    ax.set_xlabel('Equilibrium critical GMT above PI (°C)')
    ax.set_ylabel('Probability density')
    ax.set_title('(b) Emergent equilibrium thresholds vs literature')
    ax.legend(fontsize=7.1)
    ax.grid(alpha=0.25)

    # Panel C: Single-factor main effects (SLR std when ONLY that source varies)
    ax = axes[2]
    me = m['single_factor_main_effects_P4.0_D1500_Ts1.0']
    grps = [('thresh', 'Threshold/\nclimate', '#d62728'),
            ('struct', 'Model\nstructure', '#1f77b4'),
            ('timescale', 'Timescale/\nrheol/GIA', '#2ca02c'),
            ('noise', 'Internal var.\n(CMIP6 AR1)', '#9467bd')]
    vals = [me[gk]['slr_std_m'] for gk, _, _ in grps]
    cols = [c for _, _, c in grps]
    ax.bar(np.arange(len(grps)), vals, color=cols, edgecolor='k', lw=0.7)
    for i, v in enumerate(vals):
        lbl = f'{v:.3f} m' if v < 0.05 else f'{v:.2f} m'
        ax.text(i, v + 0.05, lbl, ha='center', va='bottom', fontsize=8)
    ax.set_xticks(np.arange(len(grps)))
    ax.set_xticklabels([n for _, n, _ in grps], fontsize=8)
    ax.set_ylabel('Final SLR std when ONLY source varies (m)')
    ax.set_title(f'(c) Single-factor main effects (4.0 °C, 1500 yr, $T_{{\\mathrm{{stab}}}}=1.0$ °C)', fontsize=9.0)
    ax.grid(alpha=0.25, axis='y')

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, 'fig3_contours_emergent_vardecomp.png'))
    plt.close(fig)


def fig4_sensitivities_willeit_conv():
    m = json.load(open(os.path.join(DATA, 'gris_overshoot_prob.json')))
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4))

    # Panel A: Trajectory shape & red-noise sensitivity
    ax = axes[0]
    sh = m['trajectory_shape_sensitivity']
    ns = m['noise_persistence_sensitivity']
    pts_lbl = [f"({x['P']},{int(x['D'])})" for x in sh['parabolic']]
    xp = np.arange(len(pts_lbl))
    for k, ls, mk, lbl in [
        ('parabolic', '-', 'o', 'Parabolic (AR1)'),
        ('cosine', '--', 's', 'Cosine (AR1)'),
        ('plateau', '-.', '^', 'Plateau (AR1)'),
        ('asymmetric', ':', 'D', 'Asymmetric (AR1)'),
    ]:
        ax.plot(xp, [v['p_tip_025'] for v in sh[k]], ls=ls, marker=mk, lw=1.6, label=lbl)
    ax.plot(xp, [v['p_tip_025'] for v in ns['red_multidecadal']], 'k--', marker='x', lw=1.8, label='Parabolic (red noise)')
    ax.set_xticks(xp)
    ax.set_xticklabels(pts_lbl, fontsize=8)
    ax.set_xlabel('(P [°C], D [yr]) at $T_{\\mathrm{stab}}=1.0$ °C')
    ax.set_ylabel(r'$P_{\mathrm{tip}}(V < 0.25 V_0)$')
    ax.set_title('(a) Trajectory-shape & red-noise sensitivity')
    ax.legend(fontsize=7.3)
    ax.grid(alpha=0.25)

    # Panel B: Comparison to Willeit et al. (2026) EarthArXiv SLR_10kyr
    ax = axes[1]
    wc = m['willeit2026_comparison']
    Pk = [x['P_peak'] for x in wc]
    ax.plot(Pk, [x['ens_mean_SLR10kyr_m'] for x in wc], 'o-', color='#1f77b4', lw=2.0, label='This ensemble mean (10 kyr, D=1 kyr)')
    ax.plot(Pk, [x['ens_p95_SLR10kyr_m'] for x in wc], 's--', color='#d62728', lw=1.6, label='This ensemble 95th pct')
    ax.plot(Pk, [x['willeit2026_eq1_m'] for x in wc], 'k-.', lw=2.0, label='Willeit 2026 Eq. (1) (incl. orbit)')
    ax.set_xlabel('Peak global warming above PI (°C)')
    ax.set_ylabel('10-kyr GrIS SLR contribution (m)')
    ax.set_title('(b) 10-kyr SLR vs peak warming (vs Willeit 2026)')
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.25)

    # Panel C: Monte Carlo convergence with 95% Wilson CIs up to N=2400
    ax = axes[2]
    cn = m['convergence']['n_mc']
    nmcs = [x['n_mc'] for x in cn]
    p25 = np.array([x['p025'] for x in cn])
    lo25 = np.array([x['ci95_025'][0] for x in cn])
    hi25 = np.array([x['ci95_025'][1] for x in cn])
    p80 = np.array([x['p080'] for x in cn])
    lo80 = np.array([x['ci95_080'][0] for x in cn])
    hi80 = np.array([x['ci95_080'][1] for x in cn])
    ax.errorbar(nmcs, p25, yerr=[p25 - lo25, hi25 - p25],
                fmt='o-', color='#1f77b4', capsize=4, lw=1.8, label='$P_{\\mathrm{tip}}(<0.25 V_0)$ (95% CI)')
    ax.errorbar(nmcs, p80, yerr=[p80 - lo80, hi80 - p80],
                fmt='s--', color='#d62728', capsize=4, lw=1.8, label='$P_{\\mathrm{tip}}(<0.80 V_0)$ (95% CI)')
    ax.set_xscale('log')
    ax.set_xlabel('Monte Carlo ensemble size $N_{\\mathrm{MC}}$')
    ax.set_ylabel('Tipping probability at (4.0 °C, 1500 yr, $T_{\\mathrm{stab}}=1.0$ °C)')
    ax.set_title('(c) Monte Carlo convergence (95% CIs)')
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.25, which='both')

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, 'fig4_sensitivities_willeit_conv.png'))
    plt.close(fig)


def fig5_2d_cross_check():
    d2 = json.load(open(os.path.join(DATA, 'gris_2d_check.json')))
    m = json.load(open(os.path.join(DATA, 'gris_overshoot_prob.json')))
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))

    ax = axes[0]
    eq = d2['eq_curve']
    djs = sorted(float(k) for k in eq.keys())
    vs = [eq[f'{d:.1f}']['V_sle'] for d in djs]
    sf = [eq[f'{d:.1f}']['S_frac'] for d in djs]
    nf = [eq[f'{d:.1f}']['N_frac'] for d in djs]
    ax.plot(djs, [v / d2['V0_sle'] for v in vs], 'ko-', lw=2.0, label='Total GrIS volume frac')
    ax.plot(djs, sf, 's--', color='#d62728', lw=1.7, label='Southern half (<71°N)')
    ax.plot(djs, nf, '^:', color='#1f77b4', lw=1.7, label='Northern half (≥71°N)')
    ax.axvspan(1.0, 2.2, color='#1f77b4', alpha=0.07, label='Bochow 2023 intermediate')
    ax.set_xlabel(r'Regional summer warming $\Delta T_{\mathrm{JJA}}$ (°C)')
    ax.set_ylabel('Fraction of initial volume $V / V_0$')
    ax.set_title(f'(a) 2D asymmetric GrIS ({d2["grid"][0]}×{d2["grid"][1]}, dx={d2["dx_km"]:.0f} km): S-first retreat')
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.25)

    ax = axes[1]
    P_grid = np.array(m['P_grid_C'])
    D_grid = np.array(m['D_grid_yr'])
    mean_1d = np.array(m['surfaces']['1.00']['mean_slr_final_m'])
    for Pval, col in [(2.5, '#1f77b4'), (3.5, '#2ca02c'), (4.5, '#ff7f0e'), (6.0, '#d62728')]:
        pts = sorted([(r['D'], d2['V0_sle'] - r['V_final']) for r in d2['overshoots'] if r['T_stab'] == 1.0 and r['P'] == Pval])
        ax.plot([x[0] for x in pts], [x[1] for x in pts], 'o-', color=col, lw=1.8, label=f'2D GrIS, P={Pval} °C')
        ip = int(np.argmin(np.abs(P_grid - Pval)))
        ax.plot(D_grid, mean_1d[ip, :], '--', color=col, alpha=0.6, lw=1.4, label=f'1D ens. mean, P={P_grid[ip]:.2f} °C')
    ax.set_xscale('log')
    ax.set_xlabel('Overshoot duration above 1.5 °C, $D$ (yr)')
    ax.set_ylabel('Final committed SLR contribution (m)')
    ax.set_title('(b) 2D vs 1D ensemble final SLR at $T_{\\mathrm{stab}}=1.0$ °C')
    ax.legend(fontsize=6.8, ncol=2)
    ax.grid(alpha=0.25, which='both')

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, 'fig5_2d_cross_check.png'))
    plt.close(fig)


if __name__ == '__main__':
    fig1_structural_bistability()
    fig2_prob_maps_and_contours()
    fig3_contours_comparison_and_emergent()
    fig4_sensitivities_willeit_conv()
    fig5_2d_cross_check()
    print('All 5 figures saved to', FIGS)
