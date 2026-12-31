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
    nr = d.get('nr', 121)
    dr = d.get('dr_km', 8.33)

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
    fig.suptitle(f'24-Structure Multi-Physics GrIS PDE Ensemble ($n_r={nr}$, $\\Delta r={dr:.2f}$ km): Equilibrium Stability & Bistability', y=1.02, fontweight='bold')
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

        # Top row: Full collapse (V_fin < 0.25 V0) + directly located resolved contours + fold baselines
        ax = axes[0, col_i]
        cf = ax.contourf(PP, DD, Z025, levels=np.linspace(0, 1, 11), cmap='RdYlBu_r', vmin=0, vmax=1, alpha=0.88)
        for lv, lstyle in [(0.05, ':'), (0.10, '-'), (0.25, '--'), (0.50, '-.')]:
            rk = f'{lv:.2f}'
            ents = [e for e in c025_ci[rk] if e['status'] == 'resolved']
            if len(ents) >= 2:
                ps = [e['P'] for e in ents]
                ds = [e['D_max_yr'] for e in ents]
                ax.plot(ps, ds, color='k', ls=lstyle, lw=1.7, marker='o', ms=2.6)
                ax.text(ps[-1] - 0.1, ds[-1] * 0.85, f'{int(lv*100)}%', fontsize=7.0, color='k',
                        ha='right', va='top', fontweight='bold',
                        bbox=dict(boxstyle='round,pad=0.1', fc='white', alpha=0.65, lw=0))
        # Overlay 25% fold baselines for clean comparison across all panels
        fl_c = m['contours_Dmax_fold_lit'][tk]['0.25']
        fr_c = m['contours_Dmax_fold_recal'][tk]['0.25']
        fl_pts = [(P[i], fl_c[i]) for i in range(len(P)) if fl_c[i] is not None and fl_c[i] > 0]
        fr_pts = [(P[i], fr_c[i]) for i in range(len(P)) if fr_c[i] is not None and fr_c[i] > 0]
        if len(fl_pts) >= 2:
            ax.plot([x[0] for x in fl_pts], [x[1] for x in fl_pts], color='lime', ls='--', lw=1.8)
        if len(fr_pts) >= 2:
            ax.plot([x[0] for x in fr_pts], [x[1] for x in fr_pts], color='cyan', ls=':', lw=2.1)
        ax.set_yscale('log')
        ax.set_ylim(100, 6200)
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

        # Bottom row: Partial/intermediate or full loss (V_fin < 0.80 V0)
        ax2 = axes[1, col_i]
        ax2.contourf(PP, DD, Z080, levels=np.linspace(0, 1, 11), cmap='RdYlBu_r', vmin=0, vmax=1, alpha=0.88)
        c080_ci = m['contours_Dmax_080_ci'][tk]
        res_levels_080 = [lv for lv in all_levels if any(e['status'] == 'resolved' for e in c080_ci[f'{lv:.2f}'])]
        if res_levels_080:
            cs2 = ax2.contour(PP, DD, Z080, levels=res_levels_080, colors='k', linewidths=1.3)
            ax2.clabel(cs2, fmt='%g', fontsize=7)
        ax2.set_yscale('log')
        ax2.set_ylim(100, 6200)
        ax2.set_title(rf'Persistent loss ($<0.80 V_0$, secondary)' + '\n' + rf'$T_{{\mathrm{{stab}}}}={Ts:.2f}\,^\circ$C ($D=0$: {no_p80:.3f})', fontsize=8.6)
        ax2.set_xlabel('Peak warming above PI, $P$ (°C)')
        ax2.grid(alpha=0.25, which='both')
        if col_i == 0:
            ax2.set_ylabel('Duration above 1.5 °C, $D$ (yr)')

    handles = [
        Line2D([0], [0], color='k', lw=1.7, marker='o', ms=3, label='Resolved direct-in-$D$ PDE contours (5/10/25/50% where $D=0$ 95% CI $< r$)'),
        Line2D([0], [0], color='lime', lw=1.8, ls='--', label='Fold law 25% (Ritchie 2026 lit. priors)'),
        Line2D([0], [0], color='cyan', lw=2.1, ls=':', label='Fold law 25% (re-calibrated to PDE priors)'),
    ]
    fig.legend(handles=handles, loc='lower center', ncol=3, bbox_to_anchor=(0.5, -0.02), frameon=True)
    cbar = fig.colorbar(cf, ax=axes.ravel().tolist(), shrink=0.75, pad=0.02)
    cbar.set_label(r'Tipping probability $P_{\mathrm{tip}}(P, D \mid T_{\mathrm{stab}})$')
    fig.suptitle(
        f'Greenland Ice Sheet Probabilistic Safe-Overshoot Boundaries ($n_r={m["nr"]}$, $\\Delta r={m["dr_km"]}$ km, N={m["N_MC_grid"]}, D=0 N={m["N_MC_D0_highN"]}, direct-in-$D$)',
        y=1.01, fontweight='bold'
    )
    fig.savefig(os.path.join(FIGS, 'fig2_prob_overshoot_maps.png'))
    plt.close(fig)


def fig3_contours_comparison_and_emergent():
    m = json.load(open(os.path.join(DATA, 'gris_overshoot_prob.json')))
    em = m['emergent_distributions']

    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.8))

    # Panel A: Resolved direct-in-D safe-duration contours with 95% stratified bootstrap confidence bands
    ax = axes[0]
    colors_t = {'0.50': '#1f77b4', '1.00': '#2ca02c', '1.25': '#ff7f0e', '1.50': '#d62728'}
    resolved_by_r = {'0.05': [], '0.10': [], '0.25': [], '0.50': []}
    for Ts in m['T_stabs_C']:
        tk = f'{Ts:.2f}'
        col = colors_t[tk]
        for rk, ls, lw, alpha_fill in [('0.05', ':', 1.8, 0.14), ('0.10', '-', 2.0, 0.16),
                                       ('0.25', '--', 1.5, 0.10), ('0.50', '-.', 1.3, 0.08)]:
            entries = [e for e in m['contours_Dmax_025_ci'][tk][rk] if e['status'] == 'resolved']
            if len(entries) >= 2:
                resolved_by_r[rk].append(f'{Ts:.2f}')
                ps = np.array([e['P'] for e in entries])
                ds = np.array([e['D_max_yr'] for e in entries])
                dlo = np.array([e['ci95_yr'][0] for e in entries])
                dhi = np.array([e['ci95_yr'][1] for e in entries])
                ax.plot(ps, ds, color=col, ls=ls, lw=lw)
                ax.fill_between(ps, dlo, dhi, color=col, alpha=alpha_fill)

    h = [Line2D([0], [0], color=colors_t[f'{t:.2f}'], lw=2.0, label=f'$T_{{stab}}={t:.2f}^\\circ$C') for t in m['T_stabs_C']]
    for rk, ls, lw, pct in [('0.05', ':', 1.8, '5%'), ('0.10', '-', 2.0, '10%'), ('0.25', '--', 1.5, '25%'), ('0.50', '-.', 1.3, '50%')]:
        if resolved_by_r[rk]:
            h.append(Line2D([0], [0], color='k', lw=lw, ls=ls, label=f'{pct} ({", ".join(resolved_by_r[rk])} °C)'))
    ax.legend(handles=h, fontsize=6.6, loc='upper right')
    ax.set_yscale('log')
    ax.set_ylim(100, 6500)
    ax.set_xlim(1.65, 7.65)
    ax.set_xlabel('Peak warming $P$ (°C)')
    ax.set_ylabel('Resolved direct-in-$D$ $D_{\\max}$ (yr) with 95% CI')
    ax.set_title('(a) Resolved direct-in-$D$ contours & 95% CIs')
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
    ax.set_title(f'(b) Emergent equilibrium thresholds ($n_r={m["nr"]}$)')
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
    ax.set_title('(c) Single-factor main effects (4.0 °C, 1500 yr, $T_{\\mathrm{stab}}=1.0$ °C)', fontsize=8.8)
    ax.grid(alpha=0.25, axis='y')

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, 'fig3_contours_emergent_vardecomp.png'))
    plt.close(fig)


def fig4_sensitivities_willeit_conv():
    m = json.load(open(os.path.join(DATA, 'gris_overshoot_prob.json')))
    fig, axes = plt.subplots(1, 4, figsize=(18.5, 4.3))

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
    ax.set_title('(a) Trajectory-shape & red-noise')
    ax.legend(fontsize=7.0)
    ax.grid(alpha=0.25)

    # Panel B: Comparison to Willeit et al. (2026) EarthArXiv SLR_10kyr
    ax = axes[1]
    wc = m['willeit2026_comparison']
    Pk = [x['P_peak'] for x in wc]
    ax.plot(Pk, [x['ens_mean_SLR10kyr_m'] for x in wc], 'o-', color='#1f77b4', lw=2.0, label='Ensemble mean (10 kyr, D=1 kyr)')
    ax.plot(Pk, [x['ens_p95_SLR10kyr_m'] for x in wc], 's--', color='#d62728', lw=1.6, label='Ensemble 95th pct')
    ax.plot(Pk, [x['willeit2026_eq1_m'] for x in wc], 'k-.', lw=2.0, label='Willeit 2026 Eq. (1) (incl. orbit)')
    ax.set_xlabel('Peak global warming above PI (°C)')
    ax.set_ylabel('10-kyr GrIS SLR contribution (m)')
    ax.set_title('(b) 10-kyr SLR vs Willeit (2026)')
    ax.legend(fontsize=7.2)
    ax.grid(alpha=0.25)

    # Panel C: Full 24-structure radial grid convergence (nr = 41..241)
    ax = axes[2]
    gc = [x for x in m['convergence']['grid_dt_full24'] if abs(x['dt_yr'] - 20.0) < 0.1]
    drs = [x['dr_km'] for x in gc]
    for key, col, mk, lbl in [
        ('D0_1.00', '#2ca02c', 'o', '$D=0, T_s=1.00^\\circ$C'),
        ('D0_1.25', '#ff7f0e', 's', '$D=0, T_s=1.25^\\circ$C'),
        ('D0_1.50', '#d62728', '^', '$D=0, T_s=1.50^\\circ$C'),
        ('4.0_889_1.0', '#1f77b4', 'D', '(4.0 °C, 889 yr, 1.0 °C)'),
        ('4.0_1500_1.0', '#9467bd', 'v', '(4.0 °C, 1500 yr, 1.0 °C)'),
    ]:
        ax.plot(drs, [x['points'][key]['p025'] for x in gc], color=col, marker=mk, lw=1.6, label=lbl)
    ax.axvline(m['dr_km'], color='k', ls=':', lw=1.2, label=f'Nominal $n_r={m["nr"]}$ ({m["dr_km"]} km)')
    ax.invert_xaxis()
    ax.set_xlabel('Radial grid spacing $\\Delta r$ (km)')
    n_conv = gc[0].get('n_mc', 144)
    ax.set_ylabel(rf'Full 24-struct $P_{{\mathrm{{tip}}}}(<0.25 V_0)$ ($N={n_conv}$)')
    ax.set_title('(c) Spatial grid convergence ($n_r=41\\to241$)')
    ax.legend(fontsize=6.5, loc='lower right')
    ax.grid(alpha=0.25)

    # Panel D: Monte Carlo convergence with 95% Wilson CIs up to N=2400
    ax = axes[3]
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
    ax.set_ylabel('Tipping prob. at (4.0 °C, 1500 yr, 1.0 °C)')
    ax.set_title('(d) Monte Carlo convergence (95% CIs)')
    ax.legend(fontsize=7.0)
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
    ax.set_title(f'(b) 2D vs 1D ($n_r={m["nr"]}$) ensemble final SLR at $T_{{\\mathrm{{stab}}}}=1.0$ °C')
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
