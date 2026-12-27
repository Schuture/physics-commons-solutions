#!/usr/bin/env python3
"""Generate clean publication-quality PNG figures for PC-004845."""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    res = json.load(open(os.path.join(base, 'benchmark_results.json')))
    mms = json.load(open(os.path.join(base, 'mms_validation.json')))

    # Figure 1: AUROC vs Bg/B0 (Force-Free exhaust, Force-Free + same-Bg controls epsB=0, Force-Free + same-Bg controls epsB=0.05)
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.4), sharey=True)
    styles = [
        ('sqQ', r'$\sqrt{Q}$ (Swisdak 2016)', '#d62728', '-o'),
        ('Aphi', r'$A\emptyset_e$ (Scudder & Daughton 2008)', '#ff7f0e', '--s'),
        ('ueL_rev', r'Reversing $u_{eL}$', '#8c564b', ':^'),
        ('De_pos', r'$D_e = \mathbf{J}\cdot\mathbf{E}^\prime_e$', '#2ca02c', '-D'),
        ('mft_bidir', r'MFT bidir $|\mathbf{U}_\psi|$', '#1f77b4', '-P'),
        ('mft_div_ion_sc', r'MFT $|\nabla\!\cdot\!\mathbf{U}_{\psi,\mathrm{ion}}|/f_{ce}$ (4-sc)', '#9467bd', '--v'),
        ('mft_quad_sc', r'MFT quadrupole (4-sc)', '#17becf', '-^'),
        ('mft_div_and_De', r'Joint MFT$_{\mathrm{div}}$+$D_e$', '#000000', '-*'),
    ]
    ff_bgs = [(b, r) for b, r in [(0.5, 'ff_bg05'), (1.0, 'ff_bg1'), (2.0, 'ff_bg2'), (4.0, 'ff_bg4')]
              if r in res['main_sweep']]
    for ax, mode, title in [
        (axes[0], 'exhaust', '(a) Force-Free: vs. Exhaust Only'),
        (axes[1], 'matched_raw', r'(b) Force-Free: vs. Same-$B_g$ Controls ($\epsilon_B=0$)'),
        (axes[2], 'matched_reg05', r'(c) Force-Free: vs. Same-$B_g$ Controls ($\epsilon_B=0.05\,B_0$)'),
    ]:
        xs = [b for b, _ in ff_bgs]
        for key, lbl, col, fmt in styles:
            ys = []
            for _, rname in ff_bgs:
                if mode == 'exhaust':
                    ys.append(res['exhaust_only'][rname]['roc'][key]['auroc'])
                elif mode == 'matched_raw':
                    ys.append(res['main_sweep'][rname]['roc'][key]['auroc'])
                else:
                    ys.append(res['main_sweep_epsB05'][rname]['roc'][key]['auroc'])
            ax.plot(xs, ys, fmt, color=col, label=lbl, lw=1.8, ms=5.8)
        ax.axhline(0.5, color='gray', ls='--', lw=0.8, alpha=0.6)
        ax.set_xlabel(r'Guide field ratio $B_g / B_0$', fontsize=10.5)
        ax.set_title(title, fontsize=10.3)
        ax.set_xticks(xs)
        ax.set_ylim(0.15, 1.03)
        ax.grid(alpha=0.25)
    axes[0].set_ylabel('AUROC', fontsize=11)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncol=4, fontsize=8.3, framealpha=0.95, bbox_to_anchor=(0.5, 0.01))
    fig.suptitle(r'PC-004845: EDR Detection vs. Guide Field (fixed unperturbed $\psi$-saddle box, same-$B_g$ eq+wave+shear+thin controls, $m_i/m_e=25$, $d_{\rm sc}=4\,d_e$, $\sigma=0.5\,d_e$)', fontsize=10.2)
    fig.tight_layout(rect=[0, 0.11, 1, 0.94])
    fig.savefig(os.path.join(base, 'fig1_auroc_vs_bg.png'), dpi=160)
    plt.close(fig)

    # Figure 2: Sensitivities on ff_bg4 (fixed unperturbed mask + strictly matched bg4 controls!)
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.6), sharey=True)
    sd = res['sensitivities']['ff_bg4']
    s_keys = [
        ('sqQ', r'$\sqrt{Q}$', '#d62728', '-o'),
        ('Aphi', r'$A\emptyset_e$', '#ff7f0e', '--s'),
        ('De_pos', r'$D_e$', '#2ca02c', '-D'),
        ('mft_bidir', r'MFT bidir', '#1f77b4', '-P'),
        ('mft_div_ion_sc', r'MFT div$_{\rm ion}$ (4-sc)', '#9467bd', '--v'),
        ('mft_quad_sc', r'MFT quad (4-sc)', '#17becf', '-^'),
        ('mft_div_and_De', r'Joint MFT+$D_e$', '#000000', '-*'),
    ]
    panels = [
        (axes[0, 0], [(0.0, 'epsB_0.0'), (0.02, 'epsB_0.02'), (0.05, 'epsB_0.05'), (0.1, 'epsB_0.1')],
         r'Regularization $\epsilon_B / B_0$', r'(a) $1/B_p^2$ Regularization (matched $B_g/B_0=4$)'),
        (axes[0, 1], [(0, 'tilt_0deg'), (2, 'tilt_2deg'), (5, 'tilt_5deg'), (10, 'tilt_10deg'), (20, 'tilt_20deg')],
         r'LMN tilt $\sigma_\theta$ [deg]', r'(b) LMN Coordinate Tilt Error (fixed mask)'),
        (axes[1, 0], [(0.0, 'noise_0.0'), (0.5, 'noise_0.5'), (1.0, 'noise_1.0'), (2.0, 'noise_2.0')],
         r'Synthetic noise level', r'(c) Measurement Noise (fixed mask, $\epsilon_B=0$)'),
        (axes[1, 1], [(0.0, 'sigma_0.0de'), (0.25, 'sigma_0.25de'), (0.5, 'sigma_0.5de'), (1.0, 'sigma_1.0de')],
         r'Gaussian smoothing $\sigma / d_e$', r'(d) Spatial Smoothing (fixed mask, $24\,d_e^2$)'),
    ]
    for ax, pts, xl, ti in panels:
        xs = [p[0] for p in pts]
        for key, lbl, col, fmt in s_keys:
            ys = [sd[p[1]]['roc'][key]['auroc'] for p in pts]
            ax.plot(xs, ys, fmt, color=col, label=lbl, lw=1.7, ms=5.5)
        ax.axhline(0.5, color='gray', ls='--', lw=0.8, alpha=0.6)
        ax.set_xlabel(xl, fontsize=10)
        ax.set_title(ti, fontsize=10.3)
        ax.set_ylim(0.10, 1.03)
        ax.grid(alpha=0.25)
    axes[0, 0].set_ylabel('AUROC', fontsize=10)
    axes[1, 0].set_ylabel('AUROC', fontsize=10)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncol=4, fontsize=8.5, framealpha=0.95, bbox_to_anchor=(0.5, 0.01))
    fig.suptitle(r'PC-004845: Sensitivities at $B_g/B_0=4$ (fixed unperturbed $\psi$-saddle mask, strictly matched $B_g=4$ controls)', fontsize=11.4)
    fig.tight_layout(rect=[0, 0.07, 1, 0.95])
    fig.savefig(os.path.join(base, 'fig2_sensitivities_bg4.png'), dpi=160)
    plt.close(fig)

    # Figure 3: Negative-type breakdown heatmap across all 4 force-free guide fields (100% same-Bg controls)
    mets = ['sqQ', 'Dng', 'Aphi', 'De_pos', 'ueL_rev', 'mft_bidir', 'mft_div_ion_sc', 'mft_quad_sc', 'mft_div_and_De', 'uediff']
    mlbls = [r'$\sqrt{Q}$', r'$D_{ng}$', r'$A\emptyset_e$', r'$D_e$', r'$u_{eL}$ rev', 'MFT bi', 'MFT divI', 'MFT quad', 'Joint', r'$|\Delta u_e|$']
    ff_panels = [(r, ti) for r, ti in [
        ('ff_bg05', r'Force-Free $B_g/B_0=0.5$'),
        ('ff_bg1',  r'Force-Free $B_g/B_0=1$'),
        ('ff_bg2',  r'Force-Free $B_g/B_0=2$'),
        ('ff_bg4',  r'Force-Free $B_g/B_0=4$'),
    ] if r in res['neg_breakdown']]
    nrows, ncols = (2, 2) if len(ff_panels) > 2 else (1, len(ff_panels))
    fig, axes = plt.subplots(nrows, ncols, figsize=(12.8, 7.6 if nrows == 2 else 4.4))
    axes_flat = np.atleast_1d(axes).ravel()
    pool_order = ['exhaust', 'eq', 'wave', 'shear', 'thin']
    for ax, (rname, ti) in zip(axes_flat, ff_panels):
        nb = res['neg_breakdown'][rname]
        # Order pools cleanly: exhaust, eq, wave, shear, thin
        pools = []
        for tag in pool_order:
            for k in nb.keys():
                if (tag == 'exhaust' and k == 'exhaust') or (tag != 'exhaust' and f'_{tag}_' in k):
                    pools.append(k)
        ylbls = [p.replace('ctrl_', '') for p in pools]
        mat = np.array([[nb[p][m]['auroc'] for m in mets] for p in pools])
        im = ax.imshow(mat, vmin=0.0, vmax=1.0, cmap='RdYlGn', aspect='auto')
        ax.set_xticks(range(len(mets)))
        ax.set_xticklabels(mlbls, rotation=35, ha='right', fontsize=8.5)
        ax.set_yticks(range(len(pools)))
        ax.set_yticklabels(ylbls, fontsize=9)
        for i in range(len(pools)):
            for j in range(len(mets)):
                ax.text(j, i, f'{mat[i, j]:.2f}', ha='center', va='center', fontsize=7.6,
                        color='black' if 0.25 < mat[i, j] < 0.85 else 'white')
        ax.set_title(ti, fontsize=10.5)
    fig.subplots_adjust(left=0.09, right=0.89, bottom=0.10, top=0.89, wspace=0.28, hspace=0.40)
    cax = fig.add_axes([0.91, 0.14, 0.018, 0.72])
    fig.colorbar(im, cax=cax, label='AUROC')
    fig.suptitle(r'PC-004845: AUROC by Negative Control Type (100% same-$B_g$ controls, fixed $\psi$-saddle mask, $\epsilon_B=0$)', fontsize=11.8)
    fig.savefig(os.path.join(base, 'fig3_neg_breakdown.png'), dpi=160)
    plt.close(fig)

    # Figure 4: MMS real-event agyrotropy suppression & 4-sc finite-separation MFT divergence
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
    ev_order = ['20151016_bg0', '20151208_bg1', '20150908_bg3', '20161209_bg5']
    ev_lbls = ['2015-10-16\n(Bg/BL=0.05*)', '2015-12-08\n(Bg/BL=0.53)', '2015-09-08\n(Bg/BL=2.25)', '2016-12-09\n(Bg/BL=6.22)']
    x = np.arange(len(ev_order))
    w = 0.25
    sqQ_v = [mms[e]['edr_bis']['sqQ_max'] for e in ev_order]
    Dng_v = [mms[e]['edr_bis']['Dng_max'] for e in ev_order]
    Aphi_v = [mms[e]['edr_bis']['Aphi_max'] for e in ev_order]
    axes[0].bar(x - w, sqQ_v, w, label=r'$\sqrt{Q}$', color='#d62728')
    axes[0].bar(x,     Dng_v, w, label=r'$D_{ng}$', color='#1f77b4')
    axes[0].bar(x + w, Aphi_v, w, label=r'$A\emptyset_e$', color='#ff7f0e')
    axes[0].set_xticks(x); axes[0].set_xticklabels(ev_lbls, fontsize=8.5)
    axes[0].set_ylabel('Peak value in EDR window', fontsize=10)
    axes[0].set_title('(a) MMS Agyrotropy vs. Guide Field', fontsize=10.5)
    axes[0].legend(fontsize=8.5); axes[0].grid(axis='y', alpha=0.25)

    ev4 = ['20161209_bg5', '20151016_bg0', '20150908_bg3']
    l4 = ['2016-12-09\n(sep=5.3 $d_e$)', '2015-10-16\n(sep=6.2 $d_e$)', '2015-09-08\n(sep=120.8 $d_e$)']
    edr_d = [mms[e]['edr_bis']['mft_div_ion_fce'] for e in ev4]
    bg_med = [mms[e]['bg_summary']['mft_div_ion_fce']['med'] for e in ev4]
    bg_p90 = [mms[e]['bg_summary']['mft_div_ion_fce']['p90'] for e in ev4]
    x4 = np.arange(len(ev4))
    axes[1].bar(x4 - 0.18, edr_d, 0.34, label='EDR window max', color='#9467bd')
    axes[1].bar(x4 + 0.18, bg_med, 0.34, label='Non-selected 2 s bg med', color='#7f7f7f')
    axes[1].errorbar(x4 + 0.18, bg_med, yerr=[np.zeros(3), np.array(bg_p90) - np.array(bg_med)],
                     fmt='none', ecolor='black', capsize=4, label='Bg p90')
    axes[1].axhline(0.05, color='red', ls='--', lw=1.1, label=r'Qi+22 threshold ($0.05\,f_{ce}$)')
    axes[1].set_xticks(x4); axes[1].set_xticklabels(l4, fontsize=8.5)
    axes[1].set_ylabel(r'$|\nabla\!\cdot\!\mathbf{U}_{\psi,\mathrm{ion}}| / f_{ce}$', fontsize=10)
    axes[1].set_title(r'(b) MMS 4-sc MFT Divergence & $d_{\rm sc}$ Effect', fontsize=10.5)
    axes[1].legend(fontsize=7.6); axes[1].grid(axis='y', alpha=0.25)

    fig.suptitle('PC-004845: Real MMS Burst-Mode Cross-Check (*MVA Bg/BL for 2015-10-16)', fontsize=11.5)
    fig.tight_layout()
    fig.savefig(os.path.join(base, 'fig4_mms_crosscheck.png'), dpi=160)
    plt.close(fig)
    print("Saved fig1..fig4 in", base)


if __name__ == '__main__':
    main()
