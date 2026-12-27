#!/usr/bin/env python3
"""
Generate publication-grade figures for PC-009756:
  fig1_epm_crossover.png  - 2D EPM: (a) R^2(l0) collapse, (b) std(gam_f) non-monotonicity,
                            (c) mean gam_1 vs gam_f vs theories, (d) r(gamma) comparison
  fig2_epm_distributions.png - 2D EPM: P(gam_f) CDFs at N=128 (l0=0.025, 0.050, 0.075, 0.100)
                            comparing Emp, WL, PF_eq33, GW_2D, R0_1D_LOl0O, and N=512 / Beta / Weibull
  fig3_glass_results.png  - 2D swap-equilibrated glass: (a) sample stress-strain curves across Tini,
                            (b) P(gam_f | Tini, N=1024), (c) unloaded & early-loading CV R^2,
                            (d) Patinet local yield vs bulk gam_f + screening kappa_e^2
  fig4_glass_fss_conv.png - 2D glass FSS (N=1024, 2048, 4096) & dgam/ftol/equilibration convergence
"""
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats

plt.rcParams.update({'font.size': 10, 'axes.titlesize': 10.5, 'axes.labelsize': 10,
                     'legend.fontsize': 8, 'figure.dpi': 160, 'savefig.bbox': 'tight'})

def make_epm_figs(epm_data_dir, epm_out_dir, fig_dir):
    fdf = pd.read_csv(os.path.join(epm_out_dir, 'epm_forecast_deep.csv'))
    adf = pd.read_csv(os.path.join(epm_out_dir, 'epm_ablation_metrics.csv'))

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))

    # (a) Individual-specimen CV R^2 vs l0 at N=128 (Gaussian) + independent post-yield replay
    ax = axes[0, 0]
    sub = fdf[(fdf.N == 128) & (fdf.dist == 'Gauss')]
    rep_path = os.path.join(epm_out_dir, 'epm_replay_forecast.csv')
    if os.path.exists(rep_path):
        rdf = pd.read_csv(rep_path)
        rg = rdf[(rdf.N == 128) & (rdf.dist == 'Gauss')].sort_values('l0')
        if len(rg) > 0:
            yr = np.maximum(rg.r2_rerun.values, -0.15)
            ax.plot(rg.l0, yr, marker='*', ms=7, ls='-', color='#111111', lw=2.0,
                    label='Indep. post-yield replay')
            ax.fill_between(rg.l0, np.maximum(rg.r2_rerun_lo, -0.15),
                            np.minimum(rg.r2_rerun_hi, 1.02), color='#111111', alpha=0.10)
    nuc_path = os.path.join(epm_out_dir, 'epm_unloaded_nuclei_forecast.csv')
    if os.path.exists(nuc_path):
        ndf = pd.read_csv(nuc_path)
        ng = ndf[ndf.model == 'g2d_span'].sort_values('l0')
        if len(ng) > 0:
            yn = np.maximum(ng.r2.values, -0.15)
            ax.plot(ng.l0, yn, marker='h', ms=5, ls='--', color='#17becf', lw=1.7,
                    label='Unloaded 2D Eshelby nuc.')
            ax.fill_between(ng.l0, np.maximum(ng.r2_lo, -0.15),
                            np.minimum(ng.r2_hi, 1.02), color='#17becf', alpha=0.14)
    for m, lab, col, mk in [
        ('x1_weakest', 'Weakest site $x_{(1)}$', '#1f77b4', 'o'),
        ('min_w2', 'Min pair gap $w=2$', '#ff7f0e', 's'),
        ('min_line', 'Min line ($\\equiv$ mean)', '#2ca02c', '^'),
        ('all_unloaded_ridge', 'All unloaded (Ridge)', '#9467bd', 'D'),
        ('early_g1+0.01', 'Early $\\gamma_1+0.01$', '#d62728', 'v'),
        ('early_g1+0.05', 'Early $\\gamma_1+0.05$', '#8c564b', 'P'),
    ]:
        s = sub[sub.model == m].sort_values('l0')
        if len(s) == 0: continue
        y = np.maximum(s.r2.values, -0.15)
        ax.plot(s.l0, y, marker=mk, label=lab, color=col, lw=1.35, ms=4.2)
        ax.fill_between(s.l0, np.maximum(s.r2_lo, -0.15), np.minimum(s.r2_hi, 1.02), color=col, alpha=0.11)
    ax.axhline(0, color='k', ls='--', lw=0.8)
    ax.set_xlabel('Annealing disorder $l_0$')
    ax.set_ylabel('Out-of-sample / replay $R^2$ (clipped at $-0.15$)')
    ax.set_title('(a) 2D EPM ($N=128$): Tested Models vs. Field Replay')
    ax.set_ylim(-0.17, 1.05)
    ax.legend(loc='upper right', bbox_to_anchor=(0.99, 0.99), fontsize=6.1, framealpha=0.92, ncol=1)

    # (b) Non-monotonic std(gam_f) & f_1st vs l0
    ax = axes[0, 1]
    for N, col, mk in [(64, '#2ca02c', '^'), (128, '#1f77b4', 'o'), (256, '#d62728', 's'), (512, '#9467bd', 'D')]:
        s = adf[(adf.N == N) & (adf.model == 'PF_corr_2ax_S')].sort_values('l0')
        if len(s) == 0: continue
        ax.plot(s.l0, s.std_emp.values, marker=mk, color=col, lw=1.6, label=f'Emp $N={N}$')
        if N == 128:
            ax.plot(s.l0, s.std_pred.values, ls='--', color=col, lw=1.3, alpha=0.8, label='Theory $N=128$')
    ax.set_xlabel('Annealing disorder $l_0$')
    ax.set_ylabel('Failure-strain width $\\mathrm{std}(\\gamma_f)$')
    ax.set_title('(b) Non-Monotonic Width Narrowing')
    ax.set_ylim(0.002, 0.011)
    ax2 = ax.twinx()
    s128 = adf[(adf.N == 128) & (adf.model == 'PF_corr_2ax_S')].sort_values('l0')
    ax2.plot(s128.l0, s128.f1_emp, 'ko:', lw=1.4, ms=3.5, label='$f_{\\mathrm{1st}}$ emp')
    ax2.plot(s128.l0, s128.f1_pred, 'k-', lw=1.0, alpha=0.5, label='$f_{\\mathrm{1st}}$ theory')
    ax2.set_ylabel('Prob. 1st event fails ($f_{\\mathrm{1st}}$)')
    ax2.set_ylim(-0.03, 1.05)
    ax.legend(loc='upper left', fontsize=7.5)

    # (c) Mean gam_f vs zero-free-param theories at N=128
    ax = axes[1, 0]
    for m, lab, col, ls in [
        ('WL_r1', 'Weakest-link ($r=1$)', '#7f7f7f', ':'),
        ('PF_eq33_M2', 'PF Eq. (28)+(33) (fixed)', '#1f77b4', '-.'),
        ('PF_eq29_lit', 'PF literal Eq. (29)', '#17becf', '--'),
        ('PF_corr_1ax', '+ Force-bal. corr (1-ax)', '#2ca02c', '--'),
        ('PF_corr_2ax_S', '+ 2-ax + $\\Sigma(\\gamma)$ (0-p)', '#d62728', '-'),
    ]:
        s = adf[(adf.N == 128) & (adf.model == m)].sort_values('l0')
        if len(s) == 0: continue
        ax.plot(s.l0, s.mean_pred, ls=ls, color=col, lw=1.8, label=lab)
    se = adf[(adf.N == 128) & (adf.model == 'PF_corr_2ax_S')].sort_values('l0')
    ax.plot(se.l0, se.mean_emp, 'ko', ms=5, label='2D EPM empirical')
    ax.set_xlabel('Annealing disorder $l_0$')
    ax.set_ylabel('Mean failure strain $\\langle\\gamma_f\\rangle$')
    ax.set_title('(c) 2D EPM ($N=128$): Zero-Parameter Theory Ablation')
    ax.legend(loc='lower left', fontsize=7.5)

    # (d) KS statistic across annealing levels at N=128
    ax = axes[1, 1]
    for m, lab, col, mk in [
        ('WL_r1', 'Weakest-link ($r=1$)', '#7f7f7f', 'x'),
        ('PF_eq33_M2', 'PF Eq. (28)+(33)', '#1f77b4', 'o'),
        ('PF_eq29_lit', 'PF literal Eq. (29)', '#17becf', '^'),
        ('PF_corr_1ax', '+ Force-bal. corr (1-ax)', '#2ca02c', 's'),
        ('PF_corr_2ax', '+ 2-ax union', '#9467bd', 'D'),
        ('PF_corr_2ax_S', '+ $\\Sigma(\\gamma)$ (0-p)', '#d62728', 'v'),
    ]:
        s = adf[(adf.N == 128) & (adf.model == m)].sort_values('l0')
        if len(s) == 0: continue
        ax.plot(s.l0, s.ks, marker=mk, color=col, lw=1.6, label=lab)
    ax.axhline(1.36 / np.sqrt(300), color='k', ls=':', lw=0.9, label='$p=0.05$ KS ($n=300$)')
    ax.set_xlabel('Annealing disorder $l_0$')
    ax.set_ylabel('KS distance to empirical $P(\\gamma_f)$')
    ax.set_title('(d) Distribution Accuracy (KS Distance, $N=128$)')
    ax.set_ylim(0, 1.05)
    ax.legend(loc='upper left', fontsize=7.5)

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, 'fig1_epm_crossover.png'))
    plt.close(fig)

    # Fig 2: CDF comparison across l0 at N=128 and N=512
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from pf_corr_theory import eshelby_and_autocorr, cdf_from_model
    E1d_128, C1d_128, vf128 = eshelby_and_autocorr(128)
    E1d_512, C1d_512, vf512 = eshelby_and_autocorr(512)
    panels = [(128, 0.025, E1d_128, C1d_128, vf128), (128, 0.075, E1d_128, C1d_128, vf128),
              (128, 0.125, E1d_128, C1d_128, vf128), (512, 0.075, E1d_512, C1d_512, vf512)]
    for idx, (N, l0, E1d, C1d, vf) in enumerate(panels):
        ax = axes[idx // 2, idx % 2]
        fpath = os.path.join(epm_data_dir, f'epm_N{N}_G_l{l0:.3f}_summary.csv')
        if not os.path.exists(fpath): continue
        df = pd.read_csv(fpath)
        y = np.sort(df.gam_f.values)
        ax.step(y, np.arange(1, len(y)+1)/len(y), where='post', color='k', lw=2.2, label='2D EPM empirical')
        sd = l0 * np.sqrt(vf)
        g = np.linspace(y.min() - 0.03, y.max() + 0.03, 1500)
        c_wl = 1.0 - np.exp(-(N*N) * stats.norm.cdf(g - 1.0, 0.0, sd))
        c_pf, _ = cdf_from_model(g, sd, E1d, C1d, N, N_ev=16, M=2, use_corr=False, two_axis=False, use_sig=False, cond_surv=True)
        c_lit, _ = cdf_from_model(g, sd, E1d, C1d, N, N_ev=16, M=2, use_corr=False, two_axis=False, use_sig=False, eq29_lit=True, cond_surv=False)
        c_new, _ = cdf_from_model(g, sd, E1d, C1d, N, N_ev=48, M=16, use_corr=True, two_axis=True, use_sig=True, cond_surv=True)
        ax.plot(g, c_wl, color='#7f7f7f', ls=':', lw=1.4, label='Weakest-link ($r=1$)')
        ax.plot(g, c_pf, color='#1f77b4', ls='-.', lw=1.6, label='PF Eq. (28)+(33)')
        ax.plot(g, c_lit, color='#17becf', ls='--', lw=1.4, label='PF literal Eq. (29)')
        ax.plot(g, c_new, color='#d62728', ls='-', lw=1.8, label='PF+corr+2ax+$\\Sigma(\\gamma)$')
        ax.set_xlabel('Strain $\\gamma$')
        ax.set_ylabel('$P_{\\mathrm{cumul}}(\\gamma_f \\leq \\gamma)$')
        ax.set_title(f'$N={N}$, Gaussian $l_0={l0:.3f}$ ($n={len(y)}$)')
        ax.set_xlim(y.min() - 0.025, y.max() + 0.025)
        ax.set_ylim(-0.02, 1.03)
        if idx == 0: ax.legend(loc='upper left', fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, 'fig2_epm_distributions.png'))
    plt.close(fig)

def make_glass_figs(glass_data_dir, glass_out_dir, fig_dir):
    ss_path = os.path.join(glass_out_dir, 'glass_summary_stats.csv')
    if not os.path.exists(ss_path):
        return
    ss = pd.read_csv(ss_path)
    fdf = pd.read_csv(os.path.join(glass_out_dir, 'glass_forecast_metrics.csv'))
    ddf = pd.read_csv(os.path.join(glass_out_dir, 'glass_dist_metrics.csv'))

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))
    # (a) Representative stress-strain curves across Tini at N=1024
    ax = axes[0, 0]
    n1024 = ss[ss.N == 1024].sort_values('Tini')
    colors = plt.cm.viridis(np.linspace(0.05, 0.90, max(len(n1024), 1)))
    for (_, row), col in zip(n1024.iterrows(), colors):
        tp = os.path.join(glass_data_dir, f"{row.tag}_traj.csv")
        if not os.path.exists(tp): continue
        t = pd.read_csv(tp)
        s0 = t[t['sample'] == 0]
        ax.plot(s0.gam, s0.sig, color=col, lw=1.3, label=f'$T_{{\\mathrm{{ini}}}}={row.Tini:.3f}$')
    ax.set_xlabel('Shear strain $\\gamma$')
    ax.set_ylabel('Shear stress $\\sigma_{xy}$')
    ax.set_title('(a) 2D Swap Glass ($N=1024$): Single-Specimen Curves')
    ax.legend(loc='upper left')

    # (b) Empirical P(gam_f) CDFs at N=1024 across Tini
    ax = axes[0, 1]
    for (_, row), col in zip(n1024.iterrows(), colors):
        mp = os.path.join(glass_out_dir, f"{row.tag}_merged.csv")
        if not os.path.exists(mp): continue
        m = pd.read_csv(mp)
        y = np.sort(m.gam_f.dropna().values)
        ax.step(y, np.arange(1, len(y)+1)/len(y), where='post', color=col, lw=1.8,
                label=f'$T={row.Tini:.3f}$ ($\\mu={y.mean():.3f},\\,\\sigma={y.std():.3f}$)')
    ax.set_xlabel('Failure strain $\\gamma_f$')
    ax.set_ylabel('$P_{\\mathrm{cumul}}(\\gamma_f)$')
    ax.set_title('(b) $P(\\gamma_f)$ Across Annealing ($N=1024$)')
    ax.legend(loc='upper left', fontsize=7.5)

    # (c) Held-out 5-fold CV R^2 for unloaded and early-loading observables at N=1024
    ax = axes[1, 0]
    models = ['bulk_unloaded', 'soft_modes_only', 'local_fields_only', 'patinet_only',
              'all_unloaded', 'early_e03', 'early_e04', 'early_e05']
    mlabs = ['Bulk', 'Soft\nmodes', 'Local\nfields', 'Patinet', 'All\nunload', 'Early\n3%', 'Early\n4%', 'Early\n5%']
    x = np.arange(len(models))
    w = 0.75 / max(len(n1024), 1)
    for j, ((_, row), col) in enumerate(zip(n1024.iterrows(), colors)):
        sub = fdf[(fdf.tag == row.tag) & (fdf.target == 'gam_f')]
        vals = []
        for mn in models:
            r = sub[sub.model == mn]
            vals.append(max(float(r.r2.iloc[0]), -0.35) if len(r) else 0.0)
        ax.bar(x + (j - (len(n1024)-1)/2)*w, vals, width=w, color=col, label=f'$T={row.Tini:.3f}$')
    ax.axhline(0, color='k', lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(mlabs, fontsize=8)
    ax.set_ylabel('Held-out 5-fold CV $R^2$ (clipped at $-0.35$)')
    ax.set_title('(c) Specimen-by-Specimen Forecasting ($N=1024$)')
    ax.legend(loc='upper left', fontsize=7.5)

    # (d) Screening kappa_e^2 at shear band vs first microplastic event + LO-Tini-O KS
    ax = axes[1, 1]
    loto = ddf[ddf.N == 1024]
    tvals = sorted(n1024.Tini.values)
    tx = np.arange(len(tvals))
    for k_i, (mn, lab, col) in enumerate([
        ('Null_pooled_LOTO', 'Null pooled (LO-$T$-O)', '#7f7f7f'),
        ('Gauss_from_e0_LOTO', 'Gauss from $e_0$ (LO-$T$-O)', '#1f77b4'),
        ('Patinet_WL_scaled_LOTO', 'Patinet WL (LO-$T$-O)', '#d62728'),
        ('Weibull_insample', 'Weibull (in-sample)', '#2ca02c'),
    ]):
        ks_v = []
        for tv in tvals:
            r = loto[(np.isclose(loto.Tini, tv)) & (loto.model == mn)]
            ks_v.append(float(r.ks.iloc[0]) if len(r) else np.nan)
        ax.plot(tx, ks_v, marker='o', color=col, lw=1.6, label=lab)
    ax.set_xticks(tx); ax.set_xticklabels([f'{v:.3f}' for v in tvals])
    ax.set_xlabel('$T_{\\mathrm{ini}}$')
    ax.set_ylabel('KS distance to $P(\\gamma_f)$')
    ax.set_title('(d) Held-Out Annealing Distribution Error ($N=1024$)')
    ax.set_ylim(0, 1.05)
    ax.legend(loc='upper left', fontsize=7.5)

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, 'fig3_glass_results.png'))
    plt.close(fig)

    # Fig 4: Glass FSS (N=1024, 2048, 4096) & width scaling
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.8))
    ax = axes[0]
    for Tini in sorted(ss.Tini.unique()):
        s = ss[np.isclose(ss.Tini, Tini)].sort_values('N')
        if len(s) < 2: continue
        se_mean = s.gam_f_std / np.sqrt(np.maximum(s.n_valid_f, 1))
        ax.errorbar(s.L, s.gam_f_mean, yerr=se_mean, marker='o', lw=1.6, capsize=3, label=f'$T={Tini:.3f}$')
    ax.set_xlabel('Linear box size $L = \\sqrt{N}$')
    ax.set_ylabel('$\\langle \\gamma_f \\rangle \\pm \\mathrm{SE}$')
    ax.set_title('(a) Glass Finite-Size Scaling: Mean $\\gamma_f(L)$')
    ax.legend()

    ax = axes[1]
    for Tini in sorted(ss.Tini.unique()):
        s = ss[np.isclose(ss.Tini, Tini)].sort_values('N')
        if len(s) < 2: continue
        ax.plot(s.L, s.gam_f_std, marker='s', lw=1.6, label=f'$T={Tini:.3f}$')
    ax.set_xlabel('Linear box size $L = \\sqrt{N}$')
    ax.set_ylabel('$\\mathrm{std}(\\gamma_f)$')
    ax.set_title('(b) Glass Finite-Size Scaling: Width $\\sigma_{\\gamma_f}(L)$')
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, 'fig4_glass_fss.png'))
    plt.close(fig)

if __name__ == '__main__':
    epm_d, epm_o, gl_d, gl_o, fd = sys.argv[1:6]
    os.makedirs(fd, exist_ok=True)
    make_epm_figs(epm_d, epm_o, fd)
    make_glass_figs(gl_d, gl_o, fd)
    print(f"Saved figures to {fd}")
