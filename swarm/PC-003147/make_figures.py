#!/usr/bin/env python3
"""Generate summary figures for submission/PC-003147/."""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DIR = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(DIR, 'data')
FIG = os.path.join(DIR, 'figures')
os.makedirs(FIG, exist_ok=True)


def fig1_najlaoui():
    d = json.load(open(os.path.join(DATA, 'najlaoui2025_extracted.json')))
    c = json.load(open(os.path.join(DATA, 'najlaoui_closure_results.json')))
    eu = d['all_channels_p12']['Q_e_unsheared']
    es = d['all_channels_p12']['Q_e_sheared']
    gkw_tot = np.array([x['gkw_tot'] for x in eu + es])
    tglf_tot = np.array([x['tglf_tot'] for x in eu + es])
    gkw_apar = np.array([x['gkw_apar'] for x in eu + es])
    tglf_apar = np.array([x['tglf_apar'] for x in eu + es])
    sh = np.array([0]*len(eu) + [1]*len(es))

    m2 = next(r for r in c['models_tglf_phi_base'] if r['model'].startswith('M2:'))
    m4 = next(r for r in c['models_tglf_phi_base'] if r['model'].startswith('M4:'))
    m3h = next(r for r in c['models_gkw_phi_hybrid'] if r['model'].startswith('M3-'))

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    # Panel A: Total Qe parity (TGLF vs M2 LOO vs M3-hybrid LOO)
    ax = axes[0]
    lim = [0, 31]
    ax.plot(lim, lim, 'k--', lw=1, label='1:1')
    ax.scatter(gkw_tot[sh==0], tglf_tot[sh==0], c='#d62728', marker='s', s=42, alpha=0.85, label='TGLF (unsheared, 64.7%)')
    ax.scatter(gkw_tot[sh==1], tglf_tot[sh==1], c='#1f77b4', marker='s', s=42, alpha=0.85, label='TGLF (sheared)')
    ax.scatter(gkw_tot, m4['loo_pred_tot'], c='#2ca02c', marker='^', s=46, alpha=0.9, label=f"M4 TGLF-phi+MTM LOO ({m4['rms_tot_loo']:.1f}%)")
    ax.scatter(gkw_tot, m3h['loo_pred_tot'], c='#9467bd', marker='o', s=32, alpha=0.9, label=f"M3h GKW-phi^2.2 LOO ({m3h['rms_tot_loo']:.1f}%)")
    ax.set_xlabel('GKW nonlinear $Q_e/Q_{GB}$')
    ax.set_ylabel('Predicted $Q_e/Q_{GB}$')
    ax.set_title('Najlaoui 2025 JET #75225 (N=13): Total $Q_e$')
    ax.legend(fontsize=7.5, loc='upper left')
    ax.grid(alpha=0.25)

    # Panel B: Magnetic flutter Qe(Apar) vs Qe(phi) power law (alpha=2.19)
    ax = axes[1]
    gkw_phi = np.array([x['gkw_phi'] for x in eu + es])
    ax.scatter(gkw_phi[sh==0], gkw_apar[sh==0], c='#d62728', marker='o', s=50, label='GKW unsheared ($\\gamma_{EN}=0$)')
    ax.scatter(gkw_phi[sh==1], gkw_apar[sh==1], c='#1f77b4', marker='D', s=50, label='GKW sheared ($\\gamma_{EN}=0.05$)')
    ax.scatter(gkw_phi, tglf_apar, c='gray', marker='x', s=38, label='TGLF $Q_e(A_\\parallel)$ (100.4% err)')
    xg = np.linspace(0.05, 11.5, 100)
    th = m3h['theta_full']
    ax.plot(xg, th[0]*(xg**th[1]), 'k-', lw=1.6, label=f'Fit: {th[0]:.3f}$\\,[Q_e(\\phi)]^{{{th[1]:.2f}}}$')
    ax.set_xlabel('GKW $Q_e(\\phi)/Q_{GB}$')
    ax.set_ylabel('$Q_e(A_\\parallel)/Q_{GB}$')
    ax.set_title('Quadratic Flutter Scaling ($\\alpha\\approx 2.2$)')
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.25)

    # Panel C: Fig. 13 k_theta*rho_s spectra (Case 4 vs Case 12)
    ax = axes[2]
    for cn, ls, lbl_suf in [('Case_4', '--', 'C4 ($\\gamma_E=0$)'), ('Case_12', '-', 'C12 ($\\gamma_E=0.05$)')]:
        sp = d['fig13_Qe_spectra_clean'][cn]
        gp = np.array(sp['gkw_phi']); ga = np.array(sp['gkw_apar'])
        ax.plot(gp[:,0], gp[:,1], color='#1f77b4', ls=ls, marker='o', ms=3.5, label=f'GKW $\\phi$ {lbl_suf}')
        ax.plot(ga[:,0], ga[:,1], color='#d62728', ls=ls, marker='^', ms=3.5, label=f'GKW $A_\\parallel$ {lbl_suf}')
    ax.set_xlabel('$k_\\theta\\rho_s$')
    ax.set_ylabel('$Q_e(k_\\theta)/Q_{GB}$')
    ax.set_title('Fig. 13 Spectra: Flat MTM Flutter Tail')
    ax.legend(fontsize=7.2)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'fig1_najlaoui_closure.png'), dpi=160)
    plt.close(fig)


def fig2_dns_turnoffs_shear():
    s = json.load(open(os.path.join(DATA, 'dns_analysis_summary.json')))
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    # Panel A: MTM turn-offs
    for ax, reg, title in [(axes[0], 'MTM', 'MTM Turn-Offs ($\\kappa_B=0$)'), (axes[1], 'HYB2', 'HYB2 Turn-Offs ($\\kappa_B=0.025$)')]:
        rows = [r for r in s['turnoffs'][reg] if r['converged']]
        if not rows:
            ax.set_title(title + ' (none)'); continue
        labels = [r['variant'].replace('no_zf_', 'no ') for r in rows]
        x = np.arange(len(rows))
        qe_es = [r['Qe_es'] for r in rows]; qe_em = [r['Qe_em'] for r in rows]
        se_es = [r['Qe_es_se'] for r in rows]; se_em = [r['Qe_em_se'] for r in rows]
        w = 0.36
        ax.bar(x - w/2, qe_es, w, yerr=se_es, capsize=2, label='$Q_e^{\\rm es}$', color='#1f77b4')
        ax.bar(x + w/2, qe_em, w, yerr=se_em, capsize=2, label='$Q_e^{\\rm em}$ (flutter)', color='#d62728')
        if reg == 'HYB2':
            ax.set_yscale('symlog', linthresh=1.0)
            ax.set_ylim(-0.2, 1e4)
            for xi, emv in zip(x, qe_em):
                ax.text(xi + w/2, max(emv, 0.05) * 1.15 + 0.1, f'{emv:.2f}', ha='center', va='bottom', fontsize=7.5, color='#d62728')
        ax.set_xticks(x); ax.set_xticklabels(labels, rotation=28, ha='right', fontsize=8)
        ax.set_ylabel('Time-averaged heat flux')
        ax.set_title(title)
        ax.legend(fontsize=8)
        ax.grid(axis='y', alpha=0.25)

    # Panel C: Equilibrium ExB shear scan
    ax = axes[2]
    for reg, col in [('HYB2', '#1f77b4'), ('MTM', '#d62728')]:
        rows = [r for r in s['shear_scan'][reg] if r['converged']]
        if not rows: continue
        gE = [r['gE_max'] for r in rows]
        ff = [100*r['flutter_frac'] for r in rows]
        ax.plot(gE, ff, '-o', color=col, label=f'{reg}: flutter frac (%)')
    ax.set_xlabel('Max imposed shear $\\gamma_{E,\\max} = V_E k_0$')
    ax.set_ylabel('Magnetic flutter fraction $Q_e^{\\rm em}/Q_e^{\\rm tot}$ (%)')
    ax.set_title('Equilibrium $E\\times B$ Shear Scan')
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'fig2_dns_turnoffs_shear.png'), dpi=160)
    plt.close(fig)


def fig3_convergence():
    s = json.load(open(os.path.join(DATA, 'dns_analysis_summary.json')))
    rows = [r for r in s['convergence'] if r['converged'] and r['name'] in ('A_MTM_full','D2_MTM_96x48','D2_MTM_128x64','D2_MTM_dt_half','D2_MTM_nu4_lo','D_MTM_L12pi','D_MTM_L24pi','D_MTM_seed2')]
    if not rows:
        return
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.2))
    ax = axes[0]
    labels = [r['label'].replace('MTM ', '') for r in rows]
    x = np.arange(len(rows))
    ax.errorbar(x - 0.12, [r['Qe_es'] for r in rows], yerr=[r['Qe_es_se'] for r in rows], fmt='o', capsize=3, label='$Q_e^{\\rm es}$')
    ax.errorbar(x + 0.12, [r['Qe_em'] for r in rows], yerr=[r['Qe_em_se'] for r in rows], fmt='s', capsize=3, label='$Q_e^{\\rm em}$')
    ax.set_xticks(x); ax.set_xticklabels(labels, rotation=22, ha='right', fontsize=8.5)
    ax.set_ylabel('Time-averaged heat flux')
    ax.set_title('MTM DNS Convergence (incl. 128x64, dt/2, L, seed)')
    ax.legend(); ax.grid(alpha=0.25)

    ax = axes[1]
    z = s['zhang2026_dns_scaling']
    if 'MTM_hb_scan' in z:
        hb = np.array(z['MTM_hb_scan']['hat_beta']); rm = np.array(z['MTM_hb_scan']['r_MR_rms'])
        ax.loglog(hb, rm, 'o-', color='#d62728', label=f"MTM $r_{{MR}}$ (slope={z['MTM_hb_scan']['power_law_exp']:.2f})")
    if 'KBM_hb_scan' in z:
        hb = np.array(z['KBM_hb_scan']['hat_beta']); rm = np.array(z['KBM_hb_scan']['r_MR_rms'])
        ax.loglog(hb, rm, 's-', color='#1f77b4', label=f"KBM $r_{{MR}}$ (slope={z['KBM_hb_scan']['power_law_exp']:.2f})")
    ax.set_xlabel('$\\hat{\\beta} = (\\beta_e/2)(qR_0/L_\\perp)^2$')
    ax.set_ylabel('RMS Maxwell / Reynolds stress ratio $r_{\\rm MR}$')
    ax.set_title('Stress Ratio Scaling (cf. Zhang+26 Eq. 36)')
    ax.legend(); ax.grid(which='both', alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'fig3_convergence_and_rmr.png'), dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    fig1_najlaoui()
    fig2_dns_turnoffs_shear()
    fig3_convergence()
    print('Saved figures to', FIG)
