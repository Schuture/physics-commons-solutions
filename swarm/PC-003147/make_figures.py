#!/usr/bin/env python3
"""Generate summary figures for PC-003147."""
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

    m4 = next(r for r in c['models_tglf_phi_base'] if r['model'].startswith('M4:'))
    m4_12 = next(r for r in c['n12_without_case12']['models_tglf_phi_base'] if r['model'].startswith('M4:'))
    m2h = next(r for r in c['models_gkw_phi_hybrid'] if r['model'].startswith('M2-'))
    m3h = next(r for r in c['models_gkw_phi_hybrid'] if r['model'].startswith('M3-'))
    m3h_12 = next(r for r in c['n12_without_case12']['models_gkw_phi_hybrid'] if r['model'].startswith('M3-'))

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))
    # Panel A: Total Qe parity (TGLF vs M4 LOO vs M2-hybrid LOO; note M3-hybrid C12 blow-up)
    ax = axes[0]
    lim = [0, 32]
    ax.plot(lim, lim, 'k--', lw=1, label='1:1')
    ax.scatter(gkw_tot[sh==0], tglf_tot[sh==0], c='#d62728', marker='s', s=40, alpha=0.85, label='TGLF unsheared (64.7%; N=12: 55.7%)')
    ax.scatter(gkw_tot[sh==1], tglf_tot[sh==1], c='#1f77b4', marker='s', s=40, alpha=0.85, label='TGLF sheared')
    ax.scatter(gkw_tot, m4['loo_pred_tot'], c='#2ca02c', marker='^', s=46, alpha=0.9,
               label=f"M4 TGLF-$\\phi$ LOO ({m4['rms_tot_loo']:.1f}%; N=12: {m4_12['rms_tot_loo']:.1f}%)")
    ax.scatter(gkw_tot, m2h['loo_pred_tot'], c='#ff7f0e', marker='d', s=34, alpha=0.9,
               label=f"M2h GKW-$\\phi$ LOO ({m2h['rms_tot_loo']:.1f}%)")
    ax.scatter(gkw_tot[:12], m3h['loo_pred_tot'][:12], c='#9467bd', marker='o', s=26, alpha=0.75,
               label=f"M3h GKW-$\\phi^\\alpha$ LOO ({m3h['rms_tot_loo']:.1f}%, C12 off-scale)")
    ax.annotate(f"M3h C12 LOO: {m3h['loo_pred_tot'][12]:.1f}\n(+122%, off-scale)",
                xy=(gkw_tot[12], 31.6), xytext=(17.8, 28.8),
                arrowprops=dict(arrowstyle='->', color='#9467bd', lw=1.2),
                fontsize=7.2, color='#9467bd', fontweight='bold')
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel('GKW nonlinear $Q_e/Q_{GB}$')
    ax.set_ylabel('Predicted $Q_e/Q_{GB}$')
    ax.set_title('Najlaoui 2025 JET #75225 (N=13): Total $Q_e$')
    ax.legend(fontsize=6.5, loc='upper left', framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel B: Magnetic flutter Qe(Apar) vs Qe(phi): Case-12 leverage in M3-hybrid
    ax = axes[1]
    gkw_phi = np.array([x['gkw_phi'] for x in eu + es])
    ax.scatter(gkw_phi[sh==0], gkw_apar[sh==0], c='#d62728', marker='o', s=48, label='GKW unsheared ($\\gamma_{EN}=0$)')
    ax.scatter(gkw_phi[sh==1], gkw_apar[sh==1], c='#1f77b4', marker='D', s=48, label='GKW sheared ($\\gamma_{EN}=0.05$)')
    ax.scatter(gkw_phi, tglf_apar, c='gray', marker='x', s=36, label='TGLF $Q_e(A_\\parallel)$ (100.4% err)')
    xg = np.linspace(0.05, 11.5, 200)
    th13 = m3h['theta_full']
    th12 = m3h_12['theta_full']
    ax.plot(xg, th13[0]*(xg**th13[1]), 'k-', lw=1.6,
            label=f'N=13: {th13[0]:.3f}$\\,[Q_e(\\phi)]^{{{th13[1]:.2f}}}$ (LOO {m3h["rms_apar_loo"]:.0f}%)')
    ax.plot(xg, th12[0]*(xg**th12[1]), color='#9467bd', ls='--', lw=1.6,
            label=f'N=12 (no C12): {th12[0]:.4f}$\\,[Q_e(\\phi)]^{{{th12[1]:.2f}}}$')
    ax.annotate(f"N=12 fit at C12:\n$Q_e(A_\\parallel)={m3h['loo_pred_apar'][12]:.1f}$",
                xy=(9.0, 21.2), xytext=(6.0, 17.5),
                arrowprops=dict(arrowstyle='->', color='#9467bd', lw=1.1),
                fontsize=7.1, color='#9467bd')
    ax.set_xlim(-0.3, 11.7); ax.set_ylim(-1.2, 22.5)
    ax.set_xlabel('GKW $Q_e(\\phi)/Q_{GB}$')
    ax.set_ylabel('$Q_e(A_\\parallel)/Q_{GB}$')
    ax.set_title('Flutter vs $Q_e(\\phi)$: Case-12 Leverage')
    ax.legend(fontsize=6.5, loc='upper left', framealpha=0.92)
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


def fig4_ajay_check():
    p = os.path.join(DATA, 'ajay_flattening_check.json')
    if not os.path.exists(p):
        return
    d = json.load(open(p))
    s_dns = json.load(open(os.path.join(DATA, 'dns_analysis_summary.json')))
    orig_mtm = {r['variant']: r for r in s_dns['turnoffs']['MTM']}
    pooled = d['pooled_t70_140_2seed']
    r96_map = {
        'full': d['runs']['MTM_96_t100_full_s1']['result']['stats'],
        'no_zf_Te': d['runs']['MTM_96_t100_noTe_s1']['result']['stats'],
        'no_zf_psi': d['runs']['MTM_96_t100_noPsi_s1']['result']['stats'],
        'no_zf_phi': d['runs']['MTM_96_t100_noPhi_s1']['result']['stats'],
    }
    r128_f = d['runs']['MTM_128_t100_full_s1']['result']['stats']
    r128_n = d['runs']['MTM_128_t100_noTe_s1']['result']['stats']

    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.4))

    # Panel A: Flutter heat flux Qe_em across windows & resolutions
    ax = axes[0]
    variants = ['full', 'no_zf_Te', 'no_zf_psi', 'no_zf_phi']
    x = np.arange(len(variants))
    w = 0.20
    y_orig = [orig_mtm[v]['Qe_em'] for v in variants]
    e_orig = [orig_mtm[v]['Qe_em_se'] for v in variants]
    y_pool = [pooled[v]['Qe_em'] for v in variants]
    e_pool = [pooled[v]['Qe_em_se'] for v in variants]
    y_96 = [r96_map[v]['Qe_em'] for v in variants]
    e_96 = [r96_map[v]['Qe_em_se'] for v in variants]
    ax.bar(x - 1.5*w, y_orig, w, yerr=e_orig, capsize=2.0, color='#1f77b4', label='64x32 t=35..70 (s1)')
    ax.bar(x - 0.5*w, y_pool, w, yerr=e_pool, capsize=2.0, color='#d62728', label='64x32 t=70..140 (2-seed)')
    ax.bar(x + 0.5*w, y_96,   w, yerr=e_96,   capsize=2.0, color='#2ca02c', label='96x48 t=50..100 (s1)')
    ax.bar([0 + 1.5*w, 1 + 1.5*w], [r128_f['Qe_em'], r128_n['Qe_em']], w,
           yerr=[r128_f['Qe_em_se'], r128_n['Qe_em_se']], capsize=2.0, color='#9467bd', label='128x64 t=50..100 (s1)')
    ax.annotate('no $T_e$ surge: 1.39x–1.85x\n(128x64: +2.61$\\sigma$; Ajay+23: 3.56x)',
                xy=(1.0, 7.25), xytext=(-0.42, 10.6),
                arrowprops=dict(arrowstyle='->', color='#333333', lw=1.0),
                fontsize=6.9, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(['full', 'no $T_e$', 'no $\\psi$', 'no $\\phi$'], fontsize=8.5)
    ax.set_ylim(0, 13.2)
    ax.set_ylabel('Flutter electron heat flux $Q_e^{\\rm em}$')
    ax.set_title('MTM Turn-Off Robustness (cf. Ajay+23 Sec. 5)')
    ax.legend(fontsize=6.4, loc='upper right', framealpha=0.95)
    ax.grid(axis='y', alpha=0.25)

    # Panel B: Radial effective temperature gradient kTe_eff(x)/kTe
    ax = axes[1]
    pr_s1 = d['runs']['MTM_64_t140_full_s1']['result']['profiles']
    pr_s2 = d['runs']['MTM_64_t140_full_s2']['result']['profiles']
    pr_128 = d['runs']['MTM_128_t100_full_s1']['result']['profiles']
    xn = np.array(pr_s1['x']) / (16.0 * np.pi)
    xn128 = np.array(pr_128['x']) / (16.0 * np.pi)
    ax.axhline(1.0, color='k', ls=':', lw=1.0, label='Uniform ($\\kappa_{Te}^{\\rm eff}=\\kappa_{Te}$)')
    ax.axvline(0.0, color='gray', ls='--', lw=0.9, alpha=0.7, label='Rational surfaces ($B_{0y}=0$)')
    ax.axvline(0.5, color='gray', ls='--', lw=0.9, alpha=0.7)
    ax.plot(xn, pr_s1['kTe_eff_over_kTe'], color='#1f77b4', alpha=0.55, lw=1.1, label='64x32 t=70..140 (s1)')
    ax.plot(xn, pr_s2['kTe_eff_over_kTe'], color='#ff7f0e', alpha=0.55, lw=1.1, label='64x32 t=70..140 (s2)')
    ax.plot(xn128, pr_128['kTe_eff_over_kTe'], color='#9467bd', alpha=0.75, lw=1.3, label='128x64 t=50..100')
    ax.plot(xn, 1.0 - np.array(d['dT_sym_over_kTe']), color='#d62728', lw=2.0, label='64x32 symmetrized avg')
    ax.set_xlabel('$x / L_x$')
    ax.set_ylabel('$\\kappa_{Te}^{\\rm eff}(x) / \\kappa_{Te}$')
    ax.set_title('Radial Corrugation (Broad vs LMRS-Pinned)')
    ax.legend(fontsize=6.5, loc='lower right', framealpha=0.9)
    ax.grid(alpha=0.25)

    # Panel C: Tertiary linear stability (Ajay+23 Sec. 4)
    ax = axes[2]
    tert = d['tertiary_stability']
    kys = [r['ky'] for r in tert]
    gu = [r['uniform']['gamma'] for r in tert]
    gc = [r['corrugated_sym']['gamma'] for r in tert]
    gs1 = [r['corrugated_s1']['gamma'] for r in tert]
    ax.plot(kys, gu, 'k-o', ms=4.5, lw=1.6, label='Uniform $\\kappa_{Te}=5$')
    ax.plot(kys, gc, 'r-s', ms=4.5, lw=1.6, label='Symmetrized $\\kappa_{Te}^{\\rm eff}(x)$ (-9%..-63%)')
    ax.plot(kys, gs1, 'b--^', ms=4.0, lw=1.2, alpha=0.75, label='Seed-1 $\\kappa_{Te}^{\\rm eff}(x)$')
    ax.set_xlabel('$k_y \\rho_s$')
    ax.set_ylabel('Linear MTM growth rate $\\gamma$')
    ax.set_title('Tertiary Stability Check (cf. Ajay+23 Sec. 4)')
    ax.legend(fontsize=7.2)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'fig4_ajay_zonal_te_check.png'), dpi=160)
    plt.close(fig)


def fig5_dns_closure_nu15():
    p_nu = os.path.join(DATA, 'nu15_saturation_check.json')
    p_sum = os.path.join(DATA, 'dns_analysis_summary.json')
    if not (os.path.exists(p_nu) and os.path.exists(p_sum)):
        return
    nu = json.load(open(p_nu))
    s = json.load(open(p_sum))
    sens = s['ql_closure_cv']['nu15_saturation_sensitivity']
    db = s['dns_ql_db']

    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.5))

    # Panel A: C_MTM_nu1.5 time trace (64x32 seed 1 & 2, plus 96x48 grid check)
    ax = axes[0]
    tr1 = nu['runs']['seed1']['trace']
    tr2 = nu['runs']['seed2']['trace']
    t1 = [r['t'] for r in tr1]; q1 = [r['Qe_em'] for r in tr1]
    t2 = [r['t'] for r in tr2]; q2 = [r['Qe_em'] for r in tr2]
    ax.axvspan(35, 70, color='#d62728', alpha=0.12, label='Orig. t=35..70 (0.54, unsat.)')
    ax.axvspan(70, 140, color='#ff7f0e', alpha=0.12, label='t=70..140 (2.56, overshoot)')
    ax.axvspan(140, 280, color='#2ca02c', alpha=0.10, label='t=140..280 (1.83±0.20, stat.)')
    ax.plot(t1, q1, color='#1f77b4', lw=1.1, alpha=0.85, label='64x32 seed 1 (t140..280: 1.72)')
    ax.plot(t2, q2, color='#9467bd', lw=1.0, alpha=0.65, label='64x32 seed 2 (t140..280: 1.93)')
    if 'grid_96x48' in nu.get('runs', {}) and nu['runs']['grid_96x48'].get('converged'):
        tr96 = nu['runs']['grid_96x48']['trace']
        ax.plot([r['t'] for r in tr96], [r['Qe_em'] for r in tr96], color='#2ca02c', lw=1.0, alpha=0.75,
                label='96x48 seed 1 (t140..240: 1.73)')
    ax.hlines(nu['runs']['seed1']['windows']['t140_280']['Qe_em'], 140, 280, color='#1f77b4', ls='--', lw=1.4)
    ax.hlines(nu['runs']['seed2']['windows']['t140_280']['Qe_em'], 140, 280, color='#9467bd', ls='--', lw=1.4)
    ax.set_xlim(0, 280); ax.set_ylim(-0.3, 10.5)
    ax.set_xlabel('Time $t\\,c_s/L_\\perp$')
    ax.set_ylabel('Flutter heat flux $Q_e^{\\rm em}$')
    ax.set_title('$\\nu=1.5$ Saturation Check (C_MTM_nu1.5)')
    ax.legend(fontsize=6.6, loc='upper right', framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel B: LOO-CV comparison across C_MTM_nu1.5 saturation variants & all-12 stationary audit
    ax = axes[1]
    keys = [
        ('orig_t35_70', 'Orig.\nt=35..70\n(0.54)'),
        ('nu15_t70_140_ajay_check', 'nu1.5\nt=70..140\n(2.56)'),
        ('nu15_2seed_t140_280_stationary', 'nu1.5 2s\nt=140..280\n(1.83)'),
        ('nu15_96x48_t140_240_stationary', 'nu1.5 96x48\nt=140..240\n(1.73)'),
    ]
    if 'all12_mtm_late_stationary' in sens:
        keys.append(('all12_mtm_late_stationary', 'All 12 MTM\nlate stat.\n(1.72)'))
    x = np.arange(len(keys))
    w = 0.25
    y_const = [sens[k]['regime_const_rms_em_loo'] for k, _ in keys]
    y_ql4 = [sens[k]['QL4_rms_em_loo'] for k, _ in keys]
    y_step = [sens[k]['step_gated_power_rms_em_loo'] for k, _ in keys]
    b1 = ax.bar(x - w, y_const, w, color='#7f7f7f', label='Regime-switched const ($r_k<1.2$)')
    b2 = ax.bar(x,     y_ql4,   w, color='#1f77b4', label='QL4 (3p KBM-gated)')
    b3 = ax.bar(x + w, y_step,  w, color='#2ca02c', label='Step-gated power (2p)')
    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2, h + 0.8, f'{h:.1f}', ha='center', va='bottom', fontsize=6.3)
    ax.axhline(100.0, color='#d62728', ls='--', lw=1.2, label='Zero-flux baseline (100%; QL1=114.5%)')
    ax.set_xticks(x); ax.set_xticklabels([lbl for _, lbl in keys], fontsize=6.9)
    ax.set_ylim(0, 118)
    ax.set_ylabel('LOO-CV Eq. (11) RMS error on $Q_e^{\\rm em}$ (%)')
    ax.set_title('DNS Closure vs Regime-Switched Constant ($N=18$)')
    ax.legend(fontsize=6.4, loc='center right', bbox_to_anchor=(0.99, 0.72), framealpha=0.92)
    ax.grid(axis='y', alpha=0.25)

    # Panel C: Active MTM Qe_em vs ql_mtm_em showing narrow dynamic range
    ax = axes[2]
    rk = np.array([d['kbm_gam_max'] / max(d['mtm_gam_max'], 1e-2) if d['mtm_gam_max'] > 0 else 10.0 for d in db])
    xm = np.array([d['ql_mtm_em'] for d in db])
    ym = np.array([d['Qe_em'] for d in db])
    act = rk < 1.2
    idx_nu = [d['name'] for d in db].index('C_MTM_nu1.5')
    other_act = act.copy(); other_act[idx_nu] = False
    ax.scatter(xm[other_act], ym[other_act], c='#1f77b4', s=46, label='Other 11 active MTM runs ($r_k<1.2$)')
    ax.scatter(xm[~act], ym[~act], c='gray', marker='x', s=42, label='6 KBM/HYB & $\\alpha_T=0$ runs ($r_k>1.49$)')
    ax.scatter([xm[idx_nu]], [sens['orig_t35_70']['Qe_em_nu15']], c='#d62728', marker='v', s=58, zorder=5, label='$\\nu=1.5$ orig. t=35..70 (0.54)')
    ax.scatter([xm[idx_nu]], [sens['nu15_2seed_t140_280_stationary']['Qe_em_nu15']], c='#2ca02c', marker='s', s=58, zorder=5, label='$\\nu=1.5$ 2-seed t=140..280 (1.83)')
    ax.scatter([xm[idx_nu]], [sens['nu15_t70_140_ajay_check']['Qe_em_nu15']], c='#ff7f0e', marker='D', s=52, zorder=5, label='$\\nu=1.5$ t=70..140 (2.56)')
    xg = np.linspace(4, 46, 100)
    v2s = sens['nu15_2seed_t140_280_stationary']
    ax.axhline(v2s['regime_const_mean'], color='#7f7f7f', ls='--', lw=1.3, label=f"Active mean ({v2s['regime_const_mean']:.2f})")
    ax.plot(xg, v2s['QL5_mtm13_C_M'] * (xg ** v2s['QL5_mtm13_a_M']), color='#2ca02c', lw=1.5,
            label=f"Power law ($a_M={v2s['QL5_mtm13_a_M']:.2f}$)")
    ax.annotate('C_MTM_hb0.5\n(7.77)', xy=(xm[7], ym[7]), xytext=(22.0, 7.6),
                arrowprops=dict(arrowstyle='->', color='#333333', lw=0.9), fontsize=7.0)
    ax.set_xlim(-2, 47); ax.set_ylim(-0.5, 9.2)
    ax.set_xlabel('Linear MTM flutter metric $\\Lambda_{M,\\rm em}$')
    ax.set_ylabel('DNS flutter flux $Q_e^{\\rm em}$')
    ax.set_title('Active-MTM Scaling vs Regime Switch')
    ax.legend(fontsize=6.2, loc='upper left', framealpha=0.92)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'fig5_dns_closure_and_nu15.png'), dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    fig1_najlaoui()
    fig2_dns_turnoffs_shear()
    fig3_convergence()
    fig4_ajay_check()
    fig5_dns_closure_nu15()
    print('Saved figures to', FIG)
