"""
Generate publication-quality diagnostic & result figures for PC-006489 (v3)
from catwise_derived_maps_nside64.npz and analysis_results.json in the
submission directory.
"""
import os, sys, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from healpix_utils import pix2ang_ring
from bashir_sims import compute_catwise_cl


def mollweide_scatter(ax, lon_deg, lat_deg, val, vmin=None, vmax=None, cmap='viridis', title=''):
    l_wrap = ((lon_deg + 180.0) % 360.0) - 180.0
    x = -np.deg2rad(l_wrap)
    y = np.deg2rad(lat_deg)
    sc = ax.scatter(x, y, c=val, s=1.1, marker='s', cmap=cmap, vmin=vmin, vmax=vmax,
                    rasterized=True, edgecolors='none')
    ax.grid(True, alpha=0.35, lw=0.5)
    ax.set_title(title, fontsize=9.5, pad=8)
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    return sc


def main():
    d = os.environ.get('CW_OUT_DIR', os.path.dirname(os.path.abspath(__file__)))
    os.makedirs(os.path.join(d, 'figures'), exist_ok=True)
    with open(os.path.join(d, 'analysis_results.json')) as f:
        res = json.load(f)
    maps = np.load(os.path.join(d, 'catwise_derived_maps_nside64.npz'))
    mask = maps['mask64'] > 0
    lon, lat = pix2ang_ring(64)
    pix_area = 41252.96125 / len(mask)

    # Figure 1: Sky maps (baseline, net astrom stars r<=0.6", revised net Gaia non-QSO galaxies, biased DSC)
    fig = plt.figure(figsize=(13.2, 8.4))
    raw_d = maps['counts_raw'] * maps['w_ecl'] / pix_area
    ast_d = maps['counts_ast5_net'] / pix_area
    gal_d = maps['counts_ggal_noqso_net'] / pix_area
    dsc_f = np.full_like(maps['counts_raw'], np.nan, dtype=np.float64)
    nz = maps['counts_raw'] > 0
    dsc_f[nz] = 100.0 * maps['counts_dsc_star_08_net_BIASED'][nz] / maps['counts_raw'][nz]
    panels = [
        (221, raw_d, np.percentile(raw_d[mask], 2), np.percentile(raw_d[mask], 98), 'RdYlBu_r',
         'CatWISE2020 Ecliptic-Corrected Density [deg$^{-2}$]'),
        (222, ast_d, np.percentile(ast_d[mask], 1), np.percentile(ast_d[mask], 99), 'inferno',
         r'Net Astrometric Stars ($r\leq 0.6^{\prime\prime}$, $\geq 5\sigma$, bg-sub) [deg$^{-2}$]'),
        (223, gal_d, np.percentile(gal_d[mask], 1), np.percentile(gal_d[mask], 99), 'magma',
         r'Revised Net Gaia Non-QSO Galaxies ($r\leq 0.6^{\prime\prime}$, in_qso=0, bg-sub) [deg$^{-2}$]'),
        (224, dsc_f, np.nanpercentile(dsc_f[mask], 2), np.nanpercentile(dsc_f[mask], 98), 'viridis',
         r'Biased Gaia DSC $p_{\mathrm{star}} \geq 0.8$ Net Fraction [%] (Prior Leak!)'),
    ]
    for pos, arr, vmin, vmax, cmap, title in panels:
        ax = fig.add_subplot(pos, projection='mollweide')
        sc = mollweide_scatter(ax, lon[mask], lat[mask], arr[mask], vmin=vmin, vmax=vmax, cmap=cmap, title=title)
        cb = plt.colorbar(sc, ax=ax, orientation='horizontal', fraction=0.048, pad=0.04, shrink=0.72)
        cb.ax.tick_params(labelsize=7.5)
    fig.suptitle(r'CatWISE2020 (Secrest+21/22 Mask) & Revised Uncensored Gaia DR3 Contaminant Maps (Galactic, $N_{\mathrm{side}}=64$)', fontsize=11.5)
    fig.subplots_adjust(left=0.03, right=0.97, bottom=0.06, top=0.91, wspace=0.06, hspace=0.28)
    fig.savefig(os.path.join(d, 'figures', 'sky_maps_contaminants.png'), dpi=160)
    plt.close(fig)

    # Figure 2: Galactic-latitude profile + Color-bin contamination + Panwar+24 color-split dipole
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.7))
    gbins = ['30-35', '35-45', '45-55', '55-70', '70-90']
    xg = np.arange(len(gbins))
    gl = res['census_by_glat']
    axes[0].plot(xg, [100 * gl[b]['frac_astrom_5_net'] for b in gbins], 'o-', color='crimson', label=r'Net astrom. stars ($\geq 5\sigma$)')
    axes[0].plot(xg, [100 * gl[b]['frac_ggal_noqso_pur_nonAGN'] for b in gbins], 's-', color='teal', label=r'Revised Gaia non-QSO gal (non-AGN purity-corr)')
    axes[0].plot(xg, [100 * gl[b]['frac_cf_puregal_05_pur_nonAGN'] for b in gbins], '^-', color='navy', label=r'Pure-morph HGBT $p\geq 0.5$ (purity-corr)')
    axes[0].plot(xg, [100 * gl[b]['frac_ggal_old_BIASED_net'] for b in gbins], 'x:', color='purple', label=r'Old Gaia gal (incl. QSO overlap!)')
    axes[0].plot(xg, [100 * gl[b]['frac_dsc_star_08_BIASED_net'] for b in gbins], 'D--', color='darkorange', label=r'Naive Gaia DSC $p_{\mathrm{star}}\geq 0.8$ (biased!)')
    axes[0].set_xticks(xg); axes[0].set_xticklabels([b + '°' for b in gbins], fontsize=8.5)
    axes[0].set_ylabel('Fraction of CatWISE2020 [%]'); axes[0].set_xlabel(r'Galactic latitude $|b|$')
    axes[0].set_title(r'Latitude Profile ($r\leq 0.6^{\prime\prime}$ net): Revised vs Biased'); axes[0].legend(fontsize=6.8); axes[0].grid(alpha=0.3)

    cbins = ['0.8-0.9', '0.9-1.0', '1.0-1.1', '1.1-1.2', '1.2-1.3', '1.3-1.4', '>=1.4']
    xc = np.arange(len(cbins))
    cc = res['census_by_color']
    axes[1].plot(xc, [100 * cc[b]['frac_astrom_5_net'] for b in cbins], 'o-', color='crimson', label=r'Net astrom. stars ($\geq 5\sigma$)')
    axes[1].plot(xc, [100 * cc[b]['frac_ggal_noqso_net'] for b in cbins], 's--', color='teal', alpha=0.6, label=r'Revised Gaia non-QSO gal (raw net)')
    axes[1].plot(xc, [100 * cc[b]['frac_ggal_noqso_pur_nonAGN'] for b in cbins], 's-', color='teal', label=r'Revised Gaia non-QSO gal (non-AGN pure)')
    axes[1].plot(xc, [100 * cc[b]['frac_cf_puregal_05_pur_nonAGN'] for b in cbins], '^-', color='navy', label=r'Pure-morph HGBT $p\geq 0.5$ (pure)')
    axes[1].plot(xc, [100 * cc[b]['frac_unbiased_pur_nonAGN'] for b in cbins], 'ko:', label='Combined purity-corr net')
    axes[1].set_xticks(xc); axes[1].set_xticklabels(cbins, rotation=30, fontsize=8)
    axes[1].set_ylabel('Fraction [%]'); axes[1].set_xlabel(r'$W1 - W2$ [mag]')
    axes[1].set_title('Contamination vs Mid-IR Color'); axes[1].legend(fontsize=6.8); axes[1].grid(alpha=0.3)

    cba = res['color_bins_before_after']
    axes[2].errorbar(xc - 0.12, [cba[b]['before']['D_amp'] * 1e3 for b in cbins],
                     yerr=[cba[b]['before']['sigma_D_amp'] * 1e3 for b in cbins], fmt='o-', color='gray', label='All (before)')
    axes[2].errorbar(xc + 0.0, [cba[b]['after_unbiased']['D_amp'] * 1e3 for b in cbins],
                     yerr=[cba[b]['after_unbiased']['sigma_D_amp'] * 1e3 for b in cbins], fmt='s-', color='navy', label='Cleaned (purity-corr net)')
    axes[2].errorbar(xc + 0.12, [cba[b]['gaia_unmatched']['D_amp'] * 1e3 for b in cbins],
                     yerr=[cba[b]['gaia_unmatched']['sigma_D_amp'] * 1e3 for b in cbins], fmt='^--', color='darkorange', label='Gaia-unmatched only')
    axes[2].axhline(7.21, color='crimson', ls=':', lw=1.2, label='CMB kinematic (7.21)')
    axes[2].set_xticks(xc); axes[2].set_xticklabels(cbins, rotation=30, fontsize=8)
    axes[2].set_ylabel(r'Dipole $D \times 10^3$'); axes[2].set_xlabel(r'$W1 - W2$ [mag]')
    axes[2].set_title('Panwar+24 Color-Split Dipoles'); axes[2].legend(fontsize=7.0); axes[2].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(d, 'figures', 'color_and_latitude_contamination.png'), dpi=160)
    plt.close(fig)

    # Figure 3: Dipole refits & Bashir+25 significances (including marginalized uncertainty models!)
    fig, axes = plt.subplots(1, 2, figsize=(14.4, 5.4))
    keys = [
        ('baseline_ecl_MD', 'Baseline (ecl-corr)', 'black'),
        ('sub_ast5_net_reEcl', r'$-$ Net astrom stars ($0.6^{\prime\prime}$)', 'navy'),
        ('sub_unbiased_pur_nonAGN_reEcl', r'$-$ Purity-corr net (strict non-AGN)', 'navy'),
        ('sub_unbiased_debiased_nonAGN_ov_reEcl', r'$-$ Impurity-debiased net (non-AGN)', 'teal'),
        ('sub_unbiased_pur_nonQSO_reEcl', r'$-$ Purity-corr net (all non-QSO)', 'steelblue'),
        ('sub_unbiased_noqso_raw_reEcl', r'$-$ Unweighted ggal_noqso + star + 2MRS', 'slateblue'),
        ('sub_cf_puregal_05_pur_reEcl', r'$-$ Pure-morph HGBT (purity-corr)', 'darkgreen'),
        ('gaia_matched_06_ecl', r'Gaia-matched only ($0.6^{\prime\prime}$)', 'gray'),
        ('gaia_unmatched_06_ecl', r'Gaia-unmatched only ($0.6^{\prime\prime}$)', 'gray'),
        ('ABLATION_sub_ggal_old_QSO_CONTAM', r'ABLATION: $-$ old ggal (64.5% QSOs!)', 'purple'),
        ('ABLATION_sub_ast5_raw_2as_CHANCE_TRAP', r'TRAP: $-$ raw ast5 ($2.0^{\prime\prime}$, chance!)', 'crimson'),
        ('ABLATION_sub_dsc08_net_06_BIASED', r'TRAP: $-$ DSC $p_{\mathrm{star}}\geq 0.8$ (prior!)', 'darkorange'),
    ]
    y = np.arange(len(keys))
    for i, (k, lbl, col) in enumerate(keys):
        dv = res['dipole_refits'][k]['D_amp'] * 1e3
        de = res['dipole_refits'][k]['sigma_D_amp'] * 1e3
        axes[0].errorbar(dv, i, xerr=de, fmt='o', color=col, capsize=3)
    axes[0].axvline(15.54, color='gray', ls='--', lw=1.0, label=r'Bashir+25 $D_{\mathrm{obs}}$ (15.54)')
    axes[0].axvline(7.21, color='crimson', ls=':', lw=1.2, label='CMB kinematic (7.21)')
    axes[0].set_yticks(y); axes[0].set_yticklabels([x[1] for x in keys], fontsize=7.6)
    axes[0].invert_yaxis()
    axes[0].set_xlabel(r'Dipole amplitude $D \times 10^3$')
    axes[0].set_title('CatWISE2020 Dipole Vector Amplitudes'); axes[0].legend(fontsize=7.2); axes[0].grid(alpha=0.3)

    # Panel B: Significance bars for point-cleaned variants AND Gaia-stratified 13.03% marginalized models!
    mc_1p = res['contamination_uncertainty_marginalized']['strat_singlepop_13pct_ggal_noqso']['scenarios']
    mc_1p_cf = res['contamination_uncertainty_marginalized']['strat_singlepop_13pct_puremorph_cf05']['scenarios']
    mc_2p = res['contamination_uncertainty_marginalized']['strat_twopop_13pct_zsplit_ggal_hizLCDM']['scenarios']
    mc_2p_cf = res['contamination_uncertainty_marginalized']['strat_twopop_13pct_zsplit_cf05_hizLCDM']['scenarios']
    bar_items = [
        ('Baseline', lambda sn: res['pvalues']['baseline_ecl_MD']['S0']['sigma'] if sn == 'S0' else res['pvalues']['baseline_ecl_MD']['Bashir25_C3cal'][sn]['sigma']),
        ('Cleaned\n(non-AGN)', lambda sn: res['pvalues']['sub_unbiased_pur_nonAGN_reEcl']['S0']['sigma'] if sn == 'S0' else res['pvalues']['sub_unbiased_pur_nonAGN_reEcl']['Bashir25_C3cal'][sn]['sigma']),
        ('13% 1-pop\n(ggal)', lambda sn: mc_1p['S0' if sn == 'S0' else 'B25_' + sn]['sigma_marg']),
        ('13% 1-pop\n(cf05)', lambda sn: mc_1p_cf['S0' if sn == 'S0' else 'B25_' + sn]['sigma_marg']),
        ('13% 2-pop\n(ggal+hi-z)', lambda sn: mc_2p['S0' if sn == 'S0' else 'B25_' + sn]['sigma_marg']),
        ('13% 2-pop\n(cf05+hi-z)', lambda sn: mc_2p_cf['S0' if sn == 'S0' else 'B25_' + sn]['sigma_marg']),
        ('13% 2-pop\n$p_{\\mathrm{fwd}}$', lambda sn: mc_2p['S0' if sn == 'S0' else 'B25_' + sn]['sigma_fwd']),
    ]
    xp = np.arange(len(bar_items))
    w = 0.2
    for j, (sn, col, slbl) in enumerate([
        ('S0', '#1f77b4', 'S0 (kin + SN)'),
        ('S1', '#ff7f0e', r'S1 (+ $\ell\geq 2$ clus, B25cal)'),
        ('S2', '#2ca02c', r'S2 (+ rand $D_{\mathrm{clus}}$)'),
        ('S3', '#d62728', r'S3 (+ aligned $D_{\mathrm{clus}}$)'),
    ]):
        sigs = [fn(sn) for _, fn in bar_items]
        axes[1].bar(xp + (j - 1.5) * w, sigs, width=w, color=col, label=slbl)
    axes[1].axhline(3.0, color='black', ls=':', lw=0.8, alpha=0.6)
    axes[1].axhline(2.0, color='gray', ls=':', lw=0.8, alpha=0.5)
    axes[1].set_xticks(xp); axes[1].set_xticklabels([x[0] for x in bar_items], fontsize=7.1)
    axes[1].set_ylim(0, 5.85)
    axes[1].set_ylabel(r'One-sided Gaussian significance [$\sigma$]')
    axes[1].set_title(r'CMB-Kinematic-Null Significance (Cleaned & Marginalized)')
    axes[1].legend(fontsize=6.9, loc='upper center', ncol=2, frameon=True, framealpha=0.92); axes[1].grid(axis='y', alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(d, 'figures', 'dipole_and_significance.png'), dpi=160)
    plt.close(fig)

    # Figure 4: Separation density, r_match convergence, f_req stress test, pseudo-C_l
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2))

    sd_ = res['separation_diagnostics']
    edges = np.array(sd_['sep_edges_arcsec'])
    mids = 0.5 * (edges[:-1] + edges[1:])
    dens = sd_['density_per_arcsec2']
    for k, lbl, col, mk in [
        ('gqso', 'Gaia QSO candidates', '#1f77b4', 'o'),
        ('ggal_noqso', r'Revised Gaia non-QSO galaxies', 'teal', 's'),
        ('ggal_overlap_qso', 'Excluded overlap (in_gal & in_qso)', 'purple', 'v'),
        ('dsc08', r'DSC $p_{\mathrm{star}}\geq 0.8$', 'darkorange', 'D'),
        ('ast5', r'Astrom. stars ($\geq 5\sigma$)', 'crimson', '^'),
    ]:
        yvals = np.maximum(np.array(dens[k]), 0.5)
        axes[0, 0].semilogy(mids, yvals, marker=mk, color=col, ms=4.2, lw=1.35, label=lbl)
    axes[0, 0].axvline(0.6, color='black', ls='--', lw=1.0, label=r'Fiducial $r=0.6^{\prime\prime}$')
    axes[0, 0].axvspan(1.5, 3.0, color='gray', alpha=0.14, label=r'Bg annulus $[1.5^{\prime\prime}, 3.0^{\prime\prime}]$')
    axes[0, 0].set_xlabel(r'Gaia DR3 $-$ CatWISE2020 separation [arcsec]')
    axes[0, 0].set_ylabel(r'All-pair density [pairs / arcsec$^2$]')
    axes[0, 0].set_title('True Counterpart Peak vs Flat Chance-Alignment Plateau')
    axes[0, 0].legend(fontsize=7.0, loc='upper right'); axes[0, 0].grid(alpha=0.3, which='both')

    rm = res['convergence']['r_match_raw_and_net']
    rs = sorted([float(x) for x in rm.keys()])
    d_base = res['dipole_refits']['baseline_ecl_MD']['D_amp'] * 1e3
    axes[0, 1].plot(rs, [rm[str(r)]['D_after_ast5_raw'] * 1e3 for r in rs], 'o--', color='crimson', label=r'$- \mathrm{ast5}_{\mathrm{raw}}$ (chance-contaminated!)')
    axes[0, 1].plot(rs, [rm[str(r)]['D_after_ast5_net'] * 1e3 for r in rs], 's-', color='navy', label=r'$- \mathrm{ast5}_{\mathrm{net}}$ (annulus-subtracted)')
    axes[0, 1].plot(rs, [rm[str(r)]['D_after_unbiased_pur_net'] * 1e3 for r in rs], '^-', color='teal', label=r'$- (\mathrm{ast5} + \pi\,\mathrm{ggal\_noqso})_{\mathrm{net}} - \mathrm{2MRS}$')
    axes[0, 1].axhline(d_base, color='gray', ls=':', lw=1.1, label=f'Baseline ({d_base:.2f})')
    axes[0, 1].axvline(0.6, color='black', ls='--', lw=0.9, alpha=0.7)
    axes[0, 1].set_xlabel(r'Cross-match radius $r_{\mathrm{match}}$ [arcsec]')
    axes[0, 1].set_ylabel(r'Cleaned dipole $D \times 10^3$')
    axes[0, 1].set_title(r'Cross-Match Radius Convergence: Raw vs Uncensored Net')
    axes[0, 1].legend(fontsize=7.1); axes[0, 1].grid(alpha=0.3)

    curves = res['missing_contaminant_stress_tests']['curves']
    for k, lbl, col, ls in [
        ('measured_ast5_net', r'Along measured $D_{\mathrm{ast5,net}}$', 'navy', '-'),
        ('measured_MW_foreground_bg_15_30', r'Along MW foreground $D_{\mathrm{bg}}$ ($1.5$–$3.0^{\prime\prime}$)', 'darkorange', '--'),
        ('measured_ggal_noqso_net', r'Along revised $D_{\mathrm{ggal\_noqso,net}}$', 'teal', '-.'),
        ('measured_ggal_debiased_nonAGN', r'Along debiased $D_{\mathrm{gal,nonAGN}}$', 'darkgreen', '-'),
        ('maximally_aligned_unit_D1', r'Worst-case aligned $|D_c|=1.0$', 'crimson', ':'),
    ]:
        fs = [100 * p['f'] for p in curves[k]]
        ds = [p['D_clean_amp'] * 1e3 for p in curves[k]]
        axes[1, 0].plot(fs, ds, ls=ls, marker='o', ms=3.2, color=col, label=lbl)
    axes[1, 0].axhline(7.21, color='crimson', ls='--', lw=1.0, alpha=0.7, label='CMB kinematic (7.21)')
    axes[1, 0].axhline(d_base, color='gray', ls=':', lw=1.0, alpha=0.8)
    dm = res['dust_diagnostic_matched_vs_unmatched']['fits']
    am = dm['gaia_matched_06']['ecl_plus_dust']['template_coeffs']['dust']
    au = dm['gaia_unmatched_06']['ecl_plus_dust']['template_coeffs']['dust']
    em = dm['gaia_matched_06']['ecl_plus_dust']['template_errs']['dust']
    eu = dm['gaia_unmatched_06']['ecl_plus_dust']['template_errs']['dust']
    axes[1, 0].text(0.56, 0.06,
                    f'Dust split ($r\\leq 0.6^{{\\prime\\prime}}$):\nMatched $a_{{EBV}}={am:+.1f}\\pm {em:.1f}$\nUnmatched $a_{{EBV}}={au:+.1f}\\pm {eu:.1f}$',
                    transform=axes[1, 0].transAxes, fontsize=7.5,
                    bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.80))
    axes[1, 0].set_xlabel('Undetected contaminant fraction $f_c$ [%]')
    axes[1, 0].set_ylabel(r'Resulting clean dipole $D_{\mathrm{clean}} \times 10^3$')
    axes[1, 0].set_title(r'Stress Test: Required Undetected Fraction $f_{\mathrm{req}}$')
    axes[1, 0].legend(fontsize=6.8, loc='upper left'); axes[1, 0].grid(alpha=0.3)

    pcl = res['pseudo_cl']
    ls_ = np.arange(len(pcl['before']))
    csn_b = pcl['C_SN_before']
    cl_rsd = compute_catwise_cl(lmax=95, nz=1500, nk=750, kmax=0.15, include_rsd=True)
    cl_b25 = np.maximum(cl_rsd, 0.0) * (1.07 * csn_b / max(cl_rsd[3], 1e-12))
    l_s = ls_[2:]
    axes[1, 1].loglog(l_s, np.maximum(np.array(pcl['before'][2:]) - csn_b, 1e-8), 'o-', ms=2.8, lw=1.0, color='gray', label=r'Data $-$ $C_{\mathrm{SN}}$ (before)')
    axes[1, 1].loglog(l_s, np.maximum(np.array(pcl['after_unbiased'][2:]) - pcl['C_SN_after_unbiased'], 1e-8), 's-', ms=2.4, lw=1.0, color='navy', label=r'Data $-$ $C_{\mathrm{SN}}$ (purity-corr net)')
    axes[1, 1].loglog(l_s, cl_rsd[2:], '-', lw=1.6, color='teal', label=r'Linear $\Lambda$CDM + RSD')
    axes[1, 1].loglog(l_s, cl_b25[2:], '--', lw=1.5, color='crimson', label=r'Bashir+25 C$_3$-cal ($1.07\,C_{\mathrm{SN}}$)')
    axes[1, 1].axhline(csn_b, color='black', ls=':', lw=1.0, label=r'Shot noise $C_{\mathrm{SN}}$')
    axes[1, 1].set_xlabel(r'Multipole $\ell$')
    axes[1, 1].set_ylabel(r'Cut-sky pseudo-$C_\ell$ [sr]')
    axes[1, 1].set_ylim(1e-7, 2e-4)
    axes[1, 1].set_title(r'Angular Power Spectrum ($\ell \geq 2$): Excess Persists at $\ell \leq 10$')
    axes[1, 1].legend(fontsize=7.2, loc='upper right'); axes[1, 1].grid(alpha=0.3, which='both')

    fig.tight_layout()
    fig.savefig(os.path.join(d, 'figures', 'sep_stress_and_cl_diagnostics.png'), dpi=160)
    plt.close(fig)
    print('Saved 4 figures to', os.path.join(d, 'figures'))


if __name__ == '__main__':
    main()
