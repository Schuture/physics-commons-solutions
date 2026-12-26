"""Generate 4 publication-grade figures for PC-003743 from static_final.json,
final_spectra.json, and final_grids.npz in the same directory.
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

HERE = os.path.dirname(os.path.abspath(__file__))

plt.rcParams.update({
    'font.size': 9.5, 'axes.titlesize': 10.5, 'axes.labelsize': 9.5,
    'legend.fontsize': 7.8, 'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5,
    'figure.dpi': 150, 'savefig.dpi': 160, 'savefig.bbox': 'tight',
})

def make_fig1(sf):
    fig, axs = plt.subplots(2, 2, figsize=(10.5, 7.8))
    # (a) Static inverse propagator at 2+1f hw=2.0, dT=0.5, gs=1.954
    ax = axs[0, 0]
    cv = sf['gs_w0kin_sweep']['gs=1.954_wk=0']['curves']
    ps = np.array(cv['ps'])
    ax.plot(ps, np.array(cv['unmix'])/1e3, '--', color='#7f7f7f', lw=1.6, label=r'unmixed $\sigma_l$ ($1\times1$)')
    ax.plot(ps, np.array(cv['dens3'])/1e3, '-.', color='#d62728', lw=1.6, label=r'density $(\sigma_l,\sigma_s,\omega_0)$ ($3\times3$)')
    ax.plot(ps, np.array(cv['poly4'])/1e3, ':',  color='#2ca02c', lw=1.8, label=r'Polyakov $(\sigma_l,\sigma_s,A_0^{3,8})$ ($4\times4$)')
    ax.plot(ps, np.array(cv['full5'])/1e3, '-',  color='#1f77b4', lw=2.0, label=r'full $5\times5$ ($\mathcal{CK}$-sym.)')
    ax.plot(ps, np.array(cv['pi'])/1e3,    '-',  color='#9467bd', lw=1.3, alpha=0.85, label=r'unmixed $\pi^0$')
    ax.set_xlim(0, 420); ax.set_ylim(0, 160)
    ax.set_xlabel(r'$|\mathbf{p}|$ [MeV]')
    ax.set_ylabel(r'Re $\lambda_{\rm soft}(0,|\mathbf{p}|)$ [$10^3$ MeV$^2$]')
    ax.set_title(r'(a) 2+1f PQMV ($h_\omega=2.0$, $\delta T=0.5$ MeV, $g_s=1.954$)')
    ax.legend(loc='upper left', frameon=True); ax.grid(alpha=0.25)

    # (b) g_s & Proca w0_kinetic sweep at hw=2.0, dT=0.5
    ax = axs[0, 1]
    gss = [0.5, 1.0, 1.954, 3.0]
    z5_0 = [sf['gs_w0kin_sweep'][f'gs={g}_wk=0']['full5']['Z_perp'] for g in gss]
    z5_1 = [sf['gs_w0kin_sweep'][f'gs={g}_wk=1']['full5']['Z_perp'] for g in gss]
    zu = sf['gs_w0kin_sweep']['gs=1.954_wk=0']['unmix']['Z_perp']
    zd0 = sf['gs_w0kin_sweep']['gs=1.954_wk=0']['dens3']['Z_perp']
    zp4 = [sf['gs_w0kin_sweep'][f'gs={g}_wk=0']['poly4']['Z_perp'] for g in gss]
    ax.axhline(zu, color='#7f7f7f', ls='--', lw=1.4, label=rf'unmixed $\sigma_l$ ($Z^\perp={zu:+.3f}$)')
    ax.axhline(zd0, color='#d62728', ls='-.', lw=1.4, label=rf'$3\times3$ density ($Z^\perp={zd0:+.3f}$)')
    ax.plot(gss, zp4, '^:', color='#2ca02c', lw=1.5, ms=6, label=r'$4\times4$ Polyakov only')
    ax.plot(gss, z5_0, 'o-', color='#1f77b4', lw=2.0, ms=6, label=r'full $5\times5$ (static $\omega_0$)')
    ax.plot(gss, z5_1, 's-', color='#ff7f0e', lw=1.8, ms=6, label=r'full $5\times5$ (Proca $p^2\omega_0^2$)')
    ax.axvline(1.954, color='k', ls=':', lw=1.0, alpha=0.5)
    ax.text(2.00, 0.59, r'$g_s(\alpha_s=0.304)$', fontsize=7.5, alpha=0.75, rotation=90, va='center')
    ax.set_xlabel(r'Gauge coupling $g_s$'); ax.set_ylabel(r'$Z^\perp_{\rm eff}$')
    ax.set_ylim(0.465, 0.705)
    ax.set_title(r'(b) Competition: repulsive $\omega_0$ vs attractive $A_0^{3,8}$')
    ax.legend(loc='upper right', frameon=True, fontsize=7.2); ax.grid(alpha=0.25)

    # (c) Deep moat hw scan in 2+1f PQMV (T=60, muB=1000)
    ax = axs[1, 0]
    hws = [0.0, 0.5, 1.0, 1.5, 2.0]
    zu_m = [sf['moat_hw_scan_21f'][f'{h:.1f}']['unmix']['Z_perp'] for h in hws]
    z5_m = [sf['moat_hw_scan_21f'][f'{h:.1f}']['full5']['Z_perp'] for h in hws]
    pM_m = [sf['moat_hw_scan_21f'][f'{h:.1f}']['full5']['p_M'] for h in hws]
    ax.axhline(0.0, color='k', lw=0.9, alpha=0.6)
    ax.plot(hws, zu_m, 'o--', color='#7f7f7f', lw=1.6, ms=6, label=r'unmixed $\sigma_l$')
    ax.plot(hws, z5_m, 's-',  color='#1f77b4', lw=2.0, ms=6, label=r'full $5\times5$')
    ax2 = ax.twinx()
    ax2.plot(hws, pM_m, '^:', color='#d62728', lw=1.5, ms=6, label=r'$|\mathbf{p}_{\rm moat}|$ [MeV]')
    ax2.set_ylabel(r'$|\mathbf{p}_{\rm moat}|$ [MeV]', color='#d62728')
    ax2.tick_params(axis='y', labelcolor='#d62728')
    ax.set_xlabel(r'Vector coupling $h_\omega$ ($G_V = h_\omega^2/m_\omega^2$)')
    ax.set_ylabel(r'$Z^\perp_{\rm eff}$')
    ax.set_title(r'(c) 2+1f PQMV moat suppression ($T=60$, $\mu_B=1000$ MeV)')
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc='center left', bbox_to_anchor=(0.02, 0.62), frameon=True, fontsize=7.4); ax.grid(alpha=0.25)

    # (d) Mixing-induced moat in 2f QMV (h=7.5, hw=2.5, T=18, muB=1050)
    ax = axs[1, 1]
    mim = sf['qmv2f_scan']['mim_hw2.5_T18_mu1050']
    pm = np.array(mim['ps']); gu = np.array(mim['g_un']); gm_ = np.array(mim['g_mx'])
    ax.axhline(0.0, color='k', lw=0.9, alpha=0.6)
    ax.plot(pm, (gu - gu[0])/1e3, '--', color='#7f7f7f', lw=1.8, label=rf'unmixed $\sigma$ ($Z_u={mim["Zu"]:+.3f}$, $p_M={mim["pM_u"]:.0f}$)')
    ax.plot(pm, (gm_ - gm_[0])/1e3, '-', color='#d62728', lw=2.0, label=rf'mixed mode ($Z_m={mim["Zm"]:+.3f}$, $p_M={mim["pM_m"]:.0f}$)')
    ax.plot([mim['pM_m']], [(np.min(gm_) - gm_[0])/1e3], 'o', color='#d62728', ms=6)
    ax.set_xlim(0, 220); ax.set_ylim(-1.0, 12.0)
    ax.set_xlabel(r'$|\mathbf{p}|$ [MeV]')
    ax.set_ylabel(r'$\lambda(0,|\mathbf{p}|) - \lambda(0,0)$ [$10^3$ MeV$^2$]')
    ax.set_title(r'(d) Mixing-induced moat: 2f QMV ($h_\omega=2.5$, $T=18$, $\mu_B=1050$)')
    ax.legend(loc='upper left', frameon=True); ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig1_static_mixing_moat.png'))
    plt.close(fig)

def make_fig2(npz, fsp):
    fig, axs = plt.subplots(2, 3, figsize=(13.0, 7.3))
    ps_g = npz['ps_grid']; ws_g = npz['ws_grid']
    ps_z = npz['ps_zoom']; ws_z = npz['ws_zoom']

    cols = [
        (r'2+1f PQMV near CEP ($h_\omega=2.0,\ \delta T=0.5$)', ps_g, ws_g,
         npz['A_hw=2.0_dT=0.5_herm_crit0'], npz['A_hw=2.0_dT=0.5_sigma_l'], (0, 360), (0, 240), None),
        (r'2+1f PQMV moat ($T=60,\ \mu_B=1000,\ h_\omega=0$)', ps_g, ws_g,
         npz['B_hw=0.0_T60_mu1000_herm_crit0'], npz['B_hw=0.0_T60_mu1000_sigma_l'], (0, 495), (0, 300), None),
        (r'2f QMV double peak ($h_\omega=2.5,\ T=18,\ \mu_B=1100$)', ps_z, ws_z,
         npz['Z25_herm_crit0'], npz['Z25_sigma_l'], (10, 320), (2, 120), fsp['zoom_2f_hw25']),
    ]
    for ic, (title, ps, ws, Ah, As, xlim, ylim, zinfo) in enumerate(cols):
        for ir, (A, rlab) in enumerate([(Ah, r'$\rho_{\rm crit}^{\rm herm}$'), (As, r'$\rho_{\sigma_l\sigma_l}$')]):
            ax = axs[ir, ic]
            Ap = np.where(np.isfinite(A) & (A > 0), A, np.nan)
            vmax = np.nanpercentile(Ap, 99.5)
            vmin = max(vmax * 6e-2, np.nanmin(Ap)) if ic == 2 else max(vmax * 3e-3, np.nanmin(Ap))
            mesh = ax.pcolormesh(ps, ws, Ap, shading='auto', cmap='inferno',
                                 norm=LogNorm(vmin=vmin, vmax=vmax))
            # Light cone omega = p
            lc = np.linspace(0, max(xlim[1], ylim[1]), 100)
            ax.plot(lc, lc, 'w--', lw=1.0, alpha=0.8)
            if zinfo is not None:
                ch = 'herm_crit0' if ir == 0 else 'sigma_l'
                # Mark moaton peak (50, 230) and low-p critical ridge (26, 35) + w=27 slice line!
                ax.axhline(27.0, color='cyan', ls=':', lw=1.1, alpha=0.85)
                ax.plot([230.0], [50.0], 'co', ms=7.5, mfc='none', mew=1.8, label='moaton (50, 230)')
                ax.plot([35.0], [26.0], 'cs', ms=6.5, mfc='none', mew=1.7, label='ridge (26, 35)')
                if ir == 0:
                    ax.legend(loc='upper right', fontsize=7.0, facecolor='#222222', labelcolor='white', framealpha=0.7)
            ax.set_xlim(*xlim); ax.set_ylim(*ylim)
            if ir == 0: ax.set_title(title)
            if ir == 1: ax.set_xlabel(r'$|\mathbf{p}|$ [MeV]')
            ax.set_ylabel(rf'{rlab} — $\omega$ [MeV]')
            cb = fig.colorbar(mesh, ax=ax, pad=0.02)
            cb.ax.tick_params(labelsize=7.5)
    fig.suptitle(r'Spacelike ($0 < \omega < |\mathbf{p}|$) retarded spectral functions [MeV$^{-2}$]', y=1.01, fontsize=11.5)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig2_spacelike_2d_maps.png'))
    plt.close(fig)

def make_fig3(npz, fsp):
    fig, axs = plt.subplots(2, 2, figsize=(10.8, 7.8))
    # (a) 2f QMV hw=2.5, T=18, muB=1100, w=27 MeV ultra-fine slice
    ax = axs[0, 0]
    pf = npz['ps_fine_hw25']
    ax.plot(pf, npz['S25_w27_herm_crit0']*1e6, '-',  color='#1f77b4', lw=2.0, label=r'$\rho_{\rm crit}^{\rm herm}$')
    ax.plot(pf, npz['S25_w27_biorth_crit0']*1e6, '--', color='#2ca02c', lw=1.6, label=r'$\rho_{\rm crit}^{\rm biorth}(0)$')
    ax.plot(pf, npz['S25_w27_sigma_l']*1e6,    '-',  color='#d62728', lw=1.8, label=r'$\rho_{\sigma_l\sigma_l}$ (mixed)')
    ax.plot(pf, npz['S25_w27_unmix_sl']*1e6,   ':',  color='#7f7f7f', lw=1.8, label=r'$\rho_{\sigma_l\sigma_l}^{\rm unmix}$')
    ax.set_xlim(30, 315)
    ax.set_xlabel(r'$|\mathbf{p}|$ [MeV]')
    ax.set_ylabel(r'$\rho(\omega=27\text{ MeV}, |\mathbf{p}|)$ [$10^{-6}$ MeV$^{-2}$]')
    ax.set_title(r'(a) 2f QMV ($h_\omega=2.5,\ T=18,\ \mu_B=1100$): double peak')
    ax.legend(loc='upper right', frameon=True); ax.grid(alpha=0.25)

    # (b) Baryon-number correlator nB_nB (corrected!) + hw=1.0 comparison at w=27
    ax = axs[0, 1]
    ax.plot(pf, npz['S25_w27_nB_nB']/1e2, '-', color='#9467bd', lw=2.0, label=r'$h_\omega=2.5,\ \mu_B=1100$: $\rho_{n_B n_B}$')
    pf10 = npz['ps_fine_hw10']
    ax.plot(pf10, npz['S10_w27_nB_nB']/1e2, '--', color='#ff7f0e', lw=1.7, label=r'$h_\omega=1.0,\ \mu_B=1000$: $\rho_{n_B n_B}$')
    ax2 = ax.twinx()
    ax2.plot(pf10, npz['S10_w27_sigma_l']*1e6, '-.', color='#17becf', lw=1.5, label=r'$h_\omega=1.0$: $\rho_{\sigma_l\sigma_l}$ [rhs]')
    ax2.set_ylabel(r'$\rho_{\sigma_l\sigma_l}$ [$10^{-6}$ MeV$^{-2}$]', color='#17becf')
    ax2.tick_params(axis='y', labelcolor='#17becf')
    ax.set_xlim(30, 355); ax.set_ylim(0, 34)
    ax.set_xlabel(r'$|\mathbf{p}|$ [MeV]')
    ax.set_ylabel(r'$\rho_{n_B n_B}(\omega=27\text{ MeV}, |\mathbf{p}|)$ [$10^2$ MeV$^2$]')
    ax.set_title(r'(b) Corrected $\rho_{n_B n_B}$ & $h_\omega=1.0$ double peak')
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc='upper center', ncol=1, frameon=True, fontsize=7.4); ax.grid(alpha=0.25)

    # (c) Renormalization robustness of double peak (2f hw=2.5, w=27 MeV)
    ax = axs[1, 0]
    schemes = list(fsp['double_peak_renorm'].keys())
    labels = [s.replace('_300', '').replace('vs_msbar_o4', 'vs-MSbar\n(O(4))').replace('vs_msbar', 'vs-MSbar\n(per-ch)')
               .replace('cao_vac', 'Cao vac').replace('cutoff3d_900', '3D cut\n900 MeV').replace('msbar', 'MSbar')
              for s in schemes]
    x = np.arange(len(schemes))
    dips_h = [fsp['double_peak_renorm'][s]['herm_crit0'].get('rel_dip', 0.0)*100 for s in schemes]
    dips_s = [fsp['double_peak_renorm'][s]['sigma_l'].get('rel_dip', 0.0)*100 for s in schemes]
    w = 0.36
    ax.bar(x - w/2, dips_h, w, color='#1f77b4', label=r'$\rho_{\rm crit}^{\rm herm}$')
    ax.bar(x + w/2, dips_s, w, color='#d62728', label=r'$\rho_{\sigma_l\sigma_l}$')
    for xi, dh, ds in zip(x, dips_h, dips_s):
        ax.text(xi - w/2, dh + 0.3, f'{dh:.1f}%', ha='center', va='bottom', fontsize=6.8)
        ax.text(xi + w/2, ds + 0.3, f'{ds:.1f}%', ha='center', va='bottom', fontsize=6.8)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8.0)
    ax.set_ylabel('Relative valley dip between peaks [%]')
    ax.set_title(r'(c) Renormalization robustness of double peak ($\omega=27$ MeV)')
    ax.legend(loc='upper right', frameon=True); ax.grid(axis='y', alpha=0.25)

    # (d) 2+1f PQMV near CEP (hw=2.0, dT=0.5) fixed-omega=15 MeV slice
    ax = axs[1, 1]
    ps_g = npz['ps_grid']; ws_g = npz['ws_grid']
    iw = int(np.argmin(np.abs(ws_g - 15.0)))
    ax.plot(ps_g, npz['A_hw=2.0_dT=0.5_herm_crit0'][iw, :]*1e6, '-',  color='#1f77b4', lw=2.0, label=r'$\rho_{\rm crit}^{\rm herm}$')
    ax.plot(ps_g, npz['A_hw=2.0_dT=0.5_biorth_crit0'][iw, :]*1e6, '--', color='#2ca02c', lw=1.6, label=r'$\rho_{\rm crit}^{\rm biorth}(0)$')
    ax.plot(ps_g, npz['A_hw=2.0_dT=0.5_sigma_l'][iw, :]*1e6,    '-',  color='#d62728', lw=1.6, label=r'$\rho_{\sigma_l\sigma_l}$ (mixed)')
    ax.plot(ps_g, npz['A_hw=2.0_dT=0.5_unmix_sl'][iw, :]*1e6,   ':',  color='#7f7f7f', lw=1.8, label=r'$\rho_{\sigma_l\sigma_l}^{\rm unmix}$')
    ax.plot(ps_g, npz['A_hw=2.0_dT=0.5_unmix_pi'][iw, :]*1e6,   '-.', color='#9467bd', lw=1.5, label=r'$\rho_{\pi\pi}^{\rm unmix}$')
    ax.set_xlim(15, 280)
    ax.set_xlabel(r'$|\mathbf{p}|$ [MeV]')
    ax.set_ylabel(rf'$\rho(\omega={ws_g[iw]:.0f}\text{{ MeV}}, |\mathbf{{p}}|)$ [$10^{{-6}}$ MeV$^{{-2}}$]')
    ax.set_title(r'(d) 2+1f PQMV near CEP ($h_\omega=2.0,\ \delta T=0.5$): single peak')
    ax.legend(loc='upper right', frameon=True); ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig3_double_peak_slices.png'))
    plt.close(fig)

def make_fig4(sf, fsp):
    fig, axs = plt.subplots(1, 3, figsize=(13.0, 4.1))
    # (a) Renormalization & 3D cutoff Ward-restored convergence
    ax = axs[0]
    ren = sf['renorm_audit']
    keys = ['vs_msbar_o4_300', 'cao_vac_300', 'msbar_300', 'vs_msbar_300',
            'cutoff3d_650', 'cutoff3d_900', 'cutoff3d_1200', 'cutoff3d_1600', 'cutoff3d_2000']
    labs = ['vs-O(4)', 'Cao vac', 'MSbar', 'vs-ch', '3D 650', '3D 900', '3D 1200', '3D 1600', '3D 2000']
    x = np.arange(len(keys))
    zsl = [ren[k]['unmix']['Z_perp'] for k in keys]
    z5 = [ren[k]['full5_ward_sub']['Z_perp'] if 'full5_ward_sub' in ren[k] else ren[k]['full5']['Z_perp'] for k in keys]
    zpi = [ren[k]['pi']['Z_perp'] for k in keys]
    ax.axhline(0.0, color='k', lw=0.8, alpha=0.6)
    ax.plot(x, zsl, 'o-', color='#d62728', lw=1.7, ms=5.5, label=r'$Z_{\sigma_l}^\perp$ (unmix)')
    ax.plot(x, z5,  's-', color='#1f77b4', lw=1.7, ms=5.5, label=r'$Z_5^\perp$ (WT-restored for 3D)')
    ax.plot(x, zpi, '^--', color='#9467bd', lw=1.5, ms=5.5, label=r'$Z_{\pi}^\perp$')
    ax.set_xticks(x); ax.set_xticklabels(labs, rotation=32, ha='right', fontsize=7.8)
    ax.set_ylabel(r'$Z^\perp$'); ax.set_title(r'(a) Scheme & 3D cutoff audit ($T=60,\ \mu_B=1000$)')
    ax.legend(loc='lower right', frameon=True); ax.grid(alpha=0.25)

    # (b) Quadrature convergence n_panel
    ax = axs[1]
    c21 = [d for d in fsp['convergence']['pqmv21_n_panel'] if d['rel_sl'] > 0]
    c2f = [d for d in fsp['convergence']['qmv2f_n_panel'] if d['rel_sl'] > 0]
    ax.loglog([d['n_panel'] for d in c21], [d['rel_sl'] for d in c21], 'o-', color='#1f77b4', lw=1.8, ms=6, label=r'2+1f PQMV ($50,150$)')
    ax.loglog([d['n_panel'] for d in c2f], [d['rel_sl'] for d in c2f], 's-', color='#d62728', lw=1.8, ms=6, label=r'2f QMV ($27,241$)')
    ax.set_xlabel(r'GL nodes per panel $n_{\rm panel}$')
    ax.set_ylabel(r'Rel. error vs $n_{\rm panel}=96$')
    ax.set_title(r'(b) Composite quadrature convergence')
    ax.legend(loc='upper right', frameon=True); ax.grid(which='both', alpha=0.25)

    # (c) Regulator eps -> 0^+ convergence
    ax = axs[2]
    e21 = [d for d in fsp['convergence']['pqmv21_eps'] if d['eps'] > 0]
    e2f = [d for d in fsp['convergence']['qmv2f_eps'] if d['eps'] > 0]
    eps_arr = np.array([d['eps'] for d in e21])
    ax.loglog(eps_arr, [d['rel_sl'] for d in e21], 'o-', color='#1f77b4', lw=1.8, ms=6, label=r'2+1f PQMV ($50,150$)')
    ax.loglog([d['eps'] for d in e2f], [d['rel_sl'] for d in e2f], 's-', color='#d62728', lw=1.8, ms=6, label=r'2f QMV ($27,241$)')
    ax.loglog(eps_arr, 1.6e-2 * eps_arr, 'k:', lw=1.2, label=r'$\mathcal{O}(\epsilon)$ slope')
    ax.set_xlabel(r'Retarded regulator $\epsilon$ [MeV]')
    ax.set_ylabel(r'Rel. error vs exact $\epsilon=0^+$')
    ax.set_title(r'(c) Analytic continuation ($\epsilon \to 0^+$)')
    ax.legend(loc='lower right', frameon=True); ax.grid(which='both', alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig4_renorm_convergence.png'))
    plt.close(fig)

def main():
    sf = json.load(open(os.path.join(HERE, 'static_final.json')))
    fsp = json.load(open(os.path.join(HERE, 'final_spectra.json')))
    npz = np.load(os.path.join(HERE, 'final_grids.npz'))
    make_fig1(sf)
    make_fig2(npz, fsp)
    make_fig3(npz, fsp)
    make_fig4(sf, fsp)
    print("Generated fig1..fig4 PNGs in", HERE)

if __name__ == '__main__':
    main()
