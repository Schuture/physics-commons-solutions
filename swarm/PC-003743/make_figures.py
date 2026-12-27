"""Generate 4 publication-grade figures for PC-003743 from freshly computed
static_final.json, final_spectra.json, and final_grids.npz in the same directory.
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

HERE = os.path.dirname(os.path.abspath(__file__))

plt.rcParams.update({
    'font.size': 9.2, 'axes.titlesize': 10.0, 'axes.labelsize': 9.2,
    'legend.fontsize': 7.4, 'xtick.labelsize': 8.3, 'ytick.labelsize': 8.3,
    'figure.dpi': 150, 'savefig.dpi': 160, 'savefig.bbox': 'tight',
})


def make_fig1(sf):
    fig, axs = plt.subplots(2, 3, figsize=(13.6, 7.6))

    # (a) Soft eigenvalue vanishing across all 5 corrected 2+1f PQMV CEPs
    ax = axs[0, 0]
    ax.axhline(0.0, color='k', lw=0.9, alpha=0.7)
    ax.axvline(0.0, color='k', ls=':', lw=0.9, alpha=0.6)
    colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd']
    for hw_s, col in zip(['0.0', '0.5', '1.0', '1.5', '2.0'], colors):
        rec = sf['pqmv21_vs_o4'][hw_s]
        prof = rec['cep_profile']
        dmu = [d['dmuB'] for d in prof]
        mev = [d['min_ev'] / 1e3 for d in prof]
        ax.plot(dmu, mev, 'o-', color=col, lw=1.6, ms=4.2,
                label=rf'$h_\omega={hw_s}$ ({rec["T_cep"]:.1f}, {rec["muB_cep"]:.1f})')
    ax.set_xlabel(r'$\mu_B - \mu_{B,\mathrm{CEP}}$ [MeV]')
    ax.set_ylabel(r'$\min_{\hat\sigma_l}\,\lambda_{\rm soft}(0,0)$ [$10^3$ MeV$^2$]')
    ax.set_title(r'(a) Exact 2+1f CEP verification ($\lambda_{\rm soft} \to 0$)')
    ax.legend(loc='upper right', frameon=True, fontsize=6.9); ax.grid(alpha=0.25)

    # (b) Static inverse propagator at corrected 2+1f hw=2.0, dT=0.5, gs=1.954
    ax = axs[0, 1]
    cv = sf['gs_w0kin_sweep']['gs=1.954_wk=0']['curves']
    ps = np.array(cv['ps'])
    ax.plot(ps, np.array(cv['unmix'])/1e3, '--', color='#7f7f7f', lw=1.6, label=r'unmixed $\sigma_l$ ($1\times1$)')
    ax.plot(ps, np.array(cv['dens3'])/1e3, '-.', color='#d62728', lw=1.6, label=r'density $3\times3$')
    ax.plot(ps, np.array(cv['poly4'])/1e3, ':',  color='#2ca02c', lw=1.8, label=r'Polyakov $4\times4$')
    ax.plot(ps, np.array(cv['full5'])/1e3, '-',  color='#1f77b4', lw=2.0, label=r'full $5\times5$')
    ax.plot(ps, np.array(cv['pi'])/1e3,    '-',  color='#9467bd', lw=1.3, alpha=0.85, label=r'unmixed $\pi^0$')
    ax.set_xlim(0, 420); ax.set_ylim(0, 160)
    ax.set_xlabel(r'$|\mathbf{p}|$ [MeV]')
    ax.set_ylabel(r'Re $\lambda_{\rm soft}(0,|\mathbf{p}|)$ [$10^3$ MeV$^2$]')
    ax.set_title(r'(b) 2+1f PQMV ($h_\omega=2.0$, $\delta T=0.5$ MeV)')
    ax.legend(loc='upper left', frameon=True); ax.grid(alpha=0.25)

    # (c) g_s & Proca w0_kinetic sweep at corrected hw=2.0, dT=0.5
    ax = axs[0, 2]
    gss = [0.5, 1.0, 1.954, 3.0]
    z5_0 = [sf['gs_w0kin_sweep'][f'gs={g}_wk=0']['full5']['Z_perp'] for g in gss]
    z5_1 = [sf['gs_w0kin_sweep'][f'gs={g}_wk=1']['full5']['Z_perp'] for g in gss]
    zu = sf['gs_w0kin_sweep']['gs=1.954_wk=0']['unmix']['Z_perp']
    zd0 = sf['gs_w0kin_sweep']['gs=1.954_wk=0']['dens3']['Z_perp']
    zp4 = [sf['gs_w0kin_sweep'][f'gs={g}_wk=0']['poly4']['Z_perp'] for g in gss]
    ax.axhline(zu, color='#7f7f7f', ls='--', lw=1.4, label=rf'unmixed $\sigma_l$ ({zu:+.3f})')
    ax.axhline(zd0, color='#d62728', ls='-.', lw=1.4, label=rf'$3\times3$ density ({zd0:+.3f})')
    ax.plot(gss, zp4, '^:', color='#2ca02c', lw=1.5, ms=5.5, label=r'$4\times4$ Polyakov')
    ax.plot(gss, z5_0, 'o-', color='#1f77b4', lw=2.0, ms=5.5, label=r'full $5\times5$ (static $\omega_0$)')
    ax.plot(gss, z5_1, 's-', color='#ff7f0e', lw=1.8, ms=5.5, label=r'full $5\times5$ (Proca $p^2\omega_0^2$)')
    ax.axvline(1.954, color='k', ls=':', lw=1.0, alpha=0.5)
    ax.set_xlabel(r'Gauge coupling $g_s$'); ax.set_ylabel(r'$Z^\perp_{\rm eff}$')
    ax.set_ylim(0.465, 0.705)
    ax.set_title(r'(c) Competition: repulsive $\omega_0$ vs attractive $A_0^{3,8}$')
    ax.legend(loc='upper right', frameon=True, fontsize=6.9); ax.grid(alpha=0.25)

    # (d) Deep moat hw scan in 2+1f PQMV (T=60, muB=1000)
    ax = axs[1, 0]
    hws = [0.0, 0.5, 1.0, 1.5, 2.0]
    zu_m = [sf['moat_hw_scan_21f'][f'{h:.1f}']['unmix']['Z_perp'] for h in hws]
    z5_m = [sf['moat_hw_scan_21f'][f'{h:.1f}']['full5']['Z_perp'] for h in hws]
    pM_m = [sf['moat_hw_scan_21f'][f'{h:.1f}']['full5']['p_M'] for h in hws]
    ax.axhline(0.0, color='k', lw=0.9, alpha=0.6)
    ax.plot(hws, zu_m, 'o--', color='#7f7f7f', lw=1.6, ms=5.5, label=r'unmixed $\sigma_l$')
    ax.plot(hws, z5_m, 's-',  color='#1f77b4', lw=2.0, ms=5.5, label=r'full $5\times5$')
    ax2 = ax.twinx()
    ax2.plot(hws, pM_m, '^:', color='#d62728', lw=1.5, ms=5.5, label=r'$|\mathbf{p}_{\rm moat}|$ [MeV]')
    ax2.set_ylabel(r'$|\mathbf{p}_{\rm moat}|$ [MeV]', color='#d62728')
    ax2.tick_params(axis='y', labelcolor='#d62728')
    ax.set_xlabel(r'Vector coupling $h_\omega$')
    ax.set_ylabel(r'$Z^\perp_{\rm eff}$')
    ax.set_title(r'(d) 2+1f moat suppression ($T=60,\ \mu_B=1000$)')
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc='center left', bbox_to_anchor=(0.02, 0.62), frameon=True, fontsize=7.0); ax.grid(alpha=0.25)

    # (e) Mixing-induced moat in 2f QMV (h=7.5, m_sig=480, hw=2.5, T=18, muB=1050)
    ax = axs[1, 1]
    mim = sf['qmv2f_scan']['mim_hw2.5_T18_mu1050']
    pm = np.array(mim['ps']); gu = np.array(mim['g_un']); gm_ = np.array(mim['g_mx'])
    ax.axhline(0.0, color='k', lw=0.9, alpha=0.6)
    ax.plot(pm, (gu - gu[0])/1e3, '--', color='#7f7f7f', lw=1.8, label=rf'unmixed ($Z_u={mim["Zu"]:+.3f},\ p_M=0$)')
    ax.plot(pm, (gm_ - gm_[0])/1e3, '-', color='#d62728', lw=2.0, label=rf'mixed ($Z_m={mim["Zm"]:+.3f},\ p_M={mim["pM_m"]:.0f}$)')
    ax.plot([mim['pM_m']], [(np.min(gm_) - gm_[0])/1e3], 'o', color='#d62728', ms=6)
    ax.set_xlim(0, 220); ax.set_ylim(-1.0, 12.0)
    ax.set_xlabel(r'$|\mathbf{p}|$ [MeV]')
    ax.set_ylabel(r'$\lambda(0,|\mathbf{p}|) - \lambda(0,0)$ [$10^3$ MeV$^2$]')
    ax.set_title(r'(e) Mixing-induced moat: 2f QMV ($m_\sigma=480$)')
    ax.legend(loc='upper left', frameon=True); ax.grid(alpha=0.25)

    # (f) Softening toward finite-p preemption in 2f QMV (h=7.5, m_sig=700, hw=1.0, muB=1087.9)
    ax = axs[1, 2]
    mc = sf['qmv2f_moat_cep_scan']['msig700_hw1_approach']
    ax.axhline(0.0, color='k', lw=0.9, alpha=0.7)
    cols_t = ['#1f77b4', '#2ca02c', '#ff7f0e', '#d62728', '#9467bd']
    for Tt, col in zip(['30.0', '22.0', '18.0', '16.2', '15.6'], cols_t):
        cr = mc['curves'][f'T={Tt}']
        ax.plot(np.array(cr['ps']), np.array(cr['g_mx'])/1e3, '-', color=col, lw=1.8,
                label=rf'$T={Tt}$ ($\lambda_0={cr["l0_m"]/1e3:.1f},\ \lambda_{{\min}}={cr["lmin_m"]/1e3:.1f}$)')
    ax.set_xlim(0, 360); ax.set_ylim(-2.0, 50.0)
    ax.set_xlabel(r'$|\mathbf{p}|$ [MeV]')
    ax.set_ylabel(r'$\lambda_{\rm soft}(0,|\mathbf{p}|)$ [$10^3$ MeV$^2$]')
    ax.set_title(rf'(f) 2f QMV ($m_\sigma=700, h_\omega=1$): preemption $T_{{\rm inst}}={mc["T_inst"]:.2f}$')
    ax.legend(loc='upper left', frameon=True, fontsize=6.8); ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig1_static_mixing_moat.png'))
    plt.close(fig)


def make_fig2(npz, fsp):
    fig, axs = plt.subplots(2, 3, figsize=(13.2, 7.4))
    ps_low = npz['ps_low21']; ws_low = npz['ws_low21']
    ps_g = npz['ps_grid']; ws_g = npz['ws_grid']
    ps_z7 = npz['ps_zoom700']; ws_z7 = npz['ws_zoom700']

    cols = [
        (r'2+1f PQMV near CEP ($h_\omega=2.0,\ \delta T=0.5$): critical ridge', ps_low, ws_low,
         npz['LOW21_hw2_herm_crit0'], npz['LOW21_hw2_sigma_l'], (2, 100), (0.2, 30), 'ridge21'),
        (r'2+1f PQMV moat ($T=60,\ \mu_B=1000,\ h_\omega=0$)', ps_g, ws_g,
         npz['B_hw=0.0_T60_mu1000_herm_crit0'], npz['B_hw=0.0_T60_mu1000_sigma_l'], (15, 495), (3, 300), None),
        (r'2f QMV moat-CEP ($m_\sigma=700, h_\omega=1.0, T=18$)', ps_z7, ws_z7,
         npz['Z700_herm_crit0'], npz['Z700_sigma_l'], (2, 320), (0.2, 20), 'mc700'),
    ]
    for ic, (title, ps, ws, Ah, As, xlim, ylim, mode) in enumerate(cols):
        for ir, (A, rlab) in enumerate([(Ah, r'$\rho_{\rm crit}^{\rm herm}$'), (As, r'$\rho_{\sigma_l\sigma_l}$')]):
            ax = axs[ir, ic]
            Ap = np.where(np.isfinite(A) & (A > 0), A, np.nan)
            vmax = np.nanpercentile(Ap, 99.5)
            vmin = max(vmax * 8e-3, np.nanmin(Ap)) if ic != 1 else max(vmax * 3e-3, np.nanmin(Ap))
            mesh = ax.pcolormesh(ps, ws, Ap, shading='auto', cmap='inferno',
                                 norm=LogNorm(vmin=vmin, vmax=vmax))
            lc = np.linspace(0, max(xlim[1], ylim[1]), 100)
            ax.plot(lc, lc, 'w--', lw=1.0, alpha=0.8)
            if mode == 'ridge21':
                p_r = np.linspace(2, 100, 100)
                ax.plot(p_r, 0.090 * p_r, 'c--', lw=1.3, label=r'$\omega/|\mathbf{p}| = 0.090$')
                if ir == 0:
                    ax.legend(loc='upper left', fontsize=7.2, facecolor='#222222', labelcolor='white', framealpha=0.75)
            elif mode == 'mc700':
                ax.axhline(0.5, color='cyan', ls=':', lw=1.2, alpha=0.9, label=r'$\omega=0.5$ MeV slice')
                p_r = np.linspace(2, 80, 50)
                ax.plot(p_r, 0.042 * p_r, 'c--', lw=1.2, label=r'crit. ridge ($v_c=0.042$)')
                ax.plot([245.0], [2.0], 'co', ms=7.0, mfc='none', mew=1.7, label='moaton (2.0, 245)')
                if ir == 0:
                    ax.legend(loc='upper right', fontsize=6.8, facecolor='#222222', labelcolor='white', framealpha=0.75)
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
    fig, axs = plt.subplots(2, 2, figsize=(11.2, 8.0))

    # (a) Point 2: Fixed-|p| ridge max over omega at corrected 2+1f PQMV CEPs (dT=0.5)
    ax = axs[0, 0]
    cols_hw = {'0.0': '#1f77b4', '1.0': '#2ca02c', '2.0': '#d62728'}
    for hw_s in ['0.0', '1.0', '2.0']:
        rows = fsp['low_wp_ridge_21f'][hw_s]['rows']
        ps = [r['p'] for r in rows]
        h_sl = [r['sigma_l']['height']*1e5 for r in rows]
        h_un = [r['unmix_sl']['height']*1e5 for r in rows]
        ax.plot(ps, h_sl, 'o-', color=cols_hw[hw_s], lw=1.8, ms=5.0,
                label=rf'$h_\omega={hw_s}$ mixed $\sigma_l$ ($v_c={rows[0]["sigma_l"]["v_phase"]:.3f}$)')
        ax.plot(ps, h_un, 'x--', color=cols_hw[hw_s], lw=1.2, ms=4.5, alpha=0.7,
                label=rf'$h_\omega={hw_s}$ unmixed')
    ax.set_xlim(0, 102); ax.set_ylim(0, 2.98)
    ax.set_xlabel(r'Fixed momentum $|\mathbf{p}|$ [MeV]')
    ax.set_ylabel(r'$\max_\omega\,\rho(\omega, |\mathbf{p}|)$ [$10^{-5}$ MeV$^{-2}$]')
    ax.set_title(r'(a) 2+1f PQMV near corrected CEPs ($\delta T=0.5$): critical ridge')
    ax.legend(loc='upper right', frameon=True, fontsize=6.6, ncol=2); ax.grid(alpha=0.25)

    # (b) Point 3A: Crossover Landau-damping ridge at (m_sig=480, hw=2.5, T=18, muB=1100)
    ax = axs[0, 1]
    ps_cx = npz['ps_cx_hw25']
    for w, col in zip([3, 14, 27, 50, 70], ['#1f77b4', '#2ca02c', '#d62728', '#ff7f0e', '#9467bd']):
        y = npz[f'CX25_w{w}_herm'] * 1e6
        mask = np.isfinite(y) & (ps_cx / w <= 3.5)
        ax.plot(ps_cx[mask] / w, y[mask], '-', color=col, lw=1.7, label=rf'$\omega={w}$ MeV')
    ax.axvline(1.0 / 0.75, color='k', ls='--', lw=1.1, alpha=0.75, label=r'$|\mathbf{p}|/\omega = 1/0.75$')
    ax.set_xlim(1.0, 3.2); ax.set_ylim(0, 3.1)
    ax.set_xlabel(r'$|\mathbf{p}|/\omega$ (rescaled momentum)')
    ax.set_ylabel(r'$\rho_{\rm crit}^{\rm herm}(\omega, |\mathbf{p}|)$ [$10^{-6}$ MeV$^{-2}$]')
    ax.set_title(r'(b) Crossover ($m_\sigma=480, T=18, \mu_B=1100$): fixed-$v$ ridge')
    ax.legend(loc='upper right', frameon=True, fontsize=7.0); ax.grid(alpha=0.25)

    # (c) Point 3B: Genuine softening critical peak + moaton approaching preempted moat-CEP!
    ax = axs[1, 0]
    ps_mc = npz['ps_mc_700']
    for Tt, col in zip(['30.0', '22.0', '18.0', '16.2', '15.6'], ['#1f77b4', '#2ca02c', '#ff7f0e', '#d62728', '#9467bd']):
        key = f"MC700_T{Tt.replace('.','p')}_w0p5_herm_crit0"
        y = npz[key] * 1e5
        rec = fsp['moat_cep_approach_2f'][f'T={Tt}']['slices']['w=0.5']['herm_crit0']
        v1 = 0.5 / rec['p1']['pos']
        ax.semilogy(ps_mc, np.where(y > 0, y, np.nan), '-', color=col, lw=1.8,
                    label=rf'$T={Tt}$ ($p_1={rec["p1"]["pos"]:.1f},\ v_1={v1:.3f}$)')
    ax.set_xlim(0, 330); ax.set_ylim(2e-2, 4e1)
    ax.set_xlabel(r'$|\mathbf{p}|$ [MeV]')
    ax.set_ylabel(r'$\rho_{\rm crit}^{\rm herm}(\omega=0.5\text{ MeV}, |\mathbf{p}|)$ [$10^{-5}$ MeV$^{-2}$]')
    ax.set_title(r'(c) Approaching moat-CEP ($m_\sigma=700, h_\omega=1.0, \mu_B=1087.9$)')
    ax.legend(loc='lower right', frameon=True, fontsize=6.9); ax.grid(which='both', alpha=0.25)

    # (d) Channel comparison at T=18.0, muB=1087.9, w=0.5 MeV (both peaks in soft mode, sigma_l, and nB_nB!)
    ax = axs[1, 1]
    s18 = fsp['moat_cep_approach_2f']['T=18.0']['slices']['w=0.5']
    dh = s18['herm_crit0']['rel_dip']*100; db = s18['biorth_crit0']['rel_dip']*100
    ds = s18['sigma_l']['rel_dip']*100; dn = s18['nB_nB']['rel_dip']*100
    ax.plot(ps_mc, npz['MC700_T18p0_w0p5_herm_crit0']*1e5, '-',  color='#1f77b4', lw=2.0, label=rf'$\rho_{{\rm crit}}^{{\rm herm}}$ (dip {dh:.1f}%)')
    ax.plot(ps_mc, npz['MC700_T18p0_w0p5_biorth_crit0']*1e5, '--', color='#2ca02c', lw=1.6, label=rf'$\rho_{{\rm crit}}^{{\rm biorth}}(0)$ (dip {db:.1f}%)')
    ax.plot(ps_mc, npz['MC700_T18p0_w0p5_sigma_l']*1e5,    '-',  color='#d62728', lw=1.7, label=rf'$\rho_{{\sigma_l\sigma_l}}$ (dip {ds:.1f}%)')
    ax2 = ax.twinx()
    ax2.plot(ps_mc, npz['MC700_T18p0_w0p5_nB_nB']/1e3, '-.', color='#9467bd', lw=1.6, label=rf'$\rho_{{n_B n_B}}$ [rhs] (dip {dn:.1f}%)')
    ax2.set_ylabel(r'$\rho_{n_B n_B}$ [$10^3$ MeV$^2$]', color='#9467bd')
    ax2.tick_params(axis='y', labelcolor='#9467bd')
    ax.set_xlim(0, 320); ax.set_ylim(0, 1.85)
    ax.set_xlabel(r'$|\mathbf{p}|$ [MeV]')
    ax.set_ylabel(r'$\rho(\omega=0.5\text{ MeV}, |\mathbf{p}|)$ [$10^{-5}$ MeV$^{-2}$]')
    ax.set_title(r'(d) All channels at $T=18,\ \mu_B=1087.9,\ \omega=0.5$ MeV')
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc='upper center', frameon=True, fontsize=7.0); ax.grid(alpha=0.25)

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
    c2f = [d for d in fsp['convergence']['qmv2f_moat_n_panel'] if d['rel_sl'] > 0]
    ax.loglog([d['n_panel'] for d in c21], [d['rel_sl'] for d in c21], 'o-', color='#1f77b4', lw=1.8, ms=6, label=r'2+1f PQMV ($50,150$)')
    ax.loglog([d['n_panel'] for d in c2f], [d['rel_sl'] for d in c2f], 's-', color='#d62728', lw=1.8, ms=6, label=r'2f QMV ($0.5,245$)')
    ax.set_xlabel(r'GL nodes per panel $n_{\rm panel}$')
    ax.set_ylabel(r'Rel. error vs $n_{\rm panel}=96$')
    ax.set_title(r'(b) Composite quadrature convergence')
    ax.legend(loc='upper right', frameon=True); ax.grid(which='both', alpha=0.25)

    # (c) Regulator eps -> 0^+ convergence
    ax = axs[2]
    e21 = [d for d in fsp['convergence']['pqmv21_eps'] if d['eps'] > 0]
    e2f = [d for d in fsp['convergence']['qmv2f_moat_eps'] if d['eps'] > 0]
    eps_arr = np.array([d['eps'] for d in e21])
    ax.loglog(eps_arr, [d['rel_sl'] for d in e21], 'o-', color='#1f77b4', lw=1.8, ms=6, label=r'2+1f PQMV ($50,150$)')
    ax.loglog([d['eps'] for d in e2f], [d['rel_sl'] for d in e2f], 's-', color='#d62728', lw=1.8, ms=6, label=r'2f QMV ($0.5,245$)')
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
