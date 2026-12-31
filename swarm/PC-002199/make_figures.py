"""
make_figures.py — Generate publication-quality figures for PC-002199 from saved
JSON diagnostics and compressed NPZ snapshots.
"""

import os
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, 'data')
SNAP = os.path.join(DATA, 'snapshots')
FIGS = os.path.join(BASE, 'figures')
os.makedirs(FIGS, exist_ok=True)

plt.rcParams.update({
    'font.size': 9.5, 'axes.titlesize': 10.5, 'axes.labelsize': 9.5,
    'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5, 'legend.fontsize': 8.0,
    'figure.dpi': 180
})


def load_json(name):
    p = os.path.join(DATA, name)
    return json.load(open(p)) if os.path.exists(p) else None


def plot_snapshot(ax, snap_name, title, show_comp=True, vmin=-0.6, vmax=0.5, z_step_line=1000):
    p = os.path.join(SNAP, f'{snap_name}.npz')
    if not os.path.exists(p):
        ax.text(0.5, 0.5, f'Missing {snap_name}', ha='center', va='center')
        return
    d = np.load(p)
    x = d['xc_km']
    z = d['zc_km']
    T = d['Theta'].T  # (nz, nx)
    u = d['uc_cm_yr'].T
    w = d['wc_cm_yr'].T
    norm = TwoSlopeNorm(vmin=vmin, vcenter=0.0, vmax=vmax)
    im = ax.pcolormesh(x, z, T, cmap='RdBu_r', norm=norm, shading='auto')
    ax.axhline(660, color='k', ls='--', lw=0.9, alpha=0.8)
    ax.axhline(z_step_line, color='k', ls=':', lw=1.1, alpha=0.9)
    if show_comp and 'C_LM' in d and np.ptp(d['C_LM']) > 0.1:
        ax.contour(x, z, d['C_LM'].T, levels=[0.5], colors=['#1b7837'], linewidths=1.3)
    # Velocity quiver (subsampled)
    sx = max(1, len(x) // 18)
    sz = max(1, len(z) // 10)
    ax.quiver(x[::sx], z[::sz], u[::sz, ::sx], w[::sz, ::sx],
              color='k', alpha=0.45, scale_units='xy', width=0.0025)
    ax.set_ylim(2900, 0)
    ax.set_title(title)
    ax.set_xlabel('x (km)')
    ax.set_ylabel('Depth z (km)')
    return im


def make_fig1():
    th = load_json('analytical_theory.json')
    s1 = load_json('suite1_viscosity.json')
    if not (th and s1):
        return
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.6))

    # (a) Analytical Law 1 vs 2D Stokes Suite 1A
    ax = axes[0, 0]
    rows = s1['step_const_alpha']
    rs = np.array([r['r_eta'] for r in rows])
    w_rat = np.array([r['plume']['vel_ratio_wU_over_wL'] for r in rows], dtype=float)
    a_rat = np.array([r['plume']['width_ratio_aU_over_aL'] for r in rows], dtype=float)
    w_norm = w_rat / w_rat[0]
    a_norm = a_rat / a_rat[0]
    r_line = np.geomspace(1, 100, 100)
    ax.loglog(r_line, r_line**(1.0/3.0), 'r--', lw=1.4, label=r'2D theory $w_U/w_L = r_\eta^{+1/3}$')
    ax.loglog(r_line, r_line**(-1.0/3.0), 'b--', lw=1.4, label=r'2D theory $a_U/a_L = r_\eta^{-1/3}$')
    ax.loglog(r_line, r_line**(0.5), 'r:', lw=1.1, alpha=0.7, label=r'3D theory $w_U/w_L = r_\eta^{+1/2}$')
    ax.loglog(rs, w_norm, 'ro', ms=6.5, label=r'2D Stokes plume $(w_U/w_L)/(w_U/w_L)_1$')
    ax.loglog(rs, a_norm, 'bs', ms=6.0, label=r'2D Stokes plume $(a_U/a_L)/(a_U/a_L)_1$')
    ax.axhline(1.0, color='gray', lw=0.7)
    ax.set_xlabel(r'Imposed 1,000-km viscosity jump $r_\eta = \eta_L/\eta_U$')
    ax.set_ylabel('Normalized ratio across 1,000 km')
    ax.set_title('(a) Plume Acceleration & Thinning Across 1D Viscosity Step')
    ax.legend(loc='best', frameon=True, framealpha=0.85)
    ax.grid(True, which='both', alpha=0.25)

    # (b) Analytical Law 2: Free-Slip Lubrication Delay (linear background flow + Law 1 scaling)
    ax = axes[0, 1]
    pt = th['propagator_2d']['plate_driven']
    colors = {'4000': '#1b9e77', '6000': '#d95f02', '9000': '#7570b3', '18000': '#e7298a'}
    for Lx, col in colors.items():
        if Lx in pt:
            r_v = [d['r_eta'] for d in pt[Lx]]
            r2d = [d['Refr_2D'] for d in pt[Lx]]
            r3d = [d['Refr_3D'] for d in pt[Lx]]
            ax.loglog(r_v, r2d, '-', color=col, lw=1.6, label=f'2D $L_x$={int(Lx)//1000} Mm')
            ax.loglog(r_v, r3d, ':', color=col, lw=1.2)
    ax.axhline(1.0, color='k', ls='--', lw=1.0)
    ax.axvspan(10, 100, color='gold', alpha=0.18, label='Earth geoid $r_\\eta \\in [10, 100]$')
    ax.set_xlabel(r'Imposed 1,000-km viscosity jump $r_\eta$')
    ax.set_ylabel(r'Linearized index $\mathcal{R}_{\rm lin} = (u_{\rm ETZ}/u_{\rm LM})\,r_\eta^{-\beta}$')
    ax.set_title('(b) Linear Free-Slip Lubrication Delay (2D solid, 3D dotted)')
    ax.set_ylim(0.04, 15)
    ax.legend(loc='lower right', ncol=2, fontsize=7.5)
    ax.grid(True, which='both', alpha=0.25)

    # (c)-(d) Snapshots: Pure 1D Step (r=30) plume vs slab
    plot_snapshot(axes[1, 0], 's1_plume_step_r30', '(c) Thermal Plume at 1D Step ($r_\\eta=30$): Thins & Shoots Through', show_comp=False)
    plot_snapshot(axes[1, 1], 's1_slab35_step_r30', '(d) Slab at 1D Step ($r_\\eta=30$, 35 Myr): Decelerates & Thickens', show_comp=False)

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, 'fig1_analytical_and_parity.png'))
    plt.close(fig)


def make_fig2():
    s3 = load_json('suite3_regime_map.json')
    if not s3:
        return
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8))

    # (a) Joint Regime Map in (drho_LM, gamma_660) at r_eta=30
    ax = axes[0, 0]
    rows = s3['grid_r30']
    drhos = sorted(set(r['drho_LM_kg_m3'] for r in rows))
    gams = sorted(set(r['gamma_660'] for r in rows))
    # Map (drho, gam) -> cell color by joint outcome:
    # 0: neither deflects at 1000; 1: slab only (660 or 1000); 2: plume LMPZ only; 3: JOINT CO-DEFLECTION AT ~1000 KM!
    mat = np.zeros((len(gams), len(drhos)))
    labels = [['' for _ in drhos] for _ in gams]
    short_s = {'stagnant_660': 'S660', 'stagnant_1000': 'S1000', 'flattened_1000': 'F1000', 'deep_penetrating': 'Spen'}
    short_p = {'LMPZ_ponded': 'LMPZ', 'accelerated_thinned': 'Pacc', 'penetrating_straight': 'Ppen', 'deep_stalled': 'Pdeep', 'bent_at_1000': 'Pbent'}
    for r in rows:
        i = gams.index(r['gamma_660'])
        j = drhos.index(r['drho_LM_kg_m3'])
        sr = r['slab']['regime']; pr = r['plume']['regime']
        s_ok = sr in ('stagnant_1000', 'flattened_1000')
        p_ok = (pr == 'LMPZ_ponded')
        mat[i, j] = 3 if (s_ok and p_ok) else (2 if p_ok else (1 if s_ok else 0))
        labels[i][j] = f"{short_s.get(sr, sr)}\n{short_p.get(pr, pr)}"

    from matplotlib.colors import ListedColormap
    cmap = ListedColormap(['#e0e0e0', '#92c5de', '#f4a582', '#4dac26'])
    ax.imshow(mat, origin='lower', cmap=cmap, vmin=-0.5, vmax=3.5, aspect='auto')
    for i in range(len(gams)):
        for j in range(len(drhos)):
            ax.text(j, i, labels[i][j], ha='center', va='center', fontsize=7.8,
                    fontweight='bold' if mat[i, j] == 3 else 'normal',
                    color='white' if mat[i, j] == 3 else 'black')
    ax.set_xticks(range(len(drhos))); ax.set_xticklabels([f'{int(d)}' for d in drhos])
    ax.set_yticks(range(len(gams))); ax.set_yticklabels([f'{g:.1f}' for g in gams])
    ax.set_xlabel(r'Lower-mantle compositional density step $\Delta\rho_{\rm LM}$ (kg m$^{-3}$)')
    ax.set_ylabel(r'660-km Clapeyron slope $\gamma_{660}$ (MPa K$^{-1}$)')
    ax.set_title('(a) Joint Regime Map (imposed steps at 1,000 km, $r_\\eta=30$; green = Co-Deflection)')

    # (b)-(d) Coupled Simultaneous Slab+Plume 8700 x 2900 km Box Snapshots!
    plot_snapshot(axes[0, 1], 's2_coupled_r30_thermal', '(b) Coupled Box: Step Only ($r_\\eta=30$, $\\Delta\\rho_{\\rm LM}=0$, $\\gamma_{660}=0$; $\\theta_U=26.1^\\circ$)', show_comp=False)
    plot_snapshot(axes[1, 0], 's2_coupled_r30_TC_LMPZ', '(c) Coupled Box: Co-Deflection ($r_\\eta=30$, $\\Delta\\rho_{\\rm LM}=50$, $\\gamma_{660}=-2$)', show_comp=True)
    plot_snapshot(axes[1, 1], 's3_long_LMPZ_secondary_plumes', '(d) Long-Duration LMPZ (450 Myr): Offset Secondary Thermal Plumes', show_comp=True)

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, 'fig2_regime_map_and_co_deflection.png'))
    plt.close(fig)


def make_fig3():
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.6))
    plot_snapshot(axes[0, 0], 's4_slab_inside_LVZ', '(a) Sporadic LVZ (No Trench Retreat): Slab Passes 1000 km ($z_{\\rm cm}=1332$ km)', show_comp=False)
    plot_snapshot(axes[0, 1], 's4_plume_into_LVZ', '(b) Same Sporadic LVZ: Plume Channeled & Accelerated (No Ponding)', show_comp=False)
    plot_snapshot(axes[1, 0], 's4_plume_through_gap', '(c) BEAMS Pyrolitic Gap: Plume Ascends Straight Through', show_comp=True)
    plot_snapshot(axes[1, 1], 's4_plume_beneath_BEAMS', '(d) Plume Beneath BEAMS: Deflected Around Flank (+865 km)', show_comp=True)
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, 'fig3_geographical_variability.png'))
    plt.close(fig)


def make_fig4():
    bm = load_json('benchmarks.json')
    cv = load_json('convergence.json')
    if not (bm and cv):
        return
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.4))

    # (a) SolKz & SolCx 2nd-order convergence
    ax = axes[0, 0]
    for key, lbl, mk, col in [('solkz', 'SolKz ($10^6\\times$ exp)', 'o', 'C0'),
                               ('solcx', 'SolCx ($10^6\\times$ jump)', 's', 'C3')]:
        ns = np.array([r['n'] for r in bm[key]], dtype=float)
        ev = np.array([r['err_v'] for r in bm[key]])
        ep = np.array([r['err_p'] for r in bm[key]])
        ax.loglog(1.0 / ns, ev, f'{mk}-', color=col, lw=1.6, label=f'{lbl} $v$')
        ax.loglog(1.0 / ns, ep, f'{mk}--', color=col, lw=1.2, alpha=0.8, label=f'{lbl} $p$')
    hs = np.array([1/32, 1/256])
    ax.loglog(hs, 12.0 * hs**2, 'k:', lw=1.2, label=r'$\mathcal{O}(h^2)$ reference')
    ax.set_xlabel('Grid spacing $h = 1/n$')
    ax.set_ylabel('Relative $L_2$ error')
    ax.set_title('(a) Analytic Variable-Viscosity Stokes Benchmarks')
    ax.legend(fontsize=7.3); ax.grid(True, which='both', alpha=0.25)

    # (b) Mesh refinement of Slab z_cm and Plume z_top across 96x48..320x160
    ax = axes[0, 1]
    mr = cv['mesh_refinement']
    dxs = [r['dx_km'] for r in mr['slab_1000_stagnant']]
    z_slab = [r['metrics']['z_cm_km'] for r in mr['slab_1000_stagnant']]
    z_plume = [r['metrics']['z_top_km'] for r in mr['plume_1000_LMPZ']]
    ax.plot(dxs, z_slab, 'bo-', lw=1.6, label=r'Slab $z_{\rm cm}$ (1000-km stagnant)')
    ax.plot(dxs, z_plume, 'rs-', lw=1.6, label=r'LMPZ Plume $z_{\rm top}$')
    ax.axvline(30.2, color='gray', ls='--', lw=0.9, label='Production grid (192x96)')
    ax.invert_xaxis()
    ax.set_xlabel('Grid spacing $\\Delta x = \\Delta z$ (km)')
    ax.set_ylabel('Characteristic depth (km)')
    ax.set_title('(b) Spatial Convergence (96x48 to 320x160)')
    ax.legend(fontsize=7.8); ax.grid(True, alpha=0.25)

    # (c) Mesh refinement of Plume acceleration wU/wL and LMPZ spread
    ax = axes[1, 0]
    w_rat = [r['metrics']['vel_ratio_wU_over_wL'] for r in mr['plume_step30_accel']]
    spr = [r['metrics']['LMPZ_spread_ratio'] for r in mr['plume_1000_LMPZ']]
    ax2 = ax.twinx()
    l1 = ax.plot(dxs, w_rat, 'ro-', lw=1.6, label=r'Step-30 plume $w_U/w_L$')
    l2 = ax2.plot(dxs, spr, 'g^-', lw=1.6, label=r'LMPZ spread $W_{\rm LMPZ}/W_{\rm LM}$')
    ax.invert_xaxis()
    ax.set_xlabel('Grid spacing $\\Delta x = \\Delta z$ (km)')
    ax.set_ylabel(r'Velocity ratio $w_U/w_L$', color='r')
    ax2.set_ylabel('LMPZ spreading ratio', color='g')
    ax.set_title('(c) Spatial Convergence of Plume Acceleration & Ponding')
    lns = l1 + l2; labs = [l.get_label() for l in lns]
    ax.legend(lns, labs, loc='center left', fontsize=7.8); ax.grid(True, alpha=0.25)

    # (d) CFL halving & Box-width stability
    ax = axes[1, 1]
    cfl_rows = cv['cfl_refinement']['slab_1000_stagnant']
    cfl_p = cv['cfl_refinement']['plume_1000_LMPZ']
    cfls = [r['cfl'] for r in cfl_rows]
    ax.plot(cfls, [r['metrics']['z_cm_km'] for r in cfl_rows], 'bo-', lw=1.6, label='Slab $z_{\\rm cm}$ vs CFL')
    ax.plot(cfls, [r['metrics']['z_top_km'] for r in cfl_p], 'rs-', lw=1.6, label='LMPZ $z_{\\rm top}$ vs CFL')
    ax.invert_xaxis()
    ax.set_xlabel('Advective CFL number')
    ax.set_ylabel('Characteristic depth (km)')
    ax.set_title('(d) Timestep Convergence (CFL = 0.50, 0.25, 0.125)')
    ax.legend(fontsize=8.0); ax.grid(True, alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, 'fig4_benchmarks_and_convergence.png'))
    plt.close(fig)


def make_fig5():
    rc = load_json('revision_checks.json')
    s2 = load_json('suite2_wind_coupled.json')
    if not (rc and s2):
        return
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8))

    # (a)-(b) Prescribed-depth control (z_v = z_c = 1,500 km, 192x96)
    plot_snapshot(axes[0, 0], 's_rev_slab_1500_drho35',
                  '(a) Steps at 1,500 km: Slab Settles at $z_{\\rm cm}=1{,}442$ km',
                  show_comp=True, z_step_line=1500)
    plot_snapshot(axes[0, 1], 's_rev_plume_1500_drho50',
                  '(b) Steps at 1,500 km: Plume Ponds ($z_{\\rm top}=1{,}314$, $W=2{,}589$ km)',
                  show_comp=True, z_step_line=1500)

    # (c) Linearized Law 2 index vs. directly measured nonlinear fixed-wind tan(theta_U)/tan(theta_L)
    ax = axes[1, 0]
    lw = rc['linear_plate_wind_verification']
    r_lw = [d['r_eta'] for d in lw]
    ax.loglog(r_lw, [d['analytical_Refr_2D'] for d in lw], 'b-', lw=1.8,
              label=r'Analytical $\mathcal{R}_{\rm lin,2D}$ ($L_x=5.8$ Mm)')
    ax.loglog(r_lw, [d['stokes_sharp_Refr_2D'] for d in lw], 'c^', ms=5.5,
              label=r'Plume-free Stokes $(u_{\rm ETZ}/u_{\rm LM})r_\eta^{-1/3}$')

    fw = s2['plate_wind_fixed_U2']
    ax.loglog([d['r_eta'] for d in fw], [d['plume']['refraction_tanU_over_tanL'] for d in fw],
              'ro-', ms=6.0, lw=1.4, label=r'Nonlinear fixed-wind $\tan\theta_U/\tan\theta_L$ (Table 4)')
    wt = rc['fixed_wind_time_sensitivity']
    wt_early = [d for d in wt if d.get('stage') == 'early']
    wt_late = [d for d in wt if d.get('stage') != 'early']
    if wt_early:
        ax.loglog([d['r_eta'] for d in wt_early], [d['tan_ETZ_600_950_over_tanL'] for d in wt_early],
                  'gD:', ms=5.0, lw=1.1, label=r'Early arrival ETZ (600–950 km)')
    if wt_late:
        ax.loglog([d['r_eta'] for d in wt_late], [d['plume']['refraction_tanU_over_tanL'] for d in wt_late],
                  'ms--', ms=5.2, lw=1.1, label=r'Nonlinear fixed-wind (late/alt. times)')
    ax.axhline(1.0, color='k', ls='--', lw=1.0)
    ax.axvspan(10, 100, color='gold', alpha=0.18, label=r'Earth geoid $r_\eta \in [10, 100]$')
    ax.set_xlabel(r'Imposed 1,000-km viscosity jump $r_\eta$')
    ax.set_ylabel(r'Refraction ratio ($\mathcal{R}_{\rm lin}$ vs. $\tan\theta_U/\tan\theta_L$)')
    ax.set_title('(c) Linear Index vs. Nonlinear Fixed-Wind $\\tan\\theta_U/\\tan\\theta_L$')
    ax.set_ylim(0.18, 2200)
    ax.legend(loc='upper center', ncol=2, fontsize=6.6, frameon=True, framealpha=0.92)
    ax.grid(True, which='both', alpha=0.25)

    # (d) Coupled box with gamma_660 = -2.5 MPa/K (theta_U = 40.9 deg, contrasting Fig. 2b's 26.1 deg)
    plot_snapshot(axes[1, 1], 's2_coupled_r30_g660',
                  '(d) Coupled Box: Step + 660 ($r_\\eta=30$, $\\Delta\\rho_{\\rm LM}=0$, $\\gamma_{660}=-2.5$; $\\theta_U=40.9^\\circ$)',
                  show_comp=False, z_step_line=1000)

    plt.tight_layout(pad=1.2)
    plt.savefig(os.path.join(FIGS, 'fig5_revision_controls.png'))
    plt.close(fig)


if __name__ == '__main__':
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print("Generated all figures in", FIGS)
