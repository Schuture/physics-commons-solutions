#!/usr/bin/env python3
"""Analyze PC-004826 driven 3D reconnection runs: power-law fits, convergence, and figures."""
import glob, json, os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SUB = os.path.dirname(HERE)
DATA = os.path.join(SUB, 'data')
RUNS = os.path.join(DATA, 'runs')
os.makedirs(DATA, exist_ok=True)


def load_run(tag):
    csv_p = os.path.join(RUNS, f'{tag}.csv')
    meta_p = os.path.join(RUNS, f'{tag}.meta')
    if not os.path.exists(csv_p):
        return None
    with open(csv_p) as f:
        hdr = f.readline().strip().split(',')
    arr = np.loadtxt(csv_p, delimiter=',', skiprows=1)
    if arr.ndim == 1:
        arr = arr[None, :]
    d = {h: arr[:, i] for i, h in enumerate(hdr)}
    meta = {}
    if os.path.exists(meta_p):
        txt = open(meta_p).read()
        for k, v in re.findall(r'(\w+)=([^\s]+)', txt):
            try:
                meta[k] = float(v)
            except ValueError:
                meta[k] = v
    return d, meta


def fit_power(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    m = (x > 0) & (y > 0) & np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    if len(x) < 2:
        return None
    lx, ly = np.log(x), np.log(y)
    slope, intercept = np.polyfit(lx, ly, 1)
    yhat = slope * lx + intercept
    ss_tot = np.sum((ly - ly.mean())**2)
    r2 = 1.0 - np.sum((ly - yhat)**2) / ss_tot if ss_tot > 1e-30 else 1.0
    loo = []
    if len(x) >= 3:
        for i in range(len(x)):
            idx = np.arange(len(x)) != i
            s_i, _ = np.polyfit(lx[idx], ly[idx], 1)
            loo.append(float(s_i))
    return dict(
        n=int(len(x)),
        exp=float(slope),
        coef=float(np.exp(intercept)),
        R2=float(r2),
        loo_min=float(min(loo)) if loo else float(slope),
        loo_max=float(max(loo)) if loo else float(slope),
    )


def snap_row(tag, target_t=2.5):
    res = load_run(tag)
    if res is None:
        return None
    d, meta = res
    idx = int(np.argmin(np.abs(d['t'] - target_t)))
    eta = float(meta.get('eta', np.nan))
    nu = float(meta.get('nu', np.nan))
    nx = int(meta.get('nx', 0))
    geom = str(meta.get('geom', ''))
    mode = str(meta.get('mode', ''))
    dmin = float(meta.get('dmin', np.nan))
    z0 = float(meta.get('z0', 0.7))
    L = float(d['L'][idx])
    Ho = float(d['H_ohm'][idx])
    Hv = float(d['H_visc'][idx])
    phi_m = float(d['Phi_max'][idx])
    phi_s = float(d['Phi_sep'][idx])
    return dict(
        tag=tag, nx=nx, geom=geom, mode=mode, eta=eta, nu=nu,
        beta=float(meta.get('beta', np.nan)),
        u0=float(meta.get('u0', np.nan)),
        alpha=float(meta.get('alpha', np.nan)) if geom == 'sep' else np.nan,
        dmin=dmin, t=float(d['t'][idx]),
        Jmax=float(d['Jmax'][idx]),
        Jmax_sep=float(d['Jmax_sep'][idx]) if geom == 'sep' else np.nan,
        Phi_max=phi_m,
        Phi_sep=phi_s,
        Phi_sep_ratio=float(phi_s / phi_m) if phi_m > 0 else np.nan,
        L=L, w=float(d['w'][idx]), d=float(d['d'][idx]),
        w_mid=float(d['w_mid'][idx]), d_mid=float(d['d_mid'][idx]),
        w_all=float(d['w_all'][idx]), d_all=float(d['d_all'][idx]),
        L_fwhm=float(d['L_fwhm'][idx]), w_fwhm=float(d['w_fwhm'][idx]), d_fwhm=float(d['d_fwhm'][idx]),
        x_peak=float(d['x_peak'][idx]), y_peak=float(d['y_peak'][idx]), z_peak=float(d['z_peak'][idx]),
        xc=float(d['xc'][idx]), yc=float(d['yc'][idx]), zc=float(d['zc'][idx]),
        zmin_cc=float(d['zmin_cc'][idx]), zmax_cc=float(d['zmax_cc'][idx]),
        n_comp=int(d['n_comp'][idx]),
        n_cells_cc=int(d['n_cells_cc'][idx]),
        n_zplanes_cc=int(d['n_zplanes_cc'][idx]),
        frac_cc_wt=float(d['frac_cc_wt'][idx]),
        frac_in_z0=float(d['frac_in_z0'][idx]),
        frac_all_in_z0=float(d['frac_all_in_z0'][idx]),
        n_peaks_z0=int(d['n_peaks_z0'][idx]),
        S_L=float(L / eta) if eta > 0 else np.nan,
        S_2z0=float(2.0 * z0 / eta) if (geom == 'sep' and eta > 0) else np.nan,
        d_over_dmin=float(d['d'][idx] / dmin) if dmin > 0 else np.nan,
        H_ohm=Ho, H_visc=Hv,
        f_visc=float(Hv / (Ho + Hv)) if (Ho + Hv) > 0 else np.nan,
        dEtot_rel=float(d['dEtot_rel'][idx]),
        divB_max=float(d['divB_max'][idx]),
        xb_phi=float(d['xb_phi'][idx]), yb_phi=float(d['yb_phi'][idx]),
    )


def main():
    all_tags = sorted(os.path.basename(p)[:-4] for p in glob.glob(os.path.join(RUNS, '*.csv')))
    rows = []
    for t in all_tags:
        r = snap_row(t, 2.5)
        if r is not None:
            rows.append(r)

    cols = [
        'tag', 'nx', 'geom', 'mode', 'eta', 'nu', 'beta', 'u0', 'alpha', 'dmin', 't',
        'Jmax', 'Jmax_sep', 'Phi_max', 'Phi_sep', 'Phi_sep_ratio',
        'L', 'w', 'd', 'w_mid', 'd_mid', 'w_all', 'd_all', 'L_fwhm', 'w_fwhm', 'd_fwhm',
        'x_peak', 'y_peak', 'z_peak', 'xc', 'yc', 'zc', 'zmin_cc', 'zmax_cc',
        'n_comp', 'n_cells_cc', 'n_zplanes_cc', 'frac_cc_wt', 'frac_in_z0', 'frac_all_in_z0',
        'n_peaks_z0', 'S_L', 'S_2z0', 'd_over_dmin', 'H_ohm', 'H_visc', 'f_visc',
        'dEtot_rel', 'divB_max', 'xb_phi', 'yb_phi'
    ]
    with open(os.path.join(DATA, 'master_summary.csv'), 'w') as f:
        f.write(','.join(cols) + '\n')
        for r in rows:
            f.write(','.join(str(r[c]) for c in cols) + '\n')

    by_tag = {r['tag']: r for r in rows}
    def collect(tags):
        return [by_tag[t] for t in tags if t in by_tag]

    sep32_eta = collect(['sep32_e0.02', 'sep32_e0.01', 'sep32_e0.005', 'sep32_e0.0025', 'sep32_e0.00125'])
    sep48_eta = collect(['sep48_e0.02', 'sep48_e0.01', 'sep48_e0.005', 'sep48_e0.0025', 'sep48_e0.00125'])
    null32_eta = collect(['null32_e0.02', 'null32_e0.01', 'null32_e0.005', 'null32_e0.0025'])
    null48_eta = collect(['null48_e0.01', 'null48_e0.005', 'null48_e0.0025'])
    qsl32_eta = collect(['qsl32_e0.02', 'qsl32_e0.01', 'qsl32_e0.005', 'qsl32_e0.0025'])
    sep32_beta_core = collect(['sep32_b0.05', 'sep32_e0.005', 'sep32_b0.25', 'sep32_b0.5'])
    sep32_beta_all = collect(['sep32_b0.05', 'sep32_e0.005', 'sep32_b0.25', 'sep32_b0.5', 'sep32_b2.0'])
    sep32_u0 = collect(['sep32_u0.025', 'sep32_e0.005', 'sep32_u0.10'])
    sep32_alpha_proper = collect(['sep32_a0.25', 'sep32_e0.005', 'sep32_a1.0'])
    sep32_alpha_all = collect(['sep32_a0.0', 'sep32_a0.25', 'sep32_e0.005', 'sep32_a1.0'])
    conv_e005 = collect(['sep32_e0.005', 'sep48_e0.005', 'sep64_e0.005'])
    conv_null = collect(['null32_e0.005', 'null48_e0.005'])
    conv_qsl = collect(['qsl32_e0.005', 'qsl48_e0.005'])

    fit_keys = ('Jmax', 'Jmax_sep', 'Phi_max', 'Phi_sep', 'L', 'w', 'd', 'w_mid', 'd_mid', 'L_fwhm', 'w_fwhm', 'd_fwhm')
    fits = {}
    def add_series_fits(label, ser, xkey='eta', keys=fit_keys):
        if len(ser) < 2:
            return
        xs = [r[xkey] for r in ser]
        fits[label] = {k: fit_power(xs, [r[k] for r in ser]) for k in keys}

    add_series_fits('sep32_eta_all', sep32_eta)
    add_series_fits('sep32_eta_res', [r for r in sep32_eta if r['eta'] >= 0.0025])
    add_series_fits('sep48_eta_all', sep48_eta)
    add_series_fits('sep48_eta_res', [r for r in sep48_eta if r['eta'] >= 0.0025])
    add_series_fits('null32_eta', null32_eta)
    add_series_fits('null48_eta', null48_eta)
    add_series_fits('qsl32_eta', qsl32_eta)
    add_series_fits('sep32_beta_core', sep32_beta_core, xkey='beta')
    add_series_fits('sep32_beta_all', sep32_beta_all, xkey='beta')
    add_series_fits('sep32_u0', sep32_u0, xkey='u0')
    add_series_fits('sep32_alpha_proper', sep32_alpha_proper, xkey='alpha')

    # Duration fits from sep32_long_t4 over t in [1.5, 4.0] and [2.5, 4.0]
    lt = load_run('sep32_long_t4')
    if lt is not None:
        dlt, _ = lt
        for lbl, tlo in [('sep32_duration_1p5_4', 1.49), ('sep32_duration_2p5_4', 2.49)]:
            m = dlt['t'] >= tlo
            if np.sum(m) >= 3:
                fits[lbl] = {k: fit_power(dlt['t'][m], dlt[k][m]) for k in fit_keys if k in dlt}

    with open(os.path.join(DATA, 'scaling_fits.json'), 'w') as f:
        json.dump(fits, f, indent=2)

    print("=== MASTER SUMMARY (t=2.5) ===")
    for r in rows:
        print(f"{r['tag']:16s} nx={r['nx']:2d} e={r['eta']:.5f} b={r['beta']:.2f} u={r['u0']:.3f} a={r['alpha']:.2f} | "
              f"J={r['Jmax']:.3f} (Jsep={r['Jmax_sep']:.3f}) Phi={r['Phi_max']:.3e} (sep={r['Phi_sep']:.3e}, {100*r['Phi_sep_ratio']:.1f}%) "
              f"L/w/d=({r['L']:.3f},{r['w']:.3f},{r['d']:.3f}) mid=({r['w_mid']:.3f},{r['d_mid']:.3f}) "
              f"fin={r['frac_in_z0']:.3f} nz={r['n_zplanes_cc']:2d} pk={r['n_peaks_z0']} d/dx={r['d_over_dmin']:.2f}")

    print("\n=== CONVERGENCE AT eta=nu=0.005, beta=0.1, u0=0.05 (t=2.5) ===")
    for name, seq in [('Separator', conv_e005), ('Null', conv_null), ('QSL', conv_qsl)]:
        for i in range(1, len(seq)):
            a, b = seq[i-1], seq[i]
            psep_str = (f"Phi_sep {a['Phi_sep']:.5e}->{b['Phi_sep']:.5e} ({100*(b['Phi_sep']/a['Phi_sep']-1):+.2f}%), "
                        if name == 'Separator' else "")
            print(f"  [{name}] {a['nx']}^3 -> {b['nx']}^3: "
                  f"J {a['Jmax']:.4f}->{b['Jmax']:.4f} ({100*(b['Jmax']/a['Jmax']-1):+.2f}%), "
                  f"Phi {a['Phi_max']:.5e}->{b['Phi_max']:.5e} ({100*(b['Phi_max']/a['Phi_max']-1):+.2f}%), "
                  f"{psep_str}"
                  f"L {a['L']:.4f}->{b['L']:.4f}, "
                  f"w {a['w']:.4f}->{b['w']:.4f} ({100*(b['w']/a['w']-1):+.2f}%), "
                  f"d {a['d']:.4f}->{b['d']:.4f} ({100*(b['d']/a['d']-1):+.2f}%), "
                  f"d_mid {a['d_mid']:.4f}->{b['d_mid']:.4f} ({100*(b['d_mid']/a['d_mid']-1):+.2f}%)")

    print("\n=== KEY FITS ===")
    for lbl in ['sep48_eta_all', 'sep48_eta_res', 'sep32_eta_all', 'sep32_eta_res',
                'null48_eta', 'null32_eta', 'qsl32_eta', 'sep32_beta_core', 'sep32_beta_all',
                'sep32_u0', 'sep32_alpha_proper', 'sep32_duration_1p5_4', 'sep32_duration_2p5_4']:
        if lbl not in fits:
            continue
        print(f"[{lbl}]")
        for k in ['Jmax', 'Jmax_sep', 'Phi_max', 'Phi_sep', 'L', 'w', 'd', 'w_mid', 'd_mid', 'w_fwhm', 'd_fwhm']:
            fv = fits[lbl].get(k)
            if fv:
                print(f"  {k:9s}: n={fv['n']:2d} exp={fv['exp']:+.3f} [{fv['loo_min']:+.3f},{fv['loo_max']:+.3f}] R2={fv['R2']:.4f}")

    # Plots
    plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.3})

    # Fig 1: Jmax(eta) and Phi_max(eta) (plus separator Phi_sep) across all three geometries
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7))
    for lbl, ser, st, col in [
        ('Separator ($48^3$, inter-null)', sep48_eta, 'o-', '#1f77b4'),
        ('Separator ($32^3$, inter-null)', sep32_eta, 's--', '#6baed6'),
        ('Null spine-fan ($32^3$)', null32_eta, '^-.', '#d62728'),
        ('QSL $b_g=1$ ($32^3$)', qsl32_eta, 'D:', '#2ca02c'),
    ]:
        if not ser:
            continue
        ax1.loglog([r['eta'] for r in ser], [r['Jmax'] for r in ser], st, color=col, lw=1.7, ms=6, label=lbl)
        ax2.loglog([r['eta'] for r in ser], [r['Phi_max'] for r in ser], st, color=col, lw=1.7, ms=6, label=lbl)
    if sep48_eta:
        ax2.loglog([r['eta'] for r in sep48_eta], [r['Phi_sep'] for r in sep48_eta],
                   'o:', color='#08306b', mfc='white', lw=1.4, ms=5.5, label=r'Separator $\Phi_{\mathrm{sep}}$ ($48^3$)')
    er = np.array([1.25e-3, 2.0e-2])
    ax1.loglog(er, 0.085 * er**(-0.5), 'k--', lw=1.1, label=r'$\eta^{-0.50}$ (Sweet-Parker)')
    ax1.loglog(er, 0.014 * er**(-0.86), 'k:', lw=1.1, label=r'$\eta^{-0.86}$ (Effenberger+16 null)')
    ax2.loglog(er, 0.055 * er**(0.5), 'k--', lw=1.1, label=r'$\eta^{+0.50}$ (Sweet-Parker)')
    ax1.set_xlabel(r'Uniform resistivity $\eta$ ($\mathrm{Pr}_m=1$)')
    ax1.set_ylabel(r'$J_{\max}$ ($t=2.5$)')
    ax1.set_title('(a) Peak current density vs resistivity')
    ax1.set_ylim(0.20, 5.5)
    ax1.legend(fontsize=7.6, loc='upper right')
    ax2.set_xlabel(r'Uniform resistivity $\eta$ ($\mathrm{Pr}_m=1$)')
    ax2.set_ylabel(r'Reconnection voltage $\Phi = \max|\int E_\parallel\,dl|$')
    ax2.set_title('(b) Reconnection voltage vs resistivity')
    ax2.legend(fontsize=7.6, loc='lower right')
    fig.tight_layout()
    fig.savefig(os.path.join(SUB, 'fig1_eta_scaling_geoms.png'), dpi=160)
    plt.close(fig)

    # Fig 2: Centroid-subtracted single-component (L, w, d) for separator 48^3, all 3 geometries at 32^3, and 32->48->64 convergence
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.5))
    ax1, ax2, ax3 = axes
    if sep48_eta:
        et = [r['eta'] for r in sep48_eta]
        ax1.loglog(et, [r['L'] for r in sep48_eta], 'o-', color='#1f77b4', lw=1.7, label=r'$L$ (inter-null CC, $48^3$)')
        ax1.loglog(et, [r['w'] for r in sep48_eta], 's-', color='#ff7f0e', lw=1.7, label=r'$w$ (CC centered, $48^3$)')
        ax1.loglog(et, [r['d'] for r in sep48_eta], '^-', color='#d62728', lw=1.7, label=r'$d$ (CC centered, $48^3$)')
        ax1.loglog(et, [r['d_fwhm'] for r in sep48_eta], '^:', color='#9467bd', lw=1.4, label=r'$d_{\mathrm{FWHM}}$ (midplane, $48^3$)')
        ax1.axhline(1.40, color='#1f77b4', ls='--', lw=0.9, alpha=0.6, label=r'$2 z_0 = 1.40$')
        ax1.axhline(sep48_eta[0]['dmin'], color='gray', ls=':', lw=1.0, label=rf'$\Delta x_{{\min}}(48^3)={sep48_eta[0]["dmin"]:.3f}$')
    ax1.set_xlabel(r'Uniform resistivity $\eta$')
    ax1.set_ylabel('Layer dimension')
    ax1.set_title(r'(a) Separator CC dimensions ($48^3$)')
    ax1.set_ylim(0.025, 2.2)
    ax1.legend(fontsize=7.3, loc='center left', bbox_to_anchor=(0.01, 0.65))

    # Panel (b): all three geometries centroid-subtracted single-component w and d at 32^3
    for lbl, ser, col, mk in [
        ('Sep ($32^3$)', sep32_eta, '#1f77b4', 'o'),
        ('Null ($32^3$)', null32_eta, '#d62728', '^'),
        ('QSL ($32^3$)', qsl32_eta, '#2ca02c', 'D'),
    ]:
        if not ser:
            continue
        et = [r['eta'] for r in ser]
        ax2.loglog(et, [r['w'] for r in ser], mk + '-', color=col, lw=1.5, ms=5.5, label=f'{lbl} $w$')
        ax2.loglog(et, [r['d'] for r in ser], mk + '--', color=col, mfc='white', lw=1.4, ms=5.5, label=f'{lbl} $d$')
    if sep32_eta:
        ax2.axhline(sep32_eta[0]['dmin'], color='gray', ls=':', lw=1.0, label=rf'$\Delta x_{{\min}}(32^3)={sep32_eta[0]["dmin"]:.3f}$')
    ax2.set_xlabel(r'Uniform resistivity $\eta$')
    ax2.set_ylabel('Centered CC width / thickness')
    ax2.set_title(r'(b) All geometries: CC $(w, d)$ at $32^3$')
    ax2.legend(fontsize=7.2, ncol=2, loc='lower right')

    # Panel (c): 32 -> 48 -> 64 convergence at eta=nu=0.005
    if conv_e005:
        nxs = [r['nx'] for r in conv_e005]
        ax3.plot(nxs, [r['Jmax'] for r in conv_e005], 'o-', lw=1.7, ms=6.5, label=r'$J_{\max}$')
        ax3.plot(nxs, [150.0 * r['Phi_max'] for r in conv_e005], 's-', lw=1.7, ms=6.5, label=r'$150\,\Phi_{\max}$')
        ax3.plot(nxs, [150.0 * r['Phi_sep'] for r in conv_e005], 's--', mfc='white', lw=1.4, ms=6, label=r'$150\,\Phi_{\mathrm{sep}}$')
        ax3.plot(nxs, [5.0 * r['d'] for r in conv_e005], '^-', lw=1.7, ms=6.5, label=r'$5\,d$')
        ax3.plot(nxs, [5.0 * r['w'] for r in conv_e005], 'v:', lw=1.5, ms=6, label=r'$5\,w$')
        ax3.set_xticks(nxs)
    ax3.set_xlabel(r'Grid $N$ ($N^3$ stretched)')
    ax3.set_ylabel('Diagnostic value (scaled)')
    ax3.set_title(r'(c) Separator convergence ($\eta=0.005$)')
    ax3.legend(fontsize=7.8, loc='best')
    fig.tight_layout()
    fig.savefig(os.path.join(SUB, 'fig2_dimensions_and_conv.png'), dpi=160)
    plt.close(fig)

    # Fig 3: Separator beta, u0, alpha, and duration t evolution
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.2))
    axb, axu, axa, axt = axes.flat

    if sep32_beta_all:
        axb.loglog([r['beta'] for r in sep32_beta_all], [r['Jmax_sep'] for r in sep32_beta_all], 'o-', lw=1.7, label=r'$J_{\max,\mathrm{sep}}$')
        axb.loglog([r['beta'] for r in sep32_beta_all], [150.0 * r['Phi_max'] for r in sep32_beta_all], 's--', lw=1.6, label=r'$150\,\Phi_{\max}$')
        axb.loglog([r['beta'] for r in sep32_beta_all], [150.0 * r['Phi_sep'] for r in sep32_beta_all], 's:', mfc='white', lw=1.4, label=r'$150\,\Phi_{\mathrm{sep}}$')
        axb.loglog([r['beta'] for r in sep32_beta_core], [3.0 * r['d'] for r in sep32_beta_core], '^-', lw=1.6, label=r'$3\,d$ ($\beta\leq 0.5$)')
        axb.axvline(1.0, color='gray', ls=':', lw=1.0, label=r'$\beta = 1$')
        axb.set_xlabel(r'Plasma $\beta$')
        axb.set_ylabel('Diagnostic (scaled)')
        axb.set_title(r'(a) $\beta$-dependence ($\eta=0.005$, $32^3$)')
        axb.legend(fontsize=8)

    if sep32_u0:
        axu.loglog([r['u0'] for r in sep32_u0], [r['Jmax'] for r in sep32_u0], 'o-', lw=1.7, label=r'$J_{\max}$')
        axu.loglog([r['u0'] for r in sep32_u0], [150.0 * r['Phi_max'] for r in sep32_u0], 's--', lw=1.6, label=r'$150\,\Phi_{\max}$')
        axu.loglog([r['u0'] for r in sep32_u0], [150.0 * r['Phi_sep'] for r in sep32_u0], 's:', mfc='white', lw=1.4, label=r'$150\,\Phi_{\mathrm{sep}}$')
        axu.loglog([r['u0'] for r in sep32_u0], [3.0 * r['d'] for r in sep32_u0], '^-', lw=1.6, label=r'$3\,d$')
        ur = np.array([0.025, 0.10])
        axu.loglog(ur, 19.5 * ur, 'k:', lw=1.1, label=r'$\propto u_0$')
        axu.set_xlabel(r'Driving speed $u_0$')
        axu.set_ylabel('Diagnostic (scaled)')
        axu.set_title(r'(b) $u_0$-dependence ($\eta=0.005$, $32^3$)')
        axu.legend(fontsize=8)

    if sep32_alpha_all:
        axa.plot([r['alpha'] for r in sep32_alpha_all], [r['Jmax_sep'] for r in sep32_alpha_all], 'o-', lw=1.7, label=r'$J_{\max,\mathrm{sep}}$')
        axa.plot([r['alpha'] for r in sep32_alpha_all], [150.0 * r['Phi_max'] for r in sep32_alpha_all], 's--', lw=1.6, label=r'$150\,\Phi_{\max}$')
        axa.plot([r['alpha'] for r in sep32_alpha_all], [150.0 * r['Phi_sep'] for r in sep32_alpha_all], 's:', mfc='white', lw=1.4, label=r'$150\,\Phi_{\mathrm{sep}}$')
        axa.plot([r['alpha'] for r in sep32_alpha_proper], [3.0 * r['d'] for r in sep32_alpha_proper], '^-', lw=1.6, label=r'$3\,d$ ($\alpha\geq 0.25$)')
        axa.set_xlabel(r'Null/separator asymmetry $\alpha$')
        axa.set_ylabel('Diagnostic (scaled)')
        axa.set_title(r'(c) Asymmetry $\alpha$ ($\eta=0.005$, $32^3$)')
        axa.legend(fontsize=8)

    if lt is not None:
        dlt, _ = lt
        m = dlt['t'] >= 0.99
        axt.plot(dlt['t'][m], dlt['Jmax'][m], 'o-', ms=4.5, lw=1.7, label=r'$J_{\max}(t)$')
        axt.plot(dlt['t'][m], 150.0 * dlt['Phi_max'][m], 's--', ms=4.5, lw=1.6, label=r'$150\,\Phi_{\max}(t)$')
        axt.plot(dlt['t'][m], 150.0 * dlt['Phi_sep'][m], 's:', mfc='white', ms=4.5, lw=1.4, label=r'$150\,\Phi_{\mathrm{sep}}(t)$')
        axt.plot(dlt['t'][m], 3.0 * dlt['d'][m], '^-', ms=4.5, lw=1.6, label=r'$3\,d(t)$')
        axt.plot(dlt['t'][m], 3.0 * dlt['w'][m], 'v:', ms=4.5, lw=1.4, label=r'$3\,w(t)$')
        axt.axvline(2.5, color='gray', ls='--', lw=1.0, alpha=0.7, label=r'$t = 2.5$ snapshot')
        axt.set_xlabel(r'Driving duration $t$')
        axt.set_ylabel('Diagnostic (scaled)')
        axt.set_title(r'(d) Duration evolution ($\eta=0.005$, $t\leq 4$)')
        axt.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(os.path.join(SUB, 'fig3_params_and_duration.png'), dpi=160)
    plt.close(fig)
    print("\nWrote master_summary.csv, scaling_fits.json, and fig1..fig3.png!")


if __name__ == '__main__':
    main()
