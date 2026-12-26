#!/usr/bin/env python3
"""Analyze PC-004826 driven 3D reconnection runs: power-law fits, convergence, and figures."""
import glob, json, os, re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SUB = os.path.dirname(HERE)
DATA = os.path.join(SUB, 'data')
RUNS = os.path.join(DATA, 'runs')
if not os.path.isdir(RUNS) or len(glob.glob(os.path.join(RUNS, '*.csv'))) == 0:
    RUNS = '.tmp/pc004826/runs'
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

def fit_power(x, y, name=''):
    x = np.asarray(x, float); y = np.asarray(y, float)
    m = (x > 0) & (y > 0) & np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    if len(x) < 2:
        return None
    lx, ly = np.log(x), np.log(y)
    slope, intercept = np.polyfit(lx, ly, 1)
    yhat = slope * lx + intercept
    r2 = 1.0 - np.sum((ly - yhat)**2) / max(np.sum((ly - ly.mean())**2), 1e-30)
    # Leave-one-out range of slope (honest finite-N uncertainty!)
    loo = []
    if len(x) >= 3:
        for i in range(len(x)):
            idx = np.arange(len(x)) != i
            s_i, _ = np.polyfit(lx[idx], ly[idx], 1)
            loo.append(float(s_i))
    return dict(n=int(len(x)), exp=float(slope), coef=float(np.exp(intercept)), R2=float(r2),
                loo_min=float(min(loo)) if loo else float(slope),
                loo_max=float(max(loo)) if loo else float(slope))

RUN_META_OVERRIDES = {
    # Exact CLI arguments recorded in .tmp/pc004826/scan.log and batch3.log (u0, alpha, bg omitted from .meta)
    'sep32_e0.02':    dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep32_e0.01':    dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep32_e0.005':   dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep32_e0.0025':  dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep32_e0.00125': dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep32_b0.05':    dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep32_b0.5':     dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep32_b2.0':     dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep32_u0.025':   dict(u0=0.025, alpha=0.5, z0=0.7),
    'sep32_u0.10':    dict(u0=0.10, alpha=0.5, z0=0.7),
    'sep32_a0.0':     dict(u0=0.05, alpha=0.0, z0=0.7),
    'sep32_a1.0':     dict(u0=0.05, alpha=1.0, z0=0.7),
    'sep32_prm4':     dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep32_long_t4':  dict(u0=0.05, alpha=0.5, z0=0.7),
    'null32_e0.02':   dict(u0=0.05, alpha=np.nan, z0=np.nan),
    'null32_e0.01':   dict(u0=0.05, alpha=np.nan, z0=np.nan),
    'null32_e0.005':  dict(u0=0.05, alpha=np.nan, z0=np.nan),
    'null32_e0.0025': dict(u0=0.05, alpha=np.nan, z0=np.nan),
    'qsl32_e0.02':    dict(u0=0.05, alpha=np.nan, bg=1.0),
    'qsl32_e0.01':    dict(u0=0.05, alpha=np.nan, bg=1.0),
    'qsl32_e0.005':   dict(u0=0.05, alpha=np.nan, bg=1.0),
    'qsl32_e0.0025':  dict(u0=0.05, alpha=np.nan, bg=1.0),
    'sep48_e0.02':    dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep48_e0.01':    dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep48_e0.005':   dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep48_e0.0025':  dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep48_e0.00125': dict(u0=0.05, alpha=0.5, z0=0.7),
    'sep64_e0.005':   dict(u0=0.05, alpha=0.5, z0=0.7),
}

def snap_row(tag, target_t=2.5):
    res = load_run(tag)
    if res is None:
        return None
    d, meta = res
    ov = RUN_META_OVERRIDES.get(tag, {})
    idx = int(np.argmin(np.abs(d['t'] - target_t)))
    eta = float(meta.get('eta', np.nan))
    nu = float(meta.get('nu', np.nan))
    nx = int(meta.get('nx', 0))
    dmin = float(meta.get('dmin', np.nan))
    L = float(d['L'][idx])
    Ho = float(d['H_ohm'][idx]); Hv = float(d['H_visc'][idx])
    return dict(
        tag=tag, nx=nx, geom=str(meta.get('geom','')), eta=eta, nu=nu,
        beta=float(meta.get('beta', np.nan)),
        u0=float(meta.get('u0', ov.get('u0', np.nan))),
        alpha=float(meta.get('alpha', ov.get('alpha', np.nan))),
        dmin=dmin, t=float(d['t'][idx]), Jmax=float(d['Jmax'][idx]),
        Phi_max=float(d['Phi_max'][idx]), Phi_sep=float(d['Phi_sep'][idx]),
        L=L, w=float(d['w'][idx]), d=float(d['d'][idx]),
        L_fwhm=float(d['L_fwhm'][idx]), w_fwhm=float(d['w_fwhm'][idx]), d_fwhm=float(d['d_fwhm'][idx]),
        n_peaks_z0=int(d['n_peaks_z0'][idx]),
        S_L=float(L / eta) if eta > 0 else np.nan,
        d_over_dmin=float(d['d'][idx] / dmin) if dmin > 0 else np.nan,
        H_ohm=Ho, H_visc=Hv, f_visc=float(Hv / (Ho + Hv)) if (Ho + Hv) > 0 else np.nan,
        dEtot_rel=float(d['dEtot_rel'][idx]), divB_max=float(d['divB_max'][idx]),
    )

def main():
    all_tags = sorted(os.path.basename(p)[:-4] for p in glob.glob(os.path.join(RUNS, '*.csv')))
    rows = []
    for t in all_tags:
        r = snap_row(t, 2.5)
        if r is not None:
            rows.append(r)

    cols = ['tag','nx','geom','eta','nu','beta','u0','alpha','dmin','t','Jmax','Phi_max','Phi_sep',
            'L','w','d','L_fwhm','w_fwhm','d_fwhm','n_peaks_z0','S_L','d_over_dmin','H_ohm','H_visc','f_visc','dEtot_rel','divB_max']
    with open(os.path.join(DATA, 'master_summary.csv'), 'w') as f:
        f.write(','.join(cols) + '\n')
        for r in rows:
            f.write(','.join(str(r[c]) for c in cols) + '\n')

    by_tag = {r['tag']: r for r in rows}
    def collect(tags):
        return [by_tag[t] for t in tags if t in by_tag]

    # Collect series
    sep32_eta = collect(['sep32_e0.02','sep32_e0.01','sep32_e0.005','sep32_e0.0025','sep32_e0.00125'])
    sep48_eta = collect(['sep48_e0.02','sep48_e0.01','sep48_e0.005','sep48_e0.0025','sep48_e0.00125'])
    null32_eta = collect(['null32_e0.02','null32_e0.01','null32_e0.005','null32_e0.0025'])
    qsl32_eta = collect(['qsl32_e0.02','qsl32_e0.01','qsl32_e0.005','qsl32_e0.0025'])
    sep32_beta = collect(['sep32_b0.05','sep32_e0.005','sep32_b0.5','sep32_b2.0'])
    sep32_u0 = collect(['sep32_u0.025','sep32_e0.005','sep32_u0.10'])
    sep32_alpha = collect(['sep32_a0.0','sep32_e0.005','sep32_a1.0'])
    conv_e005 = collect(['sep32_e0.005','sep48_e0.005','sep64_e0.005'])

    fits = {}
    def add_series_fits(label, ser, xkey='eta', keys=('Jmax','Phi_max','Phi_sep','L','w','d','L_fwhm','w_fwhm','d_fwhm')):
        if len(ser) < 2:
            return
        xs = [r[xkey] for r in ser]
        fits[label] = {k: fit_power(xs, [r[k] for r in ser]) for k in keys}

    add_series_fits('sep32_eta_all', sep32_eta)
    add_series_fits('sep32_eta_res', [r for r in sep32_eta if r['eta'] >= 0.0025])
    add_series_fits('sep32_eta_intL', [r for r in sep32_eta if r['eta'] <= 0.01])
    add_series_fits('sep48_eta_all', sep48_eta)
    add_series_fits('sep48_eta_res', [r for r in sep48_eta if r['eta'] >= 0.0025])
    add_series_fits('sep48_eta_intL', [r for r in sep48_eta if r['eta'] <= 0.01])
    add_series_fits('null32_eta', null32_eta)
    add_series_fits('qsl32_eta', qsl32_eta)
    add_series_fits('sep32_beta', sep32_beta, xkey='beta')
    add_series_fits('sep32_u0', sep32_u0, xkey='u0')

    with open(os.path.join(DATA, 'scaling_fits.json'), 'w') as f:
        json.dump(fits, f, indent=2)

    print("=== MASTER SUMMARY (t=2.5) ===")
    for r in rows:
        print(f"{r['tag']:16s} nx={r['nx']:2d} e={r['eta']:.5f} b={r['beta']:.2f} u={r['u0']:.3f} a={r['alpha']:.1f} | "
              f"J={r['Jmax']:.3f} Phi={r['Phi_max']:.3e} (sep={r['Phi_sep']:.3e}) "
              f"L/w/d=({r['L']:.3f},{r['w']:.3f},{r['d']:.3f}) fwhm=({r['L_fwhm']:.3f},{r['w_fwhm']:.3f},{r['d_fwhm']:.3f}) "
              f"pk={r['n_peaks_z0']} d/dx={r['d_over_dmin']:.2f} fv={r['f_visc']:.3f} dEr={r['dEtot_rel']:.1e}")
    print("\n=== CONVERGENCE AT eta=nu=0.005, beta=0.1, u0=0.05, alpha=0.5 (t=2.5) ===")
    for i in range(1, len(conv_e005)):
        a, b = conv_e005[i-1], conv_e005[i]
        print(f"  {a['nx']}^3 -> {b['nx']}^3: "
              f"J {a['Jmax']:.4f}->{b['Jmax']:.4f} ({100*(b['Jmax']/a['Jmax']-1):+.2f}%), "
              f"Phi {a['Phi_max']:.5e}->{b['Phi_max']:.5e} ({100*(b['Phi_max']/a['Phi_max']-1):+.2f}%), "
              f"L {a['L']:.4f}->{b['L']:.4f}, w {a['w']:.4f}->{b['w']:.4f} ({100*(b['w']/a['w']-1):+.2f}%), "
              f"d {a['d']:.4f}->{b['d']:.4f} ({100*(b['d']/a['d']-1):+.2f}%), "
              f"d_fwhm {a['d_fwhm']:.4f}->{b['d_fwhm']:.4f}")
    print("\n=== KEY FITS ===")
    for lbl in ['sep48_eta_all','sep48_eta_res','sep48_eta_intL','sep32_eta_all','sep32_eta_res','null32_eta','qsl32_eta','sep32_beta','sep32_u0']:
        if lbl not in fits: continue
        print(f"[{lbl}]")
        for k in ['Jmax','Phi_max','Phi_sep','L','w','d','L_fwhm','w_fwhm','d_fwhm']:
            fv = fits[lbl].get(k)
            if fv: print(f"  {k:8s}: n={fv['n']} exp={fv['exp']:+.3f} [{fv['loo_min']:+.3f},{fv['loo_max']:+.3f}] R2={fv['R2']:.4f}")

    # Plots
    plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.3})

    # Fig 1: Jmax(eta) and Phi_max(eta) across sep (48, 32), null (32), qsl (32)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    for lbl, ser, st, col in [
        ('Separator ($48^3$)', sep48_eta, 'o-', '#1f77b4'),
        ('Separator ($32^3$)', sep32_eta, 's--', '#6baed6'),
        ('Null shear ($32^3$)', null32_eta, '^-.', '#d62728'),
        ('QSL $b_g=1$ ($32^3$)', qsl32_eta, 'D:', '#2ca02c'),
    ]:
        if not ser: continue
        ax1.loglog([r['eta'] for r in ser], [r['Jmax'] for r in ser], st, color=col, lw=1.7, ms=6, label=lbl)
        ax2.loglog([r['eta'] for r in ser], [r['Phi_max'] for r in ser], st, color=col, lw=1.7, ms=6, label=lbl)
    er = np.array([1.5e-3, 2.0e-2])
    ax1.loglog(er, 0.11*er**(-0.5), 'k--', lw=1.1, label=r'$\eta^{-0.50}$ (Sweet-Parker)')
    ax1.loglog(er, 0.017*er**(-0.86), 'k:', lw=1.1, label=r'$\eta^{-0.86}$ (Effenberger+16 null)')
    ax2.loglog(er, 0.025*er**(0.5), 'k--', lw=1.1, label=r'$\eta^{+0.50}$ (Sweet-Parker)')
    ax1.set_xlabel(r'Uniform resistivity $\eta$ ($Pr_m=1$)'); ax1.set_ylabel(r'$J_{\max}$ ($t=2.5$)')
    ax1.set_title('(a) Peak current density vs resistivity')
    ax1.legend(fontsize=7.8, loc='lower left')
    ax2.set_xlabel(r'Uniform resistivity $\eta$ ($Pr_m=1$)'); ax2.set_ylabel(r'$\Phi_{\max} = \max|\int E_\parallel\,dl|$')
    ax2.set_title('(b) Reconnection voltage vs resistivity')
    ax2.legend(fontsize=7.8, loc='lower right')
    fig.tight_layout(); fig.savefig(os.path.join(SUB, 'fig1_eta_scaling_geoms.png'), dpi=160); plt.close(fig)

    # Fig 2: Dimensions (L, w, d) vs eta + 32->48->64 convergence
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    if sep48_eta:
        et = [r['eta'] for r in sep48_eta]
        ax1.loglog(et, [r['L'] for r in sep48_eta], 'o-', color='#1f77b4', label=r'$L_z$ ($|J|\geq 0.5 J_{\max}$, $48^3$)')
        ax1.loglog(et, [r['w'] for r in sep48_eta], 's-', color='#ff7f0e', label=r'$w$ (principal, $48^3$)')
        ax1.loglog(et, [r['d'] for r in sep48_eta], '^-', color='#d62728', label=r'$d$ (principal, $48^3$)')
        et_f = [r['eta'] for r in sep48_eta if r['d_fwhm'] > 0]
        df_f = [r['d_fwhm'] for r in sep48_eta if r['d_fwhm'] > 0]
        ax1.loglog(et_f, df_f, '^:', color='#9467bd', label=r'$d_{\mathrm{FWHM}}$ (interior slice, $48^3$)')
        ax1.axhline(sep48_eta[0]['dmin'], color='gray', ls=':', lw=1.0, label=rf'$\Delta x_{{\min}}(48^3)={sep48_eta[0]["dmin"]:.3f}$')
    ax1.set_xlabel(r'Uniform resistivity $\eta$'); ax1.set_ylabel('Layer dimension')
    ax1.set_title(r'(a) Driven separator dimensions vs $\eta$')
    ax1.legend(fontsize=7.8, loc='lower right')
    if conv_e005:
        nxs = [r['nx'] for r in conv_e005]
        ax2.plot(nxs, [r['Jmax'] for r in conv_e005], 'o-', lw=1.8, ms=7, label=r'$J_{\max}$')
        ax2.plot(nxs, [1000*r['Phi_max'] for r in conv_e005], 's-', lw=1.8, ms=7, label=r'$10^3\,\Phi_{\max}$')
        ax2.plot(nxs, [10*r['d'] for r in conv_e005], '^-', lw=1.8, ms=7, label=r'$10\,d$')
        ax2.set_xticks(nxs)
    ax2.set_xlabel('Grid $N$ ($N^3$ stretched)'); ax2.set_ylabel('Diagnostic value (scaled)')
    ax2.set_title(r'(b) Grid convergence at $\eta=\nu=0.005, \beta=0.1$')
    ax2.legend(fontsize=8.5, loc='best')
    fig.tight_layout(); fig.savefig(os.path.join(SUB, 'fig2_dimensions_and_conv.png'), dpi=160); plt.close(fig)

    # Fig 3: beta, u0, alpha, and duration t evolution
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
    if sep32_beta:
        axes[0].loglog([r['beta'] for r in sep32_beta], [r['Jmax'] for r in sep32_beta], 'o-', label=r'$J_{\max}$')
        axes[0].loglog([r['beta'] for r in sep32_beta], [1000*r['Phi_max'] for r in sep32_beta], 's--', label=r'$10^3\Phi_{\max}$')
        axes[0].loglog([r['beta'] for r in sep32_beta], [5*r['d'] for r in sep32_beta], '^:', label=r'$5\,d$')
        axes[0].set_xlabel(r'Plasma $\beta$'); axes[0].set_title(r'(a) $\beta$-dependence ($\eta=0.005$)')
        axes[0].legend(fontsize=8)
    if sep32_u0:
        axes[1].loglog([r['u0'] for r in sep32_u0], [r['Jmax'] for r in sep32_u0], 'o-', label=r'$J_{\max}$')
        axes[1].loglog([r['u0'] for r in sep32_u0], [1000*r['Phi_max'] for r in sep32_u0], 's--', label=r'$10^3\Phi_{\max}$')
        ur = np.array([0.025, 0.10]); axes[1].loglog(ur, 30*ur, 'k:', lw=1.0, label=r'$\propto u_0$')
        axes[1].set_xlabel(r'Driving speed $u_0$'); axes[1].set_title(r'(b) $u_0$-dependence ($\eta=0.005$)')
        axes[1].legend(fontsize=8)
    lt = load_run('sep32_long_t4')
    if lt is not None:
        d, _ = lt
        m = d['t'] > 0.1
        axes[2].plot(d['t'][m], d['Jmax'][m], 'o-', ms=4, label=r'$J_{\max}(t)$')
        axes[2].plot(d['t'][m], 1000*d['Phi_max'][m], 's--', ms=4, label=r'$10^3\Phi_{\max}(t)$')
        axes[2].plot(d['t'][m], 5*d['d'][m], '^:', ms=4, label=r'$5\,d(t)$')
        axes[2].set_xlabel('Driving duration $t$'); axes[2].set_title(r'(c) Duration ($\eta=0.005$, $t\leq 4$)')
        axes[2].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(SUB, 'fig3_params_and_duration.png'), dpi=160); plt.close(fig)
    print("\nWrote master_summary.csv, scaling_fits.json, and fig1..fig3.png!")

if __name__ == '__main__':
    main()
