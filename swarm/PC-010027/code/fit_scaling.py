"""
PC-010027 Scaling, Crossover Re_cr(St), Cross-Dataset Comparison & Figure Generator.

Reads:
  - data/dns_analysis_all6.json (or specified --dns-json)
  - data/ibc16_fig22b_digitized.csv & ibc16_fig22b_curves.csv
  - data/bec06_R185_digitized.csv

Computes:
  1. Scaling exponent delta in alpha_weak/St^2 = E_phi_hat(0)/|lam3_hat| ~ Re_lambda^delta
     across primary, excl_Re14, excl_Re14_N96at32, and isotropic-only subsets, including
     WLS chi2/dof and sqrt(chi2/dof)-inflated SEs, plus component decomposition into
     <phi_hat^2>, T_phi_hat, |lam3_hat|, <s^4_hat>, <w^4_hat>, <s^2 w^2_hat>.
  2. Crossover curve Re_cr(St) where relative excess
     (alpha_weak - alpha_Lyap)/alpha_Lyap crosses 0.20, 0.35, 0.45 (FP04 benchmark)
     and transitional exponent kappa in Re_cr(St) ~ St^{-kappa}.
  3. Cross-dataset comparison across Re_lambda = 13 -> 597 combining our DNS (2*C_KY,
     C_KY, alpha_weak), Bec06 (R_lam=185 Lyapunov 2*C_KY & C_KY), IBC16 (R_lam=88..597
     total-RDF c_1), and Codispoti25 (R_lam=418 d_2), explicitly quantifying the tracer
     Lyapunov mismatch between our DNS and Bec06 (showing why cross-dataset offsets
     cannot support a non-monotonicity claim) and documenting C_KY < c_1 < 2*C_KY.
  4. Summary figures saved in figs/.
"""

import argparse
import csv
import json
import os
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def wls_powerlaw(x, y, y_se=None, n_boot=2000, seed=7):
    """Fit y = C * x^delta via log-log OLS (or WLS if y_se given), with chi2/dof
    inflated SE and parametric bootstrap 95% CI."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    lx, ly = np.log(x), np.log(y)
    lr = stats.linregress(lx, ly)
    dof = max(len(x) - 2, 1)
    tcrit = stats.t.ppf(0.975, dof)

    if y_se is not None:
        y_se = np.asarray(y_se, dtype=float)
        sig_ly = np.maximum(y_se / y, 1e-6)
        w = 1.0 / (sig_ly ** 2)
        S = w.sum(); Sx = (w * lx).sum(); Sy = (w * ly).sum()
        Sxx = (w * lx * lx).sum(); Sxy = (w * lx * ly).sum()
        denom = S * Sxx - Sx * Sx
        slope = (S * Sxy - Sx * Sy) / denom
        intercept = (Sy - slope * Sx) / S
        slope_se_w = np.sqrt(S / denom)
        resid = ly - (intercept + slope * lx)
        chi2 = float(np.sum(w * resid * resid))
        chi2_red = chi2 / dof
        slope_se_infl = float(slope_se_w * np.sqrt(max(1.0, chi2_red)))

        rng = np.random.default_rng(seed)
        bs = []
        for _ in range(n_boot):
            yb = y + rng.normal(0.0, y_se)
            if np.all(yb > 0):
                lyb = np.log(yb)
                Syb = (w * lyb).sum(); Sxyb = (w * lx * lyb).sum()
                bs.append((S * Sxyb - Sx * Syb) / denom)
        bs = np.array(bs)
        return {
            'C': float(np.exp(intercept)),
            'delta': float(slope),
            'delta_se_wls': float(slope_se_w),
            'chi2': chi2,
            'dof': int(dof),
            'chi2_red': float(chi2_red),
            'delta_se_wls_inflated': slope_se_infl,
            'delta_ci95_boot': [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
            'delta_ols': float(lr.slope),
            'delta_ols_se': float(lr.stderr),
            'delta_ols_ci95': [float(lr.slope - tcrit * lr.stderr), float(lr.slope + tcrit * lr.stderr)],
            'r2_ols': float(lr.rvalue ** 2),
        }
    else:
        return {
            'C': float(np.exp(lr.intercept)),
            'delta': float(lr.slope),
            'delta_ols_se': float(lr.stderr),
            'delta_ols_ci95': [float(lr.slope - tcrit * lr.stderr), float(lr.slope + tcrit * lr.stderr)],
            'r2_ols': float(lr.rvalue ** 2),
        }


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_data = os.path.normpath(os.path.join(script_dir, '..', 'data'))
    default_figs = os.path.normpath(os.path.join(script_dir, '..', 'figs'))

    parser = argparse.ArgumentParser()
    parser.add_argument('--dns-json', default=os.path.join(default_data, 'dns_analysis_all6.json'))
    parser.add_argument('--data-dir', default=default_data)
    parser.add_argument('--out-json', default=os.path.join(default_data, 'scaling_summary_all6.json'))
    parser.add_argument('--fig-dir', default=default_figs)
    args = parser.parse_args()

    os.makedirs(args.fig_dir, exist_ok=True)
    dns = json.load(open(args.dns_json))

    # Separate primary sequence vs grid-convergence check run (Re32_N96_conv)
    primary_names = sorted(
        [k for k in dns.keys() if k != 'Re32_N96_conv'],
        key=lambda k: dns[k]['meta_summary']['Re_lambda']
    )
    clean_no_re14 = [k for k in primary_names if k != 'Re14_N64']
    high_res_no_re14 = [k if k != 'Re32_N64' else 'Re32_N96_conv' for k in clean_no_re14 if k != 'Re32_N96_conv']
    iso_n96 = [k for k in high_res_no_re14 if k != 'Re20_N64']
    iso_n64 = [k for k in clean_no_re14 if k != 'Re20_N64']

    def get_fluid_arr(names, fn):
        return np.array([fn(dns[k]) for k in names], dtype=float)

    scaling = {}
    subsets = [
        ('all_primary', primary_names),
        ('excl_Re14', clean_no_re14),
        ('excl_Re14_N96at32', high_res_no_re14),
    ]
    if len(iso_n96) >= 3:
        subsets.append(('iso_only_N96at32', iso_n96))
    if len(iso_n64) >= 3:
        subsets.append(('iso_only_N64at32', iso_n64))

    for tag, names in subsets:
        Re = get_fluid_arr(names, lambda r: r['meta_summary']['Re_lambda'])
        wc = get_fluid_arr(names, lambda r: r['fluid']['weak_coeff_E0_over_lam3'])
        wc_se = get_fluid_arr(names, lambda r: r['fluid']['weak_coeff_se'])
        E0 = get_fluid_arr(names, lambda r: r['fluid']['E_phi_hat_raw'])
        E0_se = get_fluid_arr(names, lambda r: r['fluid']['E_phi_hat_se'])
        phi2 = get_fluid_arr(names, lambda r: r['fluid']['phi2_hat_mean'])
        Tphi = get_fluid_arr(names, lambda r: r['fluid']['T_phi_hat'])
        l3 = get_fluid_arr(names, lambda r: r['fluid']['abs_lam3_hat'])
        s4 = get_fluid_arr(names, lambda r: r['fluid']['s4_hat_mean'])
        w4 = get_fluid_arr(names, lambda r: r['fluid']['w4_hat_mean'])
        s2w2 = get_fluid_arr(names, lambda r: r['fluid']['s2w2_hat_mean'])
        scaling[tag] = {
            'runs': names,
            'Re_lambda': Re.tolist(),
            'alpha_weak_over_St2': wls_powerlaw(Re, wc, wc_se),
            'E_phi_hat': wls_powerlaw(Re, E0, E0_se),
            'phi2_hat': wls_powerlaw(Re, phi2),
            'T_phi_hat': wls_powerlaw(Re, Tphi),
            'abs_lam3_hat': wls_powerlaw(Re, l3),
            's4_hat': wls_powerlaw(Re, s4),
            'w4_hat': wls_powerlaw(Re, w4),
            's2w2_hat': wls_powerlaw(Re, s2w2),
        }

    # Bridge fit from highest DNS Re_lambda to IBC16 R_lambda=597 CT2-implied E_phi_hat = 10.01
    top_run = primary_names[-1]
    Re_top = dns[top_run]['meta_summary']['Re_lambda']
    E_top = dns[top_run]['fluid']['E_phi_hat_raw']
    ct2_597_E = 29.784 * 6.0 * 0.056  # = 10.007
    bridge_exp = float(np.log(ct2_597_E / E_top) / np.log(597.0 / Re_top))
    scaling['bridge_E_phi_to_IBC16_R597'] = {
        'from_run': top_run, 'Re_from': Re_top, 'E_from': E_top,
        'Re_to': 597.0, 'E_to_from_CT2_Bnl0056': ct2_597_E,
        'effective_exponent': bridge_exp,
    }

    # Crossover Re_cr(St) where (alpha_weak - alpha_6D) / alpha_6D crosses 0.20, 0.35, 0.45
    st_keys = ['St=0.05', 'St=0.1', 'St=0.15', 'St=0.2', 'St=0.3']
    crossover = {}
    for thresh in [0.20, 0.35, 0.45]:
        pts = []
        for sk in st_keys:
            Re_l, dev_l, st_act_l = [], [], []
            for rn in high_res_no_re14:
                sv = dns[rn]['inertial'][sk]
                Re_l.append(dns[rn]['meta_summary']['Re_lambda'])
                dev_l.append(sv['rel_dev_weak_vs_lyap'])
                st_act_l.append(sv['St_actual'])
            Re_l = np.array(Re_l); dev_l = np.array(dev_l)
            re_cr = None
            mode = None
            for i in range(len(Re_l) - 1):
                if dev_l[i] < thresh <= dev_l[i + 1]:
                    frac = (thresh - dev_l[i]) / (dev_l[i + 1] - dev_l[i])
                    re_cr = float(np.exp(np.log(Re_l[i]) + frac * np.log(Re_l[i + 1] / Re_l[i])))
                    mode = 'interpolated'
                    break
            if re_cr is None and dev_l[0] >= thresh:
                re_cr = float(Re_l[0]); mode = 'upper_bound'
            elif re_cr is None and dev_l[-1] < thresh:
                re_cr = float(Re_l[-1]); mode = 'lower_bound'
            pts.append({
                'St_nom': float(sk.split('=')[1]),
                'St_act_mean': float(np.mean(st_act_l)),
                'Re_cr': re_cr,
                'mode': mode,
                'dev_curve': list(zip([round(r, 2) for r in Re_l.tolist()], [round(d, 4) for d in dev_l.tolist()])),
            })
        interp_pts = [p for p in pts if p['mode'] == 'interpolated']
        fit_kap = None
        if len(interp_pts) >= 2:
            xs = [p['St_act_mean'] for p in interp_pts]
            ys = [p['Re_cr'] for p in interp_pts]
            fit_kap = wls_powerlaw(xs, ys)
            fit_kap['kappa'] = -fit_kap['delta']
        crossover[f'thresh_{thresh:.2f}'] = {'points': pts, 'powerlaw_fit': fit_kap}

    # Global excess scaling fit: rel_dev = A * St^p * Re_lambda^q
    rows_X, rows_y = [], []
    for rn in high_res_no_re14:
        rl = dns[rn]['meta_summary']['Re_lambda']
        for sk in ['St=0.1', 'St=0.15', 'St=0.2', 'St=0.3']:
            sv = dns[rn]['inertial'][sk]
            if sv['rel_dev_weak_vs_lyap'] is not None and sv['rel_dev_weak_vs_lyap'] > 0.01:
                rows_X.append([1.0, np.log(sv['St_actual']), np.log(rl)])
                rows_y.append(np.log(sv['rel_dev_weak_vs_lyap']))
    X = np.array(rows_X); y = np.array(rows_y)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ beta
    r2_dev = float(1.0 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2))
    kappa_global = float(beta[1] / beta[2]) if beta[2] != 0 else np.nan
    dev_scaling = {
        'model': 'rel_dev = A * St^p * Re_lambda^q (for Re >= 15, St >= 0.10, dev > 0.01)',
        'A': float(np.exp(beta[0])),
        'p_St': float(beta[1]),
        'q_Re': float(beta[2]),
        'r2_log': r2_dev,
        'implied_kappa_p_over_q': kappa_global,
        'n_points': len(y),
    }

    # --- Load external digitized datasets ---
    bec_rows = list(csv.DictReader(open(os.path.join(args.data_dir, 'bec06_R185_digitized.csv'))))
    bst = np.array([float(r['St']) for r in bec_rows])
    ba2 = np.array([float(r['alpha_Sals_2CKY']) for r in bec_rows])
    bcky = np.array([float(r['C_KY']) for r in bec_rows])
    bec_tracer = [float(bec_rows[0]['lam1_hat']), float(bec_rows[0]['lam2_hat']), float(bec_rows[0]['lam3_hat'])]

    ibc_rows = list(csv.DictReader(open(os.path.join(args.data_dir, 'ibc16_fig22b_digitized.csv'))))
    ibc_by_st = {}
    for r in ibc_rows:
        st_v = round(float(r['St']), 3)
        ibc_by_st.setdefault(st_v, []).append((int(r['R_lambda']), float(r['c1'])))
    for st_v in ibc_by_st:
        ibc_by_st[st_v].sort()

    # --- Cross-dataset comparison (explicitly NOT like-for-like; no non-monotonicity claim) ---
    top_lam = dns[top_run]['fluid']['lam_hat']
    tracer_mismatch = {
        'dns_top_run': top_run,
        'dns_top_Re_lambda': Re_top,
        'dns_tracer_lam_hat': top_lam,
        'bec06_R185_tracer_lam_hat': bec_tracer,
        'rel_diff_lam1_pct': float(100.0 * (bec_tracer[0] - top_lam[0]) / top_lam[0]),
        'rel_diff_abs_lam3_pct': float(100.0 * (abs(bec_tracer[2]) - abs(top_lam[2])) / abs(top_lam[2])),
        'note': 'Tracer Lyapunov exponents already differ by ~13-18% due to different forcing/numerical setup; cross-dataset offsets vs Bec06 cannot be used to claim non-monotonicity in Re_lambda.',
    }

    cross_comp = {'tracer_mismatch_vs_bec06': tracer_mismatch, 'by_St': {}}
    for sk, st_n in [('St=0.05', 0.05), ('St=0.1', 0.10), ('St=0.2', 0.20), ('St=0.3', 0.30)]:
        vals = [(dns[rn]['meta_summary']['Re_lambda'], dns[rn]['inertial'][sk]['alpha_full'],
                 dns[rn]['inertial'][sk]['alpha_se_combined'], dns[rn]['inertial'][sk]['ky_codim_full'])
                for rn in primary_names]
        near_idx = int(np.argmin(np.abs(bst - st_n)))
        top_entry = dns[top_run]['inertial'][sk]
        ibc_list = ibc_by_st.get(st_n, [])
        cross_comp['by_St'][sk] = {
            'dns_curve_Re_alpha_se_CKY': [(round(r, 2), round(a, 4), round(se, 4), round(cky, 4)) for r, a, se, cky in vals],
            'top_dns_CKY_and_2CKY': [round(top_entry['ky_codim_full'], 4), round(top_entry['alpha_full'], 4)],
            'bec06_R185_nearest': {'St': float(bst[near_idx]), 'alpha_2CKY': float(ba2[near_idx]), 'C_KY': float(bcky[near_idx])},
            'ibc16_c1': ibc_list,
        }

    summary = {
        'primary_runs': primary_names,
        'scaling_fits': scaling,
        'crossover_Re_cr': crossover,
        'global_deviation_scaling': dev_scaling,
        'cross_dataset_comparison': cross_comp,
    }
    with open(args.out_json, 'w') as f:
        json.dump(summary, f, indent=2)

    # --- Print key summary ---
    print('=== SCALING EXPONENTS (excl_Re14_N96at32) ===')
    sc = scaling['excl_Re14_N96at32']
    print('Runs:', sc['runs'], 'Re:', [round(v, 2) for v in sc['Re_lambda']])
    for key in ['alpha_weak_over_St2', 'E_phi_hat', 'phi2_hat', 'T_phi_hat', 'abs_lam3_hat', 's4_hat', 'w4_hat', 's2w2_hat']:
        d = sc[key]
        wci = (f' WLS={d["delta"]:+.4f} (rawSE={d["delta_se_wls"]:.3f}, chi2/dof={d["chi2_red"]:.2f}, '
               f'inflSE={d["delta_se_wls_inflated"]:.3f}, boot95 {np.round(d["delta_ci95_boot"],3)})'
               if 'delta_ci95_boot' in d else '')
        d_ols = d.get('delta_ols', d['delta'])
        print(f'  {key:22s}: OLS={d_ols:+.4f} (95%CI {np.round(d["delta_ols_ci95"],3)}, R2={d["r2_ols"]:.3f}){wci}')
    print('Isotropic-only alpha_weak/St^2:')
    for tag in ['iso_only_N96at32', 'iso_only_N64at32']:
        if tag in scaling:
            d = scaling[tag]['alpha_weak_over_St2']
            print(f'  {tag}: WLS={d["delta"]:+.4f} (rawSE={d["delta_se_wls"]:.3f}, chi2/dof={d["chi2_red"]:.2f}, '
                  f'inflSE={d["delta_se_wls_inflated"]:.3f}), OLS={d["delta_ols"]:+.4f}+/-{d["delta_ols_se"]:.3f}')
    print('Bridge E_phi -> IBC16 R_lam=597:', scaling['bridge_E_phi_to_IBC16_R597'])
    print('\n=== TRACER MISMATCH VS BEC06 ===')
    print(tracer_mismatch)
    print('\n=== GLOBAL DEVIATION FIT ===')
    print(dev_scaling)
    print('\n=== CROSSOVER Re_cr(St) ===')
    for th, cv in crossover.items():
        print(th, [(p['St_nom'], p['mode'], round(p['Re_cr'], 1)) for p in cv['points']],
              'fit:', cv['powerlaw_fit'] and round(cv['powerlaw_fit']['kappa'], 3))

    # --- Generate 3 clean publication-grade figures ---
    plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.25})

    # Fig 1: alpha_Lyap vs alpha_weak across Re_lambda
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    Re_p = np.array([dns[rn]['meta_summary']['Re_lambda'] for rn in primary_names])
    for sk, col, mk in [('St=0.05', '#1f77b4', 'o'), ('St=0.1', '#d62728', 's'), ('St=0.2', '#2ca02c', '^'), ('St=0.3', '#9467bd', 'D')]:
        a6 = np.array([dns[rn]['inertial'][sk]['alpha_full'] for rn in primary_names])
        se = np.array([dns[rn]['inertial'][sk]['alpha_se_combined'] for rn in primary_names])
        aw = np.array([dns[rn]['inertial'][sk]['alpha_weak_fluid'] for rn in primary_names])
        axes[0].errorbar(Re_p, a6, yerr=se, fmt=mk + '-', color=col, ms=5, capsize=3, label=f'{sk} ($\\alpha_{{\\mathrm{{Lyap}}}}$)')
        axes[0].plot(Re_p, aw, mk + '--', color=col, alpha=0.65, ms=4, label=f'{sk} ($\\alpha_{{\\mathrm{{weak}}}}$)')
    if 'Re32_N96_conv' in dns:
        r32 = dns['Re32_N96_conv']
        for sk, col, mk in [('St=0.1', '#d62728', 's'), ('St=0.2', '#2ca02c', '^'), ('St=0.3', '#9467bd', 'D')]:
            axes[0].plot(r32['meta_summary']['Re_lambda'], r32['inertial'][sk]['alpha_full'], mk, mfc='none', mec=col, ms=7, mew=1.3)
    axes[0].set_xscale('log'); axes[0].set_yscale('log')
    axes[0].set_ylim(2e-3, 12.0)
    axes[0].set_xlabel(r'$Re_\lambda$'); axes[0].set_ylabel(r'Clustering exponent $\alpha$')
    axes[0].set_title(r'(a) $\alpha_{\mathrm{Lyap}}$ vs corrected Eq. (S32/SUr) $\alpha_{\mathrm{weak}}$')
    axes[0].legend(fontsize=6.8, ncol=2, loc='lower right', framealpha=0.92)

    for sk, col, mk in [('St=0.05', '#1f77b4', 'o'), ('St=0.1', '#d62728', 's'), ('St=0.15', '#ff7f0e', 'v'), ('St=0.2', '#2ca02c', '^'), ('St=0.3', '#9467bd', 'D')]:
        dv = np.array([dns[rn]['inertial'][sk]['rel_dev_weak_vs_lyap'] for rn in primary_names])
        axes[1].plot(Re_p, dv * 100, mk + '-', color=col, ms=5, label=sk)
    axes[1].axhline(45.0, color='k', ls=':', lw=1.0, label='45% (FP04 at $Re_\\lambda=47, St\\sim 0.1$)')
    axes[1].axhline(0.0, color='gray', lw=0.8)
    axes[1].set_xscale('log')
    axes[1].set_xlabel(r'$Re_\lambda$'); axes[1].set_ylabel(r'$(\alpha_{\mathrm{weak}}-\alpha_{\mathrm{Lyap}})/\alpha_{\mathrm{Lyap}}$ (%)')
    axes[1].set_title(r'(b) Breakdown of weak-compressibility formula')
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(args.fig_dir, 'fig1_crossover_weak_vs_lyap.png'), dpi=160)
    plt.close(fig)

    # Fig 2: Cross-dataset comparison across Re_lambda = 13..597 (explicitly NOT like-for-like)
    fig, ax = plt.subplots(figsize=(8.8, 5.2))
    for st_val, sk, col, mk in [(0.05, 'St=0.05', '#1f77b4', 'o'), (0.10, 'St=0.1', '#d62728', 's'),
                                (0.20, 'St=0.2', '#2ca02c', '^'), (0.30, 'St=0.3', '#9467bd', 'D')]:
        a6 = np.array([dns[rn]['inertial'][sk]['alpha_full'] for rn in primary_names])
        se = np.array([dns[rn]['inertial'][sk]['alpha_se_combined'] for rn in primary_names])
        ax.errorbar(Re_p, a6, yerr=se, fmt=mk + '-', color=col, ms=5.5, capsize=3, label=f'Present DNS $2C_{{KY}}$ ({sk})')
        if st_val >= 0.10:
            idx_n = int(np.argmin(np.abs(bst - st_val)))
            st_b = float(bst[idx_n])
            val_b = float(ba2[idx_n])
            ax.plot(185.0, val_b, mk, mfc='yellow', mec=col, ms=8, mew=1.4,
                    label=r'Bec06 $2C_{KY}$ ($R_\lambda=185$, diff. forcing)' if st_val == 0.20 else None)
            ax.annotate(f'St={st_b:.3f}', (185.0, val_b), xytext=(6, -2),
                        textcoords='offset points', fontsize=6.5, color=col)
        ibc_pts = np.array(ibc_by_st[st_val])
        ax.plot(ibc_pts[:, 0], ibc_pts[:, 1], mk + '--', mfc='none', mec=col, color=col, alpha=0.8, ms=6,
                label=f'IBC16 total $c_1$ ({sk})' if st_val in (0.10, 0.20, 0.30) else None)
    ax.plot(418.0, 0.36, '*', color='#2ca02c', ms=11, mec='k', mew=0.6, label='Codispoti25 $3-d_2$ ($St=0.2$)')
    if 'Re32_N96_conv' in dns:
        r32 = dns['Re32_N96_conv']
        for st_val, sk, col, mk in [(0.10, 'St=0.1', '#d62728', 's'), (0.20, 'St=0.2', '#2ca02c', '^'), (0.30, 'St=0.3', '#9467bd', 'D')]:
            ax.plot(r32['meta_summary']['Re_lambda'], r32['inertial'][sk]['alpha_full'], mk, mfc='white', mec=col, ms=7.5, mew=1.4)
    ax.axvline(80.0, color='gray', ls=':', lw=0.9, alpha=0.6)
    ax.text(85.0, 0.91, 'Different simulations (not like-for-like):\n'
            f'Bec06 tracer $|\\hat\\lambda_3|$ is {tracer_mismatch["rel_diff_abs_lam3_pct"]:+.1f}% vs present DNS;\n'
            'IBC16 $c_1$ fits total RDF on $[0.75, 2.75]\\eta$',
            fontsize=7.3, va='top', bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='gray', alpha=0.9))
    ax.set_xscale('log')
    ax.set_xlim(11, 800); ax.set_ylim(0, 0.98)
    ax.set_xlabel(r'$Re_\lambda$'); ax.set_ylabel(r'Exponent ($2C_{KY}$ or total-RDF $c_1=3-D_2$)')
    ax.set_title(r'Cross-dataset comparison: Present HIT DNS, Bec06, IBC16 & Codispoti25')
    ax.legend(fontsize=7.0, ncol=2, loc='center left', bbox_to_anchor=(1.01, 0.5), frameon=True)
    fig.tight_layout()
    fig.savefig(os.path.join(args.fig_dir, 'fig2_synthesis_Re13_to_597.png'), dpi=160, bbox_inches='tight')
    plt.close(fig)

    # Fig 3: Scaling of E_phi_hat(0), <phi^2>, T_phi + preferential sampling ratio
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))
    mask = np.array([rn != 'Re14_N64' for rn in primary_names])
    Re_c = Re_p[mask]
    E0_c = np.array([dns[rn]['fluid']['E_phi_hat_raw'] for rn in primary_names])[mask]
    E0_se_c = np.array([dns[rn]['fluid']['E_phi_hat_se'] for rn in primary_names])[mask]
    phi2_c = np.array([dns[rn]['fluid']['phi2_hat_mean'] for rn in primary_names])[mask]
    Tphi_c = np.array([dns[rn]['fluid']['T_phi_hat'] for rn in primary_names])[mask]
    axes[0].errorbar(Re_c, E0_c, yerr=E0_se_c, fmt='o-', color='#d62728', capsize=3, label=r'$\hat{E}_\phi(0)$ (DNS)')
    axes[0].plot(Re_c, phi2_c, 's-', color='#1f77b4', label=r'$\langle \hat{\phi}^2 \rangle$')
    axes[0].plot(Re_c, Tphi_c, '^-', color='#2ca02c', label=r'$\hat{T}_\phi$')
    if 'Re32_N96_conv' in dns:
        r32 = dns['Re32_N96_conv']
        rr32 = r32['meta_summary']['Re_lambda']
        axes[0].plot(rr32, r32['fluid']['E_phi_hat_raw'], 'o', mfc='none', mec='#d62728', ms=7.5, mew=1.3, label=r'N96 conv ($k_{\max}\eta=2.74$)')
        axes[0].plot(rr32, r32['fluid']['phi2_hat_mean'], 's', mfc='none', mec='#1f77b4', ms=7.5, mew=1.3)
        axes[0].plot(rr32, r32['fluid']['T_phi_hat'], '^', mfc='none', mec='#2ca02c', ms=7.5, mew=1.3)
    axes[0].plot(597.0, ct2_597_E, '*', color='#d62728', ms=12, mec='k', label=r'IBC16 CT2-implied $\hat{E}_\phi(0)$ ($R_\lambda=597$)')
    rr = np.linspace(Re_c[0], 650, 50)
    axes[0].plot(rr, E0_c[-1] * (rr / Re_c[-1]) ** 0.39, 'k--', lw=1.0, label=r'$\propto Re_\lambda^{0.39}$ (BP26 $\langle\Sigma^2\rangle$)')
    axes[0].set_xscale('log'); axes[0].set_yscale('log')
    axes[0].set_xlabel(r'$Re_\lambda$'); axes[0].set_ylabel('Kolmogorov units')
    axes[0].set_title(r'(a) Components of $\alpha_{\mathrm{weak}}/St^2 = \hat{E}_\phi(0)/|\hat{\lambda}_3|$')
    axes[0].legend(fontsize=7.5)

    st_arr = np.array([dns[top_run]['inertial'][sk]['St_actual'] for sk in ['St=0.02', 'St=0.05', 'St=0.1', 'St=0.15', 'St=0.2', 'St=0.3']])
    r_ds = np.array([dns[top_run]['inertial'][sk]['ratio_ds2w2_to_pred'] for sk in ['St=0.02', 'St=0.05', 'St=0.1', 'St=0.15', 'St=0.2', 'St=0.3']])
    r_al = np.array([1.0 / dns[top_run]['inertial'][sk]['ratio_weak_over_lyap'] for sk in ['St=0.02', 'St=0.05', 'St=0.1', 'St=0.15', 'St=0.2', 'St=0.3']])
    axes[1].plot(st_arr, r_ds, 'o-', color='#1f77b4', label=r'$\langle \hat{s}^2-\hat{\omega}^2\rangle^p / (\frac{1}{2} St \hat{E}_\phi(0))$')
    axes[1].plot(st_arr, r_al, 's--', color='#d62728', label=r'$\alpha_{\mathrm{Lyap}} / \alpha_{\mathrm{weak}}$')
    axes[1].axhline(1.0, color='gray', ls=':', lw=1.0)
    axes[1].set_xlabel(r'$St_{\mathrm{actual}}$'); axes[1].set_ylabel('Ratio to weak-limit prediction')
    axes[1].set_title(f'(b) Pre-caustic suppression at {top_run} ($Re_\\lambda={Re_top:.1f}$)')
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(args.fig_dir, 'fig3_Ephi_scaling_and_prefsampling.png'), dpi=160)
    plt.close(fig)
    print(f'Saved {args.out_json} and 3 figures in {args.fig_dir}')


if __name__ == '__main__':
    main()
